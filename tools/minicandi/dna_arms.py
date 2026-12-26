"""DNA-path arms of the t434 dna-encoder investigation, as a `model_file` on the pilot (mm_head on rung 4).

Use: `"model_file": "tools/minicandi/dna_arms.py"`. With none of the keys below the model is
mm_head.Model, parameter for parameter. Exploration only (Solar pilot); nothing here is a recipe.

Config keys (all default-off):
  dna_encoder      "staged": the base encoder (one convolution, average over 25 bp) is replaced by
                   `StagedEncoder` (convolutions at 1 bp and 5 bp, max pooling 5 x 5). "big": the
                   same with 64 and 128 channels and 6 dilated blocks at 25 bp.
  dna_init         path of a tools/t434/seq2avg.py checkpoint: the encoder (`dna.*`) and the DNA
                   tower (`dna_tower.*`) start from its weights (pretrained on sequence -> average).
  dna_aux          float w > 0: an auxiliary head reads the DNA path alone (the DNA tower's levels,
                   upsampled to 25 bp and concatenated) and predicts, for every assay, log1p of the
                   cross-cell average divided by its mean over the batch; w x its mean squared error
                   is added to the training loss. (The first version predicted log1p of the raw
                   average, whose values are near zero: its loss was about 0.002 and did nothing.)
  dna_gate_stem    int K >= 2: the cross-track mixing layer (`stem`, a 1x1 convolution over the
                   per-track features) becomes a mixture of K such layers; the mixture weights per
                   25 bp position are a softmax of a linear map of the DNA path's multi-scale
                   features. Sequence then gates HOW tracks are mixed.
  dna_film_out     true: the decoder output at 25 bp is scaled and shifted per position by the DNA
                   path's multi-scale features before the per-track head (identity at the start).
  dna_avg_dropout  float p: in training, the cross-cell average input of a window is zeroed with
                   probability p (the auxiliary target keeps the true average).
"""
from __future__ import annotations

import sys
from pathlib import Path

import torch
import torch.nn.functional as F
from torch import nn

_TOOLS = Path(__file__).resolve().parents[1]
if str(_TOOLS) not in sys.path:
    sys.path.insert(0, str(_TOOLS))

from minicandi import mm_head as MM  # noqa: E402
from minicandi.components import ConvBlock  # noqa: E402
from minicandi.contract import A  # noqa: E402


def onehot(codes: torch.Tensor) -> torch.Tensor:
    """uint8 codes [B, n] (0-3 ACGT, 4 N) -> float [B, 4, n]; N is all zero."""
    return F.one_hot(codes.long().clamp(max=4), 5)[..., :4].permute(0, 2, 1).float()


class _Res(nn.Module):
    """x + conv(GELU(norm(x))); a width change pads the identity with zero channels."""

    def __init__(self, c_in: int, c_out: int, kernel: int = 5):
        super().__init__()
        self.norm = nn.GroupNorm(8, c_in)
        self.conv = nn.Conv1d(c_in, c_out, kernel, padding=kernel // 2)
        self.pad = c_out - c_in

    def forward(self, x):
        h = self.conv(F.gelu(self.norm(x)))
        return h + (F.pad(x, (0, 0, 0, self.pad)) if self.pad else x)


class StagedEncoder(nn.Module):
    """x_dna uint8 [B, L*25] -> float [B, L, d_out]: Conv1d(4, c1, 15), a residual block at 1 bp,
    max pooling by 5, two residual blocks at 5 bp (c1 -> c2), max pooling by 5, a width-1 projection;
    `dilated` > 0 adds that many ConvBlocks at 25 bp with dilations 1, 2, 4, .. (a wider view)."""

    def __init__(self, d_out: int, c1: int = 32, c2: int = 48, dilated: int = 0):
        super().__init__()
        self.conv1 = nn.Conv1d(4, c1, 15, padding=7)
        self.res1 = _Res(c1, c1)
        self.res2a = _Res(c1, c2)
        self.res2b = _Res(c2, c2)
        self.norm = nn.GroupNorm(8, c2)
        self.proj = nn.Conv1d(c2, d_out, 1)
        self.dil = nn.ModuleList(ConvBlock(d_out, d_out, 5, 2 ** i) for i in range(dilated))

    def forward(self, x_dna: torch.Tensor) -> torch.Tensor:
        h = self.res1(self.conv1(onehot(x_dna)))
        h = F.max_pool1d(h, 5)
        h = self.res2b(self.res2a(h))
        h = F.max_pool1d(h, 5)
        h = self.proj(F.gelu(self.norm(h)))
        for blk in self.dil:
            h = blk(h)
        return h.transpose(1, 2)


class Model(MM.Model):
    def __init__(self, config: dict):
        super().__init__(config)
        cfg = config or {}
        chans = self.chans
        enc = cfg.get("dna_encoder")
        if enc not in (None, "staged", "big"):
            raise ValueError(f"dna_encoder {enc!r} not in (None, 'staged', 'big')")
        self.aux_w = float(cfg.get("dna_aux") or 0.0)
        self.gate_k = int(cfg.get("dna_gate_stem") or 0)
        self.film_out = bool(cfg.get("dna_film_out"))
        self.avg_p = float(cfg.get("dna_avg_dropout") or 0.0)
        self.uses_ms = bool(self.aux_w or self.gate_k or self.film_out)
        if (enc or cfg.get("dna_init") or self.uses_ms) and (self.dna_mode != "own" or self.fusion is not None):
            raise ValueError("dna_arms: the DNA keys need dna = own and the base fusion")
        if enc == "staged":
            self.dna = StagedEncoder(chans[0])
        elif enc == "big":                      # the large path of tools/t434/seq2avg.py --encoder big
            self.dna = StagedEncoder(chans[0], c1=64, c2=128, dilated=6)
        d_ms = sum(chans)
        if self.aux_w:
            self.dna_aux_head = nn.Conv1d(d_ms, A, 1)
        if self.gate_k:
            self.stem_more = nn.ModuleList(nn.Conv1d(self.stem.in_channels, chans[0], 1)
                                           for _ in range(self.gate_k - 1))
            self.dna_gate = nn.Conv1d(d_ms, self.gate_k, 1)
            nn.init.zeros_(self.dna_gate.weight); nn.init.zeros_(self.dna_gate.bias)
            self._gate = None
            stem0 = self.stem.forward

            def gated(x):
                if self._gate is None:
                    raise RuntimeError("dna_gate_stem: no gate set")
                outs = torch.stack([stem0(x)] + [m(x) for m in self.stem_more], dim=1)   # [B, K, C, L]
                return (self._gate[:, :, None, :] * outs).sum(1)
            self.stem.forward = gated
        if self.film_out:
            self.dna_film = nn.Conv1d(d_ms, 2 * chans[0], 1)
            nn.init.zeros_(self.dna_film.weight); nn.init.zeros_(self.dna_film.bias)
            self._film = None
            head0 = self.to_head.forward

            def filmed(z):                                # z [B, L, C0]
                g, b = self._film
                return head0(z * (1 + g[:, : z.shape[1]]) + b[:, : z.shape[1]])
            self.to_head.forward = filmed
        if cfg.get("dna_init"):
            ck = torch.load(cfg["dna_init"], map_location="cpu", weights_only=False)["state_dict"]
            sd = {k: v for k, v in ck.items() if k.startswith(("dna.", "dna_tower."))}
            own = {k for k in self.state_dict() if k.startswith(("dna.", "dna_tower."))}
            if set(sd) != own:
                raise ValueError(f"dna_init: keys differ: {sorted(set(sd) ^ own)[:6]}")
            self.load_state_dict(sd, strict=False)

    def forward(self, batch: dict) -> dict:
        avg0 = batch.get("avg")
        if self.training and self.avg_p > 0 and avg0 is not None:
            keep = (torch.rand(avg0.shape[0], device=avg0.device) >= self.avg_p).to(avg0.dtype)
            batch = {**batch, "avg": avg0 * keep[:, None, None]}
        if not self.uses_ms:
            return super().forward(batch)
        f = self.dna(batch["x_dna"])                                        # [B, L, C0]
        L = f.shape[1]
        stride = 2 ** self.n_levels
        Lp = -(-L // stride) * stride
        skips, bottom = self.dna_tower(F.pad(f.transpose(1, 2), (0, Lp - L)))
        ms = torch.cat([F.interpolate(s, size=Lp, mode="nearest") for s in (*skips, bottom)], dim=1)
        if self.gate_k:
            self._gate = torch.softmax(self.dna_gate(ms), dim=1)            # [B, K, Lp]
        if self.film_out:
            g, b = self.dna_film(ms).transpose(1, 2).chunk(2, dim=-1)       # [B, Lp, C0] each
            self._film = (g, b)
        self.dna.forward = lambda _x: f                 # the base forward reuses these features
        self.dna_tower.forward = lambda _x, *a, **k: (skips, bottom)
        try:
            out = super().forward(batch)
        finally:
            del self.dna.__dict__["forward"], self.dna_tower.__dict__["forward"]
            if self.gate_k:
                self._gate = None
            if self.film_out:
                self._film = None
        if self.aux_w and self.training and avg0 is not None:
            pred = self.dna_aux_head(ms)[..., :L].transpose(1, 2)           # [B, L, A]
            a0 = avg0.float().clamp_min(0)            # per track, relative to its mean in the batch
            tgt = torch.log1p(a0 / (a0.mean(dim=(0, 1), keepdim=True) + 1e-6))
            aux = ((pred - tgt) ** 2).mean()
            out = {**out, "aux_loss": self.aux_w * aux}
        return out
