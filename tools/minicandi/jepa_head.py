"""JEPA (joint-embedding predictive architecture) on the measurement-model head, as a `model_file`
(t434 jepa; exploration only, cruxvault/results/t434/jepa/EXPLORE.md).

    "model_file": "tools/minicandi/jepa_head.py"   (every key of mm_head.py still applies)

In training, besides the usual forward (the context pass: hidden assays are missing tracks), a
TARGET ENCODER reads the counts of the window that the context pass did not see and writes a latent
per 400 bp position; a small PREDICTOR maps the context pass's bottleneck features (after the
transformer) to that latent. The target encoder is an exponential moving average (EMA) of the
online per-track input path, stem and count tower, runs without gradient, and is never used in
evaluation: in eval mode `forward` is the plain forward of mm_head.py with the same weights.

Target view (`jepa_target`):
  hidden   only the assays hidden whole in this window (y_kind = 1) enter, at their own C'; the
           Average channel is zero and the DNA is not read. The latent is a function of the hidden
           assays alone, so it cannot be predicted from an input both sides share.
  full     the whole cell: the visible inputs (bin masks lifted on kind-3 tracks), the hidden
           assays and the Average channel.
Target latent: the bottom of the EMA count tower, [B, Lb, d] (Lb = L / 16, d = 4 x width),
mean-pooled over `jepa_pool` positions, then layer-normalised over channels. Loss: smooth L1
between the predictor's output and the target, over the windows that have a hidden assay (every
window under `full`), times `jepa_w`, returned as `out["aux_loss"]` (train.step_loss adds it).
The predictor reads the context latent (pooled the same way) plus a linear embedding of which
tracks are hidden.

`jepa_only` (true): the pretraining phase. `mu` and `n` are detached, so the count loss moves no
weight and only the JEPA loss trains the encoder. A second run then starts from the checkpoint
(`init_from`) with `jepa_w` 0 (fine-tuning) or with `jepa_freeze` (true): the encoder that the first phase
trained (per-track input path, both towers, the fusion and the transformer) is frozen, and the
decoder and the per-track head train.
`jepa_detach` (true): the predictor reads a detached context latent, so the JEPA loss trains the
predictor only and the trunk is trained as the plain model (a control that prints the diagnostics).
Collapse remedies (round 2; all off by default). `jepa_var_w`, `jepa_cov_w` > 0: the VICReg
variance hinge and off-diagonal covariance penalty, on the online count tower's bottom of the
context pass (the latent whose EMA writes the target) and on the prediction. `jepa_dim` k > 0: an
online linear projector to k channels (with an EMA copy) writes the target, so the target has k
channels. `jepa_norm` "batch": the target is standardised per channel over the batch and positions
in place of the layer norm. Diagnostics every `jepa_log_every` steps on stdout: the JEPA loss, the per-channel
standard deviation of the raw target latent and of the prediction, and the effective rank
(participation ratio of the covariance spectrum) of the target and context latents.

Config keys: `jepa_w` (float, 1), `jepa_target` ("hidden" | "full"), `jepa_pool` (int, 1),
`jepa_ema` (float, 0.99), `jepa_only` (bool, false), `jepa_freeze` (bool, false),
`jepa_var_w` (float, 0), `jepa_cov_w` (float, 0), `jepa_dim` (int, 0), `jepa_norm` ("layer" | "batch"), `jepa_detach` (bool, false), `jepa_log_every` (int, 250).
"""
from __future__ import annotations

import copy
import sys
from pathlib import Path

import torch
import torch.nn.functional as F
from torch import nn

_TOOLS = Path(__file__).resolve().parents[1]
if str(_TOOLS) not in sys.path:
    sys.path.insert(0, str(_TOOLS))

from minicandi import mm_head as MM  # noqa: E402
from minicandi.contract import A, K_META, KIND_IMPUTE, KIND_SAME, LOG2_DEPTH_COL  # noqa: E402
from minicandi.components import MaskHandler  # noqa: E402

EMA_PARTS = ("track_in", "in_inj", "mask", "avg_in", "stem", "count_tower")
#: `jepa_freeze`: the parts the JEPA-only phase trains (per-track input path, towers, fusion, transformer)
ENCODER_PARTS = ("track_in", "track_emb_in", "avg_in", "in_inj", "mask", "stem", "count_tower", "dna",
                 "dna_tower", "fuse", "attn")


def eff_rank(x: torch.Tensor) -> float:
    """Participation ratio of the covariance spectrum of rows x [N, d]: 1 (one direction) to d."""
    x = x.double() - x.double().mean(0, keepdim=True)
    ev = torch.linalg.eigvalsh(x.T @ x / max(x.shape[0] - 1, 1)).clamp_min(0)
    return float(ev.sum() ** 2 / (ev ** 2).sum().clamp_min(1e-30))


class Model(MM.Model):
    def __init__(self, config: dict):
        super().__init__(config)
        cfg = config or {}
        self.jepa_w = float(cfg.get("jepa_w", 1.0))
        self.jepa_target = str(cfg.get("jepa_target", "hidden"))
        self.jepa_pool = int(cfg.get("jepa_pool", 1))
        self.jepa_ema = float(cfg.get("jepa_ema", 0.99))
        self.jepa_only = bool(cfg.get("jepa_only", False))
        self.jepa_var_w = float(cfg.get("jepa_var_w", 0.0))
        self.jepa_log_every = int(cfg.get("jepa_log_every", 250))
        self.jepa_detach = bool(cfg.get("jepa_detach", False))
        self.jepa_cov_w = float(cfg.get("jepa_cov_w", 0.0))
        self.jepa_dim = int(cfg.get("jepa_dim", 0))
        self.jepa_norm = str(cfg.get("jepa_norm", "layer"))
        if self.jepa_norm not in ("layer", "batch") or self.jepa_dim < 0 or self.jepa_cov_w < 0:
            raise ValueError("jepa_head: jepa_norm layer|batch, jepa_dim >= 0, jepa_cov_w >= 0")
        if self.jepa_target not in ("hidden", "full") or self.jepa_pool < 1 \
                or not 0.0 <= self.jepa_ema < 1.0 or self.jepa_w < 0:
            raise ValueError("jepa_head: jepa_target hidden|full, jepa_pool >= 1, 0 <= jepa_ema < 1")
        if (self.injection == "tokens" or self.film_sites or self.pyramid or self.ms_scales
                or self.in_sub != 1 or self.fusion is not None or not self.average_input
                or self.avg_anchor or self.xcell_fusion or self.scramble != "none"
                or self.hide_depth or self.k_in != K_META):
            raise ValueError("jepa_head: built on the base recipe only (film injection, late DNA "
                             "fusion, Average input, no extra input path)")
        # built last, so every module of the base model keeps its draws under the same seed
        d = self.chans[-1]
        self.jepa_cond = nn.Linear(A, d, bias=False)
        k = self.jepa_dim or d
        self.jepa_pred = nn.Sequential(nn.Linear(d, 2 * d), nn.GELU(), nn.Linear(2 * d, k))
        self.jepa_tgt = nn.ModuleDict({k_: copy.deepcopy(getattr(self, k_)) for k_ in EMA_PARTS})
        self._jepa_bot = None
        if self.jepa_dim:            # round 2: a lower-dimensional target (online projector + EMA copy)
            self.jepa_proj = nn.Linear(d, k)
            self.jepa_tgt["proj"] = copy.deepcopy(self.jepa_proj)
        if self.jepa_dim or self.jepa_var_w > 0 or self.jepa_cov_w > 0:
            self.count_tower.register_forward_hook(self._keep_bot)
        self.jepa_tgt.requires_grad_(False)
        self.register_buffer("jepa_tgt_emb", self.track_emb_in.detach().clone())
        self.register_buffer("jepa_step", torch.zeros((), dtype=torch.long))
        self._jepa_ctx = None
        self.attn.register_forward_hook(self._keep_ctx)
        if bool(cfg.get("jepa_freeze", False)):
            for name, p in self.named_parameters():
                if name.split(".")[0] in ENCODER_PARTS:
                    p.requires_grad_(False)

    def _keep_ctx(self, module, args, output) -> None:
        self._jepa_ctx = output

    def _keep_bot(self, module, args, output) -> None:
        self._jepa_bot = output[1]                       # the online count tower's bottom [B, d, Lb]

    @staticmethod
    def _vc(z: torch.Tensor) -> tuple:
        """VICReg terms of rows z [N, k]: the hinge on the per-channel standard deviation and the
        mean squared off-diagonal covariance (sum over off-diagonal entries / k)."""
        z = z.float() - z.float().mean(0, keepdim=True)
        var = F.relu(1.0 - torch.sqrt(z.var(0) + 1e-4)).mean()
        c = z.T @ z / max(z.shape[0] - 1, 1)
        off = c - torch.diag(torch.diag(c))
        return var, (off ** 2).sum() / z.shape[1]

    @torch.no_grad()
    def _ema_update(self) -> None:
        m = 0.0 if int(self.jepa_step) == 0 else self.jepa_ema     # step 0: a copy of the online
        pairs = [(self.jepa_tgt[k], getattr(self, k)) for k in EMA_PARTS]
        if self.jepa_dim:
            pairs.append((self.jepa_tgt["proj"], self.jepa_proj))
        for mt, mo in pairs:
            for pt, po in zip(mt.parameters(), mo.parameters()):
                pt.mul_(m).add_(po.detach(), alpha=1.0 - m)
        self.jepa_tgt_emb.mul_(m).add_(self.track_emb_in.detach(), alpha=1.0 - m)

    @torch.no_grad()
    def _target(self, batch: dict):
        """(raw target latent [B, Lb, d], windows that have a target [B], hidden tracks [B, A])."""
        T = self.jepa_tgt
        kind = batch["y_kind"]
        hid = kind == KIND_IMPUTE                                             # [B, A]
        y = batch["y_counts"]
        c_out = batch["c_out"].float()
        if self.jepa_target == "hidden":
            x_counts = torch.where(hid[:, None, :], y, torch.zeros_like(y))
            x_avail = hid
            c_in = torch.where(hid[..., None], c_out, torch.zeros_like(c_out))
            avg = torch.zeros_like(batch["avg"]).float()
            has = hid.any(1)
        else:
            lift = hid | (kind == KIND_SAME)
            x_counts = torch.where(lift[:, None, :], y, batch["x_counts"])
            x_avail = batch["x_avail"].bool() | hid
            c_in = torch.where(hid[..., None], c_out, batch["c_in"].float())
            avg = batch["avg"].float().clamp_min(0)
            has = torch.ones_like(hid.any(1))
        B, L, _ = x_counts.shape
        bmask = torch.zeros_like(batch["x_bin_mask"].bool())
        vis = MaskHandler.visible(x_avail, bmask)
        x = self.transform(x_counts, c_in[..., LOG2_DEPTH_COL], vis)[..., None]
        h = T["track_in"](x) + self.jepa_tgt_emb
        h = T["in_inj"](h, c_in[:, None])
        h, vis = T["mask"](h, x_avail, bmask)
        h = h + T["avg_in"](torch.log1p(avg)[..., None])
        h = torch.cat([h, vis[..., None].to(h.dtype)], dim=-1)
        stride = 2 ** self.n_levels
        Lp = -(-L // stride) * stride
        fused = F.pad(h.reshape(B, L, -1).transpose(1, 2), (0, Lp - L))
        _, bottom = T["count_tower"](T["stem"](fused), None, None, self.avg_shortcut)
        bottom = bottom.transpose(1, 2)
        if self.jepa_dim:
            bottom = T["proj"](bottom)
        return bottom, has, hid

    def _pooled(self, z: torch.Tensor) -> torch.Tensor:
        p = self.jepa_pool
        if p == 1:
            return z
        B, Lb, d = z.shape
        return z[:, :(Lb // p) * p].reshape(B, Lb // p, p, d).mean(2)

    def forward(self, batch: dict) -> dict:
        if not self.training or (self.jepa_w == 0 and not self.jepa_only):
            return MM.Model.forward(self, batch)
        self._ema_update()
        out = MM.Model.forward(self, batch)
        ctx = self._pooled(self._jepa_ctx)                                    # [B, Lq, d]
        if self.jepa_detach:
            ctx = ctx.detach()
        raw, has, hid = self._target(batch)
        raw = self._pooled(raw.float())
        if self.jepa_norm == "batch":     # per channel, over the windows that have a target
            sel = raw[has] if bool(has.any()) else raw
            mu_, sd_ = sel.mean((0, 1), keepdim=True), sel.std((0, 1), keepdim=True)
            tgt = (raw - mu_) / (sd_ + 1e-4)
        else:
            tgt = F.layer_norm(raw, raw.shape[-1:])
        pred = self.jepa_pred(ctx + self.jepa_cond(hid.to(ctx.dtype))[:, None, :])
        per = F.smooth_l1_loss(pred.float(), tgt, reduction="none").mean((1, 2))   # [B]
        w = has.to(per.dtype)
        loss = (per * w).sum() / w.sum().clamp_min(1.0)
        aux = self.jepa_w * loss
        if self.jepa_var_w > 0 or self.jepa_cov_w > 0:
            # VICReg on the online latent whose EMA is the target (the count tower's bottom in the
            # context pass, projected under jepa_dim) and on the prediction
            on = self._jepa_bot.transpose(1, 2)
            on = self._pooled(self.jepa_proj(on) if self.jepa_dim else on)
            v1, c1 = self._vc(on.reshape(-1, on.shape[-1]))
            v2, c2 = self._vc(pred.reshape(-1, pred.shape[-1]))
            aux = aux + self.jepa_var_w * (v1 + v2) + self.jepa_cov_w * (c1 + c2)
        step = int(self.jepa_step)
        if self.jepa_log_every and step % self.jepa_log_every == 0:
            with torch.no_grad():
                keep = has[:, None].expand(raw.shape[:2]).reshape(-1)
                r = raw.reshape(-1, raw.shape[-1])[keep]
                c = ctx.float().reshape(-1, ctx.shape[-1])
                q = pred.float().reshape(-1, pred.shape[-1])[keep]
                if r.shape[0] > 1:
                    print(f"jepa: step {step} loss {float(loss):.4f} tgt_std {float(r.std(0).mean()):.4f} "
                          f"tgtn_std {float(tgt.reshape(-1, tgt.shape[-1])[keep].std(0).mean()):.4f} "
                          f"pred_std {float(q.std(0).mean()):.4f} ctx_std {float(c.std(0).mean()):.4f} "
                          f"tgt_rank {eff_rank(r):.2f} ctx_rank {eff_rank(c):.2f} "
                          f"pred_rank {eff_rank(q):.2f} "
                          f"tgtn_rank {eff_rank(tgt.reshape(-1, tgt.shape[-1])[keep]):.2f} "
                          f"d {r.shape[1]} windows_with_target {int(has.sum())}/{has.shape[0]}",
                          flush=True)
        self.jepa_step += 1
        if self.jepa_only:
            out = {**out, **{k: out[k].detach() for k in ("mu", "n") if k in out}}
        return {**out, "aux_loss": aux}
