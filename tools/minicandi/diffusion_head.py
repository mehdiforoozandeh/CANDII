"""Diffusion variants of miniCANDI on the measurement-model head, as a `model_file` (t434
diffusion; exploration, cruxvault/results/t434/diffusion/EXPLORE.md).

    "model_file": "tools/minicandi/diffusion_head.py"   (every key of mm_head.py still applies)

A corrupted copy of the TRUE target is an input in training; the output and the loss are unchanged
(the negative binomial of the counts that the model must predict). `df_form`:
  "thin"   count thinning. A kind-1 (imputation) target enters the normal count input as a binomial
           thinning of its counts with keep rate p, described at depth p T; the model predicts the
           reads not kept, at depth (1 - p) T (the batch becomes a kind-2 pair). No parameter.
  "mask"   bin unmasking. The target enters as its own input with a share of blocks of bins hidden
           (kind 3); the loss is on the hidden bins. No parameter.
  "gauss"  z = a(t) x0 + s(t) eps with x0 = log1p(counts) - X0_SHIFT, a = cos(pi t / 2),
           s = sin(pi t / 2). z, t and a flag enter as 3 channels per track through `sc_in` (one
           linear map, zero at the start; the place of unet.py's `sc_prev`).
In training each kind-1 target (never the control) stays plain with probability `df_plain_prob`;
the others draw a noise level uniformly. The draw comes from a step counter (a buffer) and a salt
read from the initial weights, so no global random stream moves and a resume continues.

Evaluation reads `self.df_spec` (a string; "" or "k=1" = one plain pass):
  "K=4,S=2,end=0.5"  the sampler: K steps from nothing to noise level `end`, S runs averaged
                     (moments of the mixture). thin: end = the last keep rate. mask: `blk` = block
                     size (default 8); each bin's output is the one of the pass before its reveal.
                     gauss: end = the last t. `pois=1` (thin): each increment is a Poisson draw
                     at the predicted mean (exact as K grows), not a negative-binomial draw.
  "tf=0.5"           teacher forced (diagnostic; reads `batch["df_truth"]` [B, L, A]): one pass on
                     a corrupted copy of the truth at that level. Returns `df_y` (the counts to
                     score; -1 = do not score) and `df_scale` (the plain mean is scaled by it for
                     the reference).
Config keys: `df_form` ("thin" | "mask" | "gauss"), `df_plain_prob` (float, default 0.5),
`df_blocks` (list of block sizes for "mask" in training, default [1, 8, 32]).
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import torch
from torch import nn

_TOOLS = Path(__file__).resolve().parents[1]
if str(_TOOLS) not in sys.path:
    sys.path.insert(0, str(_TOOLS))

from minicandi import mm_head as MM  # noqa: E402
from minicandi.contract import (CONTROL_INDEX, KIND_CORRECT, KIND_IMPUTE, KIND_SAME,  # noqa: E402
                                LOG2_DEPTH_COL)
from minicandi.rungs import unet as U  # noqa: E402

X0_SHIFT = 0.5
P_LO, P_HI = 0.02, 0.95          # thin: keep rate range in training
R_LO = 0.1                       # mask: smallest hidden share in training
T_LO = 0.02                      # gauss: smallest t in training


def parse(spec: str) -> dict:
    out = {}
    for part in (spec or "").split(","):
        if "=" in part:
            k, v = part.split("=", 1)
            out[k.strip()] = float(v)
    return out


def sample_nb(n: torch.Tensor, mu: torch.Tensor) -> torch.Tensor:
    """A draw of NB(size n, mean mu) as gamma-Poisson (global torch RNG; evaluation only)."""
    n = n.double().clamp(1e-3, 1e4)
    mu = mu.double().clamp(1e-8, 1e6)
    rate = torch.distributions.Gamma(n, n / mu).sample()
    return torch.poisson(rate)


class Model(MM.Model):
    def __init__(self, config: dict):
        super().__init__(config)
        cfg = config or {}
        self.df_form = str(cfg.get("df_form", "thin"))
        if self.df_form not in ("thin", "mask", "gauss"):
            raise ValueError(f"df_form {self.df_form!r} not in thin, mask, gauss")
        self.df_plain_prob = float(cfg.get("df_plain_prob", 0.5))
        self.df_blocks = [int(x) for x in cfg.get("df_blocks", [1, 8, 32])]
        self.df_spec = ""
        salt = int(abs(float(sum(p.double().sum() for p in self.parameters()))) * 1e6) % (2 ** 31)
        if self.df_form == "gauss":      # built last: the base model keeps its draws
            self.sc_in = nn.Linear(3, U.D_TRACK, bias=False)
            nn.init.zeros_(self.sc_in.weight)
        self.register_buffer("df_step", torch.zeros((), dtype=torch.long))
        self.register_buffer("df_salt", torch.tensor(salt, dtype=torch.long))

    # ------------------------------------------------------------------ states
    @staticmethod
    def _sel(batch: dict) -> torch.Tensor:
        sel = (batch["y_kind"] == KIND_IMPUTE) & ~batch["x_avail"].bool()
        sel = sel.clone()
        sel[:, CONTROL_INDEX] = False
        return sel

    @staticmethod
    def _thin_state(batch: dict, sel, p, kept) -> dict:
        """sel [B, A] bool; p [B, A] keep rate; kept [B, L, A] counts kept (any float/int)."""
        s3 = sel[:, None, :]
        b = dict(batch)
        b["x_counts"] = torch.where(s3, kept.to(batch["x_counts"].dtype), batch["x_counts"])
        b["x_avail"] = batch["x_avail"].bool() | sel
        c_in = torch.where(sel[..., None], batch["c_out"].to(batch["c_in"].dtype), batch["c_in"])
        c_out = batch["c_out"].clone()
        dep_in = c_in[..., LOG2_DEPTH_COL] + torch.log2(p.clamp_min(1e-6)).to(c_in.dtype)
        dep_out = c_out[..., LOG2_DEPTH_COL] + torch.log2((1 - p).clamp_min(1e-6)).to(c_out.dtype)
        c_in = c_in.clone()
        c_in[..., LOG2_DEPTH_COL] = torch.where(sel, dep_in, c_in[..., LOG2_DEPTH_COL])
        c_out[..., LOG2_DEPTH_COL] = torch.where(sel, dep_out, c_out[..., LOG2_DEPTH_COL])
        b["c_in"], b["c_out"] = c_in, c_out
        b["y_kind"] = torch.where(sel, torch.full_like(batch["y_kind"], KIND_CORRECT),
                                  batch["y_kind"])
        return b

    @staticmethod
    def _mask_state(batch: dict, sel, hidden, counts) -> dict:
        """hidden [B, L, A] bool (True = not shown); counts [B, L, A] shown where not hidden."""
        s3 = sel[:, None, :]
        b = dict(batch)
        show = s3 & ~hidden
        b["x_counts"] = torch.where(show, counts.to(batch["x_counts"].dtype), batch["x_counts"])
        b["x_avail"] = batch["x_avail"].bool() | sel
        b["x_bin_mask"] = batch["x_bin_mask"].bool() | (s3 & hidden)
        b["c_in"] = torch.where(sel[..., None], batch["c_out"].to(batch["c_in"].dtype),
                                batch["c_in"])
        b["y_kind"] = torch.where(sel, torch.full_like(batch["y_kind"], KIND_SAME),
                                  batch["y_kind"])
        return b

    @staticmethod
    def _gauss_state(batch: dict, sel, t, z) -> dict:
        """t [B, A]; z [B, L, A] the noised x0."""
        w = sel[:, None, :].to(z.dtype)
        f = torch.stack([z * w, t[:, None, :].expand_as(z).to(z.dtype) * w, w.expand_as(z)], -1)
        return {**batch, "sc_prev": f.float()}

    @staticmethod
    def _noised(x0, t, eps):
        a = torch.cos(0.5 * math.pi * t)[:, None, :]
        s = torch.sin(0.5 * math.pi * t)[:, None, :]
        return a * x0 + s * eps

    def _blocks(self, shape, blk: int, r, gen=None) -> torch.Tensor:
        """hidden [B, L, A]: blocks of `blk` bins, each hidden with probability r [B, A]."""
        B, L, A = shape
        nb = -(-L // blk)
        u = torch.rand(B, nb, A, generator=gen, device=r.device)
        return (u < r[:, None, :]).repeat_interleave(blk, dim=1)[:, :L]

    # ------------------------------------------------------------------ training
    def _corrupt(self, batch: dict) -> None:
        """Replace entries of `batch` in place (the caller's loss then reads the new target)."""
        dev = batch["y_counts"].device
        gen = torch.Generator(device=dev)
        gen.manual_seed((int(self.df_salt) * 1000003 + int(self.df_step)) % (2 ** 63 - 1))
        self.df_step += 1
        sel = self._sel(batch)
        B, A = sel.shape
        keep_plain = torch.rand(B, A, generator=gen, device=dev) < self.df_plain_prob
        lvl = torch.rand(B, A, generator=gen, device=dev)
        sel = sel & ~keep_plain
        if not bool(sel.any()):
            if self.df_form == "gauss":
                batch["sc_prev"] = torch.zeros(*batch["y_counts"].shape, 3, device=dev)
            return
        y = batch["y_counts"]
        if self.df_form == "thin":
            p = P_LO + (P_HI - P_LO) * lvl
            kept = torch.binomial(y.float(), p[:, None, :].expand(y.shape).contiguous(),
                                  generator=gen)
            new = self._thin_state(batch, sel, p, kept)
            new["y_counts"] = torch.where(sel[:, None, :], y - kept.to(y.dtype), y)
        elif self.df_form == "mask":
            r = R_LO + (1 - R_LO) * lvl
            blk = self.df_blocks[int(torch.randint(len(self.df_blocks), (1,), generator=gen,
                                                   device=dev))]
            hidden = self._blocks(y.shape, blk, r, gen)
            new = self._mask_state(batch, sel, hidden, y)
        else:
            t = T_LO + (1 - T_LO) * lvl
            eps = torch.randn(y.shape, generator=gen, device=dev)
            z = self._noised(torch.log1p(y.float()) - X0_SHIFT, t, eps)
            new = self._gauss_state(batch, sel, t, z)
        batch.update(new)

    # ------------------------------------------------------------------ evaluation
    @staticmethod
    def _mix(mus: list, ns: list):
        """Moments of an equal mixture of NB(n_s, mu_s): its mean and the size that matches the
        variance."""
        if len(mus) == 1:
            return mus[0], ns[0]
        mu = torch.stack([m.double() for m in mus])
        n = torch.stack([x.double() for x in ns])
        m = mu.mean(0)
        v = (mu + mu * mu / n).mean(0) + mu.var(0, unbiased=False)
        size = (m * m / (v - m).clamp_min(1e-12)).clamp(MM.N_MIN, MM.N_MAX)
        return m.to(mus[0].dtype), size.to(ns[0].dtype)

    def _teacher(self, batch: dict, sel, lvl: float, blk: int) -> dict:
        y = batch["df_truth"].to(batch["y_counts"].device)
        B, A = sel.shape
        full = torch.full((B, A), lvl, device=y.device)
        if self.df_form == "thin":
            kept = torch.binomial(y.float(), full[:, None, :].expand(y.shape).contiguous())
            out = MM.Model.forward(self, self._thin_state(batch, sel, full, kept))
            return {**out, "df_y": y - kept.to(y.dtype), "df_scale": 1.0 - lvl}
        if self.df_form == "mask":
            hidden = self._blocks(y.shape, blk, full)
            out = MM.Model.forward(self, self._mask_state(batch, sel, hidden, y))
            return {**out, "df_y": torch.where(hidden, y, torch.full_like(y, -1)), "df_scale": 1.0}
        z = self._noised(torch.log1p(y.float()) - X0_SHIFT, full, torch.randn(y.shape,
                                                                              device=y.device))
        out = MM.Model.forward(self, self._gauss_state(batch, sel, full, z))
        return {**out, "df_y": y, "df_scale": 1.0}

    def _sample(self, batch: dict, sel, K: int, S: int, end: float, blk: int,
                pois: bool = False) -> dict:
        first = MM.Model.forward(self, {**batch, "sc_prev": torch.zeros(
            *batch["x_counts"].shape, 3, device=sel.device)} if self.df_form == "gauss" else batch)
        if K < 1:
            return first
        s3 = sel[:, None, :]
        B, L, A = batch["x_counts"].shape
        dev = sel.device
        mus, ns = [], []
        for _ in range(S):
            out = first
            if self.df_form == "thin":
                kept = torch.zeros(B, L, A, dtype=torch.float64, device=dev)
                for k in range(K):
                    p0, p1 = end * k / K, end * (k + 1) / K
                    inc = out["mu"].double().clamp(1e-8, 1e6) * ((p1 - p0) / (1 - p0))
                    kept = kept + (torch.poisson(inc) if pois else sample_nb(out["n"], inc)) * s3
                    out = MM.Model.forward(self, self._thin_state(
                        batch, sel, torch.full((B, A), p1, device=dev), kept))
                mu = torch.where(s3, out["mu"] / (1 - end), first["mu"])
                n = torch.where(s3, out["n"], first["n"])
            elif self.df_form == "mask":
                nb = -(-L // blk)
                order = torch.rand(B, nb, device=dev).argsort(1)          # a rank per block
                group = (order * K // nb).repeat_interleave(blk, dim=1)[:, :L]      # [B, L]
                hidden = torch.ones(B, L, A, dtype=torch.bool, device=dev)
                shown = torch.zeros(B, L, A, dtype=torch.float64, device=dev)
                mu, n = first["mu"].clone(), first["n"].clone()
                for k in range(K):
                    if k:
                        out = MM.Model.forward(self, self._mask_state(batch, sel, hidden, shown))
                    g = (group == k)[:, :, None] & s3
                    mu, n = torch.where(g, out["mu"], mu), torch.where(g, out["n"], n)
                    shown = torch.where(g, sample_nb(out["n"], out["mu"]), shown)
                    hidden = hidden & ~g
            else:
                for k in range(K):
                    t1 = torch.full((B, A), 1.0 - (1.0 - end) * (k + 1) / K, device=dev)
                    x0 = torch.log1p(sample_nb(out["n"], out["mu"]).float()) - X0_SHIFT
                    z = self._noised(x0, t1, torch.randn(B, L, A, device=dev))
                    out = MM.Model.forward(self, self._gauss_state(batch, sel, t1, z))
                mu, n = out["mu"], out["n"]
            mus.append(mu)
            ns.append(n)
        mu, n = self._mix(mus, ns)
        return {**first, "mu": mu, "n": n}

    def forward(self, batch: dict) -> dict:
        if self.training:
            self._corrupt(batch)
            return MM.Model.forward(self, batch)
        spec = parse(self.df_spec)
        sel = self._sel(batch)
        if "tf" in spec and "df_truth" in batch and bool(sel.any()):
            return self._teacher(batch, sel, float(spec["tf"]), int(spec.get("blk", 8)))
        if "K" in spec and bool(sel.any()):
            return self._sample(batch, sel, int(spec["K"]), int(spec.get("S", 1)),
                                float(spec.get("end", 0.5)), int(spec.get("blk", 8)),
                                bool(spec.get("pois", 0)))
        if self.df_form == "gauss":
            batch = {**batch, "sc_prev": torch.zeros(*batch["x_counts"].shape, 3,
                                                     device=batch["x_counts"].device)}
        return MM.Model.forward(self, batch)
