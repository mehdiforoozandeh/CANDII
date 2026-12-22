"""Likelihood prototypes on Max's measurement-model head, as a `model_file` (t434 proto_lik).

`"model_file": "tools/minicandi/mm_lik.py"` builds `mm_head.Model` plus two optional changes. With
neither key set the model is `mm_head.Model`, bit for bit (no parameter is added).

  lik_per_read (bool, default false)
      Count each read once in the likelihood. A target is a pileup of reads extended to the
      fragment length d, so one read adds 1 to d / 25 neighboring bins and the independent-bin NB
      log-likelihood counts it d / 25 times. The forward then returns `loss_track_w` [B, A] =
      d_ref / d (d_ref = `mm_ref_extsize`), which `losses.total_loss` multiplies into the per-bin
      loss of each target track. This is the per-bin log-likelihood divided by d / 25, up to the
      constant 25 / d_ref, which the optimizer (AdamW, scale-free) does not see.
  lik_size ("free" | "assay_plus_bin", default "free")
      assay_plus_bin: the NB size of the core is 1 / n = 1 / n_assay + u, with n_assay one learned
      scalar per track (start `lik_n_assay0`, default 10) and u = softplus(z + U0) >= 0, z the
      per-bin size output of the network head (the same Linear as in the free head). U0 is set so
      that at initialization (z = 0) n equals the free head's n0. The size can then never exceed
      the per-track constant. The control head is not changed.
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
from minicandi.contract import A  # noqa: E402

SIZES = ("free", "assay_plus_bin")


def structured_size(n_free: torch.Tensor, log_n0: float, log_n_assay: torch.Tensor,
                    u0: float) -> torch.Tensor:
    """n with 1 / n = exp(-log_n_assay) + softplus(z + u0), z = log(n_free) - log_n0."""
    z = torch.log(n_free.double()) - log_n0
    alpha = torch.exp(-log_n_assay.double()) + torch.nn.functional.softplus(z + u0)
    return (1.0 / alpha).clamp(MM.N_MIN, MM.N_MAX).to(n_free.dtype)


class Model(MM.Model):
    def __init__(self, config: dict):
        super().__init__(config)
        cfg = config or {}
        self.lik_per_read = bool(cfg.get("lik_per_read", False))
        self.lik_size = str(cfg.get("lik_size", "free"))
        if self.lik_size not in SIZES:
            raise ValueError(f"mm_lik: lik_size {self.lik_size!r} not in {SIZES}")
        if self.lik_size == "assay_plus_bin":
            n_a0 = float(cfg.get("lik_n_assay0", 10.0))
            n0 = math.exp(self.nb.log_n0)
            if not n_a0 > n0:
                raise ValueError(f"mm_lik: lik_n_assay0 {n_a0} must exceed the head's n0 {n0}")
            self.log_n_assay = nn.Parameter(torch.full((A,), math.log(n_a0)))
            self.lik_u0 = math.log(math.expm1(1.0 / n0 - 1.0 / n_a0))   # softplus(u0) = 1/n0 - 1/n_a0

    def forward(self, batch: dict) -> dict:
        out = MM.U.Model.forward(self, batch)
        if self.lik_size == "assay_plus_bin":
            out = {**out, "n": structured_size(out["n"], self.nb.log_n0, self.log_n_assay,
                                               self.lik_u0)}
        out = self.render_out(batch, out)
        if self.lik_per_read:
            d, _, _ = self.track_params(batch, out["mu"].device)
            out["loss_track_w"] = (self.mm_ref_extsize / d).to(out["mu"].dtype)
        return out
