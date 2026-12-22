"""Linear cross-assay skip on Max's measurement-model head, as a rung-4 `model_file` (t434 next).

Why. The recipe blends the model with a ridge regression that is fitted per target on the same
cell type's other assays and on the cross-cell mean of the target assay (the leave-one-cell-out
Average), in log space, bin by bin (`tools/t406/xcell_regress.py`). The model receives both inputs
but mixes assays only through the narrow U-Net trunk. This file gives the model the ridge's own
path: one log-linear map per target assay from the visible assays of the same cell type and from
the Average, at full 25 bp resolution, shared by every cell type. It needs no list of neighbor
cell types and no fit at prediction time.

Use: `"model_file": "tools/minicandi/lxs_head.py"` plus the keys of `mm_head.py`. Needs
`count_transform = pearson` and `average_input = true`. Key `lxs_gate` (default true) turns the
availability gate on.

The skip. All inputs are folds over the track's flat rate l_a (the pearson statistic), centred at
the background (fold 1):
    c_b      = (log1p(x_b / (s_b l_b)) - log 2) x visible_b     the same-cell assay b at the bin
    cbar_b   = the mean of c_b over the 21 bins around the bin (visible bins only)
    a_t      = log1p(Average_t / l_t) - log 2                   the cross-cell mean of target t
    abar_t   = its 21-bin mean
    q_t      = log 2 + bias_t + alpha_t sum_b (W1[t, b] c_b + W2[t, b] cbar_b) + V1_t a_t + V2_t abar_t
    1 + d_t  = expm1(clamp(q_t, 0, Q_MAX))
and the NB mean of the pearson head becomes pos(m_t (1 + d_t) + eta_t sd_t) in place of
pos(m_t + eta_t sd_t), with m_t = s_t l_t and sd_t = sqrt(m_t + m_t^2 / r_t). The U-Net's eta is
unchanged, so the network adds what the skip does not explain. alpha_t = exp(MLP(availability))
rescales the same-cell sum when the set of visible assays changes (the ridge refits per set).

Start. W1, W2, V1, V2, bias and the last layer of the gate are zero, so d = 0 and the model equals
`mm_head.Model` at the start, bit for bit; the gate's first layer is drawn from a private
generator, so the global random stream and every other weight are those of the base model.

Leakage. The skip reads `x_counts` only where the U-Net's own mask says visible (`x_avail` and not
`x_bin_mask`), so a hidden target never reaches its own prediction. The Average is the dataset's
leave-one-cell-out Average, built from training experiments only.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import torch
import torch.nn.functional as F
from torch import nn

_TOOLS = Path(__file__).resolve().parents[1]
if str(_TOOLS) not in sys.path:
    sys.path.insert(0, str(_TOOLS))

from minicandi import mm_head as MM  # noqa: E402
from minicandi.components import AVG_TO_REF, CountTransform, MaskHandler, NBHead  # noqa: E402
from minicandi.contract import A, LOG2_DEPTH_COL  # noqa: E402

WIN = 21            # bins of the window mean, as the ridge's same-cell window (xcell_regress.WIN)
Q_MAX = 8.0         # expm1(8) = 2980-fold over the flat rate
GATE_HIDDEN = 32
GATE_MAX = 3.0
LOG2 = math.log(2.0)


class _SkipNB(NBHead):
    """NBHead that adds a pending fold change `delta` [B, L, A] to the pearson mean."""

    delta = None

    def forward(self, h, c_out, anchor=None):
        if self.delta is None:
            return super().forward(h, c_out, anchor)
        out = self.lin(h) + self.track_bias
        eta, log_n = out[..., 0], self.log_n0 + out[..., 1]
        n = log_n.clamp(math.log(MM.N_MIN), math.log(MM.N_MAX)).exp()
        t = self.transform
        m = t.size_factor(c_out[..., LOG2_DEPTH_COL]) * t.lam
        eta = eta + torch.nan_to_num(self.delta * m / torch.sqrt(m + m * m / t.r), 0.0, 0.0, 0.0)
        return {"n": n.float(), "mu": t.add_back(eta, c_out[..., LOG2_DEPTH_COL]).float()}


def window_mean(x: torch.Tensor, w: torch.Tensor, win: int = WIN) -> torch.Tensor:
    """Mean of x [B, L, A] over `win` bins around each bin, over the bins where w is 1."""
    k = torch.ones(1, 1, win, dtype=x.dtype, device=x.device)
    B, L, n = x.shape

    def box(v):
        return F.conv1d(v.transpose(1, 2).reshape(B * n, 1, L), k, padding=win // 2) \
            .reshape(B, n, L).transpose(1, 2)
    return box(x * w) / box(w).clamp_min(1.0)


class Model(MM.Model):
    def __init__(self, config: dict):
        super().__init__(config)
        cfg = config or {}
        if self.transform.name != "pearson" or not self.average_input or self.avg_anchor:
            raise ValueError("lxs_head needs count_transform = pearson and average_input = true, "
                             "without avg_anchor")
        if self.scramble != "none" or self.hide_depth or self.cov_dropout or self.in_sub != 1 \
                or self.out_sub != 1 or self.nb.head != "nb":
            raise ValueError("lxs_head is built for the base recipe: no scrambled or hidden "
                             "covariates, no covariate dropout, no sub-bins, head nb")
        self.lxs_gate = bool(cfg.get("lxs_gate", True))
        self.lxs_w1 = nn.Parameter(torch.zeros(A, A))
        self.lxs_w2 = nn.Parameter(torch.zeros(A, A))
        self.lxs_v = nn.Parameter(torch.zeros(2, A))
        self.lxs_bias = nn.Parameter(torch.zeros(A))
        if self.lxs_gate:
            g = torch.Generator().manual_seed(20261221)     # private: the global stream is not moved
            state = torch.get_rng_state()                   # nn.Linear draws at construction
            first = nn.Linear(A, GATE_HIDDEN)
            with torch.no_grad():
                bound = 1.0 / math.sqrt(A)
                first.weight.copy_((torch.rand(GATE_HIDDEN, A, generator=g) * 2 - 1) * bound)
                first.bias.zero_()
            last = nn.Linear(GATE_HIDDEN, A)
            nn.init.zeros_(last.weight)
            nn.init.zeros_(last.bias)
            self.lxs_gate_mlp = nn.Sequential(first, nn.GELU(), last)
            torch.set_rng_state(state)
        self.nb.__class__ = _SkipNB

    def lxs_delta(self, batch: dict) -> torch.Tensor:
        """The fold change d [B, L, A] of every target track (0 at the start)."""
        lam = self.transform.lam
        x_avail = batch["x_avail"].bool()
        seen = MaskHandler.visible(x_avail, batch["x_bin_mask"].bool())
        vis = seen.to(lam.dtype)
        s = CountTransform.size_factor(batch["c_in"][..., LOG2_DEPTH_COL])
        fold = batch["x_counts"].to(lam.dtype) / (s * lam).clamp_min(1e-12)
        c = torch.where(seen, torch.log1p(fold) - LOG2, torch.zeros_like(fold))
        cbar = window_mean(c, vis)
        same = c @ self.lxs_w1.t() + cbar @ self.lxs_w2.t()                 # [B, L, A targets]
        if self.lxs_gate:
            alpha = self.lxs_gate_mlp(x_avail.to(lam.dtype)).clamp(-GATE_MAX, GATE_MAX).exp()
            same = same * alpha[:, None, :]
        a = torch.log1p(batch["avg"].to(lam.dtype).clamp_min(0) * AVG_TO_REF / lam) - LOG2
        abar = window_mean(a, torch.ones_like(a))
        q = LOG2 + self.lxs_bias + same + self.lxs_v[0] * a + self.lxs_v[1] * abar
        return torch.expm1(q.clamp(0.0, Q_MAX)) - 1.0

    def forward(self, batch: dict) -> dict:
        self.nb.delta = self.lxs_delta(batch)
        try:
            return super().forward(batch)
        finally:
            self.nb.delta = None
