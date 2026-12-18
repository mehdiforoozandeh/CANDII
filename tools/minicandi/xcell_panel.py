"""t434 lead: a reference panel of training cell types, read by attention INSIDE the model.

Data side (`OnionDataset`, config key `xcell_panel`; absent = today's batches, bit for bit):
  x_panel       float32 [L, A, R]: counts x 1e6 / depth_reads (the Average's units) of track a in
                training cell r, at the window's bins. R = the training cells of `train_base`
                (sorted), the cells the leave-one-cell-out Average sums over. Only `train_base`
                views (training rows) are read, so no validation or blind track enters.
  x_panel_mask  bool [A, R]: cell r holds track a as a training track. The window's OWN cell is
                always False and its values 0, so the cell being predicted never enters its panel.
In mode train every window reads its L bins per panel track. In the other modes (prediction walks
the chromosome in order) the panel is read in blocks of BLOCK bins and windows are cut from the
block, which reads each track once per block.

Model side (`"model_file": "tools/minicandi/xcell_panel.py"`, a subclass of the measurement-model
head tools/minicandi/mm_head.py `Model`). Without `xcell_panel` the model is mm_head's, bit for
bit (no parameter, no hook). With it, for every window, bin l, target track a and panel cell r:

  u_t[l, s]      = log1p(SCALE x rate of the window's cell on input track s), visible bins only
                   (x_avail and not x_bin_mask); rate = x_counts x 1e6 / 2^log2_depth of C
  u_r[l, s]      = log1p(SCALE x rate of cell r on track s)
  shared s       = s visible in the window's cell and held by r
  D_h,local(l,r) = sum_s W_h[s] (pool(u_t) - pool(u_r))^2 / sum_s W_h[s]   over shared s, after a
                   POOL-bin moving average; H metrics h with weights W_h = softplus(w_h) >= 0
  D_h,region(r)  = the same over the whole window (mean over bins of the squared difference)
  logit_g(l,a,r) = - sum_h (softplus(t_g,local[h, a]) D_h,local + softplus(t_g,region[h, a]) D_h,region)
                   over the cells r that hold a; softmax over r, per readout g of G
  features(l, a) = per readout g: log1p(sum_r p x_panel), sum_r p u_r, sum_r p D (attended distance);
                   plus a flag "some panel cell holds a"
  added to the per-track input features through `panel_in` = Linear(3G + 1, D_TRACK), at the same
  place as the Average channel (a forward hook on `avg_in`; needs `average_input`).

The query (u_t) is built from the predicted cell's own measured assays and the keys (u_r) from the
reference cells' assays: no parameter is indexed by a cell type, so a cell type outside the
training set is served from its own inputs and the same panel. The modules are built after the
base model, so the base modules take the same random draws as the base model of the same seed.

Config keys: `xcell_panel` (true turns it on), `xcell_panel_heads` H (default 4),
`xcell_panel_readouts` G (default 2), `xcell_panel_pool` POOL bins (default 9).
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import torch
import torch.nn.functional as F
from torch import nn

_TOOLS = Path(__file__).resolve().parents[1]
if str(_TOOLS) not in sys.path:
    sys.path.insert(0, str(_TOOLS))

BLOCK = 65536            # bins read at once outside mode train
SCALE = 100.0            # rate x SCALE: a uniform 25 bp background is about 1
HEADS, READOUTS, POOL = 4, 2, 9


def enabled(cfg: dict | None) -> bool:
    return bool((cfg or {}).get("xcell_panel"))


# ------------------------------------------------------------------------------- data side
class Panel:
    """Reads the reference panel of one window (see the module docstring)."""

    def __init__(self, ds, cfg: dict):
        if cfg.get("aug_revcomp"):
            raise ValueError("xcell_panel is not built with aug_revcomp (the panel is not flipped)")
        from minicandi import contract as C
        self.ds, self.A = ds, C.A
        self.cells = sorted({c for c, _ in ds.train_base})
        self.ci = {c: i for i, c in enumerate(self.cells)}
        tr = []
        for (c, a), m in sorted(ds.train_base.items()):
            r = ds.rows[m]
            if r["depth_reads"] and float(r["depth_reads"]) > 0:
                tr.append((self.ci[c], C.TRACK_INDEX[a], m))
        self.mids = [m for _, _, m in tr]
        self.c_idx = np.asarray([c for c, _, _ in tr], np.int64)
        self.t_idx = np.asarray([t for _, t, _ in tr], np.int64)
        self.mask_all = np.zeros((self.A, len(self.cells)), bool)
        self.mask_all[self.t_idx, self.c_idx] = True
        self.block_mode = ds.mode != "train"
        self._blk = None                      # (chrom, b0, rates [BLOCK + L, n])

    @property
    def R(self) -> int:
        return len(self.cells)

    def _read(self, chrom: str, start: int, L: int) -> np.ndarray:
        out = np.zeros((L, len(self.mids)), np.float32)
        for j, m in enumerate(self.mids):
            out[:, j] = self.ds._rate(m, chrom, start, L)
        return out

    def rates(self, chrom: str, start: int, L: int) -> np.ndarray:
        """float32 [L, n panel tracks] of every panel track (own cell included)."""
        if not self.block_mode:
            return self._read(chrom, start, L)
        b0 = (start // BLOCK) * BLOCK
        if self._blk is None or self._blk[0] != chrom or self._blk[1] != b0 \
                or self._blk[2].shape[0] < start - b0 + L:
            self._blk = (chrom, b0, self._read(chrom, b0, BLOCK + L))
        return self._blk[2][start - b0:start - b0 + L]

    def window(self, cell: str, chrom: str, start: int, L: int) -> dict:
        x = np.zeros((L, self.A, self.R), np.float32)
        x[:, self.t_idx, self.c_idx] = self.rates(chrom, start, L)
        mask = self.mask_all.copy()
        own = self.ci.get(cell)
        if own is not None:
            x[:, :, own] = 0.0
            mask[:, own] = False
        return {"x_panel": torch.from_numpy(x), "x_panel_mask": torch.from_numpy(mask)}


# ------------------------------------------------------------------------------- model side
def _inv_softplus(y: float) -> float:
    return math.log(math.expm1(y))


def _pool(x: torch.Tensor, k: int) -> torch.Tensor:
    """Moving average over axis 1 (bins) of [B, L, ...], same length, edges by the valid count."""
    if k <= 1:
        return x
    B, L = x.shape[:2]
    rest = x.shape[2:]
    y = x.reshape(B, L, -1).transpose(1, 2)                                   # [B, C, L]
    y = F.avg_pool1d(y, k, stride=1, padding=k // 2, count_include_pad=False)
    return y.transpose(1, 2).reshape(B, L, *rest)


class PanelAttention(nn.Module):
    """Attention over the panel cells; returns the features [B, L, A, 3G + 1]."""

    def __init__(self, n_tracks: int, heads: int = HEADS, readouts: int = READOUTS,
                 pool: int = POOL):
        super().__init__()
        self.H, self.G, self.pool = heads, readouts, pool
        self.w_local = nn.Parameter(torch.zeros(heads, n_tracks))
        self.w_region = nn.Parameter(torch.zeros(heads, n_tracks))
        # readout g starts at temperature (g + 1) / heads per metric: from soft to sharp
        t0 = torch.tensor([_inv_softplus((g + 1.0) / heads) for g in range(readouts)])
        self.t_local = nn.Parameter(t0[:, None, None].repeat(1, heads, n_tracks))
        self.t_region = nn.Parameter(t0[:, None, None].repeat(1, heads, n_tracks))

    @staticmethod
    def _metric(diff2: torch.Tensor, shared: torch.Tensor, w: torch.Tensor) -> torch.Tensor:
        """sum_s w[h, s] shared diff2 / sum_s w[h, s] shared: [B, L, S, R] -> [B, H, L, R]."""
        num = torch.einsum("blsr,hs->bhlr", diff2 * shared, w)
        den = torch.einsum("blsr,hs->bhlr", shared, w)
        return num / den.clamp_min(1e-6)

    def forward(self, u_t, vis, x_panel, m_panel):
        # u_t, vis [B, L, A]; x_panel [B, L, A, R]; m_panel [B, A, R]
        x = x_panel.float().clamp_min(0)
        u_r = torch.log1p(SCALE * x)
        m = m_panel.to(x.dtype)                                                  # [B, A, R]
        v = vis.to(x.dtype)
        # local scale: masked moving average of the query, plain moving average of the keys
        vt = _pool(v, self.pool)
        ut = _pool(u_t * v, self.pool) / vt.clamp_min(1e-6)
        ur = _pool(u_r, self.pool)
        sh_l = (vt > 0).to(x.dtype)[..., None] * m[:, None]                     # [B, L, A, R]
        d_loc = self._metric((ut[..., None] - ur) ** 2, sh_l, F.softplus(self.w_local))
        # region scale: the window's mean squared difference over visible bins
        sh_r = v[..., None] * m[:, None]
        num = ((u_t[..., None] - u_r) ** 2 * sh_r).sum(1)                       # [B, A, R]
        den = sh_r.sum(1)
        q = (den > 0).to(x.dtype)                                                # shared s
        wr = F.softplus(self.w_region)
        d_reg = (torch.einsum("bsr,hs->bhr", q * num / den.clamp_min(1.0), wr)
                 / torch.einsum("bsr,hs->bhr", q, wr).clamp_min(1e-6))           # [B, H, R]
        hold = m_panel.bool()[:, None]                                           # [B, 1, A, R]
        feats = []
        for g in range(self.G):
            tl, tr = F.softplus(self.t_local[g]), F.softplus(self.t_region[g])  # [H, A]
            dist = (torch.einsum("bhlr,ha->blar", d_loc, tl)
                    + torch.einsum("bhr,ha->bar", d_reg, tr)[:, None])           # [B, L, A, R]
            s = (-dist).masked_fill(~hold, float("-inf"))
            p = torch.nan_to_num(torch.softmax(s, dim=-1), nan=0.0) * hold
            feats += [torch.log1p((p * x).sum(-1)), (p * u_r).sum(-1), (p * dist).sum(-1)]
        anyc = m_panel.bool().any(-1).to(x.dtype)[:, None].expand_as(feats[0])
        return torch.stack(feats + [anyc], dim=-1)


MM = None
if __name__ != "__main__":
    from minicandi import mm_head as MM
    from minicandi.contract import A as N_TRACKS, LOG2_DEPTH_COL
    from minicandi.rungs import unet as U

if MM is not None:
    class Model(MM.Model):
        def __init__(self, config: dict):
            super().__init__(config)
            cfg = config or {}
            self.panel_on = enabled(cfg)
            if not self.panel_on:
                return                                   # mm_head's model, bit for bit
            if not self.average_input or self.read_start or self.avg_anchor \
                    or self.xcell_fusion is not None:
                raise ValueError("xcell_panel joins at the Average channel: it needs "
                                 "average_input, and no read_start, avg_anchor or cross_cell")
            self.panel_attn = PanelAttention(
                N_TRACKS, int(cfg.get("xcell_panel_heads", HEADS)),
                int(cfg.get("xcell_panel_readouts", READOUTS)), int(cfg.get("xcell_panel_pool", POOL)))
            self.panel_in = nn.Linear(3 * self.panel_attn.G + 1, U.D_TRACK)
            self._pf = None
            self.avg_in.register_forward_hook(self._add_panel)

        def panel_features(self, batch: dict) -> torch.Tensor:
            x = batch["x_counts"].float()
            vis = batch["x_avail"].bool()[:, None, :] & ~batch["x_bin_mask"].bool()
            depth = torch.exp2(batch["c_in"][..., LOG2_DEPTH_COL].float())       # [B, A]
            rate = x * (1e6 / depth.clamp_min(1.0))[:, None, :]
            u_t = torch.log1p(SCALE * rate) * vis
            return self.panel_attn(u_t, vis, batch["x_panel"], batch["x_panel_mask"])

        def _add_panel(self, module, inputs, out):
            if self._pf is None:
                raise RuntimeError("xcell_panel: avg_in called outside forward")
            return out + self.panel_in(self._pf.to(out.dtype))

        def forward(self, batch: dict) -> dict:
            if not self.panel_on:
                return super().forward(batch)
            if "x_panel" not in batch:
                raise ValueError("xcell_panel is on and the batch has no x_panel: build the "
                                 "dataset from the same config")
            self._pf = self.panel_features(batch)
            try:
                return super().forward(batch)
            finally:
                self._pf = None
