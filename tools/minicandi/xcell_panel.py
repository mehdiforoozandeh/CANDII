"""t434 lead: a reference panel of training cell types, read by attention INSIDE the model.

Data side (`OnionDataset`, config key `xcell_panel`; absent = today's batches, bit for bit):
  x_panel       float32 [L, N]: counts x 1e6 / depth_reads (the Average's units) of panel track j
                at the window's bins. The N panel tracks are the training tracks of `train_base`
                (the tracks the leave-one-cell-out Average sums over), in a fixed order. Only
                `train_base` views (training rows) are read, so no validation or blind track enters.
  x_panel_track int64 [N]: the track (assay) index of panel track j.
  x_panel_cell  int64 [N]: the index of its cell type among the R panel cell types (sorted).
  x_panel_mask  bool [N]: panel track j may be used. The tracks of the window's OWN cell are
                always False and their values 0, so the cell being predicted never enters its panel.
The panel is stored per track, not as a dense [A, R] table, because only about 1 in 6 (assay, cell
type) pairs is measured: the dense form made the forward pass 2.5 times the base model's.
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
        x = np.ascontiguousarray(self.rates(chrom, start, L), dtype=np.float32)
        mask = np.ones(len(self.mids), bool)
        own = self.ci.get(cell)
        if own is not None:
            mine = self.c_idx == own
            x = x.copy()
            x[:, mine] = 0.0
            mask[mine] = False
        return {"x_panel": torch.from_numpy(x), "x_panel_mask": torch.from_numpy(mask),
                "x_panel_track": torch.from_numpy(self.t_idx.copy()),
                "x_panel_cell": torch.from_numpy(self.c_idx.copy())}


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

    def forward(self, u_t, vis, x_panel, m_panel, t_idx, c_idx, n_cells: int | None = None):
        # u_t, vis [B, L, A]; x_panel [B, L, N]; m_panel [B, N]; t_idx, c_idx [N] (track and cell
        # type of panel track j). Every sum over "the tracks of cell r" or "the cells that hold
        # a" is a product with a one-hot matrix, so the work is in [B, L, N], not [B, L, A, R].
        B, L, A = u_t.shape
        H = self.H
        N = t_idx.shape[0]
        R = int(n_cells) if n_cells is not None else (int(c_idx.max()) + 1 if N else 1)
        dt = u_t.dtype
        x = x_panel.to(dt).clamp_min(0)
        u_r = torch.log1p(SCALE * x)                                             # [B, L, N]
        m = m_panel.to(dt)                                                       # [B, N]
        v = vis.to(dt)
        cell1h = F.one_hot(c_idx, R).to(dt)                                      # [N, R]
        trk1h = F.one_hot(t_idx, A).to(dt)                                       # [N, A]

        def by_cell(w):                       # [H, A] -> [N, H * R]: w[h, t_j] where r == r_j
            return (w[:, t_idx].t()[:, :, None] * cell1h[:, None, :]).reshape(N, H * R)

        def per_track(t):                     # [H, A] -> [H * R, N]: t[h, t_j] where r == r_j
            return (t[:, t_idx][:, None, :] * cell1h.t()[None]).reshape(H * R, N)

        # local scale: masked moving average of the query, plain moving average of the keys
        vt = _pool(v, self.pool)
        ut = _pool(u_t * v, self.pool) / vt.clamp_min(1e-6)
        ur = _pool(u_r, self.pool)
        sh_l = (vt > 0).to(dt)[:, :, t_idx] * m[:, None]                         # [B, L, N]
        wl = by_cell(F.softplus(self.w_local))
        d_loc = ((sh_l * (ut[:, :, t_idx] - ur) ** 2) @ wl) / (sh_l @ wl).clamp_min(1e-6)  # [B, L, HR]
        # region scale: the window's mean squared difference over visible bins, per panel track
        vj = v[:, :, t_idx] * m[:, None]                                         # [B, L, N]
        num = ((u_t[:, :, t_idx] - u_r) ** 2 * vj).sum(1)                        # [B, N]
        den = vj.sum(1)
        q = (den > 0).to(dt)
        wr = by_cell(F.softplus(self.w_region))
        d_reg = ((q * num / den.clamp_min(1.0)) @ wr) / (q @ wr).clamp_min(1e-6)  # [B, HR]
        hold = m_panel.bool()[:, None].expand(B, L, N)
        gidx = t_idx[None, None].expand(B, L, N)
        feats = []
        for g in range(self.G):
            dist = d_loc @ per_track(F.softplus(self.t_local[g])) \
                + (d_reg @ per_track(F.softplus(self.t_region[g])))[:, None]     # [B, L, N]
            s = (-dist).masked_fill(~hold, float("-inf"))
            top = torch.full((B, L, A), float("-inf"), dtype=dt, device=s.device)
            top = top.scatter_reduce(2, gidx, s.detach(), "amax", include_self=True)
            e = torch.exp(s - top[:, :, t_idx].clamp_min(-1e30)) * m[:, None]    # 0 where not held
            p = e / (e @ trk1h)[:, :, t_idx].clamp_min(1e-30)                    # softmax per assay
            feats += [torch.log1p((p * x) @ trk1h), (p * u_r) @ trk1h,
                      (p * dist.masked_fill(~hold, 0.0)) @ trk1h]
        anyc = ((m @ trk1h) > 0).to(dt)[:, None].expand(B, L, A)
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
            return self.panel_attn(u_t, vis, batch["x_panel"], batch["x_panel_mask"],
                                   batch["x_panel_track"][0], batch["x_panel_cell"][0])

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
