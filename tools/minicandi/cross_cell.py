"""Cross-cell-type context (t409): the same assay in K other TRAINING cell types at the same bins.

Config keys (all absent = today's model and today's batches, bit for bit; tests/test_minicandi_cross_cell.py):
  cross_cell           "attention" turns the feature on (the only value).
  cross_cell_fusion    "early" (default): an attention over the K cells, per bin and track, replaces
                       the Average channel; its score MLP ends in a zero layer, so at the start the
                       weights are uniform over the valid cells and the channel is their mean rate.
                       "intermediate": the bottleneck tokens cross-attend to K rank-slot tokens of
                       the cells' tracks; the result is added through a per-channel gate that starts
                       at 0, so at the start the model is the base model exactly. The Average
                       channel stays.
  cross_cell_mid_start How "intermediate" starts as the base model: "gate" (default) zeroes the
                       per-channel gate, so the attention branch gets no gradient until the gate
                       grows (in the t409 first pass it stayed below 0.009); "out" sets the gate
                       to 1 and zeroes the output projection instead, so the branch trains at once.
                       Both start exactly at the base model.
  cross_cell_k         K (default 8).
  cross_cell_pool      "empirical" (default) or "ontology".
  cross_cell_corr      TSV `m1, m2, r`: Pearson r of log1p counts on chr21 between two training
                       measurements of one assay (tools/t409/neighbors.py corr). Required.
  cross_cell_ontology  TSV `cell, other, score`: ontology closeness of two cells, only pairs that
                       are close enough (tools/t409/neighbors.py ontology). Required by "ontology".

Batch keys (dataset, `OnionDataset.window`):
  x_cross       float32 [L, A, K]: counts x 1e6 / depth_reads (the Average's scale) of track a in the
                k-th neighbour cell of a; 0 where the slot is empty.
  x_cross_mask  bool [A, K]: the slot holds a cell.

Neighbours of track a for a window of cell c with inputs I (measurement ids): the training cells
c' != c that hold a as a training track (`train_base`). Empirical rank: the mean, over the inputs m
of I whose assay c' also holds as a training track, of r(m, c''s track) from `cross_cell_corr`,
highest first; a cell with no such pair ranks after every scored cell, by cell id. Ontology rank:
the cells listed as close to c in `cross_cell_ontology`, by score, ties by the empirical rank; the
slots left after them take the empirical order of the rest. The target's own cell never enters,
and only training tracks are read, so no validation or blind truth is read.
"""
from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
import torch
from torch import nn

FUSIONS = ("early", "intermediate")
MID_STARTS = ("gate", "out")
POOLS = ("empirical", "ontology")
K_DEFAULT = 8
D_RANK = 4          # rank-slot embedding width of the early score MLP
D_SCORE = 16        # hidden width of the early score MLP


def enabled(cfg: dict | None) -> bool:
    v = (cfg or {}).get("cross_cell")
    if v in (None, False):
        return False
    if v != "attention":
        raise ValueError(f"cross_cell {v!r}: the only value is 'attention'")
    return True


def settings(cfg: dict) -> tuple[str, int, str]:
    fusion = cfg.get("cross_cell_fusion", "early")
    k = int(cfg.get("cross_cell_k", K_DEFAULT))
    pool = cfg.get("cross_cell_pool", "empirical")
    if fusion not in FUSIONS or pool not in POOLS or k < 1:
        raise ValueError(f"cross_cell: fusion {fusion!r} (one of {FUSIONS}), pool {pool!r} "
                         f"(one of {POOLS}), k {k} (>= 1)")
    return fusion, k, pool


def _read_tsv(path) -> list[dict]:
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


# ------------------------------------------------------------------------------- data side
class NeighbourPool:
    """Chooses the K neighbour cells per track and reads their rates (see the module docstring)."""

    def __init__(self, ds, cfg: dict):
        _, self.k, self.pool = settings(cfg)
        if not cfg.get("cross_cell_corr"):
            raise ValueError("cross_cell needs cross_cell_corr (tools/t409/neighbors.py corr)")
        self.ds = ds
        self.corr: dict[tuple[str, str], float] = {}
        for r in _read_tsv(cfg["cross_cell_corr"]):
            v = float(r["r"])
            self.corr[(r["m1"], r["m2"])] = v
            self.corr[(r["m2"], r["m1"])] = v
        self.onto: dict[str, dict[str, float]] = {}
        if self.pool == "ontology":
            if not cfg.get("cross_cell_ontology"):
                raise ValueError("cross_cell_pool = ontology needs cross_cell_ontology")
            for r in _read_tsv(cfg["cross_cell_ontology"]):
                self.onto.setdefault(r["cell"], {})[r["other"]] = float(r["score"])
        # {track: {cell: training measurement id}}, from the dataset's training base views
        self.holders: dict[str, dict[str, str]] = {}
        for (c, a), m in ds.train_base.items():
            self.holders.setdefault(a, {})[c] = m
        self._cache: dict = {}

    def _score(self, inputs: list[str], other: str) -> float | None:
        rs = []
        for m in inputs:
            a = self.ds.rows[m]["assay"]
            o = self.holders.get(a, {}).get(other)
            if o is None:
                continue
            v = self.corr.get((m, o))
            if v is None:          # an input view outside the table: its cell's base view
                b = self.ds.train_base.get((self.ds.rows[m]["cell"], a))
                v = self.corr.get((b, o)) if b is not None else None
            if v is not None and np.isfinite(v):
                rs.append(v)
        return float(np.mean(rs)) if rs else None

    def neighbours(self, cell: str, inputs: list[str]) -> dict[str, list[str]]:
        """{track: [measurement id of the k-th neighbour, ...]} (at most K each)."""
        key = (cell, tuple(sorted(inputs)))
        hit = self._cache.get(key)
        if hit is not None:
            return hit
        others = sorted({c for h in self.holders.values() for c in h} - {cell})
        sc = {c: self._score(inputs, c) for c in others}
        emp = sorted((c for c in others if sc[c] is not None), key=lambda c: (-sc[c], c)) \
            + sorted(c for c in others if sc[c] is None)
        if self.pool == "ontology":
            close = self.onto.get(cell, {})
            pos = {c: i for i, c in enumerate(emp)}
            first = sorted((c for c in others if c in close), key=lambda c: (-close[c], pos[c]))
            order = first + [c for c in emp if c not in close]
        else:
            order = emp
        out = {a: [h[c] for c in order if c in h][: self.k] for a, h in self.holders.items()}
        if len(self._cache) > 4096:
            self._cache.clear()
        self._cache[key] = out
        return out

    def window(self, cell: str, inputs: list[str], chrom: str, start: int, L: int,
               track_index: dict, n_tracks: int) -> dict:
        x = np.zeros((L, n_tracks, self.k), np.float32)
        mask = np.zeros((n_tracks, self.k), bool)
        for a, mids in self.neighbours(cell, inputs).items():
            t = track_index[a]
            for j, m in enumerate(mids):
                rate = self.ds._rate(m, chrom, start, L)
                if rate is not None:
                    x[:, t, j] = rate
                    mask[t, j] = True
        return {"x_cross": torch.from_numpy(x), "x_cross_mask": torch.from_numpy(mask)}


# ------------------------------------------------------------------------------- model side
def _masked_softmax(score: torch.Tensor, mask: torch.Tensor) -> torch.Tensor:
    """Softmax over the last axis where `mask`; all-False rows give all-zero weights."""
    s = score.masked_fill(~mask, float("-inf"))
    w = torch.softmax(s, dim=-1)
    return torch.nan_to_num(w, nan=0.0) * mask


class CrossCellEarly(nn.Module):
    """Attention over K neighbour cells per bin and track; returns the mixed rate [B, L, A].

    score_k = MLP(cat(h_track, mean_tracks(h), log1p(x_k), rank_k)); the last layer is zero, so the
    weights start uniform over the valid slots and the mix starts as their mean rate."""

    def __init__(self, d_track: int, k: int):
        super().__init__()
        self.k = k
        self.rank = nn.Parameter(torch.randn(k, D_RANK) * 0.02)
        self.score = nn.Sequential(nn.Linear(2 * d_track + 1 + D_RANK, D_SCORE), nn.GELU(),
                                   nn.Linear(D_SCORE, 1))
        nn.init.zeros_(self.score[-1].weight)
        nn.init.zeros_(self.score[-1].bias)

    def forward(self, h: torch.Tensor, vis: torch.Tensor, x_cross: torch.Tensor,
                x_mask: torch.Tensor) -> torch.Tensor:
        B, L, A, D = h.shape
        K = self.k
        w_vis = vis.to(h.dtype)[..., None]                                     # [B, L, A, 1]
        pooled = (h * w_vis).sum(2) / w_vis.sum(2).clamp_min(1.0)               # [B, L, D]
        v = torch.log1p(x_cross.float().clamp_min(0))                           # [B, L, A, K]
        feat = torch.cat([h[:, :, :, None, :].expand(B, L, A, K, D),
                          pooled[:, :, None, None, :].expand(B, L, A, K, D),
                          v[..., None],
                          self.rank[None, None, None].expand(B, L, A, K, D_RANK)], dim=-1)
        s = self.score(feat).squeeze(-1)                                         # [B, L, A, K]
        m = x_mask.bool()[:, None].expand(B, L, A, K)
        w = _masked_softmax(s, m)
        return (w * x_cross.float().clamp_min(0)).sum(-1)                       # [B, L, A]


class CrossCellMid(nn.Module):
    """Bottleneck tokens [B, Lb, d] cross-attend, per position, to K rank-slot tokens built from the
    neighbours' log1p rates pooled to the bottleneck stride; added through a zero-started gate."""

    def __init__(self, d_model: int, n_tracks: int, k: int, n_heads: int, start: str = "gate"):
        super().__init__()
        if start not in MID_STARTS:
            raise ValueError(f"cross_cell_mid_start {start!r}: one of {MID_STARTS}")
        self.k, self.h = k, n_heads
        self.kv_in = nn.Linear(2 * n_tracks, d_model)          # pooled values and slot masks
        self.rank = nn.Parameter(torch.randn(k, d_model) * 0.02)
        self.norm_q = nn.LayerNorm(d_model)
        self.norm_kv = nn.LayerNorm(d_model)
        self.q = nn.Linear(d_model, d_model)
        self.kv = nn.Linear(d_model, 2 * d_model)
        self.out = nn.Linear(d_model, d_model)
        self.gate = nn.Parameter(torch.zeros(d_model) if start == "gate" else torch.ones(d_model))
        if start == "out":
            nn.init.zeros_(self.out.weight)
            nn.init.zeros_(self.out.bias)

    def forward(self, seq: torch.Tensor, x_cross: torch.Tensor, x_mask: torch.Tensor,
                stride: int) -> torch.Tensor:
        B, Lb, d = seq.shape
        K, H = self.k, self.h
        v = torch.log1p(x_cross.float().clamp_min(0))                           # [B, L, A, K]
        L, Lp = v.shape[1], Lb * stride
        if Lp > L:
            v = torch.nn.functional.pad(v, (0, 0, 0, 0, 0, Lp - L))
        v = v.reshape(B, Lb, stride, *v.shape[2:]).mean(2)                      # [B, Lb, A, K]
        m = x_mask.float()                                                      # [B, A, K]
        v = v * m[:, None]
        tok = torch.cat([v, m[:, None].expand_as(v)], dim=2).transpose(2, 3)    # [B, Lb, K, 2A]
        kv = self.norm_kv(self.kv_in(tok) + self.rank)                          # [B, Lb, K, d]
        q = self.q(self.norm_q(seq)).reshape(B, Lb, H, d // H)
        key, val = self.kv(kv).reshape(B, Lb, K, 2, H, d // H).unbind(3)
        s = torch.einsum("blhe,blkhe->blhk", q, key) / (d // H) ** 0.5
        slot = x_mask.bool().any(1)[:, None, None, :].expand(B, Lb, H, K)       # a slot with a cell
        w = _masked_softmax(s, slot)
        o = torch.einsum("blhk,blkhe->blhe", w, val).reshape(B, Lb, d)
        return seq + self.gate * self.out(o)
