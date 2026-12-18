"""Nearest-training-cell-type test: does a same-assay training track carry the target's signal?

Runs on Fir (CPU), pilot chromosomes chr1, chr8, chr21, one group of assays per call:

    python nearest.py <comma list of assay codes, e.g. M22,M26> <out dir>

For every validation experiment in nearest_targets.tsv with one of these assay codes, each training
signal file of the same assay (organizers' processing, the truth's own) is scored against the truth
as a "prediction", with headroom.py's grid, blacklist, pooling and measures. Rows written to
<out dir>/nearest_<code>.tsv, one per (experiment, scale, source):
  source = a training cell type id   that cell type's track of the assay
  source = nearest_mean              per-bin mean of the nearest cell types in nearest_targets.tsv
                                     (5, or fewer when fewer exist)
  source = average_all               per-bin mean of all training tracks of the assay (must repeat
                                     headroom.py's `average` row: a check of this script)
Nearness is NOT computed here. nearest_targets.tsv holds the ordered list that the neighbor-cell
ridge regression recorded for the experiment (tools/t406/xcell_regress.py target_plan with the
ontology ranker of tools/t409/late.py): training cell types that have the assay; those listed as
close to the target cell type in the ontology table first, by score; then by the mean, over the
assays that the target cell type has in training, of the Pearson correlation of log1p counts on
chr21 between the two cell types. Training tracks only; the validation track is never read.
"""
from __future__ import annotations

import csv
import sys
import time
from pathlib import Path

import numpy as np
from scipy.stats import rankdata

import headroom as H
from tools.t406 import common as C

COLS = ["track", "assay", "scale", "source", "n_sources", "n", "pearson", "spearman", "mse",
        "var_pred", "var_ref"]


def pooled(grid, w):
    return np.concatenate([H.pool(grid[c], w) for c in H.CHROMS])


def run(code, targets, out):
    from tools.t406.common import _frozen
    _, E = _frozen()
    dst = out / f"nearest_{code}.tsv"
    if dst.exists():
        H.log(f"{dst} exists; skip")
        return
    tg = [t for t in targets if t["track"].endswith(code)]
    files = sorted(H.TRAIN_BW.glob(f"C*{code}.bigwig"))
    cells = [p.name[:3] for p in files]
    for t in tg:
        assert t["track"][:3] not in cells, t
        t["near"] = [c for c in t["nearest_cells"].split(",") if c]
        assert all(c in cells for c in t["near"]), (t, cells)
    bl = C.blacklist()
    L, truth, PT, MT, RT = None, {}, {}, {}, {}
    sum_all, sum_near = None, {t["track"]: None for t in tg}
    tmp = dst.with_suffix(".part")
    fh = open(tmp, "w", newline="")
    wr = csv.DictWriter(fh, COLS, delimiter="\t", lineterminator="\n")
    wr.writeheader()

    def emit(t, sc, source, nsrc, m):
        wr.writerow(dict(track=t["track"], assay=t["assay"], scale=sc, source=source, n_sources=nsrc,
                         **{k: (f"{m[k]:.6g}" if isinstance(m[k], float) else m[k])
                            for k in ("n", "pearson", "spearman", "mse", "var_pred", "var_ref")}))

    def score(grid, source, nsrc, only=None):
        for sc, w in H.SCALES.items():
            px = pooled(grid, w)
            fx = np.isfinite(px)
            cache = []           # (mask, ranks of px under the mask): experiments share the mask
            for t in tg:
                if only and t["track"] != only:
                    continue
                k = (t["track"], sc)
                m = MT[k] & fx
                same = bool(m.sum() == MT[k].sum())
                x, y = px[m], PT[k][m]
                rx = next((r for mm, r in cache if np.array_equal(mm, m)), None)
                if rx is None:
                    rx = rankdata(x)
                    cache.append((m, rx))
                ry = RT[k] if same else rankdata(y)
                vx, vy = float(x.var()), float(y.var())
                ok = vx > 0 and vy > 0
                emit(t, sc, source, nsrc, dict(
                    n=int(m.sum()), pearson=float(np.corrcoef(x, y)[0, 1]) if ok else float("nan"),
                    spearman=float(np.corrcoef(rx, ry)[0, 1]) if ok else float("nan"),
                    mse=float(np.mean((x - y) ** 2)), var_pred=vx, var_ref=vy))
        fh.flush()

    for p, cell in zip(files, cells):
        t0 = time.time()
        raw = {c: E.bin_bigwig(p, [c])[c] for c in H.CHROMS}
        if L is None:
            L = {c: int(raw[c].shape[0]) for c in H.CHROMS}
            for t in tg:
                tc = C.load_truth(H.TRUTH_CACHE, t["track"])
                g = {c: H.full_grid(tc[c], bl.get(c, H.NOBL), L[c]) for c in H.CHROMS}
                for sc, w in H.SCALES.items():
                    k = (t["track"], sc)
                    PT[k] = pooled(g, w)
                    MT[k] = np.isfinite(PT[k])
                    RT[k] = rankdata(PT[k][MT[k]])
            H.log(f"{code}: {len(tg)} truths ready, {len(files)} training tracks")
        grid = {c: H.masked(raw[c], bl.get(c, H.NOBL), L[c]) for c in H.CHROMS}
        del raw
        score(grid, cell, 1)
        sum_all = grid if sum_all is None else {c: sum_all[c] + grid[c] for c in H.CHROMS}
        for t in tg:
            if cell in t["near"]:
                s = sum_near[t["track"]]
                sum_near[t["track"]] = ({c: grid[c].copy() for c in H.CHROMS} if s is None
                                        else {c: s[c] + grid[c] for c in H.CHROMS})
        H.log(f"{code}: {cell} scored in {time.time() - t0:.0f}s")
    score({c: sum_all[c] / len(files) for c in H.CHROMS}, "average_all", len(files))
    for t in tg:
        k = len(t["near"])
        score({c: sum_near[t["track"]][c] / k for c in H.CHROMS}, "nearest_mean", k, only=t["track"])
    fh.close()
    tmp.rename(dst)
    H.log(f"{code}: wrote {dst}")


if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    targets = list(csv.DictReader(open(here / "nearest_targets.tsv"), delimiter="\t"))
    out = Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    for code in sys.argv[1].split(","):
        run(code, targets, out)
