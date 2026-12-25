"""gaze3 attack on the promoter / CpG-island lead: is the excess error there more than the signal
level explains?  Level-matched residual sums for the validation targets.

    python strat2.py chr8,chr21 [tag]

Per validation target and predictor (model and ladder on the model's windows; ladder on all valid
bins as "ladder_all"): bins are cut into deciles of the predictor's OWN prediction, crossed with a
sequence-derived partition:
  region4: CpG island | promoter without island (<= 1 kb of a protein-coding TSS) | island shore (<= 2 kb) | other
  gc3:     1 kb GC < 0.40 | 0.40 - 0.52 | > 0.52
  rep3:    no repeat | L1 | other repeat
Sums per cell: n, residual, residual^2, noise, truth count, predicted count (count space).
Output out/strat2_<tag>.npz (key "<row>|<pred>|<partition>": [10, classes, 6]).
"""
import sys
from multiprocessing import Pool
import numpy as np
import g3, lens, ladder, strat_lib

CHROMS = sys.argv[1].split(","); TAG = sys.argv[2] if len(sys.argv) > 2 else "disc"
IDX = g3.index(); META = g3.meta(); MEANS = META["means"]; VAL = META["val_rows"]
PART = {}


def setup():
    for c in CHROMS:
        L = lens.lenses(c)
        cgi = L["cpg_island"][0]; tss = np.abs(np.asarray(g3.ann("tss_dist", c))); rc = L["repeat_class"][0]
        PART[c] = {"region4": np.select([cgi == 0, tss <= 40, cgi == 1], [0, 1, 2], 3).astype(np.int8),
                   "gc3": np.digitize(L["gc_1kb"][0], [3, 6]).astype(np.int8),
                   "rep3": np.select([rc == 0, rc == 1], [0, 1], 2).astype(np.int8)}


def one(i):
    out = {}
    m = np.float32(MEANS[i])
    acc = {}
    for c in CHROMS:
        v = np.load(g3.CACHE / c / "valid.npy")
        cnt = np.asarray(g3.mat("base", c)[i], np.float32); y = np.arcsinh(cnt / m)
        lad = np.load(g3.CACHE / c / "lad" / f"{i}.npy").astype(np.float32)
        p1 = np.asarray(g3.mat("valpr1", c)[VAL.index(i)], np.float32)
        noise = (g3.tr(2 * p1, m) - g3.tr(2 * np.maximum(cnt - p1, 0), m)) ** 2 / 4
        preds = {"ladder_all": (np.flatnonzero(v), lad, np.sinh(lad) * m)}
        mp = strat_lib.model_pred(i, c)
        if mp is not None:
            pos, mu, _ = mp; ok = v[pos]; pos = pos[ok]; mu = mu[ok]
            full = np.zeros(y.size, np.float32); full[pos] = np.arcsinh(mu / m)
            fmu = np.zeros(y.size, np.float32); fmu[pos] = mu
            preds["model"] = (pos, full, fmu); preds["ladder"] = (pos, lad, np.sinh(lad) * m)
        for pn, (sel, p, pc) in preds.items():
            acc.setdefault(pn, []).append((c, sel, y[sel], p[sel], noise[sel], cnt[sel], pc[sel]))
    for pn, parts in acc.items():
        allp = np.concatenate([a[3] for a in parts]); edges = np.quantile(allp, np.arange(1, 10) / 10)
        for c, sel, yy, pp, nz, cc, pc in parts:
            dec = np.searchsorted(edges, pp)
            for name, arr in PART[c].items():
                nk = int(arr.max()) + 1 if name != "region4" else 4
                nk = {"region4": 4, "gc3": 3, "rep3": 3}[name]
                k = dec * nk + arr[sel]; r = yy - pp
                a = np.stack([np.bincount(k, w, minlength=10 * nk) for w in (None, r, r * r, nz, cc, pc)], -1).reshape(10, nk, 6)
                key = f"{i}|{pn}|{name}"
                out[key] = out[key] + a if key in out else a
    return out


if __name__ == "__main__":
    setup()
    T = [i for i in VAL if i in ladder.targets()]
    res = {}
    with Pool(g3.NCPU) as p:
        for o in p.imap_unordered(one, T):
            res.update(o)
    np.savez_compressed(g3.OUT / f"strat2_{TAG}.npz", **res)
    print("DONE", len(res))
