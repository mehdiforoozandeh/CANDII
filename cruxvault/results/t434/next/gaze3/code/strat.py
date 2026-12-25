"""gaze3 questions 2 and 4: residuals of three predictors by annotation class.

    python strat.py chr1,chr8,chr21 [tag]

Per target (45 validation tracks + the training ladder targets), per lens and class, sums over
valid bins of: n, truth, prediction, residual, residual^2, noise (validation targets: the squared
difference of the two read halves, scaled to the pooled track, /4). Predictors: "xmean" (the
cross-cell mean of the assay), "ladder" (the linear baseline) on all valid bins; "model" (the
pilot model, mean of the seeds present) on its random windows of chr8 and chr21 (or chr10, chr19),
with "ladder_w" and "xmean_w" on the same windows. Everything in arcsinh(count / track mean).
Output out/strat_<tag>/<row>.npz and labels.json.
"""
import json, sys, time
from multiprocessing import Pool
import numpy as np
import g3, lens, ladder

CHROMS = sys.argv[1].split(","); TAG = sys.argv[2] if len(sys.argv) > 2 else "disc"
IDX = g3.index(); META = g3.meta(); MEANS = META["means"]; VAL = META["val_rows"]
O = g3.OUT / f"strat_{TAG}"
LZ = {}


def model_pred(i, chrom):
    r = IDX[i]; mus = []
    for seed in ("seed0", "seed1"):
        f = g3.PRED / seed / f"{r['eic_track']}.{chrom}.npz"
        if f.exists():
            mus.append(np.load(f)["mu"])
    if not mus:
        return None
    w = json.loads((g3.PRED / "seed0" / "windows.json").read_text())
    L = w["L"]; st = np.array(w["wins"][chrom])
    pos = (st[:, None] + np.arange(L)[None]).ravel()
    return pos, np.mean(mus, 0).ravel(), len(mus)


def one(i):
    t0 = time.time(); r = IDX[i]; res = {}
    for c in CHROMS:
        v = np.load(g3.CACHE / c / "valid.npy")
        y = g3.tr(g3.mat("base", c)[i], MEANS[i])
        lad = np.load(g3.CACHE / c / "lad" / f"{i}.npy").astype(np.float32)
        own = y if r["in_eic"] == "train" else 0.0
        xm = (np.load(g3.CACHE / c / f"xsum_{r['assay']}.npy") - own) / (ladder.NA[r["assay"]] - (r["in_eic"] == "train"))
        noise = None
        if i in VAL:
            p1 = np.asarray(g3.mat("valpr1", c)[VAL.index(i)], np.float32); p2 = np.asarray(g3.mat("base", c)[i], np.float32) - p1
            noise = (g3.tr(2 * p1, MEANS[i]) - g3.tr(2 * np.maximum(p2, 0), MEANS[i])) ** 2 / 4
        preds = {"xmean": (None, xm), "ladder": (None, lad)}
        mp = model_pred(i, c) if c != "chr1" else None
        if mp is not None:
            pos, mu, ns = mp
            preds["model"] = (pos, np.arcsinh(mu / np.float32(MEANS[i])))
            preds["ladder_w"] = (pos, lad[pos]); preds["xmean_w"] = (pos, xm[pos])
        for pname, (pos, p) in preds.items():
            if pos is None:
                sel = np.flatnonzero(v); yy = y[sel]; pp = p[sel]
            else:
                ok = v[pos]; sel = pos[ok]; yy = y[sel]; pp = p[ok]
            rr = yy - pp
            nz = noise[sel] if noise is not None else None
            for lname, (cls, labels) in LZ[c].items():
                if labels is None:
                    continue
                k = cls[sel]; n = len(labels)
                a = np.stack([np.bincount(k, minlength=n), np.bincount(k, yy, n), np.bincount(k, pp, n), np.bincount(k, rr, n),
                              np.bincount(k, rr * rr, n), np.bincount(k, nz, n) if nz is not None else np.full(n, np.nan)])
                key = f"{pname}|{lname}"
                res[key] = res[key] + a if key in res else a
    np.savez(O / f"{i}.npz", **res)
    return i, time.time() - t0


if __name__ == "__main__":
    O.mkdir(parents=True, exist_ok=True)
    for c in CHROMS:
        LZ[c] = lens.lenses(c)
    (O / "labels.json").write_text(json.dumps({k: v[1] for k, v in LZ[CHROMS[0]].items() if v[1] is not None}))
    T = ladder.targets()
    with Pool(g3.NCPU) as p:
        for i, s in p.imap_unordered(one, T):
            print(i, IDX[i]["eic_track"], int(s), flush=True)
    print("DONE")
