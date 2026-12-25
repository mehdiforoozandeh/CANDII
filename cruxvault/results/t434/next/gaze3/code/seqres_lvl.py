"""gaze3: does sequence predict the pilot model's error beyond its own level-dependent miscalibration?

    python seqres_lvl.py <fit chrom> <test chrom> <tag>          (discovery: chr8 chr21 disc)

On the model's windows, per validation target and per predictor (pilot model seed0; linear baseline):
residual r = t - p in arcsinh(count / mean).  Ridge fits on the fit chromosome, R2 on the test chromosome:
  level      features = p, p^2, p^3 and 10 decile indicators of p     (the predictor's own calibration curve)
  level+seq  the same plus the "seq" feature group of feat.fine
  seq        the "seq" group alone
"gain" = R2(level+seq) - R2(level): what sequence explains of the error after the calibration curve is removed.
Output out/seqres_lvl_<tag>.json.
"""
import json, sys, time
import numpy as np
import g3, feat, ladder

MFIT, MTEST, TAG = sys.argv[1], sys.argv[2], sys.argv[3]
IDX = g3.index(); META = g3.meta(); MEANS = META["means"]
VAL = [i for i in META["val_rows"] if IDX[i]["assay_class"] != "control" and i in ladder.targets()]
w = json.loads((g3.PRED / "seed0" / "windows.json").read_text()); L = w["L"]; t0 = time.time()
S, F = {}, {}
for c in (MFIT, MTEST):
    pos = (np.array(w["wins"][c])[:, None] + np.arange(L)[None]).ravel(); ok = np.load(g3.CACHE / c / "valid.npy")[pos]
    S[c] = (pos, ok); names, grp, X = feat.fine(c, pos[ok]); F[c] = X[:, np.flatnonzero(grp == "seq")]
print("features", F[MFIT].shape, int(time.time() - t0), flush=True)


def lvl(p, edges=None):
    if edges is None:
        edges = np.unique(np.quantile(p, np.linspace(0.1, 0.9, 9)))
    d = np.digitize(p, edges)
    return np.concatenate([np.stack([p, p ** 2, p ** 3], 1), np.eye(len(edges) + 1, dtype=np.float32)[d]], 1), edges


def fitscore(Xf, yf, Xt, yt):
    f = feat.ridge_fit(Xf, yf[:, None]); return float(feat.r2(yt[:, None], f(Xt))[0])


rows = []
for i in VAL:
    tk = IDX[i]["eic_track"]
    if not all((g3.PRED / "seed0" / f"{tk}.{c}.npz").exists() for c in (MFIT, MTEST)):
        continue
    D = {}
    for c in (MFIT, MTEST):
        pos, ok = S[c]; sel = pos[ok]
        t = g3.tr(np.asarray(g3.mat("base", c)[i][sel], np.float32), MEANS[i])
        pm = np.arcsinh(np.load(g3.PRED / "seed0" / f"{tk}.{c}.npz")["mu"].ravel()[ok] / np.float32(MEANS[i])).astype(np.float32)
        pl = np.load(g3.CACHE / c / "lad" / f"{i}.npy", mmap_mode="r")[sel].astype(np.float32)
        D[c] = (t, {"model": pm, "ladder": pl})
    r = {"row": i, "track": tk, "assay": IDX[i]["assay"], "lab": IDX[i]["lab"]}
    for pred in ("model", "ladder"):
        pf, pt = D[MFIT][1][pred], D[MTEST][1][pred]; yf, yt = D[MFIT][0] - pf, D[MTEST][0] - pt
        Lf, e = lvl(pf); Lt, _ = lvl(pt, e)
        a = fitscore(Lf, yf, Lt, yt); b = fitscore(np.concatenate([Lf, F[MFIT]], 1), yf, np.concatenate([Lt, F[MTEST]], 1), yt)
        s = fitscore(F[MFIT], yf, F[MTEST], yt)
        r[pred] = {"level": a, "level+seq": b, "seq": s, "gain": b - a, "mse": float((yt ** 2).mean())}
    rows.append(r)
    print(tk, r["assay"], {p: {k: round(v, 4) for k, v in r[p].items()} for p in ("model", "ladder")}, int(time.time() - t0), flush=True)
    g3.dump(f"seqres_lvl_{TAG}.json", {"rows": rows, "fit": MFIT, "test": MTEST})
print("DONE", time.time() - t0)
