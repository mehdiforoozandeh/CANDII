#!/usr/bin/env python3
"""Issue 72, Average ensemble probe. Mode `stats`: per experiment, sufficient statistics of
[1, C, A] against the truth T on chr9+chr21 (blacklist deleted), where C = miniCANDI's scored
-log10 p track, A = per-bin mean of the assay's reference bigWigs (the Average baseline).
-> <out>/<exp>.npz with XtX (3x3), Xty (3), yty, n, and mean/var of T.
Mode `fit`: per assay, pooled (per-experiment normalised) least squares fit of T ~ a + b1 C + b2 A;
leave-one-experiment-out nMSE of C alone (affine), A alone (affine), and the ensemble.
"""
import argparse, glob, json, sys
from pathlib import Path
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("mode", choices=("stats", "fit"))
ap.add_argument("--code"); ap.add_argument("--exp"); ap.add_argument("--pred")
ap.add_argument("--avg-dir", help="folder of C##M##.bigwig reference tracks for the Average")
ap.add_argument("--avg-cache"); ap.add_argument("--truth-dir"); ap.add_argument("--out", required=True)
ap.add_argument("--chroms", default="chr9,chr21")
a = ap.parse_args()

if a.mode == "stats":
    sys.path.insert(0, f"{a.code}/tools/eic_entry")
    import score_entry as S
    E = S.E
    ch = a.chroms.split(",")
    bl = E.load_blacklist_bins(E.asset_dir())
    m = a.exp[3:]
    cache = Path(a.avg_cache) / f"avg_{m}_{'_'.join(ch)}.npz"
    if cache.exists():
        z = np.load(cache); avg = {c: z[c] for c in ch}
    else:
        srcs = sorted(Path(a.avg_dir).glob(f"C*{m}.bigwig"))
        acc = {c: [] for c in ch}
        for p in srcs:
            y = E.bin_bigwig(p, ch)
            for c in ch:
                acc[c].append(y[c].astype(np.float64))
        L = {c: min(x.shape[0] for x in acc[c]) for c in ch}
        avg = {c: np.mean([x[:L[c]] for x in acc[c]], axis=0) for c in ch}
        cache.parent.mkdir(parents=True, exist_ok=True)
        np.savez(cache, **avg, n_tracks=len(srcs))
    avg = {c: E.apply_blacklist(avg[c].astype(np.float32), bl.get(c)) for c in ch}
    T0 = E.load_prediction(f"{a.truth_dir}/{a.exp}.bigwig", ch, bl)
    C0 = E.load_prediction(a.pred, ch, bl)
    P, T = E.align(C0, T0, ch)
    A, T2 = E.align(avg, T0, ch)
    t = np.concatenate([T[c] for c in ch]).astype(np.float64)
    c_ = np.concatenate([P[c] for c in ch]).astype(np.float64)
    a_ = np.concatenate([A[c] for c in ch]).astype(np.float64)
    k = np.isfinite(t) & np.isfinite(c_) & np.isfinite(a_)
    t, c_, a_ = t[k], c_[k], a_[k]
    X = np.stack([np.ones_like(t), c_, a_], 1)
    Path(a.out).mkdir(parents=True, exist_ok=True)
    np.savez(Path(a.out) / f"{a.exp}.npz", XtX=X.T @ X, Xty=X.T @ t, yty=t @ t, n=len(t),
             tmean=t.mean(), tvar=t.var(), r_c=np.corrcoef(c_, t)[0, 1], r_a=np.corrcoef(a_, t)[0, 1])
    print(a.exp, "done", len(t))
else:
    rows = {Path(p).stem: dict(np.load(p)) for p in glob.glob(f"{a.out}/*.npz")}
    by = {}
    for e in rows:
        by.setdefault(e[3:], []).append(e)
    sets = {"C": [0, 1], "A": [0, 2], "C+A": [0, 1, 2]}
    res = {}
    for m, es in sorted(by.items()):
        def fit(use, cols):
            XtX = sum(rows[e]["XtX"] / rows[e]["n"] for e in use)[np.ix_(cols, cols)]
            Xty = sum(rows[e]["Xty"] / rows[e]["n"] for e in use)[cols]
            return np.linalg.solve(XtX + 1e-9 * np.eye(len(cols)), Xty)
        def nmse(e, cols, b):
            r = rows[e]; XtX = r["XtX"][np.ix_(cols, cols)]; Xty = r["Xty"][cols]
            sse = r["yty"] - 2 * b @ Xty + b @ XtX @ b
            return float(sse / r["n"] / r["tvar"])
        out = {"n_exp": len(es), "full_fit": {k: fit(es, v).tolist() for k, v in sets.items()}}
        if len(es) >= 2:
            for k, v in sets.items():
                out[f"loeo_nmse_{k}"] = [nmse(e, v, fit([x for x in es if x != e], v)) for e in es]
        out["raw_nmse_C"] = [float((rows[e]["yty"] - 2 * rows[e]["Xty"][1] + rows[e]["XtX"][1, 1]) / rows[e]["n"] / rows[e]["tvar"]) for e in es]
        out["raw_nmse_A"] = [float((rows[e]["yty"] - 2 * rows[e]["Xty"][2] + rows[e]["XtX"][2, 2]) / rows[e]["n"] / rows[e]["tvar"]) for e in es]
        out["r_C"] = [float(rows[e]["r_c"]) for e in es]; out["r_A"] = [float(rows[e]["r_a"]) for e in es]
        out["exps"] = es
        res[m] = out
    Path(a.out, "FIT.json").write_text(json.dumps(res, indent=1))
    for m, o in res.items():
        s = f"M{m[1:]} n={o['n_exp']} raw C {np.median(o['raw_nmse_C']):.3f} raw A {np.median(o['raw_nmse_A']):.3f}"
        for k in sets:
            if f"loeo_nmse_{k}" in o:
                s += f" | LOEO {k} {np.median(o[f'loeo_nmse_{k}']):.3f}"
        s += " | coef C+A " + " ".join(f"{x:.3f}" for x in o["full_fit"]["C+A"])
        print(s)
