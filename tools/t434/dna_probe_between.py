# between-model reading of the probe's unperturbed rows: DNA model minus equal-parameter no-DNA model
import json, sys, numpy as np
a, b, seeds = sys.argv[1], sys.argv[2], sys.argv[3].split(",")
def load(t):
    out = {}
    for s in seeds:
        for r in json.load(open(f"probe/{t}_s{s}.json"))["rows"]:
            if r["pert"] != "ref": continue
            g = np.array(r["gc"], float)  # per GC class: bins, observed sum, predicted sum
            v = dict(nll=r["nll"], corr25=r["corr25"], corr1k=r["corr1k"], mse_asinh=r["mse_asinh"],
                     mse_asinh_peak=r["mse_asinh_peak"],
                     gc_tilt=np.log((g[2, 2] / g[2, 1]) / (g[0, 2] / g[0, 1])) if g[:, 1:].min() > 0 else np.nan)
            out[(r["cond"], r["track"], s)] = v
    return out
A, B = load(a), load(b); res = {}
for cond in ("full", "thin3", "none"):
    tr = sorted({k[1] for k in A if k[0] == cond}); line = []
    for m in ("nll", "corr25", "corr1k", "mse_asinh", "mse_asinh_peak", "gc_tilt"):
        d = np.array([[A[(cond, t, s)][m] - B[(cond, t, s)][m] for s in seeds] for t in tr])
        if m == "gc_tilt":
            d = np.array([[abs(A[(cond, t, s)][m]) - abs(B[(cond, t, s)][m]) for s in seeds] for t in tr])
        d = d[~np.isnan(d).any(1)]
        se = max(d.mean(1).std(ddof=1) / np.sqrt(len(d)), d.mean(0).std(ddof=1) / np.sqrt(d.shape[1]))
        line.append(f"{m} {d.mean():+.4f} ({2*se:.4f})"); res[f"{cond}/{m}"] = [float(d.mean()), float(se)]
    print(cond, f"n={len(tr)}", "; ".join(line))
json.dump(res, open(f"read/probe_between_{a}_minus_{b}.json", "w"), indent=1)
