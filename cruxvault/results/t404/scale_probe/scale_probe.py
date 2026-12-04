"""t404 scale probe: blind floor entry vs the 2019 original truth (MOESM2, Max's pe cache) and
vs Jacob's SE truth (Max's se cache), per experiment, on a set of chromosomes. Read only.
Out: one TSV row per (experiment, truth)."""
import sys, os, numpy as np

RAW = "/scratch/mforooz/t399/entry/blind_floor/raw/{e}/{e}.npy"
TRUTH = {"pe": "/scratch/maxwl/epi_imputation/s04/cache/pe/truth/{e}/{c}.npy",
         "se": "/scratch/maxwl/epi_imputation/s04/cache/se/truth/{e}/{c}.npy"}
chroms = sys.argv[2].split(",")
exps = sorted(os.listdir("/scratch/maxwl/epi_imputation/s04/cache/pe/truth"))
out = open(sys.argv[1], "w")
cols = ["exp", "truth", "n", "nmse", "pearson", "mean_truth", "mean_floor", "ratio_mean",
        "slope0", "q99_truth", "q99_floor", "q999_truth", "q999_floor", "med_ratio_t_gt5"]
out.write("\t".join(cols) + "\n")
for e in exps:
    try:
        raw = np.load(RAW.format(e=e), allow_pickle=True).item()
    except Exception as ex:
        print(e, "no raw", ex, flush=True); continue
    for tname, tpat in TRUTH.items():
        xs, ys = [], []
        for c in chroms:
            p = tpat.format(e=e, c=c)
            if not os.path.exists(p):
                continue
            t = np.load(p).astype(np.float64)
            f = raw[c].astype(np.float64)
            n = min(len(t), len(f))
            t, f = t[:n], f[:n]
            ok = np.isfinite(t) & np.isfinite(f)
            xs.append(f[ok]); ys.append(t[ok])
        if not xs:
            continue
        f = np.concatenate(xs); t = np.concatenate(ys)
        m = t > 5
        row = [e, tname, len(t), np.mean((f - t) ** 2) / np.var(t), np.corrcoef(f, t)[0, 1],
               t.mean(), f.mean(), t.mean() / f.mean(), (f * t).sum() / (f * f).sum(),
               np.quantile(t, .99), np.quantile(f, .99), np.quantile(t, .999), np.quantile(f, .999),
               np.median(t[m] / np.maximum(f[m], 1e-6)) if m.any() else np.nan]
        out.write("\t".join(str(x) if isinstance(x, (str, int)) else f"{x:.6g}" for x in row) + "\n")
        out.flush()
        print(e, tname, "done", flush=True)
