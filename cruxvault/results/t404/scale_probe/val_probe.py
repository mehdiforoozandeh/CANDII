"""t404 validation depth probe (validation truth only; no blind truth).
For each validation experiment: our pipeline's full-depth MACS2 -log10 p track (store signal.h5,
pooled.uniform.base) vs the 2019 validation truth bigWig, on chr19+chr21, 25 bp bin means.
Also the treatment depth (tagAlign lines and lines per fragment) from the store provenance."""
import csv, json, os, sys
import numpy as np, h5py, pyBigWig

EXPS = "/project/def-maxwl/mforooz/EIC_REPRO/refs/EIC_experiments.csv"
TRUTH = "/scratch/maxwl/epi_imputation/data/synapse/validation_data/{}.bigwig"
MEAS = "/scratch/mforooz/onion/measurements/{}.pooled.uniform.base"
CHROMS = ["chr19", "chr21"]
out = open(sys.argv[1], "w")
cols = ["code", "assay", "experiment", "lines", "lines_per_fragment", "n", "nmse", "pearson",
        "mean_truth", "mean_ours", "slope0", "q999_truth", "q999_ours", "med_ratio_t_gt5"]
out.write("\t".join(cols) + "\n")
rows = [r for r in csv.DictReader(open(EXPS)) if r["data_type"] == "validation_data"]
for r in rows:
    code, exp = r["filename"], r["experiment"]
    md = MEAS.format(exp)
    bw = TRUTH.format(code)
    if not (os.path.exists(md + "/signal.h5") and os.path.exists(bw)):
        print(code, exp, "missing", os.path.exists(md + "/signal.h5"), os.path.exists(bw), flush=True)
        continue
    prov = json.load(open(md + "/provenance.json"))
    lines = sum(h.get("n_lines", 0) for h in prov.get("halves", {}).values())
    lpf = prov.get("lines_per_fragment")
    b = pyBigWig.open(bw)
    xs, ys = [], []
    with h5py.File(md + "/signal.h5", "r") as f:
        for c in CHROMS:
            o = f[c][()].astype(np.float64)
            n = len(o)
            t = np.array(b.stats(c, 0, n * 25, type="mean", nBins=n), dtype=np.float64)
            ok = np.isfinite(t) & np.isfinite(o)
            xs.append(o[ok]); ys.append(t[ok])
    o = np.concatenate(xs); t = np.concatenate(ys)
    m = t > 5
    vals = [code, r["mark/assay"], exp, lines, lpf, len(t), np.mean((o - t) ** 2) / np.var(t),
            np.corrcoef(o, t)[0, 1], t.mean(), o.mean(), (o * t).sum() / (o * o).sum(),
            np.quantile(t, .999), np.quantile(o, .999),
            np.median(t[m] / np.maximum(o[m], 1e-6)) if m.any() else np.nan]
    out.write("\t".join(v if isinstance(v, str) else (str(v) if isinstance(v, (int, type(None))) else f"{v:.6g}") for v in vals) + "\n")
    out.flush()
    print(code, "done", flush=True)
