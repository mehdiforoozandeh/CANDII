"""Silent-error checks on blind input tracks and predicted-vs-observed per-chromosome totals.
python trackcheck.py <tables_dir> <blind_inputs.tsv> <cov_blind.tsv> <pred counts dir> <out json>
(needs h5py, numpy)"""
import csv, json, sys, glob, gzip, os
import numpy as np, h5py
tables, inputs_tsv, cov_tsv, pred_dir, out = sys.argv[1:6]
rows = {r["measurement_id"]: r for r in csv.DictReader(open(f"{tables}/measurements.tsv"), delimiter="\t")}
CH = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
res = {"inputs": {}, "dnase_views": {}, "targets": {}}

def path(mid):
    return rows[mid]["counts_path"].split("h5:", 1)[1]

def track_stats(p, depth, rl):
    o = {"path": p}
    with h5py.File(p, "r") as f:
        keys = sorted(f.keys())
        o["keys"] = keys
        o["attrs"] = {k: (v.item() if hasattr(v, "item") else str(v)) for k, v in f.attrs.items()}
        tot = {}
        for c in keys:
            if c in CH + ["chrY"]:
                tot[c] = int(f[c][()].astype(np.int64).sum())
        o["chrom_sum"] = tot
    s = sum(v for c, v in tot.items() if c in CH)
    o["sum_main"] = s
    o["zero_chroms"] = [c for c in CH if tot.get(c, 0) == 0]
    o["missing_chroms"] = [c for c in CH if c not in tot]
    o["bins_per_line"] = s / depth if depth else None
    o["expected_bins_per_line"] = 1 + rl / 25.0 if rl else None
    o["chrX_frac"] = tot.get("chrX", 0) / s if s else None
    o["chrY_frac"] = tot.get("chrY", 0) / s if s else None
    return o

# A. every blind input track (unique)
seen = set()
for r in csv.DictReader(open(inputs_tsv), delimiter="\t"):
    m = r["measurement_id"]
    if m in seen: continue
    seen.add(m)
    try:
        st = track_stats(path(m), float(rows[m]["depth_reads"] or 0), float(rows[m]["read_length"] or 0))
        st.update({k: rows[m][k] for k in ("assay", "cell", "run_type", "read_length", "depth_reads", "depth_fragments")})
        res["inputs"][m] = st
    except Exception as e:
        res["inputs"][m] = {"error": repr(e)}
    print("input", m, res["inputs"][m].get("bins_per_line"), flush=True)

# B. DNase base (PE, new) vs .se view (seen in training) on chr21 and chr9
for e in ("ENCSR620QNS", "ENCSR083STA", "ENCSR620WAR", "ENCSR700ILE"):
    b, s = f"{e}.pooled.uniform.base", f"{e}.pooled.uniform.se"
    o = {}
    for c in ("chr21", "chr9"):
        with h5py.File(path(b)) as fb, h5py.File(path(s)) as fs:
            x = fb[c][()].astype(np.float64); y = fs[c][()].astype(np.float64)
        o[c] = {"sum_base": x.sum(), "sum_se": y.sum(), "ratio": x.sum() / max(y.sum(), 1),
                "pearson": float(np.corrcoef(x, y)[0, 1]),
                "pearson_log1p": float(np.corrcoef(np.log1p(x), np.log1p(y))[0, 1]),
                "frac_zero_base": float((x == 0).mean()), "frac_zero_se": float((y == 0).mean())}
    o["depth_base"] = rows[b]["depth_reads"]; o["depth_se"] = rows[s]["depth_reads"]
    # first tagAlign lines, if the work file still exists
    tas = sorted(glob.glob(f"/scratch/mforooz/onion/work/{e}/br1.uniform/base/pr1.tagAlign.gz"))
    if tas:
        with gzip.open(tas[0], "rt") as fh:
            o["tagalign_head"] = [next(fh).rstrip("\n") for _ in range(6)]
    res["dnase_views"][e] = o
    print("dnase", e, o["chr21"]["ratio"], o["chr21"]["pearson"], flush=True)

# C. predicted mu vs observed per chromosome for selected targets
cov = {r["track"]: r for r in csv.DictReader(open(cov_tsv), delimiter="\t")}
SEL = ["C05M17", "C05M29", "C06M17", "C07M20", "C12M01", "C19M22", "C19M29", "C22M16",
       "C28M29", "C31M16", "C38M22", "C39M20", "C40M17", "C51M18"]
for t in SEL:
    pf = f"{pred_dir}/{t}.h5"
    if not os.path.exists(pf) or t not in cov:
        res["targets"][t] = {"error": "missing"}; continue
    obs = cov[t]["observed_counts"]
    o = {"depth_reads": cov[t]["depth_reads"], "read_length": cov[t]["read_length"], "per_chrom": {}}
    with h5py.File(pf) as fp, h5py.File(obs) as fo:
        for c in CH:
            mu = fp["mu"][c][()].astype(np.float64)
            y = fo[c][()].astype(np.float64)
            n = min(len(mu), len(y))
            mu, y = mu[:n], y[:n]
            d = {"len_mu": int(len(fp["mu"][c])), "len_obs": int(len(fo[c])),
                 "sum_mu": mu.sum(), "sum_obs": y.sum(), "ratio": mu.sum() / max(y.sum(), 1),
                 "max_mu": float(mu.max()), "q999_mu": float(np.quantile(mu, 0.999)),
                 "q999_obs": float(np.quantile(y, 0.999)), "max_obs": float(y.max()),
                 "n_mu_f16max": int((mu >= 65504).sum())}
            if c in ("chr1", "chr9", "chr21", "chrX"):
                d["pearson"] = float(np.corrcoef(mu, y)[0, 1])
                d["pearson_log1p"] = float(np.corrcoef(np.log1p(mu), np.log1p(y))[0, 1])
            o["per_chrom"][c] = d
    S = lambda k: sum(v[k] for v in o["per_chrom"].values())
    o["genome_ratio"] = S("sum_mu") / S("sum_obs")
    rs = [v["ratio"] for v in o["per_chrom"].values()]
    o["chrom_ratio_min_max"] = [min(rs), max(rs)]
    o["obs_bins_per_line"] = S("sum_obs") / float(cov[t]["depth_reads"])
    res["targets"][t] = o
    print("target", t, o["genome_ratio"], o["chrom_ratio_min_max"], flush=True)

json.dump(res, open(out, "w"), indent=1, default=float)
