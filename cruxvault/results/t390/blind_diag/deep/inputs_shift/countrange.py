"""Count range of training tracks vs blind observed targets, chr21 (needs h5py).
python countrange.py <train tables> <cov_blind.tsv> <out json>"""
import csv, json, sys, random
import numpy as np, h5py
tables, cov_tsv, out = sys.argv[1:4]
rows = [r for r in csv.DictReader(open(f"{tables}/measurements.tsv"), delimiter="\t")
        if r["in_eic"] == "train" and r["measurement_id"].endswith(".pooled.uniform.base")]
A = ["H3K4me3", "H3K27ac", "H3K4me1", "H3K36me3", "H3K27me3", "H3K9me3", "DNase-seq"]
random.seed(0)
res = {"train": [], "blind": []}
def q(p):
    with h5py.File(p) as f:
        x = f["chr21"][()].astype(np.float64)
    return {"q999": float(np.quantile(x, .999)), "q9999": float(np.quantile(x, .9999)), "max": float(x.max()), "mean": float(x.mean())}
for a in A:
    rr = [r for r in rows if r["assay"] == a]
    for r in random.sample(rr, min(8, len(rr))):
        d = q(r["counts_path"].split("h5:", 1)[1])
        d.update({k: r[k] for k in ("measurement_id", "assay", "run_type", "read_length", "depth_reads")})
        res["train"].append(d); print(d, flush=True)
for r in csv.DictReader(open(cov_tsv), delimiter="\t"):
    d = q(r["observed_counts"]); d.update({"track": r["track"], "assay_class": r["assay_class"], "depth_reads": r["depth_reads"], "read_length": r["read_length"]})
    res["blind"].append(d); print(d, flush=True)
json.dump(res, open(out, "w"), indent=1)
