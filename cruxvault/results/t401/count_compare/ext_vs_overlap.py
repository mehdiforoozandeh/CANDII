"""Compare eic_v1_2 (overlap) vs eic_v1_3 (ENCODE extension) counts on chr19, one base view per assay."""
import csv, json, sys
import h5py, numpy as np
T = "/project/def-maxwl/mforooz/ONION/tables"
OUT = sys.argv[1]
CHR = "chr19"
WANT = ["DNase-seq", "ATAC-seq", "H3K4me3", "H3K27ac", "H3K4me1", "H3K36me3", "H3K27me3", "H3K9me3", "chipseq-control"]
def rows(v):
    with open(f"{T}/{v}/measurements.tsv") as f:
        return {r["measurement_id"]: r for r in csv.DictReader(f, delimiter="\t")}
r2, r3 = rows("eic_v1_2"), rows("eic_v1_3")
ext = {r["measurement_id"]: r for r in csv.DictReader(open(f"{T}/eic_v1_3/ext.tsv"), delimiter="\t")}
pick = {}
for mid, r in sorted(r3.items()):
    if r["assay"] in WANT and r["assay"] not in pick and mid.endswith(".pooled.uniform.base") and r["read_length"]:
        pick[r["assay"]] = mid
for mid, r in sorted(r3.items()):  # fall back to any base view
    if r["assay"] in WANT and r["assay"] not in pick and mid.endswith(".uniform.base"):
        pick[r["assay"]] = mid
rng = np.random.default_rng(0)
q = np.linspace(0, 1, 2001)
res, arrs = {}, {}
for a in WANT:
    if a not in pick: continue
    mid = pick[a]
    def load(rr):
        with h5py.File(rr[mid]["counts_path"][3:], "r") as f:
            return f[CHR][:].astype(np.float64).ravel()
    o, e = load(r2), load(r3)
    n = min(len(o), len(e)); o, e = o[:n], e[:n]
    keep = (o > 0) | (e > 0)
    idx = rng.choice(np.flatnonzero(keep), size=min(40000, keep.sum()), replace=False)
    sm = np.convolve(e, np.ones(40) / 40, "same")
    c = int(np.argmax(sm)); lo = max(0, c - 200)
    def ac(x):
        x = x - x.mean(); return float((x[1:] * x[:-1]).sum() / (x * x).sum())
    res[a] = dict(mid=mid, read_length=r3[mid]["read_length"], run_type=r3[mid]["run_type"],
                  extsize=ext.get(mid, {}).get("extsize"), depth_reads=r3[mid]["depth_reads"],
                  sum_old=float(o.sum()), sum_new=float(e.sum()), zero_old=float((o == 0).mean()),
                  zero_new=float((e == 0).mean()), mean_old=float(o.mean()), mean_new=float(e.mean()),
                  ac1_old=ac(o), ac1_new=ac(e), pearson=float(np.corrcoef(o, e)[0, 1]),
                  spearman_nz=None, win_start_bin=lo)
    arrs[f"{a}|q_old"] = np.quantile(o, q); arrs[f"{a}|q_new"] = np.quantile(e, q)
    arrs[f"{a}|sc_old"] = o[idx]; arrs[f"{a}|sc_new"] = e[idx]
    arrs[f"{a}|win_old"] = o[lo:lo + 400]; arrs[f"{a}|win_new"] = e[lo:lo + 400]
    print(a, mid, res[a]["sum_new"] / res[a]["sum_old"], flush=True)
np.savez_compressed(f"{OUT}/ext_vs_overlap.npz", **arrs)
json.dump(res, open(f"{OUT}/ext_vs_overlap.json", "w"), indent=1)
