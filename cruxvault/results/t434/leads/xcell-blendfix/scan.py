"""Per-chromosome mean core (pileup x G / (T d)) of every pooled base training count track: finds empty chromosomes."""
import csv, h5py, numpy as np
T = "/project/def-maxwl/mforooz/ONION/tables/eic_v1_3/"
rows = [r for r in csv.DictReader(open(T + "measurements.tsv"), delimiter="\t")
        if r["in_eic"] == "train" and r["unit"] == "pooled" and not r["arm_knob"] and r["counts_path"].startswith("h5:")]
ext = {r["measurement_id"]: r["extsize"] for r in csv.DictReader(open(T + "ext.tsv"), delimiter="\t")}
CH = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
print("\t".join(["measurement_id", "assay", "cell", "layer", "run_type", "depth_reads", "ext", "mean_all", "min_chrom", "min_ratio", "n_chrom_below_0.2"] + CH), flush=True)
for r in rows:
    m = r["measurement_id"]; d = float(ext.get(m) or 150); Tn = float(r["depth_reads"])
    try:
        with h5py.File(r["counts_path"][3:], "r") as f:
            v = [float(f[c][:].mean(dtype=np.float64)) * 2.7e9 / (Tn * d) if c in f else float("nan") for c in CH]
    except Exception as e:
        print(m, "ERROR", repr(e)[:80], sep="\t", flush=True); continue
    a = np.array(v[:22]); mu = float(np.nanmean(a)); i = int(np.nanargmin(a))
    print("\t".join([m, r["assay"], r["cell"], r["layer"], r["run_type"], r["depth_reads"], str(d), f"{mu:.3f}", CH[i], f"{a[i] / mu:.3f}", str(int(np.sum(a < 0.2 * mu)))] + [f"{x:.3f}" for x in v]), flush=True)
