import csv, h5py, numpy as np, sys
T = "/project/def-maxwl/mforooz/ONION/tables/eic_v1_3/"
rows = {r["measurement_id"]: r for r in csv.DictReader(open(T + "measurements.tsv"), delimiter="\t")}
ext = {r["measurement_id"]: r["extsize"] for r in csv.DictReader(open(T + "ext.tsv"), delimiter="\t")}
G = 2.7e9
ids = ["ENCSR539TKY.pooled.uniform.base", "ENCSR955IXZ.pooled.uniform.base", "ENCSR499RMZ.pooled.uniform.base",
       "ENCSR976JHS.pooled.uniform.base", "ENCSR474VGQ.pooled.uniform.base", "ENCSR720GSE.pooled.uniform.base",
       "ENCSR011CSR.pooled.uniform.base", "ENCSR000EVZ.pooled.uniform.base", "ENCSR813CKU.pooled.uniform.base",
       "ENCSR000EMI.pooled.uniform.base", "ENCSR799SRL.pooled.uniform.base", "ENCSR000DQM.pooled.uniform.base"]
print("id assay run depth frags ext dtype mean max p99.9 p99.99 coremean_if_pileup sum_over_Tfrac frac_int frac_gt_1.8d")
for m in ids:
    r = rows[m]
    with h5py.File(r["counts_path"][3:], "r") as f:
        x = f["chr8"][:].astype(float); dt = f["chr8"].dtype; keys = list(f.keys())[:3]; at = dict(f.attrs)
    Tn = float(r["depth_reads"]); d = float(ext.get(m) or 150)
    print(m, r["assay"], r["run_type"], Tn, r["depth_fragments"], ext.get(m), dt, "%.4f %.0f %.1f %.1f" % (x.mean(), x.max(), np.quantile(x, .999), np.quantile(x, .9999)),
          "%.3f" % (x.mean() * G / (Tn * d)), "%.3f" % (x.sum() / (Tn * 145.1e6 / 3.1e9)), "%.3f" % np.mean(x == np.round(x)), "%.2e" % np.mean(x > 1.8 * d), at if m == ids[0] else "")
