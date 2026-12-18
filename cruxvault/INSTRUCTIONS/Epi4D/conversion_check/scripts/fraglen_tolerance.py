"""Tolerated fragment-length error of the conversion (FRAGLEN.md section 4).

For each ChIP-seq experiment whose recipe d (d_assay) differs from the reference d (d_ref), compare the rows
t2_localp1_assay and t2_localp1_oracle (track 2: the reference reads through the recipe, no depth scaling),
and the same for t3_localp1_*@mm. A wrong d scales the extended mass by about m = d_assay / d_ref, so
nMSE(assay) ~ nMSE(oracle) + Q (m - 1)^2, with Q fitted per experiment from the two rows (m = measured peak
mass ratio, assay over oracle). The pass rule (nMSE <= floor; background variance/mean ratio in [0.8, 1.4])
then gives the largest |m - 1| that still passes:
  nMSE limit: sqrt((floor - nMSE_oracle) / Q);   variance/mean limit: m >= 0.8 / bg_oracle and m <= 1.4 / bg_oracle.

usage: fraglen_tolerance.py OUT.tsv     (reads results/metrics_genome.tsv, metrics_heldout*.tsv)
"""
import os, sys
import numpy as np
import pandas as pd

H = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
rows = []
for f in ("metrics_genome.tsv", "metrics_heldout.tsv", "metrics_heldout_caonly.tsv"):
    t = pd.read_csv(os.path.join(H, f), sep="\t")
    for srx, g in t.groupby("srx"):
        g = g.set_index("track")
        if "t2_localp1_oracle" not in g.index or g.cls.iloc[0] in ("atac", "dnase"):
            continue
        fl = g.loc["floor_h1x2", "nmse_peak"]
        a, o = g.loc["t2_localp1_assay"], g.loc["t2_localp1_oracle"]
        a3, o3 = g.loc["t3_localp1_assay@mm"], g.loc["t3_localp1_oracle@mm"]
        r = a.d_assay / a.d_ref
        m = a.mass_ratio_peak / o.mass_ratio_peak
        Q = (a.nmse_peak - o.nmse_peak) / (m - 1) ** 2 if abs(m - 1) > 0.01 else np.nan
        tol_n = np.sqrt(max(fl - o.nmse_peak, 0) / Q) if Q == Q and Q > 0 else np.nan
        rows.append(dict(srx=srx, assay=a.assay, layout=a.layout, source=f, d_ref=a.d_ref, d_assay=a.d_assay,
                         d_ratio=round(r, 4), t2_mass_ratio=round(m, 4), floor=fl, t2_nmse_oracle=o.nmse_peak,
                         t2_nmse_assay=a.nmse_peak, t2_bg_oracle=o.bg_varmean_ratio, t2_bg_assay=a.bg_varmean_ratio,
                         Q=round(Q, 3) if Q == Q else np.nan, tol_nmse=round(tol_n, 4) if tol_n == tol_n else np.nan,
                         tol_bg_low=round(1 - 0.8 / o.bg_varmean_ratio, 4), tol_bg_high=round(1.4 / o.bg_varmean_ratio - 1, 4),
                         t3mm_nmse_oracle=o3.nmse_peak, t3mm_nmse_assay=a3.nmse_peak,
                         t3mm_bg_oracle=o3.bg_varmean_ratio, t3mm_bg_assay=a3.bg_varmean_ratio))
O = pd.DataFrame(rows)
O["tol_low"] = O[["tol_nmse", "tol_bg_low"]].min(axis=1)     # d too short: limited by nMSE and the 0.8 bound
O["tol_high"] = O[["tol_nmse", "tol_bg_high"]].min(axis=1)   # d too long: nMSE and the 1.4 bound
O.to_csv(sys.argv[1], sep="\t", index=False)
print(O[["srx", "assay", "layout", "d_ref", "d_assay", "d_ratio", "t2_mass_ratio", "floor", "t2_nmse_oracle",
         "t2_nmse_assay", "Q", "tol_nmse", "tol_bg_low", "tol_bg_high", "t3mm_nmse_oracle", "t3mm_nmse_assay"]].to_string())
