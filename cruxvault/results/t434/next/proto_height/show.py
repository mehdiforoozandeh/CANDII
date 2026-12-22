"""Print core-statistics rows (rows/cs_*.tsv) compactly. usage: show.py file [source filter]"""
import csv, sys
rows = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
flt = sys.argv[2] if len(sys.argv) > 2 else ""
cols = ["ratio_mean", "ratio_top1", "ratio_top01", "ratio_at_true_top1", "calib_pred_top1",
        "calib_pred_top01", "calib_pred_top10", "r_count", "v_top1", "yv_top1", "v_max", "yv_max",
        "n_size_median", "sig_ratio_mean", "sig_ratio_top1", "nocap_ratio_mean", "nocap_ratio_top1",
        "sig_r", "sig_mse", "nocap_mse"]
print("track assay run role Mtags src | " + " ".join(c.replace("ratio_", "").replace("calib_pred", "cal") for c in cols))
for r in sorted(rows, key=lambda r: (r["assay_class"], r["run_type"], r["assay"], r["track"], r["source"])):
    if flt and r["source"] != flt:
        continue
    def f(c):
        try:
            return f"{float(r[c]):.2f}"
        except (ValueError, KeyError):
            return "-"
    print(r["track"], r["assay"], r["run_type"][:3], r["in_eic"], f"{float(r['tags'])/1e6:.0f}", r["source"], "|",
          " ".join(f(c) for c in cols))
