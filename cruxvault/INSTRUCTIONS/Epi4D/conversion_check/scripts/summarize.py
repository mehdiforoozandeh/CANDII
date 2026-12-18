"""Collect per-pair metric tables into (1) one long table and (2) the variant comparison table.

usage: summarize.py OUT_DIR TAG RESULTS_DIR
  RESULTS_DIR/metrics_<TAG>.tsv     every pair x track row, plus decoder and depth facts from the JSON
  RESULTS_DIR/variants_<TAG>.tsv    per track kind (variant x d kind x scaling): the median over pairs of
                                    each metric, and the count of pairs where the metric is inside the
                                    proposed rule band (VISION section 7), as measurements only
"""
import glob, json, os, sys
import pandas as pd

out, tag, res = sys.argv[1:4]
rows = []
for f in sorted(glob.glob(f"{out}/*.{tag}.metrics.tsv")):
    m = json.load(open(f.replace(".metrics.tsv", ".json")))
    d = pd.read_csv(f, sep="\t")
    ch = m["chroms"].values()
    tot = lambda k, s: sum(c[k][s] for c in ch)  # noqa: E731
    d["cls"] = m["cls"]; d["N_ref"] = m["N_ref"]; d["N_ca"] = round(m["N_ca"]); d["L_ref"] = m["L_ref_modal_span"]
    d["L_ca"] = m["L_ca_fit"]; d["d_ref"] = m.get("d_ref", m.get("xcor_d")); d["d_assay"] = m.get("d_assay")
    d["d_est_t3"] = m["d_est"]["t3"]
    d["t3_integer_share_min"] = min(c["t3_integer_share"] for c in ch)
    d["t2_share_corrected"] = tot("t2_decoder", "cancelled") / max(tot("t2_decoder", "reads"), 1)
    d["t3_share_corrected"] = tot("t3_decoder", "cancelled") / max(tot("t3_decoder", "reads"), 1)
    d["t3_rebuilt_equal_min"] = min(c["t3_decoder"]["share_bases_rebuilt_equal"] for c in ch)
    d["t2_rebuilt_equal_min"] = min(c["t2_decoder"]["share_bases_rebuilt_equal"] for c in ch)
    d["ref_share_off_modal_span"] = m["ref_share_off_modal_span"]
    d["t3_reads_over_ref_reads"] = sum(c["t3_decoder"]["reads"] for c in ch) / sum(c["ref_reads"] for c in ch)
    d["L_t2"] = m.get("L_t2_decoder", m["L_ref_modal_span"])      # FRESH2.md: the track 2 decoder span
    d["t2_reads_over_ref_reads"] = sum(c["t2_decoder"]["reads"] for c in ch) / sum(c["ref_reads"] for c in ch)
    d["seconds_total"] = m["timing"]["total"]
    rows.append(d)
D = pd.concat(rows, ignore_index=True)
os.makedirs(res, exist_ok=True)
D.to_csv(f"{res}/metrics_{tag}.tsv", sep="\t", index=False, float_format="%.4g")

band = {"mass_ratio_peak": (0.95, 1.05), "mass_ratio_background": (0.95, 1.05), "summit_ratio_median": (0.85, 1.15),
        "bg_varmean_ratio": (0.9, 1.1), "pval_pearson": (0.95, 9), "pval_f1": (0.85, 9)}
fl = D[D.track == "floor_h1x2"].set_index("srx")
D["nmse_over_floor"] = D.nmse_peak / D.srx.map(fl.nmse_peak)
D["kind"] = D.track.str.replace(r"^(t[23])_", r"\1|", regex=True)
D["group"] = D.cls.map(lambda c: "cut" if c in ("atac", "dnase") else "chip")
agg = []
for (grp, kind), g in D[D.track != "floor_h1x2"].groupby(["group", "kind"]):
    r = dict(group=grp, track_kind=kind, pairs=len(g), nmse_over_floor_median=g.nmse_over_floor.median(),
             pairs_nmse_le_2x_floor=int((g.nmse_over_floor <= 2).sum()))
    for k, (lo, hi) in band.items():
        r[f"{k}_median"] = g[k].median(); r[f"{k}_in_band"] = int(g[k].between(lo, hi).sum())
    r["pearson_median"] = g.pearson.median(); r["spearman_median"] = g.spearman.median()
    agg.append(r)
A = pd.DataFrame(agg).sort_values(["group", "nmse_over_floor_median"])
A.to_csv(f"{res}/variants_{tag}.tsv", sep="\t", index=False, float_format="%.3g")
print(A.to_string())
