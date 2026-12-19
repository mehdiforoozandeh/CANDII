"""Mate fix, step 4: the source-detection test before and after the fix (MATEFIX.md section 5).

usage: matefix_srcdet_compare.py OLD_DIR NEW_DIR OUT_PREFIX

OLD_DIR and NEW_DIR hold the outputs of srcdet_classify.py (srcdet_auc_lopo.tsv, srcdet_chrom_auc.tsv,
srcdet_effect_pairs.tsv). Writes OUT_PREFIX_auc.tsv: the median leave-one-pair-out AUC of the main pairs per layout,
comparison, window size and method (normalized features, stratum all), before and after; OUT_PREFIX_chrom.tsv: the
whole-chromosome AUC per layout; OUT_PREFIX_shares.tsv: the mean odd share and zero share of the converted track and
of the reference (main comparison, 25 kb and 2.5 kb windows, all windows), per layout, before and after;
OUT_PREFIX_fresh3.tsv: the AUC of the pairs of group fresh3 (classifier trained on all main pairs).
Second method: medians are also computed by hand from the per-pair rows with the standard library (column check).
"""
import statistics
import sys

import pandas as pd

old, new, pre = sys.argv[1:4]


def auc_table(d):
    L = pd.read_csv(f"{d}/srcdet_auc_lopo.tsv", sep="\t")
    L = L[(L.group == "main") & (L.fset == "norm") & (L.stratum == "all")]
    return L


rows = []
for tag, d in (("before", old), ("after", new)):
    L = auc_table(d)
    for (W, comp, meth, lay), g in L.groupby(["W", "comparison", "method", "layout"]):
        rows.append(dict(W=W, comparison=comp, method=meth, layout=lay, when=tag, n=len(g), auc_median=g.auc.median(),
                         auc_median_check=statistics.median(list(g.auc))))
A = pd.DataFrame(rows)
A = A.pivot_table(index=["comparison", "method", "layout", "W"], columns="when", values=["auc_median", "n"]).reset_index()
A.columns = ["_".join(str(x) for x in c if x != "") for c in A.columns]
A.to_csv(f"{pre}_auc.tsv", sep="\t", index=False, float_format="%.4f")
pd.set_option("display.width", 220)
print(A.round(3).to_string())

rows = []
for tag, d in (("before", old), ("after", new)):
    C = pd.read_csv(f"{d}/srcdet_chrom_auc.tsv", sep="\t")
    lay = pd.read_csv(f"{d}/srcdet_auc_lopo.tsv", sep="\t")[["srx", "layout"]].drop_duplicates().set_index("srx").layout
    C = C[(C.group == "main") & (C.fset == "norm")].copy(); C["layout"] = C.srx.map(lay)
    for (comp, l), g in C.groupby(["comparison", "layout"]):
        rows.append(dict(comparison=comp, layout=l, when=tag, n=len(g), auc_median=g.auc.median()))
Ch = pd.DataFrame(rows).pivot_table(index=["comparison", "layout"], columns="when", values="auc_median").reset_index()
Ch.to_csv(f"{pre}_chrom.tsv", sep="\t", index=False, float_format="%.4f")
print(Ch.round(3).to_string())

rows = []
for tag, d in (("before", old), ("after", new)):
    E = pd.read_csv(f"{d}/srcdet_effect_pairs.tsv", sep="\t")
    lay = pd.read_csv(f"{d}/srcdet_auc_lopo.tsv", sep="\t")[["srx", "layout"]].drop_duplicates().set_index("srx").layout
    E = E[(E.group == "main") & (E.comparison == "main") & (E.stratum == "all") & E.feature.isin(["odd", "zero"])].copy()
    E["layout"] = E.srx.map(lay)
    for (W, f, l), g in E.groupby(["W", "feature", "layout"]):
        rows.append(dict(W=W, feature=f, layout=l, when=tag, n=len(g), converted=g.mean_label1.mean(),
                         reference=g.mean_label0.mean(), pairs_converted_higher=int((g.mean_label1 > g.mean_label0).sum())))
S = pd.DataFrame(rows)
S.to_csv(f"{pre}_shares.tsv", sep="\t", index=False, float_format="%.4f")
print(S.round(3).to_string())

L = pd.read_csv(f"{new}/srcdet_auc_lopo.tsv", sep="\t")
F = L[(L.group == "fresh3") & (L.fset == "norm") & (L.stratum == "all")]
F = F.pivot_table(index=["srx", "assay", "layout", "comparison", "method"], columns="W", values="auc").reset_index()
F.to_csv(f"{pre}_fresh3.tsv", sep="\t", index=False, float_format="%.4f")
print(F.round(3).to_string())
