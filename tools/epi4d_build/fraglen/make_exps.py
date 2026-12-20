"""Step F2 input: the ChIP experiments that need a fragment length d (BUILD_PLAN.md section 2, row F2).

Kept rows of R6 (kept == 1), minus ATAC-seq, DNase-seq and input controls (a control takes the d of its ChIP
experiment), minus the 6 tracks of strongly variable read length (DECISIONS.md agent row al: variable read
length in ENA and mean mate length more than 5% off the listed length, conversion_check/results/
fresh2_kept_readlength.tsv). Layout and read length from the survey (as fresh2_ena_meta.py).
cls: histone when the target starts with H2, H3 or H4 (METHODS.md section 3, step 7), else tf.

usage: make_exps.py R6.tsv.gz SURVEY.tsv.gz KEPT_READLENGTH.tsv OUT.tsv
"""
import sys
import pandas as pd

r6, survey, rl, out = sys.argv[1:5]
R = pd.read_csv(r6, sep="\t")
R = R[(R.kept == 1) & ~R.assay.isin(["ATAC-seq", "DNase-seq", "control"])]
n0 = len(R)
g = pd.read_csv(rl, sep="\t")
dev = (g.mean_mate_length / g.read_length_ca - 1).abs()
drop = set(g.experiment_accession[(g.variable_read_length == 1) & (dev > 0.05)])
R = R[~R.exp_id.isin(drop)]
S = pd.read_csv(survey, sep="\t", usecols=["source", "exp_id", "layout", "read_length"])
S = S[S.source == "ChIP-Atlas"].drop_duplicates("exp_id")
E = R.merge(S[["exp_id", "layout", "read_length"]], on="exp_id", how="left")
E["cls"] = ["histone" if a[:2] in ("H2", "H3", "H4") else "tf" for a in E.assay]
E = E.rename(columns={"exp_id": "srx"})[["srx", "assay", "cls", "layout", "read_length"]]
print(f"kept ChIP (no ATAC/DNase/control): {n0}; dropped variable-length: {sorted(drop & set(R.exp_id) | (drop))}; "
      f"left: {len(E)}; no layout: {int(E.layout.isna().sum())}; no read length: {int(E.read_length.isna().sum())}")
E.to_csv(out, sep="\t", index=False)
