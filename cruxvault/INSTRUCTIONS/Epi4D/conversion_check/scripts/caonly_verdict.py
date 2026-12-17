"""Verdict table of the ChIP-Atlas-only experiments: the frozen rule of verdict.py, plus alignment facts.

usage: caonly_verdict.py VERDICT_CORE.tsv METRICS.tsv PAIRS.tsv ALN_DIR OUT.tsv
  VERDICT_CORE.tsv  output of `verdict.py metrics_heldout_caonly.tsv VERDICT_CORE.tsv` (rule unchanged)
  ALN_DIR           holds aln_<SRX>.txt written by caonly_align.sbatch (bowtie2 log, record counts, fastp)
Adds per experiment: spots, reads after fastp, bowtie2 overall alignment rate (of the reads after fastp),
records in the final BAM, Picard duplicate share, the ChIP-Atlas recorded % mapped and % duplicates,
the reference fragment length (own cross-correlation) and the recipe fragment length (ENCODE target median).
"""
import os
import re
import sys

import pandas as pd

core, met, pairs, aln, dst = sys.argv[1:6]
V = pd.read_csv(core, sep="\t")
M = pd.read_csv(met, sep="\t").drop_duplicates("srx").set_index("srx")
P = pd.read_csv(pairs, sep="\t").set_index("srx")
extra = {}
for srx in V.srx.unique():
    txt = open(os.path.join(aln, f"aln_{srx}.txt")).read()
    g = lambda pat: re.search(pat, txt).group(1)  # noqa: E731
    lib = txt.split("LIBRARY", 1)[1].splitlines()[1].split("\t")
    extra[srx] = dict(
        ca_spots=int(P.loc[srx, "ca_spots"]), fastp_reads_after=int(g(r"fastp_after_reads=(\d+)")),
        our_bowtie2_overall_rate_pct=float(g(r"([\d.]+)% overall alignment rate")),
        our_final_bam_records=int(g(r"final_records=(\d+)")), our_picard_dup_share=float(lib[8]),
        ca_pct_mapped=float(P.loc[srx, "ca_pct_mapped"]), ca_pct_dup=float(P.loc[srx, "ca_pct_dup"]),
        N_ref=int(M.loc[srx, "N_ref"]), N_ca=int(M.loc[srx, "N_ca"]),
        d_ref_own_xcor=int(M.loc[srx, "d_ref"]), d_recipe_target_median=int(M.loc[srx, "d_assay"]),
        L_ref_modal=int(M.loc[srx, "L_ref"]), L_ca=int(M.loc[srx, "L_ca"]),
        library_strategy=P.loc[srx, "library_strategy_note"])
X = V.merge(pd.DataFrame.from_dict(extra, orient="index").rename_axis("srx").reset_index(), on="srx")
X.to_csv(dst, sep="\t", index=False, float_format="%.4g")
print(X[["srx", "assay", "track", "floor_nmse", "nmse_peak", "bg_varmean_ratio", "track_verdict", "pair_verdict",
         "our_bowtie2_overall_rate_pct", "ca_pct_mapped"]].to_string())
