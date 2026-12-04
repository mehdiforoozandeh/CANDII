"""Recompute the t157 source-report counts from this survey's tables, for side-by-side reconciliation.

usage: python -I reconcile_t157.py <scratch> <results_dir>
"""
import os
import sys

import pandas as pd

S, R = sys.argv[1], sys.argv[2]
U = pd.read_csv(os.path.join(S, "work/units.tsv"), sep="\t", dtype=str, keep_default_na=False)
PANEL_HIST = ("H2AFZ H2AK5ac H2AK9ac H2BK120ac H2BK12ac H2BK15ac H2BK20ac H2BK5ac H3F3A H3K14ac "
              "H3K18ac H3K23ac H3K23me2 H3K27ac H3K27me3 H3K36me3 H3K4ac H3K4me1 H3K4me2 H3K4me3 "
              "H3K56ac H3K79me1 H3K79me2 H3K9ac H3K9me1 H3K9me2 H3K9me3 H3T11ph H4K12ac H4K20me1 "
              "H4K5ac H4K8ac H4K91ac").split()
PANEL = set(PANEL_HIST) | {"ATAC-seq", "DNase-seq"}
T157 = {"H3K27ac": 458, "H3K27me3": 431, "H3K36me3": 396, "H3K4me1": 396, "H3K4me3": 547,
        "H3K9me3": 377, "ATAC-seq": 463, "DNase-seq": 3144}
rows = []
enc = U[U.source == "ENCODE"]
for a, v in T157.items():
    hc = int(((enc.assay == a) & (enc.assay_detail != "Mint-ChIP-seq")).sum())
    mint = int(((enc.assay == a) & (enc.assay_detail == "Mint-ChIP-seq")).sum())
    rows.append(dict(quantity=f"ENCODE released human {a} experiments", t157=v,
                     t399=int((enc.assay == a).sum()),
                     note=(f"t157 report counted Histone ChIP-seq only ({hc}); t399 adds "
                           f"Mint-ChIP-seq ({mint})") if mint else ""))
rows.append(dict(quantity="ENCODE released human ChIP controls", t157=1635,
                 t399=int((enc.assay == "control").sum()),
                 note="t399 adds Control Mint-ChIP-seq (175); Control ChIP-seq alone = "
                      + str(int((enc.assay_detail == "Control ChIP-seq").sum()))))
ca = U[U.source == "ChIP-Atlas"]
rows.append(dict(quantity="ChIP-Atlas hg38 panel non-control experiments", t157=91441,
                 t399=int(ca.assay.isin(PANEL).sum()), note="same file (sha256 identical)"))
rows.append(dict(quantity="ChIP-Atlas hg38 input controls", t157=18504,
                 t399=int((ca.assay == "control").sum()), note=""))
rows.append(dict(quantity="ChIP-Atlas hg38 all histone-class experiments", t157="",
                 t399=int((ca.assay_group == "histone").sum()),
                 note="t399 takes every histone-class antigen; t157 only the 33-mark panel"))
epi = U[U.source == "EpiATLAS"]
eh = epi[epi.assay_group == "histone"]
rows.append(dict(quantity="EpiATLAS observed histone experiments", t157=5339, t399=len(eh), note=""))
rows.append(dict(quantity="EpiATLAS observed histone experiments with public reads", t157=894,
                 t399=int((eh.has_runs_public == "1").sum()),
                 note="t157 also required the run to be found public at ENA/ENCODE"))
rows.append(dict(quantity="EpiATLAS input controls", t157=1777,
                 t399=int((epi.assay == "control").sum()),
                 note="t157 counted one per (epigenome, control set); t399 counts distinct control read sets"))
out = pd.DataFrame(rows)
out.to_csv(os.path.join(R, "t157_reconciliation.tsv"), sep="\t", index=False)
print(out.to_string())
