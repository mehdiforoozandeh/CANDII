"""Recount the Epi4D scope from work/units.tsv: the selection of the original cam.py
(unit status bam, panel assays, one row per dedup component with ENCODE preferred), the 3+
panel-assay cell types, and a greedy cap of 3 per cell type x assay for covariate spread
(lab, then run type, read length bin, donor, source; ties by uid).
usage: python recount.py <work_dir> <encode_bam_sizes.json> <out_dir>"""
import json, sys
import pandas as pd
W, BJ, OUT = sys.argv[1:4]
U = pd.read_csv(W + "/units.tsv", sep="\t", dtype=str)
MARKS = {"H3K4me1","H3K4me3","H3K27ac","H3K27me3","H3K36me3","H3K9me3","H3K4me2","H3K9ac","H3K79me2","H2AFZ","H4K20me1"}
U["candidate"] = U.candidate == "True"
A = U[(U.status == "bam") & (U.candidate | (U.assay_group == "control")) & (U.assay_group != "RNA-seq")]
A = A.sort_values("source").drop_duplicates("component")
sig = A[A.assay_group != "control"]
print("all candidate: meas", len(A), "assays", sig.assay.nunique(), "+control; cells (non-control assays)", sig.cell_key.nunique(), "cells incl control", A.cell_key.nunique())
B = U[U.status == "bam"].copy()
B = B[(B.assay.isin(MARKS)) | (B.assay_group.isin(["accessibility","CTCF","POLR2A","control"]))]
B["a"] = B.assay.where(B.assay_group != "control", "control")
B = B.sort_values("source").drop_duplicates("component")
print("panel: meas", len(B), "cells", B.cell_key.nunique(), "assays", B.a.nunique())
na = B[B.a != "control"].groupby("cell_key").a.nunique()
S = B[B.cell_key.isin(na[na >= 3].index)].copy()
pairs = S.groupby(["cell_key","a"]).size()
print("3+: cells", S.cell_key.nunique(), "meas", len(S), "pairs", len(pairs))
for k in [("cd14positivecd16negativeclassicalmonocyte","H3K27ac"),("k562","control")]:
    print(k, pairs.get(k))
KEYS = ["lab","layout","rl_bin","donor","source"]
keep = []
for _, g in S.sort_values("uid").groupby(["cell_key","a"], sort=True):
    if len(g) <= 3:
        keep += list(g.uid); continue
    rows = g.to_dict("records"); seen = {k: set() for k in KEYS}; picked = []
    while len(picked) < 3:
        best = max((r for r in rows if r["uid"] not in picked),
                   key=lambda r: (tuple(r[k] not in seen[k] for k in KEYS), [-ord(c) for c in r["uid"]]))
        picked.append(best["uid"]); [seen[k].add(best[k]) for k in KEYS]
    keep += picked
K = S[S.uid.isin(keep)].copy()
print("capped: meas", len(K), "cells", K.cell_key.nunique(), "assays", K.a.nunique())
n = len(K)
print("by source", K.source.value_counts().to_dict())
print("frac EpiATLAS %.3f  PE %.3f (mixed %.3f, unknown %.3f)  accessibility %.3f" % (
    (K.source=="EpiATLAS").mean(), (K.layout=="PE").mean(), (K.layout=="mixed").mean(), (K.layout=="unknown").mean(), (K.assay_group=="accessibility").mean()))
print("pre-cap frac EpiATLAS %.3f PE %.3f access %.3f" % ((S.source=="EpiATLAS").mean(), (S.layout=="PE").mean(), (S.assay_group=="accessibility").mean()))
g = json.load(open(BJ))["@graph"]
F = pd.DataFrame([dict(exp=x["dataset"].strip("/").split("/")[-1], ot=x["output_type"], size=x.get("file_size", 0)) for x in g])
filt = F[F.ot.isin(["alignments","redacted alignments"])].groupby("exp")["size"].sum()
unf = F[F.ot.isin(["unfiltered alignments","redacted unfiltered alignments"])].groupby("exp")["size"].sum()
E = K[K.source == "ENCODE"].copy()
E["filt"] = E.exp_id.map(filt); E["unf"] = E.exp_id.map(unf)
need_unf = (E.layout.isin(["PE","mixed"])) | (E.assay_group == "accessibility")
print("ENCODE capped", len(E), "with filtered size", E.filt.notna().sum(), "TB filtered %.2f" % (E.filt.sum()/1e12),
      "| unfiltered needed", int(need_unf.sum()), "with size", int(E[need_unf].unf.notna().sum()), "TB unfiltered %.2f" % (E[need_unf].unf.sum()/1e12))
print("median filtered GB per ENCODE measurement %.2f" % (E.filt.median()/1e9))
Ep = K[K.source=="EpiATLAS"]
print("EpiATLAS capped", len(Ep), "PE", int((Ep.layout=="PE").sum()), "no sizes in inputs")
S.to_csv(OUT + "/scope_precap.tsv", sep="\t", index=False)
K.to_csv(OUT + "/scope_capped.tsv", sep="\t", index=False)
E.to_csv(OUT + "/capped_encode_bytes.tsv", sep="\t", index=False)
