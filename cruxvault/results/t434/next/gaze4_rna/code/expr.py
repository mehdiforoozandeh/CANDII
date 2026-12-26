"""gaze4: gene by cell-type expression matrix from the downloaded ENCODE gene quantifications.

    python expr.py
cache/expr.npz: genes (ENSG without version), gtype, cells (EIC codes with a match), E [genes x cells] = mean over
replicate files of log2(TPMpc + 1), R [genes x files] per file, file_cell, file_acc; TPMpc is TPM renormalized to sum 1e6
over protein-coding genes of GENCODE V44 basic (removes the rRNA / mitochondrial composition gap between total and polyA plus).
cache/expr_meta.json: per cell the match record, the number of files, and the replicate correlation.
No chromosome is selected here; analysis scripts select genes by chromosome.
"""
import csv, json, sys
import numpy as np
import pandas as pd
import g4
from g4 import g3

at = pd.read_csv(g3.ANNOT / "dl" / "wgEncodeGencodeAttrsV44.txt.gz", sep="\t", header=None, usecols=[0, 2], names=["gene", "gtype"]).drop_duplicates("gene")
at["gene"] = at.gene.str.split(".").str[0]; at = at.drop_duplicates("gene")
gt = dict(zip(at.gene, at.gtype))
dl = list(csv.DictReader(open(g4.RNA / "downloads.tsv"), delimiter="\t"))
match = json.loads((g4.RNA / "match.json").read_text())
cols, tp = [], {}
for d in dl:
    t = pd.read_csv(g4.RNA / (d["file"] + ".tsv"), sep="\t", usecols=["gene_id", "TPM", "expected_count"])
    t = t[t.gene_id.str.startswith("ENSG") & ~t.gene_id.str.contains("PAR_Y")].copy()
    t["gene"] = t.gene_id.str.split(".").str[0]; t = t.drop_duplicates("gene").set_index("gene")
    tp[d["file"]] = t; cols.append(d["file"])
genes = sorted(set.intersection(*[set(t.index) for t in tp.values()]) & set(gt))
gtype = np.array([gt[g] for g in genes]); pc = gtype == "protein_coding"
R = np.zeros((len(genes), len(cols)), np.float32); CNT = np.zeros_like(R)
for j, f in enumerate(cols):
    v = tp[f].loc[genes, "TPM"].values.astype(np.float64)
    R[:, j] = np.log2(v * 1e6 / v[pc].sum() + 1); CNT[:, j] = tp[f].loc[genes, "expected_count"].values
fc = np.array([d["cell"] for d in dl]); cells = sorted(set(fc))
E = np.stack([R[:, fc == c].mean(1) for c in cells], 1)
meta = {}
for c in cells:
    j = np.flatnonzero(fc == c); m = match[c]
    rr = float(np.corrcoef(R[pc][:, j[0]], R[pc][:, j[1]])[0, 1]) if len(j) > 1 else None
    sd = float(np.std(R[pc][:, j[0]] - R[pc][:, j[1]]) / np.sqrt(2)) if len(j) > 1 else None
    meta[c] = {"term": m["term"], "quality": m["quality"], "experiment": m["experiment"], "assay_title": m["assay_title"], "lab": m["lab"],
               "treated_or_modified": m["treated_or_modified"], "same_biosample": m["same_biosample"], "n_files": int(len(j)),
               "n_bioreps_experiment": m["n_bioreps"], "rep_pearson_pc": rr, "rep_sd_log2": sd, "summary": m["summary"],
               "frac_pc_tpm_gt1": float((E[pc][:, cells.index(c)] > 1).mean())}
np.savez(g4.CACHE4 / "expr.npz", genes=np.array(genes), gtype=gtype, cells=np.array(cells), E=E, R=R, CNT=CNT, file_cell=fc, file_acc=np.array(cols))
(g4.CACHE4 / "expr_meta.json").write_text(json.dumps(meta, indent=1))
q = [m["quality"] for m in meta.values()]
print(len(genes), int(pc.sum()), len(cells), {k: q.count(k) for k in set(q)}, {k: [m["assay_title"] for m in meta.values()].count(k) for k in ("total RNA-seq", "polyA plus RNA-seq")})
print("replicated cells", sum(1 for m in meta.values() if m["n_files"] > 1), "median rep sd", np.median([m["rep_sd_log2"] for m in meta.values() if m["rep_sd_log2"]]))
print("DONE")
