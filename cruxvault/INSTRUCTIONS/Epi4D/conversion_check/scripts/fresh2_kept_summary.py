"""Per-experiment summary of fresh2_ena_meta.py (FRESH2.md section 5).

usage: fresh2_kept_summary.py ENA_RUNS.tsv OUT.tsv
A run has variable read length when base_count is not a multiple of read_count. An experiment has variable read
length when any of its runs has. mean_mate_length = bases / reads, divided by 2 for paired-end runs.
"""
import sys

import numpy as np
import pandas as pd

src, out = sys.argv[1:3]
r = pd.read_csv(src, sep="\t")
r["has_reads"] = r.read_count > 0
r["var"] = r.has_reads & ((r.base_count % r.read_count.where(r.read_count > 0, 1)) != 0)
g = r.groupby("experiment_accession").agg(
    assay=("assay", "first"), layout_ca=("layout_ca", "first"), read_length_ca=("read_length_ca", "first"),
    runs=("run_accession", "count"), runs_with_reads=("has_reads", "sum"), runs_variable=("var", "sum"),
    mint_text=("mint_text", "max"), reads=("read_count", "sum"), bases=("base_count", "sum"),
    library_layout=("library_layout", "first"))
g["mean_mate_length"] = (g.bases / g.reads.where(g.reads > 0) / np.where(g.library_layout == "PAIRED", 2, 1)).round(3)
g["variable_read_length"] = (g.runs_variable > 0).astype(int)
g.drop(columns=["bases"]).to_csv(out, sep="\t")
print(len(g), "experiments;", int(g.variable_read_length.sum()), "variable read length;", int(g.mint_text.sum()),
      "Mint-ChIP-seq by text;", int((g.runs_with_reads == 0).sum()), "without read counts")
