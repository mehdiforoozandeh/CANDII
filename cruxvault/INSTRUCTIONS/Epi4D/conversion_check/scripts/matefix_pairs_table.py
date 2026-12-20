"""Rebuild the candidate table pairs_all2.tsv.gz on Fir (MATEFIX.md section 6.1).

usage: matefix_pairs_table.py survey.tsv.gz experimentList.tab OUT.tsv.gz

The table of METHODS.md section 5 lives on Solar only, and no script for it was kept. Rebuild: ChIP-Atlas rows x
ENCODE rows of the survey table (1_survey_all_experiments.tsv.gz, branch origin/data-acquisition/t405-epi4d-build)
that share a read-set component, joined with the hg38 rows of experimentList.tab (processing log: spots, % mapped,
% duplicates). Columns as select_pairs.py reads them. srr_sub: every ChIP-Atlas run is a run of the ENCODE experiment.
cell_key is the ChIP-Atlas cell key (as the cell_type of fresh_list.tsv and fresh2_list.tsv shows).
"""
import sys

import pandas as pd

src, el, out = sys.argv[1:4]
s = pd.read_csv(src, sep="\t", low_memory=False)
ca = s[s.source == "ChIP-Atlas"]; en = s[s.source == "ENCODE"]
m = ca.merge(en, on="component", suffixes=("_ca", "_enc"))
rows = []
with open(el) as f:
    for line in f:
        x = line.rstrip("\n").split("\t")
        if len(x) > 7 and x[1] == "hg38":
            p = x[7].split(",")
            try:
                rows.append((x[0], float(p[0]), float(p[1]), float(p[2])))
            except (ValueError, IndexError):
                rows.append((x[0], float("nan"), float("nan"), float("nan")))
E = pd.DataFrame(rows, columns=["exp_id_ca", "ca_spots", "ca_map", "ca_dup"]).drop_duplicates("exp_id_ca")
m = m.merge(E, on="exp_id_ca", how="left")
m["srr_sub"] = [set(str(a).split(";")) <= set(str(b).split(";")) for a, b in zip(m.runs_ca, m.runs_enc)]
m["cell_key"] = m.cell_key_ca
m.to_csv(out, sep="\t", index=False)
print(len(m), "rows;", int(m.srr_sub.sum()), "srr_sub;", int(m.ca_spots.notna().sum()), "with spots")
