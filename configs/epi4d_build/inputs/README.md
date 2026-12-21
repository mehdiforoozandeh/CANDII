# Inputs of step C1 (tools/epi4d_build/c1_catalogue.py)

| file | what | origin | sha256 of the uncompressed file |
|---|---|---|---|
| chipatlas_in_scope_experiments.tsv.gz | per-experiment ChIP-Atlas table of the R6 run (12,255 in-scope experiments; state, layout, read length, reads, date, band, kept) | scratch output of `cruxvault/INSTRUCTIONS/Epi4D/evidence/scripts/three_source_split.py`, run of 2026-12-16; its kept, band and state columns equal `evidence/tables/R6_chipatlas_in_scope_experiments.tsv.gz` (the script asserts it) | a99d9fe7f9b32fa69cc10df290ab80e25119f2af086a7d1dfddc738315fd8841 |
| measurement_dates.tsv.gz | ENCODE + EpiATLAS pool of 12,140 with dates | Max's repo `mlibbrecht/01_2026-10-19_research`, `projects/03_2026-10-20_epi_imputation/sprints/28_2026-12-09_epi4d_split/output/dates/measurement_dates.tsv` (main, git blob e3d74199) | 50ac60cfd572f5609ecb98f0be80840604f3d18d996fae24e68f5d7afdd3d36d |
| leak_targets.tsv.gz | ENCODE experiment ids (5,372) and GEO sample ids (169) of the Enformer and Borzoi human target lists | calico/basenji `manuscripts/cross2020/targets_human.txt` (sha256 d90233175a9f...) and calico/borzoi `examples/targets_human.txt` (sha256 cb0c1d4baf51...), fetched 2026-12-16 for report R2 | (derived) |
