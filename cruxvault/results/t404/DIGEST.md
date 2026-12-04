# t404 digest: the 50 M read cap fixes the EIC blind floor

Hand-written; not an output of runall.sh.

The floor is our observed blind reads, converted count to -log10 p and scored as an EIC entry.
We capped each merged blind dataset at 50 M tagAlign lines (plan/t404/RECIPE.md, committed 97d446d1
before this score). Sources: blind_cap/board_stats.tsv, blind_cap/nmse.tsv, blind_cap/SUMMARY.md;
baseline: /scratch/mforooz/t399/entry/blind_floor/board_stats.tsv on Nibi.

| board | measure | before the cap | after the cap |
|---|---|---|---|
| original 2019 truth (MOESM2) | board position | 17 of 26 | 1 of 26 |
| original 2019 truth (MOESM2) | median nMSE over 51 | 3.06 | 0.535 |
| original 2019 truth (MOESM2) | experiments with nMSE above 1 | 48 of 51 | 11 of 51 |
| original 2019 truth (MOESM2) | experiments ranked 1st | 1 of 51 | 36 of 51 |
| original 2019 truth (MOESM2) | median per-experiment rank | 13.6 | 1 |
| normalized truth (MOESM4) | board position | 2 of 26 | 1 of 26 |
| normalized truth (MOESM4) | median per-experiment rank | 9.7 | 7.2 |

No experiment got worse on MOESM4. On MOESM2, one got worse (C38M29, from 1 to 2).
The 11 experiments still above nMSE 1 are 8 of the M29 assay and 3 of M17. Their nMSE is 1.08 to 1.73.
