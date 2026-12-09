# t406 PF2: fold-0 model on the PE fold, and the proxy acceptance

Status: the jobs in `JOBS.txt` were submitted on 2026-12-09 and have not finished. `bash runall.sh` replaces this file with the filled report when all 28 per-target rows exist on Fir.

Rules: `../pefold/PASS_RULES.md`, sections "Proxy acceptance" and "Reading rule". Model: the t401 recipe, seed 0, trained on the fold-0 tables `eic_v1_3_2_pf0` (config `tools/minicandi/configs/t406/combo_w2x_ext_pf0.json`). Prediction: the fair protocol (`fair/FAIR.md`) with the class statistics of the fold-0 tables, genome-wide. Scoring: `tools/t406/pefold_score.py` against the official EIC bigWig (`official`, decides) and the normalized-truth analog (`normalized`, report only), truth caches of PF1b. The reference is the p-value Average of the 236-experiment pool.

The filled report gives the proxy summary (S1, S2, S3, the verdict and the normalized-truth rows), the per-target table, the effects of model - p-value Average per assay, class and cell, and the self-check.

## What this tells us

Nothing yet. The verdict is written by `pefold_score collect` after the jobs finish.
