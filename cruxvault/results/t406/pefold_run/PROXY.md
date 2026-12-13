# t406 PF2: fold-0 model on the PE fold, and the proxy acceptance

Rules: `../pefold/PASS_RULES.md`, sections "Proxy acceptance" and "Reading rule". Model: the t401 recipe, seed 0, trained on the fold-0 tables `eic_v1_3_2_pf0` (config `tools/minicandi/configs/t406/combo_w2x_ext_pf0.json`). Prediction: the fair protocol (`fair/FAIR.md`) with the class statistics of the fold-0 tables, genome-wide. Scoring: `tools/t406/pefold_score.py` against the official EIC bigWig (`official`, decides) and the normalized-truth analog (`normalized`, report only), truth caches of PF1b. The reference is the p-value Average of the 236-experiment pool (no fold experiment is a member). Jobs: `JOBS.txt`. Rebuild: `bash runall.sh`.

## Proxy summary

| key | value | interval | n | holds |
|---|---|---|---|---|
| S1_top1_ratio | 0.3394 |  | 14 | no |
| S2_model_minus_average | 0.0235 | [0.001, 0.040] | 14 | no |
| S3_dnase_pe_truth | not_testable |  | 0 |  |
| verdict_proxy | rejected |  | 14 |  |
| norm_S1_top1_ratio | 0.2965 |  | 14 | no |
| norm_S2_model_minus_average | 0.0296 | [-0.005, 0.048] | 14 | yes |

S1 holds when the median top1_ratio is at most 0.24. S2 holds when the lower bound of the 95 % paired-bootstrap interval (10,000 resamples, seed 0) of the median gwcorr difference is at or below 0. The interval covers the sampling of targets only. The fold model has one seed, so seed noise on this fold is not measured.

## Per target (official truth)

| track | assay | gwcorr | gwcorr_pavg | difference | top1_ratio | top1_ratio (normalized) |
|---|---|---|---|---|---|---|
| C25M03 | H2AFZ | 0.559 | 0.626 | -0.067 | 0.254 | 0.236 |
| C25M17 | H3K27me3 | 0.194 | 0.190 | 0.004 | 0.135 | 0.090 |
| C25M18 | H3K36me3 | 0.349 | 0.326 | 0.023 | 0.879 | 0.405 |
| C25M21 | H3K4me2 | 0.472 | 0.423 | 0.049 | 0.961 | 0.237 |
| C25M22 | H3K4me3 | 0.662 | 0.662 | 0.001 | 2.335 | 0.305 |
| C25M25 | H3K79me2 | 0.671 | 0.624 | 0.047 | 1.790 | 1.222 |
| C25M26 | H3K9ac | 0.622 | 0.647 | -0.024 | 0.250 | 0.208 |
| C25M32 | H4K20me1 | 0.286 | 0.234 | 0.051 | 0.559 | 0.367 |
| C31M03 | H2AFZ | 0.449 | 0.425 | 0.024 | 0.406 | 0.323 |
| C31M18 | H3K36me3 | 0.404 | 0.378 | 0.026 | 0.548 | 0.434 |
| C31M20 | H3K4me1 | 0.357 | 0.217 | 0.139 | 0.196 | 0.187 |
| C31M21 | H3K4me2 | 0.481 | 0.451 | 0.029 | 0.273 | 0.288 |
| C31M26 | H3K9ac | 0.518 | 0.501 | 0.017 | 0.267 | 0.331 |
| C38M16 | H3K27ac | 0.248 | 0.272 | -0.025 | 0.010 | 0.130 |

## Effects of model - p-value Average (gwcorr)

The full table is `proxy_effects.tsv` (gwcorr and mse; the Average has no other measure).

| group kind | group | n | median | interval | reads as |
|---|---|---|---|---|---|
| all | all | 14 | 0.024 | [0.001, 0.040] | gain |
| assay | H2AFZ | 2 | -0.022 |  |  |
| assay | H3K27ac | 1 | -0.025 |  |  |
| assay | H3K27me3 | 1 | 0.004 |  |  |
| assay | H3K36me3 | 2 | 0.024 |  |  |
| assay | H3K4me1 | 1 | 0.139 |  |  |
| assay | H3K4me2 | 2 | 0.039 |  |  |
| assay | H3K4me3 | 1 | 0.001 |  |  |
| assay | H3K79me2 | 1 | 0.047 |  |  |
| assay | H3K9ac | 2 | -0.004 |  |  |
| assay | H4K20me1 | 1 | 0.051 |  |  |
| assay_class | broad_histone | 6 | 0.036 | [0.013, 0.095] |  |
| assay_class | narrow_histone | 8 | 0.009 | [-0.025, 0.029] |  |
| cell | C25 | 8 | 0.013 | [-0.024, 0.049] |  |
| cell | C31 | 5 | 0.026 | [0.017, 0.139] |  |
| cell | C38 | 1 | -0.025 |  |  |

## Self-check

`selfcheck_sparse.tsv`: this scorer's gwcorr on 43 stored fair sparse tracks against the board's; the largest absolute difference was 2.12e-04, and 0 tracks exceeded 0.002.

## What this tells us

The proxy verdict is `rejected`: the median top1_ratio was 0.339 (limit 0.24), and the median gwcorr of the model minus the p-value Average was 0.024 [0.001, 0.040]. The model beat the p-value Average in broad_histone (0.036, n 6), narrow_histone (0.009, n 8). On the normalized-truth analog (report only), the median top1_ratio was 0.297 and the median gwcorr difference was 0.030. The PE fold holds neither blind signature, so it selects nothing; the pf1 to pf4 trainings stay unsubmitted and the PI decides the next step.
