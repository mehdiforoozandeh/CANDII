# Generator version 6, round 4: QC v2 (set-level check)

Sets (Solar `/project/compbio-lab/mfa76/t412/synth/<set>`), chr21 only, 18 cells, 2 views, 3 extra assays per cell, arms depth0.50, depth0.25, depth0.125, mapq0, nodedup, crop36, crop50 (crop arms: single-end views longer than the crop), allocation `tools/t412/fits/allocation.json`, priors `tools/t412/priors_v6_r4.json` (round 3 plus library.var_only.chipseq-control; dedup unwired; GC residual), library variation off in the default set (D31). The QC v2 check: `tools/t412/realism2.py` with the calibrated set-level rule (held-out real pass rate 0.892, alpha 0.10; `cruxvault/results/t412_qc2_sets/CALIBRATION_S.md`).

## Arms

| set | arm | gate | high-weight passing (of 8) | all passing | failing high-weight assays | failed components |
|---|---|---|---|---|---|---|
| v6_r4 | Average alone, crop arms, seed 1 (default) | fail | 4 | 11 of 30 | DNase-seq, H3K36me3, H3K9me3, chipseq-control | depth, dedup, mapq, readlen |
| v6_r4_s6 | Average alone, crop arms, seed 6 (seed-noise replicate) | fail | 2 | 6 of 32 | DNase-seq, H3K36me3, H3K4me1, H3K4me3, H3K9me3, chipseq-control | depth, dedup, mapq, readlen |
| v6_r4_ctrllv | test arm: library variation on chipseq-control only, seed 1 | fail | 3 | 9 of 30 | DNase-seq, H3K36me3, H3K4me1, H3K9me3, chipseq-control | depth, dedup, mapq, readlen |

Failing (high-weight assay, statistic) pairs, of 88; covariate-effect statistics failing, of those testable; count model, share of the mean grid inside the real band (mean over the 8 high-weight assays):

| set | failing pairs | depth0.50 | depth0.25 | depth0.125 | nodedup | mapq0 | readlen | count model in-band |
|---|---|---|---|---|---|---|---|---|
| v6_r4 | 9 | 61/170 | 57/170 | 58/170 | 38/170 | 6/136 | 4/68 | 0.93 |
| v6_r4_s6 | 17 | 60/170 | 58/170 | 57/170 | 39/170 | 8/136 | 5/68 | 0.91 |
| v6_r4_ctrllv | 12 | 59/170 | 60/170 | 61/170 | 41/170 | 5/136 | 6/68 | 0.94 |

Smallest adjusted p per high-weight assay (min over the 11 statistics; the assay fails a statistic when its adjusted p <= 0.10):

| assay | v6_r4 | v6_r4_s6 | v6_r4_ctrllv |
|---|---|---|---|
| DNase-seq | 0.046 | 0.042 | 0.011 |
| H3K27ac | 0.209 | 0.767 | 0.795 |
| H3K27me3 | 0.335 | 0.215 | 0.483 |
| H3K36me3 | 0.014 | 0.044 | 0.016 |
| H3K4me1 | 0.131 | 0.006 | 0.014 |
| H3K4me3 | 0.536 | 0.065 | 0.236 |
| H3K9me3 | 0.022 | 0.037 | 0.034 |
| chipseq-control | 0.004 | 0.003 | 0.005 |

## Failing statistics per arm (assay: statistic adjusted p, synthetic median vs real median)

**v6_r4**

- DNase-seq (high-weight): w1_log1p_cpm_1kb 0.046 (0.2897 vs 0.2207)
- H3K36me3 (high-weight): map_slope 0.014 (-0.6364 vs -0.7540)
- H3K4me2: pearson_log1p_cpm_1kb 0.015 (0.5368 vs 0.4512)
- H3K9me3 (high-weight): gc_slope 0.022 (0.6866 vs 0.2016)
- chipseq-control (high-weight): acf_1kb 0.004 (0.0297 vs 0.0490); acf_10kb 0.004 (0.0248 vs 0.0391); acf_100kb 0.004 (0.0117 vs 0.0237); gc_slope 0.073 (0.4348 vs 0.3006); w1_log1p_cpm_1kb 0.017 (0.1160 vs 0.1482); pearson_log1p_cpm_1kb 0.013 (0.5994 vs 0.6686)

**v6_r4_s6**

- DNase-seq (high-weight): w1_log1p_cpm_1kb 0.042 (0.3422 vs 0.2204)
- H3K36me3 (high-weight): acf_25bp 0.061 (0.4583 vs 0.2894); acf_100bp 0.080 (0.3838 vs 0.2122); acf_100kb 0.073 (0.1007 vs 0.0493); map_slope 0.044 (-0.6620 vs -0.7632); w1_log1p_cpm_1kb 0.047 (0.6298 vs 0.3413)
- H3K4me1 (high-weight): map_slope 0.006 (-0.6340 vs -0.8093)
- H3K4me3 (high-weight): acf_25bp 0.065 (0.6434 vs 0.5010); gc_slope 0.081 (9.6148 vs 6.7022); w1_log1p_cpm_1kb 0.099 (0.6218 vs 0.5599)
- H3K9me3 (high-weight): acf_100kb 0.037 (0.0105 vs 0.0296); gc_slope 0.058 (-0.0568 vs 0.2016)
- chipseq-control (high-weight): acf_1kb 0.003 (0.0110 vs 0.0177); acf_10kb 0.003 (0.0094 vs 0.0148); acf_100kb 0.003 (0.0043 vs 0.0088); map_slope 0.023 (-0.6413 vs -0.7288); pearson_log1p_cpm_1kb 0.003 (0.4750 vs 0.5545)

**v6_r4_ctrllv**

- DNase-seq (high-weight): acf_25bp 0.011 (0.5501 vs 0.4402); w1_log1p_cpm_1kb 0.047 (0.2851 vs 0.2254)
- H2BK15ac: pearson_log1p_cpm_1kb 0.048 (0.7065 vs 0.5278)
- H3K36me3 (high-weight): map_slope 0.016 (-0.6479 vs -0.7575)
- H3K4me1 (high-weight): map_slope 0.014 (-0.6701 vs -0.8093); pearson_log1p_cpm_1kb 0.085 (0.5393 vs 0.4687)
- H3K79me2: acf_100bp 0.079 (0.4544 vs 0.5994)
- H3K9me3 (high-weight): gc_slope 0.034 (0.8764 vs 0.2016)
- chipseq-control (high-weight): acf_1kb 0.093 (0.0467 vs 0.0490); acf_100kb 0.093 (0.0221 vs 0.0237); top1_share 0.079 (0.0715 vs 0.0636); gc_slope 0.044 (0.5073 vs 0.3006); w1_log1p_cpm_1kb 0.076 (0.1280 vs 0.1482); pearson_log1p_cpm_1kb 0.005 (0.5721 vs 0.6686)

## Default set (v6_r4): gate table per assay and layer

| assay | high-weight | syn | gated | real | set log2 depth | validity | marginals | correlation | count model | pass |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | no | 4 | 4 | 3 | 25.25 | pass | not run | not run | fail | fail |
| DNase-seq | yes | 20 | 20 | 16 | 24.00 | pass | fail | pass | pass | fail |
| H2AFZ | no | 6 | 6 | 5 | 23.50 | pass | pass | pass | pass | pass |
| H2AK5ac | no | 4 | 4 | 4 | 24.25 | pass | pass | pass | pass | pass |
| H2AK9ac | no | 4 | 4 | 1 | 23.25 | pass | not run | not run | pass | fail |
| H2BK12ac | no | 6 | 6 | 4 | 23.25 | pass | pass | pass | pass | pass |
| H2BK15ac | no | 8 | 8 | 3 | 22.75 | pass | pass | pass | pass | pass |
| H2BK20ac | no | 6 | 6 | 2 | 24.25 | pass | not run | not run | fail | fail |
| H3K14ac | no | 2 | 2 | 4 | 24.50 | pass | not run | not run | fail | fail |
| H3K23ac | no | 2 | 2 | 3 | 23.75 | pass | not run | not run | pass | fail |
| H3K23me2 | no | 6 | 6 | 2 | 24.75 | pass | not run | not run | fail | fail |
| H3K27ac | yes | 36 | 36 | 17 | 22.50 | pass | pass | pass | pass | pass |
| H3K27me3 | yes | 36 | 36 | 10 | 21.75 | pass | pass | pass | pass | pass |
| H3K36me3 | yes | 36 | 36 | 15 | 21.50 | pass | fail | pass | pass | fail |
| H3K4ac | no | 6 | 6 | 4 | 24.25 | pass | pass | pass | pass | pass |
| H3K4me1 | yes | 36 | 36 | 13 | 22.75 | pass | pass | pass | pass | pass |
| H3K4me2 | no | 6 | 6 | 6 | 23.25 | pass | pass | fail | pass | fail |
| H3K4me3 | yes | 36 | 36 | 23 | 22.75 | pass | pass | pass | pass | pass |
| H3K56ac | no | 2 | 2 | 3 | 23.75 | pass | not run | not run | pass | fail |
| H3K79me1 | no | 2 | 2 | 4 | 24.25 | pass | not run | not run | pass | fail |
| H3K79me2 | no | 4 | 4 | 5 | 24.50 | pass | pass | pass | pass | pass |
| H3K9me1 | no | 8 | 8 | 2 | 24.25 | pass | not run | not run | pass | fail |
| H3K9me3 | yes | 36 | 36 | 13 | 22.50 | pass | fail | pass | pass | fail |
| H3T11ph | no | 6 | 6 | 1 | 22.75 | pass | not run | not run | pass | fail |
| H4K12ac | no | 6 | 6 | 1 | 23.00 | pass | not run | not run | fail | fail |
| H4K20me1 | no | 4 | 4 | 2 | 24.25 | pass | not run | not run | fail | fail |
| H4K5ac | no | 4 | 4 | 3 | 23.00 | pass | not run | not run | fail | fail |
| H4K8ac | no | 8 | 8 | 5 | 23.25 | pass | pass | pass | fail | fail |
| H4K91ac | no | 8 | 8 | 4 | 23.75 | pass | pass | pass | pass | pass |
| chipseq-control | yes | 36 | 36 | 35 | 23.25 | pass | fail | fail | fail | fail |

## Covariate effects (qc2_effects.py score)

| effect | v6_r4 | v6_r4_s6 | v6_r4_ctrllv |
|---|---|---|---|
| depth0.50 | fail | fail | fail |
| depth0.25 | fail | fail | fail |
| depth0.125 | fail | fail | fail |
| nodedup | fail | fail | fail |
| mapq0 | fail | fail | fail |
| readlen | fail | fail | fail |
| runtype | not testable | not testable | not testable |

## Allocation cells of the default arm

| assay | run type | read length | lab | platform | in real support | syn | gated share |
|---|---|---|---|---|---|---|---|
| ATAC-seq | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | yes | 2 | 1.000 |
| DNase-seq | paired-ended | 76 | John Stamatoyannopoulos, UW | OBI:0002049 | no | 10 | 1.000 |
| H3K27ac | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | no | 18 | 1.000 |
| H3K27me3 | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | no | 18 | 1.000 |
| H3K36me3 | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | no | 18 | 1.000 |
| H3K4me1 | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | no | 18 | 1.000 |
| H3K4me3 | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | no | 18 | 1.000 |
| H3K9me3 | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | no | 18 | 1.000 |
| H2AFZ | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | no | 3 | 1.000 |
| H2AK5ac | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | no | 2 | 1.000 |
| H2AK9ac | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | no | 2 | 1.000 |
| H2BK12ac | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | no | 3 | 1.000 |
| H2BK15ac | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | no | 4 | 1.000 |
| H2BK20ac | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | no | 3 | 1.000 |
| H3K14ac | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | no | 1 | 1.000 |
| H3K23ac | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | no | 1 | 1.000 |
| H3K23me2 | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | no | 3 | 1.000 |
| H3K4ac | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | no | 3 | 1.000 |
| H3K4me2 | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | no | 3 | 1.000 |
| H3K56ac | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | no | 1 | 1.000 |
| H3K79me1 | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | no | 1 | 1.000 |
| H3K79me2 | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | no | 2 | 1.000 |
| H3K9me1 | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | no | 4 | 1.000 |
| H3T11ph | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | no | 3 | 1.000 |
| H4K12ac | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | no | 3 | 1.000 |
| H4K20me1 | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | no | 2 | 1.000 |
| H4K5ac | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | no | 2 | 1.000 |
| H4K8ac | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | no | 4 | 1.000 |
| H4K91ac | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | no | 4 | 1.000 |
| chipseq-control | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | yes | 18 | 1.000 |

Only the 35 allocation cells are listed (the other setup cells are in the last table of v6_r4/QC2.md); the extrapolation count is in the line 'Ungated share' below. Tracks outside the real support are checked against real tracks at the nearest settings (D27); share of tracks so checked: 0.474.

## Comparison with the old sets under QC v2

| set | high-weight passing (of 8) | all passing | gate |
|---|---|---|---|
| v4_small | 3 | 6 of 27 | incomplete |
| v5_small | 0 | 0 of 27 | incomplete |
| v6_r4 | 4 | 11 of 30 | fail |
| v6_r4_s6 | 2 | 6 of 32 | fail |
| v6_r4_ctrllv | 3 | 9 of 30 | fail |

## Round 4 against round 3

High-weight assays (of 8) passing each layer; failing (high-weight assay, statistic) pairs (of 88); count model in-band share (mean over the 8 high-weight assays); covariate effects (qc2_effects.py; n.t. = not testable). Round 3 rows are its two seeds (cruxvault/results/t412_v6_r3). The seed floor is the difference between the two seeds of one round.

| set | arm | validity | marginals | correlation | count model | all layers | failing pairs | count model in-band | covariate effects |
|---|---|---|---|---|---|---|---|---|---|
| v6_r3 | round 3, Average alone, seed 1 | 8 | 3 | 7 | 7 | 3 | 14 | 0.92 | depth0.50:fail depth0.25:fail depth0.125:fail nodedup:fail mapq0:fail readlen:fail |
| v6_r3_s6 | round 3, Average alone, seed 6 | 8 | 3 | 7 | 7 | 3 | 10 | 0.92 | depth0.50:fail depth0.25:fail depth0.125:fail nodedup:fail mapq0:fail readlen:fail |
| v6_r4 | Average alone, crop arms, seed 1 (default) | 8 | 4 | 7 | 7 | 4 | 9 | 0.93 | depth0.50:fail depth0.25:fail depth0.125:fail nodedup:fail mapq0:fail readlen:fail |
| v6_r4_s6 | Average alone, crop arms, seed 6 (seed-noise replicate) | 8 | 2 | 7 | 7 | 2 | 17 | 0.91 | depth0.50:fail depth0.25:fail depth0.125:fail nodedup:fail mapq0:fail readlen:fail |
| v6_r4_ctrllv | test arm: library variation on chipseq-control only, seed 1 | 8 | 3 | 6 | 7 | 3 | 12 | 0.94 | depth0.50:fail depth0.25:fail depth0.125:fail nodedup:fail mapq0:fail readlen:fail |

Mean failing pairs: round 3 12.0, round 4 13.0 (change +1.0); seed floor: round 3 4, round 4 8. Count model in-band: round 3 0.92, round 4 0.92 (seed floor 0.00 and 0.02).

## Failing high-weight assays per statistic

| statistic | v6_r3 | v6_r3_s6 | v6_r4 | v6_r4_s6 | v6_r4_ctrllv |
|---|---|---|---|---|---|
| acf_25bp | 1 | 0 | 0 | 2 | 1 |
| acf_100bp | 0 | 0 | 0 | 1 | 0 |
| acf_1kb | 1 | 1 | 1 | 1 | 1 |
| acf_10kb | 1 | 1 | 1 | 1 | 0 |
| acf_100kb | 1 | 2 | 1 | 3 | 1 |
| top1_share | 0 | 0 | 0 | 0 | 1 |
| gc_slope | 3 | 1 | 2 | 2 | 2 |
| map_slope | 2 | 3 | 1 | 3 | 2 |
| w1_log1p_cpm_25bp | 1 | 0 | 0 | 0 | 0 |
| w1_log1p_cpm_1kb | 3 | 1 | 2 | 3 | 2 |
| pearson_log1p_cpm_1kb | 1 | 1 | 1 | 1 | 2 |

## Test arm: library variation on chipseq-control only

Same priors, cells, views, arms and seed as the default set; LIBVAR=fitted with library.var_only.chipseq-control = 1 (fitted field of tools/t412/fits/libvar_params.json; the control field also scales the background of the ChIP views of its cell). chipseq-control statistics (synthetic median; real median; adjusted p):

| statistic | real | v6_r4 | v6_r4_s6 | v6_r4_ctrllv |
|---|---|---|---|---|
| acf_25bp | 0.3187 | 0.3243 (p 0.905) | 0.1345 (p 0.886) | 0.3309 (p 0.936) |
| acf_100bp | 0.1817 | 0.1974 (p 0.995) | 0.0722 (p 1.000) | 0.2194 (p 1.000) |
| acf_1kb | 0.0490 | 0.0297 (p 0.004) | 0.0110 (p 0.003) | 0.0467 (p 0.093) |
| acf_10kb | 0.0391 | 0.0248 (p 0.004) | 0.0094 (p 0.003) | 0.0398 (p 0.182) |
| acf_100kb | 0.0237 | 0.0117 (p 0.004) | 0.0043 (p 0.003) | 0.0221 (p 0.093) |
| top1_share | 0.0636 | 0.0695 (p 0.204) | 0.1150 (p 0.745) | 0.0715 (p 0.079) |
| gc_slope | 0.3006 | 0.4348 (p 0.073) | 0.3178 (p 0.446) | 0.5073 (p 0.044) |
| map_slope | -0.7382 | -0.6759 (p 0.394) | -0.6413 (p 0.023) | -0.6757 (p 0.415) |
| w1_log1p_cpm_25bp | 0.1328 | 0.1297 (p 0.954) | 0.1103 (p 0.890) | 0.1269 (p 0.902) |
| w1_log1p_cpm_1kb | 0.1482 | 0.1160 (p 0.017) | 0.1327 (p 0.752) | 0.1280 (p 0.076) |
| pearson_log1p_cpm_1kb | 0.6686 | 0.5994 (p 0.013) | 0.4750 (p 0.003) | 0.5721 (p 0.005) |

Failing (high-weight assay, statistic) pairs: default 9, seed replicate 17, test arm 12; control failing statistics: 6, 5, 6; high-weight passing: 4, 2, 3.

## Covariate effects by run type of the synthetic pair

The `qc2_effects.py score` rule applied to each subset of synthetic pairs (effects_diag.py, diag_summary.py): failing statistics of 34 (pairs). The real reference pairs of the ChIP classes are single-end (histone 219 of 219 depth pairs, control 34 of 36; diag_v6_r3/real_pair_meta.tsv).

| effect | class | run type | v6_r3 | v6_r4 |
|---|---|---|---|---|
| depth0.125 | accessibility_atac | all | 21 (4) | 21 (4) |
| depth0.125 | accessibility_atac | paired-ended | 21 (4) | 21 (4) |
| depth0.125 | accessibility_dnase | all | 0 (20) | 0 (20) |
| depth0.125 | accessibility_dnase | paired-ended | 0 (10) | 0 (10) |
| depth0.125 | accessibility_dnase | single-ended | 3 (10) | 3 (10) |
| depth0.125 | broad_histone | all | 13 (162) | 13 (162) |
| depth0.125 | broad_histone | paired-ended | 16 (84) | 17 (84) |
| depth0.125 | broad_histone | single-ended | 0 (78) | 0 (78) |
| depth0.125 | control | all | 13 (36) | 13 (36) |
| depth0.125 | control | paired-ended | 19 (18) | 19 (18) |
| depth0.125 | control | single-ended | 0 (18) | 0 (18) |
| depth0.125 | narrow_histone | all | 9 (162) | 11 (162) |
| depth0.125 | narrow_histone | paired-ended | 15 (87) | 15 (87) |
| depth0.125 | narrow_histone | single-ended | 0 (75) | 0 (75) |
| depth0.25 | accessibility_atac | all | 20 (4) | 20 (4) |
| depth0.25 | accessibility_atac | paired-ended | 20 (4) | 20 (4) |
| depth0.25 | accessibility_dnase | all | 2 (20) | 0 (20) |
| depth0.25 | accessibility_dnase | paired-ended | 1 (10) | 2 (10) |
| depth0.25 | accessibility_dnase | single-ended | 3 (10) | 2 (10) |
| depth0.25 | broad_histone | all | 13 (162) | 13 (162) |
| depth0.25 | broad_histone | paired-ended | 17 (84) | 17 (84) |
| depth0.25 | broad_histone | single-ended | 0 (78) | 0 (78) |
| depth0.25 | control | all | 13 (36) | 13 (36) |
| depth0.25 | control | paired-ended | 19 (18) | 19 (18) |
| depth0.25 | control | single-ended | 0 (18) | 0 (18) |
| depth0.25 | narrow_histone | all | 9 (162) | 11 (162) |
| depth0.25 | narrow_histone | paired-ended | 15 (87) | 15 (87) |
| depth0.25 | narrow_histone | single-ended | 0 (75) | 0 (75) |
| depth0.50 | accessibility_atac | all | 25 (4) | 25 (4) |
| depth0.50 | accessibility_atac | paired-ended | 25 (4) | 25 (4) |
| depth0.50 | accessibility_dnase | all | 0 (20) | 0 (20) |
| depth0.50 | accessibility_dnase | paired-ended | 0 (10) | 0 (10) |
| depth0.50 | accessibility_dnase | single-ended | 3 (10) | 2 (10) |
| depth0.50 | broad_histone | all | 12 (162) | 11 (162) |
| depth0.50 | broad_histone | paired-ended | 16 (84) | 16 (84) |
| depth0.50 | broad_histone | single-ended | 0 (78) | 0 (78) |
| depth0.50 | control | all | 14 (36) | 15 (36) |
| depth0.50 | control | paired-ended | 18 (18) | 18 (18) |
| depth0.50 | control | single-ended | 0 (18) | 0 (18) |
| depth0.50 | narrow_histone | all | 10 (162) | 10 (162) |
| depth0.50 | narrow_histone | paired-ended | 15 (87) | 14 (87) |
| depth0.50 | narrow_histone | single-ended | 0 (75) | 0 (75) |
| mapq0 | accessibility_atac | all | n.t. (4) | n.t. (4) |
| mapq0 | accessibility_atac | paired-ended | n.t. (4) | n.t. (4) |
| mapq0 | accessibility_dnase | all | 5 (20) | 3 (20) |
| mapq0 | accessibility_dnase | paired-ended | 4 (10) | 4 (10) |
| mapq0 | accessibility_dnase | single-ended | 9 (10) | 8 (10) |
| mapq0 | broad_histone | all | 2 (162) | 1 (162) |
| mapq0 | broad_histone | paired-ended | 1 (84) | 1 (84) |
| mapq0 | broad_histone | single-ended | 3 (78) | 2 (78) |
| mapq0 | control | all | 2 (36) | 2 (36) |
| mapq0 | control | paired-ended | 2 (18) | 2 (18) |
| mapq0 | control | single-ended | 1 (18) | 1 (18) |
| mapq0 | narrow_histone | all | 0 (162) | 0 (162) |
| mapq0 | narrow_histone | paired-ended | 0 (87) | 0 (87) |
| mapq0 | narrow_histone | single-ended | 0 (75) | 0 (75) |
| readlen | broad_histone | all | 26 (3) | 1 (47) |
| readlen | broad_histone | paired-ended | 26 (3) | 29 (3) |
| readlen | broad_histone | single-ended | - | 1 (44) |
| readlen | control | all | - | n.t. (6) |
| readlen | control | single-ended | - | n.t. (6) |
| readlen | narrow_histone | all | 25 (6) | 3 (24) |
| readlen | narrow_histone | paired-ended | 25 (6) | 23 (6) |
| readlen | narrow_histone | single-ended | - | 3 (18) |


## Diagnosis (default set)

| assay | statistic | adjusted p | direction | size (syn median - real median, in real 5-95 % widths) | likely generator term |
|---|---|---|---|---|---|
| DNase-seq | w1_log1p_cpm_1kb | 0.046 | too high | 0.44 | signal-to-noise and library variation (1 kb value distribution) |
| H3K36me3 | map_slope | 0.014 | too high | 0.33 | mappability terms (map.* MAPQ and read-length strata) |
| H3K9me3 | gc_slope | 0.022 | too high | 0.04 | GC bias terms (lab.gc_lin, platform.gc_lin, gc_quad) |
| chipseq-control | acf_1kb | 0.004 | too low | -0.20 | peak width of the Average and library peak-height field |
| chipseq-control | acf_10kb | 0.004 | too low | -0.20 | library variation domain field (field_logsd, field_scale_bp) |
| chipseq-control | acf_100kb | 0.004 | too low | -0.20 | library variation domain field (field_logsd, field_scale_bp) |
| chipseq-control | gc_slope | 0.073 | too high | 0.01 | GC bias terms (lab.gc_lin, platform.gc_lin, gc_quad) |
| chipseq-control | w1_log1p_cpm_1kb | 0.017 | too low | -0.22 | signal-to-noise and library variation (1 kb value distribution) |
| chipseq-control | pearson_log1p_cpm_1kb | 0.013 | too low | -0.39 | library variation around the Average (between-cell similarity) |

Failed covariate components: depth, dedup, mapq, readlen. Not unwired in this round (see Analysis).

## Known limits of the check

- The check cannot tell H3K27me3, H3K36me3 or H3K27ac sets from H3K4me1 sets (power check, CALIBRATION_S.md). A pass in those assays says the set looks like one of these marks, not that it looks like the right one.
- The value-distribution statistics compare tracks after thinning to one depth; they do not see sparsity at matched depth.
- A real set fails at about 0.11 by construction (alpha 0.10 per assay), so one failing assay alone is weak evidence.

## Analysis

(written by hand below this line by the builder)

<!-- hand -->
Slurm jobs (Solar, 16 CPUs each): 513472 (effects diagnosis of round-3 set v6_r3, 4.1 min),
513474 (v6_r4, seed 1, 20.6 min), 513475 (v6_r4_s6, seed 6, 20.6 min), 513476 (v6_r4_ctrllv,
test arm, seed 1, 19.9 min), 513487 (effects diagnosis of v6_r4, 2.8 min). Allocated CPU time
3,920 + 19,808 + 19,808 + 19,088 + 2,672 = 65,296 CPU-s = 18.1 CPU-h
(`sacct -j 513472,513474,513475,513476,513487 -X -o JobID,CPUTimeRAW`). Code
`/project/compbio-lab/mfa76/t412/code_v6_C24r4` (commit f0c347fa), chr21 only (D32). Same cells,
views and allocation as rounds 2 and 3 (N_CELLS 18, N_EXTRA 3, 2 views). The crop arms draw from
the cell's random stream, so the base tracks of round 4 are new draws, not the round-3 tracks.

**Gate: fail in both seeds.** High-weight assays passing all layers: 4 and 2 (round 3: 3 and 3).
The mean is 3.0 in both rounds; the round-4 seed floor is 2. Failing (high-weight assay,
statistic) pairs: 9 and 17 (round 3: 14 and 10); mean +1.0, inside the seed floor (8). Count
model in-band 0.92 (unchanged). Round 4 changed no term of the base tracks, so no change of the
base-track layers was expected.

**Covariate effects: diagnosis.** `effects_diag.py` recomputes the per-pair values of
`qc2_effects.py score` (unchanged code) and keeps the setup of each pair; `diag_summary.py`
applies the score rule to subsets (table "Covariate effects by run type of the synthetic pair").

1. Depth (thinning). The depth arms are binomial thinnings of the deduplicated base fragments
   (`depth.thin_after_dedup` = 1), not redraws, and the real arms are thinned the same way (whole
   fragments, `align_views.thin_nested`). Split by run type, the single-end synthetic pairs pass
   all 34 statistics in every ChIP class at all three depths (both diagnosed sets; for example
   depth0.125 narrow histone 75 pairs, 0 fail). Every failure sits in the paired-end views
   (allocation views, PE 100 bp; 14 to 19 of 34 fail). Cause: in a paired-end track both mates of
   a fragment are extended over the same bins, so a bin moves in steps of 2 when a fragment is
   thinned out. The depth-matched null thins each count unit alone, so the low-count bins of a
   paired-end view lose more than the null (lr_map_0 at depth0.50: PE -0.09 to -0.13, SE 0.000).
   The real reference cannot test this: its ChIP depth pairs are single-end (histone 219 of 219,
   control 34 of 36). The 2 real paired-end control pairs show the same sign (lr_map_0 -0.024 at
   depth0.50, -0.18 at depth0.125; synthetic PE control -0.126 and -0.247), so the mechanism is
   real; its size is not testable on 2 pairs. This is a limit of the reference, not a generator
   defect; the generator and the scorer are unchanged.
2. Depth, ATAC-seq (4 real pairs, all paired-end). Real ATAC thinning has lr_map_0 -0.034
   (depth0.50) and -0.103 (depth0.125); synthetic ATAC 0.001 and 0.002. The generator draws ATAC
   cuts as independent units, so thinning removes cuts one at a time; real thinning removes the two
   cuts of a fragment together. This is a generator defect (ATAC is not high-weight). Not repaired
   in this round (two-repair cap); a repair draws ATAC fragments with two cut kernels.
3. Read length. The round-3 `readlen` pairs were all setup contrasts between two different
   libraries (two paired-end views of one cell, 100 bp Snyder vs 76 bp Bernstein: other lab, depth,
   enrichment and noise draws). The real `readlen` pairs are crops of one library (crop36, crop50,
   all single-end). The pair types differ, so the test was not like for like (round 3: 51 of 68
   and 30 of 34 statistics failed).
4. MAPQ 0. Fails on single-end and paired-end pairs alike: the added multi-mapping reads lower the
   gc_slope (DNase -0.14 and 0.05, broad histone -0.04 and 0.02) while real ones raise it (real
   5-95 %: DNase [0.30, 0.99], broad [0.16, 0.84]). `mapq0_lost` adds q0_uniform x mean rate with
   no GC curve; the likely cause is this flat part. Not measured, not repaired.
5. nodedup fails because dedup is unwired (round 2 decision); left as is.

**Repair 1: crop arms (read length).** New arms `crop36`, `crop50` (`synthgen.ARMS`,
`crop_applies`): for a single-end view longer than the crop, each deduplicated base fragment is
kept with probability map_table(crop length) / map_table(view length) of its start bin. The
measured basis is the fitted crop and run-type map terms already in the priors (`map.se_beta`,
`map.base_log_cal`, fitted on the real crop arms; priors_map.py); no parameter moved. Paired-end
views get no crop arm, because the real crop arms are single-end only. Old priors and arm lists
are bit-exact (digest tests pass; a new test checks the crop arm is a subset of the base and is
keyed `readlen`). Effect: `readlen` failing statistics 4 of 68 and 5 of 68 (round 3: 51 of 68 and
30 of 34). On the crop pairs alone, broad histone fails 1 of 34 (44 pairs), narrow histone 3 of 34
(18 pairs); the misses are at the edge of the real range (for example lr_sig_5 -0.0012 against
[-0.028, -0.0035]). The 3 and 6 remaining paired-end setup contrasts still fail 23 to 29 of 34 and
are in the class median. `readlen` still fails, by a few statistics in both seeds.

**Repair 2: none for depth.** See items 1 and 2.

**Test arm: library variation on chipseq-control only** (new key `library.var_only.<assay>`,
`synthgen.libvar_on`; the field keeps its own random stream, so the arm shares every other draw
with the default set). The long-range control statistics it targets move into the real interval:
acf_1kb 0.047 (default 0.030, real 0.049), acf_10kb 0.040 (0.025, real 0.039), acf_100kb 0.022
(0.012, real 0.024), w1_log1p_cpm_1kb 0.128 (0.116, real 0.148); all four pass. The control 1 kb
Pearson still fails (0.572, real 0.669) and gc_slope now fails (0.507, real 0.301). The control
fails 6 statistics in both arms. Set level: high-weight passing 3 (default 4, seed replicate 2);
failing pairs 12 (default 9, seed replicate 17). The change is inside the seed floor (2 assays, 8
pairs), so the test arm does not win beyond seed noise and the default stays the Average alone
(D31, D33). Caveat: the control seed spread is large (acf_25bp 0.32 at seed 1, 0.13 at seed 6), so
one seed per arm is weak evidence for the targeted statistics.

**Deviation.** As in rounds 2 and 3, the failed components depth, mapq and readlen are not
unwired: depth fails only on paired-end views the reference cannot test, and readlen now fails by
a few statistics. The gate still lists dedup (unwired; `realism2.py gate` does not know it).

**Not checked.** The ATAC fragment repair; the GC response of mapq0 reads; why the synthetic
single-end DNase depth pairs lose fewer non-zero bins than real (d_zero_frac 0.08 vs 0.18 at
depth0.50; the class passes on all pairs); crop arms of a second seed in the run-type split (only
v6_r3 and v6_r4 diagnosed); genome-wide (D32).
<!-- /hand -->

Ungated share: 0.000 (40 extrapolation cells)
Calibration: calibrated (qc2 calibrated, count model calibrated, effects calibrated)
Assays passing: 4 of 8 high-weight; 11 of 30 all
Gate: fail
