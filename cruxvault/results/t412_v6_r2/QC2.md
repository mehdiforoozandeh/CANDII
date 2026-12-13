# Generator version 6, round 2: QC v2 (set-level check)

Sets (Solar `/project/compbio-lab/mfa76/t412/synth/<set>`), chr21 only, 18 cells, 2 views, 3 extra assays per cell, arms depth0.50, depth0.25, depth0.125, mapq0, nodedup, allocation `tools/t412/fits/allocation.json`, priors `tools/t412/priors_v6_r2.json` (component dedup unwired), library variation off (D31). The QC v2 check: `tools/t412/realism2.py` with the calibrated set-level rule (held-out real pass rate 0.892, alpha 0.10; `cruxvault/results/t412_qc2_sets/CALIBRATION_S.md`).

## Arms

| set | arm | gate | high-weight passing (of 8) | all passing | failing high-weight assays | failed components |
|---|---|---|---|---|---|---|
| v6_r2 | Average alone, dedup unwired, seed 1 | fail | 1 | 7 of 30 | DNase-seq, H3K27ac, H3K36me3, H3K4me1, H3K4me3, H3K9me3, chipseq-control | depth, dedup, mapq, readlen |
| v6_r2_s6 | Average alone, dedup unwired, seed 6 (seed-noise replicate) | fail | 0 | 3 of 32 | DNase-seq, H3K27ac, H3K27me3, H3K36me3, H3K4me1, H3K4me3, H3K9me3, chipseq-control | depth, dedup, mapq, readlen |

Failing (high-weight assay, statistic) pairs, of 88; covariate-effect statistics failing, of those testable; count model, share of the mean grid inside the real band (mean over the 8 high-weight assays):

| set | failing pairs | depth0.50 | depth0.25 | depth0.125 | nodedup | mapq0 | readlen | count model in-band |
|---|---|---|---|---|---|---|---|---|
| v6_r2 | 20 | 64/170 | 60/170 | 60/170 | 39/170 | 9/136 | 49/68 | 0.93 |
| v6_r2_s6 | 22 | 59/170 | 55/170 | 57/170 | 40/170 | 11/136 | 28/34 | 0.91 |

Smallest adjusted p per high-weight assay (min over the 11 statistics; the assay fails a statistic when its adjusted p <= 0.10):

| assay | v6_r2 | v6_r2_s6 |
|---|---|---|
| DNase-seq | 0.003 | 0.003 |
| H3K27ac | 0.070 | 0.035 |
| H3K27me3 | 0.368 | 0.095 |
| H3K36me3 | 0.004 | 0.092 |
| H3K4me1 | 0.017 | 0.004 |
| H3K4me3 | 0.064 | 0.011 |
| H3K9me3 | 0.046 | 0.018 |
| chipseq-control | 0.004 | 0.003 |

## Failing statistics per arm (assay: statistic adjusted p, synthetic median vs real median)

**v6_r2**

- DNase-seq (high-weight): acf_25bp 0.008 (0.5940 vs 0.4028); acf_100bp 0.011 (0.4563 vs 0.3432); acf_1kb 0.008 (0.2301 vs 0.1161); acf_10kb 0.011 (0.1248 vs 0.0471); acf_100kb 0.003 (0.0980 vs 0.0302); gc_slope 0.003 (9.3760 vs 3.7957); w1_log1p_cpm_1kb 0.005 (0.3512 vs 0.2253)
- H2BK12ac: map_slope 0.090 (-0.6404 vs -0.8045)
- H3K27ac (high-weight): gc_slope 0.070 (6.3467 vs 5.4064)
- H3K36me3 (high-weight): map_slope 0.004 (-0.6361 vs -0.7520)
- H3K4me1 (high-weight): map_slope 0.017 (-0.6186 vs -0.7655)
- H3K4me3 (high-weight): acf_100kb 0.064 (0.0407 vs 0.0279); gc_slope 0.077 (8.2475 vs 6.7022)
- H3K9me3 (high-weight): gc_slope 0.046 (-0.4088 vs 0.2016)
- H4K8ac: acf_1kb 0.059 (0.3387 vs 0.1955); acf_10kb 0.059 (0.2201 vs 0.1467); acf_100kb 0.055 (0.1748 vs 0.1094); top1_share 0.035 (0.2505 vs 0.1391)
- chipseq-control (high-weight): acf_1kb 0.004 (0.0294 vs 0.0490); acf_10kb 0.004 (0.0238 vs 0.0391); acf_100kb 0.004 (0.0116 vs 0.0237); gc_slope 0.045 (0.6066 vs 0.3006); map_slope 0.072 (-0.6624 vs -0.7382); w1_log1p_cpm_1kb 0.017 (0.1151 vs 0.1482); pearson_log1p_cpm_1kb 0.013 (0.6010 vs 0.6686)

**v6_r2_s6**

- DNase-seq (high-weight): acf_25bp 0.045 (0.6439 vs 0.4877); acf_100bp 0.054 (0.5195 vs 0.4091); acf_1kb 0.013 (0.2534 vs 0.1365); acf_10kb 0.005 (0.1371 vs 0.0592); acf_100kb 0.003 (0.1078 vs 0.0391); gc_slope 0.003 (8.6407 vs 3.7689); w1_log1p_cpm_1kb 0.013 (0.3426 vs 0.2204)
- H2BK12ac: map_slope 0.029 (-0.5724 vs -0.7910)
- H3K27ac (high-weight): gc_slope 0.035 (7.6756 vs 5.4266)
- H3K27me3 (high-weight): map_slope 0.095 (-0.6393 vs -0.7334)
- H3K36me3 (high-weight): map_slope 0.092 (-0.6464 vs -0.7460)
- H3K4me1 (high-weight): map_slope 0.004 (-0.5880 vs -0.7754); pearson_log1p_cpm_1kb 0.065 (0.5133 vs 0.4282)
- H3K4me3 (high-weight): acf_25bp 0.017 (0.6166 vs 0.4287); acf_100kb 0.041 (0.0367 vs 0.0213); gc_slope 0.011 (9.6598 vs 6.7344); w1_log1p_cpm_1kb 0.094 (0.6363 vs 0.5731)
- H3K9me3 (high-weight): gc_slope 0.018 (-1.0640 vs 0.1498)
- H4K8ac: acf_100bp 0.079 (0.6924 vs 0.4647); acf_1kb 0.021 (0.3642 vs 0.2121); acf_10kb 0.024 (0.2399 vs 0.1565); acf_100kb 0.018 (0.1927 vs 0.1179); top1_share 0.004 (0.2782 vs 0.1145)
- chipseq-control (high-weight): acf_1kb 0.003 (0.0112 vs 0.0177); acf_10kb 0.003 (0.0097 vs 0.0148); acf_100kb 0.003 (0.0044 vs 0.0088); map_slope 0.026 (-0.6427 vs -0.7288); pearson_log1p_cpm_1kb 0.003 (0.4784 vs 0.5545)

## Default set (v6_r2): gate table per assay and layer

| assay | high-weight | syn | gated | real | set log2 depth | validity | marginals | correlation | count model | pass |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | no | 4 | 4 | 3 | 25.25 | pass | not run | not run | fail | fail |
| DNase-seq | yes | 20 | 20 | 16 | 23.00 | pass | fail | pass | pass | fail |
| H2AFZ | no | 6 | 6 | 6 | 22.25 | pass | pass | pass | pass | pass |
| H2AK5ac | no | 4 | 4 | 4 | 24.50 | pass | pass | pass | fail | fail |
| H2AK9ac | no | 4 | 4 | 1 | 25.00 | pass | not run | not run | fail | fail |
| H2BK12ac | no | 6 | 6 | 4 | 24.50 | pass | fail | pass | fail | fail |
| H2BK15ac | no | 8 | 8 | 3 | 23.00 | pass | pass | pass | pass | pass |
| H2BK20ac | no | 6 | 6 | 2 | 24.75 | pass | not run | not run | fail | fail |
| H3K14ac | no | 2 | 2 | 4 | 24.75 | pass | not run | not run | fail | fail |
| H3K23ac | no | 2 | 2 | 3 | 24.25 | pass | not run | not run | pass | fail |
| H3K23me2 | no | 6 | 6 | 2 | 23.75 | pass | not run | not run | fail | fail |
| H3K27ac | yes | 36 | 36 | 17 | 22.50 | pass | fail | pass | pass | fail |
| H3K27me3 | yes | 36 | 36 | 10 | 22.25 | pass | pass | pass | pass | pass |
| H3K36me3 | yes | 36 | 36 | 15 | 22.25 | pass | fail | pass | pass | fail |
| H3K4ac | no | 6 | 6 | 5 | 24.00 | pass | pass | pass | pass | pass |
| H3K4me1 | yes | 36 | 36 | 13 | 23.00 | pass | fail | pass | pass | fail |
| H3K4me2 | no | 6 | 6 | 6 | 23.00 | pass | pass | pass | pass | pass |
| H3K4me3 | yes | 36 | 36 | 23 | 23.00 | pass | fail | pass | pass | fail |
| H3K56ac | no | 2 | 2 | 3 | 23.75 | pass | not run | not run | fail | fail |
| H3K79me1 | no | 2 | 2 | 5 | 24.00 | pass | not run | not run | fail | fail |
| H3K79me2 | no | 4 | 4 | 5 | 23.00 | pass | pass | pass | pass | pass |
| H3K9me1 | no | 8 | 8 | 2 | 24.25 | pass | not run | not run | pass | fail |
| H3K9me3 | yes | 36 | 36 | 13 | 22.50 | pass | fail | pass | pass | fail |
| H3T11ph | no | 6 | 6 | 1 | 23.00 | pass | not run | not run | pass | fail |
| H4K12ac | no | 6 | 6 | 1 | 24.00 | pass | not run | not run | pass | fail |
| H4K20me1 | no | 4 | 4 | 2 | 24.25 | pass | not run | not run | pass | fail |
| H4K5ac | no | 4 | 4 | 3 | 24.50 | pass | not run | not run | fail | fail |
| H4K8ac | no | 8 | 8 | 5 | 23.25 | pass | fail | pass | fail | fail |
| H4K91ac | no | 8 | 8 | 4 | 22.00 | pass | pass | pass | pass | pass |
| chipseq-control | yes | 36 | 36 | 35 | 23.25 | pass | fail | fail | fail | fail |

## Covariate effects (qc2_effects.py score)

| effect | v6_r2 | v6_r2_s6 |
|---|---|---|
| depth0.50 | fail | fail |
| depth0.25 | fail | fail |
| depth0.125 | fail | fail |
| nodedup | fail | fail |
| mapq0 | fail | fail |
| readlen | fail | fail |
| runtype | not testable | not testable |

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

Only the 35 allocation cells are listed (the other setup cells are in the last table of v6_r2/QC2.md); the extrapolation count is in the line 'Ungated share' below. Tracks outside the real support are checked against real tracks at the nearest settings (D27); share of tracks so checked: 0.477.

## Comparison with the old sets under QC v2

| set | high-weight passing (of 8) | all passing | gate |
|---|---|---|---|
| v4_small | 3 | 6 of 27 | incomplete |
| v5_small | 0 | 0 of 27 | incomplete |
| v6_r2 | 1 | 7 of 30 | fail |
| v6_r2_s6 | 0 | 3 of 32 | fail |

## Round 2 against round 1

High-weight assays (of 8) passing each layer; failing (high-weight assay, statistic) pairs (of 88); count model in-band share (mean over the 8 high-weight assays). Round 1 rows are its Average-alone sets (the arm D31 kept). The seed floor is the difference between the two seeds of one round.

| set | arm | validity | marginals | correlation | count model | all layers | failing pairs | count model in-band |
|---|---|---|---|---|---|---|---|---|
| v6_r1_avg | round 1, Average alone, seed 1 | 8 | 0 | 5 | 1 | 0 | 32 | 0.64 |
| v6_r1_avg_s6 | round 1, Average alone, seed 6 | 8 | 1 | 5 | 1 | 0 | 30 | 0.64 |
| v6_r2 | Average alone, dedup unwired, seed 1 | 8 | 1 | 7 | 7 | 1 | 20 | 0.93 |
| v6_r2_s6 | Average alone, dedup unwired, seed 6 (seed-noise replicate) | 8 | 0 | 6 | 7 | 0 | 22 | 0.91 |

Mean failing pairs: round 1 31.0, round 2 21.0 (change -10.0); seed floor: round 1 2, round 2 2. Count model in-band: round 1 0.64, round 2 0.92 (seed floor 0.00 and 0.02).

## Count model by run type (Repair-B diagnosis)

Per track on chr21 (`diag_countmodel.py`): median over tracks of the share of grid points inside the assay's real band, of the share of nonzero bins with an even count (the paired-end mate doubling raises it), and of the Fano factor and zero fraction at three local-mean grid points. Real rows are the reference's own training tracks.

| assay | set | run type | tracks | in-band | even share | Fano at 0.04 | Fano at 0.40 | zero at 2.2 |
|---|---|---|---|---|---|---|---|---|
| DNase-seq | real | mixed | 1 | 0.57 | 0.40 | 1.80 | 1.60 | 0.25 |
| DNase-seq | real | paired-ended | 2 | 0.75 | 0.44 | 1.54 | 1.72 | 0.16 |
| DNase-seq | real | single-ended | 13 | 0.96 | 0.43 | 1.67 | 1.68 | 0.20 |
| DNase-seq | v6_r1_avg | paired-ended | 10 | 0.81 | 0.44 | 2.96 | 2.72 | 0.38 |
| DNase-seq | v6_r1_avg | single-ended | 10 | 0.70 | 0.42 | 3.05 | 3.07 | 0.44 |
| H3K27ac | real | single-ended | 17 | 0.92 | 0.39 | 1.61 | 1.72 | 0.23 |
| H3K27ac | v6_r1_avg | paired-ended | 19 | 0.54 | 0.60 | 4.21 | 4.26 | 0.47 |
| H3K27ac | v6_r1_avg | single-ended | 17 | 0.82 | 0.40 | 2.41 | 2.47 | 0.39 |
| H3K27me3 | real | single-ended | 10 | 0.87 | 0.39 | 1.87 | 1.77 | 0.25 |
| H3K27me3 | v6_r1_avg | paired-ended | 18 | 0.17 | 0.60 | 4.44 | 4.72 | 0.46 |
| H3K27me3 | v6_r1_avg | single-ended | 18 | 0.63 | 0.39 | 2.28 | 2.21 | 0.41 |
| H3K36me3 | real | single-ended | 15 | 0.86 | 0.33 | 1.38 | 1.43 | 0.26 |
| H3K36me3 | v6_r1_avg | paired-ended | 19 | 0.27 | 0.65 | 3.44 | 4.29 | 0.45 |
| H3K36me3 | v6_r1_avg | single-ended | 17 | 0.75 | 0.41 | 2.35 | 2.41 | 0.39 |
| H3K4me1 | real | single-ended | 13 | 0.82 | 0.37 | 1.52 | 1.69 | 0.26 |
| H3K4me1 | v6_r1_avg | paired-ended | 20 | 0.33 | 0.57 | 3.54 | 4.11 | 0.50 |
| H3K4me1 | v6_r1_avg | single-ended | 16 | 0.69 | 0.41 | 2.32 | 2.43 | 0.37 |
| H3K4me3 | real | single-ended | 23 | 0.84 | 0.36 | 1.60 | 1.63 | 0.29 |
| H3K4me3 | v6_r1_avg | paired-ended | 19 | 0.62 | 0.57 | 3.16 | 3.81 | 0.54 |
| H3K4me3 | v6_r1_avg | single-ended | 17 | 0.86 | 0.37 | 2.10 | 2.20 | 0.46 |
| H3K9me3 | real | single-ended | 13 | 0.86 | 0.43 | 1.78 | 1.93 | 0.22 |
| H3K9me3 | v6_r1_avg | paired-ended | 18 | 0.50 | 0.59 | 3.74 | 4.07 | 0.39 |
| H3K9me3 | v6_r1_avg | single-ended | 18 | 0.66 | 0.41 | 2.48 | 2.55 | 0.38 |
| chipseq-control | real | paired-ended | 2 | 0.65 | 0.50 | 2.50 | 3.15 | 0.29 |
| chipseq-control | real | single-ended | 33 | 0.94 | 0.43 | 1.80 | 1.76 | 0.21 |
| chipseq-control | v6_r1_avg | paired-ended | 18 | 0.23 | 0.57 | 3.45 | 3.84 | 0.31 |
| chipseq-control | v6_r1_avg | single-ended | 18 | 0.72 | 0.39 | 2.23 | 2.03 | 0.37 |
| DNase-seq | v6_r2 | paired-ended | 10 | 0.83 | 0.41 | 1.99 | 1.79 | 0.22 |
| DNase-seq | v6_r2 | single-ended | 10 | 0.83 | 0.41 | 2.98 | 2.36 | 0.28 |
| H3K27ac | v6_r2 | paired-ended | 19 | 0.75 | 0.56 | 2.62 | 2.81 | 0.36 |
| H3K27ac | v6_r2 | single-ended | 17 | 0.93 | 0.33 | 1.44 | 1.40 | 0.30 |
| H3K27me3 | v6_r2 | paired-ended | 18 | 0.65 | 0.55 | 2.78 | 3.09 | 0.33 |
| H3K27me3 | v6_r2 | single-ended | 18 | 0.74 | 0.36 | 1.66 | 1.72 | 0.28 |
| H3K36me3 | v6_r2 | paired-ended | 19 | 0.73 | 0.59 | 2.16 | 2.50 | 0.30 |
| H3K36me3 | v6_r2 | single-ended | 17 | 0.75 | 0.33 | 1.33 | 1.39 | 0.26 |
| H3K4me1 | v6_r2 | paired-ended | 20 | 0.62 | 0.54 | 2.37 | 2.67 | 0.36 |
| H3K4me1 | v6_r2 | single-ended | 16 | 0.76 | 0.38 | 1.41 | 1.54 | 0.25 |
| H3K4me3 | v6_r2 | paired-ended | 19 | 0.78 | 0.48 | 2.05 | 2.31 | 0.36 |
| H3K4me3 | v6_r2 | single-ended | 17 | 0.94 | 0.33 | 1.40 | 1.35 | 0.31 |
| H3K9me3 | v6_r2 | paired-ended | 18 | 0.79 | 0.56 | 2.41 | 2.50 | 0.28 |
| H3K9me3 | v6_r2 | single-ended | 18 | 0.68 | 0.39 | 1.70 | 1.61 | 0.27 |
| chipseq-control | v6_r2 | paired-ended | 18 | 0.67 | 0.58 | 2.53 | 2.56 | 0.18 |
| chipseq-control | v6_r2 | single-ended | 18 | 0.74 | 0.38 | 1.60 | 1.31 | 0.25 |


## Diagnosis (default set)

| assay | statistic | adjusted p | direction | size (syn median - real median, in real 5-95 % widths) | likely generator term |
|---|---|---|---|---|---|
| DNase-seq | acf_25bp | 0.008 | too high | 0.69 | NB noise trend and fragment extension (bin-to-bin smoothness) |
| DNase-seq | acf_100bp | 0.011 | too high | 0.47 | fragment extension and peak width of the Average |
| DNase-seq | acf_1kb | 0.008 | too high | 0.70 | peak width of the Average and library peak-height field |
| DNase-seq | acf_10kb | 0.011 | too high | 0.75 | library variation domain field (field_logsd, field_scale_bp) |
| DNase-seq | acf_100kb | 0.003 | too high | 0.91 | library variation domain field (field_logsd, field_scale_bp) |
| DNase-seq | gc_slope | 0.003 | too high | 1.15 | GC bias terms (lab.gc_lin, platform.gc_lin, gc_quad) |
| DNase-seq | w1_log1p_cpm_1kb | 0.005 | too high | 0.80 | signal-to-noise and library variation (1 kb value distribution) |
| H3K27ac | gc_slope | 0.070 | too high | 0.09 | GC bias terms (lab.gc_lin, platform.gc_lin, gc_quad) |
| H3K36me3 | map_slope | 0.004 | too high | 0.31 | mappability terms (map.* MAPQ and read-length strata) |
| H3K4me1 | map_slope | 0.017 | too high | 0.29 | mappability terms (map.* MAPQ and read-length strata) |
| H3K4me3 | acf_100kb | 0.064 | too high | 0.26 | library variation domain field (field_logsd, field_scale_bp) |
| H3K4me3 | gc_slope | 0.077 | too high | 0.13 | GC bias terms (lab.gc_lin, platform.gc_lin, gc_quad) |
| H3K9me3 | gc_slope | 0.046 | too low | -0.05 | GC bias terms (lab.gc_lin, platform.gc_lin, gc_quad) |
| chipseq-control | acf_1kb | 0.004 | too low | -0.21 | peak width of the Average and library peak-height field |
| chipseq-control | acf_10kb | 0.004 | too low | -0.21 | library variation domain field (field_logsd, field_scale_bp) |
| chipseq-control | acf_100kb | 0.004 | too low | -0.20 | library variation domain field (field_logsd, field_scale_bp) |
| chipseq-control | gc_slope | 0.045 | too high | 0.03 | GC bias terms (lab.gc_lin, platform.gc_lin, gc_quad) |
| chipseq-control | map_slope | 0.072 | too high | 0.16 | mappability terms (map.* MAPQ and read-length strata) |
| chipseq-control | w1_log1p_cpm_1kb | 0.017 | too low | -0.22 | signal-to-noise and library variation (1 kb value distribution) |
| chipseq-control | pearson_log1p_cpm_1kb | 0.013 | too low | -0.39 | library variation around the Average (between-cell similarity) |

Failed covariate components: depth, dedup, mapq, readlen. The next round unwires each (plan: Outcome of each gate status).

## Known limits of the check

- The check cannot tell H3K27me3, H3K36me3 or H3K27ac sets from H3K4me1 sets (power check, CALIBRATION_S.md). A pass in those assays says the set looks like one of these marks, not that it looks like the right one.
- The value-distribution statistics compare tracks after thinning to one depth; they do not see sparsity at matched depth.
- A real set fails at about 0.11 by construction (alpha 0.10 per assay), so one failing assay alone is weak evidence.

## Analysis

(written by hand below this line by the builder)

<!-- hand -->
Slurm jobs (Solar, 16 CPUs each): 513463 (v6_r2, seed 1, 19.5 min), 513464 (v6_r2_s6, seed 6,
20.3 min), diagnosis 513462 (round-1 set v6_r1_avg) and 513465 (v6_r2). Allocated CPU time
352 + 18,752 + 19,504 + 224 = 38,832 CPU-s = 10.8 CPU-h (sacct CPUTimeRAW); 40.5 min summed
wall time. Code `/project/compbio-lab/mfa76/t412/code_v6_C24r2`, chr21 only (D32).

**Gate: fail in both seeds.** High-weight assays passing all layers: 1 (H3K27me3) at seed 1 and
0 at seed 6, against 0 and 0 in round 1. This rise of 1 is within the seed floor (the two round-2
seeds differ by 1), so the count of passing assays did not rise beyond seed noise. The layers
moved by far more than seed noise. First, the count model passes in 7 of 8 high-weight assays at
both seeds (round 1: 1 of 8 at both seeds); the in-band share rose from 0.64 to 0.92 (seed floor
0.00 and 0.02). Second, the failing (high-weight assay, statistic) pairs fell from 32 and 30 to 20
and 22 (change -10; seed floor 2 in each round). Third, acf_25bp fails in 1 and 2 high-weight
assays (round 1: 7 at both seeds). Fourth, the nodedup effect fails 39 and 40 of 170 statistics
(round 1: 138 and 135).

**Bug fix (not a repair).** `plan_cells` drew H3F3A, an assay with no fold-free Average, as an
extra assay, and `generate` stopped with KeyError 'H3F3A' at seed 0 (round-1 jobs 513390,
513391). `plan_cells` now takes the set of assays with an Average and replaces a drawn assay
without one from its own random stream ([seed, 7, 1, cell]). A plan that drew no such assay is
unchanged: the round-1 seeds 1 and 6 give identical plans, and the version-5 digest tests pass.
Seeds 1 and 6 were kept so that round 2 matches round 1 cell for cell.

**Repair A: dedup unwired** (`priors_v6.py build --unwire dedup`; `dedup.positions_per_bin` 40 to
0, `dup.<class>.rate` back to the version-4 values; the bounded nuisance draws are unchanged,
D18). Reason: the dedup component failed its effect test in round 1, and C21's ablation
(`t412_qc2_ablation/ABLATION_QC2.md`, `Unwire: dedup`) showed that the dedup transform raises
acf_25bp above real in 8 of 8 high-weight assays. Measured basis: the version-4 values, which are
the plan's rule for an unwired component.

**Repair B: no second change; Repair A fixed it.** Diagnosis in code, in order:
1. Paired-end mate doubling. The generator adds each paired-end ChIP fragment through both mate
   windows, as EXT_RULE does for real tracks (`extended_counts.py`). The doubling is by design
   (test `test_pe_fragments_carry_the_fitted_dispersion_and_the_mates_double_them`). At a flat
   rate with no dedup, a single-end view has Fano 1.0 and a paired-end view 1.85 (local
   simulation of `ViewSim`).
2. The dedup cap. `ViewSim._dedup` replaces the n reads of a bin with a fresh draw
   Binomial(P, 1 - exp(-n/P)). Its mean is about n, but its variance given n is about n, and it can
   exceed n. At a flat rate of 0.05 units per bin, with P = 40 (P x 100 for paired-end ChIP), the
   cap raised the coverage Fano factor from 1.02 to 1.89 (single-end ChIP), from 1.86 to 3.42
   (paired-end ChIP) and from 1.03 to 2.02 (DNase-seq). It also kept more reads than it had in
   1.3 % of bins. That is the "too many zeros, Fano too high, never too low" signature of round 1.
   The cap therefore acts at every depth, not only where the bins saturate.
3. Measured on the sets (table "Count model by run type"): the synthetic single-end ChIP tracks
   had a low-mean Fano of 2.1 to 2.5 in round 1 and 1.3 to 1.7 in round 2 (real single-end 1.4 to
   1.9). Their in-band share rose to 0.68 to 0.94.
Repair A removes the cap, so no second change was made, per the brief.

**What still fails, and why.**
- The count model of the paired-end tracks. Every real histone reference track is single-end
  (91 of 91 training tracks of the six high-weight histone assays on chr21); the control has 2
  paired-end tracks of 35. The synthetic paired-end tracks (the allocation views, about half of
  each assay) still carry the mate doubling (even share 0.48 to 0.59 against 0.33 to 0.39 for
  synthetic single-end tracks), and their in-band share is 0.62 to 0.79. The two real paired-end
  controls have an even share of 0.50 and a Fano factor of 2.5 and 3.2 at local means 0.04 and
  0.40, close to the synthetic paired-end controls (0.58; 2.5 and 2.6). This is a limit of the reference (no paired-end histone track
  to compare against), not a measured generator defect. The control is the one high-weight assay
  whose count model still fails (both seeds).
- Marginals: gc_slope too steep (DNase-seq about 9 against 3.8; H3K27ac and H3K4me3) or
  wrong-signed (H3K9me3); map_slope too shallow (H3K36me3, H3K4me1, control); long-range
  autocorrelation too high in DNase-seq and too low in the control. These were in round 1 too.
- Covariate effects: depth, mapq and readlen fail in both rounds, so the next round unwires them
  (plan: Outcome of each gate status). The gate still lists dedup as a failed component:
  `realism2.py gate` reads the nodedup arm and does not know the component is unwired. The
  plan's rule counts only wired components, so this listing does not change the status here
  (depth, mapq and readlen fail anyway), but the gate code does not apply the rule.

**Deviations.** None from the generation settings of round 1 (N_CELLS 18, N_EXTRA 3, 2 views,
the same arms and allocation), apart from the repair and the arm (D31). The diagnosis script
(`diag_countmodel.py`) is new and reads only the reference's own training rows.
<!-- /hand -->

Ungated share: 0.000 (40 extrapolation cells)
Calibration: calibrated (qc2 calibrated, count model calibrated, effects calibrated)
Assays passing: 1 of 8 high-weight; 7 of 30 all
Gate: fail
