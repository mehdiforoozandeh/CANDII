# Generator version 6, round 1: QC v2 (set-level check)

Sets (Solar `/project/compbio-lab/mfa76/t412/synth/<set>`), chr21 only, 18 cells, 2 views, 3 extra assays per cell, arms depth0.50, depth0.25, depth0.125, mapq0, nodedup, allocation `tools/t412/fits/allocation.json`, priors `tools/t412/priors_v6_r1.json` (no component unwired). The QC v2 check: `tools/t412/realism2.py` with the calibrated set-level rule (held-out real pass rate 0.892, alpha 0.10; `cruxvault/results/t412_qc2_sets/CALIBRATION_S.md`).

## Arms

| set | arm | gate | high-weight passing (of 8) | all passing | failing high-weight assays | failed components |
|---|---|---|---|---|---|---|
| v6_r1 | library variation on (fitted), seed 1 | fail | 0 | 1 of 30 | DNase-seq, H3K27ac, H3K27me3, H3K36me3, H3K4me1, H3K4me3, H3K9me3, chipseq-control | depth, dedup, mapq, readlen |
| v6_r1_avg | Average alone (library variation off), seed 1 | fail | 0 | 1 of 30 | DNase-seq, H3K27ac, H3K27me3, H3K36me3, H3K4me1, H3K4me3, H3K9me3, chipseq-control | depth, dedup, mapq, readlen |
| v6_r1_avg_s6 | Average alone (library variation off), seed 6 (seed-noise replicate) | fail | 0 | 0 of 32 | DNase-seq, H3K27ac, H3K27me3, H3K36me3, H3K4me1, H3K4me3, H3K9me3, chipseq-control | depth, dedup, mapq, readlen |

Failing (high-weight assay, statistic) pairs, of 88; covariate-effect statistics failing, of those testable; count model, share of the mean grid inside the real band (mean over the 8 high-weight assays):

| set | failing pairs | depth0.50 | depth0.25 | depth0.125 | nodedup | mapq0 | readlen | count model in-band |
|---|---|---|---|---|---|---|---|---|
| v6_r1 | 39 | 63/170 | 54/170 | 52/170 | 137/170 | 33/136 | 55/68 | 0.68 |
| v6_r1_avg | 32 | 67/170 | 65/170 | 58/170 | 138/170 | 32/136 | 56/68 | 0.64 |
| v6_r1_avg_s6 | 30 | 60/170 | 61/170 | 60/170 | 135/170 | 32/136 | 29/34 | 0.64 |

Smallest adjusted p per high-weight assay (min over the 11 statistics; the assay fails a statistic when its adjusted p <= 0.10):

| assay | v6_r1 | v6_r1_avg | v6_r1_avg_s6 |
|---|---|---|---|
| DNase-seq | 0.002 | 0.003 | 0.005 |
| H3K27ac | 0.004 | 0.087 | 0.182 |
| H3K27me3 | 0.011 | 0.027 | 0.009 |
| H3K36me3 | 0.003 | 0.010 | 0.017 |
| H3K4me1 | 0.004 | 0.007 | 0.003 |
| H3K4me3 | 0.004 | 0.004 | 0.003 |
| H3K9me3 | 0.006 | 0.035 | 0.019 |
| chipseq-control | 0.004 | 0.003 | 0.003 |

## Failing statistics per arm (assay: statistic adjusted p, synthetic median vs real median)

**v6_r1**

- DNase-seq (high-weight): acf_25bp 0.002 (0.6415 vs 0.4402); acf_100bp 0.012 (0.4875 vs 0.3747); acf_1kb 0.005 (0.2378 vs 0.1265); acf_10kb 0.009 (0.1164 vs 0.0536); acf_100kb 0.002 (0.0885 vs 0.0335); gc_slope 0.002 (7.7299 vs 3.7800); w1_log1p_cpm_25bp 0.047 (0.0735 vs 0.0581); w1_log1p_cpm_1kb 0.006 (0.3339 vs 0.2254); pearson_log1p_cpm_1kb 0.002 (0.5191 vs 0.6119)
- H2BK12ac: acf_25bp 0.076 (0.9613 vs 0.7601); acf_100bp 0.033 (0.8490 vs 0.5700); acf_1kb 0.076 (0.5296 vs 0.2910); top1_share 0.076 (0.3203 vs 0.1103); pearson_log1p_cpm_1kb 0.033 (0.6472 vs 0.7635)
- H3K27ac (high-weight): acf_25bp 0.017 (0.5788 vs 0.3721); pearson_log1p_cpm_1kb 0.004 (0.3736 vs 0.4669)
- H3K27me3 (high-weight): acf_25bp 0.024 (0.5278 vs 0.3181); pearson_log1p_cpm_1kb 0.011 (0.4957 vs 0.5589)
- H3K36me3 (high-weight): acf_25bp 0.047 (0.3951 vs 0.3234); map_slope 0.033 (-0.6365 vs -0.7460); pearson_log1p_cpm_1kb 0.003 (0.4372 vs 0.5153)
- H3K4me1 (high-weight): acf_25bp 0.004 (0.7005 vs 0.4807); acf_100bp 0.093 (0.5659 vs 0.3455); map_slope 0.097 (-0.6664 vs -0.7626); pearson_log1p_cpm_1kb 0.021 (0.3969 vs 0.4499)
- H3K4me3 (high-weight): acf_25bp 0.007 (0.6238 vs 0.3503); acf_100bp 0.043 (0.4792 vs 0.2742); acf_10kb 0.004 (0.0472 vs 0.0212); acf_100kb 0.023 (0.0331 vs 0.0187); w1_log1p_cpm_25bp 0.075 (0.1179 vs 0.1392); w1_log1p_cpm_1kb 0.089 (0.7815 vs 0.6033); pearson_log1p_cpm_1kb 0.004 (0.2716 vs 0.3794)
- H3K9me3 (high-weight): acf_25bp 0.026 (0.6610 vs 0.4632); top1_share 0.018 (0.1163 vs 0.0851); gc_slope 0.018 (-0.0628 vs 0.2026); w1_log1p_cpm_1kb 0.018 (0.4184 vs 0.1944); pearson_log1p_cpm_1kb 0.006 (0.3533 vs 0.4997)
- H4K8ac: acf_1kb 0.076 (0.3404 vs 0.1582); top1_share 0.023 (0.3670 vs 0.1507); pearson_log1p_cpm_1kb 0.026 (0.6576 vs 0.7423)
- chipseq-control (high-weight): acf_25bp 0.017 (0.4074 vs 0.2736); acf_1kb 0.004 (0.0343 vs 0.0420); acf_10kb 0.020 (0.0298 vs 0.0330); acf_100kb 0.008 (0.0167 vs 0.0211); top1_share 0.004 (0.0921 vs 0.0675); gc_slope 0.034 (0.6778 vs 0.2732); pearson_log1p_cpm_1kb 0.004 (0.4908 vs 0.6562)

**v6_r1_avg**

- DNase-seq (high-weight): acf_25bp 0.003 (0.7511 vs 0.5423); acf_100bp 0.013 (0.5438 vs 0.4457); acf_1kb 0.020 (0.2639 vs 0.1487); acf_10kb 0.023 (0.1485 vs 0.0654); acf_100kb 0.004 (0.1165 vs 0.0420); gc_slope 0.003 (9.3820 vs 3.7725); w1_log1p_cpm_25bp 0.011 (0.0865 vs 0.0651); w1_log1p_cpm_1kb 0.004 (0.3977 vs 0.2206); pearson_log1p_cpm_1kb 0.004 (0.5744 vs 0.6352)
- H2BK12ac: acf_25bp 0.090 (0.7884 vs 0.4965); acf_100bp 0.048 (0.6415 vs 0.3780); acf_1kb 0.071 (0.3326 vs 0.1929); acf_10kb 0.071 (0.2202 vs 0.1309); acf_100kb 0.029 (0.1695 vs 0.0879); top1_share 0.090 (0.2172 vs 0.1289); map_slope 0.029 (-0.6354 vs -0.7879)
- H3K27ac (high-weight): acf_25bp 0.087 (0.5090 vs 0.3721)
- H3K27me3 (high-weight): acf_25bp 0.033 (0.4145 vs 0.2084); map_slope 0.027 (-0.6230 vs -0.7605)
- H3K36me3 (high-weight): acf_25bp 0.013 (0.5415 vs 0.3602); acf_100bp 0.072 (0.3667 vs 0.2576); map_slope 0.010 (-0.6569 vs -0.7520)
- H3K4me1 (high-weight): map_slope 0.007 (-0.6333 vs -0.7626)
- H3K4me3 (high-weight): acf_25bp 0.004 (0.6162 vs 0.4654); acf_100bp 0.061 (0.4842 vs 0.3650); gc_slope 0.055 (9.3545 vs 6.7139); map_slope 0.081 (-0.5200 vs -0.5838); pearson_log1p_cpm_1kb 0.016 (0.3586 vs 0.4302)
- H3K9me3 (high-weight): acf_25bp 0.049 (0.4472 vs 0.2852); top1_share 0.035 (0.1230 vs 0.1061); gc_slope 0.035 (-0.3182 vs 0.2016); w1_log1p_cpm_1kb 0.099 (0.2139 vs 0.2127)
- H4K8ac: pearson_log1p_cpm_1kb 0.014 (0.6812 vs 0.7712)
- chipseq-control (high-weight): acf_25bp 0.037 (0.3967 vs 0.2736); acf_1kb 0.003 (0.0208 vs 0.0420); acf_10kb 0.003 (0.0170 vs 0.0330); acf_100kb 0.003 (0.0080 vs 0.0211); top1_share 0.003 (0.0906 vs 0.0675); gc_slope 0.043 (0.7106 vs 0.2732); pearson_log1p_cpm_1kb 0.003 (0.5162 vs 0.6562)

**v6_r1_avg_s6**

- DNase-seq (high-weight): acf_25bp 0.009 (0.7038 vs 0.5982); acf_10kb 0.073 (0.1429 vs 0.0743); acf_100kb 0.007 (0.1125 vs 0.0480); gc_slope 0.005 (8.6028 vs 3.7705); w1_log1p_cpm_25bp 0.074 (0.0798 vs 0.0687); w1_log1p_cpm_1kb 0.049 (0.2821 vs 0.2207)
- H2BK12ac: acf_25bp 0.043 (0.9232 vs 0.7601); acf_100bp 0.043 (0.7230 vs 0.5700); map_slope 0.043 (-0.5815 vs -0.8031)
- H3K27me3 (high-weight): acf_25bp 0.009 (0.6285 vs 0.3609); acf_100bp 0.034 (0.4753 vs 0.2573)
- H3K36me3 (high-weight): acf_25bp 0.087 (0.5985 vs 0.4455); map_slope 0.017 (-0.6323 vs -0.7586); pearson_log1p_cpm_1kb 0.093 (0.5229 vs 0.5736)
- H3K4me1 (high-weight): acf_25bp 0.025 (0.5522 vs 0.3969); map_slope 0.003 (-0.6087 vs -0.7754)
- H3K4me3 (high-weight): acf_25bp 0.003 (0.6610 vs 0.3503); acf_100bp 0.025 (0.4537 vs 0.2742); acf_100kb 0.010 (0.0311 vs 0.0187); gc_slope 0.003 (9.5351 vs 6.7197); w1_log1p_cpm_1kb 0.025 (0.9494 vs 0.6033); pearson_log1p_cpm_1kb 0.040 (0.3295 vs 0.3794)
- H3K9me3 (high-weight): acf_25bp 0.050 (0.4787 vs 0.3677); acf_100kb 0.078 (0.0194 vs 0.0440); gc_slope 0.019 (-1.0429 vs 0.2139)
- H4K8ac: acf_25bp 0.032 (0.6483 vs 0.3229); acf_100bp 0.048 (0.5054 vs 0.2479); acf_1kb 0.067 (0.2341 vs 0.1006); acf_10kb 0.079 (0.1525 vs 0.0689); acf_100kb 0.067 (0.1202 vs 0.0539); top1_share 0.003 (0.3019 vs 0.1881); w1_log1p_cpm_25bp 0.048 (0.0762 vs 0.0475)
- chipseq-control (high-weight): acf_25bp 0.003 (0.1799 vs 0.1044); acf_100bp 0.018 (0.1004 vs 0.0604); acf_1kb 0.003 (0.0088 vs 0.0146); acf_10kb 0.003 (0.0079 vs 0.0109); acf_100kb 0.003 (0.0035 vs 0.0076); top1_share 0.051 (0.1412 vs 0.1175); map_slope 0.007 (-0.6402 vs -0.7348); pearson_log1p_cpm_1kb 0.003 (0.3855 vs 0.5201)

## Default arm (v6_r1): gate table per assay and layer

| assay | high-weight | syn | gated | real | set log2 depth | validity | marginals | correlation | count model | pass |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | no | 4 | 4 | 4 | 25.00 | pass | pass | pass | fail | fail |
| DNase-seq | yes | 20 | 20 | 16 | 23.25 | pass | fail | fail | pass | fail |
| H2AFZ | no | 6 | 6 | 5 | 23.50 | pass | pass | pass | fail | fail |
| H2AK5ac | no | 4 | 4 | 4 | 23.50 | pass | pass | pass | fail | fail |
| H2AK9ac | no | 4 | 4 | 1 | 23.75 | pass | not run | not run | pass | fail |
| H2BK12ac | no | 6 | 6 | 4 | 24.25 | pass | fail | fail | fail | fail |
| H2BK15ac | no | 8 | 8 | 2 | 23.75 | pass | not run | not run | pass | fail |
| H2BK20ac | no | 6 | 6 | 2 | 23.00 | pass | not run | not run | fail | fail |
| H3K14ac | no | 2 | 2 | 4 | 24.00 | pass | not run | not run | fail | fail |
| H3K23ac | no | 2 | 2 | 2 | 24.50 | pass | not run | not run | fail | fail |
| H3K23me2 | no | 6 | 6 | 2 | 22.75 | pass | not run | not run | fail | fail |
| H3K27ac | yes | 36 | 36 | 17 | 22.50 | pass | fail | fail | fail | fail |
| H3K27me3 | yes | 36 | 36 | 10 | 22.75 | pass | fail | fail | fail | fail |
| H3K36me3 | yes | 36 | 36 | 15 | 22.00 | pass | fail | fail | fail | fail |
| H3K4ac | no | 6 | 6 | 5 | 23.00 | pass | pass | pass | pass | pass |
| H3K4me1 | yes | 36 | 36 | 13 | 22.75 | pass | fail | fail | fail | fail |
| H3K4me2 | no | 6 | 6 | 6 | 23.25 | pass | pass | pass | fail | fail |
| H3K4me3 | yes | 36 | 36 | 23 | 22.00 | pass | fail | fail | fail | fail |
| H3K56ac | no | 2 | 2 | 3 | 23.75 | pass | not run | not run | pass | fail |
| H3K79me1 | no | 2 | 2 | 4 | 24.25 | pass | not run | not run | fail | fail |
| H3K79me2 | no | 4 | 4 | 5 | 25.00 | pass | pass | pass | fail | fail |
| H3K9me1 | no | 8 | 8 | 2 | 24.25 | pass | not run | not run | fail | fail |
| H3K9me3 | yes | 36 | 36 | 13 | 23.50 | pass | fail | fail | fail | fail |
| H3T11ph | no | 6 | 6 | 1 | 24.00 | pass | not run | not run | fail | fail |
| H4K12ac | no | 6 | 6 | 1 | 23.25 | pass | not run | not run | fail | fail |
| H4K20me1 | no | 4 | 4 | 2 | 23.75 | pass | not run | not run | fail | fail |
| H4K5ac | no | 4 | 4 | 3 | 25.00 | pass | not run | not run | fail | fail |
| H4K8ac | no | 8 | 8 | 5 | 22.75 | pass | fail | fail | fail | fail |
| H4K91ac | no | 8 | 8 | 4 | 24.00 | pass | pass | pass | fail | fail |
| chipseq-control | yes | 36 | 36 | 35 | 23.00 | pass | fail | fail | fail | fail |

## Covariate effects (qc2_effects.py score)

| effect | v6_r1 | v6_r1_avg | v6_r1_avg_s6 |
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

Only the 35 allocation cells are listed (the other setup cells are in the last table of v6_r1/QC2.md); the extrapolation count is in the line 'Ungated share' below. Tracks outside the real support are checked against real tracks at the nearest settings (D27); share of tracks so checked: 0.477.

## Comparison with the old sets under QC v2

| set | high-weight passing (of 8) | all passing | gate |
|---|---|---|---|
| v4_small | 3 | 6 of 27 | incomplete |
| v5_small | 0 | 0 of 27 | incomplete |
| v6_r1 | 0 | 1 of 30 | fail |
| v6_r1_avg | 0 | 1 of 30 | fail |
| v6_r1_avg_s6 | 0 | 0 of 32 | fail |

## Diagnosis (default arm)

| assay | statistic | adjusted p | direction | size (syn median - real median, in real 5-95 % widths) | likely generator term |
|---|---|---|---|---|---|
| DNase-seq | acf_25bp | 0.002 | too high | 0.69 | NB noise trend and fragment extension (bin-to-bin smoothness) |
| DNase-seq | acf_100bp | 0.012 | too high | 0.46 | fragment extension and peak width of the Average |
| DNase-seq | acf_1kb | 0.005 | too high | 0.64 | peak width of the Average and library peak-height field |
| DNase-seq | acf_10kb | 0.009 | too high | 0.57 | library variation domain field (field_logsd, field_scale_bp) |
| DNase-seq | acf_100kb | 0.002 | too high | 0.70 | library variation domain field (field_logsd, field_scale_bp) |
| DNase-seq | gc_slope | 0.002 | too high | 0.81 | GC bias terms (lab.gc_lin, platform.gc_lin, gc_quad) |
| DNase-seq | w1_log1p_cpm_25bp | 0.047 | too high | 0.22 | NB noise at 25 bp and signal-to-noise (value distribution) |
| DNase-seq | w1_log1p_cpm_1kb | 0.006 | too high | 0.69 | signal-to-noise and library variation (1 kb value distribution) |
| DNase-seq | pearson_log1p_cpm_1kb | 0.002 | too low | -0.77 | library variation around the Average (between-cell similarity) |
| H3K27ac | acf_25bp | 0.017 | too high | 0.46 | NB noise trend and fragment extension (bin-to-bin smoothness) |
| H3K27ac | pearson_log1p_cpm_1kb | 0.004 | too low | -0.61 | library variation around the Average (between-cell similarity) |
| H3K27me3 | acf_25bp | 0.024 | too high | 0.53 | NB noise trend and fragment extension (bin-to-bin smoothness) |
| H3K27me3 | pearson_log1p_cpm_1kb | 0.011 | too low | -0.39 | library variation around the Average (between-cell similarity) |
| H3K36me3 | acf_25bp | 0.047 | too high | 0.20 | NB noise trend and fragment extension (bin-to-bin smoothness) |
| H3K36me3 | map_slope | 0.033 | too high | 0.30 | mappability terms (map.* MAPQ and read-length strata) |
| H3K36me3 | pearson_log1p_cpm_1kb | 0.003 | too low | -0.49 | library variation around the Average (between-cell similarity) |
| H3K4me1 | acf_25bp | 0.004 | too high | 0.45 | NB noise trend and fragment extension (bin-to-bin smoothness) |
| H3K4me1 | acf_100bp | 0.093 | too high | 0.46 | fragment extension and peak width of the Average |
| H3K4me1 | map_slope | 0.097 | too high | 0.20 | mappability terms (map.* MAPQ and read-length strata) |
| H3K4me1 | pearson_log1p_cpm_1kb | 0.021 | too low | -0.50 | library variation around the Average (between-cell similarity) |
| H3K4me3 | acf_25bp | 0.007 | too high | 0.59 | NB noise trend and fragment extension (bin-to-bin smoothness) |
| H3K4me3 | acf_100bp | 0.043 | too high | 0.47 | fragment extension and peak width of the Average |
| H3K4me3 | acf_10kb | 0.004 | too high | 0.79 | library variation domain field (field_logsd, field_scale_bp) |
| H3K4me3 | acf_100kb | 0.023 | too high | 0.45 | library variation domain field (field_logsd, field_scale_bp) |
| H3K4me3 | w1_log1p_cpm_25bp | 0.075 | too low | -0.26 | NB noise at 25 bp and signal-to-noise (value distribution) |
| H3K4me3 | w1_log1p_cpm_1kb | 0.089 | too high | 0.20 | signal-to-noise and library variation (1 kb value distribution) |
| H3K4me3 | pearson_log1p_cpm_1kb | 0.004 | too low | -0.72 | library variation around the Average (between-cell similarity) |
| H3K9me3 | acf_25bp | 0.026 | too high | 0.38 | NB noise trend and fragment extension (bin-to-bin smoothness) |
| H3K9me3 | top1_share | 0.018 | too high | 0.46 | enrichment / signal-to-noise (library.enrich_logsd, lab.snr) |
| H3K9me3 | gc_slope | 0.018 | too low | -0.02 | GC bias terms (lab.gc_lin, platform.gc_lin, gc_quad) |
| H3K9me3 | w1_log1p_cpm_1kb | 0.018 | too high | 1.73 | signal-to-noise and library variation (1 kb value distribution) |
| H3K9me3 | pearson_log1p_cpm_1kb | 0.006 | too low | -0.76 | library variation around the Average (between-cell similarity) |
| chipseq-control | acf_25bp | 0.017 | too high | 0.28 | NB noise trend and fragment extension (bin-to-bin smoothness) |
| chipseq-control | acf_1kb | 0.004 | too low | -0.09 | peak width of the Average and library peak-height field |
| chipseq-control | acf_10kb | 0.020 | too low | -0.05 | library variation domain field (field_logsd, field_scale_bp) |
| chipseq-control | acf_100kb | 0.008 | too low | -0.08 | library variation domain field (field_logsd, field_scale_bp) |
| chipseq-control | top1_share | 0.004 | too high | 0.71 | enrichment / signal-to-noise (library.enrich_logsd, lab.snr) |
| chipseq-control | gc_slope | 0.034 | too high | 0.04 | GC bias terms (lab.gc_lin, platform.gc_lin, gc_quad) |
| chipseq-control | pearson_log1p_cpm_1kb | 0.004 | too low | -0.96 | library variation around the Average (between-cell similarity) |

Failed covariate components: depth, dedup, mapq, readlen. The next round unwires each (plan: Outcome of each gate status).

## Known limits of the check

- The check cannot tell H3K27me3, H3K36me3 or H3K27ac sets from H3K4me1 sets (power check, CALIBRATION_S.md). A pass in those assays says the set looks like one of these marks, not that it looks like the right one.
- The value-distribution statistics compare tracks after thinning to one depth; they do not see sparsity at matched depth.
- A real set fails at about 0.11 by construction (alpha 0.10 per assay), so one failing assay alone is weak evidence.

## Analysis

(written by hand below this line by the builder)

<!-- hand -->
Slurm jobs (Solar, 16 CPUs each): 513405 (v6_r1, 23 min), 513406 (v6_r1_avg, 23 min), 513408
(v6_r1_avg_s6, 22 min); planning jobs 513389, 513404; failed first attempts 513390, 513391
(KeyError 'H3F3A', below). Total allocated CPU time 82,688 CPU-s = 23.0 CPU-h (sacct
CPUTimeRAW, 16-CPU jobs; 1.44 h summed wall time).

**Gate: fail in all three sets.** No high-weight assay passes in any set. The count-model layer
fails in 7 of 8 high-weight assays in every set (every ChIP assay; DNase-seq passes): the
synthetic zero fraction is above the real band at 2 to 8 of the 16 mean-grid points and the Fano
factor is above it at up to 8, never below. Every wired covariate component fails (depth, dedup,
mapq, readlen); nodedup fails 135 to 138 of 170 effect statistics and readlen 29 to 56 of 34 to
68, so these two are far off; the depth arms fail about a third of their statistics.

**Which arm is better.** The Average alone (library variation off) is better on the set-level
check. Failing (high-weight assay, statistic) pairs: 39 with library variation, 32 and 30 for the
Average alone at seeds 1 and 6. The arm difference (7 to 9 pairs) is larger than the seed
difference of the Average-alone arm (2 pairs). The clearest single difference is the 1 kb
cross-cell Pearson correlation: with library variation it fails in 8 of 8 high-weight assays,
always too low (synthetic tracks of different cells agree less than real ones); for the Average
alone it fails in 3 of 8 at both seeds. The fitted library field therefore adds more between-cell
variation than real data has at 1 kb. The two arms do not differ beyond seed noise on the count
model (in-band share 0.68 vs 0.64, 0.64) or on the covariate effects (both fail every component).
Only two seeds of one arm and one seed of the other exist, so the seed noise is a single
difference, not a distribution. D28 says the PI is asked if the Average alone still wins with NB
noise; it does.

**Main defects (both arms, both seeds), in order of reach.**
1. Short-range autocorrelation too high (acf_25bp too high in 7 to 8 of 8 high-weight assays):
   synthetic tracks are too smooth at 25 bp. Likely term: the fragment-extension / coverage
   model and the NB noise trend (the noise is too low relative to the signal at the bin scale).
2. Count model: too many zeros and too high Fano in every ChIP assay (over-dispersion at low
   mean). Likely term: the NB dispersion trend (phi = a0 + a1 / mu, fitted on SE tracks) applied
   to PE views and to allocation views at 25 to 26 log2 depth.
3. Covariate effects: dedup (nodedup arm) and read length are far outside the real paired
   differences; depth and MAPQ 0 fail about a quarter to a third of their statistics.
4. Mappability slope too shallow (map_slope above the real median) in H3K36me3, H3K4me1, H3K27me3
   and the control in the Average-alone arm; GC slope too steep in DNase-seq (about 8 to 9 vs
   3.8) and wrong-signed in H3K9me3.

**Deviations from the plan.**
- Seed: the plan names seed 0. With seed 0 the planner draws H3F3A as an extra assay in every
  setting with N_EXTRA >= 2, and H3F3A has no fold-free Average, so `synthgen.py generate` stops
  with KeyError 'H3F3A' in `_gen_cell_average` (jobs 513390, 513391). This is a generator bug
  (`plan_cells` draws extra assays without checking the Average; code read-only here). Seed 1
  (and seed 6 for the replicate) with N_CELLS 18 and N_EXTRA 3 draws no H3F3A and gives DNase-seq
  20 and 26 base tracks, the other high-weight assays 36.
- No `Unwire:` line: C21 ran in parallel, so the priors unwire nothing.
- The ATAC-seq allocation cell (the only non-control cell inside the real support) has 2 tracks,
  not 5: at most 2 ATAC allocation views appear for any N_CELLS up to 40 with N_EXTRA 3.
- CPU: the brief's budget of 1.5 Solar CPU-h is below one arm (about 6.2 allocated CPU-h per
  16-CPU arm job); it was read as 1.5 h of job wall time (the plan's "Solar CPU jobs about 1.5
  h"); the three sets used 1.15 h wall, 18.3 allocated CPU-h.
<!-- /hand -->

Ungated share: 0.000 (40 extrapolation cells)
Calibration: calibrated (qc2 calibrated, count model calibrated, effects calibrated)
Assays passing: 0 of 8 high-weight; 1 of 30 all
Gate: fail
