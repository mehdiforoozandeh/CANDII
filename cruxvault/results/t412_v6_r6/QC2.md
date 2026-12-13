# Generator version 6, round 6: QC v2 (set-level check)

Sets (Solar `/project/compbio-lab/mfa76/t412/synth/<set>`), chr21 only, 18 cells, 2 views, 3 extra assays per cell, arms depth0.50, depth0.25, depth0.125, mapq0, nodedup, crop36, crop50 (crop arms: single-end views longer than the crop), allocation `tools/t412/fits/allocation.json`, priors `tools/t412/priors_v6_r6.json` (round 5 plus the fitted library field on DNase-seq and H3K4me1; make_priors.py). Default: library variation (LIBVAR=fitted) on chipseq-control (D34), DNase-seq and H3K4me1 (library.var_only.<assay> = 1), the Average alone for every other assay; seeds 1, 6, 11. The QC v2 check: `tools/t412/realism2.py` with the calibrated set-level rule (held-out real pass rate 0.892, alpha 0.10; `cruxvault/results/t412_qc2_sets/CALIBRATION_S.md`), unchanged.

## Arms

| set | arm | gate | high-weight passing (of 8) | all passing | failing high-weight assays | failed components |
|---|---|---|---|---|---|---|
| v6_r6 | round 6 default, seed 1 | fail | 3 | 10 of 30 | DNase-seq, H3K36me3, H3K4me1, H3K9me3, chipseq-control | depth, dedup, mapq, readlen |
| v6_r6_s6 | round 6 default, seed 6 | fail | 2 | 8 of 32 | DNase-seq, H3K36me3, H3K4me1, H3K4me3, H3K9me3, chipseq-control | depth, dedup, mapq, readlen |
| v6_r6_s11 | round 6 default, seed 11 | fail | 3 | 10 of 32 | DNase-seq, H3K36me3, H3K4me3, H3K9me3, chipseq-control | depth, dedup, mapq, readlen |

Failing (high-weight assay, statistic) pairs, of 88; covariate-effect statistics failing, of those testable; count model, share of the mean grid inside the real band (mean over the 8 high-weight assays):

| set | failing pairs | depth0.50 | depth0.25 | depth0.125 | nodedup | mapq0 | readlen | count model in-band |
|---|---|---|---|---|---|---|---|---|
| v6_r6 | 17 | 41/170 | 39/170 | 48/170 | 42/170 | 7/136 | 5/68 | 0.95 |
| v6_r6_s6 | 18 | 39/170 | 37/170 | 45/170 | 42/170 | 6/136 | 5/68 | 0.92 |
| v6_r6_s11 | 14 | 39/170 | 40/170 | 42/170 | 38/170 | 7/136 | 2/68 | 0.95 |

Smallest adjusted p per high-weight assay (min over the 11 statistics; the assay fails a statistic when its adjusted p <= 0.10):

| assay | v6_r6 | v6_r6_s6 | v6_r6_s11 |
|---|---|---|---|
| DNase-seq | 0.004 | 0.003 | 0.004 |
| H3K27ac | 0.383 | 0.616 | 0.536 |
| H3K27me3 | 0.169 | 0.203 | 0.313 |
| H3K36me3 | 0.047 | 0.005 | 0.032 |
| H3K4me1 | 0.030 | 0.064 | 0.231 |
| H3K4me3 | 0.156 | 0.065 | 0.075 |
| H3K9me3 | 0.025 | 0.017 | 0.007 |
| chipseq-control | 0.005 | 0.005 | 0.004 |

## Failing statistics per arm (assay: statistic adjusted p, synthetic median vs real median)

**v6_r6**

- DNase-seq (high-weight): acf_25bp 0.011 (0.5823 vs 0.4402); acf_100bp 0.018 (0.4325 vs 0.3747); acf_1kb 0.011 (0.2129 vs 0.1265); acf_10kb 0.024 (0.1048 vs 0.0536); acf_100kb 0.020 (0.0690 vs 0.0335); gc_slope 0.075 (5.0439 vs 3.7800); w1_log1p_cpm_1kb 0.040 (0.2515 vs 0.2254); pearson_log1p_cpm_1kb 0.004 (0.5300 vs 0.6119)
- H3K36me3 (high-weight): map_slope 0.047 (-0.6563 vs -0.7586)
- H3K4me1 (high-weight): map_slope 0.030 (-0.6682 vs -0.7609)
- H3K9me3 (high-weight): gc_slope 0.025 (0.5584 vs 0.1870)
- chipseq-control (high-weight): acf_1kb 0.093 (0.0467 vs 0.0490); acf_100kb 0.093 (0.0221 vs 0.0237); top1_share 0.079 (0.0715 vs 0.0636); gc_slope 0.044 (0.5073 vs 0.3006); w1_log1p_cpm_1kb 0.076 (0.1280 vs 0.1482); pearson_log1p_cpm_1kb 0.005 (0.5721 vs 0.6686)

**v6_r6_s6**

- DNase-seq (high-weight): acf_25bp 0.029 (0.6784 vs 0.5982); acf_100bp 0.023 (0.5742 vs 0.4835); acf_1kb 0.003 (0.2732 vs 0.1621); acf_10kb 0.014 (0.1403 vs 0.0743); acf_100kb 0.016 (0.0850 vs 0.0480); gc_slope 0.043 (5.2168 vs 3.7705); map_slope 0.003 (-0.8032 vs -0.7072); w1_log1p_cpm_1kb 0.041 (0.2680 vs 0.2207); pearson_log1p_cpm_1kb 0.003 (0.5724 vs 0.6431)
- H3K36me3 (high-weight): map_slope 0.005 (-0.6547 vs -0.7520)
- H3K4me1 (high-weight): map_slope 0.064 (-0.6781 vs -0.8093)
- H3K4me3 (high-weight): acf_25bp 0.068 (0.6048 vs 0.4654); gc_slope 0.065 (8.9460 vs 6.7139)
- H3K9me3 (high-weight): acf_10kb 0.032 (0.0432 vs 0.0662); acf_100kb 0.017 (0.0209 vs 0.0440); gc_slope 0.038 (-0.1846 vs 0.2139)
- chipseq-control (high-weight): map_slope 0.017 (-0.6083 vs -0.7288); pearson_log1p_cpm_1kb 0.005 (0.4489 vs 0.5545)

**v6_r6_s11**

- ATAC-seq: map_slope 0.048 (-0.2303 vs 0.0209)
- DNase-seq (high-weight): acf_25bp 0.029 (0.6912 vs 0.5982); acf_100bp 0.012 (0.5731 vs 0.4835); acf_1kb 0.004 (0.2867 vs 0.1621); acf_10kb 0.022 (0.1337 vs 0.0743); acf_100kb 0.097 (0.0816 vs 0.0480); w1_log1p_cpm_1kb 0.012 (0.3374 vs 0.2207); pearson_log1p_cpm_1kb 0.004 (0.5371 vs 0.6431)
- H2AFZ: acf_10kb 0.079 (0.0729 vs 0.1075); acf_100kb 0.055 (0.0444 vs 0.0638)
- H3K36me3 (high-weight): map_slope 0.032 (-0.6755 vs -0.7650)
- H3K4me3 (high-weight): w1_log1p_cpm_1kb 0.075 (0.4577 vs 0.5599)
- H3K79me2: pearson_log1p_cpm_1kb 0.063 (0.6260 vs 0.5423)
- H3K9me3 (high-weight): acf_10kb 0.041 (0.0295 vs 0.0577); acf_100kb 0.007 (0.0132 vs 0.0358); gc_slope 0.038 (-0.1167 vs 0.1892)
- chipseq-control (high-weight): w1_log1p_cpm_1kb 0.012 (0.1249 vs 0.1491); pearson_log1p_cpm_1kb 0.004 (0.5802 vs 0.6795)

## Default set (v6_r6, seed 1): gate table per assay and layer

| assay | high-weight | syn | gated | real | set log2 depth | validity | marginals | correlation | count model | pass |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | no | 4 | 4 | 4 | 24.75 | pass | pass | pass | fail | fail |
| DNase-seq | yes | 20 | 20 | 16 | 23.25 | pass | fail | fail | pass | fail |
| H2AFZ | no | 6 | 6 | 5 | 23.50 | pass | pass | pass | pass | pass |
| H2AK5ac | no | 4 | 4 | 3 | 25.00 | pass | not run | not run | pass | fail |
| H2AK9ac | no | 4 | 4 | 1 | 23.75 | pass | not run | not run | pass | fail |
| H2BK12ac | no | 6 | 6 | 4 | 24.25 | pass | pass | pass | fail | fail |
| H2BK15ac | no | 8 | 8 | 3 | 23.25 | pass | pass | pass | pass | pass |
| H2BK20ac | no | 6 | 6 | 2 | 22.50 | pass | not run | not run | pass | fail |
| H3K14ac | no | 2 | 2 | 4 | 23.75 | pass | not run | not run | pass | fail |
| H3K23ac | no | 2 | 2 | 3 | 22.50 | pass | not run | not run | pass | fail |
| H3K23me2 | no | 6 | 6 | 2 | 23.75 | pass | not run | not run | pass | fail |
| H3K27ac | yes | 36 | 36 | 17 | 23.25 | pass | pass | pass | pass | pass |
| H3K27me3 | yes | 36 | 36 | 10 | 22.25 | pass | pass | pass | pass | pass |
| H3K36me3 | yes | 36 | 36 | 15 | 22.75 | pass | fail | pass | pass | fail |
| H3K4ac | no | 6 | 6 | 5 | 24.00 | pass | pass | pass | pass | pass |
| H3K4me1 | yes | 36 | 36 | 13 | 21.50 | pass | fail | pass | pass | fail |
| H3K4me2 | no | 6 | 6 | 6 | 23.25 | pass | pass | pass | pass | pass |
| H3K4me3 | yes | 36 | 36 | 23 | 21.75 | pass | pass | pass | pass | pass |
| H3K56ac | no | 2 | 2 | 3 | 23.75 | pass | not run | not run | pass | fail |
| H3K79me1 | no | 2 | 2 | 4 | 24.25 | pass | not run | not run | fail | fail |
| H3K79me2 | no | 4 | 4 | 5 | 24.00 | pass | pass | pass | pass | pass |
| H3K9me1 | no | 8 | 8 | 2 | 23.50 | pass | not run | not run | pass | fail |
| H3K9me3 | yes | 36 | 36 | 13 | 23.25 | pass | fail | pass | pass | fail |
| H3T11ph | no | 6 | 6 | 1 | 23.25 | pass | not run | not run | pass | fail |
| H4K12ac | no | 6 | 6 | 1 | 24.25 | pass | not run | not run | pass | fail |
| H4K20me1 | no | 4 | 4 | 2 | 24.00 | pass | not run | not run | pass | fail |
| H4K5ac | no | 4 | 4 | 3 | 24.50 | pass | not run | not run | pass | fail |
| H4K8ac | no | 8 | 8 | 5 | 23.25 | pass | pass | pass | pass | pass |
| H4K91ac | no | 8 | 8 | 4 | 23.75 | pass | pass | pass | pass | pass |
| chipseq-control | yes | 36 | 36 | 35 | 23.25 | pass | fail | fail | fail | fail |

## Covariate effects (qc2_effects.py score)

| effect | v6_r6 | v6_r6_s6 | v6_r6_s11 |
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

Only the 35 allocation cells are listed (the other setup cells are in the last table of v6_r6/QC2.md); the extrapolation count is in the line 'Ungated share' below. Tracks outside the real support are checked against real tracks at the nearest settings (D27); share of tracks so checked: 0.477.

## Comparison with the old sets under QC v2

| set | high-weight passing (of 8) | all passing | gate |
|---|---|---|---|
| v4_small | 3 | 6 of 27 | incomplete |
| v5_small | 0 | 0 of 27 | incomplete |
| v6_r6 | 3 | 10 of 30 | fail |
| v6_r6_s6 | 2 | 8 of 32 | fail |
| v6_r6_s11 | 3 | 10 of 32 | fail |

## Round 6 against round 5

High-weight assays (of 8) passing each layer; failing (high-weight assay, statistic) pairs (of 88); count model in-band share (mean over the 8 high-weight assays); covariate effects (qc2_effects.py; n.t. = not testable). Round-5 rows are its 3 default seeds (cruxvault/results/t412_v6_r5), the round-6 default without the two repairs; same seeds. The seed spread is max - min over 3 seeds.

| set | arm | validity | marginals | correlation | count model | all layers | failing pairs | count model in-band | covariate effects |
|---|---|---|---|---|---|---|---|---|---|
| v6_r5 | round 5 default (D34), seed 1 | 8 | 3 | 6 | 7 | 3 | 11 | 0.94 | depth0.50:fail depth0.25:fail depth0.125:fail nodedup:fail mapq0:fail readlen:fail |
| v6_r5_s6 | round 5 default (D34), seed 6 | 8 | 2 | 6 | 7 | 2 | 12 | 0.91 | depth0.50:fail depth0.25:fail depth0.125:fail nodedup:fail mapq0:fail readlen:fail |
| v6_r5_s11 | round 5 default (D34), seed 11 | 8 | 4 | 7 | 8 | 4 | 8 | 0.95 | depth0.50:fail depth0.25:fail depth0.125:fail nodedup:fail mapq0:fail readlen:fail |
| v6_r6 | round 6 default, seed 1 | 8 | 3 | 6 | 7 | 3 | 17 | 0.95 | depth0.50:fail depth0.25:fail depth0.125:fail nodedup:fail mapq0:fail readlen:fail |
| v6_r6_s6 | round 6 default, seed 6 | 8 | 2 | 6 | 7 | 2 | 18 | 0.92 | depth0.50:fail depth0.25:fail depth0.125:fail nodedup:fail mapq0:fail readlen:fail |
| v6_r6_s11 | round 6 default, seed 11 | 8 | 3 | 6 | 8 | 3 | 14 | 0.95 | depth0.50:fail depth0.25:fail depth0.125:fail nodedup:fail mapq0:fail readlen:fail |

Failing pairs: round 5 11, 12, 8 (mean 10.3, 3-seed spread 4); round 6 17, 18, 14 (mean 16.3, 3-seed spread 4); change of the mean +6.0. High-weight passing: round 5 3, 2, 4; round 6 3, 2, 3 (3-seed spread 1). Count model in-band: round 5 0.93, round 6 0.94 (3-seed spread 0.03).

## Failing high-weight assays per statistic

| statistic | v6_r5 | v6_r5_s6 | v6_r5_s11 | v6_r6 | v6_r6_s6 | v6_r6_s11 |
|---|---|---|---|---|---|---|
| acf_25bp | 0 | 1 | 0 | 1 | 2 | 1 |
| acf_100bp | 0 | 0 | 0 | 1 | 1 | 1 |
| acf_1kb | 1 | 0 | 0 | 2 | 1 | 1 |
| acf_10kb | 0 | 1 | 1 | 1 | 2 | 2 |
| acf_100kb | 1 | 1 | 1 | 2 | 2 | 2 |
| top1_share | 3 | 2 | 2 | 1 | 0 | 0 |
| gc_slope | 2 | 2 | 1 | 3 | 3 | 1 |
| map_slope | 1 | 3 | 1 | 2 | 4 | 1 |
| w1_log1p_cpm_25bp | 0 | 0 | 0 | 0 | 0 | 0 |
| w1_log1p_cpm_1kb | 1 | 0 | 1 | 2 | 1 | 3 |
| pearson_log1p_cpm_1kb | 2 | 2 | 1 | 2 | 2 | 2 |

## Repair targets, per set

Synthetic median (adjusted p) of each round-5 failure of a high-weight assay and of the statistics the repairs could move (DNase-seq, H3K4me1); real median from the round-6 default set.

| assay | statistic | real | v6_r5 | v6_r5_s6 | v6_r5_s11 | v6_r6 | v6_r6_s6 | v6_r6_s11 |
|---|---|---|---|---|---|---|---|---|
| DNase-seq | top1_share | 0.2127 | 0.1310 (0.006) | 0.1349 (0.007) | 0.1330 (0.012) | 0.1923 (0.270) | 0.1968 (0.108) | 0.1977 (0.140) |
| DNase-seq | pearson_log1p_cpm_1kb | 0.6119 | 0.6130 (1.000) | 0.6553 (0.989) | 0.6513 (0.982) | 0.5300 (0.004) | 0.5724 (0.003) | 0.5371 (0.004) |
| DNase-seq | acf_10kb | 0.0536 | 0.0677 (0.358) | 0.0992 (0.101) | 0.0929 (0.693) | 0.1048 (0.024) | 0.1403 (0.014) | 0.1337 (0.022) |
| DNase-seq | acf_100kb | 0.0335 | 0.0494 (0.348) | 0.0705 (0.160) | 0.0658 (0.768) | 0.0690 (0.020) | 0.0850 (0.016) | 0.0816 (0.097) |
| H3K4me1 | top1_share | 0.2063 | 0.1200 (0.033) | 0.1080 (0.057) | 0.1457 (0.093) | 0.2544 (0.721) | 0.1969 (0.874) | 0.1989 (0.750) |
| H3K4me1 | pearson_log1p_cpm_1kb | 0.3849 | 0.5245 (0.011) | 0.5217 (0.036) | 0.4993 (0.194) | 0.3642 (1.000) | 0.4191 (0.163) | 0.4347 (0.456) |
| H3K4me1 | map_slope | -0.7609 | -0.6989 (0.171) | -0.6733 (0.019) | -0.6795 (0.014) | -0.6682 (0.030) | -0.6781 (0.064) | -0.7286 (0.231) |
| H3K4me1 | acf_25bp | 0.2824 | 0.4564 (1.000) | 0.5259 (0.974) | 0.3883 (0.982) | 0.3816 (0.395) | 0.7121 (0.118) | 0.7820 (0.590) |
| H3K36me3 | map_slope | -0.7586 | -0.6380 (0.026) | -0.6638 (0.045) | -0.6530 (0.145) | -0.6563 (0.047) | -0.6547 (0.005) | -0.6755 (0.032) |
| H3K9me3 | gc_slope | 0.1870 | 0.4597 (0.032) | -0.2784 (0.051) | -0.0530 (0.044) | 0.5584 (0.025) | -0.1846 (0.038) | -0.1167 (0.038) |
| chipseq-control | pearson_log1p_cpm_1kb | 0.6686 | 0.5721 (0.005) | 0.4489 (0.005) | 0.5802 (0.004) | 0.5721 (0.005) | 0.4489 (0.005) | 0.5802 (0.004) |
| chipseq-control | gc_slope | 0.3006 | 0.5073 (0.044) | 0.3407 (0.455) | -0.0652 (0.251) | 0.5073 (0.044) | 0.3407 (0.455) | -0.0652 (0.251) |
| chipseq-control | w1_log1p_cpm_1kb | 0.1482 | 0.1280 (0.076) | 0.1355 (0.702) | 0.1249 (0.012) | 0.1280 (0.076) | 0.1355 (0.702) | 0.1249 (0.012) |

## Covariate effects per class

Failing statistics of the testable ones (qc2_effects.py score, effects.json), per effect and assay class; n.t. = not testable. Round-5 sets first.

| effect | class | v6_r5 | v6_r5_s6 | v6_r5_s11 | v6_r6 | v6_r6_s6 | v6_r6_s11 |
|---|---|---|---|---|---|---|---|
| depth0.50 | accessibility_atac | 9/34 | 5/34 | 8/34 | 9/34 | 5/34 | 8/34 |
| depth0.50 | accessibility_dnase | 1/34 | 0/34 | 0/34 | 0/34 | 0/34 | 0/34 |
| depth0.50 | broad_histone | 11/34 | 12/34 | 11/34 | 10/34 | 11/34 | 9/34 |
| depth0.50 | control | 12/34 | 14/34 | 12/34 | 12/34 | 14/34 | 12/34 |
| depth0.50 | narrow_histone | 10/34 | 8/34 | 10/34 | 10/34 | 9/34 | 10/34 |
| depth0.25 | accessibility_atac | 7/34 | 4/34 | 8/34 | 7/34 | 4/34 | 8/34 |
| depth0.25 | accessibility_dnase | 1/34 | 1/34 | 0/34 | 1/34 | 1/34 | 1/34 |
| depth0.25 | broad_histone | 11/34 | 13/34 | 12/34 | 12/34 | 12/34 | 11/34 |
| depth0.25 | control | 10/34 | 12/34 | 11/34 | 10/34 | 12/34 | 11/34 |
| depth0.25 | narrow_histone | 10/34 | 9/34 | 9/34 | 9/34 | 8/34 | 9/34 |
| depth0.125 | accessibility_atac | 11/34 | 12/34 | 9/34 | 11/34 | 12/34 | 9/34 |
| depth0.125 | accessibility_dnase | 0/34 | 0/34 | 0/34 | 2/34 | 1/34 | 1/34 |
| depth0.125 | broad_histone | 13/34 | 14/34 | 13/34 | 13/34 | 13/34 | 13/34 |
| depth0.125 | control | 11/34 | 11/34 | 9/34 | 11/34 | 11/34 | 9/34 |
| depth0.125 | narrow_histone | 10/34 | 9/34 | 11/34 | 11/34 | 8/34 | 10/34 |
| nodedup | accessibility_atac | 25/34 | 26/34 | 22/34 | 25/34 | 26/34 | 22/34 |
| nodedup | accessibility_dnase | 4/34 | 2/34 | 2/34 | 3/34 | 2/34 | 1/34 |
| nodedup | broad_histone | 6/34 | 6/34 | 5/34 | 5/34 | 5/34 | 5/34 |
| nodedup | control | 6/34 | 6/34 | 6/34 | 6/34 | 6/34 | 6/34 |
| nodedup | narrow_histone | 3/34 | 3/34 | 4/34 | 3/34 | 3/34 | 4/34 |
| mapq0 | accessibility_atac | n.t. | n.t. | n.t. | n.t. | n.t. | n.t. |
| mapq0 | accessibility_dnase | 3/34 | 3/34 | 3/34 | 5/34 | 3/34 | 4/34 |
| mapq0 | broad_histone | 1/34 | 1/34 | 1/34 | 1/34 | 1/34 | 1/34 |
| mapq0 | control | 1/34 | 2/34 | 2/34 | 1/34 | 2/34 | 2/34 |
| mapq0 | narrow_histone | 0/34 | 0/34 | 0/34 | 0/34 | 0/34 | 0/34 |
| readlen | accessibility_atac | n.t. | n.t. | n.t. | n.t. | n.t. | n.t. |
| readlen | broad_histone | 1/34 | 1/34 | 1/34 | 3/34 | 2/34 | 0/34 |
| readlen | control | n.t. | n.t. | n.t. | n.t. | n.t. | n.t. |
| readlen | narrow_histone | 2/34 | 3/34 | 1/34 | 2/34 | 3/34 | 2/34 |


## Diagnosis (default set, seed 1)

| assay | statistic | adjusted p | direction | size (syn median - real median, in real 5-95 % widths) | held-out real sets failing it | likely generator term |
|---|---|---|---|---|---|---|
| DNase-seq | acf_25bp | 0.011 | too high | 0.49 | 0 of 25 | NB noise trend and fragment extension (bin-to-bin smoothness) |
| DNase-seq | acf_100bp | 0.018 | too high | 0.23 | 1 of 25 | fragment extension and peak width of the Average |
| DNase-seq | acf_1kb | 0.011 | too high | 0.50 | 0 of 25 | peak width of the Average and library peak-height field |
| DNase-seq | acf_10kb | 0.024 | too high | 0.47 | 0 of 25 | library variation domain field (field_logsd, field_scale_bp) |
| DNase-seq | acf_100kb | 0.020 | too high | 0.45 | 0 of 25 | library variation domain field (field_logsd, field_scale_bp) |
| DNase-seq | gc_slope | 0.075 | too high | 0.26 | 0 of 25 | GC bias terms (lab.gc_lin, platform.gc_lin, gc_quad) |
| DNase-seq | w1_log1p_cpm_1kb | 0.040 | too high | 0.17 | 1 of 25 | signal-to-noise and library variation (1 kb value distribution) |
| DNase-seq | pearson_log1p_cpm_1kb | 0.004 | too low | -0.68 | 1 of 25 | library variation around the Average (between-cell similarity) |
| H3K36me3 | map_slope | 0.047 | too high | 0.26 | 2 of 25 | mappability terms (map.* MAPQ and read-length strata) |
| H3K4me1 | map_slope | 0.030 | too high | 0.17 | 0 of 25 | mappability terms (map.* MAPQ and read-length strata) |
| H3K9me3 | gc_slope | 0.025 | too high | 0.03 | 0 of 25 | GC bias terms (lab.gc_lin, platform.gc_lin, gc_quad) |
| chipseq-control | acf_1kb | 0.093 | too low | -0.02 | 1 of 25 | peak width of the Average and library peak-height field |
| chipseq-control | acf_100kb | 0.093 | too low | -0.03 | 1 of 25 | library variation domain field (field_logsd, field_scale_bp) |
| chipseq-control | top1_share | 0.079 | too high | 0.24 | 2 of 25 | enrichment / signal-to-noise (library.enrich_logsd, lab.snr) |
| chipseq-control | gc_slope | 0.044 | too high | 0.02 | 2 of 25 | GC bias terms (lab.gc_lin, platform.gc_lin, gc_quad) |
| chipseq-control | w1_log1p_cpm_1kb | 0.076 | too low | -0.14 | 0 of 25 | signal-to-noise and library variation (1 kb value distribution) |
| chipseq-control | pearson_log1p_cpm_1kb | 0.005 | too low | -0.55 | 1 of 25 | library variation around the Average (between-cell similarity) |

Held-out real sets: the 25 training-phase sets per high-weight assay of the QC calibration (k = min(16, n // 2) real cells tested as a synthetic set against the other cells; cruxvault/results/t412_qc2_sets/qc2_calibration.json, training.events), counted as failing the statistic when its adjusted p <= 0.10. The calibration file stores only p values per held-out set, not the set medians, so their size in real 5-95 % widths is not available there.

Failed covariate components: depth, dedup, mapq, readlen. Not unwired in this round (see Analysis).

## Known limits of the check

- The check cannot tell H3K27me3, H3K36me3 or H3K27ac sets from H3K4me1 sets (power check, CALIBRATION_S.md). A pass in those assays says the set looks like one of these marks, not that it looks like the right one.
- The value-distribution statistics compare tracks after thinning to one depth; they do not see sparsity at matched depth.
- A real set fails at about 0.11 by construction (alpha 0.10 per assay), so one failing assay alone is weak evidence.

## Analysis

(written by hand below this line by the builder)

<!-- hand -->
Slurm jobs (Solar): 513526, 513527, 513528 (generate v6_r6 at seeds 1, 6, 11; 16 CPUs; 19.7, 19.9, 20.9 min; their in-job QC used the effects reference v2, which was "too lax" by its own band, so their gate read `uncalibrated` and is not used), 513529 (libvar fit on chr21, 12 CPUs, 16 s), 513533, 513534, 513535 (QC only, effects scorer reverted to v1 at exp/t412-synthetic-data 7bf38421; 4.1, 4.0, 4.1 min). CPU time 18,928 + 19,104 + 20,064 + 192 + 3,984 + 3,872 + 3,968 = 70,112 CPU-s = 19.5 CPU-h (`sacct -j 513526,513527,513528,513529,513533,513534,513535 -X -o JobID,CPUTimeRAW`). Code: generation `/project/compbio-lab/mfa76/t412/code_v6_C24r6` (commit 9c9f8844), QC `code_v6_C24r6b` (d42caf0b). chr21 only (D32). Cells, views, allocation and arms as in round 5 (N_CELLS 18, N_EXTRA 3, 2 views; 20 to 36 gated tracks per high-weight assay).

**Measurement behind the repairs (enrich.json; libvar.py fit, unchanged, on chr21 next to the C16 fit on chr8).** The global enrichment k of each real training track against its leave-one-out Average: DNase-seq k = 1.065 [1.028, 1.103] on chr21 (16 tracks; chr8 1.060 [1.017, 1.104]). The generator's DNase k for the UW lab is the lab snr 1.247 clipped by the nuisance bound to exp(0.124) = 1.13, times s_l and the view jitter (median 1). So the enrichment level (lab.snr, library.enrich_logsd; signal_frac is not used by the Average biology) is not too low, and it was not moved. The library field fits repeat on chr21: DNase peak_logsd 0.78 (chr8 0.75), field_logsd 0.35 (0.34); H3K4me1 peak 0.81 (0.80), field 0.54 (0.52).

**Repair A (control library-variation size): not made.** The control's field values are a per-assay fit (31 control cells), not pooled over assays, so the brief's condition did not hold. The chr21 refit gives a control peak_logsd of 0.0 (chr8 0.157) and a field_logsd of 0.193 (chr8 0.178). In the C16 validation the fitted control field lowers the 1 kb Pearson by only 0.03 (0.573 to 0.540). That is too small to explain the 0.10 gap (0.57 vs 0.67), so the field size is not the main cause of the low control Pearson. The control draws are identical to round 5 (same values in all 3 seeds).

**Repair B: the fitted library field on DNase-seq (`library.var_only.DNase-seq` = 1; C16 values, unchanged).** Aimed at top1_share too low (-0.39 widths). Result: top1_share now passes in 3 of 3 seeds (0.192, 0.197, 0.198 vs real 0.213; p 0.27, 0.11, 0.14; round 5 0.131 to 0.135, p 0.006 to 0.012). But the field breaks 7 to 9 other DNase statistics in every seed: acf at 25 bp to 100 kb too high (acf_1kb 0.21 to 0.29 vs 0.13 to 0.16) and the 1 kb Pearson too low (0.53 to 0.57 vs 0.61 to 0.64, -0.68 widths). In round 5 these statistics passed with p >= 0.10. This exceeds the seed spread. The fitted DNase field is too large for the generator: the libvar fit's residual around the Average also holds the lab GC and view effects that the generator adds on its own, so they are probably counted twice. I did not test this. Recommendation for round 7: drop it (DNase back to the Average alone), or refit the field after those terms are removed.

**Repair C: the fitted library field on H3K4me1 (`library.var_only.H3K4me1` = 1).** Aimed at pearson_log1p_cpm_1kb too high (+0.70 widths) and top1_share too low. Result: both pass in 3 of 3 seeds (Pearson 0.36, 0.42, 0.43, p 0.16 to 1.00; top1_share p 0.72 to 0.87; round 5 Pearson failed in 2 of 3 seeds and top1 in 3 of 3). H3K4me1 passes as an assay in seed 11. Its remaining failure is map_slope, in 2 of 3 seeds (-0.67, -0.68 vs -0.76 and -0.81). Round 5 had the same miss (2 of 3 seeds); it is the paired-end extrapolation gap that round 5 named for H3K36me3. Keep this repair.

**Round 6 against round 5.** High-weight passing: 3, 2, 3 (round 5: 3, 2, 4; spread 2), so no change. Failing pairs: 17, 18, 14 (round 5: 11, 12, 8). The +6.0 change of the mean is larger than the seed spread (4), and DNase causes it (+7 to +8 pairs per seed). Without DNase, round 6 has 9, 9, 7 failing pairs against round 5's 10, 11, 7. Count model in-band 0.94 (round 5 0.93). Covariate effects: depth, dedup, mapq and readlen fail in all seeds, as in round 5. The effects scorer is v1 again; D35 is suspended.

**Stream note.** The control is bit-identical to round 5, but the other assays of a cell are re-drawn: the Poisson draws share a per-cell stream, and their number depends on the rates. For example, the set depth of H3K9me3 moved from 22.75 to 23.25 log2 in seed 1, and that of H3K4me1 from 22.75 to 21.5, which also moves its real reference medians. So I compared the non-repaired assays (H3K36me3, H3K9me3, H3K4me3) against the 3-seed spread only: H3K36me3 map_slope fails in 3 of 3 seeds (2 of 3 in round 5), H3K9me3 gc_slope in 3 of 3 with both signs (as in round 5), and H3K4me3 fails in 2 of 3 seeds (1 of 3 in round 5).

**Held-out real sets (Diagnosis column).** Every remaining failure of the seed-1 default fails in at most 2 of the 25 held-out real sets of the QC calibration; most fail in 0 or 1. The calibration stores only p values, so their size in real 5-95 % widths is not available.

**Not checked.** Whether a smaller DNase field (one without the lab GC and view terms) keeps top1_share and restores the acf and Pearson; the run-type split of the effects; genome-wide (D32). A seed-1 check of the default without DNase was not run; the pair counts above without DNase come from the per-assay tables.
<!-- /hand -->

Ungated share: 0.000 (40 extrapolation cells)
Calibration: calibrated (qc2 calibrated, count model calibrated, effects calibrated)
Assays passing: 3 of 8 high-weight; 10 of 30 all
Gate: fail
