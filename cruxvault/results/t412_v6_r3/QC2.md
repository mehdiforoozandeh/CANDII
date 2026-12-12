# Generator version 6, round 3: QC v2 (set-level check)

Sets (Solar `/project/compbio-lab/mfa76/t412/synth/<set>`), chr21 only, 18 cells, 2 views, 3 extra assays per cell, arms depth0.50, depth0.25, depth0.125, mapq0, nodedup, allocation `tools/t412/fits/allocation.json`, priors `tools/t412/priors_v6_r3.json` (component dedup unwired; GC assay term = measured residual over the Average), library variation off (D31). The QC v2 check: `tools/t412/realism2.py` with the calibrated set-level rule (held-out real pass rate 0.892, alpha 0.10; `cruxvault/results/t412_qc2_sets/CALIBRATION_S.md`).

## Arms

| set | arm | gate | high-weight passing (of 8) | all passing | failing high-weight assays | failed components |
|---|---|---|---|---|---|---|
| v6_r3 | Average alone, dedup unwired, GC residual, seed 1 | fail | 3 | 7 of 30 | DNase-seq, H3K36me3, H3K4me1, H3K9me3, chipseq-control | depth, dedup, mapq, readlen |
| v6_r3_s6 | Average alone, dedup unwired, GC residual, seed 6 (seed-noise replicate) | fail | 3 | 9 of 32 | DNase-seq, H3K36me3, H3K4me1, H3K9me3, chipseq-control | depth, dedup, mapq, readlen |

Failing (high-weight assay, statistic) pairs, of 88; covariate-effect statistics failing, of those testable; count model, share of the mean grid inside the real band (mean over the 8 high-weight assays):

| set | failing pairs | depth0.50 | depth0.25 | depth0.125 | nodedup | mapq0 | readlen | count model in-band |
|---|---|---|---|---|---|---|---|---|
| v6_r3 | 14 | 61/170 | 57/170 | 56/170 | 39/170 | 9/136 | 51/68 | 0.92 |
| v6_r3_s6 | 10 | 61/170 | 58/170 | 58/170 | 39/170 | 6/136 | 30/34 | 0.92 |

Smallest adjusted p per high-weight assay (min over the 11 statistics; the assay fails a statistic when its adjusted p <= 0.10):

| assay | v6_r3 | v6_r3_s6 |
|---|---|---|
| DNase-seq | 0.014 | 0.025 |
| H3K27ac | 0.246 | 0.577 |
| H3K27me3 | 0.285 | 0.230 |
| H3K36me3 | 0.003 | 0.015 |
| H3K4me1 | 0.032 | 0.012 |
| H3K4me3 | 0.463 | 0.142 |
| H3K9me3 | 0.031 | 0.022 |
| chipseq-control | 0.004 | 0.003 |

## Failing statistics per arm (assay: statistic adjusted p, synthetic median vs real median)

**v6_r3**

- DNase-seq (high-weight): gc_slope 0.038 (6.4207 vs 3.7705); w1_log1p_cpm_1kb 0.014 (0.3454 vs 0.2207)
- H3K36me3 (high-weight): map_slope 0.003 (-0.6379 vs -0.7460)
- H3K4me1 (high-weight): map_slope 0.032 (-0.6435 vs -0.7626)
- H3K4me2: pearson_log1p_cpm_1kb 0.076 (0.4989 vs 0.4251)
- H3K79me2: pearson_log1p_cpm_1kb 0.048 (0.6388 vs 0.5505)
- H3K9me3 (high-weight): acf_25bp 0.088 (0.4585 vs 0.2852); gc_slope 0.031 (0.5518 vs 0.2016); w1_log1p_cpm_25bp 0.065 (0.1029 vs 0.1339); w1_log1p_cpm_1kb 0.081 (0.3311 vs 0.2127)
- chipseq-control (high-weight): acf_1kb 0.004 (0.0288 vs 0.0490); acf_10kb 0.004 (0.0248 vs 0.0391); acf_100kb 0.004 (0.0117 vs 0.0237); gc_slope 0.070 (0.4348 vs 0.3006); w1_log1p_cpm_1kb 0.016 (0.1160 vs 0.1482); pearson_log1p_cpm_1kb 0.013 (0.5994 vs 0.6686)

**v6_r3_s6**

- DNase-seq (high-weight): w1_log1p_cpm_1kb 0.025 (0.3559 vs 0.2254)
- H3K18ac: acf_25bp 0.087 (0.9228 vs 0.6896)
- H3K36me3 (high-weight): map_slope 0.015 (-0.6547 vs -0.7632)
- H3K4me1 (high-weight): map_slope 0.012 (-0.6264 vs -0.7626)
- H3K9me3 (high-weight): acf_100kb 0.022 (0.0208 vs 0.0567); gc_slope 0.042 (-0.2378 vs 0.2026)
- chipseq-control (high-weight): acf_1kb 0.003 (0.0110 vs 0.0177); acf_10kb 0.003 (0.0097 vs 0.0148); acf_100kb 0.003 (0.0044 vs 0.0088); map_slope 0.026 (-0.6442 vs -0.7288); pearson_log1p_cpm_1kb 0.003 (0.4762 vs 0.5545)

## Default set (v6_r3): gate table per assay and layer

| assay | high-weight | syn | gated | real | set log2 depth | validity | marginals | correlation | count model | pass |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | no | 4 | 4 | 3 | 25.25 | pass | not run | not run | fail | fail |
| DNase-seq | yes | 20 | 20 | 16 | 24.00 | pass | fail | pass | pass | fail |
| H2AFZ | no | 6 | 6 | 5 | 23.50 | pass | pass | pass | pass | pass |
| H2AK5ac | no | 4 | 4 | 4 | 24.25 | pass | pass | pass | pass | pass |
| H2AK9ac | no | 4 | 4 | 1 | 23.25 | pass | not run | not run | pass | fail |
| H2BK12ac | no | 6 | 6 | 4 | 23.25 | pass | pass | pass | pass | pass |
| H2BK15ac | no | 8 | 8 | 2 | 23.75 | pass | not run | not run | pass | fail |
| H2BK20ac | no | 6 | 6 | 2 | 23.25 | pass | not run | not run | fail | fail |
| H3K14ac | no | 2 | 2 | 4 | 24.50 | pass | not run | not run | fail | fail |
| H3K23ac | no | 2 | 2 | 3 | 23.75 | pass | not run | not run | pass | fail |
| H3K23me2 | no | 6 | 6 | 2 | 24.75 | pass | not run | not run | fail | fail |
| H3K27ac | yes | 36 | 36 | 17 | 23.00 | pass | pass | pass | pass | pass |
| H3K27me3 | yes | 36 | 36 | 10 | 22.25 | pass | pass | pass | pass | pass |
| H3K36me3 | yes | 36 | 36 | 15 | 22.00 | pass | fail | pass | pass | fail |
| H3K4ac | no | 6 | 6 | 5 | 22.75 | pass | pass | pass | pass | pass |
| H3K4me1 | yes | 36 | 36 | 13 | 22.75 | pass | fail | pass | pass | fail |
| H3K4me2 | no | 6 | 6 | 6 | 22.50 | pass | pass | fail | pass | fail |
| H3K4me3 | yes | 36 | 36 | 23 | 23.00 | pass | pass | pass | pass | pass |
| H3K56ac | no | 2 | 2 | 3 | 23.75 | pass | not run | not run | fail | fail |
| H3K79me1 | no | 2 | 2 | 4 | 24.25 | pass | not run | not run | fail | fail |
| H3K79me2 | no | 4 | 4 | 5 | 23.75 | pass | pass | fail | pass | fail |
| H3K9me1 | no | 8 | 8 | 2 | 23.75 | pass | not run | not run | pass | fail |
| H3K9me3 | yes | 36 | 36 | 13 | 22.50 | pass | fail | pass | pass | fail |
| H3T11ph | no | 6 | 6 | 1 | 22.50 | pass | not run | not run | pass | fail |
| H4K12ac | no | 6 | 6 | 1 | 24.50 | pass | not run | not run | pass | fail |
| H4K20me1 | no | 4 | 4 | 2 | 24.00 | pass | not run | not run | pass | fail |
| H4K5ac | no | 4 | 4 | 3 | 23.00 | pass | not run | not run | fail | fail |
| H4K8ac | no | 8 | 8 | 5 | 23.25 | pass | pass | pass | fail | fail |
| H4K91ac | no | 8 | 8 | 4 | 24.00 | pass | pass | pass | fail | fail |
| chipseq-control | yes | 36 | 36 | 35 | 23.25 | pass | fail | fail | fail | fail |

## Covariate effects (qc2_effects.py score)

| effect | v6_r3 | v6_r3_s6 |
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

Only the 35 allocation cells are listed (the other setup cells are in the last table of v6_r3/QC2.md); the extrapolation count is in the line 'Ungated share' below. Tracks outside the real support are checked against real tracks at the nearest settings (D27); share of tracks so checked: 0.477.

## Comparison with the old sets under QC v2

| set | high-weight passing (of 8) | all passing | gate |
|---|---|---|---|
| v4_small | 3 | 6 of 27 | incomplete |
| v5_small | 0 | 0 of 27 | incomplete |
| v6_r3 | 3 | 7 of 30 | fail |
| v6_r3_s6 | 3 | 9 of 32 | fail |

## Round 3 against round 2

High-weight assays (of 8) passing each layer; failing (high-weight assay, statistic) pairs (of 88); count model in-band share (mean over the 8 high-weight assays). Round 2 rows are its two seeds (cruxvault/results/t412_v6_r2). The seed floor is the difference between the two seeds of one round.

| set | arm | validity | marginals | correlation | count model | all layers | failing pairs | count model in-band |
|---|---|---|---|---|---|---|---|---|
| v6_r2 | round 2, Average alone, dedup unwired, seed 1 | 8 | 1 | 7 | 7 | 1 | 20 | 0.93 |
| v6_r2_s6 | round 2, Average alone, dedup unwired, seed 6 | 8 | 0 | 6 | 7 | 0 | 22 | 0.91 |
| v6_r3 | Average alone, dedup unwired, GC residual, seed 1 | 8 | 3 | 7 | 7 | 3 | 14 | 0.92 |
| v6_r3_s6 | Average alone, dedup unwired, GC residual, seed 6 (seed-noise replicate) | 8 | 3 | 7 | 7 | 3 | 10 | 0.92 |

Mean failing pairs: round 2 21.0, round 3 12.0 (change -9.0); seed floor: round 2 2, round 3 4. Count model in-band: round 2 0.92, round 3 0.92 (seed floor 0.02 and 0.00).

## Failing high-weight assays per statistic

| statistic | v6_r2 | v6_r2_s6 | v6_r3 | v6_r3_s6 |
|---|---|---|---|---|
| acf_25bp | 1 | 2 | 1 | 0 |
| acf_100bp | 1 | 1 | 0 | 0 |
| acf_1kb | 2 | 2 | 1 | 1 |
| acf_10kb | 2 | 2 | 1 | 1 |
| acf_100kb | 3 | 3 | 1 | 2 |
| top1_share | 0 | 0 | 0 | 0 |
| gc_slope | 5 | 4 | 3 | 1 |
| map_slope | 3 | 4 | 2 | 3 |
| w1_log1p_cpm_25bp | 0 | 0 | 1 | 0 |
| w1_log1p_cpm_1kb | 2 | 2 | 3 | 1 |
| pearson_log1p_cpm_1kb | 1 | 2 | 1 | 1 |

## GC repair: measured basis and effect

chr21, fold-free (`gc_avg_fit.py`, Solar job 513468). real: median gc_slope of the real training tracks thinned to the set depth; Average: gc_slope of the Average itself; old term: gc_lin.<assay> + lab.gc_lin_mean, applied on top of the Average up to round 2; Average x old term: gc_slope of a Poisson draw of the Average times the old mean GC curve; residual: real - Average, the round-3 term gc_resid.<assay>. Last columns: the synthetic median gc_slope per set (QC v2).

| assay | real | Average | old term | Average x old term | residual | v6_r2 | v6_r2_s6 | v6_r3 | v6_r3_s6 |
|---|---|---|---|---|---|---|---|---|---|
| DNase-seq | 3.78 | 4.32 | 2.90 | 7.31 | -0.54 | 9.38 | 8.64 | 6.42 | 5.36 |
| H3K27ac | 5.41 | 3.56 | 2.89 | 6.54 | 1.85 | 6.35 | 7.68 | 6.24 | 5.62 |
| H3K27me3 | 7.65 | 4.85 | 3.47 | 8.38 | 2.80 | 7.47 | 6.82 | 7.71 | 5.68 |
| H3K36me3 | 6.86 | 3.94 | 2.06 | 5.99 | 2.91 | 5.52 | 5.20 | 7.11 | 6.48 |
| H3K4me1 | 4.93 | 4.22 | 2.12 | 6.33 | 0.71 | 7.25 | 7.04 | 5.05 | 4.54 |
| H3K4me3 | 6.71 | 4.22 | 3.79 | 8.29 | 2.48 | 8.25 | 9.66 | 6.88 | 8.59 |
| H3K9me3 | 0.20 | 0.67 | -1.50 | -0.91 | -0.47 | -0.41 | -1.06 | 0.55 | -0.24 |
| chipseq-control | 0.29 | 0.48 | -0.16 | 0.26 | -0.19 | 0.61 | 0.54 | 0.43 | 0.32 |


## Diagnosis (default set)

| assay | statistic | adjusted p | direction | size (syn median - real median, in real 5-95 % widths) | likely generator term |
|---|---|---|---|---|---|
| DNase-seq | gc_slope | 0.038 | too high | 0.55 | GC bias terms (lab.gc_lin, platform.gc_lin, gc_quad) |
| DNase-seq | w1_log1p_cpm_1kb | 0.014 | too high | 0.80 | signal-to-noise and library variation (1 kb value distribution) |
| H3K36me3 | map_slope | 0.003 | too high | 0.30 | mappability terms (map.* MAPQ and read-length strata) |
| H3K4me1 | map_slope | 0.032 | too high | 0.25 | mappability terms (map.* MAPQ and read-length strata) |
| H3K9me3 | acf_25bp | 0.088 | too high | 0.45 | NB noise trend and fragment extension (bin-to-bin smoothness) |
| H3K9me3 | gc_slope | 0.031 | too high | 0.03 | GC bias terms (lab.gc_lin, platform.gc_lin, gc_quad) |
| H3K9me3 | w1_log1p_cpm_25bp | 0.065 | too low | -0.37 | NB noise at 25 bp and signal-to-noise (value distribution) |
| H3K9me3 | w1_log1p_cpm_1kb | 0.081 | too high | 0.84 | signal-to-noise and library variation (1 kb value distribution) |
| chipseq-control | acf_1kb | 0.004 | too low | -0.21 | peak width of the Average and library peak-height field |
| chipseq-control | acf_10kb | 0.004 | too low | -0.20 | library variation domain field (field_logsd, field_scale_bp) |
| chipseq-control | acf_100kb | 0.004 | too low | -0.20 | library variation domain field (field_logsd, field_scale_bp) |
| chipseq-control | gc_slope | 0.070 | too high | 0.01 | GC bias terms (lab.gc_lin, platform.gc_lin, gc_quad) |
| chipseq-control | w1_log1p_cpm_1kb | 0.016 | too low | -0.22 | signal-to-noise and library variation (1 kb value distribution) |
| chipseq-control | pearson_log1p_cpm_1kb | 0.013 | too low | -0.39 | library variation around the Average (between-cell similarity) |

Failed covariate components: depth, dedup, mapq, readlen. Not unwired in this round (see Analysis).

## Known limits of the check

- The check cannot tell H3K27me3, H3K36me3 or H3K27ac sets from H3K4me1 sets (power check, CALIBRATION_S.md). A pass in those assays says the set looks like one of these marks, not that it looks like the right one.
- The value-distribution statistics compare tracks after thinning to one depth; they do not see sparsity at matched depth.
- A real set fails at about 0.11 by construction (alpha 0.10 per assay), so one failing assay alone is weak evidence.

## Analysis

(written by hand below this line by the builder)

<!-- hand -->
Slurm jobs (Solar, 16 CPUs each): 513468 (GC fit, 1.5 min), 513469 (v6_r3, seed 1, 19.7 min),
513470 (v6_r3_s6, seed 6, 19.4 min). Allocated CPU time 1,440 + 18,896 + 18,640 = 38,976 CPU-s
= 10.8 CPU-h (`sacct -j 513468,513469,513470 -X -o JobID,CPUTimeRAW`). Code
`/project/compbio-lab/mfa76/t412/code_v6_C24r3` (commit 2d78a352), chr21 only (D32). Same cells,
views, arms and allocation as round 2 (N_CELLS 18, N_EXTRA 3, 2 views, seeds 1 and 6).

**Gate: fail in both seeds.** High-weight assays passing all layers: 3 and 3 (H3K27ac, H3K27me3,
H3K4me3 in both seeds), against 1 and 0 in round 2. The rise (mean 0.5 to 3.0, +2.5) is larger
than the seed floor (1 in round 2, 0 in round 3). Failing (high-weight assay, statistic) pairs fell
from 20 and 22 to 14 and 10 (mean -9.0; seed floor 2 and 4). The count model is unchanged (7 of 8,
in-band 0.92; seed floor 0.02).

**Repair A: the GC assay term counted the Average's GC response twice** (suspect (a) of the
brief, confirmed). Code: `_gen_view` multiplies the Average by exp(g x + q x^2) with g = lab +
platform + view draws + `gc_lin.<assay>`. The lab, platform and view draws are centered
deviations (lab.gc_lin_mean -0.16). `gc_lin.<assay>` is not: it was calibrated on planted
biology, which has no GC response of its own (`_source.calibration_log`, for example
`gc_lin.DNase-seq +1.94 -> +3.06 (gc_slope meas 4.13 syn 3.02)`). The Average is a mean of real
tracks, so it already carries their GC response. Measured on chr21 (`gc_avg_fit.py`, table "GC
repair"): the DNase-seq Average has gc_slope 4.32 (real median 3.78, 16 tracks). A Poisson draw of
the Average times the old mean GC curve has gc_slope 7.31 = 4.32 + 2.99, close to the Average
plus the old term (4.32 + 2.90 = 7.22). The same additivity holds in every high-weight assay
(for example H3K4me3 4.22 + 3.79 = 8.01, measured 8.29). The fix: a new priors key
`gc.average_residual` = 1 (average biology only; `synthgen.gc_assay_term`) replaces
`gc_lin.<assay>` with `gc_resid.<assay>` = median real gc_slope - the Average's gc_slope, fitted
on chr21, fold-free (35 assays, real tracks thinned to the round-2 set depth). Old priors are
bit-exact (version-5 digest tests; a new test shows that residuals equal to `gc_lin.<assay>` give
byte-identical counts). Measured basis check: the script's real medians reproduce the QC v2 real
medians (DNase-seq 3.78 against 3.77-3.80; H3K4me3 6.71 against 6.70-6.73; control 0.29 against
0.30). The residual is a measurement of real tracks and the Average; no synthetic QC value enters
it.

Effect. gc_slope fails in 3 and 1 high-weight assays (round 2: 5 and 4). DNase-seq gc_slope fell
from 9.38 and 8.64 to 6.42 and 5.36 (real 3.78); it still fails at seed 1 (0.55 real widths, was
1.15). The GC curve also added long-range structure: on chr21 the Poisson draw of the DNase-seq
Average has acf_10kb 0.060 and acf_100kb 0.042, and with the old GC curve 0.090 and 0.068 (real
0.047 and 0.030). After the repair, DNase-seq passes acf at all five scales in both seeds (round 2:
failed all five in both). H3K4me3 and H3K27ac now pass in both seeds.

**Repair B: none.** I checked suspects (b) and the map_slope failures and found no defensible fix
inside this round.
1. map_slope "too shallow" (H3K36me3, H3K4me1; control at seed 6). Per run type in round 3, the
   synthetic single-end tracks have map_slope -0.69 to -0.74 (H3K36me3 real -0.81, H3K4me1 real
   -0.74), and the paired-end 100 bp allocation views -0.58 to -0.60. The generator's own expected
   rate gives the same gap (Average x view kept fraction / typical kept fraction: PE 100 bp is
   +0.22 to +0.23 shallower than SE 36 bp in every histone assay). That gap is the fitted read-length
   and run-type term (`map.pe_beta`), and real data show it too: the 2 real paired-end controls have
   map_slope -0.49 against -0.75 for the 33 single-end controls. Every real histone reference track
   is single-end, so the set of half paired-end views fails against a single-end reference. This is
   a limit of the reference, not a measured generator defect, so it gets no repair.
2. Control long-range acf too low (1 kb to 100 kb) and 1 kb Pearson too low. A Poisson draw of the
   control Average already sits at the low edge of the real interval (acf_1kb 0.041, real 0.049
   [0.039, 0.112]; acf_100kb 0.019, real 0.025 [0.016, 0.067]); the synthetic tracks are lower still
   (0.029 and 0.011 at the two seeds; the seed spread is large). Real inputs carry per-library broad
   structure (copy number, domain-level variation) that a mean of 35 inputs averages out. The
   measured basis for that structure is the library-variation fit (`libvar_params.json`), which
   D31 keeps off until the noise faults pass. Turning it on for the control alone is a change of
   arm, so it is left to the PI (see Open).
3. Also seen, not repaired: with the old GC term gone, a smaller GC excess remains in DNase-seq
   (single-end views 9.0 and 6.0 against 3.78). The likely source is the enrichment contrast k
   (`view.snr_sd` = 1.0, so k varies by a factor e per view), which scales the Average's own GC
   response with the peaks; I did not measure it.

**Deviation.** The plan's outcome rule unwires each wired component whose effect failed (depth,
mapq and readlen failed in round 2 and again here). I did not unwire them: the brief caps a round at
two repairs aimed at named statistics, round 2 also kept them, and unwiring readlen or mapq would
revert the map terms whose read-length gap the reference cannot test (item 1). The gate still lists
dedup: `realism2.py gate` reads the nodedup arm and does not know the component is unwired (round
2 note); this does not change the status.

**Not checked.** The effect of k on gc_slope; per-cell agreement of the GC residual (only the
median over real tracks is used); assays with fewer than 3 real tracks get a residual from 1 or 2
tracks (non-high-weight, not gated by the high-weight rule); genome-wide (D32).
<!-- /hand -->

Ungated share: 0.000 (40 extrapolation cells)
Calibration: calibrated (qc2 calibrated, count model calibrated, effects calibrated)
Assays passing: 3 of 8 high-weight; 7 of 30 all
Gate: fail
