# QC v2 calibration (set-level rule)

Real `/project/compbio-lab/mfa76/t412/data/tables/eic_v1_3_2_c3`, uniform layer, fold of 15 experiments excluded, chromosomes chr21, seed 0. Gated assays (>= 10 training cells, 8): DNase-seq, H3K27ac, H3K27me3, H3K36me3, H3K4me1, H3K4me3, H3K9me3, chipseq-control.

A held-out real set is tested as if it were synthetic: per statistic, the Wasserstein-1 between the set's and the real set's per-track values, against random splits of the pooled tracks (2000 splits or all), min-p adjusted over the 11 statistics. Set depth: min(L0, shallowest set track), L0 = the 0.10 quantile of the assay's real depths.

## Tuning (training sets only): alpha = 0.1

| alpha | training pass rate | testable sets |
|---|---|---|
| 0.05 | 0.952 | 187 |
| 0.075 | 0.910 | 200 |
| 0.1 | 0.890 | 200 |
| 0.125 | 0.845 | 200 |
| 0.15 | 0.840 | 200 |

## Held-out real sets

| held-out sets | sets | testable | pass rate | SE (binomial) | SE (assay clusters) |
|---|---|---|---|---|---|
| training, 25 sets of min(16, n // 2) cells per assay | 200 | 200 | 0.890 | 0.022 | 0.020 |
| val, one set per assay | 21 | 4 | 1.000 | 0.000 | n/a |
| pooled | 221 | 204 | 0.892 | 0.022 | n/a |

| assay | training sets | training pass rate |
|---|---|---|
| DNase-seq | 25 | 0.880 |
| H3K27ac | 25 | 0.880 |
| H3K27me3 | 25 | 0.880 |
| H3K36me3 | 25 | 0.880 |
| H3K4me1 | 25 | 1.000 |
| H3K4me3 | 25 | 0.920 |
| H3K9me3 | 25 | 0.880 |
| chipseq-control | 25 | 0.800 |

Per statistic: unadjusted pass (p > alpha) over every held-out set.

| statistic | training | n | val | n | val SE | pooled | SE |
|---|---|---|---|---|---|---|---|
| acf_25bp | 0.890 | 200 | 0.905 | 21 | 0.064 | 0.891 | 0.021 |
| acf_100bp | 0.910 | 200 | 0.905 | 21 | 0.064 | 0.910 | 0.019 |
| acf_1kb | 0.905 | 200 | 0.952 | 21 | 0.046 | 0.910 | 0.019 |
| acf_10kb | 0.885 | 200 | 1.000 | 21 | 0.000 | 0.896 | 0.021 |
| acf_100kb | 0.905 | 200 | 0.905 | 21 | 0.064 | 0.905 | 0.020 |
| top1_share | 0.890 | 200 | 1.000 | 21 | 0.000 | 0.900 | 0.020 |
| gc_slope | 0.915 | 200 | 0.952 | 21 | 0.046 | 0.919 | 0.018 |
| map_slope | 0.895 | 200 | 1.000 | 21 | 0.000 | 0.905 | 0.020 |
| w1_log1p_cpm_25bp | 0.905 | 200 | 1.000 | 21 | 0.000 | 0.914 | 0.019 |
| w1_log1p_cpm_1kb | 0.930 | 200 | 0.952 | 21 | 0.046 | 0.932 | 0.017 |
| pearson_log1p_cpm_1kb | 0.930 | 200 | 0.952 | 21 | 0.046 | 0.932 | 0.017 |

## Power: real tracks of another gated assay must fail

168 testable wrong-assay sets; fail rate 0.923.

| wrong set | fail share |
|---|---|
| DNase-seq as H3K27ac | 1.00 |
| DNase-seq as H3K27me3 | 1.00 |
| DNase-seq as H3K36me3 | 1.00 |
| DNase-seq as H3K4me1 | 1.00 |
| DNase-seq as H3K4me3 | 1.00 |
| DNase-seq as H3K9me3 | 1.00 |
| DNase-seq as chipseq-control | 1.00 |
| H3K27ac as DNase-seq | 1.00 |
| H3K27ac as H3K27me3 | 1.00 |
| H3K27ac as H3K36me3 | 1.00 |
| H3K27ac as H3K4me1 | 0.00 |
| H3K27ac as H3K4me3 | 1.00 |
| H3K27ac as H3K9me3 | 1.00 |
| H3K27ac as chipseq-control | 1.00 |
| H3K27me3 as DNase-seq | 1.00 |
| H3K27me3 as H3K27ac | 1.00 |
| H3K27me3 as H3K36me3 | 1.00 |
| H3K27me3 as H3K4me1 | 0.00 |
| H3K27me3 as H3K4me3 | 1.00 |
| H3K27me3 as H3K9me3 | 0.67 |
| H3K27me3 as chipseq-control | 1.00 |
| H3K36me3 as DNase-seq | 1.00 |
| H3K36me3 as H3K27ac | 1.00 |
| H3K36me3 as H3K27me3 | 1.00 |
| H3K36me3 as H3K4me1 | 0.00 |
| H3K36me3 as H3K4me3 | 1.00 |
| H3K36me3 as H3K9me3 | 1.00 |
| H3K36me3 as chipseq-control | 1.00 |
| H3K4me1 as DNase-seq | 1.00 |
| H3K4me1 as H3K27ac | 0.00 |
| H3K4me1 as H3K27me3 | 1.00 |
| H3K4me1 as H3K36me3 | 1.00 |
| H3K4me1 as H3K4me3 | 1.00 |
| H3K4me1 as H3K9me3 | 1.00 |
| H3K4me1 as chipseq-control | 1.00 |
| H3K4me3 as DNase-seq | 1.00 |
| H3K4me3 as H3K27ac | 1.00 |
| H3K4me3 as H3K27me3 | 1.00 |
| H3K4me3 as H3K36me3 | 1.00 |
| H3K4me3 as H3K4me1 | 1.00 |
| H3K4me3 as H3K9me3 | 1.00 |
| H3K4me3 as chipseq-control | 1.00 |
| H3K9me3 as DNase-seq | 1.00 |
| H3K9me3 as H3K27ac | 1.00 |
| H3K9me3 as H3K27me3 | 1.00 |
| H3K9me3 as H3K36me3 | 1.00 |
| H3K9me3 as H3K4me1 | 1.00 |
| H3K9me3 as H3K4me3 | 1.00 |
| H3K9me3 as chipseq-control | 1.00 |
| chipseq-control as DNase-seq | 1.00 |
| chipseq-control as H3K27ac | 1.00 |
| chipseq-control as H3K27me3 | 1.00 |
| chipseq-control as H3K36me3 | 1.00 |
| chipseq-control as H3K4me1 | 1.00 |
| chipseq-control as H3K4me3 | 1.00 |
| chipseq-control as H3K9me3 | 1.00 |

## Gate bar D36: <=2 of 8 + floor

Effect = set distance / real 5-95 % range of the real tracks. Floor per statistic = the 0.0 quantile of the effect over 400 held-out real-vs-real sets (floor batch). A statistic fails when adjusted p <= alpha AND effect > floor; a set of assays passes when at most 2 high-weight assays fail.

| statistic | floor | median effect (real) | n |
|---|---|---|---|
| acf_25bp | 0.0465 | 0.1989 | 400 |
| acf_100bp | 0.0624 | 0.2092 | 400 |
| acf_1kb | 0.0483 | 0.1878 | 400 |
| acf_10kb | 0.0609 | 0.2131 | 400 |
| acf_100kb | 0.0617 | 0.2037 | 400 |
| top1_share | 0.0421 | 0.2000 | 400 |
| gc_slope | 0.0652 | 0.2129 | 400 |
| map_slope | 0.0401 | 0.1997 | 400 |
| w1_log1p_cpm_25bp | 0.0605 | 0.2573 | 400 |
| w1_log1p_cpm_1kb | 0.0541 | 0.2457 | 400 |
| pearson_log1p_cpm_1kb | 0.0674 | 0.2666 | 400 |

Gate-test batch (100 sets of 8 assays, drawn apart from the floor batch): pass rate 0.950 (SE 0.022; Poisson-binomial from per-assay rates 0.954); without the floor 0.950. Failing assays per set: {'0': 42, '1': 33, '2': 20, '3': 5}.

| assay | sets | fail (floor) | fail (significance only) |
|---|---|---|---|
| DNase-seq | 100 | 0.060 | 0.060 |
| H3K27ac | 100 | 0.100 | 0.100 |
| H3K27me3 | 100 | 0.040 | 0.040 |
| H3K36me3 | 100 | 0.230 | 0.230 |
| H3K4me1 | 100 | 0.100 | 0.100 |
| H3K4me3 | 100 | 0.130 | 0.130 |
| H3K9me3 | 100 | 0.100 | 0.100 |
| chipseq-control | 100 | 0.120 | 0.120 |

Power under the floor: wrong-assay assay sets fail at 0.923; random wrong 8-assay sets fail at 1.000 (1000 sets); hardest impostor per assay, expected failing assays 5.67.

| target | hardest impostor | its fail rate |
|---|---|---|
| DNase-seq | H3K27ac | 1.00 |
| H3K27ac | H3K4me1 | 0.00 |
| H3K27me3 | DNase-seq | 1.00 |
| H3K36me3 | DNase-seq | 1.00 |
| H3K4me1 | H3K27ac | 0.00 |
| H3K4me3 | DNase-seq | 1.00 |
| H3K9me3 | H3K27me3 | 0.67 |
| chipseq-control | DNase-seq | 1.00 |

| target | wrong-assay fail rate |
|---|---|
| DNase-seq | 1.00 |
| H3K27ac | 0.86 |
| H3K27me3 | 1.00 |
| H3K36me3 | 1.00 |
| H3K4me1 | 0.57 |
| H3K4me3 | 1.00 |
| H3K9me3 | 0.95 |
| chipseq-control | 1.00 |

## Floor quantile D37: real 8-assay pass closest to 0.9

Tuning batch: the 25 training draws (real, apart from the floor and gate-test batches). Chosen q = 0.0 (tuning pass 0.960; ties to the lowest q). Reachable tuning pass over the grid: 0.960-1.000; without a floor 0.960. The gate-test columns are a confirmation only.

| q | tuning pass | gate-test pass | wrong-assay power | wrong 8-assay sets fail |
|---|---|---|---|---|
| 0.0 | 0.960 | 0.950 | 0.923 | 1.000 |
| 0.05 | 0.960 | 0.950 | 0.923 | 1.000 |
| 0.1 | 0.960 | 0.950 | 0.923 | 1.000 |
| 0.15 | 0.960 | 0.950 | 0.923 | 1.000 |
| 0.2 | 0.960 | 0.950 | 0.923 | 1.000 |
| 0.25 | 0.960 | 0.950 | 0.923 | 1.000 |
| 0.3 | 0.960 | 0.950 | 0.923 | 1.000 |
| 0.35 | 0.960 | 0.950 | 0.923 | 1.000 |
| 0.4 | 0.960 | 0.950 | 0.923 | 1.000 |
| 0.45 | 0.960 | 0.950 | 0.923 | 1.000 |
| 0.5 | 0.960 | 0.950 | 0.923 | 1.000 |
| 0.55 | 0.960 | 0.950 | 0.923 | 1.000 |
| 0.6 | 0.960 | 0.950 | 0.923 | 1.000 |
| 0.65 | 0.960 | 0.950 | 0.923 | 1.000 |
| 0.7 | 0.960 | 0.950 | 0.923 | 1.000 |
| 0.75 | 1.000 | 0.950 | 0.923 | 1.000 |
| 0.8 | 1.000 | 0.950 | 0.923 | 1.000 |
| 0.85 | 1.000 | 0.950 | 0.887 | 1.000 |
| 0.9 | 1.000 | 0.970 | 0.833 | 1.000 |
| 0.95 | 1.000 | 0.990 | 0.625 | 0.990 |
| 0.99 | 1.000 | 1.000 | 0.274 | 0.366 |

Replaced quantile 0.95 (D36): gate-test pass 0.990 (SE 0.010), wrong-assay power 0.625.

| target | power q 0.0 | power q 0.95 |
|---|---|---|
| DNase-seq | 1.00 | 1.00 |
| H3K27ac | 0.86 | 0.43 |
| H3K27me3 | 1.00 | 0.67 |
| H3K36me3 | 1.00 | 0.29 |
| H3K4me1 | 0.57 | 0.19 |
| H3K4me3 | 1.00 | 0.71 |
| H3K9me3 | 0.95 | 0.71 |
| chipseq-control | 1.00 | 1.00 |

Floor: calibrated (gate pass rate 0.950, SE 0.022, 100 held-out real sets)

Band [0.8, 0.97] (nominal 0.9); the verdict uses the pooled rate.

Calibration: calibrated (0.892; held-out real set pass rate, SE 0.022, 204 testable sets, alpha 0.1)
