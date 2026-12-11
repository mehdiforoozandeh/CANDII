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

Band [0.8, 0.97] (nominal 0.9); the verdict uses the pooled rate.

Calibration: calibrated (0.892; held-out real set pass rate, SE 0.022, 204 testable sets, alpha 0.1)
