# QC v2 calibration

Real `/project/compbio-lab/mfa76/t412/data/tables/eic_v1_3_2_c3`, uniform layer, fold of 15 experiments excluded, chromosomes chr21, seed 0. High-weight assays (8): DNase-seq, H3K27ac, H3K27me3, H3K36me3, H3K4me1, H3K4me3, H3K9me3, chipseq-control.

An event is a random subset of 16 gated tracks pooled over assays, judged by the statistic rule over all gate statistics (2000 subsets).

## Tuning (5 cell folds, training rows only)

Chosen per-track coverage 0.86: CV event pass rate 0.908 over 2000 events (240 scored tracks).

| per-track coverage | CV event pass rate | events |
|---|---|---|
| 0.8 | 0.584 | 2000 |
| 0.82 | 0.709 | 2000 |
| 0.84 | 0.814 | 2000 |
| 0.86 | 0.908 | 2000 |
| 0.88 | 0.953 | 2000 |
| 0.9 | 0.985 | 2000 |
| 0.92 | 0.996 | 2000 |
| 0.94 | 1.000 | 2000 |
| 0.95 | 1.000 | 2000 |
| 0.96 | 1.000 | 2000 |
| 0.97 | 1.000 | 2000 |
| 0.98 | 1.000 | 2000 |
| 0.99 | 1.000 | 2000 |

## Held-out val result (one pass, frozen interval)

36 val tracks, 33 gated (6 at the nearest settings).

| statistic | factor | CV coverage | val coverage | val n | val SE |
|---|---|---|---|---|---|
| acf_25bp | 0.863 | 0.867 | 0.697 | 33 | 0.080 |
| acf_100bp | 0.891 | 0.867 | 0.879 | 33 | 0.057 |
| acf_1kb | 0.836 | 0.867 | 0.818 | 33 | 0.067 |
| acf_10kb | 0.791 | 0.867 | 0.848 | 33 | 0.062 |
| acf_100kb | 0.828 | 0.867 | 0.848 | 33 | 0.062 |
| top1_share | 0.826 | 0.867 | 0.879 | 33 | 0.057 |
| gc_slope | 0.896 | 0.867 | 0.818 | 33 | 0.067 |
| map_slope | 0.837 | 0.867 | 0.879 | 33 | 0.057 |
| w1_log1p_cpm_25bp | 1.634 | 0.866 | 0.950 | 20 | 0.049 |
| w1_log1p_cpm_1kb | 2.150 | 0.866 | 0.850 | 20 | 0.080 |
| pearson_log1p_cpm_1kb | 0.959 | 0.867 | 0.758 | 33 | 0.075 |

| event size | gated val tracks | events | pass rate |
|---|---|---|---|
| 3 | 33 | 1891 | 0.955 |
| 8 | 33 | 2000 | 0.745 |
| 16 | 33 | 2000 | 0.603 |

Band [0.8, 0.97] (nominal 0.9); the verdict uses event size 16.

Calibration: too strict (held-out real event pass rate 0.603, event size 16, 33 gated val tracks of 36)
