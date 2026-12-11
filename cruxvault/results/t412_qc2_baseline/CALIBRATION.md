# QC v2 calibration

Real `/project/compbio-lab/mfa76/t412/data/tables/eic_v1_3_2_c3`, uniform layer, fold of 15 experiments excluded, chromosomes chr21, seed 0. High-weight assays (8): DNase-seq, H3K27ac, H3K27me3, H3K36me3, H3K4me1, H3K4me3, H3K9me3, chipseq-control.

## Tuning (5 cell folds, training rows only)

Chosen per-track coverage 0.9: CV assay pass rate 0.923 over 13 assays (240 scored tracks).

| per-track coverage | CV assay pass rate | assays |
|---|---|---|
| 0.8 | 0.538 | 13 |
| 0.82 | 0.615 | 13 |
| 0.84 | 0.769 | 13 |
| 0.86 | 0.846 | 13 |
| 0.88 | 0.846 | 13 |
| 0.9 | 0.923 | 13 |
| 0.92 | 1.000 | 13 |
| 0.94 | 1.000 | 13 |
| 0.95 | 1.000 | 13 |
| 0.96 | 1.000 | 13 |
| 0.97 | 1.000 | 13 |
| 0.98 | 1.000 | 13 |
| 0.99 | 1.000 | 13 |

## Held-out val result (one pass, frozen interval)

| statistic | factor | CV coverage | val coverage |
|---|---|---|---|
| acf_25bp | 0.937 | 0.902 | 0.889 |
| acf_100bp | 0.915 | 0.902 | 0.926 |
| acf_1kb | 0.870 | 0.902 | 0.815 |
| acf_10kb | 0.803 | 0.902 | 0.815 |
| acf_100kb | 0.832 | 0.902 | 0.852 |
| top1_share | 0.898 | 0.902 | 0.926 |
| gc_slope | 1.067 | 0.902 | 0.852 |
| map_slope | 1.015 | 0.902 | 0.926 |
| w1_log1p_cpm_25bp | 1.815 | 0.905 | 0.950 |
| w1_log1p_cpm_1kb | 2.795 | 0.905 | 0.900 |
| pearson_log1p_cpm_1kb | 3.624 | 0.902 | 0.704 |

| val assay | pass |
|---|---|

Band [0.8, 0.97] (nominal 0.9); a val assay counts with >= 3 pooled base tracks.

Calibration: too strict (held-out real assay pass rate n/a, n 0 assays of 36 tracks)
