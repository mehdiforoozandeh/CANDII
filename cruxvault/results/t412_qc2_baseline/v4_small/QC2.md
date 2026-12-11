# QC v2

Synthetic `/project/compbio-lab/mfa76/t412/synth/v4_small/tables/synth` against real `/project/compbio-lab/mfa76/t412/data/tables/eic_v1_3_2_c3` (uniform layer, fold of 15 experiments excluded), chromosomes chr21, seed 0, calibration `/project/compbio-lab/mfa76/t412/v6_work/C13b/calibration/qc2_calibration.json` (per-track coverage 0.9).

| assay | high-weight | syn | gated | validity | marginals | correlation | count model | pass |
|---|---|---|---|---|---|---|---|---|
| ATAC-seq | no | 6 | 5 | pass | fail | fail | fail | fail |
| DNase-seq | yes | 10 | 5 | pass | fail | pass | pass | fail |
| H2AFZ | no | 2 | 1 | pass | not run | pass | fail | fail |
| H2AK5ac | no | 2 | 1 | pass | not run | pass | fail | fail |
| H2AK9ac | no | 2 | 0 | pass | not run | not run | fail | fail |
| H2BK12ac | no | 4 | 2 | pass | pass | pass | fail | fail |
| H2BK15ac | no | 2 | 0 | pass | not run | not run | pass | fail |
| H2BK5ac | no | 6 | 3 | pass | pass | pass | pass | pass |
| H3K14ac | no | 2 | 0 | pass | not run | not run | pass | fail |
| H3K23ac | no | 2 | 1 | pass | not run | pass | fail | fail |
| H3K27ac | yes | 16 | 9 | pass | fail | pass | pass | fail |
| H3K27me3 | yes | 16 | 8 | pass | fail | pass | fail | fail |
| H3K36me3 | yes | 16 | 8 | pass | fail | pass | pass | fail |
| H3K4ac | no | 4 | 1 | pass | not run | pass | pass | fail |
| H3K4me1 | yes | 16 | 6 | pass | pass | pass | pass | pass |
| H3K4me2 | no | 6 | 3 | pass | pass | pass | pass | pass |
| H3K4me3 | yes | 16 | 10 | pass | fail | pass | pass | fail |
| H3K79me1 | no | 2 | 1 | pass | pass | pass | pass | pass |
| H3K79me2 | no | 2 | 1 | pass | pass | pass | fail | fail |
| H3K9me1 | no | 2 | 0 | pass | not run | not run | pass | fail |
| H3K9me2 | no | 2 | 0 | pass | not run | not run | fail | fail |
| H3K9me3 | yes | 16 | 7 | pass | fail | pass | pass | fail |
| H4K20me1 | no | 2 | 0 | pass | not run | not run | fail | fail |
| H4K5ac | no | 2 | 2 | pass | not run | fail | pass | fail |
| H4K8ac | no | 2 | 0 | pass | not run | not run | fail | fail |
| H4K91ac | no | 2 | 1 | pass | pass | pass | pass | pass |
| chipseq-control | yes | 16 | 15 | pass | fail | pass | pass | fail |

| assay | statistic | ref | n | k_in | need | status | median | interval |
|---|---|---|---|---|---|---|---|---|
| ATAC-seq | acf_25bp | adjusted | 5 | 1 | 3 | fail | 0.9372 | [0.9107, 0.9545] |
| ATAC-seq | acf_100bp | adjusted | 5 | 1 | 3 | fail | 0.7076 | [0.6145, 0.7750] |
| ATAC-seq | acf_1kb | adjusted | 5 | 1 | 3 | fail | 0.3001 | [0.2303, 0.3746] |
| ATAC-seq | acf_10kb | adjusted | 5 | 3 | 3 | pass | 0.1237 | [0.1158, 0.1887] |
| ATAC-seq | acf_100kb | adjusted | 5 | 3 | 3 | pass | 0.0879 | [0.0661, 0.1380] |
| ATAC-seq | top1_share | adjusted | 5 | 3 | 3 | pass | 0.1848 | [0.0412, 0.2367] |
| ATAC-seq | gc_slope | adjusted | 5 | 2 | 3 | fail | 5.8189 | [2.5740, 5.8242] |
| ATAC-seq | map_slope | adjusted | 5 | 2 | 3 | fail | -0.0879 | [-0.0726, 0.1148] |
| ATAC-seq | w1_log1p_cpm_25bp | thinned | 3 | 0 | 1 | fail | 0.1910 | [n/a, 0.0718] |
| ATAC-seq | w1_log1p_cpm_1kb | thinned | 3 | 0 | 1 | fail | 0.7709 | [n/a, 0.2130] |
| ATAC-seq | pearson_log1p_cpm_1kb | depth_view | 5 | 1 | 3 | fail | 0.5935 | [0.7263, 0.7494] |
| ATAC-seq | ks_cpm_25bp | thinned | 3 | 1 | 1 | report | 0.4461 | [n/a, 0.2468] |
| ATAC-seq | ks_cpm_1kb | thinned | 3 | 0 | 1 | report | 0.3745 | [n/a, 0.1911] |
| ATAC-seq | zero_frac | thinned | 3 | 0 | 1 | report | 0.5307 | [0.1596, 0.2534] |
| ATAC-seq | q50_cpm | thinned | 3 | 0 | 1 | report | 0.0000 | [0.4817, 0.5670] |
| ATAC-seq | q90_cpm | thinned | 3 | 1 | 1 | report | 1.8088 | [1.3817, 1.7314] |
| ATAC-seq | q99_cpm | thinned | 3 | 1 | 1 | report | 7.6372 | [2.3184, 6.9254] |
| ATAC-seq | q999_cpm | thinned | 3 | 2 | 1 | report | 30.1469 | [1.6249, 36.7504] |
| DNase-seq | acf_25bp | adjusted | 5 | 0 | 3 | fail | 0.9514 | [0.8950, 0.9391] |
| DNase-seq | acf_100bp | adjusted | 5 | 0 | 3 | fail | 0.7812 | [0.5508, 0.7316] |
| DNase-seq | acf_1kb | adjusted | 5 | 0 | 3 | fail | 0.3789 | [0.1296, 0.3476] |
| DNase-seq | acf_10kb | adjusted | 5 | 4 | 3 | pass | 0.2011 | [0.0592, 0.2202] |
| DNase-seq | acf_100kb | adjusted | 5 | 0 | 3 | fail | 0.1589 | [0.0310, 0.1397] |
| DNase-seq | top1_share | adjusted | 5 | 4 | 3 | pass | 0.2818 | [0.0884, 0.3229] |
| DNase-seq | gc_slope | adjusted | 5 | 0 | 3 | fail | 11.6053 | [0.0077, 7.0618] |
| DNase-seq | map_slope | adjusted | 5 | 5 | 3 | pass | -0.7327 | [-0.9364, -0.5631] |
| DNase-seq | w1_log1p_cpm_25bp | thinned | 5 | 3 | 3 | pass | 0.1110 | [n/a, 0.1181] |
| DNase-seq | w1_log1p_cpm_1kb | thinned | 5 | 1 | 3 | fail | 0.8584 | [n/a, 0.4431] |
| DNase-seq | pearson_log1p_cpm_1kb | depth_view | 5 | 5 | 3 | pass | 0.5066 | [0.3617, 0.8325] |
| DNase-seq | ks_cpm_25bp | thinned | 5 | 4 | 3 | report | 0.3199 | [n/a, 0.3506] |
| DNase-seq | ks_cpm_1kb | thinned | 5 | 1 | 3 | report | 0.3516 | [n/a, 0.2675] |
| DNase-seq | zero_frac | thinned | 5 | 3 | 3 | report | 0.6500 | [0.3147, 0.6251] |
| DNase-seq | q50_cpm | thinned | 5 | 4 | 3 | report | 0.0000 | [0.0000, 0.5648] |
| DNase-seq | q90_cpm | thinned | 5 | 4 | 3 | report | 1.9610 | [0.5364, 1.9624] |
| DNase-seq | q99_cpm | thinned | 5 | 5 | 3 | report | 8.8152 | [2.2696, 11.2643] |
| DNase-seq | q999_cpm | thinned | 5 | 5 | 3 | report | 41.6295 | [-2.1858, 70.1646] |
| H2AFZ | acf_25bp | adjusted | 1 | 1 | 0 | pass | 0.9605 | [0.8250, 0.9609] |
| H2AFZ | acf_100bp | adjusted | 1 | 1 | 0 | pass | 0.7745 | [0.2179, 0.8001] |
| H2AFZ | acf_1kb | adjusted | 1 | 1 | 0 | pass | 0.3412 | [-0.0029, 0.4111] |
| H2AFZ | acf_10kb | adjusted | 1 | 1 | 0 | pass | 0.1255 | [0.0065, 0.2462] |
| H2AFZ | acf_100kb | adjusted | 1 | 1 | 0 | pass | 0.0815 | [-0.0030, 0.1539] |
| H2AFZ | top1_share | adjusted | 1 | 1 | 0 | pass | 0.3292 | [-0.0565, 0.4337] |
| H2AFZ | gc_slope | adjusted | 1 | 1 | 0 | pass | 14.9649 | [-1.8900, 18.6234] |
| H2AFZ | map_slope | adjusted | 1 | 1 | 0 | pass | -0.7953 | [-1.2667, -0.4824] |
| H2AFZ | w1_log1p_cpm_25bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H2AFZ | w1_log1p_cpm_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H2AFZ | pearson_log1p_cpm_1kb | depth_view | 1 | 1 | 0 | pass | 0.4678 | [0.0810, 0.4914] |
| H2AFZ | ks_cpm_25bp | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2AFZ | ks_cpm_1kb | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2AFZ | zero_frac | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2AFZ | q50_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2AFZ | q90_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2AFZ | q99_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2AFZ | q999_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2AK5ac | acf_25bp | adjusted | 1 | 1 | 0 | pass | 0.9738 | [0.8439, 0.9789] |
| H2AK5ac | acf_100bp | adjusted | 1 | 1 | 0 | pass | 0.8491 | [0.2944, 0.8735] |
| H2AK5ac | acf_1kb | adjusted | 1 | 1 | 0 | pass | 0.5089 | [0.1231, 0.5404] |
| H2AK5ac | acf_10kb | adjusted | 1 | 1 | 0 | pass | 0.3458 | [0.1519, 0.3929] |
| H2AK5ac | acf_100kb | adjusted | 1 | 0 | 0 | pass | 0.2590 | [0.0946, 0.2529] |
| H2AK5ac | top1_share | adjusted | 1 | 1 | 0 | pass | 0.1708 | [-0.1856, 0.3035] |
| H2AK5ac | gc_slope | adjusted | 1 | 1 | 0 | pass | 20.6252 | [1.2342, 21.7211] |
| H2AK5ac | map_slope | adjusted | 1 | 1 | 0 | pass | -0.6607 | [-1.2315, -0.4546] |
| H2AK5ac | w1_log1p_cpm_25bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H2AK5ac | w1_log1p_cpm_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H2AK5ac | pearson_log1p_cpm_1kb | depth_view | 1 | 1 | 0 | pass | 0.6949 | [0.4701, 0.7234] |
| H2AK5ac | ks_cpm_25bp | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2AK5ac | ks_cpm_1kb | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2AK5ac | zero_frac | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2AK5ac | q50_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2AK5ac | q90_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2AK5ac | q99_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2AK5ac | q999_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2AK9ac | acf_25bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H2AK9ac | acf_100bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H2AK9ac | acf_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H2AK9ac | acf_10kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H2AK9ac | acf_100kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H2AK9ac | top1_share | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H2AK9ac | gc_slope | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H2AK9ac | map_slope | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H2AK9ac | w1_log1p_cpm_25bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H2AK9ac | w1_log1p_cpm_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H2AK9ac | pearson_log1p_cpm_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H2AK9ac | ks_cpm_25bp | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2AK9ac | ks_cpm_1kb | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2AK9ac | zero_frac | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2AK9ac | q50_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2AK9ac | q90_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2AK9ac | q99_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2AK9ac | q999_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2BK12ac | acf_25bp | adjusted | 2 | 1 | 0 | pass | 0.9456 | [0.8270, 0.9626] |
| H2BK12ac | acf_100bp | adjusted | 2 | 1 | 0 | pass | 0.7353 | [0.2088, 0.7898] |
| H2BK12ac | acf_1kb | adjusted | 2 | 1 | 0 | pass | 0.3923 | [0.0382, 0.4541] |
| H2BK12ac | acf_10kb | adjusted | 2 | 1 | 0 | pass | 0.2583 | [0.0644, 0.3048] |
| H2BK12ac | acf_100kb | adjusted | 2 | 1 | 0 | pass | 0.1973 | [0.0426, 0.2003] |
| H2BK12ac | top1_share | adjusted | 2 | 2 | 0 | pass | 0.2697 | [-0.0797, 0.4100] |
| H2BK12ac | gc_slope | adjusted | 2 | 1 | 0 | pass | 21.2989 | [7.0324, 27.5339] |
| H2BK12ac | map_slope | adjusted | 2 | 2 | 0 | pass | -0.7269 | [-1.2791, -0.4974] |
| H2BK12ac | w1_log1p_cpm_25bp | thinned | 1 | 1 | 0 | pass | 0.0598 | [n/a, 0.1572] |
| H2BK12ac | w1_log1p_cpm_1kb | thinned | 1 | 1 | 0 | pass | 0.2908 | [n/a, 0.6176] |
| H2BK12ac | pearson_log1p_cpm_1kb | depth_view | 2 | 1 | 0 | pass | 0.6691 | [0.5969, 0.6627] |
| H2BK12ac | ks_cpm_25bp | thinned | 1 | 1 | 0 | report | 0.1634 | [n/a, 0.1654] |
| H2BK12ac | ks_cpm_1kb | thinned | 1 | 1 | 0 | report | 0.1478 | [n/a, 0.2158] |
| H2BK12ac | zero_frac | thinned | 1 | 1 | 0 | report | 0.6572 | [0.4421, 0.7430] |
| H2BK12ac | q50_cpm | thinned | 1 | 1 | 0 | report | 0.0000 | [0.0000, 0.0000] |
| H2BK12ac | q90_cpm | thinned | 1 | 1 | 0 | report | 2.0163 | [1.7339, 2.2422] |
| H2BK12ac | q99_cpm | thinned | 1 | 1 | 0 | report | 8.0650 | [4.0460, 8.8724] |
| H2BK12ac | q999_cpm | thinned | 1 | 1 | 0 | report | 18.1463 | [3.7908, 21.9207] |
| H2BK15ac | acf_25bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H2BK15ac | acf_100bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H2BK15ac | acf_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H2BK15ac | acf_10kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H2BK15ac | acf_100kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H2BK15ac | top1_share | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H2BK15ac | gc_slope | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H2BK15ac | map_slope | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H2BK15ac | w1_log1p_cpm_25bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H2BK15ac | w1_log1p_cpm_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H2BK15ac | pearson_log1p_cpm_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H2BK15ac | ks_cpm_25bp | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2BK15ac | ks_cpm_1kb | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2BK15ac | zero_frac | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2BK15ac | q50_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2BK15ac | q90_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2BK15ac | q99_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2BK15ac | q999_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2BK5ac | acf_25bp | adjusted | 3 | 2 | 1 | pass | 0.9686 | [0.8419, 0.9774] |
| H2BK5ac | acf_100bp | adjusted | 3 | 2 | 1 | pass | 0.8280 | [0.2824, 0.8629] |
| H2BK5ac | acf_1kb | adjusted | 3 | 2 | 1 | pass | 0.4494 | [0.0540, 0.4698] |
| H2BK5ac | acf_10kb | adjusted | 3 | 2 | 1 | pass | 0.2658 | [0.0540, 0.2945] |
| H2BK5ac | acf_100kb | adjusted | 3 | 1 | 1 | pass | 0.2080 | [0.0331, 0.1908] |
| H2BK5ac | top1_share | adjusted | 3 | 3 | 1 | pass | 0.2199 | [-0.0723, 0.4173] |
| H2BK5ac | gc_slope | adjusted | 3 | 3 | 1 | pass | 15.8639 | [-1.5039, 18.9948] |
| H2BK5ac | map_slope | adjusted | 3 | 3 | 1 | pass | -0.7039 | [-1.2007, -0.4124] |
| H2BK5ac | w1_log1p_cpm_25bp | thinned | 1 | 1 | 0 | pass | 0.1112 | [n/a, 0.1815] |
| H2BK5ac | w1_log1p_cpm_1kb | thinned | 1 | 0 | 0 | pass | 0.7439 | [n/a, 0.7236] |
| H2BK5ac | pearson_log1p_cpm_1kb | depth_view | 3 | 1 | 1 | pass | 0.5848 | [0.2307, 0.6331] |
| H2BK5ac | ks_cpm_25bp | thinned | 1 | 1 | 0 | report | 0.2324 | [n/a, 0.2701] |
| H2BK5ac | ks_cpm_1kb | thinned | 1 | 1 | 0 | report | 0.2673 | [n/a, 0.3125] |
| H2BK5ac | zero_frac | thinned | 1 | 1 | 0 | report | 0.5931 | [0.4567, 0.8264] |
| H2BK5ac | q50_cpm | thinned | 1 | 1 | 0 | report | 0.0000 | [0.0000, 0.0000] |
| H2BK5ac | q90_cpm | thinned | 1 | 1 | 0 | report | 1.9701 | [0.7177, 2.6639] |
| H2BK5ac | q99_cpm | thinned | 1 | 1 | 0 | report | 8.3730 | [3.7001, 13.3103] |
| H2BK5ac | q999_cpm | thinned | 1 | 1 | 0 | report | 28.5666 | [4.4118, 41.9733] |
| H3K14ac | acf_25bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K14ac | acf_100bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K14ac | acf_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K14ac | acf_10kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K14ac | acf_100kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K14ac | top1_share | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K14ac | gc_slope | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K14ac | map_slope | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K14ac | w1_log1p_cpm_25bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K14ac | w1_log1p_cpm_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K14ac | pearson_log1p_cpm_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K14ac | ks_cpm_25bp | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K14ac | ks_cpm_1kb | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K14ac | zero_frac | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K14ac | q50_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K14ac | q90_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K14ac | q99_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K14ac | q999_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K23ac | acf_25bp | adjusted | 1 | 0 | 0 | pass | 0.9834 | [0.8380, 0.9681] |
| H3K23ac | acf_100bp | adjusted | 1 | 0 | 0 | pass | 0.8572 | [0.2499, 0.8131] |
| H3K23ac | acf_1kb | adjusted | 1 | 1 | 0 | pass | 0.4881 | [0.0793, 0.5135] |
| H3K23ac | acf_10kb | adjusted | 1 | 1 | 0 | pass | 0.3046 | [0.1076, 0.3556] |
| H3K23ac | acf_100kb | adjusted | 1 | 1 | 0 | pass | 0.2543 | [0.0892, 0.2547] |
| H3K23ac | top1_share | adjusted | 1 | 1 | 0 | pass | 0.3460 | [-0.0852, 0.3981] |
| H3K23ac | gc_slope | adjusted | 1 | 0 | 0 | pass | 29.1686 | [5.1619, 25.5127] |
| H3K23ac | map_slope | adjusted | 1 | 1 | 0 | pass | -0.7498 | [-1.2515, -0.5120] |
| H3K23ac | w1_log1p_cpm_25bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K23ac | w1_log1p_cpm_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K23ac | pearson_log1p_cpm_1kb | depth_view | 1 | 0 | 0 | pass | 0.7552 | [0.1822, 0.7506] |
| H3K23ac | ks_cpm_25bp | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K23ac | ks_cpm_1kb | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K23ac | zero_frac | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K23ac | q50_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K23ac | q90_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K23ac | q99_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K23ac | q999_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K27ac | acf_25bp | adjusted | 9 | 5 | 6 | fail | 0.8833 | [0.8741, 1.0022] |
| H3K27ac | acf_100bp | adjusted | 9 | 7 | 6 | pass | 0.5313 | [0.4165, 0.9737] |
| H3K27ac | acf_1kb | adjusted | 9 | 7 | 6 | pass | 0.2181 | [0.1542, 0.5957] |
| H3K27ac | acf_10kb | adjusted | 9 | 9 | 6 | pass | 0.1245 | [0.0572, 0.3078] |
| H3K27ac | acf_100kb | adjusted | 9 | 9 | 6 | pass | 0.0803 | [0.0205, 0.1925] |
| H3K27ac | top1_share | adjusted | 9 | 8 | 6 | pass | 0.0902 | [0.0299, 0.5075] |
| H3K27ac | gc_slope | adjusted | 9 | 9 | 6 | pass | 4.7847 | [-3.0892, 17.1272] |
| H3K27ac | map_slope | adjusted | 9 | 9 | 6 | pass | -0.7937 | [-1.1562, -0.4466] |
| H3K27ac | w1_log1p_cpm_25bp | thinned | 8 | 8 | 5 | pass | 0.1233 | [n/a, 0.2279] |
| H3K27ac | w1_log1p_cpm_1kb | thinned | 8 | 8 | 5 | pass | 0.2565 | [n/a, 1.4756] |
| H3K27ac | pearson_log1p_cpm_1kb | depth_view | 9 | 9 | 6 | pass | 0.5545 | [0.1421, 0.6744] |
| H3K27ac | ks_cpm_25bp | thinned | 8 | 8 | 5 | report | 0.2525 | [n/a, 0.4130] |
| H3K27ac | ks_cpm_1kb | thinned | 8 | 8 | 5 | report | 0.1808 | [n/a, 0.6081] |
| H3K27ac | zero_frac | thinned | 8 | 8 | 5 | report | 0.4847 | [0.0822, 0.8927] |
| H3K27ac | q50_cpm | thinned | 8 | 8 | 5 | report | 0.1933 | [-0.2270, 0.8262] |
| H3K27ac | q90_cpm | thinned | 8 | 8 | 5 | report | 1.7296 | [0.5121, 3.0222] |
| H3K27ac | q99_cpm | thinned | 8 | 8 | 5 | report | 3.9277 | [0.9768, 16.5841] |
| H3K27ac | q999_cpm | thinned | 8 | 8 | 5 | report | 10.5196 | [-4.3630, 119.8556] |
| H3K27me3 | acf_25bp | adjusted | 8 | 3 | 5 | fail | 0.9762 | [0.8545, 0.9583] |
| H3K27me3 | acf_100bp | adjusted | 8 | 4 | 5 | fail | 0.8723 | [0.3898, 0.8098] |
| H3K27me3 | acf_1kb | adjusted | 8 | 4 | 5 | fail | 0.5721 | [0.0830, 0.5073] |
| H3K27me3 | acf_10kb | adjusted | 8 | 5 | 5 | pass | 0.3903 | [0.0749, 0.3852] |
| H3K27me3 | acf_100kb | adjusted | 8 | 5 | 5 | pass | 0.2435 | [0.0588, 0.2247] |
| H3K27me3 | top1_share | adjusted | 8 | 5 | 5 | pass | 0.1474 | [0.0195, 0.2005] |
| H3K27me3 | gc_slope | adjusted | 8 | 3 | 5 | fail | 10.9849 | [-0.0718, 15.2115] |
| H3K27me3 | map_slope | adjusted | 8 | 6 | 5 | pass | -0.8381 | [-0.9960, -0.5235] |
| H3K27me3 | w1_log1p_cpm_25bp | thinned | 5 | 5 | 3 | pass | 0.1180 | [n/a, 0.1913] |
| H3K27me3 | w1_log1p_cpm_1kb | thinned | 5 | 5 | 3 | pass | 0.7730 | [n/a, 1.8797] |
| H3K27me3 | pearson_log1p_cpm_1kb | depth_view | 8 | 8 | 5 | pass | 0.5330 | [0.2667, 0.7325] |
| H3K27me3 | ks_cpm_25bp | thinned | 5 | 5 | 3 | report | 0.2598 | [n/a, 0.4087] |
| H3K27me3 | ks_cpm_1kb | thinned | 5 | 5 | 3 | report | 0.3122 | [n/a, 0.5038] |
| H3K27me3 | zero_frac | thinned | 5 | 5 | 3 | report | 0.5678 | [0.0575, 0.6726] |
| H3K27me3 | q50_cpm | thinned | 5 | 5 | 3 | report | 0.0000 | [-0.0954, 0.8100] |
| H3K27me3 | q90_cpm | thinned | 5 | 5 | 3 | report | 2.0935 | [1.1405, 2.9732] |
| H3K27me3 | q99_cpm | thinned | 5 | 5 | 3 | report | 6.3643 | [2.1157, 11.3973] |
| H3K27me3 | q999_cpm | thinned | 5 | 4 | 3 | report | 22.0802 | [1.4222, 32.5797] |
| H3K36me3 | acf_25bp | adjusted | 8 | 7 | 5 | pass | 0.9093 | [0.8657, 0.9694] |
| H3K36me3 | acf_100bp | adjusted | 8 | 6 | 5 | pass | 0.6312 | [0.4362, 0.8548] |
| H3K36me3 | acf_1kb | adjusted | 8 | 3 | 5 | fail | 0.3521 | [0.1411, 0.5730] |
| H3K36me3 | acf_10kb | adjusted | 8 | 3 | 5 | fail | 0.2644 | [0.1315, 0.4469] |
| H3K36me3 | acf_100kb | adjusted | 8 | 7 | 5 | pass | 0.1286 | [0.0478, 0.2158] |
| H3K36me3 | top1_share | adjusted | 8 | 8 | 5 | pass | 0.1517 | [0.0429, 0.2276] |
| H3K36me3 | gc_slope | adjusted | 8 | 7 | 5 | pass | 6.8634 | [-0.7480, 13.8742] |
| H3K36me3 | map_slope | adjusted | 8 | 8 | 5 | pass | -0.8490 | [-1.0367, -0.5242] |
| H3K36me3 | w1_log1p_cpm_25bp | thinned | 7 | 7 | 4 | pass | 0.1193 | [n/a, 0.2178] |
| H3K36me3 | w1_log1p_cpm_1kb | thinned | 7 | 4 | 4 | pass | 0.6292 | [n/a, 0.9716] |
| H3K36me3 | pearson_log1p_cpm_1kb | depth_view | 8 | 8 | 5 | pass | 0.5205 | [-0.0256, 0.7870] |
| H3K36me3 | ks_cpm_25bp | thinned | 7 | 6 | 4 | report | 0.2295 | [n/a, 0.3041] |
| H3K36me3 | ks_cpm_1kb | thinned | 7 | 6 | 4 | report | 0.3525 | [n/a, 0.4477] |
| H3K36me3 | zero_frac | thinned | 7 | 7 | 4 | report | 0.6891 | [-0.0097, 0.7389] |
| H3K36me3 | q50_cpm | thinned | 7 | 7 | 4 | report | 0.0000 | [0.0000, 0.8145] |
| H3K36me3 | q90_cpm | thinned | 7 | 7 | 4 | report | 1.8481 | [0.5851, 2.5514] |
| H3K36me3 | q99_cpm | thinned | 7 | 7 | 4 | report | 7.3923 | [-0.1354, 11.8753] |
| H3K36me3 | q999_cpm | thinned | 7 | 7 | 4 | report | 17.0991 | [-1.4997, 22.8155] |
| H3K4ac | acf_25bp | adjusted | 1 | 1 | 0 | pass | 0.9009 | [0.8200, 0.9649] |
| H3K4ac | acf_100bp | adjusted | 1 | 1 | 0 | pass | 0.5864 | [0.2075, 0.8182] |
| H3K4ac | acf_1kb | adjusted | 1 | 1 | 0 | pass | 0.3495 | [0.0499, 0.4365] |
| H3K4ac | acf_10kb | adjusted | 1 | 1 | 0 | pass | 0.2273 | [0.0653, 0.2936] |
| H3K4ac | acf_100kb | adjusted | 1 | 1 | 0 | pass | 0.1747 | [0.0447, 0.1900] |
| H3K4ac | top1_share | adjusted | 1 | 1 | 0 | pass | 0.2301 | [-0.0360, 0.4643] |
| H3K4ac | gc_slope | adjusted | 1 | 1 | 0 | pass | 22.6799 | [4.1751, 24.9246] |
| H3K4ac | map_slope | adjusted | 1 | 1 | 0 | pass | -0.7792 | [-1.3234, -0.4698] |
| H3K4ac | w1_log1p_cpm_25bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K4ac | w1_log1p_cpm_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K4ac | pearson_log1p_cpm_1kb | depth_view | 1 | 1 | 0 | pass | 0.5404 | [0.1820, 0.6162] |
| H3K4ac | ks_cpm_25bp | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K4ac | ks_cpm_1kb | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K4ac | zero_frac | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K4ac | q50_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K4ac | q90_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K4ac | q99_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K4ac | q999_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K4me1 | acf_25bp | adjusted | 6 | 5 | 3 | pass | 0.9356 | [0.8825, 0.9859] |
| H3K4me1 | acf_100bp | adjusted | 6 | 4 | 3 | pass | 0.7267 | [0.4981, 0.9172] |
| H3K4me1 | acf_1kb | adjusted | 6 | 4 | 3 | pass | 0.4016 | [0.1602, 0.5976] |
| H3K4me1 | acf_10kb | adjusted | 6 | 6 | 3 | pass | 0.2350 | [0.0647, 0.3827] |
| H3K4me1 | acf_100kb | adjusted | 6 | 4 | 3 | pass | 0.1504 | [0.0350, 0.2105] |
| H3K4me1 | top1_share | adjusted | 6 | 5 | 3 | pass | 0.1198 | [0.0613, 0.2471] |
| H3K4me1 | gc_slope | adjusted | 6 | 5 | 3 | pass | 7.6425 | [-3.5182, 11.4811] |
| H3K4me1 | map_slope | adjusted | 6 | 6 | 3 | pass | -0.7847 | [-1.0154, -0.5308] |
| H3K4me1 | w1_log1p_cpm_25bp | thinned | 4 | 4 | 2 | pass | 0.1145 | [n/a, 0.2612] |
| H3K4me1 | w1_log1p_cpm_1kb | thinned | 4 | 4 | 2 | pass | 0.6018 | [n/a, 1.2657] |
| H3K4me1 | pearson_log1p_cpm_1kb | depth_view | 6 | 6 | 3 | pass | 0.5538 | [0.2340, 0.7032] |
| H3K4me1 | ks_cpm_25bp | thinned | 4 | 4 | 2 | report | 0.2286 | [n/a, 0.4724] |
| H3K4me1 | ks_cpm_1kb | thinned | 4 | 4 | 2 | report | 0.2772 | [n/a, 0.4755] |
| H3K4me1 | zero_frac | thinned | 4 | 4 | 2 | report | 0.4613 | [-0.0689, 0.7255] |
| H3K4me1 | q50_cpm | thinned | 4 | 4 | 2 | report | 0.2038 | [-0.1568, 0.7730] |
| H3K4me1 | q90_cpm | thinned | 4 | 4 | 2 | report | 1.7518 | [0.1660, 2.7390] |
| H3K4me1 | q99_cpm | thinned | 4 | 4 | 2 | report | 6.2701 | [-1.0039, 18.7653] |
| H3K4me1 | q999_cpm | thinned | 4 | 4 | 2 | report | 12.2309 | [-2.9663, 54.4219] |
| H3K4me2 | acf_25bp | adjusted | 3 | 3 | 1 | pass | 0.9099 | [0.8999, 1.0214] |
| H3K4me2 | acf_100bp | adjusted | 3 | 3 | 1 | pass | 0.6162 | [0.5008, 1.0354] |
| H3K4me2 | acf_1kb | adjusted | 3 | 3 | 1 | pass | 0.3181 | [0.2184, 0.6863] |
| H3K4me2 | acf_10kb | adjusted | 3 | 3 | 1 | pass | 0.1166 | [0.0527, 0.3141] |
| H3K4me2 | acf_100kb | adjusted | 3 | 3 | 1 | pass | 0.0904 | [0.0175, 0.1976] |
| H3K4me2 | top1_share | adjusted | 3 | 2 | 1 | pass | 0.1870 | [0.0972, 0.5699] |
| H3K4me2 | gc_slope | adjusted | 3 | 3 | 1 | pass | 8.5553 | [-2.0348, 18.0638] |
| H3K4me2 | map_slope | adjusted | 3 | 3 | 1 | pass | -0.8489 | [-1.1396, -0.4654] |
| H3K4me2 | w1_log1p_cpm_25bp | thinned | 3 | 3 | 1 | pass | 0.1426 | [n/a, 0.1857] |
| H3K4me2 | w1_log1p_cpm_1kb | thinned | 3 | 2 | 1 | pass | 0.7047 | [n/a, 1.0565] |
| H3K4me2 | pearson_log1p_cpm_1kb | depth_view | 3 | 3 | 1 | pass | 0.5046 | [0.4607, 0.5534] |
| H3K4me2 | ks_cpm_25bp | thinned | 3 | 2 | 1 | report | 0.2979 | [n/a, 0.3550] |
| H3K4me2 | ks_cpm_1kb | thinned | 3 | 2 | 1 | report | 0.3200 | [n/a, 0.4480] |
| H3K4me2 | zero_frac | thinned | 3 | 2 | 1 | report | 0.6015 | [0.3992, 0.8191] |
| H3K4me2 | q50_cpm | thinned | 3 | 3 | 1 | report | 0.0000 | [-0.1365, 0.5908] |
| H3K4me2 | q90_cpm | thinned | 3 | 2 | 1 | report | 1.7760 | [0.8571, 3.8346] |
| H3K4me2 | q99_cpm | thinned | 3 | 2 | 1 | report | 5.9930 | [-2.9017, 14.0472] |
| H3K4me2 | q999_cpm | thinned | 3 | 2 | 1 | report | 24.9709 | [2.3184, 55.6693] |
| H3K4me3 | acf_25bp | adjusted | 10 | 8 | 6 | pass | 0.9291 | [0.8735, 0.9993] |
| H3K4me3 | acf_100bp | adjusted | 10 | 9 | 6 | pass | 0.7040 | [0.4050, 0.9539] |
| H3K4me3 | acf_1kb | adjusted | 10 | 9 | 6 | pass | 0.2971 | [0.1031, 0.5536] |
| H3K4me3 | acf_10kb | adjusted | 10 | 10 | 6 | pass | 0.0854 | [-0.0300, 0.2245] |
| H3K4me3 | acf_100kb | adjusted | 10 | 10 | 6 | pass | 0.0680 | [-0.0228, 0.1498] |
| H3K4me3 | top1_share | adjusted | 10 | 4 | 6 | fail | 0.2103 | [0.1710, 0.6470] |
| H3K4me3 | gc_slope | adjusted | 10 | 8 | 6 | pass | 7.7879 | [-2.5720, 17.6077] |
| H3K4me3 | map_slope | adjusted | 10 | 10 | 6 | pass | -0.6882 | [-1.0478, -0.3366] |
| H3K4me3 | w1_log1p_cpm_25bp | thinned | 8 | 7 | 5 | pass | 0.1661 | [n/a, 0.2219] |
| H3K4me3 | w1_log1p_cpm_1kb | thinned | 8 | 8 | 5 | pass | 0.3069 | [n/a, 1.8110] |
| H3K4me3 | pearson_log1p_cpm_1kb | depth_view | 10 | 10 | 6 | pass | 0.4630 | [0.0968, 0.7144] |
| H3K4me3 | ks_cpm_25bp | thinned | 8 | 8 | 5 | report | 0.2713 | [n/a, 0.3945] |
| H3K4me3 | ks_cpm_1kb | thinned | 8 | 7 | 5 | report | 0.2406 | [n/a, 0.6527] |
| H3K4me3 | zero_frac | thinned | 8 | 8 | 5 | report | 0.4230 | [0.1091, 0.9094] |
| H3K4me3 | q50_cpm | thinned | 8 | 8 | 5 | report | 0.4624 | [0.0000, 0.9543] |
| H3K4me3 | q90_cpm | thinned | 8 | 8 | 5 | report | 1.5998 | [-0.3076, 2.9950] |
| H3K4me3 | q99_cpm | thinned | 8 | 8 | 5 | report | 3.9688 | [0.8834, 10.9022] |
| H3K4me3 | q999_cpm | thinned | 8 | 8 | 5 | report | 35.3145 | [-15.4803, 207.7245] |
| H3K79me1 | acf_25bp | adjusted | 1 | 1 | 0 | pass | 0.8860 | [0.8776, 0.9797] |
| H3K79me1 | acf_100bp | adjusted | 1 | 1 | 0 | pass | 0.5379 | [0.4878, 0.9035] |
| H3K79me1 | acf_1kb | adjusted | 1 | 1 | 0 | pass | 0.1294 | [0.0930, 0.5296] |
| H3K79me1 | acf_10kb | adjusted | 1 | 1 | 0 | pass | 0.1087 | [0.1016, 0.4170] |
| H3K79me1 | acf_100kb | adjusted | 1 | 1 | 0 | pass | 0.0616 | [0.0516, 0.2296] |
| H3K79me1 | top1_share | adjusted | 1 | 1 | 0 | pass | 0.0437 | [-0.0348, 0.1497] |
| H3K79me1 | gc_slope | adjusted | 1 | 1 | 0 | pass | 3.1584 | [-3.3110, 11.8477] |
| H3K79me1 | map_slope | adjusted | 1 | 1 | 0 | pass | -0.6979 | [-0.9220, -0.4507] |
| H3K79me1 | w1_log1p_cpm_25bp | thinned | 1 | 1 | 0 | pass | 0.0786 | [n/a, 0.1617] |
| H3K79me1 | w1_log1p_cpm_1kb | thinned | 1 | 1 | 0 | pass | 0.3372 | [n/a, 1.1451] |
| H3K79me1 | pearson_log1p_cpm_1kb | depth_view | 1 | 1 | 0 | pass | 0.6011 | [0.4804, 0.7340] |
| H3K79me1 | ks_cpm_25bp | thinned | 1 | 0 | 0 | report | 0.3451 | [n/a, 0.1953] |
| H3K79me1 | ks_cpm_1kb | thinned | 1 | 1 | 0 | report | 0.1785 | [n/a, 0.3840] |
| H3K79me1 | zero_frac | thinned | 1 | 1 | 0 | report | 0.2901 | [0.2891, 0.6395] |
| H3K79me1 | q50_cpm | thinned | 1 | 1 | 0 | report | 0.5034 | [-0.1608, 0.5405] |
| H3K79me1 | q90_cpm | thinned | 1 | 0 | 0 | report | 1.5102 | [1.8269, 1.9798] |
| H3K79me1 | q99_cpm | thinned | 1 | 0 | 0 | report | 3.0204 | [3.7511, 9.3041] |
| H3K79me1 | q999_cpm | thinned | 1 | 0 | 0 | report | 4.0272 | [5.9476, 14.8983] |
| H3K79me2 | acf_25bp | adjusted | 1 | 1 | 0 | pass | 0.9844 | [0.8999, 1.0019] |
| H3K79me2 | acf_100bp | adjusted | 1 | 1 | 0 | pass | 0.9141 | [0.5854, 1.0007] |
| H3K79me2 | acf_1kb | adjusted | 1 | 0 | 0 | pass | 0.7268 | [0.2122, 0.6497] |
| H3K79me2 | acf_10kb | adjusted | 1 | 0 | 0 | pass | 0.5163 | [0.1760, 0.4920] |
| H3K79me2 | acf_100kb | adjusted | 1 | 1 | 0 | pass | 0.2036 | [0.0320, 0.2104] |
| H3K79me2 | top1_share | adjusted | 1 | 0 | 0 | pass | 0.2781 | [0.0317, 0.2161] |
| H3K79me2 | gc_slope | adjusted | 1 | 0 | 0 | pass | 7.7385 | [-7.6093, 7.5670] |
| H3K79me2 | map_slope | adjusted | 1 | 1 | 0 | pass | -0.6983 | [-0.9231, -0.4531] |
| H3K79me2 | w1_log1p_cpm_25bp | thinned | 1 | 1 | 0 | pass | 0.1565 | [n/a, 0.1991] |
| H3K79me2 | w1_log1p_cpm_1kb | thinned | 1 | 0 | 0 | pass | 1.0330 | [n/a, 0.8323] |
| H3K79me2 | pearson_log1p_cpm_1kb | depth_view | 1 | 1 | 0 | pass | 0.6085 | [0.1289, 0.7591] |
| H3K79me2 | ks_cpm_25bp | thinned | 1 | 1 | 0 | report | 0.2296 | [n/a, 0.3957] |
| H3K79me2 | ks_cpm_1kb | thinned | 1 | 1 | 0 | report | 0.3426 | [n/a, 0.4778] |
| H3K79me2 | zero_frac | thinned | 1 | 1 | 0 | report | 0.6675 | [0.0539, 0.7014] |
| H3K79me2 | q50_cpm | thinned | 1 | 1 | 0 | report | 0.0000 | [0.0000, 0.9848] |
| H3K79me2 | q90_cpm | thinned | 1 | 1 | 0 | report | 1.6389 | [0.0406, 3.4464] |
| H3K79me2 | q99_cpm | thinned | 1 | 1 | 0 | report | 12.1277 | [1.9489, 20.2037] |
| H3K79me2 | q999_cpm | thinned | 1 | 1 | 0 | report | 30.8110 | [-3.3901, 39.1615] |
| H3K9me1 | acf_25bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me1 | acf_100bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me1 | acf_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me1 | acf_10kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me1 | acf_100kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me1 | top1_share | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me1 | gc_slope | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me1 | map_slope | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me1 | w1_log1p_cpm_25bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me1 | w1_log1p_cpm_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me1 | pearson_log1p_cpm_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me1 | ks_cpm_25bp | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K9me1 | ks_cpm_1kb | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K9me1 | zero_frac | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K9me1 | q50_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K9me1 | q90_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K9me1 | q99_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K9me1 | q999_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K9me2 | acf_25bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me2 | acf_100bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me2 | acf_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me2 | acf_10kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me2 | acf_100kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me2 | top1_share | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me2 | gc_slope | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me2 | map_slope | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me2 | w1_log1p_cpm_25bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me2 | w1_log1p_cpm_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me2 | pearson_log1p_cpm_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me2 | ks_cpm_25bp | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K9me2 | ks_cpm_1kb | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K9me2 | zero_frac | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K9me2 | q50_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K9me2 | q90_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K9me2 | q99_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K9me2 | q999_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K9me3 | acf_25bp | adjusted | 7 | 3 | 4 | fail | 0.8647 | [0.8328, 0.9440] |
| H3K9me3 | acf_100bp | adjusted | 7 | 3 | 4 | fail | 0.4625 | [0.3001, 0.7403] |
| H3K9me3 | acf_1kb | adjusted | 7 | 6 | 4 | pass | 0.1083 | [0.0015, 0.3855] |
| H3K9me3 | acf_10kb | adjusted | 7 | 6 | 4 | pass | 0.0441 | [-0.0195, 0.2620] |
| H3K9me3 | acf_100kb | adjusted | 7 | 5 | 4 | pass | 0.0183 | [0.0059, 0.1582] |
| H3K9me3 | top1_share | adjusted | 7 | 7 | 4 | pass | 0.0863 | [0.0289, 0.2219] |
| H3K9me3 | gc_slope | adjusted | 7 | 7 | 4 | pass | 0.0597 | [-3.0661, 11.0014] |
| H3K9me3 | map_slope | adjusted | 7 | 6 | 4 | pass | -0.7531 | [-0.9070, -0.3392] |
| H3K9me3 | w1_log1p_cpm_25bp | thinned | 4 | 4 | 2 | pass | 0.1098 | [n/a, 0.2201] |
| H3K9me3 | w1_log1p_cpm_1kb | thinned | 4 | 2 | 2 | pass | 0.5180 | [n/a, 0.3182] |
| H3K9me3 | pearson_log1p_cpm_1kb | depth_view | 7 | 7 | 4 | pass | 0.3825 | [-0.0733, 0.4748] |
| H3K9me3 | ks_cpm_25bp | thinned | 4 | 4 | 2 | report | 0.1782 | [n/a, 0.2606] |
| H3K9me3 | ks_cpm_1kb | thinned | 4 | 2 | 2 | report | 0.2037 | [n/a, 0.1854] |
| H3K9me3 | zero_frac | thinned | 4 | 4 | 2 | report | 0.6598 | [0.4119, 0.8369] |
| H3K9me3 | q50_cpm | thinned | 4 | 4 | 2 | report | 0.0000 | [0.0000, 0.4934] |
| H3K9me3 | q90_cpm | thinned | 4 | 4 | 2 | report | 2.1445 | [0.3426, 4.1575] |
| H3K9me3 | q99_cpm | thinned | 4 | 4 | 2 | report | 5.3301 | [1.6388, 7.7390] |
| H3K9me3 | q999_cpm | thinned | 4 | 4 | 2 | report | 10.6603 | [2.2296, 17.3936] |
| H4K20me1 | acf_25bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K20me1 | acf_100bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K20me1 | acf_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K20me1 | acf_10kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K20me1 | acf_100kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K20me1 | top1_share | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K20me1 | gc_slope | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K20me1 | map_slope | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K20me1 | w1_log1p_cpm_25bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K20me1 | w1_log1p_cpm_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K20me1 | pearson_log1p_cpm_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K20me1 | ks_cpm_25bp | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K20me1 | ks_cpm_1kb | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K20me1 | zero_frac | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K20me1 | q50_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K20me1 | q90_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K20me1 | q99_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K20me1 | q999_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K5ac | acf_25bp | adjusted | 2 | 1 | 1 | pass | 0.8738 | [0.8609, 0.9840] |
| H4K5ac | acf_100bp | adjusted | 2 | 1 | 1 | pass | 0.4754 | [0.3517, 0.8914] |
| H4K5ac | acf_1kb | adjusted | 2 | 2 | 1 | pass | 0.2508 | [0.1052, 0.5682] |
| H4K5ac | acf_10kb | adjusted | 2 | 1 | 1 | pass | 0.1670 | [0.1053, 0.3646] |
| H4K5ac | acf_100kb | adjusted | 2 | 2 | 1 | pass | 0.1252 | [0.0511, 0.2291] |
| H4K5ac | top1_share | adjusted | 2 | 2 | 1 | pass | 0.1036 | [-0.1952, 0.2793] |
| H4K5ac | gc_slope | adjusted | 2 | 2 | 1 | pass | 9.0572 | [-4.8788, 15.2624] |
| H4K5ac | map_slope | adjusted | 2 | 2 | 1 | pass | -0.8018 | [-1.2400, -0.5535] |
| H4K5ac | w1_log1p_cpm_25bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K5ac | w1_log1p_cpm_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K5ac | pearson_log1p_cpm_1kb | depth_view | 2 | 0 | 1 | fail | 0.7033 | [0.1122, 0.6110] |
| H4K5ac | ks_cpm_25bp | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K5ac | ks_cpm_1kb | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K5ac | zero_frac | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K5ac | q50_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K5ac | q90_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K5ac | q99_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K5ac | q999_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K8ac | acf_25bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K8ac | acf_100bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K8ac | acf_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K8ac | acf_10kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K8ac | acf_100kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K8ac | top1_share | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K8ac | gc_slope | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K8ac | map_slope | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K8ac | w1_log1p_cpm_25bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K8ac | w1_log1p_cpm_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K8ac | pearson_log1p_cpm_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K8ac | ks_cpm_25bp | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K8ac | ks_cpm_1kb | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K8ac | zero_frac | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K8ac | q50_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K8ac | q90_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K8ac | q99_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K8ac | q999_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K91ac | acf_25bp | adjusted | 1 | 1 | 0 | pass | 0.9647 | [0.8430, 0.9757] |
| H4K91ac | acf_100bp | adjusted | 1 | 1 | 0 | pass | 0.8045 | [0.2739, 0.8455] |
| H4K91ac | acf_1kb | adjusted | 1 | 1 | 0 | pass | 0.4340 | [0.0755, 0.5006] |
| H4K91ac | acf_10kb | adjusted | 1 | 1 | 0 | pass | 0.2774 | [0.0818, 0.3260] |
| H4K91ac | acf_100kb | adjusted | 1 | 0 | 0 | pass | 0.2141 | [0.0492, 0.2109] |
| H4K91ac | top1_share | adjusted | 1 | 1 | 0 | pass | 0.2062 | [-0.0808, 0.4055] |
| H4K91ac | gc_slope | adjusted | 1 | 1 | 0 | pass | 20.7713 | [4.2641, 24.6874] |
| H4K91ac | map_slope | adjusted | 1 | 1 | 0 | pass | -0.7962 | [-1.2633, -0.5042] |
| H4K91ac | w1_log1p_cpm_25bp | thinned | 1 | 1 | 0 | pass | 0.0912 | [n/a, 0.1753] |
| H4K91ac | w1_log1p_cpm_1kb | thinned | 1 | 1 | 0 | pass | 0.5989 | [n/a, 1.2536] |
| H4K91ac | pearson_log1p_cpm_1kb | depth_view | 1 | 1 | 0 | pass | 0.7278 | [0.1137, 0.8366] |
| H4K91ac | ks_cpm_25bp | thinned | 1 | 1 | 0 | report | 0.1702 | [n/a, 0.2337] |
| H4K91ac | ks_cpm_1kb | thinned | 1 | 1 | 0 | report | 0.2175 | [n/a, 0.3459] |
| H4K91ac | zero_frac | thinned | 1 | 1 | 0 | report | 0.6226 | [0.3799, 0.7961] |
| H4K91ac | q50_cpm | thinned | 1 | 1 | 0 | report | 0.0000 | [0.0000, 0.8785] |
| H4K91ac | q90_cpm | thinned | 1 | 1 | 0 | report | 2.2275 | [1.9510, 3.6599] |
| H4K91ac | q99_cpm | thinned | 1 | 1 | 0 | report | 8.9101 | [3.1201, 14.6642] |
| H4K91ac | q999_cpm | thinned | 1 | 1 | 0 | report | 24.0572 | [3.8730, 46.4603] |
| chipseq-control | acf_25bp | adjusted | 15 | 11 | 10 | pass | 0.8902 | [0.8606, 0.9480] |
| chipseq-control | acf_100bp | adjusted | 15 | 10 | 10 | pass | 0.5540 | [0.4486, 0.8132] |
| chipseq-control | acf_1kb | adjusted | 15 | 11 | 10 | pass | 0.1166 | [0.1158, 0.2853] |
| chipseq-control | acf_10kb | adjusted | 15 | 10 | 10 | pass | 0.0937 | [0.0944, 0.2260] |
| chipseq-control | acf_100kb | adjusted | 15 | 9 | 10 | fail | 0.0513 | [0.0564, 0.1554] |
| chipseq-control | top1_share | adjusted | 15 | 14 | 10 | pass | 0.0433 | [0.0267, 0.0717] |
| chipseq-control | gc_slope | adjusted | 15 | 15 | 10 | pass | 1.6363 | [-5.0035, 7.4836] |
| chipseq-control | map_slope | adjusted | 15 | 10 | 10 | pass | -0.7713 | [-0.8339, -0.4215] |
| chipseq-control | w1_log1p_cpm_25bp | thinned | 13 | 10 | 9 | pass | 0.1026 | [n/a, 0.1465] |
| chipseq-control | w1_log1p_cpm_1kb | thinned | 13 | 10 | 9 | pass | 0.1100 | [n/a, 0.3208] |
| chipseq-control | pearson_log1p_cpm_1kb | depth_view | 15 | 15 | 10 | pass | 0.6478 | [0.3141, 0.8310] |
| chipseq-control | ks_cpm_25bp | thinned | 13 | 10 | 9 | report | 0.2184 | [n/a, 0.2795] |
| chipseq-control | ks_cpm_1kb | thinned | 13 | 9 | 9 | report | 0.0916 | [n/a, 0.1973] |
| chipseq-control | zero_frac | thinned | 13 | 12 | 9 | report | 0.3041 | [0.0319, 0.4338] |
| chipseq-control | q50_cpm | thinned | 13 | 12 | 9 | report | 0.6246 | [0.3354, 0.8207] |
| chipseq-control | q90_cpm | thinned | 13 | 13 | 9 | report | 1.6567 | [0.9853, 2.6687] |
| chipseq-control | q99_cpm | thinned | 13 | 13 | 9 | report | 2.7612 | [1.7185, 4.3105] |
| chipseq-control | q999_cpm | thinned | 13 | 12 | 9 | report | 3.8656 | [2.2940, 5.4628] |

| assay | syn peak log SD | real peak log SD | syn background log SD | real background log SD |
|---|---|---|---|---|
| ATAC-seq | 0.701 | 0.429 | 0.660 | 0.142 |
| DNase-seq | 0.154 | 0.324 | 0.491 | 0.208 |
| H2AFZ | n/a | 0.341 | n/a | 0.200 |
| H2AK5ac | n/a | 0.381 | n/a | 0.439 |
| H2AK9ac | n/a | n/a | n/a | n/a |
| H2BK12ac | 0.592 | 0.358 | 1.412 | 0.407 |
| H2BK15ac | n/a | n/a | n/a | n/a |
| H2BK5ac | 0.923 | 0.505 | 1.123 | 0.331 |
| H3K14ac | n/a | n/a | n/a | n/a |
| H3K23ac | n/a | 0.244 | n/a | 0.141 |
| H3K27ac | 0.598 | 0.555 | 0.561 | 0.557 |
| H3K27me3 | 0.479 | 0.450 | 0.763 | 0.431 |
| H3K36me3 | 0.749 | 0.458 | 0.974 | 0.489 |
| H3K4ac | n/a | 0.522 | n/a | 0.399 |
| H3K4me1 | 0.567 | 0.545 | 1.043 | 0.522 |
| H3K4me2 | 0.734 | 0.542 | 2.250 | 0.626 |
| H3K4me3 | 0.840 | 0.702 | 1.360 | 0.609 |
| H3K79me1 | n/a | 0.281 | n/a | 0.403 |
| H3K79me2 | n/a | 0.615 | n/a | 0.613 |
| H3K9me1 | n/a | n/a | n/a | n/a |
| H3K9me2 | n/a | n/a | n/a | n/a |
| H3K9me3 | 0.381 | 0.377 | 0.349 | 0.187 |
| H4K20me1 | n/a | n/a | n/a | n/a |
| H4K5ac | 0.668 | 0.734 | 0.584 | 0.643 |
| H4K8ac | n/a | n/a | n/a | n/a |
| H4K91ac | n/a | 0.548 | n/a | 0.404 |
| chipseq-control | 0.120 | 0.140 | 0.072 | 0.098 |

| cell (assay, run type, read length, lab, platform) | support | syn | gated share |
|---|---|---|---|
| ATAC-seq, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | in | 1 | 1.000 |
| DNase-seq, paired-ended, 76, John Stamatoyannopoulos, UW, OBI:0002049 | extrapolation | 1 | 0.000 |
| H3K27ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 0.000 |
| H3K27me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a |
| H3K36me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a |
| H3K4me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 0.000 |
| H3K4me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 0.000 |
| H3K9me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 0.000 |
| H2AFZ, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a |
| H2AK5ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a |
| H2AK9ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a |
| H2BK120ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a |
| H2BK12ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a |
| H2BK15ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a |
| H2BK20ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a |
| H2BK5ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 0.000 |
| H3K14ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a |
| H3K18ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a |
| H3K23ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a |
| H3K23me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a |
| H3K4ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 0.000 |
| H3K4me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 0.000 |
| H3K56ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a |
| H3K79me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a |
| H3K79me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a |
| H3K9ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a |
| H3K9me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 0.000 |
| H3K9me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a |
| H3T11ph, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a |
| H4K12ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a |
| H4K20me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a |
| H4K5ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a |
| H4K8ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a |
| H4K91ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a |
| chipseq-control, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | in | 3 | 1.000 |
| ATAC-seq, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | in | 2 | 1.000 |
| ATAC-seq, single-ended, 75.0, Joseph Costello, UCSF, NTR:0004974 | in | 1 | 1.000 |
| ATAC-seq, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002001 | in | 1 | 1.000 |
| ATAC-seq, single-ended, 100.0, Peggy Farnham, USC, OBI:0002000 | extrapolation | 1 | 0.000 |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0002001 | in | 1 | 1.000 |
| DNase-seq, paired-ended, 76.0, John Stamatoyannopoulos, UW, OBI:0002049 | extrapolation | 2 | 0.000 |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0000703,OBI:0002128 | in | 2 | 1.000 |
| DNase-seq, single-ended, 76.0, John Stamatoyannopoulos, UW, OBI:0002000 | extrapolation | 1 | 0.000 |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0002000 | in | 2 | 1.000 |
| DNase-seq, paired-ended, 75.0, John Stamatoyannopoulos, UW, OBI:0000703 | extrapolation | 1 | 0.000 |
| H2AFZ, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 |
| H2AFZ, paired-ended, 101.0, Bradley Bernstein, Broad, OBI:0002000 | extrapolation | 1 | 0.000 |
| H2AK5ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 |
| H2AK5ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 0.000 |
| H2AK9ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 0.000 |
| H2AK9ac, paired-ended, 101.0, Joseph Costello, UCSF, NTR:0004974 | extrapolation | 1 | 0.000 |
| H2BK12ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 |
| H2BK12ac, paired-ended, 36.0, Bing Ren, UCSD, OBI:0002002 | extrapolation | 1 | 0.000 |
| H2BK12ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 |
| H2BK12ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 0.000 |
| H2BK15ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 0.000 |
| H2BK15ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 0.000 |
| H2BK5ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 0.000 |
| H2BK5ac, single-ended, 36.0, Michael Snyder, Stanford, OBI:0002001 | in | 1 | 1.000 |
| H2BK5ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 |
| H2BK5ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 0.000 |
| H2BK5ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 |
| H3K14ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 0.000 |
| H3K14ac, single-ended, 101.0, Peggy Farnham, USC, OBI:0002001 | extrapolation | 1 | 0.000 |
| H3K23ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 |
| H3K23ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 0.000 |
| H3K27ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 3 | 1.000 |
| H3K27ac, paired-ended, 101.0, John Stamatoyannopoulos, UW, OBI:0002000 | extrapolation | 1 | 0.000 |
| H3K27ac, single-ended, 101.0, Michael Snyder, Stanford, OBI:0002000 | extrapolation | 1 | 0.000 |
| H3K27ac, single-ended, 30.0, Bing Ren, UCSD, OBI:0002001 | in | 2 | 1.000 |
| H3K27ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 0.000 |
| H3K27ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 |
| H3K27ac, single-ended, 101.0, Bing Ren, UCSD, NTR:0004974 | extrapolation | 1 | 0.000 |
| H3K27ac, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 |
| H3K27ac, single-ended, 50.0, Joseph Costello, UCSF, OBI:0002000 | in | 1 | 1.000 |
| H3K27ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 |
| H3K27ac, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002000 | extrapolation | 1 | 0.000 |
| H3K27ac, paired-ended, 150.0, Bing Ren, UCSD, OBI:0002049 | extrapolation | 1 | 0.000 |
| H3K27me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 |
| H3K27me3, paired-ended, 75.0, Michael Snyder, Stanford, OBI:0002001 | extrapolation | 1 | 0.000 |
| H3K27me3, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 |
| H3K27me3, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 4 | 0.000 |
| H3K27me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 2 | 1.000 |
| H3K27me3, single-ended, 76.0, Peggy Farnham, USC, OBI:0002001 | in | 1 | 1.000 |
| H3K27me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 3 | 0.667 |
| H3K27me3, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 0.000 |
| H3K27me3, paired-ended, 75.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 0.000 |
| H3K27me3, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 |
| H3K36me3, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 |
| H3K36me3, single-ended, 76.0, Joseph Costello, UCSF, OBI:0002049 | in | 1 | 1.000 |
| H3K36me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 |
| H3K36me3, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 0.000 |
| H3K36me3, single-ended, 36.0, Bradley Bernstein, Broad, OBI:0000703 | in | 1 | 1.000 |
| H3K36me3, single-ended, 100.0, John Stamatoyannopoulos, UW, NTR:0004974 | extrapolation | 1 | 0.000 |
| H3K36me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 2 | 1.000 |
| H3K36me3, paired-ended, 50.0, Bing Ren, UCSD, OBI:0002001 | extrapolation | 1 | 0.000 |
| H3K36me3, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 0.000 |
| H3K36me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 |
| H3K36me3, paired-ended, 50.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 0.000 |
| H3K36me3, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 |
| H3K36me3, paired-ended, 50.0, John Stamatoyannopoulos, UW, OBI:0002000 | extrapolation | 1 | 0.000 |
| H3K4ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 |
| H3K4ac, paired-ended, 76.0, Joseph Costello, UCSF, OBI:0002001 | extrapolation | 1 | 0.000 |
| H3K4ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 0.000 |
| H3K4me1, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 |
| H3K4me1, single-ended, 101.0, Peggy Farnham, USC, OBI:0002000 | extrapolation | 1 | 0.000 |
| H3K4me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 |
| H3K4me1, paired-ended, 76.0, Joseph Costello, UCSF, OBI:0002049 | extrapolation | 1 | 0.000 |
| H3K4me1, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 3 | 0.000 |
| H3K4me1, single-ended, 75.0, Bing Ren, UCSD, OBI:0002002 | in | 1 | 1.000 |
| H3K4me1, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 |
| H3K4me1, paired-ended, 36.0, Bradley Bernstein, Broad, OBI:0002049 | extrapolation | 1 | 0.000 |
| H3K4me1, paired-ended, 150.0, Joseph Costello, UCSF, OBI:0002002 | extrapolation | 1 | 0.000 |
| H3K4me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 1 | 1.000 |
| H3K4me1, single-ended, 150.0, Michael Snyder, Stanford, OBI:0000703 | extrapolation | 1 | 0.000 |
| H3K4me1, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 |
| H3K4me2, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 3 | 1.000 |
| H3K4me2, paired-ended, 75.0, John Stamatoyannopoulos, UW, OBI:0002002 | extrapolation | 1 | 0.000 |
| H3K4me2, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 0.000 |
| H3K4me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 |
| H3K4me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 4 | 1.000 |
| H3K4me3, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 0.000 |
| H3K4me3, single-ended, 50.0, Bing Ren, UCSD, OBI:0002049 | in | 1 | 1.000 |
| H3K4me3, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 |
| H3K4me3, paired-ended, 50.0, Peggy Farnham, USC, OBI:0002049 | extrapolation | 1 | 0.000 |
| H3K4me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 2 | 1.000 |
| H3K4me3, single-ended, 36.0, Peggy Farnham, USC, OBI:0002001 | in | 1 | 1.000 |
| H3K4me3, paired-ended, 100.0, Bing Ren, UCSD, OBI:0002000 | extrapolation | 1 | 0.000 |
| H3K79me1, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 0.000 |
| H3K79me1, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002049 | in | 1 | 1.000 |
| H3K79me2, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 |
| H3K79me2, paired-ended, 76.0, Bing Ren, UCSD, OBI:0000703 | extrapolation | 1 | 0.000 |
| H3K9me1, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 0.000 |
| H3K9me2, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 0.000 |
| H3K9me2, single-ended, 150.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 0.000 |
| H3K9me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 2 | 1.000 |
| H3K9me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 |
| H3K9me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 |
| H3K9me3, paired-ended, 50.0, Joseph Costello, UCSF, OBI:0002001 | extrapolation | 1 | 0.000 |
| H3K9me3, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 0.000 |
| H3K9me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 2 | 1.000 |
| H3K9me3, paired-ended, 101.0, Bradley Bernstein, Broad, OBI:0002000 | extrapolation | 1 | 0.000 |
| H3K9me3, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 0.000 |
| H3K9me3, paired-ended, 76.0, Michael Snyder, Stanford, NTR:0004974 | extrapolation | 1 | 0.000 |
| H3K9me3, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 |
| H4K20me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 1 | 0.000 |
| H4K20me1, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 0.000 |
| H4K5ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 |
| H4K5ac, single-ended, 76.0, Bing Ren, UCSD, OBI:0002002 | in | 1 | 1.000 |
| H4K8ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 0.000 |
| H4K8ac, single-ended, 150.0, John Stamatoyannopoulos, UW, OBI:0002002 | extrapolation | 1 | 0.000 |
| H4K91ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 |
| H4K91ac, single-ended, 150.0, Joseph Costello, UCSF, OBI:0002001 | extrapolation | 1 | 0.000 |
| chipseq-control, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 2 | 1.000 |
| chipseq-control, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 2 | 1.000 |
| chipseq-control, single-ended, 76.0, Joseph Costello, UCSF, OBI:0002049 | in | 1 | 1.000 |
| chipseq-control, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 3 | 1.000 |
| chipseq-control, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | in | 2 | 1.000 |
| chipseq-control, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 |
| chipseq-control, single-ended, 100.0, Bradley Bernstein, Broad, OBI:0002049 | in | 1 | 1.000 |
| chipseq-control, paired-ended, 101.0, Bradley Bernstein, Broad, OBI:0000703 | extrapolation | 1 | 0.000 |

Effects: depth0.50 not testable, depth0.25 not testable, depth0.125 not testable, nodedup not testable, mapq0 not testable, readlen fail, runtype not testable.
Gate detail: failing assays ['DNase-seq', 'H3K27ac', 'H3K27me3', 'H3K36me3', 'H3K4me3', 'H3K9me3', 'chipseq-control']; missing high-weight ['DNase-seq', 'H3K27ac', 'H3K27me3', 'H3K36me3', 'H3K4me1', 'H3K4me3', 'H3K9me3', 'chipseq-control']; short cells 9; failed components ['readlen']; untested components ['depth', 'dedup', 'mapq']; unwired none.

Ungated share: 0.489 (87 extrapolation cells)
Calibration: too strict (qc2 too strict, count model calibrated, effects calibrated)
Assays passing: 1 of 8 high-weight; 5 of 27 all
Gate: uncalibrated
