# QC v2

Synthetic `/project/compbio-lab/mfa76/t412/synth/v5_small/tables/synth` against real `/project/compbio-lab/mfa76/t412/data/tables/eic_v1_3_2_c3` (uniform layer, fold of 15 experiments excluded), chromosomes chr21, seed 0, calibration `/project/compbio-lab/mfa76/t412/v6_work/C13b/calibration/qc2_calibration.json` (per-track coverage 0.9).

| assay | high-weight | syn | gated | validity | marginals | correlation | count model | pass |
|---|---|---|---|---|---|---|---|---|
| ATAC-seq | no | 6 | 5 | pass | fail | fail | fail | fail |
| DNase-seq | yes | 10 | 5 | pass | fail | pass | pass | fail |
| H2AFZ | no | 2 | 1 | pass | pass | pass | fail | fail |
| H2AK5ac | no | 2 | 1 | pass | pass | pass | fail | fail |
| H2AK9ac | no | 2 | 0 | pass | not run | not run | fail | fail |
| H2BK12ac | no | 4 | 1 | pass | pass | pass | fail | fail |
| H2BK15ac | no | 2 | 0 | pass | not run | not run | pass | fail |
| H2BK5ac | no | 6 | 4 | pass | pass | pass | fail | fail |
| H3K14ac | no | 2 | 1 | pass | not run | pass | fail | fail |
| H3K23ac | no | 2 | 1 | pass | pass | pass | fail | fail |
| H3K27ac | yes | 16 | 9 | pass | fail | pass | fail | fail |
| H3K27me3 | yes | 16 | 9 | pass | pass | pass | fail | fail |
| H3K36me3 | yes | 16 | 7 | pass | pass | pass | fail | fail |
| H3K4ac | no | 4 | 2 | pass | pass | pass | fail | fail |
| H3K4me1 | yes | 16 | 6 | pass | pass | pass | fail | fail |
| H3K4me2 | no | 6 | 3 | pass | pass | pass | fail | fail |
| H3K4me3 | yes | 16 | 10 | pass | pass | pass | pass | pass |
| H3K79me1 | no | 2 | 0 | pass | not run | not run | fail | fail |
| H3K79me2 | no | 2 | 1 | pass | not run | pass | fail | fail |
| H3K9me1 | no | 2 | 0 | pass | not run | not run | fail | fail |
| H3K9me2 | no | 2 | 0 | pass | not run | not run | fail | fail |
| H3K9me3 | yes | 16 | 6 | pass | fail | pass | fail | fail |
| H4K20me1 | no | 2 | 0 | pass | not run | not run | fail | fail |
| H4K5ac | no | 2 | 1 | pass | pass | pass | pass | pass |
| H4K8ac | no | 2 | 1 | pass | not run | pass | pass | fail |
| H4K91ac | no | 2 | 1 | pass | pass | pass | pass | pass |
| chipseq-control | yes | 16 | 15 | pass | fail | pass | fail | fail |

| assay | statistic | ref | n | k_in | need | status | median | interval |
|---|---|---|---|---|---|---|---|---|
| ATAC-seq | acf_25bp | adjusted | 5 | 0 | 3 | fail | 0.8636 | [0.8996, 0.9442] |
| ATAC-seq | acf_100bp | adjusted | 5 | 0 | 3 | fail | 0.4525 | [0.5771, 0.7460] |
| ATAC-seq | acf_1kb | adjusted | 5 | 1 | 3 | fail | 0.1102 | [0.1568, 0.2954] |
| ATAC-seq | acf_10kb | adjusted | 5 | 1 | 3 | fail | 0.0761 | [0.0754, 0.1475] |
| ATAC-seq | acf_100kb | adjusted | 5 | 1 | 3 | fail | 0.0446 | [0.0375, 0.1106] |
| ATAC-seq | top1_share | adjusted | 5 | 3 | 3 | pass | 0.0702 | [0.0502, 0.2204] |
| ATAC-seq | gc_slope | adjusted | 5 | 2 | 3 | fail | 2.5432 | [2.5210, 5.8330] |
| ATAC-seq | map_slope | adjusted | 5 | 1 | 3 | fail | -0.4780 | [-0.0837, 0.1123] |
| ATAC-seq | w1_log1p_cpm_25bp | thinned | 5 | 1 | 3 | fail | 0.1079 | [n/a, 0.0908] |
| ATAC-seq | w1_log1p_cpm_1kb | thinned | 5 | 4 | 3 | pass | 0.1756 | [n/a, 0.2307] |
| ATAC-seq | pearson_log1p_cpm_1kb | depth_view | 5 | 1 | 3 | fail | 0.4509 | [0.5538, 0.6461] |
| ATAC-seq | ks_cpm_25bp | thinned | 5 | 4 | 3 | report | 0.1916 | [n/a, 0.3145] |
| ATAC-seq | ks_cpm_1kb | thinned | 5 | 4 | 3 | report | 0.1369 | [n/a, 0.1468] |
| ATAC-seq | zero_frac | thinned | 5 | 0 | 3 | report | 0.4041 | [0.2565, 0.4022] |
| ATAC-seq | q50_cpm | thinned | 5 | 2 | 3 | report | 0.4879 | [0.4564, 0.7333] |
| ATAC-seq | q90_cpm | thinned | 5 | 2 | 3 | report | 1.9515 | [0.6617, 2.1343] |
| ATAC-seq | q99_cpm | thinned | 5 | 4 | 3 | report | 3.8210 | [2.2902, 7.0011] |
| ATAC-seq | q999_cpm | thinned | 5 | 5 | 3 | report | 6.5503 | [2.3353, 36.4765] |
| DNase-seq | acf_25bp | adjusted | 5 | 3 | 3 | pass | 0.9079 | [0.8985, 0.9425] |
| DNase-seq | acf_100bp | adjusted | 5 | 3 | 3 | pass | 0.6207 | [0.5615, 0.7439] |
| DNase-seq | acf_1kb | adjusted | 5 | 3 | 3 | pass | 0.2484 | [0.1360, 0.3544] |
| DNase-seq | acf_10kb | adjusted | 5 | 5 | 3 | pass | 0.1408 | [0.0631, 0.2232] |
| DNase-seq | acf_100kb | adjusted | 5 | 4 | 3 | pass | 0.1074 | [0.0332, 0.1417] |
| DNase-seq | top1_share | adjusted | 5 | 4 | 3 | pass | 0.1959 | [0.0851, 0.3211] |
| DNase-seq | gc_slope | adjusted | 5 | 1 | 3 | fail | 9.2285 | [0.0478, 6.9700] |
| DNase-seq | map_slope | adjusted | 5 | 5 | 3 | pass | -0.8087 | [-0.9309, -0.5714] |
| DNase-seq | w1_log1p_cpm_25bp | thinned | 4 | 2 | 2 | pass | 0.1122 | [n/a, 0.1096] |
| DNase-seq | w1_log1p_cpm_1kb | thinned | 4 | 1 | 2 | fail | 0.7699 | [n/a, 0.4648] |
| DNase-seq | pearson_log1p_cpm_1kb | depth_view | 5 | 5 | 3 | pass | 0.5458 | [0.3617, 0.8325] |
| DNase-seq | ks_cpm_25bp | thinned | 4 | 3 | 2 | report | 0.2256 | [n/a, 0.3351] |
| DNase-seq | ks_cpm_1kb | thinned | 4 | 2 | 2 | report | 0.3048 | [n/a, 0.2891] |
| DNase-seq | zero_frac | thinned | 4 | 3 | 2 | report | 0.6570 | [0.3169, 0.6037] |
| DNase-seq | q50_cpm | thinned | 4 | 3 | 2 | report | 0.0000 | [0.1413, 0.5959] |
| DNase-seq | q90_cpm | thinned | 4 | 3 | 2 | report | 1.9925 | [1.0058, 2.3286] |
| DNase-seq | q99_cpm | thinned | 4 | 3 | 2 | report | 9.0473 | [2.3067, 11.6954] |
| DNase-seq | q999_cpm | thinned | 4 | 4 | 2 | report | 30.0330 | [-0.1550, 68.5609] |
| H2AFZ | acf_25bp | adjusted | 1 | 1 | 0 | pass | 0.9597 | [0.8629, 0.9835] |
| H2AFZ | acf_100bp | adjusted | 1 | 1 | 0 | pass | 0.7672 | [0.3470, 0.8786] |
| H2AFZ | acf_1kb | adjusted | 1 | 1 | 0 | pass | 0.3394 | [0.0509, 0.5225] |
| H2AFZ | acf_10kb | adjusted | 1 | 1 | 0 | pass | 0.1459 | [0.0533, 0.3162] |
| H2AFZ | acf_100kb | adjusted | 1 | 1 | 0 | pass | 0.0991 | [0.0241, 0.2058] |
| H2AFZ | top1_share | adjusted | 1 | 1 | 0 | pass | 0.2395 | [-0.1058, 0.3657] |
| H2AFZ | gc_slope | adjusted | 1 | 1 | 0 | pass | 12.7813 | [-3.0122, 17.0599] |
| H2AFZ | map_slope | adjusted | 1 | 1 | 0 | pass | -0.6899 | [-1.1818, -0.5142] |
| H2AFZ | w1_log1p_cpm_25bp | thinned | 1 | 0 | 0 | pass | 0.1754 | [n/a, 0.0889] |
| H2AFZ | w1_log1p_cpm_1kb | thinned | 1 | 0 | 0 | pass | 0.7971 | [n/a, 0.1377] |
| H2AFZ | pearson_log1p_cpm_1kb | depth_view | 1 | 1 | 0 | pass | 0.5244 | [0.3184, 0.7238] |
| H2AFZ | ks_cpm_25bp | thinned | 1 | 0 | 0 | report | 0.3928 | [n/a, 0.2323] |
| H2AFZ | ks_cpm_1kb | thinned | 1 | 0 | 0 | report | 0.3474 | [n/a, 0.0908] |
| H2AFZ | zero_frac | thinned | 1 | 0 | 0 | report | 0.5709 | [0.0783, 0.3545] |
| H2AFZ | q50_cpm | thinned | 1 | 0 | 0 | report | 0.0000 | [0.3152, 0.4772] |
| H2AFZ | q90_cpm | thinned | 1 | 0 | 0 | report | 1.8391 | [0.8549, 1.7964] |
| H2AFZ | q99_cpm | thinned | 1 | 0 | 0 | report | 8.2758 | [3.2919, 4.7019] |
| H2AFZ | q999_cpm | thinned | 1 | 0 | 0 | report | 32.7968 | [4.0262, 21.9998] |
| H2AK5ac | acf_25bp | adjusted | 1 | 1 | 0 | pass | 0.9682 | [0.8846, 1.0032] |
| H2AK5ac | acf_100bp | adjusted | 1 | 1 | 0 | pass | 0.8247 | [0.4330, 0.9581] |
| H2AK5ac | acf_1kb | adjusted | 1 | 1 | 0 | pass | 0.4674 | [0.1806, 0.6606] |
| H2AK5ac | acf_10kb | adjusted | 1 | 1 | 0 | pass | 0.3394 | [0.2022, 0.4684] |
| H2AK5ac | acf_100kb | adjusted | 1 | 1 | 0 | pass | 0.2607 | [0.1235, 0.3089] |
| H2AK5ac | top1_share | adjusted | 1 | 1 | 0 | pass | 0.1160 | [-0.2387, 0.2304] |
| H2AK5ac | gc_slope | adjusted | 1 | 1 | 0 | pass | 14.9867 | [0.0267, 20.0398] |
| H2AK5ac | map_slope | adjusted | 1 | 1 | 0 | pass | -0.6178 | [-1.1413, -0.4880] |
| H2AK5ac | w1_log1p_cpm_25bp | thinned | 1 | 1 | 0 | pass | 0.0742 | [n/a, 0.0945] |
| H2AK5ac | w1_log1p_cpm_1kb | thinned | 1 | 1 | 0 | pass | 0.4404 | [n/a, 0.5598] |
| H2AK5ac | pearson_log1p_cpm_1kb | depth_view | 1 | 1 | 0 | pass | 0.8396 | [0.7485, 0.8671] |
| H2AK5ac | ks_cpm_25bp | thinned | 1 | 1 | 0 | report | 0.1766 | [n/a, 0.2650] |
| H2AK5ac | ks_cpm_1kb | thinned | 1 | 1 | 0 | report | 0.1614 | [n/a, 0.1664] |
| H2AK5ac | zero_frac | thinned | 1 | 1 | 0 | report | 0.4628 | [0.1850, 0.5540] |
| H2AK5ac | q50_cpm | thinned | 1 | 0 | 0 | report | 0.2263 | [0.3459, 0.4292] |
| H2AK5ac | q90_cpm | thinned | 1 | 1 | 0 | report | 2.0371 | [1.7903, 2.5135] |
| H2AK5ac | q99_cpm | thinned | 1 | 1 | 0 | report | 6.1113 | [2.6744, 6.6014] |
| H2AK5ac | q999_cpm | thinned | 1 | 1 | 0 | report | 11.5436 | [2.7192, 14.0980] |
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
| H2BK12ac | acf_25bp | adjusted | 1 | 1 | 0 | pass | 0.9417 | [0.8428, 0.9718] |
| H2BK12ac | acf_100bp | adjusted | 1 | 1 | 0 | pass | 0.7055 | [0.2626, 0.8219] |
| H2BK12ac | acf_1kb | adjusted | 1 | 1 | 0 | pass | 0.3336 | [0.0610, 0.4995] |
| H2BK12ac | acf_10kb | adjusted | 1 | 1 | 0 | pass | 0.2268 | [0.0839, 0.3336] |
| H2BK12ac | acf_100kb | adjusted | 1 | 1 | 0 | pass | 0.1812 | [0.0540, 0.2215] |
| H2BK12ac | top1_share | adjusted | 1 | 1 | 0 | pass | 0.2080 | [-0.1001, 0.3818] |
| H2BK12ac | gc_slope | adjusted | 1 | 1 | 0 | pass | 14.8395 | [6.5690, 26.8864] |
| H2BK12ac | map_slope | adjusted | 1 | 1 | 0 | pass | -0.5792 | [-1.2423, -0.5118] |
| H2BK12ac | w1_log1p_cpm_25bp | thinned | 1 | 1 | 0 | pass | 0.0993 | [n/a, 0.1538] |
| H2BK12ac | w1_log1p_cpm_1kb | thinned | 1 | 1 | 0 | pass | 0.4533 | [n/a, 0.6136] |
| H2BK12ac | pearson_log1p_cpm_1kb | depth_view | 1 | 1 | 0 | pass | 0.6646 | [0.6615, 0.7243] |
| H2BK12ac | ks_cpm_25bp | thinned | 1 | 1 | 0 | report | 0.1769 | [n/a, 0.1942] |
| H2BK12ac | ks_cpm_1kb | thinned | 1 | 1 | 0 | report | 0.1680 | [n/a, 0.2122] |
| H2BK12ac | zero_frac | thinned | 1 | 1 | 0 | report | 0.6720 | [0.3927, 0.7195] |
| H2BK12ac | q50_cpm | thinned | 1 | 1 | 0 | report | 0.0000 | [0.0000, 0.7988] |
| H2BK12ac | q90_cpm | thinned | 1 | 1 | 0 | report | 1.8048 | [1.6271, 3.4748] |
| H2BK12ac | q99_cpm | thinned | 1 | 1 | 0 | report | 9.0242 | [3.1062, 10.0582] |
| H2BK12ac | q999_cpm | thinned | 1 | 0 | 0 | report | 24.0645 | [3.2298, 21.6674] |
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
| H2BK5ac | acf_25bp | adjusted | 4 | 3 | 2 | pass | 0.9198 | [0.8677, 0.9923] |
| H2BK5ac | acf_100bp | adjusted | 4 | 3 | 2 | pass | 0.6052 | [0.3762, 0.9212] |
| H2BK5ac | acf_1kb | adjusted | 4 | 3 | 2 | pass | 0.2568 | [0.0874, 0.5427] |
| H2BK5ac | acf_10kb | adjusted | 4 | 3 | 2 | pass | 0.1797 | [0.0874, 0.3438] |
| H2BK5ac | acf_100kb | adjusted | 4 | 3 | 2 | pass | 0.1372 | [0.0454, 0.2201] |
| H2BK5ac | top1_share | adjusted | 4 | 4 | 2 | pass | 0.1020 | [-0.1133, 0.3607] |
| H2BK5ac | gc_slope | adjusted | 4 | 3 | 2 | pass | 8.7310 | [-2.4378, 17.6937] |
| H2BK5ac | map_slope | adjusted | 4 | 4 | 2 | pass | -0.6565 | [-1.1302, -0.4346] |
| H2BK5ac | w1_log1p_cpm_25bp | thinned | 2 | 1 | 0 | pass | 0.1457 | [n/a, 0.1776] |
| H2BK5ac | w1_log1p_cpm_1kb | thinned | 2 | 1 | 0 | pass | 0.7254 | [n/a, 0.6793] |
| H2BK5ac | pearson_log1p_cpm_1kb | depth_view | 4 | 2 | 2 | pass | 0.6282 | [0.3636, 0.6189] |
| H2BK5ac | ks_cpm_25bp | thinned | 2 | 1 | 0 | report | 0.2373 | [n/a, 0.2922] |
| H2BK5ac | ks_cpm_1kb | thinned | 2 | 1 | 0 | report | 0.2571 | [n/a, 0.3122] |
| H2BK5ac | zero_frac | thinned | 2 | 2 | 0 | report | 0.5746 | [0.3484, 0.7395] |
| H2BK5ac | q50_cpm | thinned | 2 | 2 | 0 | report | 0.0000 | [-0.1094, 0.7057] |
| H2BK5ac | q90_cpm | thinned | 2 | 2 | 0 | report | 1.8414 | [1.0439, 2.7429] |
| H2BK5ac | q99_cpm | thinned | 2 | 2 | 0 | report | 8.0867 | [3.4299, 13.8002] |
| H2BK5ac | q999_cpm | thinned | 2 | 2 | 0 | report | 22.5529 | [4.0202, 41.8032] |
| H3K14ac | acf_25bp | adjusted | 1 | 1 | 0 | pass | 0.9323 | [0.8168, 0.9597] |
| H3K14ac | acf_100bp | adjusted | 1 | 1 | 0 | pass | 0.6634 | [0.1790, 0.7834] |
| H3K14ac | acf_1kb | adjusted | 1 | 1 | 0 | pass | 0.3151 | [0.0571, 0.4495] |
| H3K14ac | acf_10kb | adjusted | 1 | 1 | 0 | pass | 0.2021 | [0.0729, 0.3037] |
| H3K14ac | acf_100kb | adjusted | 1 | 1 | 0 | pass | 0.1628 | [0.0644, 0.2121] |
| H3K14ac | top1_share | adjusted | 1 | 1 | 0 | pass | 0.3618 | [-0.0391, 0.4590] |
| H3K14ac | gc_slope | adjusted | 1 | 1 | 0 | pass | 21.0992 | [7.3070, 28.0054] |
| H3K14ac | map_slope | adjusted | 1 | 1 | 0 | pass | -0.6365 | [-1.3727, -0.5345] |
| H3K14ac | w1_log1p_cpm_25bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K14ac | w1_log1p_cpm_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K14ac | pearson_log1p_cpm_1kb | depth_view | 1 | 1 | 0 | pass | 0.5666 | [0.2552, 0.7744] |
| H3K14ac | ks_cpm_25bp | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K14ac | ks_cpm_1kb | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K14ac | zero_frac | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K14ac | q50_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K14ac | q90_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K14ac | q99_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K14ac | q999_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K23ac | acf_25bp | adjusted | 1 | 1 | 0 | pass | 0.9218 | [0.8200, 0.9576] |
| H3K23ac | acf_100bp | adjusted | 1 | 1 | 0 | pass | 0.6309 | [0.1888, 0.7765] |
| H3K23ac | acf_1kb | adjusted | 1 | 1 | 0 | pass | 0.3425 | [0.0534, 0.4619] |
| H3K23ac | acf_10kb | adjusted | 1 | 1 | 0 | pass | 0.2297 | [0.0854, 0.3228] |
| H3K23ac | acf_100kb | adjusted | 1 | 1 | 0 | pass | 0.1864 | [0.0761, 0.2306] |
| H3K23ac | top1_share | adjusted | 1 | 1 | 0 | pass | 0.2552 | [-0.0621, 0.4301] |
| H3K23ac | gc_slope | adjusted | 1 | 1 | 0 | pass | 21.0620 | [5.6887, 26.2487] |
| H3K23ac | map_slope | adjusted | 1 | 1 | 0 | pass | -0.7217 | [-1.2933, -0.4957] |
| H3K23ac | w1_log1p_cpm_25bp | thinned | 1 | 1 | 0 | pass | 0.0995 | [n/a, 0.1594] |
| H3K23ac | w1_log1p_cpm_1kb | thinned | 1 | 0 | 0 | pass | 0.7666 | [n/a, 0.4002] |
| H3K23ac | pearson_log1p_cpm_1kb | depth_view | 1 | 0 | 0 | pass | 0.6809 | [0.1707, 0.6554] |
| H3K23ac | ks_cpm_25bp | thinned | 1 | 1 | 0 | report | 0.1349 | [n/a, 0.1440] |
| H3K23ac | ks_cpm_1kb | thinned | 1 | 0 | 0 | report | 0.2478 | [n/a, 0.1533] |
| H3K23ac | zero_frac | thinned | 1 | 0 | 0 | report | 0.7815 | [0.5557, 0.7398] |
| H3K23ac | q50_cpm | thinned | 1 | 1 | 0 | report | 0.0000 | [0.0000, 0.0000] |
| H3K23ac | q90_cpm | thinned | 1 | 1 | 0 | report | 1.9965 | [0.7024, 5.3448] |
| H3K23ac | q99_cpm | thinned | 1 | 0 | 0 | report | 10.9806 | [4.0167, 8.7084] |
| H3K23ac | q999_cpm | thinned | 1 | 0 | 0 | report | 30.9453 | [5.3334, 22.2129] |
| H3K27ac | acf_25bp | adjusted | 9 | 8 | 6 | pass | 0.9071 | [0.8931, 1.0135] |
| H3K27ac | acf_100bp | adjusted | 9 | 7 | 6 | pass | 0.5614 | [0.4765, 1.0075] |
| H3K27ac | acf_1kb | adjusted | 9 | 4 | 6 | fail | 0.1733 | [0.1783, 0.6506] |
| H3K27ac | acf_10kb | adjusted | 9 | 8 | 6 | pass | 0.1137 | [0.0802, 0.3434] |
| H3K27ac | acf_100kb | adjusted | 9 | 9 | 6 | pass | 0.0828 | [0.0325, 0.2146] |
| H3K27ac | top1_share | adjusted | 9 | 9 | 6 | pass | 0.0920 | [0.0131, 0.4845] |
| H3K27ac | gc_slope | adjusted | 9 | 9 | 6 | pass | 6.0703 | [-3.5781, 16.5965] |
| H3K27ac | map_slope | adjusted | 9 | 9 | 6 | pass | -0.6674 | [-1.1338, -0.4621] |
| H3K27ac | w1_log1p_cpm_25bp | thinned | 8 | 6 | 5 | pass | 0.1347 | [n/a, 0.2066] |
| H3K27ac | w1_log1p_cpm_1kb | thinned | 8 | 7 | 5 | pass | 0.3821 | [n/a, 1.1712] |
| H3K27ac | pearson_log1p_cpm_1kb | depth_view | 9 | 9 | 6 | pass | 0.3981 | [0.0670, 0.7047] |
| H3K27ac | ks_cpm_25bp | thinned | 8 | 6 | 5 | report | 0.2328 | [n/a, 0.3535] |
| H3K27ac | ks_cpm_1kb | thinned | 8 | 7 | 5 | report | 0.2018 | [n/a, 0.4915] |
| H3K27ac | zero_frac | thinned | 8 | 8 | 5 | report | 0.5714 | [0.0400, 0.8453] |
| H3K27ac | q50_cpm | thinned | 8 | 8 | 5 | report | 0.0000 | [0.0000, 0.8206] |
| H3K27ac | q90_cpm | thinned | 8 | 8 | 5 | report | 1.9374 | [0.8466, 2.4108] |
| H3K27ac | q99_cpm | thinned | 8 | 8 | 5 | report | 4.9612 | [1.2791, 15.9033] |
| H3K27ac | q999_cpm | thinned | 8 | 8 | 5 | report | 10.0806 | [-0.7912, 76.5236] |
| H3K27me3 | acf_25bp | adjusted | 9 | 7 | 6 | pass | 0.9417 | [0.8458, 0.9518] |
| H3K27me3 | acf_100bp | adjusted | 9 | 7 | 6 | pass | 0.7101 | [0.3633, 0.7916] |
| H3K27me3 | acf_1kb | adjusted | 9 | 8 | 6 | pass | 0.3071 | [0.0493, 0.4905] |
| H3K27me3 | acf_10kb | adjusted | 9 | 8 | 6 | pass | 0.2233 | [0.0555, 0.3739] |
| H3K27me3 | acf_100kb | adjusted | 9 | 8 | 6 | pass | 0.1547 | [0.0277, 0.2080] |
| H3K27me3 | top1_share | adjusted | 9 | 8 | 6 | pass | 0.1641 | [0.0228, 0.2051] |
| H3K27me3 | gc_slope | adjusted | 9 | 8 | 6 | pass | 9.5593 | [0.0480, 14.8941] |
| H3K27me3 | map_slope | adjusted | 9 | 9 | 6 | pass | -0.7225 | [-0.9899, -0.4975] |
| H3K27me3 | w1_log1p_cpm_25bp | thinned | 4 | 4 | 2 | pass | 0.1372 | [n/a, 0.1742] |
| H3K27me3 | w1_log1p_cpm_1kb | thinned | 4 | 4 | 2 | pass | 0.5712 | [n/a, 1.5857] |
| H3K27me3 | pearson_log1p_cpm_1kb | depth_view | 9 | 9 | 6 | pass | 0.5599 | [0.2230, 0.7157] |
| H3K27me3 | ks_cpm_25bp | thinned | 4 | 3 | 2 | report | 0.2834 | [n/a, 0.3501] |
| H3K27me3 | ks_cpm_1kb | thinned | 4 | 4 | 2 | report | 0.2399 | [n/a, 0.4750] |
| H3K27me3 | zero_frac | thinned | 4 | 3 | 2 | report | 0.5031 | [0.0427, 0.6301] |
| H3K27me3 | q50_cpm | thinned | 4 | 3 | 2 | report | 0.1713 | [-0.0502, 0.7348] |
| H3K27me3 | q90_cpm | thinned | 4 | 3 | 2 | report | 2.0682 | [1.1265, 2.9659] |
| H3K27me3 | q99_cpm | thinned | 4 | 3 | 2 | report | 6.2088 | [1.8309, 10.1646] |
| H3K27me3 | q999_cpm | thinned | 4 | 3 | 2 | report | 17.0709 | [2.3059, 24.2947] |
| H3K36me3 | acf_25bp | adjusted | 7 | 6 | 4 | pass | 0.9171 | [0.8795, 0.9797] |
| H3K36me3 | acf_100bp | adjusted | 7 | 6 | 4 | pass | 0.6030 | [0.4687, 0.8791] |
| H3K36me3 | acf_1kb | adjusted | 7 | 4 | 4 | pass | 0.3800 | [0.2269, 0.6716] |
| H3K36me3 | acf_10kb | adjusted | 7 | 4 | 4 | pass | 0.2908 | [0.1980, 0.5186] |
| H3K36me3 | acf_100kb | adjusted | 7 | 5 | 4 | pass | 0.1611 | [0.0942, 0.2762] |
| H3K36me3 | top1_share | adjusted | 7 | 7 | 4 | pass | 0.1261 | [0.0363, 0.2184] |
| H3K36me3 | gc_slope | adjusted | 7 | 7 | 4 | pass | 4.6098 | [-0.9776, 14.4544] |
| H3K36me3 | map_slope | adjusted | 7 | 7 | 4 | pass | -0.7671 | [-1.0167, -0.5672] |
| H3K36me3 | w1_log1p_cpm_25bp | thinned | 7 | 6 | 4 | pass | 0.1117 | [n/a, 0.1982] |
| H3K36me3 | w1_log1p_cpm_1kb | thinned | 7 | 5 | 4 | pass | 0.3316 | [n/a, 0.7572] |
| H3K36me3 | pearson_log1p_cpm_1kb | depth_view | 7 | 7 | 4 | pass | 0.5859 | [-0.0550, 0.7931] |
| H3K36me3 | ks_cpm_25bp | thinned | 7 | 6 | 4 | report | 0.2446 | [n/a, 0.3668] |
| H3K36me3 | ks_cpm_1kb | thinned | 7 | 6 | 4 | report | 0.1957 | [n/a, 0.4471] |
| H3K36me3 | zero_frac | thinned | 7 | 4 | 4 | report | 0.5247 | [-0.0481, 0.4533] |
| H3K36me3 | q50_cpm | thinned | 7 | 4 | 4 | report | 0.0000 | [0.1485, 0.8686] |
| H3K36me3 | q90_cpm | thinned | 7 | 7 | 4 | report | 2.0400 | [1.1642, 2.6172] |
| H3K36me3 | q99_cpm | thinned | 7 | 6 | 4 | report | 6.6302 | [0.0140, 11.2000] |
| H3K36me3 | q999_cpm | thinned | 7 | 6 | 4 | report | 12.7503 | [-1.1150, 20.5206] |
| H3K4ac | acf_25bp | adjusted | 2 | 2 | 0 | pass | 0.9483 | [0.8408, 0.9764] |
| H3K4ac | acf_100bp | adjusted | 2 | 2 | 0 | pass | 0.7361 | [0.2842, 0.8652] |
| H3K4ac | acf_1kb | adjusted | 2 | 2 | 0 | pass | 0.3287 | [0.0768, 0.4932] |
| H3K4ac | acf_10kb | adjusted | 2 | 2 | 0 | pass | 0.2127 | [0.0925, 0.3331] |
| H3K4ac | acf_100kb | adjusted | 2 | 2 | 0 | pass | 0.1649 | [0.0538, 0.2118] |
| H3K4ac | top1_share | adjusted | 2 | 2 | 0 | pass | 0.1785 | [-0.1273, 0.3624] |
| H3K4ac | gc_slope | adjusted | 2 | 1 | 0 | pass | 18.1154 | [1.8306, 22.3309] |
| H3K4ac | map_slope | adjusted | 2 | 2 | 0 | pass | -0.6956 | [-1.2277, -0.4454] |
| H3K4ac | w1_log1p_cpm_25bp | thinned | 1 | 1 | 0 | pass | 0.1583 | [n/a, 0.2238] |
| H3K4ac | w1_log1p_cpm_1kb | thinned | 1 | 1 | 0 | pass | 0.9748 | [n/a, 1.7293] |
| H3K4ac | pearson_log1p_cpm_1kb | depth_view | 2 | 2 | 0 | pass | 0.6100 | [0.1070, 0.7270] |
| H3K4ac | ks_cpm_25bp | thinned | 1 | 1 | 0 | report | 0.2455 | [n/a, 0.3824] |
| H3K4ac | ks_cpm_1kb | thinned | 1 | 1 | 0 | report | 0.3299 | [n/a, 0.4570] |
| H3K4ac | zero_frac | thinned | 1 | 1 | 0 | report | 0.6869 | [0.1997, 0.8113] |
| H3K4ac | q50_cpm | thinned | 1 | 1 | 0 | report | 0.0000 | [-0.1139, 0.8735] |
| H3K4ac | q90_cpm | thinned | 1 | 1 | 0 | report | 2.1115 | [1.1248, 3.1892] |
| H3K4ac | q99_cpm | thinned | 1 | 1 | 0 | report | 10.2056 | [1.9595, 14.8996] |
| H3K4ac | q999_cpm | thinned | 1 | 1 | 0 | report | 26.7457 | [1.0443, 40.3418] |
| H3K4me1 | acf_25bp | adjusted | 6 | 6 | 3 | pass | 0.9129 | [0.8591, 0.9685] |
| H3K4me1 | acf_100bp | adjusted | 6 | 6 | 3 | pass | 0.5923 | [0.4206, 0.8588] |
| H3K4me1 | acf_1kb | adjusted | 6 | 5 | 3 | pass | 0.2693 | [0.1153, 0.5167] |
| H3K4me1 | acf_10kb | adjusted | 6 | 6 | 3 | pass | 0.1532 | [0.0275, 0.3188] |
| H3K4me1 | acf_100kb | adjusted | 6 | 6 | 3 | pass | 0.1118 | [0.0150, 0.1763] |
| H3K4me1 | top1_share | adjusted | 6 | 6 | 3 | pass | 0.1607 | [0.0706, 0.2603] |
| H3K4me1 | gc_slope | adjusted | 6 | 5 | 3 | pass | 8.7439 | [-3.2070, 11.2737] |
| H3K4me1 | map_slope | adjusted | 6 | 6 | 3 | pass | -0.7156 | [-1.0474, -0.5166] |
| H3K4me1 | w1_log1p_cpm_25bp | thinned | 4 | 4 | 2 | pass | 0.1030 | [n/a, 0.2968] |
| H3K4me1 | w1_log1p_cpm_1kb | thinned | 4 | 4 | 2 | pass | 0.8012 | [n/a, 1.3556] |
| H3K4me1 | pearson_log1p_cpm_1kb | depth_view | 6 | 6 | 3 | pass | 0.4385 | [0.0667, 0.6380] |
| H3K4me1 | ks_cpm_25bp | thinned | 4 | 4 | 2 | report | 0.1794 | [n/a, 0.3564] |
| H3K4me1 | ks_cpm_1kb | thinned | 4 | 4 | 2 | report | 0.3203 | [n/a, 0.4950] |
| H3K4me1 | zero_frac | thinned | 4 | 4 | 2 | report | 0.7138 | [0.1921, 0.7948] |
| H3K4me1 | q50_cpm | thinned | 4 | 4 | 2 | report | 0.0000 | [0.0000, 0.6730] |
| H3K4me1 | q90_cpm | thinned | 4 | 4 | 2 | report | 2.1843 | [-0.3262, 4.1636] |
| H3K4me1 | q99_cpm | thinned | 4 | 4 | 2 | report | 9.1979 | [-0.2437, 19.0104] |
| H3K4me1 | q999_cpm | thinned | 4 | 4 | 2 | report | 17.7922 | [-3.5388, 56.0306] |
| H3K4me2 | acf_25bp | adjusted | 3 | 3 | 1 | pass | 0.8885 | [0.8628, 0.9994] |
| H3K4me2 | acf_100bp | adjusted | 3 | 3 | 1 | pass | 0.5117 | [0.3745, 0.9587] |
| H3K4me2 | acf_1kb | adjusted | 3 | 2 | 1 | pass | 0.2442 | [0.1656, 0.5777] |
| H3K4me2 | acf_10kb | adjusted | 3 | 3 | 1 | pass | 0.0779 | [0.0069, 0.2457] |
| H3K4me2 | acf_100kb | adjusted | 3 | 3 | 1 | pass | 0.0645 | [-0.0091, 0.1470] |
| H3K4me2 | top1_share | adjusted | 3 | 2 | 1 | pass | 0.2755 | [0.1454, 0.6363] |
| H3K4me2 | gc_slope | adjusted | 3 | 3 | 1 | pass | 8.9287 | [-0.9384, 19.5921] |
| H3K4me2 | map_slope | adjusted | 3 | 3 | 1 | pass | -0.6389 | [-1.2231, -0.4339] |
| H3K4me2 | w1_log1p_cpm_25bp | thinned | 1 | 1 | 0 | pass | 0.1281 | [n/a, 0.1713] |
| H3K4me2 | w1_log1p_cpm_1kb | thinned | 1 | 1 | 0 | pass | 1.1269 | [n/a, 1.2563] |
| H3K4me2 | pearson_log1p_cpm_1kb | depth_view | 3 | 3 | 1 | pass | 0.4454 | [0.1774, 0.5207] |
| H3K4me2 | ks_cpm_25bp | thinned | 1 | 1 | 0 | report | 0.1973 | [n/a, 0.2434] |
| H3K4me2 | ks_cpm_1kb | thinned | 1 | 0 | 0 | report | 0.4507 | [n/a, 0.4395] |
| H3K4me2 | zero_frac | thinned | 1 | 1 | 0 | report | 0.8666 | [0.5342, 0.9038] |
| H3K4me2 | q50_cpm | thinned | 1 | 1 | 0 | report | 0.0000 | [0.0000, 0.0000] |
| H3K4me2 | q90_cpm | thinned | 1 | 1 | 0 | report | 0.7847 | [0.3058, 2.2869] |
| H3K4me2 | q99_cpm | thinned | 1 | 1 | 0 | report | 16.4787 | [2.8929, 19.3704] |
| H3K4me2 | q999_cpm | thinned | 1 | 1 | 0 | report | 69.8381 | [1.8305, 78.2525] |
| H3K4me3 | acf_25bp | adjusted | 10 | 10 | 6 | pass | 0.9369 | [0.8534, 0.9874] |
| H3K4me3 | acf_100bp | adjusted | 10 | 10 | 6 | pass | 0.7139 | [0.3369, 0.9127] |
| H3K4me3 | acf_1kb | adjusted | 10 | 8 | 6 | pass | 0.2589 | [0.0746, 0.4953] |
| H3K4me3 | acf_10kb | adjusted | 10 | 10 | 6 | pass | 0.0544 | [-0.0547, 0.1877] |
| H3K4me3 | acf_100kb | adjusted | 10 | 10 | 6 | pass | 0.0505 | [-0.0371, 0.1226] |
| H3K4me3 | top1_share | adjusted | 10 | 6 | 6 | pass | 0.3475 | [0.1973, 0.6834] |
| H3K4me3 | gc_slope | adjusted | 10 | 10 | 6 | pass | 7.9284 | [-1.9726, 18.4430] |
| H3K4me3 | map_slope | adjusted | 10 | 10 | 6 | pass | -0.5518 | [-1.0853, -0.3164] |
| H3K4me3 | w1_log1p_cpm_25bp | thinned | 5 | 5 | 3 | pass | 0.1345 | [n/a, 0.2254] |
| H3K4me3 | w1_log1p_cpm_1kb | thinned | 5 | 5 | 3 | pass | 0.5910 | [n/a, 2.3251] |
| H3K4me3 | pearson_log1p_cpm_1kb | depth_view | 10 | 10 | 6 | pass | 0.3304 | [0.1344, 0.6464] |
| H3K4me3 | ks_cpm_25bp | thinned | 5 | 5 | 3 | report | 0.2248 | [n/a, 0.4121] |
| H3K4me3 | ks_cpm_1kb | thinned | 5 | 4 | 3 | report | 0.3166 | [n/a, 0.5982] |
| H3K4me3 | zero_frac | thinned | 5 | 5 | 3 | report | 0.6316 | [0.1864, 1.0465] |
| H3K4me3 | q50_cpm | thinned | 5 | 5 | 3 | report | 0.0000 | [0.0000, 1.0376] |
| H3K4me3 | q90_cpm | thinned | 5 | 5 | 3 | report | 1.7494 | [-0.3235, 3.5222] |
| H3K4me3 | q99_cpm | thinned | 5 | 5 | 3 | report | 5.7111 | [1.1093, 12.4633] |
| H3K4me3 | q999_cpm | thinned | 5 | 5 | 3 | report | 61.5528 | [-22.9456, 233.6456] |
| H3K79me1 | acf_25bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K79me1 | acf_100bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K79me1 | acf_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K79me1 | acf_10kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K79me1 | acf_100kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K79me1 | top1_share | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K79me1 | gc_slope | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K79me1 | map_slope | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K79me1 | w1_log1p_cpm_25bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K79me1 | w1_log1p_cpm_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K79me1 | pearson_log1p_cpm_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K79me1 | ks_cpm_25bp | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K79me1 | ks_cpm_1kb | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K79me1 | zero_frac | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K79me1 | q50_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K79me1 | q90_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K79me1 | q99_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K79me1 | q999_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K79me2 | acf_25bp | adjusted | 1 | 1 | 0 | pass | 0.9387 | [0.8718, 0.9810] |
| H3K79me2 | acf_100bp | adjusted | 1 | 1 | 0 | pass | 0.7090 | [0.4909, 0.9257] |
| H3K79me2 | acf_1kb | adjusted | 1 | 1 | 0 | pass | 0.3942 | [0.1446, 0.5394] |
| H3K79me2 | acf_10kb | adjusted | 1 | 1 | 0 | pass | 0.2814 | [0.1201, 0.4086] |
| H3K79me2 | acf_100kb | adjusted | 1 | 1 | 0 | pass | 0.1158 | [0.0018, 0.1592] |
| H3K79me2 | top1_share | adjusted | 1 | 1 | 0 | pass | 0.2084 | [0.0488, 0.2404] |
| H3K79me2 | gc_slope | adjusted | 1 | 1 | 0 | pass | 6.3979 | [-7.0240, 7.2401] |
| H3K79me2 | map_slope | adjusted | 1 | 1 | 0 | pass | -0.6013 | [-0.9798, -0.4311] |
| H3K79me2 | w1_log1p_cpm_25bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K79me2 | w1_log1p_cpm_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K79me2 | pearson_log1p_cpm_1kb | depth_view | 1 | 1 | 0 | pass | 0.4664 | [-0.0129, 0.6557] |
| H3K79me2 | ks_cpm_25bp | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K79me2 | ks_cpm_1kb | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K79me2 | zero_frac | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K79me2 | q50_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K79me2 | q90_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K79me2 | q99_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K79me2 | q999_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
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
| H3K9me3 | acf_25bp | adjusted | 6 | 2 | 3 | fail | 0.8888 | [0.8766, 0.9767] |
| H3K9me3 | acf_100bp | adjusted | 6 | 2 | 3 | fail | 0.4924 | [0.4476, 0.8575] |
| H3K9me3 | acf_1kb | adjusted | 6 | 2 | 3 | fail | 0.1250 | [0.1069, 0.5578] |
| H3K9me3 | acf_10kb | adjusted | 6 | 3 | 3 | pass | 0.0622 | [0.0677, 0.3922] |
| H3K9me3 | acf_100kb | adjusted | 6 | 2 | 3 | fail | 0.0272 | [0.0532, 0.2382] |
| H3K9me3 | top1_share | adjusted | 6 | 6 | 3 | pass | 0.0727 | [-0.0020, 0.1782] |
| H3K9me3 | gc_slope | adjusted | 6 | 6 | 3 | pass | 0.6795 | [-4.1303, 11.5127] |
| H3K9me3 | map_slope | adjusted | 6 | 6 | 3 | pass | -0.6724 | [-0.8074, -0.3736] |
| H3K9me3 | w1_log1p_cpm_25bp | thinned | 4 | 3 | 2 | pass | 0.1306 | [n/a, 0.1729] |
| H3K9me3 | w1_log1p_cpm_1kb | thinned | 4 | 3 | 2 | pass | 0.1937 | [n/a, 0.6401] |
| H3K9me3 | pearson_log1p_cpm_1kb | depth_view | 6 | 6 | 3 | pass | 0.5051 | [-0.2434, 0.8055] |
| H3K9me3 | ks_cpm_25bp | thinned | 4 | 4 | 2 | report | 0.2299 | [n/a, 0.3032] |
| H3K9me3 | ks_cpm_1kb | thinned | 4 | 3 | 2 | report | 0.1151 | [n/a, 0.3132] |
| H3K9me3 | zero_frac | thinned | 4 | 4 | 2 | report | 0.4849 | [0.0224, 0.6375] |
| H3K9me3 | q50_cpm | thinned | 4 | 4 | 2 | report | 0.3073 | [0.0168, 0.8938] |
| H3K9me3 | q90_cpm | thinned | 4 | 4 | 2 | report | 2.0777 | [0.7478, 3.0389] |
| H3K9me3 | q99_cpm | thinned | 4 | 4 | 2 | report | 4.8045 | [1.3917, 6.6419] |
| H3K9me3 | q999_cpm | thinned | 4 | 4 | 2 | report | 7.2067 | [1.2492, 12.3747] |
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
| H4K5ac | acf_25bp | adjusted | 1 | 0 | 0 | pass | 0.8512 | [0.8690, 0.9891] |
| H4K5ac | acf_100bp | adjusted | 1 | 0 | 0 | pass | 0.3419 | [0.3730, 0.9027] |
| H4K5ac | acf_1kb | adjusted | 1 | 1 | 0 | pass | 0.1516 | [0.1200, 0.5940] |
| H4K5ac | acf_10kb | adjusted | 1 | 0 | 0 | pass | 0.1081 | [0.1137, 0.3775] |
| H4K5ac | acf_100kb | adjusted | 1 | 1 | 0 | pass | 0.0770 | [0.0630, 0.2458] |
| H4K5ac | top1_share | adjusted | 1 | 1 | 0 | pass | 0.0719 | [-0.1409, 0.3299] |
| H4K5ac | gc_slope | adjusted | 1 | 1 | 0 | pass | 5.7852 | [-3.3775, 16.6775] |
| H4K5ac | map_slope | adjusted | 1 | 1 | 0 | pass | -0.8958 | [-1.2680, -0.6045] |
| H4K5ac | w1_log1p_cpm_25bp | thinned | 1 | 1 | 0 | pass | 0.1006 | [n/a, 0.2248] |
| H4K5ac | w1_log1p_cpm_1kb | thinned | 1 | 1 | 0 | pass | 0.1007 | [n/a, 1.7284] |
| H4K5ac | pearson_log1p_cpm_1kb | depth_view | 1 | 0 | 0 | pass | 0.7355 | [0.1124, 0.6491] |
| H4K5ac | ks_cpm_25bp | thinned | 1 | 1 | 0 | report | 0.2066 | [n/a, 0.4395] |
| H4K5ac | ks_cpm_1kb | thinned | 1 | 1 | 0 | report | 0.0564 | [n/a, 0.4863] |
| H4K5ac | zero_frac | thinned | 1 | 1 | 0 | report | 0.4671 | [0.1752, 0.7198] |
| H4K5ac | q50_cpm | thinned | 1 | 0 | 0 | report | 0.5831 | [-0.2126, 0.5513] |
| H4K5ac | q90_cpm | thinned | 1 | 1 | 0 | report | 1.7493 | [1.5337, 1.9659] |
| H4K5ac | q99_cpm | thinned | 1 | 1 | 0 | report | 4.0818 | [2.4950, 14.5411] |
| H4K5ac | q999_cpm | thinned | 1 | 1 | 0 | report | 6.9973 | [4.3009, 41.6003] |
| H4K8ac | acf_25bp | adjusted | 1 | 1 | 0 | pass | 0.9446 | [0.8174, 0.9593] |
| H4K8ac | acf_100bp | adjusted | 1 | 1 | 0 | pass | 0.7191 | [0.1843, 0.7859] |
| H4K8ac | acf_1kb | adjusted | 1 | 1 | 0 | pass | 0.3312 | [-0.0055, 0.3895] |
| H4K8ac | acf_10kb | adjusted | 1 | 1 | 0 | pass | 0.2177 | [0.0281, 0.2599] |
| H4K8ac | acf_100kb | adjusted | 1 | 1 | 0 | pass | 0.1723 | [0.0294, 0.1782] |
| H4K8ac | top1_share | adjusted | 1 | 1 | 0 | pass | 0.2673 | [-0.0755, 0.4216] |
| H4K8ac | gc_slope | adjusted | 1 | 1 | 0 | pass | 18.0953 | [7.2309, 27.9059] |
| H4K8ac | map_slope | adjusted | 1 | 1 | 0 | pass | -0.5461 | [-1.1697, -0.3384] |
| H4K8ac | w1_log1p_cpm_25bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K8ac | w1_log1p_cpm_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K8ac | pearson_log1p_cpm_1kb | depth_view | 1 | 1 | 0 | pass | 0.6010 | [0.4699, 0.6390] |
| H4K8ac | ks_cpm_25bp | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K8ac | ks_cpm_1kb | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K8ac | zero_frac | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K8ac | q50_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K8ac | q90_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K8ac | q99_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K8ac | q999_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K91ac | acf_25bp | adjusted | 1 | 1 | 0 | pass | 0.9261 | [0.8306, 0.9685] |
| H4K91ac | acf_100bp | adjusted | 1 | 1 | 0 | pass | 0.6450 | [0.2319, 0.8205] |
| H4K91ac | acf_1kb | adjusted | 1 | 1 | 0 | pass | 0.2660 | [0.0576, 0.4652] |
| H4K91ac | acf_10kb | adjusted | 1 | 1 | 0 | pass | 0.1793 | [0.0665, 0.3036] |
| H4K91ac | acf_100kb | adjusted | 1 | 1 | 0 | pass | 0.1378 | [0.0402, 0.1944] |
| H4K91ac | top1_share | adjusted | 1 | 1 | 0 | pass | 0.1637 | [-0.0649, 0.4275] |
| H4K91ac | gc_slope | adjusted | 1 | 1 | 0 | pass | 13.6570 | [4.6258, 25.1929] |
| H4K91ac | map_slope | adjusted | 1 | 1 | 0 | pass | -0.7526 | [-1.2924, -0.4927] |
| H4K91ac | w1_log1p_cpm_25bp | thinned | 1 | 1 | 0 | pass | 0.0916 | [n/a, 0.1827] |
| H4K91ac | w1_log1p_cpm_1kb | thinned | 1 | 1 | 0 | pass | 0.4325 | [n/a, 1.2530] |
| H4K91ac | pearson_log1p_cpm_1kb | depth_view | 1 | 1 | 0 | pass | 0.5876 | [0.0203, 0.6477] |
| H4K91ac | ks_cpm_25bp | thinned | 1 | 1 | 0 | report | 0.1409 | [n/a, 0.1742] |
| H4K91ac | ks_cpm_1kb | thinned | 1 | 1 | 0 | report | 0.1801 | [n/a, 0.3460] |
| H4K91ac | zero_frac | thinned | 1 | 1 | 0 | report | 0.7061 | [0.4894, 0.8354] |
| H4K91ac | q50_cpm | thinned | 1 | 1 | 0 | report | 0.0000 | [0.0000, 0.0000] |
| H4K91ac | q90_cpm | thinned | 1 | 1 | 0 | report | 2.7537 | [0.0521, 3.8830] |
| H4K91ac | q99_cpm | thinned | 1 | 1 | 0 | report | 8.2611 | [3.4972, 15.2526] |
| H4K91ac | q999_cpm | thinned | 1 | 1 | 0 | report | 17.4400 | [4.5278, 46.2966] |
| chipseq-control | acf_25bp | adjusted | 15 | 13 | 10 | pass | 0.9116 | [0.8632, 0.9487] |
| chipseq-control | acf_100bp | adjusted | 15 | 11 | 10 | pass | 0.5496 | [0.4513, 0.7945] |
| chipseq-control | acf_1kb | adjusted | 15 | 4 | 10 | fail | 0.0607 | [0.0895, 0.2490] |
| chipseq-control | acf_10kb | adjusted | 15 | 4 | 10 | fail | 0.0479 | [0.0833, 0.2068] |
| chipseq-control | acf_100kb | adjusted | 15 | 4 | 10 | fail | 0.0261 | [0.0451, 0.1349] |
| chipseq-control | top1_share | adjusted | 15 | 11 | 10 | pass | 0.0570 | [0.0293, 0.0714] |
| chipseq-control | gc_slope | adjusted | 15 | 15 | 10 | pass | 1.6555 | [-4.9537, 7.3682] |
| chipseq-control | map_slope | adjusted | 15 | 13 | 10 | pass | -0.7149 | [-0.8737, -0.4212] |
| chipseq-control | w1_log1p_cpm_25bp | thinned | 12 | 5 | 8 | fail | 0.1620 | [n/a, 0.1575] |
| chipseq-control | w1_log1p_cpm_1kb | thinned | 12 | 7 | 8 | fail | 0.2187 | [n/a, 0.3176] |
| chipseq-control | pearson_log1p_cpm_1kb | depth_view | 15 | 14 | 10 | pass | 0.5399 | [0.2844, 0.8154] |
| chipseq-control | ks_cpm_25bp | thinned | 12 | 8 | 8 | report | 0.2684 | [n/a, 0.2778] |
| chipseq-control | ks_cpm_1kb | thinned | 12 | 8 | 8 | report | 0.1553 | [n/a, 0.2068] |
| chipseq-control | zero_frac | thinned | 12 | 9 | 8 | report | 0.4940 | [0.0927, 0.5590] |
| chipseq-control | q50_cpm | thinned | 12 | 8 | 8 | report | 0.1963 | [0.3323, 0.8934] |
| chipseq-control | q90_cpm | thinned | 12 | 12 | 8 | report | 2.1366 | [0.9790, 3.0767] |
| chipseq-control | q99_cpm | thinned | 12 | 8 | 8 | report | 4.2020 | [1.8487, 4.6154] |
| chipseq-control | q999_cpm | thinned | 12 | 8 | 8 | report | 5.9180 | [2.2281, 6.3213] |

| assay | syn peak log SD | real peak log SD | syn background log SD | real background log SD |
|---|---|---|---|---|
| ATAC-seq | 0.714 | 0.350 | 0.512 | 0.123 |
| DNase-seq | 0.496 | 0.324 | 0.906 | 0.208 |
| H2AFZ | n/a | 0.389 | n/a | 0.191 |
| H2AK5ac | n/a | 0.243 | n/a | 0.302 |
| H2AK9ac | n/a | n/a | n/a | n/a |
| H2BK12ac | n/a | 0.357 | n/a | 0.405 |
| H2BK15ac | n/a | n/a | n/a | n/a |
| H2BK5ac | 0.552 | 0.504 | 0.990 | 0.329 |
| H3K14ac | n/a | 0.190 | n/a | 0.237 |
| H3K23ac | n/a | 0.245 | n/a | 0.143 |
| H3K27ac | 0.729 | 0.604 | 0.985 | 0.648 |
| H3K27me3 | 0.482 | 0.451 | 0.568 | 0.430 |
| H3K36me3 | 0.787 | 0.547 | 1.083 | 0.573 |
| H3K4ac | 0.427 | 0.522 | 0.994 | 0.400 |
| H3K4me1 | 0.577 | 0.546 | 0.857 | 0.522 |
| H3K4me2 | 0.936 | 0.429 | 1.676 | 0.487 |
| H3K4me3 | 0.746 | 0.695 | 0.883 | 0.626 |
| H3K79me1 | n/a | n/a | n/a | n/a |
| H3K79me2 | n/a | 0.609 | n/a | 0.612 |
| H3K9me1 | n/a | n/a | n/a | n/a |
| H3K9me2 | n/a | n/a | n/a | n/a |
| H3K9me3 | 0.454 | 0.304 | 0.374 | 0.182 |
| H4K20me1 | n/a | n/a | n/a | n/a |
| H4K5ac | n/a | 0.734 | n/a | 0.643 |
| H4K8ac | n/a | 0.291 | n/a | 0.301 |
| H4K91ac | n/a | 0.549 | n/a | 0.408 |
| chipseq-control | 0.111 | 0.141 | 0.072 | 0.097 |

| cell (assay, run type, read length, lab, platform) | support | syn | gated share |
|---|---|---|---|
| ATAC-seq, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | in | 1 | 1.000 |
| DNase-seq, paired-ended, 76, John Stamatoyannopoulos, UW, OBI:0002049 | extrapolation | 2 | 0.000 |
| H3K27ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a |
| H3K27me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 0.000 |
| H3K36me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 0.000 |
| H3K4me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 0.000 |
| H3K4me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 0.000 |
| H3K9me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a |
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
| H3K4ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a |
| H3K4me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 0.000 |
| H3K56ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a |
| H3K79me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a |
| H3K79me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a |
| H3K9ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a |
| H3K9me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a |
| H3K9me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a |
| H3T11ph, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a |
| H4K12ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a |
| H4K20me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a |
| H4K5ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a |
| H4K8ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a |
| H4K91ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a |
| chipseq-control, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | in | 1 | 1.000 |
| ATAC-seq, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | in | 2 | 0.500 |
| ATAC-seq, single-ended, 75.0, Joseph Costello, UCSF, NTR:0004974 | in | 1 | 1.000 |
| ATAC-seq, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002001 | in | 1 | 1.000 |
| ATAC-seq, single-ended, 100.0, Peggy Farnham, USC, OBI:0002000 | in | 1 | 1.000 |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0002001 | in | 1 | 1.000 |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0000703,OBI:0002128 | in | 2 | 1.000 |
| DNase-seq, single-ended, 76.0, John Stamatoyannopoulos, UW, OBI:0002000 | extrapolation | 1 | 0.000 |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0002000 | in | 2 | 1.000 |
| DNase-seq, paired-ended, 76.0, John Stamatoyannopoulos, UW, OBI:0002049 | extrapolation | 1 | 0.000 |
| DNase-seq, paired-ended, 75.0, John Stamatoyannopoulos, UW, OBI:0000703 | extrapolation | 1 | 0.000 |
| H2AFZ, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 |
| H2AFZ, paired-ended, 101.0, Bradley Bernstein, Broad, OBI:0002000 | extrapolation | 1 | 0.000 |
| H2AK5ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 |
| H2AK5ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 0.000 |
| H2AK9ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 0.000 |
| H2AK9ac, paired-ended, 101.0, Joseph Costello, UCSF, NTR:0004974 | extrapolation | 1 | 0.000 |
| H2BK12ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 |
| H2BK12ac, paired-ended, 36.0, Bing Ren, UCSD, OBI:0002002 | extrapolation | 1 | 0.000 |
| H2BK12ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 0.000 |
| H2BK12ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 0.000 |
| H2BK15ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 0.000 |
| H2BK15ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 0.000 |
| H2BK5ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 |
| H2BK5ac, single-ended, 36.0, Michael Snyder, Stanford, OBI:0002001 | in | 1 | 1.000 |
| H2BK5ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 |
| H2BK5ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 |
| H2BK5ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 0.000 |
| H3K14ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 |
| H3K14ac, single-ended, 101.0, Peggy Farnham, USC, OBI:0002001 | extrapolation | 1 | 0.000 |
| H3K23ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 |
| H3K23ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 0.000 |
| H3K27ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 3 | 1.000 |
| H3K27ac, paired-ended, 101.0, John Stamatoyannopoulos, UW, OBI:0002000 | extrapolation | 1 | 0.000 |
| H3K27ac, single-ended, 101.0, Michael Snyder, Stanford, OBI:0002000 | extrapolation | 1 | 0.000 |
| H3K27ac, single-ended, 30.0, Bing Ren, UCSD, OBI:0002001 | in | 2 | 1.000 |
| H3K27ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 0.000 |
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
| H3K27me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 2 | 1.000 |
| H3K27me3, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 0.000 |
| H3K27me3, single-ended, 76.0, Peggy Farnham, USC, OBI:0002001 | in | 1 | 1.000 |
| H3K27me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 3 | 1.000 |
| H3K27me3, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 0.000 |
| H3K27me3, paired-ended, 75.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 0.000 |
| H3K27me3, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 |
| H3K36me3, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 |
| H3K36me3, single-ended, 76.0, Joseph Costello, UCSF, OBI:0002049 | in | 1 | 1.000 |
| H3K36me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 0.000 |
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
| H3K4ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 |
| H3K4ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 0.000 |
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
| H3K4me1, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 0.000 |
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
| H3K79me1, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002049 | in | 1 | 0.000 |
| H3K79me2, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 |
| H3K79me2, paired-ended, 76.0, Bing Ren, UCSD, OBI:0000703 | extrapolation | 1 | 0.000 |
| H3K9me1, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 0.000 |
| H3K9me1, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 0.000 |
| H3K9me2, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 0.000 |
| H3K9me2, single-ended, 150.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 0.000 |
| H3K9me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 2 | 1.000 |
| H3K9me3, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 5 | 0.000 |
| H3K9me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 |
| H3K9me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 |
| H3K9me3, paired-ended, 50.0, Joseph Costello, UCSF, OBI:0002001 | extrapolation | 1 | 0.000 |
| H3K9me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 2 | 0.500 |
| H3K9me3, paired-ended, 101.0, Bradley Bernstein, Broad, OBI:0002000 | extrapolation | 1 | 0.000 |
| H3K9me3, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 0.000 |
| H3K9me3, paired-ended, 76.0, Michael Snyder, Stanford, NTR:0004974 | extrapolation | 1 | 0.000 |
| H3K9me3, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 |
| H4K20me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 1 | 0.000 |
| H4K20me1, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 0.000 |
| H4K5ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 |
| H4K5ac, single-ended, 76.0, Bing Ren, UCSD, OBI:0002002 | in | 1 | 0.000 |
| H4K8ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 |
| H4K8ac, single-ended, 150.0, John Stamatoyannopoulos, UW, OBI:0002002 | extrapolation | 1 | 0.000 |
| H4K91ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 |
| H4K91ac, single-ended, 150.0, Joseph Costello, UCSF, OBI:0002001 | extrapolation | 1 | 0.000 |
| chipseq-control, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 2 | 1.000 |
| chipseq-control, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | in | 4 | 1.000 |
| chipseq-control, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 2 | 1.000 |
| chipseq-control, single-ended, 76.0, Joseph Costello, UCSF, OBI:0002049 | in | 1 | 1.000 |
| chipseq-control, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 3 | 1.000 |
| chipseq-control, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 |
| chipseq-control, single-ended, 100.0, Bradley Bernstein, Broad, OBI:0002049 | in | 1 | 1.000 |
| chipseq-control, paired-ended, 101.0, Bradley Bernstein, Broad, OBI:0000703 | extrapolation | 1 | 0.000 |

Effects: depth0.50 not testable, depth0.25 not testable, depth0.125 not testable, nodedup not testable, mapq0 not testable, readlen fail, runtype not testable.
Gate detail: failing assays ['DNase-seq', 'H3K27ac', 'H3K27me3', 'H3K36me3', 'H3K4me1', 'H3K9me3', 'chipseq-control']; missing high-weight ['DNase-seq', 'H3K27ac', 'H3K27me3', 'H3K36me3', 'H3K4me1', 'H3K4me3', 'H3K9me3', 'chipseq-control']; short cells 9; failed components ['readlen']; untested components ['depth', 'dedup', 'mapq']; unwired none.

Ungated share: 0.489 (89 extrapolation cells)
Calibration: too strict (qc2 too strict, count model calibrated, effects calibrated)
Assays passing: 1 of 8 high-weight; 3 of 27 all
Gate: uncalibrated
