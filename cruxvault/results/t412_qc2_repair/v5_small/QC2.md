# QC v2

Synthetic `/project/compbio-lab/mfa76/t412/synth/v5_small/tables/synth` against real `/project/compbio-lab/mfa76/t412/data/tables/eic_v1_3_2_c3` (uniform layer, fold of 15 experiments excluded), chromosomes chr21, seed 0, calibration `/project/compbio-lab/mfa76/t412/v6_work/C13r/calibration/qc2_calibration.json` (per-track coverage 0.86).

| assay | high-weight | syn | gated | validity | marginals | correlation | count model | pass |
|---|---|---|---|---|---|---|---|---|
| ATAC-seq | no | 6 | 6 | pass | fail | pass | fail | fail |
| DNase-seq | yes | 10 | 10 | pass | fail | pass | pass | fail |
| H2AFZ | no | 2 | 2 | pass | pass | pass | fail | fail |
| H2AK5ac | no | 2 | 2 | pass | pass | pass | fail | fail |
| H2AK9ac | no | 2 | 0 | pass | not run | not run | fail | fail |
| H2BK12ac | no | 4 | 4 | pass | pass | pass | fail | fail |
| H2BK15ac | no | 2 | 2 | pass | not run | pass | pass | fail |
| H2BK5ac | no | 6 | 6 | pass | pass | pass | fail | fail |
| H3K14ac | no | 2 | 2 | pass | pass | pass | fail | fail |
| H3K23ac | no | 2 | 2 | pass | pass | pass | fail | fail |
| H3K27ac | yes | 16 | 16 | pass | fail | pass | fail | fail |
| H3K27me3 | yes | 16 | 16 | pass | fail | pass | fail | fail |
| H3K36me3 | yes | 16 | 16 | pass | fail | pass | fail | fail |
| H3K4ac | no | 4 | 4 | pass | pass | pass | fail | fail |
| H3K4me1 | yes | 16 | 16 | pass | pass | fail | fail | fail |
| H3K4me2 | no | 6 | 6 | pass | pass | pass | fail | fail |
| H3K4me3 | yes | 16 | 16 | pass | fail | fail | pass | fail |
| H3K79me1 | no | 2 | 2 | pass | pass | pass | fail | fail |
| H3K79me2 | no | 2 | 2 | pass | pass | pass | fail | fail |
| H3K9me1 | no | 2 | 0 | pass | not run | not run | fail | fail |
| H3K9me2 | no | 2 | 0 | pass | not run | not run | fail | fail |
| H3K9me3 | yes | 16 | 16 | pass | fail | fail | fail | fail |
| H4K20me1 | no | 2 | 0 | pass | not run | not run | fail | fail |
| H4K5ac | no | 2 | 2 | pass | pass | pass | pass | pass |
| H4K8ac | no | 2 | 2 | pass | not run | pass | pass | fail |
| H4K91ac | no | 2 | 2 | pass | not run | pass | pass | fail |
| chipseq-control | yes | 16 | 16 | pass | fail | fail | fail | fail |

| assay | statistic | ref | n | k_in | need | status | median | interval |
|---|---|---|---|---|---|---|---|---|
| ATAC-seq | acf_25bp | adjusted | 6 | 0 | 3 | fail | 0.8646 | [0.9027, 0.9431] |
| ATAC-seq | acf_100bp | adjusted | 6 | 0 | 3 | fail | 0.5329 | [0.5901, 0.7468] |
| ATAC-seq | acf_1kb | adjusted | 6 | 2 | 3 | fail | 0.1736 | [0.1908, 0.3268] |
| ATAC-seq | acf_10kb | adjusted | 6 | 2 | 3 | fail | 0.0840 | [0.0917, 0.1631] |
| ATAC-seq | acf_100kb | adjusted | 6 | 2 | 3 | fail | 0.0512 | [0.0489, 0.1209] |
| ATAC-seq | top1_share | adjusted | 6 | 4 | 3 | pass | 0.0811 | [0.0507, 0.2148] |
| ATAC-seq | gc_slope | adjusted | 6 | 2 | 3 | fail | 3.4122 | [2.9118, 5.6841] |
| ATAC-seq | map_slope | adjusted | 6 | 0 | 3 | fail | -0.3696 | [-0.0573, 0.1007] |
| ATAC-seq | w1_log1p_cpm_25bp | thinned | 5 | 1 | 3 | fail | 0.1079 | [n/a, 0.0863] |
| ATAC-seq | w1_log1p_cpm_1kb | thinned | 5 | 4 | 3 | pass | 0.1756 | [n/a, 0.2133] |
| ATAC-seq | pearson_log1p_cpm_1kb | depth_view | 6 | 6 | 3 | pass | 0.4724 | [0.3643, 0.7870] |
| ATAC-seq | ks_cpm_25bp | thinned | 5 | 4 | 3 | report | 0.1916 | [n/a, 0.2845] |
| ATAC-seq | ks_cpm_1kb | thinned | 5 | 4 | 3 | report | 0.1369 | [n/a, 0.1456] |
| ATAC-seq | zero_frac | thinned | 5 | 0 | 3 | report | 0.4041 | [0.2707, 0.3925] |
| ATAC-seq | q50_cpm | thinned | 5 | 1 | 3 | report | 0.4879 | [0.4576, 0.7065] |
| ATAC-seq | q90_cpm | thinned | 5 | 2 | 3 | report | 1.9515 | [1.0122, 2.0265] |
| ATAC-seq | q99_cpm | thinned | 5 | 4 | 3 | report | 3.8210 | [2.6314, 6.4981] |
| ATAC-seq | q999_cpm | thinned | 5 | 3 | 3 | report | 6.5503 | [5.2572, 31.2945] |
| DNase-seq | acf_25bp | adjusted | 10 | 6 | 6 | pass | 0.9186 | [0.9074, 0.9476] |
| DNase-seq | acf_100bp | adjusted | 10 | 6 | 6 | pass | 0.6587 | [0.5990, 0.7789] |
| DNase-seq | acf_1kb | adjusted | 10 | 6 | 6 | pass | 0.2829 | [0.1500, 0.3602] |
| DNase-seq | acf_10kb | adjusted | 10 | 10 | 6 | pass | 0.1585 | [0.0520, 0.2096] |
| DNase-seq | acf_100kb | adjusted | 10 | 6 | 6 | pass | 0.1209 | [0.0249, 0.1327] |
| DNase-seq | top1_share | adjusted | 10 | 8 | 6 | pass | 0.1913 | [0.0766, 0.3027] |
| DNase-seq | gc_slope | adjusted | 10 | 1 | 6 | fail | 8.2919 | [0.3250, 5.9984] |
| DNase-seq | map_slope | adjusted | 10 | 6 | 6 | pass | -0.6828 | [-0.9053, -0.6177] |
| DNase-seq | w1_log1p_cpm_25bp | thinned | 9 | 5 | 6 | fail | 0.1088 | [n/a, 0.1056] |
| DNase-seq | w1_log1p_cpm_1kb | thinned | 9 | 4 | 6 | fail | 0.3957 | [n/a, 0.4143] |
| DNase-seq | pearson_log1p_cpm_1kb | depth_view | 10 | 8 | 6 | pass | 0.5621 | [0.5395, 0.6905] |
| DNase-seq | ks_cpm_25bp | thinned | 9 | 7 | 6 | report | 0.2341 | [n/a, 0.2916] |
| DNase-seq | ks_cpm_1kb | thinned | 9 | 6 | 6 | report | 0.1997 | [n/a, 0.2809] |
| DNase-seq | zero_frac | thinned | 9 | 5 | 6 | report | 0.5991 | [0.2862, 0.5143] |
| DNase-seq | q50_cpm | thinned | 9 | 7 | 6 | report | 0.0000 | [0.2918, 0.6513] |
| DNase-seq | q90_cpm | thinned | 9 | 7 | 6 | report | 1.8559 | [1.1427, 2.0599] |
| DNase-seq | q99_cpm | thinned | 9 | 8 | 6 | report | 6.8051 | [3.0286, 10.5614] |
| DNase-seq | q999_cpm | thinned | 9 | 8 | 6 | report | 25.9830 | [6.9309, 57.9684] |
| H2AFZ | acf_25bp | adjusted | 2 | 2 | 0 | pass | 0.9377 | [0.8236, 0.9523] |
| H2AFZ | acf_100bp | adjusted | 2 | 2 | 0 | pass | 0.6423 | [0.2091, 0.7870] |
| H2AFZ | acf_1kb | adjusted | 2 | 2 | 0 | pass | 0.1811 | [-0.0108, 0.3836] |
| H2AFZ | acf_10kb | adjusted | 2 | 2 | 0 | pass | 0.0771 | [0.0009, 0.2350] |
| H2AFZ | acf_100kb | adjusted | 2 | 2 | 0 | pass | 0.0533 | [-0.0146, 0.1401] |
| H2AFZ | top1_share | adjusted | 2 | 2 | 0 | pass | 0.2863 | [-0.0982, 0.3562] |
| H2AFZ | gc_slope | adjusted | 2 | 2 | 0 | pass | 8.6844 | [-2.1219, 15.1722] |
| H2AFZ | map_slope | adjusted | 2 | 2 | 0 | pass | -0.6171 | [-1.1597, -0.4856] |
| H2AFZ | w1_log1p_cpm_25bp | thinned | 1 | 0 | 0 | pass | 0.1754 | [n/a, 0.0885] |
| H2AFZ | w1_log1p_cpm_1kb | thinned | 1 | 0 | 0 | pass | 0.7971 | [n/a, 0.1310] |
| H2AFZ | pearson_log1p_cpm_1kb | depth_view | 2 | 2 | 0 | pass | 0.3376 | [0.1044, 0.6477] |
| H2AFZ | ks_cpm_25bp | thinned | 1 | 0 | 0 | report | 0.3928 | [n/a, 0.2291] |
| H2AFZ | ks_cpm_1kb | thinned | 1 | 0 | 0 | report | 0.3474 | [n/a, 0.0905] |
| H2AFZ | zero_frac | thinned | 1 | 0 | 0 | report | 0.5709 | [0.1139, 0.3449] |
| H2AFZ | q50_cpm | thinned | 1 | 0 | 0 | report | 0.0000 | [0.3384, 0.4668] |
| H2AFZ | q90_cpm | thinned | 1 | 0 | 0 | report | 1.8391 | [1.1201, 1.7686] |
| H2AFZ | q99_cpm | thinned | 1 | 0 | 0 | report | 8.2758 | [3.5129, 4.6703] |
| H2AFZ | q999_cpm | thinned | 1 | 0 | 0 | report | 32.7968 | [5.8650, 19.5815] |
| H2AK5ac | acf_25bp | adjusted | 2 | 2 | 0 | pass | 0.9698 | [0.8782, 0.9917] |
| H2AK5ac | acf_100bp | adjusted | 2 | 2 | 0 | pass | 0.8138 | [0.4021, 0.9280] |
| H2AK5ac | acf_1kb | adjusted | 2 | 2 | 0 | pass | 0.4479 | [0.1725, 0.6161] |
| H2AK5ac | acf_10kb | adjusted | 2 | 2 | 0 | pass | 0.3198 | [0.1896, 0.4447] |
| H2AK5ac | acf_100kb | adjusted | 2 | 2 | 0 | pass | 0.2431 | [0.1160, 0.2924] |
| H2AK5ac | top1_share | adjusted | 2 | 2 | 0 | pass | 0.1554 | [-0.2093, 0.2277] |
| H2AK5ac | gc_slope | adjusted | 2 | 1 | 0 | pass | 17.9796 | [1.6612, 18.5845] |
| H2AK5ac | map_slope | adjusted | 2 | 2 | 0 | pass | -0.5884 | [-1.0953, -0.5290] |
| H2AK5ac | w1_log1p_cpm_25bp | thinned | 2 | 2 | 0 | pass | 0.0942 | [n/a, 0.1152] |
| H2AK5ac | w1_log1p_cpm_1kb | thinned | 2 | 2 | 0 | pass | 0.6434 | [n/a, 0.8430] |
| H2AK5ac | pearson_log1p_cpm_1kb | depth_view | 2 | 2 | 0 | pass | 0.7684 | [0.5824, 0.8731] |
| H2AK5ac | ks_cpm_25bp | thinned | 2 | 2 | 0 | report | 0.1961 | [n/a, 0.2343] |
| H2AK5ac | ks_cpm_1kb | thinned | 2 | 1 | 0 | report | 0.2250 | [n/a, 0.2410] |
| H2AK5ac | zero_frac | thinned | 2 | 2 | 0 | report | 0.5790 | [0.2891, 0.6306] |
| H2AK5ac | q50_cpm | thinned | 2 | 1 | 0 | report | 0.1132 | [0.1769, 0.4541] |
| H2AK5ac | q90_cpm | thinned | 2 | 2 | 0 | report | 2.1962 | [1.5776, 2.6419] |
| H2AK5ac | q99_cpm | thinned | 2 | 2 | 0 | report | 7.7662 | [3.1949, 8.5980] |
| H2AK5ac | q999_cpm | thinned | 2 | 2 | 0 | report | 16.1743 | [3.9815, 18.9237] |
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
| H2BK12ac | acf_25bp | adjusted | 4 | 3 | 2 | pass | 0.9359 | [0.8437, 0.9642] |
| H2BK12ac | acf_100bp | adjusted | 4 | 3 | 2 | pass | 0.7440 | [0.2557, 0.8062] |
| H2BK12ac | acf_1kb | adjusted | 4 | 4 | 2 | pass | 0.3469 | [0.0619, 0.4768] |
| H2BK12ac | acf_10kb | adjusted | 4 | 4 | 2 | pass | 0.2342 | [0.0798, 0.3231] |
| H2BK12ac | acf_100kb | adjusted | 4 | 4 | 2 | pass | 0.1836 | [0.0512, 0.2148] |
| H2BK12ac | top1_share | adjusted | 4 | 4 | 2 | pass | 0.2023 | [-0.0999, 0.3388] |
| H2BK12ac | gc_slope | adjusted | 4 | 4 | 2 | pass | 15.1160 | [7.5407, 24.5013] |
| H2BK12ac | map_slope | adjusted | 4 | 2 | 2 | pass | -0.5678 | [-1.1642, -0.5619] |
| H2BK12ac | w1_log1p_cpm_25bp | thinned | 2 | 2 | 0 | pass | 0.1057 | [n/a, 0.1511] |
| H2BK12ac | w1_log1p_cpm_1kb | thinned | 2 | 1 | 0 | pass | 0.6483 | [n/a, 0.5886] |
| H2BK12ac | pearson_log1p_cpm_1kb | depth_view | 4 | 4 | 2 | pass | 0.6406 | [0.4579, 0.8070] |
| H2BK12ac | ks_cpm_25bp | thinned | 2 | 1 | 0 | report | 0.1875 | [n/a, 0.1688] |
| H2BK12ac | ks_cpm_1kb | thinned | 2 | 1 | 0 | report | 0.2279 | [n/a, 0.2117] |
| H2BK12ac | zero_frac | thinned | 2 | 2 | 0 | report | 0.6978 | [0.4571, 0.7163] |
| H2BK12ac | q50_cpm | thinned | 2 | 2 | 0 | report | 0.0000 | [0.0000, 0.3165] |
| H2BK12ac | q90_cpm | thinned | 2 | 1 | 0 | report | 1.8653 | [1.8189, 2.6439] |
| H2BK12ac | q99_cpm | thinned | 2 | 1 | 0 | report | 9.5674 | [3.5036, 9.2175] |
| H2BK12ac | q999_cpm | thinned | 2 | 0 | 0 | report | 24.7909 | [5.6230, 19.1781] |
| H2BK15ac | acf_25bp | adjusted | 2 | 1 | 1 | pass | 0.7767 | [0.8144, 0.9394] |
| H2BK15ac | acf_100bp | adjusted | 2 | 1 | 1 | pass | 0.2801 | [0.1553, 0.7214] |
| H2BK15ac | acf_1kb | adjusted | 2 | 0 | 1 | fail | 0.0205 | [0.0706, 0.4692] |
| H2BK15ac | acf_10kb | adjusted | 2 | 0 | 1 | fail | 0.0192 | [0.0941, 0.3305] |
| H2BK15ac | acf_100kb | adjusted | 2 | 0 | 1 | fail | 0.0097 | [0.0518, 0.2081] |
| H2BK15ac | top1_share | adjusted | 2 | 2 | 1 | pass | 0.1111 | [-0.0923, 0.3587] |
| H2BK15ac | gc_slope | adjusted | 2 | 1 | 1 | pass | -0.4693 | [0.2946, 17.5203] |
| H2BK15ac | map_slope | adjusted | 2 | 2 | 1 | pass | -0.7490 | [-1.1812, -0.5362] |
| H2BK15ac | w1_log1p_cpm_25bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H2BK15ac | w1_log1p_cpm_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H2BK15ac | pearson_log1p_cpm_1kb | depth_view | 2 | 2 | 1 | pass | 0.2715 | [0.0379, 0.6685] |
| H2BK15ac | ks_cpm_25bp | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2BK15ac | ks_cpm_1kb | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2BK15ac | zero_frac | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2BK15ac | q50_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2BK15ac | q90_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2BK15ac | q99_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2BK15ac | q999_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2BK5ac | acf_25bp | adjusted | 6 | 4 | 3 | pass | 0.9234 | [0.8768, 0.9898] |
| H2BK5ac | acf_100bp | adjusted | 6 | 5 | 3 | pass | 0.6129 | [0.4044, 0.9290] |
| H2BK5ac | acf_1kb | adjusted | 6 | 5 | 3 | pass | 0.2568 | [0.0978, 0.5423] |
| H2BK5ac | acf_10kb | adjusted | 6 | 5 | 3 | pass | 0.1797 | [0.0957, 0.3512] |
| H2BK5ac | acf_100kb | adjusted | 6 | 4 | 3 | pass | 0.1372 | [0.0450, 0.2196] |
| H2BK5ac | top1_share | adjusted | 6 | 5 | 3 | pass | 0.1021 | [-0.1692, 0.2651] |
| H2BK5ac | gc_slope | adjusted | 6 | 4 | 3 | pass | 8.7310 | [-3.0113, 13.8529] |
| H2BK5ac | map_slope | adjusted | 6 | 6 | 3 | pass | -0.6506 | [-1.0061, -0.4475] |
| H2BK5ac | w1_log1p_cpm_25bp | thinned | 3 | 1 | 1 | pass | 0.1900 | [n/a, 0.1700] |
| H2BK5ac | w1_log1p_cpm_1kb | thinned | 3 | 1 | 1 | pass | 1.1380 | [n/a, 0.6247] |
| H2BK5ac | pearson_log1p_cpm_1kb | depth_view | 6 | 6 | 3 | pass | 0.5984 | [0.2704, 0.7666] |
| H2BK5ac | ks_cpm_25bp | thinned | 3 | 1 | 1 | report | 0.3175 | [n/a, 0.2499] |
| H2BK5ac | ks_cpm_1kb | thinned | 3 | 1 | 1 | report | 0.3725 | [n/a, 0.2969] |
| H2BK5ac | zero_frac | thinned | 3 | 3 | 1 | report | 0.5691 | [0.3690, 0.6960] |
| H2BK5ac | q50_cpm | thinned | 3 | 3 | 1 | report | 0.0000 | [-0.0473, 0.5987] |
| H2BK5ac | q90_cpm | thinned | 3 | 3 | 1 | report | 1.9379 | [1.2824, 2.4527] |
| H2BK5ac | q99_cpm | thinned | 3 | 3 | 1 | report | 9.2453 | [3.5890, 12.1009] |
| H2BK5ac | q999_cpm | thinned | 3 | 3 | 1 | report | 30.8675 | [5.0114, 33.8454] |
| H3K14ac | acf_25bp | adjusted | 2 | 1 | 0 | pass | 0.8705 | [0.8289, 0.9577] |
| H3K14ac | acf_100bp | adjusted | 2 | 2 | 0 | pass | 0.4968 | [0.2155, 0.7945] |
| H3K14ac | acf_1kb | adjusted | 2 | 2 | 0 | pass | 0.2425 | [0.0700, 0.4560] |
| H3K14ac | acf_10kb | adjusted | 2 | 2 | 0 | pass | 0.1575 | [0.0838, 0.3149] |
| H3K14ac | acf_100kb | adjusted | 2 | 2 | 0 | pass | 0.1261 | [0.0634, 0.2142] |
| H3K14ac | top1_share | adjusted | 2 | 2 | 0 | pass | 0.2709 | [-0.0969, 0.3584] |
| H3K14ac | gc_slope | adjusted | 2 | 2 | 0 | pass | 17.0125 | [6.7071, 24.0258] |
| H3K14ac | map_slope | adjusted | 2 | 2 | 0 | pass | -0.6446 | [-1.2272, -0.5557] |
| H3K14ac | w1_log1p_cpm_25bp | thinned | 1 | 0 | 0 | pass | 0.1160 | [n/a, 0.0912] |
| H3K14ac | w1_log1p_cpm_1kb | thinned | 1 | 1 | 0 | pass | 0.1551 | [n/a, 0.4128] |
| H3K14ac | pearson_log1p_cpm_1kb | depth_view | 2 | 2 | 0 | pass | 0.5731 | [0.3281, 0.7456] |
| H3K14ac | ks_cpm_25bp | thinned | 1 | 1 | 0 | report | 0.0963 | [n/a, 0.1424] |
| H3K14ac | ks_cpm_1kb | thinned | 1 | 1 | 0 | report | 0.0868 | [n/a, 0.1575] |
| H3K14ac | zero_frac | thinned | 1 | 0 | 0 | report | 0.8044 | [0.6436, 0.7530] |
| H3K14ac | q50_cpm | thinned | 1 | 1 | 0 | report | 0.0000 | [0.0000, 0.0000] |
| H3K14ac | q90_cpm | thinned | 1 | 0 | 0 | report | 1.9268 | [2.3355, 3.3176] |
| H3K14ac | q99_cpm | thinned | 1 | 0 | 0 | report | 9.6341 | [4.2262, 7.7362] |
| H3K14ac | q999_cpm | thinned | 1 | 1 | 0 | report | 19.2683 | [8.9201, 19.4691] |
| H3K23ac | acf_25bp | adjusted | 2 | 1 | 0 | pass | 0.9575 | [0.8261, 0.9525] |
| H3K23ac | acf_100bp | adjusted | 2 | 1 | 0 | pass | 0.7864 | [0.2056, 0.7762] |
| H3K23ac | acf_1kb | adjusted | 2 | 1 | 0 | pass | 0.4323 | [0.0579, 0.4520] |
| H3K23ac | acf_10kb | adjusted | 2 | 1 | 0 | pass | 0.2839 | [0.0892, 0.3237] |
| H3K23ac | acf_100kb | adjusted | 2 | 1 | 0 | pass | 0.2348 | [0.0708, 0.2252] |
| H3K23ac | top1_share | adjusted | 2 | 2 | 0 | pass | 0.1978 | [-0.1126, 0.3399] |
| H3K23ac | gc_slope | adjusted | 2 | 2 | 0 | pass | 17.8019 | [5.2517, 22.5107] |
| H3K23ac | map_slope | adjusted | 2 | 1 | 0 | pass | -0.5512 | [-1.1640, -0.5097] |
| H3K23ac | w1_log1p_cpm_25bp | thinned | 2 | 2 | 0 | pass | 0.0993 | [n/a, 0.1497] |
| H3K23ac | w1_log1p_cpm_1kb | thinned | 2 | 0 | 0 | pass | 0.6925 | [n/a, 0.3869] |
| H3K23ac | pearson_log1p_cpm_1kb | depth_view | 2 | 2 | 0 | pass | 0.6807 | [0.1773, 0.7400] |
| H3K23ac | ks_cpm_25bp | thinned | 2 | 1 | 0 | report | 0.1707 | [n/a, 0.1444] |
| H3K23ac | ks_cpm_1kb | thinned | 2 | 0 | 0 | report | 0.2322 | [n/a, 0.1535] |
| H3K23ac | zero_frac | thinned | 2 | 0 | 0 | report | 0.6514 | [0.5789, 0.7346] |
| H3K23ac | q50_cpm | thinned | 2 | 2 | 0 | report | 0.0000 | [0.0000, 0.0000] |
| H3K23ac | q90_cpm | thinned | 2 | 2 | 0 | report | 2.0874 | [1.1585, 3.3348] |
| H3K23ac | q99_cpm | thinned | 2 | 1 | 0 | report | 8.9168 | [4.3553, 8.1041] |
| H3K23ac | q999_cpm | thinned | 2 | 1 | 0 | report | 22.7698 | [7.5417, 18.7567] |
| H3K27ac | acf_25bp | adjusted | 16 | 14 | 11 | pass | 0.9175 | [0.8885, 1.0024] |
| H3K27ac | acf_100bp | adjusted | 16 | 14 | 11 | pass | 0.6090 | [0.4643, 0.9919] |
| H3K27ac | acf_1kb | adjusted | 16 | 8 | 11 | fail | 0.2293 | [0.1663, 0.6072] |
| H3K27ac | acf_10kb | adjusted | 16 | 13 | 11 | pass | 0.1341 | [0.0732, 0.3272] |
| H3K27ac | acf_100kb | adjusted | 16 | 15 | 11 | pass | 0.0904 | [0.0141, 0.1893] |
| H3K27ac | top1_share | adjusted | 16 | 15 | 11 | pass | 0.1212 | [-0.0475, 0.4043] |
| H3K27ac | gc_slope | adjusted | 16 | 15 | 11 | pass | 6.4519 | [-4.4024, 12.8418] |
| H3K27ac | map_slope | adjusted | 16 | 15 | 11 | pass | -0.6337 | [-1.0441, -0.4222] |
| H3K27ac | w1_log1p_cpm_25bp | thinned | 15 | 9 | 10 | fail | 0.1632 | [n/a, 0.2099] |
| H3K27ac | w1_log1p_cpm_1kb | thinned | 15 | 10 | 10 | pass | 0.5166 | [n/a, 0.9891] |
| H3K27ac | pearson_log1p_cpm_1kb | depth_view | 16 | 14 | 11 | pass | 0.4073 | [0.3838, 0.5658] |
| H3K27ac | ks_cpm_25bp | thinned | 15 | 11 | 10 | report | 0.2731 | [n/a, 0.3159] |
| H3K27ac | ks_cpm_1kb | thinned | 15 | 12 | 10 | report | 0.2346 | [n/a, 0.4657] |
| H3K27ac | zero_frac | thinned | 15 | 14 | 10 | report | 0.6342 | [0.0817, 0.8089] |
| H3K27ac | q50_cpm | thinned | 15 | 10 | 10 | report | 0.0000 | [0.0000, 0.7428] |
| H3K27ac | q90_cpm | thinned | 15 | 12 | 10 | report | 1.9493 | [0.8951, 2.0869] |
| H3K27ac | q99_cpm | thinned | 15 | 15 | 10 | report | 6.7168 | [1.9224, 14.0588] |
| H3K27ac | q999_cpm | thinned | 15 | 15 | 10 | report | 11.6510 | [2.3287, 90.6050] |
| H3K27me3 | acf_25bp | adjusted | 16 | 11 | 11 | pass | 0.9536 | [0.8537, 0.9505] |
| H3K27me3 | acf_100bp | adjusted | 16 | 12 | 11 | pass | 0.7090 | [0.3901, 0.8002] |
| H3K27me3 | acf_1kb | adjusted | 16 | 13 | 11 | pass | 0.3031 | [0.0245, 0.4285] |
| H3K27me3 | acf_10kb | adjusted | 16 | 14 | 11 | pass | 0.2162 | [0.0312, 0.3318] |
| H3K27me3 | acf_100kb | adjusted | 16 | 13 | 11 | pass | 0.1548 | [0.0211, 0.1832] |
| H3K27me3 | top1_share | adjusted | 16 | 11 | 11 | pass | 0.1503 | [-0.0137, 0.1623] |
| H3K27me3 | gc_slope | adjusted | 16 | 8 | 11 | fail | 9.4403 | [-5.1359, 7.1722] |
| H3K27me3 | map_slope | adjusted | 16 | 16 | 11 | pass | -0.6625 | [-0.9123, -0.4827] |
| H3K27me3 | w1_log1p_cpm_25bp | thinned | 10 | 9 | 6 | pass | 0.1477 | [n/a, 0.1824] |
| H3K27me3 | w1_log1p_cpm_1kb | thinned | 10 | 8 | 6 | pass | 0.5675 | [n/a, 1.4914] |
| H3K27me3 | pearson_log1p_cpm_1kb | depth_view | 16 | 15 | 11 | pass | 0.5417 | [0.3931, 0.6873] |
| H3K27me3 | ks_cpm_25bp | thinned | 10 | 8 | 6 | report | 0.2437 | [n/a, 0.2925] |
| H3K27me3 | ks_cpm_1kb | thinned | 10 | 10 | 6 | report | 0.2230 | [n/a, 0.4572] |
| H3K27me3 | zero_frac | thinned | 10 | 5 | 6 | report | 0.5901 | [0.1791, 0.6673] |
| H3K27me3 | q50_cpm | thinned | 10 | 7 | 6 | report | 0.0000 | [0.0000, 0.7016] |
| H3K27me3 | q90_cpm | thinned | 10 | 8 | 6 | report | 2.1136 | [1.0118, 2.4179] |
| H3K27me3 | q99_cpm | thinned | 10 | 8 | 6 | report | 6.3409 | [2.5645, 10.5678] |
| H3K27me3 | q999_cpm | thinned | 10 | 5 | 6 | report | 14.1683 | [3.7022, 26.9617] |
| H3K36me3 | acf_25bp | adjusted | 16 | 11 | 11 | pass | 0.9349 | [0.8829, 0.9754] |
| H3K36me3 | acf_100bp | adjusted | 16 | 11 | 11 | pass | 0.6525 | [0.4782, 0.8771] |
| H3K36me3 | acf_1kb | adjusted | 16 | 7 | 11 | fail | 0.2991 | [0.1882, 0.6351] |
| H3K36me3 | acf_10kb | adjusted | 16 | 7 | 11 | fail | 0.2212 | [0.1705, 0.4989] |
| H3K36me3 | acf_100kb | adjusted | 16 | 9 | 11 | fail | 0.1070 | [0.0580, 0.2503] |
| H3K36me3 | top1_share | adjusted | 16 | 13 | 11 | pass | 0.1271 | [0.0129, 0.1881] |
| H3K36me3 | gc_slope | adjusted | 16 | 13 | 11 | pass | 5.4982 | [-4.6116, 7.6939] |
| H3K36me3 | map_slope | adjusted | 16 | 16 | 11 | pass | -0.7296 | [-0.9509, -0.5192] |
| H3K36me3 | w1_log1p_cpm_25bp | thinned | 14 | 12 | 9 | pass | 0.1236 | [n/a, 0.1887] |
| H3K36me3 | w1_log1p_cpm_1kb | thinned | 14 | 11 | 9 | pass | 0.5266 | [n/a, 0.6895] |
| H3K36me3 | pearson_log1p_cpm_1kb | depth_view | 16 | 13 | 11 | pass | 0.5219 | [0.3985, 0.6768] |
| H3K36me3 | ks_cpm_25bp | thinned | 14 | 11 | 9 | report | 0.2270 | [n/a, 0.3404] |
| H3K36me3 | ks_cpm_1kb | thinned | 14 | 11 | 9 | report | 0.2354 | [n/a, 0.3863] |
| H3K36me3 | zero_frac | thinned | 14 | 8 | 9 | report | 0.5882 | [0.0115, 0.4318] |
| H3K36me3 | q50_cpm | thinned | 14 | 9 | 9 | report | 0.0000 | [0.1879, 0.7469] |
| H3K36me3 | q90_cpm | thinned | 14 | 13 | 9 | report | 2.0313 | [1.2671, 2.2211] |
| H3K36me3 | q99_cpm | thinned | 14 | 12 | 9 | report | 6.7730 | [1.4394, 10.1204] |
| H3K36me3 | q999_cpm | thinned | 14 | 11 | 9 | report | 12.6200 | [2.1574, 17.3942] |
| H3K4ac | acf_25bp | adjusted | 4 | 4 | 2 | pass | 0.9594 | [0.8678, 0.9844] |
| H3K4ac | acf_100bp | adjusted | 4 | 4 | 2 | pass | 0.7672 | [0.3665, 0.9033] |
| H3K4ac | acf_1kb | adjusted | 4 | 4 | 2 | pass | 0.3008 | [0.1157, 0.5459] |
| H3K4ac | acf_10kb | adjusted | 4 | 4 | 2 | pass | 0.2001 | [0.1209, 0.3706] |
| H3K4ac | acf_100kb | adjusted | 4 | 4 | 2 | pass | 0.1526 | [0.0679, 0.2405] |
| H3K4ac | top1_share | adjusted | 4 | 4 | 2 | pass | 0.1288 | [-0.1826, 0.2660] |
| H3K4ac | gc_slope | adjusted | 4 | 3 | 2 | pass | 13.2216 | [1.2816, 18.4559] |
| H3K4ac | map_slope | adjusted | 4 | 4 | 2 | pass | -0.6317 | [-1.0934, -0.4757] |
| H3K4ac | w1_log1p_cpm_25bp | thinned | 3 | 3 | 1 | pass | 0.1168 | [n/a, 0.2283] |
| H3K4ac | w1_log1p_cpm_1kb | thinned | 3 | 3 | 1 | pass | 0.5681 | [n/a, 1.4337] |
| H3K4ac | pearson_log1p_cpm_1kb | depth_view | 4 | 4 | 2 | pass | 0.6720 | [0.5300, 0.8223] |
| H3K4ac | ks_cpm_25bp | thinned | 3 | 3 | 1 | report | 0.2076 | [n/a, 0.3201] |
| H3K4ac | ks_cpm_1kb | thinned | 3 | 3 | 1 | report | 0.2082 | [n/a, 0.4186] |
| H3K4ac | zero_frac | thinned | 3 | 3 | 1 | report | 0.6059 | [0.1895, 0.7280] |
| H3K4ac | q50_cpm | thinned | 3 | 3 | 1 | report | 0.0000 | [-0.0608, 0.6456] |
| H3K4ac | q90_cpm | thinned | 3 | 1 | 1 | report | 2.3353 | [1.6845, 2.0591] |
| H3K4ac | q99_cpm | thinned | 3 | 3 | 1 | report | 6.6166 | [2.0632, 12.7428] |
| H3K4ac | q999_cpm | thinned | 3 | 3 | 1 | report | 13.6225 | [2.7191, 32.9852] |
| H3K4me1 | acf_25bp | adjusted | 16 | 15 | 11 | pass | 0.9379 | [0.8720, 0.9707] |
| H3K4me1 | acf_100bp | adjusted | 16 | 16 | 11 | pass | 0.6842 | [0.4683, 0.8865] |
| H3K4me1 | acf_1kb | adjusted | 16 | 12 | 11 | pass | 0.2080 | [0.1215, 0.5075] |
| H3K4me1 | acf_10kb | adjusted | 16 | 13 | 11 | pass | 0.1138 | [0.0291, 0.3161] |
| H3K4me1 | acf_100kb | adjusted | 16 | 15 | 11 | pass | 0.0788 | [0.0087, 0.1758] |
| H3K4me1 | top1_share | adjusted | 16 | 16 | 11 | pass | 0.1264 | [0.0459, 0.2213] |
| H3K4me1 | gc_slope | adjusted | 16 | 13 | 11 | pass | 5.9264 | [-5.6342, 6.6578] |
| H3K4me1 | map_slope | adjusted | 16 | 15 | 11 | pass | -0.6715 | [-0.9509, -0.5196] |
| H3K4me1 | w1_log1p_cpm_25bp | thinned | 9 | 9 | 6 | pass | 0.1249 | [n/a, 0.2514] |
| H3K4me1 | w1_log1p_cpm_1kb | thinned | 9 | 9 | 6 | pass | 0.6261 | [n/a, 1.1190] |
| H3K4me1 | pearson_log1p_cpm_1kb | depth_view | 16 | 10 | 11 | fail | 0.4215 | [0.2438, 0.4867] |
| H3K4me1 | ks_cpm_25bp | thinned | 9 | 9 | 6 | report | 0.1667 | [n/a, 0.3250] |
| H3K4me1 | ks_cpm_1kb | thinned | 9 | 9 | 6 | report | 0.2390 | [n/a, 0.4571] |
| H3K4me1 | zero_frac | thinned | 9 | 7 | 6 | report | 0.7201 | [0.2220, 0.7591] |
| H3K4me1 | q50_cpm | thinned | 9 | 9 | 6 | report | 0.0000 | [0.0000, 0.7270] |
| H3K4me1 | q90_cpm | thinned | 9 | 8 | 6 | report | 2.3747 | [0.5080, 2.8838] |
| H3K4me1 | q99_cpm | thinned | 9 | 9 | 6 | report | 7.1458 | [0.5456, 16.7809] |
| H3K4me1 | q999_cpm | thinned | 9 | 9 | 6 | report | 12.7037 | [1.2433, 46.2918] |
| H3K4me2 | acf_25bp | adjusted | 6 | 6 | 3 | pass | 0.9493 | [0.8814, 1.0019] |
| H3K4me2 | acf_100bp | adjusted | 6 | 6 | 3 | pass | 0.7108 | [0.4342, 0.9847] |
| H3K4me2 | acf_1kb | adjusted | 6 | 4 | 3 | pass | 0.3400 | [0.1887, 0.6041] |
| H3K4me2 | acf_10kb | adjusted | 6 | 6 | 3 | pass | 0.0966 | [0.0263, 0.2698] |
| H3K4me2 | acf_100kb | adjusted | 6 | 6 | 3 | pass | 0.0743 | [-0.0052, 0.1586] |
| H3K4me2 | top1_share | adjusted | 6 | 4 | 3 | pass | 0.3545 | [0.0782, 0.5238] |
| H3K4me2 | gc_slope | adjusted | 6 | 6 | 3 | pass | 10.6968 | [-1.7589, 15.3494] |
| H3K4me2 | map_slope | adjusted | 6 | 6 | 3 | pass | -0.5965 | [-1.0697, -0.4479] |
| H3K4me2 | w1_log1p_cpm_25bp | thinned | 4 | 4 | 2 | pass | 0.1330 | [n/a, 0.1679] |
| H3K4me2 | w1_log1p_cpm_1kb | thinned | 4 | 2 | 2 | pass | 1.0494 | [n/a, 1.0364] |
| H3K4me2 | pearson_log1p_cpm_1kb | depth_view | 6 | 6 | 3 | pass | 0.4540 | [0.1121, 0.5638] |
| H3K4me2 | ks_cpm_25bp | thinned | 4 | 3 | 2 | report | 0.2476 | [n/a, 0.2826] |
| H3K4me2 | ks_cpm_1kb | thinned | 4 | 2 | 2 | report | 0.4224 | [n/a, 0.4257] |
| H3K4me2 | zero_frac | thinned | 4 | 3 | 2 | report | 0.7890 | [0.5277, 0.8328] |
| H3K4me2 | q50_cpm | thinned | 4 | 4 | 2 | report | 0.0000 | [0.0000, 0.0000] |
| H3K4me2 | q90_cpm | thinned | 4 | 2 | 2 | report | 1.1537 | [0.5123, 2.0847] |
| H3K4me2 | q99_cpm | thinned | 4 | 3 | 2 | report | 14.1792 | [2.3292, 15.8302] |
| H3K4me2 | q999_cpm | thinned | 4 | 2 | 2 | report | 64.3796 | [12.0753, 60.7320] |
| H3K4me3 | acf_25bp | adjusted | 16 | 16 | 11 | pass | 0.9369 | [0.8651, 0.9860] |
| H3K4me3 | acf_100bp | adjusted | 16 | 16 | 11 | pass | 0.6972 | [0.3701, 0.9219] |
| H3K4me3 | acf_1kb | adjusted | 16 | 14 | 11 | pass | 0.2383 | [0.0892, 0.5026] |
| H3K4me3 | acf_10kb | adjusted | 16 | 16 | 11 | pass | 0.0525 | [-0.0446, 0.1981] |
| H3K4me3 | acf_100kb | adjusted | 16 | 16 | 11 | pass | 0.0496 | [-0.0367, 0.1275] |
| H3K4me3 | top1_share | adjusted | 16 | 9 | 11 | fail | 0.3475 | [0.1360, 0.5806] |
| H3K4me3 | gc_slope | adjusted | 16 | 16 | 11 | pass | 8.4863 | [-2.6801, 14.4087] |
| H3K4me3 | map_slope | adjusted | 16 | 16 | 11 | pass | -0.5367 | [-0.9533, -0.3396] |
| H3K4me3 | w1_log1p_cpm_25bp | thinned | 8 | 7 | 5 | pass | 0.1742 | [n/a, 0.2158] |
| H3K4me3 | w1_log1p_cpm_1kb | thinned | 8 | 7 | 5 | pass | 0.5659 | [n/a, 1.7239] |
| H3K4me3 | pearson_log1p_cpm_1kb | depth_view | 16 | 10 | 11 | fail | 0.3142 | [0.2775, 0.4255] |
| H3K4me3 | ks_cpm_25bp | thinned | 8 | 7 | 5 | report | 0.2549 | [n/a, 0.3355] |
| H3K4me3 | ks_cpm_1kb | thinned | 8 | 6 | 5 | report | 0.3138 | [n/a, 0.6046] |
| H3K4me3 | zero_frac | thinned | 8 | 7 | 5 | report | 0.6291 | [0.2119, 0.9584] |
| H3K4me3 | q50_cpm | thinned | 8 | 7 | 5 | report | 0.0000 | [0.0000, 0.8184] |
| H3K4me3 | q90_cpm | thinned | 8 | 8 | 5 | report | 1.9455 | [0.2023, 2.8428] |
| H3K4me3 | q99_cpm | thinned | 8 | 8 | 5 | report | 5.5770 | [1.8145, 10.9580] |
| H3K4me3 | q999_cpm | thinned | 8 | 7 | 5 | report | 54.6310 | [-6.4204, 177.0359] |
| H3K79me1 | acf_25bp | adjusted | 2 | 1 | 0 | pass | 0.9182 | [0.8806, 0.9750] |
| H3K79me1 | acf_100bp | adjusted | 2 | 2 | 0 | pass | 0.7465 | [0.4899, 0.8955] |
| H3K79me1 | acf_1kb | adjusted | 2 | 2 | 0 | pass | 0.3339 | [0.0961, 0.5139] |
| H3K79me1 | acf_10kb | adjusted | 2 | 2 | 0 | pass | 0.2598 | [0.1004, 0.4100] |
| H3K79me1 | acf_100kb | adjusted | 2 | 2 | 0 | pass | 0.1814 | [0.0503, 0.2263] |
| H3K79me1 | top1_share | adjusted | 2 | 2 | 0 | pass | 0.1048 | [-0.0289, 0.1412] |
| H3K79me1 | gc_slope | adjusted | 2 | 1 | 0 | pass | 9.9318 | [-2.2364, 10.4627] |
| H3K79me1 | map_slope | adjusted | 2 | 2 | 0 | pass | -0.5860 | [-0.8745, -0.4830] |
| H3K79me1 | w1_log1p_cpm_25bp | thinned | 1 | 1 | 0 | pass | 0.1075 | [n/a, 0.1728] |
| H3K79me1 | w1_log1p_cpm_1kb | thinned | 1 | 1 | 0 | pass | 0.5780 | [n/a, 0.7921] |
| H3K79me1 | pearson_log1p_cpm_1kb | depth_view | 2 | 2 | 0 | pass | 0.6912 | [0.4541, 0.7883] |
| H3K79me1 | ks_cpm_25bp | thinned | 1 | 1 | 0 | report | 0.2144 | [n/a, 0.2187] |
| H3K79me1 | ks_cpm_1kb | thinned | 1 | 1 | 0 | report | 0.2010 | [n/a, 0.3243] |
| H3K79me1 | zero_frac | thinned | 1 | 1 | 0 | report | 0.6484 | [0.3218, 0.6805] |
| H3K79me1 | q50_cpm | thinned | 1 | 1 | 0 | report | 0.0000 | [-0.0592, 0.6791] |
| H3K79me1 | q90_cpm | thinned | 1 | 1 | 0 | report | 2.3546 | [1.5239, 2.7363] |
| H3K79me1 | q99_cpm | thinned | 1 | 1 | 0 | report | 6.4752 | [2.6318, 9.2692] |
| H3K79me1 | q999_cpm | thinned | 1 | 1 | 0 | report | 11.7731 | [4.9488, 22.1277] |
| H3K79me2 | acf_25bp | adjusted | 2 | 2 | 0 | pass | 0.9612 | [0.8856, 0.9840] |
| H3K79me2 | acf_100bp | adjusted | 2 | 2 | 0 | pass | 0.8025 | [0.5289, 0.9459] |
| H3K79me2 | acf_1kb | adjusted | 2 | 1 | 0 | pass | 0.5195 | [0.1736, 0.5664] |
| H3K79me2 | acf_10kb | adjusted | 2 | 2 | 0 | pass | 0.3641 | [0.1404, 0.4336] |
| H3K79me2 | acf_100kb | adjusted | 2 | 2 | 0 | pass | 0.1483 | [0.0123, 0.1757] |
| H3K79me2 | top1_share | adjusted | 2 | 1 | 0 | pass | 0.2471 | [0.0487, 0.2228] |
| H3K79me2 | gc_slope | adjusted | 2 | 0 | 0 | pass | 8.0583 | [-6.1678, 6.0678] |
| H3K79me2 | map_slope | adjusted | 2 | 2 | 0 | pass | -0.5575 | [-0.9060, -0.4760] |
| H3K79me2 | w1_log1p_cpm_25bp | thinned | 1 | 1 | 0 | pass | 0.1752 | [n/a, 0.1872] |
| H3K79me2 | w1_log1p_cpm_1kb | thinned | 1 | 0 | 0 | pass | 1.2972 | [n/a, 0.8074] |
| H3K79me2 | pearson_log1p_cpm_1kb | depth_view | 2 | 2 | 0 | pass | 0.5188 | [0.1745, 0.6060] |
| H3K79me2 | ks_cpm_25bp | thinned | 1 | 1 | 0 | report | 0.2512 | [n/a, 0.3250] |
| H3K79me2 | ks_cpm_1kb | thinned | 1 | 1 | 0 | report | 0.4464 | [n/a, 0.4553] |
| H3K79me2 | zero_frac | thinned | 1 | 0 | 0 | report | 0.7540 | [0.1988, 0.7192] |
| H3K79me2 | q50_cpm | thinned | 1 | 1 | 0 | report | 0.0000 | [0.0000, 0.6125] |
| H3K79me2 | q90_cpm | thinned | 1 | 1 | 0 | report | 1.9163 | [1.1224, 2.5822] |
| H3K79me2 | q99_cpm | thinned | 1 | 1 | 0 | report | 12.7755 | [2.9878, 17.5934] |
| H3K79me2 | q999_cpm | thinned | 1 | 1 | 0 | report | 31.3000 | [2.3122, 34.4529] |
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
| H3K9me3 | acf_25bp | adjusted | 16 | 8 | 11 | fail | 0.9332 | [0.8706, 0.9651] |
| H3K9me3 | acf_100bp | adjusted | 16 | 11 | 11 | pass | 0.6241 | [0.4466, 0.8498] |
| H3K9me3 | acf_1kb | adjusted | 16 | 10 | 11 | fail | 0.1250 | [0.0159, 0.4347] |
| H3K9me3 | acf_10kb | adjusted | 16 | 13 | 11 | pass | 0.0622 | [-0.0032, 0.3054] |
| H3K9me3 | acf_100kb | adjusted | 16 | 11 | 11 | pass | 0.0272 | [-0.0062, 0.1712] |
| H3K9me3 | top1_share | adjusted | 16 | 16 | 11 | pass | 0.0847 | [-0.0320, 0.1421] |
| H3K9me3 | gc_slope | adjusted | 16 | 16 | 11 | pass | -0.9100 | [-9.1205, 3.2789] |
| H3K9me3 | map_slope | adjusted | 16 | 16 | 11 | pass | -0.6121 | [-0.7310, -0.3186] |
| H3K9me3 | w1_log1p_cpm_25bp | thinned | 8 | 6 | 5 | pass | 0.1332 | [n/a, 0.1673] |
| H3K9me3 | w1_log1p_cpm_1kb | thinned | 8 | 4 | 5 | fail | 0.4591 | [n/a, 0.5320] |
| H3K9me3 | pearson_log1p_cpm_1kb | depth_view | 16 | 8 | 11 | fail | 0.3874 | [0.3599, 0.6227] |
| H3K9me3 | ks_cpm_25bp | thinned | 8 | 7 | 5 | report | 0.2486 | [n/a, 0.2838] |
| H3K9me3 | ks_cpm_1kb | thinned | 8 | 4 | 5 | report | 0.1795 | [n/a, 0.2905] |
| H3K9me3 | zero_frac | thinned | 8 | 6 | 5 | report | 0.4933 | [0.0800, 0.5961] |
| H3K9me3 | q50_cpm | thinned | 8 | 8 | 5 | report | 0.2667 | [0.0481, 0.8009] |
| H3K9me3 | q90_cpm | thinned | 8 | 6 | 5 | report | 2.1314 | [1.1123, 2.6569] |
| H3K9me3 | q99_cpm | thinned | 8 | 6 | 5 | report | 5.7376 | [1.6607, 6.2286] |
| H3K9me3 | q999_cpm | thinned | 8 | 6 | 5 | report | 9.3439 | [2.0347, 10.3998] |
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
| H4K5ac | acf_25bp | adjusted | 2 | 0 | 0 | pass | 0.8457 | [0.8769, 0.9862] |
| H4K5ac | acf_100bp | adjusted | 2 | 1 | 0 | pass | 0.3949 | [0.3973, 0.9085] |
| H4K5ac | acf_1kb | adjusted | 2 | 2 | 0 | pass | 0.1570 | [0.1290, 0.5903] |
| H4K5ac | acf_10kb | adjusted | 2 | 1 | 0 | pass | 0.1196 | [0.1206, 0.3829] |
| H4K5ac | acf_100kb | adjusted | 2 | 2 | 0 | pass | 0.0841 | [0.0594, 0.2438] |
| H4K5ac | top1_share | adjusted | 2 | 2 | 0 | pass | 0.0639 | [-0.1955, 0.2363] |
| H4K5ac | gc_slope | adjusted | 2 | 2 | 0 | pass | 6.0090 | [-3.9235, 12.8872] |
| H4K5ac | map_slope | adjusted | 2 | 2 | 0 | pass | -0.7563 | [-1.1484, -0.6099] |
| H4K5ac | w1_log1p_cpm_25bp | thinned | 1 | 1 | 0 | pass | 0.1006 | [n/a, 0.2175] |
| H4K5ac | w1_log1p_cpm_1kb | thinned | 1 | 1 | 0 | pass | 0.1007 | [n/a, 1.4683] |
| H4K5ac | pearson_log1p_cpm_1kb | depth_view | 2 | 2 | 0 | pass | 0.7054 | [0.2953, 0.7918] |
| H4K5ac | ks_cpm_25bp | thinned | 1 | 1 | 0 | report | 0.2066 | [n/a, 0.3676] |
| H4K5ac | ks_cpm_1kb | thinned | 1 | 1 | 0 | report | 0.0564 | [n/a, 0.4539] |
| H4K5ac | zero_frac | thinned | 1 | 1 | 0 | report | 0.4671 | [0.2139, 0.6692] |
| H4K5ac | q50_cpm | thinned | 1 | 0 | 0 | report | 0.5831 | [-0.0631, 0.5423] |
| H4K5ac | q90_cpm | thinned | 1 | 1 | 0 | report | 1.7493 | [1.5744, 1.8722] |
| H4K5ac | q99_cpm | thinned | 1 | 1 | 0 | report | 4.0818 | [2.8199, 12.7072] |
| H4K5ac | q999_cpm | thinned | 1 | 1 | 0 | report | 6.9973 | [5.3229, 33.7879] |
| H4K8ac | acf_25bp | adjusted | 2 | 2 | 1 | pass | 0.9454 | [0.8408, 0.9644] |
| H4K8ac | acf_100bp | adjusted | 2 | 2 | 1 | pass | 0.7162 | [0.2599, 0.8210] |
| H4K8ac | acf_1kb | adjusted | 2 | 2 | 1 | pass | 0.3253 | [0.0242, 0.4293] |
| H4K8ac | acf_10kb | adjusted | 2 | 2 | 1 | pass | 0.2237 | [0.0533, 0.2924] |
| H4K8ac | acf_100kb | adjusted | 2 | 2 | 1 | pass | 0.1790 | [0.0367, 0.1960] |
| H4K8ac | top1_share | adjusted | 2 | 2 | 1 | pass | 0.2051 | [-0.1485, 0.3006] |
| H4K8ac | gc_slope | adjusted | 2 | 2 | 1 | pass | 16.5663 | [6.2799, 23.4658] |
| H4K8ac | map_slope | adjusted | 2 | 2 | 1 | pass | -0.4770 | [-1.0023, -0.3666] |
| H4K8ac | w1_log1p_cpm_25bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K8ac | w1_log1p_cpm_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K8ac | pearson_log1p_cpm_1kb | depth_view | 2 | 2 | 1 | pass | 0.6564 | [0.4851, 0.8120] |
| H4K8ac | ks_cpm_25bp | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K8ac | ks_cpm_1kb | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K8ac | zero_frac | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K8ac | q50_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K8ac | q90_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K8ac | q99_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K8ac | q999_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K91ac | acf_25bp | adjusted | 2 | 2 | 1 | pass | 0.9297 | [0.8441, 0.9678] |
| H4K91ac | acf_100bp | adjusted | 2 | 2 | 1 | pass | 0.6585 | [0.2739, 0.8354] |
| H4K91ac | acf_1kb | adjusted | 2 | 2 | 1 | pass | 0.2545 | [0.0730, 0.4765] |
| H4K91ac | acf_10kb | adjusted | 2 | 2 | 1 | pass | 0.1717 | [0.0795, 0.3180] |
| H4K91ac | acf_100kb | adjusted | 2 | 2 | 1 | pass | 0.1287 | [0.0403, 0.1989] |
| H4K91ac | top1_share | adjusted | 2 | 2 | 1 | pass | 0.1363 | [-0.1252, 0.3242] |
| H4K91ac | gc_slope | adjusted | 2 | 2 | 1 | pass | 11.9416 | [3.9654, 21.1575] |
| H4K91ac | map_slope | adjusted | 2 | 2 | 1 | pass | -0.6854 | [-1.1480, -0.5119] |
| H4K91ac | w1_log1p_cpm_25bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K91ac | w1_log1p_cpm_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K91ac | pearson_log1p_cpm_1kb | depth_view | 2 | 2 | 1 | pass | 0.6204 | [0.3617, 0.7618] |
| H4K91ac | ks_cpm_25bp | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K91ac | ks_cpm_1kb | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K91ac | zero_frac | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K91ac | q50_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K91ac | q90_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K91ac | q99_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K91ac | q999_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| chipseq-control | acf_25bp | adjusted | 16 | 13 | 11 | pass | 0.9118 | [0.8678, 0.9460] |
| chipseq-control | acf_100bp | adjusted | 16 | 12 | 11 | pass | 0.5519 | [0.4598, 0.8013] |
| chipseq-control | acf_1kb | adjusted | 16 | 4 | 11 | fail | 0.0609 | [0.0937, 0.2479] |
| chipseq-control | acf_10kb | adjusted | 16 | 4 | 11 | fail | 0.0483 | [0.0866, 0.2059] |
| chipseq-control | acf_100kb | adjusted | 16 | 4 | 11 | fail | 0.0284 | [0.0467, 0.1352] |
| chipseq-control | top1_share | adjusted | 16 | 12 | 11 | pass | 0.0554 | [0.0281, 0.0680] |
| chipseq-control | gc_slope | adjusted | 16 | 16 | 11 | pass | 1.5012 | [-4.1574, 6.1773] |
| chipseq-control | map_slope | adjusted | 16 | 13 | 11 | pass | -0.7060 | [-0.8279, -0.4515] |
| chipseq-control | w1_log1p_cpm_25bp | thinned | 12 | 4 | 8 | fail | 0.1620 | [n/a, 0.1506] |
| chipseq-control | w1_log1p_cpm_1kb | thinned | 12 | 7 | 8 | fail | 0.2187 | [n/a, 0.2654] |
| chipseq-control | pearson_log1p_cpm_1kb | depth_view | 16 | 3 | 11 | fail | 0.5453 | [0.6204, 0.7066] |
| chipseq-control | ks_cpm_25bp | thinned | 12 | 7 | 8 | report | 0.2684 | [n/a, 0.2573] |
| chipseq-control | ks_cpm_1kb | thinned | 12 | 6 | 8 | report | 0.1553 | [n/a, 0.1889] |
| chipseq-control | zero_frac | thinned | 12 | 5 | 8 | report | 0.4940 | [0.1191, 0.5089] |
| chipseq-control | q50_cpm | thinned | 12 | 7 | 8 | report | 0.1963 | [0.3905, 0.8388] |
| chipseq-control | q90_cpm | thinned | 12 | 12 | 8 | report | 2.1366 | [1.1318, 2.6344] |
| chipseq-control | q99_cpm | thinned | 12 | 7 | 8 | report | 4.2020 | [1.9889, 4.2984] |
| chipseq-control | q999_cpm | thinned | 12 | 5 | 8 | report | 5.9180 | [2.6335, 5.6550] |

| assay | syn peak log SD | real peak log SD | syn background log SD | real background log SD |
|---|---|---|---|---|
| ATAC-seq | 0.648 | 0.350 | 0.458 | 0.123 |
| DNase-seq | 0.456 | 0.325 | 0.690 | 0.208 |
| H2AFZ | 0.618 | 0.325 | 0.683 | 0.186 |
| H2AK5ac | 0.216 | 0.375 | 0.476 | 0.438 |
| H2AK9ac | n/a | n/a | n/a | n/a |
| H2BK12ac | 0.255 | 0.357 | 0.366 | 0.405 |
| H2BK15ac | 0.090 | 0.604 | 0.079 | 0.494 |
| H2BK5ac | 0.537 | 0.590 | 0.970 | 0.363 |
| H3K14ac | 0.396 | 0.190 | 0.754 | 0.237 |
| H3K23ac | 0.094 | 0.245 | 0.026 | 0.143 |
| H3K27ac | 0.798 | 0.562 | 0.929 | 0.576 |
| H3K27me3 | 0.467 | 0.451 | 0.568 | 0.430 |
| H3K36me3 | 0.802 | 0.511 | 1.144 | 0.536 |
| H3K4ac | 0.283 | 0.525 | 0.647 | 0.401 |
| H3K4me1 | 0.617 | 0.545 | 0.710 | 0.521 |
| H3K4me2 | 0.746 | 0.430 | 1.556 | 0.488 |
| H3K4me3 | 0.697 | 0.695 | 0.798 | 0.625 |
| H3K79me1 | 0.141 | 0.281 | 0.255 | 0.403 |
| H3K79me2 | 0.259 | 0.613 | 1.008 | 0.614 |
| H3K9me1 | n/a | n/a | n/a | n/a |
| H3K9me2 | n/a | n/a | n/a | n/a |
| H3K9me3 | 0.426 | 0.296 | 0.305 | 0.175 |
| H4K20me1 | n/a | n/a | n/a | n/a |
| H4K5ac | 0.255 | 0.734 | 0.106 | 0.643 |
| H4K8ac | 0.320 | 0.303 | 0.567 | 0.267 |
| H4K91ac | 0.187 | 0.548 | 0.316 | 0.407 |
| chipseq-control | 0.116 | 0.140 | 0.074 | 0.097 |

| cell (assay, run type, read length, lab, platform) | support | syn | gated share | checked by nearest settings |
|---|---|---|---|---|
| ATAC-seq, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | in | 1 | 1.000 | exact |
| DNase-seq, paired-ended, 76, John Stamatoyannopoulos, UW, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H3K27ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K27me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K36me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
| H3K4me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2AFZ, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2AK5ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2AK9ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2BK120ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2BK12ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2BK15ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2BK20ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2BK5ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K14ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K18ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K23ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K23me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K4ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K4me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K56ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K79me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K79me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K9ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K9me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K9me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3T11ph, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H4K12ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H4K20me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H4K5ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H4K8ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H4K91ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| chipseq-control, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | in | 1 | 1.000 | exact |
| ATAC-seq, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | in | 2 | 1.000 | nearest settings |
| ATAC-seq, single-ended, 75.0, Joseph Costello, UCSF, NTR:0004974 | in | 1 | 1.000 | exact |
| ATAC-seq, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002001 | in | 1 | 1.000 | exact |
| ATAC-seq, single-ended, 100.0, Peggy Farnham, USC, OBI:0002000 | in | 1 | 1.000 | exact |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0002001 | in | 1 | 1.000 | exact |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0000703,OBI:0002128 | in | 2 | 1.000 | exact |
| DNase-seq, single-ended, 76.0, John Stamatoyannopoulos, UW, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0002000 | in | 2 | 1.000 | exact |
| DNase-seq, paired-ended, 76.0, John Stamatoyannopoulos, UW, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| DNase-seq, paired-ended, 75.0, John Stamatoyannopoulos, UW, OBI:0000703 | extrapolation | 1 | 1.000 | nearest settings |
| H2AFZ, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H2AFZ, paired-ended, 101.0, Bradley Bernstein, Broad, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H2AK5ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H2AK5ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H2AK9ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 0.000 | exact |
| H2AK9ac, paired-ended, 101.0, Joseph Costello, UCSF, NTR:0004974 | extrapolation | 1 | 0.000 | exact |
| H2BK12ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H2BK12ac, paired-ended, 36.0, Bing Ren, UCSD, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H2BK12ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | nearest settings |
| H2BK12ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H2BK15ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | nearest settings |
| H2BK15ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H2BK5ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H2BK5ac, single-ended, 36.0, Michael Snyder, Stanford, OBI:0002001 | in | 1 | 1.000 | exact |
| H2BK5ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H2BK5ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H2BK5ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K14ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K14ac, single-ended, 101.0, Peggy Farnham, USC, OBI:0002001 | extrapolation | 1 | 1.000 | nearest settings |
| H3K23ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K23ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 3 | 1.000 | exact |
| H3K27ac, paired-ended, 101.0, John Stamatoyannopoulos, UW, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27ac, single-ended, 101.0, Michael Snyder, Stanford, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27ac, single-ended, 30.0, Bing Ren, UCSD, OBI:0002001 | in | 2 | 1.000 | exact |
| H3K27ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H3K27ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K27ac, single-ended, 101.0, Bing Ren, UCSD, NTR:0004974 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27ac, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K27ac, single-ended, 50.0, Joseph Costello, UCSF, OBI:0002000 | in | 1 | 1.000 | exact |
| H3K27ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K27ac, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27ac, paired-ended, 150.0, Bing Ren, UCSD, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K27me3, paired-ended, 75.0, Michael Snyder, Stanford, OBI:0002001 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27me3, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H3K27me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 2 | 1.000 | exact |
| H3K27me3, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
| H3K27me3, single-ended, 76.0, Peggy Farnham, USC, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K27me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 3 | 1.000 | exact |
| H3K27me3, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27me3, paired-ended, 75.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27me3, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K36me3, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K36me3, single-ended, 76.0, Joseph Costello, UCSF, OBI:0002049 | in | 1 | 1.000 | exact |
| H3K36me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | nearest settings |
| H3K36me3, single-ended, 36.0, Bradley Bernstein, Broad, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K36me3, single-ended, 100.0, John Stamatoyannopoulos, UW, NTR:0004974 | extrapolation | 1 | 1.000 | nearest settings |
| H3K36me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 2 | 1.000 | exact |
| H3K36me3, paired-ended, 50.0, Bing Ren, UCSD, OBI:0002001 | extrapolation | 1 | 1.000 | nearest settings |
| H3K36me3, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K36me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K36me3, paired-ended, 50.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K36me3, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H3K36me3, paired-ended, 50.0, John Stamatoyannopoulos, UW, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K4ac, paired-ended, 76.0, Joseph Costello, UCSF, OBI:0002001 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K4ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me1, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K4me1, single-ended, 101.0, Peggy Farnham, USC, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K4me1, paired-ended, 76.0, Joseph Costello, UCSF, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me1, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 3 | 1.000 | nearest settings |
| H3K4me1, single-ended, 75.0, Bing Ren, UCSD, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K4me1, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K4me1, paired-ended, 36.0, Bradley Bernstein, Broad, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me1, paired-ended, 150.0, Joseph Costello, UCSF, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 1 | 1.000 | exact |
| H3K4me1, single-ended, 150.0, Michael Snyder, Stanford, OBI:0000703 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me1, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H3K4me1, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me2, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 3 | 1.000 | exact |
| H3K4me2, paired-ended, 75.0, John Stamatoyannopoulos, UW, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me2, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K4me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 4 | 1.000 | exact |
| H3K4me3, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
| H3K4me3, single-ended, 50.0, Bing Ren, UCSD, OBI:0002049 | in | 1 | 1.000 | exact |
| H3K4me3, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H3K4me3, paired-ended, 50.0, Peggy Farnham, USC, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 2 | 1.000 | exact |
| H3K4me3, single-ended, 36.0, Peggy Farnham, USC, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K4me3, paired-ended, 100.0, Bing Ren, UCSD, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H3K79me1, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K79me1, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002049 | in | 1 | 1.000 | nearest settings |
| H3K79me2, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K79me2, paired-ended, 76.0, Bing Ren, UCSD, OBI:0000703 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me1, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 0.000 | exact |
| H3K9me1, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 0.000 | exact |
| H3K9me2, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 0.000 | exact |
| H3K9me2, single-ended, 150.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 0.000 | exact |
| H3K9me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 2 | 1.000 | exact |
| H3K9me3, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 5 | 1.000 | nearest settings |
| H3K9me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K9me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K9me3, paired-ended, 50.0, Joseph Costello, UCSF, OBI:0002001 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 2 | 1.000 | nearest settings |
| H3K9me3, paired-ended, 101.0, Bradley Bernstein, Broad, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me3, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me3, paired-ended, 76.0, Michael Snyder, Stanford, NTR:0004974 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me3, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H4K20me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 1 | 0.000 | exact |
| H4K20me1, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 0.000 | exact |
| H4K5ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H4K5ac, single-ended, 76.0, Bing Ren, UCSD, OBI:0002002 | in | 1 | 1.000 | nearest settings |
| H4K8ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H4K8ac, single-ended, 150.0, John Stamatoyannopoulos, UW, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H4K91ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H4K91ac, single-ended, 150.0, Joseph Costello, UCSF, OBI:0002001 | extrapolation | 1 | 1.000 | nearest settings |
| chipseq-control, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 2 | 1.000 | exact |
| chipseq-control, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | in | 4 | 1.000 | exact |
| chipseq-control, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 2 | 1.000 | exact |
| chipseq-control, single-ended, 76.0, Joseph Costello, UCSF, OBI:0002049 | in | 1 | 1.000 | exact |
| chipseq-control, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 3 | 1.000 | exact |
| chipseq-control, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| chipseq-control, single-ended, 100.0, Bradley Bernstein, Broad, OBI:0002049 | in | 1 | 1.000 | exact |
| chipseq-control, paired-ended, 101.0, Bradley Bernstein, Broad, OBI:0000703 | extrapolation | 1 | 1.000 | nearest settings |

Effects: depth0.50 not testable, depth0.25 not testable, depth0.125 not testable, nodedup not testable, mapq0 not testable, readlen fail, runtype not testable.
Gate detail: failing assays ['DNase-seq', 'H3K27ac', 'H3K27me3', 'H3K36me3', 'H3K4me1', 'H3K4me3', 'H3K9me3', 'chipseq-control']; missing high-weight ['DNase-seq']; short cells 3; failed components ['readlen']; untested components ['depth', 'dedup', 'mapq']; unwired none.
Nearest settings (D27): 0.443 of tracks gated against real tracks at the nearest settings (64 cells; relaxed axes {'depth': 8, 'read length': 49, 'run type': 57}).

Ungated share: 0.045 (88 extrapolation cells)
Calibration: too strict (qc2 too strict, count model calibrated, effects calibrated)
Assays passing: 0 of 8 high-weight; 1 of 27 all
Gate: uncalibrated
