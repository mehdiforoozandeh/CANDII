# QC v2 (set-level rule)

Synthetic `/project/compbio-lab/mfa76/t412/synth/v4_small/tables/synth` against real `/project/compbio-lab/mfa76/t412/data/tables/eic_v1_3_2_c3` (uniform layer, fold of 15 experiments excluded), chromosomes chr21, seed 0, calibration `/project/compbio-lab/mfa76/t412/v6_work/C13s/calibration/qc2_calibration.json` (alpha 0.1). Per assay, the set of synthetic tracks is compared with the set of real training tracks, both thinned to the set depth; a statistic fails when its min-p adjusted p <= alpha.

| assay | high-weight | syn | gated | real | set log2 depth | validity | marginals | correlation | count model | pass |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | no | 6 | 6 | 4 | 24.75 | pass | pass | pass | fail | fail |
| DNase-seq | yes | 10 | 10 | 16 | 24.00 | pass | fail | pass | pass | fail |
| H2AFZ | no | 2 | 2 | 5 | 23.50 | pass | not run | not run | fail | fail |
| H2AK5ac | no | 2 | 2 | 4 | 23.75 | pass | not run | not run | fail | fail |
| H2AK9ac | no | 2 | 2 | 1 | 24.00 | pass | not run | not run | fail | fail |
| H2BK12ac | no | 4 | 4 | 4 | 22.75 | pass | pass | pass | fail | fail |
| H2BK15ac | no | 2 | 2 | 2 | 23.75 | pass | not run | not run | pass | fail |
| H2BK5ac | no | 6 | 6 | 4 | 23.25 | pass | pass | pass | pass | pass |
| H3K14ac | no | 2 | 2 | 4 | 24.75 | pass | not run | not run | pass | fail |
| H3K23ac | no | 2 | 2 | 3 | 23.75 | pass | not run | not run | fail | fail |
| H3K27ac | yes | 16 | 16 | 17 | 23.25 | pass | pass | pass | pass | pass |
| H3K27me3 | yes | 16 | 16 | 10 | 22.25 | pass | fail | pass | fail | fail |
| H3K36me3 | yes | 16 | 16 | 15 | 22.50 | pass | fail | pass | pass | fail |
| H3K4ac | no | 4 | 4 | 5 | 22.75 | pass | pass | pass | pass | pass |
| H3K4me1 | yes | 16 | 16 | 13 | 23.00 | pass | pass | pass | pass | pass |
| H3K4me2 | no | 6 | 6 | 6 | 23.25 | pass | pass | pass | pass | pass |
| H3K4me3 | yes | 16 | 16 | 23 | 22.25 | pass | pass | pass | pass | pass |
| H3K79me1 | no | 2 | 2 | 5 | 22.50 | pass | not run | not run | pass | fail |
| H3K79me2 | no | 2 | 2 | 5 | 24.75 | pass | not run | not run | fail | fail |
| H3K9me1 | no | 2 | 2 | 2 | 24.25 | pass | not run | not run | pass | fail |
| H3K9me2 | no | 2 | 2 | 1 | 23.75 | pass | not run | not run | fail | fail |
| H3K9me3 | yes | 16 | 16 | 13 | 21.50 | pass | fail | pass | pass | fail |
| H4K20me1 | no | 2 | 2 | 2 | 24.25 | pass | not run | not run | fail | fail |
| H4K5ac | no | 2 | 2 | 3 | 24.25 | pass | not run | not run | pass | fail |
| H4K8ac | no | 2 | 2 | 4 | 23.50 | pass | not run | not run | fail | fail |
| H4K91ac | no | 2 | 2 | 4 | 24.00 | pass | not run | not run | pass | fail |
| chipseq-control | yes | 16 | 16 | 35 | 23.00 | pass | fail | pass | pass | fail |

| assay | statistic | n syn | n real | syn median | real median | real 5-95 % | set distance | p | adjusted p | status |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | acf_25bp | 6 | 4 | 0.8599 | 0.5879 | [0.5639, 0.7813] | 0.1924 | 0.143 | 0.462 | pass |
| ATAC-seq | acf_100bp | 6 | 4 | 0.7169 | 0.4895 | [0.4097, 0.5483] | 0.1964 | 0.138 | 0.457 | pass |
| ATAC-seq | acf_1kb | 6 | 4 | 0.3176 | 0.1961 | [0.1473, 0.2541] | 0.0980 | 0.210 | 0.605 | pass |
| ATAC-seq | acf_10kb | 6 | 4 | 0.1048 | 0.0993 | [0.0725, 0.1198] | 0.0187 | 0.957 | 1.000 | pass |
| ATAC-seq | acf_100kb | 6 | 4 | 0.0768 | 0.0707 | [0.0391, 0.0857] | 0.0142 | 0.952 | 1.000 | pass |
| ATAC-seq | top1_share | 6 | 4 | 0.2078 | 0.1155 | [0.0746, 0.1874] | 0.0671 | 0.376 | 0.829 | pass |
| ATAC-seq | gc_slope | 6 | 4 | 6.0377 | 4.4881 | [3.2552, 5.0237] | 2.1969 | 0.310 | 0.738 | pass |
| ATAC-seq | map_slope | 6 | 4 | -0.0854 | 0.0212 | [-0.0489, 0.0664] | 0.1667 | 0.167 | 0.495 | pass |
| ATAC-seq | w1_log1p_cpm_25bp | 6 | 4 | 0.1343 | 0.0473 | [0.0464, 0.0780] | 0.0710 | 0.100 | 0.371 | pass |
| ATAC-seq | w1_log1p_cpm_1kb | 6 | 4 | 0.6176 | 0.1545 | [0.1216, 0.1881] | 0.4330 | 0.067 | 0.257 | pass |
| ATAC-seq | pearson_log1p_cpm_1kb | 6 | 4 | 0.6415 | 0.7359 | [0.7021, 0.7595] | 0.1036 | 0.110 | 0.386 | pass |
| ATAC-seq | zero_frac | 6 | 4 | 0.5558 | 0.3730 | [0.3224, 0.4043] | n/a | n/a | n/a | report |
| ATAC-seq | q50_cpm | 6 | 4 | 0.0000 | 0.4985 | [0.4916, 0.5279] | n/a | n/a | n/a | report |
| ATAC-seq | q90_cpm | 6 | 4 | 1.8569 | 1.4956 | [1.4749, 1.5837] | n/a | n/a | n/a | report |
| ATAC-seq | q99_cpm | 6 | 4 | 7.0947 | 4.1342 | [3.5216, 5.7006] | n/a | n/a | n/a | report |
| ATAC-seq | q999_cpm | 6 | 4 | 26.8730 | 14.7201 | [8.0198, 25.8569] | n/a | n/a | n/a | report |
| DNase-seq | acf_25bp | 10 | 16 | 0.8314 | 0.5982 | [0.3978, 0.7230] | 0.1801 | 0.007 | 0.037 | fail |
| DNase-seq | acf_100bp | 10 | 16 | 0.6554 | 0.4835 | [0.3307, 0.5925] | 0.1402 | 0.020 | 0.099 | fail |
| DNase-seq | acf_1kb | 10 | 16 | 0.3071 | 0.1621 | [0.1064, 0.3056] | 0.0893 | 0.027 | 0.129 | pass |
| DNase-seq | acf_10kb | 10 | 16 | 0.1681 | 0.0743 | [0.0474, 0.1806] | 0.0500 | 0.030 | 0.142 | pass |
| DNase-seq | acf_100kb | 10 | 16 | 0.1365 | 0.0480 | [0.0282, 0.1236] | 0.0511 | 0.005 | 0.030 | fail |
| DNase-seq | top1_share | 10 | 16 | 0.2317 | 0.2079 | [0.1083, 0.3238] | 0.0228 | 0.818 | 1.000 | pass |
| DNase-seq | gc_slope | 10 | 16 | 9.9759 | 3.7705 | [1.0419, 5.8894] | 5.1767 | 0.000 | 0.004 | fail |
| DNase-seq | map_slope | 10 | 16 | -0.7309 | -0.7072 | [-0.8379, -0.5621] | 0.0395 | 0.420 | 0.942 | pass |
| DNase-seq | w1_log1p_cpm_25bp | 10 | 16 | 0.0759 | 0.0687 | [0.0431, 0.1150] | 0.0222 | 0.096 | 0.391 | pass |
| DNase-seq | w1_log1p_cpm_1kb | 10 | 16 | 0.4190 | 0.2207 | [0.1619, 0.3175] | 0.3611 | 0.000 | 0.004 | fail |
| DNase-seq | pearson_log1p_cpm_1kb | 10 | 16 | 0.5939 | 0.6431 | [0.5778, 0.7039] | 0.0465 | 0.030 | 0.141 | pass |
| DNase-seq | zero_frac | 10 | 16 | 0.6099 | 0.5494 | [0.4998, 0.6556] | n/a | n/a | n/a | report |
| DNase-seq | q50_cpm | 10 | 16 | 0.0000 | 0.0000 | [0.0000, 0.2095] | n/a | n/a | n/a | report |
| DNase-seq | q90_cpm | 10 | 16 | 1.7534 | 1.6785 | [1.5969, 1.9243] | n/a | n/a | n/a | report |
| DNase-seq | q99_cpm | 10 | 16 | 6.9268 | 6.3994 | [4.2518, 9.1566] | n/a | n/a | n/a | report |
| DNase-seq | q999_cpm | 10 | 16 | 32.3168 | 29.5149 | [12.5458, 51.0857] | n/a | n/a | n/a | report |
| H2AFZ | acf_25bp | 2 | 5 | 0.9025 | 0.5117 | [0.4304, 0.7240] | n/a | n/a | n/a | not run |
| H2AFZ | acf_100bp | 2 | 5 | 0.7062 | 0.4488 | [0.2825, 0.5278] | n/a | n/a | n/a | not run |
| H2AFZ | acf_1kb | 2 | 5 | 0.2929 | 0.2072 | [0.0919, 0.2960] | n/a | n/a | n/a | not run |
| H2AFZ | acf_10kb | 2 | 5 | 0.1097 | 0.1075 | [0.0573, 0.1902] | n/a | n/a | n/a | not run |
| H2AFZ | acf_100kb | 2 | 5 | 0.0722 | 0.0638 | [0.0352, 0.1320] | n/a | n/a | n/a | not run |
| H2AFZ | top1_share | 2 | 5 | 0.2670 | 0.1402 | [0.0961, 0.1810] | n/a | n/a | n/a | not run |
| H2AFZ | gc_slope | 2 | 5 | 12.0556 | 3.1351 | [0.6076, 16.6364] | n/a | n/a | n/a | not run |
| H2AFZ | map_slope | 2 | 5 | -0.7244 | -0.8775 | [-0.9340, -0.6497] | n/a | n/a | n/a | not run |
| H2AFZ | w1_log1p_cpm_25bp | 2 | 5 | 0.1312 | 0.1046 | [0.0836, 0.1566] | n/a | n/a | n/a | not run |
| H2AFZ | w1_log1p_cpm_1kb | 2 | 5 | 0.8903 | 0.2923 | [0.2396, 0.5900] | n/a | n/a | n/a | not run |
| H2AFZ | pearson_log1p_cpm_1kb | 2 | 5 | 0.5027 | 0.5715 | [0.3696, 0.5911] | n/a | n/a | n/a | not run |
| H2AFZ | zero_frac | 2 | 5 | 0.7055 | 0.6378 | [0.4908, 0.7063] | n/a | n/a | n/a | report |
| H2AFZ | q50_cpm | 2 | 5 | 0.0000 | 0.0000 | [0.0000, 0.5802] | n/a | n/a | n/a | report |
| H2AFZ | q90_cpm | 2 | 5 | 1.6542 | 2.1864 | [1.5756, 2.8212] | n/a | n/a | n/a | report |
| H2AFZ | q99_cpm | 2 | 5 | 8.8455 | 5.4660 | [5.1331, 8.0707] | n/a | n/a | n/a | report |
| H2AFZ | q999_cpm | 2 | 5 | 36.6655 | 15.7131 | [9.9656, 21.1528] | n/a | n/a | n/a | report |
| H2AK5ac | acf_25bp | 2 | 4 | 0.9655 | 0.6356 | [0.4901, 0.7541] | n/a | n/a | n/a | not run |
| H2AK5ac | acf_100bp | 2 | 4 | 0.8448 | 0.5338 | [0.3907, 0.5793] | n/a | n/a | n/a | not run |
| H2AK5ac | acf_1kb | 2 | 4 | 0.5046 | 0.2966 | [0.2400, 0.4222] | n/a | n/a | n/a | not run |
| H2AK5ac | acf_10kb | 2 | 4 | 0.3400 | 0.2236 | [0.1893, 0.3171] | n/a | n/a | n/a | not run |
| H2AK5ac | acf_100kb | 2 | 4 | 0.2552 | 0.1657 | [0.1302, 0.2137] | n/a | n/a | n/a | not run |
| H2AK5ac | top1_share | 2 | 4 | 0.1945 | 0.1132 | [0.0756, 0.1914] | n/a | n/a | n/a | not run |
| H2AK5ac | gc_slope | 2 | 4 | 21.5463 | 11.3258 | [9.2090, 18.6071] | n/a | n/a | n/a | not run |
| H2AK5ac | map_slope | 2 | 4 | -0.6331 | -0.8048 | [-1.0858, -0.6196] | n/a | n/a | n/a | not run |
| H2AK5ac | w1_log1p_cpm_25bp | 2 | 4 | 0.0846 | 0.1112 | [0.0895, 0.1397] | n/a | n/a | n/a | not run |
| H2AK5ac | w1_log1p_cpm_1kb | 2 | 4 | 0.8533 | 0.3898 | [0.3646, 0.8476] | n/a | n/a | n/a | not run |
| H2AK5ac | pearson_log1p_cpm_1kb | 2 | 4 | 0.7337 | 0.7819 | [0.6604, 0.7945] | n/a | n/a | n/a | not run |
| H2AK5ac | zero_frac | 2 | 4 | 0.6565 | 0.6646 | [0.5141, 0.7409] | n/a | n/a | n/a | report |
| H2AK5ac | q50_cpm | 2 | 4 | 0.0000 | 0.0000 | [0.0000, 0.5615] | n/a | n/a | n/a | report |
| H2AK5ac | q90_cpm | 2 | 4 | 2.1629 | 2.3535 | [2.0248, 2.4446] | n/a | n/a | n/a | report |
| H2AK5ac | q99_cpm | 2 | 4 | 9.0293 | 6.4507 | [4.2836, 9.3359] | n/a | n/a | n/a | report |
| H2AK5ac | q999_cpm | 2 | 4 | 21.1869 | 11.1150 | [6.5169, 20.5805] | n/a | n/a | n/a | report |
| H2AK9ac | acf_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2AK9ac | acf_100bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2AK9ac | acf_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2AK9ac | acf_10kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2AK9ac | acf_100kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2AK9ac | top1_share | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2AK9ac | gc_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2AK9ac | map_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2AK9ac | w1_log1p_cpm_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2AK9ac | w1_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2AK9ac | pearson_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2AK9ac | zero_frac | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H2AK9ac | q50_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H2AK9ac | q90_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H2AK9ac | q99_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H2AK9ac | q999_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H2BK12ac | acf_25bp | 4 | 4 | 0.8545 | 0.4475 | [0.3508, 0.5345] | 0.3635 | 0.029 | 0.143 | pass |
| H2BK12ac | acf_100bp | 4 | 4 | 0.7154 | 0.3427 | [0.2247, 0.3758] | 0.3490 | 0.029 | 0.143 | pass |
| H2BK12ac | acf_1kb | 4 | 4 | 0.3732 | 0.1752 | [0.1029, 0.2233] | 0.1861 | 0.086 | 0.343 | pass |
| H2BK12ac | acf_10kb | 4 | 4 | 0.2441 | 0.1180 | [0.0754, 0.1619] | 0.1113 | 0.086 | 0.343 | pass |
| H2BK12ac | acf_100kb | 4 | 4 | 0.1826 | 0.0780 | [0.0538, 0.1125] | 0.0919 | 0.057 | 0.214 | pass |
| H2BK12ac | top1_share | 4 | 4 | 0.2459 | 0.1387 | [0.1066, 0.1819] | 0.1216 | 0.057 | 0.214 | pass |
| H2BK12ac | gc_slope | 4 | 4 | 23.9079 | 16.3666 | [9.2330, 21.3055] | 6.8672 | 0.200 | 0.643 | pass |
| H2BK12ac | map_slope | 4 | 4 | -0.6936 | -0.8353 | [-0.8745, -0.7760] | 0.1533 | 0.029 | 0.143 | pass |
| H2BK12ac | w1_log1p_cpm_25bp | 4 | 4 | 0.0865 | 0.0744 | [0.0560, 0.1314] | 0.0131 | 0.929 | 1.000 | pass |
| H2BK12ac | w1_log1p_cpm_1kb | 4 | 4 | 0.8368 | 0.5014 | [0.4990, 0.5630] | 0.3684 | 0.157 | 0.514 | pass |
| H2BK12ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.6760 | 0.7171 | [0.6898, 0.7258] | 0.0332 | 0.600 | 1.000 | pass |
| H2BK12ac | zero_frac | 4 | 4 | 0.7682 | 0.7882 | [0.7177, 0.8187] | n/a | n/a | n/a | report |
| H2BK12ac | q50_cpm | 4 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H2BK12ac | q90_cpm | 4 | 4 | 2.2869 | 2.4186 | [1.8076, 2.5641] | n/a | n/a | n/a | report |
| H2BK12ac | q99_cpm | 4 | 4 | 10.8058 | 8.4349 | [5.4773, 10.1836] | n/a | n/a | n/a | report |
| H2BK12ac | q999_cpm | 4 | 4 | 28.4414 | 13.3841 | [9.9692, 17.8213] | n/a | n/a | n/a | report |
| H2BK15ac | acf_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK15ac | acf_100bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK15ac | acf_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK15ac | acf_10kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK15ac | acf_100kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK15ac | top1_share | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK15ac | gc_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK15ac | map_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK15ac | w1_log1p_cpm_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK15ac | w1_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK15ac | pearson_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK15ac | zero_frac | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H2BK15ac | q50_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H2BK15ac | q90_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H2BK15ac | q99_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H2BK15ac | q999_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H2BK5ac | acf_25bp | 6 | 4 | 0.6250 | 0.5591 | [0.3958, 0.6869] | 0.1373 | 0.586 | 0.995 | pass |
| H2BK5ac | acf_100bp | 6 | 4 | 0.4393 | 0.4655 | [0.2264, 0.6055] | 0.1099 | 0.752 | 1.000 | pass |
| H2BK5ac | acf_1kb | 6 | 4 | 0.2137 | 0.2298 | [0.0908, 0.3588] | 0.0547 | 0.871 | 1.000 | pass |
| H2BK5ac | acf_10kb | 6 | 4 | 0.1429 | 0.1610 | [0.0594, 0.2038] | 0.0420 | 0.786 | 1.000 | pass |
| H2BK5ac | acf_100kb | 6 | 4 | 0.1116 | 0.1008 | [0.0388, 0.1579] | 0.0318 | 0.838 | 1.000 | pass |
| H2BK5ac | top1_share | 6 | 4 | 0.1290 | 0.0954 | [0.0777, 0.2293] | 0.0350 | 0.571 | 0.990 | pass |
| H2BK5ac | gc_slope | 6 | 4 | 9.8147 | 6.6407 | [4.0734, 10.5676] | 4.5271 | 0.295 | 0.862 | pass |
| H2BK5ac | map_slope | 6 | 4 | -0.7177 | -0.7585 | [-0.7795, -0.5636] | 0.0673 | 0.581 | 0.990 | pass |
| H2BK5ac | w1_log1p_cpm_25bp | 6 | 4 | 0.1151 | 0.1403 | [0.1333, 0.1676] | 0.0316 | 0.138 | 0.610 | pass |
| H2BK5ac | w1_log1p_cpm_1kb | 6 | 4 | 0.4654 | 0.4283 | [0.2630, 0.5600] | 0.1431 | 0.729 | 1.000 | pass |
| H2BK5ac | pearson_log1p_cpm_1kb | 6 | 4 | 0.6069 | 0.5888 | [0.5172, 0.6369] | 0.0469 | 0.657 | 1.000 | pass |
| H2BK5ac | zero_frac | 6 | 4 | 0.6525 | 0.6508 | [0.5507, 0.7576] | n/a | n/a | n/a | report |
| H2BK5ac | q50_cpm | 6 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H2BK5ac | q90_cpm | 6 | 4 | 2.3913 | 1.9746 | [1.5752, 2.2972] | n/a | n/a | n/a | report |
| H2BK5ac | q99_cpm | 6 | 4 | 6.3926 | 5.3744 | [4.7231, 10.0115] | n/a | n/a | n/a | report |
| H2BK5ac | q999_cpm | 6 | 4 | 13.4107 | 8.7742 | [7.2160, 26.2557] | n/a | n/a | n/a | report |
| H3K14ac | acf_25bp | 2 | 4 | 0.8048 | 0.8474 | [0.8303, 0.9038] | n/a | n/a | n/a | not run |
| H3K14ac | acf_100bp | 2 | 4 | 0.6280 | 0.6339 | [0.6034, 0.6760] | n/a | n/a | n/a | not run |
| H3K14ac | acf_1kb | 2 | 4 | 0.3491 | 0.3356 | [0.2841, 0.4596] | n/a | n/a | n/a | not run |
| H3K14ac | acf_10kb | 2 | 4 | 0.2406 | 0.2384 | [0.1957, 0.3429] | n/a | n/a | n/a | not run |
| H3K14ac | acf_100kb | 2 | 4 | 0.1918 | 0.1866 | [0.1515, 0.2506] | n/a | n/a | n/a | not run |
| H3K14ac | top1_share | 2 | 4 | 0.2101 | 0.1257 | [0.0938, 0.1552] | n/a | n/a | n/a | not run |
| H3K14ac | gc_slope | 2 | 4 | 15.5389 | 15.9545 | [7.8515, 22.1685] | n/a | n/a | n/a | not run |
| H3K14ac | map_slope | 2 | 4 | -0.6338 | -0.8602 | [-0.9854, -0.7881] | n/a | n/a | n/a | not run |
| H3K14ac | w1_log1p_cpm_25bp | 2 | 4 | 0.0756 | 0.0554 | [0.0460, 0.0931] | n/a | n/a | n/a | not run |
| H3K14ac | w1_log1p_cpm_1kb | 2 | 4 | 0.3485 | 0.2187 | [0.1900, 0.3258] | n/a | n/a | n/a | not run |
| H3K14ac | pearson_log1p_cpm_1kb | 2 | 4 | 0.7809 | 0.7789 | [0.6128, 0.8083] | n/a | n/a | n/a | not run |
| H3K14ac | zero_frac | 2 | 4 | 0.6211 | 0.5820 | [0.4863, 0.5989] | n/a | n/a | n/a | report |
| H3K14ac | q50_cpm | 2 | 4 | 0.0000 | 0.0000 | [0.0000, 0.4689] | n/a | n/a | n/a | report |
| H3K14ac | q90_cpm | 2 | 4 | 1.6043 | 2.1871 | [1.9849, 2.4306] | n/a | n/a | n/a | report |
| H3K14ac | q99_cpm | 2 | 4 | 8.2228 | 6.3393 | [4.6772, 7.6143] | n/a | n/a | n/a | report |
| H3K14ac | q999_cpm | 2 | 4 | 26.8762 | 13.1450 | [9.6380, 16.6601] | n/a | n/a | n/a | report |
| H3K23ac | acf_25bp | 2 | 3 | 0.9784 | 0.6589 | [0.6518, 0.7144] | n/a | n/a | n/a | not run |
| H3K23ac | acf_100bp | 2 | 3 | 0.8846 | 0.5016 | [0.4206, 0.5229] | n/a | n/a | n/a | not run |
| H3K23ac | acf_1kb | 2 | 3 | 0.4924 | 0.2471 | [0.2038, 0.3402] | n/a | n/a | n/a | not run |
| H3K23ac | acf_10kb | 2 | 3 | 0.3192 | 0.1865 | [0.1557, 0.2540] | n/a | n/a | n/a | not run |
| H3K23ac | acf_100kb | 2 | 3 | 0.2668 | 0.1542 | [0.1263, 0.1872] | n/a | n/a | n/a | not run |
| H3K23ac | top1_share | 2 | 3 | 0.2363 | 0.1081 | [0.0854, 0.1523] | n/a | n/a | n/a | not run |
| H3K23ac | gc_slope | 2 | 3 | 21.5873 | 15.2051 | [7.3089, 20.0881] | n/a | n/a | n/a | not run |
| H3K23ac | map_slope | 2 | 3 | -0.6056 | -0.8830 | [-1.1866, -0.5898] | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_25bp | 2 | 3 | 0.1163 | 0.0745 | [0.0744, 0.1208] | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_1kb | 2 | 3 | 0.7619 | 0.3383 | [0.2495, 0.3629] | n/a | n/a | n/a | not run |
| H3K23ac | pearson_log1p_cpm_1kb | 2 | 3 | 0.7746 | 0.6831 | [0.5502, 0.6993] | n/a | n/a | n/a | not run |
| H3K23ac | zero_frac | 2 | 3 | 0.5888 | 0.7028 | [0.5945, 0.7057] | n/a | n/a | n/a | report |
| H3K23ac | q50_cpm | 2 | 3 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K23ac | q90_cpm | 2 | 3 | 1.8427 | 2.5785 | [2.5721, 2.7187] | n/a | n/a | n/a | report |
| H3K23ac | q99_cpm | 2 | 3 | 9.2750 | 6.8356 | [5.3120, 7.6456] | n/a | n/a | n/a | report |
| H3K23ac | q999_cpm | 2 | 3 | 30.3723 | 9.5698 | [7.8997, 16.0414] | n/a | n/a | n/a | report |
| H3K27ac | acf_25bp | 16 | 17 | 0.5323 | 0.5158 | [0.2820, 0.7454] | 0.0628 | 0.475 | 0.987 | pass |
| H3K27ac | acf_100bp | 16 | 17 | 0.3722 | 0.4263 | [0.2415, 0.6848] | 0.0572 | 0.586 | 0.999 | pass |
| H3K27ac | acf_1kb | 16 | 17 | 0.1222 | 0.1854 | [0.1106, 0.4810] | 0.0577 | 0.306 | 0.899 | pass |
| H3K27ac | acf_10kb | 16 | 17 | 0.0721 | 0.1032 | [0.0580, 0.1940] | 0.0222 | 0.317 | 0.910 | pass |
| H3K27ac | acf_100kb | 16 | 17 | 0.0547 | 0.0720 | [0.0312, 0.1016] | 0.0128 | 0.475 | 0.987 | pass |
| H3K27ac | top1_share | 16 | 17 | 0.1149 | 0.1813 | [0.0819, 0.4857] | 0.0498 | 0.434 | 0.975 | pass |
| H3K27ac | gc_slope | 16 | 17 | 5.7915 | 5.4098 | [0.1607, 10.3507] | 1.7476 | 0.343 | 0.931 | pass |
| H3K27ac | map_slope | 16 | 17 | -0.7388 | -0.7054 | [-0.9328, -0.5170] | 0.0396 | 0.705 | 1.000 | pass |
| H3K27ac | w1_log1p_cpm_25bp | 16 | 17 | 0.1271 | 0.1420 | [0.1107, 0.1890] | 0.0100 | 0.655 | 1.000 | pass |
| H3K27ac | w1_log1p_cpm_1kb | 16 | 17 | 0.3441 | 0.4121 | [0.2931, 1.0507] | 0.0871 | 0.753 | 1.000 | pass |
| H3K27ac | pearson_log1p_cpm_1kb | 16 | 17 | 0.5025 | 0.5020 | [0.4006, 0.5678] | 0.0172 | 0.881 | 1.000 | pass |
| H3K27ac | zero_frac | 16 | 17 | 0.7046 | 0.6375 | [0.4890, 0.8134] | n/a | n/a | n/a | report |
| H3K27ac | q50_cpm | 16 | 17 | 0.0000 | 0.0000 | [0.0000, 0.8625] | n/a | n/a | n/a | report |
| H3K27ac | q90_cpm | 16 | 17 | 2.1665 | 1.7041 | [1.1834, 2.2217] | n/a | n/a | n/a | report |
| H3K27ac | q99_cpm | 16 | 17 | 5.9707 | 6.5361 | [4.0758, 11.4513] | n/a | n/a | n/a | report |
| H3K27ac | q999_cpm | 16 | 17 | 12.8332 | 23.1347 | [8.4745, 70.0376] | n/a | n/a | n/a | report |
| H3K27me3 | acf_25bp | 16 | 10 | 0.5675 | 0.2411 | [0.1592, 0.5266] | 0.2606 | 0.008 | 0.041 | fail |
| H3K27me3 | acf_100bp | 16 | 10 | 0.4054 | 0.1724 | [0.0943, 0.4658] | 0.2229 | 0.016 | 0.081 | fail |
| H3K27me3 | acf_1kb | 16 | 10 | 0.2127 | 0.0950 | [0.0366, 0.3220] | 0.1001 | 0.135 | 0.533 | pass |
| H3K27me3 | acf_10kb | 16 | 10 | 0.1458 | 0.0644 | [0.0253, 0.2392] | 0.0616 | 0.171 | 0.633 | pass |
| H3K27me3 | acf_100kb | 16 | 10 | 0.0938 | 0.0387 | [0.0138, 0.1503] | 0.0403 | 0.146 | 0.569 | pass |
| H3K27me3 | top1_share | 16 | 10 | 0.1552 | 0.1306 | [0.0905, 0.2085] | 0.0226 | 0.393 | 0.932 | pass |
| H3K27me3 | gc_slope | 16 | 10 | 9.4760 | 7.6518 | [1.0515, 12.1324] | 2.9974 | 0.136 | 0.536 | pass |
| H3K27me3 | map_slope | 16 | 10 | -0.7158 | -0.7158 | [-1.0972, -0.5679] | 0.0733 | 0.485 | 0.970 | pass |
| H3K27me3 | w1_log1p_cpm_25bp | 16 | 10 | 0.0781 | 0.0648 | [0.0455, 0.1799] | 0.0192 | 0.199 | 0.698 | pass |
| H3K27me3 | w1_log1p_cpm_1kb | 16 | 10 | 0.5882 | 0.1609 | [0.1408, 0.8521] | 0.3305 | 0.026 | 0.127 | pass |
| H3K27me3 | pearson_log1p_cpm_1kb | 16 | 10 | 0.5246 | 0.5340 | [0.4566, 0.6105] | 0.0264 | 0.644 | 0.999 | pass |
| H3K27me3 | zero_frac | 16 | 10 | 0.7924 | 0.8151 | [0.6906, 0.8476] | n/a | n/a | n/a | report |
| H3K27me3 | q50_cpm | 16 | 10 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K27me3 | q90_cpm | 16 | 10 | 2.5678 | 3.0247 | [1.7670, 4.0937] | n/a | n/a | n/a | report |
| H3K27me3 | q99_cpm | 16 | 10 | 7.7352 | 6.2535 | [4.3281, 9.9687] | n/a | n/a | n/a | report |
| H3K27me3 | q999_cpm | 16 | 10 | 16.0859 | 13.0738 | [8.6561, 24.9681] | n/a | n/a | n/a | report |
| H3K36me3 | acf_25bp | 16 | 15 | 0.5570 | 0.4081 | [0.1835, 0.5832] | 0.1271 | 0.085 | 0.380 | pass |
| H3K36me3 | acf_100bp | 16 | 15 | 0.4091 | 0.2878 | [0.1462, 0.5190] | 0.0970 | 0.146 | 0.568 | pass |
| H3K36me3 | acf_1kb | 16 | 15 | 0.2573 | 0.1759 | [0.0677, 0.4202] | 0.0647 | 0.364 | 0.920 | pass |
| H3K36me3 | acf_10kb | 16 | 15 | 0.1836 | 0.1335 | [0.0527, 0.3234] | 0.0389 | 0.528 | 0.984 | pass |
| H3K36me3 | acf_100kb | 16 | 15 | 0.0871 | 0.0711 | [0.0268, 0.1474] | 0.0189 | 0.478 | 0.973 | pass |
| H3K36me3 | top1_share | 16 | 15 | 0.1604 | 0.1350 | [0.0802, 0.2149] | 0.0147 | 0.684 | 1.000 | pass |
| H3K36me3 | gc_slope | 16 | 15 | 5.5051 | 6.8373 | [-0.6266, 10.6042] | 0.9976 | 0.886 | 1.000 | pass |
| H3K36me3 | map_slope | 16 | 15 | -0.7661 | -0.7650 | [-1.0495, -0.6008] | 0.0515 | 0.429 | 0.955 | pass |
| H3K36me3 | w1_log1p_cpm_25bp | 16 | 15 | 0.0909 | 0.0872 | [0.0704, 0.1867] | 0.0123 | 0.619 | 0.999 | pass |
| H3K36me3 | w1_log1p_cpm_1kb | 16 | 15 | 0.5193 | 0.3404 | [0.2527, 0.7441] | 0.2326 | 0.016 | 0.089 | fail |
| H3K36me3 | pearson_log1p_cpm_1kb | 16 | 15 | 0.5119 | 0.5563 | [0.4381, 0.6063] | 0.0455 | 0.077 | 0.354 | pass |
| H3K36me3 | zero_frac | 16 | 15 | 0.7998 | 0.7813 | [0.6479, 0.8435] | n/a | n/a | n/a | report |
| H3K36me3 | q50_cpm | 16 | 15 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K36me3 | q90_cpm | 16 | 15 | 2.3057 | 2.3547 | [1.6724, 3.4454] | n/a | n/a | n/a | report |
| H3K36me3 | q99_cpm | 16 | 15 | 8.6441 | 7.2961 | [4.6378, 11.1665] | n/a | n/a | n/a | report |
| H3K36me3 | q999_cpm | 16 | 15 | 15.5971 | 14.1283 | [7.3073, 20.7832] | n/a | n/a | n/a | report |
| H3K4ac | acf_25bp | 4 | 5 | 0.6202 | 0.4713 | [0.3208, 0.5908] | 0.1730 | 0.373 | 0.944 | pass |
| H3K4ac | acf_100bp | 4 | 5 | 0.4581 | 0.3516 | [0.2458, 0.4805] | 0.1367 | 0.452 | 0.952 | pass |
| H3K4ac | acf_1kb | 4 | 5 | 0.2391 | 0.1660 | [0.1025, 0.3527] | 0.0742 | 0.643 | 0.992 | pass |
| H3K4ac | acf_10kb | 4 | 5 | 0.1569 | 0.1246 | [0.0768, 0.2219] | 0.0472 | 0.587 | 0.992 | pass |
| H3K4ac | acf_100kb | 4 | 5 | 0.1203 | 0.0880 | [0.0594, 0.1332] | 0.0467 | 0.286 | 0.881 | pass |
| H3K4ac | top1_share | 4 | 5 | 0.1369 | 0.1299 | [0.0798, 0.2425] | 0.0197 | 1.000 | 1.000 | pass |
| H3K4ac | gc_slope | 4 | 5 | 12.9788 | 10.6355 | [8.2675, 17.1672] | 3.6532 | 0.635 | 0.992 | pass |
| H3K4ac | map_slope | 4 | 5 | -0.6972 | -0.7336 | [-1.0982, -0.6620] | 0.1131 | 0.770 | 1.000 | pass |
| H3K4ac | w1_log1p_cpm_25bp | 4 | 5 | 0.1197 | 0.1344 | [0.0938, 0.1864] | 0.0222 | 0.667 | 0.992 | pass |
| H3K4ac | w1_log1p_cpm_1kb | 4 | 5 | 0.5312 | 0.4332 | [0.3824, 0.8794] | 0.1409 | 0.675 | 0.992 | pass |
| H3K4ac | pearson_log1p_cpm_1kb | 4 | 5 | 0.6811 | 0.7290 | [0.5501, 0.7384] | 0.0568 | 0.476 | 0.968 | pass |
| H3K4ac | zero_frac | 4 | 5 | 0.7039 | 0.7760 | [0.6176, 0.8312] | n/a | n/a | n/a | report |
| H3K4ac | q50_cpm | 4 | 5 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4ac | q90_cpm | 4 | 5 | 1.7336 | 2.2737 | [1.9873, 2.3622] | n/a | n/a | n/a | report |
| H3K4ac | q99_cpm | 4 | 5 | 7.2822 | 6.8210 | [4.7859, 10.8675] | n/a | n/a | n/a | report |
| H3K4ac | q999_cpm | 4 | 5 | 13.9744 | 13.6419 | [6.9872, 27.8782] | n/a | n/a | n/a | report |
| H3K4me1 | acf_25bp | 16 | 13 | 0.5999 | 0.5221 | [0.2062, 0.7075] | 0.0936 | 0.374 | 0.941 | pass |
| H3K4me1 | acf_100bp | 16 | 13 | 0.4595 | 0.3745 | [0.1705, 0.6544] | 0.0680 | 0.618 | 0.998 | pass |
| H3K4me1 | acf_1kb | 16 | 13 | 0.2076 | 0.2144 | [0.0814, 0.4510] | 0.0474 | 0.680 | 1.000 | pass |
| H3K4me1 | acf_10kb | 16 | 13 | 0.1270 | 0.1102 | [0.0507, 0.2483] | 0.0208 | 0.830 | 1.000 | pass |
| H3K4me1 | acf_100kb | 16 | 13 | 0.0857 | 0.0687 | [0.0215, 0.1667] | 0.0161 | 0.784 | 1.000 | pass |
| H3K4me1 | top1_share | 16 | 13 | 0.1048 | 0.1524 | [0.0650, 0.3228] | 0.0436 | 0.159 | 0.627 | pass |
| H3K4me1 | gc_slope | 16 | 13 | 5.4793 | 4.9159 | [-1.0937, 12.5227] | 0.8431 | 0.954 | 1.000 | pass |
| H3K4me1 | map_slope | 16 | 13 | -0.7464 | -0.7655 | [-1.0206, -0.5195] | 0.0662 | 0.361 | 0.935 | pass |
| H3K4me1 | w1_log1p_cpm_25bp | 16 | 13 | 0.1019 | 0.0984 | [0.0752, 0.2205] | 0.0146 | 0.600 | 0.997 | pass |
| H3K4me1 | w1_log1p_cpm_1kb | 16 | 13 | 0.5302 | 0.4502 | [0.3754, 0.8002] | 0.1103 | 0.497 | 0.986 | pass |
| H3K4me1 | pearson_log1p_cpm_1kb | 16 | 13 | 0.5219 | 0.4577 | [0.4124, 0.5182] | 0.0538 | 0.134 | 0.565 | pass |
| H3K4me1 | zero_frac | 16 | 13 | 0.7257 | 0.7435 | [0.5474, 0.7999] | n/a | n/a | n/a | report |
| H3K4me1 | q50_cpm | 16 | 13 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me1 | q90_cpm | 16 | 13 | 2.1189 | 2.1022 | [1.2859, 2.6617] | n/a | n/a | n/a | report |
| H3K4me1 | q99_cpm | 16 | 13 | 6.3773 | 8.4090 | [3.3797, 13.7925] | n/a | n/a | n/a | report |
| H3K4me1 | q999_cpm | 16 | 13 | 9.8918 | 14.9863 | [5.6329, 36.4028] | n/a | n/a | n/a | report |
| H3K4me2 | acf_25bp | 6 | 6 | 0.5567 | 0.7597 | [0.4433, 0.8374] | 0.1418 | 0.279 | 0.832 | pass |
| H3K4me2 | acf_100bp | 6 | 6 | 0.3956 | 0.6612 | [0.3308, 0.7941] | 0.1808 | 0.234 | 0.759 | pass |
| H3K4me2 | acf_1kb | 6 | 6 | 0.2008 | 0.3839 | [0.1654, 0.5053] | 0.1241 | 0.312 | 0.860 | pass |
| H3K4me2 | acf_10kb | 6 | 6 | 0.0833 | 0.1225 | [0.0655, 0.1442] | 0.0326 | 0.171 | 0.629 | pass |
| H3K4me2 | acf_100kb | 6 | 6 | 0.0660 | 0.0717 | [0.0429, 0.0901] | 0.0083 | 1.000 | 1.000 | pass |
| H3K4me2 | top1_share | 6 | 6 | 0.2001 | 0.3702 | [0.1913, 0.4937] | 0.1382 | 0.268 | 0.820 | pass |
| H3K4me2 | gc_slope | 6 | 6 | 8.1284 | 7.5937 | [4.7648, 8.0377] | 3.5437 | 0.351 | 0.892 | pass |
| H3K4me2 | map_slope | 6 | 6 | -0.7150 | -0.7203 | [-0.9869, -0.4513] | 0.0931 | 0.584 | 0.994 | pass |
| H3K4me2 | w1_log1p_cpm_25bp | 6 | 6 | 0.1206 | 0.1027 | [0.0773, 0.1427] | 0.0180 | 0.727 | 0.999 | pass |
| H3K4me2 | w1_log1p_cpm_1kb | 6 | 6 | 0.8806 | 0.3953 | [0.3390, 0.7696] | 0.4271 | 0.105 | 0.453 | pass |
| H3K4me2 | pearson_log1p_cpm_1kb | 6 | 6 | 0.5138 | 0.4512 | [0.4367, 0.4725] | 0.0686 | 0.152 | 0.583 | pass |
| H3K4me2 | zero_frac | 6 | 6 | 0.7185 | 0.7445 | [0.6451, 0.8398] | n/a | n/a | n/a | report |
| H3K4me2 | q50_cpm | 6 | 6 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me2 | q90_cpm | 6 | 6 | 1.6861 | 1.2036 | [1.1119, 1.8928] | n/a | n/a | n/a | report |
| H3K4me2 | q99_cpm | 6 | 6 | 7.4044 | 13.2395 | [7.3843, 15.5534] | n/a | n/a | n/a | report |
| H3K4me2 | q999_cpm | 6 | 6 | 26.0905 | 43.7614 | [22.4687, 61.6077] | n/a | n/a | n/a | report |
| H3K4me3 | acf_25bp | 16 | 23 | 0.3702 | 0.3866 | [0.1768, 0.6458] | 0.1324 | 0.109 | 0.470 | pass |
| H3K4me3 | acf_100bp | 16 | 23 | 0.2919 | 0.3008 | [0.1356, 0.5698] | 0.1275 | 0.134 | 0.535 | pass |
| H3K4me3 | acf_1kb | 16 | 23 | 0.1106 | 0.1490 | [0.0364, 0.3318] | 0.0890 | 0.111 | 0.475 | pass |
| H3K4me3 | acf_10kb | 16 | 23 | 0.0317 | 0.0243 | [0.0138, 0.0497] | 0.0050 | 0.344 | 0.898 | pass |
| H3K4me3 | acf_100kb | 16 | 23 | 0.0350 | 0.0211 | [0.0069, 0.0419] | 0.0085 | 0.038 | 0.194 | pass |
| H3K4me3 | top1_share | 16 | 23 | 0.2335 | 0.3356 | [0.1050, 0.7583] | 0.0922 | 0.416 | 0.945 | pass |
| H3K4me3 | gc_slope | 16 | 23 | 8.1646 | 6.7311 | [0.1338, 12.3197] | 2.7934 | 0.112 | 0.480 | pass |
| H3K4me3 | map_slope | 16 | 23 | -0.6812 | -0.5792 | [-0.9335, -0.4161] | 0.0572 | 0.383 | 0.927 | pass |
| H3K4me3 | w1_log1p_cpm_25bp | 16 | 23 | 0.1421 | 0.1482 | [0.1019, 0.1860] | 0.0092 | 0.817 | 1.000 | pass |
| H3K4me3 | w1_log1p_cpm_1kb | 16 | 23 | 0.4878 | 0.5851 | [0.4224, 1.3196] | 0.3837 | 0.056 | 0.270 | pass |
| H3K4me3 | pearson_log1p_cpm_1kb | 16 | 23 | 0.3875 | 0.3994 | [0.3168, 0.4727] | 0.0093 | 0.972 | 1.000 | pass |
| H3K4me3 | zero_frac | 16 | 23 | 0.8392 | 0.8384 | [0.7105, 0.9449] | n/a | n/a | n/a | report |
| H3K4me3 | q50_cpm | 16 | 23 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me3 | q90_cpm | 16 | 23 | 2.2413 | 2.1031 | [0.0000, 3.6940] | n/a | n/a | n/a | report |
| H3K4me3 | q99_cpm | 16 | 23 | 6.8699 | 6.7255 | [4.7966, 9.6627] | n/a | n/a | n/a | report |
| H3K4me3 | q999_cpm | 16 | 23 | 36.6669 | 49.5988 | [11.2467, 144.9036] | n/a | n/a | n/a | report |
| H3K79me1 | acf_25bp | 2 | 5 | 0.5467 | 0.4328 | [0.3454, 0.5421] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100bp | 2 | 5 | 0.3108 | 0.3099 | [0.2342, 0.4642] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_1kb | 2 | 5 | 0.0273 | 0.1563 | [0.0977, 0.3337] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_10kb | 2 | 5 | 0.0242 | 0.1283 | [0.0767, 0.2749] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100kb | 2 | 5 | 0.0151 | 0.0801 | [0.0552, 0.1477] | n/a | n/a | n/a | not run |
| H3K79me1 | top1_share | 2 | 5 | 0.1067 | 0.1311 | [0.0957, 0.1881] | n/a | n/a | n/a | not run |
| H3K79me1 | gc_slope | 2 | 5 | 3.2985 | 7.7803 | [6.4930, 17.7327] | n/a | n/a | n/a | not run |
| H3K79me1 | map_slope | 2 | 5 | -0.7274 | -0.7757 | [-0.8763, -0.6541] | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_25bp | 2 | 5 | 0.0901 | 0.1077 | [0.0781, 0.1513] | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_1kb | 2 | 5 | 0.5837 | 0.4594 | [0.3544, 0.6020] | n/a | n/a | n/a | not run |
| H3K79me1 | pearson_log1p_cpm_1kb | 2 | 5 | 0.4086 | 0.6378 | [0.5560, 0.6695] | n/a | n/a | n/a | not run |
| H3K79me1 | zero_frac | 2 | 5 | 0.7766 | 0.7937 | [0.7002, 0.8254] | n/a | n/a | n/a | report |
| H3K79me1 | q50_cpm | 2 | 5 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K79me1 | q90_cpm | 2 | 5 | 3.3020 | 2.1556 | [1.7697, 2.9208] | n/a | n/a | n/a | report |
| H3K79me1 | q99_cpm | 2 | 5 | 6.6040 | 6.4667 | [5.1940, 8.5912] | n/a | n/a | n/a | report |
| H3K79me1 | q999_cpm | 2 | 5 | 8.8024 | 11.7807 | [8.8488, 21.0871] | n/a | n/a | n/a | report |
| H3K79me2 | acf_25bp | 2 | 5 | 0.7616 | 0.8747 | [0.7738, 0.9300] | n/a | n/a | n/a | not run |
| H3K79me2 | acf_100bp | 2 | 5 | 0.6850 | 0.7081 | [0.6513, 0.8332] | n/a | n/a | n/a | not run |
| H3K79me2 | acf_1kb | 2 | 5 | 0.4860 | 0.4770 | [0.3259, 0.7170] | n/a | n/a | n/a | not run |
| H3K79me2 | acf_10kb | 2 | 5 | 0.3510 | 0.3184 | [0.2379, 0.5537] | n/a | n/a | n/a | not run |
| H3K79me2 | acf_100kb | 2 | 5 | 0.1539 | 0.1723 | [0.0978, 0.2234] | n/a | n/a | n/a | not run |
| H3K79me2 | top1_share | 2 | 5 | 0.1760 | 0.1704 | [0.0766, 0.2829] | n/a | n/a | n/a | not run |
| H3K79me2 | gc_slope | 2 | 5 | 6.2095 | 5.0390 | [-0.5405, 16.1790] | n/a | n/a | n/a | not run |
| H3K79me2 | map_slope | 2 | 5 | -0.6713 | -0.7661 | [-0.9347, -0.5934] | n/a | n/a | n/a | not run |
| H3K79me2 | w1_log1p_cpm_25bp | 2 | 5 | 0.1539 | 0.1661 | [0.1390, 0.1874] | n/a | n/a | n/a | not run |
| H3K79me2 | w1_log1p_cpm_1kb | 2 | 5 | 0.8080 | 0.7034 | [0.5556, 0.7637] | n/a | n/a | n/a | not run |
| H3K79me2 | pearson_log1p_cpm_1kb | 2 | 5 | 0.6516 | 0.5729 | [0.4581, 0.6216] | n/a | n/a | n/a | not run |
| H3K79me2 | zero_frac | 2 | 5 | 0.4900 | 0.5305 | [0.2422, 0.6175] | n/a | n/a | n/a | report |
| H3K79me2 | q50_cpm | 2 | 5 | 0.2273 | 0.0000 | [0.0000, 0.5723] | n/a | n/a | n/a | report |
| H3K79me2 | q90_cpm | 2 | 5 | 1.8098 | 1.5532 | [1.1156, 2.0944] | n/a | n/a | n/a | report |
| H3K79me2 | q99_cpm | 2 | 5 | 7.9727 | 6.0240 | [3.8281, 13.4613] | n/a | n/a | n/a | report |
| H3K79me2 | q999_cpm | 2 | 5 | 19.3249 | 20.7075 | [7.6562, 29.8387] | n/a | n/a | n/a | report |
| H3K9me1 | acf_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me1 | acf_100bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me1 | acf_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me1 | acf_10kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me1 | acf_100kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me1 | top1_share | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me1 | gc_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me1 | map_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me1 | w1_log1p_cpm_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me1 | w1_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me1 | pearson_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me1 | zero_frac | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3K9me1 | q50_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3K9me1 | q90_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3K9me1 | q99_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3K9me1 | q999_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3K9me2 | acf_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me2 | acf_100bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me2 | acf_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me2 | acf_10kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me2 | acf_100kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me2 | top1_share | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me2 | gc_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me2 | map_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me2 | w1_log1p_cpm_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me2 | w1_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me2 | pearson_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K9me2 | zero_frac | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3K9me2 | q50_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3K9me2 | q90_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3K9me2 | q99_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3K9me2 | q999_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3K9me3 | acf_25bp | 16 | 13 | 0.2357 | 0.1651 | [0.0793, 0.3335] | 0.1393 | 0.026 | 0.181 | pass |
| H3K9me3 | acf_100bp | 16 | 13 | 0.1681 | 0.1121 | [0.0480, 0.2775] | 0.0715 | 0.188 | 0.775 | pass |
| H3K9me3 | acf_1kb | 16 | 13 | 0.0305 | 0.0528 | [0.0220, 0.1208] | 0.0253 | 0.445 | 0.989 | pass |
| H3K9me3 | acf_10kb | 16 | 13 | 0.0159 | 0.0264 | [0.0135, 0.0625] | 0.0096 | 0.395 | 0.979 | pass |
| H3K9me3 | acf_100kb | 16 | 13 | 0.0088 | 0.0169 | [0.0069, 0.0313] | 0.0076 | 0.119 | 0.598 | pass |
| H3K9me3 | top1_share | 16 | 13 | 0.1419 | 0.1398 | [0.0897, 0.1756] | 0.0123 | 0.327 | 0.946 | pass |
| H3K9me3 | gc_slope | 16 | 13 | -0.8980 | 0.2158 | [-3.2591, 10.0304] | 3.8475 | 0.011 | 0.085 | fail |
| H3K9me3 | map_slope | 16 | 13 | -0.7064 | -0.4970 | [-0.7546, -0.3405] | 0.1700 | 0.001 | 0.013 | fail |
| H3K9me3 | w1_log1p_cpm_25bp | 16 | 13 | 0.0913 | 0.1162 | [0.0951, 0.1686] | 0.0208 | 0.235 | 0.853 | pass |
| H3K9me3 | w1_log1p_cpm_1kb | 16 | 13 | 0.2068 | 0.2182 | [0.1864, 0.3541] | 0.1315 | 0.172 | 0.739 | pass |
| H3K9me3 | pearson_log1p_cpm_1kb | 16 | 13 | 0.3327 | 0.3920 | [0.2632, 0.4347] | 0.0415 | 0.321 | 0.943 | pass |
| H3K9me3 | zero_frac | 16 | 13 | 0.8571 | 0.8465 | [0.7537, 0.8893] | n/a | n/a | n/a | report |
| H3K9me3 | q50_cpm | 16 | 13 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K9me3 | q90_cpm | 16 | 13 | 4.0403 | 3.8673 | [2.3987, 5.7547] | n/a | n/a | n/a | report |
| H3K9me3 | q99_cpm | 16 | 13 | 8.2276 | 7.7346 | [4.9438, 11.5094] | n/a | n/a | n/a | report |
| H3K9me3 | q999_cpm | 16 | 13 | 13.7317 | 13.9190 | [7.4157, 17.4236] | n/a | n/a | n/a | report |
| H4K20me1 | acf_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K20me1 | acf_100bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K20me1 | acf_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K20me1 | acf_10kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K20me1 | acf_100kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K20me1 | top1_share | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K20me1 | gc_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K20me1 | map_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K20me1 | w1_log1p_cpm_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K20me1 | w1_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K20me1 | pearson_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K20me1 | zero_frac | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H4K20me1 | q50_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H4K20me1 | q90_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H4K20me1 | q99_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H4K20me1 | q999_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H4K5ac | acf_25bp | 2 | 3 | 0.7546 | 0.7395 | [0.6012, 0.8349] | n/a | n/a | n/a | not run |
| H4K5ac | acf_100bp | 2 | 3 | 0.3867 | 0.6186 | [0.3380, 0.7008] | n/a | n/a | n/a | not run |
| H4K5ac | acf_1kb | 2 | 3 | 0.2032 | 0.2216 | [0.1671, 0.4985] | n/a | n/a | n/a | not run |
| H4K5ac | acf_10kb | 2 | 3 | 0.1352 | 0.1624 | [0.1009, 0.3231] | n/a | n/a | n/a | not run |
| H4K5ac | acf_100kb | 2 | 3 | 0.1001 | 0.1254 | [0.0681, 0.2078] | n/a | n/a | n/a | not run |
| H4K5ac | top1_share | 2 | 3 | 0.1076 | 0.0920 | [0.0684, 0.2274] | n/a | n/a | n/a | not run |
| H4K5ac | gc_slope | 2 | 3 | 9.0535 | 8.0645 | [5.6736, 8.2147] | n/a | n/a | n/a | not run |
| H4K5ac | map_slope | 2 | 3 | -0.8134 | -0.8909 | [-1.1524, -0.6667] | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_25bp | 2 | 3 | 0.1177 | 0.1712 | [0.1403, 0.1830] | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_1kb | 2 | 3 | 0.2818 | 0.5994 | [0.5915, 1.0597] | n/a | n/a | n/a | not run |
| H4K5ac | pearson_log1p_cpm_1kb | 2 | 3 | 0.7149 | 0.6315 | [0.4879, 0.6318] | n/a | n/a | n/a | not run |
| H4K5ac | zero_frac | 2 | 3 | 0.5752 | 0.5726 | [0.4062, 0.6887] | n/a | n/a | n/a | report |
| H4K5ac | q50_cpm | 2 | 3 | 0.0000 | 0.0000 | [0.0000, 0.4270] | n/a | n/a | n/a | report |
| H4K5ac | q90_cpm | 2 | 3 | 2.1758 | 1.8977 | [1.5887, 1.9984] | n/a | n/a | n/a | report |
| H4K5ac | q99_cpm | 2 | 3 | 5.4243 | 5.0240 | [3.9182, 9.5954] | n/a | n/a | n/a | report |
| H4K5ac | q999_cpm | 2 | 3 | 11.5335 | 9.0432 | [6.4550, 26.0851] | n/a | n/a | n/a | report |
| H4K8ac | acf_25bp | 2 | 4 | 0.9086 | 0.6450 | [0.6356, 0.7505] | n/a | n/a | n/a | not run |
| H4K8ac | acf_100bp | 2 | 4 | 0.7674 | 0.4647 | [0.4077, 0.5568] | n/a | n/a | n/a | not run |
| H4K8ac | acf_1kb | 2 | 4 | 0.3903 | 0.2121 | [0.1580, 0.2452] | n/a | n/a | n/a | not run |
| H4K8ac | acf_10kb | 2 | 4 | 0.2556 | 0.1565 | [0.1143, 0.1633] | n/a | n/a | n/a | not run |
| H4K8ac | acf_100kb | 2 | 4 | 0.2043 | 0.1179 | [0.0893, 0.1251] | n/a | n/a | n/a | not run |
| H4K8ac | top1_share | 2 | 4 | 0.2706 | 0.1145 | [0.0725, 0.1568] | n/a | n/a | n/a | not run |
| H4K8ac | gc_slope | 2 | 4 | 23.0860 | 18.9173 | [8.9152, 20.3868] | n/a | n/a | n/a | not run |
| H4K8ac | map_slope | 2 | 4 | -0.5610 | -0.6656 | [-0.7427, -0.6037] | n/a | n/a | n/a | not run |
| H4K8ac | w1_log1p_cpm_25bp | 2 | 4 | 0.1144 | 0.0892 | [0.0592, 0.1757] | n/a | n/a | n/a | not run |
| H4K8ac | w1_log1p_cpm_1kb | 2 | 4 | 0.6817 | 0.2339 | [0.1724, 0.3920] | n/a | n/a | n/a | not run |
| H4K8ac | pearson_log1p_cpm_1kb | 2 | 4 | 0.7080 | 0.7712 | [0.7636, 0.7729] | n/a | n/a | n/a | not run |
| H4K8ac | zero_frac | 2 | 4 | 0.6680 | 0.6964 | [0.4748, 0.7318] | n/a | n/a | n/a | report |
| H4K8ac | q50_cpm | 2 | 4 | 0.0000 | 0.0000 | [0.0000, 0.5152] | n/a | n/a | n/a | report |
| H4K8ac | q90_cpm | 2 | 4 | 1.7227 | 2.7118 | [1.9457, 3.1108] | n/a | n/a | n/a | report |
| H4K8ac | q99_cpm | 2 | 4 | 9.3546 | 5.8403 | [3.8913, 6.8097] | n/a | n/a | n/a | report |
| H4K8ac | q999_cpm | 2 | 4 | 36.1432 | 11.1405 | [6.8674, 18.5434] | n/a | n/a | n/a | report |
| H4K91ac | acf_25bp | 2 | 4 | 0.8576 | 0.7995 | [0.6465, 0.8672] | n/a | n/a | n/a | not run |
| H4K91ac | acf_100bp | 2 | 4 | 0.6699 | 0.5307 | [0.5131, 0.6409] | n/a | n/a | n/a | not run |
| H4K91ac | acf_1kb | 2 | 4 | 0.3188 | 0.2493 | [0.1996, 0.4546] | n/a | n/a | n/a | not run |
| H4K91ac | acf_10kb | 2 | 4 | 0.2121 | 0.1771 | [0.1462, 0.2963] | n/a | n/a | n/a | not run |
| H4K91ac | acf_100kb | 2 | 4 | 0.1599 | 0.1298 | [0.1099, 0.1815] | n/a | n/a | n/a | not run |
| H4K91ac | top1_share | 2 | 4 | 0.1413 | 0.1042 | [0.0797, 0.2461] | n/a | n/a | n/a | not run |
| H4K91ac | gc_slope | 2 | 4 | 14.2331 | 13.1656 | [8.0250, 20.3475] | n/a | n/a | n/a | not run |
| H4K91ac | map_slope | 2 | 4 | -0.7296 | -0.7287 | [-1.1734, -0.6748] | n/a | n/a | n/a | not run |
| H4K91ac | w1_log1p_cpm_25bp | 2 | 4 | 0.1189 | 0.1388 | [0.0944, 0.1589] | n/a | n/a | n/a | not run |
| H4K91ac | w1_log1p_cpm_1kb | 2 | 4 | 0.4992 | 0.4400 | [0.2795, 0.7950] | n/a | n/a | n/a | not run |
| H4K91ac | pearson_log1p_cpm_1kb | 2 | 4 | 0.7214 | 0.7352 | [0.5436, 0.7501] | n/a | n/a | n/a | not run |
| H4K91ac | zero_frac | 2 | 4 | 0.5421 | 0.6229 | [0.4847, 0.7227] | n/a | n/a | n/a | report |
| H4K91ac | q50_cpm | 2 | 4 | 0.3473 | 0.0000 | [0.0000, 0.5618] | n/a | n/a | n/a | report |
| H4K91ac | q90_cpm | 2 | 4 | 2.1622 | 1.9779 | [1.9702, 2.5554] | n/a | n/a | n/a | report |
| H4K91ac | q99_cpm | 2 | 4 | 6.3410 | 5.7658 | [4.4572, 10.2445] | n/a | n/a | n/a | report |
| H4K91ac | q999_cpm | 2 | 4 | 15.9198 | 10.3774 | [7.2109, 29.5498] | n/a | n/a | n/a | report |
| chipseq-control | acf_25bp | 16 | 35 | 0.2780 | 0.2736 | [0.1141, 0.5880] | 0.0523 | 0.595 | 0.996 | pass |
| chipseq-control | acf_100bp | 16 | 35 | 0.1435 | 0.1574 | [0.0885, 0.3485] | 0.0423 | 0.369 | 0.926 | pass |
| chipseq-control | acf_1kb | 16 | 35 | 0.0297 | 0.0420 | [0.0309, 0.1150] | 0.0196 | 0.008 | 0.057 | fail |
| chipseq-control | acf_10kb | 16 | 35 | 0.0250 | 0.0330 | [0.0247, 0.0881] | 0.0152 | 0.014 | 0.091 | fail |
| chipseq-control | acf_100kb | 16 | 35 | 0.0134 | 0.0211 | [0.0127, 0.0666] | 0.0119 | 0.023 | 0.142 | pass |
| chipseq-control | top1_share | 16 | 35 | 0.0791 | 0.0675 | [0.0554, 0.0900] | 0.0069 | 0.111 | 0.515 | pass |
| chipseq-control | gc_slope | 16 | 35 | 1.4668 | 0.2732 | [-2.9160, 8.0296] | 1.0736 | 0.678 | 1.000 | pass |
| chipseq-control | map_slope | 16 | 35 | -0.7688 | -0.7326 | [-1.0045, -0.4741] | 0.0802 | 0.103 | 0.486 | pass |
| chipseq-control | w1_log1p_cpm_25bp | 16 | 35 | 0.1216 | 0.1320 | [0.1056, 0.1814] | 0.0078 | 0.615 | 0.998 | pass |
| chipseq-control | w1_log1p_cpm_1kb | 16 | 35 | 0.1172 | 0.1525 | [0.1129, 0.2546] | 0.0670 | 0.054 | 0.297 | pass |
| chipseq-control | pearson_log1p_cpm_1kb | 16 | 35 | 0.5904 | 0.6562 | [0.5377, 0.7101] | 0.0638 | 0.016 | 0.104 | pass |
| chipseq-control | zero_frac | 16 | 35 | 0.6799 | 0.6133 | [0.4960, 0.7224] | n/a | n/a | n/a | report |
| chipseq-control | q50_cpm | 16 | 35 | 0.0000 | 0.0000 | [0.0000, 0.2055] | n/a | n/a | n/a | report |
| chipseq-control | q90_cpm | 16 | 35 | 2.4563 | 2.0548 | [1.6111, 2.6966] | n/a | n/a | n/a | report |
| chipseq-control | q99_cpm | 16 | 35 | 4.4224 | 4.0819 | [2.9664, 5.7849] | n/a | n/a | n/a | report |
| chipseq-control | q999_cpm | 16 | 35 | 6.8725 | 5.7500 | [4.4191, 8.2298] | n/a | n/a | n/a | report |

| assay | syn peak log SD | real peak log SD | syn background log SD | real background log SD |
|---|---|---|---|---|
| ATAC-seq | 0.657 | 0.351 | 0.615 | 0.124 |
| DNase-seq | 0.562 | 0.325 | 0.787 | 0.208 |
| H2AFZ | 0.223 | 0.337 | 0.386 | 0.202 |
| H2AK5ac | 0.083 | 0.376 | 0.152 | 0.438 |
| H2AK9ac | n/a | n/a | n/a | n/a |
| H2BK12ac | 0.373 | 0.356 | 0.870 | 0.406 |
| H2BK15ac | n/a | n/a | n/a | n/a |
| H2BK5ac | 0.586 | 0.503 | 0.760 | 0.327 |
| H3K14ac | 0.254 | 0.192 | 0.471 | 0.245 |
| H3K23ac | 0.353 | 0.239 | 0.751 | 0.138 |
| H3K27ac | 0.708 | 0.550 | 0.574 | 0.545 |
| H3K27me3 | 0.521 | 0.451 | 0.735 | 0.435 |
| H3K36me3 | 0.574 | 0.446 | 0.750 | 0.473 |
| H3K4ac | 0.606 | 0.524 | 0.838 | 0.397 |
| H3K4me1 | 0.608 | 0.545 | 0.988 | 0.523 |
| H3K4me2 | 0.909 | 0.431 | 1.838 | 0.485 |
| H3K4me3 | 0.888 | 0.695 | 1.335 | 0.627 |
| H3K79me1 | 0.054 | 0.265 | 0.044 | 0.356 |
| H3K79me2 | 0.895 | 0.614 | 1.485 | 0.612 |
| H3K9me1 | n/a | n/a | n/a | n/a |
| H3K9me2 | n/a | n/a | n/a | n/a |
| H3K9me3 | 0.442 | 0.364 | 0.287 | 0.184 |
| H4K20me1 | n/a | n/a | n/a | n/a |
| H4K5ac | 0.669 | 0.734 | 0.585 | 0.643 |
| H4K8ac | 0.466 | 0.302 | 1.332 | 0.263 |
| H4K91ac | 0.602 | 0.548 | 1.008 | 0.405 |
| chipseq-control | 0.125 | 0.167 | 0.075 | 0.117 |

| cell (assay, run type, read length, lab, platform) | support | syn | gated share | checked by nearest settings |
|---|---|---|---|---|
| ATAC-seq, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | in | 1 | 1.000 | exact |
| DNase-seq, paired-ended, 76, John Stamatoyannopoulos, UW, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K36me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K4me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H3K4me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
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
| H3K4ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K56ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K79me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K79me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K9ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K9me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3T11ph, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H4K12ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H4K20me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H4K5ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H4K8ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H4K91ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| chipseq-control, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | in | 3 | 1.000 | exact |
| ATAC-seq, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | in | 2 | 1.000 | exact |
| ATAC-seq, single-ended, 75.0, Joseph Costello, UCSF, NTR:0004974 | in | 1 | 1.000 | exact |
| ATAC-seq, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002001 | in | 1 | 1.000 | exact |
| ATAC-seq, single-ended, 100.0, Peggy Farnham, USC, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0002001 | in | 1 | 1.000 | exact |
| DNase-seq, paired-ended, 76.0, John Stamatoyannopoulos, UW, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0000703,OBI:0002128 | in | 2 | 1.000 | exact |
| DNase-seq, single-ended, 76.0, John Stamatoyannopoulos, UW, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0002000 | in | 2 | 1.000 | exact |
| DNase-seq, paired-ended, 75.0, John Stamatoyannopoulos, UW, OBI:0000703 | extrapolation | 1 | 1.000 | nearest settings |
| H2AFZ, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H2AFZ, paired-ended, 101.0, Bradley Bernstein, Broad, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H2AK5ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H2AK5ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H2AK9ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H2AK9ac, paired-ended, 101.0, Joseph Costello, UCSF, NTR:0004974 | extrapolation | 1 | 1.000 | nearest settings |
| H2BK12ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H2BK12ac, paired-ended, 36.0, Bing Ren, UCSD, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H2BK12ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H2BK12ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H2BK15ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H2BK15ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H2BK5ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H2BK5ac, single-ended, 36.0, Michael Snyder, Stanford, OBI:0002001 | in | 1 | 1.000 | exact |
| H2BK5ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H2BK5ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H2BK5ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K14ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K14ac, single-ended, 101.0, Peggy Farnham, USC, OBI:0002001 | extrapolation | 1 | 1.000 | nearest settings |
| H3K23ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K23ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 3 | 1.000 | exact |
| H3K27ac, paired-ended, 101.0, John Stamatoyannopoulos, UW, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27ac, single-ended, 101.0, Michael Snyder, Stanford, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27ac, single-ended, 30.0, Bing Ren, UCSD, OBI:0002001 | in | 2 | 1.000 | exact |
| H3K27ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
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
| H3K27me3, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 4 | 1.000 | nearest settings |
| H3K27me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 2 | 1.000 | exact |
| H3K27me3, single-ended, 76.0, Peggy Farnham, USC, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K27me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 3 | 1.000 | exact |
| H3K27me3, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27me3, paired-ended, 75.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27me3, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K36me3, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K36me3, single-ended, 76.0, Joseph Costello, UCSF, OBI:0002049 | in | 1 | 1.000 | exact |
| H3K36me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K36me3, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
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
| H3K79me1, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002049 | in | 1 | 1.000 | exact |
| H3K79me2, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K79me2, paired-ended, 76.0, Bing Ren, UCSD, OBI:0000703 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me1, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K9me2, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me2, single-ended, 150.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 2 | 1.000 | exact |
| H3K9me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K9me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K9me3, paired-ended, 50.0, Joseph Costello, UCSF, OBI:0002001 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me3, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
| H3K9me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 2 | 1.000 | exact |
| H3K9me3, paired-ended, 101.0, Bradley Bernstein, Broad, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me3, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me3, paired-ended, 76.0, Michael Snyder, Stanford, NTR:0004974 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me3, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H4K20me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 1 | 1.000 | exact |
| H4K20me1, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H4K5ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H4K5ac, single-ended, 76.0, Bing Ren, UCSD, OBI:0002002 | in | 1 | 1.000 | exact |
| H4K8ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H4K8ac, single-ended, 150.0, John Stamatoyannopoulos, UW, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H4K91ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H4K91ac, single-ended, 150.0, Joseph Costello, UCSF, OBI:0002001 | extrapolation | 1 | 1.000 | nearest settings |
| chipseq-control, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 2 | 1.000 | exact |
| chipseq-control, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 2 | 1.000 | exact |
| chipseq-control, single-ended, 76.0, Joseph Costello, UCSF, OBI:0002049 | in | 1 | 1.000 | exact |
| chipseq-control, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 3 | 1.000 | exact |
| chipseq-control, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | in | 2 | 1.000 | exact |
| chipseq-control, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| chipseq-control, single-ended, 100.0, Bradley Bernstein, Broad, OBI:0002049 | in | 1 | 1.000 | exact |
| chipseq-control, paired-ended, 101.0, Bradley Bernstein, Broad, OBI:0000703 | extrapolation | 1 | 1.000 | nearest settings |

Effects: depth0.50 not testable, depth0.25 not testable, depth0.125 not testable, nodedup not testable, mapq0 not testable, readlen fail, runtype not testable.
Gate detail: failing assays ['DNase-seq', 'H3K27me3', 'H3K36me3', 'H3K9me3', 'chipseq-control']; missing high-weight ['DNase-seq']; short cells 0; failed components ['readlen']; untested components ['depth', 'dedup', 'mapq']; unwired none.
Nearest settings (D27): 0.438 of tracks gated against real tracks at the nearest settings (63 cells; relaxed axes {'depth': 1, 'read length': 53, 'run type': 61}).

Ungated share: 0.000 (87 extrapolation cells)
Calibration: calibrated (qc2 calibrated, count model calibrated, effects calibrated)
Assays passing: 3 of 8 high-weight; 6 of 27 all
Gate: incomplete
