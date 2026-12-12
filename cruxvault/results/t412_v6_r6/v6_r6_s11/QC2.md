# QC v2 (set-level rule)

Synthetic `/project/compbio-lab/mfa76/t412/synth/v6_r6_s11/tables/synth` against real `/project/compbio-lab/mfa76/t412/data/tables/eic_v1_3_2_c3` (uniform layer, fold of 15 experiments excluded), chromosomes chr21, seed 0, calibration `/project/compbio-lab/mfa76/t412/code_v6_C24r6b/tools/t412/fits/qc2_calibration.json` (alpha 0.1). Per assay, the set of synthetic tracks is compared with the set of real training tracks, both thinned to the set depth; a statistic fails when its min-p adjusted p <= alpha.

| assay | high-weight | syn | gated | real | set log2 depth | validity | marginals | correlation | count model | pass |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | no | 5 | 5 | 4 | 25.00 | pass | fail | pass | fail | fail |
| DNase-seq | yes | 18 | 18 | 16 | 24.00 | pass | fail | fail | pass | fail |
| H2AFZ | no | 10 | 10 | 5 | 23.50 | pass | fail | pass | pass | fail |
| H2AK5ac | no | 2 | 2 | 4 | 24.75 | pass | not run | not run | pass | fail |
| H2AK9ac | no | 2 | 2 | 1 | 24.75 | pass | not run | not run | fail | fail |
| H2BK120ac | no | 4 | 4 | 4 | 24.00 | pass | pass | pass | fail | fail |
| H2BK12ac | no | 4 | 4 | 4 | 24.00 | pass | pass | pass | pass | pass |
| H2BK15ac | no | 4 | 4 | 3 | 23.25 | pass | not run | not run | pass | fail |
| H2BK20ac | no | 2 | 2 | 2 | 23.75 | pass | not run | not run | pass | fail |
| H2BK5ac | no | 4 | 4 | 4 | 23.50 | pass | pass | pass | pass | pass |
| H3K14ac | no | 4 | 4 | 4 | 23.25 | pass | pass | pass | fail | fail |
| H3K23ac | no | 4 | 4 | 3 | 23.00 | pass | not run | not run | pass | fail |
| H3K23me2 | no | 8 | 8 | 2 | 24.00 | pass | not run | not run | pass | fail |
| H3K27ac | yes | 36 | 36 | 17 | 22.75 | pass | pass | pass | pass | pass |
| H3K27me3 | yes | 36 | 36 | 10 | 22.50 | pass | pass | pass | pass | pass |
| H3K36me3 | yes | 36 | 36 | 15 | 22.50 | pass | fail | pass | pass | fail |
| H3K4ac | no | 10 | 10 | 5 | 23.25 | pass | pass | pass | pass | pass |
| H3K4me1 | yes | 36 | 36 | 13 | 23.75 | pass | pass | pass | pass | pass |
| H3K4me2 | no | 2 | 2 | 6 | 23.25 | pass | not run | not run | pass | fail |
| H3K4me3 | yes | 36 | 36 | 23 | 23.00 | pass | fail | pass | pass | fail |
| H3K56ac | no | 2 | 2 | 3 | 23.75 | pass | not run | not run | pass | fail |
| H3K79me1 | no | 4 | 4 | 4 | 24.25 | pass | pass | pass | pass | pass |
| H3K79me2 | no | 10 | 10 | 5 | 23.50 | pass | pass | fail | pass | fail |
| H3K9ac | no | 4 | 4 | 6 | 23.75 | pass | pass | pass | pass | pass |
| H3K9me1 | no | 6 | 6 | 2 | 23.75 | pass | not run | not run | pass | fail |
| H3K9me3 | yes | 36 | 36 | 13 | 22.75 | pass | fail | pass | pass | fail |
| H3T11ph | no | 4 | 4 | 1 | 24.75 | pass | not run | not run | pass | fail |
| H4K12ac | no | 2 | 2 | 1 | 24.75 | pass | not run | not run | fail | fail |
| H4K20me1 | no | 2 | 2 | 2 | 24.25 | pass | not run | not run | pass | fail |
| H4K5ac | no | 8 | 8 | 3 | 24.00 | pass | pass | pass | pass | pass |
| H4K91ac | no | 6 | 6 | 4 | 24.00 | pass | pass | pass | pass | pass |
| chipseq-control | yes | 36 | 36 | 35 | 23.50 | pass | fail | fail | pass | fail |

| assay | statistic | n syn | n real | syn median | real median | real 5-95 % | set distance | p | adjusted p | status |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | acf_25bp | 5 | 4 | 0.6560 | 0.6431 | [0.6193, 0.8477] | 0.0579 | 0.968 | 1.000 | pass |
| ATAC-seq | acf_100bp | 5 | 4 | 0.5604 | 0.5303 | [0.4535, 0.5942] | 0.0488 | 0.841 | 1.000 | pass |
| ATAC-seq | acf_1kb | 5 | 4 | 0.1887 | 0.2136 | [0.1629, 0.2739] | 0.0316 | 0.770 | 1.000 | pass |
| ATAC-seq | acf_10kb | 5 | 4 | 0.0903 | 0.1076 | [0.0792, 0.1315] | 0.0172 | 0.556 | 0.992 | pass |
| ATAC-seq | acf_100kb | 5 | 4 | 0.0608 | 0.0760 | [0.0429, 0.0921] | 0.0117 | 0.817 | 1.000 | pass |
| ATAC-seq | top1_share | 5 | 4 | 0.0873 | 0.1143 | [0.0730, 0.1865] | 0.0351 | 0.413 | 0.952 | pass |
| ATAC-seq | gc_slope | 5 | 4 | 3.7379 | 4.4921 | [3.2478, 5.0123] | 1.2911 | 0.373 | 0.921 | pass |
| ATAC-seq | map_slope | 5 | 4 | -0.2303 | 0.0209 | [-0.0498, 0.0650] | 0.2679 | 0.008 | 0.048 | fail |
| ATAC-seq | w1_log1p_cpm_25bp | 5 | 4 | 0.0466 | 0.0486 | [0.0475, 0.0786] | 0.0116 | 0.429 | 0.952 | pass |
| ATAC-seq | w1_log1p_cpm_1kb | 5 | 4 | 0.1328 | 0.1555 | [0.1227, 0.1879] | 0.0214 | 0.913 | 1.000 | pass |
| ATAC-seq | pearson_log1p_cpm_1kb | 5 | 4 | 0.6873 | 0.7416 | [0.7064, 0.7647] | 0.0530 | 0.365 | 0.905 | pass |
| ATAC-seq | zero_frac | 5 | 4 | 0.3377 | 0.3224 | [0.2737, 0.3588] | n/a | n/a | n/a | report |
| ATAC-seq | q50_cpm | 5 | 4 | 0.4487 | 0.4189 | [0.4133, 0.4439] | n/a | n/a | n/a | report |
| ATAC-seq | q90_cpm | 5 | 4 | 1.7020 | 1.6670 | [1.3110, 1.7756] | n/a | n/a | n/a | report |
| ATAC-seq | q99_cpm | 5 | 4 | 3.5898 | 4.1200 | [3.4110, 5.5936] | n/a | n/a | n/a | report |
| ATAC-seq | q999_cpm | 5 | 4 | 9.8720 | 14.5455 | [8.1094, 25.6114] | n/a | n/a | n/a | report |
| DNase-seq | acf_25bp | 18 | 16 | 0.6912 | 0.5982 | [0.3978, 0.7230] | 0.1129 | 0.004 | 0.029 | fail |
| DNase-seq | acf_100bp | 18 | 16 | 0.5731 | 0.4835 | [0.3307, 0.5925] | 0.1001 | 0.001 | 0.012 | fail |
| DNase-seq | acf_1kb | 18 | 16 | 0.2867 | 0.1621 | [0.1064, 0.3056] | 0.1088 | 0.000 | 0.004 | fail |
| DNase-seq | acf_10kb | 18 | 16 | 0.1337 | 0.0743 | [0.0474, 0.1806] | 0.0443 | 0.003 | 0.022 | fail |
| DNase-seq | acf_100kb | 18 | 16 | 0.0816 | 0.0480 | [0.0282, 0.1236] | 0.0266 | 0.016 | 0.097 | fail |
| DNase-seq | top1_share | 18 | 16 | 0.1977 | 0.2079 | [0.1083, 0.3238] | 0.0480 | 0.024 | 0.140 | pass |
| DNase-seq | gc_slope | 18 | 16 | 5.4808 | 3.7705 | [1.0419, 5.8894] | 1.4620 | 0.022 | 0.130 | pass |
| DNase-seq | map_slope | 18 | 16 | -0.7810 | -0.7072 | [-0.8379, -0.5621] | 0.0657 | 0.054 | 0.274 | pass |
| DNase-seq | w1_log1p_cpm_25bp | 18 | 16 | 0.0739 | 0.0687 | [0.0431, 0.1150] | 0.0106 | 0.120 | 0.526 | pass |
| DNase-seq | w1_log1p_cpm_1kb | 18 | 16 | 0.3374 | 0.2207 | [0.1619, 0.3175] | 0.1256 | 0.001 | 0.012 | fail |
| DNase-seq | pearson_log1p_cpm_1kb | 18 | 16 | 0.5371 | 0.6431 | [0.5778, 0.7039] | 0.1009 | 0.000 | 0.004 | fail |
| DNase-seq | zero_frac | 18 | 16 | 0.6167 | 0.5494 | [0.4998, 0.6556] | n/a | n/a | n/a | report |
| DNase-seq | q50_cpm | 18 | 16 | 0.0000 | 0.0000 | [0.0000, 0.2095] | n/a | n/a | n/a | report |
| DNase-seq | q90_cpm | 18 | 16 | 1.8088 | 1.6785 | [1.5969, 1.9243] | n/a | n/a | n/a | report |
| DNase-seq | q99_cpm | 18 | 16 | 7.1674 | 6.3994 | [4.2518, 9.1566] | n/a | n/a | n/a | report |
| DNase-seq | q999_cpm | 18 | 16 | 24.2413 | 29.5149 | [12.5458, 51.0857] | n/a | n/a | n/a | report |
| H2AFZ | acf_25bp | 10 | 5 | 0.5830 | 0.5117 | [0.4304, 0.7240] | 0.0582 | 0.603 | 1.000 | pass |
| H2AFZ | acf_100bp | 10 | 5 | 0.4150 | 0.4488 | [0.2825, 0.5278] | 0.0451 | 0.615 | 1.000 | pass |
| H2AFZ | acf_1kb | 10 | 5 | 0.1573 | 0.2072 | [0.0919, 0.2960] | 0.0612 | 0.039 | 0.277 | pass |
| H2AFZ | acf_10kb | 10 | 5 | 0.0729 | 0.1075 | [0.0573, 0.1902] | 0.0494 | 0.009 | 0.079 | fail |
| H2AFZ | acf_100kb | 10 | 5 | 0.0444 | 0.0638 | [0.0352, 0.1320] | 0.0398 | 0.006 | 0.055 | fail |
| H2AFZ | top1_share | 10 | 5 | 0.1403 | 0.1402 | [0.0961, 0.1810] | 0.0125 | 0.783 | 1.000 | pass |
| H2AFZ | gc_slope | 10 | 5 | 4.3284 | 3.1351 | [0.6076, 16.6364] | 3.7857 | 0.173 | 0.769 | pass |
| H2AFZ | map_slope | 10 | 5 | -0.7555 | -0.8775 | [-0.9340, -0.6497] | 0.0647 | 0.394 | 0.982 | pass |
| H2AFZ | w1_log1p_cpm_25bp | 10 | 5 | 0.0879 | 0.1046 | [0.0836, 0.1566] | 0.0206 | 0.594 | 1.000 | pass |
| H2AFZ | w1_log1p_cpm_1kb | 10 | 5 | 0.3077 | 0.2923 | [0.2396, 0.5900] | 0.0980 | 0.164 | 0.751 | pass |
| H2AFZ | pearson_log1p_cpm_1kb | 10 | 5 | 0.5832 | 0.5715 | [0.3696, 0.5911] | 0.0684 | 0.021 | 0.162 | pass |
| H2AFZ | zero_frac | 10 | 5 | 0.6761 | 0.6378 | [0.4908, 0.7063] | n/a | n/a | n/a | report |
| H2AFZ | q50_cpm | 10 | 5 | 0.0000 | 0.0000 | [0.0000, 0.5802] | n/a | n/a | n/a | report |
| H2AFZ | q90_cpm | 10 | 5 | 2.3984 | 2.1864 | [1.5756, 2.8212] | n/a | n/a | n/a | report |
| H2AFZ | q99_cpm | 10 | 5 | 6.4313 | 5.4660 | [5.1331, 8.0707] | n/a | n/a | n/a | report |
| H2AFZ | q999_cpm | 10 | 5 | 15.4780 | 15.7131 | [9.9656, 21.1528] | n/a | n/a | n/a | report |
| H2AK5ac | acf_25bp | 2 | 4 | 0.8365 | 0.8214 | [0.6800, 0.9112] | n/a | n/a | n/a | not run |
| H2AK5ac | acf_100bp | 2 | 4 | 0.6163 | 0.6759 | [0.5367, 0.7206] | n/a | n/a | n/a | not run |
| H2AK5ac | acf_1kb | 2 | 4 | 0.2240 | 0.3820 | [0.3315, 0.5115] | n/a | n/a | n/a | not run |
| H2AK5ac | acf_10kb | 2 | 4 | 0.1767 | 0.2890 | [0.2630, 0.3910] | n/a | n/a | n/a | not run |
| H2AK5ac | acf_100kb | 2 | 4 | 0.1223 | 0.2157 | [0.1826, 0.2683] | n/a | n/a | n/a | not run |
| H2AK5ac | top1_share | 2 | 4 | 0.0636 | 0.1015 | [0.0650, 0.1826] | n/a | n/a | n/a | not run |
| H2AK5ac | gc_slope | 2 | 4 | 4.6562 | 11.3359 | [9.2233, 18.5694] | n/a | n/a | n/a | not run |
| H2AK5ac | map_slope | 2 | 4 | -0.6645 | -0.8084 | [-1.0933, -0.6170] | n/a | n/a | n/a | not run |
| H2AK5ac | w1_log1p_cpm_25bp | 2 | 4 | 0.1432 | 0.1083 | [0.0905, 0.1312] | n/a | n/a | n/a | not run |
| H2AK5ac | w1_log1p_cpm_1kb | 2 | 4 | 0.4259 | 0.3799 | [0.3626, 0.8457] | n/a | n/a | n/a | not run |
| H2AK5ac | pearson_log1p_cpm_1kb | 2 | 4 | 0.6927 | 0.8050 | [0.6746, 0.8192] | n/a | n/a | n/a | not run |
| H2AK5ac | zero_frac | 2 | 4 | 0.3033 | 0.5299 | [0.3642, 0.6421] | n/a | n/a | n/a | report |
| H2AK5ac | q50_cpm | 2 | 4 | 0.5127 | 0.1652 | [0.0000, 0.5684] | n/a | n/a | n/a | report |
| H2AK5ac | q90_cpm | 2 | 4 | 1.7809 | 1.9079 | [1.8314, 2.2268] | n/a | n/a | n/a | report |
| H2AK5ac | q99_cpm | 2 | 4 | 3.8044 | 5.5625 | [3.8221, 8.7274] | n/a | n/a | n/a | report |
| H2AK5ac | q999_cpm | 2 | 4 | 5.9355 | 9.9257 | [5.6843, 19.9666] | n/a | n/a | n/a | report |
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
| H2BK120ac | acf_25bp | 4 | 4 | 0.7736 | 0.7397 | [0.4346, 0.8191] | 0.1050 | 0.771 | 1.000 | pass |
| H2BK120ac | acf_100bp | 4 | 4 | 0.6243 | 0.5772 | [0.2936, 0.6807] | 0.1507 | 0.486 | 1.000 | pass |
| H2BK120ac | acf_1kb | 4 | 4 | 0.3148 | 0.2745 | [0.1303, 0.5133] | 0.0726 | 1.000 | 1.000 | pass |
| H2BK120ac | acf_10kb | 4 | 4 | 0.1896 | 0.1925 | [0.0924, 0.3246] | 0.0504 | 1.000 | 1.000 | pass |
| H2BK120ac | acf_100kb | 4 | 4 | 0.1224 | 0.1382 | [0.0603, 0.1888] | 0.0266 | 1.000 | 1.000 | pass |
| H2BK120ac | top1_share | 4 | 4 | 0.1351 | 0.1156 | [0.0642, 0.2526] | 0.0233 | 1.000 | 1.000 | pass |
| H2BK120ac | gc_slope | 4 | 4 | 10.2862 | 8.8841 | [5.2372, 16.8997] | 2.5307 | 1.000 | 1.000 | pass |
| H2BK120ac | map_slope | 4 | 4 | -0.6664 | -0.8533 | [-1.1121, -0.5860] | 0.1881 | 0.314 | 0.914 | pass |
| H2BK120ac | w1_log1p_cpm_25bp | 4 | 4 | 0.1111 | 0.1331 | [0.1062, 0.1828] | 0.0156 | 0.929 | 1.000 | pass |
| H2BK120ac | w1_log1p_cpm_1kb | 4 | 4 | 0.6058 | 0.6478 | [0.5359, 1.0622] | 0.1467 | 0.800 | 1.000 | pass |
| H2BK120ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.6449 | 0.6372 | [0.4796, 0.7221] | 0.0582 | 0.614 | 1.000 | pass |
| H2BK120ac | zero_frac | 4 | 4 | 0.5531 | 0.6054 | [0.4675, 0.7262] | n/a | n/a | n/a | report |
| H2BK120ac | q50_cpm | 4 | 4 | 0.0000 | 0.0000 | [0.0000, 0.5278] | n/a | n/a | n/a | report |
| H2BK120ac | q90_cpm | 4 | 4 | 2.0475 | 1.8753 | [1.8381, 2.0755] | n/a | n/a | n/a | report |
| H2BK120ac | q99_cpm | 4 | 4 | 6.3770 | 5.7760 | [3.7996, 10.7273] | n/a | n/a | n/a | report |
| H2BK120ac | q999_cpm | 4 | 4 | 14.1606 | 11.8728 | [5.6994, 29.0875] | n/a | n/a | n/a | report |
| H2BK12ac | acf_25bp | 4 | 4 | 0.8766 | 0.7077 | [0.6353, 0.7888] | 0.1257 | 0.171 | 0.657 | pass |
| H2BK12ac | acf_100bp | 4 | 4 | 0.7124 | 0.5312 | [0.4049, 0.5584] | 0.1622 | 0.200 | 0.729 | pass |
| H2BK12ac | acf_1kb | 4 | 4 | 0.3414 | 0.2724 | [0.1819, 0.3222] | 0.0632 | 0.486 | 0.986 | pass |
| H2BK12ac | acf_10kb | 4 | 4 | 0.2370 | 0.1874 | [0.1351, 0.2401] | 0.0380 | 0.657 | 1.000 | pass |
| H2BK12ac | acf_100kb | 4 | 4 | 0.1778 | 0.1278 | [0.0997, 0.1686] | 0.0392 | 0.229 | 0.771 | pass |
| H2BK12ac | top1_share | 4 | 4 | 0.1201 | 0.1131 | [0.0825, 0.1586] | 0.0252 | 0.429 | 0.971 | pass |
| H2BK12ac | gc_slope | 4 | 4 | 12.6935 | 16.3810 | [9.2998, 21.2574] | 3.7649 | 0.429 | 0.971 | pass |
| H2BK12ac | map_slope | 4 | 4 | -0.7682 | -0.8060 | [-0.8996, -0.7783] | 0.0771 | 0.657 | 1.000 | pass |
| H2BK12ac | w1_log1p_cpm_25bp | 4 | 4 | 0.0879 | 0.1071 | [0.0845, 0.1404] | 0.0243 | 0.200 | 0.729 | pass |
| H2BK12ac | w1_log1p_cpm_1kb | 4 | 4 | 0.2796 | 0.4934 | [0.4833, 0.5439] | 0.2253 | 0.071 | 0.300 | pass |
| H2BK12ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.7820 | 0.7585 | [0.7382, 0.7723] | 0.0278 | 0.100 | 0.400 | pass |
| H2BK12ac | zero_frac | 4 | 4 | 0.5669 | 0.6346 | [0.5247, 0.6972] | n/a | n/a | n/a | report |
| H2BK12ac | q50_cpm | 4 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H2BK12ac | q90_cpm | 4 | 4 | 2.1810 | 2.1253 | [1.9969, 2.1723] | n/a | n/a | n/a | report |
| H2BK12ac | q99_cpm | 4 | 4 | 6.5430 | 6.0758 | [5.0732, 7.5073] | n/a | n/a | n/a | report |
| H2BK12ac | q999_cpm | 4 | 4 | 11.9284 | 11.3947 | [7.3994, 17.0109] | n/a | n/a | n/a | report |
| H2BK15ac | acf_25bp | 4 | 3 | 0.5552 | 0.6572 | [0.3741, 0.7976] | n/a | n/a | n/a | not run |
| H2BK15ac | acf_100bp | 4 | 3 | 0.3236 | 0.3795 | [0.2089, 0.5500] | n/a | n/a | n/a | not run |
| H2BK15ac | acf_1kb | 4 | 3 | 0.1395 | 0.1937 | [0.1028, 0.3961] | n/a | n/a | n/a | not run |
| H2BK15ac | acf_10kb | 4 | 3 | 0.0979 | 0.1443 | [0.0767, 0.2938] | n/a | n/a | n/a | not run |
| H2BK15ac | acf_100kb | 4 | 3 | 0.0609 | 0.1060 | [0.0525, 0.1910] | n/a | n/a | n/a | not run |
| H2BK15ac | top1_share | 4 | 3 | 0.1305 | 0.1413 | [0.1013, 0.1599] | n/a | n/a | n/a | not run |
| H2BK15ac | gc_slope | 4 | 3 | 6.3711 | 7.1941 | [6.3445, 12.5433] | n/a | n/a | n/a | not run |
| H2BK15ac | map_slope | 4 | 3 | -0.7786 | -0.8930 | [-0.9865, -0.5970] | n/a | n/a | n/a | not run |
| H2BK15ac | w1_log1p_cpm_25bp | 4 | 3 | 0.1259 | 0.0824 | [0.0748, 0.0867] | n/a | n/a | n/a | not run |
| H2BK15ac | w1_log1p_cpm_1kb | 4 | 3 | 0.5395 | 0.4941 | [0.4743, 0.6343] | n/a | n/a | n/a | not run |
| H2BK15ac | pearson_log1p_cpm_1kb | 4 | 3 | 0.6050 | 0.5278 | [0.5236, 0.5356] | n/a | n/a | n/a | not run |
| H2BK15ac | zero_frac | 4 | 3 | 0.6922 | 0.7249 | [0.7095, 0.7652] | n/a | n/a | n/a | report |
| H2BK15ac | q50_cpm | 4 | 3 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H2BK15ac | q90_cpm | 4 | 3 | 2.3459 | 1.9484 | [1.8952, 2.4035] | n/a | n/a | n/a | report |
| H2BK15ac | q99_cpm | 4 | 3 | 6.5354 | 7.5572 | [6.0165, 8.4861] | n/a | n/a | n/a | report |
| H2BK15ac | q999_cpm | 4 | 3 | 12.6427 | 13.2251 | [10.0904, 16.7833] | n/a | n/a | n/a | report |
| H2BK20ac | acf_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK20ac | acf_100bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK20ac | acf_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK20ac | acf_10kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK20ac | acf_100kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK20ac | top1_share | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK20ac | gc_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK20ac | map_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK20ac | w1_log1p_cpm_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK20ac | w1_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK20ac | pearson_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H2BK20ac | zero_frac | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H2BK20ac | q50_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H2BK20ac | q90_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H2BK20ac | q99_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H2BK20ac | q999_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H2BK5ac | acf_25bp | 4 | 4 | 0.4745 | 0.6079 | [0.4502, 0.7432] | 0.0787 | 0.543 | 1.000 | pass |
| H2BK5ac | acf_100bp | 4 | 4 | 0.2255 | 0.5050 | [0.2572, 0.6551] | 0.2425 | 0.086 | 0.443 | pass |
| H2BK5ac | acf_1kb | 4 | 4 | 0.0841 | 0.2506 | [0.1019, 0.3824] | 0.1570 | 0.086 | 0.443 | pass |
| H2BK5ac | acf_10kb | 4 | 4 | 0.0498 | 0.1766 | [0.0668, 0.2221] | 0.1059 | 0.057 | 0.343 | pass |
| H2BK5ac | acf_100kb | 4 | 4 | 0.0317 | 0.1101 | [0.0441, 0.1700] | 0.0750 | 0.057 | 0.343 | pass |
| H2BK5ac | top1_share | 4 | 4 | 0.0971 | 0.0922 | [0.0746, 0.2260] | 0.0420 | 1.000 | 1.000 | pass |
| H2BK5ac | gc_slope | 4 | 4 | 4.1257 | 6.6485 | [4.0530, 10.5652] | 3.4303 | 0.086 | 0.443 | pass |
| H2BK5ac | map_slope | 4 | 4 | -0.7521 | -0.7407 | [-0.7947, -0.5500] | 0.0438 | 1.000 | 1.000 | pass |
| H2BK5ac | w1_log1p_cpm_25bp | 4 | 4 | 0.1200 | 0.1312 | [0.1278, 0.1629] | 0.0148 | 0.643 | 1.000 | pass |
| H2BK5ac | w1_log1p_cpm_1kb | 4 | 4 | 0.2418 | 0.4346 | [0.2647, 0.5536] | 0.1729 | 0.329 | 0.957 | pass |
| H2BK5ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.6127 | 0.5961 | [0.5327, 0.6451] | 0.0332 | 0.557 | 1.000 | pass |
| H2BK5ac | zero_frac | 4 | 4 | 0.6868 | 0.6095 | [0.5124, 0.7287] | n/a | n/a | n/a | report |
| H2BK5ac | q50_cpm | 4 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H2BK5ac | q90_cpm | 4 | 4 | 2.2316 | 1.8978 | [1.3814, 2.7942] | n/a | n/a | n/a | report |
| H2BK5ac | q99_cpm | 4 | 4 | 5.5399 | 4.5822 | [4.4346, 9.5262] | n/a | n/a | n/a | report |
| H2BK5ac | q999_cpm | 4 | 4 | 9.4680 | 9.0377 | [6.8403, 26.7812] | n/a | n/a | n/a | report |
| H3K14ac | acf_25bp | 4 | 4 | 0.7801 | 0.5747 | [0.4955, 0.6051] | 0.2312 | 0.029 | 0.171 | pass |
| H3K14ac | acf_100bp | 4 | 4 | 0.5988 | 0.4264 | [0.3617, 0.4636] | 0.1873 | 0.029 | 0.171 | pass |
| H3K14ac | acf_1kb | 4 | 4 | 0.3165 | 0.2276 | [0.1697, 0.3055] | 0.0924 | 0.086 | 0.486 | pass |
| H3K14ac | acf_10kb | 4 | 4 | 0.2023 | 0.1573 | [0.1144, 0.2189] | 0.0441 | 0.229 | 0.800 | pass |
| H3K14ac | acf_100kb | 4 | 4 | 0.1592 | 0.1232 | [0.0890, 0.1563] | 0.0384 | 0.086 | 0.486 | pass |
| H3K14ac | top1_share | 4 | 4 | 0.1860 | 0.1436 | [0.1141, 0.1720] | 0.0485 | 0.029 | 0.171 | pass |
| H3K14ac | gc_slope | 4 | 4 | 18.9276 | 15.9497 | [7.8710, 22.2074] | 5.2260 | 0.429 | 0.957 | pass |
| H3K14ac | map_slope | 4 | 4 | -0.8145 | -0.8342 | [-1.0429, -0.7434] | 0.0587 | 1.000 | 1.000 | pass |
| H3K14ac | w1_log1p_cpm_25bp | 4 | 4 | 0.0630 | 0.0586 | [0.0444, 0.0774] | 0.0052 | 0.957 | 1.000 | pass |
| H3K14ac | w1_log1p_cpm_1kb | 4 | 4 | 0.3998 | 0.2257 | [0.2001, 0.3314] | 0.1622 | 0.200 | 0.757 | pass |
| H3K14ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.7672 | 0.7469 | [0.5890, 0.7770] | 0.0613 | 0.486 | 0.986 | pass |
| H3K14ac | zero_frac | 4 | 4 | 0.7439 | 0.7466 | [0.7041, 0.7705] | n/a | n/a | n/a | report |
| H3K14ac | q50_cpm | 4 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K14ac | q90_cpm | 4 | 4 | 2.3442 | 2.4581 | [1.7642, 3.1102] | n/a | n/a | n/a | report |
| H3K14ac | q99_cpm | 4 | 4 | 8.9171 | 7.3386 | [6.3491, 8.9937] | n/a | n/a | n/a | report |
| H3K14ac | q999_cpm | 4 | 4 | 20.1622 | 14.5700 | [11.1109, 18.2177] | n/a | n/a | n/a | report |
| H3K23ac | acf_25bp | 4 | 3 | 0.6118 | 0.5036 | [0.4974, 0.5315] | n/a | n/a | n/a | not run |
| H3K23ac | acf_100bp | 4 | 3 | 0.4917 | 0.3893 | [0.3125, 0.3934] | n/a | n/a | n/a | not run |
| H3K23ac | acf_1kb | 4 | 3 | 0.2211 | 0.1857 | [0.1508, 0.2614] | n/a | n/a | n/a | not run |
| H3K23ac | acf_10kb | 4 | 3 | 0.1558 | 0.1416 | [0.1144, 0.1895] | n/a | n/a | n/a | not run |
| H3K23ac | acf_100kb | 4 | 3 | 0.1277 | 0.1160 | [0.0925, 0.1374] | n/a | n/a | n/a | not run |
| H3K23ac | top1_share | 4 | 3 | 0.1183 | 0.1246 | [0.0985, 0.1649] | n/a | n/a | n/a | not run |
| H3K23ac | gc_slope | 4 | 3 | 11.2785 | 15.1786 | [7.3064, 20.0849] | n/a | n/a | n/a | not run |
| H3K23ac | map_slope | 4 | 3 | -0.6319 | -0.8379 | [-1.1220, -0.5588] | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_25bp | 4 | 3 | 0.1037 | 0.0807 | [0.0793, 0.1351] | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_1kb | 4 | 3 | 0.2993 | 0.3500 | [0.2565, 0.3713] | n/a | n/a | n/a | not run |
| H3K23ac | pearson_log1p_cpm_1kb | 4 | 3 | 0.7687 | 0.6626 | [0.5337, 0.6785] | n/a | n/a | n/a | not run |
| H3K23ac | zero_frac | 4 | 3 | 0.7041 | 0.7846 | [0.6964, 0.7887] | n/a | n/a | n/a | report |
| H3K23ac | q50_cpm | 4 | 3 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K23ac | q90_cpm | 4 | 3 | 2.5710 | 2.3023 | [2.1844, 2.8252] | n/a | n/a | n/a | report |
| H3K23ac | q99_cpm | 4 | 3 | 6.4276 | 6.9068 | [5.8806, 8.5073] | n/a | n/a | n/a | report |
| H3K23ac | q999_cpm | 4 | 3 | 11.5242 | 11.5113 | [8.9361, 16.7843] | n/a | n/a | n/a | report |
| H3K23me2 | acf_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23me2 | acf_100bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23me2 | acf_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23me2 | acf_10kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23me2 | acf_100kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23me2 | top1_share | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23me2 | gc_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23me2 | map_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23me2 | w1_log1p_cpm_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23me2 | w1_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23me2 | pearson_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23me2 | zero_frac | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3K23me2 | q50_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3K23me2 | q90_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3K23me2 | q99_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3K23me2 | q999_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3K27ac | acf_25bp | 36 | 17 | 0.4460 | 0.4155 | [0.2180, 0.6697] | 0.0562 | 0.374 | 0.914 | pass |
| H3K27ac | acf_100bp | 36 | 17 | 0.3203 | 0.3443 | [0.1884, 0.6273] | 0.0346 | 0.850 | 1.000 | pass |
| H3K27ac | acf_1kb | 36 | 17 | 0.1606 | 0.1555 | [0.0849, 0.4406] | 0.0377 | 0.547 | 0.990 | pass |
| H3K27ac | acf_10kb | 36 | 17 | 0.0685 | 0.0783 | [0.0418, 0.1730] | 0.0133 | 0.661 | 0.998 | pass |
| H3K27ac | acf_100kb | 36 | 17 | 0.0465 | 0.0554 | [0.0223, 0.0879] | 0.0101 | 0.515 | 0.982 | pass |
| H3K27ac | top1_share | 36 | 17 | 0.1853 | 0.1874 | [0.0884, 0.4915] | 0.0350 | 0.512 | 0.981 | pass |
| H3K27ac | gc_slope | 36 | 17 | 6.0669 | 5.4266 | [0.1576, 10.3490] | 1.4692 | 0.139 | 0.536 | pass |
| H3K27ac | map_slope | 36 | 17 | -0.6723 | -0.6860 | [-0.9342, -0.5299] | 0.0327 | 0.685 | 0.999 | pass |
| H3K27ac | w1_log1p_cpm_25bp | 36 | 17 | 0.1238 | 0.1360 | [0.1030, 0.1788] | 0.0132 | 0.393 | 0.928 | pass |
| H3K27ac | w1_log1p_cpm_1kb | 36 | 17 | 0.2998 | 0.4086 | [0.2900, 1.0674] | 0.1470 | 0.176 | 0.627 | pass |
| H3K27ac | pearson_log1p_cpm_1kb | 36 | 17 | 0.5060 | 0.4805 | [0.3889, 0.5465] | 0.0243 | 0.214 | 0.703 | pass |
| H3K27ac | zero_frac | 36 | 17 | 0.7815 | 0.7133 | [0.5946, 0.8552] | n/a | n/a | n/a | report |
| H3K27ac | q50_cpm | 36 | 17 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K27ac | q90_cpm | 36 | 17 | 2.0712 | 2.1499 | [1.3464, 2.5909] | n/a | n/a | n/a | report |
| H3K27ac | q99_cpm | 36 | 17 | 7.3580 | 6.9317 | [4.8011, 11.6688] | n/a | n/a | n/a | report |
| H3K27ac | q999_cpm | 36 | 17 | 22.3958 | 23.4858 | [9.3624, 69.5714] | n/a | n/a | n/a | report |
| H3K27me3 | acf_25bp | 36 | 10 | 0.3836 | 0.2746 | [0.1847, 0.5683] | 0.1049 | 0.080 | 0.393 | pass |
| H3K27me3 | acf_100bp | 36 | 10 | 0.2924 | 0.1969 | [0.1127, 0.5023] | 0.0933 | 0.137 | 0.582 | pass |
| H3K27me3 | acf_1kb | 36 | 10 | 0.1326 | 0.1080 | [0.0430, 0.3474] | 0.0347 | 0.635 | 0.999 | pass |
| H3K27me3 | acf_10kb | 36 | 10 | 0.0939 | 0.0722 | [0.0319, 0.2601] | 0.0240 | 0.653 | 1.000 | pass |
| H3K27me3 | acf_100kb | 36 | 10 | 0.0625 | 0.0457 | [0.0168, 0.1640] | 0.0164 | 0.629 | 0.999 | pass |
| H3K27me3 | top1_share | 36 | 10 | 0.1125 | 0.1226 | [0.0834, 0.2042] | 0.0146 | 0.431 | 0.966 | pass |
| H3K27me3 | gc_slope | 36 | 10 | 6.9863 | 7.6639 | [1.0391, 12.1722] | 1.0910 | 0.685 | 1.000 | pass |
| H3K27me3 | map_slope | 36 | 10 | -0.6570 | -0.6756 | [-0.9469, -0.5640] | 0.0502 | 0.358 | 0.925 | pass |
| H3K27me3 | w1_log1p_cpm_25bp | 36 | 10 | 0.1092 | 0.0698 | [0.0515, 0.1845] | 0.0251 | 0.059 | 0.313 | pass |
| H3K27me3 | w1_log1p_cpm_1kb | 36 | 10 | 0.1959 | 0.1593 | [0.1340, 0.8531] | 0.0621 | 0.744 | 1.000 | pass |
| H3K27me3 | pearson_log1p_cpm_1kb | 36 | 10 | 0.5876 | 0.5456 | [0.4705, 0.6316] | 0.0334 | 0.228 | 0.774 | pass |
| H3K27me3 | zero_frac | 36 | 10 | 0.7324 | 0.7875 | [0.6485, 0.8251] | n/a | n/a | n/a | report |
| H3K27me3 | q50_cpm | 36 | 10 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K27me3 | q90_cpm | 36 | 10 | 2.0973 | 2.6040 | [1.7277, 3.4303] | n/a | n/a | n/a | report |
| H3K27me3 | q99_cpm | 36 | 10 | 6.3424 | 6.6443 | [5.1193, 10.4641] | n/a | n/a | n/a | report |
| H3K27me3 | q999_cpm | 36 | 10 | 11.0166 | 11.6576 | [7.8778, 25.2946] | n/a | n/a | n/a | report |
| H3K36me3 | acf_25bp | 36 | 15 | 0.4306 | 0.4081 | [0.1835, 0.5832] | 0.1140 | 0.077 | 0.344 | pass |
| H3K36me3 | acf_100bp | 36 | 15 | 0.3545 | 0.2878 | [0.1462, 0.5190] | 0.1101 | 0.087 | 0.380 | pass |
| H3K36me3 | acf_1kb | 36 | 15 | 0.1976 | 0.1759 | [0.0677, 0.4202] | 0.0765 | 0.239 | 0.739 | pass |
| H3K36me3 | acf_10kb | 36 | 15 | 0.1486 | 0.1335 | [0.0527, 0.3234] | 0.0479 | 0.326 | 0.861 | pass |
| H3K36me3 | acf_100kb | 36 | 15 | 0.0840 | 0.0711 | [0.0268, 0.1474] | 0.0277 | 0.161 | 0.588 | pass |
| H3K36me3 | top1_share | 36 | 15 | 0.1304 | 0.1350 | [0.0802, 0.2149] | 0.0159 | 0.492 | 0.966 | pass |
| H3K36me3 | gc_slope | 36 | 15 | 6.4181 | 6.8373 | [-0.6266, 10.6042] | 1.5215 | 0.182 | 0.634 | pass |
| H3K36me3 | map_slope | 36 | 15 | -0.6755 | -0.7650 | [-1.0495, -0.6008] | 0.1000 | 0.005 | 0.032 | fail |
| H3K36me3 | w1_log1p_cpm_25bp | 36 | 15 | 0.0904 | 0.0872 | [0.0704, 0.1867] | 0.0105 | 0.504 | 0.970 | pass |
| H3K36me3 | w1_log1p_cpm_1kb | 36 | 15 | 0.3116 | 0.3404 | [0.2527, 0.7441] | 0.1983 | 0.103 | 0.430 | pass |
| H3K36me3 | pearson_log1p_cpm_1kb | 36 | 15 | 0.5573 | 0.5563 | [0.4381, 0.6063] | 0.0177 | 0.871 | 1.000 | pass |
| H3K36me3 | zero_frac | 36 | 15 | 0.7612 | 0.7813 | [0.6479, 0.8435] | n/a | n/a | n/a | report |
| H3K36me3 | q50_cpm | 36 | 15 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K36me3 | q90_cpm | 36 | 15 | 1.9282 | 2.3547 | [1.6724, 3.4454] | n/a | n/a | n/a | report |
| H3K36me3 | q99_cpm | 36 | 15 | 7.2599 | 7.2961 | [4.6378, 11.1665] | n/a | n/a | n/a | report |
| H3K36me3 | q999_cpm | 36 | 15 | 12.9523 | 14.1283 | [7.3073, 20.7832] | n/a | n/a | n/a | report |
| H3K4ac | acf_25bp | 10 | 5 | 0.6119 | 0.5706 | [0.4155, 0.6797] | 0.0537 | 0.707 | 1.000 | pass |
| H3K4ac | acf_100bp | 10 | 5 | 0.3887 | 0.4244 | [0.3202, 0.5484] | 0.0384 | 0.858 | 1.000 | pass |
| H3K4ac | acf_1kb | 10 | 5 | 0.1848 | 0.2103 | [0.1320, 0.4026] | 0.0463 | 0.631 | 0.999 | pass |
| H3K4ac | acf_10kb | 10 | 5 | 0.1210 | 0.1591 | [0.0986, 0.2584] | 0.0365 | 0.334 | 0.945 | pass |
| H3K4ac | acf_100kb | 10 | 5 | 0.0893 | 0.1086 | [0.0758, 0.1601] | 0.0207 | 0.511 | 0.993 | pass |
| H3K4ac | top1_share | 10 | 5 | 0.1216 | 0.1203 | [0.0717, 0.2340] | 0.0421 | 0.054 | 0.352 | pass |
| H3K4ac | gc_slope | 10 | 5 | 11.1621 | 10.7055 | [8.2816, 17.2181] | 1.9471 | 0.423 | 0.986 | pass |
| H3K4ac | map_slope | 10 | 5 | -0.7444 | -0.7962 | [-1.0188, -0.6249] | 0.0833 | 0.484 | 0.991 | pass |
| H3K4ac | w1_log1p_cpm_25bp | 10 | 5 | 0.0997 | 0.1402 | [0.1064, 0.1739] | 0.0322 | 0.308 | 0.933 | pass |
| H3K4ac | w1_log1p_cpm_1kb | 10 | 5 | 0.4028 | 0.4283 | [0.3731, 0.8654] | 0.1485 | 0.285 | 0.914 | pass |
| H3K4ac | pearson_log1p_cpm_1kb | 10 | 5 | 0.7364 | 0.7473 | [0.5647, 0.7593] | 0.0427 | 0.203 | 0.810 | pass |
| H3K4ac | zero_frac | 10 | 5 | 0.7079 | 0.7172 | [0.5292, 0.7907] | n/a | n/a | n/a | report |
| H3K4ac | q50_cpm | 10 | 5 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4ac | q90_cpm | 10 | 5 | 2.0870 | 2.4066 | [1.6704, 3.1107] | n/a | n/a | n/a | report |
| H3K4ac | q99_cpm | 10 | 5 | 6.4771 | 6.4240 | [4.2910, 11.0480] | n/a | n/a | n/a | report |
| H3K4ac | q999_cpm | 10 | 5 | 12.1169 | 12.8480 | [6.4869, 25.7816] | n/a | n/a | n/a | report |
| H3K4me1 | acf_25bp | 36 | 13 | 0.7820 | 0.6868 | [0.3246, 0.8276] | 0.0946 | 0.175 | 0.590 | pass |
| H3K4me1 | acf_100bp | 36 | 13 | 0.6548 | 0.4673 | [0.2670, 0.7534] | 0.0943 | 0.276 | 0.778 | pass |
| H3K4me1 | acf_1kb | 36 | 13 | 0.3790 | 0.2752 | [0.1201, 0.5138] | 0.0968 | 0.168 | 0.572 | pass |
| H3K4me1 | acf_10kb | 36 | 13 | 0.2131 | 0.1483 | [0.0766, 0.2959] | 0.0463 | 0.192 | 0.627 | pass |
| H3K4me1 | acf_100kb | 36 | 13 | 0.1371 | 0.0849 | [0.0348, 0.2022] | 0.0323 | 0.145 | 0.515 | pass |
| H3K4me1 | top1_share | 36 | 13 | 0.1989 | 0.1392 | [0.0532, 0.3183] | 0.0395 | 0.258 | 0.750 | pass |
| H3K4me1 | gc_slope | 36 | 13 | 6.4240 | 4.9277 | [-1.1070, 12.5027] | 1.2471 | 0.502 | 0.974 | pass |
| H3K4me1 | map_slope | 36 | 13 | -0.7286 | -0.7612 | [-1.0520, -0.5231] | 0.0834 | 0.057 | 0.231 | pass |
| H3K4me1 | w1_log1p_cpm_25bp | 36 | 13 | 0.1047 | 0.1152 | [0.0873, 0.2105] | 0.0152 | 0.468 | 0.958 | pass |
| H3K4me1 | w1_log1p_cpm_1kb | 36 | 13 | 0.5999 | 0.4429 | [0.3753, 0.7835] | 0.2330 | 0.082 | 0.330 | pass |
| H3K4me1 | pearson_log1p_cpm_1kb | 36 | 13 | 0.4347 | 0.4816 | [0.4273, 0.5444] | 0.0313 | 0.122 | 0.456 | pass |
| H3K4me1 | zero_frac | 36 | 13 | 0.6660 | 0.6357 | [0.3778, 0.7286] | n/a | n/a | n/a | report |
| H3K4me1 | q50_cpm | 36 | 13 | 0.0000 | 0.0000 | [0.0000, 0.6835] | n/a | n/a | n/a | report |
| H3K4me1 | q90_cpm | 36 | 13 | 1.9352 | 2.0078 | [1.4009, 2.5164] | n/a | n/a | n/a | report |
| H3K4me1 | q99_cpm | 36 | 13 | 7.7018 | 7.6481 | [3.3470, 13.4286] | n/a | n/a | n/a | report |
| H3K4me1 | q999_cpm | 36 | 13 | 23.6504 | 14.0216 | [4.6858, 36.2622] | n/a | n/a | n/a | report |
| H3K4me2 | acf_25bp | 2 | 6 | 0.5537 | 0.7597 | [0.4433, 0.8374] | n/a | n/a | n/a | not run |
| H3K4me2 | acf_100bp | 2 | 6 | 0.4389 | 0.6612 | [0.3308, 0.7941] | n/a | n/a | n/a | not run |
| H3K4me2 | acf_1kb | 2 | 6 | 0.2523 | 0.3839 | [0.1654, 0.5053] | n/a | n/a | n/a | not run |
| H3K4me2 | acf_10kb | 2 | 6 | 0.0768 | 0.1225 | [0.0655, 0.1442] | n/a | n/a | n/a | not run |
| H3K4me2 | acf_100kb | 2 | 6 | 0.0575 | 0.0717 | [0.0429, 0.0901] | n/a | n/a | n/a | not run |
| H3K4me2 | top1_share | 2 | 6 | 0.2653 | 0.3702 | [0.1913, 0.4937] | n/a | n/a | n/a | not run |
| H3K4me2 | gc_slope | 2 | 6 | 7.1523 | 7.5937 | [4.7648, 8.0377] | n/a | n/a | n/a | not run |
| H3K4me2 | map_slope | 2 | 6 | -0.7231 | -0.7203 | [-0.9869, -0.4513] | n/a | n/a | n/a | not run |
| H3K4me2 | w1_log1p_cpm_25bp | 2 | 6 | 0.0865 | 0.1027 | [0.0773, 0.1427] | n/a | n/a | n/a | not run |
| H3K4me2 | w1_log1p_cpm_1kb | 2 | 6 | 0.4333 | 0.3953 | [0.3390, 0.7696] | n/a | n/a | n/a | not run |
| H3K4me2 | pearson_log1p_cpm_1kb | 2 | 6 | 0.5678 | 0.4512 | [0.4367, 0.4725] | n/a | n/a | n/a | not run |
| H3K4me2 | zero_frac | 2 | 6 | 0.7724 | 0.7445 | [0.6451, 0.8398] | n/a | n/a | n/a | report |
| H3K4me2 | q50_cpm | 2 | 6 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me2 | q90_cpm | 2 | 6 | 1.7240 | 1.2036 | [1.1119, 1.8928] | n/a | n/a | n/a | report |
| H3K4me2 | q99_cpm | 2 | 6 | 8.6202 | 13.2395 | [7.3843, 15.5534] | n/a | n/a | n/a | report |
| H3K4me2 | q999_cpm | 2 | 6 | 35.3281 | 43.7614 | [22.4687, 61.6077] | n/a | n/a | n/a | report |
| H3K4me3 | acf_25bp | 36 | 23 | 0.5411 | 0.5010 | [0.2578, 0.7438] | 0.0540 | 0.369 | 0.941 | pass |
| H3K4me3 | acf_100bp | 36 | 23 | 0.4253 | 0.4018 | [0.2066, 0.6318] | 0.0298 | 0.829 | 1.000 | pass |
| H3K4me3 | acf_1kb | 36 | 23 | 0.1858 | 0.1931 | [0.0526, 0.3740] | 0.0237 | 0.635 | 1.000 | pass |
| H3K4me3 | acf_10kb | 36 | 23 | 0.0369 | 0.0338 | [0.0195, 0.0730] | 0.0051 | 0.304 | 0.892 | pass |
| H3K4me3 | acf_100kb | 36 | 23 | 0.0298 | 0.0279 | [0.0110, 0.0612] | 0.0045 | 0.335 | 0.921 | pass |
| H3K4me3 | top1_share | 36 | 23 | 0.2995 | 0.3311 | [0.0871, 0.7550] | 0.0802 | 0.176 | 0.693 | pass |
| H3K4me3 | gc_slope | 36 | 23 | 6.3105 | 6.7022 | [0.1407, 12.3268] | 1.6799 | 0.087 | 0.440 | pass |
| H3K4me3 | map_slope | 36 | 23 | -0.5671 | -0.5903 | [-0.8234, -0.4093] | 0.0398 | 0.445 | 0.982 | pass |
| H3K4me3 | w1_log1p_cpm_25bp | 36 | 23 | 0.1419 | 0.1697 | [0.1177, 0.2083] | 0.0236 | 0.022 | 0.144 | pass |
| H3K4me3 | w1_log1p_cpm_1kb | 36 | 23 | 0.4577 | 0.5599 | [0.4040, 1.2679] | 0.1934 | 0.010 | 0.075 | fail |
| H3K4me3 | pearson_log1p_cpm_1kb | 36 | 23 | 0.4615 | 0.4475 | [0.3497, 0.5215] | 0.0186 | 0.471 | 0.987 | pass |
| H3K4me3 | zero_frac | 36 | 23 | 0.7420 | 0.7530 | [0.5708, 0.9165] | n/a | n/a | n/a | report |
| H3K4me3 | q50_cpm | 36 | 23 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me3 | q90_cpm | 36 | 23 | 1.6563 | 1.8239 | [0.0000, 2.4800] | n/a | n/a | n/a | report |
| H3K4me3 | q99_cpm | 36 | 23 | 5.7853 | 5.7721 | [3.7640, 8.5921] | n/a | n/a | n/a | report |
| H3K4me3 | q999_cpm | 36 | 23 | 49.5427 | 49.7675 | [10.6450, 145.8023] | n/a | n/a | n/a | report |
| H3K56ac | acf_25bp | 2 | 3 | 0.7276 | 0.7179 | [0.5422, 0.8606] | n/a | n/a | n/a | not run |
| H3K56ac | acf_100bp | 2 | 3 | 0.4800 | 0.5153 | [0.3323, 0.6169] | n/a | n/a | n/a | not run |
| H3K56ac | acf_1kb | 2 | 3 | 0.1432 | 0.2318 | [0.1014, 0.2598] | n/a | n/a | n/a | not run |
| H3K56ac | acf_10kb | 2 | 3 | 0.0923 | 0.1483 | [0.0656, 0.1726] | n/a | n/a | n/a | not run |
| H3K56ac | acf_100kb | 2 | 3 | 0.0660 | 0.0985 | [0.0442, 0.1312] | n/a | n/a | n/a | not run |
| H3K56ac | top1_share | 2 | 3 | 0.0838 | 0.0775 | [0.0641, 0.1807] | n/a | n/a | n/a | not run |
| H3K56ac | gc_slope | 2 | 3 | 5.0282 | 5.4064 | [4.0824, 7.0398] | n/a | n/a | n/a | not run |
| H3K56ac | map_slope | 2 | 3 | -0.7028 | -0.7372 | [-1.0918, -0.5800] | n/a | n/a | n/a | not run |
| H3K56ac | w1_log1p_cpm_25bp | 2 | 3 | 0.1040 | 0.1422 | [0.1303, 0.1524] | n/a | n/a | n/a | not run |
| H3K56ac | w1_log1p_cpm_1kb | 2 | 3 | 0.1947 | 0.4010 | [0.3186, 0.4639] | n/a | n/a | n/a | not run |
| H3K56ac | pearson_log1p_cpm_1kb | 2 | 3 | 0.6821 | 0.6269 | [0.5520, 0.6343] | n/a | n/a | n/a | not run |
| H3K56ac | zero_frac | 2 | 3 | 0.5139 | 0.5433 | [0.4176, 0.6549] | n/a | n/a | n/a | report |
| H3K56ac | q50_cpm | 2 | 3 | 0.2573 | 0.0000 | [0.0000, 0.4789] | n/a | n/a | n/a | report |
| H3K56ac | q90_cpm | 2 | 3 | 2.2244 | 2.1286 | [2.0103, 2.3257] | n/a | n/a | n/a | report |
| H3K56ac | q99_cpm | 2 | 3 | 4.4487 | 3.9943 | [3.7520, 6.7379] | n/a | n/a | n/a | report |
| H3K56ac | q999_cpm | 2 | 3 | 8.0426 | 7.9886 | [6.0671, 21.9271] | n/a | n/a | n/a | report |
| H3K79me1 | acf_25bp | 4 | 4 | 0.6937 | 0.8350 | [0.7832, 0.8842] | 0.1673 | 0.086 | 0.386 | pass |
| H3K79me1 | acf_100bp | 4 | 4 | 0.4915 | 0.6488 | [0.5654, 0.7580] | 0.1752 | 0.200 | 0.671 | pass |
| H3K79me1 | acf_1kb | 4 | 4 | 0.1109 | 0.3404 | [0.2606, 0.5457] | 0.2388 | 0.029 | 0.143 | pass |
| H3K79me1 | acf_10kb | 4 | 4 | 0.0889 | 0.2499 | [0.2100, 0.4652] | 0.1878 | 0.029 | 0.143 | pass |
| H3K79me1 | acf_100kb | 4 | 4 | 0.0517 | 0.1620 | [0.1349, 0.2624] | 0.1140 | 0.029 | 0.143 | pass |
| H3K79me1 | top1_share | 4 | 4 | 0.0540 | 0.1011 | [0.0700, 0.1661] | 0.0570 | 0.029 | 0.143 | pass |
| H3K79me1 | gc_slope | 4 | 4 | 0.5615 | 7.2045 | [6.4880, 16.3737] | 9.0041 | 0.029 | 0.143 | pass |
| H3K79me1 | map_slope | 4 | 4 | -0.7227 | -0.8228 | [-0.9151, -0.6588] | 0.0816 | 1.000 | 1.000 | pass |
| H3K79me1 | w1_log1p_cpm_25bp | 4 | 4 | 0.1314 | 0.1446 | [0.1265, 0.1635] | 0.0091 | 0.943 | 1.000 | pass |
| H3K79me1 | w1_log1p_cpm_1kb | 4 | 4 | 0.5453 | 0.5900 | [0.5698, 0.7004] | 0.0798 | 0.829 | 1.000 | pass |
| H3K79me1 | pearson_log1p_cpm_1kb | 4 | 4 | 0.5203 | 0.6654 | [0.6125, 0.6834] | 0.1597 | 0.029 | 0.143 | pass |
| H3K79me1 | zero_frac | 4 | 4 | 0.3734 | 0.5209 | [0.3918, 0.6354] | n/a | n/a | n/a | report |
| H3K79me1 | q50_cpm | 4 | 4 | 0.5701 | 0.2487 | [0.0000, 0.6193] | n/a | n/a | n/a | report |
| H3K79me1 | q90_cpm | 4 | 4 | 1.8416 | 1.9218 | [1.7159, 1.9797] | n/a | n/a | n/a | report |
| H3K79me1 | q99_cpm | 4 | 4 | 3.2952 | 5.7648 | [4.0554, 7.4814] | n/a | n/a | n/a | report |
| H3K79me1 | q999_cpm | 4 | 4 | 4.9779 | 9.2877 | [6.5540, 18.8619] | n/a | n/a | n/a | report |
| H3K79me2 | acf_25bp | 10 | 5 | 0.6220 | 0.6136 | [0.4959, 0.7564] | 0.0932 | 0.559 | 0.992 | pass |
| H3K79me2 | acf_100bp | 10 | 5 | 0.5373 | 0.4541 | [0.4411, 0.6884] | 0.1268 | 0.461 | 0.974 | pass |
| H3K79me2 | acf_1kb | 10 | 5 | 0.3641 | 0.3203 | [0.2173, 0.6034] | 0.0605 | 0.930 | 1.000 | pass |
| H3K79me2 | acf_10kb | 10 | 5 | 0.2592 | 0.2100 | [0.1617, 0.4594] | 0.0340 | 0.952 | 1.000 | pass |
| H3K79me2 | acf_100kb | 10 | 5 | 0.1068 | 0.1209 | [0.0606, 0.1740] | 0.0202 | 0.911 | 1.000 | pass |
| H3K79me2 | top1_share | 10 | 5 | 0.1633 | 0.1746 | [0.0862, 0.2907] | 0.0237 | 0.984 | 1.000 | pass |
| H3K79me2 | gc_slope | 10 | 5 | 5.2060 | 5.0342 | [-0.5266, 16.1527] | 4.1101 | 0.057 | 0.285 | pass |
| H3K79me2 | map_slope | 10 | 5 | -0.6326 | -0.7601 | [-0.9691, -0.5982] | 0.0943 | 0.420 | 0.955 | pass |
| H3K79me2 | w1_log1p_cpm_25bp | 10 | 5 | 0.1250 | 0.1548 | [0.1223, 0.1913] | 0.0317 | 0.155 | 0.623 | pass |
| H3K79me2 | w1_log1p_cpm_1kb | 10 | 5 | 0.4440 | 0.7072 | [0.5574, 0.7726] | 0.2521 | 0.296 | 0.861 | pass |
| H3K79me2 | pearson_log1p_cpm_1kb | 10 | 5 | 0.6260 | 0.5423 | [0.4394, 0.5997] | 0.0929 | 0.010 | 0.063 | fail |
| H3K79me2 | zero_frac | 10 | 5 | 0.6546 | 0.6872 | [0.4811, 0.7693] | n/a | n/a | n/a | report |
| H3K79me2 | q50_cpm | 10 | 5 | 0.0000 | 0.0000 | [0.0000, 0.5916] | n/a | n/a | n/a | report |
| H3K79me2 | q90_cpm | 10 | 5 | 1.8615 | 2.0409 | [1.3271, 2.5282] | n/a | n/a | n/a | report |
| H3K79me2 | q99_cpm | 10 | 5 | 8.0081 | 6.5139 | [4.8057, 13.6597] | n/a | n/a | n/a | report |
| H3K79me2 | q999_cpm | 10 | 5 | 17.9830 | 21.5329 | [8.2610, 30.6846] | n/a | n/a | n/a | report |
| H3K9ac | acf_25bp | 4 | 6 | 0.6038 | 0.6881 | [0.4139, 0.7695] | 0.0880 | 0.519 | 0.995 | pass |
| H3K9ac | acf_100bp | 4 | 6 | 0.3571 | 0.4952 | [0.2680, 0.6840] | 0.1314 | 0.305 | 0.929 | pass |
| H3K9ac | acf_1kb | 4 | 6 | 0.1943 | 0.1979 | [0.1172, 0.4424] | 0.0542 | 0.695 | 1.000 | pass |
| H3K9ac | acf_10kb | 4 | 6 | 0.0916 | 0.0799 | [0.0559, 0.2531] | 0.0383 | 0.905 | 1.000 | pass |
| H3K9ac | acf_100kb | 4 | 6 | 0.0683 | 0.0638 | [0.0392, 0.2026] | 0.0303 | 1.000 | 1.000 | pass |
| H3K9ac | top1_share | 4 | 6 | 0.1819 | 0.1803 | [0.0927, 0.4016] | 0.0527 | 0.681 | 1.000 | pass |
| H3K9ac | gc_slope | 4 | 6 | 6.8146 | 6.4181 | [4.7218, 10.7229] | 0.5568 | 0.995 | 1.000 | pass |
| H3K9ac | map_slope | 4 | 6 | -0.7713 | -0.6855 | [-0.8518, -0.5082] | 0.0770 | 0.786 | 1.000 | pass |
| H3K9ac | w1_log1p_cpm_25bp | 4 | 6 | 0.0957 | 0.0873 | [0.0819, 0.1281] | 0.0092 | 0.924 | 1.000 | pass |
| H3K9ac | w1_log1p_cpm_1kb | 4 | 6 | 0.3810 | 0.4326 | [0.3665, 0.6132] | 0.1028 | 0.457 | 0.990 | pass |
| H3K9ac | pearson_log1p_cpm_1kb | 4 | 6 | 0.6291 | 0.5767 | [0.5057, 0.6391] | 0.0501 | 0.181 | 0.757 | pass |
| H3K9ac | zero_frac | 4 | 6 | 0.7079 | 0.6425 | [0.5720, 0.6705] | n/a | n/a | n/a | report |
| H3K9ac | q50_cpm | 4 | 6 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K9ac | q90_cpm | 4 | 6 | 2.6004 | 2.0358 | [1.4148, 2.6625] | n/a | n/a | n/a | report |
| H3K9ac | q99_cpm | 4 | 6 | 7.1383 | 6.5231 | [4.3062, 9.0771] | n/a | n/a | n/a | report |
| H3K9ac | q999_cpm | 4 | 6 | 23.4027 | 26.5346 | [10.1369, 56.6780] | n/a | n/a | n/a | report |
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
| H3K9me3 | acf_25bp | 36 | 13 | 0.3594 | 0.3243 | [0.1754, 0.5948] | 0.0626 | 0.434 | 0.984 | pass |
| H3K9me3 | acf_100bp | 36 | 13 | 0.2311 | 0.2240 | [0.1049, 0.4905] | 0.0365 | 0.633 | 1.000 | pass |
| H3K9me3 | acf_1kb | 36 | 13 | 0.0561 | 0.1041 | [0.0473, 0.2033] | 0.0298 | 0.161 | 0.702 | pass |
| H3K9me3 | acf_10kb | 36 | 13 | 0.0295 | 0.0577 | [0.0310, 0.1095] | 0.0252 | 0.005 | 0.041 | fail |
| H3K9me3 | acf_100kb | 36 | 13 | 0.0132 | 0.0358 | [0.0159, 0.0609] | 0.0192 | 0.001 | 0.007 | fail |
| H3K9me3 | top1_share | 36 | 13 | 0.0965 | 0.0982 | [0.0614, 0.1273] | 0.0083 | 0.240 | 0.844 | pass |
| H3K9me3 | gc_slope | 36 | 13 | -0.1167 | 0.1892 | [-3.2596, 10.0397] | 2.8747 | 0.004 | 0.038 | fail |
| H3K9me3 | map_slope | 36 | 13 | -0.5464 | -0.5124 | [-0.7693, -0.3308] | 0.0403 | 0.532 | 0.994 | pass |
| H3K9me3 | w1_log1p_cpm_25bp | 36 | 13 | 0.1217 | 0.1365 | [0.1115, 0.1918] | 0.0216 | 0.099 | 0.517 | pass |
| H3K9me3 | w1_log1p_cpm_1kb | 36 | 13 | 0.2024 | 0.2044 | [0.1622, 0.2947] | 0.0307 | 0.920 | 1.000 | pass |
| H3K9me3 | pearson_log1p_cpm_1kb | 36 | 13 | 0.4757 | 0.4660 | [0.3437, 0.5282] | 0.0162 | 0.942 | 1.000 | pass |
| H3K9me3 | zero_frac | 36 | 13 | 0.6940 | 0.6904 | [0.5283, 0.7741] | n/a | n/a | n/a | report |
| H3K9me3 | q50_cpm | 36 | 13 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K9me3 | q90_cpm | 36 | 13 | 2.1356 | 2.0579 | [1.7024, 2.5620] | n/a | n/a | n/a | report |
| H3K9me3 | q99_cpm | 36 | 13 | 5.3861 | 5.5914 | [3.9234, 7.2531] | n/a | n/a | n/a | report |
| H3K9me3 | q999_cpm | 36 | 13 | 8.5582 | 9.3165 | [5.0494, 13.4380] | n/a | n/a | n/a | report |
| H3T11ph | acf_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3T11ph | acf_100bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3T11ph | acf_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3T11ph | acf_10kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3T11ph | acf_100kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3T11ph | top1_share | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3T11ph | gc_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3T11ph | map_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3T11ph | w1_log1p_cpm_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3T11ph | w1_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3T11ph | pearson_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3T11ph | zero_frac | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3T11ph | q50_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3T11ph | q90_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3T11ph | q99_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3T11ph | q999_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H4K12ac | acf_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K12ac | acf_100bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K12ac | acf_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K12ac | acf_10kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K12ac | acf_100kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K12ac | top1_share | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K12ac | gc_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K12ac | map_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K12ac | w1_log1p_cpm_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K12ac | w1_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K12ac | pearson_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H4K12ac | zero_frac | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H4K12ac | q50_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H4K12ac | q90_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H4K12ac | q99_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H4K12ac | q999_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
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
| H4K5ac | acf_25bp | 8 | 3 | 0.6967 | 0.6818 | [0.5391, 0.7985] | 0.0503 | 0.867 | 1.000 | pass |
| H4K5ac | acf_100bp | 8 | 3 | 0.4724 | 0.5703 | [0.3057, 0.6705] | 0.1082 | 0.309 | 0.824 | pass |
| H4K5ac | acf_1kb | 8 | 3 | 0.2022 | 0.2042 | [0.1502, 0.4765] | 0.1033 | 0.333 | 0.842 | pass |
| H4K5ac | acf_10kb | 8 | 3 | 0.1206 | 0.1503 | [0.0900, 0.3076] | 0.0777 | 0.188 | 0.673 | pass |
| H4K5ac | acf_100kb | 8 | 3 | 0.0836 | 0.1158 | [0.0604, 0.1973] | 0.0516 | 0.127 | 0.558 | pass |
| H4K5ac | top1_share | 8 | 3 | 0.1193 | 0.0952 | [0.0708, 0.2292] | 0.0455 | 0.279 | 0.782 | pass |
| H4K5ac | gc_slope | 8 | 3 | 7.8539 | 8.0607 | [5.6701, 8.2066] | 1.4827 | 0.721 | 1.000 | pass |
| H4K5ac | map_slope | 8 | 3 | -0.8068 | -0.8749 | [-1.2002, -0.6490] | 0.1762 | 0.158 | 0.606 | pass |
| H4K5ac | w1_log1p_cpm_25bp | 8 | 3 | 0.1189 | 0.1764 | [0.1425, 0.1781] | 0.0535 | 0.061 | 0.345 | pass |
| H4K5ac | w1_log1p_cpm_1kb | 8 | 3 | 0.2571 | 0.5982 | [0.5923, 1.0614] | 0.4684 | 0.018 | 0.145 | pass |
| H4K5ac | pearson_log1p_cpm_1kb | 8 | 3 | 0.6969 | 0.6271 | [0.4840, 0.6272] | 0.1202 | 0.024 | 0.176 | pass |
| H4K5ac | zero_frac | 8 | 3 | 0.6171 | 0.6161 | [0.4469, 0.7153] | n/a | n/a | n/a | report |
| H4K5ac | q50_cpm | 8 | 3 | 0.0000 | 0.0000 | [0.0000, 0.5074] | n/a | n/a | n/a | report |
| H4K5ac | q90_cpm | 8 | 3 | 1.9529 | 1.8474 | [1.7069, 2.3349] | n/a | n/a | n/a | report |
| H4K5ac | q99_cpm | 8 | 3 | 5.7124 | 4.7780 | [4.0295, 9.6224] | n/a | n/a | n/a | report |
| H4K5ac | q999_cpm | 8 | 3 | 12.5439 | 9.5561 | [6.5369, 26.7268] | n/a | n/a | n/a | report |
| H4K91ac | acf_25bp | 6 | 4 | 0.6930 | 0.7995 | [0.6465, 0.8672] | 0.0627 | 0.571 | 0.995 | pass |
| H4K91ac | acf_100bp | 6 | 4 | 0.4384 | 0.5307 | [0.5131, 0.6409] | 0.0826 | 0.205 | 0.819 | pass |
| H4K91ac | acf_1kb | 6 | 4 | 0.1741 | 0.2493 | [0.1996, 0.4546] | 0.1258 | 0.024 | 0.157 | pass |
| H4K91ac | acf_10kb | 6 | 4 | 0.1212 | 0.1771 | [0.1462, 0.2963] | 0.0856 | 0.014 | 0.114 | pass |
| H4K91ac | acf_100kb | 6 | 4 | 0.0835 | 0.1298 | [0.1099, 0.1815] | 0.0570 | 0.019 | 0.138 | pass |
| H4K91ac | top1_share | 6 | 4 | 0.0865 | 0.1042 | [0.0797, 0.2461] | 0.0477 | 0.267 | 0.890 | pass |
| H4K91ac | gc_slope | 6 | 4 | 6.0444 | 13.1656 | [8.0250, 20.3475] | 7.1372 | 0.033 | 0.214 | pass |
| H4K91ac | map_slope | 6 | 4 | -0.7541 | -0.7287 | [-1.1734, -0.6748] | 0.1398 | 0.514 | 0.990 | pass |
| H4K91ac | w1_log1p_cpm_25bp | 6 | 4 | 0.1078 | 0.1388 | [0.0944, 0.1589] | 0.0155 | 0.881 | 1.000 | pass |
| H4K91ac | w1_log1p_cpm_1kb | 6 | 4 | 0.3815 | 0.4400 | [0.2795, 0.7950] | 0.1322 | 0.919 | 1.000 | pass |
| H4K91ac | pearson_log1p_cpm_1kb | 6 | 4 | 0.6690 | 0.7352 | [0.5436, 0.7501] | 0.0538 | 0.438 | 0.986 | pass |
| H4K91ac | zero_frac | 6 | 4 | 0.5414 | 0.6229 | [0.4847, 0.7227] | n/a | n/a | n/a | report |
| H4K91ac | q50_cpm | 6 | 4 | 0.0000 | 0.0000 | [0.0000, 0.5618] | n/a | n/a | n/a | report |
| H4K91ac | q90_cpm | 6 | 4 | 1.9567 | 1.9779 | [1.9702, 2.5554] | n/a | n/a | n/a | report |
| H4K91ac | q99_cpm | 6 | 4 | 4.9947 | 5.7658 | [4.4572, 10.2445] | n/a | n/a | n/a | report |
| H4K91ac | q999_cpm | 6 | 4 | 8.3141 | 10.3774 | [7.2109, 29.5498] | n/a | n/a | n/a | report |
| chipseq-control | acf_25bp | 36 | 35 | 0.4071 | 0.3696 | [0.1606, 0.7895] | 0.0415 | 0.544 | 0.997 | pass |
| chipseq-control | acf_100bp | 36 | 35 | 0.2187 | 0.2133 | [0.1249, 0.4531] | 0.0214 | 0.789 | 1.000 | pass |
| chipseq-control | acf_1kb | 36 | 35 | 0.0612 | 0.0586 | [0.0435, 0.1483] | 0.0096 | 0.197 | 0.762 | pass |
| chipseq-control | acf_10kb | 36 | 35 | 0.0520 | 0.0472 | [0.0340, 0.1155] | 0.0072 | 0.293 | 0.900 | pass |
| chipseq-control | acf_100kb | 36 | 35 | 0.0318 | 0.0293 | [0.0181, 0.0870] | 0.0080 | 0.079 | 0.455 | pass |
| chipseq-control | top1_share | 36 | 35 | 0.0656 | 0.0593 | [0.0468, 0.0763] | 0.0044 | 0.111 | 0.569 | pass |
| chipseq-control | gc_slope | 36 | 35 | -0.0652 | 0.2971 | [-2.8959, 8.0179] | 1.4229 | 0.037 | 0.251 | pass |
| chipseq-control | map_slope | 36 | 35 | -0.6671 | -0.7308 | [-0.9348, -0.4793] | 0.0621 | 0.046 | 0.300 | pass |
| chipseq-control | w1_log1p_cpm_25bp | 36 | 35 | 0.1252 | 0.1280 | [0.1089, 0.1666] | 0.0051 | 0.703 | 1.000 | pass |
| chipseq-control | w1_log1p_cpm_1kb | 36 | 35 | 0.1249 | 0.1491 | [0.1105, 0.2605] | 0.0448 | 0.001 | 0.012 | fail |
| chipseq-control | pearson_log1p_cpm_1kb | 36 | 35 | 0.5802 | 0.6795 | [0.5553, 0.7356] | 0.0818 | 0.000 | 0.004 | fail |
| chipseq-control | zero_frac | 36 | 35 | 0.5719 | 0.5096 | [0.3794, 0.6438] | n/a | n/a | n/a | report |
| chipseq-control | q50_cpm | 36 | 35 | 0.0000 | 0.0000 | [0.0000, 0.9141] | n/a | n/a | n/a | report |
| chipseq-control | q90_cpm | 36 | 35 | 2.0553 | 1.9638 | [1.4446, 2.8638] | n/a | n/a | n/a | report |
| chipseq-control | q99_cpm | 36 | 35 | 3.7943 | 3.8962 | [2.8430, 4.9740] | n/a | n/a | n/a | report |
| chipseq-control | q999_cpm | 36 | 35 | 5.9371 | 5.0871 | [3.9075, 6.6518] | n/a | n/a | n/a | report |

| assay | syn peak log SD | real peak log SD | syn background log SD | real background log SD |
|---|---|---|---|---|
| ATAC-seq | 0.380 | 0.351 | 0.209 | 0.123 |
| DNase-seq | 0.171 | 0.325 | 0.197 | 0.208 |
| H2AFZ | 0.176 | 0.337 | 0.192 | 0.202 |
| H2AK5ac | 0.319 | 0.375 | 0.225 | 0.438 |
| H2AK9ac | n/a | n/a | n/a | n/a |
| H2BK120ac | 0.663 | 0.744 | 0.926 | 0.580 |
| H2BK12ac | 0.152 | 0.356 | 0.249 | 0.407 |
| H2BK15ac | 0.716 | 0.603 | 0.859 | 0.498 |
| H2BK20ac | n/a | n/a | n/a | n/a |
| H2BK5ac | 0.093 | 0.503 | 0.100 | 0.331 |
| H3K14ac | 0.085 | 0.192 | 0.190 | 0.245 |
| H3K23ac | 0.342 | 0.241 | 0.530 | 0.139 |
| H3K23me2 | n/a | n/a | n/a | n/a |
| H3K27ac | 0.542 | 0.551 | 0.581 | 0.544 |
| H3K27me3 | 0.349 | 0.450 | 0.425 | 0.430 |
| H3K36me3 | 0.503 | 0.446 | 0.778 | 0.473 |
| H3K4ac | 0.159 | 0.523 | 0.236 | 0.397 |
| H3K4me1 | 0.531 | 0.546 | 0.766 | 0.524 |
| H3K4me2 | 0.010 | 0.431 | 0.033 | 0.485 |
| H3K4me3 | 0.561 | 0.695 | 0.357 | 0.626 |
| H3K56ac | 0.030 | 0.510 | 0.038 | 0.262 |
| H3K79me1 | 0.237 | 0.281 | 0.160 | 0.403 |
| H3K79me2 | 0.425 | 0.614 | 0.865 | 0.613 |
| H3K9ac | 0.379 | 0.584 | 0.464 | 0.376 |
| H3K9me1 | n/a | n/a | n/a | n/a |
| H3K9me3 | 0.270 | 0.360 | 0.180 | 0.183 |
| H3T11ph | n/a | n/a | n/a | n/a |
| H4K12ac | n/a | n/a | n/a | n/a |
| H4K20me1 | n/a | n/a | n/a | n/a |
| H4K5ac | 0.285 | 0.734 | 0.387 | 0.643 |
| H4K91ac | 0.256 | 0.548 | 0.276 | 0.405 |
| chipseq-control | 0.087 | 0.167 | 0.053 | 0.117 |

| cell (assay, run type, read length, lab, platform) | support | syn | gated share | checked by nearest settings |
|---|---|---|---|---|
| ATAC-seq, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | in | 2 | 1.000 | exact |
| DNase-seq, paired-ended, 76, John Stamatoyannopoulos, UW, OBI:0002049 | extrapolation | 9 | 1.000 | nearest settings |
| H3K27ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 18 | 1.000 | nearest settings |
| H3K27me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 18 | 1.000 | nearest settings |
| H3K36me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 18 | 1.000 | nearest settings |
| H3K4me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 18 | 1.000 | nearest settings |
| H3K4me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 18 | 1.000 | nearest settings |
| H3K9me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 18 | 1.000 | nearest settings |
| H2AFZ, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 5 | 1.000 | nearest settings |
| H2AK5ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H2AK9ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H2BK120ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H2BK12ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H2BK15ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H2BK20ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H2BK5ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H3K14ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H3K18ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K23ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H3K23me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 4 | 1.000 | nearest settings |
| H3K4ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 5 | 1.000 | nearest settings |
| H3K4me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K56ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K79me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H3K79me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 5 | 1.000 | nearest settings |
| H3K9ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H3K9me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
| H3K9me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3T11ph, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H4K12ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H4K20me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H4K5ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 4 | 1.000 | nearest settings |
| H4K8ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H4K91ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
| chipseq-control, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | in | 18 | 1.000 | exact |
| ATAC-seq, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | in | 1 | 1.000 | exact |
| ATAC-seq, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002001 | in | 2 | 1.000 | nearest settings |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0000703,OBI:0002128 | in | 1 | 1.000 | exact |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0002000 | in | 7 | 1.000 | exact |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0002001 | in | 1 | 1.000 | exact |
| H2AFZ, single-ended, 36.0, Bradley Bernstein, Broad, OBI:0002001 | in | 1 | 1.000 | exact |
| H2AFZ, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H2AFZ, single-ended, 30.0, Bing Ren, UCSD, OBI:0002001 | in | 2 | 1.000 | exact |
| H2AFZ, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H2AK5ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H2AK9ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H2BK120ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H2BK120ac, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H2BK12ac, single-ended, 30.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H2BK12ac, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H2BK15ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H2BK15ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H2BK20ac, single-ended, 30.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H2BK5ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 2 | 1.000 | exact |
| H3K14ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K14ac, single-ended, 30.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K23ac, single-ended, 36.0, Bradley Bernstein, Broad, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K23ac, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H3K23me2, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 2 | 1.000 | exact |
| H3K23me2, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H3K23me2, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K27ac, single-ended, 30.0, Bing Ren, UCSD, OBI:0002001 | in | 8 | 1.000 | exact |
| H3K27ac, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K27ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 7 | 1.000 | exact |
| H3K27ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K27ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K27me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 4 | 1.000 | exact |
| H3K27me3, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 2 | 1.000 | exact |
| H3K27me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 6 | 1.000 | exact |
| H3K27me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 2 | 1.000 | exact |
| H3K27me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K27me3, single-ended, 36.0, Bradley Bernstein, Broad, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K27me3, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 2 | 1.000 | exact |
| H3K36me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 3 | 1.000 | exact |
| H3K36me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 5 | 1.000 | exact |
| H3K36me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 4 | 1.000 | exact |
| H3K36me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 2 | 1.000 | exact |
| H3K36me3, single-ended, 36.0, Bradley Bernstein, Broad, OBI:0000703 | in | 3 | 1.000 | exact |
| H3K36me3, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 3 | 1.000 | exact |
| H3K4ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 2 | 1.000 | exact |
| H3K4me1, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 4 | 1.000 | exact |
| H3K4me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 3 | 1.000 | exact |
| H3K4me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 4 | 1.000 | exact |
| H3K4me1, single-ended, 36.0, Bradley Bernstein, Broad, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K4me1, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me1, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 2 | 1.000 | exact |
| H3K4me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 3 | 1.000 | exact |
| H3K4me2, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K4me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 3 | 1.000 | exact |
| H3K4me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 6 | 1.000 | exact |
| H3K4me3, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 3 | 1.000 | nearest settings |
| H3K4me3, single-ended, 36.0, Bradley Bernstein, Broad, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K4me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 3 | 1.000 | exact |
| H3K4me3, single-ended, 30.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K4me3, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K56ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K79me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K79me1, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K79me2, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 2 | 1.000 | exact |
| H3K79me2, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 2 | 1.000 | exact |
| H3K79me2, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K9ac, single-ended, 30.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K9ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K9me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 2 | 1.000 | exact |
| H3K9me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K9me3, single-ended, 36.0, Bradley Bernstein, Broad, OBI:0000703 | in | 2 | 1.000 | exact |
| H3K9me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 2 | 1.000 | exact |
| H3K9me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 3 | 1.000 | exact |
| H3K9me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 5 | 1.000 | exact |
| H3K9me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 2 | 1.000 | exact |
| H3K9me3, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 3 | 1.000 | nearest settings |
| H3K9me3, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3T11ph, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3T11ph, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H4K12ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H4K20me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 1 | 1.000 | exact |
| H4K5ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 3 | 1.000 | exact |
| H4K5ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H4K91ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 2 | 1.000 | exact |
| H4K91ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| chipseq-control, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 10 | 1.000 | nearest settings |
| chipseq-control, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 4 | 1.000 | exact |
| chipseq-control, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 3 | 1.000 | exact |
| chipseq-control, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 1 | 1.000 | exact |

Effects: depth0.50 fail, depth0.25 fail, depth0.125 fail, nodedup fail, mapq0 fail, readlen fail, runtype not testable.
Gate detail: failing assays ['DNase-seq', 'H3K36me3', 'H3K4me3', 'H3K9me3', 'chipseq-control']; missing high-weight none; short cells 0; failed components ['depth', 'dedup', 'mapq', 'readlen']; untested components none; unwired none.
Nearest settings (D27): 0.473 of tracks gated against real tracks at the nearest settings (36 cells; relaxed axes {'depth': 2, 'read length': 171, 'run type': 170}).

Ungated share: 0.000 (37 extrapolation cells)
Calibration: calibrated (qc2 calibrated, count model calibrated, effects calibrated)
Assays passing: 3 of 8 high-weight; 10 of 32 all
Gate: fail
