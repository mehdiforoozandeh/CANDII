# QC v2 (set-level rule)

Synthetic `/project/compbio-lab/mfa76/t412/synth/v6_r5_s11/tables/synth` against real `/project/compbio-lab/mfa76/t412/data/tables/eic_v1_3_2_c3` (uniform layer, fold of 15 experiments excluded), chromosomes chr21, seed 0, calibration `/project/compbio-lab/mfa76/t412/code_v6_C24r5/tools/t412/fits/qc2_calibration.json` (alpha 0.1). Per assay, the set of synthetic tracks is compared with the set of real training tracks, both thinned to the set depth; a statistic fails when its min-p adjusted p <= alpha.

| assay | high-weight | syn | gated | real | set log2 depth | validity | marginals | correlation | count model | pass |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | no | 5 | 5 | 4 | 25.00 | pass | fail | pass | fail | fail |
| DNase-seq | yes | 18 | 18 | 16 | 24.00 | pass | fail | pass | pass | fail |
| H2AFZ | no | 10 | 10 | 5 | 23.50 | pass | fail | fail | pass | fail |
| H2AK5ac | no | 2 | 2 | 4 | 24.75 | pass | not run | not run | pass | fail |
| H2AK9ac | no | 2 | 2 | 1 | 25.00 | pass | not run | not run | fail | fail |
| H2BK120ac | no | 4 | 4 | 4 | 24.00 | pass | pass | pass | fail | fail |
| H2BK12ac | no | 4 | 4 | 4 | 23.00 | pass | pass | pass | pass | pass |
| H2BK15ac | no | 4 | 4 | 3 | 23.25 | pass | not run | not run | pass | fail |
| H2BK20ac | no | 2 | 2 | 2 | 23.75 | pass | not run | not run | pass | fail |
| H2BK5ac | no | 4 | 4 | 4 | 23.50 | pass | pass | pass | pass | pass |
| H3K14ac | no | 4 | 4 | 4 | 24.75 | pass | pass | pass | fail | fail |
| H3K23ac | no | 4 | 4 | 3 | 23.25 | pass | not run | not run | pass | fail |
| H3K23me2 | no | 8 | 8 | 2 | 24.00 | pass | not run | not run | pass | fail |
| H3K27ac | yes | 36 | 36 | 17 | 22.25 | pass | pass | pass | pass | pass |
| H3K27me3 | yes | 36 | 36 | 10 | 22.50 | pass | pass | pass | pass | pass |
| H3K36me3 | yes | 36 | 36 | 15 | 22.50 | pass | pass | pass | pass | pass |
| H3K4ac | no | 10 | 10 | 5 | 23.50 | pass | pass | pass | pass | pass |
| H3K4me1 | yes | 36 | 36 | 13 | 22.25 | pass | fail | pass | pass | fail |
| H3K4me2 | no | 2 | 2 | 6 | 23.25 | pass | not run | not run | pass | fail |
| H3K4me3 | yes | 36 | 36 | 23 | 23.50 | pass | pass | pass | pass | pass |
| H3K56ac | no | 2 | 2 | 3 | 23.75 | pass | not run | not run | pass | fail |
| H3K79me1 | no | 4 | 4 | 4 | 24.25 | pass | pass | pass | pass | pass |
| H3K79me2 | no | 10 | 10 | 5 | 23.75 | pass | pass | pass | pass | pass |
| H3K9ac | no | 4 | 4 | 6 | 23.75 | pass | pass | pass | pass | pass |
| H3K9me1 | no | 6 | 6 | 2 | 22.25 | pass | not run | not run | pass | fail |
| H3K9me3 | yes | 36 | 36 | 13 | 22.75 | pass | fail | pass | pass | fail |
| H3T11ph | no | 4 | 4 | 1 | 24.75 | pass | not run | not run | fail | fail |
| H4K12ac | no | 2 | 2 | 1 | 23.25 | pass | not run | not run | fail | fail |
| H4K20me1 | no | 2 | 2 | 2 | 24.00 | pass | not run | not run | pass | fail |
| H4K5ac | no | 8 | 8 | 3 | 23.75 | pass | pass | pass | pass | pass |
| H4K91ac | no | 6 | 6 | 3 | 24.25 | pass | fail | pass | pass | fail |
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
| DNase-seq | acf_25bp | 18 | 16 | 0.6236 | 0.5982 | [0.3978, 0.7230] | 0.0468 | 0.446 | 0.978 | pass |
| DNase-seq | acf_100bp | 18 | 16 | 0.4711 | 0.4835 | [0.3307, 0.5925] | 0.0167 | 0.967 | 1.000 | pass |
| DNase-seq | acf_1kb | 18 | 16 | 0.1856 | 0.1621 | [0.1064, 0.3056] | 0.0238 | 0.377 | 0.945 | pass |
| DNase-seq | acf_10kb | 18 | 16 | 0.0929 | 0.0743 | [0.0474, 0.1806] | 0.0212 | 0.178 | 0.693 | pass |
| DNase-seq | acf_100kb | 18 | 16 | 0.0658 | 0.0480 | [0.0282, 0.1236] | 0.0143 | 0.213 | 0.768 | pass |
| DNase-seq | top1_share | 18 | 16 | 0.1330 | 0.2079 | [0.1083, 0.3238] | 0.0743 | 0.001 | 0.012 | fail |
| DNase-seq | gc_slope | 18 | 16 | 4.4872 | 3.7705 | [1.0419, 5.8894] | 1.0334 | 0.158 | 0.650 | pass |
| DNase-seq | map_slope | 18 | 16 | -0.7724 | -0.7072 | [-0.8379, -0.5621] | 0.0716 | 0.062 | 0.327 | pass |
| DNase-seq | w1_log1p_cpm_25bp | 18 | 16 | 0.0620 | 0.0687 | [0.0431, 0.1150] | 0.0087 | 0.252 | 0.831 | pass |
| DNase-seq | w1_log1p_cpm_1kb | 18 | 16 | 0.2496 | 0.2207 | [0.1619, 0.3175] | 0.0208 | 0.683 | 0.999 | pass |
| DNase-seq | pearson_log1p_cpm_1kb | 18 | 16 | 0.6513 | 0.6431 | [0.5778, 0.7039] | 0.0159 | 0.470 | 0.982 | pass |
| DNase-seq | zero_frac | 18 | 16 | 0.5655 | 0.5494 | [0.4998, 0.6556] | n/a | n/a | n/a | report |
| DNase-seq | q50_cpm | 18 | 16 | 0.0000 | 0.0000 | [0.0000, 0.2095] | n/a | n/a | n/a | report |
| DNase-seq | q90_cpm | 18 | 16 | 1.8105 | 1.6785 | [1.5969, 1.9243] | n/a | n/a | n/a | report |
| DNase-seq | q99_cpm | 18 | 16 | 5.6657 | 6.3994 | [4.2518, 9.1566] | n/a | n/a | n/a | report |
| DNase-seq | q999_cpm | 18 | 16 | 15.4837 | 29.5149 | [12.5458, 51.0857] | n/a | n/a | n/a | report |
| H2AFZ | acf_25bp | 10 | 5 | 0.5670 | 0.5117 | [0.4304, 0.7240] | 0.0560 | 0.652 | 1.000 | pass |
| H2AFZ | acf_100bp | 10 | 5 | 0.4244 | 0.4488 | [0.2825, 0.5278] | 0.0283 | 0.960 | 1.000 | pass |
| H2AFZ | acf_1kb | 10 | 5 | 0.1501 | 0.2072 | [0.0919, 0.2960] | 0.0615 | 0.055 | 0.356 | pass |
| H2AFZ | acf_10kb | 10 | 5 | 0.0698 | 0.1075 | [0.0573, 0.1902] | 0.0496 | 0.010 | 0.087 | fail |
| H2AFZ | acf_100kb | 10 | 5 | 0.0426 | 0.0638 | [0.0352, 0.1320] | 0.0399 | 0.008 | 0.068 | fail |
| H2AFZ | top1_share | 10 | 5 | 0.1331 | 0.1402 | [0.0961, 0.1810] | 0.0106 | 0.833 | 1.000 | pass |
| H2AFZ | gc_slope | 10 | 5 | 4.0349 | 3.1351 | [0.6076, 16.6364] | 3.6024 | 0.226 | 0.864 | pass |
| H2AFZ | map_slope | 10 | 5 | -0.7388 | -0.8775 | [-0.9340, -0.6497] | 0.0735 | 0.300 | 0.936 | pass |
| H2AFZ | w1_log1p_cpm_25bp | 10 | 5 | 0.0840 | 0.1046 | [0.0836, 0.1566] | 0.0228 | 0.440 | 0.996 | pass |
| H2AFZ | w1_log1p_cpm_1kb | 10 | 5 | 0.2709 | 0.2923 | [0.2396, 0.5900] | 0.1153 | 0.108 | 0.589 | pass |
| H2AFZ | pearson_log1p_cpm_1kb | 10 | 5 | 0.5963 | 0.5715 | [0.3696, 0.5911] | 0.0760 | 0.009 | 0.083 | fail |
| H2AFZ | zero_frac | 10 | 5 | 0.6704 | 0.6378 | [0.4908, 0.7063] | n/a | n/a | n/a | report |
| H2AFZ | q50_cpm | 10 | 5 | 0.0000 | 0.0000 | [0.0000, 0.5802] | n/a | n/a | n/a | report |
| H2AFZ | q90_cpm | 10 | 5 | 2.2901 | 2.1864 | [1.5756, 2.8212] | n/a | n/a | n/a | report |
| H2AFZ | q99_cpm | 10 | 5 | 6.3535 | 5.4660 | [5.1331, 8.0707] | n/a | n/a | n/a | report |
| H2AFZ | q999_cpm | 10 | 5 | 14.7638 | 15.7131 | [9.9656, 21.1528] | n/a | n/a | n/a | report |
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
| H2BK12ac | acf_25bp | 4 | 4 | 0.7399 | 0.4965 | [0.4016, 0.5861] | 0.2333 | 0.086 | 0.429 | pass |
| H2BK12ac | acf_100bp | 4 | 4 | 0.6031 | 0.3780 | [0.2559, 0.4122] | 0.2148 | 0.143 | 0.614 | pass |
| H2BK12ac | acf_1kb | 4 | 4 | 0.2505 | 0.1929 | [0.1159, 0.2445] | 0.0755 | 0.371 | 0.971 | pass |
| H2BK12ac | acf_10kb | 4 | 4 | 0.1739 | 0.1309 | [0.0835, 0.1797] | 0.0483 | 0.314 | 0.957 | pass |
| H2BK12ac | acf_100kb | 4 | 4 | 0.1300 | 0.0879 | [0.0615, 0.1248] | 0.0436 | 0.200 | 0.743 | pass |
| H2BK12ac | top1_share | 4 | 4 | 0.1392 | 0.1289 | [0.0991, 0.1742] | 0.0139 | 0.657 | 1.000 | pass |
| H2BK12ac | gc_slope | 4 | 4 | 13.6209 | 16.3564 | [9.2808, 21.4625] | 3.0113 | 0.543 | 1.000 | pass |
| H2BK12ac | map_slope | 4 | 4 | -0.7651 | -0.7879 | [-0.7943, -0.7527] | 0.0637 | 0.543 | 1.000 | pass |
| H2BK12ac | w1_log1p_cpm_25bp | 4 | 4 | 0.1135 | 0.0810 | [0.0631, 0.1360] | 0.0205 | 0.529 | 1.000 | pass |
| H2BK12ac | w1_log1p_cpm_1kb | 4 | 4 | 0.2904 | 0.4989 | [0.4964, 0.5626] | 0.2196 | 0.043 | 0.214 | pass |
| H2BK12ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.7543 | 0.7274 | [0.7045, 0.7358] | 0.0378 | 0.314 | 0.957 | pass |
| H2BK12ac | zero_frac | 4 | 4 | 0.6792 | 0.7608 | [0.6825, 0.7971] | n/a | n/a | n/a | report |
| H2BK12ac | q50_cpm | 4 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H2BK12ac | q90_cpm | 4 | 4 | 2.1609 | 2.1277 | [1.9963, 2.7765] | n/a | n/a | n/a | report |
| H2BK12ac | q99_cpm | 4 | 4 | 6.9824 | 7.0871 | [5.8391, 8.5727] | n/a | n/a | n/a | report |
| H2BK12ac | q999_cpm | 4 | 4 | 13.7886 | 13.1325 | [8.9149, 17.1455] | n/a | n/a | n/a | report |
| H2BK15ac | acf_25bp | 4 | 3 | 0.5228 | 0.6572 | [0.3741, 0.7976] | n/a | n/a | n/a | not run |
| H2BK15ac | acf_100bp | 4 | 3 | 0.3108 | 0.3795 | [0.2089, 0.5500] | n/a | n/a | n/a | not run |
| H2BK15ac | acf_1kb | 4 | 3 | 0.1361 | 0.1937 | [0.1028, 0.3961] | n/a | n/a | n/a | not run |
| H2BK15ac | acf_10kb | 4 | 3 | 0.0938 | 0.1443 | [0.0767, 0.2938] | n/a | n/a | n/a | not run |
| H2BK15ac | acf_100kb | 4 | 3 | 0.0596 | 0.1060 | [0.0525, 0.1910] | n/a | n/a | n/a | not run |
| H2BK15ac | top1_share | 4 | 3 | 0.1310 | 0.1413 | [0.1013, 0.1599] | n/a | n/a | n/a | not run |
| H2BK15ac | gc_slope | 4 | 3 | 5.9798 | 7.1941 | [6.3445, 12.5433] | n/a | n/a | n/a | not run |
| H2BK15ac | map_slope | 4 | 3 | -0.7889 | -0.8930 | [-0.9865, -0.5970] | n/a | n/a | n/a | not run |
| H2BK15ac | w1_log1p_cpm_25bp | 4 | 3 | 0.1253 | 0.0824 | [0.0748, 0.0867] | n/a | n/a | n/a | not run |
| H2BK15ac | w1_log1p_cpm_1kb | 4 | 3 | 0.5572 | 0.4941 | [0.4743, 0.6343] | n/a | n/a | n/a | not run |
| H2BK15ac | pearson_log1p_cpm_1kb | 4 | 3 | 0.5957 | 0.5278 | [0.5236, 0.5356] | n/a | n/a | n/a | not run |
| H2BK15ac | zero_frac | 4 | 3 | 0.6923 | 0.7249 | [0.7095, 0.7652] | n/a | n/a | n/a | report |
| H2BK15ac | q50_cpm | 4 | 3 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H2BK15ac | q90_cpm | 4 | 3 | 2.3459 | 1.9484 | [1.8952, 2.4035] | n/a | n/a | n/a | report |
| H2BK15ac | q99_cpm | 4 | 3 | 6.5679 | 7.5572 | [6.0165, 8.4861] | n/a | n/a | n/a | report |
| H2BK15ac | q999_cpm | 4 | 3 | 12.6969 | 13.2251 | [10.0904, 16.7833] | n/a | n/a | n/a | report |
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
| H3K14ac | acf_25bp | 4 | 4 | 0.9250 | 0.8474 | [0.8303, 0.9038] | 0.0710 | 0.057 | 0.343 | pass |
| H3K14ac | acf_100bp | 4 | 4 | 0.7409 | 0.6339 | [0.6034, 0.6760] | 0.0968 | 0.086 | 0.429 | pass |
| H3K14ac | acf_1kb | 4 | 4 | 0.4084 | 0.3356 | [0.2841, 0.4596] | 0.0606 | 0.314 | 0.957 | pass |
| H3K14ac | acf_10kb | 4 | 4 | 0.2616 | 0.2384 | [0.1957, 0.3429] | 0.0396 | 1.000 | 1.000 | pass |
| H3K14ac | acf_100kb | 4 | 4 | 0.2050 | 0.1866 | [0.1515, 0.2506] | 0.0269 | 0.657 | 1.000 | pass |
| H3K14ac | top1_share | 4 | 4 | 0.1790 | 0.1257 | [0.0938, 0.1552] | 0.0604 | 0.029 | 0.257 | pass |
| H3K14ac | gc_slope | 4 | 4 | 19.5788 | 15.9545 | [7.8515, 22.1685] | 4.9972 | 0.429 | 1.000 | pass |
| H3K14ac | map_slope | 4 | 4 | -0.8252 | -0.8602 | [-0.9854, -0.7881] | 0.0464 | 1.000 | 1.000 | pass |
| H3K14ac | w1_log1p_cpm_25bp | 4 | 4 | 0.0734 | 0.0554 | [0.0460, 0.0931] | 0.0170 | 0.814 | 1.000 | pass |
| H3K14ac | w1_log1p_cpm_1kb | 4 | 4 | 0.3897 | 0.2187 | [0.1900, 0.3258] | 0.1925 | 0.157 | 0.600 | pass |
| H3K14ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.7989 | 0.7789 | [0.6128, 0.8083] | 0.0623 | 0.543 | 1.000 | pass |
| H3K14ac | zero_frac | 4 | 4 | 0.6258 | 0.5820 | [0.4863, 0.5989] | n/a | n/a | n/a | report |
| H3K14ac | q50_cpm | 4 | 4 | 0.0000 | 0.0000 | [0.0000, 0.4689] | n/a | n/a | n/a | report |
| H3K14ac | q90_cpm | 4 | 4 | 2.2385 | 2.1871 | [1.9849, 2.4306] | n/a | n/a | n/a | report |
| H3K14ac | q99_cpm | 4 | 4 | 8.1990 | 6.3393 | [4.6772, 7.6143] | n/a | n/a | n/a | report |
| H3K14ac | q999_cpm | 4 | 4 | 19.6977 | 13.1450 | [9.6380, 16.6601] | n/a | n/a | n/a | report |
| H3K23ac | acf_25bp | 4 | 3 | 0.6828 | 0.5513 | [0.5498, 0.5898] | n/a | n/a | n/a | not run |
| H3K23ac | acf_100bp | 4 | 3 | 0.5520 | 0.4256 | [0.3472, 0.4352] | n/a | n/a | n/a | not run |
| H3K23ac | acf_1kb | 4 | 3 | 0.2520 | 0.2054 | [0.1674, 0.2868] | n/a | n/a | n/a | not run |
| H3K23ac | acf_10kb | 4 | 3 | 0.1770 | 0.1561 | [0.1285, 0.2103] | n/a | n/a | n/a | not run |
| H3K23ac | acf_100kb | 4 | 3 | 0.1454 | 0.1269 | [0.1051, 0.1532] | n/a | n/a | n/a | not run |
| H3K23ac | top1_share | 4 | 3 | 0.1146 | 0.1205 | [0.0950, 0.1601] | n/a | n/a | n/a | not run |
| H3K23ac | gc_slope | 4 | 3 | 11.7948 | 15.1472 | [7.2923, 20.0812] | n/a | n/a | n/a | not run |
| H3K23ac | map_slope | 4 | 3 | -0.6222 | -0.8294 | [-1.0959, -0.5802] | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_25bp | 4 | 3 | 0.0942 | 0.0804 | [0.0792, 0.1329] | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_1kb | 4 | 3 | 0.2678 | 0.3451 | [0.2539, 0.3680] | n/a | n/a | n/a | not run |
| H3K23ac | pearson_log1p_cpm_1kb | 4 | 3 | 0.7797 | 0.6689 | [0.5382, 0.6862] | n/a | n/a | n/a | not run |
| H3K23ac | zero_frac | 4 | 3 | 0.6790 | 0.7586 | [0.6630, 0.7626] | n/a | n/a | n/a | report |
| H3K23ac | q50_cpm | 4 | 3 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K23ac | q90_cpm | 4 | 3 | 2.4454 | 1.9371 | [1.8356, 2.3788] | n/a | n/a | n/a | report |
| H3K23ac | q99_cpm | 4 | 3 | 6.7632 | 7.2974 | [5.1000, 7.7033] | n/a | n/a | n/a | report |
| H3K23ac | q999_cpm | 4 | 3 | 10.8588 | 11.6225 | [8.8102, 17.5814] | n/a | n/a | n/a | report |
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
| H3K27ac | acf_25bp | 36 | 17 | 0.3435 | 0.3379 | [0.1681, 0.6126] | 0.0593 | 0.404 | 0.933 | pass |
| H3K27ac | acf_100bp | 36 | 17 | 0.2508 | 0.2646 | [0.1440, 0.5765] | 0.0309 | 0.901 | 1.000 | pass |
| H3K27ac | acf_1kb | 36 | 17 | 0.1201 | 0.1287 | [0.0645, 0.3996] | 0.0284 | 0.738 | 1.000 | pass |
| H3K27ac | acf_10kb | 36 | 17 | 0.0520 | 0.0611 | [0.0326, 0.1544] | 0.0108 | 0.778 | 1.000 | pass |
| H3K27ac | acf_100kb | 36 | 17 | 0.0349 | 0.0420 | [0.0173, 0.0778] | 0.0078 | 0.659 | 0.999 | pass |
| H3K27ac | top1_share | 36 | 17 | 0.1989 | 0.2008 | [0.0957, 0.4971] | 0.0412 | 0.322 | 0.862 | pass |
| H3K27ac | gc_slope | 36 | 17 | 6.0717 | 5.4084 | [0.1785, 10.3541] | 1.4650 | 0.144 | 0.540 | pass |
| H3K27ac | map_slope | 36 | 17 | -0.6777 | -0.6566 | [-0.9363, -0.5443] | 0.0339 | 0.881 | 1.000 | pass |
| H3K27ac | w1_log1p_cpm_25bp | 36 | 17 | 0.1145 | 0.1170 | [0.0933, 0.1635] | 0.0103 | 0.643 | 0.997 | pass |
| H3K27ac | w1_log1p_cpm_1kb | 36 | 17 | 0.3217 | 0.3999 | [0.2907, 1.0846] | 0.1540 | 0.163 | 0.582 | pass |
| H3K27ac | pearson_log1p_cpm_1kb | 36 | 17 | 0.4721 | 0.4525 | [0.3706, 0.5207] | 0.0186 | 0.350 | 0.888 | pass |
| H3K27ac | zero_frac | 36 | 17 | 0.8326 | 0.7770 | [0.6849, 0.8881] | n/a | n/a | n/a | report |
| H3K27ac | q50_cpm | 36 | 17 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K27ac | q90_cpm | 36 | 17 | 2.8670 | 2.1716 | [1.3573, 3.4333] | n/a | n/a | n/a | report |
| H3K27ac | q99_cpm | 36 | 17 | 8.1433 | 7.1892 | [5.0962, 12.7265] | n/a | n/a | n/a | report |
| H3K27ac | q999_cpm | 36 | 17 | 23.5697 | 23.1360 | [10.0611, 70.2039] | n/a | n/a | n/a | report |
| H3K27me3 | acf_25bp | 36 | 10 | 0.4331 | 0.2746 | [0.1847, 0.5683] | 0.1287 | 0.022 | 0.131 | pass |
| H3K27me3 | acf_100bp | 36 | 10 | 0.3184 | 0.1969 | [0.1127, 0.5023] | 0.1048 | 0.071 | 0.364 | pass |
| H3K27me3 | acf_1kb | 36 | 10 | 0.1302 | 0.1080 | [0.0430, 0.3474] | 0.0380 | 0.561 | 0.992 | pass |
| H3K27me3 | acf_10kb | 36 | 10 | 0.0930 | 0.0722 | [0.0319, 0.2601] | 0.0274 | 0.530 | 0.990 | pass |
| H3K27me3 | acf_100kb | 36 | 10 | 0.0625 | 0.0457 | [0.0168, 0.1640] | 0.0186 | 0.515 | 0.988 | pass |
| H3K27me3 | top1_share | 36 | 10 | 0.1213 | 0.1226 | [0.0834, 0.2042] | 0.0132 | 0.577 | 0.994 | pass |
| H3K27me3 | gc_slope | 36 | 10 | 6.9462 | 7.6639 | [1.0391, 12.1722] | 1.1000 | 0.704 | 1.000 | pass |
| H3K27me3 | map_slope | 36 | 10 | -0.6622 | -0.6756 | [-0.9469, -0.5640] | 0.0599 | 0.160 | 0.646 | pass |
| H3K27me3 | w1_log1p_cpm_25bp | 36 | 10 | 0.1082 | 0.0698 | [0.0515, 0.1845] | 0.0242 | 0.072 | 0.366 | pass |
| H3K27me3 | w1_log1p_cpm_1kb | 36 | 10 | 0.2006 | 0.1593 | [0.1340, 0.8531] | 0.0803 | 0.466 | 0.974 | pass |
| H3K27me3 | pearson_log1p_cpm_1kb | 36 | 10 | 0.5752 | 0.5456 | [0.4705, 0.6316] | 0.0304 | 0.278 | 0.857 | pass |
| H3K27me3 | zero_frac | 36 | 10 | 0.7324 | 0.7875 | [0.6485, 0.8251] | n/a | n/a | n/a | report |
| H3K27me3 | q50_cpm | 36 | 10 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K27me3 | q90_cpm | 36 | 10 | 2.0973 | 2.6040 | [1.7277, 3.4303] | n/a | n/a | n/a | report |
| H3K27me3 | q99_cpm | 36 | 10 | 6.3783 | 6.6443 | [5.1193, 10.4641] | n/a | n/a | n/a | report |
| H3K27me3 | q999_cpm | 36 | 10 | 11.8872 | 11.6576 | [7.8778, 25.2946] | n/a | n/a | n/a | report |
| H3K36me3 | acf_25bp | 36 | 15 | 0.4207 | 0.4081 | [0.1835, 0.5832] | 0.1243 | 0.067 | 0.305 | pass |
| H3K36me3 | acf_100bp | 36 | 15 | 0.3272 | 0.2878 | [0.1462, 0.5190] | 0.1157 | 0.082 | 0.361 | pass |
| H3K36me3 | acf_1kb | 36 | 15 | 0.1723 | 0.1759 | [0.0677, 0.4202] | 0.0814 | 0.222 | 0.709 | pass |
| H3K36me3 | acf_10kb | 36 | 15 | 0.1300 | 0.1335 | [0.0527, 0.3234] | 0.0512 | 0.309 | 0.838 | pass |
| H3K36me3 | acf_100kb | 36 | 15 | 0.0782 | 0.0711 | [0.0268, 0.1474] | 0.0291 | 0.158 | 0.579 | pass |
| H3K36me3 | top1_share | 36 | 15 | 0.1273 | 0.1350 | [0.0802, 0.2149] | 0.0182 | 0.385 | 0.908 | pass |
| H3K36me3 | gc_slope | 36 | 15 | 6.3819 | 6.8373 | [-0.6266, 10.6042] | 1.5014 | 0.197 | 0.659 | pass |
| H3K36me3 | map_slope | 36 | 15 | -0.6530 | -0.7650 | [-1.0495, -0.6008] | 0.0881 | 0.028 | 0.145 | pass |
| H3K36me3 | w1_log1p_cpm_25bp | 36 | 15 | 0.0922 | 0.0872 | [0.0704, 0.1867] | 0.0112 | 0.445 | 0.944 | pass |
| H3K36me3 | w1_log1p_cpm_1kb | 36 | 15 | 0.3098 | 0.3404 | [0.2527, 0.7441] | 0.2184 | 0.103 | 0.431 | pass |
| H3K36me3 | pearson_log1p_cpm_1kb | 36 | 15 | 0.5567 | 0.5563 | [0.4381, 0.6063] | 0.0185 | 0.808 | 1.000 | pass |
| H3K36me3 | zero_frac | 36 | 15 | 0.7612 | 0.7813 | [0.6479, 0.8435] | n/a | n/a | n/a | report |
| H3K36me3 | q50_cpm | 36 | 15 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K36me3 | q90_cpm | 36 | 15 | 1.9514 | 2.3547 | [1.6724, 3.4454] | n/a | n/a | n/a | report |
| H3K36me3 | q99_cpm | 36 | 15 | 7.2599 | 7.2961 | [4.6378, 11.1665] | n/a | n/a | n/a | report |
| H3K36me3 | q999_cpm | 36 | 15 | 12.3098 | 14.1283 | [7.3073, 20.7832] | n/a | n/a | n/a | report |
| H3K4ac | acf_25bp | 10 | 5 | 0.6322 | 0.6229 | [0.4688, 0.7250] | 0.0566 | 0.684 | 1.000 | pass |
| H3K4ac | acf_100bp | 10 | 5 | 0.4193 | 0.4616 | [0.3592, 0.5847] | 0.0564 | 0.833 | 1.000 | pass |
| H3K4ac | acf_1kb | 10 | 5 | 0.2018 | 0.2336 | [0.1510, 0.4282] | 0.0438 | 0.730 | 1.000 | pass |
| H3K4ac | acf_10kb | 10 | 5 | 0.1330 | 0.1777 | [0.1133, 0.2774] | 0.0382 | 0.355 | 0.953 | pass |
| H3K4ac | acf_100kb | 10 | 5 | 0.0989 | 0.1203 | [0.0854, 0.1732] | 0.0244 | 0.475 | 0.991 | pass |
| H3K4ac | top1_share | 10 | 5 | 0.1206 | 0.1169 | [0.0679, 0.2308] | 0.0412 | 0.069 | 0.406 | pass |
| H3K4ac | gc_slope | 10 | 5 | 10.6880 | 10.6955 | [8.2685, 17.1450] | 1.9076 | 0.479 | 0.991 | pass |
| H3K4ac | map_slope | 10 | 5 | -0.7984 | -0.7508 | [-1.1851, -0.6441] | 0.1110 | 0.563 | 0.998 | pass |
| H3K4ac | w1_log1p_cpm_25bp | 10 | 5 | 0.1017 | 0.1376 | [0.1105, 0.1670] | 0.0331 | 0.199 | 0.799 | pass |
| H3K4ac | w1_log1p_cpm_1kb | 10 | 5 | 0.3406 | 0.4265 | [0.3712, 0.8624] | 0.1720 | 0.177 | 0.744 | pass |
| H3K4ac | pearson_log1p_cpm_1kb | 10 | 5 | 0.7454 | 0.7546 | [0.5706, 0.7698] | 0.0452 | 0.191 | 0.776 | pass |
| H3K4ac | zero_frac | 10 | 5 | 0.6742 | 0.6851 | [0.4848, 0.7685] | n/a | n/a | n/a | report |
| H3K4ac | q50_cpm | 10 | 5 | 0.0000 | 0.0000 | [0.0000, 0.5406] | n/a | n/a | n/a | report |
| H3K4ac | q90_cpm | 10 | 5 | 2.6294 | 2.2807 | [1.5326, 2.7861] | n/a | n/a | n/a | report |
| H3K4ac | q99_cpm | 10 | 5 | 5.7658 | 6.7524 | [4.1560, 10.4207] | n/a | n/a | n/a | report |
| H3K4ac | q999_cpm | 10 | 5 | 12.1857 | 12.1543 | [6.2339, 25.6307] | n/a | n/a | n/a | report |
| H3K4me1 | acf_25bp | 36 | 13 | 0.3883 | 0.3969 | [0.1306, 0.5998] | 0.0682 | 0.501 | 0.982 | pass |
| H3K4me1 | acf_100bp | 36 | 13 | 0.2886 | 0.2877 | [0.1082, 0.5642] | 0.0615 | 0.598 | 0.993 | pass |
| H3K4me1 | acf_1kb | 36 | 13 | 0.1594 | 0.1636 | [0.0523, 0.3919] | 0.0473 | 0.535 | 0.989 | pass |
| H3K4me1 | acf_10kb | 36 | 13 | 0.0869 | 0.0798 | [0.0316, 0.2012] | 0.0210 | 0.673 | 0.999 | pass |
| H3K4me1 | acf_100kb | 36 | 13 | 0.0523 | 0.0532 | [0.0136, 0.1330] | 0.0172 | 0.529 | 0.987 | pass |
| H3K4me1 | top1_share | 36 | 13 | 0.1457 | 0.1779 | [0.0835, 0.3315] | 0.0428 | 0.018 | 0.093 | fail |
| H3K4me1 | gc_slope | 36 | 13 | 5.6645 | 4.9152 | [-1.1036, 12.4301] | 1.0844 | 0.647 | 0.998 | pass |
| H3K4me1 | map_slope | 36 | 13 | -0.6795 | -0.7754 | [-1.0502, -0.5318] | 0.1284 | 0.002 | 0.014 | fail |
| H3K4me1 | w1_log1p_cpm_25bp | 36 | 13 | 0.0867 | 0.0740 | [0.0647, 0.1989] | 0.0166 | 0.159 | 0.604 | pass |
| H3K4me1 | w1_log1p_cpm_1kb | 36 | 13 | 0.5731 | 0.4639 | [0.3870, 0.8152] | 0.0673 | 0.724 | 1.000 | pass |
| H3K4me1 | pearson_log1p_cpm_1kb | 36 | 13 | 0.4993 | 0.4282 | [0.3761, 0.4830] | 0.0581 | 0.040 | 0.194 | pass |
| H3K4me1 | zero_frac | 36 | 13 | 0.8037 | 0.8269 | [0.6926, 0.8580] | n/a | n/a | n/a | report |
| H3K4me1 | q50_cpm | 36 | 13 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me1 | q90_cpm | 36 | 13 | 2.4784 | 2.5920 | [1.8806, 3.5516] | n/a | n/a | n/a | report |
| H3K4me1 | q99_cpm | 36 | 13 | 7.4366 | 9.2929 | [4.9285, 13.7456] | n/a | n/a | n/a | report |
| H3K4me1 | q999_cpm | 36 | 13 | 14.1071 | 17.9622 | [7.5833, 38.4887] | n/a | n/a | n/a | report |
| H3K4me2 | acf_25bp | 2 | 6 | 0.5194 | 0.7597 | [0.4433, 0.8374] | n/a | n/a | n/a | not run |
| H3K4me2 | acf_100bp | 2 | 6 | 0.4038 | 0.6612 | [0.3308, 0.7941] | n/a | n/a | n/a | not run |
| H3K4me2 | acf_1kb | 2 | 6 | 0.2289 | 0.3839 | [0.1654, 0.5053] | n/a | n/a | n/a | not run |
| H3K4me2 | acf_10kb | 2 | 6 | 0.0710 | 0.1225 | [0.0655, 0.1442] | n/a | n/a | n/a | not run |
| H3K4me2 | acf_100kb | 2 | 6 | 0.0497 | 0.0717 | [0.0429, 0.0901] | n/a | n/a | n/a | not run |
| H3K4me2 | top1_share | 2 | 6 | 0.2441 | 0.3702 | [0.1913, 0.4937] | n/a | n/a | n/a | not run |
| H3K4me2 | gc_slope | 2 | 6 | 6.5030 | 7.5937 | [4.7648, 8.0377] | n/a | n/a | n/a | not run |
| H3K4me2 | map_slope | 2 | 6 | -0.6521 | -0.7203 | [-0.9869, -0.4513] | n/a | n/a | n/a | not run |
| H3K4me2 | w1_log1p_cpm_25bp | 2 | 6 | 0.0930 | 0.1027 | [0.0773, 0.1427] | n/a | n/a | n/a | not run |
| H3K4me2 | w1_log1p_cpm_1kb | 2 | 6 | 0.5363 | 0.3953 | [0.3390, 0.7696] | n/a | n/a | n/a | not run |
| H3K4me2 | pearson_log1p_cpm_1kb | 2 | 6 | 0.5692 | 0.4512 | [0.4367, 0.4725] | n/a | n/a | n/a | not run |
| H3K4me2 | zero_frac | 2 | 6 | 0.7661 | 0.7445 | [0.6451, 0.8398] | n/a | n/a | n/a | report |
| H3K4me2 | q50_cpm | 2 | 6 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me2 | q90_cpm | 2 | 6 | 1.7599 | 1.2036 | [1.1119, 1.8928] | n/a | n/a | n/a | report |
| H3K4me2 | q99_cpm | 2 | 6 | 8.7994 | 13.2395 | [7.3843, 15.5534] | n/a | n/a | n/a | report |
| H3K4me2 | q999_cpm | 2 | 6 | 30.8778 | 43.7614 | [22.4687, 61.6077] | n/a | n/a | n/a | report |
| H3K4me3 | acf_25bp | 36 | 23 | 0.6848 | 0.5858 | [0.3329, 0.8314] | 0.0716 | 0.124 | 0.562 | pass |
| H3K4me3 | acf_100bp | 36 | 23 | 0.5191 | 0.4887 | [0.2727, 0.6885] | 0.0294 | 0.885 | 1.000 | pass |
| H3K4me3 | acf_1kb | 36 | 23 | 0.1994 | 0.2330 | [0.0690, 0.4074] | 0.0169 | 0.949 | 1.000 | pass |
| H3K4me3 | acf_10kb | 36 | 23 | 0.0445 | 0.0462 | [0.0247, 0.0938] | 0.0068 | 0.227 | 0.792 | pass |
| H3K4me3 | acf_100kb | 36 | 23 | 0.0365 | 0.0307 | [0.0162, 0.0779] | 0.0063 | 0.209 | 0.760 | pass |
| H3K4me3 | top1_share | 36 | 23 | 0.2997 | 0.3292 | [0.0802, 0.7529] | 0.0681 | 0.321 | 0.918 | pass |
| H3K4me3 | gc_slope | 36 | 23 | 6.2909 | 6.7022 | [0.1433, 12.2869] | 1.5648 | 0.134 | 0.585 | pass |
| H3K4me3 | map_slope | 36 | 23 | -0.5359 | -0.5774 | [-0.8344, -0.4095] | 0.0436 | 0.252 | 0.830 | pass |
| H3K4me3 | w1_log1p_cpm_25bp | 36 | 23 | 0.1516 | 0.1793 | [0.1259, 0.2080] | 0.0238 | 0.017 | 0.112 | pass |
| H3K4me3 | w1_log1p_cpm_1kb | 36 | 23 | 0.4340 | 0.5463 | [0.3952, 1.2515] | 0.1576 | 0.074 | 0.389 | pass |
| H3K4me3 | pearson_log1p_cpm_1kb | 36 | 23 | 0.4822 | 0.4692 | [0.3634, 0.5431] | 0.0171 | 0.643 | 1.000 | pass |
| H3K4me3 | zero_frac | 36 | 23 | 0.6557 | 0.6763 | [0.4608, 0.8896] | n/a | n/a | n/a | report |
| H3K4me3 | q50_cpm | 36 | 23 | 0.0000 | 0.0000 | [0.0000, 0.8487] | n/a | n/a | n/a | report |
| H3K4me3 | q90_cpm | 36 | 23 | 1.5290 | 1.5980 | [0.9527, 2.2374] | n/a | n/a | n/a | report |
| H3K4me3 | q99_cpm | 36 | 23 | 5.2141 | 5.3065 | [3.2102, 8.8292] | n/a | n/a | n/a | report |
| H3K4me3 | q999_cpm | 36 | 23 | 48.9784 | 49.5420 | [10.4109, 145.7832] | n/a | n/a | n/a | report |
| H3K56ac | acf_25bp | 2 | 3 | 0.6420 | 0.7179 | [0.5422, 0.8606] | n/a | n/a | n/a | not run |
| H3K56ac | acf_100bp | 2 | 3 | 0.4231 | 0.5153 | [0.3323, 0.6169] | n/a | n/a | n/a | not run |
| H3K56ac | acf_1kb | 2 | 3 | 0.1232 | 0.2318 | [0.1014, 0.2598] | n/a | n/a | n/a | not run |
| H3K56ac | acf_10kb | 2 | 3 | 0.0827 | 0.1483 | [0.0656, 0.1726] | n/a | n/a | n/a | not run |
| H3K56ac | acf_100kb | 2 | 3 | 0.0569 | 0.0985 | [0.0442, 0.1312] | n/a | n/a | n/a | not run |
| H3K56ac | top1_share | 2 | 3 | 0.0780 | 0.0775 | [0.0641, 0.1807] | n/a | n/a | n/a | not run |
| H3K56ac | gc_slope | 2 | 3 | 4.4147 | 5.4064 | [4.0824, 7.0398] | n/a | n/a | n/a | not run |
| H3K56ac | map_slope | 2 | 3 | -0.7188 | -0.7372 | [-1.0918, -0.5800] | n/a | n/a | n/a | not run |
| H3K56ac | w1_log1p_cpm_25bp | 2 | 3 | 0.1052 | 0.1422 | [0.1303, 0.1524] | n/a | n/a | n/a | not run |
| H3K56ac | w1_log1p_cpm_1kb | 2 | 3 | 0.1401 | 0.4010 | [0.3186, 0.4639] | n/a | n/a | n/a | not run |
| H3K56ac | pearson_log1p_cpm_1kb | 2 | 3 | 0.6962 | 0.6269 | [0.5520, 0.6343] | n/a | n/a | n/a | not run |
| H3K56ac | zero_frac | 2 | 3 | 0.5051 | 0.5433 | [0.4176, 0.6549] | n/a | n/a | n/a | report |
| H3K56ac | q50_cpm | 2 | 3 | 0.2577 | 0.0000 | [0.0000, 0.4789] | n/a | n/a | n/a | report |
| H3K56ac | q90_cpm | 2 | 3 | 2.2434 | 2.1286 | [2.0103, 2.3257] | n/a | n/a | n/a | report |
| H3K56ac | q99_cpm | 2 | 3 | 4.4869 | 3.9943 | [3.7520, 6.7379] | n/a | n/a | n/a | report |
| H3K56ac | q999_cpm | 2 | 3 | 7.5943 | 7.9886 | [6.0671, 21.9271] | n/a | n/a | n/a | report |
| H3K79me1 | acf_25bp | 4 | 4 | 0.6852 | 0.8350 | [0.7832, 0.8842] | 0.1701 | 0.057 | 0.271 | pass |
| H3K79me1 | acf_100bp | 4 | 4 | 0.4517 | 0.6488 | [0.5654, 0.7580] | 0.1889 | 0.200 | 0.686 | pass |
| H3K79me1 | acf_1kb | 4 | 4 | 0.1105 | 0.3404 | [0.2606, 0.5457] | 0.2455 | 0.029 | 0.129 | pass |
| H3K79me1 | acf_10kb | 4 | 4 | 0.0912 | 0.2499 | [0.2100, 0.4652] | 0.1927 | 0.029 | 0.129 | pass |
| H3K79me1 | acf_100kb | 4 | 4 | 0.0531 | 0.1620 | [0.1349, 0.2624] | 0.1189 | 0.029 | 0.129 | pass |
| H3K79me1 | top1_share | 4 | 4 | 0.0518 | 0.1011 | [0.0700, 0.1661] | 0.0588 | 0.029 | 0.129 | pass |
| H3K79me1 | gc_slope | 4 | 4 | 0.2653 | 7.2045 | [6.4880, 16.3737] | 9.3771 | 0.029 | 0.129 | pass |
| H3K79me1 | map_slope | 4 | 4 | -0.6683 | -0.8228 | [-0.9151, -0.6588] | 0.1302 | 0.257 | 0.786 | pass |
| H3K79me1 | w1_log1p_cpm_25bp | 4 | 4 | 0.1391 | 0.1446 | [0.1265, 0.1635] | 0.0121 | 0.900 | 1.000 | pass |
| H3K79me1 | w1_log1p_cpm_1kb | 4 | 4 | 0.5429 | 0.5900 | [0.5698, 0.7004] | 0.0651 | 0.857 | 1.000 | pass |
| H3K79me1 | pearson_log1p_cpm_1kb | 4 | 4 | 0.4598 | 0.6654 | [0.6125, 0.6834] | 0.1929 | 0.029 | 0.129 | pass |
| H3K79me1 | zero_frac | 4 | 4 | 0.3595 | 0.5209 | [0.3918, 0.6354] | n/a | n/a | n/a | report |
| H3K79me1 | q50_cpm | 4 | 4 | 0.5604 | 0.2487 | [0.0000, 0.6193] | n/a | n/a | n/a | report |
| H3K79me1 | q90_cpm | 4 | 4 | 1.8038 | 1.9218 | [1.7159, 1.9797] | n/a | n/a | n/a | report |
| H3K79me1 | q99_cpm | 4 | 4 | 3.2471 | 5.7648 | [4.0554, 7.4814] | n/a | n/a | n/a | report |
| H3K79me1 | q999_cpm | 4 | 4 | 4.5953 | 9.2877 | [6.5540, 18.8619] | n/a | n/a | n/a | report |
| H3K79me2 | acf_25bp | 10 | 5 | 0.8347 | 0.6671 | [0.5468, 0.7945] | 0.1316 | 0.087 | 0.423 | pass |
| H3K79me2 | acf_100bp | 10 | 5 | 0.6348 | 0.4924 | [0.4851, 0.7175] | 0.1068 | 0.410 | 0.964 | pass |
| H3K79me2 | acf_1kb | 10 | 5 | 0.4537 | 0.3484 | [0.2398, 0.6277] | 0.0596 | 0.863 | 1.000 | pass |
| H3K79me2 | acf_10kb | 10 | 5 | 0.3241 | 0.2308 | [0.1759, 0.4802] | 0.0383 | 0.875 | 1.000 | pass |
| H3K79me2 | acf_100kb | 10 | 5 | 0.1345 | 0.1316 | [0.0679, 0.1849] | 0.0184 | 0.923 | 1.000 | pass |
| H3K79me2 | top1_share | 10 | 5 | 0.1984 | 0.1732 | [0.0834, 0.2887] | 0.0196 | 0.926 | 1.000 | pass |
| H3K79me2 | gc_slope | 10 | 5 | 5.7247 | 5.0350 | [-0.5366, 16.1012] | 4.1074 | 0.059 | 0.307 | pass |
| H3K79me2 | map_slope | 10 | 5 | -0.6677 | -0.7499 | [-0.9600, -0.6002] | 0.0951 | 0.431 | 0.975 | pass |
| H3K79me2 | w1_log1p_cpm_25bp | 10 | 5 | 0.1249 | 0.1605 | [0.1266, 0.1854] | 0.0301 | 0.297 | 0.876 | pass |
| H3K79me2 | w1_log1p_cpm_1kb | 10 | 5 | 0.4501 | 0.7083 | [0.5579, 0.7734] | 0.2255 | 0.283 | 0.860 | pass |
| H3K79me2 | pearson_log1p_cpm_1kb | 10 | 5 | 0.6141 | 0.5505 | [0.4455, 0.6060] | 0.0784 | 0.049 | 0.271 | pass |
| H3K79me2 | zero_frac | 10 | 5 | 0.6193 | 0.6563 | [0.4300, 0.7441] | n/a | n/a | n/a | report |
| H3K79me2 | q50_cpm | 10 | 5 | 0.0000 | 0.0000 | [0.0000, 0.7262] | n/a | n/a | n/a | report |
| H3K79me2 | q90_cpm | 10 | 5 | 1.7414 | 1.7155 | [1.1162, 2.1270] | n/a | n/a | n/a | report |
| H3K79me2 | q99_cpm | 10 | 5 | 9.0428 | 6.0195 | [4.0791, 13.4720] | n/a | n/a | n/a | report |
| H3K79me2 | q999_cpm | 10 | 5 | 22.3452 | 21.0684 | [8.3776, 30.9336] | n/a | n/a | n/a | report |
| H3K9ac | acf_25bp | 4 | 6 | 0.5779 | 0.6881 | [0.4139, 0.7695] | 0.1191 | 0.195 | 0.776 | pass |
| H3K9ac | acf_100bp | 4 | 6 | 0.3271 | 0.4952 | [0.2680, 0.6840] | 0.1414 | 0.219 | 0.810 | pass |
| H3K9ac | acf_1kb | 4 | 6 | 0.1643 | 0.1979 | [0.1172, 0.4424] | 0.0828 | 0.414 | 0.967 | pass |
| H3K9ac | acf_10kb | 4 | 6 | 0.0784 | 0.0799 | [0.0559, 0.2531] | 0.0350 | 0.895 | 1.000 | pass |
| H3K9ac | acf_100kb | 4 | 6 | 0.0623 | 0.0638 | [0.0392, 0.2026] | 0.0302 | 0.957 | 1.000 | pass |
| H3K9ac | top1_share | 4 | 6 | 0.1633 | 0.1803 | [0.0927, 0.4016] | 0.0716 | 0.529 | 1.000 | pass |
| H3K9ac | gc_slope | 4 | 6 | 6.2340 | 6.4181 | [4.7218, 10.7229] | 0.7162 | 0.871 | 1.000 | pass |
| H3K9ac | map_slope | 4 | 6 | -0.7690 | -0.6855 | [-0.8518, -0.5082] | 0.0715 | 0.762 | 1.000 | pass |
| H3K9ac | w1_log1p_cpm_25bp | 4 | 6 | 0.0952 | 0.0873 | [0.0819, 0.1281] | 0.0119 | 0.852 | 1.000 | pass |
| H3K9ac | w1_log1p_cpm_1kb | 4 | 6 | 0.2969 | 0.4326 | [0.3665, 0.6132] | 0.1530 | 0.190 | 0.767 | pass |
| H3K9ac | pearson_log1p_cpm_1kb | 4 | 6 | 0.6458 | 0.5767 | [0.5057, 0.6391] | 0.0640 | 0.062 | 0.362 | pass |
| H3K9ac | zero_frac | 4 | 6 | 0.7116 | 0.6425 | [0.5720, 0.6705] | n/a | n/a | n/a | report |
| H3K9ac | q50_cpm | 4 | 6 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K9ac | q90_cpm | 4 | 6 | 1.9996 | 2.0358 | [1.4148, 2.6625] | n/a | n/a | n/a | report |
| H3K9ac | q99_cpm | 4 | 6 | 6.1983 | 6.5231 | [4.3062, 9.0771] | n/a | n/a | n/a | report |
| H3K9ac | q999_cpm | 4 | 6 | 20.7350 | 26.5346 | [10.1369, 56.6780] | n/a | n/a | n/a | report |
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
| H3K9me3 | acf_25bp | 36 | 13 | 0.3885 | 0.3243 | [0.1754, 0.5948] | 0.0709 | 0.356 | 0.963 | pass |
| H3K9me3 | acf_100bp | 36 | 13 | 0.2644 | 0.2240 | [0.1049, 0.4905] | 0.0436 | 0.522 | 0.998 | pass |
| H3K9me3 | acf_1kb | 36 | 13 | 0.0584 | 0.1041 | [0.0473, 0.2033] | 0.0311 | 0.069 | 0.417 | pass |
| H3K9me3 | acf_10kb | 36 | 13 | 0.0313 | 0.0577 | [0.0310, 0.1095] | 0.0276 | 0.001 | 0.008 | fail |
| H3K9me3 | acf_100kb | 36 | 13 | 0.0145 | 0.0358 | [0.0159, 0.0609] | 0.0206 | 0.000 | 0.004 | fail |
| H3K9me3 | top1_share | 36 | 13 | 0.0953 | 0.0982 | [0.0614, 0.1273] | 0.0094 | 0.140 | 0.656 | pass |
| H3K9me3 | gc_slope | 36 | 13 | -0.0530 | 0.1892 | [-3.2596, 10.0397] | 2.8013 | 0.005 | 0.044 | fail |
| H3K9me3 | map_slope | 36 | 13 | -0.5808 | -0.5124 | [-0.7693, -0.3308] | 0.0479 | 0.369 | 0.972 | pass |
| H3K9me3 | w1_log1p_cpm_25bp | 36 | 13 | 0.1218 | 0.1365 | [0.1115, 0.1918] | 0.0228 | 0.086 | 0.493 | pass |
| H3K9me3 | w1_log1p_cpm_1kb | 36 | 13 | 0.1914 | 0.2044 | [0.1622, 0.2947] | 0.0371 | 0.722 | 1.000 | pass |
| H3K9me3 | pearson_log1p_cpm_1kb | 36 | 13 | 0.4609 | 0.4660 | [0.3437, 0.5282] | 0.0214 | 0.732 | 1.000 | pass |
| H3K9me3 | zero_frac | 36 | 13 | 0.7100 | 0.6904 | [0.5283, 0.7741] | n/a | n/a | n/a | report |
| H3K9me3 | q50_cpm | 36 | 13 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K9me3 | q90_cpm | 36 | 13 | 2.1319 | 2.0579 | [1.7024, 2.5620] | n/a | n/a | n/a | report |
| H3K9me3 | q99_cpm | 36 | 13 | 5.1526 | 5.5914 | [3.9234, 7.2531] | n/a | n/a | n/a | report |
| H3K9me3 | q999_cpm | 36 | 13 | 8.7292 | 9.3165 | [5.0494, 13.4380] | n/a | n/a | n/a | report |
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
| H4K5ac | acf_25bp | 8 | 3 | 0.6682 | 0.6229 | [0.4788, 0.7595] | 0.0610 | 0.655 | 1.000 | pass |
| H4K5ac | acf_100bp | 8 | 3 | 0.4671 | 0.5220 | [0.2720, 0.6375] | 0.0910 | 0.521 | 0.994 | pass |
| H4K5ac | acf_1kb | 8 | 3 | 0.2050 | 0.1865 | [0.1330, 0.4521] | 0.0968 | 0.364 | 0.909 | pass |
| H4K5ac | acf_10kb | 8 | 3 | 0.1212 | 0.1368 | [0.0800, 0.2886] | 0.0683 | 0.255 | 0.818 | pass |
| H4K5ac | acf_100kb | 8 | 3 | 0.0875 | 0.1057 | [0.0542, 0.1839] | 0.0450 | 0.236 | 0.776 | pass |
| H4K5ac | top1_share | 8 | 3 | 0.1276 | 0.0999 | [0.0736, 0.2312] | 0.0446 | 0.321 | 0.891 | pass |
| H4K5ac | gc_slope | 8 | 3 | 8.1235 | 8.0481 | [5.6696, 8.2187] | 1.6298 | 0.764 | 1.000 | pass |
| H4K5ac | map_slope | 8 | 3 | -0.7890 | -0.8963 | [-1.1756, -0.6667] | 0.1614 | 0.285 | 0.848 | pass |
| H4K5ac | w1_log1p_cpm_25bp | 8 | 3 | 0.1090 | 0.1709 | [0.1444, 0.1789] | 0.0578 | 0.067 | 0.382 | pass |
| H4K5ac | w1_log1p_cpm_1kb | 8 | 3 | 0.2819 | 0.5968 | [0.5915, 1.0602] | 0.4367 | 0.018 | 0.145 | pass |
| H4K5ac | pearson_log1p_cpm_1kb | 8 | 3 | 0.6762 | 0.6190 | [0.4787, 0.6206] | 0.1000 | 0.115 | 0.558 | pass |
| H4K5ac | zero_frac | 8 | 3 | 0.6644 | 0.6575 | [0.4893, 0.7400] | n/a | n/a | n/a | report |
| H4K5ac | q50_cpm | 8 | 3 | 0.0000 | 0.0000 | [0.0000, 0.6031] | n/a | n/a | n/a | report |
| H4K5ac | q90_cpm | 8 | 3 | 2.5789 | 2.1982 | [2.0291, 2.7794] | n/a | n/a | n/a | report |
| H4K5ac | q99_cpm | 8 | 3 | 6.3749 | 5.6878 | [4.1873, 10.4608] | n/a | n/a | n/a | report |
| H4K5ac | q999_cpm | 8 | 3 | 13.6611 | 9.9537 | [7.0263, 26.7145] | n/a | n/a | n/a | report |
| H4K91ac | acf_25bp | 6 | 3 | 0.6924 | 0.8084 | [0.6974, 0.9033] | 0.1158 | 0.095 | 0.452 | pass |
| H4K91ac | acf_100bp | 6 | 3 | 0.4692 | 0.5572 | [0.5568, 0.6745] | 0.1218 | 0.012 | 0.071 | fail |
| H4K91ac | acf_1kb | 6 | 3 | 0.1794 | 0.2786 | [0.2607, 0.4876] | 0.1707 | 0.012 | 0.071 | fail |
| H4K91ac | acf_10kb | 6 | 3 | 0.1272 | 0.2051 | [0.1812, 0.3188] | 0.1136 | 0.012 | 0.071 | fail |
| H4K91ac | acf_100kb | 6 | 3 | 0.0855 | 0.1571 | [0.1238, 0.1954] | 0.0725 | 0.012 | 0.071 | fail |
| H4K91ac | top1_share | 6 | 3 | 0.0908 | 0.1251 | [0.0820, 0.2510] | 0.0684 | 0.095 | 0.452 | pass |
| H4K91ac | gc_slope | 6 | 3 | 6.7201 | 9.5658 | [7.9217, 19.9642] | 6.5313 | 0.024 | 0.119 | pass |
| H4K91ac | map_slope | 6 | 3 | -0.7499 | -0.7095 | [-1.2321, -0.6758] | 0.2080 | 0.310 | 0.869 | pass |
| H4K91ac | w1_log1p_cpm_25bp | 6 | 3 | 0.1216 | 0.1475 | [0.1240, 0.1725] | 0.0147 | 0.881 | 1.000 | pass |
| H4K91ac | w1_log1p_cpm_1kb | 6 | 3 | 0.4136 | 0.7452 | [0.5582, 0.8341] | 0.2469 | 0.440 | 0.988 | pass |
| H4K91ac | pearson_log1p_cpm_1kb | 6 | 3 | 0.6981 | 0.6256 | [0.5430, 0.6454] | 0.0923 | 0.071 | 0.369 | pass |
| H4K91ac | zero_frac | 6 | 3 | 0.5151 | 0.6317 | [0.4438, 0.7004] | n/a | n/a | n/a | report |
| H4K91ac | q50_cpm | 6 | 3 | 0.2656 | 0.0000 | [0.0000, 0.5001] | n/a | n/a | n/a | report |
| H4K91ac | q90_cpm | 6 | 3 | 2.0950 | 1.6669 | [1.6589, 2.4045] | n/a | n/a | n/a | report |
| H4K91ac | q99_cpm | 6 | 3 | 4.8883 | 6.6304 | [4.1636, 10.3621] | n/a | n/a | n/a | report |
| H4K91ac | q999_cpm | 6 | 3 | 9.0621 | 13.2608 | [8.3271, 30.4233] | n/a | n/a | n/a | report |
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
| DNase-seq | 0.198 | 0.325 | 0.213 | 0.208 |
| H2AFZ | 0.166 | 0.337 | 0.182 | 0.202 |
| H2AK5ac | 0.319 | 0.375 | 0.225 | 0.438 |
| H2AK9ac | n/a | n/a | n/a | n/a |
| H2BK120ac | 0.663 | 0.744 | 0.926 | 0.580 |
| H2BK12ac | 0.145 | 0.358 | 0.261 | 0.406 |
| H2BK15ac | 0.695 | 0.603 | 0.858 | 0.498 |
| H2BK20ac | n/a | n/a | n/a | n/a |
| H2BK5ac | 0.093 | 0.503 | 0.100 | 0.331 |
| H3K14ac | 0.099 | 0.192 | 0.254 | 0.245 |
| H3K23ac | 0.327 | 0.239 | 0.476 | 0.140 |
| H3K23me2 | n/a | n/a | n/a | n/a |
| H3K27ac | 0.546 | 0.550 | 0.567 | 0.542 |
| H3K27me3 | 0.363 | 0.450 | 0.429 | 0.430 |
| H3K36me3 | 0.508 | 0.446 | 0.823 | 0.473 |
| H3K4ac | 0.186 | 0.525 | 0.290 | 0.400 |
| H3K4me1 | 0.550 | 0.546 | 0.858 | 0.524 |
| H3K4me2 | 0.158 | 0.431 | 0.232 | 0.485 |
| H3K4me3 | 0.570 | 0.695 | 0.450 | 0.626 |
| H3K56ac | 0.028 | 0.510 | 0.035 | 0.262 |
| H3K79me1 | 0.213 | 0.281 | 0.147 | 0.403 |
| H3K79me2 | 0.438 | 0.615 | 0.817 | 0.614 |
| H3K9ac | 0.265 | 0.584 | 0.387 | 0.376 |
| H3K9me1 | n/a | n/a | n/a | n/a |
| H3K9me3 | 0.256 | 0.360 | 0.158 | 0.183 |
| H3T11ph | n/a | n/a | n/a | n/a |
| H4K12ac | n/a | n/a | n/a | n/a |
| H4K20me1 | n/a | n/a | n/a | n/a |
| H4K5ac | 0.352 | 0.733 | 0.435 | 0.640 |
| H4K91ac | 0.268 | 0.564 | 0.238 | 0.467 |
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
Gate detail: failing assays ['DNase-seq', 'H3K4me1', 'H3K9me3', 'chipseq-control']; missing high-weight none; short cells 0; failed components ['depth', 'dedup', 'mapq', 'readlen']; untested components none; unwired none.
Nearest settings (D27): 0.473 of tracks gated against real tracks at the nearest settings (36 cells; relaxed axes {'depth': 2, 'read length': 171, 'run type': 170}).

Ungated share: 0.000 (37 extrapolation cells)
Calibration: calibrated (qc2 calibrated, count model calibrated, effects calibrated)
Assays passing: 4 of 8 high-weight; 11 of 32 all
Gate: fail
