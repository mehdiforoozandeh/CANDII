# QC v2 (set-level rule)

Synthetic `/project/compbio-lab/mfa76/t412/synth/v6_r7_s11/tables/synth` against real `/project/compbio-lab/mfa76/t412/data/tables/eic_v1_3_2_c3` (uniform layer, fold of 15 experiments excluded), chromosomes chr21, seed 0, calibration `/project/compbio-lab/mfa76/t412/code_v6_C24r7/tools/t412/fits/qc2_calibration.json` (alpha 0.1). Per assay, the set of synthetic tracks is compared with the set of real training tracks, both thinned to the set depth; a statistic fails when its min-p adjusted p <= alpha.

| assay | high-weight | syn | gated | real | set log2 depth | validity | marginals | correlation | count model | pass |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | no | 5 | 5 | 4 | 25.00 | pass | fail | pass | fail | fail |
| DNase-seq | yes | 18 | 18 | 16 | 23.00 | pass | fail | pass | pass | fail |
| H2AFZ | no | 10 | 10 | 5 | 23.50 | pass | pass | pass | pass | pass |
| H2AK5ac | no | 2 | 2 | 4 | 24.25 | pass | not run | not run | pass | fail |
| H2AK9ac | no | 2 | 2 | 1 | 24.25 | pass | not run | not run | fail | fail |
| H2BK120ac | no | 4 | 4 | 4 | 24.25 | pass | pass | pass | fail | fail |
| H2BK12ac | no | 4 | 4 | 4 | 24.50 | pass | pass | pass | fail | fail |
| H2BK15ac | no | 4 | 4 | 2 | 23.75 | pass | not run | not run | pass | fail |
| H2BK20ac | no | 2 | 2 | 2 | 25.00 | pass | not run | not run | pass | fail |
| H2BK5ac | no | 4 | 4 | 4 | 24.00 | pass | pass | pass | pass | pass |
| H3K14ac | no | 4 | 4 | 4 | 24.00 | pass | pass | pass | fail | fail |
| H3K23ac | no | 4 | 4 | 3 | 24.25 | pass | not run | not run | fail | fail |
| H3K23me2 | no | 8 | 8 | 2 | 22.25 | pass | not run | not run | pass | fail |
| H3K27ac | yes | 36 | 36 | 17 | 23.50 | pass | pass | pass | pass | pass |
| H3K27me3 | yes | 36 | 36 | 10 | 23.00 | pass | pass | pass | pass | pass |
| H3K36me3 | yes | 36 | 36 | 15 | 22.75 | pass | pass | pass | pass | pass |
| H3K4ac | no | 10 | 10 | 4 | 24.25 | pass | pass | pass | pass | pass |
| H3K4me1 | yes | 36 | 36 | 13 | 22.75 | pass | pass | pass | pass | pass |
| H3K4me2 | no | 2 | 2 | 6 | 23.25 | pass | not run | not run | pass | fail |
| H3K4me3 | yes | 36 | 36 | 23 | 22.75 | pass | pass | pass | pass | pass |
| H3K56ac | no | 2 | 2 | 3 | 23.75 | pass | not run | not run | pass | fail |
| H3K79me1 | no | 4 | 4 | 4 | 24.25 | pass | pass | pass | pass | pass |
| H3K79me2 | no | 10 | 10 | 5 | 24.00 | pass | fail | fail | pass | fail |
| H3K9ac | no | 4 | 4 | 6 | 23.75 | pass | pass | pass | pass | pass |
| H3K9me1 | no | 6 | 6 | 2 | 23.50 | pass | not run | not run | pass | fail |
| H3K9me3 | yes | 36 | 36 | 13 | 23.00 | pass | fail | pass | pass | fail |
| H3T11ph | no | 4 | 4 | 1 | 23.75 | pass | not run | not run | pass | fail |
| H4K12ac | no | 2 | 2 | 1 | 24.75 | pass | not run | not run | fail | fail |
| H4K20me1 | no | 2 | 2 | 2 | 24.00 | pass | not run | not run | pass | fail |
| H4K5ac | no | 8 | 8 | 3 | 23.75 | pass | pass | pass | pass | pass |
| H4K91ac | no | 6 | 6 | 4 | 23.75 | pass | fail | pass | pass | fail |
| chipseq-control | yes | 36 | 36 | 35 | 23.50 | pass | fail | fail | fail | fail |

| assay | statistic | n syn | n real | syn median | real median | real 5-95 % | set distance | effect | floor | p | adjusted p | status |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | acf_25bp | 5 | 4 | 0.8078 | 0.6431 | [0.6193, 0.8477] | 0.0923 | n/a | n/a | 0.508 | 0.976 | pass |
| ATAC-seq | acf_100bp | 5 | 4 | 0.6100 | 0.5303 | [0.4535, 0.5942] | 0.0803 | n/a | n/a | 0.476 | 0.944 | pass |
| ATAC-seq | acf_1kb | 5 | 4 | 0.2082 | 0.2136 | [0.1629, 0.2739] | 0.0364 | n/a | n/a | 0.802 | 1.000 | pass |
| ATAC-seq | acf_10kb | 5 | 4 | 0.0973 | 0.1076 | [0.0792, 0.1315] | 0.0143 | n/a | n/a | 0.667 | 1.000 | pass |
| ATAC-seq | acf_100kb | 5 | 4 | 0.0720 | 0.0760 | [0.0429, 0.0921] | 0.0126 | n/a | n/a | 0.810 | 1.000 | pass |
| ATAC-seq | top1_share | 5 | 4 | 0.0953 | 0.1143 | [0.0730, 0.1865] | 0.0239 | n/a | n/a | 0.770 | 1.000 | pass |
| ATAC-seq | gc_slope | 5 | 4 | 4.2335 | 4.4921 | [3.2478, 5.0123] | 1.2160 | n/a | n/a | 0.381 | 0.913 | pass |
| ATAC-seq | map_slope | 5 | 4 | -0.2135 | 0.0209 | [-0.0498, 0.0650] | 0.2249 | n/a | n/a | 0.016 | 0.095 | fail |
| ATAC-seq | w1_log1p_cpm_25bp | 5 | 4 | 0.0681 | 0.0486 | [0.0475, 0.0786] | 0.0111 | n/a | n/a | 0.484 | 0.944 | pass |
| ATAC-seq | w1_log1p_cpm_1kb | 5 | 4 | 0.1567 | 0.1555 | [0.1227, 0.1879] | 0.0550 | n/a | n/a | 0.754 | 1.000 | pass |
| ATAC-seq | pearson_log1p_cpm_1kb | 5 | 4 | 0.6994 | 0.7416 | [0.7064, 0.7647] | 0.0378 | n/a | n/a | 0.175 | 0.675 | pass |
| ATAC-seq | zero_frac | 5 | 4 | 0.3507 | 0.3224 | [0.2737, 0.3588] | n/a | n/a | n/a | n/a | n/a | report |
| ATAC-seq | q50_cpm | 5 | 4 | 0.4400 | 0.4189 | [0.4133, 0.4439] | n/a | n/a | n/a | n/a | n/a | report |
| ATAC-seq | q90_cpm | 5 | 4 | 1.6091 | 1.6670 | [1.3110, 1.7756] | n/a | n/a | n/a | n/a | n/a | report |
| ATAC-seq | q99_cpm | 5 | 4 | 3.9596 | 4.1200 | [3.4110, 5.5936] | n/a | n/a | n/a | n/a | n/a | report |
| ATAC-seq | q999_cpm | 5 | 4 | 11.4389 | 14.5455 | [8.1094, 25.6114] | n/a | n/a | n/a | n/a | n/a | report |
| DNase-seq | acf_25bp | 18 | 16 | 0.3919 | 0.4028 | [0.2647, 0.5419] | 0.0430 | n/a | n/a | 0.569 | 0.987 | pass |
| DNase-seq | acf_100bp | 18 | 16 | 0.3042 | 0.3432 | [0.2158, 0.4573] | 0.0286 | n/a | n/a | 0.581 | 0.990 | pass |
| DNase-seq | acf_1kb | 18 | 16 | 0.1245 | 0.1161 | [0.0639, 0.2271] | 0.0188 | n/a | n/a | 0.458 | 0.968 | pass |
| DNase-seq | acf_10kb | 18 | 16 | 0.0593 | 0.0471 | [0.0268, 0.1304] | 0.0164 | n/a | n/a | 0.153 | 0.595 | pass |
| DNase-seq | acf_100kb | 18 | 16 | 0.0410 | 0.0302 | [0.0154, 0.0899] | 0.0117 | n/a | n/a | 0.146 | 0.574 | pass |
| DNase-seq | top1_share | 18 | 16 | 0.1473 | 0.2144 | [0.1181, 0.3291] | 0.0725 | n/a | n/a | 0.001 | 0.008 | fail |
| DNase-seq | gc_slope | 18 | 16 | 4.7292 | 3.7957 | [1.0411, 5.9054] | 0.9609 | n/a | n/a | 0.197 | 0.703 | pass |
| DNase-seq | map_slope | 18 | 16 | -0.8069 | -0.7119 | [-0.8916, -0.5461] | 0.0629 | n/a | n/a | 0.193 | 0.697 | pass |
| DNase-seq | w1_log1p_cpm_25bp | 18 | 16 | 0.0528 | 0.0538 | [0.0339, 0.1038] | 0.0086 | n/a | n/a | 0.366 | 0.925 | pass |
| DNase-seq | w1_log1p_cpm_1kb | 18 | 16 | 0.2055 | 0.2253 | [0.1650, 0.3225] | 0.0251 | n/a | n/a | 0.947 | 1.000 | pass |
| DNase-seq | pearson_log1p_cpm_1kb | 18 | 16 | 0.6288 | 0.5983 | [0.5363, 0.6552] | 0.0183 | n/a | n/a | 0.430 | 0.962 | pass |
| DNase-seq | zero_frac | 18 | 16 | 0.7209 | 0.7193 | [0.6890, 0.7937] | n/a | n/a | n/a | n/a | n/a | report |
| DNase-seq | q50_cpm | 18 | 16 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | n/a | n/a | report |
| DNase-seq | q90_cpm | 18 | 16 | 1.8005 | 1.6793 | [1.5973, 1.9233] | n/a | n/a | n/a | n/a | n/a | report |
| DNase-seq | q99_cpm | 18 | 16 | 6.6404 | 6.7171 | [5.0979, 9.9904] | n/a | n/a | n/a | n/a | n/a | report |
| DNase-seq | q999_cpm | 18 | 16 | 16.7536 | 29.8987 | [13.5944, 51.9824] | n/a | n/a | n/a | n/a | n/a | report |
| H2AFZ | acf_25bp | 10 | 5 | 0.6279 | 0.5117 | [0.4304, 0.7240] | 0.0837 | n/a | n/a | 0.472 | 0.997 | pass |
| H2AFZ | acf_100bp | 10 | 5 | 0.4091 | 0.4488 | [0.2825, 0.5278] | 0.0446 | n/a | n/a | 0.873 | 1.000 | pass |
| H2AFZ | acf_1kb | 10 | 5 | 0.1117 | 0.2072 | [0.0919, 0.2960] | 0.0646 | n/a | n/a | 0.140 | 0.656 | pass |
| H2AFZ | acf_10kb | 10 | 5 | 0.0610 | 0.1075 | [0.0573, 0.1902] | 0.0513 | n/a | n/a | 0.027 | 0.194 | pass |
| H2AFZ | acf_100kb | 10 | 5 | 0.0351 | 0.0638 | [0.0352, 0.1320] | 0.0412 | n/a | n/a | 0.018 | 0.138 | pass |
| H2AFZ | top1_share | 10 | 5 | 0.1184 | 0.1402 | [0.0961, 0.1810] | 0.0133 | n/a | n/a | 0.849 | 1.000 | pass |
| H2AFZ | gc_slope | 10 | 5 | 3.9262 | 3.1351 | [0.6076, 16.6364] | 3.3010 | n/a | n/a | 0.360 | 0.970 | pass |
| H2AFZ | map_slope | 10 | 5 | -0.7332 | -0.8775 | [-0.9340, -0.6497] | 0.0697 | n/a | n/a | 0.320 | 0.940 | pass |
| H2AFZ | w1_log1p_cpm_25bp | 10 | 5 | 0.0929 | 0.1046 | [0.0836, 0.1566] | 0.0160 | n/a | n/a | 0.732 | 1.000 | pass |
| H2AFZ | w1_log1p_cpm_1kb | 10 | 5 | 0.2395 | 0.2923 | [0.2396, 0.5900] | 0.1013 | n/a | n/a | 0.471 | 0.997 | pass |
| H2AFZ | pearson_log1p_cpm_1kb | 10 | 5 | 0.5606 | 0.5715 | [0.3696, 0.5911] | 0.0582 | n/a | n/a | 0.108 | 0.560 | pass |
| H2AFZ | zero_frac | 10 | 5 | 0.6791 | 0.6378 | [0.4908, 0.7063] | n/a | n/a | n/a | n/a | n/a | report |
| H2AFZ | q50_cpm | 10 | 5 | 0.0000 | 0.0000 | [0.0000, 0.5802] | n/a | n/a | n/a | n/a | n/a | report |
| H2AFZ | q90_cpm | 10 | 5 | 2.2685 | 2.1864 | [1.5756, 2.8212] | n/a | n/a | n/a | n/a | n/a | report |
| H2AFZ | q99_cpm | 10 | 5 | 6.2425 | 5.4660 | [5.1331, 8.0707] | n/a | n/a | n/a | n/a | n/a | report |
| H2AFZ | q999_cpm | 10 | 5 | 11.8531 | 15.7131 | [9.9656, 21.1528] | n/a | n/a | n/a | n/a | n/a | report |
| H2AK5ac | acf_25bp | 2 | 4 | 0.7903 | 0.7325 | [0.5844, 0.8377] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AK5ac | acf_100bp | 2 | 4 | 0.5759 | 0.6156 | [0.4629, 0.6447] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AK5ac | acf_1kb | 2 | 4 | 0.2069 | 0.3412 | [0.2866, 0.4697] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AK5ac | acf_10kb | 2 | 4 | 0.1583 | 0.2570 | [0.2263, 0.3567] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AK5ac | acf_100kb | 2 | 4 | 0.1107 | 0.1921 | [0.1574, 0.2428] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AK5ac | top1_share | 2 | 4 | 0.0722 | 0.1065 | [0.0695, 0.1863] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AK5ac | gc_slope | 2 | 4 | 5.0819 | 11.3218 | [9.2067, 18.7092] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AK5ac | map_slope | 2 | 4 | -0.6566 | -0.8589 | [-1.1189, -0.6237] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AK5ac | w1_log1p_cpm_25bp | 2 | 4 | 0.1388 | 0.1166 | [0.0924, 0.1302] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AK5ac | w1_log1p_cpm_1kb | 2 | 4 | 0.3687 | 0.3855 | [0.3664, 0.8488] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AK5ac | pearson_log1p_cpm_1kb | 2 | 4 | 0.6826 | 0.7961 | [0.6689, 0.8096] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AK5ac | zero_frac | 2 | 4 | 0.3984 | 0.5976 | [0.4360, 0.6920] | n/a | n/a | n/a | n/a | n/a | report |
| H2AK5ac | q50_cpm | 2 | 4 | 0.5364 | 0.0000 | [0.0000, 0.3969] | n/a | n/a | n/a | n/a | n/a | report |
| H2AK5ac | q90_cpm | 2 | 4 | 1.8059 | 2.1377 | [1.7493, 2.5620] | n/a | n/a | n/a | n/a | n/a | report |
| H2AK5ac | q99_cpm | 2 | 4 | 4.1481 | 5.7996 | [4.3485, 9.0437] | n/a | n/a | n/a | n/a | n/a | report |
| H2AK5ac | q999_cpm | 2 | 4 | 6.8301 | 10.3349 | [6.0569, 20.1707] | n/a | n/a | n/a | n/a | n/a | report |
| H2AK9ac | acf_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AK9ac | acf_100bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AK9ac | acf_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AK9ac | acf_10kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AK9ac | acf_100kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AK9ac | top1_share | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AK9ac | gc_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AK9ac | map_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AK9ac | w1_log1p_cpm_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AK9ac | w1_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AK9ac | pearson_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2AK9ac | zero_frac | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H2AK9ac | q50_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H2AK9ac | q90_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H2AK9ac | q99_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H2AK9ac | q999_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK120ac | acf_25bp | 4 | 4 | 0.9021 | 0.7969 | [0.4877, 0.8560] | 0.1306 | n/a | n/a | 0.371 | 1.000 | pass |
| H2BK120ac | acf_100bp | 4 | 4 | 0.7375 | 0.6222 | [0.3312, 0.7100] | 0.1343 | n/a | n/a | 0.543 | 1.000 | pass |
| H2BK120ac | acf_1kb | 4 | 4 | 0.3246 | 0.2949 | [0.1481, 0.5353] | 0.0814 | n/a | n/a | 1.000 | 1.000 | pass |
| H2BK120ac | acf_10kb | 4 | 4 | 0.1965 | 0.2072 | [0.1029, 0.3410] | 0.0557 | n/a | n/a | 1.000 | 1.000 | pass |
| H2BK120ac | acf_100kb | 4 | 4 | 0.1233 | 0.1492 | [0.0678, 0.2001] | 0.0288 | n/a | n/a | 1.000 | 1.000 | pass |
| H2BK120ac | top1_share | 4 | 4 | 0.1345 | 0.1134 | [0.0613, 0.2513] | 0.0267 | n/a | n/a | 1.000 | 1.000 | pass |
| H2BK120ac | gc_slope | 4 | 4 | 10.1521 | 8.8749 | [5.2342, 16.8175] | 2.6557 | n/a | n/a | 1.000 | 1.000 | pass |
| H2BK120ac | map_slope | 4 | 4 | -0.6429 | -0.8462 | [-1.1167, -0.5746] | 0.2031 | n/a | n/a | 0.314 | 0.929 | pass |
| H2BK120ac | w1_log1p_cpm_25bp | 4 | 4 | 0.1124 | 0.1248 | [0.1096, 0.1896] | 0.0164 | n/a | n/a | 0.886 | 1.000 | pass |
| H2BK120ac | w1_log1p_cpm_1kb | 4 | 4 | 0.5740 | 0.6465 | [0.5336, 1.0586] | 0.1726 | n/a | n/a | 0.614 | 1.000 | pass |
| H2BK120ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.6508 | 0.6410 | [0.4832, 0.7273] | 0.0500 | n/a | n/a | 0.671 | 1.000 | pass |
| H2BK120ac | zero_frac | 4 | 4 | 0.5151 | 0.5658 | [0.4250, 0.7008] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK120ac | q50_cpm | 4 | 4 | 0.2286 | 0.0000 | [0.0000, 0.4443] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK120ac | q90_cpm | 4 | 4 | 1.9141 | 1.9298 | [1.6123, 2.2818] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK120ac | q99_cpm | 4 | 4 | 6.3575 | 5.6843 | [3.7732, 10.4706] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK120ac | q999_cpm | 4 | 4 | 14.3245 | 11.9716 | [5.3714, 29.6017] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK12ac | acf_25bp | 4 | 4 | 0.9055 | 0.8116 | [0.7674, 0.8841] | 0.0768 | n/a | n/a | 0.114 | 0.457 | pass |
| H2BK12ac | acf_100bp | 4 | 4 | 0.7527 | 0.6077 | [0.4825, 0.6301] | 0.1525 | n/a | n/a | 0.171 | 0.614 | pass |
| H2BK12ac | acf_1kb | 4 | 4 | 0.3784 | 0.3097 | [0.2198, 0.3585] | 0.0740 | n/a | n/a | 0.229 | 0.671 | pass |
| H2BK12ac | acf_10kb | 4 | 4 | 0.2621 | 0.2151 | [0.1634, 0.2680] | 0.0422 | n/a | n/a | 0.543 | 1.000 | pass |
| H2BK12ac | acf_100kb | 4 | 4 | 0.1972 | 0.1466 | [0.1196, 0.1898] | 0.0405 | n/a | n/a | 0.171 | 0.614 | pass |
| H2BK12ac | top1_share | 4 | 4 | 0.1304 | 0.1081 | [0.0752, 0.1537] | 0.0305 | n/a | n/a | 0.429 | 1.000 | pass |
| H2BK12ac | gc_slope | 4 | 4 | 15.5961 | 16.3289 | [9.2889, 21.2386] | 4.3138 | n/a | n/a | 0.200 | 0.629 | pass |
| H2BK12ac | map_slope | 4 | 4 | -0.8059 | -0.8045 | [-0.8245, -0.7573] | 0.1100 | n/a | n/a | 0.371 | 0.929 | pass |
| H2BK12ac | w1_log1p_cpm_25bp | 4 | 4 | 0.0803 | 0.1060 | [0.0924, 0.1312] | 0.0288 | n/a | n/a | 0.114 | 0.457 | pass |
| H2BK12ac | w1_log1p_cpm_1kb | 4 | 4 | 0.2844 | 0.4904 | [0.4784, 0.5400] | 0.2010 | n/a | n/a | 0.171 | 0.614 | pass |
| H2BK12ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.8069 | 0.7663 | [0.7471, 0.7812] | 0.0407 | n/a | n/a | 0.100 | 0.414 | pass |
| H2BK12ac | zero_frac | 4 | 4 | 0.5200 | 0.5668 | [0.4432, 0.6431] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK12ac | q50_cpm | 4 | 4 | 0.0801 | 0.0000 | [0.0000, 0.4329] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK12ac | q90_cpm | 4 | 4 | 2.1632 | 2.1580 | [2.0471, 2.2909] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK12ac | q99_cpm | 4 | 4 | 6.6704 | 5.7959 | [4.4508, 7.5808] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK12ac | q999_cpm | 4 | 4 | 13.3564 | 11.1782 | [6.7908, 16.5726] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK15ac | acf_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK15ac | acf_100bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK15ac | acf_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK15ac | acf_10kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK15ac | acf_100kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK15ac | top1_share | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK15ac | gc_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK15ac | map_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK15ac | w1_log1p_cpm_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK15ac | w1_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK15ac | pearson_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK15ac | zero_frac | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK15ac | q50_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK15ac | q90_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK15ac | q99_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK15ac | q999_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK20ac | acf_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK20ac | acf_100bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK20ac | acf_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK20ac | acf_10kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK20ac | acf_100kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK20ac | top1_share | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK20ac | gc_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK20ac | map_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK20ac | w1_log1p_cpm_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK20ac | w1_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK20ac | pearson_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H2BK20ac | zero_frac | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK20ac | q50_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK20ac | q90_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK20ac | q99_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK20ac | q999_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK5ac | acf_25bp | 4 | 4 | 0.5771 | 0.7075 | [0.5691, 0.8508] | 0.1145 | n/a | n/a | 0.486 | 1.000 | pass |
| H2BK5ac | acf_100bp | 4 | 4 | 0.3093 | 0.5848 | [0.3223, 0.7494] | 0.2476 | n/a | n/a | 0.086 | 0.457 | pass |
| H2BK5ac | acf_1kb | 4 | 4 | 0.1176 | 0.2952 | [0.1278, 0.4295] | 0.1686 | n/a | n/a | 0.143 | 0.671 | pass |
| H2BK5ac | acf_10kb | 4 | 4 | 0.0712 | 0.2080 | [0.0852, 0.2560] | 0.1146 | n/a | n/a | 0.086 | 0.457 | pass |
| H2BK5ac | acf_100kb | 4 | 4 | 0.0486 | 0.1306 | [0.0565, 0.1968] | 0.0822 | n/a | n/a | 0.086 | 0.457 | pass |
| H2BK5ac | top1_share | 4 | 4 | 0.0914 | 0.0848 | [0.0686, 0.2220] | 0.0415 | n/a | n/a | 0.771 | 1.000 | pass |
| H2BK5ac | gc_slope | 4 | 4 | 4.7023 | 6.6685 | [4.0650, 10.5656] | 3.2711 | n/a | n/a | 0.257 | 0.914 | pass |
| H2BK5ac | map_slope | 4 | 4 | -0.8191 | -0.7690 | [-0.7843, -0.5642] | 0.0688 | n/a | n/a | 0.486 | 1.000 | pass |
| H2BK5ac | w1_log1p_cpm_25bp | 4 | 4 | 0.1131 | 0.1125 | [0.1079, 0.1563] | 0.0113 | n/a | n/a | 0.686 | 1.000 | pass |
| H2BK5ac | w1_log1p_cpm_1kb | 4 | 4 | 0.2471 | 0.4410 | [0.2686, 0.5483] | 0.1584 | n/a | n/a | 0.457 | 0.971 | pass |
| H2BK5ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.6575 | 0.6063 | [0.5488, 0.6612] | 0.0374 | n/a | n/a | 0.486 | 1.000 | pass |
| H2BK5ac | zero_frac | 4 | 4 | 0.6138 | 0.5228 | [0.4391, 0.6648] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK5ac | q50_cpm | 4 | 4 | 0.0000 | 0.2294 | [0.0000, 0.6239] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK5ac | q90_cpm | 4 | 4 | 2.4647 | 1.8981 | [1.8356, 2.0643] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK5ac | q99_cpm | 4 | 4 | 5.0986 | 4.3686 | [4.1351, 9.2734] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK5ac | q999_cpm | 4 | 4 | 8.3700 | 8.4106 | [6.3200, 25.4751] | n/a | n/a | n/a | n/a | n/a | report |
| H3K14ac | acf_25bp | 4 | 4 | 0.9010 | 0.7179 | [0.6616, 0.7633] | 0.1685 | n/a | n/a | 0.029 | 0.171 | pass |
| H3K14ac | acf_100bp | 4 | 4 | 0.7031 | 0.5351 | [0.4821, 0.5769] | 0.1687 | n/a | n/a | 0.029 | 0.171 | pass |
| H3K14ac | acf_1kb | 4 | 4 | 0.3804 | 0.2853 | [0.2266, 0.3859] | 0.0868 | n/a | n/a | 0.114 | 0.500 | pass |
| H3K14ac | acf_10kb | 4 | 4 | 0.2427 | 0.2007 | [0.1546, 0.2832] | 0.0433 | n/a | n/a | 0.314 | 0.929 | pass |
| H3K14ac | acf_100kb | 4 | 4 | 0.1872 | 0.1571 | [0.1214, 0.2043] | 0.0300 | n/a | n/a | 0.229 | 0.814 | pass |
| H3K14ac | top1_share | 4 | 4 | 0.1905 | 0.1328 | [0.1022, 0.1613] | 0.0588 | n/a | n/a | 0.057 | 0.314 | pass |
| H3K14ac | gc_slope | 4 | 4 | 20.1423 | 15.9838 | [7.8748, 22.1783] | 4.9252 | n/a | n/a | 0.429 | 0.971 | pass |
| H3K14ac | map_slope | 4 | 4 | -0.8217 | -0.8745 | [-1.0006, -0.8232] | 0.0767 | n/a | n/a | 0.486 | 0.986 | pass |
| H3K14ac | w1_log1p_cpm_25bp | 4 | 4 | 0.0665 | 0.0637 | [0.0480, 0.0873] | 0.0079 | n/a | n/a | 1.000 | 1.000 | pass |
| H3K14ac | w1_log1p_cpm_1kb | 4 | 4 | 0.4738 | 0.2210 | [0.1932, 0.3270] | 0.2189 | n/a | n/a | 0.129 | 0.514 | pass |
| H3K14ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.7929 | 0.7676 | [0.6050, 0.7974] | 0.0613 | n/a | n/a | 0.500 | 0.986 | pass |
| H3K14ac | zero_frac | 4 | 4 | 0.6810 | 0.6642 | [0.5980, 0.6886] | n/a | n/a | n/a | n/a | n/a | report |
| H3K14ac | q50_cpm | 4 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | n/a | n/a | report |
| H3K14ac | q90_cpm | 4 | 4 | 2.2599 | 1.9672 | [1.8274, 2.1736] | n/a | n/a | n/a | n/a | n/a | report |
| H3K14ac | q99_cpm | 4 | 4 | 8.8013 | 6.3047 | [5.6706, 7.4738] | n/a | n/a | n/a | n/a | n/a | report |
| H3K14ac | q999_cpm | 4 | 4 | 21.0377 | 13.4567 | [9.6067, 17.2196] | n/a | n/a | n/a | n/a | n/a | report |
| H3K23ac | acf_25bp | 4 | 3 | 0.8761 | 0.7642 | [0.7533, 0.8359] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23ac | acf_100bp | 4 | 3 | 0.7044 | 0.5788 | [0.4940, 0.6051] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23ac | acf_1kb | 4 | 3 | 0.3326 | 0.2858 | [0.2393, 0.3953] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23ac | acf_10kb | 4 | 3 | 0.2343 | 0.2165 | [0.1829, 0.2989] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23ac | acf_100kb | 4 | 3 | 0.1902 | 0.1792 | [0.1497, 0.2222] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23ac | top1_share | 4 | 3 | 0.1079 | 0.0978 | [0.0786, 0.1464] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23ac | gc_slope | 4 | 3 | 12.7964 | 15.1614 | [7.2998, 20.1412] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23ac | map_slope | 4 | 3 | -0.6219 | -0.8620 | [-1.1682, -0.5813] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_25bp | 4 | 3 | 0.0749 | 0.0695 | [0.0684, 0.1062] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_1kb | 4 | 3 | 0.2376 | 0.3363 | [0.2478, 0.3595] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23ac | pearson_log1p_cpm_1kb | 4 | 3 | 0.8077 | 0.6902 | [0.5566, 0.7066] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23ac | zero_frac | 4 | 3 | 0.5825 | 0.6446 | [0.5268, 0.6460] | n/a | n/a | n/a | n/a | n/a | report |
| H3K23ac | q50_cpm | 4 | 3 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | n/a | n/a | report |
| H3K23ac | q90_cpm | 4 | 3 | 2.2688 | 2.4262 | [1.8841, 2.8537] | n/a | n/a | n/a | n/a | n/a | report |
| H3K23ac | q99_cpm | 4 | 3 | 5.7866 | 5.8024 | [4.9474, 7.1464] | n/a | n/a | n/a | n/a | n/a | report |
| H3K23ac | q999_cpm | 4 | 3 | 10.5536 | 8.7037 | [6.8752, 15.6442] | n/a | n/a | n/a | n/a | n/a | report |
| H3K23me2 | acf_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23me2 | acf_100bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23me2 | acf_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23me2 | acf_10kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23me2 | acf_100kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23me2 | top1_share | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23me2 | gc_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23me2 | map_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23me2 | w1_log1p_cpm_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23me2 | w1_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23me2 | pearson_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23me2 | zero_frac | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H3K23me2 | q50_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H3K23me2 | q90_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H3K23me2 | q99_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H3K23me2 | q999_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H3K27ac | acf_25bp | 36 | 17 | 0.5761 | 0.5770 | [0.3217, 0.7944] | 0.0349 | n/a | n/a | 0.790 | 1.000 | pass |
| H3K27ac | acf_100bp | 36 | 17 | 0.4145 | 0.4636 | [0.2732, 0.7140] | 0.0416 | n/a | n/a | 0.735 | 1.000 | pass |
| H3K27ac | acf_1kb | 36 | 17 | 0.1980 | 0.2008 | [0.1261, 0.4989] | 0.0357 | n/a | n/a | 0.649 | 0.997 | pass |
| H3K27ac | acf_10kb | 36 | 17 | 0.0918 | 0.1142 | [0.0669, 0.2041] | 0.0155 | n/a | n/a | 0.566 | 0.990 | pass |
| H3K27ac | acf_100kb | 36 | 17 | 0.0693 | 0.0822 | [0.0344, 0.1112] | 0.0093 | n/a | n/a | 0.702 | 0.999 | pass |
| H3K27ac | top1_share | 36 | 17 | 0.1630 | 0.1781 | [0.0791, 0.4851] | 0.0385 | n/a | n/a | 0.431 | 0.953 | pass |
| H3K27ac | gc_slope | 36 | 17 | 5.8410 | 5.4130 | [0.1596, 10.3442] | 1.5193 | n/a | n/a | 0.139 | 0.545 | pass |
| H3K27ac | map_slope | 36 | 17 | -0.7145 | -0.7039 | [-0.9252, -0.5250] | 0.0352 | n/a | n/a | 0.756 | 1.000 | pass |
| H3K27ac | w1_log1p_cpm_25bp | 36 | 17 | 0.1331 | 0.1388 | [0.1135, 0.1931] | 0.0099 | n/a | n/a | 0.542 | 0.988 | pass |
| H3K27ac | w1_log1p_cpm_1kb | 36 | 17 | 0.3070 | 0.4140 | [0.2940, 1.0461] | 0.1350 | n/a | n/a | 0.235 | 0.752 | pass |
| H3K27ac | pearson_log1p_cpm_1kb | 36 | 17 | 0.5506 | 0.5116 | [0.4052, 0.5777] | 0.0352 | n/a | n/a | 0.061 | 0.295 | pass |
| H3K27ac | zero_frac | 36 | 17 | 0.6808 | 0.5941 | [0.4332, 0.7888] | n/a | n/a | n/a | n/a | n/a | report |
| H3K27ac | q50_cpm | 36 | 17 | 0.0000 | 0.0000 | [0.0000, 0.7263] | n/a | n/a | n/a | n/a | n/a | report |
| H3K27ac | q90_cpm | 36 | 17 | 2.2969 | 1.6194 | [1.2160, 2.5959] | n/a | n/a | n/a | n/a | n/a | report |
| H3K27ac | q99_cpm | 36 | 17 | 6.3300 | 6.8687 | [3.7573, 10.9551] | n/a | n/a | n/a | n/a | n/a | report |
| H3K27ac | q999_cpm | 36 | 17 | 21.1478 | 22.6722 | [8.0340, 69.4420] | n/a | n/a | n/a | n/a | n/a | report |
| H3K27me3 | acf_25bp | 36 | 10 | 0.4903 | 0.3609 | [0.2469, 0.6535] | 0.1041 | n/a | n/a | 0.101 | 0.444 | pass |
| H3K27me3 | acf_100bp | 36 | 10 | 0.3797 | 0.2573 | [0.1523, 0.5759] | 0.0876 | n/a | n/a | 0.201 | 0.704 | pass |
| H3K27me3 | acf_1kb | 36 | 10 | 0.1624 | 0.1397 | [0.0599, 0.3988] | 0.0342 | n/a | n/a | 0.700 | 0.999 | pass |
| H3K27me3 | acf_10kb | 36 | 10 | 0.1192 | 0.0917 | [0.0420, 0.3046] | 0.0229 | n/a | n/a | 0.742 | 1.000 | pass |
| H3K27me3 | acf_100kb | 36 | 10 | 0.0757 | 0.0584 | [0.0240, 0.1930] | 0.0160 | n/a | n/a | 0.704 | 0.999 | pass |
| H3K27me3 | top1_share | 36 | 10 | 0.1049 | 0.1060 | [0.0733, 0.1950] | 0.0115 | n/a | n/a | 0.686 | 0.999 | pass |
| H3K27me3 | gc_slope | 36 | 10 | 6.6875 | 7.6377 | [1.0318, 12.1489] | 1.2684 | n/a | n/a | 0.455 | 0.971 | pass |
| H3K27me3 | map_slope | 36 | 10 | -0.6684 | -0.7235 | [-1.0005, -0.5757] | 0.0782 | n/a | n/a | 0.097 | 0.431 | pass |
| H3K27me3 | w1_log1p_cpm_25bp | 36 | 10 | 0.1157 | 0.0864 | [0.0672, 0.1881] | 0.0188 | n/a | n/a | 0.102 | 0.446 | pass |
| H3K27me3 | w1_log1p_cpm_1kb | 36 | 10 | 0.1813 | 0.1636 | [0.1299, 0.8559] | 0.0502 | n/a | n/a | 0.807 | 1.000 | pass |
| H3K27me3 | pearson_log1p_cpm_1kb | 36 | 10 | 0.6061 | 0.5703 | [0.5008, 0.6710] | 0.0314 | n/a | n/a | 0.092 | 0.419 | pass |
| H3K27me3 | zero_frac | 36 | 10 | 0.6622 | 0.7233 | [0.5550, 0.7732] | n/a | n/a | n/a | n/a | n/a | report |
| H3K27me3 | q50_cpm | 36 | 10 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | n/a | n/a | report |
| H3K27me3 | q90_cpm | 36 | 10 | 2.3309 | 1.8765 | [1.7490, 2.6221] | n/a | n/a | n/a | n/a | n/a | report |
| H3K27me3 | q99_cpm | 36 | 10 | 5.6544 | 5.5238 | [4.0630, 9.5963] | n/a | n/a | n/a | n/a | n/a | report |
| H3K27me3 | q999_cpm | 36 | 10 | 10.4833 | 10.9822 | [6.6303, 24.5512] | n/a | n/a | n/a | n/a | n/a | report |
| H3K36me3 | acf_25bp | 36 | 15 | 0.5123 | 0.4455 | [0.2112, 0.6241] | 0.1256 | n/a | n/a | 0.043 | 0.208 | pass |
| H3K36me3 | acf_100bp | 36 | 15 | 0.4104 | 0.3160 | [0.1689, 0.5547] | 0.1209 | n/a | n/a | 0.053 | 0.247 | pass |
| H3K36me3 | acf_1kb | 36 | 15 | 0.1992 | 0.1963 | [0.0793, 0.4498] | 0.0737 | n/a | n/a | 0.274 | 0.801 | pass |
| H3K36me3 | acf_10kb | 36 | 15 | 0.1534 | 0.1488 | [0.0584, 0.3458] | 0.0458 | n/a | n/a | 0.379 | 0.907 | pass |
| H3K36me3 | acf_100kb | 36 | 15 | 0.0882 | 0.0788 | [0.0309, 0.1603] | 0.0276 | n/a | n/a | 0.183 | 0.634 | pass |
| H3K36me3 | top1_share | 36 | 15 | 0.1236 | 0.1315 | [0.0775, 0.2098] | 0.0183 | n/a | n/a | 0.403 | 0.928 | pass |
| H3K36me3 | gc_slope | 36 | 15 | 6.2592 | 6.8890 | [-0.6191, 10.6283] | 1.5630 | n/a | n/a | 0.172 | 0.608 | pass |
| H3K36me3 | map_slope | 36 | 15 | -0.6566 | -0.7586 | [-0.9690, -0.5770] | 0.0727 | n/a | n/a | 0.052 | 0.242 | pass |
| H3K36me3 | w1_log1p_cpm_25bp | 36 | 15 | 0.0990 | 0.0914 | [0.0728, 0.1917] | 0.0107 | n/a | n/a | 0.529 | 0.976 | pass |
| H3K36me3 | w1_log1p_cpm_1kb | 36 | 15 | 0.3065 | 0.3474 | [0.2484, 0.7364] | 0.2056 | n/a | n/a | 0.099 | 0.419 | pass |
| H3K36me3 | pearson_log1p_cpm_1kb | 36 | 15 | 0.5599 | 0.5736 | [0.4500, 0.6239] | 0.0247 | n/a | n/a | 0.373 | 0.903 | pass |
| H3K36me3 | zero_frac | 36 | 15 | 0.7296 | 0.7520 | [0.6007, 0.8217] | n/a | n/a | n/a | n/a | n/a | report |
| H3K36me3 | q50_cpm | 36 | 15 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | n/a | n/a | report |
| H3K36me3 | q90_cpm | 36 | 15 | 1.8018 | 2.3197 | [1.6475, 2.9668] | n/a | n/a | n/a | n/a | n/a | report |
| H3K36me3 | q99_cpm | 36 | 15 | 6.5902 | 7.2509 | [3.9000, 11.3922] | n/a | n/a | n/a | n/a | n/a | report |
| H3K36me3 | q999_cpm | 36 | 15 | 12.0250 | 12.7894 | [7.4448, 21.4834] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4ac | acf_25bp | 10 | 4 | 0.7175 | 0.7546 | [0.6356, 0.8318] | 0.0365 | n/a | n/a | 0.749 | 1.000 | pass |
| H3K4ac | acf_100bp | 10 | 4 | 0.5286 | 0.6141 | [0.4826, 0.6911] | 0.0744 | n/a | n/a | 0.500 | 0.987 | pass |
| H3K4ac | acf_1kb | 10 | 4 | 0.2741 | 0.3222 | [0.2055, 0.5112] | 0.0824 | n/a | n/a | 0.222 | 0.787 | pass |
| H3K4ac | acf_10kb | 10 | 4 | 0.1824 | 0.2381 | [0.1575, 0.3389] | 0.0660 | n/a | n/a | 0.092 | 0.497 | pass |
| H3K4ac | acf_100kb | 10 | 4 | 0.1303 | 0.1670 | [0.1181, 0.2142] | 0.0368 | n/a | n/a | 0.167 | 0.704 | pass |
| H3K4ac | top1_share | 10 | 4 | 0.1066 | 0.1010 | [0.0600, 0.2297] | 0.0540 | n/a | n/a | 0.026 | 0.183 | pass |
| H3K4ac | gc_slope | 10 | 4 | 10.5971 | 9.8544 | [8.2233, 14.8972] | 1.5006 | n/a | n/a | 0.655 | 1.000 | pass |
| H3K4ac | map_slope | 10 | 4 | -0.7743 | -0.7399 | [-1.0929, -0.6349] | 0.1090 | n/a | n/a | 0.463 | 0.979 | pass |
| H3K4ac | w1_log1p_cpm_25bp | 10 | 4 | 0.1183 | 0.1545 | [0.1409, 0.1978] | 0.0483 | n/a | n/a | 0.027 | 0.189 | pass |
| H3K4ac | w1_log1p_cpm_1kb | 10 | 4 | 0.3268 | 0.4734 | [0.4419, 1.0208] | 0.2988 | n/a | n/a | 0.053 | 0.332 | pass |
| H3K4ac | pearson_log1p_cpm_1kb | 10 | 4 | 0.7795 | 0.7726 | [0.5471, 0.7842] | 0.0756 | n/a | n/a | 0.036 | 0.240 | pass |
| H3K4ac | zero_frac | 10 | 4 | 0.5683 | 0.5452 | [0.3483, 0.6995] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4ac | q50_cpm | 10 | 4 | 0.0000 | 0.2006 | [0.0000, 0.6354] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4ac | q90_cpm | 10 | 4 | 2.2595 | 1.8521 | [1.6149, 2.4325] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4ac | q99_cpm | 10 | 4 | 5.8178 | 5.3683 | [3.6776, 9.5382] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4ac | q999_cpm | 10 | 4 | 10.5772 | 9.9010 | [5.4444, 26.3156] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4me1 | acf_25bp | 36 | 13 | 0.5847 | 0.4807 | [0.1777, 0.6709] | 0.1101 | n/a | n/a | 0.175 | 0.583 | pass |
| H3K4me1 | acf_100bp | 36 | 13 | 0.5135 | 0.3455 | [0.1470, 0.6242] | 0.1030 | n/a | n/a | 0.252 | 0.740 | pass |
| H3K4me1 | acf_1kb | 36 | 13 | 0.3134 | 0.1974 | [0.0695, 0.4307] | 0.0983 | n/a | n/a | 0.144 | 0.511 | pass |
| H3K4me1 | acf_10kb | 36 | 13 | 0.1640 | 0.1009 | [0.0430, 0.2309] | 0.0467 | n/a | n/a | 0.164 | 0.553 | pass |
| H3K4me1 | acf_100kb | 36 | 13 | 0.0981 | 0.0617 | [0.0183, 0.1558] | 0.0297 | n/a | n/a | 0.150 | 0.523 | pass |
| H3K4me1 | top1_share | 36 | 13 | 0.2042 | 0.1581 | [0.0677, 0.3260] | 0.0361 | n/a | n/a | 0.283 | 0.786 | pass |
| H3K4me1 | gc_slope | 36 | 13 | 6.2439 | 4.9162 | [-1.0913, 12.5298] | 1.3965 | n/a | n/a | 0.358 | 0.877 | pass |
| H3K4me1 | map_slope | 36 | 13 | -0.6956 | -0.7626 | [-0.9797, -0.4951] | 0.0690 | n/a | n/a | 0.147 | 0.517 | pass |
| H3K4me1 | w1_log1p_cpm_25bp | 36 | 13 | 0.0883 | 0.0926 | [0.0707, 0.2163] | 0.0171 | n/a | n/a | 0.288 | 0.794 | pass |
| H3K4me1 | w1_log1p_cpm_1kb | 36 | 13 | 0.6062 | 0.4530 | [0.3816, 0.8062] | 0.2216 | n/a | n/a | 0.115 | 0.429 | pass |
| H3K4me1 | pearson_log1p_cpm_1kb | 36 | 13 | 0.4217 | 0.4499 | [0.4024, 0.5086] | 0.0223 | n/a | n/a | 0.258 | 0.751 | pass |
| H3K4me1 | zero_frac | 36 | 13 | 0.7776 | 0.7747 | [0.5997, 0.8206] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4me1 | q50_cpm | 36 | 13 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4me1 | q90_cpm | 36 | 13 | 2.0044 | 2.0726 | [1.3587, 2.6793] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4me1 | q99_cpm | 36 | 13 | 8.3322 | 7.6284 | [4.0207, 14.1034] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4me1 | q999_cpm | 36 | 13 | 23.8866 | 15.2568 | [6.1618, 37.4806] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4me2 | acf_25bp | 2 | 6 | 0.5190 | 0.7597 | [0.4433, 0.8374] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K4me2 | acf_100bp | 2 | 6 | 0.4046 | 0.6612 | [0.3308, 0.7941] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K4me2 | acf_1kb | 2 | 6 | 0.2277 | 0.3839 | [0.1654, 0.5053] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K4me2 | acf_10kb | 2 | 6 | 0.0696 | 0.1225 | [0.0655, 0.1442] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K4me2 | acf_100kb | 2 | 6 | 0.0507 | 0.0717 | [0.0429, 0.0901] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K4me2 | top1_share | 2 | 6 | 0.2425 | 0.3702 | [0.1913, 0.4937] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K4me2 | gc_slope | 2 | 6 | 6.3741 | 7.5937 | [4.7648, 8.0377] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K4me2 | map_slope | 2 | 6 | -0.6740 | -0.7203 | [-0.9869, -0.4513] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K4me2 | w1_log1p_cpm_25bp | 2 | 6 | 0.0916 | 0.1027 | [0.0773, 0.1427] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K4me2 | w1_log1p_cpm_1kb | 2 | 6 | 0.5201 | 0.3953 | [0.3390, 0.7696] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K4me2 | pearson_log1p_cpm_1kb | 2 | 6 | 0.5659 | 0.4512 | [0.4367, 0.4725] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K4me2 | zero_frac | 2 | 6 | 0.7624 | 0.7445 | [0.6451, 0.8398] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4me2 | q50_cpm | 2 | 6 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4me2 | q90_cpm | 2 | 6 | 1.7448 | 1.2036 | [1.1119, 1.8928] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4me2 | q99_cpm | 2 | 6 | 8.7242 | 13.2395 | [7.3843, 15.5534] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4me2 | q999_cpm | 2 | 6 | 31.3535 | 43.7614 | [22.4687, 61.6077] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4me3 | acf_25bp | 36 | 23 | 0.4701 | 0.4654 | [0.2272, 0.7060] | 0.0451 | n/a | n/a | 0.538 | 0.993 | pass |
| H3K4me3 | acf_100bp | 36 | 23 | 0.3813 | 0.3650 | [0.1784, 0.6090] | 0.0311 | n/a | n/a | 0.811 | 1.000 | pass |
| H3K4me3 | acf_1kb | 36 | 23 | 0.1699 | 0.1777 | [0.0463, 0.3576] | 0.0238 | n/a | n/a | 0.691 | 1.000 | pass |
| H3K4me3 | acf_10kb | 36 | 23 | 0.0329 | 0.0298 | [0.0177, 0.0646] | 0.0042 | n/a | n/a | 0.391 | 0.948 | pass |
| H3K4me3 | acf_100kb | 36 | 23 | 0.0275 | 0.0234 | [0.0088, 0.0539] | 0.0036 | n/a | n/a | 0.474 | 0.979 | pass |
| H3K4me3 | top1_share | 36 | 23 | 0.3261 | 0.3312 | [0.0906, 0.7554] | 0.0771 | n/a | n/a | 0.207 | 0.759 | pass |
| H3K4me3 | gc_slope | 36 | 23 | 6.3326 | 6.7139 | [0.1499, 12.2876] | 1.5123 | n/a | n/a | 0.149 | 0.631 | pass |
| H3K4me3 | map_slope | 36 | 23 | -0.5185 | -0.5838 | [-0.8198, -0.4129] | 0.0572 | n/a | n/a | 0.137 | 0.598 | pass |
| H3K4me3 | w1_log1p_cpm_25bp | 36 | 23 | 0.1375 | 0.1631 | [0.1125, 0.2004] | 0.0226 | n/a | n/a | 0.030 | 0.185 | pass |
| H3K4me3 | w1_log1p_cpm_1kb | 36 | 23 | 0.4533 | 0.5653 | [0.4057, 1.2823] | 0.1808 | n/a | n/a | 0.027 | 0.166 | pass |
| H3K4me3 | pearson_log1p_cpm_1kb | 36 | 23 | 0.4537 | 0.4302 | [0.3423, 0.5064] | 0.0204 | n/a | n/a | 0.365 | 0.933 | pass |
| H3K4me3 | zero_frac | 36 | 23 | 0.7671 | 0.7852 | [0.6216, 0.9273] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4me3 | q50_cpm | 36 | 23 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4me3 | q90_cpm | 36 | 23 | 1.8044 | 1.5809 | [0.0000, 2.6145] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4me3 | q99_cpm | 36 | 23 | 5.8198 | 5.6791 | [4.3086, 8.0568] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4me3 | q999_cpm | 36 | 23 | 55.1388 | 51.1337 | [11.0368, 145.1943] | n/a | n/a | n/a | n/a | n/a | report |
| H3K56ac | acf_25bp | 2 | 3 | 0.6845 | 0.7179 | [0.5422, 0.8606] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K56ac | acf_100bp | 2 | 3 | 0.4949 | 0.5153 | [0.3323, 0.6169] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K56ac | acf_1kb | 2 | 3 | 0.1620 | 0.2318 | [0.1014, 0.2598] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K56ac | acf_10kb | 2 | 3 | 0.0996 | 0.1483 | [0.0656, 0.1726] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K56ac | acf_100kb | 2 | 3 | 0.0757 | 0.0985 | [0.0442, 0.1312] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K56ac | top1_share | 2 | 3 | 0.0918 | 0.0775 | [0.0641, 0.1807] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K56ac | gc_slope | 2 | 3 | 6.1380 | 5.4064 | [4.0824, 7.0398] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K56ac | map_slope | 2 | 3 | -0.6287 | -0.7372 | [-1.0918, -0.5800] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K56ac | w1_log1p_cpm_25bp | 2 | 3 | 0.1091 | 0.1422 | [0.1303, 0.1524] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K56ac | w1_log1p_cpm_1kb | 2 | 3 | 0.2065 | 0.4010 | [0.3186, 0.4639] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K56ac | pearson_log1p_cpm_1kb | 2 | 3 | 0.6950 | 0.6269 | [0.5520, 0.6343] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K56ac | zero_frac | 2 | 3 | 0.5256 | 0.5433 | [0.4176, 0.6549] | n/a | n/a | n/a | n/a | n/a | report |
| H3K56ac | q50_cpm | 2 | 3 | 0.2571 | 0.0000 | [0.0000, 0.4789] | n/a | n/a | n/a | n/a | n/a | report |
| H3K56ac | q90_cpm | 2 | 3 | 2.2024 | 2.1286 | [2.0103, 2.3257] | n/a | n/a | n/a | n/a | n/a | report |
| H3K56ac | q99_cpm | 2 | 3 | 4.9919 | 3.9943 | [3.7520, 6.7379] | n/a | n/a | n/a | n/a | n/a | report |
| H3K56ac | q999_cpm | 2 | 3 | 9.1397 | 7.9886 | [6.0671, 21.9271] | n/a | n/a | n/a | n/a | n/a | report |
| H3K79me1 | acf_25bp | 4 | 4 | 0.6751 | 0.8350 | [0.7832, 0.8842] | 0.1974 | n/a | n/a | 0.057 | 0.271 | pass |
| H3K79me1 | acf_100bp | 4 | 4 | 0.4862 | 0.6488 | [0.5654, 0.7580] | 0.1840 | n/a | n/a | 0.200 | 0.671 | pass |
| H3K79me1 | acf_1kb | 4 | 4 | 0.1090 | 0.3404 | [0.2606, 0.5457] | 0.2443 | n/a | n/a | 0.029 | 0.157 | pass |
| H3K79me1 | acf_10kb | 4 | 4 | 0.0872 | 0.2499 | [0.2100, 0.4652] | 0.1915 | n/a | n/a | 0.029 | 0.157 | pass |
| H3K79me1 | acf_100kb | 4 | 4 | 0.0507 | 0.1620 | [0.1349, 0.2624] | 0.1185 | n/a | n/a | 0.029 | 0.157 | pass |
| H3K79me1 | top1_share | 4 | 4 | 0.0529 | 0.1011 | [0.0700, 0.1661] | 0.0580 | n/a | n/a | 0.029 | 0.157 | pass |
| H3K79me1 | gc_slope | 4 | 4 | 0.4702 | 7.2045 | [6.4880, 16.3737] | 9.0839 | n/a | n/a | 0.029 | 0.157 | pass |
| H3K79me1 | map_slope | 4 | 4 | -0.7042 | -0.8228 | [-0.9151, -0.6588] | 0.1215 | n/a | n/a | 0.429 | 1.000 | pass |
| H3K79me1 | w1_log1p_cpm_25bp | 4 | 4 | 0.1339 | 0.1446 | [0.1265, 0.1635] | 0.0097 | n/a | n/a | 0.914 | 1.000 | pass |
| H3K79me1 | w1_log1p_cpm_1kb | 4 | 4 | 0.5551 | 0.5900 | [0.5698, 0.7004] | 0.0661 | n/a | n/a | 0.900 | 1.000 | pass |
| H3K79me1 | pearson_log1p_cpm_1kb | 4 | 4 | 0.5097 | 0.6654 | [0.6125, 0.6834] | 0.1630 | n/a | n/a | 0.043 | 0.171 | pass |
| H3K79me1 | zero_frac | 4 | 4 | 0.3664 | 0.5209 | [0.3918, 0.6354] | n/a | n/a | n/a | n/a | n/a | report |
| H3K79me1 | q50_cpm | 4 | 4 | 0.5670 | 0.2487 | [0.0000, 0.6193] | n/a | n/a | n/a | n/a | n/a | report |
| H3K79me1 | q90_cpm | 4 | 4 | 1.8189 | 1.9218 | [1.7159, 1.9797] | n/a | n/a | n/a | n/a | n/a | report |
| H3K79me1 | q99_cpm | 4 | 4 | 3.2787 | 5.7648 | [4.0554, 7.4814] | n/a | n/a | n/a | n/a | n/a | report |
| H3K79me1 | q999_cpm | 4 | 4 | 4.6395 | 9.2877 | [6.5540, 18.8619] | n/a | n/a | n/a | n/a | n/a | report |
| H3K79me2 | acf_25bp | 10 | 5 | 0.8065 | 0.7226 | [0.6019, 0.8307] | 0.0892 | n/a | n/a | 0.484 | 0.988 | pass |
| H3K79me2 | acf_100bp | 10 | 5 | 0.6827 | 0.5448 | [0.5312, 0.7475] | 0.1177 | n/a | n/a | 0.381 | 0.949 | pass |
| H3K79me2 | acf_1kb | 10 | 5 | 0.4573 | 0.3798 | [0.2637, 0.6516] | 0.0648 | n/a | n/a | 0.874 | 1.000 | pass |
| H3K79me2 | acf_10kb | 10 | 5 | 0.3281 | 0.2538 | [0.1932, 0.5003] | 0.0363 | n/a | n/a | 0.947 | 1.000 | pass |
| H3K79me2 | acf_100kb | 10 | 5 | 0.1416 | 0.1430 | [0.0750, 0.1951] | 0.0183 | n/a | n/a | 0.974 | 1.000 | pass |
| H3K79me2 | top1_share | 10 | 5 | 0.1762 | 0.1728 | [0.0809, 0.2868] | 0.0218 | n/a | n/a | 0.907 | 1.000 | pass |
| H3K79me2 | gc_slope | 10 | 5 | 5.8035 | 5.0402 | [-0.5450, 16.1752] | 4.4275 | n/a | n/a | 0.013 | 0.087 | fail |
| H3K79me2 | map_slope | 10 | 5 | -0.6725 | -0.7698 | [-0.9396, -0.6034] | 0.0939 | n/a | n/a | 0.405 | 0.963 | pass |
| H3K79me2 | w1_log1p_cpm_25bp | 10 | 5 | 0.1240 | 0.1634 | [0.1302, 0.1801] | 0.0363 | n/a | n/a | 0.092 | 0.455 | pass |
| H3K79me2 | w1_log1p_cpm_1kb | 10 | 5 | 0.4517 | 0.7042 | [0.5557, 0.7681] | 0.2274 | n/a | n/a | 0.233 | 0.804 | pass |
| H3K79me2 | pearson_log1p_cpm_1kb | 10 | 5 | 0.6421 | 0.5580 | [0.4489, 0.6107] | 0.1037 | n/a | n/a | 0.002 | 0.014 | fail |
| H3K79me2 | zero_frac | 10 | 5 | 0.5814 | 0.6241 | [0.3806, 0.7157] | n/a | n/a | n/a | n/a | n/a | report |
| H3K79me2 | q50_cpm | 10 | 5 | 0.0000 | 0.0000 | [0.0000, 0.6117] | n/a | n/a | n/a | n/a | n/a | report |
| H3K79me2 | q90_cpm | 10 | 5 | 1.8051 | 1.7130 | [1.4678, 1.8897] | n/a | n/a | n/a | n/a | n/a | report |
| H3K79me2 | q99_cpm | 10 | 5 | 8.0183 | 6.3395 | [4.0307, 13.6685] | n/a | n/a | n/a | n/a | n/a | report |
| H3K79me2 | q999_cpm | 10 | 5 | 19.4690 | 20.9204 | [8.2454, 30.8355] | n/a | n/a | n/a | n/a | n/a | report |
| H3K9ac | acf_25bp | 4 | 6 | 0.5741 | 0.6881 | [0.4139, 0.7695] | 0.1122 | n/a | n/a | 0.276 | 0.914 | pass |
| H3K9ac | acf_100bp | 4 | 6 | 0.3380 | 0.4952 | [0.2680, 0.6840] | 0.1339 | n/a | n/a | 0.238 | 0.857 | pass |
| H3K9ac | acf_1kb | 4 | 6 | 0.1614 | 0.1979 | [0.1172, 0.4424] | 0.0850 | n/a | n/a | 0.390 | 0.967 | pass |
| H3K9ac | acf_10kb | 4 | 6 | 0.0782 | 0.0799 | [0.0559, 0.2531] | 0.0353 | n/a | n/a | 0.867 | 1.000 | pass |
| H3K9ac | acf_100kb | 4 | 6 | 0.0614 | 0.0638 | [0.0392, 0.2026] | 0.0284 | n/a | n/a | 0.995 | 1.000 | pass |
| H3K9ac | top1_share | 4 | 6 | 0.1566 | 0.1803 | [0.0927, 0.4016] | 0.0746 | n/a | n/a | 0.457 | 0.986 | pass |
| H3K9ac | gc_slope | 4 | 6 | 6.1732 | 6.4181 | [4.7218, 10.7229] | 0.7201 | n/a | n/a | 0.881 | 1.000 | pass |
| H3K9ac | map_slope | 4 | 6 | -0.6877 | -0.6855 | [-0.8518, -0.5082] | 0.0415 | n/a | n/a | 1.000 | 1.000 | pass |
| H3K9ac | w1_log1p_cpm_25bp | 4 | 6 | 0.0932 | 0.0873 | [0.0819, 0.1281] | 0.0129 | n/a | n/a | 0.724 | 1.000 | pass |
| H3K9ac | w1_log1p_cpm_1kb | 4 | 6 | 0.2539 | 0.4326 | [0.3665, 0.6132] | 0.1757 | n/a | n/a | 0.148 | 0.671 | pass |
| H3K9ac | pearson_log1p_cpm_1kb | 4 | 6 | 0.6351 | 0.5767 | [0.5057, 0.6391] | 0.0638 | n/a | n/a | 0.052 | 0.314 | pass |
| H3K9ac | zero_frac | 4 | 6 | 0.7026 | 0.6425 | [0.5720, 0.6705] | n/a | n/a | n/a | n/a | n/a | report |
| H3K9ac | q50_cpm | 4 | 6 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | n/a | n/a | report |
| H3K9ac | q90_cpm | 4 | 6 | 1.9864 | 2.0358 | [1.4148, 2.6625] | n/a | n/a | n/a | n/a | n/a | report |
| H3K9ac | q99_cpm | 4 | 6 | 6.1316 | 6.5231 | [4.3062, 9.0771] | n/a | n/a | n/a | n/a | n/a | report |
| H3K9ac | q999_cpm | 4 | 6 | 20.5538 | 26.5346 | [10.1369, 56.6780] | n/a | n/a | n/a | n/a | n/a | report |
| H3K9me1 | acf_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9me1 | acf_100bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9me1 | acf_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9me1 | acf_10kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9me1 | acf_100kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9me1 | top1_share | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9me1 | gc_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9me1 | map_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9me1 | w1_log1p_cpm_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9me1 | w1_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9me1 | pearson_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K9me1 | zero_frac | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H3K9me1 | q50_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H3K9me1 | q90_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H3K9me1 | q99_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H3K9me1 | q999_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H3K9me3 | acf_25bp | 36 | 13 | 0.3933 | 0.3677 | [0.2042, 0.6605] | 0.0397 | n/a | n/a | 0.809 | 1.000 | pass |
| H3K9me3 | acf_100bp | 36 | 13 | 0.2789 | 0.2544 | [0.1236, 0.5431] | 0.0307 | n/a | n/a | 0.768 | 1.000 | pass |
| H3K9me3 | acf_1kb | 36 | 13 | 0.0807 | 0.1151 | [0.0551, 0.2241] | 0.0348 | n/a | n/a | 0.088 | 0.454 | pass |
| H3K9me3 | acf_10kb | 36 | 13 | 0.0376 | 0.0662 | [0.0372, 0.1197] | 0.0284 | n/a | n/a | 0.002 | 0.020 | fail |
| H3K9me3 | acf_100kb | 36 | 13 | 0.0174 | 0.0440 | [0.0205, 0.0685] | 0.0225 | n/a | n/a | 0.001 | 0.009 | fail |
| H3K9me3 | top1_share | 36 | 13 | 0.0854 | 0.0941 | [0.0563, 0.1233] | 0.0094 | n/a | n/a | 0.198 | 0.762 | pass |
| H3K9me3 | gc_slope | 36 | 13 | 0.0677 | 0.2139 | [-3.2462, 10.0358] | 2.8443 | n/a | n/a | 0.004 | 0.034 | fail |
| H3K9me3 | map_slope | 36 | 13 | -0.5560 | -0.5230 | [-0.7395, -0.3403] | 0.0411 | n/a | n/a | 0.467 | 0.990 | pass |
| H3K9me3 | w1_log1p_cpm_25bp | 36 | 13 | 0.1246 | 0.1362 | [0.1118, 0.1844] | 0.0198 | n/a | n/a | 0.119 | 0.570 | pass |
| H3K9me3 | w1_log1p_cpm_1kb | 36 | 13 | 0.1839 | 0.1982 | [0.1624, 0.2946] | 0.0394 | n/a | n/a | 0.744 | 1.000 | pass |
| H3K9me3 | pearson_log1p_cpm_1kb | 36 | 13 | 0.5060 | 0.4771 | [0.3559, 0.5414] | 0.0260 | n/a | n/a | 0.493 | 0.995 | pass |
| H3K9me3 | zero_frac | 36 | 13 | 0.6557 | 0.6489 | [0.4746, 0.7431] | n/a | n/a | n/a | n/a | n/a | report |
| H3K9me3 | q50_cpm | 36 | 13 | 0.0000 | 0.0000 | [0.0000, 0.8636] | n/a | n/a | n/a | n/a | n/a | report |
| H3K9me3 | q90_cpm | 36 | 13 | 2.1093 | 1.9506 | [1.6092, 2.8286] | n/a | n/a | n/a | n/a | n/a | report |
| H3K9me3 | q99_cpm | 36 | 13 | 5.0853 | 4.9180 | [3.3000, 6.0878] | n/a | n/a | n/a | n/a | n/a | report |
| H3K9me3 | q999_cpm | 36 | 13 | 7.7283 | 8.6600 | [4.8225, 13.6297] | n/a | n/a | n/a | n/a | n/a | report |
| H3T11ph | acf_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3T11ph | acf_100bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3T11ph | acf_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3T11ph | acf_10kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3T11ph | acf_100kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3T11ph | top1_share | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3T11ph | gc_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3T11ph | map_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3T11ph | w1_log1p_cpm_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3T11ph | w1_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3T11ph | pearson_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H3T11ph | zero_frac | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H3T11ph | q50_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H3T11ph | q90_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H3T11ph | q99_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H3T11ph | q999_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H4K12ac | acf_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K12ac | acf_100bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K12ac | acf_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K12ac | acf_10kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K12ac | acf_100kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K12ac | top1_share | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K12ac | gc_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K12ac | map_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K12ac | w1_log1p_cpm_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K12ac | w1_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K12ac | pearson_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K12ac | zero_frac | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H4K12ac | q50_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H4K12ac | q90_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H4K12ac | q99_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H4K12ac | q999_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H4K20me1 | acf_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K20me1 | acf_100bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K20me1 | acf_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K20me1 | acf_10kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K20me1 | acf_100kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K20me1 | top1_share | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K20me1 | gc_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K20me1 | map_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K20me1 | w1_log1p_cpm_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K20me1 | w1_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K20me1 | pearson_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K20me1 | zero_frac | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H4K20me1 | q50_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H4K20me1 | q90_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H4K20me1 | q99_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H4K20me1 | q999_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | n/a | n/a | report |
| H4K5ac | acf_25bp | 8 | 3 | 0.6611 | 0.6229 | [0.4788, 0.7595] | 0.0540 | n/a | n/a | 0.921 | 1.000 | pass |
| H4K5ac | acf_100bp | 8 | 3 | 0.4721 | 0.5220 | [0.2720, 0.6375] | 0.0837 | n/a | n/a | 0.564 | 0.958 | pass |
| H4K5ac | acf_1kb | 8 | 3 | 0.1806 | 0.1865 | [0.1330, 0.4521] | 0.0947 | n/a | n/a | 0.394 | 0.891 | pass |
| H4K5ac | acf_10kb | 8 | 3 | 0.1128 | 0.1368 | [0.0800, 0.2886] | 0.0720 | n/a | n/a | 0.267 | 0.788 | pass |
| H4K5ac | acf_100kb | 8 | 3 | 0.0774 | 0.1057 | [0.0542, 0.1839] | 0.0466 | n/a | n/a | 0.212 | 0.727 | pass |
| H4K5ac | top1_share | 8 | 3 | 0.1157 | 0.0999 | [0.0736, 0.2312] | 0.0398 | n/a | n/a | 0.442 | 0.903 | pass |
| H4K5ac | gc_slope | 8 | 3 | 7.2104 | 8.0481 | [5.6696, 8.2187] | 1.9120 | n/a | n/a | 0.691 | 1.000 | pass |
| H4K5ac | map_slope | 8 | 3 | -0.7441 | -0.8963 | [-1.1756, -0.6667] | 0.1646 | n/a | n/a | 0.218 | 0.739 | pass |
| H4K5ac | w1_log1p_cpm_25bp | 8 | 3 | 0.1116 | 0.1709 | [0.1444, 0.1789] | 0.0528 | n/a | n/a | 0.073 | 0.388 | pass |
| H4K5ac | w1_log1p_cpm_1kb | 8 | 3 | 0.2270 | 0.5968 | [0.5915, 1.0602] | 0.4227 | n/a | n/a | 0.024 | 0.158 | pass |
| H4K5ac | pearson_log1p_cpm_1kb | 8 | 3 | 0.6848 | 0.6190 | [0.4787, 0.6206] | 0.1100 | n/a | n/a | 0.212 | 0.727 | pass |
| H4K5ac | zero_frac | 8 | 3 | 0.6504 | 0.6575 | [0.4893, 0.7400] | n/a | n/a | n/a | n/a | n/a | report |
| H4K5ac | q50_cpm | 8 | 3 | 0.0000 | 0.0000 | [0.0000, 0.6031] | n/a | n/a | n/a | n/a | n/a | report |
| H4K5ac | q90_cpm | 8 | 3 | 2.3367 | 2.1982 | [2.0291, 2.7794] | n/a | n/a | n/a | n/a | n/a | report |
| H4K5ac | q99_cpm | 8 | 3 | 5.8350 | 5.6878 | [4.1873, 10.4608] | n/a | n/a | n/a | n/a | n/a | report |
| H4K5ac | q999_cpm | 8 | 3 | 11.9908 | 9.9537 | [7.0263, 26.7145] | n/a | n/a | n/a | n/a | n/a | report |
| H4K91ac | acf_25bp | 6 | 4 | 0.6283 | 0.7376 | [0.5907, 0.8192] | 0.0749 | n/a | n/a | 0.495 | 0.971 | pass |
| H4K91ac | acf_100bp | 6 | 4 | 0.3990 | 0.4896 | [0.4674, 0.6075] | 0.1020 | n/a | n/a | 0.043 | 0.295 | pass |
| H4K91ac | acf_1kb | 6 | 4 | 0.1342 | 0.2298 | [0.1818, 0.4321] | 0.1374 | n/a | n/a | 0.010 | 0.071 | fail |
| H4K91ac | acf_10kb | 6 | 4 | 0.0960 | 0.1629 | [0.1327, 0.2790] | 0.0916 | n/a | n/a | 0.005 | 0.048 | fail |
| H4K91ac | acf_100kb | 6 | 4 | 0.0663 | 0.1197 | [0.0980, 0.1706] | 0.0615 | n/a | n/a | 0.005 | 0.048 | fail |
| H4K91ac | top1_share | 6 | 4 | 0.0893 | 0.1075 | [0.0818, 0.2481] | 0.0518 | n/a | n/a | 0.143 | 0.676 | pass |
| H4K91ac | gc_slope | 6 | 4 | 5.9102 | 13.1796 | [8.0188, 20.3930] | 7.9541 | n/a | n/a | 0.010 | 0.071 | fail |
| H4K91ac | map_slope | 6 | 4 | -0.7010 | -0.7458 | [-1.1728, -0.6870] | 0.1486 | n/a | n/a | 0.314 | 0.924 | pass |
| H4K91ac | w1_log1p_cpm_25bp | 6 | 4 | 0.1084 | 0.1396 | [0.0926, 0.1629] | 0.0183 | n/a | n/a | 0.857 | 1.000 | pass |
| H4K91ac | w1_log1p_cpm_1kb | 6 | 4 | 0.3941 | 0.4449 | [0.2813, 0.7979] | 0.1306 | n/a | n/a | 0.933 | 1.000 | pass |
| H4K91ac | pearson_log1p_cpm_1kb | 6 | 4 | 0.6504 | 0.7309 | [0.5394, 0.7466] | 0.0694 | n/a | n/a | 0.133 | 0.648 | pass |
| H4K91ac | zero_frac | 6 | 4 | 0.5808 | 0.6546 | [0.5274, 0.7479] | n/a | n/a | n/a | n/a | n/a | report |
| H4K91ac | q50_cpm | 6 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | n/a | n/a | report |
| H4K91ac | q90_cpm | 6 | 4 | 2.1334 | 2.3466 | [2.1417, 2.3530] | n/a | n/a | n/a | n/a | n/a | report |
| H4K91ac | q99_cpm | 6 | 4 | 4.9897 | 6.1522 | [4.7915, 10.0310] | n/a | n/a | n/a | n/a | n/a | report |
| H4K91ac | q999_cpm | 6 | 4 | 8.4838 | 10.3773 | [7.4411, 29.8580] | n/a | n/a | n/a | n/a | n/a | report |
| chipseq-control | acf_25bp | 36 | 35 | 0.3960 | 0.3696 | [0.1606, 0.7895] | 0.0416 | n/a | n/a | 0.539 | 0.995 | pass |
| chipseq-control | acf_100bp | 36 | 35 | 0.2209 | 0.2133 | [0.1249, 0.4531] | 0.0221 | n/a | n/a | 0.764 | 1.000 | pass |
| chipseq-control | acf_1kb | 36 | 35 | 0.0624 | 0.0586 | [0.0435, 0.1483] | 0.0096 | n/a | n/a | 0.197 | 0.766 | pass |
| chipseq-control | acf_10kb | 36 | 35 | 0.0515 | 0.0472 | [0.0340, 0.1155] | 0.0077 | n/a | n/a | 0.232 | 0.825 | pass |
| chipseq-control | acf_100kb | 36 | 35 | 0.0327 | 0.0293 | [0.0181, 0.0870] | 0.0086 | n/a | n/a | 0.051 | 0.329 | pass |
| chipseq-control | top1_share | 36 | 35 | 0.0659 | 0.0593 | [0.0468, 0.0763] | 0.0043 | n/a | n/a | 0.128 | 0.614 | pass |
| chipseq-control | gc_slope | 36 | 35 | -0.1028 | 0.2971 | [-2.8959, 8.0179] | 1.4077 | n/a | n/a | 0.039 | 0.263 | pass |
| chipseq-control | map_slope | 36 | 35 | -0.6547 | -0.7308 | [-0.9348, -0.4793] | 0.0655 | n/a | n/a | 0.038 | 0.258 | pass |
| chipseq-control | w1_log1p_cpm_25bp | 36 | 35 | 0.1247 | 0.1280 | [0.1089, 0.1666] | 0.0052 | n/a | n/a | 0.693 | 1.000 | pass |
| chipseq-control | w1_log1p_cpm_1kb | 36 | 35 | 0.1249 | 0.1491 | [0.1105, 0.2605] | 0.0450 | n/a | n/a | 0.002 | 0.017 | fail |
| chipseq-control | pearson_log1p_cpm_1kb | 36 | 35 | 0.5785 | 0.6795 | [0.5553, 0.7356] | 0.0816 | n/a | n/a | 0.000 | 0.004 | fail |
| chipseq-control | zero_frac | 36 | 35 | 0.5721 | 0.5096 | [0.3794, 0.6438] | n/a | n/a | n/a | n/a | n/a | report |
| chipseq-control | q50_cpm | 36 | 35 | 0.0000 | 0.0000 | [0.0000, 0.9141] | n/a | n/a | n/a | n/a | n/a | report |
| chipseq-control | q90_cpm | 36 | 35 | 2.0272 | 1.9638 | [1.4446, 2.8638] | n/a | n/a | n/a | n/a | n/a | report |
| chipseq-control | q99_cpm | 36 | 35 | 3.7971 | 3.8962 | [2.8430, 4.9740] | n/a | n/a | n/a | n/a | n/a | report |
| chipseq-control | q999_cpm | 36 | 35 | 5.8517 | 5.0871 | [3.9075, 6.6518] | n/a | n/a | n/a | n/a | n/a | report |

| assay | syn peak log SD | real peak log SD | syn background log SD | real background log SD |
|---|---|---|---|---|
| ATAC-seq | 0.372 | 0.351 | 0.248 | 0.123 |
| DNase-seq | 0.184 | 0.325 | 0.221 | 0.208 |
| H2AFZ | 0.297 | 0.337 | 0.303 | 0.202 |
| H2AK5ac | 0.324 | 0.375 | 0.262 | 0.440 |
| H2AK9ac | n/a | n/a | n/a | n/a |
| H2BK120ac | 0.670 | 0.745 | 0.909 | 0.580 |
| H2BK12ac | 0.076 | 0.356 | 0.123 | 0.407 |
| H2BK15ac | n/a | n/a | n/a | n/a |
| H2BK20ac | n/a | n/a | n/a | n/a |
| H2BK5ac | 0.197 | 0.504 | 0.185 | 0.331 |
| H3K14ac | 0.103 | 0.193 | 0.213 | 0.244 |
| H3K23ac | 0.304 | 0.239 | 0.493 | 0.142 |
| H3K23me2 | n/a | n/a | n/a | n/a |
| H3K27ac | 0.526 | 0.550 | 0.567 | 0.543 |
| H3K27me3 | 0.341 | 0.450 | 0.396 | 0.432 |
| H3K36me3 | 0.508 | 0.445 | 0.806 | 0.473 |
| H3K4ac | 0.163 | 0.606 | 0.221 | 0.462 |
| H3K4me1 | 0.525 | 0.546 | 0.751 | 0.523 |
| H3K4me2 | 0.017 | 0.431 | 0.023 | 0.485 |
| H3K4me3 | 0.571 | 0.696 | 0.412 | 0.625 |
| H3K56ac | 0.165 | 0.510 | 0.178 | 0.262 |
| H3K79me1 | 0.188 | 0.281 | 0.142 | 0.403 |
| H3K79me2 | 0.380 | 0.615 | 0.818 | 0.613 |
| H3K9ac | 0.265 | 0.584 | 0.395 | 0.376 |
| H3K9me1 | n/a | n/a | n/a | n/a |
| H3K9me3 | 0.281 | 0.360 | 0.186 | 0.183 |
| H3T11ph | n/a | n/a | n/a | n/a |
| H4K12ac | n/a | n/a | n/a | n/a |
| H4K20me1 | n/a | n/a | n/a | n/a |
| H4K5ac | 0.388 | 0.733 | 0.478 | 0.640 |
| H4K91ac | 0.209 | 0.550 | 0.180 | 0.405 |
| chipseq-control | 0.088 | 0.167 | 0.053 | 0.117 |

| cell (assay, run type, read length, lab, platform) | support | syn | gated share | checked by nearest settings |
|---|---|---|---|---|
| ATAC-seq, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | in | 3 | 1.000 | exact |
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
| ATAC-seq, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002001 | in | 2 | 1.000 | exact |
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
Gate detail: failing assays ['DNase-seq', 'H3K9me3', 'chipseq-control']; missing high-weight none; short cells 0; failed components ['depth', 'dedup', 'mapq', 'readlen']; untested components none; unwired none.
Nearest settings (D27): 0.470 of tracks gated against real tracks at the nearest settings (35 cells; relaxed axes {'read length': 171, 'run type': 170, 'depth': 1}).

Ungated share: 0.000 (37 extrapolation cells)
Calibration: calibrated (qc2 calibrated, count model calibrated, effects calibrated, floor calibrated)
Assays passing: 5 of 8 high-weight; 11 of 32 all; high-weight failing 3 (bar <=2 of 8 + floor)
Gate: fail
