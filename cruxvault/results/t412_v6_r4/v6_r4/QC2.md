# QC v2 (set-level rule)

Synthetic `/project/compbio-lab/mfa76/t412/synth/v6_r4/tables/synth` against real `/project/compbio-lab/mfa76/t412/data/tables/eic_v1_3_2_c3` (uniform layer, fold of 15 experiments excluded), chromosomes chr21, seed 0, calibration `/project/compbio-lab/mfa76/t412/code_v6_C24r4/tools/t412/fits/qc2_calibration.json` (alpha 0.1). Per assay, the set of synthetic tracks is compared with the set of real training tracks, both thinned to the set depth; a statistic fails when its min-p adjusted p <= alpha.

| assay | high-weight | syn | gated | real | set log2 depth | validity | marginals | correlation | count model | pass |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | no | 4 | 4 | 3 | 25.25 | pass | not run | not run | fail | fail |
| DNase-seq | yes | 20 | 20 | 16 | 24.00 | pass | fail | pass | pass | fail |
| H2AFZ | no | 6 | 6 | 5 | 23.50 | pass | pass | pass | pass | pass |
| H2AK5ac | no | 4 | 4 | 4 | 24.25 | pass | pass | pass | pass | pass |
| H2AK9ac | no | 4 | 4 | 1 | 23.25 | pass | not run | not run | pass | fail |
| H2BK12ac | no | 6 | 6 | 4 | 23.25 | pass | pass | pass | pass | pass |
| H2BK15ac | no | 8 | 8 | 3 | 22.75 | pass | pass | pass | pass | pass |
| H2BK20ac | no | 6 | 6 | 2 | 24.25 | pass | not run | not run | fail | fail |
| H3K14ac | no | 2 | 2 | 4 | 24.50 | pass | not run | not run | fail | fail |
| H3K23ac | no | 2 | 2 | 3 | 23.75 | pass | not run | not run | pass | fail |
| H3K23me2 | no | 6 | 6 | 2 | 24.75 | pass | not run | not run | fail | fail |
| H3K27ac | yes | 36 | 36 | 17 | 22.50 | pass | pass | pass | pass | pass |
| H3K27me3 | yes | 36 | 36 | 10 | 21.75 | pass | pass | pass | pass | pass |
| H3K36me3 | yes | 36 | 36 | 15 | 21.50 | pass | fail | pass | pass | fail |
| H3K4ac | no | 6 | 6 | 4 | 24.25 | pass | pass | pass | pass | pass |
| H3K4me1 | yes | 36 | 36 | 13 | 22.75 | pass | pass | pass | pass | pass |
| H3K4me2 | no | 6 | 6 | 6 | 23.25 | pass | pass | fail | pass | fail |
| H3K4me3 | yes | 36 | 36 | 23 | 22.75 | pass | pass | pass | pass | pass |
| H3K56ac | no | 2 | 2 | 3 | 23.75 | pass | not run | not run | pass | fail |
| H3K79me1 | no | 2 | 2 | 4 | 24.25 | pass | not run | not run | pass | fail |
| H3K79me2 | no | 4 | 4 | 5 | 24.50 | pass | pass | pass | pass | pass |
| H3K9me1 | no | 8 | 8 | 2 | 24.25 | pass | not run | not run | pass | fail |
| H3K9me3 | yes | 36 | 36 | 13 | 22.50 | pass | fail | pass | pass | fail |
| H3T11ph | no | 6 | 6 | 1 | 22.75 | pass | not run | not run | pass | fail |
| H4K12ac | no | 6 | 6 | 1 | 23.00 | pass | not run | not run | fail | fail |
| H4K20me1 | no | 4 | 4 | 2 | 24.25 | pass | not run | not run | fail | fail |
| H4K5ac | no | 4 | 4 | 3 | 23.00 | pass | not run | not run | fail | fail |
| H4K8ac | no | 8 | 8 | 5 | 23.25 | pass | pass | pass | fail | fail |
| H4K91ac | no | 8 | 8 | 4 | 23.75 | pass | pass | pass | pass | pass |
| chipseq-control | yes | 36 | 36 | 35 | 23.25 | pass | fail | fail | fail | fail |

| assay | statistic | n syn | n real | syn median | real median | real 5-95 % | set distance | p | adjusted p | status |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | acf_25bp | 4 | 3 | 0.7750 | 0.6965 | [0.6729, 0.7018] | n/a | n/a | n/a | not run |
| ATAC-seq | acf_100bp | 4 | 3 | 0.5793 | 0.5433 | [0.4969, 0.5933] | n/a | n/a | n/a | not run |
| ATAC-seq | acf_1kb | 4 | 3 | 0.2416 | 0.2640 | [0.1844, 0.2964] | n/a | n/a | n/a | not run |
| ATAC-seq | acf_10kb | 4 | 3 | 0.0899 | 0.1336 | [0.0908, 0.1433] | n/a | n/a | n/a | not run |
| ATAC-seq | acf_100kb | 4 | 3 | 0.0551 | 0.0925 | [0.0486, 0.1026] | n/a | n/a | n/a | not run |
| ATAC-seq | top1_share | 4 | 3 | 0.1051 | 0.1113 | [0.0694, 0.1895] | n/a | n/a | n/a | not run |
| ATAC-seq | gc_slope | 4 | 3 | 4.0466 | 4.2299 | [3.1928, 4.9812] | n/a | n/a | n/a | not run |
| ATAC-seq | map_slope | 4 | 3 | -0.2493 | 0.0169 | [-0.0533, 0.0673] | n/a | n/a | n/a | not run |
| ATAC-seq | w1_log1p_cpm_25bp | 4 | 3 | 0.0819 | 0.0659 | [0.0489, 0.0684] | n/a | n/a | n/a | not run |
| ATAC-seq | w1_log1p_cpm_1kb | 4 | 3 | 0.1372 | 0.1808 | [0.1319, 0.1941] | n/a | n/a | n/a | not run |
| ATAC-seq | pearson_log1p_cpm_1kb | 4 | 3 | 0.7421 | 0.7747 | [0.7605, 0.7877] | n/a | n/a | n/a | not run |
| ATAC-seq | zero_frac | 4 | 3 | 0.3175 | 0.2545 | [0.2274, 0.2899] | n/a | n/a | n/a | report |
| ATAC-seq | q50_cpm | 4 | 3 | 0.4368 | 0.3541 | [0.3514, 0.6601] | n/a | n/a | n/a | report |
| ATAC-seq | q90_cpm | 4 | 3 | 1.7372 | 1.4164 | [1.4055, 1.7034] | n/a | n/a | n/a | report |
| ATAC-seq | q99_cpm | 4 | 3 | 4.1561 | 4.2493 | [3.2360, 5.4804] | n/a | n/a | n/a | report |
| ATAC-seq | q999_cpm | 4 | 3 | 12.9061 | 14.1644 | [7.6634, 26.3780] | n/a | n/a | n/a | report |
| DNase-seq | acf_25bp | 20 | 16 | 0.6185 | 0.5982 | [0.3978, 0.7230] | 0.0999 | 0.103 | 0.358 | pass |
| DNase-seq | acf_100bp | 20 | 16 | 0.4344 | 0.4835 | [0.3307, 0.5925] | 0.1146 | 0.059 | 0.215 | pass |
| DNase-seq | acf_1kb | 20 | 16 | 0.1847 | 0.1621 | [0.1064, 0.3056] | 0.0522 | 0.157 | 0.499 | pass |
| DNase-seq | acf_10kb | 20 | 16 | 0.0959 | 0.0743 | [0.0474, 0.1806] | 0.0144 | 0.573 | 0.983 | pass |
| DNase-seq | acf_100kb | 20 | 16 | 0.0695 | 0.0480 | [0.0282, 0.1236] | 0.0133 | 0.380 | 0.859 | pass |
| DNase-seq | top1_share | 20 | 16 | 0.1300 | 0.2079 | [0.1083, 0.3238] | 0.0507 | 0.111 | 0.382 | pass |
| DNase-seq | gc_slope | 20 | 16 | 4.9649 | 3.7705 | [1.0419, 5.8894] | 1.8913 | 0.050 | 0.193 | pass |
| DNase-seq | map_slope | 20 | 16 | -0.7356 | -0.7072 | [-0.8379, -0.5621] | 0.0604 | 0.164 | 0.516 | pass |
| DNase-seq | w1_log1p_cpm_25bp | 20 | 16 | 0.0772 | 0.0687 | [0.0431, 0.1150] | 0.0231 | 0.077 | 0.274 | pass |
| DNase-seq | w1_log1p_cpm_1kb | 20 | 16 | 0.2897 | 0.2207 | [0.1619, 0.3175] | 0.3053 | 0.010 | 0.046 | fail |
| DNase-seq | pearson_log1p_cpm_1kb | 20 | 16 | 0.6477 | 0.6431 | [0.5778, 0.7039] | 0.0369 | 0.136 | 0.447 | pass |
| DNase-seq | zero_frac | 20 | 16 | 0.5587 | 0.5494 | [0.4998, 0.6556] | n/a | n/a | n/a | report |
| DNase-seq | q50_cpm | 20 | 16 | 0.0000 | 0.0000 | [0.0000, 0.2095] | n/a | n/a | n/a | report |
| DNase-seq | q90_cpm | 20 | 16 | 1.7427 | 1.6785 | [1.5969, 1.9243] | n/a | n/a | n/a | report |
| DNase-seq | q99_cpm | 20 | 16 | 5.4001 | 6.3994 | [4.2518, 9.1566] | n/a | n/a | n/a | report |
| DNase-seq | q999_cpm | 20 | 16 | 15.3147 | 29.5149 | [12.5458, 51.0857] | n/a | n/a | n/a | report |
| H2AFZ | acf_25bp | 6 | 5 | 0.6420 | 0.5117 | [0.4304, 0.7240] | 0.0983 | 0.108 | 0.617 | pass |
| H2AFZ | acf_100bp | 6 | 5 | 0.4169 | 0.4488 | [0.2825, 0.5278] | 0.0417 | 0.985 | 1.000 | pass |
| H2AFZ | acf_1kb | 6 | 5 | 0.1605 | 0.2072 | [0.0919, 0.2960] | 0.0541 | 0.370 | 0.989 | pass |
| H2AFZ | acf_10kb | 6 | 5 | 0.0671 | 0.1075 | [0.0573, 0.1902] | 0.0550 | 0.037 | 0.281 | pass |
| H2AFZ | acf_100kb | 6 | 5 | 0.0385 | 0.0638 | [0.0352, 0.1320] | 0.0436 | 0.017 | 0.149 | pass |
| H2AFZ | top1_share | 6 | 5 | 0.1427 | 0.1402 | [0.0961, 0.1810] | 0.0129 | 0.907 | 1.000 | pass |
| H2AFZ | gc_slope | 6 | 5 | 4.0069 | 3.1351 | [0.6076, 16.6364] | 4.2212 | 0.065 | 0.439 | pass |
| H2AFZ | map_slope | 6 | 5 | -0.6978 | -0.8775 | [-0.9340, -0.6497] | 0.0841 | 0.331 | 0.972 | pass |
| H2AFZ | w1_log1p_cpm_25bp | 6 | 5 | 0.0999 | 0.1046 | [0.0836, 0.1566] | 0.0147 | 0.916 | 1.000 | pass |
| H2AFZ | w1_log1p_cpm_1kb | 6 | 5 | 0.3647 | 0.2923 | [0.2396, 0.5900] | 0.0861 | 0.392 | 0.996 | pass |
| H2AFZ | pearson_log1p_cpm_1kb | 6 | 5 | 0.5488 | 0.5715 | [0.3696, 0.5911] | 0.0536 | 0.165 | 0.773 | pass |
| H2AFZ | zero_frac | 6 | 5 | 0.7004 | 0.6378 | [0.4908, 0.7063] | n/a | n/a | n/a | report |
| H2AFZ | q50_cpm | 6 | 5 | 0.0000 | 0.0000 | [0.0000, 0.5802] | n/a | n/a | n/a | report |
| H2AFZ | q90_cpm | 6 | 5 | 2.4281 | 2.1864 | [1.5756, 2.8212] | n/a | n/a | n/a | report |
| H2AFZ | q99_cpm | 6 | 5 | 6.8157 | 5.4660 | [5.1331, 8.0707] | n/a | n/a | n/a | report |
| H2AFZ | q999_cpm | 6 | 5 | 16.1619 | 15.7131 | [9.9656, 21.1528] | n/a | n/a | n/a | report |
| H2AK5ac | acf_25bp | 4 | 4 | 0.7364 | 0.7325 | [0.5844, 0.8377] | 0.0750 | 1.000 | 1.000 | pass |
| H2AK5ac | acf_100bp | 4 | 4 | 0.3769 | 0.6156 | [0.4629, 0.6447] | 0.2217 | 0.200 | 0.743 | pass |
| H2AK5ac | acf_1kb | 4 | 4 | 0.1016 | 0.3412 | [0.2866, 0.4697] | 0.1802 | 0.143 | 0.571 | pass |
| H2AK5ac | acf_10kb | 4 | 4 | 0.0776 | 0.2570 | [0.2263, 0.3567] | 0.1415 | 0.143 | 0.571 | pass |
| H2AK5ac | acf_100kb | 4 | 4 | 0.0479 | 0.1921 | [0.1574, 0.2428] | 0.1072 | 0.143 | 0.571 | pass |
| H2AK5ac | top1_share | 4 | 4 | 0.0676 | 0.1065 | [0.0695, 0.1863] | 0.0474 | 0.114 | 0.471 | pass |
| H2AK5ac | gc_slope | 4 | 4 | 2.6836 | 11.3218 | [9.2067, 18.7092] | 9.0515 | 0.029 | 0.214 | pass |
| H2AK5ac | map_slope | 4 | 4 | -0.6909 | -0.8589 | [-1.1189, -0.6237] | 0.1900 | 0.314 | 0.857 | pass |
| H2AK5ac | w1_log1p_cpm_25bp | 4 | 4 | 0.1237 | 0.1166 | [0.0924, 0.1302] | 0.0088 | 1.000 | 1.000 | pass |
| H2AK5ac | w1_log1p_cpm_1kb | 4 | 4 | 0.4999 | 0.3855 | [0.3664, 0.8488] | 0.1738 | 0.657 | 1.000 | pass |
| H2AK5ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.6329 | 0.7961 | [0.6689, 0.8096] | 0.1300 | 0.200 | 0.743 | pass |
| H2AK5ac | zero_frac | 4 | 4 | 0.4622 | 0.5976 | [0.4360, 0.6920] | n/a | n/a | n/a | report |
| H2AK5ac | q50_cpm | 4 | 4 | 0.5349 | 0.0000 | [0.0000, 0.3969] | n/a | n/a | n/a | report |
| H2AK5ac | q90_cpm | 4 | 4 | 1.9183 | 2.1377 | [1.7493, 2.5620] | n/a | n/a | n/a | report |
| H2AK5ac | q99_cpm | 4 | 4 | 3.9531 | 5.7996 | [4.3485, 9.0437] | n/a | n/a | n/a | report |
| H2AK5ac | q999_cpm | 4 | 4 | 6.3720 | 10.3349 | [6.0569, 20.1707] | n/a | n/a | n/a | report |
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
| H2BK12ac | acf_25bp | 6 | 4 | 0.7548 | 0.5479 | [0.4544, 0.6361] | 0.1824 | 0.152 | 0.495 | pass |
| H2BK12ac | acf_100bp | 6 | 4 | 0.5705 | 0.4156 | [0.2901, 0.4492] | 0.1478 | 0.195 | 0.624 | pass |
| H2BK12ac | acf_1kb | 6 | 4 | 0.2696 | 0.2130 | [0.1314, 0.2642] | 0.0566 | 0.576 | 1.000 | pass |
| H2BK12ac | acf_10kb | 6 | 4 | 0.1805 | 0.1446 | [0.0959, 0.1947] | 0.0316 | 0.729 | 1.000 | pass |
| H2BK12ac | acf_100kb | 6 | 4 | 0.1309 | 0.0960 | [0.0700, 0.1351] | 0.0291 | 0.367 | 0.924 | pass |
| H2BK12ac | top1_share | 6 | 4 | 0.1429 | 0.1244 | [0.0951, 0.1692] | 0.0107 | 0.852 | 1.000 | pass |
| H2BK12ac | gc_slope | 6 | 4 | 16.9985 | 16.4155 | [9.2935, 21.3340] | 2.9687 | 0.681 | 1.000 | pass |
| H2BK12ac | map_slope | 6 | 4 | -0.6630 | -0.7943 | [-0.9004, -0.7502] | 0.1185 | 0.243 | 0.771 | pass |
| H2BK12ac | w1_log1p_cpm_25bp | 6 | 4 | 0.0840 | 0.0866 | [0.0682, 0.1393] | 0.0128 | 0.624 | 1.000 | pass |
| H2BK12ac | w1_log1p_cpm_1kb | 6 | 4 | 0.4118 | 0.4985 | [0.4927, 0.5521] | 0.1030 | 0.890 | 1.000 | pass |
| H2BK12ac | pearson_log1p_cpm_1kb | 6 | 4 | 0.7329 | 0.7391 | [0.7161, 0.7500] | 0.0207 | 0.905 | 1.000 | pass |
| H2BK12ac | zero_frac | 6 | 4 | 0.6952 | 0.7318 | [0.6454, 0.7737] | n/a | n/a | n/a | report |
| H2BK12ac | q50_cpm | 6 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H2BK12ac | q90_cpm | 6 | 4 | 2.1803 | 1.7895 | [1.6837, 2.3369] | n/a | n/a | n/a | report |
| H2BK12ac | q99_cpm | 6 | 4 | 7.1625 | 6.8096 | [4.9159, 9.0087] | n/a | n/a | n/a | report |
| H2BK12ac | q999_cpm | 6 | 4 | 14.3251 | 11.9064 | [8.5370, 17.7667] | n/a | n/a | n/a | report |
| H2BK15ac | acf_25bp | 8 | 3 | 0.4600 | 0.5661 | [0.2910, 0.6566] | 0.0825 | 0.758 | 1.000 | pass |
| H2BK15ac | acf_100bp | 8 | 3 | 0.2786 | 0.3123 | [0.1607, 0.4744] | 0.0688 | 1.000 | 1.000 | pass |
| H2BK15ac | acf_1kb | 8 | 3 | 0.1160 | 0.1599 | [0.0803, 0.3414] | 0.0524 | 0.855 | 1.000 | pass |
| H2BK15ac | acf_10kb | 8 | 3 | 0.0805 | 0.1176 | [0.0605, 0.2499] | 0.0469 | 0.655 | 1.000 | pass |
| H2BK15ac | acf_100kb | 8 | 3 | 0.0490 | 0.0859 | [0.0408, 0.1596] | 0.0323 | 0.552 | 0.988 | pass |
| H2BK15ac | top1_share | 8 | 3 | 0.1253 | 0.1535 | [0.1184, 0.1671] | 0.0180 | 0.697 | 1.000 | pass |
| H2BK15ac | gc_slope | 8 | 3 | 3.8097 | 7.1174 | [6.3421, 12.4969] | 2.9957 | 0.327 | 0.915 | pass |
| H2BK15ac | map_slope | 8 | 3 | -0.7831 | -0.9428 | [-1.0439, -0.5864] | 0.1661 | 0.121 | 0.509 | pass |
| H2BK15ac | w1_log1p_cpm_25bp | 8 | 3 | 0.0627 | 0.0739 | [0.0670, 0.0868] | 0.0270 | 0.739 | 1.000 | pass |
| H2BK15ac | w1_log1p_cpm_1kb | 8 | 3 | 0.6056 | 0.4845 | [0.4603, 0.6292] | 0.1123 | 0.836 | 1.000 | pass |
| H2BK15ac | pearson_log1p_cpm_1kb | 8 | 3 | 0.5901 | 0.5126 | [0.5108, 0.5163] | 0.1089 | 0.055 | 0.273 | pass |
| H2BK15ac | zero_frac | 8 | 3 | 0.7858 | 0.7888 | [0.7659, 0.8135] | n/a | n/a | n/a | report |
| H2BK15ac | q50_cpm | 8 | 3 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H2BK15ac | q90_cpm | 8 | 3 | 2.6352 | 2.6707 | [1.8315, 2.7391] | n/a | n/a | n/a | report |
| H2BK15ac | q99_cpm | 8 | 3 | 7.8616 | 8.0122 | [5.7453, 8.6235] | n/a | n/a | n/a | report |
| H2BK15ac | q999_cpm | 8 | 3 | 11.9062 | 16.0245 | [11.4905, 17.2470] | n/a | n/a | n/a | report |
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
| H3K14ac | acf_25bp | 2 | 4 | 0.8634 | 0.8067 | [0.7753, 0.8604] | n/a | n/a | n/a | not run |
| H3K14ac | acf_100bp | 2 | 4 | 0.6261 | 0.6022 | [0.5640, 0.6451] | n/a | n/a | n/a | not run |
| H3K14ac | acf_1kb | 2 | 4 | 0.3355 | 0.3204 | [0.2653, 0.4358] | n/a | n/a | n/a | not run |
| H3K14ac | acf_10kb | 2 | 4 | 0.2239 | 0.2265 | [0.1818, 0.3232] | n/a | n/a | n/a | not run |
| H3K14ac | acf_100kb | 2 | 4 | 0.1760 | 0.1780 | [0.1419, 0.2353] | n/a | n/a | n/a | not run |
| H3K14ac | top1_share | 2 | 4 | 0.1656 | 0.1278 | [0.0960, 0.1565] | n/a | n/a | n/a | not run |
| H3K14ac | gc_slope | 2 | 4 | 15.3124 | 15.9184 | [7.8657, 22.1314] | n/a | n/a | n/a | not run |
| H3K14ac | map_slope | 2 | 4 | -0.8069 | -0.8449 | [-0.9640, -0.7823] | n/a | n/a | n/a | not run |
| H3K14ac | w1_log1p_cpm_25bp | 2 | 4 | 0.0517 | 0.0604 | [0.0474, 0.0922] | n/a | n/a | n/a | not run |
| H3K14ac | w1_log1p_cpm_1kb | 2 | 4 | 0.3203 | 0.2176 | [0.1881, 0.3262] | n/a | n/a | n/a | not run |
| H3K14ac | pearson_log1p_cpm_1kb | 2 | 4 | 0.7982 | 0.7757 | [0.6109, 0.8051] | n/a | n/a | n/a | not run |
| H3K14ac | zero_frac | 2 | 4 | 0.6084 | 0.6087 | [0.5231, 0.6293] | n/a | n/a | n/a | report |
| H3K14ac | q50_cpm | 2 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K14ac | q90_cpm | 2 | 4 | 2.2267 | 2.0856 | [1.9381, 2.3049] | n/a | n/a | n/a | report |
| H3K14ac | q99_cpm | 2 | 4 | 7.4815 | 6.5257 | [4.8701, 7.5730] | n/a | n/a | n/a | report |
| H3K14ac | q999_cpm | 2 | 4 | 19.1918 | 13.2384 | [9.4597, 16.7988] | n/a | n/a | n/a | report |
| H3K23ac | acf_25bp | 2 | 3 | 0.6325 | 0.6589 | [0.6518, 0.7144] | n/a | n/a | n/a | not run |
| H3K23ac | acf_100bp | 2 | 3 | 0.3613 | 0.5016 | [0.4206, 0.5229] | n/a | n/a | n/a | not run |
| H3K23ac | acf_1kb | 2 | 3 | 0.1329 | 0.2471 | [0.2038, 0.3402] | n/a | n/a | n/a | not run |
| H3K23ac | acf_10kb | 2 | 3 | 0.0999 | 0.1865 | [0.1557, 0.2540] | n/a | n/a | n/a | not run |
| H3K23ac | acf_100kb | 2 | 3 | 0.0774 | 0.1542 | [0.1263, 0.1872] | n/a | n/a | n/a | not run |
| H3K23ac | top1_share | 2 | 3 | 0.0922 | 0.1081 | [0.0854, 0.1523] | n/a | n/a | n/a | not run |
| H3K23ac | gc_slope | 2 | 3 | 6.6775 | 15.2051 | [7.3089, 20.0881] | n/a | n/a | n/a | not run |
| H3K23ac | map_slope | 2 | 3 | -0.7164 | -0.8830 | [-1.1866, -0.5898] | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_25bp | 2 | 3 | 0.1081 | 0.0745 | [0.0744, 0.1208] | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_1kb | 2 | 3 | 0.4323 | 0.3383 | [0.2495, 0.3629] | n/a | n/a | n/a | not run |
| H3K23ac | pearson_log1p_cpm_1kb | 2 | 3 | 0.6738 | 0.6831 | [0.5502, 0.6993] | n/a | n/a | n/a | not run |
| H3K23ac | zero_frac | 2 | 3 | 0.6197 | 0.7028 | [0.5945, 0.7057] | n/a | n/a | n/a | report |
| H3K23ac | q50_cpm | 2 | 3 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K23ac | q90_cpm | 2 | 3 | 2.4066 | 2.5785 | [2.5721, 2.7187] | n/a | n/a | n/a | report |
| H3K23ac | q99_cpm | 2 | 3 | 4.9744 | 6.8356 | [5.3120, 7.6456] | n/a | n/a | n/a | report |
| H3K23ac | q999_cpm | 2 | 3 | 8.2906 | 9.5698 | [7.8997, 16.0414] | n/a | n/a | n/a | report |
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
| H3K27ac | acf_25bp | 36 | 17 | 0.3816 | 0.3721 | [0.1911, 0.6416] | 0.0789 | 0.273 | 0.814 | pass |
| H3K27ac | acf_100bp | 36 | 17 | 0.2692 | 0.3040 | [0.1646, 0.6021] | 0.0693 | 0.434 | 0.954 | pass |
| H3K27ac | acf_1kb | 36 | 17 | 0.1267 | 0.1391 | [0.0755, 0.4216] | 0.0514 | 0.431 | 0.953 | pass |
| H3K27ac | acf_10kb | 36 | 17 | 0.0622 | 0.0691 | [0.0374, 0.1642] | 0.0168 | 0.498 | 0.978 | pass |
| H3K27ac | acf_100kb | 36 | 17 | 0.0458 | 0.0485 | [0.0195, 0.0833] | 0.0127 | 0.341 | 0.890 | pass |
| H3K27ac | top1_share | 36 | 17 | 0.1675 | 0.1920 | [0.0923, 0.4931] | 0.0423 | 0.377 | 0.920 | pass |
| H3K27ac | gc_slope | 36 | 17 | 6.4830 | 5.4064 | [0.1553, 10.3434] | 1.4654 | 0.172 | 0.634 | pass |
| H3K27ac | map_slope | 36 | 17 | -0.6297 | -0.6929 | [-0.9479, -0.5193] | 0.0478 | 0.420 | 0.946 | pass |
| H3K27ac | w1_log1p_cpm_25bp | 36 | 17 | 0.1162 | 0.1264 | [0.0982, 0.1716] | 0.0112 | 0.456 | 0.965 | pass |
| H3K27ac | w1_log1p_cpm_1kb | 36 | 17 | 0.3415 | 0.4056 | [0.2948, 1.0774] | 0.1513 | 0.260 | 0.791 | pass |
| H3K27ac | pearson_log1p_cpm_1kb | 36 | 17 | 0.5020 | 0.4669 | [0.3794, 0.5335] | 0.0342 | 0.044 | 0.209 | pass |
| H3K27ac | zero_frac | 36 | 17 | 0.7928 | 0.7464 | [0.6423, 0.8728] | n/a | n/a | n/a | report |
| H3K27ac | q50_cpm | 36 | 17 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K27ac | q90_cpm | 36 | 17 | 2.1368 | 1.8343 | [1.4315, 2.9341] | n/a | n/a | n/a | report |
| H3K27ac | q99_cpm | 36 | 17 | 7.5248 | 7.3357 | [4.2831, 11.8951] | n/a | n/a | n/a | report |
| H3K27ac | q999_cpm | 36 | 17 | 19.6891 | 24.7453 | [9.7065, 70.3605] | n/a | n/a | n/a | report |
| H3K27me3 | acf_25bp | 36 | 10 | 0.2888 | 0.1788 | [0.1195, 0.4450] | 0.0855 | 0.207 | 0.729 | pass |
| H3K27me3 | acf_100bp | 36 | 10 | 0.1951 | 0.1293 | [0.0708, 0.3957] | 0.0526 | 0.495 | 0.982 | pass |
| H3K27me3 | acf_1kb | 36 | 10 | 0.0641 | 0.0726 | [0.0289, 0.2727] | 0.0141 | 0.999 | 1.000 | pass |
| H3K27me3 | acf_10kb | 36 | 10 | 0.0456 | 0.0506 | [0.0183, 0.1992] | 0.0110 | 0.988 | 1.000 | pass |
| H3K27me3 | acf_100kb | 36 | 10 | 0.0302 | 0.0298 | [0.0105, 0.1237] | 0.0056 | 1.000 | 1.000 | pass |
| H3K27me3 | top1_share | 36 | 10 | 0.1353 | 0.1555 | [0.1005, 0.2228] | 0.0183 | 0.256 | 0.804 | pass |
| H3K27me3 | gc_slope | 36 | 10 | 6.6053 | 7.5728 | [1.0218, 12.1769] | 1.0809 | 0.789 | 1.000 | pass |
| H3K27me3 | map_slope | 36 | 10 | -0.6446 | -0.7134 | [-0.9723, -0.5785] | 0.0841 | 0.068 | 0.335 | pass |
| H3K27me3 | w1_log1p_cpm_25bp | 36 | 10 | 0.0889 | 0.0519 | [0.0380, 0.1680] | 0.0224 | 0.169 | 0.644 | pass |
| H3K27me3 | w1_log1p_cpm_1kb | 36 | 10 | 0.2313 | 0.1972 | [0.1537, 0.8625] | 0.0758 | 0.594 | 0.996 | pass |
| H3K27me3 | pearson_log1p_cpm_1kb | 36 | 10 | 0.5144 | 0.5016 | [0.4111, 0.5677] | 0.0375 | 0.188 | 0.686 | pass |
| H3K27me3 | zero_frac | 36 | 10 | 0.8231 | 0.8583 | [0.7638, 0.8859] | n/a | n/a | n/a | report |
| H3K27me3 | q50_cpm | 36 | 10 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K27me3 | q90_cpm | 36 | 10 | 3.4402 | 4.2668 | [2.4963, 5.7798] | n/a | n/a | n/a | report |
| H3K27me3 | q99_cpm | 36 | 10 | 7.8501 | 8.5335 | [5.9570, 11.1834] | n/a | n/a | n/a | report |
| H3K27me3 | q999_cpm | 36 | 10 | 12.4243 | 13.2764 | [9.6764, 26.3021] | n/a | n/a | n/a | report |
| H3K36me3 | acf_25bp | 36 | 15 | 0.2764 | 0.2538 | [0.1035, 0.4235] | 0.1080 | 0.089 | 0.386 | pass |
| H3K36me3 | acf_100bp | 36 | 15 | 0.2230 | 0.1873 | [0.0804, 0.3796] | 0.0983 | 0.120 | 0.486 | pass |
| H3K36me3 | acf_1kb | 36 | 15 | 0.1151 | 0.1111 | [0.0380, 0.3073] | 0.0703 | 0.243 | 0.754 | pass |
| H3K36me3 | acf_10kb | 36 | 15 | 0.0856 | 0.0857 | [0.0284, 0.2348] | 0.0465 | 0.329 | 0.872 | pass |
| H3K36me3 | acf_100kb | 36 | 15 | 0.0478 | 0.0427 | [0.0140, 0.0999] | 0.0268 | 0.151 | 0.576 | pass |
| H3K36me3 | top1_share | 36 | 15 | 0.1694 | 0.1770 | [0.1058, 0.2465] | 0.0158 | 0.520 | 0.981 | pass |
| H3K36me3 | gc_slope | 36 | 15 | 6.4678 | 6.8520 | [-0.6230, 10.5356] | 1.1347 | 0.512 | 0.979 | pass |
| H3K36me3 | map_slope | 36 | 15 | -0.6364 | -0.7540 | [-0.9395, -0.5860] | 0.1091 | 0.002 | 0.014 | fail |
| H3K36me3 | w1_log1p_cpm_25bp | 36 | 15 | 0.0869 | 0.0688 | [0.0531, 0.1505] | 0.0192 | 0.141 | 0.550 | pass |
| H3K36me3 | w1_log1p_cpm_1kb | 36 | 15 | 0.4073 | 0.3372 | [0.2862, 0.7299] | 0.1559 | 0.187 | 0.658 | pass |
| H3K36me3 | pearson_log1p_cpm_1kb | 36 | 15 | 0.4941 | 0.4672 | [0.3603, 0.5143] | 0.0308 | 0.254 | 0.772 | pass |
| H3K36me3 | zero_frac | 36 | 15 | 0.8446 | 0.8738 | [0.7981, 0.9108] | n/a | n/a | n/a | report |
| H3K36me3 | q50_cpm | 36 | 15 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K36me3 | q90_cpm | 36 | 15 | 3.2734 | 4.0586 | [0.0000, 5.5762] | n/a | n/a | n/a | report |
| H3K36me3 | q99_cpm | 36 | 15 | 8.6039 | 9.7684 | [6.1769, 13.1929] | n/a | n/a | n/a | report |
| H3K36me3 | q999_cpm | 36 | 15 | 16.4643 | 17.2778 | [9.2654, 24.0236] | n/a | n/a | n/a | report |
| H3K4ac | acf_25bp | 6 | 4 | 0.7135 | 0.7546 | [0.6356, 0.8318] | 0.0761 | 0.700 | 1.000 | pass |
| H3K4ac | acf_100bp | 6 | 4 | 0.3045 | 0.6141 | [0.4826, 0.6911] | 0.2226 | 0.152 | 0.562 | pass |
| H3K4ac | acf_1kb | 6 | 4 | 0.0865 | 0.3222 | [0.2055, 0.5112] | 0.1545 | 0.238 | 0.771 | pass |
| H3K4ac | acf_10kb | 6 | 4 | 0.0649 | 0.2381 | [0.1575, 0.3389] | 0.1127 | 0.186 | 0.633 | pass |
| H3K4ac | acf_100kb | 6 | 4 | 0.0435 | 0.1670 | [0.1181, 0.2142] | 0.0796 | 0.167 | 0.590 | pass |
| H3K4ac | top1_share | 6 | 4 | 0.0707 | 0.1010 | [0.0600, 0.2297] | 0.0467 | 0.219 | 0.724 | pass |
| H3K4ac | gc_slope | 6 | 4 | 3.7754 | 9.8544 | [8.2233, 14.8972] | 4.6617 | 0.171 | 0.595 | pass |
| H3K4ac | map_slope | 6 | 4 | -0.7338 | -0.7399 | [-1.0929, -0.6349] | 0.1230 | 0.776 | 1.000 | pass |
| H3K4ac | w1_log1p_cpm_25bp | 6 | 4 | 0.1092 | 0.1545 | [0.1409, 0.1978] | 0.0545 | 0.029 | 0.167 | pass |
| H3K4ac | w1_log1p_cpm_1kb | 6 | 4 | 0.4426 | 0.4734 | [0.4419, 1.0208] | 0.1686 | 0.752 | 1.000 | pass |
| H3K4ac | pearson_log1p_cpm_1kb | 6 | 4 | 0.6437 | 0.7726 | [0.5471, 0.7842] | 0.0827 | 0.271 | 0.833 | pass |
| H3K4ac | zero_frac | 6 | 4 | 0.5132 | 0.5452 | [0.3483, 0.6995] | n/a | n/a | n/a | report |
| H3K4ac | q50_cpm | 6 | 4 | 0.0873 | 0.2006 | [0.0000, 0.6354] | n/a | n/a | n/a | report |
| H3K4ac | q90_cpm | 6 | 4 | 1.7669 | 1.8521 | [1.6149, 2.4325] | n/a | n/a | n/a | report |
| H3K4ac | q99_cpm | 6 | 4 | 4.4173 | 5.3683 | [3.6776, 9.5382] | n/a | n/a | n/a | report |
| H3K4ac | q999_cpm | 6 | 4 | 6.1842 | 9.9010 | [5.4444, 26.3156] | n/a | n/a | n/a | report |
| H3K4me1 | acf_25bp | 36 | 13 | 0.4737 | 0.4807 | [0.1777, 0.6709] | 0.0650 | 0.626 | 0.996 | pass |
| H3K4me1 | acf_100bp | 36 | 13 | 0.3531 | 0.3455 | [0.1470, 0.6242] | 0.0572 | 0.764 | 1.000 | pass |
| H3K4me1 | acf_1kb | 36 | 13 | 0.2136 | 0.1974 | [0.0695, 0.4307] | 0.0527 | 0.557 | 0.992 | pass |
| H3K4me1 | acf_10kb | 36 | 13 | 0.1106 | 0.1009 | [0.0430, 0.2309] | 0.0211 | 0.748 | 1.000 | pass |
| H3K4me1 | acf_100kb | 36 | 13 | 0.0742 | 0.0617 | [0.0183, 0.1558] | 0.0157 | 0.666 | 0.998 | pass |
| H3K4me1 | top1_share | 36 | 13 | 0.1235 | 0.1581 | [0.0677, 0.3260] | 0.0466 | 0.024 | 0.131 | pass |
| H3K4me1 | gc_slope | 36 | 13 | 4.8190 | 4.9162 | [-1.0913, 12.5298] | 1.2877 | 0.481 | 0.975 | pass |
| H3K4me1 | map_slope | 36 | 13 | -0.6580 | -0.7626 | [-0.9797, -0.4951] | 0.1000 | 0.039 | 0.199 | pass |
| H3K4me1 | w1_log1p_cpm_25bp | 36 | 13 | 0.0943 | 0.0926 | [0.0707, 0.2163] | 0.0164 | 0.309 | 0.866 | pass |
| H3K4me1 | w1_log1p_cpm_1kb | 36 | 13 | 0.5608 | 0.4530 | [0.3816, 0.8062] | 0.0858 | 0.603 | 0.995 | pass |
| H3K4me1 | pearson_log1p_cpm_1kb | 36 | 13 | 0.5321 | 0.4499 | [0.4024, 0.5086] | 0.0700 | 0.031 | 0.162 | pass |
| H3K4me1 | zero_frac | 36 | 13 | 0.7396 | 0.7747 | [0.5997, 0.8206] | n/a | n/a | n/a | report |
| H3K4me1 | q50_cpm | 36 | 13 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me1 | q90_cpm | 36 | 13 | 2.1679 | 2.0726 | [1.3587, 2.6793] | n/a | n/a | n/a | report |
| H3K4me1 | q99_cpm | 36 | 13 | 6.8628 | 7.6284 | [4.0207, 14.1034] | n/a | n/a | n/a | report |
| H3K4me1 | q999_cpm | 36 | 13 | 12.4200 | 15.2568 | [6.1618, 37.4806] | n/a | n/a | n/a | report |
| H3K4me2 | acf_25bp | 6 | 6 | 0.5506 | 0.7597 | [0.4433, 0.8374] | 0.1130 | 0.416 | 0.948 | pass |
| H3K4me2 | acf_100bp | 6 | 6 | 0.4532 | 0.6612 | [0.3308, 0.7941] | 0.1299 | 0.450 | 0.966 | pass |
| H3K4me2 | acf_1kb | 6 | 6 | 0.2283 | 0.3839 | [0.1654, 0.5053] | 0.0916 | 0.424 | 0.957 | pass |
| H3K4me2 | acf_10kb | 6 | 6 | 0.0723 | 0.1225 | [0.0655, 0.1442] | 0.0355 | 0.186 | 0.623 | pass |
| H3K4me2 | acf_100kb | 6 | 6 | 0.0510 | 0.0717 | [0.0429, 0.0901] | 0.0155 | 0.381 | 0.929 | pass |
| H3K4me2 | top1_share | 6 | 6 | 0.2154 | 0.3702 | [0.1913, 0.4937] | 0.1005 | 0.312 | 0.835 | pass |
| H3K4me2 | gc_slope | 6 | 6 | 4.7151 | 7.5937 | [4.7648, 8.0377] | 3.1572 | 0.100 | 0.394 | pass |
| H3K4me2 | map_slope | 6 | 6 | -0.5610 | -0.7203 | [-0.9869, -0.4513] | 0.1073 | 0.537 | 0.995 | pass |
| H3K4me2 | w1_log1p_cpm_25bp | 6 | 6 | 0.1075 | 0.1027 | [0.0773, 0.1427] | 0.0096 | 0.824 | 1.000 | pass |
| H3K4me2 | w1_log1p_cpm_1kb | 6 | 6 | 0.7392 | 0.3953 | [0.3390, 0.7696] | 0.2674 | 0.205 | 0.660 | pass |
| H3K4me2 | pearson_log1p_cpm_1kb | 6 | 6 | 0.5368 | 0.4512 | [0.4367, 0.4725] | 0.0872 | 0.002 | 0.015 | fail |
| H3K4me2 | zero_frac | 6 | 6 | 0.7046 | 0.7445 | [0.6451, 0.8398] | n/a | n/a | n/a | report |
| H3K4me2 | q50_cpm | 6 | 6 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me2 | q90_cpm | 6 | 6 | 2.0064 | 1.2036 | [1.1119, 1.8928] | n/a | n/a | n/a | report |
| H3K4me2 | q99_cpm | 6 | 6 | 7.2496 | 13.2395 | [7.3843, 15.5534] | n/a | n/a | n/a | report |
| H3K4me2 | q999_cpm | 6 | 6 | 28.4468 | 43.7614 | [22.4687, 61.6077] | n/a | n/a | n/a | report |
| H3K4me3 | acf_25bp | 36 | 23 | 0.4632 | 0.4654 | [0.2272, 0.7060] | 0.0912 | 0.132 | 0.536 | pass |
| H3K4me3 | acf_100bp | 36 | 23 | 0.3714 | 0.3650 | [0.1784, 0.6090] | 0.0799 | 0.273 | 0.821 | pass |
| H3K4me3 | acf_1kb | 36 | 23 | 0.1576 | 0.1777 | [0.0463, 0.3576] | 0.0629 | 0.185 | 0.661 | pass |
| H3K4me3 | acf_10kb | 36 | 23 | 0.0305 | 0.0298 | [0.0177, 0.0646] | 0.0055 | 0.303 | 0.859 | pass |
| H3K4me3 | acf_100kb | 36 | 23 | 0.0272 | 0.0234 | [0.0088, 0.0539] | 0.0035 | 0.679 | 1.000 | pass |
| H3K4me3 | top1_share | 36 | 23 | 0.3000 | 0.3312 | [0.0906, 0.7554] | 0.0295 | 0.964 | 1.000 | pass |
| H3K4me3 | gc_slope | 36 | 23 | 6.4096 | 6.7139 | [0.1499, 12.2876] | 1.4004 | 0.282 | 0.833 | pass |
| H3K4me3 | map_slope | 36 | 23 | -0.5313 | -0.5838 | [-0.8198, -0.4129] | 0.0678 | 0.138 | 0.555 | pass |
| H3K4me3 | w1_log1p_cpm_25bp | 36 | 23 | 0.1522 | 0.1631 | [0.1125, 0.2004] | 0.0095 | 0.707 | 1.000 | pass |
| H3K4me3 | w1_log1p_cpm_1kb | 36 | 23 | 0.4727 | 0.5653 | [0.4057, 1.2823] | 0.1917 | 0.176 | 0.644 | pass |
| H3K4me3 | pearson_log1p_cpm_1kb | 36 | 23 | 0.4259 | 0.4302 | [0.3423, 0.5064] | 0.0202 | 0.439 | 0.965 | pass |
| H3K4me3 | zero_frac | 36 | 23 | 0.7899 | 0.7852 | [0.6216, 0.9273] | n/a | n/a | n/a | report |
| H3K4me3 | q50_cpm | 36 | 23 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me3 | q90_cpm | 36 | 23 | 1.7705 | 1.5809 | [0.0000, 2.6145] | n/a | n/a | n/a | report |
| H3K4me3 | q99_cpm | 36 | 23 | 6.5973 | 5.6791 | [4.3086, 8.0568] | n/a | n/a | n/a | report |
| H3K4me3 | q999_cpm | 36 | 23 | 49.9758 | 51.1337 | [11.0368, 145.1943] | n/a | n/a | n/a | report |
| H3K56ac | acf_25bp | 2 | 3 | 0.4373 | 0.7179 | [0.5422, 0.8606] | n/a | n/a | n/a | not run |
| H3K56ac | acf_100bp | 2 | 3 | 0.2241 | 0.5153 | [0.3323, 0.6169] | n/a | n/a | n/a | not run |
| H3K56ac | acf_1kb | 2 | 3 | 0.0526 | 0.2318 | [0.1014, 0.2598] | n/a | n/a | n/a | not run |
| H3K56ac | acf_10kb | 2 | 3 | 0.0373 | 0.1483 | [0.0656, 0.1726] | n/a | n/a | n/a | not run |
| H3K56ac | acf_100kb | 2 | 3 | 0.0244 | 0.0985 | [0.0442, 0.1312] | n/a | n/a | n/a | not run |
| H3K56ac | top1_share | 2 | 3 | 0.0744 | 0.0775 | [0.0641, 0.1807] | n/a | n/a | n/a | not run |
| H3K56ac | gc_slope | 2 | 3 | 1.7996 | 5.4064 | [4.0824, 7.0398] | n/a | n/a | n/a | not run |
| H3K56ac | map_slope | 2 | 3 | -0.6564 | -0.7372 | [-1.0918, -0.5800] | n/a | n/a | n/a | not run |
| H3K56ac | w1_log1p_cpm_25bp | 2 | 3 | 0.1065 | 0.1422 | [0.1303, 0.1524] | n/a | n/a | n/a | not run |
| H3K56ac | w1_log1p_cpm_1kb | 2 | 3 | 0.2864 | 0.4010 | [0.3186, 0.4639] | n/a | n/a | n/a | not run |
| H3K56ac | pearson_log1p_cpm_1kb | 2 | 3 | 0.6438 | 0.6269 | [0.5520, 0.6343] | n/a | n/a | n/a | not run |
| H3K56ac | zero_frac | 2 | 3 | 0.5866 | 0.5433 | [0.4176, 0.6549] | n/a | n/a | n/a | report |
| H3K56ac | q50_cpm | 2 | 3 | 0.0000 | 0.0000 | [0.0000, 0.4789] | n/a | n/a | n/a | report |
| H3K56ac | q90_cpm | 2 | 3 | 2.3323 | 2.1286 | [2.0103, 2.3257] | n/a | n/a | n/a | report |
| H3K56ac | q99_cpm | 2 | 3 | 4.6645 | 3.9943 | [3.7520, 6.7379] | n/a | n/a | n/a | report |
| H3K56ac | q999_cpm | 2 | 3 | 6.9968 | 7.9886 | [6.0671, 21.9271] | n/a | n/a | n/a | report |
| H3K79me1 | acf_25bp | 2 | 4 | 0.5754 | 0.8350 | [0.7832, 0.8842] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100bp | 2 | 4 | 0.4364 | 0.6488 | [0.5654, 0.7580] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_1kb | 2 | 4 | 0.1623 | 0.3404 | [0.2606, 0.5457] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_10kb | 2 | 4 | 0.1288 | 0.2499 | [0.2100, 0.4652] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100kb | 2 | 4 | 0.0825 | 0.1620 | [0.1349, 0.2624] | n/a | n/a | n/a | not run |
| H3K79me1 | top1_share | 2 | 4 | 0.0636 | 0.1011 | [0.0700, 0.1661] | n/a | n/a | n/a | not run |
| H3K79me1 | gc_slope | 2 | 4 | 3.5557 | 7.2045 | [6.4880, 16.3737] | n/a | n/a | n/a | not run |
| H3K79me1 | map_slope | 2 | 4 | -0.7271 | -0.8228 | [-0.9151, -0.6588] | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_25bp | 2 | 4 | 0.1179 | 0.1446 | [0.1265, 0.1635] | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_1kb | 2 | 4 | 0.4875 | 0.5900 | [0.5698, 0.7004] | n/a | n/a | n/a | not run |
| H3K79me1 | pearson_log1p_cpm_1kb | 2 | 4 | 0.6446 | 0.6654 | [0.6125, 0.6834] | n/a | n/a | n/a | not run |
| H3K79me1 | zero_frac | 2 | 4 | 0.4124 | 0.5209 | [0.3918, 0.6354] | n/a | n/a | n/a | report |
| H3K79me1 | q50_cpm | 2 | 4 | 0.6004 | 0.2487 | [0.0000, 0.6193] | n/a | n/a | n/a | report |
| H3K79me1 | q90_cpm | 2 | 4 | 1.6400 | 1.9218 | [1.7159, 1.9797] | n/a | n/a | n/a | report |
| H3K79me1 | q99_cpm | 2 | 4 | 3.4996 | 5.7648 | [4.0554, 7.4814] | n/a | n/a | n/a | report |
| H3K79me1 | q999_cpm | 2 | 4 | 5.5787 | 9.2877 | [6.5540, 18.8619] | n/a | n/a | n/a | report |
| H3K79me2 | acf_25bp | 4 | 5 | 0.7327 | 0.8270 | [0.7158, 0.8988] | 0.0943 | 0.270 | 0.913 | pass |
| H3K79me2 | acf_100bp | 4 | 5 | 0.5148 | 0.6537 | [0.6131, 0.8066] | 0.1754 | 0.063 | 0.341 | pass |
| H3K79me2 | acf_1kb | 4 | 5 | 0.2503 | 0.4438 | [0.3073, 0.6965] | 0.2059 | 0.095 | 0.476 | pass |
| H3K79me2 | acf_10kb | 4 | 5 | 0.1828 | 0.2956 | [0.2229, 0.5362] | 0.1604 | 0.111 | 0.532 | pass |
| H3K79me2 | acf_100kb | 4 | 5 | 0.0780 | 0.1656 | [0.0905, 0.2134] | 0.0762 | 0.048 | 0.278 | pass |
| H3K79me2 | top1_share | 4 | 5 | 0.0917 | 0.1709 | [0.0777, 0.2838] | 0.0699 | 0.262 | 0.889 | pass |
| H3K79me2 | gc_slope | 4 | 5 | 2.4067 | 5.0361 | [-0.5423, 16.1396] | 5.3238 | 0.254 | 0.881 | pass |
| H3K79me2 | map_slope | 4 | 5 | -0.7040 | -0.7690 | [-0.9426, -0.6024] | 0.0890 | 0.556 | 1.000 | pass |
| H3K79me2 | w1_log1p_cpm_25bp | 4 | 5 | 0.1181 | 0.1672 | [0.1366, 0.1843] | 0.0358 | 0.246 | 0.865 | pass |
| H3K79me2 | w1_log1p_cpm_1kb | 4 | 5 | 0.5437 | 0.7033 | [0.5554, 0.7640] | 0.1425 | 0.540 | 1.000 | pass |
| H3K79me2 | pearson_log1p_cpm_1kb | 4 | 5 | 0.6180 | 0.5692 | [0.4551, 0.6188] | 0.0661 | 0.175 | 0.714 | pass |
| H3K79me2 | zero_frac | 4 | 5 | 0.4279 | 0.5611 | [0.2852, 0.6523] | n/a | n/a | n/a | report |
| H3K79me2 | q50_cpm | 4 | 5 | 0.5783 | 0.0000 | [0.0000, 0.4323] | n/a | n/a | n/a | report |
| H3K79me2 | q90_cpm | 4 | 5 | 1.8159 | 1.5297 | [1.2373, 1.9327] | n/a | n/a | n/a | report |
| H3K79me2 | q99_cpm | 4 | 5 | 4.3545 | 6.2716 | [3.9977, 13.1774] | n/a | n/a | n/a | report |
| H3K79me2 | q999_cpm | 4 | 5 | 9.6275 | 20.6067 | [7.8302, 30.2039] | n/a | n/a | n/a | report |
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
| H3K9me3 | acf_25bp | 36 | 13 | 0.4082 | 0.2852 | [0.1501, 0.5327] | 0.1373 | 0.031 | 0.174 | pass |
| H3K9me3 | acf_100bp | 36 | 13 | 0.2373 | 0.1965 | [0.0913, 0.4394] | 0.0851 | 0.173 | 0.663 | pass |
| H3K9me3 | acf_1kb | 36 | 13 | 0.0782 | 0.0908 | [0.0409, 0.1843] | 0.0764 | 0.052 | 0.265 | pass |
| H3K9me3 | acf_10kb | 36 | 13 | 0.0294 | 0.0507 | [0.0264, 0.0976] | 0.0158 | 0.268 | 0.844 | pass |
| H3K9me3 | acf_100kb | 36 | 13 | 0.0142 | 0.0296 | [0.0155, 0.0537] | 0.0127 | 0.107 | 0.488 | pass |
| H3K9me3 | top1_share | 36 | 13 | 0.1078 | 0.1061 | [0.0660, 0.1337] | 0.0169 | 0.094 | 0.442 | pass |
| H3K9me3 | gc_slope | 36 | 13 | 0.6866 | 0.2016 | [-3.2341, 10.0443] | 2.7940 | 0.003 | 0.022 | fail |
| H3K9me3 | map_slope | 36 | 13 | -0.5588 | -0.5260 | [-0.7369, -0.3366] | 0.0281 | 0.875 | 1.000 | pass |
| H3K9me3 | w1_log1p_cpm_25bp | 36 | 13 | 0.1071 | 0.1339 | [0.1100, 0.1941] | 0.0313 | 0.022 | 0.129 | pass |
| H3K9me3 | w1_log1p_cpm_1kb | 36 | 13 | 0.2338 | 0.2127 | [0.1640, 0.3043] | 0.2053 | 0.030 | 0.170 | pass |
| H3K9me3 | pearson_log1p_cpm_1kb | 36 | 13 | 0.4243 | 0.4576 | [0.3321, 0.5168] | 0.0286 | 0.404 | 0.949 | pass |
| H3K9me3 | zero_frac | 36 | 13 | 0.7612 | 0.7283 | [0.5799, 0.8026] | n/a | n/a | n/a | report |
| H3K9me3 | q50_cpm | 36 | 13 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K9me3 | q90_cpm | 36 | 13 | 2.4656 | 2.3732 | [1.5253, 2.8933] | n/a | n/a | n/a | report |
| H3K9me3 | q99_cpm | 36 | 13 | 6.3669 | 5.8251 | [3.7099, 8.0614] | n/a | n/a | n/a | report |
| H3K9me3 | q999_cpm | 36 | 13 | 10.3771 | 9.7906 | [5.5918, 14.0932] | n/a | n/a | n/a | report |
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
| H4K5ac | acf_25bp | 4 | 3 | 0.6987 | 0.4532 | [0.3297, 0.6381] | n/a | n/a | n/a | not run |
| H4K5ac | acf_100bp | 4 | 3 | 0.5404 | 0.3800 | [0.1886, 0.5379] | n/a | n/a | n/a | not run |
| H4K5ac | acf_1kb | 4 | 3 | 0.2523 | 0.1340 | [0.0936, 0.3794] | n/a | n/a | n/a | not run |
| H4K5ac | acf_10kb | 4 | 3 | 0.1240 | 0.0975 | [0.0541, 0.2332] | n/a | n/a | n/a | not run |
| H4K5ac | acf_100kb | 4 | 3 | 0.0826 | 0.0746 | [0.0360, 0.1464] | n/a | n/a | n/a | not run |
| H4K5ac | top1_share | 4 | 3 | 0.1812 | 0.1176 | [0.0846, 0.2404] | n/a | n/a | n/a | not run |
| H4K5ac | gc_slope | 4 | 3 | 9.3040 | 8.0938 | [5.7237, 8.2128] | n/a | n/a | n/a | not run |
| H4K5ac | map_slope | 4 | 3 | -0.7452 | -1.0010 | [-1.1455, -0.6733] | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_25bp | 4 | 3 | 0.1101 | 0.1569 | [0.1422, 0.1923] | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_1kb | 4 | 3 | 0.7500 | 0.5992 | [0.5963, 1.0714] | n/a | n/a | n/a | not run |
| H4K5ac | pearson_log1p_cpm_1kb | 4 | 3 | 0.6536 | 0.5925 | [0.4596, 0.5978] | n/a | n/a | n/a | not run |
| H4K5ac | zero_frac | 4 | 3 | 0.6925 | 0.7658 | [0.6171, 0.8080] | n/a | n/a | n/a | report |
| H4K5ac | q50_cpm | 4 | 3 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H4K5ac | q90_cpm | 4 | 3 | 2.1289 | 2.2563 | [1.8879, 2.3771] | n/a | n/a | n/a | report |
| H4K5ac | q99_cpm | 4 | 3 | 8.7211 | 7.1717 | [4.7786, 10.6910] | n/a | n/a | n/a | report |
| H4K5ac | q999_cpm | 4 | 3 | 19.2559 | 11.9529 | [8.3028, 27.7923] | n/a | n/a | n/a | report |
| H4K8ac | acf_25bp | 8 | 5 | 0.8078 | 0.5968 | [0.5789, 0.8280] | 0.1778 | 0.140 | 0.549 | pass |
| H4K8ac | acf_100bp | 8 | 5 | 0.6976 | 0.4490 | [0.3718, 0.5171] | 0.2214 | 0.100 | 0.434 | pass |
| H4K8ac | acf_1kb | 8 | 5 | 0.3448 | 0.1955 | [0.1459, 0.2313] | 0.1373 | 0.068 | 0.323 | pass |
| H4K8ac | acf_10kb | 8 | 5 | 0.2341 | 0.1467 | [0.1042, 0.1611] | 0.0841 | 0.075 | 0.352 | pass |
| H4K8ac | acf_100kb | 8 | 5 | 0.1890 | 0.1094 | [0.0821, 0.1301] | 0.0713 | 0.070 | 0.332 | pass |
| H4K8ac | top1_share | 8 | 5 | 0.1619 | 0.1391 | [0.0773, 0.1611] | 0.0586 | 0.218 | 0.726 | pass |
| H4K8ac | gc_slope | 8 | 5 | 18.3432 | 18.3448 | [8.9693, 20.2260] | 4.5019 | 0.427 | 0.947 | pass |
| H4K8ac | map_slope | 8 | 5 | -0.6788 | -0.7092 | [-0.7574, -0.6144] | 0.0497 | 0.492 | 0.966 | pass |
| H4K8ac | w1_log1p_cpm_25bp | 8 | 5 | 0.0917 | 0.0650 | [0.0480, 0.1776] | 0.0394 | 0.022 | 0.124 | pass |
| H4K8ac | w1_log1p_cpm_1kb | 8 | 5 | 0.4881 | 0.2837 | [0.2612, 0.4613] | 0.1806 | 0.299 | 0.856 | pass |
| H4K8ac | pearson_log1p_cpm_1kb | 8 | 5 | 0.7864 | 0.7577 | [0.6893, 0.7622] | 0.0502 | 0.533 | 0.975 | pass |
| H4K8ac | zero_frac | 8 | 5 | 0.7008 | 0.7447 | [0.5285, 0.7631] | n/a | n/a | n/a | report |
| H4K8ac | q50_cpm | 8 | 5 | 0.0000 | 0.0000 | [0.0000, 0.5766] | n/a | n/a | n/a | report |
| H4K8ac | q90_cpm | 8 | 5 | 2.0581 | 2.1621 | [1.6890, 3.3171] | n/a | n/a | n/a | report |
| H4K8ac | q99_cpm | 8 | 5 | 7.8344 | 6.5602 | [4.7283, 8.2145] | n/a | n/a | n/a | report |
| H4K8ac | q999_cpm | 8 | 5 | 17.4559 | 13.4131 | [7.0925, 18.7603] | n/a | n/a | n/a | report |
| H4K91ac | acf_25bp | 8 | 4 | 0.5479 | 0.7376 | [0.5907, 0.8192] | 0.1073 | 0.285 | 0.806 | pass |
| H4K91ac | acf_100bp | 8 | 4 | 0.3402 | 0.4896 | [0.4674, 0.6075] | 0.1254 | 0.273 | 0.792 | pass |
| H4K91ac | acf_1kb | 8 | 4 | 0.1339 | 0.2298 | [0.1818, 0.4321] | 0.1123 | 0.105 | 0.430 | pass |
| H4K91ac | acf_10kb | 8 | 4 | 0.0953 | 0.1629 | [0.1327, 0.2790] | 0.0797 | 0.055 | 0.251 | pass |
| H4K91ac | acf_100kb | 8 | 4 | 0.0692 | 0.1197 | [0.0980, 0.1706] | 0.0520 | 0.055 | 0.251 | pass |
| H4K91ac | top1_share | 8 | 4 | 0.0932 | 0.1075 | [0.0818, 0.2481] | 0.0443 | 0.200 | 0.669 | pass |
| H4K91ac | gc_slope | 8 | 4 | 6.6666 | 13.1796 | [8.0188, 20.3930] | 6.4348 | 0.034 | 0.184 | pass |
| H4K91ac | map_slope | 8 | 4 | -0.7238 | -0.7458 | [-1.1728, -0.6870] | 0.1530 | 0.196 | 0.665 | pass |
| H4K91ac | w1_log1p_cpm_25bp | 8 | 4 | 0.1033 | 0.1396 | [0.0926, 0.1629] | 0.0341 | 0.123 | 0.495 | pass |
| H4K91ac | w1_log1p_cpm_1kb | 8 | 4 | 0.4256 | 0.4449 | [0.2813, 0.7979] | 0.1143 | 0.863 | 1.000 | pass |
| H4K91ac | pearson_log1p_cpm_1kb | 8 | 4 | 0.7013 | 0.7309 | [0.5394, 0.7466] | 0.0509 | 0.364 | 0.875 | pass |
| H4K91ac | zero_frac | 8 | 4 | 0.6032 | 0.6546 | [0.5274, 0.7479] | n/a | n/a | n/a | report |
| H4K91ac | q50_cpm | 8 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H4K91ac | q90_cpm | 8 | 4 | 2.1618 | 2.3466 | [2.1417, 2.3530] | n/a | n/a | n/a | report |
| H4K91ac | q99_cpm | 8 | 4 | 5.4045 | 6.1522 | [4.7915, 10.0310] | n/a | n/a | n/a | report |
| H4K91ac | q999_cpm | 8 | 4 | 8.8408 | 10.3773 | [7.4411, 29.8580] | n/a | n/a | n/a | report |
| chipseq-control | acf_25bp | 36 | 35 | 0.3243 | 0.3187 | [0.1365, 0.6829] | 0.0547 | 0.306 | 0.905 | pass |
| chipseq-control | acf_100bp | 36 | 35 | 0.1974 | 0.1817 | [0.1048, 0.3945] | 0.0263 | 0.527 | 0.995 | pass |
| chipseq-control | acf_1kb | 36 | 35 | 0.0297 | 0.0490 | [0.0370, 0.1315] | 0.0331 | 0.000 | 0.004 | fail |
| chipseq-control | acf_10kb | 36 | 35 | 0.0248 | 0.0391 | [0.0294, 0.1006] | 0.0252 | 0.000 | 0.004 | fail |
| chipseq-control | acf_100kb | 36 | 35 | 0.0117 | 0.0237 | [0.0149, 0.0759] | 0.0208 | 0.000 | 0.004 | fail |
| chipseq-control | top1_share | 36 | 35 | 0.0695 | 0.0636 | [0.0505, 0.0832] | 0.0060 | 0.033 | 0.204 | pass |
| chipseq-control | gc_slope | 36 | 35 | 0.4348 | 0.3006 | [-2.8803, 8.0274] | 1.6108 | 0.010 | 0.073 | fail |
| chipseq-control | map_slope | 36 | 35 | -0.6759 | -0.7382 | [-0.9354, -0.4708] | 0.0592 | 0.072 | 0.394 | pass |
| chipseq-control | w1_log1p_cpm_25bp | 36 | 35 | 0.1297 | 0.1328 | [0.1092, 0.1757] | 0.0077 | 0.375 | 0.954 | pass |
| chipseq-control | w1_log1p_cpm_1kb | 36 | 35 | 0.1160 | 0.1482 | [0.1106, 0.2579] | 0.0502 | 0.002 | 0.017 | fail |
| chipseq-control | pearson_log1p_cpm_1kb | 36 | 35 | 0.5994 | 0.6686 | [0.5487, 0.7239] | 0.0481 | 0.001 | 0.013 | fail |
| chipseq-control | zero_frac | 36 | 35 | 0.6207 | 0.5627 | [0.4378, 0.6853] | n/a | n/a | n/a | report |
| chipseq-control | q50_cpm | 36 | 35 | 0.0000 | 0.0000 | [0.0000, 0.9702] | n/a | n/a | n/a | report |
| chipseq-control | q90_cpm | 36 | 35 | 2.0072 | 1.9469 | [1.5882, 2.8607] | n/a | n/a | n/a | report |
| chipseq-control | q99_cpm | 36 | 35 | 4.4396 | 3.8002 | [3.0089, 5.4507] | n/a | n/a | n/a | report |
| chipseq-control | q999_cpm | 36 | 35 | 5.9602 | 5.8381 | [4.1545, 7.5384] | n/a | n/a | n/a | report |

| assay | syn peak log SD | real peak log SD | syn background log SD | real background log SD |
|---|---|---|---|---|
| ATAC-seq | 0.205 | 0.429 | 0.169 | 0.142 |
| DNase-seq | 0.564 | 0.325 | 0.806 | 0.208 |
| H2AFZ | 0.214 | 0.337 | 0.225 | 0.202 |
| H2AK5ac | 0.393 | 0.375 | 0.445 | 0.440 |
| H2AK9ac | n/a | n/a | n/a | n/a |
| H2BK12ac | 0.344 | 0.355 | 0.561 | 0.405 |
| H2BK15ac | 0.387 | 0.603 | 0.599 | 0.498 |
| H2BK20ac | n/a | n/a | n/a | n/a |
| H3K14ac | 0.299 | 0.192 | 0.730 | 0.245 |
| H3K23ac | 0.269 | 0.239 | 0.265 | 0.138 |
| H3K23me2 | n/a | n/a | n/a | n/a |
| H3K27ac | 0.647 | 0.550 | 0.796 | 0.544 |
| H3K27me3 | 0.464 | 0.449 | 0.493 | 0.434 |
| H3K36me3 | 0.557 | 0.441 | 0.865 | 0.472 |
| H3K4ac | 0.523 | 0.606 | 0.587 | 0.462 |
| H3K4me1 | 0.604 | 0.546 | 1.008 | 0.523 |
| H3K4me2 | 0.550 | 0.431 | 1.214 | 0.485 |
| H3K4me3 | 0.772 | 0.696 | 0.869 | 0.625 |
| H3K56ac | 0.220 | 0.510 | 0.142 | 0.262 |
| H3K79me1 | 0.378 | 0.281 | 0.299 | 0.403 |
| H3K79me2 | 0.383 | 0.614 | 0.315 | 0.612 |
| H3K9me1 | n/a | n/a | n/a | n/a |
| H3K9me3 | 0.523 | 0.361 | 0.443 | 0.183 |
| H3T11ph | n/a | n/a | n/a | n/a |
| H4K12ac | n/a | n/a | n/a | n/a |
| H4K20me1 | n/a | n/a | n/a | n/a |
| H4K5ac | 0.360 | 0.734 | 0.580 | 0.643 |
| H4K8ac | 0.565 | 0.287 | 0.948 | 0.301 |
| H4K91ac | 0.290 | 0.550 | 0.338 | 0.405 |
| chipseq-control | 0.064 | 0.166 | 0.043 | 0.117 |

| cell (assay, run type, read length, lab, platform) | support | syn | gated share | checked by nearest settings |
|---|---|---|---|---|
| ATAC-seq, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | in | 2 | 1.000 | exact |
| DNase-seq, paired-ended, 76, John Stamatoyannopoulos, UW, OBI:0002049 | extrapolation | 10 | 1.000 | nearest settings |
| H3K27ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 18 | 1.000 | nearest settings |
| H3K27me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 18 | 1.000 | nearest settings |
| H3K36me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 18 | 1.000 | nearest settings |
| H3K4me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 18 | 1.000 | nearest settings |
| H3K4me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 18 | 1.000 | nearest settings |
| H3K9me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 18 | 1.000 | nearest settings |
| H2AFZ, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
| H2AK5ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H2AK9ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H2BK120ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2BK12ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
| H2BK15ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 4 | 1.000 | nearest settings |
| H2BK20ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
| H2BK5ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K14ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K18ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K23ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K23me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
| H3K4ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
| H3K4me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
| H3K56ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K79me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K79me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H3K9ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K9me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 4 | 1.000 | nearest settings |
| H3K9me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3T11ph, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
| H4K12ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
| H4K20me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H4K5ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H4K8ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 4 | 1.000 | nearest settings |
| H4K91ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 4 | 1.000 | nearest settings |
| chipseq-control, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | in | 18 | 1.000 | exact |
| ATAC-seq, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002001 | in | 2 | 1.000 | exact |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0002000 | in | 4 | 1.000 | exact |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0002001 | in | 2 | 1.000 | exact |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0000703,OBI:0002128 | in | 4 | 1.000 | exact |
| H2AFZ, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H2AFZ, single-ended, 36.0, Bradley Bernstein, Broad, OBI:0002001 | in | 1 | 1.000 | exact |
| H2AFZ, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H2AK5ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H2AK5ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H2AK9ac, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H2AK9ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H2BK12ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H2BK12ac, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H2BK12ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H2BK15ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 3 | 1.000 | exact |
| H2BK15ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H2BK20ac, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H2BK20ac, single-ended, 36.0, Bradley Bernstein, Broad, OBI:0002001 | in | 1 | 1.000 | exact |
| H2BK20ac, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K14ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K23ac, single-ended, 30.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K23me2, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 2 | 1.000 | nearest settings |
| H3K23me2, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H3K27ac, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 5 | 1.000 | exact |
| H3K27ac, single-ended, 36.0, Bradley Bernstein, Broad, OBI:0002001 | in | 3 | 1.000 | exact |
| H3K27ac, single-ended, 30.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K27ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 6 | 1.000 | exact |
| H3K27ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 2 | 1.000 | exact |
| H3K27me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 3 | 1.000 | exact |
| H3K27me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 6 | 1.000 | exact |
| H3K27me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 2 | 1.000 | exact |
| H3K27me3, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 2 | 1.000 | exact |
| H3K27me3, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 2 | 1.000 | exact |
| H3K27me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 3 | 1.000 | exact |
| H3K36me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 3 | 1.000 | exact |
| H3K36me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 2 | 1.000 | exact |
| H3K36me3, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 3 | 1.000 | exact |
| H3K36me3, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 3 | 1.000 | exact |
| H3K36me3, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K36me3, single-ended, 36.0, Bradley Bernstein, Broad, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K36me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 3 | 1.000 | exact |
| H3K36me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 2 | 1.000 | exact |
| H3K4ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 3 | 1.000 | exact |
| H3K4me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 7 | 1.000 | exact |
| H3K4me1, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 2 | 1.000 | nearest settings |
| H3K4me1, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 2 | 1.000 | exact |
| H3K4me1, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 2 | 1.000 | exact |
| H3K4me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 4 | 1.000 | exact |
| H3K4me1, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H3K4me2, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 2 | 1.000 | exact |
| H3K4me2, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 8 | 1.000 | exact |
| H3K4me3, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K4me3, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me3, single-ended, 30.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K4me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K4me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 6 | 1.000 | exact |
| H3K56ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K79me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K79me2, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K79me2, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H3K9me1, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 2 | 1.000 | exact |
| H3K9me1, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K9me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K9me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 2 | 1.000 | exact |
| H3K9me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 6 | 1.000 | exact |
| H3K9me3, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 2 | 1.000 | exact |
| H3K9me3, single-ended, 36.0, Bradley Bernstein, Broad, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K9me3, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K9me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 4 | 1.000 | exact |
| H3K9me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 2 | 1.000 | exact |
| H3T11ph, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3T11ph, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H3T11ph, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H4K12ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H4K12ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H4K12ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H4K20me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H4K20me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 1 | 1.000 | exact |
| H4K5ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H4K5ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H4K8ac, single-ended, 30.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H4K8ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 3 | 1.000 | exact |
| H4K91ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 2 | 1.000 | exact |
| H4K91ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H4K91ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| chipseq-control, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 3 | 1.000 | exact |
| chipseq-control, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 3 | 1.000 | nearest settings |
| chipseq-control, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 3 | 1.000 | exact |
| chipseq-control, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 3 | 1.000 | exact |
| chipseq-control, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 6 | 1.000 | exact |

Effects: depth0.50 fail, depth0.25 fail, depth0.125 fail, nodedup fail, mapq0 fail, readlen fail, runtype not testable.
Gate detail: failing assays ['DNase-seq', 'H3K36me3', 'H3K9me3', 'chipseq-control']; missing high-weight none; short cells 0; failed components ['depth', 'dedup', 'mapq', 'readlen']; untested components none; unwired none.
Nearest settings (D27): 0.474 of tracks gated against real tracks at the nearest settings (36 cells; relaxed axes {'read length': 172, 'run type': 171, 'depth': 1}).

Ungated share: 0.000 (40 extrapolation cells)
Calibration: calibrated (qc2 calibrated, count model calibrated, effects calibrated)
Assays passing: 4 of 8 high-weight; 11 of 30 all
Gate: fail
