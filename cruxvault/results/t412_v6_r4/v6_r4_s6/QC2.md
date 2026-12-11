# QC v2 (set-level rule)

Synthetic `/project/compbio-lab/mfa76/t412/synth/v6_r4_s6/tables/synth` against real `/project/compbio-lab/mfa76/t412/data/tables/eic_v1_3_2_c3` (uniform layer, fold of 15 experiments excluded), chromosomes chr21, seed 0, calibration `/project/compbio-lab/mfa76/t412/code_v6_C24r4/tools/t412/fits/qc2_calibration.json` (alpha 0.1). Per assay, the set of synthetic tracks is compared with the set of real training tracks, both thinned to the set depth; a statistic fails when its min-p adjusted p <= alpha.

| assay | high-weight | syn | gated | real | set log2 depth | validity | marginals | correlation | count model | pass |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | no | 4 | 4 | 3 | 25.25 | pass | not run | not run | fail | fail |
| DNase-seq | yes | 26 | 26 | 16 | 23.50 | pass | fail | pass | pass | fail |
| H2AFZ | no | 2 | 2 | 5 | 23.50 | pass | not run | not run | pass | fail |
| H2AK5ac | no | 4 | 4 | 4 | 24.50 | pass | pass | pass | pass | pass |
| H2AK9ac | no | 6 | 6 | 1 | 24.50 | pass | not run | not run | pass | fail |
| H2BK12ac | no | 6 | 6 | 4 | 24.50 | pass | pass | pass | fail | fail |
| H2BK15ac | no | 6 | 6 | 2 | 23.50 | pass | not run | not run | fail | fail |
| H2BK20ac | no | 4 | 4 | 2 | 24.25 | pass | not run | not run | pass | fail |
| H2BK5ac | no | 2 | 2 | 4 | 22.00 | pass | not run | not run | pass | fail |
| H3K14ac | no | 4 | 4 | 4 | 24.00 | pass | pass | pass | fail | fail |
| H3K18ac | no | 4 | 4 | 4 | 24.75 | pass | pass | pass | fail | fail |
| H3K23ac | no | 4 | 4 | 3 | 22.25 | pass | not run | not run | pass | fail |
| H3K23me2 | no | 4 | 4 | 2 | 23.50 | pass | not run | not run | fail | fail |
| H3K27ac | yes | 36 | 36 | 17 | 22.00 | pass | pass | pass | pass | pass |
| H3K27me3 | yes | 36 | 36 | 10 | 23.00 | pass | pass | pass | pass | pass |
| H3K36me3 | yes | 36 | 36 | 15 | 21.75 | pass | fail | pass | pass | fail |
| H3K4ac | no | 2 | 2 | 5 | 23.00 | pass | not run | not run | pass | fail |
| H3K4me1 | yes | 36 | 36 | 13 | 23.25 | pass | fail | pass | pass | fail |
| H3K4me3 | yes | 36 | 36 | 23 | 23.00 | pass | fail | pass | pass | fail |
| H3K56ac | no | 10 | 10 | 3 | 23.00 | pass | pass | pass | pass | pass |
| H3K79me1 | no | 2 | 2 | 5 | 22.75 | pass | not run | not run | fail | fail |
| H3K79me2 | no | 4 | 4 | 5 | 23.75 | pass | pass | pass | pass | pass |
| H3K9ac | no | 2 | 2 | 6 | 23.75 | pass | not run | not run | pass | fail |
| H3K9me1 | no | 8 | 8 | 2 | 22.50 | pass | not run | not run | pass | fail |
| H3K9me2 | no | 2 | 2 | 1 | 25.00 | pass | not run | not run | fail | fail |
| H3K9me3 | yes | 36 | 36 | 13 | 22.50 | pass | fail | pass | pass | fail |
| H3T11ph | no | 8 | 8 | 1 | 24.50 | pass | not run | not run | fail | fail |
| H4K12ac | no | 2 | 2 | 1 | 24.75 | pass | not run | not run | fail | fail |
| H4K5ac | no | 4 | 4 | 3 | 24.50 | pass | not run | not run | fail | fail |
| H4K8ac | no | 12 | 12 | 4 | 23.50 | pass | pass | pass | fail | fail |
| H4K91ac | no | 6 | 6 | 4 | 23.75 | pass | pass | pass | pass | pass |
| chipseq-control | yes | 36 | 36 | 35 | 21.75 | pass | fail | fail | fail | fail |

| assay | statistic | n syn | n real | syn median | real median | real 5-95 % | set distance | p | adjusted p | status |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | acf_25bp | 4 | 3 | 0.7371 | 0.6965 | [0.6729, 0.7018] | n/a | n/a | n/a | not run |
| ATAC-seq | acf_100bp | 4 | 3 | 0.4943 | 0.5433 | [0.4969, 0.5933] | n/a | n/a | n/a | not run |
| ATAC-seq | acf_1kb | 4 | 3 | 0.1613 | 0.2640 | [0.1844, 0.2964] | n/a | n/a | n/a | not run |
| ATAC-seq | acf_10kb | 4 | 3 | 0.0810 | 0.1336 | [0.0908, 0.1433] | n/a | n/a | n/a | not run |
| ATAC-seq | acf_100kb | 4 | 3 | 0.0464 | 0.0925 | [0.0486, 0.1026] | n/a | n/a | n/a | not run |
| ATAC-seq | top1_share | 4 | 3 | 0.0699 | 0.1113 | [0.0694, 0.1895] | n/a | n/a | n/a | not run |
| ATAC-seq | gc_slope | 4 | 3 | 2.1143 | 4.2299 | [3.1928, 4.9812] | n/a | n/a | n/a | not run |
| ATAC-seq | map_slope | 4 | 3 | -0.3758 | 0.0169 | [-0.0533, 0.0673] | n/a | n/a | n/a | not run |
| ATAC-seq | w1_log1p_cpm_25bp | 4 | 3 | 0.0717 | 0.0659 | [0.0489, 0.0684] | n/a | n/a | n/a | not run |
| ATAC-seq | w1_log1p_cpm_1kb | 4 | 3 | 0.2472 | 0.1808 | [0.1319, 0.1941] | n/a | n/a | n/a | not run |
| ATAC-seq | pearson_log1p_cpm_1kb | 4 | 3 | 0.6799 | 0.7747 | [0.7605, 0.7877] | n/a | n/a | n/a | not run |
| ATAC-seq | zero_frac | 4 | 3 | 0.2535 | 0.2545 | [0.2274, 0.2899] | n/a | n/a | n/a | report |
| ATAC-seq | q50_cpm | 4 | 3 | 0.5932 | 0.3541 | [0.3514, 0.6601] | n/a | n/a | n/a | report |
| ATAC-seq | q90_cpm | 4 | 3 | 1.6304 | 1.4164 | [1.4055, 1.7034] | n/a | n/a | n/a | report |
| ATAC-seq | q99_cpm | 4 | 3 | 3.2559 | 4.2493 | [3.2360, 5.4804] | n/a | n/a | n/a | report |
| ATAC-seq | q999_cpm | 4 | 3 | 7.6346 | 14.1644 | [7.6634, 26.3780] | n/a | n/a | n/a | report |
| DNase-seq | acf_25bp | 26 | 16 | 0.4838 | 0.4877 | [0.3241, 0.6248] | 0.0879 | 0.201 | 0.602 | pass |
| DNase-seq | acf_100bp | 26 | 16 | 0.4054 | 0.4091 | [0.2699, 0.5227] | 0.0951 | 0.137 | 0.464 | pass |
| DNase-seq | acf_1kb | 26 | 16 | 0.1847 | 0.1365 | [0.0817, 0.2648] | 0.0463 | 0.195 | 0.592 | pass |
| DNase-seq | acf_10kb | 26 | 16 | 0.0869 | 0.0592 | [0.0358, 0.1547] | 0.0128 | 0.660 | 0.995 | pass |
| DNase-seq | acf_100kb | 26 | 16 | 0.0645 | 0.0391 | [0.0216, 0.1069] | 0.0118 | 0.486 | 0.950 | pass |
| DNase-seq | top1_share | 26 | 16 | 0.1600 | 0.2103 | [0.1119, 0.3261] | 0.0627 | 0.029 | 0.131 | pass |
| DNase-seq | gc_slope | 26 | 16 | 5.3732 | 3.7689 | [1.0551, 5.8812] | 1.7613 | 0.092 | 0.343 | pass |
| DNase-seq | map_slope | 26 | 16 | -0.7753 | -0.7122 | [-0.8822, -0.5378] | 0.0541 | 0.071 | 0.276 | pass |
| DNase-seq | w1_log1p_cpm_25bp | 26 | 16 | 0.0697 | 0.0622 | [0.0389, 0.1107] | 0.0117 | 0.242 | 0.687 | pass |
| DNase-seq | w1_log1p_cpm_1kb | 26 | 16 | 0.3422 | 0.2204 | [0.1623, 0.3198] | 0.2227 | 0.008 | 0.042 | fail |
| DNase-seq | pearson_log1p_cpm_1kb | 26 | 16 | 0.6395 | 0.6258 | [0.5610, 0.6831] | 0.0253 | 0.252 | 0.706 | pass |
| DNase-seq | zero_frac | 26 | 16 | 0.6561 | 0.6403 | [0.6004, 0.7317] | n/a | n/a | n/a | report |
| DNase-seq | q50_cpm | 26 | 16 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| DNase-seq | q90_cpm | 26 | 16 | 2.4605 | 2.2406 | [1.1807, 2.4570] | n/a | n/a | n/a | report |
| DNase-seq | q99_cpm | 26 | 16 | 5.9497 | 6.4098 | [4.8061, 9.4135] | n/a | n/a | n/a | report |
| DNase-seq | q999_cpm | 26 | 16 | 19.0739 | 29.7487 | [12.9204, 51.5324] | n/a | n/a | n/a | report |
| H2AFZ | acf_25bp | 2 | 5 | 0.5422 | 0.5117 | [0.4304, 0.7240] | n/a | n/a | n/a | not run |
| H2AFZ | acf_100bp | 2 | 5 | 0.3282 | 0.4488 | [0.2825, 0.5278] | n/a | n/a | n/a | not run |
| H2AFZ | acf_1kb | 2 | 5 | 0.1340 | 0.2072 | [0.0919, 0.2960] | n/a | n/a | n/a | not run |
| H2AFZ | acf_10kb | 2 | 5 | 0.0581 | 0.1075 | [0.0573, 0.1902] | n/a | n/a | n/a | not run |
| H2AFZ | acf_100kb | 2 | 5 | 0.0345 | 0.0638 | [0.0352, 0.1320] | n/a | n/a | n/a | not run |
| H2AFZ | top1_share | 2 | 5 | 0.1469 | 0.1402 | [0.0961, 0.1810] | n/a | n/a | n/a | not run |
| H2AFZ | gc_slope | 2 | 5 | 4.3629 | 3.1351 | [0.6076, 16.6364] | n/a | n/a | n/a | not run |
| H2AFZ | map_slope | 2 | 5 | -0.8109 | -0.8775 | [-0.9340, -0.6497] | n/a | n/a | n/a | not run |
| H2AFZ | w1_log1p_cpm_25bp | 2 | 5 | 0.1240 | 0.1046 | [0.0836, 0.1566] | n/a | n/a | n/a | not run |
| H2AFZ | w1_log1p_cpm_1kb | 2 | 5 | 0.3333 | 0.2923 | [0.2396, 0.5900] | n/a | n/a | n/a | not run |
| H2AFZ | pearson_log1p_cpm_1kb | 2 | 5 | 0.5953 | 0.5715 | [0.3696, 0.5911] | n/a | n/a | n/a | not run |
| H2AFZ | zero_frac | 2 | 5 | 0.7247 | 0.6378 | [0.4908, 0.7063] | n/a | n/a | n/a | report |
| H2AFZ | q50_cpm | 2 | 5 | 0.0000 | 0.0000 | [0.0000, 0.5802] | n/a | n/a | n/a | report |
| H2AFZ | q90_cpm | 2 | 5 | 2.3826 | 2.1864 | [1.5756, 2.8212] | n/a | n/a | n/a | report |
| H2AFZ | q99_cpm | 2 | 5 | 6.3499 | 5.4660 | [5.1331, 8.0707] | n/a | n/a | n/a | report |
| H2AFZ | q999_cpm | 2 | 5 | 15.8803 | 15.7131 | [9.9656, 21.1528] | n/a | n/a | n/a | report |
| H2AK5ac | acf_25bp | 4 | 4 | 0.7899 | 0.7785 | [0.6328, 0.8759] | 0.0381 | 1.000 | 1.000 | pass |
| H2AK5ac | acf_100bp | 4 | 4 | 0.5191 | 0.6474 | [0.4996, 0.6824] | 0.0863 | 0.486 | 0.986 | pass |
| H2AK5ac | acf_1kb | 4 | 4 | 0.2038 | 0.3624 | [0.3093, 0.4909] | 0.1860 | 0.029 | 0.214 | pass |
| H2AK5ac | acf_10kb | 4 | 4 | 0.1494 | 0.2737 | [0.2448, 0.3739] | 0.1479 | 0.029 | 0.214 | pass |
| H2AK5ac | acf_100kb | 4 | 4 | 0.1080 | 0.2043 | [0.1700, 0.2551] | 0.1064 | 0.029 | 0.214 | pass |
| H2AK5ac | top1_share | 4 | 4 | 0.0781 | 0.1037 | [0.0668, 0.1845] | 0.0385 | 0.314 | 0.929 | pass |
| H2AK5ac | gc_slope | 4 | 4 | 6.0732 | 11.3308 | [9.2104, 18.6663] | 6.7706 | 0.029 | 0.214 | pass |
| H2AK5ac | map_slope | 4 | 4 | -0.6822 | -0.8121 | [-1.0904, -0.6118] | 0.1386 | 0.543 | 0.986 | pass |
| H2AK5ac | w1_log1p_cpm_25bp | 4 | 4 | 0.1090 | 0.1151 | [0.0920, 0.1287] | 0.0085 | 0.986 | 1.000 | pass |
| H2AK5ac | w1_log1p_cpm_1kb | 4 | 4 | 0.3278 | 0.3836 | [0.3646, 0.8480] | 0.1920 | 0.657 | 1.000 | pass |
| H2AK5ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.7422 | 0.8021 | [0.6724, 0.8159] | 0.0530 | 0.414 | 0.971 | pass |
| H2AK5ac | zero_frac | 4 | 4 | 0.4531 | 0.5634 | [0.3988, 0.6675] | n/a | n/a | n/a | report |
| H2AK5ac | q50_cpm | 4 | 4 | 0.5338 | 0.0000 | [0.0000, 0.3341] | n/a | n/a | n/a | report |
| H2AK5ac | q90_cpm | 4 | 4 | 2.1352 | 2.1007 | [1.9739, 2.1793] | n/a | n/a | n/a | report |
| H2AK5ac | q99_cpm | 4 | 4 | 4.3257 | 5.5763 | [4.1028, 8.3212] | n/a | n/a | n/a | report |
| H2AK5ac | q999_cpm | 4 | 4 | 7.3882 | 10.4268 | [5.9834, 20.3477] | n/a | n/a | n/a | report |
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
| H2BK12ac | acf_25bp | 6 | 4 | 0.7988 | 0.8116 | [0.7674, 0.8841] | 0.0808 | 0.590 | 0.981 | pass |
| H2BK12ac | acf_100bp | 6 | 4 | 0.5790 | 0.6077 | [0.4825, 0.6301] | 0.0947 | 0.681 | 0.990 | pass |
| H2BK12ac | acf_1kb | 6 | 4 | 0.2529 | 0.3097 | [0.2198, 0.3585] | 0.0754 | 0.543 | 0.976 | pass |
| H2BK12ac | acf_10kb | 6 | 4 | 0.1820 | 0.2151 | [0.1634, 0.2680] | 0.0432 | 0.600 | 0.986 | pass |
| H2BK12ac | acf_100kb | 6 | 4 | 0.1313 | 0.1466 | [0.1196, 0.1898] | 0.0295 | 0.667 | 0.986 | pass |
| H2BK12ac | top1_share | 6 | 4 | 0.0939 | 0.1081 | [0.0752, 0.1537] | 0.0279 | 0.867 | 1.000 | pass |
| H2BK12ac | gc_slope | 6 | 4 | 8.9245 | 16.3289 | [9.2889, 21.2386] | 5.8615 | 0.329 | 0.876 | pass |
| H2BK12ac | map_slope | 6 | 4 | -0.6734 | -0.8045 | [-0.8245, -0.7573] | 0.1152 | 0.043 | 0.190 | pass |
| H2BK12ac | w1_log1p_cpm_25bp | 6 | 4 | 0.1201 | 0.1060 | [0.0924, 0.1312] | 0.0178 | 0.876 | 1.000 | pass |
| H2BK12ac | w1_log1p_cpm_1kb | 6 | 4 | 0.4876 | 0.4904 | [0.4784, 0.5400] | 0.1469 | 0.833 | 1.000 | pass |
| H2BK12ac | pearson_log1p_cpm_1kb | 6 | 4 | 0.7569 | 0.7663 | [0.7471, 0.7812] | 0.0290 | 0.638 | 0.986 | pass |
| H2BK12ac | zero_frac | 6 | 4 | 0.4759 | 0.5668 | [0.4432, 0.6431] | n/a | n/a | n/a | report |
| H2BK12ac | q50_cpm | 6 | 4 | 0.4301 | 0.0000 | [0.0000, 0.4329] | n/a | n/a | n/a | report |
| H2BK12ac | q90_cpm | 6 | 4 | 2.0688 | 2.1580 | [2.0471, 2.2909] | n/a | n/a | n/a | report |
| H2BK12ac | q99_cpm | 6 | 4 | 5.0730 | 5.7959 | [4.4508, 7.5808] | n/a | n/a | n/a | report |
| H2BK12ac | q999_cpm | 6 | 4 | 9.3044 | 11.1782 | [6.7908, 16.5726] | n/a | n/a | n/a | report |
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
| H2BK5ac | acf_25bp | 2 | 4 | 0.4885 | 0.3445 | [0.2010, 0.4257] | n/a | n/a | n/a | not run |
| H2BK5ac | acf_100bp | 2 | 4 | 0.2418 | 0.2968 | [0.1186, 0.3673] | n/a | n/a | n/a | not run |
| H2BK5ac | acf_1kb | 2 | 4 | 0.0231 | 0.1309 | [0.0470, 0.2448] | n/a | n/a | n/a | not run |
| H2BK5ac | acf_10kb | 2 | 4 | 0.0141 | 0.0933 | [0.0293, 0.1238] | n/a | n/a | n/a | not run |
| H2BK5ac | acf_100kb | 2 | 4 | 0.0110 | 0.0578 | [0.0190, 0.0933] | n/a | n/a | n/a | not run |
| H2BK5ac | top1_share | 2 | 4 | 0.1402 | 0.1302 | [0.1024, 0.2521] | n/a | n/a | n/a | not run |
| H2BK5ac | gc_slope | 2 | 4 | 1.9711 | 6.6414 | [4.0454, 10.5625] | n/a | n/a | n/a | not run |
| H2BK5ac | map_slope | 2 | 4 | -0.6972 | -0.7377 | [-0.7620, -0.5595] | n/a | n/a | n/a | not run |
| H2BK5ac | w1_log1p_cpm_25bp | 2 | 4 | 0.1105 | 0.1426 | [0.1316, 0.1794] | n/a | n/a | n/a | not run |
| H2BK5ac | w1_log1p_cpm_1kb | 2 | 4 | 0.3736 | 0.3727 | [0.2373, 0.5969] | n/a | n/a | n/a | not run |
| H2BK5ac | pearson_log1p_cpm_1kb | 2 | 4 | 0.3641 | 0.5224 | [0.4392, 0.5481] | n/a | n/a | n/a | not run |
| H2BK5ac | zero_frac | 2 | 4 | 0.8520 | 0.8170 | [0.7328, 0.8695] | n/a | n/a | n/a | report |
| H2BK5ac | q50_cpm | 2 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H2BK5ac | q90_cpm | 2 | 4 | 4.4687 | 3.1374 | [1.9526, 4.0964] | n/a | n/a | n/a | report |
| H2BK5ac | q99_cpm | 2 | 4 | 8.9373 | 8.0888 | [5.8578, 10.5952] | n/a | n/a | n/a | report |
| H2BK5ac | q999_cpm | 2 | 4 | 13.4060 | 11.4805 | [9.3715, 29.9079] | n/a | n/a | n/a | report |
| H3K14ac | acf_25bp | 4 | 4 | 0.8847 | 0.7179 | [0.6616, 0.7633] | 0.1812 | 0.200 | 0.714 | pass |
| H3K14ac | acf_100bp | 4 | 4 | 0.7375 | 0.5351 | [0.4821, 0.5769] | 0.2520 | 0.143 | 0.629 | pass |
| H3K14ac | acf_1kb | 4 | 4 | 0.3989 | 0.2853 | [0.2266, 0.3859] | 0.1289 | 0.314 | 0.843 | pass |
| H3K14ac | acf_10kb | 4 | 4 | 0.2546 | 0.2007 | [0.1546, 0.2832] | 0.0596 | 0.657 | 1.000 | pass |
| H3K14ac | acf_100kb | 4 | 4 | 0.2001 | 0.1571 | [0.1214, 0.2043] | 0.0537 | 0.657 | 1.000 | pass |
| H3K14ac | top1_share | 4 | 4 | 0.1587 | 0.1328 | [0.1022, 0.1613] | 0.0275 | 0.543 | 0.986 | pass |
| H3K14ac | gc_slope | 4 | 4 | 15.6658 | 15.9838 | [7.8748, 22.1783] | 2.4370 | 1.000 | 1.000 | pass |
| H3K14ac | map_slope | 4 | 4 | -0.7071 | -0.8745 | [-1.0006, -0.8232] | 0.1968 | 0.314 | 0.843 | pass |
| H3K14ac | w1_log1p_cpm_25bp | 4 | 4 | 0.0771 | 0.0637 | [0.0480, 0.0873] | 0.0148 | 0.429 | 0.971 | pass |
| H3K14ac | w1_log1p_cpm_1kb | 4 | 4 | 0.5758 | 0.2210 | [0.1932, 0.3270] | 0.2911 | 0.129 | 0.600 | pass |
| H3K14ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.7805 | 0.7676 | [0.6050, 0.7974] | 0.0274 | 0.914 | 1.000 | pass |
| H3K14ac | zero_frac | 4 | 4 | 0.5977 | 0.6642 | [0.5980, 0.6886] | n/a | n/a | n/a | report |
| H3K14ac | q50_cpm | 4 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K14ac | q90_cpm | 4 | 4 | 2.1305 | 1.9672 | [1.8274, 2.1736] | n/a | n/a | n/a | report |
| H3K14ac | q99_cpm | 4 | 4 | 7.4845 | 6.3047 | [5.6706, 7.4738] | n/a | n/a | n/a | report |
| H3K14ac | q999_cpm | 4 | 4 | 16.9411 | 13.4567 | [9.6067, 17.2196] | n/a | n/a | n/a | report |
| H3K18ac | acf_25bp | 4 | 4 | 0.9347 | 0.8407 | [0.7734, 0.9118] | 0.0969 | 0.057 | 0.357 | pass |
| H3K18ac | acf_100bp | 4 | 4 | 0.8200 | 0.6279 | [0.5388, 0.7759] | 0.1695 | 0.057 | 0.357 | pass |
| H3K18ac | acf_1kb | 4 | 4 | 0.4192 | 0.3341 | [0.2517, 0.5765] | 0.0789 | 0.771 | 1.000 | pass |
| H3K18ac | acf_10kb | 4 | 4 | 0.2462 | 0.2450 | [0.1764, 0.3706] | 0.0443 | 1.000 | 1.000 | pass |
| H3K18ac | acf_100kb | 4 | 4 | 0.1740 | 0.1874 | [0.1327, 0.2312] | 0.0197 | 0.771 | 1.000 | pass |
| H3K18ac | top1_share | 4 | 4 | 0.1651 | 0.1120 | [0.0905, 0.2356] | 0.0523 | 0.486 | 1.000 | pass |
| H3K18ac | gc_slope | 4 | 4 | 14.6185 | 13.6643 | [7.7922, 20.8025] | 2.1423 | 1.000 | 1.000 | pass |
| H3K18ac | map_slope | 4 | 4 | -0.6605 | -0.8207 | [-1.0232, -0.7324] | 0.1511 | 0.429 | 1.000 | pass |
| H3K18ac | w1_log1p_cpm_25bp | 4 | 4 | 0.0817 | 0.0893 | [0.0641, 0.1329] | 0.0235 | 0.971 | 1.000 | pass |
| H3K18ac | w1_log1p_cpm_1kb | 4 | 4 | 0.5458 | 0.4687 | [0.3142, 0.9163] | 0.1951 | 0.486 | 1.000 | pass |
| H3K18ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.7630 | 0.7776 | [0.4971, 0.8353] | 0.0697 | 0.500 | 1.000 | pass |
| H3K18ac | zero_frac | 4 | 4 | 0.5409 | 0.5735 | [0.4998, 0.6694] | n/a | n/a | n/a | report |
| H3K18ac | q50_cpm | 4 | 4 | 0.0000 | 0.0000 | [0.0000, 0.5178] | n/a | n/a | n/a | report |
| H3K18ac | q90_cpm | 4 | 4 | 2.1122 | 2.0078 | [1.6614, 2.4939] | n/a | n/a | n/a | report |
| H3K18ac | q99_cpm | 4 | 4 | 7.5586 | 5.8303 | [4.9064, 10.2334] | n/a | n/a | n/a | report |
| H3K18ac | q999_cpm | 4 | 4 | 17.8372 | 11.4069 | [8.9504, 26.5606] | n/a | n/a | n/a | report |
| H3K23ac | acf_25bp | 4 | 3 | 0.3259 | 0.3737 | [0.3534, 0.3747] | n/a | n/a | n/a | not run |
| H3K23ac | acf_100bp | 4 | 3 | 0.2408 | 0.2782 | [0.2181, 0.2882] | n/a | n/a | n/a | not run |
| H3K23ac | acf_1kb | 4 | 3 | 0.1062 | 0.1324 | [0.1053, 0.1917] | n/a | n/a | n/a | not run |
| H3K23ac | acf_10kb | 4 | 3 | 0.0749 | 0.0977 | [0.0801, 0.1341] | n/a | n/a | n/a | not run |
| H3K23ac | acf_100kb | 4 | 3 | 0.0601 | 0.0808 | [0.0653, 0.0935] | n/a | n/a | n/a | not run |
| H3K23ac | top1_share | 4 | 3 | 0.1215 | 0.1522 | [0.1195, 0.1880] | n/a | n/a | n/a | not run |
| H3K23ac | gc_slope | 4 | 3 | 8.2010 | 15.1546 | [7.3124, 20.2974] | n/a | n/a | n/a | not run |
| H3K23ac | map_slope | 4 | 3 | -0.6030 | -0.7444 | [-1.1230, -0.5839] | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_25bp | 4 | 3 | 0.1503 | 0.0750 | [0.0748, 0.1307] | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_1kb | 4 | 3 | 0.3582 | 0.3727 | [0.2691, 0.3813] | n/a | n/a | n/a | not run |
| H3K23ac | pearson_log1p_cpm_1kb | 4 | 3 | 0.6229 | 0.6296 | [0.5063, 0.6435] | n/a | n/a | n/a | not run |
| H3K23ac | zero_frac | 4 | 3 | 0.7654 | 0.8529 | [0.7866, 0.8547] | n/a | n/a | n/a | report |
| H3K23ac | q50_cpm | 4 | 3 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K23ac | q90_cpm | 4 | 3 | 2.3173 | 3.6565 | [2.5479, 3.8449] | n/a | n/a | n/a | report |
| H3K23ac | q99_cpm | 4 | 3 | 6.4127 | 7.7316 | [7.3200, 10.6458] | n/a | n/a | n/a | report |
| H3K23ac | q999_cpm | 4 | 3 | 10.8108 | 15.4631 | [10.2755, 18.0008] | n/a | n/a | n/a | report |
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
| H3K27ac | acf_25bp | 36 | 17 | 0.3415 | 0.3003 | [0.1481, 0.5868] | 0.0701 | 0.307 | 0.867 | pass |
| H3K27ac | acf_100bp | 36 | 17 | 0.2599 | 0.2324 | [0.1247, 0.5535] | 0.0449 | 0.787 | 1.000 | pass |
| H3K27ac | acf_1kb | 36 | 17 | 0.1222 | 0.1165 | [0.0578, 0.3807] | 0.0393 | 0.601 | 0.994 | pass |
| H3K27ac | acf_10kb | 36 | 17 | 0.0490 | 0.0547 | [0.0256, 0.1441] | 0.0136 | 0.587 | 0.994 | pass |
| H3K27ac | acf_100kb | 36 | 17 | 0.0314 | 0.0373 | [0.0152, 0.0724] | 0.0079 | 0.678 | 0.999 | pass |
| H3K27ac | top1_share | 36 | 17 | 0.1927 | 0.2039 | [0.1034, 0.4990] | 0.0353 | 0.504 | 0.983 | pass |
| H3K27ac | gc_slope | 36 | 17 | 5.1360 | 5.3562 | [0.1742, 10.3668] | 1.3367 | 0.232 | 0.767 | pass |
| H3K27ac | map_slope | 36 | 17 | -0.6793 | -0.7052 | [-0.8284, -0.5273] | 0.0225 | 0.910 | 1.000 | pass |
| H3K27ac | w1_log1p_cpm_25bp | 36 | 17 | 0.1025 | 0.1102 | [0.0872, 0.1542] | 0.0078 | 0.790 | 1.000 | pass |
| H3K27ac | w1_log1p_cpm_1kb | 36 | 17 | 0.3460 | 0.4008 | [0.2890, 1.0908] | 0.1177 | 0.311 | 0.870 | pass |
| H3K27ac | pearson_log1p_cpm_1kb | 36 | 17 | 0.4405 | 0.4336 | [0.3621, 0.5004] | 0.0148 | 0.764 | 1.000 | pass |
| H3K27ac | zero_frac | 36 | 17 | 0.8407 | 0.8045 | [0.7240, 0.9018] | n/a | n/a | n/a | report |
| H3K27ac | q50_cpm | 36 | 17 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K27ac | q90_cpm | 36 | 17 | 3.3773 | 2.5733 | [1.6149, 4.0833] | n/a | n/a | n/a | report |
| H3K27ac | q99_cpm | 36 | 17 | 9.2502 | 7.7740 | [5.9854, 12.1259] | n/a | n/a | n/a | report |
| H3K27ac | q999_cpm | 36 | 17 | 20.4604 | 23.3220 | [10.1056, 70.4893] | n/a | n/a | n/a | report |
| H3K27me3 | acf_25bp | 36 | 10 | 0.4623 | 0.3609 | [0.2469, 0.6535] | 0.1174 | 0.152 | 0.544 | pass |
| H3K27me3 | acf_100bp | 36 | 10 | 0.3362 | 0.2573 | [0.1523, 0.5759] | 0.1042 | 0.225 | 0.690 | pass |
| H3K27me3 | acf_1kb | 36 | 10 | 0.1192 | 0.1397 | [0.0599, 0.3988] | 0.0492 | 0.662 | 0.997 | pass |
| H3K27me3 | acf_10kb | 36 | 10 | 0.0873 | 0.0917 | [0.0420, 0.3046] | 0.0236 | 0.919 | 1.000 | pass |
| H3K27me3 | acf_100kb | 36 | 10 | 0.0588 | 0.0584 | [0.0240, 0.1930] | 0.0146 | 0.953 | 1.000 | pass |
| H3K27me3 | top1_share | 36 | 10 | 0.0922 | 0.1060 | [0.0733, 0.1950] | 0.0128 | 0.822 | 1.000 | pass |
| H3K27me3 | gc_slope | 36 | 10 | 5.5420 | 7.6377 | [1.0318, 12.1489] | 1.6551 | 0.483 | 0.961 | pass |
| H3K27me3 | map_slope | 36 | 10 | -0.6368 | -0.7235 | [-1.0005, -0.5757] | 0.0881 | 0.045 | 0.215 | pass |
| H3K27me3 | w1_log1p_cpm_25bp | 36 | 10 | 0.1168 | 0.0864 | [0.0672, 0.1881] | 0.0190 | 0.155 | 0.551 | pass |
| H3K27me3 | w1_log1p_cpm_1kb | 36 | 10 | 0.2155 | 0.1636 | [0.1299, 0.8559] | 0.0877 | 0.743 | 1.000 | pass |
| H3K27me3 | pearson_log1p_cpm_1kb | 36 | 10 | 0.5903 | 0.5703 | [0.5008, 0.6710] | 0.0219 | 0.675 | 0.997 | pass |
| H3K27me3 | zero_frac | 36 | 10 | 0.6477 | 0.7233 | [0.5550, 0.7732] | n/a | n/a | n/a | report |
| H3K27me3 | q50_cpm | 36 | 10 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K27me3 | q90_cpm | 36 | 10 | 2.0446 | 1.8765 | [1.7490, 2.6221] | n/a | n/a | n/a | report |
| H3K27me3 | q99_cpm | 36 | 10 | 5.1732 | 5.5238 | [4.0630, 9.5963] | n/a | n/a | n/a | report |
| H3K27me3 | q999_cpm | 36 | 10 | 9.1240 | 10.9822 | [6.6303, 24.5512] | n/a | n/a | n/a | report |
| H3K36me3 | acf_25bp | 36 | 15 | 0.4583 | 0.2894 | [0.1219, 0.4649] | 0.1812 | 0.010 | 0.061 | fail |
| H3K36me3 | acf_100bp | 36 | 15 | 0.3838 | 0.2122 | [0.0940, 0.4117] | 0.1775 | 0.014 | 0.080 | fail |
| H3K36me3 | acf_1kb | 36 | 15 | 0.2974 | 0.1268 | [0.0439, 0.3336] | 0.1498 | 0.020 | 0.105 | pass |
| H3K36me3 | acf_10kb | 36 | 15 | 0.2136 | 0.0944 | [0.0346, 0.2547] | 0.1031 | 0.030 | 0.154 | pass |
| H3K36me3 | acf_100kb | 36 | 15 | 0.1007 | 0.0493 | [0.0173, 0.1115] | 0.0516 | 0.013 | 0.073 | fail |
| H3K36me3 | top1_share | 36 | 15 | 0.2035 | 0.1695 | [0.0994, 0.2361] | 0.0230 | 0.138 | 0.554 | pass |
| H3K36me3 | gc_slope | 36 | 15 | 7.1014 | 6.8865 | [-0.6153, 10.5785] | 1.9253 | 0.035 | 0.177 | pass |
| H3K36me3 | map_slope | 36 | 15 | -0.6620 | -0.7632 | [-0.9678, -0.5927] | 0.1023 | 0.007 | 0.044 | fail |
| H3K36me3 | w1_log1p_cpm_25bp | 36 | 15 | 0.0845 | 0.0750 | [0.0560, 0.1613] | 0.0057 | 0.963 | 1.000 | pass |
| H3K36me3 | w1_log1p_cpm_1kb | 36 | 15 | 0.6298 | 0.3413 | [0.2766, 0.7351] | 0.2944 | 0.008 | 0.047 | fail |
| H3K36me3 | pearson_log1p_cpm_1kb | 36 | 15 | 0.5058 | 0.4928 | [0.3828, 0.5422] | 0.0224 | 0.734 | 1.000 | pass |
| H3K36me3 | zero_frac | 36 | 15 | 0.8451 | 0.8552 | [0.7663, 0.8977] | n/a | n/a | n/a | report |
| H3K36me3 | q50_cpm | 36 | 15 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K36me3 | q90_cpm | 36 | 15 | 2.9607 | 3.8238 | [2.5981, 5.7941] | n/a | n/a | n/a | report |
| H3K36me3 | q99_cpm | 36 | 15 | 10.2736 | 9.1459 | [5.1963, 13.2155] | n/a | n/a | n/a | report |
| H3K36me3 | q999_cpm | 36 | 15 | 19.9923 | 16.4054 | [9.6834, 24.2487] | n/a | n/a | n/a | report |
| H3K4ac | acf_25bp | 2 | 5 | 0.5639 | 0.5196 | [0.3668, 0.6348] | n/a | n/a | n/a | not run |
| H3K4ac | acf_100bp | 2 | 5 | 0.1939 | 0.3884 | [0.2825, 0.5132] | n/a | n/a | n/a | not run |
| H3K4ac | acf_1kb | 2 | 5 | 0.0897 | 0.1854 | [0.1183, 0.3777] | n/a | n/a | n/a | not run |
| H3K4ac | acf_10kb | 2 | 5 | 0.0613 | 0.1397 | [0.0878, 0.2383] | n/a | n/a | n/a | not run |
| H3K4ac | acf_100kb | 2 | 5 | 0.0457 | 0.0980 | [0.0687, 0.1457] | n/a | n/a | n/a | not run |
| H3K4ac | top1_share | 2 | 5 | 0.1086 | 0.1275 | [0.0765, 0.2381] | n/a | n/a | n/a | not run |
| H3K4ac | gc_slope | 2 | 5 | 5.6977 | 10.7569 | [8.2924, 17.1863] | n/a | n/a | n/a | not run |
| H3K4ac | map_slope | 2 | 5 | -0.7807 | -0.7443 | [-1.1183, -0.6303] | n/a | n/a | n/a | not run |
| H3K4ac | w1_log1p_cpm_25bp | 2 | 5 | 0.1056 | 0.1411 | [0.1011, 0.1803] | n/a | n/a | n/a | not run |
| H3K4ac | w1_log1p_cpm_1kb | 2 | 5 | 0.2977 | 0.4273 | [0.3760, 0.8730] | n/a | n/a | n/a | not run |
| H3K4ac | pearson_log1p_cpm_1kb | 2 | 5 | 0.5802 | 0.7374 | [0.5575, 0.7493] | n/a | n/a | n/a | not run |
| H3K4ac | zero_frac | 2 | 5 | 0.7399 | 0.7473 | [0.5745, 0.8121] | n/a | n/a | n/a | report |
| H3K4ac | q50_cpm | 2 | 5 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4ac | q90_cpm | 2 | 5 | 2.8883 | 1.9107 | [1.6686, 1.9933] | n/a | n/a | n/a | report |
| H3K4ac | q99_cpm | 2 | 5 | 5.7765 | 7.6299 | [4.7866, 11.1659] | n/a | n/a | n/a | report |
| H3K4ac | q999_cpm | 2 | 5 | 10.7708 | 13.3523 | [6.9587, 27.1212] | n/a | n/a | n/a | report |
| H3K4me1 | acf_25bp | 36 | 13 | 0.6840 | 0.5671 | [0.2425, 0.7471] | 0.1191 | 0.077 | 0.333 | pass |
| H3K4me1 | acf_100bp | 36 | 13 | 0.5634 | 0.4054 | [0.1988, 0.6866] | 0.0958 | 0.229 | 0.723 | pass |
| H3K4me1 | acf_1kb | 36 | 13 | 0.3069 | 0.2347 | [0.0965, 0.4721] | 0.0728 | 0.308 | 0.841 | pass |
| H3K4me1 | acf_10kb | 36 | 13 | 0.1770 | 0.1219 | [0.0589, 0.2645] | 0.0350 | 0.328 | 0.866 | pass |
| H3K4me1 | acf_100kb | 36 | 13 | 0.1240 | 0.0749 | [0.0252, 0.1797] | 0.0302 | 0.189 | 0.643 | pass |
| H3K4me1 | top1_share | 36 | 13 | 0.1310 | 0.1474 | [0.0601, 0.3206] | 0.0400 | 0.058 | 0.262 | pass |
| H3K4me1 | gc_slope | 36 | 13 | 6.7644 | 4.9129 | [-1.0936, 12.5152] | 1.0807 | 0.666 | 0.999 | pass |
| H3K4me1 | map_slope | 36 | 13 | -0.6340 | -0.8093 | [-1.0234, -0.5179] | 0.1450 | 0.001 | 0.006 | fail |
| H3K4me1 | w1_log1p_cpm_25bp | 36 | 13 | 0.1080 | 0.1033 | [0.0791, 0.2230] | 0.0149 | 0.283 | 0.812 | pass |
| H3K4me1 | w1_log1p_cpm_1kb | 36 | 13 | 0.5838 | 0.4457 | [0.3754, 0.7899] | 0.1090 | 0.324 | 0.862 | pass |
| H3K4me1 | pearson_log1p_cpm_1kb | 36 | 13 | 0.5440 | 0.4687 | [0.4181, 0.5294] | 0.0651 | 0.066 | 0.295 | pass |
| H3K4me1 | zero_frac | 36 | 13 | 0.6600 | 0.7099 | [0.4932, 0.7772] | n/a | n/a | n/a | report |
| H3K4me1 | q50_cpm | 36 | 13 | 0.0000 | 0.0000 | [0.0000, 0.9483] | n/a | n/a | n/a | report |
| H3K4me1 | q90_cpm | 36 | 13 | 2.2310 | 1.8001 | [1.0797, 2.6393] | n/a | n/a | n/a | report |
| H3K4me1 | q99_cpm | 36 | 13 | 7.1441 | 7.2004 | [3.7935, 13.7422] | n/a | n/a | n/a | report |
| H3K4me1 | q999_cpm | 36 | 13 | 13.3335 | 14.4008 | [5.3103, 36.7297] | n/a | n/a | n/a | report |
| H3K4me3 | acf_25bp | 36 | 23 | 0.6434 | 0.5010 | [0.2578, 0.7438] | 0.1428 | 0.012 | 0.065 | fail |
| H3K4me3 | acf_100bp | 36 | 23 | 0.5010 | 0.4018 | [0.2066, 0.6318] | 0.1281 | 0.041 | 0.201 | pass |
| H3K4me3 | acf_1kb | 36 | 23 | 0.2871 | 0.1931 | [0.0526, 0.3740] | 0.1025 | 0.023 | 0.125 | pass |
| H3K4me3 | acf_10kb | 36 | 23 | 0.0307 | 0.0338 | [0.0195, 0.0730] | 0.0066 | 0.072 | 0.332 | pass |
| H3K4me3 | acf_100kb | 36 | 23 | 0.0339 | 0.0279 | [0.0110, 0.0612] | 0.0062 | 0.095 | 0.420 | pass |
| H3K4me3 | top1_share | 36 | 23 | 0.5206 | 0.3311 | [0.0871, 0.7550] | 0.1059 | 0.147 | 0.586 | pass |
| H3K4me3 | gc_slope | 36 | 23 | 9.6148 | 6.7022 | [0.1407, 12.3268] | 2.8361 | 0.014 | 0.081 | fail |
| H3K4me3 | map_slope | 36 | 23 | -0.5438 | -0.5903 | [-0.8234, -0.4093] | 0.0614 | 0.172 | 0.647 | pass |
| H3K4me3 | w1_log1p_cpm_25bp | 36 | 23 | 0.1531 | 0.1697 | [0.1177, 0.2083] | 0.0120 | 0.437 | 0.958 | pass |
| H3K4me3 | w1_log1p_cpm_1kb | 36 | 23 | 0.6218 | 0.5599 | [0.4040, 1.2679] | 0.3031 | 0.018 | 0.099 | fail |
| H3K4me3 | pearson_log1p_cpm_1kb | 36 | 23 | 0.4111 | 0.4475 | [0.3497, 0.5215] | 0.0182 | 0.391 | 0.932 | pass |
| H3K4me3 | zero_frac | 36 | 23 | 0.8134 | 0.7530 | [0.5708, 0.9165] | n/a | n/a | n/a | report |
| H3K4me3 | q50_cpm | 36 | 23 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me3 | q90_cpm | 36 | 23 | 1.5707 | 1.8239 | [0.0000, 2.4800] | n/a | n/a | n/a | report |
| H3K4me3 | q99_cpm | 36 | 23 | 6.9116 | 5.7721 | [3.7640, 8.5921] | n/a | n/a | n/a | report |
| H3K4me3 | q999_cpm | 36 | 23 | 87.6884 | 49.7675 | [10.6450, 145.8023] | n/a | n/a | n/a | report |
| H3K56ac | acf_25bp | 10 | 3 | 0.6348 | 0.5315 | [0.3666, 0.6384] | 0.0651 | 0.790 | 1.000 | pass |
| H3K56ac | acf_100bp | 10 | 3 | 0.3870 | 0.3962 | [0.2249, 0.4586] | 0.0832 | 0.892 | 1.000 | pass |
| H3K56ac | acf_1kb | 10 | 3 | 0.1217 | 0.1694 | [0.0689, 0.2007] | 0.0376 | 0.860 | 1.000 | pass |
| H3K56ac | acf_10kb | 10 | 3 | 0.0614 | 0.1089 | [0.0444, 0.1275] | 0.0314 | 0.339 | 0.930 | pass |
| H3K56ac | acf_100kb | 10 | 3 | 0.0475 | 0.0715 | [0.0288, 0.0967] | 0.0205 | 0.549 | 1.000 | pass |
| H3K56ac | top1_share | 10 | 3 | 0.1295 | 0.0900 | [0.0739, 0.1893] | 0.0295 | 0.462 | 0.993 | pass |
| H3K56ac | gc_slope | 10 | 3 | 6.9687 | 5.4090 | [4.0914, 7.0509] | 2.5072 | 0.441 | 0.993 | pass |
| H3K56ac | map_slope | 10 | 3 | -0.6405 | -0.7538 | [-1.0882, -0.5738] | 0.1745 | 0.161 | 0.591 | pass |
| H3K56ac | w1_log1p_cpm_25bp | 10 | 3 | 0.1123 | 0.1598 | [0.1391, 0.1715] | 0.0368 | 0.402 | 0.976 | pass |
| H3K56ac | w1_log1p_cpm_1kb | 10 | 3 | 0.3115 | 0.3954 | [0.3181, 0.4714] | 0.0890 | 0.874 | 1.000 | pass |
| H3K56ac | pearson_log1p_cpm_1kb | 10 | 3 | 0.6075 | 0.6038 | [0.5335, 0.6152] | 0.0306 | 0.990 | 1.000 | pass |
| H3K56ac | zero_frac | 10 | 3 | 0.7324 | 0.6801 | [0.5502, 0.7581] | n/a | n/a | n/a | report |
| H3K56ac | q50_cpm | 10 | 3 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K56ac | q90_cpm | 10 | 3 | 2.4495 | 1.7900 | [1.6929, 1.9551] | n/a | n/a | n/a | report |
| H3K56ac | q99_cpm | 10 | 3 | 6.9781 | 5.0464 | [4.5320, 7.6090] | n/a | n/a | n/a | report |
| H3K56ac | q999_cpm | 10 | 3 | 12.6581 | 8.4107 | [6.4794, 22.1541] | n/a | n/a | n/a | report |
| H3K79me1 | acf_25bp | 2 | 5 | 0.6153 | 0.4930 | [0.3946, 0.5911] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100bp | 2 | 5 | 0.3468 | 0.3521 | [0.2670, 0.5057] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_1kb | 2 | 5 | 0.1994 | 0.1747 | [0.1105, 0.3641] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_10kb | 2 | 5 | 0.1515 | 0.1411 | [0.0857, 0.3003] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100kb | 2 | 5 | 0.0956 | 0.0887 | [0.0627, 0.1635] | n/a | n/a | n/a | not run |
| H3K79me1 | top1_share | 2 | 5 | 0.1370 | 0.1191 | [0.0910, 0.1841] | n/a | n/a | n/a | not run |
| H3K79me1 | gc_slope | 2 | 5 | 10.7047 | 7.7480 | [6.4989, 17.5830] | n/a | n/a | n/a | not run |
| H3K79me1 | map_slope | 2 | 5 | -0.8024 | -0.7340 | [-0.8935, -0.6588] | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_25bp | 2 | 5 | 0.0849 | 0.1118 | [0.0817, 0.1559] | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_1kb | 2 | 5 | 0.4302 | 0.4534 | [0.3495, 0.6000] | n/a | n/a | n/a | not run |
| H3K79me1 | pearson_log1p_cpm_1kb | 2 | 5 | 0.6807 | 0.6511 | [0.5665, 0.6821] | n/a | n/a | n/a | not run |
| H3K79me1 | zero_frac | 2 | 5 | 0.7783 | 0.7698 | [0.6612, 0.8026] | n/a | n/a | n/a | report |
| H3K79me1 | q50_cpm | 2 | 5 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K79me1 | q90_cpm | 2 | 5 | 2.2364 | 2.3787 | [1.8112, 2.7456] | n/a | n/a | n/a | report |
| H3K79me1 | q99_cpm | 2 | 5 | 7.6234 | 7.4245 | [5.4777, 9.4224] | n/a | n/a | n/a | report |
| H3K79me1 | q999_cpm | 2 | 5 | 13.4184 | 9.8994 | [8.5654, 20.0234] | n/a | n/a | n/a | report |
| H3K79me2 | acf_25bp | 4 | 5 | 0.6094 | 0.6671 | [0.5468, 0.7945] | 0.0969 | 0.524 | 1.000 | pass |
| H3K79me2 | acf_100bp | 4 | 5 | 0.4221 | 0.4924 | [0.4851, 0.7175] | 0.1413 | 0.246 | 0.841 | pass |
| H3K79me2 | acf_1kb | 4 | 5 | 0.1776 | 0.3484 | [0.2398, 0.6277] | 0.2468 | 0.040 | 0.238 | pass |
| H3K79me2 | acf_10kb | 4 | 5 | 0.1298 | 0.2308 | [0.1759, 0.4802] | 0.1871 | 0.040 | 0.238 | pass |
| H3K79me2 | acf_100kb | 4 | 5 | 0.0438 | 0.1316 | [0.0679, 0.1849] | 0.0864 | 0.016 | 0.111 | pass |
| H3K79me2 | top1_share | 4 | 5 | 0.0862 | 0.1732 | [0.0834, 0.2887] | 0.0970 | 0.087 | 0.397 | pass |
| H3K79me2 | gc_slope | 4 | 5 | 1.5873 | 5.0350 | [-0.5366, 16.1012] | 5.9379 | 0.143 | 0.611 | pass |
| H3K79me2 | map_slope | 4 | 5 | -0.6748 | -0.7499 | [-0.9600, -0.6002] | 0.1042 | 0.341 | 0.960 | pass |
| H3K79me2 | w1_log1p_cpm_25bp | 4 | 5 | 0.1591 | 0.1605 | [0.1266, 0.1854] | 0.0058 | 1.000 | 1.000 | pass |
| H3K79me2 | w1_log1p_cpm_1kb | 4 | 5 | 0.5459 | 0.7083 | [0.5579, 0.7734] | 0.1298 | 0.730 | 1.000 | pass |
| H3K79me2 | pearson_log1p_cpm_1kb | 4 | 5 | 0.5397 | 0.5505 | [0.4455, 0.6060] | 0.0342 | 0.643 | 1.000 | pass |
| H3K79me2 | zero_frac | 4 | 5 | 0.4990 | 0.6563 | [0.4300, 0.7441] | n/a | n/a | n/a | report |
| H3K79me2 | q50_cpm | 4 | 5 | 0.3488 | 0.0000 | [0.0000, 0.7262] | n/a | n/a | n/a | report |
| H3K79me2 | q90_cpm | 4 | 5 | 1.8439 | 1.7155 | [1.1162, 2.1270] | n/a | n/a | n/a | report |
| H3K79me2 | q99_cpm | 4 | 5 | 4.1047 | 6.0195 | [4.0791, 13.4720] | n/a | n/a | n/a | report |
| H3K79me2 | q999_cpm | 4 | 5 | 8.9070 | 21.0684 | [8.3776, 30.9336] | n/a | n/a | n/a | report |
| H3K9ac | acf_25bp | 2 | 6 | 0.6651 | 0.6881 | [0.4139, 0.7695] | n/a | n/a | n/a | not run |
| H3K9ac | acf_100bp | 2 | 6 | 0.4465 | 0.4952 | [0.2680, 0.6840] | n/a | n/a | n/a | not run |
| H3K9ac | acf_1kb | 2 | 6 | 0.2344 | 0.1979 | [0.1172, 0.4424] | n/a | n/a | n/a | not run |
| H3K9ac | acf_10kb | 2 | 6 | 0.1065 | 0.0799 | [0.0559, 0.2531] | n/a | n/a | n/a | not run |
| H3K9ac | acf_100kb | 2 | 6 | 0.0855 | 0.0638 | [0.0392, 0.2026] | n/a | n/a | n/a | not run |
| H3K9ac | top1_share | 2 | 6 | 0.2053 | 0.1803 | [0.0927, 0.4016] | n/a | n/a | n/a | not run |
| H3K9ac | gc_slope | 2 | 6 | 7.8945 | 6.4181 | [4.7218, 10.7229] | n/a | n/a | n/a | not run |
| H3K9ac | map_slope | 2 | 6 | -0.7272 | -0.6855 | [-0.8518, -0.5082] | n/a | n/a | n/a | not run |
| H3K9ac | w1_log1p_cpm_25bp | 2 | 6 | 0.1027 | 0.0873 | [0.0819, 0.1281] | n/a | n/a | n/a | not run |
| H3K9ac | w1_log1p_cpm_1kb | 2 | 6 | 0.4396 | 0.4326 | [0.3665, 0.6132] | n/a | n/a | n/a | not run |
| H3K9ac | pearson_log1p_cpm_1kb | 2 | 6 | 0.6247 | 0.5767 | [0.5057, 0.6391] | n/a | n/a | n/a | not run |
| H3K9ac | zero_frac | 2 | 6 | 0.6833 | 0.6425 | [0.5720, 0.6705] | n/a | n/a | n/a | report |
| H3K9ac | q50_cpm | 2 | 6 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K9ac | q90_cpm | 2 | 6 | 2.3250 | 2.0358 | [1.4148, 2.6625] | n/a | n/a | n/a | report |
| H3K9ac | q99_cpm | 2 | 6 | 6.3509 | 6.5231 | [4.3062, 9.0771] | n/a | n/a | n/a | report |
| H3K9ac | q999_cpm | 2 | 6 | 28.2101 | 26.5346 | [10.1369, 56.6780] | n/a | n/a | n/a | report |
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
| H3K9me3 | acf_25bp | 36 | 13 | 0.3180 | 0.2852 | [0.1501, 0.5327] | 0.0477 | 0.728 | 1.000 | pass |
| H3K9me3 | acf_100bp | 36 | 13 | 0.1919 | 0.1965 | [0.0913, 0.4394] | 0.0379 | 0.716 | 1.000 | pass |
| H3K9me3 | acf_1kb | 36 | 13 | 0.0410 | 0.0908 | [0.0409, 0.1843] | 0.0413 | 0.134 | 0.583 | pass |
| H3K9me3 | acf_10kb | 36 | 13 | 0.0263 | 0.0507 | [0.0264, 0.0976] | 0.0205 | 0.029 | 0.187 | pass |
| H3K9me3 | acf_100kb | 36 | 13 | 0.0105 | 0.0296 | [0.0155, 0.0537] | 0.0167 | 0.004 | 0.037 | fail |
| H3K9me3 | top1_share | 36 | 13 | 0.0969 | 0.1061 | [0.0660, 0.1337] | 0.0080 | 0.652 | 1.000 | pass |
| H3K9me3 | gc_slope | 36 | 13 | -0.0568 | 0.2016 | [-3.2341, 10.0443] | 2.6974 | 0.007 | 0.058 | fail |
| H3K9me3 | map_slope | 36 | 13 | -0.5983 | -0.5260 | [-0.7369, -0.3366] | 0.0535 | 0.249 | 0.821 | pass |
| H3K9me3 | w1_log1p_cpm_25bp | 36 | 13 | 0.1171 | 0.1339 | [0.1100, 0.1941] | 0.0191 | 0.269 | 0.849 | pass |
| H3K9me3 | w1_log1p_cpm_1kb | 36 | 13 | 0.2226 | 0.2127 | [0.1640, 0.3043] | 0.0827 | 0.456 | 0.976 | pass |
| H3K9me3 | pearson_log1p_cpm_1kb | 36 | 13 | 0.4643 | 0.4576 | [0.3321, 0.5168] | 0.0141 | 0.996 | 1.000 | pass |
| H3K9me3 | zero_frac | 36 | 13 | 0.7397 | 0.7283 | [0.5799, 0.8026] | n/a | n/a | n/a | report |
| H3K9me3 | q50_cpm | 36 | 13 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K9me3 | q90_cpm | 36 | 13 | 2.3358 | 2.3732 | [1.5253, 2.8933] | n/a | n/a | n/a | report |
| H3K9me3 | q99_cpm | 36 | 13 | 5.2294 | 5.8251 | [3.7099, 8.0614] | n/a | n/a | n/a | report |
| H3K9me3 | q999_cpm | 36 | 13 | 8.9193 | 9.7906 | [5.5918, 14.0932] | n/a | n/a | n/a | report |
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
| H4K5ac | acf_25bp | 4 | 3 | 0.8953 | 0.7970 | [0.6670, 0.8703] | n/a | n/a | n/a | not run |
| H4K5ac | acf_100bp | 4 | 3 | 0.7037 | 0.6672 | [0.3745, 0.7293] | n/a | n/a | n/a | not run |
| H4K5ac | acf_1kb | 4 | 3 | 0.3384 | 0.2399 | [0.1838, 0.5202] | n/a | n/a | n/a | not run |
| H4K5ac | acf_10kb | 4 | 3 | 0.1838 | 0.1763 | [0.1126, 0.3390] | n/a | n/a | n/a | not run |
| H4K5ac | acf_100kb | 4 | 3 | 0.1254 | 0.1345 | [0.0763, 0.2196] | n/a | n/a | n/a | not run |
| H4K5ac | top1_share | 4 | 3 | 0.1494 | 0.0892 | [0.0663, 0.2258] | n/a | n/a | n/a | not run |
| H4K5ac | gc_slope | 4 | 3 | 9.8044 | 8.0535 | [5.6794, 8.1976] | n/a | n/a | n/a | not run |
| H4K5ac | map_slope | 4 | 3 | -0.7000 | -0.9032 | [-1.1973, -0.6755] | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_25bp | 4 | 3 | 0.1053 | 0.1647 | [0.1388, 0.1871] | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_1kb | 4 | 3 | 0.5706 | 0.5983 | [0.5899, 1.0569] | n/a | n/a | n/a | not run |
| H4K5ac | pearson_log1p_cpm_1kb | 4 | 3 | 0.6978 | 0.6358 | [0.4907, 0.6360] | n/a | n/a | n/a | not run |
| H4K5ac | zero_frac | 4 | 3 | 0.5525 | 0.5279 | [0.3661, 0.6615] | n/a | n/a | n/a | report |
| H4K5ac | q50_cpm | 4 | 3 | 0.0000 | 0.0000 | [0.0000, 0.3586] | n/a | n/a | n/a | report |
| H4K5ac | q90_cpm | 4 | 3 | 2.0815 | 1.9592 | [1.7179, 1.9890] | n/a | n/a | n/a | report |
| H4K5ac | q99_cpm | 4 | 3 | 6.8729 | 4.2276 | [3.6503, 9.8268] | n/a | n/a | n/a | report |
| H4K5ac | q999_cpm | 4 | 3 | 16.5057 | 9.3008 | [6.6679, 26.2035] | n/a | n/a | n/a | report |
| H4K8ac | acf_25bp | 12 | 4 | 0.7856 | 0.6450 | [0.6356, 0.7505] | 0.0997 | 0.177 | 0.646 | pass |
| H4K8ac | acf_100bp | 12 | 4 | 0.6254 | 0.4647 | [0.4077, 0.5568] | 0.1183 | 0.163 | 0.615 | pass |
| H4K8ac | acf_1kb | 12 | 4 | 0.3111 | 0.2121 | [0.1580, 0.2452] | 0.0747 | 0.125 | 0.524 | pass |
| H4K8ac | acf_10kb | 12 | 4 | 0.2083 | 0.1565 | [0.1143, 0.1633] | 0.0434 | 0.134 | 0.549 | pass |
| H4K8ac | acf_100kb | 12 | 4 | 0.1683 | 0.1179 | [0.0893, 0.1251] | 0.0403 | 0.096 | 0.439 | pass |
| H4K8ac | top1_share | 12 | 4 | 0.1785 | 0.1145 | [0.0725, 0.1568] | 0.0564 | 0.086 | 0.401 | pass |
| H4K8ac | gc_slope | 12 | 4 | 15.6826 | 18.9173 | [8.9152, 20.3868] | 3.5227 | 0.521 | 0.992 | pass |
| H4K8ac | map_slope | 12 | 4 | -0.5685 | -0.6656 | [-0.7427, -0.6037] | 0.0700 | 0.296 | 0.857 | pass |
| H4K8ac | w1_log1p_cpm_25bp | 12 | 4 | 0.0778 | 0.0892 | [0.0592, 0.1757] | 0.0261 | 0.392 | 0.942 | pass |
| H4K8ac | w1_log1p_cpm_1kb | 12 | 4 | 0.3599 | 0.2339 | [0.1724, 0.3920] | 0.1498 | 0.400 | 0.948 | pass |
| H4K8ac | pearson_log1p_cpm_1kb | 12 | 4 | 0.7674 | 0.7712 | [0.7636, 0.7729] | 0.0194 | 0.785 | 1.000 | pass |
| H4K8ac | zero_frac | 12 | 4 | 0.6917 | 0.6964 | [0.4748, 0.7318] | n/a | n/a | n/a | report |
| H4K8ac | q50_cpm | 12 | 4 | 0.0000 | 0.0000 | [0.0000, 0.5152] | n/a | n/a | n/a | report |
| H4K8ac | q90_cpm | 12 | 4 | 2.3520 | 2.7118 | [1.9457, 3.1108] | n/a | n/a | n/a | report |
| H4K8ac | q99_cpm | 12 | 4 | 8.3804 | 5.8403 | [3.8913, 6.8097] | n/a | n/a | n/a | report |
| H4K8ac | q999_cpm | 12 | 4 | 19.9569 | 11.1405 | [6.8674, 18.5434] | n/a | n/a | n/a | report |
| H4K91ac | acf_25bp | 6 | 4 | 0.6641 | 0.7376 | [0.5907, 0.8192] | 0.1301 | 0.562 | 0.995 | pass |
| H4K91ac | acf_100bp | 6 | 4 | 0.4214 | 0.4896 | [0.4674, 0.6075] | 0.1530 | 0.305 | 0.876 | pass |
| H4K91ac | acf_1kb | 6 | 4 | 0.1423 | 0.2298 | [0.1818, 0.4321] | 0.0851 | 0.490 | 0.995 | pass |
| H4K91ac | acf_10kb | 6 | 4 | 0.0981 | 0.1629 | [0.1327, 0.2790] | 0.0613 | 0.338 | 0.914 | pass |
| H4K91ac | acf_100kb | 6 | 4 | 0.0655 | 0.1197 | [0.0980, 0.1706] | 0.0418 | 0.314 | 0.876 | pass |
| H4K91ac | top1_share | 6 | 4 | 0.0903 | 0.1075 | [0.0818, 0.2481] | 0.0270 | 0.886 | 1.000 | pass |
| H4K91ac | gc_slope | 6 | 4 | 5.3685 | 13.1796 | [8.0188, 20.3930] | 4.9192 | 0.333 | 0.900 | pass |
| H4K91ac | map_slope | 6 | 4 | -0.6488 | -0.7458 | [-1.1728, -0.6870] | 0.2031 | 0.067 | 0.367 | pass |
| H4K91ac | w1_log1p_cpm_25bp | 6 | 4 | 0.1050 | 0.1396 | [0.0926, 0.1629] | 0.0243 | 0.381 | 0.948 | pass |
| H4K91ac | w1_log1p_cpm_1kb | 6 | 4 | 0.4497 | 0.4449 | [0.2813, 0.7979] | 0.1014 | 0.900 | 1.000 | pass |
| H4K91ac | pearson_log1p_cpm_1kb | 6 | 4 | 0.6999 | 0.7309 | [0.5394, 0.7466] | 0.0488 | 0.662 | 1.000 | pass |
| H4K91ac | zero_frac | 6 | 4 | 0.5743 | 0.6546 | [0.5274, 0.7479] | n/a | n/a | n/a | report |
| H4K91ac | q50_cpm | 6 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H4K91ac | q90_cpm | 6 | 4 | 2.1188 | 2.3466 | [2.1417, 2.3530] | n/a | n/a | n/a | report |
| H4K91ac | q99_cpm | 6 | 4 | 4.9262 | 6.1522 | [4.7915, 10.0310] | n/a | n/a | n/a | report |
| H4K91ac | q999_cpm | 6 | 4 | 8.7308 | 10.3773 | [7.4411, 29.8580] | n/a | n/a | n/a | report |
| chipseq-control | acf_25bp | 36 | 35 | 0.1345 | 0.1222 | [0.0495, 0.2719] | 0.0384 | 0.266 | 0.886 | pass |
| chipseq-control | acf_100bp | 36 | 35 | 0.0722 | 0.0693 | [0.0384, 0.1729] | 0.0199 | 0.813 | 1.000 | pass |
| chipseq-control | acf_1kb | 36 | 35 | 0.0110 | 0.0177 | [0.0134, 0.0566] | 0.0115 | 0.000 | 0.003 | fail |
| chipseq-control | acf_10kb | 36 | 35 | 0.0094 | 0.0148 | [0.0107, 0.0443] | 0.0086 | 0.000 | 0.003 | fail |
| chipseq-control | acf_100kb | 36 | 35 | 0.0043 | 0.0088 | [0.0048, 0.0329] | 0.0072 | 0.000 | 0.003 | fail |
| chipseq-control | top1_share | 36 | 35 | 0.1150 | 0.1027 | [0.0819, 0.1434] | 0.0087 | 0.178 | 0.745 | pass |
| chipseq-control | gc_slope | 36 | 35 | 0.3178 | 0.2936 | [-2.9082, 7.9934] | 1.3275 | 0.079 | 0.446 | pass |
| chipseq-control | map_slope | 36 | 35 | -0.6413 | -0.7288 | [-0.9996, -0.4859] | 0.0933 | 0.003 | 0.023 | fail |
| chipseq-control | w1_log1p_cpm_25bp | 36 | 35 | 0.1103 | 0.1002 | [0.0854, 0.1505] | 0.0128 | 0.270 | 0.890 | pass |
| chipseq-control | w1_log1p_cpm_1kb | 36 | 35 | 0.1327 | 0.1635 | [0.1261, 0.2691] | 0.0377 | 0.180 | 0.752 | pass |
| chipseq-control | pearson_log1p_cpm_1kb | 36 | 35 | 0.4750 | 0.5545 | [0.4535, 0.6051] | 0.0698 | 0.000 | 0.003 | fail |
| chipseq-control | zero_frac | 36 | 35 | 0.8269 | 0.7991 | [0.7384, 0.8648] | n/a | n/a | n/a | report |
| chipseq-control | q50_cpm | 36 | 35 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| chipseq-control | q90_cpm | 36 | 35 | 3.6291 | 3.1617 | [2.3522, 4.8861] | n/a | n/a | n/a | report |
| chipseq-control | q99_cpm | 36 | 35 | 7.1829 | 6.2033 | [4.7906, 9.6368] | n/a | n/a | n/a | report |
| chipseq-control | q999_cpm | 36 | 35 | 10.2215 | 9.3050 | [7.0566, 13.3494] | n/a | n/a | n/a | report |

| assay | syn peak log SD | real peak log SD | syn background log SD | real background log SD |
|---|---|---|---|---|
| ATAC-seq | 0.532 | 0.429 | 0.301 | 0.142 |
| DNase-seq | 0.552 | 0.325 | 0.701 | 0.208 |
| H2AFZ | 0.420 | 0.337 | 0.451 | 0.202 |
| H2AK5ac | 0.198 | 0.376 | 0.192 | 0.439 |
| H2AK9ac | n/a | n/a | n/a | n/a |
| H2BK12ac | 0.555 | 0.356 | 0.843 | 0.407 |
| H2BK15ac | n/a | n/a | n/a | n/a |
| H2BK20ac | n/a | n/a | n/a | n/a |
| H2BK5ac | 0.362 | 0.502 | 0.245 | 0.330 |
| H3K14ac | 0.609 | 0.193 | 1.003 | 0.244 |
| H3K18ac | 0.557 | 0.437 | 0.865 | 0.437 |
| H3K23ac | 0.472 | 0.241 | 0.334 | 0.140 |
| H3K23me2 | n/a | n/a | n/a | n/a |
| H3K27ac | 0.560 | 0.549 | 0.714 | 0.543 |
| H3K27me3 | 0.564 | 0.450 | 0.673 | 0.432 |
| H3K36me3 | 0.511 | 0.445 | 0.911 | 0.473 |
| H3K4ac | 0.466 | 0.523 | 0.363 | 0.396 |
| H3K4me1 | 0.595 | 0.546 | 1.043 | 0.522 |
| H3K4me3 | 0.738 | 0.695 | 0.994 | 0.626 |
| H3K56ac | 0.494 | 0.513 | 0.512 | 0.262 |
| H3K79me1 | 0.131 | 0.268 | 0.262 | 0.358 |
| H3K79me2 | 0.474 | 0.615 | 0.126 | 0.614 |
| H3K9ac | 0.516 | 0.584 | 0.734 | 0.376 |
| H3K9me1 | n/a | n/a | n/a | n/a |
| H3K9me2 | n/a | n/a | n/a | n/a |
| H3K9me3 | 0.449 | 0.361 | 0.319 | 0.183 |
| H3T11ph | n/a | n/a | n/a | n/a |
| H4K12ac | n/a | n/a | n/a | n/a |
| H4K5ac | 0.229 | 0.734 | 0.420 | 0.643 |
| H4K8ac | 0.298 | 0.302 | 0.581 | 0.263 |
| H4K91ac | 0.509 | 0.550 | 0.769 | 0.405 |
| chipseq-control | 0.074 | 0.168 | 0.047 | 0.117 |

| cell (assay, run type, read length, lab, platform) | support | syn | gated share | checked by nearest settings |
|---|---|---|---|---|
| ATAC-seq, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | in | 2 | 1.000 | exact |
| DNase-seq, paired-ended, 76, John Stamatoyannopoulos, UW, OBI:0002049 | extrapolation | 13 | 1.000 | nearest settings |
| H3K27ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 18 | 1.000 | nearest settings |
| H3K27me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 18 | 1.000 | nearest settings |
| H3K36me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 18 | 1.000 | nearest settings |
| H3K4me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 18 | 1.000 | nearest settings |
| H3K4me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 18 | 1.000 | nearest settings |
| H3K9me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 18 | 1.000 | nearest settings |
| H2AFZ, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H2AK5ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H2AK9ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
| H2BK120ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2BK12ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
| H2BK15ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
| H2BK20ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H2BK5ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K14ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H3K18ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H3K23ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H3K23me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H3K4ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K56ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 5 | 1.000 | nearest settings |
| H3K79me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K79me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H3K9ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 4 | 1.000 | nearest settings |
| H3K9me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3T11ph, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 4 | 1.000 | nearest settings |
| H4K12ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H4K20me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H4K5ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H4K8ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 6 | 1.000 | nearest settings |
| H4K91ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
| chipseq-control, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | in | 18 | 1.000 | exact |
| ATAC-seq, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| ATAC-seq, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002001 | extrapolation | 1 | 1.000 | nearest settings |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0000703,OBI:0002128 | in | 5 | 1.000 | exact |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0002000 | in | 5 | 1.000 | exact |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0002001 | in | 3 | 1.000 | exact |
| H2AFZ, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H2AK5ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H2AK5ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H2AK9ac, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H2AK9ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H2AK9ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H2BK12ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 2 | 1.000 | exact |
| H2BK12ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H2BK15ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 2 | 1.000 | exact |
| H2BK15ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H2BK20ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H2BK20ac, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H2BK5ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K14ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 2 | 1.000 | exact |
| H3K18ac, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K18ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K23ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K23ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K23me2, single-ended, 36.0, Bradley Bernstein, Broad, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K23me2, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K27ac, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H3K27ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 6 | 1.000 | exact |
| H3K27ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 3 | 1.000 | exact |
| H3K27ac, single-ended, 30.0, Bing Ren, UCSD, OBI:0002001 | in | 2 | 1.000 | exact |
| H3K27ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 6 | 1.000 | exact |
| H3K27me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 6 | 1.000 | exact |
| H3K27me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 2 | 1.000 | exact |
| H3K27me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 4 | 1.000 | exact |
| H3K27me3, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K27me3, single-ended, 36.0, Bradley Bernstein, Broad, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K27me3, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H3K27me3, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 2 | 1.000 | exact |
| H3K36me3, single-ended, 36.0, Bradley Bernstein, Broad, OBI:0000703 | in | 3 | 1.000 | exact |
| H3K36me3, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 2 | 1.000 | nearest settings |
| H3K36me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 3 | 1.000 | exact |
| H3K36me3, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H3K36me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 4 | 1.000 | exact |
| H3K36me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K36me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 4 | 1.000 | exact |
| H3K4ac, single-ended, 30.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K4me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 5 | 1.000 | exact |
| H3K4me1, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 3 | 1.000 | exact |
| H3K4me1, single-ended, 36.0, Bradley Bernstein, Broad, OBI:0000703 | in | 2 | 1.000 | exact |
| H3K4me1, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 2 | 1.000 | nearest settings |
| H3K4me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 3 | 1.000 | exact |
| H3K4me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 1 | 1.000 | exact |
| H3K4me1, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 2 | 1.000 | exact |
| H3K4me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 7 | 1.000 | exact |
| H3K4me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 6 | 1.000 | exact |
| H3K4me3, single-ended, 30.0, Bing Ren, UCSD, OBI:0002001 | in | 2 | 1.000 | exact |
| H3K4me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K4me3, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 2 | 1.000 | exact |
| H3K56ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 3 | 1.000 | exact |
| H3K56ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K56ac, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H3K79me1, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H3K79me2, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 2 | 1.000 | exact |
| H3K9ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K9me1, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me1, single-ended, 36.0, Bradley Bernstein, Broad, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K9me1, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K9me1, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K9me2, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K9me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 4 | 1.000 | exact |
| H3K9me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 2 | 1.000 | exact |
| H3K9me3, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 2 | 1.000 | exact |
| H3K9me3, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 3 | 1.000 | nearest settings |
| H3K9me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 2 | 1.000 | exact |
| H3K9me3, single-ended, 36.0, Bradley Bernstein, Broad, OBI:0000703 | in | 2 | 1.000 | exact |
| H3K9me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 2 | 1.000 | exact |
| H3K9me3, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3T11ph, single-ended, 30.0, Bing Ren, UCSD, OBI:0002001 | in | 2 | 1.000 | exact |
| H3T11ph, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 2 | 1.000 | exact |
| H4K12ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H4K5ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H4K5ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H4K8ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H4K8ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 2 | 1.000 | exact |
| H4K8ac, single-ended, 30.0, Bing Ren, UCSD, OBI:0002001 | in | 2 | 1.000 | exact |
| H4K8ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H4K91ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H4K91ac, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H4K91ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| chipseq-control, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 6 | 1.000 | exact |
| chipseq-control, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 6 | 1.000 | exact |
| chipseq-control, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 1 | 1.000 | exact |
| chipseq-control, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 4 | 1.000 | exact |
| chipseq-control, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |

Effects: depth0.50 fail, depth0.25 fail, depth0.125 fail, nodedup fail, mapq0 fail, readlen fail, runtype not testable.
Gate detail: failing assays ['DNase-seq', 'H3K36me3', 'H3K4me1', 'H3K4me3', 'H3K9me3', 'chipseq-control']; missing high-weight none; short cells 0; failed components ['depth', 'dedup', 'mapq', 'readlen']; untested components none; unwired none.
Nearest settings (D27): 0.482 of tracks gated against real tracks at the nearest settings (39 cells; relaxed axes {'depth': 2, 'read length': 175, 'run type': 173}).

Ungated share: 0.000 (42 extrapolation cells)
Calibration: calibrated (qc2 calibrated, count model calibrated, effects calibrated)
Assays passing: 2 of 8 high-weight; 6 of 32 all
Gate: fail
