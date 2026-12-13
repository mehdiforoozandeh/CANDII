# QC v2 (set-level rule)

Synthetic `/project/compbio-lab/mfa76/t412/synth/v6_r3_s6/tables/synth` against real `/project/compbio-lab/mfa76/t412/data/tables/eic_v1_3_2_c3` (uniform layer, fold of 15 experiments excluded), chromosomes chr21, seed 0, calibration `/project/compbio-lab/mfa76/t412/code_v6_C24r3/tools/t412/fits/qc2_calibration.json` (alpha 0.1). Per assay, the set of synthetic tracks is compared with the set of real training tracks, both thinned to the set depth; a statistic fails when its min-p adjusted p <= alpha.

| assay | high-weight | syn | gated | real | set log2 depth | validity | marginals | correlation | count model | pass |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | no | 4 | 4 | 3 | 25.25 | pass | not run | not run | fail | fail |
| DNase-seq | yes | 26 | 26 | 16 | 23.25 | pass | fail | pass | pass | fail |
| H2AFZ | no | 2 | 2 | 5 | 23.50 | pass | not run | not run | pass | fail |
| H2AK5ac | no | 4 | 4 | 4 | 24.50 | pass | pass | pass | pass | pass |
| H2AK9ac | no | 6 | 6 | 1 | 24.25 | pass | not run | not run | fail | fail |
| H2BK12ac | no | 6 | 6 | 4 | 24.50 | pass | pass | pass | pass | pass |
| H2BK15ac | no | 6 | 6 | 2 | 23.50 | pass | not run | not run | fail | fail |
| H2BK20ac | no | 4 | 4 | 2 | 24.25 | pass | not run | not run | pass | fail |
| H2BK5ac | no | 2 | 2 | 4 | 22.00 | pass | not run | not run | pass | fail |
| H3K14ac | no | 4 | 4 | 4 | 24.75 | pass | pass | pass | pass | pass |
| H3K18ac | no | 4 | 4 | 5 | 24.00 | pass | fail | pass | fail | fail |
| H3K23ac | no | 4 | 4 | 3 | 22.25 | pass | not run | not run | pass | fail |
| H3K23me2 | no | 4 | 4 | 2 | 22.50 | pass | not run | not run | fail | fail |
| H3K27ac | yes | 36 | 36 | 17 | 22.50 | pass | pass | pass | pass | pass |
| H3K27me3 | yes | 36 | 36 | 10 | 23.25 | pass | pass | pass | pass | pass |
| H3K36me3 | yes | 36 | 36 | 15 | 21.75 | pass | fail | pass | pass | fail |
| H3K4ac | no | 2 | 2 | 5 | 23.25 | pass | not run | not run | pass | fail |
| H3K4me1 | yes | 36 | 36 | 13 | 22.75 | pass | fail | pass | pass | fail |
| H3K4me3 | yes | 36 | 36 | 23 | 22.00 | pass | pass | pass | pass | pass |
| H3K56ac | no | 10 | 10 | 3 | 22.50 | pass | pass | pass | pass | pass |
| H3K79me1 | no | 2 | 2 | 4 | 24.25 | pass | not run | not run | pass | fail |
| H3K79me2 | no | 4 | 4 | 5 | 24.75 | pass | pass | pass | pass | pass |
| H3K9ac | no | 2 | 2 | 6 | 23.75 | pass | not run | not run | pass | fail |
| H3K9me1 | no | 8 | 8 | 2 | 23.50 | pass | not run | not run | fail | fail |
| H3K9me2 | no | 2 | 2 | 1 | 23.75 | pass | not run | not run | fail | fail |
| H3K9me3 | yes | 36 | 36 | 13 | 23.50 | pass | fail | pass | pass | fail |
| H3T11ph | no | 8 | 8 | 1 | 23.00 | pass | not run | not run | pass | fail |
| H4K12ac | no | 2 | 2 | 1 | 24.75 | pass | not run | not run | fail | fail |
| H4K5ac | no | 4 | 4 | 3 | 23.50 | pass | not run | not run | pass | fail |
| H4K8ac | no | 12 | 12 | 5 | 23.25 | pass | pass | pass | fail | fail |
| H4K91ac | no | 6 | 6 | 4 | 23.75 | pass | pass | pass | pass | pass |
| chipseq-control | yes | 36 | 36 | 35 | 21.75 | pass | fail | fail | fail | fail |

| assay | statistic | n syn | n real | syn median | real median | real 5-95 % | set distance | p | adjusted p | status |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | acf_25bp | 4 | 3 | 0.8845 | 0.6965 | [0.6729, 0.7018] | n/a | n/a | n/a | not run |
| ATAC-seq | acf_100bp | 4 | 3 | 0.6626 | 0.5433 | [0.4969, 0.5933] | n/a | n/a | n/a | not run |
| ATAC-seq | acf_1kb | 4 | 3 | 0.2837 | 0.2640 | [0.1844, 0.2964] | n/a | n/a | n/a | not run |
| ATAC-seq | acf_10kb | 4 | 3 | 0.1055 | 0.1336 | [0.0908, 0.1433] | n/a | n/a | n/a | not run |
| ATAC-seq | acf_100kb | 4 | 3 | 0.0700 | 0.0925 | [0.0486, 0.1026] | n/a | n/a | n/a | not run |
| ATAC-seq | top1_share | 4 | 3 | 0.1513 | 0.1113 | [0.0694, 0.1895] | n/a | n/a | n/a | not run |
| ATAC-seq | gc_slope | 4 | 3 | 5.3408 | 4.2299 | [3.1928, 4.9812] | n/a | n/a | n/a | not run |
| ATAC-seq | map_slope | 4 | 3 | -0.1896 | 0.0169 | [-0.0533, 0.0673] | n/a | n/a | n/a | not run |
| ATAC-seq | w1_log1p_cpm_25bp | 4 | 3 | 0.1237 | 0.0659 | [0.0489, 0.0684] | n/a | n/a | n/a | not run |
| ATAC-seq | w1_log1p_cpm_1kb | 4 | 3 | 0.4228 | 0.1808 | [0.1319, 0.1941] | n/a | n/a | n/a | not run |
| ATAC-seq | pearson_log1p_cpm_1kb | 4 | 3 | 0.6984 | 0.7747 | [0.7605, 0.7877] | n/a | n/a | n/a | not run |
| ATAC-seq | zero_frac | 4 | 3 | 0.4182 | 0.2545 | [0.2274, 0.2899] | n/a | n/a | n/a | report |
| ATAC-seq | q50_cpm | 4 | 3 | 0.2064 | 0.3541 | [0.3514, 0.6601] | n/a | n/a | n/a | report |
| ATAC-seq | q90_cpm | 4 | 3 | 1.7451 | 1.4164 | [1.4055, 1.7034] | n/a | n/a | n/a | report |
| ATAC-seq | q99_cpm | 4 | 3 | 5.5892 | 4.2493 | [3.2360, 5.4804] | n/a | n/a | n/a | report |
| ATAC-seq | q999_cpm | 4 | 3 | 18.3388 | 14.1644 | [7.6634, 26.3780] | n/a | n/a | n/a | report |
| DNase-seq | acf_25bp | 26 | 16 | 0.4394 | 0.4402 | [0.2919, 0.5827] | 0.1205 | 0.083 | 0.274 | pass |
| DNase-seq | acf_100bp | 26 | 16 | 0.3693 | 0.3747 | [0.2430, 0.4897] | 0.1189 | 0.073 | 0.247 | pass |
| DNase-seq | acf_1kb | 26 | 16 | 0.1672 | 0.1265 | [0.0722, 0.2461] | 0.0549 | 0.116 | 0.371 | pass |
| DNase-seq | acf_10kb | 26 | 16 | 0.0777 | 0.0536 | [0.0321, 0.1421] | 0.0148 | 0.500 | 0.944 | pass |
| DNase-seq | acf_100kb | 26 | 16 | 0.0565 | 0.0335 | [0.0192, 0.0983] | 0.0152 | 0.260 | 0.682 | pass |
| DNase-seq | top1_share | 26 | 16 | 0.1633 | 0.2127 | [0.1156, 0.3275] | 0.0563 | 0.051 | 0.182 | pass |
| DNase-seq | gc_slope | 26 | 16 | 5.3587 | 3.7800 | [1.0346, 5.9019] | 2.0718 | 0.058 | 0.202 | pass |
| DNase-seq | map_slope | 26 | 16 | -0.7744 | -0.7421 | [-0.8851, -0.5524] | 0.0419 | 0.282 | 0.713 | pass |
| DNase-seq | w1_log1p_cpm_25bp | 26 | 16 | 0.0674 | 0.0581 | [0.0368, 0.1078] | 0.0105 | 0.310 | 0.754 | pass |
| DNase-seq | w1_log1p_cpm_1kb | 26 | 16 | 0.3559 | 0.2254 | [0.1642, 0.3224] | 0.2739 | 0.005 | 0.025 | fail |
| DNase-seq | pearson_log1p_cpm_1kb | 26 | 16 | 0.6305 | 0.6119 | [0.5505, 0.6710] | 0.0304 | 0.160 | 0.485 | pass |
| DNase-seq | zero_frac | 26 | 16 | 0.6917 | 0.6817 | [0.6468, 0.7645] | n/a | n/a | n/a | report |
| DNase-seq | q50_cpm | 26 | 16 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| DNase-seq | q90_cpm | 26 | 16 | 1.5454 | 1.4250 | [1.3441, 2.0219] | n/a | n/a | n/a | report |
| DNase-seq | q99_cpm | 26 | 16 | 6.3466 | 6.9484 | [5.5951, 9.7930] | n/a | n/a | n/a | report |
| DNase-seq | q999_cpm | 26 | 16 | 19.0362 | 29.9402 | [12.8709, 51.0930] | n/a | n/a | n/a | report |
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
| H2AK5ac | acf_25bp | 4 | 4 | 0.7929 | 0.7785 | [0.6328, 0.8759] | 0.0332 | 1.000 | 1.000 | pass |
| H2AK5ac | acf_100bp | 4 | 4 | 0.4949 | 0.6474 | [0.4996, 0.6824] | 0.1238 | 0.314 | 0.900 | pass |
| H2AK5ac | acf_1kb | 4 | 4 | 0.1682 | 0.3624 | [0.3093, 0.4909] | 0.2098 | 0.029 | 0.214 | pass |
| H2AK5ac | acf_10kb | 4 | 4 | 0.1257 | 0.2737 | [0.2448, 0.3739] | 0.1631 | 0.029 | 0.214 | pass |
| H2AK5ac | acf_100kb | 4 | 4 | 0.0865 | 0.2043 | [0.1700, 0.2551] | 0.1193 | 0.029 | 0.214 | pass |
| H2AK5ac | top1_share | 4 | 4 | 0.0740 | 0.1037 | [0.0668, 0.1845] | 0.0401 | 0.257 | 0.871 | pass |
| H2AK5ac | gc_slope | 4 | 4 | 5.4735 | 11.3308 | [9.2104, 18.6663] | 7.2711 | 0.029 | 0.214 | pass |
| H2AK5ac | map_slope | 4 | 4 | -0.6480 | -0.8121 | [-1.0904, -0.6118] | 0.1546 | 0.486 | 0.986 | pass |
| H2AK5ac | w1_log1p_cpm_25bp | 4 | 4 | 0.1129 | 0.1151 | [0.0920, 0.1287] | 0.0088 | 0.971 | 1.000 | pass |
| H2AK5ac | w1_log1p_cpm_1kb | 4 | 4 | 0.3380 | 0.3836 | [0.3646, 0.8480] | 0.1667 | 0.929 | 1.000 | pass |
| H2AK5ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.6959 | 0.8021 | [0.6724, 0.8159] | 0.0743 | 0.200 | 0.786 | pass |
| H2AK5ac | zero_frac | 4 | 4 | 0.4410 | 0.5634 | [0.3988, 0.6675] | n/a | n/a | n/a | report |
| H2AK5ac | q50_cpm | 4 | 4 | 0.5349 | 0.0000 | [0.0000, 0.3341] | n/a | n/a | n/a | report |
| H2AK5ac | q90_cpm | 4 | 4 | 2.1395 | 2.1007 | [1.9739, 2.1793] | n/a | n/a | n/a | report |
| H2AK5ac | q99_cpm | 4 | 4 | 4.2791 | 5.5763 | [4.1028, 8.3212] | n/a | n/a | n/a | report |
| H2AK5ac | q999_cpm | 4 | 4 | 6.9548 | 10.4268 | [5.9834, 20.3477] | n/a | n/a | n/a | report |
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
| H2BK12ac | acf_25bp | 6 | 4 | 0.7820 | 0.8116 | [0.7674, 0.8841] | 0.0806 | 0.481 | 0.986 | pass |
| H2BK12ac | acf_100bp | 6 | 4 | 0.5685 | 0.6077 | [0.4825, 0.6301] | 0.0792 | 0.571 | 0.990 | pass |
| H2BK12ac | acf_1kb | 6 | 4 | 0.2390 | 0.3097 | [0.2198, 0.3585] | 0.0669 | 0.476 | 0.986 | pass |
| H2BK12ac | acf_10kb | 6 | 4 | 0.1727 | 0.2151 | [0.1634, 0.2680] | 0.0398 | 0.581 | 0.990 | pass |
| H2BK12ac | acf_100kb | 6 | 4 | 0.1245 | 0.1466 | [0.1196, 0.1898] | 0.0276 | 0.676 | 0.995 | pass |
| H2BK12ac | top1_share | 6 | 4 | 0.0939 | 0.1081 | [0.0752, 0.1537] | 0.0225 | 0.695 | 0.995 | pass |
| H2BK12ac | gc_slope | 6 | 4 | 8.9245 | 16.3289 | [9.2889, 21.2386] | 5.4410 | 0.281 | 0.838 | pass |
| H2BK12ac | map_slope | 6 | 4 | -0.6717 | -0.8045 | [-0.8245, -0.7573] | 0.1082 | 0.076 | 0.310 | pass |
| H2BK12ac | w1_log1p_cpm_25bp | 6 | 4 | 0.1052 | 0.1060 | [0.0924, 0.1312] | 0.0134 | 0.933 | 1.000 | pass |
| H2BK12ac | w1_log1p_cpm_1kb | 6 | 4 | 0.4645 | 0.4904 | [0.4784, 0.5400] | 0.0970 | 0.843 | 1.000 | pass |
| H2BK12ac | pearson_log1p_cpm_1kb | 6 | 4 | 0.7619 | 0.7663 | [0.7471, 0.7812] | 0.0188 | 0.719 | 1.000 | pass |
| H2BK12ac | zero_frac | 6 | 4 | 0.4754 | 0.5668 | [0.4432, 0.6431] | n/a | n/a | n/a | report |
| H2BK12ac | q50_cpm | 6 | 4 | 0.4301 | 0.0000 | [0.0000, 0.4329] | n/a | n/a | n/a | report |
| H2BK12ac | q90_cpm | 6 | 4 | 2.1104 | 2.1580 | [2.0471, 2.2909] | n/a | n/a | n/a | report |
| H2BK12ac | q99_cpm | 6 | 4 | 5.0347 | 5.7959 | [4.4508, 7.5808] | n/a | n/a | n/a | report |
| H2BK12ac | q999_cpm | 6 | 4 | 9.1822 | 11.1782 | [6.7908, 16.5726] | n/a | n/a | n/a | report |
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
| H2BK5ac | acf_25bp | 2 | 4 | 0.4733 | 0.3445 | [0.2010, 0.4257] | n/a | n/a | n/a | not run |
| H2BK5ac | acf_100bp | 2 | 4 | 0.2266 | 0.2968 | [0.1186, 0.3673] | n/a | n/a | n/a | not run |
| H2BK5ac | acf_1kb | 2 | 4 | 0.0133 | 0.1309 | [0.0470, 0.2448] | n/a | n/a | n/a | not run |
| H2BK5ac | acf_10kb | 2 | 4 | 0.0089 | 0.0933 | [0.0293, 0.1238] | n/a | n/a | n/a | not run |
| H2BK5ac | acf_100kb | 2 | 4 | 0.0071 | 0.0578 | [0.0190, 0.0933] | n/a | n/a | n/a | not run |
| H2BK5ac | top1_share | 2 | 4 | 0.1368 | 0.1302 | [0.1024, 0.2521] | n/a | n/a | n/a | not run |
| H2BK5ac | gc_slope | 2 | 4 | 0.7585 | 6.6414 | [4.0454, 10.5625] | n/a | n/a | n/a | not run |
| H2BK5ac | map_slope | 2 | 4 | -0.7240 | -0.7377 | [-0.7620, -0.5595] | n/a | n/a | n/a | not run |
| H2BK5ac | w1_log1p_cpm_25bp | 2 | 4 | 0.1079 | 0.1426 | [0.1316, 0.1794] | n/a | n/a | n/a | not run |
| H2BK5ac | w1_log1p_cpm_1kb | 2 | 4 | 0.4388 | 0.3727 | [0.2373, 0.5969] | n/a | n/a | n/a | not run |
| H2BK5ac | pearson_log1p_cpm_1kb | 2 | 4 | 0.3160 | 0.5224 | [0.4392, 0.5481] | n/a | n/a | n/a | not run |
| H2BK5ac | zero_frac | 2 | 4 | 0.8503 | 0.8170 | [0.7328, 0.8695] | n/a | n/a | n/a | report |
| H2BK5ac | q50_cpm | 2 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H2BK5ac | q90_cpm | 2 | 4 | 4.4446 | 3.1374 | [1.9526, 4.0964] | n/a | n/a | n/a | report |
| H2BK5ac | q99_cpm | 2 | 4 | 8.8892 | 8.0888 | [5.8578, 10.5952] | n/a | n/a | n/a | report |
| H2BK5ac | q999_cpm | 2 | 4 | 13.3338 | 11.4805 | [9.3715, 29.9079] | n/a | n/a | n/a | report |
| H3K14ac | acf_25bp | 4 | 4 | 0.8964 | 0.8474 | [0.8303, 0.9038] | 0.0801 | 0.486 | 1.000 | pass |
| H3K14ac | acf_100bp | 4 | 4 | 0.7207 | 0.6339 | [0.6034, 0.6760] | 0.1718 | 0.171 | 0.686 | pass |
| H3K14ac | acf_1kb | 4 | 4 | 0.3860 | 0.3356 | [0.2841, 0.4596] | 0.0738 | 0.771 | 1.000 | pass |
| H3K14ac | acf_10kb | 4 | 4 | 0.2588 | 0.2384 | [0.1957, 0.3429] | 0.0488 | 0.771 | 1.000 | pass |
| H3K14ac | acf_100kb | 4 | 4 | 0.2052 | 0.1866 | [0.1515, 0.2506] | 0.0358 | 0.771 | 1.000 | pass |
| H3K14ac | top1_share | 4 | 4 | 0.1254 | 0.1257 | [0.0938, 0.1552] | 0.0107 | 1.000 | 1.000 | pass |
| H3K14ac | gc_slope | 4 | 4 | 13.3015 | 15.9545 | [7.8515, 22.1685] | 3.3429 | 0.657 | 1.000 | pass |
| H3K14ac | map_slope | 4 | 4 | -0.6884 | -0.8602 | [-0.9854, -0.7881] | 0.1902 | 0.200 | 0.800 | pass |
| H3K14ac | w1_log1p_cpm_25bp | 4 | 4 | 0.0691 | 0.0554 | [0.0460, 0.0931] | 0.0114 | 0.871 | 1.000 | pass |
| H3K14ac | w1_log1p_cpm_1kb | 4 | 4 | 0.1265 | 0.2187 | [0.1900, 0.3258] | 0.1633 | 0.500 | 1.000 | pass |
| H3K14ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.8228 | 0.7789 | [0.6128, 0.8083] | 0.0445 | 0.629 | 1.000 | pass |
| H3K14ac | zero_frac | 4 | 4 | 0.4973 | 0.5820 | [0.4863, 0.5989] | n/a | n/a | n/a | report |
| H3K14ac | q50_cpm | 4 | 4 | 0.1597 | 0.0000 | [0.0000, 0.4689] | n/a | n/a | n/a | report |
| H3K14ac | q90_cpm | 4 | 4 | 1.9227 | 2.1871 | [1.9849, 2.4306] | n/a | n/a | n/a | report |
| H3K14ac | q99_cpm | 4 | 4 | 6.1526 | 6.3393 | [4.6772, 7.6143] | n/a | n/a | n/a | report |
| H3K14ac | q999_cpm | 4 | 4 | 13.2911 | 13.1450 | [9.6380, 16.6601] | n/a | n/a | n/a | report |
| H3K18ac | acf_25bp | 4 | 5 | 0.9228 | 0.6896 | [0.6263, 0.8182] | 0.2138 | 0.016 | 0.087 | fail |
| H3K18ac | acf_100bp | 4 | 5 | 0.7737 | 0.4616 | [0.3730, 0.6945] | 0.2498 | 0.056 | 0.294 | pass |
| H3K18ac | acf_1kb | 4 | 5 | 0.4351 | 0.2335 | [0.1840, 0.5073] | 0.1477 | 0.294 | 0.905 | pass |
| H3K18ac | acf_10kb | 4 | 5 | 0.2529 | 0.1674 | [0.1150, 0.3231] | 0.0670 | 0.571 | 1.000 | pass |
| H3K18ac | acf_100kb | 4 | 5 | 0.1848 | 0.1313 | [0.0750, 0.2020] | 0.0460 | 0.556 | 1.000 | pass |
| H3K18ac | top1_share | 4 | 5 | 0.1677 | 0.1024 | [0.0980, 0.2346] | 0.0516 | 0.349 | 0.937 | pass |
| H3K18ac | gc_slope | 4 | 5 | 14.0357 | 11.2232 | [6.8312, 20.4766] | 3.6443 | 0.857 | 1.000 | pass |
| H3K18ac | map_slope | 4 | 5 | -0.6589 | -0.8959 | [-1.0297, -0.7635] | 0.2257 | 0.095 | 0.437 | pass |
| H3K18ac | w1_log1p_cpm_25bp | 4 | 5 | 0.0905 | 0.0729 | [0.0552, 0.1292] | 0.0227 | 0.198 | 0.754 | pass |
| H3K18ac | w1_log1p_cpm_1kb | 4 | 5 | 0.5889 | 0.3706 | [0.2734, 0.9616] | 0.2138 | 0.405 | 0.952 | pass |
| H3K18ac | pearson_log1p_cpm_1kb | 4 | 5 | 0.7346 | 0.6989 | [0.4766, 0.7721] | 0.0712 | 0.897 | 1.000 | pass |
| H3K18ac | zero_frac | 4 | 5 | 0.5587 | 0.6525 | [0.6069, 0.7332] | n/a | n/a | n/a | report |
| H3K18ac | q50_cpm | 4 | 5 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K18ac | q90_cpm | 4 | 5 | 2.0091 | 2.1387 | [1.8739, 2.6564] | n/a | n/a | n/a | report |
| H3K18ac | q99_cpm | 4 | 5 | 7.4950 | 5.6142 | [5.1709, 10.2538] | n/a | n/a | n/a | report |
| H3K18ac | q999_cpm | 4 | 5 | 18.1934 | 10.2540 | [9.7203, 26.3623] | n/a | n/a | n/a | report |
| H3K23ac | acf_25bp | 4 | 3 | 0.5088 | 0.3737 | [0.3534, 0.3747] | n/a | n/a | n/a | not run |
| H3K23ac | acf_100bp | 4 | 3 | 0.3659 | 0.2782 | [0.2181, 0.2882] | n/a | n/a | n/a | not run |
| H3K23ac | acf_1kb | 4 | 3 | 0.0812 | 0.1324 | [0.1053, 0.1917] | n/a | n/a | n/a | not run |
| H3K23ac | acf_10kb | 4 | 3 | 0.0597 | 0.0977 | [0.0801, 0.1341] | n/a | n/a | n/a | not run |
| H3K23ac | acf_100kb | 4 | 3 | 0.0465 | 0.0808 | [0.0653, 0.0935] | n/a | n/a | n/a | not run |
| H3K23ac | top1_share | 4 | 3 | 0.1142 | 0.1522 | [0.1195, 0.1880] | n/a | n/a | n/a | not run |
| H3K23ac | gc_slope | 4 | 3 | 6.9804 | 15.1546 | [7.3124, 20.2974] | n/a | n/a | n/a | not run |
| H3K23ac | map_slope | 4 | 3 | -0.5607 | -0.7444 | [-1.1230, -0.5839] | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_25bp | 4 | 3 | 0.1474 | 0.0750 | [0.0748, 0.1307] | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_1kb | 4 | 3 | 0.4986 | 0.3727 | [0.2691, 0.3813] | n/a | n/a | n/a | not run |
| H3K23ac | pearson_log1p_cpm_1kb | 4 | 3 | 0.5696 | 0.6296 | [0.5063, 0.6435] | n/a | n/a | n/a | not run |
| H3K23ac | zero_frac | 4 | 3 | 0.7396 | 0.8529 | [0.7866, 0.8547] | n/a | n/a | n/a | report |
| H3K23ac | q50_cpm | 4 | 3 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K23ac | q90_cpm | 4 | 3 | 2.0619 | 3.6565 | [2.5479, 3.8449] | n/a | n/a | n/a | report |
| H3K23ac | q99_cpm | 4 | 3 | 6.7691 | 7.7316 | [7.3200, 10.6458] | n/a | n/a | n/a | report |
| H3K23ac | q999_cpm | 4 | 3 | 9.9706 | 15.4631 | [10.2755, 18.0008] | n/a | n/a | n/a | report |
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
| H3K27ac | acf_25bp | 36 | 17 | 0.4450 | 0.3721 | [0.1911, 0.6416] | 0.0875 | 0.143 | 0.577 | pass |
| H3K27ac | acf_100bp | 36 | 17 | 0.2781 | 0.3040 | [0.1646, 0.6021] | 0.0412 | 0.852 | 1.000 | pass |
| H3K27ac | acf_1kb | 36 | 17 | 0.1403 | 0.1391 | [0.0755, 0.4216] | 0.0328 | 0.805 | 1.000 | pass |
| H3K27ac | acf_10kb | 36 | 17 | 0.0590 | 0.0691 | [0.0374, 0.1642] | 0.0118 | 0.739 | 1.000 | pass |
| H3K27ac | acf_100kb | 36 | 17 | 0.0386 | 0.0485 | [0.0195, 0.0833] | 0.0067 | 0.863 | 1.000 | pass |
| H3K27ac | top1_share | 36 | 17 | 0.1838 | 0.1920 | [0.0923, 0.4931] | 0.0403 | 0.380 | 0.928 | pass |
| H3K27ac | gc_slope | 36 | 17 | 5.6195 | 5.4064 | [0.1553, 10.3434] | 1.4351 | 0.164 | 0.626 | pass |
| H3K27ac | map_slope | 36 | 17 | -0.6890 | -0.6929 | [-0.9479, -0.5193] | 0.0362 | 0.636 | 0.997 | pass |
| H3K27ac | w1_log1p_cpm_25bp | 36 | 17 | 0.1107 | 0.1264 | [0.0982, 0.1716] | 0.0093 | 0.715 | 1.000 | pass |
| H3K27ac | w1_log1p_cpm_1kb | 36 | 17 | 0.3604 | 0.4056 | [0.2948, 1.0774] | 0.1517 | 0.162 | 0.619 | pass |
| H3K27ac | pearson_log1p_cpm_1kb | 36 | 17 | 0.4777 | 0.4669 | [0.3794, 0.5335] | 0.0160 | 0.470 | 0.965 | pass |
| H3K27ac | zero_frac | 36 | 17 | 0.7973 | 0.7464 | [0.6423, 0.8728] | n/a | n/a | n/a | report |
| H3K27ac | q50_cpm | 36 | 17 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K27ac | q90_cpm | 36 | 17 | 2.4386 | 1.8343 | [1.4315, 2.9341] | n/a | n/a | n/a | report |
| H3K27ac | q99_cpm | 36 | 17 | 8.1691 | 7.3357 | [4.2831, 11.8951] | n/a | n/a | n/a | report |
| H3K27ac | q999_cpm | 36 | 17 | 22.6497 | 24.7453 | [9.7065, 70.3605] | n/a | n/a | n/a | report |
| H3K27me3 | acf_25bp | 36 | 10 | 0.5313 | 0.4124 | [0.2857, 0.6969] | 0.1277 | 0.106 | 0.416 | pass |
| H3K27me3 | acf_100bp | 36 | 10 | 0.3810 | 0.2922 | [0.1773, 0.6133] | 0.1227 | 0.150 | 0.533 | pass |
| H3K27me3 | acf_1kb | 36 | 10 | 0.1485 | 0.1554 | [0.0696, 0.4251] | 0.0536 | 0.580 | 0.983 | pass |
| H3K27me3 | acf_10kb | 36 | 10 | 0.1127 | 0.1034 | [0.0501, 0.3260] | 0.0248 | 0.882 | 1.000 | pass |
| H3K27me3 | acf_100kb | 36 | 10 | 0.0786 | 0.0670 | [0.0275, 0.2067] | 0.0147 | 0.920 | 1.000 | pass |
| H3K27me3 | top1_share | 36 | 10 | 0.0863 | 0.1024 | [0.0708, 0.1917] | 0.0152 | 0.703 | 0.998 | pass |
| H3K27me3 | gc_slope | 36 | 10 | 5.6829 | 7.6012 | [1.0470, 12.1864] | 1.5997 | 0.485 | 0.953 | pass |
| H3K27me3 | map_slope | 36 | 10 | -0.6483 | -0.7436 | [-1.0047, -0.5778] | 0.0871 | 0.051 | 0.230 | pass |
| H3K27me3 | w1_log1p_cpm_25bp | 36 | 10 | 0.1130 | 0.0913 | [0.0743, 0.1848] | 0.0150 | 0.382 | 0.892 | pass |
| H3K27me3 | w1_log1p_cpm_1kb | 36 | 10 | 0.2542 | 0.1615 | [0.1265, 0.8525] | 0.1292 | 0.424 | 0.923 | pass |
| H3K27me3 | pearson_log1p_cpm_1kb | 36 | 10 | 0.6035 | 0.5831 | [0.5136, 0.6854] | 0.0261 | 0.460 | 0.942 | pass |
| H3K27me3 | zero_frac | 36 | 10 | 0.6234 | 0.6865 | [0.5046, 0.7435] | n/a | n/a | n/a | report |
| H3K27me3 | q50_cpm | 36 | 10 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K27me3 | q90_cpm | 36 | 10 | 2.2393 | 2.0592 | [1.5451, 2.9551] | n/a | n/a | n/a | report |
| H3K27me3 | q99_cpm | 36 | 10 | 5.1686 | 5.5682 | [4.2825, 8.6561] | n/a | n/a | n/a | report |
| H3K27me3 | q999_cpm | 36 | 10 | 7.9565 | 10.8817 | [6.8450, 24.9748] | n/a | n/a | n/a | report |
| H3K36me3 | acf_25bp | 36 | 15 | 0.4002 | 0.2894 | [0.1219, 0.4649] | 0.1328 | 0.029 | 0.153 | pass |
| H3K36me3 | acf_100bp | 36 | 15 | 0.2757 | 0.2122 | [0.0940, 0.4117] | 0.1128 | 0.087 | 0.391 | pass |
| H3K36me3 | acf_1kb | 36 | 15 | 0.1522 | 0.1268 | [0.0439, 0.3336] | 0.0873 | 0.136 | 0.552 | pass |
| H3K36me3 | acf_10kb | 36 | 15 | 0.1151 | 0.0944 | [0.0346, 0.2547] | 0.0578 | 0.188 | 0.688 | pass |
| H3K36me3 | acf_100kb | 36 | 15 | 0.0666 | 0.0493 | [0.0173, 0.1115] | 0.0316 | 0.098 | 0.428 | pass |
| H3K36me3 | top1_share | 36 | 15 | 0.1700 | 0.1695 | [0.0994, 0.2361] | 0.0106 | 0.817 | 1.000 | pass |
| H3K36me3 | gc_slope | 36 | 15 | 6.4759 | 6.8865 | [-0.6153, 10.5785] | 1.6921 | 0.101 | 0.437 | pass |
| H3K36me3 | map_slope | 36 | 15 | -0.6547 | -0.7632 | [-0.9678, -0.5927] | 0.1089 | 0.002 | 0.015 | fail |
| H3K36me3 | w1_log1p_cpm_25bp | 36 | 15 | 0.0886 | 0.0750 | [0.0560, 0.1613] | 0.0086 | 0.745 | 1.000 | pass |
| H3K36me3 | w1_log1p_cpm_1kb | 36 | 15 | 0.3651 | 0.3413 | [0.2766, 0.7351] | 0.1786 | 0.098 | 0.428 | pass |
| H3K36me3 | pearson_log1p_cpm_1kb | 36 | 15 | 0.5139 | 0.4928 | [0.3828, 0.5422] | 0.0200 | 0.741 | 1.000 | pass |
| H3K36me3 | zero_frac | 36 | 15 | 0.8321 | 0.8552 | [0.7663, 0.8977] | n/a | n/a | n/a | report |
| H3K36me3 | q50_cpm | 36 | 15 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K36me3 | q90_cpm | 36 | 15 | 3.1567 | 3.8238 | [2.5981, 5.7941] | n/a | n/a | n/a | report |
| H3K36me3 | q99_cpm | 36 | 15 | 9.1425 | 9.1459 | [5.1963, 13.2155] | n/a | n/a | n/a | report |
| H3K36me3 | q999_cpm | 36 | 15 | 16.8569 | 16.4054 | [9.6834, 24.2487] | n/a | n/a | n/a | report |
| H3K4ac | acf_25bp | 2 | 5 | 0.6409 | 0.5706 | [0.4155, 0.6797] | n/a | n/a | n/a | not run |
| H3K4ac | acf_100bp | 2 | 5 | 0.2538 | 0.4244 | [0.3202, 0.5484] | n/a | n/a | n/a | not run |
| H3K4ac | acf_1kb | 2 | 5 | 0.1213 | 0.2103 | [0.1320, 0.4026] | n/a | n/a | n/a | not run |
| H3K4ac | acf_10kb | 2 | 5 | 0.0829 | 0.1591 | [0.0986, 0.2584] | n/a | n/a | n/a | not run |
| H3K4ac | acf_100kb | 2 | 5 | 0.0585 | 0.1086 | [0.0758, 0.1601] | n/a | n/a | n/a | not run |
| H3K4ac | top1_share | 2 | 5 | 0.1104 | 0.1203 | [0.0717, 0.2340] | n/a | n/a | n/a | not run |
| H3K4ac | gc_slope | 2 | 5 | 6.8829 | 10.7055 | [8.2816, 17.2181] | n/a | n/a | n/a | not run |
| H3K4ac | map_slope | 2 | 5 | -0.7997 | -0.7962 | [-1.0188, -0.6249] | n/a | n/a | n/a | not run |
| H3K4ac | w1_log1p_cpm_25bp | 2 | 5 | 0.1098 | 0.1402 | [0.1064, 0.1739] | n/a | n/a | n/a | not run |
| H3K4ac | w1_log1p_cpm_1kb | 2 | 5 | 0.2824 | 0.4283 | [0.3731, 0.8654] | n/a | n/a | n/a | not run |
| H3K4ac | pearson_log1p_cpm_1kb | 2 | 5 | 0.6248 | 0.7473 | [0.5647, 0.7593] | n/a | n/a | n/a | not run |
| H3K4ac | zero_frac | 2 | 5 | 0.7095 | 0.7172 | [0.5292, 0.7907] | n/a | n/a | n/a | report |
| H3K4ac | q50_cpm | 2 | 5 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4ac | q90_cpm | 2 | 5 | 2.3835 | 2.4066 | [1.6704, 3.1107] | n/a | n/a | n/a | report |
| H3K4ac | q99_cpm | 2 | 5 | 6.5130 | 6.4240 | [4.2910, 11.0480] | n/a | n/a | n/a | report |
| H3K4ac | q999_cpm | 2 | 5 | 10.1717 | 12.8480 | [6.4869, 25.7816] | n/a | n/a | n/a | report |
| H3K4me1 | acf_25bp | 36 | 13 | 0.5661 | 0.4807 | [0.1777, 0.6709] | 0.1167 | 0.164 | 0.582 | pass |
| H3K4me1 | acf_100bp | 36 | 13 | 0.4097 | 0.3455 | [0.1470, 0.6242] | 0.1023 | 0.270 | 0.789 | pass |
| H3K4me1 | acf_1kb | 36 | 13 | 0.2204 | 0.1974 | [0.0695, 0.4307] | 0.0969 | 0.159 | 0.571 | pass |
| H3K4me1 | acf_10kb | 36 | 13 | 0.1181 | 0.1009 | [0.0430, 0.2309] | 0.0394 | 0.256 | 0.772 | pass |
| H3K4me1 | acf_100kb | 36 | 13 | 0.0744 | 0.0617 | [0.0183, 0.1558] | 0.0266 | 0.273 | 0.790 | pass |
| H3K4me1 | top1_share | 36 | 13 | 0.1266 | 0.1581 | [0.0677, 0.3260] | 0.0411 | 0.063 | 0.274 | pass |
| H3K4me1 | gc_slope | 36 | 13 | 4.5353 | 4.9162 | [-1.0913, 12.5298] | 0.8734 | 0.860 | 1.000 | pass |
| H3K4me1 | map_slope | 36 | 13 | -0.6264 | -0.7626 | [-0.9797, -0.4951] | 0.1263 | 0.002 | 0.012 | fail |
| H3K4me1 | w1_log1p_cpm_25bp | 36 | 13 | 0.0972 | 0.0926 | [0.0707, 0.2163] | 0.0125 | 0.491 | 0.969 | pass |
| H3K4me1 | w1_log1p_cpm_1kb | 36 | 13 | 0.6103 | 0.4530 | [0.3816, 0.8062] | 0.2002 | 0.174 | 0.608 | pass |
| H3K4me1 | pearson_log1p_cpm_1kb | 36 | 13 | 0.5235 | 0.4499 | [0.4024, 0.5086] | 0.0538 | 0.088 | 0.367 | pass |
| H3K4me1 | zero_frac | 36 | 13 | 0.7207 | 0.7747 | [0.5997, 0.8206] | n/a | n/a | n/a | report |
| H3K4me1 | q50_cpm | 36 | 13 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me1 | q90_cpm | 36 | 13 | 2.1635 | 2.0726 | [1.3587, 2.6793] | n/a | n/a | n/a | report |
| H3K4me1 | q99_cpm | 36 | 13 | 7.5944 | 7.6284 | [4.0207, 14.1034] | n/a | n/a | n/a | report |
| H3K4me1 | q999_cpm | 36 | 13 | 12.2731 | 15.2568 | [6.1618, 37.4806] | n/a | n/a | n/a | report |
| H3K4me3 | acf_25bp | 36 | 23 | 0.4784 | 0.3503 | [0.1576, 0.6216] | 0.1307 | 0.033 | 0.174 | pass |
| H3K4me3 | acf_100bp | 36 | 23 | 0.3639 | 0.2742 | [0.1172, 0.5551] | 0.1039 | 0.111 | 0.463 | pass |
| H3K4me3 | acf_1kb | 36 | 23 | 0.1989 | 0.1377 | [0.0305, 0.3204] | 0.0749 | 0.074 | 0.341 | pass |
| H3K4me3 | acf_10kb | 36 | 23 | 0.0230 | 0.0212 | [0.0120, 0.0448] | 0.0028 | 0.381 | 0.916 | pass |
| H3K4me3 | acf_100kb | 36 | 23 | 0.0234 | 0.0187 | [0.0056, 0.0374] | 0.0039 | 0.246 | 0.770 | pass |
| H3K4me3 | top1_share | 36 | 23 | 0.4671 | 0.3364 | [0.1073, 0.7617] | 0.0838 | 0.250 | 0.776 | pass |
| H3K4me3 | gc_slope | 36 | 23 | 8.5942 | 6.7197 | [0.1475, 12.3057] | 2.4981 | 0.026 | 0.142 | pass |
| H3K4me3 | map_slope | 36 | 23 | -0.5483 | -0.6131 | [-0.8002, -0.4020] | 0.0446 | 0.278 | 0.814 | pass |
| H3K4me3 | w1_log1p_cpm_25bp | 36 | 23 | 0.1201 | 0.1392 | [0.0956, 0.1789] | 0.0169 | 0.114 | 0.468 | pass |
| H3K4me3 | w1_log1p_cpm_1kb | 36 | 23 | 0.6267 | 0.6033 | [0.4313, 1.3391] | 0.2570 | 0.046 | 0.223 | pass |
| H3K4me3 | pearson_log1p_cpm_1kb | 36 | 23 | 0.3588 | 0.3794 | [0.3015, 0.4519] | 0.0091 | 0.916 | 1.000 | pass |
| H3K4me3 | zero_frac | 36 | 23 | 0.8816 | 0.8608 | [0.7483, 0.9517] | n/a | n/a | n/a | report |
| H3K4me3 | q50_cpm | 36 | 23 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me3 | q90_cpm | 36 | 23 | 2.6857 | 2.4866 | [0.0000, 4.3217] | n/a | n/a | n/a | report |
| H3K4me3 | q99_cpm | 36 | 23 | 8.0360 | 7.5279 | [4.8573, 9.2076] | n/a | n/a | n/a | report |
| H3K4me3 | q999_cpm | 36 | 23 | 83.6217 | 49.7783 | [10.6474, 145.7105] | n/a | n/a | n/a | report |
| H3K56ac | acf_25bp | 10 | 3 | 0.4144 | 0.4201 | [0.2789, 0.5134] | 0.0743 | 0.881 | 1.000 | pass |
| H3K56ac | acf_100bp | 10 | 3 | 0.2708 | 0.3279 | [0.1757, 0.3636] | 0.0668 | 0.958 | 1.000 | pass |
| H3K56ac | acf_1kb | 10 | 3 | 0.0736 | 0.1336 | [0.0514, 0.1678] | 0.0421 | 0.580 | 1.000 | pass |
| H3K56ac | acf_10kb | 10 | 3 | 0.0382 | 0.0874 | [0.0338, 0.0995] | 0.0289 | 0.273 | 0.909 | pass |
| H3K56ac | acf_100kb | 10 | 3 | 0.0265 | 0.0570 | [0.0231, 0.0744] | 0.0191 | 0.451 | 0.993 | pass |
| H3K56ac | top1_share | 10 | 3 | 0.1387 | 0.1066 | [0.0833, 0.1984] | 0.0336 | 0.259 | 0.888 | pass |
| H3K56ac | gc_slope | 10 | 3 | 5.5909 | 5.4177 | [4.1212, 7.0244] | 2.1020 | 0.650 | 1.000 | pass |
| H3K56ac | map_slope | 10 | 3 | -0.6514 | -0.7217 | [-1.1658, -0.5722] | 0.1743 | 0.210 | 0.839 | pass |
| H3K56ac | w1_log1p_cpm_25bp | 10 | 3 | 0.1161 | 0.1596 | [0.1398, 0.1855] | 0.0383 | 0.430 | 0.990 | pass |
| H3K56ac | w1_log1p_cpm_1kb | 10 | 3 | 0.3122 | 0.3889 | [0.3160, 0.4771] | 0.1074 | 0.434 | 0.990 | pass |
| H3K56ac | pearson_log1p_cpm_1kb | 10 | 3 | 0.6008 | 0.5818 | [0.5126, 0.5948] | 0.0396 | 0.976 | 1.000 | pass |
| H3K56ac | zero_frac | 10 | 3 | 0.8069 | 0.7549 | [0.6362, 0.8136] | n/a | n/a | n/a | report |
| H3K56ac | q50_cpm | 10 | 3 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K56ac | q90_cpm | 10 | 3 | 2.7978 | 2.5307 | [2.3893, 2.7694] | n/a | n/a | n/a | report |
| H3K56ac | q99_cpm | 10 | 3 | 8.1082 | 5.0614 | [4.7787, 8.0550] | n/a | n/a | n/a | report |
| H3K56ac | q999_cpm | 10 | 3 | 13.9891 | 9.4945 | [7.7823, 23.5962] | n/a | n/a | n/a | report |
| H3K79me1 | acf_25bp | 2 | 4 | 0.5915 | 0.8350 | [0.7832, 0.8842] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100bp | 2 | 4 | 0.4242 | 0.6488 | [0.5654, 0.7580] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_1kb | 2 | 4 | 0.1985 | 0.3404 | [0.2606, 0.5457] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_10kb | 2 | 4 | 0.1523 | 0.2499 | [0.2100, 0.4652] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100kb | 2 | 4 | 0.0994 | 0.1620 | [0.1349, 0.2624] | n/a | n/a | n/a | not run |
| H3K79me1 | top1_share | 2 | 4 | 0.0871 | 0.1011 | [0.0700, 0.1661] | n/a | n/a | n/a | not run |
| H3K79me1 | gc_slope | 2 | 4 | 6.6787 | 7.2045 | [6.4880, 16.3737] | n/a | n/a | n/a | not run |
| H3K79me1 | map_slope | 2 | 4 | -0.7274 | -0.8228 | [-0.9151, -0.6588] | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_25bp | 2 | 4 | 0.1185 | 0.1446 | [0.1265, 0.1635] | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_1kb | 2 | 4 | 0.4993 | 0.5900 | [0.5698, 0.7004] | n/a | n/a | n/a | not run |
| H3K79me1 | pearson_log1p_cpm_1kb | 2 | 4 | 0.6520 | 0.6654 | [0.6125, 0.6834] | n/a | n/a | n/a | not run |
| H3K79me1 | zero_frac | 2 | 4 | 0.5296 | 0.5209 | [0.3918, 0.6354] | n/a | n/a | n/a | report |
| H3K79me1 | q50_cpm | 2 | 4 | 0.3227 | 0.2487 | [0.0000, 0.6193] | n/a | n/a | n/a | report |
| H3K79me1 | q90_cpm | 2 | 4 | 1.9263 | 1.9218 | [1.7159, 1.9797] | n/a | n/a | n/a | report |
| H3K79me1 | q99_cpm | 2 | 4 | 4.9671 | 5.7648 | [4.0554, 7.4814] | n/a | n/a | n/a | report |
| H3K79me1 | q999_cpm | 2 | 4 | 8.0078 | 9.2877 | [6.5540, 18.8619] | n/a | n/a | n/a | report |
| H3K79me2 | acf_25bp | 4 | 5 | 0.7650 | 0.8747 | [0.7738, 0.9300] | 0.0911 | 0.254 | 0.786 | pass |
| H3K79me2 | acf_100bp | 4 | 5 | 0.5766 | 0.7081 | [0.6513, 0.8332] | 0.1526 | 0.127 | 0.524 | pass |
| H3K79me2 | acf_1kb | 4 | 5 | 0.2038 | 0.4770 | [0.3259, 0.7170] | 0.2422 | 0.127 | 0.524 | pass |
| H3K79me2 | acf_10kb | 4 | 5 | 0.1508 | 0.3184 | [0.2379, 0.5537] | 0.1854 | 0.127 | 0.524 | pass |
| H3K79me2 | acf_100kb | 4 | 5 | 0.0530 | 0.1723 | [0.0978, 0.2234] | 0.0893 | 0.063 | 0.286 | pass |
| H3K79me2 | top1_share | 4 | 5 | 0.0627 | 0.1704 | [0.0766, 0.2829] | 0.0856 | 0.183 | 0.667 | pass |
| H3K79me2 | gc_slope | 4 | 5 | 1.3163 | 5.0390 | [-0.5405, 16.1790] | 5.5482 | 0.222 | 0.730 | pass |
| H3K79me2 | map_slope | 4 | 5 | -0.6512 | -0.7661 | [-0.9347, -0.5934] | 0.1135 | 0.214 | 0.730 | pass |
| H3K79me2 | w1_log1p_cpm_25bp | 4 | 5 | 0.1568 | 0.1661 | [0.1390, 0.1874] | 0.0135 | 0.968 | 1.000 | pass |
| H3K79me2 | w1_log1p_cpm_1kb | 4 | 5 | 0.6580 | 0.7034 | [0.5556, 0.7637] | 0.0685 | 0.905 | 1.000 | pass |
| H3K79me2 | pearson_log1p_cpm_1kb | 4 | 5 | 0.5478 | 0.5729 | [0.4581, 0.6216] | 0.0368 | 0.889 | 1.000 | pass |
| H3K79me2 | zero_frac | 4 | 5 | 0.3040 | 0.5305 | [0.2422, 0.6175] | n/a | n/a | n/a | report |
| H3K79me2 | q50_cpm | 4 | 5 | 0.4269 | 0.0000 | [0.0000, 0.5723] | n/a | n/a | n/a | report |
| H3K79me2 | q90_cpm | 4 | 5 | 1.7075 | 1.5532 | [1.1156, 2.0944] | n/a | n/a | n/a | report |
| H3K79me2 | q99_cpm | 4 | 5 | 3.1886 | 6.0240 | [3.8281, 13.4613] | n/a | n/a | n/a | report |
| H3K79me2 | q999_cpm | 4 | 5 | 6.3815 | 20.7075 | [7.6562, 29.8387] | n/a | n/a | n/a | report |
| H3K9ac | acf_25bp | 2 | 6 | 0.6977 | 0.6881 | [0.4139, 0.7695] | n/a | n/a | n/a | not run |
| H3K9ac | acf_100bp | 2 | 6 | 0.5476 | 0.4952 | [0.2680, 0.6840] | n/a | n/a | n/a | not run |
| H3K9ac | acf_1kb | 2 | 6 | 0.3156 | 0.1979 | [0.1172, 0.4424] | n/a | n/a | n/a | not run |
| H3K9ac | acf_10kb | 2 | 6 | 0.1408 | 0.0799 | [0.0559, 0.2531] | n/a | n/a | n/a | not run |
| H3K9ac | acf_100kb | 2 | 6 | 0.1183 | 0.0638 | [0.0392, 0.2026] | n/a | n/a | n/a | not run |
| H3K9ac | top1_share | 2 | 6 | 0.2715 | 0.1803 | [0.0927, 0.4016] | n/a | n/a | n/a | not run |
| H3K9ac | gc_slope | 2 | 6 | 10.4059 | 6.4181 | [4.7218, 10.7229] | n/a | n/a | n/a | not run |
| H3K9ac | map_slope | 2 | 6 | -0.7349 | -0.6855 | [-0.8518, -0.5082] | n/a | n/a | n/a | not run |
| H3K9ac | w1_log1p_cpm_25bp | 2 | 6 | 0.1052 | 0.0873 | [0.0819, 0.1281] | n/a | n/a | n/a | not run |
| H3K9ac | w1_log1p_cpm_1kb | 2 | 6 | 0.4883 | 0.4326 | [0.3665, 0.6132] | n/a | n/a | n/a | not run |
| H3K9ac | pearson_log1p_cpm_1kb | 2 | 6 | 0.6377 | 0.5767 | [0.5057, 0.6391] | n/a | n/a | n/a | not run |
| H3K9ac | zero_frac | 2 | 6 | 0.7217 | 0.6425 | [0.5720, 0.6705] | n/a | n/a | n/a | report |
| H3K9ac | q50_cpm | 2 | 6 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K9ac | q90_cpm | 2 | 6 | 2.2600 | 2.0358 | [1.4148, 2.6625] | n/a | n/a | n/a | report |
| H3K9ac | q99_cpm | 2 | 6 | 7.9101 | 6.5231 | [4.3062, 9.0771] | n/a | n/a | n/a | report |
| H3K9ac | q999_cpm | 2 | 6 | 40.1916 | 26.5346 | [10.1369, 56.6780] | n/a | n/a | n/a | report |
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
| H3K9me3 | acf_25bp | 36 | 13 | 0.5250 | 0.4632 | [0.2782, 0.8032] | 0.0586 | 0.464 | 0.980 | pass |
| H3K9me3 | acf_100bp | 36 | 13 | 0.3490 | 0.3213 | [0.1680, 0.6578] | 0.0389 | 0.771 | 1.000 | pass |
| H3K9me3 | acf_1kb | 36 | 13 | 0.0771 | 0.1454 | [0.0754, 0.2689] | 0.0651 | 0.078 | 0.407 | pass |
| H3K9me3 | acf_10kb | 36 | 13 | 0.0437 | 0.0879 | [0.0499, 0.1474] | 0.0306 | 0.016 | 0.109 | pass |
| H3K9me3 | acf_100kb | 36 | 13 | 0.0208 | 0.0567 | [0.0268, 0.0864] | 0.0238 | 0.003 | 0.022 | fail |
| H3K9me3 | top1_share | 36 | 13 | 0.0753 | 0.0851 | [0.0486, 0.1167] | 0.0079 | 0.671 | 0.999 | pass |
| H3K9me3 | gc_slope | 36 | 13 | -0.2378 | 0.2026 | [-3.2491, 10.0121] | 2.7430 | 0.006 | 0.042 | fail |
| H3K9me3 | map_slope | 36 | 13 | -0.5754 | -0.5203 | [-0.7751, -0.3348] | 0.0438 | 0.466 | 0.980 | pass |
| H3K9me3 | w1_log1p_cpm_25bp | 36 | 13 | 0.1233 | 0.1337 | [0.1135, 0.1686] | 0.0115 | 0.434 | 0.971 | pass |
| H3K9me3 | w1_log1p_cpm_1kb | 36 | 13 | 0.2175 | 0.1944 | [0.1664, 0.2959] | 0.1008 | 0.359 | 0.935 | pass |
| H3K9me3 | pearson_log1p_cpm_1kb | 36 | 13 | 0.4974 | 0.4997 | [0.3676, 0.5609] | 0.0157 | 0.954 | 1.000 | pass |
| H3K9me3 | zero_frac | 36 | 13 | 0.5905 | 0.5568 | [0.3646, 0.6746] | n/a | n/a | n/a | report |
| H3K9me3 | q50_cpm | 36 | 13 | 0.0000 | 0.0000 | [0.0000, 0.7212] | n/a | n/a | n/a | report |
| H3K9me3 | q90_cpm | 36 | 13 | 2.3619 | 2.0921 | [1.6739, 2.8737] | n/a | n/a | n/a | report |
| H3K9me3 | q99_cpm | 36 | 13 | 4.2034 | 4.6375 | [3.0038, 5.9249] | n/a | n/a | n/a | report |
| H3K9me3 | q999_cpm | 36 | 13 | 6.5235 | 7.7372 | [4.5031, 12.9273] | n/a | n/a | n/a | report |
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
| H4K5ac | acf_25bp | 4 | 3 | 0.6880 | 0.5645 | [0.4253, 0.7198] | n/a | n/a | n/a | not run |
| H4K5ac | acf_100bp | 4 | 3 | 0.3859 | 0.4717 | [0.2411, 0.6058] | n/a | n/a | n/a | not run |
| H4K5ac | acf_1kb | 4 | 3 | 0.1440 | 0.1659 | [0.1175, 0.4294] | n/a | n/a | n/a | not run |
| H4K5ac | acf_10kb | 4 | 3 | 0.0883 | 0.1233 | [0.0708, 0.2705] | n/a | n/a | n/a | not run |
| H4K5ac | acf_100kb | 4 | 3 | 0.0592 | 0.0951 | [0.0477, 0.1720] | n/a | n/a | n/a | not run |
| H4K5ac | top1_share | 4 | 3 | 0.1032 | 0.1043 | [0.0769, 0.2339] | n/a | n/a | n/a | not run |
| H4K5ac | gc_slope | 4 | 3 | 5.2994 | 8.0622 | [5.6743, 8.1841] | n/a | n/a | n/a | not run |
| H4K5ac | map_slope | 4 | 3 | -0.6980 | -0.9030 | [-1.1629, -0.6688] | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_25bp | 4 | 3 | 0.1318 | 0.1642 | [0.1457, 0.1814] | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_1kb | 4 | 3 | 0.1208 | 0.5952 | [0.5935, 1.0676] | n/a | n/a | n/a | not run |
| H4K5ac | pearson_log1p_cpm_1kb | 4 | 3 | 0.6709 | 0.6112 | [0.4730, 0.6143] | n/a | n/a | n/a | not run |
| H4K5ac | zero_frac | 4 | 3 | 0.6244 | 0.6965 | [0.5314, 0.7645] | n/a | n/a | n/a | report |
| H4K5ac | q50_cpm | 4 | 3 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H4K5ac | q90_cpm | 4 | 3 | 2.3899 | 2.3918 | [1.7604, 2.5926] | n/a | n/a | n/a | report |
| H4K5ac | q99_cpm | 4 | 3 | 5.5564 | 5.0707 | [4.0948, 9.9209] | n/a | n/a | n/a | report |
| H4K5ac | q999_cpm | 4 | 3 | 10.4830 | 10.1414 | [7.4720, 26.9021] | n/a | n/a | n/a | report |
| H4K8ac | acf_25bp | 12 | 5 | 0.7130 | 0.5968 | [0.5789, 0.8280] | 0.1051 | 0.379 | 0.933 | pass |
| H4K8ac | acf_100bp | 12 | 5 | 0.5602 | 0.4490 | [0.3718, 0.5171] | 0.1248 | 0.231 | 0.759 | pass |
| H4K8ac | acf_1kb | 12 | 5 | 0.2836 | 0.1955 | [0.1459, 0.2313] | 0.0785 | 0.148 | 0.575 | pass |
| H4K8ac | acf_10kb | 12 | 5 | 0.1921 | 0.1467 | [0.1042, 0.1611] | 0.0464 | 0.184 | 0.663 | pass |
| H4K8ac | acf_100kb | 12 | 5 | 0.1547 | 0.1094 | [0.0821, 0.1301] | 0.0405 | 0.153 | 0.587 | pass |
| H4K8ac | top1_share | 12 | 5 | 0.1731 | 0.1391 | [0.0773, 0.1611] | 0.0485 | 0.047 | 0.220 | pass |
| H4K8ac | gc_slope | 12 | 5 | 15.0410 | 18.3448 | [8.9693, 20.2260] | 3.5133 | 0.428 | 0.960 | pass |
| H4K8ac | map_slope | 12 | 5 | -0.6040 | -0.7092 | [-0.7574, -0.6144] | 0.0834 | 0.184 | 0.662 | pass |
| H4K8ac | w1_log1p_cpm_25bp | 12 | 5 | 0.0830 | 0.0650 | [0.0480, 0.1776] | 0.0323 | 0.089 | 0.378 | pass |
| H4K8ac | w1_log1p_cpm_1kb | 12 | 5 | 0.3707 | 0.2837 | [0.2612, 0.4613] | 0.0681 | 0.846 | 1.000 | pass |
| H4K8ac | pearson_log1p_cpm_1kb | 12 | 5 | 0.7683 | 0.7577 | [0.6893, 0.7622] | 0.0249 | 0.693 | 1.000 | pass |
| H4K8ac | zero_frac | 12 | 5 | 0.7139 | 0.7447 | [0.5285, 0.7631] | n/a | n/a | n/a | report |
| H4K8ac | q50_cpm | 12 | 5 | 0.0000 | 0.0000 | [0.0000, 0.5766] | n/a | n/a | n/a | report |
| H4K8ac | q90_cpm | 12 | 5 | 2.2535 | 2.1621 | [1.6890, 3.3171] | n/a | n/a | n/a | report |
| H4K8ac | q99_cpm | 12 | 5 | 7.9931 | 6.5602 | [4.7283, 8.2145] | n/a | n/a | n/a | report |
| H4K8ac | q999_cpm | 12 | 5 | 19.1176 | 13.4131 | [7.0925, 18.7603] | n/a | n/a | n/a | report |
| H4K91ac | acf_25bp | 6 | 4 | 0.7328 | 0.7376 | [0.5907, 0.8192] | 0.0633 | 0.648 | 1.000 | pass |
| H4K91ac | acf_100bp | 6 | 4 | 0.5419 | 0.4896 | [0.4674, 0.6075] | 0.1046 | 0.267 | 0.871 | pass |
| H4K91ac | acf_1kb | 6 | 4 | 0.2029 | 0.2298 | [0.1818, 0.4321] | 0.0502 | 0.714 | 1.000 | pass |
| H4K91ac | acf_10kb | 6 | 4 | 0.1357 | 0.1629 | [0.1327, 0.2790] | 0.0372 | 0.610 | 1.000 | pass |
| H4K91ac | acf_100kb | 6 | 4 | 0.0938 | 0.1197 | [0.0980, 0.1706] | 0.0189 | 0.729 | 1.000 | pass |
| H4K91ac | top1_share | 6 | 4 | 0.1153 | 0.1075 | [0.0818, 0.2481] | 0.0301 | 0.724 | 1.000 | pass |
| H4K91ac | gc_slope | 6 | 4 | 9.1459 | 13.1796 | [8.0188, 20.3930] | 2.7197 | 0.629 | 1.000 | pass |
| H4K91ac | map_slope | 6 | 4 | -0.7329 | -0.7458 | [-1.1728, -0.6870] | 0.1404 | 0.452 | 0.986 | pass |
| H4K91ac | w1_log1p_cpm_25bp | 6 | 4 | 0.0953 | 0.1396 | [0.0926, 0.1629] | 0.0314 | 0.195 | 0.724 | pass |
| H4K91ac | w1_log1p_cpm_1kb | 6 | 4 | 0.3525 | 0.4449 | [0.2813, 0.7979] | 0.1320 | 0.729 | 1.000 | pass |
| H4K91ac | pearson_log1p_cpm_1kb | 6 | 4 | 0.7325 | 0.7309 | [0.5394, 0.7466] | 0.0551 | 0.348 | 0.938 | pass |
| H4K91ac | zero_frac | 6 | 4 | 0.5961 | 0.6546 | [0.5274, 0.7479] | n/a | n/a | n/a | report |
| H4K91ac | q50_cpm | 6 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H4K91ac | q90_cpm | 6 | 4 | 2.3018 | 2.3466 | [2.1417, 2.3530] | n/a | n/a | n/a | report |
| H4K91ac | q99_cpm | 6 | 4 | 5.9799 | 6.1522 | [4.7915, 10.0310] | n/a | n/a | n/a | report |
| H4K91ac | q999_cpm | 6 | 4 | 11.9870 | 10.3773 | [7.4411, 29.8580] | n/a | n/a | n/a | report |
| chipseq-control | acf_25bp | 36 | 35 | 0.1345 | 0.1222 | [0.0495, 0.2719] | 0.0382 | 0.271 | 0.888 | pass |
| chipseq-control | acf_100bp | 36 | 35 | 0.0706 | 0.0693 | [0.0384, 0.1729] | 0.0200 | 0.800 | 1.000 | pass |
| chipseq-control | acf_1kb | 36 | 35 | 0.0110 | 0.0177 | [0.0134, 0.0566] | 0.0116 | 0.000 | 0.003 | fail |
| chipseq-control | acf_10kb | 36 | 35 | 0.0097 | 0.0148 | [0.0107, 0.0443] | 0.0088 | 0.000 | 0.003 | fail |
| chipseq-control | acf_100kb | 36 | 35 | 0.0044 | 0.0088 | [0.0048, 0.0329] | 0.0075 | 0.000 | 0.003 | fail |
| chipseq-control | top1_share | 36 | 35 | 0.1142 | 0.1027 | [0.0819, 0.1434] | 0.0086 | 0.183 | 0.759 | pass |
| chipseq-control | gc_slope | 36 | 35 | 0.3178 | 0.2936 | [-2.9082, 7.9934] | 1.3737 | 0.059 | 0.361 | pass |
| chipseq-control | map_slope | 36 | 35 | -0.6442 | -0.7288 | [-0.9996, -0.4859] | 0.0910 | 0.003 | 0.026 | fail |
| chipseq-control | w1_log1p_cpm_25bp | 36 | 35 | 0.1103 | 0.1002 | [0.0854, 0.1505] | 0.0128 | 0.273 | 0.889 | pass |
| chipseq-control | w1_log1p_cpm_1kb | 36 | 35 | 0.1319 | 0.1635 | [0.1261, 0.2691] | 0.0373 | 0.187 | 0.766 | pass |
| chipseq-control | pearson_log1p_cpm_1kb | 36 | 35 | 0.4762 | 0.5545 | [0.4535, 0.6051] | 0.0697 | 0.000 | 0.003 | fail |
| chipseq-control | zero_frac | 36 | 35 | 0.8261 | 0.7991 | [0.7384, 0.8648] | n/a | n/a | n/a | report |
| chipseq-control | q50_cpm | 36 | 35 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| chipseq-control | q90_cpm | 36 | 35 | 3.6207 | 3.1617 | [2.3522, 4.8861] | n/a | n/a | n/a | report |
| chipseq-control | q99_cpm | 36 | 35 | 7.1883 | 6.2033 | [4.7906, 9.6368] | n/a | n/a | n/a | report |
| chipseq-control | q999_cpm | 36 | 35 | 10.2215 | 9.3050 | [7.0566, 13.3494] | n/a | n/a | n/a | report |

| assay | syn peak log SD | real peak log SD | syn background log SD | real background log SD |
|---|---|---|---|---|
| ATAC-seq | 0.460 | 0.429 | 0.479 | 0.142 |
| DNase-seq | 0.581 | 0.325 | 0.770 | 0.209 |
| H2AFZ | 0.420 | 0.337 | 0.451 | 0.202 |
| H2AK5ac | 0.254 | 0.376 | 0.227 | 0.439 |
| H2AK9ac | n/a | n/a | n/a | n/a |
| H2BK12ac | 0.455 | 0.356 | 0.655 | 0.407 |
| H2BK15ac | n/a | n/a | n/a | n/a |
| H2BK20ac | n/a | n/a | n/a | n/a |
| H2BK5ac | 0.067 | 0.502 | 0.057 | 0.330 |
| H3K14ac | 0.489 | 0.192 | 0.638 | 0.245 |
| H3K18ac | 0.852 | 0.419 | 1.008 | 0.468 |
| H3K23ac | 0.599 | 0.241 | 0.802 | 0.140 |
| H3K23me2 | n/a | n/a | n/a | n/a |
| H3K27ac | 0.567 | 0.550 | 0.692 | 0.544 |
| H3K27me3 | 0.552 | 0.450 | 0.688 | 0.433 |
| H3K36me3 | 0.503 | 0.445 | 0.835 | 0.473 |
| H3K4ac | 0.443 | 0.523 | 0.411 | 0.397 |
| H3K4me1 | 0.659 | 0.546 | 1.244 | 0.523 |
| H3K4me3 | 0.611 | 0.695 | 0.906 | 0.627 |
| H3K56ac | 0.396 | 0.509 | 0.418 | 0.258 |
| H3K79me1 | 0.789 | 0.281 | 0.880 | 0.403 |
| H3K79me2 | 0.675 | 0.614 | 0.528 | 0.612 |
| H3K9ac | 0.019 | 0.584 | 0.010 | 0.376 |
| H3K9me1 | n/a | n/a | n/a | n/a |
| H3K9me2 | n/a | n/a | n/a | n/a |
| H3K9me3 | 0.468 | 0.362 | 0.352 | 0.183 |
| H3T11ph | n/a | n/a | n/a | n/a |
| H4K12ac | n/a | n/a | n/a | n/a |
| H4K5ac | 0.402 | 0.736 | 0.608 | 0.643 |
| H4K8ac | 0.300 | 0.287 | 0.622 | 0.301 |
| H4K91ac | 0.300 | 0.550 | 0.537 | 0.405 |
| chipseq-control | 0.073 | 0.168 | 0.047 | 0.117 |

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
| ATAC-seq, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | in | 1 | 1.000 | exact |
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
Gate detail: failing assays ['DNase-seq', 'H3K36me3', 'H3K4me1', 'H3K9me3', 'chipseq-control']; missing high-weight none; short cells 0; failed components ['depth', 'dedup', 'mapq', 'readlen']; untested components none; unwired none.
Nearest settings (D27): 0.479 of tracks gated against real tracks at the nearest settings (38 cells; relaxed axes {'depth': 1, 'read length': 175, 'run type': 173}).

Ungated share: 0.000 (41 extrapolation cells)
Calibration: calibrated (qc2 calibrated, count model calibrated, effects calibrated)
Assays passing: 3 of 8 high-weight; 9 of 32 all
Gate: fail
