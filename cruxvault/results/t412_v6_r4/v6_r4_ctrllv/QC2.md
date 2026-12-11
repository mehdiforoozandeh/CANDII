# QC v2 (set-level rule)

Synthetic `/project/compbio-lab/mfa76/t412/synth/v6_r4_ctrllv/tables/synth` against real `/project/compbio-lab/mfa76/t412/data/tables/eic_v1_3_2_c3` (uniform layer, fold of 15 experiments excluded), chromosomes chr21, seed 0, calibration `/project/compbio-lab/mfa76/t412/code_v6_C24r4/tools/t412/fits/qc2_calibration.json` (alpha 0.1). Per assay, the set of synthetic tracks is compared with the set of real training tracks, both thinned to the set depth; a statistic fails when its min-p adjusted p <= alpha.

| assay | high-weight | syn | gated | real | set log2 depth | validity | marginals | correlation | count model | pass |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | no | 4 | 4 | 4 | 24.75 | pass | pass | pass | fail | fail |
| DNase-seq | yes | 20 | 20 | 16 | 23.25 | pass | fail | pass | pass | fail |
| H2AFZ | no | 6 | 6 | 5 | 23.50 | pass | pass | pass | pass | pass |
| H2AK5ac | no | 4 | 4 | 4 | 24.50 | pass | pass | pass | pass | pass |
| H2AK9ac | no | 4 | 4 | 1 | 24.25 | pass | not run | not run | pass | fail |
| H2BK12ac | no | 6 | 6 | 4 | 23.00 | pass | pass | pass | fail | fail |
| H2BK15ac | no | 8 | 8 | 3 | 23.25 | pass | pass | fail | fail | fail |
| H2BK20ac | no | 6 | 6 | 2 | 23.75 | pass | not run | not run | pass | fail |
| H3K14ac | no | 2 | 2 | 4 | 24.75 | pass | not run | not run | fail | fail |
| H3K23ac | no | 2 | 2 | 2 | 24.50 | pass | not run | not run | fail | fail |
| H3K23me2 | no | 6 | 6 | 2 | 23.00 | pass | not run | not run | pass | fail |
| H3K27ac | yes | 36 | 36 | 17 | 23.00 | pass | pass | pass | pass | pass |
| H3K27me3 | yes | 36 | 36 | 10 | 22.75 | pass | pass | pass | pass | pass |
| H3K36me3 | yes | 36 | 36 | 15 | 23.25 | pass | fail | pass | pass | fail |
| H3K4ac | no | 6 | 6 | 5 | 23.25 | pass | pass | pass | pass | pass |
| H3K4me1 | yes | 36 | 36 | 13 | 23.25 | pass | fail | fail | pass | fail |
| H3K4me2 | no | 6 | 6 | 6 | 23.25 | pass | pass | pass | pass | pass |
| H3K4me3 | yes | 36 | 36 | 23 | 22.75 | pass | pass | pass | pass | pass |
| H3K56ac | no | 2 | 2 | 3 | 23.75 | pass | not run | not run | pass | fail |
| H3K79me1 | no | 2 | 2 | 4 | 24.25 | pass | not run | not run | pass | fail |
| H3K79me2 | no | 4 | 4 | 5 | 24.25 | pass | fail | pass | pass | fail |
| H3K9me1 | no | 8 | 8 | 2 | 23.50 | pass | not run | not run | pass | fail |
| H3K9me3 | yes | 36 | 36 | 13 | 22.50 | pass | fail | pass | pass | fail |
| H3T11ph | no | 6 | 6 | 1 | 23.75 | pass | not run | not run | fail | fail |
| H4K12ac | no | 6 | 6 | 1 | 23.50 | pass | not run | not run | fail | fail |
| H4K20me1 | no | 4 | 4 | 2 | 24.25 | pass | not run | not run | pass | fail |
| H4K5ac | no | 4 | 4 | 3 | 24.50 | pass | not run | not run | pass | fail |
| H4K8ac | no | 8 | 8 | 4 | 23.50 | pass | pass | pass | pass | pass |
| H4K91ac | no | 8 | 8 | 3 | 24.25 | pass | pass | pass | pass | pass |
| chipseq-control | yes | 36 | 36 | 35 | 23.25 | pass | fail | fail | fail | fail |

| assay | statistic | n syn | n real | syn median | real median | real 5-95 % | set distance | p | adjusted p | status |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | acf_25bp | 4 | 4 | 0.7408 | 0.5879 | [0.5639, 0.7813] | 0.1487 | 0.429 | 0.843 | pass |
| ATAC-seq | acf_100bp | 4 | 4 | 0.5443 | 0.4895 | [0.4097, 0.5483] | 0.1467 | 0.314 | 0.743 | pass |
| ATAC-seq | acf_1kb | 4 | 4 | 0.2330 | 0.1961 | [0.1473, 0.2541] | 0.0703 | 0.543 | 0.943 | pass |
| ATAC-seq | acf_10kb | 4 | 4 | 0.0913 | 0.0993 | [0.0725, 0.1198] | 0.0277 | 0.543 | 0.943 | pass |
| ATAC-seq | acf_100kb | 4 | 4 | 0.0594 | 0.0707 | [0.0391, 0.0857] | 0.0231 | 0.543 | 0.943 | pass |
| ATAC-seq | top1_share | 4 | 4 | 0.1329 | 0.1155 | [0.0746, 0.1874] | 0.0507 | 1.000 | 1.000 | pass |
| ATAC-seq | gc_slope | 4 | 4 | 4.3051 | 4.4881 | [3.2552, 5.0237] | 2.4518 | 0.314 | 0.743 | pass |
| ATAC-seq | map_slope | 4 | 4 | -0.2115 | 0.0212 | [-0.0489, 0.0664] | 0.2066 | 0.057 | 0.229 | pass |
| ATAC-seq | w1_log1p_cpm_25bp | 4 | 4 | 0.0834 | 0.0473 | [0.0464, 0.0780] | 0.0458 | 0.114 | 0.386 | pass |
| ATAC-seq | w1_log1p_cpm_1kb | 4 | 4 | 0.3241 | 0.1545 | [0.1216, 0.1881] | 0.2758 | 0.314 | 0.743 | pass |
| ATAC-seq | pearson_log1p_cpm_1kb | 4 | 4 | 0.7116 | 0.7359 | [0.7021, 0.7595] | 0.0579 | 0.400 | 0.786 | pass |
| ATAC-seq | zero_frac | 4 | 4 | 0.4513 | 0.3730 | [0.3224, 0.4043] | n/a | n/a | n/a | report |
| ATAC-seq | q50_cpm | 4 | 4 | 0.3036 | 0.4985 | [0.4916, 0.5279] | n/a | n/a | n/a | report |
| ATAC-seq | q90_cpm | 4 | 4 | 1.8264 | 1.4956 | [1.4749, 1.5837] | n/a | n/a | n/a | report |
| ATAC-seq | q99_cpm | 4 | 4 | 4.9614 | 4.1342 | [3.5216, 5.7006] | n/a | n/a | n/a | report |
| ATAC-seq | q999_cpm | 4 | 4 | 16.5945 | 14.7201 | [8.0198, 25.8569] | n/a | n/a | n/a | report |
| DNase-seq | acf_25bp | 20 | 16 | 0.5501 | 0.4402 | [0.2919, 0.5827] | 0.1573 | 0.002 | 0.011 | fail |
| DNase-seq | acf_100bp | 20 | 16 | 0.4060 | 0.3747 | [0.2430, 0.4897] | 0.0904 | 0.090 | 0.343 | pass |
| DNase-seq | acf_1kb | 20 | 16 | 0.1358 | 0.1265 | [0.0722, 0.2461] | 0.0423 | 0.208 | 0.637 | pass |
| DNase-seq | acf_10kb | 20 | 16 | 0.0718 | 0.0536 | [0.0321, 0.1421] | 0.0172 | 0.354 | 0.855 | pass |
| DNase-seq | acf_100kb | 20 | 16 | 0.0516 | 0.0335 | [0.0192, 0.0983] | 0.0191 | 0.134 | 0.463 | pass |
| DNase-seq | top1_share | 20 | 16 | 0.1421 | 0.2127 | [0.1156, 0.3275] | 0.0532 | 0.060 | 0.245 | pass |
| DNase-seq | gc_slope | 20 | 16 | 4.9440 | 3.7800 | [1.0346, 5.9019] | 1.6713 | 0.042 | 0.185 | pass |
| DNase-seq | map_slope | 20 | 16 | -0.7289 | -0.7421 | [-0.8851, -0.5524] | 0.0489 | 0.477 | 0.955 | pass |
| DNase-seq | w1_log1p_cpm_25bp | 20 | 16 | 0.0615 | 0.0581 | [0.0368, 0.1078] | 0.0064 | 0.722 | 1.000 | pass |
| DNase-seq | w1_log1p_cpm_1kb | 20 | 16 | 0.2851 | 0.2254 | [0.1642, 0.3224] | 0.2348 | 0.009 | 0.047 | fail |
| DNase-seq | pearson_log1p_cpm_1kb | 20 | 16 | 0.5918 | 0.6119 | [0.5505, 0.6710] | 0.0449 | 0.031 | 0.143 | pass |
| DNase-seq | zero_frac | 20 | 16 | 0.6860 | 0.6817 | [0.6468, 0.7645] | n/a | n/a | n/a | report |
| DNase-seq | q50_cpm | 20 | 16 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| DNase-seq | q90_cpm | 20 | 16 | 1.6171 | 1.4250 | [1.3441, 2.0219] | n/a | n/a | n/a | report |
| DNase-seq | q99_cpm | 20 | 16 | 6.2248 | 6.9484 | [5.5951, 9.7930] | n/a | n/a | n/a | report |
| DNase-seq | q999_cpm | 20 | 16 | 17.3557 | 29.9402 | [12.8709, 51.0930] | n/a | n/a | n/a | report |
| H2AFZ | acf_25bp | 6 | 5 | 0.6451 | 0.5117 | [0.4304, 0.7240] | 0.1395 | 0.433 | 0.981 | pass |
| H2AFZ | acf_100bp | 6 | 5 | 0.3357 | 0.4488 | [0.2825, 0.5278] | 0.1307 | 0.446 | 0.985 | pass |
| H2AFZ | acf_1kb | 6 | 5 | 0.1557 | 0.2072 | [0.0919, 0.2960] | 0.0535 | 0.597 | 1.000 | pass |
| H2AFZ | acf_10kb | 6 | 5 | 0.0690 | 0.1075 | [0.0573, 0.1902] | 0.0413 | 0.303 | 0.922 | pass |
| H2AFZ | acf_100kb | 6 | 5 | 0.0397 | 0.0638 | [0.0352, 0.1320] | 0.0342 | 0.210 | 0.794 | pass |
| H2AFZ | top1_share | 6 | 5 | 0.1571 | 0.1402 | [0.0961, 0.1810] | 0.0267 | 0.820 | 1.000 | pass |
| H2AFZ | gc_slope | 6 | 5 | 3.5244 | 3.1351 | [0.6076, 16.6364] | 3.0746 | 0.864 | 1.000 | pass |
| H2AFZ | map_slope | 6 | 5 | -0.7583 | -0.8775 | [-0.9340, -0.6497] | 0.0981 | 0.190 | 0.764 | pass |
| H2AFZ | w1_log1p_cpm_25bp | 6 | 5 | 0.1040 | 0.1046 | [0.0836, 0.1566] | 0.0117 | 0.944 | 1.000 | pass |
| H2AFZ | w1_log1p_cpm_1kb | 6 | 5 | 0.4530 | 0.2923 | [0.2396, 0.5900] | 0.1124 | 0.682 | 1.000 | pass |
| H2AFZ | pearson_log1p_cpm_1kb | 6 | 5 | 0.5260 | 0.5715 | [0.3696, 0.5911] | 0.0534 | 0.355 | 0.957 | pass |
| H2AFZ | zero_frac | 6 | 5 | 0.6881 | 0.6378 | [0.4908, 0.7063] | n/a | n/a | n/a | report |
| H2AFZ | q50_cpm | 6 | 5 | 0.0000 | 0.0000 | [0.0000, 0.5802] | n/a | n/a | n/a | report |
| H2AFZ | q90_cpm | 6 | 5 | 1.8747 | 2.1864 | [1.5756, 2.8212] | n/a | n/a | n/a | report |
| H2AFZ | q99_cpm | 6 | 5 | 6.8619 | 5.4660 | [5.1331, 8.0707] | n/a | n/a | n/a | report |
| H2AFZ | q999_cpm | 6 | 5 | 16.6069 | 15.7131 | [9.9656, 21.1528] | n/a | n/a | n/a | report |
| H2AK5ac | acf_25bp | 4 | 4 | 0.8346 | 0.7785 | [0.6328, 0.8759] | 0.0549 | 0.657 | 0.986 | pass |
| H2AK5ac | acf_100bp | 4 | 4 | 0.6167 | 0.6474 | [0.4996, 0.6824] | 0.1943 | 0.257 | 0.814 | pass |
| H2AK5ac | acf_1kb | 4 | 4 | 0.3027 | 0.3624 | [0.3093, 0.4909] | 0.1365 | 0.429 | 0.957 | pass |
| H2AK5ac | acf_10kb | 4 | 4 | 0.2225 | 0.2737 | [0.2448, 0.3739] | 0.1108 | 0.429 | 0.957 | pass |
| H2AK5ac | acf_100kb | 4 | 4 | 0.1561 | 0.2043 | [0.1700, 0.2551] | 0.0730 | 0.429 | 0.957 | pass |
| H2AK5ac | top1_share | 4 | 4 | 0.0757 | 0.1037 | [0.0668, 0.1845] | 0.0263 | 0.657 | 0.986 | pass |
| H2AK5ac | gc_slope | 4 | 4 | 5.4103 | 11.3308 | [9.2104, 18.6663] | 5.6921 | 0.257 | 0.814 | pass |
| H2AK5ac | map_slope | 4 | 4 | -0.6908 | -0.8121 | [-1.0904, -0.6118] | 0.1367 | 0.657 | 0.986 | pass |
| H2AK5ac | w1_log1p_cpm_25bp | 4 | 4 | 0.1108 | 0.1151 | [0.0920, 0.1287] | 0.0090 | 0.986 | 1.000 | pass |
| H2AK5ac | w1_log1p_cpm_1kb | 4 | 4 | 0.5334 | 0.3836 | [0.3646, 0.8480] | 0.1617 | 0.600 | 0.986 | pass |
| H2AK5ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.6929 | 0.8021 | [0.6724, 0.8159] | 0.0770 | 0.443 | 0.957 | pass |
| H2AK5ac | zero_frac | 4 | 4 | 0.4362 | 0.5634 | [0.3988, 0.6675] | n/a | n/a | n/a | report |
| H2AK5ac | q50_cpm | 4 | 4 | 0.4913 | 0.0000 | [0.0000, 0.3341] | n/a | n/a | n/a | report |
| H2AK5ac | q90_cpm | 4 | 4 | 1.8885 | 2.1007 | [1.9739, 2.1793] | n/a | n/a | n/a | report |
| H2AK5ac | q99_cpm | 4 | 4 | 4.3225 | 5.5763 | [4.1028, 8.3212] | n/a | n/a | n/a | report |
| H2AK5ac | q999_cpm | 4 | 4 | 7.1957 | 10.4268 | [5.9834, 20.3477] | n/a | n/a | n/a | report |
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
| H2BK12ac | acf_25bp | 6 | 4 | 0.5819 | 0.4965 | [0.4016, 0.5861] | 0.1474 | 0.362 | 0.895 | pass |
| H2BK12ac | acf_100bp | 6 | 4 | 0.4274 | 0.3780 | [0.2559, 0.4122] | 0.1590 | 0.276 | 0.786 | pass |
| H2BK12ac | acf_1kb | 6 | 4 | 0.1960 | 0.1929 | [0.1159, 0.2445] | 0.0808 | 0.400 | 0.919 | pass |
| H2BK12ac | acf_10kb | 6 | 4 | 0.1333 | 0.1309 | [0.0835, 0.1797] | 0.0461 | 0.481 | 0.962 | pass |
| H2BK12ac | acf_100kb | 6 | 4 | 0.0996 | 0.0879 | [0.0615, 0.1248] | 0.0361 | 0.395 | 0.919 | pass |
| H2BK12ac | top1_share | 6 | 4 | 0.1309 | 0.1289 | [0.0991, 0.1742] | 0.0116 | 0.824 | 1.000 | pass |
| H2BK12ac | gc_slope | 6 | 4 | 11.6149 | 16.3564 | [9.2808, 21.4625] | 3.0479 | 0.576 | 0.990 | pass |
| H2BK12ac | map_slope | 6 | 4 | -0.7027 | -0.7879 | [-0.7943, -0.7527] | 0.0891 | 0.133 | 0.486 | pass |
| H2BK12ac | w1_log1p_cpm_25bp | 6 | 4 | 0.0931 | 0.0810 | [0.0631, 0.1360] | 0.0191 | 0.262 | 0.743 | pass |
| H2BK12ac | w1_log1p_cpm_1kb | 6 | 4 | 0.3976 | 0.4989 | [0.4964, 0.5626] | 0.1376 | 0.710 | 1.000 | pass |
| H2BK12ac | pearson_log1p_cpm_1kb | 6 | 4 | 0.7043 | 0.7274 | [0.7045, 0.7358] | 0.0378 | 0.505 | 0.967 | pass |
| H2BK12ac | zero_frac | 6 | 4 | 0.7007 | 0.7608 | [0.6825, 0.7971] | n/a | n/a | n/a | report |
| H2BK12ac | q50_cpm | 6 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H2BK12ac | q90_cpm | 6 | 4 | 1.9446 | 2.1277 | [1.9963, 2.7765] | n/a | n/a | n/a | report |
| H2BK12ac | q99_cpm | 6 | 4 | 7.0214 | 7.0871 | [5.8391, 8.5727] | n/a | n/a | n/a | report |
| H2BK12ac | q999_cpm | 6 | 4 | 12.8365 | 13.1325 | [8.9149, 17.1455] | n/a | n/a | n/a | report |
| H2BK15ac | acf_25bp | 8 | 3 | 0.7191 | 0.6572 | [0.3741, 0.7976] | 0.0944 | 0.812 | 1.000 | pass |
| H2BK15ac | acf_100bp | 8 | 3 | 0.5401 | 0.3795 | [0.2089, 0.5500] | 0.1399 | 0.339 | 0.933 | pass |
| H2BK15ac | acf_1kb | 8 | 3 | 0.2937 | 0.1937 | [0.1028, 0.3961] | 0.0799 | 0.576 | 1.000 | pass |
| H2BK15ac | acf_10kb | 8 | 3 | 0.1982 | 0.1443 | [0.0767, 0.2938] | 0.0518 | 0.642 | 1.000 | pass |
| H2BK15ac | acf_100kb | 8 | 3 | 0.1289 | 0.1060 | [0.0525, 0.1910] | 0.0322 | 0.770 | 1.000 | pass |
| H2BK15ac | top1_share | 8 | 3 | 0.1634 | 0.1413 | [0.1013, 0.1599] | 0.0237 | 0.467 | 0.982 | pass |
| H2BK15ac | gc_slope | 8 | 3 | 9.8942 | 7.1941 | [6.3445, 12.5433] | 1.8513 | 0.776 | 1.000 | pass |
| H2BK15ac | map_slope | 8 | 3 | -0.7727 | -0.8930 | [-0.9865, -0.5970] | 0.1093 | 0.418 | 0.970 | pass |
| H2BK15ac | w1_log1p_cpm_25bp | 8 | 3 | 0.0831 | 0.0824 | [0.0748, 0.0867] | 0.0174 | 0.848 | 1.000 | pass |
| H2BK15ac | w1_log1p_cpm_1kb | 8 | 3 | 0.3042 | 0.4941 | [0.4743, 0.6343] | 0.2046 | 0.315 | 0.915 | pass |
| H2BK15ac | pearson_log1p_cpm_1kb | 8 | 3 | 0.7065 | 0.5278 | [0.5236, 0.5356] | 0.1700 | 0.006 | 0.048 | fail |
| H2BK15ac | zero_frac | 8 | 3 | 0.7306 | 0.7249 | [0.7095, 0.7652] | n/a | n/a | n/a | report |
| H2BK15ac | q50_cpm | 8 | 3 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H2BK15ac | q90_cpm | 8 | 3 | 2.0610 | 1.9484 | [1.8952, 2.4035] | n/a | n/a | n/a | report |
| H2BK15ac | q99_cpm | 8 | 3 | 8.5097 | 7.5572 | [6.0165, 8.4861] | n/a | n/a | n/a | report |
| H2BK15ac | q999_cpm | 8 | 3 | 16.7930 | 13.2251 | [10.0904, 16.7833] | n/a | n/a | n/a | report |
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
| H3K14ac | acf_25bp | 2 | 4 | 0.8323 | 0.8474 | [0.8303, 0.9038] | n/a | n/a | n/a | not run |
| H3K14ac | acf_100bp | 2 | 4 | 0.5648 | 0.6339 | [0.6034, 0.6760] | n/a | n/a | n/a | not run |
| H3K14ac | acf_1kb | 2 | 4 | 0.3003 | 0.3356 | [0.2841, 0.4596] | n/a | n/a | n/a | not run |
| H3K14ac | acf_10kb | 2 | 4 | 0.2003 | 0.2384 | [0.1957, 0.3429] | n/a | n/a | n/a | not run |
| H3K14ac | acf_100kb | 2 | 4 | 0.1593 | 0.1866 | [0.1515, 0.2506] | n/a | n/a | n/a | not run |
| H3K14ac | top1_share | 2 | 4 | 0.1482 | 0.1257 | [0.0938, 0.1552] | n/a | n/a | n/a | not run |
| H3K14ac | gc_slope | 2 | 4 | 13.3591 | 15.9545 | [7.8515, 22.1685] | n/a | n/a | n/a | not run |
| H3K14ac | map_slope | 2 | 4 | -0.7010 | -0.8602 | [-0.9854, -0.7881] | n/a | n/a | n/a | not run |
| H3K14ac | w1_log1p_cpm_25bp | 2 | 4 | 0.0752 | 0.0554 | [0.0460, 0.0931] | n/a | n/a | n/a | not run |
| H3K14ac | w1_log1p_cpm_1kb | 2 | 4 | 0.5218 | 0.2187 | [0.1900, 0.3258] | n/a | n/a | n/a | not run |
| H3K14ac | pearson_log1p_cpm_1kb | 2 | 4 | 0.7525 | 0.7789 | [0.6128, 0.8083] | n/a | n/a | n/a | not run |
| H3K14ac | zero_frac | 2 | 4 | 0.5570 | 0.5820 | [0.4863, 0.5989] | n/a | n/a | n/a | report |
| H3K14ac | q50_cpm | 2 | 4 | 0.0000 | 0.0000 | [0.0000, 0.4689] | n/a | n/a | n/a | report |
| H3K14ac | q90_cpm | 2 | 4 | 2.0671 | 2.1871 | [1.9849, 2.4306] | n/a | n/a | n/a | report |
| H3K14ac | q99_cpm | 2 | 4 | 6.6464 | 6.3393 | [4.6772, 7.6143] | n/a | n/a | n/a | report |
| H3K14ac | q999_cpm | 2 | 4 | 16.6313 | 13.1450 | [9.6380, 16.6601] | n/a | n/a | n/a | report |
| H3K23ac | acf_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23ac | acf_100bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23ac | acf_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23ac | acf_10kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23ac | acf_100kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23ac | top1_share | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23ac | gc_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23ac | map_slope | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_25bp | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23ac | pearson_log1p_cpm_1kb | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | not run |
| H3K23ac | zero_frac | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3K23ac | q50_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3K23ac | q90_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3K23ac | q99_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
| H3K23ac | q999_cpm | 0 | 0 | n/a | n/a | [n/a, n/a] | n/a | n/a | n/a | report |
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
| H3K27ac | acf_25bp | 36 | 17 | 0.5286 | 0.4600 | [0.2469, 0.7027] | 0.0640 | 0.348 | 0.901 | pass |
| H3K27ac | acf_100bp | 36 | 17 | 0.3701 | 0.3906 | [0.2131, 0.6558] | 0.0491 | 0.690 | 0.999 | pass |
| H3K27ac | acf_1kb | 36 | 17 | 0.1305 | 0.1694 | [0.0974, 0.4617] | 0.0524 | 0.347 | 0.900 | pass |
| H3K27ac | acf_10kb | 36 | 17 | 0.0630 | 0.0896 | [0.0495, 0.1840] | 0.0170 | 0.417 | 0.946 | pass |
| H3K27ac | acf_100kb | 36 | 17 | 0.0446 | 0.0648 | [0.0266, 0.0954] | 0.0130 | 0.345 | 0.897 | pass |
| H3K27ac | top1_share | 36 | 17 | 0.1427 | 0.1840 | [0.0841, 0.4890] | 0.0338 | 0.611 | 0.998 | pass |
| H3K27ac | gc_slope | 36 | 17 | 5.1064 | 5.4186 | [0.1592, 10.3604] | 1.0824 | 0.456 | 0.969 | pass |
| H3K27ac | map_slope | 36 | 17 | -0.6238 | -0.6843 | [-0.9439, -0.5379] | 0.0483 | 0.255 | 0.795 | pass |
| H3K27ac | w1_log1p_cpm_25bp | 36 | 17 | 0.1199 | 0.1409 | [0.1069, 0.1843] | 0.0130 | 0.355 | 0.907 | pass |
| H3K27ac | w1_log1p_cpm_1kb | 36 | 17 | 0.3178 | 0.4111 | [0.2911, 1.0576] | 0.0985 | 0.526 | 0.988 | pass |
| H3K27ac | pearson_log1p_cpm_1kb | 36 | 17 | 0.5049 | 0.4945 | [0.3955, 0.5562] | 0.0171 | 0.519 | 0.988 | pass |
| H3K27ac | zero_frac | 36 | 17 | 0.7205 | 0.6758 | [0.5432, 0.8354] | n/a | n/a | n/a | report |
| H3K27ac | q50_cpm | 36 | 17 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K27ac | q90_cpm | 36 | 17 | 2.0327 | 2.0164 | [1.2941, 2.4056] | n/a | n/a | n/a | report |
| H3K27ac | q99_cpm | 36 | 17 | 6.2032 | 6.8699 | [4.0363, 11.2070] | n/a | n/a | n/a | report |
| H3K27ac | q999_cpm | 36 | 17 | 15.7418 | 23.2421 | [8.4692, 70.2639] | n/a | n/a | n/a | report |
| H3K27me3 | acf_25bp | 36 | 10 | 0.4174 | 0.3181 | [0.2139, 0.6109] | 0.0934 | 0.184 | 0.644 | pass |
| H3K27me3 | acf_100bp | 36 | 10 | 0.2989 | 0.2271 | [0.1296, 0.5399] | 0.0772 | 0.301 | 0.835 | pass |
| H3K27me3 | acf_1kb | 36 | 10 | 0.1306 | 0.1242 | [0.0513, 0.3734] | 0.0285 | 0.908 | 1.000 | pass |
| H3K27me3 | acf_10kb | 36 | 10 | 0.0945 | 0.0824 | [0.0361, 0.2830] | 0.0193 | 0.887 | 1.000 | pass |
| H3K27me3 | acf_100kb | 36 | 10 | 0.0628 | 0.0510 | [0.0194, 0.1774] | 0.0138 | 0.846 | 1.000 | pass |
| H3K27me3 | top1_share | 36 | 10 | 0.1073 | 0.1137 | [0.0780, 0.1990] | 0.0095 | 0.916 | 1.000 | pass |
| H3K27me3 | gc_slope | 36 | 10 | 6.7758 | 7.6169 | [1.0550, 12.1197] | 1.2838 | 0.584 | 0.990 | pass |
| H3K27me3 | map_slope | 36 | 10 | -0.6819 | -0.7334 | [-1.0401, -0.5804] | 0.0807 | 0.117 | 0.483 | pass |
| H3K27me3 | w1_log1p_cpm_25bp | 36 | 10 | 0.0993 | 0.0773 | [0.0594, 0.1852] | 0.0187 | 0.200 | 0.671 | pass |
| H3K27me3 | w1_log1p_cpm_1kb | 36 | 10 | 0.1778 | 0.1626 | [0.1302, 0.8530] | 0.0498 | 0.975 | 1.000 | pass |
| H3K27me3 | pearson_log1p_cpm_1kb | 36 | 10 | 0.5819 | 0.5589 | [0.4888, 0.6521] | 0.0161 | 0.806 | 1.000 | pass |
| H3K27me3 | zero_frac | 36 | 10 | 0.7199 | 0.7571 | [0.6030, 0.8002] | n/a | n/a | n/a | report |
| H3K27me3 | q50_cpm | 36 | 10 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K27me3 | q90_cpm | 36 | 10 | 2.0190 | 2.2152 | [1.7552, 3.0166] | n/a | n/a | n/a | report |
| H3K27me3 | q99_cpm | 36 | 10 | 5.7830 | 6.4506 | [4.3294, 8.7930] | n/a | n/a | n/a | report |
| H3K27me3 | q999_cpm | 36 | 10 | 10.1114 | 11.7912 | [6.6129, 24.7592] | n/a | n/a | n/a | report |
| H3K36me3 | acf_25bp | 36 | 15 | 0.6368 | 0.5469 | [0.2788, 0.7095] | 0.1123 | 0.062 | 0.292 | pass |
| H3K36me3 | acf_100bp | 36 | 15 | 0.5391 | 0.3780 | [0.2222, 0.6288] | 0.1298 | 0.063 | 0.295 | pass |
| H3K36me3 | acf_1kb | 36 | 15 | 0.3167 | 0.2400 | [0.1041, 0.5057] | 0.0960 | 0.167 | 0.626 | pass |
| H3K36me3 | acf_10kb | 36 | 15 | 0.2409 | 0.1798 | [0.0787, 0.3916] | 0.0610 | 0.253 | 0.782 | pass |
| H3K36me3 | acf_100kb | 36 | 15 | 0.1341 | 0.0955 | [0.0402, 0.1845] | 0.0363 | 0.122 | 0.499 | pass |
| H3K36me3 | top1_share | 36 | 15 | 0.1189 | 0.1221 | [0.0685, 0.2010] | 0.0136 | 0.747 | 1.000 | pass |
| H3K36me3 | gc_slope | 36 | 15 | 6.5804 | 6.8534 | [-0.6250, 10.5943] | 1.4943 | 0.229 | 0.752 | pass |
| H3K36me3 | map_slope | 36 | 15 | -0.6479 | -0.7575 | [-0.9938, -0.5769] | 0.1088 | 0.003 | 0.016 | fail |
| H3K36me3 | w1_log1p_cpm_25bp | 36 | 15 | 0.1146 | 0.0963 | [0.0758, 0.1932] | 0.0119 | 0.315 | 0.865 | pass |
| H3K36me3 | w1_log1p_cpm_1kb | 36 | 15 | 0.3430 | 0.3527 | [0.2445, 0.7403] | 0.1646 | 0.174 | 0.638 | pass |
| H3K36me3 | pearson_log1p_cpm_1kb | 36 | 15 | 0.5709 | 0.5979 | [0.4669, 0.6490] | 0.0305 | 0.229 | 0.752 | pass |
| H3K36me3 | zero_frac | 36 | 15 | 0.6464 | 0.6855 | [0.4962, 0.7726] | n/a | n/a | n/a | report |
| H3K36me3 | q50_cpm | 36 | 15 | 0.0000 | 0.0000 | [0.0000, 0.2511] | n/a | n/a | n/a | report |
| H3K36me3 | q90_cpm | 36 | 15 | 1.8898 | 2.1490 | [1.6623, 2.8263] | n/a | n/a | n/a | report |
| H3K36me3 | q99_cpm | 36 | 15 | 6.3453 | 6.7867 | [3.6712, 10.9302] | n/a | n/a | n/a | report |
| H3K36me3 | q999_cpm | 36 | 15 | 11.5496 | 11.6052 | [6.1736, 19.5087] | n/a | n/a | n/a | report |
| H3K4ac | acf_25bp | 6 | 5 | 0.5981 | 0.5706 | [0.4155, 0.6797] | 0.1431 | 0.275 | 0.861 | pass |
| H3K4ac | acf_100bp | 6 | 5 | 0.2437 | 0.4244 | [0.3202, 0.5484] | 0.1999 | 0.171 | 0.684 | pass |
| H3K4ac | acf_1kb | 6 | 5 | 0.0833 | 0.2103 | [0.1320, 0.4026] | 0.0992 | 0.325 | 0.896 | pass |
| H3K4ac | acf_10kb | 6 | 5 | 0.0622 | 0.1591 | [0.0986, 0.2584] | 0.0688 | 0.305 | 0.883 | pass |
| H3K4ac | acf_100kb | 6 | 5 | 0.0451 | 0.1086 | [0.0758, 0.1601] | 0.0585 | 0.182 | 0.708 | pass |
| H3K4ac | top1_share | 6 | 5 | 0.0930 | 0.1203 | [0.0717, 0.2340] | 0.0389 | 0.351 | 0.911 | pass |
| H3K4ac | gc_slope | 6 | 5 | 5.0499 | 10.7055 | [8.2816, 17.2181] | 5.1223 | 0.154 | 0.639 | pass |
| H3K4ac | map_slope | 6 | 5 | -0.7396 | -0.7962 | [-1.0188, -0.6249] | 0.1137 | 0.543 | 0.981 | pass |
| H3K4ac | w1_log1p_cpm_25bp | 6 | 5 | 0.1000 | 0.1402 | [0.1064, 0.1739] | 0.0289 | 0.329 | 0.900 | pass |
| H3K4ac | w1_log1p_cpm_1kb | 6 | 5 | 0.4833 | 0.4283 | [0.3731, 0.8654] | 0.1115 | 0.790 | 1.000 | pass |
| H3K4ac | pearson_log1p_cpm_1kb | 6 | 5 | 0.6467 | 0.7473 | [0.5647, 0.7593] | 0.0954 | 0.143 | 0.613 | pass |
| H3K4ac | zero_frac | 6 | 5 | 0.6888 | 0.7172 | [0.5292, 0.7907] | n/a | n/a | n/a | report |
| H3K4ac | q50_cpm | 6 | 5 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4ac | q90_cpm | 6 | 5 | 1.7639 | 2.4066 | [1.6704, 3.1107] | n/a | n/a | n/a | report |
| H3K4ac | q99_cpm | 6 | 5 | 5.2916 | 6.4240 | [4.2910, 11.0480] | n/a | n/a | n/a | report |
| H3K4ac | q999_cpm | 6 | 5 | 8.8193 | 12.8480 | [6.4869, 25.7816] | n/a | n/a | n/a | report |
| H3K4me1 | acf_25bp | 36 | 13 | 0.5167 | 0.5671 | [0.2425, 0.7471] | 0.0795 | 0.377 | 0.906 | pass |
| H3K4me1 | acf_100bp | 36 | 13 | 0.4463 | 0.4054 | [0.1988, 0.6866] | 0.0689 | 0.585 | 0.988 | pass |
| H3K4me1 | acf_1kb | 36 | 13 | 0.2741 | 0.2347 | [0.0965, 0.4721] | 0.0627 | 0.467 | 0.959 | pass |
| H3K4me1 | acf_10kb | 36 | 13 | 0.1452 | 0.1219 | [0.0589, 0.2645] | 0.0278 | 0.585 | 0.988 | pass |
| H3K4me1 | acf_100kb | 36 | 13 | 0.0991 | 0.0749 | [0.0252, 0.1797] | 0.0232 | 0.425 | 0.938 | pass |
| H3K4me1 | top1_share | 36 | 13 | 0.1319 | 0.1474 | [0.0601, 0.3206] | 0.0412 | 0.061 | 0.266 | pass |
| H3K4me1 | gc_slope | 36 | 13 | 5.4743 | 4.9129 | [-1.0936, 12.5152] | 1.1094 | 0.636 | 0.997 | pass |
| H3K4me1 | map_slope | 36 | 13 | -0.6701 | -0.8093 | [-1.0234, -0.5179] | 0.1259 | 0.002 | 0.014 | fail |
| H3K4me1 | w1_log1p_cpm_25bp | 36 | 13 | 0.0995 | 0.1033 | [0.0791, 0.2230] | 0.0145 | 0.500 | 0.971 | pass |
| H3K4me1 | w1_log1p_cpm_1kb | 36 | 13 | 0.5694 | 0.4457 | [0.3754, 0.7899] | 0.1207 | 0.303 | 0.838 | pass |
| H3K4me1 | pearson_log1p_cpm_1kb | 36 | 13 | 0.5393 | 0.4687 | [0.4181, 0.5294] | 0.0659 | 0.016 | 0.085 | fail |
| H3K4me1 | zero_frac | 36 | 13 | 0.6841 | 0.7099 | [0.4932, 0.7772] | n/a | n/a | n/a | report |
| H3K4me1 | q50_cpm | 36 | 13 | 0.0000 | 0.0000 | [0.0000, 0.9483] | n/a | n/a | n/a | report |
| H3K4me1 | q90_cpm | 36 | 13 | 2.0905 | 1.8001 | [1.0797, 2.6393] | n/a | n/a | n/a | report |
| H3K4me1 | q99_cpm | 36 | 13 | 6.9941 | 7.2004 | [3.7935, 13.7422] | n/a | n/a | n/a | report |
| H3K4me1 | q999_cpm | 36 | 13 | 12.8830 | 14.4008 | [5.3103, 36.7297] | n/a | n/a | n/a | report |
| H3K4me2 | acf_25bp | 6 | 6 | 0.6976 | 0.7597 | [0.4433, 0.8374] | 0.0565 | 0.896 | 1.000 | pass |
| H3K4me2 | acf_100bp | 6 | 6 | 0.5273 | 0.6612 | [0.3308, 0.7941] | 0.0854 | 0.654 | 0.999 | pass |
| H3K4me2 | acf_1kb | 6 | 6 | 0.2778 | 0.3839 | [0.1654, 0.5053] | 0.1107 | 0.299 | 0.879 | pass |
| H3K4me2 | acf_10kb | 6 | 6 | 0.0856 | 0.1225 | [0.0655, 0.1442] | 0.0330 | 0.128 | 0.536 | pass |
| H3K4me2 | acf_100kb | 6 | 6 | 0.0640 | 0.0717 | [0.0429, 0.0901] | 0.0111 | 0.619 | 0.999 | pass |
| H3K4me2 | top1_share | 6 | 6 | 0.2648 | 0.3702 | [0.1913, 0.4937] | 0.1059 | 0.251 | 0.807 | pass |
| H3K4me2 | gc_slope | 6 | 6 | 6.2292 | 7.5937 | [4.7648, 8.0377] | 1.9600 | 0.290 | 0.861 | pass |
| H3K4me2 | map_slope | 6 | 6 | -0.6228 | -0.7203 | [-0.9869, -0.4513] | 0.1143 | 0.420 | 0.969 | pass |
| H3K4me2 | w1_log1p_cpm_25bp | 6 | 6 | 0.1016 | 0.1027 | [0.0773, 0.1427] | 0.0179 | 0.596 | 0.998 | pass |
| H3K4me2 | w1_log1p_cpm_1kb | 6 | 6 | 0.7551 | 0.3953 | [0.3390, 0.7696] | 0.2637 | 0.214 | 0.731 | pass |
| H3K4me2 | pearson_log1p_cpm_1kb | 6 | 6 | 0.5035 | 0.4512 | [0.4367, 0.4725] | 0.0534 | 0.196 | 0.695 | pass |
| H3K4me2 | zero_frac | 6 | 6 | 0.7116 | 0.7445 | [0.6451, 0.8398] | n/a | n/a | n/a | report |
| H3K4me2 | q50_cpm | 6 | 6 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me2 | q90_cpm | 6 | 6 | 2.3432 | 1.2036 | [1.1119, 1.8928] | n/a | n/a | n/a | report |
| H3K4me2 | q99_cpm | 6 | 6 | 9.1051 | 13.2395 | [7.3843, 15.5534] | n/a | n/a | n/a | report |
| H3K4me2 | q999_cpm | 6 | 6 | 34.0577 | 43.7614 | [22.4687, 61.6077] | n/a | n/a | n/a | report |
| H3K4me3 | acf_25bp | 36 | 23 | 0.5489 | 0.4654 | [0.2272, 0.7060] | 0.1055 | 0.065 | 0.322 | pass |
| H3K4me3 | acf_100bp | 36 | 23 | 0.4783 | 0.3650 | [0.1784, 0.6090] | 0.1001 | 0.108 | 0.483 | pass |
| H3K4me3 | acf_1kb | 36 | 23 | 0.2429 | 0.1777 | [0.0463, 0.3576] | 0.0695 | 0.106 | 0.476 | pass |
| H3K4me3 | acf_10kb | 36 | 23 | 0.0362 | 0.0298 | [0.0177, 0.0646] | 0.0050 | 0.323 | 0.891 | pass |
| H3K4me3 | acf_100kb | 36 | 23 | 0.0309 | 0.0234 | [0.0088, 0.0539] | 0.0060 | 0.184 | 0.676 | pass |
| H3K4me3 | top1_share | 36 | 23 | 0.3666 | 0.3312 | [0.0906, 0.7554] | 0.0504 | 0.639 | 0.996 | pass |
| H3K4me3 | gc_slope | 36 | 23 | 7.0873 | 6.7139 | [0.1499, 12.2876] | 1.5920 | 0.166 | 0.642 | pass |
| H3K4me3 | map_slope | 36 | 23 | -0.5345 | -0.5838 | [-0.8198, -0.4129] | 0.0771 | 0.046 | 0.236 | pass |
| H3K4me3 | w1_log1p_cpm_25bp | 36 | 23 | 0.1462 | 0.1631 | [0.1125, 0.2004] | 0.0170 | 0.131 | 0.547 | pass |
| H3K4me3 | w1_log1p_cpm_1kb | 36 | 23 | 0.5029 | 0.5653 | [0.4057, 1.2823] | 0.1657 | 0.158 | 0.622 | pass |
| H3K4me3 | pearson_log1p_cpm_1kb | 36 | 23 | 0.4215 | 0.4302 | [0.3423, 0.5064] | 0.0197 | 0.371 | 0.933 | pass |
| H3K4me3 | zero_frac | 36 | 23 | 0.7993 | 0.7852 | [0.6216, 0.9273] | n/a | n/a | n/a | report |
| H3K4me3 | q50_cpm | 36 | 23 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me3 | q90_cpm | 36 | 23 | 1.7598 | 1.5809 | [0.0000, 2.6145] | n/a | n/a | n/a | report |
| H3K4me3 | q99_cpm | 36 | 23 | 6.8109 | 5.6791 | [4.3086, 8.0568] | n/a | n/a | n/a | report |
| H3K4me3 | q999_cpm | 36 | 23 | 61.0446 | 51.1337 | [11.0368, 145.1943] | n/a | n/a | n/a | report |
| H3K56ac | acf_25bp | 2 | 3 | 0.4743 | 0.7179 | [0.5422, 0.8606] | n/a | n/a | n/a | not run |
| H3K56ac | acf_100bp | 2 | 3 | 0.2162 | 0.5153 | [0.3323, 0.6169] | n/a | n/a | n/a | not run |
| H3K56ac | acf_1kb | 2 | 3 | 0.0477 | 0.2318 | [0.1014, 0.2598] | n/a | n/a | n/a | not run |
| H3K56ac | acf_10kb | 2 | 3 | 0.0392 | 0.1483 | [0.0656, 0.1726] | n/a | n/a | n/a | not run |
| H3K56ac | acf_100kb | 2 | 3 | 0.0209 | 0.0985 | [0.0442, 0.1312] | n/a | n/a | n/a | not run |
| H3K56ac | top1_share | 2 | 3 | 0.0707 | 0.0775 | [0.0641, 0.1807] | n/a | n/a | n/a | not run |
| H3K56ac | gc_slope | 2 | 3 | 0.5243 | 5.4064 | [4.0824, 7.0398] | n/a | n/a | n/a | not run |
| H3K56ac | map_slope | 2 | 3 | -0.7739 | -0.7372 | [-1.0918, -0.5800] | n/a | n/a | n/a | not run |
| H3K56ac | w1_log1p_cpm_25bp | 2 | 3 | 0.1043 | 0.1422 | [0.1303, 0.1524] | n/a | n/a | n/a | not run |
| H3K56ac | w1_log1p_cpm_1kb | 2 | 3 | 0.2958 | 0.4010 | [0.3186, 0.4639] | n/a | n/a | n/a | not run |
| H3K56ac | pearson_log1p_cpm_1kb | 2 | 3 | 0.5402 | 0.6269 | [0.5520, 0.6343] | n/a | n/a | n/a | not run |
| H3K56ac | zero_frac | 2 | 3 | 0.5836 | 0.5433 | [0.4176, 0.6549] | n/a | n/a | n/a | report |
| H3K56ac | q50_cpm | 2 | 3 | 0.0000 | 0.0000 | [0.0000, 0.4789] | n/a | n/a | n/a | report |
| H3K56ac | q90_cpm | 2 | 3 | 2.3520 | 2.1286 | [2.0103, 2.3257] | n/a | n/a | n/a | report |
| H3K56ac | q99_cpm | 2 | 3 | 4.0701 | 3.9943 | [3.7520, 6.7379] | n/a | n/a | n/a | report |
| H3K56ac | q999_cpm | 2 | 3 | 6.4221 | 7.9886 | [6.0671, 21.9271] | n/a | n/a | n/a | report |
| H3K79me1 | acf_25bp | 2 | 4 | 0.8105 | 0.8350 | [0.7832, 0.8842] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100bp | 2 | 4 | 0.6717 | 0.6488 | [0.5654, 0.7580] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_1kb | 2 | 4 | 0.3492 | 0.3404 | [0.2606, 0.5457] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_10kb | 2 | 4 | 0.2683 | 0.2499 | [0.2100, 0.4652] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100kb | 2 | 4 | 0.1792 | 0.1620 | [0.1349, 0.2624] | n/a | n/a | n/a | not run |
| H3K79me1 | top1_share | 2 | 4 | 0.0980 | 0.1011 | [0.0700, 0.1661] | n/a | n/a | n/a | not run |
| H3K79me1 | gc_slope | 2 | 4 | 9.0343 | 7.2045 | [6.4880, 16.3737] | n/a | n/a | n/a | not run |
| H3K79me1 | map_slope | 2 | 4 | -0.7828 | -0.8228 | [-0.9151, -0.6588] | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_25bp | 2 | 4 | 0.0934 | 0.1446 | [0.1265, 0.1635] | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_1kb | 2 | 4 | 0.3383 | 0.5900 | [0.5698, 0.7004] | n/a | n/a | n/a | not run |
| H3K79me1 | pearson_log1p_cpm_1kb | 2 | 4 | 0.7381 | 0.6654 | [0.6125, 0.6834] | n/a | n/a | n/a | not run |
| H3K79me1 | zero_frac | 2 | 4 | 0.5212 | 0.5209 | [0.3918, 0.6354] | n/a | n/a | n/a | report |
| H3K79me1 | q50_cpm | 2 | 4 | 0.2187 | 0.2487 | [0.0000, 0.6193] | n/a | n/a | n/a | report |
| H3K79me1 | q90_cpm | 2 | 4 | 2.1548 | 1.9218 | [1.7159, 1.9797] | n/a | n/a | n/a | report |
| H3K79me1 | q99_cpm | 2 | 4 | 5.5896 | 5.7648 | [4.0554, 7.4814] | n/a | n/a | n/a | report |
| H3K79me1 | q999_cpm | 2 | 4 | 9.4618 | 9.2877 | [6.5540, 18.8619] | n/a | n/a | n/a | report |
| H3K79me2 | acf_25bp | 4 | 5 | 0.6131 | 0.7762 | [0.6581, 0.8658] | 0.1261 | 0.135 | 0.627 | pass |
| H3K79me2 | acf_100bp | 4 | 5 | 0.4544 | 0.5994 | [0.5732, 0.7781] | 0.2294 | 0.008 | 0.079 | fail |
| H3K79me2 | acf_1kb | 4 | 5 | 0.1817 | 0.4111 | [0.2866, 0.6739] | 0.2617 | 0.048 | 0.278 | pass |
| H3K79me2 | acf_10kb | 4 | 5 | 0.1310 | 0.2739 | [0.2083, 0.5179] | 0.1987 | 0.040 | 0.262 | pass |
| H3K79me2 | acf_100kb | 4 | 5 | 0.0467 | 0.1544 | [0.0824, 0.2044] | 0.0880 | 0.032 | 0.198 | pass |
| H3K79me2 | top1_share | 4 | 5 | 0.0936 | 0.1719 | [0.0792, 0.2851] | 0.0898 | 0.135 | 0.627 | pass |
| H3K79me2 | gc_slope | 4 | 5 | 1.2492 | 5.0446 | [-0.5304, 16.1430] | 5.7620 | 0.175 | 0.683 | pass |
| H3K79me2 | map_slope | 4 | 5 | -0.7147 | -0.7696 | [-0.9366, -0.6012] | 0.0807 | 0.627 | 1.000 | pass |
| H3K79me2 | w1_log1p_cpm_25bp | 4 | 5 | 0.1234 | 0.1666 | [0.1336, 0.1798] | 0.0243 | 0.595 | 0.992 | pass |
| H3K79me2 | w1_log1p_cpm_1kb | 4 | 5 | 0.5439 | 0.7034 | [0.5556, 0.7651] | 0.1293 | 0.730 | 1.000 | pass |
| H3K79me2 | pearson_log1p_cpm_1kb | 4 | 5 | 0.5838 | 0.5640 | [0.4526, 0.6155] | 0.0401 | 0.786 | 1.000 | pass |
| H3K79me2 | zero_frac | 4 | 5 | 0.4900 | 0.5923 | [0.3317, 0.6854] | n/a | n/a | n/a | report |
| H3K79me2 | q50_cpm | 4 | 5 | 0.7074 | 0.0000 | [0.0000, 0.5141] | n/a | n/a | n/a | report |
| H3K79me2 | q90_cpm | 4 | 5 | 2.1221 | 1.7572 | [1.4725, 2.2225] | n/a | n/a | n/a | report |
| H3K79me2 | q99_cpm | 4 | 5 | 4.6740 | 5.8606 | [3.8956, 13.5907] | n/a | n/a | n/a | report |
| H3K79me2 | q999_cpm | 4 | 5 | 9.6517 | 20.7784 | [7.9461, 30.2452] | n/a | n/a | n/a | report |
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
| H3K9me3 | acf_25bp | 36 | 13 | 0.3634 | 0.2852 | [0.1501, 0.5327] | 0.1397 | 0.061 | 0.281 | pass |
| H3K9me3 | acf_100bp | 36 | 13 | 0.2133 | 0.1965 | [0.0913, 0.4394] | 0.1060 | 0.132 | 0.529 | pass |
| H3K9me3 | acf_1kb | 36 | 13 | 0.0649 | 0.0908 | [0.0409, 0.1843] | 0.0922 | 0.045 | 0.213 | pass |
| H3K9me3 | acf_10kb | 36 | 13 | 0.0312 | 0.0507 | [0.0264, 0.0976] | 0.0276 | 0.103 | 0.433 | pass |
| H3K9me3 | acf_100kb | 36 | 13 | 0.0158 | 0.0296 | [0.0155, 0.0537] | 0.0177 | 0.079 | 0.346 | pass |
| H3K9me3 | top1_share | 36 | 13 | 0.1051 | 0.1061 | [0.0660, 0.1337] | 0.0167 | 0.093 | 0.402 | pass |
| H3K9me3 | gc_slope | 36 | 13 | 0.8764 | 0.2016 | [-3.2341, 10.0443] | 2.6702 | 0.005 | 0.034 | fail |
| H3K9me3 | map_slope | 36 | 13 | -0.5579 | -0.5260 | [-0.7369, -0.3366] | 0.0334 | 0.758 | 1.000 | pass |
| H3K9me3 | w1_log1p_cpm_25bp | 36 | 13 | 0.1072 | 0.1339 | [0.1100, 0.1941] | 0.0314 | 0.019 | 0.106 | pass |
| H3K9me3 | w1_log1p_cpm_1kb | 36 | 13 | 0.2180 | 0.2127 | [0.1640, 0.3043] | 0.2374 | 0.043 | 0.205 | pass |
| H3K9me3 | pearson_log1p_cpm_1kb | 36 | 13 | 0.4420 | 0.4576 | [0.3321, 0.5168] | 0.0214 | 0.753 | 1.000 | pass |
| H3K9me3 | zero_frac | 36 | 13 | 0.7475 | 0.7283 | [0.5799, 0.8026] | n/a | n/a | n/a | report |
| H3K9me3 | q50_cpm | 36 | 13 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K9me3 | q90_cpm | 36 | 13 | 2.5023 | 2.3732 | [1.5253, 2.8933] | n/a | n/a | n/a | report |
| H3K9me3 | q99_cpm | 36 | 13 | 6.4489 | 5.8251 | [3.7099, 8.0614] | n/a | n/a | n/a | report |
| H3K9me3 | q999_cpm | 36 | 13 | 10.1107 | 9.7906 | [5.5918, 14.0932] | n/a | n/a | n/a | report |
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
| H4K5ac | acf_25bp | 4 | 3 | 0.7551 | 0.7970 | [0.6670, 0.8703] | n/a | n/a | n/a | not run |
| H4K5ac | acf_100bp | 4 | 3 | 0.5238 | 0.6672 | [0.3745, 0.7293] | n/a | n/a | n/a | not run |
| H4K5ac | acf_1kb | 4 | 3 | 0.2030 | 0.2399 | [0.1838, 0.5202] | n/a | n/a | n/a | not run |
| H4K5ac | acf_10kb | 4 | 3 | 0.1256 | 0.1763 | [0.1126, 0.3390] | n/a | n/a | n/a | not run |
| H4K5ac | acf_100kb | 4 | 3 | 0.0845 | 0.1345 | [0.0763, 0.2196] | n/a | n/a | n/a | not run |
| H4K5ac | top1_share | 4 | 3 | 0.0987 | 0.0892 | [0.0663, 0.2258] | n/a | n/a | n/a | not run |
| H4K5ac | gc_slope | 4 | 3 | 6.1869 | 8.0535 | [5.6794, 8.1976] | n/a | n/a | n/a | not run |
| H4K5ac | map_slope | 4 | 3 | -0.7347 | -0.9032 | [-1.1973, -0.6755] | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_25bp | 4 | 3 | 0.1068 | 0.1647 | [0.1388, 0.1871] | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_1kb | 4 | 3 | 0.2703 | 0.5983 | [0.5899, 1.0569] | n/a | n/a | n/a | not run |
| H4K5ac | pearson_log1p_cpm_1kb | 4 | 3 | 0.6997 | 0.6358 | [0.4907, 0.6360] | n/a | n/a | n/a | not run |
| H4K5ac | zero_frac | 4 | 3 | 0.4737 | 0.5279 | [0.3661, 0.6615] | n/a | n/a | n/a | report |
| H4K5ac | q50_cpm | 4 | 3 | 0.2480 | 0.0000 | [0.0000, 0.3586] | n/a | n/a | n/a | report |
| H4K5ac | q90_cpm | 4 | 3 | 1.9995 | 1.9592 | [1.7179, 1.9890] | n/a | n/a | n/a | report |
| H4K5ac | q99_cpm | 4 | 3 | 4.9721 | 4.2276 | [3.6503, 9.8268] | n/a | n/a | n/a | report |
| H4K5ac | q999_cpm | 4 | 3 | 10.1783 | 9.3008 | [6.6679, 26.2035] | n/a | n/a | n/a | report |
| H4K8ac | acf_25bp | 8 | 4 | 0.6155 | 0.6450 | [0.6356, 0.7505] | 0.0714 | 0.689 | 1.000 | pass |
| H4K8ac | acf_100bp | 8 | 4 | 0.4656 | 0.4647 | [0.4077, 0.5568] | 0.0616 | 0.758 | 1.000 | pass |
| H4K8ac | acf_1kb | 8 | 4 | 0.1976 | 0.2121 | [0.1580, 0.2452] | 0.0418 | 0.539 | 0.994 | pass |
| H4K8ac | acf_10kb | 8 | 4 | 0.1446 | 0.1565 | [0.1143, 0.1633] | 0.0267 | 0.505 | 0.992 | pass |
| H4K8ac | acf_100kb | 8 | 4 | 0.1147 | 0.1179 | [0.0893, 0.1251] | 0.0251 | 0.436 | 0.984 | pass |
| H4K8ac | top1_share | 8 | 4 | 0.1239 | 0.1145 | [0.0725, 0.1568] | 0.0256 | 0.883 | 1.000 | pass |
| H4K8ac | gc_slope | 8 | 4 | 10.1690 | 18.9173 | [8.9152, 20.3868] | 4.3479 | 0.333 | 0.945 | pass |
| H4K8ac | map_slope | 8 | 4 | -0.6308 | -0.6656 | [-0.7427, -0.6037] | 0.0468 | 0.582 | 0.998 | pass |
| H4K8ac | w1_log1p_cpm_25bp | 8 | 4 | 0.0875 | 0.0892 | [0.0592, 0.1757] | 0.0168 | 0.848 | 1.000 | pass |
| H4K8ac | w1_log1p_cpm_1kb | 8 | 4 | 0.3428 | 0.2339 | [0.1724, 0.3920] | 0.1141 | 0.612 | 1.000 | pass |
| H4K8ac | pearson_log1p_cpm_1kb | 8 | 4 | 0.7386 | 0.7712 | [0.7636, 0.7729] | 0.0324 | 0.196 | 0.754 | pass |
| H4K8ac | zero_frac | 8 | 4 | 0.6820 | 0.6964 | [0.4748, 0.7318] | n/a | n/a | n/a | report |
| H4K8ac | q50_cpm | 8 | 4 | 0.0000 | 0.0000 | [0.0000, 0.5152] | n/a | n/a | n/a | report |
| H4K8ac | q90_cpm | 8 | 4 | 2.3993 | 2.7118 | [1.9457, 3.1108] | n/a | n/a | n/a | report |
| H4K8ac | q99_cpm | 8 | 4 | 6.4707 | 5.8403 | [3.8913, 6.8097] | n/a | n/a | n/a | report |
| H4K8ac | q999_cpm | 8 | 4 | 12.3687 | 11.1405 | [6.8674, 18.5434] | n/a | n/a | n/a | report |
| H4K91ac | acf_25bp | 8 | 3 | 0.7413 | 0.8084 | [0.6974, 0.9033] | 0.0615 | 0.848 | 1.000 | pass |
| H4K91ac | acf_100bp | 8 | 3 | 0.5432 | 0.5572 | [0.5568, 0.6745] | 0.0845 | 0.691 | 0.988 | pass |
| H4K91ac | acf_1kb | 8 | 3 | 0.2275 | 0.2786 | [0.2607, 0.4876] | 0.0862 | 0.485 | 0.952 | pass |
| H4K91ac | acf_10kb | 8 | 3 | 0.1588 | 0.2051 | [0.1812, 0.3188] | 0.0639 | 0.315 | 0.806 | pass |
| H4K91ac | acf_100kb | 8 | 3 | 0.1117 | 0.1571 | [0.1238, 0.1954] | 0.0371 | 0.412 | 0.909 | pass |
| H4K91ac | top1_share | 8 | 3 | 0.1048 | 0.1251 | [0.0820, 0.2510] | 0.0364 | 0.745 | 0.994 | pass |
| H4K91ac | gc_slope | 8 | 3 | 8.2740 | 9.5658 | [7.9217, 19.9642] | 2.5274 | 0.727 | 0.988 | pass |
| H4K91ac | map_slope | 8 | 3 | -0.6578 | -0.7095 | [-1.2321, -0.6758] | 0.2155 | 0.152 | 0.533 | pass |
| H4K91ac | w1_log1p_cpm_25bp | 8 | 3 | 0.1016 | 0.1475 | [0.1240, 0.1725] | 0.0493 | 0.248 | 0.721 | pass |
| H4K91ac | w1_log1p_cpm_1kb | 8 | 3 | 0.5040 | 0.7452 | [0.5582, 0.8341] | 0.2099 | 0.648 | 0.988 | pass |
| H4K91ac | pearson_log1p_cpm_1kb | 8 | 3 | 0.7039 | 0.6256 | [0.5430, 0.6454] | 0.0935 | 0.079 | 0.339 | pass |
| H4K91ac | zero_frac | 8 | 3 | 0.5326 | 0.6317 | [0.4438, 0.7004] | n/a | n/a | n/a | report |
| H4K91ac | q50_cpm | 8 | 3 | 0.0000 | 0.0000 | [0.0000, 0.5001] | n/a | n/a | n/a | report |
| H4K91ac | q90_cpm | 8 | 3 | 2.1245 | 1.6669 | [1.6589, 2.4045] | n/a | n/a | n/a | report |
| H4K91ac | q99_cpm | 8 | 3 | 5.3459 | 6.6304 | [4.1636, 10.3621] | n/a | n/a | n/a | report |
| H4K91ac | q999_cpm | 8 | 3 | 10.9599 | 13.2608 | [8.3271, 30.4233] | n/a | n/a | n/a | report |
| chipseq-control | acf_25bp | 36 | 35 | 0.3309 | 0.3187 | [0.1365, 0.6829] | 0.0533 | 0.332 | 0.936 | pass |
| chipseq-control | acf_100bp | 36 | 35 | 0.2194 | 0.1817 | [0.1048, 0.3945] | 0.0238 | 0.615 | 1.000 | pass |
| chipseq-control | acf_1kb | 36 | 35 | 0.0467 | 0.0490 | [0.0370, 0.1315] | 0.0148 | 0.013 | 0.093 | fail |
| chipseq-control | acf_10kb | 36 | 35 | 0.0398 | 0.0391 | [0.0294, 0.1006] | 0.0103 | 0.027 | 0.182 | pass |
| chipseq-control | acf_100kb | 36 | 35 | 0.0221 | 0.0237 | [0.0149, 0.0759] | 0.0097 | 0.013 | 0.093 | fail |
| chipseq-control | top1_share | 36 | 35 | 0.0715 | 0.0636 | [0.0505, 0.0832] | 0.0071 | 0.010 | 0.079 | fail |
| chipseq-control | gc_slope | 36 | 35 | 0.5073 | 0.3006 | [-2.8803, 8.0274] | 1.6938 | 0.005 | 0.044 | fail |
| chipseq-control | map_slope | 36 | 35 | -0.6757 | -0.7382 | [-0.9354, -0.4708] | 0.0570 | 0.076 | 0.415 | pass |
| chipseq-control | w1_log1p_cpm_25bp | 36 | 35 | 0.1269 | 0.1328 | [0.1092, 0.1757] | 0.0086 | 0.295 | 0.902 | pass |
| chipseq-control | w1_log1p_cpm_1kb | 36 | 35 | 0.1280 | 0.1482 | [0.1106, 0.2579] | 0.0418 | 0.010 | 0.076 | fail |
| chipseq-control | pearson_log1p_cpm_1kb | 36 | 35 | 0.5721 | 0.6686 | [0.5487, 0.7239] | 0.0789 | 0.000 | 0.005 | fail |
| chipseq-control | zero_frac | 36 | 35 | 0.6240 | 0.5627 | [0.4378, 0.6853] | n/a | n/a | n/a | report |
| chipseq-control | q50_cpm | 36 | 35 | 0.0000 | 0.0000 | [0.0000, 0.9702] | n/a | n/a | n/a | report |
| chipseq-control | q90_cpm | 36 | 35 | 2.1157 | 1.9469 | [1.5882, 2.8607] | n/a | n/a | n/a | report |
| chipseq-control | q99_cpm | 36 | 35 | 4.4374 | 3.8002 | [3.0089, 5.4507] | n/a | n/a | n/a | report |
| chipseq-control | q999_cpm | 36 | 35 | 5.9670 | 5.8381 | [4.1545, 7.5384] | n/a | n/a | n/a | report |

| assay | syn peak log SD | real peak log SD | syn background log SD | real background log SD |
|---|---|---|---|---|
| ATAC-seq | 0.566 | 0.351 | 0.549 | 0.124 |
| DNase-seq | 0.460 | 0.325 | 0.612 | 0.209 |
| H2AFZ | 0.664 | 0.337 | 0.558 | 0.202 |
| H2AK5ac | 0.529 | 0.376 | 0.908 | 0.439 |
| H2AK9ac | n/a | n/a | n/a | n/a |
| H2BK12ac | 0.467 | 0.358 | 0.827 | 0.406 |
| H2BK15ac | 0.267 | 0.603 | 0.535 | 0.498 |
| H2BK20ac | n/a | n/a | n/a | n/a |
| H3K14ac | 0.696 | 0.192 | 1.224 | 0.245 |
| H3K23ac | n/a | n/a | n/a | n/a |
| H3K23me2 | n/a | n/a | n/a | n/a |
| H3K27ac | 0.648 | 0.550 | 0.653 | 0.546 |
| H3K27me3 | 0.454 | 0.450 | 0.501 | 0.433 |
| H3K36me3 | 0.593 | 0.444 | 0.804 | 0.474 |
| H3K4ac | 0.551 | 0.523 | 0.716 | 0.397 |
| H3K4me1 | 0.553 | 0.546 | 0.998 | 0.522 |
| H3K4me2 | 0.840 | 0.431 | 1.202 | 0.485 |
| H3K4me3 | 0.626 | 0.696 | 0.705 | 0.625 |
| H3K56ac | 0.016 | 0.510 | 0.027 | 0.262 |
| H3K79me1 | 0.164 | 0.281 | 0.312 | 0.403 |
| H3K79me2 | 0.455 | 0.615 | 0.230 | 0.611 |
| H3K9me1 | n/a | n/a | n/a | n/a |
| H3K9me3 | 0.514 | 0.361 | 0.428 | 0.183 |
| H3T11ph | n/a | n/a | n/a | n/a |
| H4K12ac | n/a | n/a | n/a | n/a |
| H4K20me1 | n/a | n/a | n/a | n/a |
| H4K5ac | 0.294 | 0.734 | 0.313 | 0.643 |
| H4K8ac | 0.360 | 0.302 | 0.598 | 0.263 |
| H4K91ac | 0.466 | 0.564 | 0.743 | 0.467 |
| chipseq-control | 0.062 | 0.166 | 0.046 | 0.117 |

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
| ATAC-seq, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002001 | in | 2 | 1.000 | nearest settings |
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
Gate detail: failing assays ['DNase-seq', 'H3K36me3', 'H3K4me1', 'H3K9me3', 'chipseq-control']; missing high-weight none; short cells 0; failed components ['depth', 'dedup', 'mapq', 'readlen']; untested components none; unwired none.
Nearest settings (D27): 0.477 of tracks gated against real tracks at the nearest settings (37 cells; relaxed axes {'depth': 2, 'read length': 172, 'run type': 171}).

Ungated share: 0.000 (40 extrapolation cells)
Calibration: calibrated (qc2 calibrated, count model calibrated, effects calibrated)
Assays passing: 3 of 8 high-weight; 9 of 30 all
Gate: fail
