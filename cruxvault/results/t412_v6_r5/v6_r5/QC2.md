# QC v2 (set-level rule)

Synthetic `/project/compbio-lab/mfa76/t412/synth/v6_r5/tables/synth` against real `/project/compbio-lab/mfa76/t412/data/tables/eic_v1_3_2_c3` (uniform layer, fold of 15 experiments excluded), chromosomes chr21, seed 0, calibration `/project/compbio-lab/mfa76/t412/code_v6_C24r5/tools/t412/fits/qc2_calibration.json` (alpha 0.1). Per assay, the set of synthetic tracks is compared with the set of real training tracks, both thinned to the set depth; a statistic fails when its min-p adjusted p <= alpha.

| assay | high-weight | syn | gated | real | set log2 depth | validity | marginals | correlation | count model | pass |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | no | 4 | 4 | 4 | 24.75 | pass | pass | pass | fail | fail |
| DNase-seq | yes | 20 | 20 | 16 | 23.25 | pass | fail | pass | pass | fail |
| H2AFZ | no | 6 | 6 | 6 | 22.75 | pass | pass | pass | pass | pass |
| H2AK5ac | no | 4 | 4 | 4 | 24.50 | pass | pass | pass | pass | pass |
| H2AK9ac | no | 4 | 4 | 1 | 24.50 | pass | not run | not run | pass | fail |
| H2BK12ac | no | 6 | 6 | 4 | 24.25 | pass | pass | pass | fail | fail |
| H2BK15ac | no | 8 | 8 | 3 | 23.25 | pass | fail | pass | pass | fail |
| H2BK20ac | no | 6 | 6 | 2 | 24.00 | pass | not run | not run | fail | fail |
| H3K14ac | no | 2 | 2 | 4 | 23.75 | pass | not run | not run | pass | fail |
| H3K23ac | no | 2 | 2 | 2 | 24.50 | pass | not run | not run | pass | fail |
| H3K23me2 | no | 6 | 6 | 2 | 23.50 | pass | not run | not run | pass | fail |
| H3K27ac | yes | 36 | 36 | 17 | 23.00 | pass | pass | pass | pass | pass |
| H3K27me3 | yes | 36 | 36 | 10 | 23.25 | pass | pass | pass | pass | pass |
| H3K36me3 | yes | 36 | 36 | 15 | 23.00 | pass | fail | pass | pass | fail |
| H3K4ac | no | 6 | 6 | 5 | 24.00 | pass | pass | pass | pass | pass |
| H3K4me1 | yes | 36 | 36 | 13 | 22.75 | pass | fail | fail | pass | fail |
| H3K4me2 | no | 6 | 6 | 6 | 23.25 | pass | pass | pass | pass | pass |
| H3K4me3 | yes | 36 | 36 | 23 | 22.00 | pass | pass | pass | pass | pass |
| H3K56ac | no | 2 | 2 | 3 | 23.75 | pass | not run | not run | pass | fail |
| H3K79me1 | no | 2 | 2 | 4 | 24.25 | pass | not run | not run | pass | fail |
| H3K79me2 | no | 4 | 4 | 5 | 23.25 | pass | fail | pass | pass | fail |
| H3K9me1 | no | 8 | 8 | 2 | 23.00 | pass | not run | not run | pass | fail |
| H3K9me3 | yes | 36 | 36 | 13 | 22.75 | pass | fail | pass | pass | fail |
| H3T11ph | no | 6 | 6 | 1 | 24.75 | pass | not run | not run | pass | fail |
| H4K12ac | no | 6 | 6 | 1 | 22.25 | pass | not run | not run | pass | fail |
| H4K20me1 | no | 4 | 4 | 2 | 22.50 | pass | not run | not run | pass | fail |
| H4K5ac | no | 4 | 4 | 3 | 23.50 | pass | not run | not run | fail | fail |
| H4K8ac | no | 8 | 8 | 4 | 23.50 | pass | pass | pass | pass | pass |
| H4K91ac | no | 8 | 8 | 4 | 24.00 | pass | pass | pass | pass | pass |
| chipseq-control | yes | 36 | 36 | 35 | 23.25 | pass | fail | fail | fail | fail |

| assay | statistic | n syn | n real | syn median | real median | real 5-95 % | set distance | p | adjusted p | status |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | acf_25bp | 4 | 4 | 0.7185 | 0.5879 | [0.5639, 0.7813] | 0.1203 | 0.429 | 1.000 | pass |
| ATAC-seq | acf_100bp | 4 | 4 | 0.4830 | 0.4895 | [0.4097, 0.5483] | 0.0936 | 0.543 | 1.000 | pass |
| ATAC-seq | acf_1kb | 4 | 4 | 0.1562 | 0.1961 | [0.1473, 0.2541] | 0.0528 | 0.657 | 1.000 | pass |
| ATAC-seq | acf_10kb | 4 | 4 | 0.0610 | 0.0993 | [0.0725, 0.1198] | 0.0341 | 0.257 | 0.771 | pass |
| ATAC-seq | acf_100kb | 4 | 4 | 0.0351 | 0.0707 | [0.0391, 0.0857] | 0.0270 | 0.314 | 0.914 | pass |
| ATAC-seq | top1_share | 4 | 4 | 0.0874 | 0.1155 | [0.0746, 0.1874] | 0.0152 | 0.657 | 1.000 | pass |
| ATAC-seq | gc_slope | 4 | 4 | 2.4051 | 4.4881 | [3.2552, 5.0237] | 2.0175 | 0.200 | 0.686 | pass |
| ATAC-seq | map_slope | 4 | 4 | -0.2544 | 0.0212 | [-0.0489, 0.0664] | 0.2381 | 0.029 | 0.143 | pass |
| ATAC-seq | w1_log1p_cpm_25bp | 4 | 4 | 0.0694 | 0.0473 | [0.0464, 0.0780] | 0.0188 | 0.286 | 0.786 | pass |
| ATAC-seq | w1_log1p_cpm_1kb | 4 | 4 | 0.1587 | 0.1545 | [0.1216, 0.1881] | 0.1014 | 0.714 | 1.000 | pass |
| ATAC-seq | pearson_log1p_cpm_1kb | 4 | 4 | 0.6718 | 0.7359 | [0.7021, 0.7595] | 0.0445 | 0.357 | 0.943 | pass |
| ATAC-seq | zero_frac | 4 | 4 | 0.4010 | 0.3730 | [0.3224, 0.4043] | n/a | n/a | n/a | report |
| ATAC-seq | q50_cpm | 4 | 4 | 0.5803 | 0.4985 | [0.4916, 0.5279] | n/a | n/a | n/a | report |
| ATAC-seq | q90_cpm | 4 | 4 | 1.7527 | 1.4956 | [1.4749, 1.5837] | n/a | n/a | n/a | report |
| ATAC-seq | q99_cpm | 4 | 4 | 3.7993 | 4.1342 | [3.5216, 5.7006] | n/a | n/a | n/a | report |
| ATAC-seq | q999_cpm | 4 | 4 | 9.8923 | 14.7201 | [8.0198, 25.8569] | n/a | n/a | n/a | report |
| DNase-seq | acf_25bp | 20 | 16 | 0.4825 | 0.4402 | [0.2919, 0.5827] | 0.0727 | 0.121 | 0.538 | pass |
| DNase-seq | acf_100bp | 20 | 16 | 0.3405 | 0.3747 | [0.2430, 0.4897] | 0.0237 | 0.629 | 1.000 | pass |
| DNase-seq | acf_1kb | 20 | 16 | 0.1259 | 0.1265 | [0.0722, 0.2461] | 0.0147 | 0.641 | 1.000 | pass |
| DNase-seq | acf_10kb | 20 | 16 | 0.0677 | 0.0536 | [0.0321, 0.1421] | 0.0200 | 0.069 | 0.358 | pass |
| DNase-seq | acf_100kb | 20 | 16 | 0.0494 | 0.0335 | [0.0192, 0.0983] | 0.0142 | 0.067 | 0.348 | pass |
| DNase-seq | top1_share | 20 | 16 | 0.1310 | 0.2127 | [0.1156, 0.3275] | 0.0789 | 0.001 | 0.006 | fail |
| DNase-seq | gc_slope | 20 | 16 | 4.7447 | 3.7800 | [1.0346, 5.9019] | 0.9194 | 0.112 | 0.508 | pass |
| DNase-seq | map_slope | 20 | 16 | -0.7848 | -0.7421 | [-0.8851, -0.5524] | 0.0757 | 0.048 | 0.262 | pass |
| DNase-seq | w1_log1p_cpm_25bp | 20 | 16 | 0.0524 | 0.0581 | [0.0368, 0.1078] | 0.0089 | 0.310 | 0.889 | pass |
| DNase-seq | w1_log1p_cpm_1kb | 20 | 16 | 0.2191 | 0.2254 | [0.1642, 0.3224] | 0.0368 | 0.426 | 0.973 | pass |
| DNase-seq | pearson_log1p_cpm_1kb | 20 | 16 | 0.6130 | 0.6119 | [0.5505, 0.6710] | 0.0138 | 0.739 | 1.000 | pass |
| DNase-seq | zero_frac | 20 | 16 | 0.6827 | 0.6817 | [0.6468, 0.7645] | n/a | n/a | n/a | report |
| DNase-seq | q50_cpm | 20 | 16 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| DNase-seq | q90_cpm | 20 | 16 | 1.5136 | 1.4250 | [1.3441, 2.0219] | n/a | n/a | n/a | report |
| DNase-seq | q99_cpm | 20 | 16 | 6.1487 | 6.9484 | [5.5951, 9.7930] | n/a | n/a | n/a | report |
| DNase-seq | q999_cpm | 20 | 16 | 15.3400 | 29.9402 | [12.8709, 51.0930] | n/a | n/a | n/a | report |
| H2AFZ | acf_25bp | 6 | 6 | 0.5014 | 0.4378 | [0.3002, 0.7153] | 0.0572 | 0.861 | 1.000 | pass |
| H2AFZ | acf_100bp | 6 | 6 | 0.3217 | 0.3429 | [0.2028, 0.4128] | 0.0537 | 1.000 | 1.000 | pass |
| H2AFZ | acf_1kb | 6 | 6 | 0.1388 | 0.1434 | [0.0503, 0.2278] | 0.0257 | 0.697 | 1.000 | pass |
| H2AFZ | acf_10kb | 6 | 6 | 0.0591 | 0.0713 | [0.0311, 0.1421] | 0.0293 | 0.299 | 0.936 | pass |
| H2AFZ | acf_100kb | 6 | 6 | 0.0344 | 0.0441 | [0.0187, 0.0980] | 0.0234 | 0.229 | 0.856 | pass |
| H2AFZ | top1_share | 6 | 6 | 0.1607 | 0.1373 | [0.1117, 0.1870] | 0.0165 | 0.558 | 1.000 | pass |
| H2AFZ | gc_slope | 6 | 6 | 3.7115 | 3.3274 | [0.7178, 17.6217] | 3.3065 | 0.567 | 1.000 | pass |
| H2AFZ | map_slope | 6 | 6 | -0.7651 | -0.7380 | [-0.9050, -0.6586] | 0.0474 | 0.697 | 1.000 | pass |
| H2AFZ | w1_log1p_cpm_25bp | 6 | 6 | 0.0770 | 0.0759 | [0.0659, 0.1558] | 0.0181 | 0.919 | 1.000 | pass |
| H2AFZ | w1_log1p_cpm_1kb | 6 | 6 | 0.3624 | 0.4377 | [0.3477, 0.5534] | 0.0560 | 0.786 | 1.000 | pass |
| H2AFZ | pearson_log1p_cpm_1kb | 6 | 6 | 0.4945 | 0.4637 | [0.3583, 0.5187] | 0.0488 | 0.189 | 0.802 | pass |
| H2AFZ | zero_frac | 6 | 6 | 0.7911 | 0.7510 | [0.6408, 0.7923] | n/a | n/a | n/a | report |
| H2AFZ | q50_cpm | 6 | 6 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H2AFZ | q90_cpm | 6 | 6 | 2.2949 | 2.2673 | [1.7678, 2.4330] | n/a | n/a | n/a | report |
| H2AFZ | q99_cpm | 6 | 6 | 7.7757 | 6.8018 | [5.0450, 8.3403] | n/a | n/a | n/a | report |
| H2AFZ | q999_cpm | 6 | 6 | 17.3760 | 15.1270 | [11.2946, 21.6011] | n/a | n/a | n/a | report |
| H2AK5ac | acf_25bp | 4 | 4 | 0.8537 | 0.7785 | [0.6328, 0.8759] | 0.0834 | 0.371 | 0.986 | pass |
| H2AK5ac | acf_100bp | 4 | 4 | 0.6666 | 0.6474 | [0.4996, 0.6824] | 0.0714 | 0.771 | 1.000 | pass |
| H2AK5ac | acf_1kb | 4 | 4 | 0.3402 | 0.3624 | [0.3093, 0.4909] | 0.0410 | 0.771 | 1.000 | pass |
| H2AK5ac | acf_10kb | 4 | 4 | 0.2430 | 0.2737 | [0.2448, 0.3739] | 0.0458 | 0.543 | 1.000 | pass |
| H2AK5ac | acf_100kb | 4 | 4 | 0.1808 | 0.2043 | [0.1700, 0.2551] | 0.0278 | 0.771 | 1.000 | pass |
| H2AK5ac | top1_share | 4 | 4 | 0.0961 | 0.1037 | [0.0668, 0.1845] | 0.0295 | 1.000 | 1.000 | pass |
| H2AK5ac | gc_slope | 4 | 4 | 9.6167 | 11.3308 | [9.2104, 18.6663] | 3.2291 | 0.543 | 1.000 | pass |
| H2AK5ac | map_slope | 4 | 4 | -0.6823 | -0.8121 | [-1.0904, -0.6118] | 0.1562 | 0.657 | 1.000 | pass |
| H2AK5ac | w1_log1p_cpm_25bp | 4 | 4 | 0.0880 | 0.1151 | [0.0920, 0.1287] | 0.0232 | 0.457 | 0.986 | pass |
| H2AK5ac | w1_log1p_cpm_1kb | 4 | 4 | 0.2382 | 0.3836 | [0.3646, 0.8480] | 0.2232 | 0.186 | 0.786 | pass |
| H2AK5ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.7817 | 0.8021 | [0.6724, 0.8159] | 0.0437 | 0.414 | 0.986 | pass |
| H2AK5ac | zero_frac | 4 | 4 | 0.5419 | 0.5634 | [0.3988, 0.6675] | n/a | n/a | n/a | report |
| H2AK5ac | q50_cpm | 4 | 4 | 0.0000 | 0.0000 | [0.0000, 0.3341] | n/a | n/a | n/a | report |
| H2AK5ac | q90_cpm | 4 | 4 | 1.9755 | 2.1007 | [1.9739, 2.1793] | n/a | n/a | n/a | report |
| H2AK5ac | q99_cpm | 4 | 4 | 5.1738 | 5.5763 | [4.1028, 8.3212] | n/a | n/a | n/a | report |
| H2AK5ac | q999_cpm | 4 | 4 | 9.6362 | 10.4268 | [5.9834, 20.3477] | n/a | n/a | n/a | report |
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
| H2BK12ac | acf_25bp | 6 | 4 | 0.8491 | 0.7601 | [0.7012, 0.8376] | 0.0656 | 0.271 | 0.857 | pass |
| H2BK12ac | acf_100bp | 6 | 4 | 0.6239 | 0.5700 | [0.4435, 0.5945] | 0.0953 | 0.219 | 0.771 | pass |
| H2BK12ac | acf_1kb | 6 | 4 | 0.3098 | 0.2910 | [0.2004, 0.3406] | 0.0316 | 0.776 | 1.000 | pass |
| H2BK12ac | acf_10kb | 6 | 4 | 0.2092 | 0.2014 | [0.1494, 0.2545] | 0.0112 | 0.971 | 1.000 | pass |
| H2BK12ac | acf_100kb | 6 | 4 | 0.1561 | 0.1366 | [0.1097, 0.1798] | 0.0159 | 0.648 | 1.000 | pass |
| H2BK12ac | top1_share | 6 | 4 | 0.1273 | 0.1103 | [0.0785, 0.1563] | 0.0188 | 0.576 | 0.995 | pass |
| H2BK12ac | gc_slope | 6 | 4 | 14.7315 | 16.3695 | [9.2977, 21.3048] | 1.9626 | 0.786 | 1.000 | pass |
| H2BK12ac | map_slope | 6 | 4 | -0.7823 | -0.8031 | [-0.8121, -0.7605] | 0.0655 | 0.400 | 0.967 | pass |
| H2BK12ac | w1_log1p_cpm_25bp | 6 | 4 | 0.0835 | 0.1056 | [0.0891, 0.1365] | 0.0237 | 0.210 | 0.748 | pass |
| H2BK12ac | w1_log1p_cpm_1kb | 6 | 4 | 0.2799 | 0.4913 | [0.4802, 0.5416] | 0.1746 | 0.200 | 0.724 | pass |
| H2BK12ac | pearson_log1p_cpm_1kb | 6 | 4 | 0.7866 | 0.7635 | [0.7430, 0.7778] | 0.0277 | 0.205 | 0.738 | pass |
| H2BK12ac | zero_frac | 6 | 4 | 0.5975 | 0.6006 | [0.4843, 0.6705] | n/a | n/a | n/a | report |
| H2BK12ac | q50_cpm | 6 | 4 | 0.0000 | 0.0000 | [0.0000, 0.5156] | n/a | n/a | n/a | report |
| H2BK12ac | q90_cpm | 6 | 4 | 2.1016 | 1.8240 | [1.7650, 2.3997] | n/a | n/a | n/a | report |
| H2BK12ac | q99_cpm | 6 | 4 | 6.3698 | 5.7607 | [4.4581, 7.9923] | n/a | n/a | n/a | report |
| H2BK12ac | q999_cpm | 6 | 4 | 12.7257 | 11.4449 | [7.1511, 16.2347] | n/a | n/a | n/a | report |
| H2BK15ac | acf_25bp | 8 | 3 | 0.6605 | 0.6572 | [0.3741, 0.7976] | 0.0796 | 0.709 | 1.000 | pass |
| H2BK15ac | acf_100bp | 8 | 3 | 0.4439 | 0.3795 | [0.2089, 0.5500] | 0.0719 | 0.945 | 1.000 | pass |
| H2BK15ac | acf_1kb | 8 | 3 | 0.2339 | 0.1937 | [0.1028, 0.3961] | 0.0725 | 0.558 | 1.000 | pass |
| H2BK15ac | acf_10kb | 8 | 3 | 0.1618 | 0.1443 | [0.0767, 0.2938] | 0.0548 | 0.582 | 1.000 | pass |
| H2BK15ac | acf_100kb | 8 | 3 | 0.1076 | 0.1060 | [0.0525, 0.1910] | 0.0331 | 0.697 | 1.000 | pass |
| H2BK15ac | top1_share | 8 | 3 | 0.1506 | 0.1413 | [0.1013, 0.1599] | 0.0096 | 0.909 | 1.000 | pass |
| H2BK15ac | gc_slope | 8 | 3 | 9.0002 | 7.1941 | [6.3445, 12.5433] | 2.0846 | 0.533 | 1.000 | pass |
| H2BK15ac | map_slope | 8 | 3 | -0.7682 | -0.8930 | [-0.9865, -0.5970] | 0.1644 | 0.006 | 0.048 | fail |
| H2BK15ac | w1_log1p_cpm_25bp | 8 | 3 | 0.0720 | 0.0824 | [0.0748, 0.0867] | 0.0177 | 0.921 | 1.000 | pass |
| H2BK15ac | w1_log1p_cpm_1kb | 8 | 3 | 0.2501 | 0.4941 | [0.4743, 0.6343] | 0.2306 | 0.127 | 0.606 | pass |
| H2BK15ac | pearson_log1p_cpm_1kb | 8 | 3 | 0.6760 | 0.5278 | [0.5236, 0.5356] | 0.1370 | 0.024 | 0.158 | pass |
| H2BK15ac | zero_frac | 8 | 3 | 0.7525 | 0.7249 | [0.7095, 0.7652] | n/a | n/a | n/a | report |
| H2BK15ac | q50_cpm | 8 | 3 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H2BK15ac | q90_cpm | 8 | 3 | 2.1220 | 1.9484 | [1.8952, 2.4035] | n/a | n/a | n/a | report |
| H2BK15ac | q99_cpm | 8 | 3 | 7.7450 | 7.5572 | [6.0165, 8.4861] | n/a | n/a | n/a | report |
| H2BK15ac | q999_cpm | 8 | 3 | 14.9405 | 13.2251 | [10.0904, 16.7833] | n/a | n/a | n/a | report |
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
| H3K14ac | acf_25bp | 2 | 4 | 0.7305 | 0.6699 | [0.6041, 0.7118] | n/a | n/a | n/a | not run |
| H3K14ac | acf_100bp | 2 | 4 | 0.4692 | 0.4987 | [0.4403, 0.5388] | n/a | n/a | n/a | not run |
| H3K14ac | acf_1kb | 2 | 4 | 0.2179 | 0.2661 | [0.2053, 0.3598] | n/a | n/a | n/a | not run |
| H3K14ac | acf_10kb | 2 | 4 | 0.1502 | 0.1866 | [0.1406, 0.2605] | n/a | n/a | n/a | not run |
| H3K14ac | acf_100kb | 2 | 4 | 0.1179 | 0.1450 | [0.1098, 0.1871] | n/a | n/a | n/a | not run |
| H3K14ac | top1_share | 2 | 4 | 0.1320 | 0.1359 | [0.1050, 0.1645] | n/a | n/a | n/a | not run |
| H3K14ac | gc_slope | 2 | 4 | 9.8013 | 15.9534 | [7.8742, 22.3067] | n/a | n/a | n/a | not run |
| H3K14ac | map_slope | 2 | 4 | -0.6687 | -0.8699 | [-1.0410, -0.7869] | n/a | n/a | n/a | not run |
| H3K14ac | w1_log1p_cpm_25bp | 2 | 4 | 0.0749 | 0.0622 | [0.0470, 0.0851] | n/a | n/a | n/a | not run |
| H3K14ac | w1_log1p_cpm_1kb | 2 | 4 | 0.2919 | 0.2232 | [0.1947, 0.3298] | n/a | n/a | n/a | not run |
| H3K14ac | pearson_log1p_cpm_1kb | 2 | 4 | 0.7363 | 0.7628 | [0.5997, 0.7904] | n/a | n/a | n/a | not run |
| H3K14ac | zero_frac | 2 | 4 | 0.6492 | 0.6924 | [0.6344, 0.7175] | n/a | n/a | n/a | report |
| H3K14ac | q50_cpm | 2 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K14ac | q90_cpm | 2 | 4 | 2.6157 | 2.3395 | [2.1757, 2.5858] | n/a | n/a | n/a | report |
| H3K14ac | q99_cpm | 2 | 4 | 6.7419 | 6.9585 | [5.6721, 7.7573] | n/a | n/a | n/a | report |
| H3K14ac | q999_cpm | 2 | 4 | 13.9996 | 14.3096 | [10.3043, 17.9484] | n/a | n/a | n/a | report |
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
| H3K27ac | acf_25bp | 36 | 17 | 0.4855 | 0.4600 | [0.2469, 0.7027] | 0.0448 | 0.583 | 0.996 | pass |
| H3K27ac | acf_100bp | 36 | 17 | 0.3300 | 0.3906 | [0.2131, 0.6558] | 0.0389 | 0.781 | 1.000 | pass |
| H3K27ac | acf_1kb | 36 | 17 | 0.1389 | 0.1694 | [0.0974, 0.4617] | 0.0470 | 0.256 | 0.811 | pass |
| H3K27ac | acf_10kb | 36 | 17 | 0.0701 | 0.0896 | [0.0495, 0.1840] | 0.0189 | 0.257 | 0.814 | pass |
| H3K27ac | acf_100kb | 36 | 17 | 0.0496 | 0.0648 | [0.0266, 0.0954] | 0.0109 | 0.439 | 0.967 | pass |
| H3K27ac | top1_share | 36 | 17 | 0.1500 | 0.1840 | [0.0841, 0.4890] | 0.0435 | 0.211 | 0.738 | pass |
| H3K27ac | gc_slope | 36 | 17 | 5.3855 | 5.4186 | [0.1592, 10.3604] | 1.2042 | 0.245 | 0.790 | pass |
| H3K27ac | map_slope | 36 | 17 | -0.6682 | -0.6843 | [-0.9439, -0.5379] | 0.0339 | 0.695 | 1.000 | pass |
| H3K27ac | w1_log1p_cpm_25bp | 36 | 17 | 0.1211 | 0.1409 | [0.1069, 0.1843] | 0.0162 | 0.181 | 0.682 | pass |
| H3K27ac | w1_log1p_cpm_1kb | 36 | 17 | 0.2982 | 0.4111 | [0.2911, 1.0576] | 0.0926 | 0.408 | 0.952 | pass |
| H3K27ac | pearson_log1p_cpm_1kb | 36 | 17 | 0.5272 | 0.4945 | [0.3955, 0.5562] | 0.0378 | 0.030 | 0.179 | pass |
| H3K27ac | zero_frac | 36 | 17 | 0.7276 | 0.6758 | [0.5432, 0.8354] | n/a | n/a | n/a | report |
| H3K27ac | q50_cpm | 36 | 17 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K27ac | q90_cpm | 36 | 17 | 2.0369 | 2.0164 | [1.2941, 2.4056] | n/a | n/a | n/a | report |
| H3K27ac | q99_cpm | 36 | 17 | 6.6263 | 6.8699 | [4.0363, 11.2070] | n/a | n/a | n/a | report |
| H3K27ac | q999_cpm | 36 | 17 | 17.4634 | 23.2421 | [8.4692, 70.2639] | n/a | n/a | n/a | report |
| H3K27me3 | acf_25bp | 36 | 10 | 0.5201 | 0.4124 | [0.2857, 0.6969] | 0.0682 | 0.349 | 0.908 | pass |
| H3K27me3 | acf_100bp | 36 | 10 | 0.3872 | 0.2922 | [0.1773, 0.6133] | 0.0572 | 0.514 | 0.987 | pass |
| H3K27me3 | acf_1kb | 36 | 10 | 0.1669 | 0.1554 | [0.0696, 0.4251] | 0.0396 | 0.582 | 0.996 | pass |
| H3K27me3 | acf_10kb | 36 | 10 | 0.1205 | 0.1034 | [0.0501, 0.3260] | 0.0357 | 0.340 | 0.899 | pass |
| H3K27me3 | acf_100kb | 36 | 10 | 0.0828 | 0.0670 | [0.0275, 0.2067] | 0.0249 | 0.286 | 0.837 | pass |
| H3K27me3 | top1_share | 36 | 10 | 0.0984 | 0.1024 | [0.0708, 0.1917] | 0.0136 | 0.474 | 0.978 | pass |
| H3K27me3 | gc_slope | 36 | 10 | 6.8948 | 7.6012 | [1.0470, 12.1864] | 1.1149 | 0.593 | 0.997 | pass |
| H3K27me3 | map_slope | 36 | 10 | -0.6686 | -0.7436 | [-1.0047, -0.5778] | 0.0853 | 0.076 | 0.383 | pass |
| H3K27me3 | w1_log1p_cpm_25bp | 36 | 10 | 0.1119 | 0.0913 | [0.0743, 0.1848] | 0.0129 | 0.403 | 0.944 | pass |
| H3K27me3 | w1_log1p_cpm_1kb | 36 | 10 | 0.1688 | 0.1615 | [0.1265, 0.8525] | 0.0853 | 0.441 | 0.962 | pass |
| H3K27me3 | pearson_log1p_cpm_1kb | 36 | 10 | 0.6266 | 0.5831 | [0.5136, 0.6854] | 0.0308 | 0.144 | 0.587 | pass |
| H3K27me3 | zero_frac | 36 | 10 | 0.6309 | 0.6865 | [0.5046, 0.7435] | n/a | n/a | n/a | report |
| H3K27me3 | q50_cpm | 36 | 10 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K27me3 | q90_cpm | 36 | 10 | 2.1677 | 2.0592 | [1.5451, 2.9551] | n/a | n/a | n/a | report |
| H3K27me3 | q99_cpm | 36 | 10 | 5.2063 | 5.5682 | [4.2825, 8.6561] | n/a | n/a | n/a | report |
| H3K27me3 | q999_cpm | 36 | 10 | 10.3474 | 10.8817 | [6.8450, 24.9748] | n/a | n/a | n/a | report |
| H3K36me3 | acf_25bp | 36 | 15 | 0.4717 | 0.4927 | [0.2435, 0.6670] | 0.0991 | 0.113 | 0.459 | pass |
| H3K36me3 | acf_100bp | 36 | 15 | 0.3718 | 0.3464 | [0.1937, 0.5912] | 0.1006 | 0.161 | 0.582 | pass |
| H3K36me3 | acf_1kb | 36 | 15 | 0.2057 | 0.2173 | [0.0896, 0.4774] | 0.0604 | 0.437 | 0.945 | pass |
| H3K36me3 | acf_10kb | 36 | 15 | 0.1558 | 0.1623 | [0.0686, 0.3679] | 0.0385 | 0.556 | 0.985 | pass |
| H3K36me3 | acf_100kb | 36 | 15 | 0.0844 | 0.0872 | [0.0351, 0.1719] | 0.0270 | 0.272 | 0.793 | pass |
| H3K36me3 | top1_share | 36 | 15 | 0.1070 | 0.1247 | [0.0718, 0.2049] | 0.0152 | 0.497 | 0.974 | pass |
| H3K36me3 | gc_slope | 36 | 15 | 6.5922 | 6.8900 | [-0.6275, 10.5850] | 1.4245 | 0.235 | 0.737 | pass |
| H3K36me3 | map_slope | 36 | 15 | -0.6380 | -0.7544 | [-0.9455, -0.5871] | 0.1083 | 0.004 | 0.026 | fail |
| H3K36me3 | w1_log1p_cpm_25bp | 36 | 15 | 0.1061 | 0.0930 | [0.0748, 0.1933] | 0.0118 | 0.360 | 0.894 | pass |
| H3K36me3 | w1_log1p_cpm_1kb | 36 | 15 | 0.2844 | 0.3509 | [0.2440, 0.7378] | 0.1409 | 0.288 | 0.815 | pass |
| H3K36me3 | pearson_log1p_cpm_1kb | 36 | 15 | 0.5793 | 0.5879 | [0.4586, 0.6381] | 0.0219 | 0.556 | 0.985 | pass |
| H3K36me3 | zero_frac | 36 | 15 | 0.6874 | 0.7189 | [0.5501, 0.7980] | n/a | n/a | n/a | report |
| H3K36me3 | q50_cpm | 36 | 15 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K36me3 | q90_cpm | 36 | 15 | 1.9704 | 2.0162 | [1.5247, 2.7636] | n/a | n/a | n/a | report |
| H3K36me3 | q99_cpm | 36 | 15 | 5.9743 | 6.6484 | [4.3698, 11.2906] | n/a | n/a | n/a | report |
| H3K36me3 | q999_cpm | 36 | 15 | 10.1909 | 12.0659 | [6.2561, 19.7873] | n/a | n/a | n/a | report |
| H3K4ac | acf_25bp | 6 | 5 | 0.7093 | 0.7306 | [0.5817, 0.8498] | 0.0800 | 0.771 | 1.000 | pass |
| H3K4ac | acf_100bp | 6 | 5 | 0.3947 | 0.5440 | [0.4449, 0.6546] | 0.1480 | 0.199 | 0.758 | pass |
| H3K4ac | acf_1kb | 6 | 5 | 0.1587 | 0.2825 | [0.1853, 0.4772] | 0.1091 | 0.182 | 0.727 | pass |
| H3K4ac | acf_10kb | 6 | 5 | 0.1103 | 0.2146 | [0.1391, 0.3152] | 0.0781 | 0.121 | 0.574 | pass |
| H3K4ac | acf_100kb | 6 | 5 | 0.0791 | 0.1433 | [0.1068, 0.1983] | 0.0492 | 0.123 | 0.576 | pass |
| H3K4ac | top1_share | 6 | 5 | 0.0877 | 0.1087 | [0.0624, 0.2260] | 0.0449 | 0.162 | 0.682 | pass |
| H3K4ac | gc_slope | 6 | 5 | 6.3330 | 10.6895 | [8.2802, 17.1274] | 5.4637 | 0.028 | 0.186 | pass |
| H3K4ac | map_slope | 6 | 5 | -0.7348 | -0.7455 | [-1.0856, -0.6591] | 0.1116 | 0.673 | 1.000 | pass |
| H3K4ac | w1_log1p_cpm_25bp | 6 | 5 | 0.0988 | 0.1281 | [0.1178, 0.1645] | 0.0248 | 0.433 | 0.968 | pass |
| H3K4ac | w1_log1p_cpm_1kb | 6 | 5 | 0.3558 | 0.4232 | [0.3656, 0.8536] | 0.1511 | 0.818 | 1.000 | pass |
| H3K4ac | pearson_log1p_cpm_1kb | 6 | 5 | 0.6851 | 0.7650 | [0.5792, 0.7811] | 0.0799 | 0.041 | 0.258 | pass |
| H3K4ac | zero_frac | 6 | 5 | 0.5643 | 0.6174 | [0.3970, 0.7202] | n/a | n/a | n/a | report |
| H3K4ac | q50_cpm | 6 | 5 | 0.0000 | 0.0000 | [0.0000, 0.3818] | n/a | n/a | n/a | report |
| H3K4ac | q90_cpm | 6 | 5 | 2.0272 | 1.9833 | [1.9070, 2.3303] | n/a | n/a | n/a | report |
| H3K4ac | q99_cpm | 6 | 5 | 5.0249 | 5.7197 | [3.8592, 10.1490] | n/a | n/a | n/a | report |
| H3K4ac | q999_cpm | 6 | 5 | 8.2876 | 11.4395 | [5.6535, 26.0712] | n/a | n/a | n/a | report |
| H3K4me1 | acf_25bp | 36 | 13 | 0.4564 | 0.4807 | [0.1777, 0.6709] | 0.0517 | 0.730 | 1.000 | pass |
| H3K4me1 | acf_100bp | 36 | 13 | 0.3474 | 0.3455 | [0.1470, 0.6242] | 0.0497 | 0.744 | 1.000 | pass |
| H3K4me1 | acf_1kb | 36 | 13 | 0.1880 | 0.1974 | [0.0695, 0.4307] | 0.0281 | 0.930 | 1.000 | pass |
| H3K4me1 | acf_10kb | 36 | 13 | 0.1103 | 0.1009 | [0.0430, 0.2309] | 0.0114 | 0.997 | 1.000 | pass |
| H3K4me1 | acf_100kb | 36 | 13 | 0.0729 | 0.0617 | [0.0183, 0.1558] | 0.0114 | 0.901 | 1.000 | pass |
| H3K4me1 | top1_share | 36 | 13 | 0.1200 | 0.1581 | [0.0677, 0.3260] | 0.0528 | 0.005 | 0.033 | fail |
| H3K4me1 | gc_slope | 36 | 13 | 5.3058 | 4.9162 | [-1.0913, 12.5298] | 1.7521 | 0.140 | 0.580 | pass |
| H3K4me1 | map_slope | 36 | 13 | -0.6989 | -0.7626 | [-0.9797, -0.4951] | 0.0928 | 0.031 | 0.171 | pass |
| H3K4me1 | w1_log1p_cpm_25bp | 36 | 13 | 0.0924 | 0.0926 | [0.0707, 0.2163] | 0.0179 | 0.235 | 0.779 | pass |
| H3K4me1 | w1_log1p_cpm_1kb | 36 | 13 | 0.4716 | 0.4530 | [0.3816, 0.8062] | 0.0438 | 0.927 | 1.000 | pass |
| H3K4me1 | pearson_log1p_cpm_1kb | 36 | 13 | 0.5245 | 0.4499 | [0.4024, 0.5086] | 0.0704 | 0.001 | 0.011 | fail |
| H3K4me1 | zero_frac | 36 | 13 | 0.7485 | 0.7747 | [0.5997, 0.8206] | n/a | n/a | n/a | report |
| H3K4me1 | q50_cpm | 36 | 13 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me1 | q90_cpm | 36 | 13 | 2.2712 | 2.0726 | [1.3587, 2.6793] | n/a | n/a | n/a | report |
| H3K4me1 | q99_cpm | 36 | 13 | 6.6285 | 7.6284 | [4.0207, 14.1034] | n/a | n/a | n/a | report |
| H3K4me1 | q999_cpm | 36 | 13 | 11.7921 | 15.2568 | [6.1618, 37.4806] | n/a | n/a | n/a | report |
| H3K4me2 | acf_25bp | 6 | 6 | 0.6625 | 0.7597 | [0.4433, 0.8374] | 0.0961 | 0.377 | 0.960 | pass |
| H3K4me2 | acf_100bp | 6 | 6 | 0.4966 | 0.6612 | [0.3308, 0.7941] | 0.1445 | 0.195 | 0.698 | pass |
| H3K4me2 | acf_1kb | 6 | 6 | 0.1751 | 0.3839 | [0.1654, 0.5053] | 0.1504 | 0.089 | 0.453 | pass |
| H3K4me2 | acf_10kb | 6 | 6 | 0.0679 | 0.1225 | [0.0655, 0.1442] | 0.0407 | 0.050 | 0.288 | pass |
| H3K4me2 | acf_100kb | 6 | 6 | 0.0504 | 0.0717 | [0.0429, 0.0901] | 0.0158 | 0.247 | 0.788 | pass |
| H3K4me2 | top1_share | 6 | 6 | 0.1732 | 0.3702 | [0.1913, 0.4937] | 0.1368 | 0.080 | 0.425 | pass |
| H3K4me2 | gc_slope | 6 | 6 | 5.4505 | 7.5937 | [4.7648, 8.0377] | 2.1251 | 0.188 | 0.684 | pass |
| H3K4me2 | map_slope | 6 | 6 | -0.6264 | -0.7203 | [-0.9869, -0.4513] | 0.1244 | 0.357 | 0.953 | pass |
| H3K4me2 | w1_log1p_cpm_25bp | 6 | 6 | 0.1186 | 0.1027 | [0.0773, 0.1427] | 0.0123 | 0.535 | 0.996 | pass |
| H3K4me2 | w1_log1p_cpm_1kb | 6 | 6 | 0.6443 | 0.3953 | [0.3390, 0.7696] | 0.1362 | 0.418 | 0.976 | pass |
| H3K4me2 | pearson_log1p_cpm_1kb | 6 | 6 | 0.5282 | 0.4512 | [0.4367, 0.4725] | 0.0741 | 0.043 | 0.252 | pass |
| H3K4me2 | zero_frac | 6 | 6 | 0.6718 | 0.7445 | [0.6451, 0.8398] | n/a | n/a | n/a | report |
| H3K4me2 | q50_cpm | 6 | 6 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me2 | q90_cpm | 6 | 6 | 2.2480 | 1.2036 | [1.1119, 1.8928] | n/a | n/a | n/a | report |
| H3K4me2 | q99_cpm | 6 | 6 | 6.1350 | 13.2395 | [7.3843, 15.5534] | n/a | n/a | n/a | report |
| H3K4me2 | q999_cpm | 6 | 6 | 21.8708 | 43.7614 | [22.4687, 61.6077] | n/a | n/a | n/a | report |
| H3K4me3 | acf_25bp | 36 | 23 | 0.4160 | 0.3503 | [0.1576, 0.6216] | 0.0808 | 0.115 | 0.510 | pass |
| H3K4me3 | acf_100bp | 36 | 23 | 0.3336 | 0.2742 | [0.1172, 0.5551] | 0.0570 | 0.354 | 0.934 | pass |
| H3K4me3 | acf_1kb | 36 | 23 | 0.1575 | 0.1377 | [0.0305, 0.3204] | 0.0377 | 0.364 | 0.941 | pass |
| H3K4me3 | acf_10kb | 36 | 23 | 0.0230 | 0.0212 | [0.0120, 0.0448] | 0.0026 | 0.912 | 1.000 | pass |
| H3K4me3 | acf_100kb | 36 | 23 | 0.0216 | 0.0187 | [0.0056, 0.0374] | 0.0042 | 0.340 | 0.924 | pass |
| H3K4me3 | top1_share | 36 | 23 | 0.3775 | 0.3364 | [0.1073, 0.7617] | 0.0647 | 0.319 | 0.907 | pass |
| H3K4me3 | gc_slope | 36 | 23 | 7.3786 | 6.7197 | [0.1475, 12.3057] | 1.7183 | 0.073 | 0.368 | pass |
| H3K4me3 | map_slope | 36 | 23 | -0.5457 | -0.6131 | [-0.8002, -0.4020] | 0.0500 | 0.257 | 0.830 | pass |
| H3K4me3 | w1_log1p_cpm_25bp | 36 | 23 | 0.1168 | 0.1392 | [0.0956, 0.1789] | 0.0239 | 0.018 | 0.108 | pass |
| H3K4me3 | w1_log1p_cpm_1kb | 36 | 23 | 0.5493 | 0.6033 | [0.4313, 1.3391] | 0.0975 | 0.278 | 0.857 | pass |
| H3K4me3 | pearson_log1p_cpm_1kb | 36 | 23 | 0.3741 | 0.3794 | [0.3015, 0.4519] | 0.0088 | 0.914 | 1.000 | pass |
| H3K4me3 | zero_frac | 36 | 23 | 0.8642 | 0.8608 | [0.7483, 0.9517] | n/a | n/a | n/a | report |
| H3K4me3 | q50_cpm | 36 | 23 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me3 | q90_cpm | 36 | 23 | 2.6286 | 2.4866 | [0.0000, 4.3217] | n/a | n/a | n/a | report |
| H3K4me3 | q99_cpm | 36 | 23 | 7.5425 | 7.5279 | [4.8573, 9.2076] | n/a | n/a | n/a | report |
| H3K4me3 | q999_cpm | 36 | 23 | 63.5503 | 49.7783 | [10.6474, 145.7105] | n/a | n/a | n/a | report |
| H3K56ac | acf_25bp | 2 | 3 | 0.5248 | 0.7179 | [0.5422, 0.8606] | n/a | n/a | n/a | not run |
| H3K56ac | acf_100bp | 2 | 3 | 0.2365 | 0.5153 | [0.3323, 0.6169] | n/a | n/a | n/a | not run |
| H3K56ac | acf_1kb | 2 | 3 | 0.0534 | 0.2318 | [0.1014, 0.2598] | n/a | n/a | n/a | not run |
| H3K56ac | acf_10kb | 2 | 3 | 0.0418 | 0.1483 | [0.0656, 0.1726] | n/a | n/a | n/a | not run |
| H3K56ac | acf_100kb | 2 | 3 | 0.0224 | 0.0985 | [0.0442, 0.1312] | n/a | n/a | n/a | not run |
| H3K56ac | top1_share | 2 | 3 | 0.0737 | 0.0775 | [0.0641, 0.1807] | n/a | n/a | n/a | not run |
| H3K56ac | gc_slope | 2 | 3 | 1.5147 | 5.4064 | [4.0824, 7.0398] | n/a | n/a | n/a | not run |
| H3K56ac | map_slope | 2 | 3 | -0.7636 | -0.7372 | [-1.0918, -0.5800] | n/a | n/a | n/a | not run |
| H3K56ac | w1_log1p_cpm_25bp | 2 | 3 | 0.1025 | 0.1422 | [0.1303, 0.1524] | n/a | n/a | n/a | not run |
| H3K56ac | w1_log1p_cpm_1kb | 2 | 3 | 0.2651 | 0.4010 | [0.3186, 0.4639] | n/a | n/a | n/a | not run |
| H3K56ac | pearson_log1p_cpm_1kb | 2 | 3 | 0.6026 | 0.6269 | [0.5520, 0.6343] | n/a | n/a | n/a | not run |
| H3K56ac | zero_frac | 2 | 3 | 0.5877 | 0.5433 | [0.4176, 0.6549] | n/a | n/a | n/a | report |
| H3K56ac | q50_cpm | 2 | 3 | 0.0000 | 0.0000 | [0.0000, 0.4789] | n/a | n/a | n/a | report |
| H3K56ac | q90_cpm | 2 | 3 | 2.3383 | 2.1286 | [2.0103, 2.3257] | n/a | n/a | n/a | report |
| H3K56ac | q99_cpm | 2 | 3 | 4.0482 | 3.9943 | [3.7520, 6.7379] | n/a | n/a | n/a | report |
| H3K56ac | q999_cpm | 2 | 3 | 6.3864 | 7.9886 | [6.0671, 21.9271] | n/a | n/a | n/a | report |
| H3K79me1 | acf_25bp | 2 | 4 | 0.8931 | 0.8350 | [0.7832, 0.8842] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100bp | 2 | 4 | 0.7034 | 0.6488 | [0.5654, 0.7580] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_1kb | 2 | 4 | 0.3624 | 0.3404 | [0.2606, 0.5457] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_10kb | 2 | 4 | 0.2759 | 0.2499 | [0.2100, 0.4652] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100kb | 2 | 4 | 0.1918 | 0.1620 | [0.1349, 0.2624] | n/a | n/a | n/a | not run |
| H3K79me1 | top1_share | 2 | 4 | 0.1009 | 0.1011 | [0.0700, 0.1661] | n/a | n/a | n/a | not run |
| H3K79me1 | gc_slope | 2 | 4 | 9.3031 | 7.2045 | [6.4880, 16.3737] | n/a | n/a | n/a | not run |
| H3K79me1 | map_slope | 2 | 4 | -0.7751 | -0.8228 | [-0.9151, -0.6588] | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_25bp | 2 | 4 | 0.0928 | 0.1446 | [0.1265, 0.1635] | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_1kb | 2 | 4 | 0.3635 | 0.5900 | [0.5698, 0.7004] | n/a | n/a | n/a | not run |
| H3K79me1 | pearson_log1p_cpm_1kb | 2 | 4 | 0.7240 | 0.6654 | [0.6125, 0.6834] | n/a | n/a | n/a | not run |
| H3K79me1 | zero_frac | 2 | 4 | 0.5367 | 0.5209 | [0.3918, 0.6354] | n/a | n/a | n/a | report |
| H3K79me1 | q50_cpm | 2 | 4 | 0.0000 | 0.2487 | [0.0000, 0.6193] | n/a | n/a | n/a | report |
| H3K79me1 | q90_cpm | 2 | 4 | 2.1845 | 1.9218 | [1.7159, 1.9797] | n/a | n/a | n/a | report |
| H3K79me1 | q99_cpm | 2 | 4 | 5.3809 | 5.7648 | [4.0554, 7.4814] | n/a | n/a | n/a | report |
| H3K79me1 | q999_cpm | 2 | 4 | 9.7500 | 9.2877 | [6.5540, 18.8619] | n/a | n/a | n/a | report |
| H3K79me2 | acf_25bp | 4 | 5 | 0.4240 | 0.5605 | [0.4490, 0.7181] | 0.1407 | 0.365 | 0.952 | pass |
| H3K79me2 | acf_100bp | 4 | 5 | 0.2776 | 0.4131 | [0.3960, 0.6603] | 0.2044 | 0.079 | 0.397 | pass |
| H3K79me2 | acf_1kb | 4 | 5 | 0.0913 | 0.2946 | [0.1952, 0.5796] | 0.2556 | 0.024 | 0.135 | pass |
| H3K79me2 | acf_10kb | 4 | 5 | 0.0684 | 0.1938 | [0.1465, 0.4397] | 0.1903 | 0.024 | 0.135 | pass |
| H3K79me2 | acf_100kb | 4 | 5 | 0.0299 | 0.1099 | [0.0545, 0.1620] | 0.0777 | 0.016 | 0.095 | fail |
| H3K79me2 | top1_share | 4 | 5 | 0.0880 | 0.1761 | [0.0881, 0.2934] | 0.0971 | 0.087 | 0.437 | pass |
| H3K79me2 | gc_slope | 4 | 5 | 1.6193 | 5.0446 | [-0.5467, 16.2206] | 5.6193 | 0.214 | 0.778 | pass |
| H3K79me2 | map_slope | 4 | 5 | -0.7042 | -0.7551 | [-0.9458, -0.6032] | 0.0655 | 0.952 | 1.000 | pass |
| H3K79me2 | w1_log1p_cpm_25bp | 4 | 5 | 0.1315 | 0.1478 | [0.1178, 0.1944] | 0.0258 | 0.548 | 0.992 | pass |
| H3K79me2 | w1_log1p_cpm_1kb | 4 | 5 | 0.5921 | 0.7082 | [0.5582, 0.7731] | 0.1632 | 0.635 | 1.000 | pass |
| H3K79me2 | pearson_log1p_cpm_1kb | 4 | 5 | 0.4881 | 0.5325 | [0.4347, 0.5930] | 0.0626 | 0.143 | 0.619 | pass |
| H3K79me2 | zero_frac | 4 | 5 | 0.6424 | 0.7181 | [0.5309, 0.7930] | n/a | n/a | n/a | report |
| H3K79me2 | q50_cpm | 4 | 5 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K79me2 | q90_cpm | 4 | 5 | 2.7911 | 2.1333 | [1.5048, 2.9637] | n/a | n/a | n/a | report |
| H3K79me2 | q99_cpm | 4 | 5 | 4.9424 | 6.4000 | [4.7543, 13.7169] | n/a | n/a | n/a | report |
| H3K79me2 | q999_cpm | 4 | 5 | 8.5440 | 21.3334 | [8.8056, 30.9539] | n/a | n/a | n/a | report |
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
| H3K9me3 | acf_25bp | 36 | 13 | 0.3876 | 0.3243 | [0.1754, 0.5948] | 0.0836 | 0.184 | 0.692 | pass |
| H3K9me3 | acf_100bp | 36 | 13 | 0.2590 | 0.2240 | [0.1049, 0.4905] | 0.0532 | 0.499 | 0.986 | pass |
| H3K9me3 | acf_1kb | 36 | 13 | 0.0826 | 0.1041 | [0.0473, 0.2033] | 0.0533 | 0.112 | 0.496 | pass |
| H3K9me3 | acf_10kb | 36 | 13 | 0.0351 | 0.0577 | [0.0310, 0.1095] | 0.0161 | 0.256 | 0.825 | pass |
| H3K9me3 | acf_100kb | 36 | 13 | 0.0162 | 0.0358 | [0.0159, 0.0609] | 0.0139 | 0.084 | 0.402 | pass |
| H3K9me3 | top1_share | 36 | 13 | 0.1015 | 0.0982 | [0.0614, 0.1273] | 0.0123 | 0.135 | 0.570 | pass |
| H3K9me3 | gc_slope | 36 | 13 | 0.4597 | 0.1892 | [-3.2596, 10.0397] | 2.7970 | 0.004 | 0.032 | fail |
| H3K9me3 | map_slope | 36 | 13 | -0.5585 | -0.5124 | [-0.7693, -0.3308] | 0.0353 | 0.724 | 1.000 | pass |
| H3K9me3 | w1_log1p_cpm_25bp | 36 | 13 | 0.1079 | 0.1365 | [0.1115, 0.1918] | 0.0318 | 0.029 | 0.170 | pass |
| H3K9me3 | w1_log1p_cpm_1kb | 36 | 13 | 0.2037 | 0.2044 | [0.1622, 0.2947] | 0.1453 | 0.089 | 0.421 | pass |
| H3K9me3 | pearson_log1p_cpm_1kb | 36 | 13 | 0.4605 | 0.4660 | [0.3437, 0.5282] | 0.0172 | 0.789 | 1.000 | pass |
| H3K9me3 | zero_frac | 36 | 13 | 0.7266 | 0.6904 | [0.5283, 0.7741] | n/a | n/a | n/a | report |
| H3K9me3 | q50_cpm | 36 | 13 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K9me3 | q90_cpm | 36 | 13 | 2.0840 | 2.0579 | [1.7024, 2.5620] | n/a | n/a | n/a | report |
| H3K9me3 | q99_cpm | 36 | 13 | 6.2249 | 5.5914 | [3.9234, 7.2531] | n/a | n/a | n/a | report |
| H3K9me3 | q999_cpm | 36 | 13 | 9.5659 | 9.3165 | [5.0494, 13.4380] | n/a | n/a | n/a | report |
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
| H4K5ac | acf_25bp | 4 | 3 | 0.7421 | 0.5645 | [0.4253, 0.7198] | n/a | n/a | n/a | not run |
| H4K5ac | acf_100bp | 4 | 3 | 0.5864 | 0.4717 | [0.2411, 0.6058] | n/a | n/a | n/a | not run |
| H4K5ac | acf_1kb | 4 | 3 | 0.2750 | 0.1659 | [0.1175, 0.4294] | n/a | n/a | n/a | not run |
| H4K5ac | acf_10kb | 4 | 3 | 0.1437 | 0.1233 | [0.0708, 0.2705] | n/a | n/a | n/a | not run |
| H4K5ac | acf_100kb | 4 | 3 | 0.0964 | 0.0951 | [0.0477, 0.1720] | n/a | n/a | n/a | not run |
| H4K5ac | top1_share | 4 | 3 | 0.1564 | 0.1043 | [0.0769, 0.2339] | n/a | n/a | n/a | not run |
| H4K5ac | gc_slope | 4 | 3 | 8.5009 | 8.0622 | [5.6743, 8.1841] | n/a | n/a | n/a | not run |
| H4K5ac | map_slope | 4 | 3 | -0.7117 | -0.9030 | [-1.1629, -0.6688] | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_25bp | 4 | 3 | 0.1005 | 0.1642 | [0.1457, 0.1814] | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_1kb | 4 | 3 | 0.5849 | 0.5952 | [0.5935, 1.0676] | n/a | n/a | n/a | not run |
| H4K5ac | pearson_log1p_cpm_1kb | 4 | 3 | 0.6414 | 0.6112 | [0.4730, 0.6143] | n/a | n/a | n/a | not run |
| H4K5ac | zero_frac | 4 | 3 | 0.6833 | 0.6965 | [0.5314, 0.7645] | n/a | n/a | n/a | report |
| H4K5ac | q50_cpm | 4 | 3 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H4K5ac | q90_cpm | 4 | 3 | 2.2691 | 2.3918 | [1.7604, 2.5926] | n/a | n/a | n/a | report |
| H4K5ac | q99_cpm | 4 | 3 | 7.5377 | 5.0707 | [4.0948, 9.9209] | n/a | n/a | n/a | report |
| H4K5ac | q999_cpm | 4 | 3 | 17.1541 | 10.1414 | [7.4720, 26.9021] | n/a | n/a | n/a | report |
| H4K8ac | acf_25bp | 8 | 4 | 0.6927 | 0.6450 | [0.6356, 0.7505] | 0.0760 | 0.554 | 0.998 | pass |
| H4K8ac | acf_100bp | 8 | 4 | 0.4541 | 0.4647 | [0.4077, 0.5568] | 0.0513 | 0.925 | 1.000 | pass |
| H4K8ac | acf_1kb | 8 | 4 | 0.2349 | 0.2121 | [0.1580, 0.2452] | 0.0410 | 0.616 | 0.998 | pass |
| H4K8ac | acf_10kb | 8 | 4 | 0.1616 | 0.1565 | [0.1143, 0.1633] | 0.0240 | 0.717 | 1.000 | pass |
| H4K8ac | acf_100kb | 8 | 4 | 0.1274 | 0.1179 | [0.0893, 0.1251] | 0.0237 | 0.473 | 0.980 | pass |
| H4K8ac | top1_share | 8 | 4 | 0.1345 | 0.1145 | [0.0725, 0.1568] | 0.0258 | 0.600 | 0.998 | pass |
| H4K8ac | gc_slope | 8 | 4 | 11.9566 | 18.9173 | [8.9152, 20.3868] | 4.9028 | 0.121 | 0.608 | pass |
| H4K8ac | map_slope | 8 | 4 | -0.6261 | -0.6656 | [-0.7427, -0.6037] | 0.0451 | 0.818 | 1.000 | pass |
| H4K8ac | w1_log1p_cpm_25bp | 8 | 4 | 0.0860 | 0.0892 | [0.0592, 0.1757] | 0.0197 | 0.673 | 1.000 | pass |
| H4K8ac | w1_log1p_cpm_1kb | 8 | 4 | 0.2852 | 0.2339 | [0.1724, 0.3920] | 0.0493 | 0.749 | 1.000 | pass |
| H4K8ac | pearson_log1p_cpm_1kb | 8 | 4 | 0.7499 | 0.7712 | [0.7636, 0.7729] | 0.0387 | 0.313 | 0.913 | pass |
| H4K8ac | zero_frac | 8 | 4 | 0.6855 | 0.6964 | [0.4748, 0.7318] | n/a | n/a | n/a | report |
| H4K8ac | q50_cpm | 8 | 4 | 0.0000 | 0.0000 | [0.0000, 0.5152] | n/a | n/a | n/a | report |
| H4K8ac | q90_cpm | 8 | 4 | 2.2279 | 2.7118 | [1.9457, 3.1108] | n/a | n/a | n/a | report |
| H4K8ac | q99_cpm | 8 | 4 | 7.0749 | 5.8403 | [3.8913, 6.8097] | n/a | n/a | n/a | report |
| H4K8ac | q999_cpm | 8 | 4 | 13.5563 | 11.1405 | [6.8674, 18.5434] | n/a | n/a | n/a | report |
| H4K91ac | acf_25bp | 8 | 4 | 0.6325 | 0.7995 | [0.6465, 0.8672] | 0.0886 | 0.285 | 0.883 | pass |
| H4K91ac | acf_100bp | 8 | 4 | 0.4765 | 0.5307 | [0.5131, 0.6409] | 0.0653 | 0.172 | 0.703 | pass |
| H4K91ac | acf_1kb | 8 | 4 | 0.2121 | 0.2493 | [0.1996, 0.4546] | 0.0870 | 0.097 | 0.493 | pass |
| H4K91ac | acf_10kb | 8 | 4 | 0.1447 | 0.1771 | [0.1462, 0.2963] | 0.0639 | 0.024 | 0.176 | pass |
| H4K91ac | acf_100kb | 8 | 4 | 0.1066 | 0.1298 | [0.1099, 0.1815] | 0.0392 | 0.022 | 0.158 | pass |
| H4K91ac | top1_share | 8 | 4 | 0.1133 | 0.1042 | [0.0797, 0.2461] | 0.0483 | 0.172 | 0.703 | pass |
| H4K91ac | gc_slope | 8 | 4 | 9.2728 | 13.1656 | [8.0250, 20.3475] | 4.9606 | 0.105 | 0.523 | pass |
| H4K91ac | map_slope | 8 | 4 | -0.7123 | -0.7287 | [-1.1734, -0.6748] | 0.1130 | 0.560 | 0.988 | pass |
| H4K91ac | w1_log1p_cpm_25bp | 8 | 4 | 0.0990 | 0.1388 | [0.0944, 0.1589] | 0.0304 | 0.418 | 0.958 | pass |
| H4K91ac | w1_log1p_cpm_1kb | 8 | 4 | 0.2910 | 0.4400 | [0.2795, 0.7950] | 0.1770 | 0.374 | 0.939 | pass |
| H4K91ac | pearson_log1p_cpm_1kb | 8 | 4 | 0.7299 | 0.7352 | [0.5436, 0.7501] | 0.0539 | 0.293 | 0.895 | pass |
| H4K91ac | zero_frac | 8 | 4 | 0.5958 | 0.6229 | [0.4847, 0.7227] | n/a | n/a | n/a | report |
| H4K91ac | q50_cpm | 8 | 4 | 0.0000 | 0.0000 | [0.0000, 0.5618] | n/a | n/a | n/a | report |
| H4K91ac | q90_cpm | 8 | 4 | 2.1186 | 1.9779 | [1.9702, 2.5554] | n/a | n/a | n/a | report |
| H4K91ac | q99_cpm | 8 | 4 | 5.5776 | 5.7658 | [4.4572, 10.2445] | n/a | n/a | n/a | report |
| H4K91ac | q999_cpm | 8 | 4 | 11.5765 | 10.3774 | [7.2109, 29.5498] | n/a | n/a | n/a | report |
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
| ATAC-seq | 0.424 | 0.351 | 0.359 | 0.124 |
| DNase-seq | 0.192 | 0.325 | 0.224 | 0.209 |
| H2AFZ | 0.421 | 0.322 | 0.363 | 0.186 |
| H2AK5ac | 0.144 | 0.376 | 0.326 | 0.439 |
| H2AK9ac | n/a | n/a | n/a | n/a |
| H2BK12ac | 0.231 | 0.356 | 0.414 | 0.407 |
| H2BK15ac | 0.294 | 0.603 | 0.427 | 0.498 |
| H2BK20ac | n/a | n/a | n/a | n/a |
| H3K14ac | 0.162 | 0.193 | 0.232 | 0.244 |
| H3K23ac | n/a | n/a | n/a | n/a |
| H3K23me2 | n/a | n/a | n/a | n/a |
| H3K27ac | 0.458 | 0.550 | 0.437 | 0.546 |
| H3K27me3 | 0.331 | 0.450 | 0.356 | 0.433 |
| H3K36me3 | 0.478 | 0.445 | 0.708 | 0.473 |
| H3K4ac | 0.255 | 0.524 | 0.264 | 0.399 |
| H3K4me1 | 0.402 | 0.546 | 0.696 | 0.523 |
| H3K4me2 | 0.413 | 0.431 | 0.607 | 0.485 |
| H3K4me3 | 0.472 | 0.695 | 0.492 | 0.627 |
| H3K56ac | 0.022 | 0.510 | 0.045 | 0.262 |
| H3K79me1 | 0.018 | 0.281 | 0.055 | 0.403 |
| H3K79me2 | 0.160 | 0.615 | 0.128 | 0.612 |
| H3K9me1 | n/a | n/a | n/a | n/a |
| H3K9me3 | 0.400 | 0.360 | 0.322 | 0.183 |
| H3T11ph | n/a | n/a | n/a | n/a |
| H4K12ac | n/a | n/a | n/a | n/a |
| H4K20me1 | n/a | n/a | n/a | n/a |
| H4K5ac | 0.123 | 0.736 | 0.211 | 0.643 |
| H4K8ac | 0.320 | 0.302 | 0.382 | 0.263 |
| H4K91ac | 0.268 | 0.548 | 0.298 | 0.405 |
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
