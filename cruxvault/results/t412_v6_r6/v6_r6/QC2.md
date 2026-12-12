# QC v2 (set-level rule)

Synthetic `/project/compbio-lab/mfa76/t412/synth/v6_r6/tables/synth` against real `/project/compbio-lab/mfa76/t412/data/tables/eic_v1_3_2_c3` (uniform layer, fold of 15 experiments excluded), chromosomes chr21, seed 0, calibration `/project/compbio-lab/mfa76/t412/code_v6_C24r6b/tools/t412/fits/qc2_calibration.json` (alpha 0.1). Per assay, the set of synthetic tracks is compared with the set of real training tracks, both thinned to the set depth; a statistic fails when its min-p adjusted p <= alpha.

| assay | high-weight | syn | gated | real | set log2 depth | validity | marginals | correlation | count model | pass |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | no | 4 | 4 | 4 | 24.75 | pass | pass | pass | fail | fail |
| DNase-seq | yes | 20 | 20 | 16 | 23.25 | pass | fail | fail | pass | fail |
| H2AFZ | no | 6 | 6 | 5 | 23.50 | pass | pass | pass | pass | pass |
| H2AK5ac | no | 4 | 4 | 3 | 25.00 | pass | not run | not run | pass | fail |
| H2AK9ac | no | 4 | 4 | 1 | 23.75 | pass | not run | not run | pass | fail |
| H2BK12ac | no | 6 | 6 | 4 | 24.25 | pass | pass | pass | fail | fail |
| H2BK15ac | no | 8 | 8 | 3 | 23.25 | pass | pass | pass | pass | pass |
| H2BK20ac | no | 6 | 6 | 2 | 22.50 | pass | not run | not run | pass | fail |
| H3K14ac | no | 2 | 2 | 4 | 23.75 | pass | not run | not run | pass | fail |
| H3K23ac | no | 2 | 2 | 3 | 22.50 | pass | not run | not run | pass | fail |
| H3K23me2 | no | 6 | 6 | 2 | 23.75 | pass | not run | not run | pass | fail |
| H3K27ac | yes | 36 | 36 | 17 | 23.25 | pass | pass | pass | pass | pass |
| H3K27me3 | yes | 36 | 36 | 10 | 22.25 | pass | pass | pass | pass | pass |
| H3K36me3 | yes | 36 | 36 | 15 | 22.75 | pass | fail | pass | pass | fail |
| H3K4ac | no | 6 | 6 | 5 | 24.00 | pass | pass | pass | pass | pass |
| H3K4me1 | yes | 36 | 36 | 13 | 21.50 | pass | fail | pass | pass | fail |
| H3K4me2 | no | 6 | 6 | 6 | 23.25 | pass | pass | pass | pass | pass |
| H3K4me3 | yes | 36 | 36 | 23 | 21.75 | pass | pass | pass | pass | pass |
| H3K56ac | no | 2 | 2 | 3 | 23.75 | pass | not run | not run | pass | fail |
| H3K79me1 | no | 2 | 2 | 4 | 24.25 | pass | not run | not run | fail | fail |
| H3K79me2 | no | 4 | 4 | 5 | 24.00 | pass | pass | pass | pass | pass |
| H3K9me1 | no | 8 | 8 | 2 | 23.50 | pass | not run | not run | pass | fail |
| H3K9me3 | yes | 36 | 36 | 13 | 23.25 | pass | fail | pass | pass | fail |
| H3T11ph | no | 6 | 6 | 1 | 23.25 | pass | not run | not run | pass | fail |
| H4K12ac | no | 6 | 6 | 1 | 24.25 | pass | not run | not run | pass | fail |
| H4K20me1 | no | 4 | 4 | 2 | 24.00 | pass | not run | not run | pass | fail |
| H4K5ac | no | 4 | 4 | 3 | 24.50 | pass | not run | not run | pass | fail |
| H4K8ac | no | 8 | 8 | 5 | 23.25 | pass | pass | pass | pass | pass |
| H4K91ac | no | 8 | 8 | 4 | 23.75 | pass | pass | pass | pass | pass |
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
| DNase-seq | acf_25bp | 20 | 16 | 0.5823 | 0.4402 | [0.2919, 0.5827] | 0.1402 | 0.001 | 0.011 | fail |
| DNase-seq | acf_100bp | 20 | 16 | 0.4325 | 0.3747 | [0.2430, 0.4897] | 0.0921 | 0.002 | 0.018 | fail |
| DNase-seq | acf_1kb | 20 | 16 | 0.2129 | 0.1265 | [0.0722, 0.2461] | 0.0790 | 0.001 | 0.011 | fail |
| DNase-seq | acf_10kb | 20 | 16 | 0.1048 | 0.0536 | [0.0321, 0.1421] | 0.0359 | 0.003 | 0.024 | fail |
| DNase-seq | acf_100kb | 20 | 16 | 0.0690 | 0.0335 | [0.0192, 0.0983] | 0.0245 | 0.003 | 0.020 | fail |
| DNase-seq | top1_share | 20 | 16 | 0.1923 | 0.2127 | [0.1156, 0.3275] | 0.0416 | 0.050 | 0.270 | pass |
| DNase-seq | gc_slope | 20 | 16 | 5.0439 | 3.7800 | [1.0346, 5.9019] | 1.4060 | 0.011 | 0.075 | fail |
| DNase-seq | map_slope | 20 | 16 | -0.7946 | -0.7421 | [-0.8851, -0.5524] | 0.0922 | 0.015 | 0.101 | pass |
| DNase-seq | w1_log1p_cpm_25bp | 20 | 16 | 0.0638 | 0.0581 | [0.0368, 0.1078] | 0.0060 | 0.428 | 0.961 | pass |
| DNase-seq | w1_log1p_cpm_1kb | 20 | 16 | 0.2515 | 0.2254 | [0.1642, 0.3224] | 0.1285 | 0.005 | 0.040 | fail |
| DNase-seq | pearson_log1p_cpm_1kb | 20 | 16 | 0.5300 | 0.6119 | [0.5505, 0.6710] | 0.0917 | 0.000 | 0.004 | fail |
| DNase-seq | zero_frac | 20 | 16 | 0.7085 | 0.6817 | [0.6468, 0.7645] | n/a | n/a | n/a | report |
| DNase-seq | q50_cpm | 20 | 16 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| DNase-seq | q90_cpm | 20 | 16 | 1.5079 | 1.4250 | [1.3441, 2.0219] | n/a | n/a | n/a | report |
| DNase-seq | q99_cpm | 20 | 16 | 6.9687 | 6.9484 | [5.5951, 9.7930] | n/a | n/a | n/a | report |
| DNase-seq | q999_cpm | 20 | 16 | 23.1951 | 29.9402 | [12.8709, 51.0930] | n/a | n/a | n/a | report |
| H2AFZ | acf_25bp | 6 | 5 | 0.6186 | 0.5117 | [0.4304, 0.7240] | 0.0651 | 0.736 | 1.000 | pass |
| H2AFZ | acf_100bp | 6 | 5 | 0.4110 | 0.4488 | [0.2825, 0.5278] | 0.0513 | 0.777 | 1.000 | pass |
| H2AFZ | acf_1kb | 6 | 5 | 0.1602 | 0.2072 | [0.0919, 0.2960] | 0.0593 | 0.318 | 0.970 | pass |
| H2AFZ | acf_10kb | 6 | 5 | 0.0707 | 0.1075 | [0.0573, 0.1902] | 0.0544 | 0.054 | 0.331 | pass |
| H2AFZ | acf_100kb | 6 | 5 | 0.0410 | 0.0638 | [0.0352, 0.1320] | 0.0435 | 0.035 | 0.223 | pass |
| H2AFZ | top1_share | 6 | 5 | 0.1362 | 0.1402 | [0.0961, 0.1810] | 0.0120 | 0.942 | 1.000 | pass |
| H2AFZ | gc_slope | 6 | 5 | 3.3221 | 3.1351 | [0.6076, 16.6364] | 3.4706 | 0.699 | 1.000 | pass |
| H2AFZ | map_slope | 6 | 5 | -0.7736 | -0.8775 | [-0.9340, -0.6497] | 0.0709 | 0.476 | 0.998 | pass |
| H2AFZ | w1_log1p_cpm_25bp | 6 | 5 | 0.0919 | 0.1046 | [0.0836, 0.1566] | 0.0181 | 0.820 | 1.000 | pass |
| H2AFZ | w1_log1p_cpm_1kb | 6 | 5 | 0.3289 | 0.2923 | [0.2396, 0.5900] | 0.0836 | 0.496 | 0.998 | pass |
| H2AFZ | pearson_log1p_cpm_1kb | 6 | 5 | 0.5668 | 0.5715 | [0.3696, 0.5911] | 0.0457 | 0.532 | 1.000 | pass |
| H2AFZ | zero_frac | 6 | 5 | 0.7016 | 0.6378 | [0.4908, 0.7063] | n/a | n/a | n/a | report |
| H2AFZ | q50_cpm | 6 | 5 | 0.0000 | 0.0000 | [0.0000, 0.5802] | n/a | n/a | n/a | report |
| H2AFZ | q90_cpm | 6 | 5 | 2.3519 | 2.1864 | [1.5756, 2.8212] | n/a | n/a | n/a | report |
| H2AFZ | q99_cpm | 6 | 5 | 6.4938 | 5.4660 | [5.1331, 8.0707] | n/a | n/a | n/a | report |
| H2AFZ | q999_cpm | 6 | 5 | 15.2635 | 15.7131 | [9.9656, 21.1528] | n/a | n/a | n/a | report |
| H2AK5ac | acf_25bp | 4 | 3 | 0.9386 | 0.8536 | [0.7174, 0.8669] | n/a | n/a | n/a | not run |
| H2AK5ac | acf_100bp | 4 | 3 | 0.7368 | 0.6849 | [0.5646, 0.7539] | n/a | n/a | n/a | not run |
| H2AK5ac | acf_1kb | 4 | 3 | 0.3913 | 0.3973 | [0.3511, 0.4032] | n/a | n/a | n/a | not run |
| H2AK5ac | acf_10kb | 4 | 3 | 0.2843 | 0.2957 | [0.2801, 0.3093] | n/a | n/a | n/a | not run |
| H2AK5ac | acf_100kb | 4 | 3 | 0.2123 | 0.2149 | [0.1957, 0.2364] | n/a | n/a | n/a | not run |
| H2AK5ac | top1_share | 4 | 3 | 0.1077 | 0.0848 | [0.0618, 0.1117] | n/a | n/a | n/a | not run |
| H2AK5ac | gc_slope | 4 | 3 | 11.8752 | 10.7637 | [9.1227, 18.8807] | n/a | n/a | n/a | not run |
| H2AK5ac | map_slope | 4 | 3 | -0.7186 | -0.7858 | [-0.8082, -0.6169] | n/a | n/a | n/a | not run |
| H2AK5ac | w1_log1p_cpm_25bp | 4 | 3 | 0.0777 | 0.0946 | [0.0772, 0.1012] | n/a | n/a | n/a | not run |
| H2AK5ac | w1_log1p_cpm_1kb | 4 | 3 | 0.4427 | 0.2159 | [0.2076, 0.3548] | n/a | n/a | n/a | not run |
| H2AK5ac | pearson_log1p_cpm_1kb | 4 | 3 | 0.8108 | 0.8404 | [0.8198, 0.8475] | n/a | n/a | n/a | not run |
| H2AK5ac | zero_frac | 4 | 3 | 0.5451 | 0.4548 | [0.3238, 0.5306] | n/a | n/a | n/a | report |
| H2AK5ac | q50_cpm | 4 | 3 | 0.0000 | 0.5135 | [0.0514, 0.5517] | n/a | n/a | n/a | report |
| H2AK5ac | q90_cpm | 4 | 3 | 2.1840 | 2.0541 | [1.9567, 2.3524] | n/a | n/a | n/a | report |
| H2AK5ac | q99_cpm | 4 | 3 | 5.6488 | 4.6216 | [3.7146, 6.0443] | n/a | n/a | n/a | report |
| H2AK5ac | q999_cpm | 4 | 3 | 10.6467 | 8.2162 | [5.3249, 11.1271] | n/a | n/a | n/a | report |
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
| H2BK15ac | acf_25bp | 8 | 3 | 0.6605 | 0.6572 | [0.3741, 0.7976] | 0.0763 | 0.764 | 1.000 | pass |
| H2BK15ac | acf_100bp | 8 | 3 | 0.4761 | 0.3795 | [0.2089, 0.5500] | 0.0840 | 0.848 | 1.000 | pass |
| H2BK15ac | acf_1kb | 8 | 3 | 0.2590 | 0.1937 | [0.1028, 0.3961] | 0.0769 | 0.545 | 1.000 | pass |
| H2BK15ac | acf_10kb | 8 | 3 | 0.1769 | 0.1443 | [0.0767, 0.2938] | 0.0569 | 0.552 | 1.000 | pass |
| H2BK15ac | acf_100kb | 8 | 3 | 0.1129 | 0.1060 | [0.0525, 0.1910] | 0.0327 | 0.721 | 1.000 | pass |
| H2BK15ac | top1_share | 8 | 3 | 0.1511 | 0.1413 | [0.1013, 0.1599] | 0.0091 | 0.903 | 1.000 | pass |
| H2BK15ac | gc_slope | 8 | 3 | 9.3986 | 7.1941 | [6.3445, 12.5433] | 2.1819 | 0.467 | 0.994 | pass |
| H2BK15ac | map_slope | 8 | 3 | -0.7675 | -0.8930 | [-0.9865, -0.5970] | 0.1572 | 0.036 | 0.212 | pass |
| H2BK15ac | w1_log1p_cpm_25bp | 8 | 3 | 0.0751 | 0.0824 | [0.0748, 0.0867] | 0.0165 | 0.927 | 1.000 | pass |
| H2BK15ac | w1_log1p_cpm_1kb | 8 | 3 | 0.2566 | 0.4941 | [0.4743, 0.6343] | 0.2302 | 0.145 | 0.667 | pass |
| H2BK15ac | pearson_log1p_cpm_1kb | 8 | 3 | 0.6840 | 0.5278 | [0.5236, 0.5356] | 0.1390 | 0.024 | 0.170 | pass |
| H2BK15ac | zero_frac | 8 | 3 | 0.7516 | 0.7249 | [0.7095, 0.7652] | n/a | n/a | n/a | report |
| H2BK15ac | q50_cpm | 8 | 3 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H2BK15ac | q90_cpm | 8 | 3 | 2.1997 | 1.9484 | [1.8952, 2.4035] | n/a | n/a | n/a | report |
| H2BK15ac | q99_cpm | 8 | 3 | 7.7457 | 7.5572 | [6.0165, 8.4861] | n/a | n/a | n/a | report |
| H2BK15ac | q999_cpm | 8 | 3 | 15.6519 | 13.2251 | [10.0904, 16.7833] | n/a | n/a | n/a | report |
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
| H3K23ac | acf_25bp | 2 | 3 | 0.5005 | 0.4155 | [0.3964, 0.4217] | n/a | n/a | n/a | not run |
| H3K23ac | acf_100bp | 2 | 3 | 0.2390 | 0.3136 | [0.2472, 0.3211] | n/a | n/a | n/a | not run |
| H3K23ac | acf_1kb | 2 | 3 | 0.0571 | 0.1479 | [0.1196, 0.2125] | n/a | n/a | n/a | not run |
| H3K23ac | acf_10kb | 2 | 3 | 0.0394 | 0.1113 | [0.0898, 0.1499] | n/a | n/a | n/a | not run |
| H3K23ac | acf_100kb | 2 | 3 | 0.0318 | 0.0913 | [0.0739, 0.1080] | n/a | n/a | n/a | not run |
| H3K23ac | top1_share | 2 | 3 | 0.1179 | 0.1476 | [0.1115, 0.1770] | n/a | n/a | n/a | not run |
| H3K23ac | gc_slope | 2 | 3 | 5.6319 | 15.0621 | [7.2660, 19.9811] | n/a | n/a | n/a | not run |
| H3K23ac | map_slope | 2 | 3 | -0.7579 | -0.8252 | [-1.1917, -0.6013] | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_25bp | 2 | 3 | 0.0812 | 0.0785 | [0.0774, 0.1340] | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_1kb | 2 | 3 | 0.3808 | 0.3647 | [0.2646, 0.3771] | n/a | n/a | n/a | not run |
| H3K23ac | pearson_log1p_cpm_1kb | 2 | 3 | 0.5389 | 0.6422 | [0.5184, 0.6592] | n/a | n/a | n/a | not run |
| H3K23ac | zero_frac | 2 | 3 | 0.7953 | 0.8314 | [0.7584, 0.8344] | n/a | n/a | n/a | report |
| H3K23ac | q50_cpm | 2 | 3 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K23ac | q90_cpm | 2 | 3 | 2.9419 | 3.0728 | [2.1464, 3.2283] | n/a | n/a | n/a | report |
| H3K23ac | q99_cpm | 2 | 3 | 7.0267 | 6.4912 | [6.1666, 8.9456] | n/a | n/a | n/a | report |
| H3K23ac | q999_cpm | 2 | 3 | 9.9685 | 12.9824 | [10.4940, 17.8913] | n/a | n/a | n/a | report |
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
| H3K27ac | acf_25bp | 36 | 17 | 0.5414 | 0.5158 | [0.2820, 0.7454] | 0.0506 | 0.481 | 0.985 | pass |
| H3K27ac | acf_100bp | 36 | 17 | 0.3660 | 0.4263 | [0.2415, 0.6848] | 0.0386 | 0.842 | 1.000 | pass |
| H3K27ac | acf_1kb | 36 | 17 | 0.1860 | 0.1854 | [0.1106, 0.4810] | 0.0403 | 0.484 | 0.985 | pass |
| H3K27ac | acf_10kb | 36 | 17 | 0.0858 | 0.1032 | [0.0580, 0.1940] | 0.0159 | 0.444 | 0.972 | pass |
| H3K27ac | acf_100kb | 36 | 17 | 0.0608 | 0.0720 | [0.0312, 0.1016] | 0.0101 | 0.541 | 0.994 | pass |
| H3K27ac | top1_share | 36 | 17 | 0.1600 | 0.1813 | [0.0819, 0.4857] | 0.0376 | 0.393 | 0.951 | pass |
| H3K27ac | gc_slope | 36 | 17 | 5.6371 | 5.4098 | [0.1607, 10.3507] | 1.3564 | 0.189 | 0.702 | pass |
| H3K27ac | map_slope | 36 | 17 | -0.6519 | -0.7054 | [-0.9328, -0.5170] | 0.0403 | 0.551 | 0.994 | pass |
| H3K27ac | w1_log1p_cpm_25bp | 36 | 17 | 0.1216 | 0.1420 | [0.1107, 0.1890] | 0.0139 | 0.276 | 0.841 | pass |
| H3K27ac | w1_log1p_cpm_1kb | 36 | 17 | 0.2977 | 0.4121 | [0.2931, 1.0507] | 0.0829 | 0.582 | 0.996 | pass |
| H3K27ac | pearson_log1p_cpm_1kb | 36 | 17 | 0.5268 | 0.5020 | [0.4006, 0.5678] | 0.0338 | 0.075 | 0.383 | pass |
| H3K27ac | zero_frac | 36 | 17 | 0.7012 | 0.6375 | [0.4890, 0.8134] | n/a | n/a | n/a | report |
| H3K27ac | q50_cpm | 36 | 17 | 0.0000 | 0.0000 | [0.0000, 0.8625] | n/a | n/a | n/a | report |
| H3K27ac | q90_cpm | 36 | 17 | 2.1350 | 1.7041 | [1.1834, 2.2217] | n/a | n/a | n/a | report |
| H3K27ac | q99_cpm | 36 | 17 | 6.5794 | 6.5361 | [4.0758, 11.4513] | n/a | n/a | n/a | report |
| H3K27ac | q999_cpm | 36 | 17 | 20.1944 | 23.1347 | [8.4745, 70.0376] | n/a | n/a | n/a | report |
| H3K27me3 | acf_25bp | 36 | 10 | 0.3360 | 0.2411 | [0.1592, 0.5266] | 0.0743 | 0.302 | 0.858 | pass |
| H3K27me3 | acf_100bp | 36 | 10 | 0.2522 | 0.1724 | [0.0943, 0.4658] | 0.0539 | 0.484 | 0.977 | pass |
| H3K27me3 | acf_1kb | 36 | 10 | 0.1133 | 0.0950 | [0.0366, 0.3220] | 0.0305 | 0.691 | 0.999 | pass |
| H3K27me3 | acf_10kb | 36 | 10 | 0.0801 | 0.0644 | [0.0253, 0.2392] | 0.0271 | 0.424 | 0.956 | pass |
| H3K27me3 | acf_100kb | 36 | 10 | 0.0534 | 0.0387 | [0.0138, 0.1503] | 0.0178 | 0.422 | 0.955 | pass |
| H3K27me3 | top1_share | 36 | 10 | 0.1215 | 0.1306 | [0.0905, 0.2085] | 0.0147 | 0.412 | 0.949 | pass |
| H3K27me3 | gc_slope | 36 | 10 | 7.0423 | 7.6518 | [1.0515, 12.1324] | 1.0480 | 0.688 | 0.999 | pass |
| H3K27me3 | map_slope | 36 | 10 | -0.6534 | -0.7158 | [-1.0972, -0.5679] | 0.1137 | 0.028 | 0.169 | pass |
| H3K27me3 | w1_log1p_cpm_25bp | 36 | 10 | 0.1024 | 0.0648 | [0.0455, 0.1799] | 0.0246 | 0.120 | 0.511 | pass |
| H3K27me3 | w1_log1p_cpm_1kb | 36 | 10 | 0.1750 | 0.1609 | [0.1408, 0.8521] | 0.0711 | 0.587 | 0.996 | pass |
| H3K27me3 | pearson_log1p_cpm_1kb | 36 | 10 | 0.5687 | 0.5340 | [0.4566, 0.6105] | 0.0369 | 0.063 | 0.325 | pass |
| H3K27me3 | zero_frac | 36 | 10 | 0.7707 | 0.8151 | [0.6906, 0.8476] | n/a | n/a | n/a | report |
| H3K27me3 | q50_cpm | 36 | 10 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K27me3 | q90_cpm | 36 | 10 | 2.5206 | 3.0247 | [1.7670, 4.0937] | n/a | n/a | n/a | report |
| H3K27me3 | q99_cpm | 36 | 10 | 6.4981 | 6.2535 | [4.3281, 9.9687] | n/a | n/a | n/a | report |
| H3K27me3 | q999_cpm | 36 | 10 | 11.9075 | 13.0738 | [8.6561, 24.9681] | n/a | n/a | n/a | report |
| H3K36me3 | acf_25bp | 36 | 15 | 0.4482 | 0.4455 | [0.2112, 0.6241] | 0.0952 | 0.161 | 0.596 | pass |
| H3K36me3 | acf_100bp | 36 | 15 | 0.3455 | 0.3160 | [0.1689, 0.5547] | 0.0953 | 0.190 | 0.656 | pass |
| H3K36me3 | acf_1kb | 36 | 15 | 0.1888 | 0.1963 | [0.0793, 0.4498] | 0.0600 | 0.436 | 0.949 | pass |
| H3K36me3 | acf_10kb | 36 | 15 | 0.1428 | 0.1488 | [0.0584, 0.3458] | 0.0400 | 0.515 | 0.976 | pass |
| H3K36me3 | acf_100kb | 36 | 15 | 0.0814 | 0.0788 | [0.0309, 0.1603] | 0.0267 | 0.269 | 0.792 | pass |
| H3K36me3 | top1_share | 36 | 15 | 0.1134 | 0.1315 | [0.0775, 0.2098] | 0.0143 | 0.567 | 0.987 | pass |
| H3K36me3 | gc_slope | 36 | 15 | 6.6067 | 6.8890 | [-0.6191, 10.6283] | 1.4565 | 0.214 | 0.700 | pass |
| H3K36me3 | map_slope | 36 | 15 | -0.6563 | -0.7586 | [-0.9690, -0.5770] | 0.1044 | 0.007 | 0.047 | fail |
| H3K36me3 | w1_log1p_cpm_25bp | 36 | 15 | 0.1018 | 0.0914 | [0.0728, 0.1917] | 0.0120 | 0.392 | 0.925 | pass |
| H3K36me3 | w1_log1p_cpm_1kb | 36 | 15 | 0.2810 | 0.3474 | [0.2484, 0.7364] | 0.1332 | 0.343 | 0.878 | pass |
| H3K36me3 | pearson_log1p_cpm_1kb | 36 | 15 | 0.5800 | 0.5736 | [0.4500, 0.6239] | 0.0246 | 0.409 | 0.938 | pass |
| H3K36me3 | zero_frac | 36 | 15 | 0.7190 | 0.7520 | [0.6007, 0.8217] | n/a | n/a | n/a | report |
| H3K36me3 | q50_cpm | 36 | 15 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K36me3 | q90_cpm | 36 | 15 | 2.1589 | 2.3197 | [1.6475, 2.9668] | n/a | n/a | n/a | report |
| H3K36me3 | q99_cpm | 36 | 15 | 5.9816 | 7.2509 | [3.9000, 11.3922] | n/a | n/a | n/a | report |
| H3K36me3 | q999_cpm | 36 | 15 | 11.5456 | 12.7894 | [7.4448, 21.4834] | n/a | n/a | n/a | report |
| H3K4ac | acf_25bp | 6 | 5 | 0.7342 | 0.7306 | [0.5817, 0.8498] | 0.0457 | 0.894 | 1.000 | pass |
| H3K4ac | acf_100bp | 6 | 5 | 0.3942 | 0.5440 | [0.4449, 0.6546] | 0.1268 | 0.210 | 0.792 | pass |
| H3K4ac | acf_1kb | 6 | 5 | 0.1475 | 0.2825 | [0.1853, 0.4772] | 0.1203 | 0.113 | 0.563 | pass |
| H3K4ac | acf_10kb | 6 | 5 | 0.1038 | 0.2146 | [0.1391, 0.3152] | 0.0858 | 0.048 | 0.297 | pass |
| H3K4ac | acf_100kb | 6 | 5 | 0.0740 | 0.1433 | [0.1068, 0.1983] | 0.0552 | 0.050 | 0.305 | pass |
| H3K4ac | top1_share | 6 | 5 | 0.0855 | 0.1087 | [0.0624, 0.2260] | 0.0477 | 0.108 | 0.548 | pass |
| H3K4ac | gc_slope | 6 | 5 | 5.6029 | 10.6895 | [8.2802, 17.1274] | 5.6579 | 0.015 | 0.108 | pass |
| H3K4ac | map_slope | 6 | 5 | -0.7285 | -0.7455 | [-1.0856, -0.6591] | 0.1190 | 0.608 | 0.998 | pass |
| H3K4ac | w1_log1p_cpm_25bp | 6 | 5 | 0.1051 | 0.1281 | [0.1178, 0.1645] | 0.0274 | 0.394 | 0.965 | pass |
| H3K4ac | w1_log1p_cpm_1kb | 6 | 5 | 0.3289 | 0.4232 | [0.3656, 0.8536] | 0.1695 | 0.786 | 1.000 | pass |
| H3K4ac | pearson_log1p_cpm_1kb | 6 | 5 | 0.6684 | 0.7650 | [0.5792, 0.7811] | 0.0840 | 0.054 | 0.325 | pass |
| H3K4ac | zero_frac | 6 | 5 | 0.5645 | 0.6174 | [0.3970, 0.7202] | n/a | n/a | n/a | report |
| H3K4ac | q50_cpm | 6 | 5 | 0.0000 | 0.0000 | [0.0000, 0.3818] | n/a | n/a | n/a | report |
| H3K4ac | q90_cpm | 6 | 5 | 2.0389 | 1.9833 | [1.9070, 2.3303] | n/a | n/a | n/a | report |
| H3K4ac | q99_cpm | 6 | 5 | 5.0542 | 5.7197 | [3.8592, 10.1490] | n/a | n/a | n/a | report |
| H3K4ac | q999_cpm | 6 | 5 | 8.0867 | 11.4395 | [5.6535, 26.0712] | n/a | n/a | n/a | report |
| H3K4me1 | acf_25bp | 36 | 13 | 0.3816 | 0.2824 | [0.0823, 0.5111] | 0.1173 | 0.087 | 0.395 | pass |
| H3K4me1 | acf_100bp | 36 | 13 | 0.3449 | 0.2122 | [0.0677, 0.4854] | 0.1077 | 0.123 | 0.515 | pass |
| H3K4me1 | acf_1kb | 36 | 13 | 0.2416 | 0.1188 | [0.0333, 0.3366] | 0.0921 | 0.080 | 0.373 | pass |
| H3K4me1 | acf_10kb | 36 | 13 | 0.1133 | 0.0543 | [0.0211, 0.1618] | 0.0476 | 0.086 | 0.393 | pass |
| H3K4me1 | acf_100kb | 36 | 13 | 0.0541 | 0.0368 | [0.0072, 0.1000] | 0.0251 | 0.138 | 0.555 | pass |
| H3K4me1 | top1_share | 36 | 13 | 0.2544 | 0.2063 | [0.1013, 0.3454] | 0.0359 | 0.207 | 0.721 | pass |
| H3K4me1 | gc_slope | 36 | 13 | 5.6649 | 4.9359 | [-1.0806, 12.5901] | 1.8765 | 0.088 | 0.398 | pass |
| H3K4me1 | map_slope | 36 | 13 | -0.6682 | -0.7609 | [-1.0934, -0.5330] | 0.1230 | 0.005 | 0.030 | fail |
| H3K4me1 | w1_log1p_cpm_25bp | 36 | 13 | 0.0702 | 0.0613 | [0.0480, 0.1583] | 0.0141 | 0.402 | 0.944 | pass |
| H3K4me1 | w1_log1p_cpm_1kb | 36 | 13 | 0.5877 | 0.4980 | [0.3878, 0.8652] | 0.1320 | 0.268 | 0.828 | pass |
| H3K4me1 | pearson_log1p_cpm_1kb | 36 | 13 | 0.3642 | 0.3849 | [0.3223, 0.4300] | 0.0115 | 0.797 | 1.000 | pass |
| H3K4me1 | zero_frac | 36 | 13 | 0.8797 | 0.8836 | [0.8008, 0.9031] | n/a | n/a | n/a | report |
| H3K4me1 | q50_cpm | 36 | 13 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me1 | q90_cpm | 36 | 13 | 3.3930 | 3.2940 | [0.0000, 5.5975] | n/a | n/a | n/a | report |
| H3K4me1 | q99_cpm | 36 | 13 | 11.0915 | 10.9182 | [6.3686, 15.0587] | n/a | n/a | n/a | report |
| H3K4me1 | q999_cpm | 36 | 13 | 28.1431 | 18.2126 | [9.5530, 40.2557] | n/a | n/a | n/a | report |
| H3K4me2 | acf_25bp | 6 | 6 | 0.6536 | 0.7597 | [0.4433, 0.8374] | 0.0834 | 0.515 | 0.997 | pass |
| H3K4me2 | acf_100bp | 6 | 6 | 0.5384 | 0.6612 | [0.3308, 0.7941] | 0.1344 | 0.251 | 0.843 | pass |
| H3K4me2 | acf_1kb | 6 | 6 | 0.2083 | 0.3839 | [0.1654, 0.5053] | 0.1267 | 0.149 | 0.637 | pass |
| H3K4me2 | acf_10kb | 6 | 6 | 0.0747 | 0.1225 | [0.0655, 0.1442] | 0.0376 | 0.076 | 0.393 | pass |
| H3K4me2 | acf_100kb | 6 | 6 | 0.0569 | 0.0717 | [0.0429, 0.0901] | 0.0116 | 0.558 | 0.998 | pass |
| H3K4me2 | top1_share | 6 | 6 | 0.1996 | 0.3702 | [0.1913, 0.4937] | 0.1228 | 0.147 | 0.630 | pass |
| H3K4me2 | gc_slope | 6 | 6 | 6.1718 | 7.5937 | [4.7648, 8.0377] | 2.1394 | 0.229 | 0.811 | pass |
| H3K4me2 | map_slope | 6 | 6 | -0.6107 | -0.7203 | [-0.9869, -0.4513] | 0.1260 | 0.346 | 0.944 | pass |
| H3K4me2 | w1_log1p_cpm_25bp | 6 | 6 | 0.1113 | 0.1027 | [0.0773, 0.1427] | 0.0125 | 0.610 | 1.000 | pass |
| H3K4me2 | w1_log1p_cpm_1kb | 6 | 6 | 0.6129 | 0.3953 | [0.3390, 0.7696] | 0.1172 | 0.543 | 0.998 | pass |
| H3K4me2 | pearson_log1p_cpm_1kb | 6 | 6 | 0.5421 | 0.4512 | [0.4367, 0.4725] | 0.0925 | 0.049 | 0.269 | pass |
| H3K4me2 | zero_frac | 6 | 6 | 0.6877 | 0.7445 | [0.6451, 0.8398] | n/a | n/a | n/a | report |
| H3K4me2 | q50_cpm | 6 | 6 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me2 | q90_cpm | 6 | 6 | 2.1814 | 1.2036 | [1.1119, 1.8928] | n/a | n/a | n/a | report |
| H3K4me2 | q99_cpm | 6 | 6 | 7.6293 | 13.2395 | [7.3843, 15.5534] | n/a | n/a | n/a | report |
| H3K4me2 | q999_cpm | 6 | 6 | 25.3721 | 43.7614 | [22.4687, 61.6077] | n/a | n/a | n/a | report |
| H3K4me3 | acf_25bp | 36 | 23 | 0.3609 | 0.3237 | [0.1368, 0.6000] | 0.0691 | 0.184 | 0.708 | pass |
| H3K4me3 | acf_100bp | 36 | 23 | 0.2744 | 0.2571 | [0.1013, 0.5415] | 0.0454 | 0.610 | 0.998 | pass |
| H3K4me3 | acf_1kb | 36 | 23 | 0.1460 | 0.1278 | [0.0277, 0.3119] | 0.0326 | 0.509 | 0.988 | pass |
| H3K4me3 | acf_10kb | 36 | 23 | 0.0203 | 0.0179 | [0.0104, 0.0386] | 0.0022 | 0.875 | 1.000 | pass |
| H3K4me3 | acf_100kb | 36 | 23 | 0.0204 | 0.0173 | [0.0062, 0.0344] | 0.0033 | 0.489 | 0.985 | pass |
| H3K4me3 | top1_share | 36 | 23 | 0.3778 | 0.3392 | [0.1161, 0.7648] | 0.0728 | 0.215 | 0.774 | pass |
| H3K4me3 | gc_slope | 36 | 23 | 7.1805 | 6.6965 | [0.0982, 12.2573] | 1.8471 | 0.049 | 0.261 | pass |
| H3K4me3 | map_slope | 36 | 23 | -0.5255 | -0.6056 | [-0.8372, -0.4180] | 0.0786 | 0.027 | 0.156 | pass |
| H3K4me3 | w1_log1p_cpm_25bp | 36 | 23 | 0.1107 | 0.1294 | [0.0902, 0.1682] | 0.0216 | 0.041 | 0.224 | pass |
| H3K4me3 | w1_log1p_cpm_1kb | 36 | 23 | 0.5221 | 0.6200 | [0.4490, 1.3550] | 0.0874 | 0.480 | 0.983 | pass |
| H3K4me3 | pearson_log1p_cpm_1kb | 36 | 23 | 0.3584 | 0.3578 | [0.2877, 0.4281] | 0.0129 | 0.749 | 1.000 | pass |
| H3K4me3 | zero_frac | 36 | 23 | 0.8823 | 0.8791 | [0.7825, 0.9578] | n/a | n/a | n/a | report |
| H3K4me3 | q50_cpm | 36 | 23 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me3 | q90_cpm | 36 | 23 | 1.5655 | 2.6768 | [0.0000, 4.2870] | n/a | n/a | n/a | report |
| H3K4me3 | q99_cpm | 36 | 23 | 8.1380 | 6.7572 | [4.8679, 10.4609] | n/a | n/a | n/a | report |
| H3K4me3 | q999_cpm | 36 | 23 | 65.0282 | 48.5196 | [12.3596, 146.6642] | n/a | n/a | n/a | report |
| H3K56ac | acf_25bp | 2 | 3 | 0.3465 | 0.7179 | [0.5422, 0.8606] | n/a | n/a | n/a | not run |
| H3K56ac | acf_100bp | 2 | 3 | 0.1863 | 0.5153 | [0.3323, 0.6169] | n/a | n/a | n/a | not run |
| H3K56ac | acf_1kb | 2 | 3 | 0.0518 | 0.2318 | [0.1014, 0.2598] | n/a | n/a | n/a | not run |
| H3K56ac | acf_10kb | 2 | 3 | 0.0400 | 0.1483 | [0.0656, 0.1726] | n/a | n/a | n/a | not run |
| H3K56ac | acf_100kb | 2 | 3 | 0.0221 | 0.0985 | [0.0442, 0.1312] | n/a | n/a | n/a | not run |
| H3K56ac | top1_share | 2 | 3 | 0.0716 | 0.0775 | [0.0641, 0.1807] | n/a | n/a | n/a | not run |
| H3K56ac | gc_slope | 2 | 3 | 1.0007 | 5.4064 | [4.0824, 7.0398] | n/a | n/a | n/a | not run |
| H3K56ac | map_slope | 2 | 3 | -0.7997 | -0.7372 | [-1.0918, -0.5800] | n/a | n/a | n/a | not run |
| H3K56ac | w1_log1p_cpm_25bp | 2 | 3 | 0.1022 | 0.1422 | [0.1303, 0.1524] | n/a | n/a | n/a | not run |
| H3K56ac | w1_log1p_cpm_1kb | 2 | 3 | 0.3276 | 0.4010 | [0.3186, 0.4639] | n/a | n/a | n/a | not run |
| H3K56ac | pearson_log1p_cpm_1kb | 2 | 3 | 0.6093 | 0.6269 | [0.5520, 0.6343] | n/a | n/a | n/a | not run |
| H3K56ac | zero_frac | 2 | 3 | 0.5854 | 0.5433 | [0.4176, 0.6549] | n/a | n/a | n/a | report |
| H3K56ac | q50_cpm | 2 | 3 | 0.0000 | 0.0000 | [0.0000, 0.4789] | n/a | n/a | n/a | report |
| H3K56ac | q90_cpm | 2 | 3 | 2.3497 | 2.1286 | [2.0103, 2.3257] | n/a | n/a | n/a | report |
| H3K56ac | q99_cpm | 2 | 3 | 4.0672 | 3.9943 | [3.7520, 6.7379] | n/a | n/a | n/a | report |
| H3K56ac | q999_cpm | 2 | 3 | 6.4169 | 7.9886 | [6.0671, 21.9271] | n/a | n/a | n/a | report |
| H3K79me1 | acf_25bp | 2 | 4 | 0.8111 | 0.8350 | [0.7832, 0.8842] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100bp | 2 | 4 | 0.7164 | 0.6488 | [0.5654, 0.7580] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_1kb | 2 | 4 | 0.4309 | 0.3404 | [0.2606, 0.5457] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_10kb | 2 | 4 | 0.3276 | 0.2499 | [0.2100, 0.4652] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100kb | 2 | 4 | 0.2177 | 0.1620 | [0.1349, 0.2624] | n/a | n/a | n/a | not run |
| H3K79me1 | top1_share | 2 | 4 | 0.1132 | 0.1011 | [0.0700, 0.1661] | n/a | n/a | n/a | not run |
| H3K79me1 | gc_slope | 2 | 4 | 10.6534 | 7.2045 | [6.4880, 16.3737] | n/a | n/a | n/a | not run |
| H3K79me1 | map_slope | 2 | 4 | -0.7322 | -0.8228 | [-0.9151, -0.6588] | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_25bp | 2 | 4 | 0.0942 | 0.1446 | [0.1265, 0.1635] | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_1kb | 2 | 4 | 0.4229 | 0.5900 | [0.5698, 0.7004] | n/a | n/a | n/a | not run |
| H3K79me1 | pearson_log1p_cpm_1kb | 2 | 4 | 0.7424 | 0.6654 | [0.6125, 0.6834] | n/a | n/a | n/a | not run |
| H3K79me1 | zero_frac | 2 | 4 | 0.5604 | 0.5209 | [0.3918, 0.6354] | n/a | n/a | n/a | report |
| H3K79me1 | q50_cpm | 2 | 4 | 0.0000 | 0.2487 | [0.0000, 0.6193] | n/a | n/a | n/a | report |
| H3K79me1 | q90_cpm | 2 | 4 | 2.2348 | 1.9218 | [1.7159, 1.9797] | n/a | n/a | n/a | report |
| H3K79me1 | q99_cpm | 2 | 4 | 6.1778 | 5.7648 | [4.0554, 7.4814] | n/a | n/a | n/a | report |
| H3K79me1 | q999_cpm | 2 | 4 | 10.9749 | 9.2877 | [6.5540, 18.8619] | n/a | n/a | n/a | report |
| H3K79me2 | acf_25bp | 4 | 5 | 0.6014 | 0.7226 | [0.6019, 0.8307] | 0.1066 | 0.341 | 0.937 | pass |
| H3K79me2 | acf_100bp | 4 | 5 | 0.4358 | 0.5448 | [0.5312, 0.7475] | 0.1944 | 0.071 | 0.365 | pass |
| H3K79me2 | acf_1kb | 4 | 5 | 0.2057 | 0.3798 | [0.2637, 0.6516] | 0.2301 | 0.056 | 0.310 | pass |
| H3K79me2 | acf_10kb | 4 | 5 | 0.1491 | 0.2538 | [0.1932, 0.5003] | 0.1781 | 0.048 | 0.262 | pass |
| H3K79me2 | acf_100kb | 4 | 5 | 0.0529 | 0.1430 | [0.0750, 0.1951] | 0.0798 | 0.032 | 0.183 | pass |
| H3K79me2 | top1_share | 4 | 5 | 0.0993 | 0.1728 | [0.0809, 0.2868] | 0.0800 | 0.175 | 0.675 | pass |
| H3K79me2 | gc_slope | 4 | 5 | 1.5658 | 5.0402 | [-0.5450, 16.1752] | 5.7594 | 0.183 | 0.690 | pass |
| H3K79me2 | map_slope | 4 | 5 | -0.7221 | -0.7698 | [-0.9396, -0.6034] | 0.0664 | 0.952 | 1.000 | pass |
| H3K79me2 | w1_log1p_cpm_25bp | 4 | 5 | 0.1276 | 0.1634 | [0.1302, 0.1801] | 0.0266 | 0.413 | 0.976 | pass |
| H3K79me2 | w1_log1p_cpm_1kb | 4 | 5 | 0.5202 | 0.7042 | [0.5557, 0.7681] | 0.1820 | 0.468 | 0.984 | pass |
| H3K79me2 | pearson_log1p_cpm_1kb | 4 | 5 | 0.5798 | 0.5580 | [0.4489, 0.6107] | 0.0334 | 0.675 | 1.000 | pass |
| H3K79me2 | zero_frac | 4 | 5 | 0.5320 | 0.6241 | [0.3806, 0.7157] | n/a | n/a | n/a | report |
| H3K79me2 | q50_cpm | 4 | 5 | 0.0000 | 0.0000 | [0.0000, 0.6117] | n/a | n/a | n/a | report |
| H3K79me2 | q90_cpm | 4 | 5 | 1.6940 | 1.7130 | [1.4678, 1.8897] | n/a | n/a | n/a | report |
| H3K79me2 | q99_cpm | 4 | 5 | 4.8326 | 6.3395 | [4.0307, 13.6685] | n/a | n/a | n/a | report |
| H3K79me2 | q999_cpm | 4 | 5 | 10.8046 | 20.9204 | [8.2454, 30.8355] | n/a | n/a | n/a | report |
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
| H3K9me3 | acf_25bp | 36 | 13 | 0.5008 | 0.4159 | [0.2396, 0.7311] | 0.0848 | 0.160 | 0.635 | pass |
| H3K9me3 | acf_100bp | 36 | 13 | 0.3074 | 0.2863 | [0.1434, 0.5993] | 0.0506 | 0.602 | 0.995 | pass |
| H3K9me3 | acf_1kb | 36 | 13 | 0.0896 | 0.1293 | [0.0657, 0.2453] | 0.0578 | 0.129 | 0.548 | pass |
| H3K9me3 | acf_10kb | 36 | 13 | 0.0394 | 0.0754 | [0.0416, 0.1337] | 0.0219 | 0.146 | 0.597 | pass |
| H3K9me3 | acf_100kb | 36 | 13 | 0.0204 | 0.0491 | [0.0234, 0.0781] | 0.0187 | 0.045 | 0.258 | pass |
| H3K9me3 | top1_share | 36 | 13 | 0.0865 | 0.0889 | [0.0531, 0.1199] | 0.0112 | 0.244 | 0.801 | pass |
| H3K9me3 | gc_slope | 36 | 13 | 0.5584 | 0.1870 | [-3.2561, 10.0203] | 2.7842 | 0.003 | 0.025 | fail |
| H3K9me3 | map_slope | 36 | 13 | -0.5386 | -0.5243 | [-0.7527, -0.3373] | 0.0290 | 0.817 | 1.000 | pass |
| H3K9me3 | w1_log1p_cpm_25bp | 36 | 13 | 0.1161 | 0.1374 | [0.1125, 0.1749] | 0.0228 | 0.071 | 0.353 | pass |
| H3K9me3 | w1_log1p_cpm_1kb | 36 | 13 | 0.1823 | 0.1956 | [0.1637, 0.2957] | 0.1385 | 0.118 | 0.514 | pass |
| H3K9me3 | pearson_log1p_cpm_1kb | 36 | 13 | 0.4992 | 0.4892 | [0.3624, 0.5520] | 0.0186 | 0.796 | 1.000 | pass |
| H3K9me3 | zero_frac | 36 | 13 | 0.6534 | 0.6040 | [0.4192, 0.7103] | n/a | n/a | n/a | report |
| H3K9me3 | q50_cpm | 36 | 13 | 0.0000 | 0.0000 | [0.0000, 0.8572] | n/a | n/a | n/a | report |
| H3K9me3 | q90_cpm | 36 | 13 | 2.1447 | 2.1167 | [1.5934, 2.8191] | n/a | n/a | n/a | report |
| H3K9me3 | q99_cpm | 36 | 13 | 4.6446 | 4.9451 | [3.1975, 6.3735] | n/a | n/a | n/a | report |
| H3K9me3 | q999_cpm | 36 | 13 | 7.7212 | 7.8965 | [4.5197, 13.4050] | n/a | n/a | n/a | report |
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
| H4K5ac | acf_25bp | 4 | 3 | 0.8696 | 0.7970 | [0.6670, 0.8703] | n/a | n/a | n/a | not run |
| H4K5ac | acf_100bp | 4 | 3 | 0.6844 | 0.6672 | [0.3745, 0.7293] | n/a | n/a | n/a | not run |
| H4K5ac | acf_1kb | 4 | 3 | 0.3175 | 0.2399 | [0.1838, 0.5202] | n/a | n/a | n/a | not run |
| H4K5ac | acf_10kb | 4 | 3 | 0.1798 | 0.1763 | [0.1126, 0.3390] | n/a | n/a | n/a | not run |
| H4K5ac | acf_100kb | 4 | 3 | 0.1230 | 0.1345 | [0.0763, 0.2196] | n/a | n/a | n/a | not run |
| H4K5ac | top1_share | 4 | 3 | 0.1391 | 0.0892 | [0.0663, 0.2258] | n/a | n/a | n/a | not run |
| H4K5ac | gc_slope | 4 | 3 | 8.7263 | 8.0535 | [5.6794, 8.1976] | n/a | n/a | n/a | not run |
| H4K5ac | map_slope | 4 | 3 | -0.6921 | -0.9032 | [-1.1973, -0.6755] | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_25bp | 4 | 3 | 0.1117 | 0.1647 | [0.1388, 0.1871] | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_1kb | 4 | 3 | 0.5286 | 0.5983 | [0.5899, 1.0569] | n/a | n/a | n/a | not run |
| H4K5ac | pearson_log1p_cpm_1kb | 4 | 3 | 0.6878 | 0.6358 | [0.4907, 0.6360] | n/a | n/a | n/a | not run |
| H4K5ac | zero_frac | 4 | 3 | 0.5626 | 0.5279 | [0.3661, 0.6615] | n/a | n/a | n/a | report |
| H4K5ac | q50_cpm | 4 | 3 | 0.0000 | 0.0000 | [0.0000, 0.3586] | n/a | n/a | n/a | report |
| H4K5ac | q90_cpm | 4 | 3 | 2.2568 | 1.9592 | [1.7179, 1.9890] | n/a | n/a | n/a | report |
| H4K5ac | q99_cpm | 4 | 3 | 6.4725 | 4.2276 | [3.6503, 9.8268] | n/a | n/a | n/a | report |
| H4K5ac | q999_cpm | 4 | 3 | 15.0159 | 9.3008 | [6.6679, 26.2035] | n/a | n/a | n/a | report |
| H4K8ac | acf_25bp | 8 | 5 | 0.6819 | 0.5968 | [0.5789, 0.8280] | 0.0912 | 0.643 | 0.998 | pass |
| H4K8ac | acf_100bp | 8 | 5 | 0.4478 | 0.4490 | [0.3718, 0.5171] | 0.0921 | 0.552 | 0.993 | pass |
| H4K8ac | acf_1kb | 8 | 5 | 0.2284 | 0.1955 | [0.1459, 0.2313] | 0.0551 | 0.385 | 0.946 | pass |
| H4K8ac | acf_10kb | 8 | 5 | 0.1562 | 0.1467 | [0.1042, 0.1611] | 0.0340 | 0.452 | 0.970 | pass |
| H4K8ac | acf_100kb | 8 | 5 | 0.1226 | 0.1094 | [0.0821, 0.1301] | 0.0294 | 0.400 | 0.956 | pass |
| H4K8ac | top1_share | 8 | 5 | 0.1424 | 0.1391 | [0.0773, 0.1611] | 0.0317 | 0.467 | 0.973 | pass |
| H4K8ac | gc_slope | 8 | 5 | 12.6415 | 18.3448 | [8.9693, 20.2260] | 3.3446 | 0.354 | 0.930 | pass |
| H4K8ac | map_slope | 8 | 5 | -0.6078 | -0.7092 | [-0.7574, -0.6144] | 0.0690 | 0.311 | 0.890 | pass |
| H4K8ac | w1_log1p_cpm_25bp | 8 | 5 | 0.0862 | 0.0650 | [0.0480, 0.1776] | 0.0258 | 0.478 | 0.976 | pass |
| H4K8ac | w1_log1p_cpm_1kb | 8 | 5 | 0.4002 | 0.2837 | [0.2612, 0.4613] | 0.0401 | 0.956 | 1.000 | pass |
| H4K8ac | pearson_log1p_cpm_1kb | 8 | 5 | 0.7354 | 0.7577 | [0.6893, 0.7622] | 0.0197 | 0.632 | 0.998 | pass |
| H4K8ac | zero_frac | 8 | 5 | 0.7217 | 0.7447 | [0.5285, 0.7631] | n/a | n/a | n/a | report |
| H4K8ac | q50_cpm | 8 | 5 | 0.0000 | 0.0000 | [0.0000, 0.5766] | n/a | n/a | n/a | report |
| H4K8ac | q90_cpm | 8 | 5 | 2.1425 | 2.1621 | [1.6890, 3.3171] | n/a | n/a | n/a | report |
| H4K8ac | q99_cpm | 8 | 5 | 7.4053 | 6.5602 | [4.7283, 8.2145] | n/a | n/a | n/a | report |
| H4K8ac | q999_cpm | 8 | 5 | 14.5973 | 13.4131 | [7.0925, 18.7603] | n/a | n/a | n/a | report |
| H4K91ac | acf_25bp | 8 | 4 | 0.6459 | 0.7376 | [0.5907, 0.8192] | 0.0654 | 0.661 | 0.996 | pass |
| H4K91ac | acf_100bp | 8 | 4 | 0.4608 | 0.4896 | [0.4674, 0.6075] | 0.0413 | 0.539 | 0.988 | pass |
| H4K91ac | acf_1kb | 8 | 4 | 0.2042 | 0.2298 | [0.1818, 0.4321] | 0.0636 | 0.404 | 0.960 | pass |
| H4K91ac | acf_10kb | 8 | 4 | 0.1366 | 0.1629 | [0.1327, 0.2790] | 0.0502 | 0.135 | 0.624 | pass |
| H4K91ac | acf_100kb | 8 | 4 | 0.1016 | 0.1197 | [0.0980, 0.1706] | 0.0298 | 0.133 | 0.618 | pass |
| H4K91ac | top1_share | 8 | 4 | 0.1196 | 0.1075 | [0.0818, 0.2481] | 0.0437 | 0.271 | 0.861 | pass |
| H4K91ac | gc_slope | 8 | 4 | 9.4381 | 13.1796 | [8.0188, 20.3930] | 3.8989 | 0.281 | 0.865 | pass |
| H4K91ac | map_slope | 8 | 4 | -0.6500 | -0.7458 | [-1.1728, -0.6870] | 0.1487 | 0.281 | 0.865 | pass |
| H4K91ac | w1_log1p_cpm_25bp | 8 | 4 | 0.1000 | 0.1396 | [0.0926, 0.1629] | 0.0313 | 0.382 | 0.943 | pass |
| H4K91ac | w1_log1p_cpm_1kb | 8 | 4 | 0.3027 | 0.4449 | [0.2813, 0.7979] | 0.1636 | 0.388 | 0.943 | pass |
| H4K91ac | pearson_log1p_cpm_1kb | 8 | 4 | 0.7323 | 0.7309 | [0.5394, 0.7466] | 0.0548 | 0.204 | 0.764 | pass |
| H4K91ac | zero_frac | 8 | 4 | 0.6295 | 0.6546 | [0.5274, 0.7479] | n/a | n/a | n/a | report |
| H4K91ac | q50_cpm | 8 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H4K91ac | q90_cpm | 8 | 4 | 1.9757 | 2.3466 | [2.1417, 2.3530] | n/a | n/a | n/a | report |
| H4K91ac | q99_cpm | 8 | 4 | 6.1823 | 6.1522 | [4.7915, 10.0310] | n/a | n/a | n/a | report |
| H4K91ac | q999_cpm | 8 | 4 | 11.9931 | 10.3773 | [7.4411, 29.8580] | n/a | n/a | n/a | report |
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
| DNase-seq | 0.194 | 0.325 | 0.235 | 0.209 |
| H2AFZ | 0.337 | 0.337 | 0.317 | 0.202 |
| H2AK5ac | 0.099 | 0.243 | 0.160 | 0.303 |
| H2AK9ac | n/a | n/a | n/a | n/a |
| H2BK12ac | 0.231 | 0.356 | 0.414 | 0.407 |
| H2BK15ac | 0.302 | 0.603 | 0.454 | 0.498 |
| H2BK20ac | n/a | n/a | n/a | n/a |
| H3K14ac | 0.162 | 0.193 | 0.232 | 0.244 |
| H3K23ac | 0.116 | 0.241 | 0.112 | 0.141 |
| H3K23me2 | n/a | n/a | n/a | n/a |
| H3K27ac | 0.488 | 0.550 | 0.506 | 0.545 |
| H3K27me3 | 0.331 | 0.451 | 0.363 | 0.435 |
| H3K36me3 | 0.469 | 0.445 | 0.679 | 0.473 |
| H3K4ac | 0.176 | 0.524 | 0.199 | 0.399 |
| H3K4me1 | 0.413 | 0.543 | 0.693 | 0.522 |
| H3K4me2 | 0.467 | 0.431 | 0.736 | 0.485 |
| H3K4me3 | 0.471 | 0.696 | 0.493 | 0.627 |
| H3K56ac | 0.101 | 0.510 | 0.074 | 0.262 |
| H3K79me1 | 0.120 | 0.281 | 0.258 | 0.403 |
| H3K79me2 | 0.346 | 0.615 | 0.199 | 0.613 |
| H3K9me1 | n/a | n/a | n/a | n/a |
| H3K9me3 | 0.396 | 0.361 | 0.327 | 0.183 |
| H3T11ph | n/a | n/a | n/a | n/a |
| H4K12ac | n/a | n/a | n/a | n/a |
| H4K20me1 | n/a | n/a | n/a | n/a |
| H4K5ac | 0.090 | 0.734 | 0.156 | 0.643 |
| H4K8ac | 0.382 | 0.287 | 0.537 | 0.301 |
| H4K91ac | 0.261 | 0.550 | 0.364 | 0.405 |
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
Assays passing: 3 of 8 high-weight; 10 of 30 all
Gate: fail
