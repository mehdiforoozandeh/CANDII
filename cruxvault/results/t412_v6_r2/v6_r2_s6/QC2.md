# QC v2 (set-level rule)

Synthetic `/project/compbio-lab/mfa76/t412/synth/v6_r2_s6/tables/synth` against real `/project/compbio-lab/mfa76/t412/data/tables/eic_v1_3_2_c3` (uniform layer, fold of 15 experiments excluded), chromosomes chr21, seed 0, calibration `/project/compbio-lab/mfa76/t412/code_v6_C24r2/tools/t412/fits/qc2_calibration.json` (alpha 0.1). Per assay, the set of synthetic tracks is compared with the set of real training tracks, both thinned to the set depth; a statistic fails when its min-p adjusted p <= alpha.

| assay | high-weight | syn | gated | real | set log2 depth | validity | marginals | correlation | count model | pass |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | no | 4 | 4 | 3 | 25.25 | pass | not run | not run | fail | fail |
| DNase-seq | yes | 26 | 26 | 16 | 23.50 | pass | fail | pass | pass | fail |
| H2AFZ | no | 2 | 2 | 5 | 23.50 | pass | not run | not run | fail | fail |
| H2AK5ac | no | 4 | 4 | 4 | 22.75 | pass | pass | pass | fail | fail |
| H2AK9ac | no | 6 | 6 | 1 | 24.25 | pass | not run | not run | fail | fail |
| H2BK12ac | no | 6 | 6 | 4 | 23.75 | pass | fail | pass | fail | fail |
| H2BK15ac | no | 6 | 6 | 2 | 23.75 | pass | not run | not run | fail | fail |
| H2BK20ac | no | 4 | 4 | 2 | 24.75 | pass | not run | not run | fail | fail |
| H2BK5ac | no | 2 | 2 | 3 | 24.50 | pass | not run | not run | pass | fail |
| H3K14ac | no | 4 | 4 | 4 | 24.75 | pass | pass | pass | fail | fail |
| H3K18ac | no | 4 | 4 | 4 | 24.75 | pass | pass | pass | fail | fail |
| H3K23ac | no | 4 | 4 | 3 | 22.75 | pass | not run | not run | pass | fail |
| H3K23me2 | no | 4 | 4 | 2 | 24.75 | pass | not run | not run | fail | fail |
| H3K27ac | yes | 36 | 36 | 17 | 22.75 | pass | fail | pass | pass | fail |
| H3K27me3 | yes | 36 | 36 | 10 | 22.75 | pass | fail | pass | pass | fail |
| H3K36me3 | yes | 36 | 36 | 15 | 22.00 | pass | fail | pass | pass | fail |
| H3K4ac | no | 2 | 2 | 5 | 23.25 | pass | not run | not run | fail | fail |
| H3K4me1 | yes | 36 | 36 | 13 | 22.25 | pass | fail | fail | pass | fail |
| H3K4me3 | yes | 36 | 36 | 23 | 22.50 | pass | fail | pass | pass | fail |
| H3K56ac | no | 10 | 10 | 3 | 23.50 | pass | pass | pass | pass | pass |
| H3K79me1 | no | 2 | 2 | 4 | 24.25 | pass | not run | not run | fail | fail |
| H3K79me2 | no | 4 | 4 | 5 | 25.00 | pass | pass | pass | pass | pass |
| H3K9ac | no | 2 | 2 | 6 | 23.75 | pass | not run | not run | fail | fail |
| H3K9me1 | no | 8 | 8 | 2 | 21.25 | pass | not run | not run | fail | fail |
| H3K9me2 | no | 2 | 2 | 1 | 24.50 | pass | not run | not run | fail | fail |
| H3K9me3 | yes | 36 | 36 | 13 | 22.25 | pass | fail | pass | pass | fail |
| H3T11ph | no | 8 | 8 | 1 | 23.75 | pass | not run | not run | fail | fail |
| H4K12ac | no | 2 | 2 | 1 | 24.50 | pass | not run | not run | fail | fail |
| H4K5ac | no | 4 | 4 | 3 | 24.75 | pass | not run | not run | pass | fail |
| H4K8ac | no | 12 | 12 | 4 | 23.50 | pass | fail | pass | fail | fail |
| H4K91ac | no | 6 | 6 | 4 | 23.75 | pass | pass | pass | pass | pass |
| chipseq-control | yes | 36 | 36 | 35 | 21.75 | pass | fail | fail | fail | fail |

| assay | statistic | n syn | n real | syn median | real median | real 5-95 % | set distance | p | adjusted p | status |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | acf_25bp | 4 | 3 | 0.8232 | 0.6965 | [0.6729, 0.7018] | n/a | n/a | n/a | not run |
| ATAC-seq | acf_100bp | 4 | 3 | 0.6364 | 0.5433 | [0.4969, 0.5933] | n/a | n/a | n/a | not run |
| ATAC-seq | acf_1kb | 4 | 3 | 0.2749 | 0.2640 | [0.1844, 0.2964] | n/a | n/a | n/a | not run |
| ATAC-seq | acf_10kb | 4 | 3 | 0.1003 | 0.1336 | [0.0908, 0.1433] | n/a | n/a | n/a | not run |
| ATAC-seq | acf_100kb | 4 | 3 | 0.0652 | 0.0925 | [0.0486, 0.1026] | n/a | n/a | n/a | not run |
| ATAC-seq | top1_share | 4 | 3 | 0.1389 | 0.1113 | [0.0694, 0.1895] | n/a | n/a | n/a | not run |
| ATAC-seq | gc_slope | 4 | 3 | 4.9917 | 4.2299 | [3.1928, 4.9812] | n/a | n/a | n/a | not run |
| ATAC-seq | map_slope | 4 | 3 | -0.1830 | 0.0169 | [-0.0533, 0.0673] | n/a | n/a | n/a | not run |
| ATAC-seq | w1_log1p_cpm_25bp | 4 | 3 | 0.1166 | 0.0659 | [0.0489, 0.0684] | n/a | n/a | n/a | not run |
| ATAC-seq | w1_log1p_cpm_1kb | 4 | 3 | 0.3643 | 0.1808 | [0.1319, 0.1941] | n/a | n/a | n/a | not run |
| ATAC-seq | pearson_log1p_cpm_1kb | 4 | 3 | 0.7190 | 0.7747 | [0.7605, 0.7877] | n/a | n/a | n/a | not run |
| ATAC-seq | zero_frac | 4 | 3 | 0.4119 | 0.2545 | [0.2274, 0.2899] | n/a | n/a | n/a | report |
| ATAC-seq | q50_cpm | 4 | 3 | 0.2046 | 0.3541 | [0.3514, 0.6601] | n/a | n/a | n/a | report |
| ATAC-seq | q90_cpm | 4 | 3 | 1.7267 | 1.4164 | [1.4055, 1.7034] | n/a | n/a | n/a | report |
| ATAC-seq | q99_cpm | 4 | 3 | 5.5037 | 4.2493 | [3.2360, 5.4804] | n/a | n/a | n/a | report |
| ATAC-seq | q999_cpm | 4 | 3 | 16.8703 | 14.1644 | [7.6634, 26.3780] | n/a | n/a | n/a | report |
| DNase-seq | acf_25bp | 26 | 16 | 0.6439 | 0.4877 | [0.3241, 0.6248] | 0.1577 | 0.010 | 0.045 | fail |
| DNase-seq | acf_100bp | 26 | 16 | 0.5195 | 0.4091 | [0.2699, 0.5227] | 0.1542 | 0.012 | 0.054 | fail |
| DNase-seq | acf_1kb | 26 | 16 | 0.2534 | 0.1365 | [0.0817, 0.2648] | 0.1071 | 0.002 | 0.013 | fail |
| DNase-seq | acf_10kb | 26 | 16 | 0.1371 | 0.0592 | [0.0358, 0.1547] | 0.0594 | 0.001 | 0.005 | fail |
| DNase-seq | acf_100kb | 26 | 16 | 0.1078 | 0.0391 | [0.0216, 0.1069] | 0.0552 | 0.000 | 0.003 | fail |
| DNase-seq | top1_share | 26 | 16 | 0.2146 | 0.2103 | [0.1119, 0.3261] | 0.0326 | 0.526 | 0.962 | pass |
| DNase-seq | gc_slope | 26 | 16 | 8.6407 | 3.7689 | [1.0551, 5.8812] | 5.5357 | 0.000 | 0.003 | fail |
| DNase-seq | map_slope | 26 | 16 | -0.6649 | -0.7122 | [-0.8822, -0.5378] | 0.0481 | 0.247 | 0.674 | pass |
| DNase-seq | w1_log1p_cpm_25bp | 26 | 16 | 0.0718 | 0.0622 | [0.0389, 0.1107] | 0.0200 | 0.065 | 0.240 | pass |
| DNase-seq | w1_log1p_cpm_1kb | 26 | 16 | 0.3426 | 0.2204 | [0.1623, 0.3198] | 0.3346 | 0.002 | 0.013 | fail |
| DNase-seq | pearson_log1p_cpm_1kb | 26 | 16 | 0.6341 | 0.6258 | [0.5610, 0.6831] | 0.0361 | 0.096 | 0.336 | pass |
| DNase-seq | zero_frac | 26 | 16 | 0.6506 | 0.6403 | [0.6004, 0.7317] | n/a | n/a | n/a | report |
| DNase-seq | q50_cpm | 26 | 16 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| DNase-seq | q90_cpm | 26 | 16 | 2.0640 | 2.2406 | [1.1807, 2.4570] | n/a | n/a | n/a | report |
| DNase-seq | q99_cpm | 26 | 16 | 6.7653 | 6.4098 | [4.8061, 9.4135] | n/a | n/a | n/a | report |
| DNase-seq | q999_cpm | 26 | 16 | 29.9893 | 29.7487 | [12.9204, 51.5324] | n/a | n/a | n/a | report |
| H2AFZ | acf_25bp | 2 | 5 | 0.7561 | 0.5117 | [0.4304, 0.7240] | n/a | n/a | n/a | not run |
| H2AFZ | acf_100bp | 2 | 5 | 0.5455 | 0.4488 | [0.2825, 0.5278] | n/a | n/a | n/a | not run |
| H2AFZ | acf_1kb | 2 | 5 | 0.2372 | 0.2072 | [0.0919, 0.2960] | n/a | n/a | n/a | not run |
| H2AFZ | acf_10kb | 2 | 5 | 0.0903 | 0.1075 | [0.0573, 0.1902] | n/a | n/a | n/a | not run |
| H2AFZ | acf_100kb | 2 | 5 | 0.0585 | 0.0638 | [0.0352, 0.1320] | n/a | n/a | n/a | not run |
| H2AFZ | top1_share | 2 | 5 | 0.2279 | 0.1402 | [0.0961, 0.1810] | n/a | n/a | n/a | not run |
| H2AFZ | gc_slope | 2 | 5 | 10.5341 | 3.1351 | [0.6076, 16.6364] | n/a | n/a | n/a | not run |
| H2AFZ | map_slope | 2 | 5 | -0.6565 | -0.8775 | [-0.9340, -0.6497] | n/a | n/a | n/a | not run |
| H2AFZ | w1_log1p_cpm_25bp | 2 | 5 | 0.1331 | 0.1046 | [0.0836, 0.1566] | n/a | n/a | n/a | not run |
| H2AFZ | w1_log1p_cpm_1kb | 2 | 5 | 0.6468 | 0.2923 | [0.2396, 0.5900] | n/a | n/a | n/a | not run |
| H2AFZ | pearson_log1p_cpm_1kb | 2 | 5 | 0.5254 | 0.5715 | [0.3696, 0.5911] | n/a | n/a | n/a | not run |
| H2AFZ | zero_frac | 2 | 5 | 0.6978 | 0.6378 | [0.4908, 0.7063] | n/a | n/a | n/a | report |
| H2AFZ | q50_cpm | 2 | 5 | 0.0000 | 0.0000 | [0.0000, 0.5802] | n/a | n/a | n/a | report |
| H2AFZ | q90_cpm | 2 | 5 | 1.7177 | 2.1864 | [1.5756, 2.8212] | n/a | n/a | n/a | report |
| H2AFZ | q99_cpm | 2 | 5 | 8.2072 | 5.4660 | [5.1331, 8.0707] | n/a | n/a | n/a | report |
| H2AFZ | q999_cpm | 2 | 5 | 28.6954 | 15.7131 | [9.9656, 21.1528] | n/a | n/a | n/a | report |
| H2AK5ac | acf_25bp | 4 | 4 | 0.8236 | 0.4389 | [0.3177, 0.5751] | 0.3295 | 0.057 | 0.271 | pass |
| H2AK5ac | acf_100bp | 4 | 4 | 0.6890 | 0.3688 | [0.2567, 0.4403] | 0.2787 | 0.057 | 0.271 | pass |
| H2AK5ac | acf_1kb | 4 | 4 | 0.3535 | 0.2049 | [0.1568, 0.3210] | 0.1200 | 0.171 | 0.657 | pass |
| H2AK5ac | acf_10kb | 4 | 4 | 0.2476 | 0.1524 | [0.1223, 0.2333] | 0.0720 | 0.171 | 0.657 | pass |
| H2AK5ac | acf_100kb | 4 | 4 | 0.1874 | 0.1129 | [0.0834, 0.1530] | 0.0669 | 0.057 | 0.271 | pass |
| H2AK5ac | top1_share | 4 | 4 | 0.2046 | 0.1347 | [0.0917, 0.2080] | 0.0594 | 0.257 | 0.857 | pass |
| H2AK5ac | gc_slope | 4 | 4 | 18.9492 | 11.3315 | [9.2586, 18.5366] | 6.2435 | 0.171 | 0.657 | pass |
| H2AK5ac | map_slope | 4 | 4 | -0.5559 | -0.8625 | [-1.1179, -0.6265] | 0.2635 | 0.057 | 0.271 | pass |
| H2AK5ac | w1_log1p_cpm_25bp | 4 | 4 | 0.0875 | 0.0795 | [0.0702, 0.1593] | 0.0199 | 0.686 | 1.000 | pass |
| H2AK5ac | w1_log1p_cpm_1kb | 4 | 4 | 0.6305 | 0.4140 | [0.3630, 0.8403] | 0.1296 | 0.686 | 1.000 | pass |
| H2AK5ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.7192 | 0.7350 | [0.6326, 0.7468] | 0.0272 | 0.886 | 1.000 | pass |
| H2AK5ac | zero_frac | 4 | 4 | 0.7511 | 0.7850 | [0.6694, 0.8265] | n/a | n/a | n/a | report |
| H2AK5ac | q50_cpm | 4 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H2AK5ac | q90_cpm | 4 | 4 | 2.0712 | 2.4388 | [2.2970, 2.6108] | n/a | n/a | n/a | report |
| H2AK5ac | q99_cpm | 4 | 4 | 9.1210 | 7.0633 | [5.5119, 9.3962] | n/a | n/a | n/a | report |
| H2AK5ac | q999_cpm | 4 | 4 | 22.5975 | 12.9083 | [8.5614, 22.7945] | n/a | n/a | n/a | report |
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
| H2BK12ac | acf_25bp | 6 | 4 | 0.7903 | 0.6546 | [0.5727, 0.7380] | 0.1506 | 0.110 | 0.462 | pass |
| H2BK12ac | acf_100bp | 6 | 4 | 0.6377 | 0.4916 | [0.3643, 0.5231] | 0.2047 | 0.057 | 0.262 | pass |
| H2BK12ac | acf_1kb | 6 | 4 | 0.3287 | 0.2518 | [0.1646, 0.3038] | 0.1119 | 0.129 | 0.510 | pass |
| H2BK12ac | acf_10kb | 6 | 4 | 0.2292 | 0.1728 | [0.1219, 0.2251] | 0.0682 | 0.114 | 0.476 | pass |
| H2BK12ac | acf_100kb | 6 | 4 | 0.1764 | 0.1169 | [0.0899, 0.1578] | 0.0632 | 0.057 | 0.262 | pass |
| H2BK12ac | top1_share | 6 | 4 | 0.1772 | 0.1157 | [0.0859, 0.1612] | 0.0867 | 0.152 | 0.571 | pass |
| H2BK12ac | gc_slope | 6 | 4 | 15.3845 | 16.3615 | [9.2850, 21.2721] | 3.4177 | 0.686 | 1.000 | pass |
| H2BK12ac | map_slope | 6 | 4 | -0.5724 | -0.7910 | [-0.8403, -0.7477] | 0.2131 | 0.005 | 0.029 | fail |
| H2BK12ac | w1_log1p_cpm_25bp | 6 | 4 | 0.1044 | 0.1031 | [0.0792, 0.1422] | 0.0130 | 0.829 | 1.000 | pass |
| H2BK12ac | w1_log1p_cpm_1kb | 6 | 4 | 0.3330 | 0.4949 | [0.4870, 0.5457] | 0.2871 | 0.248 | 0.771 | pass |
| H2BK12ac | pearson_log1p_cpm_1kb | 6 | 4 | 0.7571 | 0.7531 | [0.7320, 0.7658] | 0.0064 | 1.000 | 1.000 | pass |
| H2BK12ac | zero_frac | 6 | 4 | 0.6522 | 0.6678 | [0.5655, 0.7234] | n/a | n/a | n/a | report |
| H2BK12ac | q50_cpm | 6 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H2BK12ac | q90_cpm | 6 | 4 | 1.9011 | 2.4198 | [1.8113, 2.5654] | n/a | n/a | n/a | report |
| H2BK12ac | q99_cpm | 6 | 4 | 8.3043 | 6.1091 | [4.9906, 7.6404] | n/a | n/a | n/a | report |
| H2BK12ac | q999_cpm | 6 | 4 | 19.3377 | 11.9502 | [7.6146, 16.5541] | n/a | n/a | n/a | report |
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
| H2BK5ac | acf_25bp | 2 | 3 | 0.7147 | 0.8050 | [0.6997, 0.8095] | n/a | n/a | n/a | not run |
| H2BK5ac | acf_100bp | 2 | 3 | 0.4021 | 0.6528 | [0.3812, 0.6731] | n/a | n/a | n/a | not run |
| H2BK5ac | acf_1kb | 2 | 3 | 0.1258 | 0.2947 | [0.1479, 0.4723] | n/a | n/a | n/a | not run |
| H2BK5ac | acf_10kb | 2 | 3 | 0.0906 | 0.1989 | [0.0983, 0.2684] | n/a | n/a | n/a | not run |
| H2BK5ac | acf_100kb | 2 | 3 | 0.0624 | 0.1405 | [0.0651, 0.1584] | n/a | n/a | n/a | not run |
| H2BK5ac | top1_share | 2 | 3 | 0.0691 | 0.0821 | [0.0780, 0.2271] | n/a | n/a | n/a | not run |
| H2BK5ac | gc_slope | 2 | 3 | 4.8568 | 5.2110 | [4.0064, 7.7865] | n/a | n/a | n/a | not run |
| H2BK5ac | map_slope | 2 | 3 | -0.6019 | -0.7778 | [-0.8050, -0.7610] | n/a | n/a | n/a | not run |
| H2BK5ac | w1_log1p_cpm_25bp | 2 | 3 | 0.1136 | 0.1268 | [0.1194, 0.1495] | n/a | n/a | n/a | not run |
| H2BK5ac | w1_log1p_cpm_1kb | 2 | 3 | 0.2299 | 0.4817 | [0.3970, 0.6354] | n/a | n/a | n/a | not run |
| H2BK5ac | pearson_log1p_cpm_1kb | 2 | 3 | 0.6734 | 0.6170 | [0.5598, 0.6203] | n/a | n/a | n/a | not run |
| H2BK5ac | zero_frac | 2 | 3 | 0.4502 | 0.4801 | [0.3972, 0.6002] | n/a | n/a | n/a | report |
| H2BK5ac | q50_cpm | 2 | 3 | 0.2604 | 0.4624 | [0.0462, 0.7083] | n/a | n/a | n/a | report |
| H2BK5ac | q90_cpm | 2 | 3 | 1.6865 | 1.9478 | [1.8595, 2.1811] | n/a | n/a | n/a | report |
| H2BK5ac | q99_cpm | 2 | 3 | 4.0860 | 4.4140 | [4.1871, 9.2064] | n/a | n/a | n/a | report |
| H2BK5ac | q999_cpm | 2 | 3 | 6.2933 | 8.3237 | [7.4534, 26.5430] | n/a | n/a | n/a | report |
| H3K14ac | acf_25bp | 4 | 4 | 0.9287 | 0.8474 | [0.8303, 0.9038] | 0.0659 | 0.114 | 0.571 | pass |
| H3K14ac | acf_100bp | 4 | 4 | 0.7899 | 0.6339 | [0.6034, 0.6760] | 0.1697 | 0.029 | 0.171 | pass |
| H3K14ac | acf_1kb | 4 | 4 | 0.4277 | 0.3356 | [0.2841, 0.4596] | 0.0847 | 0.257 | 0.829 | pass |
| H3K14ac | acf_10kb | 4 | 4 | 0.2791 | 0.2384 | [0.1957, 0.3429] | 0.0432 | 0.486 | 0.971 | pass |
| H3K14ac | acf_100kb | 4 | 4 | 0.2233 | 0.1866 | [0.1515, 0.2506] | 0.0393 | 0.486 | 0.971 | pass |
| H3K14ac | top1_share | 4 | 4 | 0.2721 | 0.1257 | [0.0938, 0.1552] | 0.1446 | 0.029 | 0.171 | pass |
| H3K14ac | gc_slope | 4 | 4 | 17.7679 | 15.9545 | [7.8515, 22.1685] | 5.2236 | 0.486 | 0.971 | pass |
| H3K14ac | map_slope | 4 | 4 | -0.5789 | -0.8602 | [-0.9854, -0.7881] | 0.3009 | 0.029 | 0.171 | pass |
| H3K14ac | w1_log1p_cpm_25bp | 4 | 4 | 0.0964 | 0.0554 | [0.0460, 0.0931] | 0.0378 | 0.086 | 0.486 | pass |
| H3K14ac | w1_log1p_cpm_1kb | 4 | 4 | 0.4730 | 0.2187 | [0.1900, 0.3258] | 0.2711 | 0.086 | 0.486 | pass |
| H3K14ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.7870 | 0.7789 | [0.6128, 0.8083] | 0.0581 | 0.686 | 1.000 | pass |
| H3K14ac | zero_frac | 4 | 4 | 0.5725 | 0.5820 | [0.4863, 0.5989] | n/a | n/a | n/a | report |
| H3K14ac | q50_cpm | 4 | 4 | 0.0000 | 0.0000 | [0.0000, 0.4689] | n/a | n/a | n/a | report |
| H3K14ac | q90_cpm | 4 | 4 | 1.7244 | 2.1871 | [1.9849, 2.4306] | n/a | n/a | n/a | report |
| H3K14ac | q99_cpm | 4 | 4 | 9.4143 | 6.3393 | [4.6772, 7.6143] | n/a | n/a | n/a | report |
| H3K14ac | q999_cpm | 4 | 4 | 36.2165 | 13.1450 | [9.6380, 16.6601] | n/a | n/a | n/a | report |
| H3K18ac | acf_25bp | 4 | 4 | 0.9418 | 0.8407 | [0.7734, 0.9118] | 0.0854 | 0.143 | 0.571 | pass |
| H3K18ac | acf_100bp | 4 | 4 | 0.8227 | 0.6279 | [0.5388, 0.7759] | 0.1498 | 0.200 | 0.686 | pass |
| H3K18ac | acf_1kb | 4 | 4 | 0.4510 | 0.3341 | [0.2517, 0.5765] | 0.0934 | 0.429 | 0.971 | pass |
| H3K18ac | acf_10kb | 4 | 4 | 0.2861 | 0.2450 | [0.1764, 0.3706] | 0.0457 | 0.657 | 1.000 | pass |
| H3K18ac | acf_100kb | 4 | 4 | 0.2213 | 0.1874 | [0.1327, 0.2312] | 0.0368 | 0.486 | 1.000 | pass |
| H3K18ac | top1_share | 4 | 4 | 0.2169 | 0.1120 | [0.0905, 0.2356] | 0.0839 | 0.171 | 0.586 | pass |
| H3K18ac | gc_slope | 4 | 4 | 14.7031 | 13.6643 | [7.7922, 20.8025] | 2.1660 | 0.771 | 1.000 | pass |
| H3K18ac | map_slope | 4 | 4 | -0.5583 | -0.8207 | [-1.0232, -0.7324] | 0.2688 | 0.143 | 0.571 | pass |
| H3K18ac | w1_log1p_cpm_25bp | 4 | 4 | 0.0974 | 0.0893 | [0.0641, 0.1329] | 0.0095 | 0.857 | 1.000 | pass |
| H3K18ac | w1_log1p_cpm_1kb | 4 | 4 | 0.5148 | 0.4687 | [0.3142, 0.9163] | 0.1424 | 0.857 | 1.000 | pass |
| H3K18ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.7783 | 0.7776 | [0.4971, 0.8353] | 0.0868 | 0.686 | 1.000 | pass |
| H3K18ac | zero_frac | 4 | 4 | 0.5151 | 0.5735 | [0.4998, 0.6694] | n/a | n/a | n/a | report |
| H3K18ac | q50_cpm | 4 | 4 | 0.0286 | 0.0000 | [0.0000, 0.5178] | n/a | n/a | n/a | report |
| H3K18ac | q90_cpm | 4 | 4 | 1.7565 | 2.0078 | [1.6614, 2.4939] | n/a | n/a | n/a | report |
| H3K18ac | q99_cpm | 4 | 4 | 8.4852 | 5.8303 | [4.9064, 10.2334] | n/a | n/a | n/a | report |
| H3K18ac | q999_cpm | 4 | 4 | 26.3134 | 11.4069 | [8.9504, 26.5606] | n/a | n/a | n/a | report |
| H3K23ac | acf_25bp | 4 | 3 | 0.7118 | 0.4588 | [0.4461, 0.4751] | n/a | n/a | n/a | not run |
| H3K23ac | acf_100bp | 4 | 3 | 0.5304 | 0.3544 | [0.2786, 0.3563] | n/a | n/a | n/a | not run |
| H3K23ac | acf_1kb | 4 | 3 | 0.2657 | 0.1666 | [0.1340, 0.2380] | n/a | n/a | n/a | not run |
| H3K23ac | acf_10kb | 4 | 3 | 0.1790 | 0.1264 | [0.1011, 0.1702] | n/a | n/a | n/a | not run |
| H3K23ac | acf_100kb | 4 | 3 | 0.1439 | 0.1035 | [0.0820, 0.1214] | n/a | n/a | n/a | not run |
| H3K23ac | top1_share | 4 | 3 | 0.2181 | 0.1335 | [0.1075, 0.1715] | n/a | n/a | n/a | not run |
| H3K23ac | gc_slope | 4 | 3 | 16.1432 | 15.1917 | [7.3457, 19.9984] | n/a | n/a | n/a | not run |
| H3K23ac | map_slope | 4 | 3 | -0.4521 | -0.7838 | [-1.1787, -0.5685] | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_25bp | 4 | 3 | 0.1047 | 0.0796 | [0.0786, 0.1359] | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_1kb | 4 | 3 | 0.4216 | 0.3600 | [0.2627, 0.3769] | n/a | n/a | n/a | not run |
| H3K23ac | pearson_log1p_cpm_1kb | 4 | 3 | 0.7183 | 0.6534 | [0.5292, 0.6707] | n/a | n/a | n/a | not run |
| H3K23ac | zero_frac | 4 | 3 | 0.7352 | 0.8095 | [0.7279, 0.8126] | n/a | n/a | n/a | report |
| H3K23ac | q50_cpm | 4 | 3 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K23ac | q90_cpm | 4 | 3 | 2.5046 | 2.5833 | [1.8008, 2.7211] | n/a | n/a | n/a | report |
| H3K23ac | q99_cpm | 4 | 3 | 9.0799 | 7.7500 | [6.9450, 8.1633] | n/a | n/a | n/a | report |
| H3K23ac | q999_cpm | 4 | 3 | 25.4874 | 13.6820 | [9.0807, 17.6433] | n/a | n/a | n/a | report |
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
| H3K27ac | acf_25bp | 36 | 17 | 0.5587 | 0.4155 | [0.2180, 0.6697] | 0.1291 | 0.027 | 0.135 | pass |
| H3K27ac | acf_100bp | 36 | 17 | 0.4037 | 0.3443 | [0.1884, 0.6273] | 0.0820 | 0.268 | 0.780 | pass |
| H3K27ac | acf_1kb | 36 | 17 | 0.2216 | 0.1555 | [0.0849, 0.4406] | 0.0640 | 0.236 | 0.733 | pass |
| H3K27ac | acf_10kb | 36 | 17 | 0.0979 | 0.0783 | [0.0418, 0.1730] | 0.0171 | 0.462 | 0.957 | pass |
| H3K27ac | acf_100kb | 36 | 17 | 0.0695 | 0.0554 | [0.0223, 0.0879] | 0.0185 | 0.112 | 0.449 | pass |
| H3K27ac | top1_share | 36 | 17 | 0.2264 | 0.1874 | [0.0884, 0.4915] | 0.0620 | 0.109 | 0.442 | pass |
| H3K27ac | gc_slope | 36 | 17 | 7.6756 | 5.4266 | [0.1576, 10.3490] | 2.8127 | 0.005 | 0.035 | fail |
| H3K27ac | map_slope | 36 | 17 | -0.6344 | -0.6860 | [-0.9342, -0.5299] | 0.0589 | 0.113 | 0.452 | pass |
| H3K27ac | w1_log1p_cpm_25bp | 36 | 17 | 0.1190 | 0.1360 | [0.1030, 0.1788] | 0.0106 | 0.544 | 0.984 | pass |
| H3K27ac | w1_log1p_cpm_1kb | 36 | 17 | 0.3637 | 0.4086 | [0.2900, 1.0674] | 0.2096 | 0.060 | 0.269 | pass |
| H3K27ac | pearson_log1p_cpm_1kb | 36 | 17 | 0.4746 | 0.4805 | [0.3889, 0.5465] | 0.0148 | 0.764 | 1.000 | pass |
| H3K27ac | zero_frac | 36 | 17 | 0.7913 | 0.7133 | [0.5946, 0.8552] | n/a | n/a | n/a | report |
| H3K27ac | q50_cpm | 36 | 17 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K27ac | q90_cpm | 36 | 17 | 2.0210 | 2.1499 | [1.3464, 2.5909] | n/a | n/a | n/a | report |
| H3K27ac | q99_cpm | 36 | 17 | 8.0921 | 6.9317 | [4.8011, 11.6688] | n/a | n/a | n/a | report |
| H3K27ac | q999_cpm | 36 | 17 | 28.8453 | 23.4858 | [9.3624, 69.5714] | n/a | n/a | n/a | report |
| H3K27me3 | acf_25bp | 36 | 10 | 0.4614 | 0.3181 | [0.2139, 0.6109] | 0.1342 | 0.059 | 0.278 | pass |
| H3K27me3 | acf_100bp | 36 | 10 | 0.3268 | 0.2271 | [0.1296, 0.5399] | 0.1158 | 0.116 | 0.460 | pass |
| H3K27me3 | acf_1kb | 36 | 10 | 0.1686 | 0.1242 | [0.0513, 0.3734] | 0.0409 | 0.749 | 0.999 | pass |
| H3K27me3 | acf_10kb | 36 | 10 | 0.1196 | 0.0824 | [0.0361, 0.2830] | 0.0211 | 0.901 | 1.000 | pass |
| H3K27me3 | acf_100kb | 36 | 10 | 0.0769 | 0.0510 | [0.0194, 0.1774] | 0.0151 | 0.848 | 1.000 | pass |
| H3K27me3 | top1_share | 36 | 10 | 0.1040 | 0.1137 | [0.0780, 0.1990] | 0.0122 | 0.787 | 1.000 | pass |
| H3K27me3 | gc_slope | 36 | 10 | 6.8236 | 7.6169 | [1.0550, 12.1197] | 1.2798 | 0.636 | 0.994 | pass |
| H3K27me3 | map_slope | 36 | 10 | -0.6393 | -0.7334 | [-1.0401, -0.5804] | 0.1081 | 0.018 | 0.095 | fail |
| H3K27me3 | w1_log1p_cpm_25bp | 36 | 10 | 0.1150 | 0.0773 | [0.0594, 0.1852] | 0.0227 | 0.081 | 0.350 | pass |
| H3K27me3 | w1_log1p_cpm_1kb | 36 | 10 | 0.2191 | 0.1626 | [0.1302, 0.8530] | 0.0679 | 0.784 | 0.999 | pass |
| H3K27me3 | pearson_log1p_cpm_1kb | 36 | 10 | 0.5937 | 0.5589 | [0.4888, 0.6521] | 0.0210 | 0.685 | 0.998 | pass |
| H3K27me3 | zero_frac | 36 | 10 | 0.6797 | 0.7571 | [0.6030, 0.8002] | n/a | n/a | n/a | report |
| H3K27me3 | q50_cpm | 36 | 10 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K27me3 | q90_cpm | 36 | 10 | 2.2040 | 2.2152 | [1.7552, 3.0166] | n/a | n/a | n/a | report |
| H3K27me3 | q99_cpm | 36 | 10 | 5.9333 | 6.4506 | [4.3294, 8.7930] | n/a | n/a | n/a | report |
| H3K27me3 | q999_cpm | 36 | 10 | 11.2020 | 11.7912 | [6.6129, 24.7592] | n/a | n/a | n/a | report |
| H3K36me3 | acf_25bp | 36 | 15 | 0.4041 | 0.3234 | [0.1384, 0.5028] | 0.1343 | 0.057 | 0.255 | pass |
| H3K36me3 | acf_100bp | 36 | 15 | 0.3104 | 0.2357 | [0.1090, 0.4474] | 0.1354 | 0.067 | 0.288 | pass |
| H3K36me3 | acf_1kb | 36 | 15 | 0.2022 | 0.1404 | [0.0518, 0.3638] | 0.1022 | 0.132 | 0.489 | pass |
| H3K36me3 | acf_10kb | 36 | 15 | 0.1492 | 0.1077 | [0.0384, 0.2794] | 0.0678 | 0.174 | 0.602 | pass |
| H3K36me3 | acf_100kb | 36 | 15 | 0.0708 | 0.0569 | [0.0183, 0.1237] | 0.0331 | 0.130 | 0.484 | pass |
| H3K36me3 | top1_share | 36 | 15 | 0.1591 | 0.1636 | [0.0963, 0.2287] | 0.0154 | 0.526 | 0.976 | pass |
| H3K36me3 | gc_slope | 36 | 15 | 5.1962 | 6.8375 | [-0.6105, 10.5749] | 1.2710 | 0.400 | 0.922 | pass |
| H3K36me3 | map_slope | 36 | 15 | -0.6464 | -0.7460 | [-0.9338, -0.5696] | 0.0875 | 0.017 | 0.092 | fail |
| H3K36me3 | w1_log1p_cpm_25bp | 36 | 15 | 0.0927 | 0.0797 | [0.0590, 0.1726] | 0.0105 | 0.673 | 0.999 | pass |
| H3K36me3 | w1_log1p_cpm_1kb | 36 | 15 | 0.4112 | 0.3363 | [0.2740, 0.7327] | 0.2280 | 0.046 | 0.213 | pass |
| H3K36me3 | pearson_log1p_cpm_1kb | 36 | 15 | 0.5249 | 0.5153 | [0.4063, 0.5652] | 0.0182 | 0.723 | 1.000 | pass |
| H3K36me3 | zero_frac | 36 | 15 | 0.8153 | 0.8333 | [0.7301, 0.8821] | n/a | n/a | n/a | report |
| H3K36me3 | q50_cpm | 36 | 15 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K36me3 | q90_cpm | 36 | 15 | 2.7109 | 3.2141 | [2.1795, 4.8753] | n/a | n/a | n/a | report |
| H3K36me3 | q99_cpm | 36 | 15 | 8.6511 | 8.1429 | [4.3590, 12.2247] | n/a | n/a | n/a | report |
| H3K36me3 | q999_cpm | 36 | 15 | 15.2588 | 16.1006 | [8.7181, 22.5947] | n/a | n/a | n/a | report |
| H3K4ac | acf_25bp | 2 | 5 | 0.8961 | 0.5706 | [0.4155, 0.6797] | n/a | n/a | n/a | not run |
| H3K4ac | acf_100bp | 2 | 5 | 0.7463 | 0.4244 | [0.3202, 0.5484] | n/a | n/a | n/a | not run |
| H3K4ac | acf_1kb | 2 | 5 | 0.4332 | 0.2103 | [0.1320, 0.4026] | n/a | n/a | n/a | not run |
| H3K4ac | acf_10kb | 2 | 5 | 0.2754 | 0.1591 | [0.0986, 0.2584] | n/a | n/a | n/a | not run |
| H3K4ac | acf_100kb | 2 | 5 | 0.2114 | 0.1086 | [0.0758, 0.1601] | n/a | n/a | n/a | not run |
| H3K4ac | top1_share | 2 | 5 | 0.2548 | 0.1203 | [0.0717, 0.2340] | n/a | n/a | n/a | not run |
| H3K4ac | gc_slope | 2 | 5 | 23.8255 | 10.7055 | [8.2816, 17.2181] | n/a | n/a | n/a | not run |
| H3K4ac | map_slope | 2 | 5 | -0.6745 | -0.7962 | [-1.0188, -0.6249] | n/a | n/a | n/a | not run |
| H3K4ac | w1_log1p_cpm_25bp | 2 | 5 | 0.0911 | 0.1402 | [0.1064, 0.1739] | n/a | n/a | n/a | not run |
| H3K4ac | w1_log1p_cpm_1kb | 2 | 5 | 0.7867 | 0.4283 | [0.3731, 0.8654] | n/a | n/a | n/a | not run |
| H3K4ac | pearson_log1p_cpm_1kb | 2 | 5 | 0.7049 | 0.7473 | [0.5647, 0.7593] | n/a | n/a | n/a | not run |
| H3K4ac | zero_frac | 2 | 5 | 0.7042 | 0.7172 | [0.5292, 0.7907] | n/a | n/a | n/a | report |
| H3K4ac | q50_cpm | 2 | 5 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4ac | q90_cpm | 2 | 5 | 1.8748 | 2.4066 | [1.6704, 3.1107] | n/a | n/a | n/a | report |
| H3K4ac | q99_cpm | 2 | 5 | 10.1574 | 6.4240 | [4.2910, 11.0480] | n/a | n/a | n/a | report |
| H3K4ac | q999_cpm | 2 | 5 | 30.8501 | 12.8480 | [6.4869, 25.7816] | n/a | n/a | n/a | report |
| H3K4me1 | acf_25bp | 36 | 13 | 0.4776 | 0.3969 | [0.1306, 0.5998] | 0.1039 | 0.195 | 0.683 | pass |
| H3K4me1 | acf_100bp | 36 | 13 | 0.4089 | 0.2877 | [0.1082, 0.5642] | 0.1025 | 0.179 | 0.648 | pass |
| H3K4me1 | acf_1kb | 36 | 13 | 0.2714 | 0.1636 | [0.0523, 0.3919] | 0.0706 | 0.226 | 0.743 | pass |
| H3K4me1 | acf_10kb | 36 | 13 | 0.1433 | 0.0798 | [0.0316, 0.2012] | 0.0399 | 0.159 | 0.600 | pass |
| H3K4me1 | acf_100kb | 36 | 13 | 0.0965 | 0.0532 | [0.0136, 0.1330] | 0.0356 | 0.058 | 0.273 | pass |
| H3K4me1 | top1_share | 36 | 13 | 0.1574 | 0.1779 | [0.0835, 0.3315] | 0.0325 | 0.139 | 0.545 | pass |
| H3K4me1 | gc_slope | 36 | 13 | 7.0404 | 4.9152 | [-1.1036, 12.4301] | 1.9991 | 0.145 | 0.558 | pass |
| H3K4me1 | map_slope | 36 | 13 | -0.5880 | -0.7754 | [-1.0502, -0.5318] | 0.1895 | 0.000 | 0.004 | fail |
| H3K4me1 | w1_log1p_cpm_25bp | 36 | 13 | 0.0983 | 0.0740 | [0.0647, 0.1989] | 0.0191 | 0.074 | 0.335 | pass |
| H3K4me1 | w1_log1p_cpm_1kb | 36 | 13 | 0.5417 | 0.4639 | [0.3870, 0.8152] | 0.0872 | 0.477 | 0.972 | pass |
| H3K4me1 | pearson_log1p_cpm_1kb | 36 | 13 | 0.5133 | 0.4282 | [0.3761, 0.4830] | 0.0845 | 0.012 | 0.065 | fail |
| H3K4me1 | zero_frac | 36 | 13 | 0.7765 | 0.8269 | [0.6926, 0.8580] | n/a | n/a | n/a | report |
| H3K4me1 | q50_cpm | 36 | 13 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me1 | q90_cpm | 36 | 13 | 2.4473 | 2.5920 | [1.8806, 3.5516] | n/a | n/a | n/a | report |
| H3K4me1 | q99_cpm | 36 | 13 | 8.0449 | 9.2929 | [4.9285, 13.7456] | n/a | n/a | n/a | report |
| H3K4me1 | q999_cpm | 36 | 13 | 15.2892 | 17.9622 | [7.5833, 38.4887] | n/a | n/a | n/a | report |
| H3K4me3 | acf_25bp | 36 | 23 | 0.6166 | 0.4287 | [0.1995, 0.6742] | 0.1741 | 0.003 | 0.017 | fail |
| H3K4me3 | acf_100bp | 36 | 23 | 0.4824 | 0.3325 | [0.1551, 0.5875] | 0.1401 | 0.031 | 0.167 | pass |
| H3K4me3 | acf_1kb | 36 | 23 | 0.2670 | 0.1613 | [0.0412, 0.3432] | 0.0967 | 0.025 | 0.139 | pass |
| H3K4me3 | acf_10kb | 36 | 23 | 0.0315 | 0.0278 | [0.0163, 0.0575] | 0.0047 | 0.173 | 0.659 | pass |
| H3K4me3 | acf_100kb | 36 | 23 | 0.0367 | 0.0213 | [0.0077, 0.0473] | 0.0097 | 0.007 | 0.041 | fail |
| H3K4me3 | top1_share | 36 | 23 | 0.5383 | 0.3333 | [0.0963, 0.7564] | 0.1132 | 0.122 | 0.524 | pass |
| H3K4me3 | gc_slope | 36 | 23 | 9.6598 | 6.7344 | [0.1190, 12.3270] | 3.9664 | 0.002 | 0.011 | fail |
| H3K4me3 | map_slope | 36 | 23 | -0.5341 | -0.5878 | [-0.8094, -0.4181] | 0.0704 | 0.039 | 0.203 | pass |
| H3K4me3 | w1_log1p_cpm_25bp | 36 | 23 | 0.1484 | 0.1563 | [0.1072, 0.1936] | 0.0097 | 0.609 | 0.996 | pass |
| H3K4me3 | w1_log1p_cpm_1kb | 36 | 23 | 0.6363 | 0.5731 | [0.4157, 1.2957] | 0.2990 | 0.017 | 0.094 | fail |
| H3K4me3 | pearson_log1p_cpm_1kb | 36 | 23 | 0.3889 | 0.4153 | [0.3294, 0.4891] | 0.0129 | 0.751 | 1.000 | pass |
| H3K4me3 | zero_frac | 36 | 23 | 0.8541 | 0.8125 | [0.6677, 0.9367] | n/a | n/a | n/a | report |
| H3K4me3 | q50_cpm | 36 | 23 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me3 | q90_cpm | 36 | 23 | 1.7843 | 1.7727 | [0.0000, 3.1121] | n/a | n/a | n/a | report |
| H3K4me3 | q99_cpm | 36 | 23 | 6.3778 | 6.1127 | [4.3416, 9.1355] | n/a | n/a | n/a | report |
| H3K4me3 | q999_cpm | 36 | 23 | 95.6205 | 47.9405 | [11.1977, 146.0838] | n/a | n/a | n/a | report |
| H3K56ac | acf_25bp | 10 | 3 | 0.6349 | 0.6539 | [0.4762, 0.7814] | 0.0863 | 1.000 | 1.000 | pass |
| H3K56ac | acf_100bp | 10 | 3 | 0.4523 | 0.4730 | [0.2929, 0.5620] | 0.1066 | 0.874 | 1.000 | pass |
| H3K56ac | acf_1kb | 10 | 3 | 0.1229 | 0.2113 | [0.0888, 0.2396] | 0.0493 | 0.843 | 1.000 | pass |
| H3K56ac | acf_10kb | 10 | 3 | 0.0713 | 0.1349 | [0.0576, 0.1557] | 0.0280 | 0.692 | 1.000 | pass |
| H3K56ac | acf_100kb | 10 | 3 | 0.0536 | 0.0888 | [0.0404, 0.1191] | 0.0179 | 0.860 | 1.000 | pass |
| H3K56ac | top1_share | 10 | 3 | 0.1071 | 0.0815 | [0.0668, 0.1833] | 0.0260 | 0.640 | 0.997 | pass |
| H3K56ac | gc_slope | 10 | 3 | 7.4875 | 5.4141 | [4.0845, 7.0389] | 2.9570 | 0.399 | 0.951 | pass |
| H3K56ac | map_slope | 10 | 3 | -0.6614 | -0.7636 | [-1.0987, -0.5602] | 0.1703 | 0.231 | 0.776 | pass |
| H3K56ac | w1_log1p_cpm_25bp | 10 | 3 | 0.1425 | 0.1512 | [0.1346, 0.1540] | 0.0186 | 0.923 | 1.000 | pass |
| H3K56ac | w1_log1p_cpm_1kb | 10 | 3 | 0.2704 | 0.3983 | [0.3176, 0.4652] | 0.1485 | 0.490 | 0.976 | pass |
| H3K56ac | pearson_log1p_cpm_1kb | 10 | 3 | 0.6384 | 0.6213 | [0.5481, 0.6302] | 0.0426 | 0.811 | 1.000 | pass |
| H3K56ac | zero_frac | 10 | 3 | 0.6738 | 0.5915 | [0.4610, 0.6920] | n/a | n/a | n/a | report |
| H3K56ac | q50_cpm | 10 | 3 | 0.0000 | 0.0000 | [0.0000, 0.5697] | n/a | n/a | n/a | report |
| H3K56ac | q90_cpm | 10 | 3 | 1.9272 | 1.8989 | [1.4465, 2.3269] | n/a | n/a | n/a | report |
| H3K56ac | q99_cpm | 10 | 3 | 5.5933 | 4.7490 | [3.8930, 6.7581] | n/a | n/a | n/a | report |
| H3K56ac | q999_cpm | 10 | 3 | 10.6805 | 8.3107 | [5.9582, 22.1939] | n/a | n/a | n/a | report |
| H3K79me1 | acf_25bp | 2 | 4 | 0.8035 | 0.8350 | [0.7832, 0.8842] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100bp | 2 | 4 | 0.6378 | 0.6488 | [0.5654, 0.7580] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_1kb | 2 | 4 | 0.3905 | 0.3404 | [0.2606, 0.5457] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_10kb | 2 | 4 | 0.2942 | 0.2499 | [0.2100, 0.4652] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100kb | 2 | 4 | 0.2180 | 0.1620 | [0.1349, 0.2624] | n/a | n/a | n/a | not run |
| H3K79me1 | top1_share | 2 | 4 | 0.1374 | 0.1011 | [0.0700, 0.1661] | n/a | n/a | n/a | not run |
| H3K79me1 | gc_slope | 2 | 4 | 14.2854 | 7.2045 | [6.4880, 16.3737] | n/a | n/a | n/a | not run |
| H3K79me1 | map_slope | 2 | 4 | -0.6859 | -0.8228 | [-0.9151, -0.6588] | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_25bp | 2 | 4 | 0.1017 | 0.1446 | [0.1265, 0.1635] | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_1kb | 2 | 4 | 0.4164 | 0.5900 | [0.5698, 0.7004] | n/a | n/a | n/a | not run |
| H3K79me1 | pearson_log1p_cpm_1kb | 2 | 4 | 0.7518 | 0.6654 | [0.6125, 0.6834] | n/a | n/a | n/a | not run |
| H3K79me1 | zero_frac | 2 | 4 | 0.5929 | 0.5209 | [0.3918, 0.6354] | n/a | n/a | n/a | report |
| H3K79me1 | q50_cpm | 2 | 4 | 0.0000 | 0.2487 | [0.0000, 0.6193] | n/a | n/a | n/a | report |
| H3K79me1 | q90_cpm | 2 | 4 | 1.9478 | 1.9218 | [1.7159, 1.9797] | n/a | n/a | n/a | report |
| H3K79me1 | q99_cpm | 2 | 4 | 6.9957 | 5.7648 | [4.0554, 7.4814] | n/a | n/a | n/a | report |
| H3K79me1 | q999_cpm | 2 | 4 | 14.1699 | 9.2877 | [6.5540, 18.8619] | n/a | n/a | n/a | report |
| H3K79me2 | acf_25bp | 4 | 5 | 0.8197 | 0.9184 | [0.8312, 0.9585] | 0.1036 | 0.198 | 0.746 | pass |
| H3K79me2 | acf_100bp | 4 | 5 | 0.6519 | 0.7608 | [0.6867, 0.8578] | 0.1251 | 0.143 | 0.595 | pass |
| H3K79me2 | acf_1kb | 4 | 5 | 0.3284 | 0.5106 | [0.3436, 0.7366] | 0.1819 | 0.167 | 0.659 | pass |
| H3K79me2 | acf_10kb | 4 | 5 | 0.2418 | 0.3416 | [0.2511, 0.5689] | 0.1408 | 0.175 | 0.683 | pass |
| H3K79me2 | acf_100kb | 4 | 5 | 0.1395 | 0.1774 | [0.1054, 0.2322] | 0.0378 | 0.492 | 0.992 | pass |
| H3K79me2 | top1_share | 4 | 5 | 0.0960 | 0.1701 | [0.0754, 0.2817] | 0.0786 | 0.190 | 0.722 | pass |
| H3K79me2 | gc_slope | 4 | 5 | 5.2882 | 5.0365 | [-0.5412, 16.1513] | 3.5559 | 0.952 | 1.000 | pass |
| H3K79me2 | map_slope | 4 | 5 | -0.6145 | -0.7658 | [-0.9559, -0.5931] | 0.1555 | 0.095 | 0.397 | pass |
| H3K79me2 | w1_log1p_cpm_25bp | 4 | 5 | 0.1260 | 0.1645 | [0.1406, 0.1886] | 0.0352 | 0.349 | 0.960 | pass |
| H3K79me2 | w1_log1p_cpm_1kb | 4 | 5 | 0.4515 | 0.7027 | [0.5556, 0.7625] | 0.1950 | 0.317 | 0.944 | pass |
| H3K79me2 | pearson_log1p_cpm_1kb | 4 | 5 | 0.6564 | 0.5771 | [0.4603, 0.6247] | 0.0931 | 0.167 | 0.659 | pass |
| H3K79me2 | zero_frac | 4 | 5 | 0.3063 | 0.5018 | [0.2028, 0.5800] | n/a | n/a | n/a | report |
| H3K79me2 | q50_cpm | 4 | 5 | 0.4440 | 0.0000 | [0.0000, 0.4814] | n/a | n/a | n/a | report |
| H3K79me2 | q90_cpm | 4 | 5 | 1.6358 | 1.5679 | [1.2700, 2.2038] | n/a | n/a | n/a | report |
| H3K79me2 | q99_cpm | 4 | 5 | 4.6086 | 6.0149 | [3.7313, 13.3294] | n/a | n/a | n/a | report |
| H3K79me2 | q999_cpm | 4 | 5 | 10.0672 | 20.5772 | [7.6470, 29.7435] | n/a | n/a | n/a | report |
| H3K9ac | acf_25bp | 2 | 6 | 0.8310 | 0.6881 | [0.4139, 0.7695] | n/a | n/a | n/a | not run |
| H3K9ac | acf_100bp | 2 | 6 | 0.7294 | 0.4952 | [0.2680, 0.6840] | n/a | n/a | n/a | not run |
| H3K9ac | acf_1kb | 2 | 6 | 0.4282 | 0.1979 | [0.1172, 0.4424] | n/a | n/a | n/a | not run |
| H3K9ac | acf_10kb | 2 | 6 | 0.2056 | 0.0799 | [0.0559, 0.2531] | n/a | n/a | n/a | not run |
| H3K9ac | acf_100kb | 2 | 6 | 0.1732 | 0.0638 | [0.0392, 0.2026] | n/a | n/a | n/a | not run |
| H3K9ac | top1_share | 2 | 6 | 0.4714 | 0.1803 | [0.0927, 0.4016] | n/a | n/a | n/a | not run |
| H3K9ac | gc_slope | 2 | 6 | 17.4402 | 6.4181 | [4.7218, 10.7229] | n/a | n/a | n/a | not run |
| H3K9ac | map_slope | 2 | 6 | -0.6243 | -0.6855 | [-0.8518, -0.5082] | n/a | n/a | n/a | not run |
| H3K9ac | w1_log1p_cpm_25bp | 2 | 6 | 0.1308 | 0.0873 | [0.0819, 0.1281] | n/a | n/a | n/a | not run |
| H3K9ac | w1_log1p_cpm_1kb | 2 | 6 | 0.9181 | 0.4326 | [0.3665, 0.6132] | n/a | n/a | n/a | not run |
| H3K9ac | pearson_log1p_cpm_1kb | 2 | 6 | 0.6072 | 0.5767 | [0.5057, 0.6391] | n/a | n/a | n/a | not run |
| H3K9ac | zero_frac | 2 | 6 | 0.7181 | 0.6425 | [0.5720, 0.6705] | n/a | n/a | n/a | report |
| H3K9ac | q50_cpm | 2 | 6 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K9ac | q90_cpm | 2 | 6 | 1.1748 | 2.0358 | [1.4148, 2.6625] | n/a | n/a | n/a | report |
| H3K9ac | q99_cpm | 2 | 6 | 7.7982 | 6.5231 | [4.3062, 9.0771] | n/a | n/a | n/a | report |
| H3K9ac | q999_cpm | 2 | 6 | 86.1448 | 26.5346 | [10.1369, 56.6780] | n/a | n/a | n/a | report |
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
| H3K9me3 | acf_25bp | 36 | 13 | 0.2680 | 0.2507 | [0.1278, 0.4768] | 0.0752 | 0.221 | 0.770 | pass |
| H3K9me3 | acf_100bp | 36 | 13 | 0.2040 | 0.1714 | [0.0770, 0.3942] | 0.0487 | 0.470 | 0.978 | pass |
| H3K9me3 | acf_1kb | 36 | 13 | 0.0339 | 0.0794 | [0.0344, 0.1659] | 0.0451 | 0.145 | 0.625 | pass |
| H3K9me3 | acf_10kb | 36 | 13 | 0.0202 | 0.0426 | [0.0219, 0.0873] | 0.0152 | 0.156 | 0.655 | pass |
| H3K9me3 | acf_100kb | 36 | 13 | 0.0115 | 0.0286 | [0.0125, 0.0460] | 0.0130 | 0.032 | 0.203 | pass |
| H3K9me3 | top1_share | 36 | 13 | 0.1007 | 0.1144 | [0.0703, 0.1390] | 0.0096 | 0.422 | 0.962 | pass |
| H3K9me3 | gc_slope | 36 | 13 | -1.0640 | 0.1498 | [-3.2397, 10.0071] | 3.3177 | 0.002 | 0.018 | fail |
| H3K9me3 | map_slope | 36 | 13 | -0.5745 | -0.5239 | [-0.7414, -0.3398] | 0.0494 | 0.492 | 0.983 | pass |
| H3K9me3 | w1_log1p_cpm_25bp | 36 | 13 | 0.1101 | 0.1311 | [0.1076, 0.1910] | 0.0243 | 0.151 | 0.641 | pass |
| H3K9me3 | w1_log1p_cpm_1kb | 36 | 13 | 0.2161 | 0.2114 | [0.1655, 0.3083] | 0.0992 | 0.297 | 0.877 | pass |
| H3K9me3 | pearson_log1p_cpm_1kb | 36 | 13 | 0.4351 | 0.4469 | [0.3153, 0.5011] | 0.0130 | 0.997 | 1.000 | pass |
| H3K9me3 | zero_frac | 36 | 13 | 0.7700 | 0.7630 | [0.6294, 0.8279] | n/a | n/a | n/a | report |
| H3K9me3 | q50_cpm | 36 | 13 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K9me3 | q90_cpm | 36 | 13 | 2.6351 | 2.4686 | [1.4813, 3.4180] | n/a | n/a | n/a | report |
| H3K9me3 | q99_cpm | 36 | 13 | 6.0425 | 5.5031 | [3.9822, 7.2353] | n/a | n/a | n/a | report |
| H3K9me3 | q999_cpm | 36 | 13 | 9.1161 | 10.5217 | [5.8806, 14.3985] | n/a | n/a | n/a | report |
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
| H4K5ac | acf_25bp | 4 | 3 | 0.9163 | 0.8521 | [0.7354, 0.9034] | n/a | n/a | n/a | not run |
| H4K5ac | acf_100bp | 4 | 3 | 0.7662 | 0.7134 | [0.4111, 0.7567] | n/a | n/a | n/a | not run |
| H4K5ac | acf_1kb | 4 | 3 | 0.3871 | 0.2573 | [0.2034, 0.5389] | n/a | n/a | n/a | not run |
| H4K5ac | acf_10kb | 4 | 3 | 0.2343 | 0.1896 | [0.1239, 0.3535] | n/a | n/a | n/a | not run |
| H4K5ac | acf_100kb | 4 | 3 | 0.1778 | 0.1455 | [0.0838, 0.2294] | n/a | n/a | n/a | not run |
| H4K5ac | top1_share | 4 | 3 | 0.1527 | 0.0862 | [0.0646, 0.2243] | n/a | n/a | n/a | not run |
| H4K5ac | gc_slope | 4 | 3 | 11.4892 | 8.0472 | [5.6797, 8.1972] | n/a | n/a | n/a | not run |
| H4K5ac | map_slope | 4 | 3 | -0.5620 | -0.9463 | [-1.1720, -0.6719] | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_25bp | 4 | 3 | 0.0985 | 0.1593 | [0.1361, 0.1911] | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_1kb | 4 | 3 | 0.5295 | 0.6003 | [0.5906, 1.0565] | n/a | n/a | n/a | not run |
| H4K5ac | pearson_log1p_cpm_1kb | 4 | 3 | 0.7147 | 0.6390 | [0.4930, 0.6398] | n/a | n/a | n/a | not run |
| H4K5ac | zero_frac | 4 | 3 | 0.4551 | 0.4825 | [0.3292, 0.6339] | n/a | n/a | n/a | report |
| H4K5ac | q50_cpm | 4 | 3 | 0.2630 | 0.3350 | [0.0335, 0.6728] | n/a | n/a | n/a | report |
| H4K5ac | q90_cpm | 4 | 3 | 1.8692 | 1.6748 | [1.6502, 2.0855] | n/a | n/a | n/a | report |
| H4K5ac | q99_cpm | 4 | 3 | 6.6560 | 4.2624 | [3.4408, 9.3226] | n/a | n/a | n/a | report |
| H4K5ac | q999_cpm | 4 | 3 | 17.7115 | 9.2351 | [6.3498, 26.1299] | n/a | n/a | n/a | report |
| H4K8ac | acf_25bp | 12 | 4 | 0.8191 | 0.6450 | [0.6356, 0.7505] | 0.1547 | 0.034 | 0.169 | pass |
| H4K8ac | acf_100bp | 12 | 4 | 0.6924 | 0.4647 | [0.4077, 0.5568] | 0.2069 | 0.015 | 0.079 | fail |
| H4K8ac | acf_1kb | 12 | 4 | 0.3642 | 0.2121 | [0.1580, 0.2452] | 0.1514 | 0.003 | 0.021 | fail |
| H4K8ac | acf_10kb | 12 | 4 | 0.2399 | 0.1565 | [0.1143, 0.1633] | 0.0884 | 0.004 | 0.024 | fail |
| H4K8ac | acf_100kb | 12 | 4 | 0.1927 | 0.1179 | [0.0893, 0.1251] | 0.0756 | 0.003 | 0.018 | fail |
| H4K8ac | top1_share | 12 | 4 | 0.2782 | 0.1145 | [0.0725, 0.1568] | 0.1876 | 0.001 | 0.004 | fail |
| H4K8ac | gc_slope | 12 | 4 | 20.4213 | 18.9173 | [8.9152, 20.3868] | 6.2077 | 0.173 | 0.596 | pass |
| H4K8ac | map_slope | 12 | 4 | -0.5295 | -0.6656 | [-0.7427, -0.6037] | 0.1204 | 0.066 | 0.292 | pass |
| H4K8ac | w1_log1p_cpm_25bp | 12 | 4 | 0.1081 | 0.0892 | [0.0592, 0.1757] | 0.0283 | 0.529 | 0.972 | pass |
| H4K8ac | w1_log1p_cpm_1kb | 12 | 4 | 0.6271 | 0.2339 | [0.1724, 0.3920] | 0.4395 | 0.022 | 0.113 | pass |
| H4K8ac | pearson_log1p_cpm_1kb | 12 | 4 | 0.7303 | 0.7712 | [0.7636, 0.7729] | 0.0407 | 0.410 | 0.903 | pass |
| H4K8ac | zero_frac | 12 | 4 | 0.7452 | 0.6964 | [0.4748, 0.7318] | n/a | n/a | n/a | report |
| H4K8ac | q50_cpm | 12 | 4 | 0.0000 | 0.0000 | [0.0000, 0.5152] | n/a | n/a | n/a | report |
| H4K8ac | q90_cpm | 12 | 4 | 2.1216 | 2.7118 | [1.9457, 3.1108] | n/a | n/a | n/a | report |
| H4K8ac | q99_cpm | 12 | 4 | 10.3190 | 5.8403 | [3.8913, 6.8097] | n/a | n/a | n/a | report |
| H4K8ac | q999_cpm | 12 | 4 | 36.2977 | 11.1405 | [6.8674, 18.5434] | n/a | n/a | n/a | report |
| H4K91ac | acf_25bp | 6 | 4 | 0.8239 | 0.7376 | [0.5907, 0.8192] | 0.0920 | 0.262 | 0.833 | pass |
| H4K91ac | acf_100bp | 6 | 4 | 0.6053 | 0.4896 | [0.4674, 0.6075] | 0.1138 | 0.052 | 0.314 | pass |
| H4K91ac | acf_1kb | 6 | 4 | 0.3032 | 0.2298 | [0.1818, 0.4321] | 0.0787 | 0.248 | 0.829 | pass |
| H4K91ac | acf_10kb | 6 | 4 | 0.1972 | 0.1629 | [0.1327, 0.2790] | 0.0452 | 0.229 | 0.786 | pass |
| H4K91ac | acf_100kb | 6 | 4 | 0.1513 | 0.1197 | [0.0980, 0.1706] | 0.0281 | 0.190 | 0.719 | pass |
| H4K91ac | top1_share | 6 | 4 | 0.1597 | 0.1075 | [0.0818, 0.2481] | 0.0411 | 0.467 | 0.986 | pass |
| H4K91ac | gc_slope | 6 | 4 | 15.3340 | 13.1796 | [8.0188, 20.3930] | 2.4330 | 0.790 | 1.000 | pass |
| H4K91ac | map_slope | 6 | 4 | -0.6502 | -0.7458 | [-1.1728, -0.6870] | 0.2119 | 0.090 | 0.467 | pass |
| H4K91ac | w1_log1p_cpm_25bp | 6 | 4 | 0.0977 | 0.1396 | [0.0926, 0.1629] | 0.0302 | 0.224 | 0.786 | pass |
| H4K91ac | w1_log1p_cpm_1kb | 6 | 4 | 0.4317 | 0.4449 | [0.2813, 0.7979] | 0.0855 | 0.871 | 1.000 | pass |
| H4K91ac | pearson_log1p_cpm_1kb | 6 | 4 | 0.7362 | 0.7309 | [0.5394, 0.7466] | 0.0573 | 0.324 | 0.895 | pass |
| H4K91ac | zero_frac | 6 | 4 | 0.6294 | 0.6546 | [0.5274, 0.7479] | n/a | n/a | n/a | report |
| H4K91ac | q50_cpm | 6 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H4K91ac | q90_cpm | 6 | 4 | 1.7826 | 2.3466 | [2.1417, 2.3530] | n/a | n/a | n/a | report |
| H4K91ac | q99_cpm | 6 | 4 | 7.3939 | 6.1522 | [4.7915, 10.0310] | n/a | n/a | n/a | report |
| H4K91ac | q999_cpm | 6 | 4 | 17.8298 | 10.3773 | [7.4411, 29.8580] | n/a | n/a | n/a | report |
| chipseq-control | acf_25bp | 36 | 35 | 0.1297 | 0.1222 | [0.0495, 0.2719] | 0.0385 | 0.263 | 0.882 | pass |
| chipseq-control | acf_100bp | 36 | 35 | 0.0732 | 0.0693 | [0.0384, 0.1729] | 0.0199 | 0.816 | 1.000 | pass |
| chipseq-control | acf_1kb | 36 | 35 | 0.0112 | 0.0177 | [0.0134, 0.0566] | 0.0110 | 0.000 | 0.003 | fail |
| chipseq-control | acf_10kb | 36 | 35 | 0.0097 | 0.0148 | [0.0107, 0.0443] | 0.0084 | 0.000 | 0.003 | fail |
| chipseq-control | acf_100kb | 36 | 35 | 0.0044 | 0.0088 | [0.0048, 0.0329] | 0.0071 | 0.000 | 0.003 | fail |
| chipseq-control | top1_share | 36 | 35 | 0.1134 | 0.1027 | [0.0819, 0.1434] | 0.0084 | 0.191 | 0.776 | pass |
| chipseq-control | gc_slope | 36 | 35 | 0.5443 | 0.2936 | [-2.9082, 7.9934] | 1.3390 | 0.069 | 0.407 | pass |
| chipseq-control | map_slope | 36 | 35 | -0.6427 | -0.7288 | [-0.9996, -0.4859] | 0.0926 | 0.003 | 0.026 | fail |
| chipseq-control | w1_log1p_cpm_25bp | 36 | 35 | 0.1087 | 0.1002 | [0.0854, 0.1505] | 0.0129 | 0.267 | 0.887 | pass |
| chipseq-control | w1_log1p_cpm_1kb | 36 | 35 | 0.1324 | 0.1635 | [0.1261, 0.2691] | 0.0373 | 0.184 | 0.761 | pass |
| chipseq-control | pearson_log1p_cpm_1kb | 36 | 35 | 0.4784 | 0.5545 | [0.4535, 0.6051] | 0.0708 | 0.000 | 0.003 | fail |
| chipseq-control | zero_frac | 36 | 35 | 0.8254 | 0.7991 | [0.7384, 0.8648] | n/a | n/a | n/a | report |
| chipseq-control | q50_cpm | 36 | 35 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| chipseq-control | q90_cpm | 36 | 35 | 3.6045 | 3.1617 | [2.3522, 4.8861] | n/a | n/a | n/a | report |
| chipseq-control | q99_cpm | 36 | 35 | 7.1758 | 6.2033 | [4.7906, 9.6368] | n/a | n/a | n/a | report |
| chipseq-control | q999_cpm | 36 | 35 | 10.2216 | 9.3050 | [7.0566, 13.3494] | n/a | n/a | n/a | report |

| assay | syn peak log SD | real peak log SD | syn background log SD | real background log SD |
|---|---|---|---|---|
| ATAC-seq | 0.504 | 0.429 | 0.556 | 0.142 |
| DNase-seq | 0.508 | 0.325 | 0.859 | 0.208 |
| H2AFZ | 0.456 | 0.337 | 0.759 | 0.202 |
| H2AK5ac | 0.232 | 0.375 | 0.669 | 0.438 |
| H2AK9ac | n/a | n/a | n/a | n/a |
| H2BK12ac | 0.361 | 0.355 | 0.876 | 0.408 |
| H2BK15ac | n/a | n/a | n/a | n/a |
| H2BK20ac | n/a | n/a | n/a | n/a |
| H2BK5ac | 0.112 | 0.589 | 0.030 | 0.364 |
| H3K14ac | 0.297 | 0.192 | 0.710 | 0.245 |
| H3K18ac | 0.300 | 0.437 | 0.769 | 0.437 |
| H3K23ac | 0.378 | 0.242 | 0.572 | 0.141 |
| H3K23me2 | n/a | n/a | n/a | n/a |
| H3K27ac | 0.620 | 0.551 | 0.736 | 0.544 |
| H3K27me3 | 0.492 | 0.450 | 0.579 | 0.433 |
| H3K36me3 | 0.579 | 0.446 | 0.958 | 0.471 |
| H3K4ac | 0.057 | 0.523 | 0.293 | 0.397 |
| H3K4me1 | 0.498 | 0.546 | 0.991 | 0.524 |
| H3K4me3 | 0.731 | 0.696 | 1.017 | 0.627 |
| H3K56ac | 0.450 | 0.511 | 0.496 | 0.262 |
| H3K79me1 | 0.266 | 0.281 | 0.591 | 0.403 |
| H3K79me2 | 0.463 | 0.615 | 0.362 | 0.613 |
| H3K9ac | 0.184 | 0.584 | 0.531 | 0.376 |
| H3K9me1 | n/a | n/a | n/a | n/a |
| H3K9me2 | n/a | n/a | n/a | n/a |
| H3K9me3 | 0.466 | 0.361 | 0.363 | 0.183 |
| H3T11ph | n/a | n/a | n/a | n/a |
| H4K12ac | n/a | n/a | n/a | n/a |
| H4K5ac | 0.256 | 0.735 | 0.390 | 0.642 |
| H4K8ac | 0.187 | 0.302 | 0.592 | 0.263 |
| H4K91ac | 0.314 | 0.550 | 0.487 | 0.405 |
| chipseq-control | 0.073 | 0.168 | 0.047 | 0.117 |

| cell (assay, run type, read length, lab, platform) | support | syn | gated share | checked by nearest settings |
|---|---|---|---|---|
| ATAC-seq, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | in | 1 | 1.000 | exact |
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
| ATAC-seq, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| ATAC-seq, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002001 | in | 1 | 1.000 | exact |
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
Gate detail: failing assays ['DNase-seq', 'H3K27ac', 'H3K27me3', 'H3K36me3', 'H3K4me1', 'H3K4me3', 'H3K9me3', 'chipseq-control']; missing high-weight none; short cells 0; failed components ['depth', 'dedup', 'mapq', 'readlen']; untested components none; unwired none.
Nearest settings (D27): 0.479 of tracks gated against real tracks at the nearest settings (38 cells; relaxed axes {'depth': 1, 'read length': 175, 'run type': 173}).

Ungated share: 0.000 (41 extrapolation cells)
Calibration: calibrated (qc2 calibrated, count model calibrated, effects calibrated)
Assays passing: 0 of 8 high-weight; 3 of 32 all
Gate: fail
