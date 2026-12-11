# QC v2 (set-level rule)

Synthetic `/project/compbio-lab/mfa76/t412/synth/v6_r7/tables/synth` against real `/project/compbio-lab/mfa76/t412/data/tables/eic_v1_3_2_c3` (uniform layer, fold of 15 experiments excluded), chromosomes chr21, seed 0, calibration `/project/compbio-lab/mfa76/t412/code_v6_C24r7/tools/t412/fits/qc2_calibration.json` (alpha 0.1). Per assay, the set of synthetic tracks is compared with the set of real training tracks, both thinned to the set depth; a statistic fails when its min-p adjusted p <= alpha.

| assay | high-weight | syn | gated | real | set log2 depth | validity | marginals | correlation | count model | pass |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | no | 4 | 4 | 3 | 25.25 | pass | not run | not run | fail | fail |
| DNase-seq | yes | 20 | 20 | 16 | 23.25 | pass | fail | pass | pass | fail |
| H2AFZ | no | 6 | 6 | 5 | 23.50 | pass | pass | pass | pass | pass |
| H2AK5ac | no | 4 | 4 | 4 | 22.50 | pass | pass | pass | pass | pass |
| H2AK9ac | no | 4 | 4 | 1 | 23.50 | pass | not run | not run | pass | fail |
| H2BK12ac | no | 6 | 6 | 4 | 21.50 | pass | pass | pass | pass | pass |
| H2BK15ac | no | 8 | 8 | 2 | 23.50 | pass | not run | not run | pass | fail |
| H2BK20ac | no | 6 | 6 | 2 | 23.75 | pass | not run | not run | pass | fail |
| H3K14ac | no | 2 | 2 | 4 | 24.75 | pass | not run | not run | pass | fail |
| H3K23ac | no | 2 | 2 | 3 | 23.50 | pass | not run | not run | pass | fail |
| H3K23me2 | no | 6 | 6 | 2 | 24.25 | pass | not run | not run | fail | fail |
| H3K27ac | yes | 36 | 36 | 17 | 23.00 | pass | pass | pass | pass | pass |
| H3K27me3 | yes | 36 | 36 | 10 | 23.00 | pass | pass | pass | pass | pass |
| H3K36me3 | yes | 36 | 36 | 15 | 23.50 | pass | fail | pass | pass | fail |
| H3K4ac | no | 6 | 6 | 4 | 24.25 | pass | pass | pass | pass | pass |
| H3K4me1 | yes | 36 | 36 | 13 | 22.75 | pass | pass | pass | pass | pass |
| H3K4me2 | no | 6 | 6 | 6 | 23.25 | pass | pass | fail | pass | fail |
| H3K4me3 | yes | 36 | 36 | 23 | 21.25 | pass | pass | pass | pass | pass |
| H3K56ac | no | 2 | 2 | 3 | 23.75 | pass | not run | not run | pass | fail |
| H3K79me1 | no | 2 | 2 | 4 | 24.25 | pass | not run | not run | fail | fail |
| H3K79me2 | no | 4 | 4 | 5 | 24.75 | pass | fail | pass | pass | fail |
| H3K9me1 | no | 8 | 8 | 2 | 24.25 | pass | not run | not run | pass | fail |
| H3K9me3 | yes | 36 | 36 | 13 | 22.25 | pass | fail | pass | pass | fail |
| H3T11ph | no | 6 | 6 | 1 | 24.50 | pass | not run | not run | pass | fail |
| H4K12ac | no | 6 | 6 | 1 | 22.00 | pass | not run | not run | pass | fail |
| H4K20me1 | no | 4 | 4 | 2 | 24.25 | pass | not run | not run | pass | fail |
| H4K5ac | no | 4 | 4 | 3 | 24.00 | pass | not run | not run | fail | fail |
| H4K8ac | no | 8 | 8 | 5 | 23.00 | pass | pass | pass | pass | pass |
| H4K91ac | no | 8 | 8 | 4 | 23.25 | pass | pass | pass | pass | pass |
| chipseq-control | yes | 36 | 36 | 35 | 23.25 | pass | fail | fail | fail | fail |

| assay | statistic | n syn | n real | syn median | real median | real 5-95 % | set distance | effect | floor | p | adjusted p | status |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | acf_25bp | 4 | 3 | 0.8053 | 0.6965 | [0.6729, 0.7018] | n/a | n/a | n/a | n/a | n/a | not run |
| ATAC-seq | acf_100bp | 4 | 3 | 0.5603 | 0.5433 | [0.4969, 0.5933] | n/a | n/a | n/a | n/a | n/a | not run |
| ATAC-seq | acf_1kb | 4 | 3 | 0.1899 | 0.2640 | [0.1844, 0.2964] | n/a | n/a | n/a | n/a | n/a | not run |
| ATAC-seq | acf_10kb | 4 | 3 | 0.0745 | 0.1336 | [0.0908, 0.1433] | n/a | n/a | n/a | n/a | n/a | not run |
| ATAC-seq | acf_100kb | 4 | 3 | 0.0454 | 0.0925 | [0.0486, 0.1026] | n/a | n/a | n/a | n/a | n/a | not run |
| ATAC-seq | top1_share | 4 | 3 | 0.0825 | 0.1113 | [0.0694, 0.1895] | n/a | n/a | n/a | n/a | n/a | not run |
| ATAC-seq | gc_slope | 4 | 3 | 2.4180 | 4.2299 | [3.1928, 4.9812] | n/a | n/a | n/a | n/a | n/a | not run |
| ATAC-seq | map_slope | 4 | 3 | -0.2496 | 0.0169 | [-0.0533, 0.0673] | n/a | n/a | n/a | n/a | n/a | not run |
| ATAC-seq | w1_log1p_cpm_25bp | 4 | 3 | 0.0730 | 0.0659 | [0.0489, 0.0684] | n/a | n/a | n/a | n/a | n/a | not run |
| ATAC-seq | w1_log1p_cpm_1kb | 4 | 3 | 0.1244 | 0.1808 | [0.1319, 0.1941] | n/a | n/a | n/a | n/a | n/a | not run |
| ATAC-seq | pearson_log1p_cpm_1kb | 4 | 3 | 0.7282 | 0.7747 | [0.7605, 0.7877] | n/a | n/a | n/a | n/a | n/a | not run |
| ATAC-seq | zero_frac | 4 | 3 | 0.3115 | 0.2545 | [0.2274, 0.2899] | n/a | n/a | n/a | n/a | n/a | report |
| ATAC-seq | q50_cpm | 4 | 3 | 0.4111 | 0.3541 | [0.3514, 0.6601] | n/a | n/a | n/a | n/a | n/a | report |
| ATAC-seq | q90_cpm | 4 | 3 | 1.6650 | 1.4164 | [1.4055, 1.7034] | n/a | n/a | n/a | n/a | n/a | report |
| ATAC-seq | q99_cpm | 4 | 3 | 3.7639 | 4.2493 | [3.2360, 5.4804] | n/a | n/a | n/a | n/a | n/a | report |
| ATAC-seq | q999_cpm | 4 | 3 | 9.3665 | 14.1644 | [7.6634, 26.3780] | n/a | n/a | n/a | n/a | n/a | report |
| DNase-seq | acf_25bp | 20 | 16 | 0.4676 | 0.4402 | [0.2919, 0.5827] | 0.0572 | n/a | n/a | 0.246 | 0.797 | pass |
| DNase-seq | acf_100bp | 20 | 16 | 0.3563 | 0.3747 | [0.2430, 0.4897] | 0.0231 | n/a | n/a | 0.751 | 1.000 | pass |
| DNase-seq | acf_1kb | 20 | 16 | 0.1573 | 0.1265 | [0.0722, 0.2461] | 0.0230 | n/a | n/a | 0.279 | 0.854 | pass |
| DNase-seq | acf_10kb | 20 | 16 | 0.0802 | 0.0536 | [0.0321, 0.1421] | 0.0233 | n/a | n/a | 0.022 | 0.131 | pass |
| DNase-seq | acf_100kb | 20 | 16 | 0.0575 | 0.0335 | [0.0192, 0.0983] | 0.0163 | n/a | n/a | 0.032 | 0.181 | pass |
| DNase-seq | top1_share | 20 | 16 | 0.1531 | 0.2127 | [0.1156, 0.3275] | 0.0691 | n/a | n/a | 0.002 | 0.011 | fail |
| DNase-seq | gc_slope | 20 | 16 | 5.1266 | 3.7800 | [1.0346, 5.9019] | 1.2986 | n/a | n/a | 0.017 | 0.103 | pass |
| DNase-seq | map_slope | 20 | 16 | -0.7824 | -0.7421 | [-0.8851, -0.5524] | 0.0564 | n/a | n/a | 0.177 | 0.674 | pass |
| DNase-seq | w1_log1p_cpm_25bp | 20 | 16 | 0.0544 | 0.0581 | [0.0368, 0.1078] | 0.0084 | n/a | n/a | 0.312 | 0.891 | pass |
| DNase-seq | w1_log1p_cpm_1kb | 20 | 16 | 0.2222 | 0.2254 | [0.1642, 0.3224] | 0.0562 | n/a | n/a | 0.150 | 0.604 | pass |
| DNase-seq | pearson_log1p_cpm_1kb | 20 | 16 | 0.6160 | 0.6119 | [0.5505, 0.6710] | 0.0151 | n/a | n/a | 0.528 | 0.993 | pass |
| DNase-seq | zero_frac | 20 | 16 | 0.6839 | 0.6817 | [0.6468, 0.7645] | n/a | n/a | n/a | n/a | n/a | report |
| DNase-seq | q50_cpm | 20 | 16 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | n/a | n/a | report |
| DNase-seq | q90_cpm | 20 | 16 | 1.5389 | 1.4250 | [1.3441, 2.0219] | n/a | n/a | n/a | n/a | n/a | report |
| DNase-seq | q99_cpm | 20 | 16 | 6.1340 | 6.9484 | [5.5951, 9.7930] | n/a | n/a | n/a | n/a | n/a | report |
| DNase-seq | q999_cpm | 20 | 16 | 18.3953 | 29.9402 | [12.8709, 51.0930] | n/a | n/a | n/a | n/a | n/a | report |
| H2AFZ | acf_25bp | 6 | 5 | 0.5832 | 0.5117 | [0.4304, 0.7240] | 0.0398 | n/a | n/a | 0.855 | 1.000 | pass |
| H2AFZ | acf_100bp | 6 | 5 | 0.4289 | 0.4488 | [0.2825, 0.5278] | 0.0423 | n/a | n/a | 1.000 | 1.000 | pass |
| H2AFZ | acf_1kb | 6 | 5 | 0.1963 | 0.2072 | [0.0919, 0.2960] | 0.0365 | n/a | n/a | 0.935 | 1.000 | pass |
| H2AFZ | acf_10kb | 6 | 5 | 0.0846 | 0.1075 | [0.0573, 0.1902] | 0.0440 | n/a | n/a | 0.177 | 0.719 | pass |
| H2AFZ | acf_100kb | 6 | 5 | 0.0478 | 0.0638 | [0.0352, 0.1320] | 0.0370 | n/a | n/a | 0.097 | 0.450 | pass |
| H2AFZ | top1_share | 6 | 5 | 0.1622 | 0.1402 | [0.0961, 0.1810] | 0.0180 | n/a | n/a | 0.587 | 1.000 | pass |
| H2AFZ | gc_slope | 6 | 5 | 4.2572 | 3.1351 | [0.6076, 16.6364] | 3.7346 | n/a | n/a | 0.550 | 1.000 | pass |
| H2AFZ | map_slope | 6 | 5 | -0.7601 | -0.8775 | [-0.9340, -0.6497] | 0.0734 | n/a | n/a | 0.411 | 0.987 | pass |
| H2AFZ | w1_log1p_cpm_25bp | 6 | 5 | 0.1001 | 0.1046 | [0.0836, 0.1566] | 0.0105 | n/a | n/a | 0.996 | 1.000 | pass |
| H2AFZ | w1_log1p_cpm_1kb | 6 | 5 | 0.3756 | 0.2923 | [0.2396, 0.5900] | 0.0868 | n/a | n/a | 0.498 | 1.000 | pass |
| H2AFZ | pearson_log1p_cpm_1kb | 6 | 5 | 0.5706 | 0.5715 | [0.3696, 0.5911] | 0.0465 | n/a | n/a | 0.403 | 0.983 | pass |
| H2AFZ | zero_frac | 6 | 5 | 0.7160 | 0.6378 | [0.4908, 0.7063] | n/a | n/a | n/a | n/a | n/a | report |
| H2AFZ | q50_cpm | 6 | 5 | 0.0000 | 0.0000 | [0.0000, 0.5802] | n/a | n/a | n/a | n/a | n/a | report |
| H2AFZ | q90_cpm | 6 | 5 | 2.1745 | 2.1864 | [1.5756, 2.8212] | n/a | n/a | n/a | n/a | n/a | report |
| H2AFZ | q99_cpm | 6 | 5 | 7.0619 | 5.4660 | [5.1331, 8.0707] | n/a | n/a | n/a | n/a | n/a | report |
| H2AFZ | q999_cpm | 6 | 5 | 18.2034 | 15.7131 | [9.9656, 21.1528] | n/a | n/a | n/a | n/a | n/a | report |
| H2AK5ac | acf_25bp | 4 | 4 | 0.6366 | 0.3930 | [0.2801, 0.5314] | 0.2276 | n/a | n/a | 0.114 | 0.714 | pass |
| H2AK5ac | acf_100bp | 4 | 4 | 0.3513 | 0.3300 | [0.2262, 0.4057] | 0.1024 | n/a | n/a | 0.771 | 1.000 | pass |
| H2AK5ac | acf_1kb | 4 | 4 | 0.1611 | 0.1836 | [0.1372, 0.2945] | 0.0638 | n/a | n/a | 1.000 | 1.000 | pass |
| H2AK5ac | acf_10kb | 4 | 4 | 0.1129 | 0.1362 | [0.1070, 0.2129] | 0.0520 | n/a | n/a | 0.543 | 1.000 | pass |
| H2AK5ac | acf_100kb | 4 | 4 | 0.0803 | 0.1004 | [0.0733, 0.1396] | 0.0463 | n/a | n/a | 0.657 | 1.000 | pass |
| H2AK5ac | top1_share | 4 | 4 | 0.1317 | 0.1428 | [0.1002, 0.2151] | 0.0334 | n/a | n/a | 0.486 | 1.000 | pass |
| H2AK5ac | gc_slope | 4 | 4 | 10.6398 | 11.4050 | [9.2529, 18.7290] | 3.6165 | n/a | n/a | 1.000 | 1.000 | pass |
| H2AK5ac | map_slope | 4 | 4 | -0.7118 | -0.8330 | [-1.1233, -0.6129] | 0.1558 | n/a | n/a | 1.000 | 1.000 | pass |
| H2AK5ac | w1_log1p_cpm_25bp | 4 | 4 | 0.0588 | 0.0715 | [0.0640, 0.1589] | 0.0089 | n/a | n/a | 0.986 | 1.000 | pass |
| H2AK5ac | w1_log1p_cpm_1kb | 4 | 4 | 0.3837 | 0.4245 | [0.3664, 0.8445] | 0.1371 | n/a | n/a | 0.414 | 0.971 | pass |
| H2AK5ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.7130 | 0.7236 | [0.6235, 0.7325] | 0.0584 | n/a | n/a | 0.857 | 1.000 | pass |
| H2AK5ac | zero_frac | 4 | 4 | 0.8022 | 0.8106 | [0.7050, 0.8451] | n/a | n/a | n/a | n/a | n/a | report |
| H2AK5ac | q50_cpm | 4 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | n/a | n/a | report |
| H2AK5ac | q90_cpm | 4 | 4 | 2.5381 | 2.9055 | [2.7337, 3.1014] | n/a | n/a | n/a | n/a | n/a | report |
| H2AK5ac | q99_cpm | 4 | 4 | 7.0583 | 8.4156 | [5.2147, 11.1823] | n/a | n/a | n/a | n/a | n/a | report |
| H2AK5ac | q999_cpm | 4 | 4 | 12.6903 | 13.9244 | [8.4075, 22.1819] | n/a | n/a | n/a | n/a | n/a | report |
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
| H2BK12ac | acf_25bp | 6 | 4 | 0.3550 | 0.2486 | [0.1722, 0.3204] | 0.1715 | n/a | n/a | 0.252 | 0.833 | pass |
| H2BK12ac | acf_100bp | 6 | 4 | 0.2616 | 0.1927 | [0.1096, 0.2253] | 0.1116 | n/a | n/a | 0.210 | 0.776 | pass |
| H2BK12ac | acf_1kb | 6 | 4 | 0.1291 | 0.0981 | [0.0491, 0.1372] | 0.0405 | n/a | n/a | 0.405 | 0.957 | pass |
| H2BK12ac | acf_10kb | 6 | 4 | 0.0842 | 0.0631 | [0.0353, 0.0983] | 0.0235 | n/a | n/a | 0.438 | 0.962 | pass |
| H2BK12ac | acf_100kb | 6 | 4 | 0.0619 | 0.0407 | [0.0258, 0.0645] | 0.0211 | n/a | n/a | 0.305 | 0.914 | pass |
| H2BK12ac | top1_share | 6 | 4 | 0.1851 | 0.1904 | [0.1462, 0.2237] | 0.0133 | n/a | n/a | 0.843 | 1.000 | pass |
| H2BK12ac | gc_slope | 6 | 4 | 15.3160 | 16.4783 | [9.2630, 21.7209] | 1.7302 | n/a | n/a | 0.690 | 1.000 | pass |
| H2BK12ac | map_slope | 6 | 4 | -0.6869 | -0.7815 | [-0.8303, -0.7468] | 0.0912 | n/a | n/a | 0.162 | 0.652 | pass |
| H2BK12ac | w1_log1p_cpm_25bp | 6 | 4 | 0.0753 | 0.0368 | [0.0279, 0.0927] | 0.0280 | n/a | n/a | 0.119 | 0.533 | pass |
| H2BK12ac | w1_log1p_cpm_1kb | 6 | 4 | 0.3236 | 0.5184 | [0.4951, 0.5809] | 0.2008 | n/a | n/a | 0.376 | 0.952 | pass |
| H2BK12ac | pearson_log1p_cpm_1kb | 6 | 4 | 0.6365 | 0.6217 | [0.5922, 0.6246] | 0.0296 | n/a | n/a | 0.490 | 0.962 | pass |
| H2BK12ac | zero_frac | 6 | 4 | 0.8649 | 0.8939 | [0.8570, 0.9049] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK12ac | q50_cpm | 6 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK12ac | q90_cpm | 6 | 4 | 4.1450 | 4.8507 | [0.6121, 5.8952] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK12ac | q99_cpm | 6 | 4 | 10.1041 | 11.5641 | [8.6235, 12.1858] | n/a | n/a | n/a | n/a | n/a | report |
| H2BK12ac | q999_cpm | 6 | 4 | 19.0472 | 20.1565 | [13.0807, 24.1777] | n/a | n/a | n/a | n/a | n/a | report |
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
| H3K14ac | acf_25bp | 2 | 4 | 0.7798 | 0.8474 | [0.8303, 0.9038] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K14ac | acf_100bp | 2 | 4 | 0.5061 | 0.6339 | [0.6034, 0.6760] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K14ac | acf_1kb | 2 | 4 | 0.2550 | 0.3356 | [0.2841, 0.4596] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K14ac | acf_10kb | 2 | 4 | 0.1803 | 0.2384 | [0.1957, 0.3429] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K14ac | acf_100kb | 2 | 4 | 0.1453 | 0.1866 | [0.1515, 0.2506] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K14ac | top1_share | 2 | 4 | 0.1079 | 0.1257 | [0.0938, 0.1552] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K14ac | gc_slope | 2 | 4 | 8.6620 | 15.9545 | [7.8515, 22.1685] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K14ac | map_slope | 2 | 4 | -0.7447 | -0.8602 | [-0.9854, -0.7881] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K14ac | w1_log1p_cpm_25bp | 2 | 4 | 0.0829 | 0.0554 | [0.0460, 0.0931] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K14ac | w1_log1p_cpm_1kb | 2 | 4 | 0.4269 | 0.2187 | [0.1900, 0.3258] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K14ac | pearson_log1p_cpm_1kb | 2 | 4 | 0.7739 | 0.7789 | [0.6128, 0.8083] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K14ac | zero_frac | 2 | 4 | 0.4857 | 0.5820 | [0.4863, 0.5989] | n/a | n/a | n/a | n/a | n/a | report |
| H3K14ac | q50_cpm | 2 | 4 | 0.2161 | 0.0000 | [0.0000, 0.4689] | n/a | n/a | n/a | n/a | n/a | report |
| H3K14ac | q90_cpm | 2 | 4 | 1.9230 | 2.1871 | [1.9849, 2.4306] | n/a | n/a | n/a | n/a | n/a | report |
| H3K14ac | q99_cpm | 2 | 4 | 5.2791 | 6.3393 | [4.6772, 7.6143] | n/a | n/a | n/a | n/a | n/a | report |
| H3K14ac | q999_cpm | 2 | 4 | 11.2064 | 13.1450 | [9.6380, 16.6601] | n/a | n/a | n/a | n/a | n/a | report |
| H3K23ac | acf_25bp | 2 | 3 | 0.6144 | 0.6049 | [0.6010, 0.6517] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23ac | acf_100bp | 2 | 3 | 0.3166 | 0.4641 | [0.3859, 0.4793] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23ac | acf_1kb | 2 | 3 | 0.1031 | 0.2268 | [0.1867, 0.3158] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23ac | acf_10kb | 2 | 3 | 0.0763 | 0.1720 | [0.1413, 0.2330] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23ac | acf_100kb | 2 | 3 | 0.0548 | 0.1409 | [0.1160, 0.1693] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23ac | top1_share | 2 | 3 | 0.0935 | 0.1118 | [0.0888, 0.1548] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23ac | gc_slope | 2 | 3 | 5.9525 | 15.1439 | [7.3198, 20.1287] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23ac | map_slope | 2 | 3 | -0.7522 | -0.8751 | [-1.2187, -0.5969] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_25bp | 2 | 3 | 0.1058 | 0.0779 | [0.0771, 0.1274] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_1kb | 2 | 3 | 0.4491 | 0.3423 | [0.2512, 0.3635] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23ac | pearson_log1p_cpm_1kb | 2 | 3 | 0.6241 | 0.6767 | [0.5452, 0.6931] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K23ac | zero_frac | 2 | 3 | 0.6602 | 0.7316 | [0.6296, 0.7350] | n/a | n/a | n/a | n/a | n/a | report |
| H3K23ac | q50_cpm | 2 | 3 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | n/a | n/a | report |
| H3K23ac | q90_cpm | 2 | 3 | 2.0140 | 3.0678 | [2.1445, 3.2313] | n/a | n/a | n/a | n/a | n/a | report |
| H3K23ac | q99_cpm | 2 | 3 | 5.4848 | 6.4989 | [5.2442, 7.5525] | n/a | n/a | n/a | n/a | n/a | report |
| H3K23ac | q999_cpm | 2 | 3 | 8.9556 | 9.7484 | [8.3258, 16.1605] | n/a | n/a | n/a | n/a | n/a | report |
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
| H3K27ac | acf_25bp | 36 | 17 | 0.4786 | 0.4600 | [0.2469, 0.7027] | 0.0431 | n/a | n/a | 0.591 | 0.996 | pass |
| H3K27ac | acf_100bp | 36 | 17 | 0.3428 | 0.3906 | [0.2131, 0.6558] | 0.0409 | n/a | n/a | 0.729 | 1.000 | pass |
| H3K27ac | acf_1kb | 36 | 17 | 0.1491 | 0.1694 | [0.0974, 0.4617] | 0.0392 | n/a | n/a | 0.416 | 0.962 | pass |
| H3K27ac | acf_10kb | 36 | 17 | 0.0753 | 0.0896 | [0.0495, 0.1840] | 0.0159 | n/a | n/a | 0.393 | 0.950 | pass |
| H3K27ac | acf_100kb | 36 | 17 | 0.0523 | 0.0648 | [0.0266, 0.0954] | 0.0077 | n/a | n/a | 0.735 | 1.000 | pass |
| H3K27ac | top1_share | 36 | 17 | 0.1608 | 0.1840 | [0.0841, 0.4890] | 0.0399 | n/a | n/a | 0.294 | 0.870 | pass |
| H3K27ac | gc_slope | 36 | 17 | 5.5524 | 5.4186 | [0.1592, 10.3604] | 1.4190 | n/a | n/a | 0.114 | 0.516 | pass |
| H3K27ac | map_slope | 36 | 17 | -0.6632 | -0.6843 | [-0.9439, -0.5379] | 0.0467 | n/a | n/a | 0.323 | 0.898 | pass |
| H3K27ac | w1_log1p_cpm_25bp | 36 | 17 | 0.1197 | 0.1409 | [0.1069, 0.1843] | 0.0145 | n/a | n/a | 0.299 | 0.873 | pass |
| H3K27ac | w1_log1p_cpm_1kb | 36 | 17 | 0.3178 | 0.4111 | [0.2911, 1.0576] | 0.0870 | n/a | n/a | 0.427 | 0.966 | pass |
| H3K27ac | pearson_log1p_cpm_1kb | 36 | 17 | 0.5225 | 0.4945 | [0.3955, 0.5562] | 0.0334 | n/a | n/a | 0.046 | 0.257 | pass |
| H3K27ac | zero_frac | 36 | 17 | 0.7329 | 0.6758 | [0.5432, 0.8354] | n/a | n/a | n/a | n/a | n/a | report |
| H3K27ac | q50_cpm | 36 | 17 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | n/a | n/a | report |
| H3K27ac | q90_cpm | 36 | 17 | 2.0158 | 2.0164 | [1.2941, 2.4056] | n/a | n/a | n/a | n/a | n/a | report |
| H3K27ac | q99_cpm | 36 | 17 | 6.6410 | 6.8699 | [4.0363, 11.2070] | n/a | n/a | n/a | n/a | n/a | report |
| H3K27ac | q999_cpm | 36 | 17 | 19.4584 | 23.2421 | [8.4692, 70.2639] | n/a | n/a | n/a | n/a | n/a | report |
| H3K27me3 | acf_25bp | 36 | 10 | 0.4511 | 0.3609 | [0.2469, 0.6535] | 0.0820 | n/a | n/a | 0.231 | 0.786 | pass |
| H3K27me3 | acf_100bp | 36 | 10 | 0.3198 | 0.2573 | [0.1523, 0.5759] | 0.0576 | n/a | n/a | 0.539 | 0.991 | pass |
| H3K27me3 | acf_1kb | 36 | 10 | 0.1394 | 0.1397 | [0.0599, 0.3988] | 0.0436 | n/a | n/a | 0.476 | 0.977 | pass |
| H3K27me3 | acf_10kb | 36 | 10 | 0.0985 | 0.0917 | [0.0420, 0.3046] | 0.0354 | n/a | n/a | 0.342 | 0.911 | pass |
| H3K27me3 | acf_100kb | 36 | 10 | 0.0672 | 0.0584 | [0.0240, 0.1930] | 0.0230 | n/a | n/a | 0.374 | 0.932 | pass |
| H3K27me3 | top1_share | 36 | 10 | 0.1028 | 0.1060 | [0.0733, 0.1950] | 0.0155 | n/a | n/a | 0.331 | 0.902 | pass |
| H3K27me3 | gc_slope | 36 | 10 | 6.8879 | 7.6377 | [1.0318, 12.1489] | 1.3587 | n/a | n/a | 0.381 | 0.936 | pass |
| H3K27me3 | map_slope | 36 | 10 | -0.6607 | -0.7235 | [-1.0005, -0.5757] | 0.0883 | n/a | n/a | 0.046 | 0.259 | pass |
| H3K27me3 | w1_log1p_cpm_25bp | 36 | 10 | 0.1111 | 0.0864 | [0.0672, 0.1881] | 0.0174 | n/a | n/a | 0.228 | 0.779 | pass |
| H3K27me3 | w1_log1p_cpm_1kb | 36 | 10 | 0.1723 | 0.1636 | [0.1299, 0.8559] | 0.0972 | n/a | n/a | 0.288 | 0.864 | pass |
| H3K27me3 | pearson_log1p_cpm_1kb | 36 | 10 | 0.6184 | 0.5703 | [0.5008, 0.6710] | 0.0260 | n/a | n/a | 0.382 | 0.936 | pass |
| H3K27me3 | zero_frac | 36 | 10 | 0.6681 | 0.7233 | [0.5550, 0.7732] | n/a | n/a | n/a | n/a | n/a | report |
| H3K27me3 | q50_cpm | 36 | 10 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | n/a | n/a | report |
| H3K27me3 | q90_cpm | 36 | 10 | 2.0748 | 1.8765 | [1.7490, 2.6221] | n/a | n/a | n/a | n/a | n/a | report |
| H3K27me3 | q99_cpm | 36 | 10 | 5.2301 | 5.5238 | [4.0630, 9.5963] | n/a | n/a | n/a | n/a | n/a | report |
| H3K27me3 | q999_cpm | 36 | 10 | 10.2647 | 10.9822 | [6.6303, 24.5512] | n/a | n/a | n/a | n/a | n/a | report |
| H3K36me3 | acf_25bp | 36 | 15 | 0.6050 | 0.6076 | [0.3192, 0.7523] | 0.0643 | n/a | n/a | 0.342 | 0.889 | pass |
| H3K36me3 | acf_100bp | 36 | 15 | 0.4803 | 0.4107 | [0.2541, 0.6651] | 0.0860 | n/a | n/a | 0.232 | 0.757 | pass |
| H3K36me3 | acf_1kb | 36 | 15 | 0.2395 | 0.2608 | [0.1201, 0.5330] | 0.0482 | n/a | n/a | 0.678 | 0.999 | pass |
| H3K36me3 | acf_10kb | 36 | 15 | 0.1855 | 0.1961 | [0.0915, 0.4139] | 0.0316 | n/a | n/a | 0.787 | 1.000 | pass |
| H3K36me3 | acf_100kb | 36 | 15 | 0.1098 | 0.1056 | [0.0461, 0.1965] | 0.0205 | n/a | n/a | 0.531 | 0.981 | pass |
| H3K36me3 | top1_share | 36 | 15 | 0.1029 | 0.1169 | [0.0651, 0.1972] | 0.0119 | n/a | n/a | 0.740 | 1.000 | pass |
| H3K36me3 | gc_slope | 36 | 15 | 6.4247 | 6.8963 | [-0.6257, 10.5617] | 1.4669 | n/a | n/a | 0.192 | 0.680 | pass |
| H3K36me3 | map_slope | 36 | 15 | -0.6297 | -0.7427 | [-0.9471, -0.6006] | 0.1180 | n/a | n/a | 0.001 | 0.011 | fail |
| H3K36me3 | w1_log1p_cpm_25bp | 36 | 15 | 0.1121 | 0.1005 | [0.0779, 0.1889] | 0.0076 | n/a | n/a | 0.758 | 1.000 | pass |
| H3K36me3 | w1_log1p_cpm_1kb | 36 | 15 | 0.2905 | 0.3534 | [0.2460, 0.7358] | 0.1205 | n/a | n/a | 0.343 | 0.889 | pass |
| H3K36me3 | pearson_log1p_cpm_1kb | 36 | 15 | 0.6086 | 0.6055 | [0.4745, 0.6569] | 0.0256 | n/a | n/a | 0.406 | 0.942 | pass |
| H3K36me3 | zero_frac | 36 | 15 | 0.6127 | 0.6505 | [0.4414, 0.7452] | n/a | n/a | n/a | n/a | n/a | report |
| H3K36me3 | q50_cpm | 36 | 15 | 0.0000 | 0.0000 | [0.0000, 0.7335] | n/a | n/a | n/a | n/a | n/a | report |
| H3K36me3 | q90_cpm | 36 | 15 | 2.0323 | 2.0891 | [1.5496, 2.7928] | n/a | n/a | n/a | n/a | n/a | report |
| H3K36me3 | q99_cpm | 36 | 15 | 5.6437 | 6.0970 | [3.8626, 10.3866] | n/a | n/a | n/a | n/a | n/a | report |
| H3K36me3 | q999_cpm | 36 | 15 | 10.3495 | 10.9746 | [5.7576, 19.5716] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4ac | acf_25bp | 6 | 4 | 0.7198 | 0.7546 | [0.6356, 0.8318] | 0.0599 | n/a | n/a | 0.690 | 0.995 | pass |
| H3K4ac | acf_100bp | 6 | 4 | 0.4306 | 0.6141 | [0.4826, 0.6911] | 0.1474 | n/a | n/a | 0.229 | 0.748 | pass |
| H3K4ac | acf_1kb | 6 | 4 | 0.1774 | 0.3222 | [0.2055, 0.5112] | 0.1338 | n/a | n/a | 0.086 | 0.414 | pass |
| H3K4ac | acf_10kb | 6 | 4 | 0.1220 | 0.2381 | [0.1575, 0.3389] | 0.0962 | n/a | n/a | 0.052 | 0.295 | pass |
| H3K4ac | acf_100kb | 6 | 4 | 0.0911 | 0.1670 | [0.1181, 0.2142] | 0.0581 | n/a | n/a | 0.071 | 0.381 | pass |
| H3K4ac | top1_share | 6 | 4 | 0.0853 | 0.1010 | [0.0600, 0.2297] | 0.0555 | n/a | n/a | 0.095 | 0.433 | pass |
| H3K4ac | gc_slope | 6 | 4 | 6.3064 | 9.8544 | [8.2233, 14.8972] | 4.2390 | n/a | n/a | 0.033 | 0.200 | pass |
| H3K4ac | map_slope | 6 | 4 | -0.7548 | -0.7399 | [-1.0929, -0.6349] | 0.1219 | n/a | n/a | 0.657 | 0.995 | pass |
| H3K4ac | w1_log1p_cpm_25bp | 6 | 4 | 0.1098 | 0.1545 | [0.1409, 0.1978] | 0.0470 | n/a | n/a | 0.071 | 0.381 | pass |
| H3K4ac | w1_log1p_cpm_1kb | 6 | 4 | 0.2478 | 0.4734 | [0.4419, 1.0208] | 0.3502 | n/a | n/a | 0.100 | 0.457 | pass |
| H3K4ac | pearson_log1p_cpm_1kb | 6 | 4 | 0.7069 | 0.7726 | [0.5471, 0.7842] | 0.0891 | n/a | n/a | 0.062 | 0.357 | pass |
| H3K4ac | zero_frac | 6 | 4 | 0.5143 | 0.5452 | [0.3483, 0.6995] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4ac | q50_cpm | 6 | 4 | 0.0000 | 0.2006 | [0.0000, 0.6354] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4ac | q90_cpm | 6 | 4 | 1.7202 | 1.8521 | [1.6149, 2.4325] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4ac | q99_cpm | 6 | 4 | 4.6093 | 5.3683 | [3.6776, 9.5382] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4ac | q999_cpm | 6 | 4 | 8.3786 | 9.9010 | [5.4444, 26.3156] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4me1 | acf_25bp | 36 | 13 | 0.5402 | 0.4807 | [0.1777, 0.6709] | 0.0977 | n/a | n/a | 0.185 | 0.666 | pass |
| H3K4me1 | acf_100bp | 36 | 13 | 0.3944 | 0.3455 | [0.1470, 0.6242] | 0.0868 | n/a | n/a | 0.298 | 0.849 | pass |
| H3K4me1 | acf_1kb | 36 | 13 | 0.2695 | 0.1974 | [0.0695, 0.4307] | 0.0890 | n/a | n/a | 0.132 | 0.531 | pass |
| H3K4me1 | acf_10kb | 36 | 13 | 0.1474 | 0.1009 | [0.0430, 0.2309] | 0.0494 | n/a | n/a | 0.119 | 0.493 | pass |
| H3K4me1 | acf_100kb | 36 | 13 | 0.0809 | 0.0617 | [0.0183, 0.1558] | 0.0266 | n/a | n/a | 0.204 | 0.708 | pass |
| H3K4me1 | top1_share | 36 | 13 | 0.2062 | 0.1581 | [0.0677, 0.3260] | 0.0327 | n/a | n/a | 0.302 | 0.854 | pass |
| H3K4me1 | gc_slope | 36 | 13 | 5.2062 | 4.9162 | [-1.0913, 12.5298] | 1.9174 | n/a | n/a | 0.084 | 0.363 | pass |
| H3K4me1 | map_slope | 36 | 13 | -0.7028 | -0.7626 | [-0.9797, -0.4951] | 0.0739 | n/a | n/a | 0.126 | 0.515 | pass |
| H3K4me1 | w1_log1p_cpm_25bp | 36 | 13 | 0.0985 | 0.0926 | [0.0707, 0.2163] | 0.0164 | n/a | n/a | 0.354 | 0.906 | pass |
| H3K4me1 | w1_log1p_cpm_1kb | 36 | 13 | 0.4668 | 0.4530 | [0.3816, 0.8062] | 0.1256 | n/a | n/a | 0.353 | 0.905 | pass |
| H3K4me1 | pearson_log1p_cpm_1kb | 36 | 13 | 0.4283 | 0.4499 | [0.4024, 0.5086] | 0.0208 | n/a | n/a | 0.302 | 0.854 | pass |
| H3K4me1 | zero_frac | 36 | 13 | 0.7765 | 0.7747 | [0.5997, 0.8206] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4me1 | q50_cpm | 36 | 13 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4me1 | q90_cpm | 36 | 13 | 1.9236 | 2.0726 | [1.3587, 2.6793] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4me1 | q99_cpm | 36 | 13 | 8.5846 | 7.6284 | [4.0207, 14.1034] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4me1 | q999_cpm | 36 | 13 | 24.3720 | 15.2568 | [6.1618, 37.4806] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4me2 | acf_25bp | 6 | 6 | 0.5195 | 0.7597 | [0.4433, 0.8374] | 0.1329 | n/a | n/a | 0.214 | 0.722 | pass |
| H3K4me2 | acf_100bp | 6 | 6 | 0.4223 | 0.6612 | [0.3308, 0.7941] | 0.1601 | n/a | n/a | 0.195 | 0.677 | pass |
| H3K4me2 | acf_1kb | 6 | 6 | 0.2255 | 0.3839 | [0.1654, 0.5053] | 0.1109 | n/a | n/a | 0.216 | 0.723 | pass |
| H3K4me2 | acf_10kb | 6 | 6 | 0.0718 | 0.1225 | [0.0655, 0.1442] | 0.0365 | n/a | n/a | 0.082 | 0.382 | pass |
| H3K4me2 | acf_100kb | 6 | 6 | 0.0571 | 0.0717 | [0.0429, 0.0901] | 0.0084 | n/a | n/a | 0.654 | 1.000 | pass |
| H3K4me2 | top1_share | 6 | 6 | 0.2070 | 0.3702 | [0.1913, 0.4937] | 0.1059 | n/a | n/a | 0.219 | 0.723 | pass |
| H3K4me2 | gc_slope | 6 | 6 | 6.0386 | 7.5937 | [4.7648, 8.0377] | 2.1204 | n/a | n/a | 0.260 | 0.795 | pass |
| H3K4me2 | map_slope | 6 | 6 | -0.6110 | -0.7203 | [-0.9869, -0.4513] | 0.1226 | n/a | n/a | 0.364 | 0.934 | pass |
| H3K4me2 | w1_log1p_cpm_25bp | 6 | 6 | 0.1124 | 0.1027 | [0.0773, 0.1427] | 0.0098 | n/a | n/a | 0.844 | 1.000 | pass |
| H3K4me2 | w1_log1p_cpm_1kb | 6 | 6 | 0.6911 | 0.3953 | [0.3390, 0.7696] | 0.1684 | n/a | n/a | 0.409 | 0.965 | pass |
| H3K4me2 | pearson_log1p_cpm_1kb | 6 | 6 | 0.5518 | 0.4512 | [0.4367, 0.4725] | 0.0982 | n/a | n/a | 0.002 | 0.019 | fail |
| H3K4me2 | zero_frac | 6 | 6 | 0.6816 | 0.7445 | [0.6451, 0.8398] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4me2 | q50_cpm | 6 | 6 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4me2 | q90_cpm | 6 | 6 | 1.8610 | 1.2036 | [1.1119, 1.8928] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4me2 | q99_cpm | 6 | 6 | 6.8480 | 13.2395 | [7.3843, 15.5534] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4me2 | q999_cpm | 6 | 6 | 26.0671 | 43.7614 | [22.4687, 61.6077] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4me3 | acf_25bp | 36 | 23 | 0.3270 | 0.2722 | [0.1039, 0.5698] | 0.0591 | n/a | n/a | 0.369 | 0.929 | pass |
| H3K4me3 | acf_100bp | 36 | 23 | 0.2687 | 0.2314 | [0.0804, 0.5200] | 0.0449 | n/a | n/a | 0.646 | 1.000 | pass |
| H3K4me3 | acf_1kb | 36 | 23 | 0.1385 | 0.1124 | [0.0213, 0.2986] | 0.0332 | n/a | n/a | 0.518 | 0.990 | pass |
| H3K4me3 | acf_10kb | 36 | 23 | 0.0178 | 0.0159 | [0.0073, 0.0289] | 0.0027 | n/a | n/a | 0.726 | 1.000 | pass |
| H3K4me3 | acf_100kb | 36 | 23 | 0.0181 | 0.0153 | [0.0021, 0.0267] | 0.0038 | n/a | n/a | 0.348 | 0.913 | pass |
| H3K4me3 | top1_share | 36 | 23 | 0.3794 | 0.3451 | [0.1483, 0.7663] | 0.0490 | n/a | n/a | 0.566 | 0.994 | pass |
| H3K4me3 | gc_slope | 36 | 23 | 6.9187 | 6.7233 | [0.1735, 12.4476] | 1.5082 | n/a | n/a | 0.148 | 0.599 | pass |
| H3K4me3 | map_slope | 36 | 23 | -0.5378 | -0.5722 | [-0.8717, -0.3776] | 0.0692 | n/a | n/a | 0.094 | 0.434 | pass |
| H3K4me3 | w1_log1p_cpm_25bp | 36 | 23 | 0.0920 | 0.1101 | [0.0760, 0.1457] | 0.0211 | n/a | n/a | 0.025 | 0.143 | pass |
| H3K4me3 | w1_log1p_cpm_1kb | 36 | 23 | 0.6161 | 0.6667 | [0.4796, 1.3838] | 0.0943 | n/a | n/a | 0.388 | 0.940 | pass |
| H3K4me3 | pearson_log1p_cpm_1kb | 36 | 23 | 0.3068 | 0.3035 | [0.2523, 0.3686] | 0.0139 | n/a | n/a | 0.435 | 0.961 | pass |
| H3K4me3 | zero_frac | 36 | 23 | 0.9139 | 0.9100 | [0.8385, 0.9674] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4me3 | q50_cpm | 36 | 23 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4me3 | q90_cpm | 36 | 23 | 0.0000 | 0.0000 | [0.0000, 5.3386] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4me3 | q99_cpm | 36 | 23 | 9.2279 | 8.1244 | [6.8586, 12.0765] | n/a | n/a | n/a | n/a | n/a | report |
| H3K4me3 | q999_cpm | 36 | 23 | 61.3247 | 53.1842 | [15.4643, 144.5854] | n/a | n/a | n/a | n/a | n/a | report |
| H3K56ac | acf_25bp | 2 | 3 | 0.4433 | 0.7179 | [0.5422, 0.8606] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K56ac | acf_100bp | 2 | 3 | 0.2171 | 0.5153 | [0.3323, 0.6169] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K56ac | acf_1kb | 2 | 3 | 0.0527 | 0.2318 | [0.1014, 0.2598] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K56ac | acf_10kb | 2 | 3 | 0.0409 | 0.1483 | [0.0656, 0.1726] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K56ac | acf_100kb | 2 | 3 | 0.0226 | 0.0985 | [0.0442, 0.1312] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K56ac | top1_share | 2 | 3 | 0.0711 | 0.0775 | [0.0641, 0.1807] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K56ac | gc_slope | 2 | 3 | 1.1529 | 5.4064 | [4.0824, 7.0398] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K56ac | map_slope | 2 | 3 | -0.7044 | -0.7372 | [-1.0918, -0.5800] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K56ac | w1_log1p_cpm_25bp | 2 | 3 | 0.1049 | 0.1422 | [0.1303, 0.1524] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K56ac | w1_log1p_cpm_1kb | 2 | 3 | 0.2966 | 0.4010 | [0.3186, 0.4639] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K56ac | pearson_log1p_cpm_1kb | 2 | 3 | 0.5866 | 0.6269 | [0.5520, 0.6343] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K56ac | zero_frac | 2 | 3 | 0.5818 | 0.5433 | [0.4176, 0.6549] | n/a | n/a | n/a | n/a | n/a | report |
| H3K56ac | q50_cpm | 2 | 3 | 0.0000 | 0.0000 | [0.0000, 0.4789] | n/a | n/a | n/a | n/a | n/a | report |
| H3K56ac | q90_cpm | 2 | 3 | 2.3401 | 2.1286 | [2.0103, 2.3257] | n/a | n/a | n/a | n/a | n/a | report |
| H3K56ac | q99_cpm | 2 | 3 | 4.0529 | 3.9943 | [3.7520, 6.7379] | n/a | n/a | n/a | n/a | n/a | report |
| H3K56ac | q999_cpm | 2 | 3 | 6.3930 | 7.9886 | [6.0671, 21.9271] | n/a | n/a | n/a | n/a | n/a | report |
| H3K79me1 | acf_25bp | 2 | 4 | 0.8770 | 0.8350 | [0.7832, 0.8842] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100bp | 2 | 4 | 0.7554 | 0.6488 | [0.5654, 0.7580] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K79me1 | acf_1kb | 2 | 4 | 0.4498 | 0.3404 | [0.2606, 0.5457] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K79me1 | acf_10kb | 2 | 4 | 0.3431 | 0.2499 | [0.2100, 0.4652] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100kb | 2 | 4 | 0.2284 | 0.1620 | [0.1349, 0.2624] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K79me1 | top1_share | 2 | 4 | 0.1190 | 0.1011 | [0.0700, 0.1661] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K79me1 | gc_slope | 2 | 4 | 11.0033 | 7.2045 | [6.4880, 16.3737] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K79me1 | map_slope | 2 | 4 | -0.7310 | -0.8228 | [-0.9151, -0.6588] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_25bp | 2 | 4 | 0.0924 | 0.1446 | [0.1265, 0.1635] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_1kb | 2 | 4 | 0.4299 | 0.5900 | [0.5698, 0.7004] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K79me1 | pearson_log1p_cpm_1kb | 2 | 4 | 0.7215 | 0.6654 | [0.6125, 0.6834] | n/a | n/a | n/a | n/a | n/a | not run |
| H3K79me1 | zero_frac | 2 | 4 | 0.5731 | 0.5209 | [0.3918, 0.6354] | n/a | n/a | n/a | n/a | n/a | report |
| H3K79me1 | q50_cpm | 2 | 4 | 0.0000 | 0.2487 | [0.0000, 0.6193] | n/a | n/a | n/a | n/a | n/a | report |
| H3K79me1 | q90_cpm | 2 | 4 | 2.1554 | 1.9218 | [1.7159, 1.9797] | n/a | n/a | n/a | n/a | n/a | report |
| H3K79me1 | q99_cpm | 2 | 4 | 6.6336 | 5.7648 | [4.0554, 7.4814] | n/a | n/a | n/a | n/a | n/a | report |
| H3K79me1 | q999_cpm | 2 | 4 | 11.6098 | 9.2877 | [6.5540, 18.8619] | n/a | n/a | n/a | n/a | n/a | report |
| H3K79me2 | acf_25bp | 4 | 5 | 0.7616 | 0.8747 | [0.7738, 0.9300] | 0.1018 | n/a | n/a | 0.143 | 0.579 | pass |
| H3K79me2 | acf_100bp | 4 | 5 | 0.5354 | 0.7081 | [0.6513, 0.8332] | 0.2175 | n/a | n/a | 0.008 | 0.071 | fail |
| H3K79me2 | acf_1kb | 4 | 5 | 0.2590 | 0.4770 | [0.3259, 0.7170] | 0.2463 | n/a | n/a | 0.063 | 0.333 | pass |
| H3K79me2 | acf_10kb | 4 | 5 | 0.1891 | 0.3184 | [0.2379, 0.5537] | 0.1901 | n/a | n/a | 0.063 | 0.333 | pass |
| H3K79me2 | acf_100kb | 4 | 5 | 0.0792 | 0.1723 | [0.0978, 0.2234] | 0.0884 | n/a | n/a | 0.032 | 0.175 | pass |
| H3K79me2 | top1_share | 4 | 5 | 0.0837 | 0.1704 | [0.0766, 0.2829] | 0.0811 | n/a | n/a | 0.159 | 0.619 | pass |
| H3K79me2 | gc_slope | 4 | 5 | 1.6510 | 5.0390 | [-0.5405, 16.1790] | 5.8100 | n/a | n/a | 0.175 | 0.651 | pass |
| H3K79me2 | map_slope | 4 | 5 | -0.7114 | -0.7661 | [-0.9347, -0.5934] | 0.0852 | n/a | n/a | 0.556 | 1.000 | pass |
| H3K79me2 | w1_log1p_cpm_25bp | 4 | 5 | 0.1281 | 0.1661 | [0.1390, 0.1874] | 0.0311 | n/a | n/a | 0.405 | 0.976 | pass |
| H3K79me2 | w1_log1p_cpm_1kb | 4 | 5 | 0.5566 | 0.7034 | [0.5556, 0.7637] | 0.1587 | n/a | n/a | 0.524 | 1.000 | pass |
| H3K79me2 | pearson_log1p_cpm_1kb | 4 | 5 | 0.6010 | 0.5729 | [0.4581, 0.6216] | 0.0390 | n/a | n/a | 0.548 | 1.000 | pass |
| H3K79me2 | zero_frac | 4 | 5 | 0.3754 | 0.5305 | [0.2422, 0.6175] | n/a | n/a | n/a | n/a | n/a | report |
| H3K79me2 | q50_cpm | 4 | 5 | 0.5100 | 0.0000 | [0.0000, 0.5723] | n/a | n/a | n/a | n/a | n/a | report |
| H3K79me2 | q90_cpm | 4 | 5 | 1.7297 | 1.5532 | [1.1156, 2.0944] | n/a | n/a | n/a | n/a | n/a | report |
| H3K79me2 | q99_cpm | 4 | 5 | 4.2156 | 6.0240 | [3.8281, 13.4613] | n/a | n/a | n/a | n/a | n/a | report |
| H3K79me2 | q999_cpm | 4 | 5 | 8.9329 | 20.7075 | [7.6562, 29.8387] | n/a | n/a | n/a | n/a | n/a | report |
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
| H3K9me3 | acf_25bp | 36 | 13 | 0.3024 | 0.2507 | [0.1278, 0.4768] | 0.0922 | n/a | n/a | 0.105 | 0.479 | pass |
| H3K9me3 | acf_100bp | 36 | 13 | 0.1925 | 0.1714 | [0.0770, 0.3942] | 0.0506 | n/a | n/a | 0.390 | 0.953 | pass |
| H3K9me3 | acf_1kb | 36 | 13 | 0.0637 | 0.0794 | [0.0344, 0.1659] | 0.0416 | n/a | n/a | 0.163 | 0.640 | pass |
| H3K9me3 | acf_10kb | 36 | 13 | 0.0239 | 0.0426 | [0.0219, 0.0873] | 0.0134 | n/a | n/a | 0.262 | 0.831 | pass |
| H3K9me3 | acf_100kb | 36 | 13 | 0.0120 | 0.0286 | [0.0125, 0.0460] | 0.0121 | n/a | n/a | 0.056 | 0.294 | pass |
| H3K9me3 | top1_share | 36 | 13 | 0.1184 | 0.1144 | [0.0703, 0.1390] | 0.0125 | n/a | n/a | 0.153 | 0.615 | pass |
| H3K9me3 | gc_slope | 36 | 13 | 0.3926 | 0.1498 | [-3.2397, 10.0071] | 2.7696 | n/a | n/a | 0.004 | 0.037 | fail |
| H3K9me3 | map_slope | 36 | 13 | -0.5601 | -0.5239 | [-0.7414, -0.3398] | 0.0351 | n/a | n/a | 0.654 | 0.999 | pass |
| H3K9me3 | w1_log1p_cpm_25bp | 36 | 13 | 0.1017 | 0.1311 | [0.1076, 0.1910] | 0.0346 | n/a | n/a | 0.026 | 0.153 | pass |
| H3K9me3 | w1_log1p_cpm_1kb | 36 | 13 | 0.2052 | 0.2114 | [0.1655, 0.3083] | 0.1357 | n/a | n/a | 0.091 | 0.428 | pass |
| H3K9me3 | pearson_log1p_cpm_1kb | 36 | 13 | 0.4336 | 0.4469 | [0.3153, 0.5011] | 0.0189 | n/a | n/a | 0.701 | 1.000 | pass |
| H3K9me3 | zero_frac | 36 | 13 | 0.7938 | 0.7630 | [0.6294, 0.8279] | n/a | n/a | n/a | n/a | n/a | report |
| H3K9me3 | q50_cpm | 36 | 13 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | n/a | n/a | report |
| H3K9me3 | q90_cpm | 36 | 13 | 2.9440 | 2.4686 | [1.4813, 3.4180] | n/a | n/a | n/a | n/a | n/a | report |
| H3K9me3 | q99_cpm | 36 | 13 | 6.1164 | 5.5031 | [3.9822, 7.2353] | n/a | n/a | n/a | n/a | n/a | report |
| H3K9me3 | q999_cpm | 36 | 13 | 10.8090 | 10.5217 | [5.8806, 14.3985] | n/a | n/a | n/a | n/a | n/a | report |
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
| H4K5ac | acf_25bp | 4 | 3 | 0.7910 | 0.6818 | [0.5391, 0.7985] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K5ac | acf_100bp | 4 | 3 | 0.6269 | 0.5703 | [0.3057, 0.6705] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K5ac | acf_1kb | 4 | 3 | 0.2882 | 0.2042 | [0.1502, 0.4765] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K5ac | acf_10kb | 4 | 3 | 0.1582 | 0.1503 | [0.0900, 0.3076] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K5ac | acf_100kb | 4 | 3 | 0.1027 | 0.1158 | [0.0604, 0.1973] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K5ac | top1_share | 4 | 3 | 0.1377 | 0.0952 | [0.0708, 0.2292] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K5ac | gc_slope | 4 | 3 | 8.3345 | 8.0607 | [5.6701, 8.2066] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K5ac | map_slope | 4 | 3 | -0.7172 | -0.8749 | [-1.2002, -0.6490] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_25bp | 4 | 3 | 0.1196 | 0.1764 | [0.1425, 0.1781] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_1kb | 4 | 3 | 0.4772 | 0.5982 | [0.5923, 1.0614] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K5ac | pearson_log1p_cpm_1kb | 4 | 3 | 0.6843 | 0.6271 | [0.4840, 0.6272] | n/a | n/a | n/a | n/a | n/a | not run |
| H4K5ac | zero_frac | 4 | 3 | 0.6164 | 0.6161 | [0.4469, 0.7153] | n/a | n/a | n/a | n/a | n/a | report |
| H4K5ac | q50_cpm | 4 | 3 | 0.0000 | 0.0000 | [0.0000, 0.5074] | n/a | n/a | n/a | n/a | n/a | report |
| H4K5ac | q90_cpm | 4 | 3 | 2.0754 | 1.8474 | [1.7069, 2.3349] | n/a | n/a | n/a | n/a | n/a | report |
| H4K5ac | q99_cpm | 4 | 3 | 6.4836 | 4.7780 | [4.0295, 9.6224] | n/a | n/a | n/a | n/a | n/a | report |
| H4K5ac | q999_cpm | 4 | 3 | 14.8801 | 9.5561 | [6.5369, 26.7268] | n/a | n/a | n/a | n/a | n/a | report |
| H4K8ac | acf_25bp | 8 | 5 | 0.5438 | 0.5446 | [0.5239, 0.7572] | 0.0797 | n/a | n/a | 0.672 | 1.000 | pass |
| H4K8ac | acf_100bp | 8 | 5 | 0.3748 | 0.4098 | [0.3360, 0.4738] | 0.0775 | n/a | n/a | 0.446 | 0.984 | pass |
| H4K8ac | acf_1kb | 8 | 5 | 0.1894 | 0.1758 | [0.1303, 0.2099] | 0.0354 | n/a | n/a | 0.557 | 0.998 | pass |
| H4K8ac | acf_10kb | 8 | 5 | 0.1297 | 0.1320 | [0.0931, 0.1471] | 0.0219 | n/a | n/a | 0.607 | 0.998 | pass |
| H4K8ac | acf_100kb | 8 | 5 | 0.1034 | 0.0985 | [0.0734, 0.1182] | 0.0176 | n/a | n/a | 0.581 | 0.998 | pass |
| H4K8ac | top1_share | 8 | 5 | 0.1483 | 0.1465 | [0.0805, 0.1641] | 0.0245 | n/a | n/a | 0.746 | 1.000 | pass |
| H4K8ac | gc_slope | 8 | 5 | 12.1159 | 18.2669 | [8.9466, 20.2012] | 4.1077 | n/a | n/a | 0.148 | 0.657 | pass |
| H4K8ac | map_slope | 8 | 5 | -0.6347 | -0.6812 | [-0.7781, -0.5976] | 0.0426 | n/a | n/a | 0.689 | 1.000 | pass |
| H4K8ac | w1_log1p_cpm_25bp | 8 | 5 | 0.0889 | 0.0634 | [0.0462, 0.1781] | 0.0286 | n/a | n/a | 0.419 | 0.975 | pass |
| H4K8ac | w1_log1p_cpm_1kb | 8 | 5 | 0.2768 | 0.2845 | [0.2651, 0.4673] | 0.0446 | n/a | n/a | 0.858 | 1.000 | pass |
| H4K8ac | pearson_log1p_cpm_1kb | 8 | 5 | 0.7330 | 0.7516 | [0.6838, 0.7537] | 0.0231 | n/a | n/a | 0.337 | 0.926 | pass |
| H4K8ac | zero_frac | 8 | 5 | 0.7411 | 0.7721 | [0.5697, 0.7873] | n/a | n/a | n/a | n/a | n/a | report |
| H4K8ac | q50_cpm | 8 | 5 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | n/a | n/a | report |
| H4K8ac | q90_cpm | 8 | 5 | 2.2325 | 1.9526 | [1.7491, 2.1974] | n/a | n/a | n/a | n/a | n/a | report |
| H4K8ac | q99_cpm | 8 | 5 | 7.5286 | 6.7455 | [4.5610, 7.9400] | n/a | n/a | n/a | n/a | n/a | report |
| H4K8ac | q999_cpm | 8 | 5 | 14.7976 | 13.9517 | [7.3730, 18.7685] | n/a | n/a | n/a | n/a | n/a | report |
| H4K91ac | acf_25bp | 8 | 4 | 0.5609 | 0.6121 | [0.4809, 0.7214] | 0.0536 | n/a | n/a | 0.923 | 1.000 | pass |
| H4K91ac | acf_100bp | 8 | 4 | 0.3786 | 0.4078 | [0.3790, 0.5422] | 0.0508 | n/a | n/a | 0.865 | 1.000 | pass |
| H4K91ac | acf_1kb | 8 | 4 | 0.1581 | 0.1915 | [0.1479, 0.3855] | 0.0691 | n/a | n/a | 0.123 | 0.566 | pass |
| H4K91ac | acf_10kb | 8 | 4 | 0.1067 | 0.1355 | [0.1072, 0.2453] | 0.0492 | n/a | n/a | 0.032 | 0.214 | pass |
| H4K91ac | acf_100kb | 8 | 4 | 0.0792 | 0.0994 | [0.0800, 0.1479] | 0.0279 | n/a | n/a | 0.044 | 0.285 | pass |
| H4K91ac | top1_share | 8 | 4 | 0.1246 | 0.1168 | [0.0897, 0.2541] | 0.0444 | n/a | n/a | 0.202 | 0.743 | pass |
| H4K91ac | gc_slope | 8 | 4 | 9.2210 | 13.1595 | [8.0326, 20.4675] | 4.6313 | n/a | n/a | 0.093 | 0.475 | pass |
| H4K91ac | map_slope | 8 | 4 | -0.7170 | -0.7607 | [-1.1593, -0.7108] | 0.1447 | n/a | n/a | 0.240 | 0.810 | pass |
| H4K91ac | w1_log1p_cpm_25bp | 8 | 4 | 0.0939 | 0.1337 | [0.0855, 0.1646] | 0.0311 | n/a | n/a | 0.428 | 0.978 | pass |
| H4K91ac | w1_log1p_cpm_1kb | 8 | 4 | 0.2481 | 0.4525 | [0.2859, 0.8032] | 0.2261 | n/a | n/a | 0.125 | 0.572 | pass |
| H4K91ac | pearson_log1p_cpm_1kb | 8 | 4 | 0.7223 | 0.7147 | [0.5288, 0.7321] | 0.0452 | n/a | n/a | 0.455 | 0.982 | pass |
| H4K91ac | zero_frac | 8 | 4 | 0.7010 | 0.7168 | [0.6128, 0.7936] | n/a | n/a | n/a | n/a | n/a | report |
| H4K91ac | q50_cpm | 8 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | n/a | n/a | report |
| H4K91ac | q90_cpm | 8 | 4 | 2.7563 | 2.6008 | [1.7401, 3.2678] | n/a | n/a | n/a | n/a | n/a | report |
| H4K91ac | q99_cpm | 8 | 4 | 6.1370 | 6.2982 | [4.6716, 10.8433] | n/a | n/a | n/a | n/a | n/a | report |
| H4K91ac | q999_cpm | 8 | 4 | 12.6667 | 11.9363 | [8.8962, 30.3763] | n/a | n/a | n/a | n/a | n/a | report |
| chipseq-control | acf_25bp | 36 | 35 | 0.3388 | 0.3187 | [0.1365, 0.6829] | 0.0540 | n/a | n/a | 0.315 | 0.920 | pass |
| chipseq-control | acf_100bp | 36 | 35 | 0.2166 | 0.1817 | [0.1048, 0.3945] | 0.0227 | n/a | n/a | 0.657 | 1.000 | pass |
| chipseq-control | acf_1kb | 36 | 35 | 0.0465 | 0.0490 | [0.0370, 0.1315] | 0.0149 | n/a | n/a | 0.010 | 0.074 | fail |
| chipseq-control | acf_10kb | 36 | 35 | 0.0395 | 0.0391 | [0.0294, 0.1006] | 0.0104 | n/a | n/a | 0.026 | 0.173 | pass |
| chipseq-control | acf_100kb | 36 | 35 | 0.0226 | 0.0237 | [0.0149, 0.0759] | 0.0097 | n/a | n/a | 0.013 | 0.096 | fail |
| chipseq-control | top1_share | 36 | 35 | 0.0714 | 0.0636 | [0.0505, 0.0832] | 0.0073 | n/a | n/a | 0.007 | 0.057 | fail |
| chipseq-control | gc_slope | 36 | 35 | 0.4543 | 0.3006 | [-2.8803, 8.0274] | 1.6676 | n/a | n/a | 0.007 | 0.054 | fail |
| chipseq-control | map_slope | 36 | 35 | -0.6618 | -0.7382 | [-0.9354, -0.4708] | 0.0657 | n/a | n/a | 0.040 | 0.253 | pass |
| chipseq-control | w1_log1p_cpm_25bp | 36 | 35 | 0.1274 | 0.1328 | [0.1092, 0.1757] | 0.0088 | n/a | n/a | 0.275 | 0.880 | pass |
| chipseq-control | w1_log1p_cpm_1kb | 36 | 35 | 0.1267 | 0.1482 | [0.1106, 0.2579] | 0.0418 | n/a | n/a | 0.009 | 0.071 | fail |
| chipseq-control | pearson_log1p_cpm_1kb | 36 | 35 | 0.5726 | 0.6686 | [0.5487, 0.7239] | 0.0788 | n/a | n/a | 0.000 | 0.005 | fail |
| chipseq-control | zero_frac | 36 | 35 | 0.6249 | 0.5627 | [0.4378, 0.6853] | n/a | n/a | n/a | n/a | n/a | report |
| chipseq-control | q50_cpm | 36 | 35 | 0.0000 | 0.0000 | [0.0000, 0.9702] | n/a | n/a | n/a | n/a | n/a | report |
| chipseq-control | q90_cpm | 36 | 35 | 2.1147 | 1.9469 | [1.5882, 2.8607] | n/a | n/a | n/a | n/a | n/a | report |
| chipseq-control | q99_cpm | 36 | 35 | 4.4354 | 3.8002 | [3.0089, 5.4507] | n/a | n/a | n/a | n/a | n/a | report |
| chipseq-control | q999_cpm | 36 | 35 | 5.9623 | 5.8381 | [4.1545, 7.5384] | n/a | n/a | n/a | n/a | n/a | report |

| assay | syn peak log SD | real peak log SD | syn background log SD | real background log SD |
|---|---|---|---|---|
| ATAC-seq | 0.317 | 0.429 | 0.248 | 0.142 |
| DNase-seq | 0.227 | 0.325 | 0.245 | 0.209 |
| H2AFZ | 0.325 | 0.337 | 0.327 | 0.202 |
| H2AK5ac | 0.304 | 0.376 | 0.515 | 0.440 |
| H2AK9ac | n/a | n/a | n/a | n/a |
| H2BK12ac | 0.239 | 0.353 | 0.452 | 0.406 |
| H2BK15ac | n/a | n/a | n/a | n/a |
| H2BK20ac | n/a | n/a | n/a | n/a |
| H3K14ac | 0.152 | 0.192 | 0.186 | 0.245 |
| H3K23ac | 0.229 | 0.240 | 0.204 | 0.140 |
| H3K23me2 | n/a | n/a | n/a | n/a |
| H3K27ac | 0.477 | 0.550 | 0.433 | 0.546 |
| H3K27me3 | 0.314 | 0.450 | 0.356 | 0.432 |
| H3K36me3 | 0.457 | 0.445 | 0.655 | 0.472 |
| H3K4ac | 0.194 | 0.606 | 0.196 | 0.462 |
| H3K4me1 | 0.359 | 0.546 | 0.660 | 0.523 |
| H3K4me2 | 0.424 | 0.431 | 0.824 | 0.485 |
| H3K4me3 | 0.507 | 0.693 | 0.576 | 0.625 |
| H3K56ac | 0.124 | 0.510 | 0.093 | 0.262 |
| H3K79me1 | 0.029 | 0.281 | 0.113 | 0.403 |
| H3K79me2 | 0.430 | 0.614 | 0.261 | 0.612 |
| H3K9me1 | n/a | n/a | n/a | n/a |
| H3K9me3 | 0.400 | 0.361 | 0.323 | 0.183 |
| H3T11ph | n/a | n/a | n/a | n/a |
| H4K12ac | n/a | n/a | n/a | n/a |
| H4K20me1 | n/a | n/a | n/a | n/a |
| H4K5ac | 0.138 | 0.734 | 0.207 | 0.643 |
| H4K8ac | 0.295 | 0.288 | 0.411 | 0.301 |
| H4K91ac | 0.187 | 0.548 | 0.237 | 0.405 |
| chipseq-control | 0.063 | 0.166 | 0.046 | 0.117 |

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
Calibration: calibrated (qc2 calibrated, count model calibrated, effects calibrated, floor calibrated)
Assays passing: 4 of 8 high-weight; 10 of 30 all; high-weight failing 4 (bar <=2 of 8 + floor)
Gate: fail
