# QC v2

Synthetic `/project/compbio-lab/mfa76/t412/synth/v4_small/tables/synth` against real `/project/compbio-lab/mfa76/t412/data/tables/eic_v1_3_2_c3` (uniform layer, fold of 15 experiments excluded), chromosomes chr21, seed 0, calibration `/project/compbio-lab/mfa76/t412/v6_work/C13r/calibration/qc2_calibration.json` (per-track coverage 0.86).

| assay | high-weight | syn | gated | validity | marginals | correlation | count model | pass |
|---|---|---|---|---|---|---|---|---|
| ATAC-seq | no | 6 | 6 | pass | fail | pass | fail | fail |
| DNase-seq | yes | 10 | 10 | pass | fail | pass | pass | fail |
| H2AFZ | no | 2 | 2 | pass | pass | pass | fail | fail |
| H2AK5ac | no | 2 | 2 | pass | pass | pass | fail | fail |
| H2AK9ac | no | 2 | 0 | pass | not run | not run | fail | fail |
| H2BK12ac | no | 4 | 4 | pass | fail | pass | fail | fail |
| H2BK15ac | no | 2 | 2 | pass | not run | pass | pass | fail |
| H2BK5ac | no | 6 | 6 | pass | pass | pass | pass | pass |
| H3K14ac | no | 2 | 2 | pass | not run | pass | pass | fail |
| H3K23ac | no | 2 | 2 | pass | pass | pass | fail | fail |
| H3K27ac | yes | 16 | 16 | pass | pass | pass | pass | pass |
| H3K27me3 | yes | 16 | 16 | pass | fail | pass | fail | fail |
| H3K36me3 | yes | 16 | 16 | pass | fail | pass | pass | fail |
| H3K4ac | no | 4 | 4 | pass | pass | pass | pass | pass |
| H3K4me1 | yes | 16 | 16 | pass | fail | fail | pass | fail |
| H3K4me2 | no | 6 | 6 | pass | pass | pass | pass | pass |
| H3K4me3 | yes | 16 | 16 | pass | fail | fail | pass | fail |
| H3K79me1 | no | 2 | 2 | pass | pass | pass | pass | pass |
| H3K79me2 | no | 2 | 2 | pass | pass | pass | fail | fail |
| H3K9me1 | no | 2 | 0 | pass | not run | not run | pass | fail |
| H3K9me2 | no | 2 | 0 | pass | not run | not run | fail | fail |
| H3K9me3 | yes | 16 | 16 | pass | fail | pass | pass | fail |
| H4K20me1 | no | 2 | 0 | pass | not run | not run | fail | fail |
| H4K5ac | no | 2 | 2 | pass | not run | pass | pass | fail |
| H4K8ac | no | 2 | 2 | pass | pass | pass | fail | fail |
| H4K91ac | no | 2 | 2 | pass | pass | pass | pass | pass |
| chipseq-control | yes | 16 | 16 | pass | fail | fail | pass | fail |

| assay | statistic | ref | n | k_in | need | status | median | interval |
|---|---|---|---|---|---|---|---|---|
| ATAC-seq | acf_25bp | adjusted | 6 | 1 | 3 | fail | 0.9482 | [0.9117, 0.9530] |
| ATAC-seq | acf_100bp | adjusted | 6 | 1 | 3 | fail | 0.7594 | [0.6334, 0.7812] |
| ATAC-seq | acf_1kb | adjusted | 6 | 2 | 3 | fail | 0.3356 | [0.2514, 0.3925] |
| ATAC-seq | acf_10kb | adjusted | 6 | 3 | 3 | pass | 0.1335 | [0.1242, 0.1964] |
| ATAC-seq | acf_100kb | adjusted | 6 | 4 | 3 | pass | 0.0894 | [0.0719, 0.1429] |
| ATAC-seq | top1_share | adjusted | 6 | 2 | 3 | fail | 0.2067 | [0.0475, 0.2235] |
| ATAC-seq | gc_slope | adjusted | 6 | 1 | 3 | fail | 6.0366 | [2.9228, 5.6815] |
| ATAC-seq | map_slope | adjusted | 6 | 2 | 3 | fail | -0.0872 | [-0.0485, 0.1025] |
| ATAC-seq | w1_log1p_cpm_25bp | thinned | 3 | 0 | 1 | fail | 0.1910 | [n/a, 0.0713] |
| ATAC-seq | w1_log1p_cpm_1kb | thinned | 3 | 0 | 1 | fail | 0.7709 | [n/a, 0.2056] |
| ATAC-seq | pearson_log1p_cpm_1kb | depth_view | 6 | 6 | 3 | pass | 0.6005 | [0.4547, 0.8519] |
| ATAC-seq | ks_cpm_25bp | thinned | 3 | 1 | 1 | report | 0.4461 | [n/a, 0.2337] |
| ATAC-seq | ks_cpm_1kb | thinned | 3 | 0 | 1 | report | 0.3745 | [n/a, 0.1899] |
| ATAC-seq | zero_frac | thinned | 3 | 0 | 1 | report | 0.5307 | [0.1661, 0.2446] |
| ATAC-seq | q50_cpm | thinned | 3 | 0 | 1 | report | 0.0000 | [0.4837, 0.5656] |
| ATAC-seq | q90_cpm | thinned | 3 | 1 | 1 | report | 1.8088 | [1.3913, 1.6516] |
| ATAC-seq | q99_cpm | thinned | 3 | 1 | 1 | report | 7.6372 | [2.6117, 6.3932] |
| ATAC-seq | q999_cpm | thinned | 3 | 2 | 1 | report | 30.1469 | [4.6307, 31.4587] |
| DNase-seq | acf_25bp | adjusted | 10 | 1 | 6 | fail | 0.9402 | [0.8974, 0.9380] |
| DNase-seq | acf_100bp | adjusted | 10 | 2 | 6 | fail | 0.7381 | [0.5573, 0.7312] |
| DNase-seq | acf_1kb | adjusted | 10 | 4 | 6 | fail | 0.3458 | [0.1331, 0.3426] |
| DNase-seq | acf_10kb | adjusted | 10 | 9 | 6 | pass | 0.1863 | [0.0536, 0.2087] |
| DNase-seq | acf_100kb | adjusted | 10 | 4 | 6 | fail | 0.1481 | [0.0242, 0.1321] |
| DNase-seq | top1_share | adjusted | 10 | 7 | 6 | pass | 0.2293 | [0.0963, 0.3134] |
| DNase-seq | gc_slope | adjusted | 10 | 1 | 6 | fail | 9.9703 | [0.4912, 6.4645] |
| DNase-seq | map_slope | adjusted | 10 | 9 | 6 | pass | -0.7263 | [-0.9051, -0.5900] |
| DNase-seq | w1_log1p_cpm_25bp | thinned | 10 | 8 | 6 | pass | 0.0835 | [n/a, 0.1138] |
| DNase-seq | w1_log1p_cpm_1kb | thinned | 10 | 4 | 6 | fail | 0.4215 | [n/a, 0.3905] |
| DNase-seq | pearson_log1p_cpm_1kb | depth_view | 10 | 8 | 6 | pass | 0.5493 | [0.5006, 0.6482] |
| DNase-seq | ks_cpm_25bp | thinned | 10 | 6 | 6 | report | 0.2872 | [n/a, 0.3175] |
| DNase-seq | ks_cpm_1kb | thinned | 10 | 6 | 6 | report | 0.2151 | [n/a, 0.2559] |
| DNase-seq | zero_frac | thinned | 10 | 7 | 6 | report | 0.5558 | [0.3318, 0.5913] |
| DNase-seq | q50_cpm | thinned | 10 | 7 | 6 | report | 0.0000 | [0.0000, 0.5810] |
| DNase-seq | q90_cpm | thinned | 10 | 8 | 6 | report | 1.6675 | [0.8128, 1.7330] |
| DNase-seq | q99_cpm | thinned | 10 | 8 | 6 | report | 6.7627 | [3.0304, 10.4229] |
| DNase-seq | q999_cpm | thinned | 10 | 8 | 6 | report | 32.4676 | [5.3697, 60.5246] |
| H2AFZ | acf_25bp | adjusted | 2 | 1 | 0 | pass | 0.9602 | [0.8367, 0.9592] |
| H2AFZ | acf_100bp | adjusted | 2 | 2 | 0 | pass | 0.7492 | [0.2538, 0.8116] |
| H2AFZ | acf_1kb | adjusted | 2 | 2 | 0 | pass | 0.3092 | [0.0100, 0.4174] |
| H2AFZ | acf_10kb | adjusted | 2 | 2 | 0 | pass | 0.1170 | [0.0172, 0.2574] |
| H2AFZ | acf_100kb | adjusted | 2 | 2 | 0 | pass | 0.0762 | [-0.0042, 0.1561] |
| H2AFZ | top1_share | adjusted | 2 | 2 | 0 | pass | 0.2645 | [-0.1145, 0.3336] |
| H2AFZ | gc_slope | adjusted | 2 | 2 | 0 | pass | 12.0610 | [-2.5013, 14.6630] |
| H2AFZ | map_slope | adjusted | 2 | 2 | 0 | pass | -0.7259 | [-1.1275, -0.4991] |
| H2AFZ | w1_log1p_cpm_25bp | thinned | 2 | 2 | 0 | pass | 0.1473 | [n/a, 0.1668] |
| H2AFZ | w1_log1p_cpm_1kb | thinned | 2 | 1 | 0 | pass | 0.8926 | [n/a, 0.8403] |
| H2AFZ | pearson_log1p_cpm_1kb | depth_view | 2 | 2 | 0 | pass | 0.4678 | [0.1811, 0.6094] |
| H2AFZ | ks_cpm_25bp | thinned | 2 | 1 | 0 | report | 0.2358 | [n/a, 0.2334] |
| H2AFZ | ks_cpm_1kb | thinned | 2 | 0 | 0 | report | 0.3485 | [n/a, 0.2681] |
| H2AFZ | zero_frac | thinned | 2 | 2 | 0 | report | 0.6801 | [0.3475, 0.7038] |
| H2AFZ | q50_cpm | thinned | 2 | 2 | 0 | report | 0.0000 | [0.0000, 0.5728] |
| H2AFZ | q90_cpm | thinned | 2 | 1 | 0 | report | 2.1438 | [1.5810, 2.7516] |
| H2AFZ | q99_cpm | thinned | 2 | 1 | 0 | report | 8.9780 | [4.2821, 9.0940] |
| H2AFZ | q999_cpm | thinned | 2 | 0 | 0 | report | 36.6301 | [6.4338, 23.8986] |
| H2AK5ac | acf_25bp | adjusted | 2 | 1 | 0 | pass | 0.9769 | [0.8531, 0.9760] |
| H2AK5ac | acf_100bp | adjusted | 2 | 2 | 0 | pass | 0.8549 | [0.3157, 0.8746] |
| H2AK5ac | acf_1kb | adjusted | 2 | 2 | 0 | pass | 0.5105 | [0.1357, 0.5417] |
| H2AK5ac | acf_10kb | adjusted | 2 | 2 | 0 | pass | 0.3443 | [0.1580, 0.3976] |
| H2AK5ac | acf_100kb | adjusted | 2 | 1 | 0 | pass | 0.2584 | [0.0977, 0.2574] |
| H2AK5ac | top1_share | adjusted | 2 | 2 | 0 | pass | 0.1938 | [-0.1756, 0.2729] |
| H2AK5ac | gc_slope | adjusted | 2 | 0 | 0 | pass | 21.5526 | [2.4368, 19.6097] |
| H2AK5ac | map_slope | adjusted | 2 | 2 | 0 | pass | -0.6379 | [-1.1440, -0.5135] |
| H2AK5ac | w1_log1p_cpm_25bp | thinned | 2 | 2 | 0 | pass | 0.0899 | [n/a, 0.1470] |
| H2AK5ac | w1_log1p_cpm_1kb | thinned | 2 | 2 | 0 | pass | 0.8543 | [n/a, 1.1961] |
| H2AK5ac | pearson_log1p_cpm_1kb | depth_view | 2 | 2 | 0 | pass | 0.6859 | [0.3622, 0.7628] |
| H2AK5ac | ks_cpm_25bp | thinned | 2 | 2 | 0 | report | 0.1704 | [n/a, 0.2216] |
| H2AK5ac | ks_cpm_1kb | thinned | 2 | 2 | 0 | report | 0.2914 | [n/a, 0.3311] |
| H2AK5ac | zero_frac | thinned | 2 | 2 | 0 | report | 0.6518 | [0.4289, 0.7671] |
| H2AK5ac | q50_cpm | thinned | 2 | 2 | 0 | report | 0.0000 | [0.0000, 0.2931] |
| H2AK5ac | q90_cpm | thinned | 2 | 2 | 0 | report | 2.0103 | [1.7723, 2.4853] |
| H2AK5ac | q99_cpm | thinned | 2 | 2 | 0 | report | 9.0169 | [2.9458, 10.2848] |
| H2AK5ac | q999_cpm | thinned | 2 | 2 | 0 | report | 21.1384 | [4.6371, 24.4452] |
| H2AK9ac | acf_25bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H2AK9ac | acf_100bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H2AK9ac | acf_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H2AK9ac | acf_10kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H2AK9ac | acf_100kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H2AK9ac | top1_share | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H2AK9ac | gc_slope | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H2AK9ac | map_slope | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H2AK9ac | w1_log1p_cpm_25bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H2AK9ac | w1_log1p_cpm_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H2AK9ac | pearson_log1p_cpm_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H2AK9ac | ks_cpm_25bp | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2AK9ac | ks_cpm_1kb | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2AK9ac | zero_frac | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2AK9ac | q50_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2AK9ac | q90_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2AK9ac | q99_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2AK9ac | q999_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2BK12ac | acf_25bp | adjusted | 4 | 1 | 2 | fail | 0.9709 | [0.8327, 0.9575] |
| H2BK12ac | acf_100bp | adjusted | 4 | 2 | 2 | pass | 0.8122 | [0.2177, 0.7833] |
| H2BK12ac | acf_1kb | adjusted | 4 | 2 | 2 | pass | 0.4235 | [0.0453, 0.4449] |
| H2BK12ac | acf_10kb | adjusted | 4 | 2 | 2 | pass | 0.2794 | [0.0659, 0.3028] |
| H2BK12ac | acf_100kb | adjusted | 4 | 2 | 2 | pass | 0.2105 | [0.0423, 0.1998] |
| H2BK12ac | top1_share | adjusted | 4 | 4 | 2 | pass | 0.2386 | [-0.0650, 0.3858] |
| H2BK12ac | gc_slope | adjusted | 4 | 2 | 2 | pass | 23.9007 | [8.3466, 25.5678] |
| H2BK12ac | map_slope | adjusted | 4 | 4 | 2 | pass | -0.6662 | [-1.1985, -0.5414] |
| H2BK12ac | w1_log1p_cpm_25bp | thinned | 2 | 1 | 0 | pass | 0.0995 | [n/a, 0.1323] |
| H2BK12ac | w1_log1p_cpm_1kb | thinned | 2 | 1 | 0 | pass | 0.5450 | [n/a, 0.6188] |
| H2BK12ac | pearson_log1p_cpm_1kb | depth_view | 4 | 4 | 2 | pass | 0.6691 | [0.3765, 0.7680] |
| H2BK12ac | ks_cpm_25bp | thinned | 2 | 0 | 0 | report | 0.2249 | [n/a, 0.1988] |
| H2BK12ac | ks_cpm_1kb | thinned | 2 | 1 | 0 | report | 0.2166 | [n/a, 0.2094] |
| H2BK12ac | zero_frac | thinned | 2 | 2 | 0 | report | 0.6292 | [0.4229, 0.6772] |
| H2BK12ac | q50_cpm | thinned | 2 | 2 | 0 | report | 0.0000 | [-0.0275, 0.3341] |
| H2BK12ac | q90_cpm | thinned | 2 | 2 | 0 | report | 2.1064 | [1.7490, 2.5380] |
| H2BK12ac | q99_cpm | thinned | 2 | 1 | 0 | report | 8.2687 | [4.4051, 8.0749] |
| H2BK12ac | q999_cpm | thinned | 2 | 1 | 0 | report | 18.6438 | [5.8355, 17.7317] |
| H2BK15ac | acf_25bp | adjusted | 2 | 0 | 1 | fail | 0.4670 | [0.8147, 0.9396] |
| H2BK15ac | acf_100bp | adjusted | 2 | 2 | 1 | pass | 0.2659 | [0.1563, 0.7220] |
| H2BK15ac | acf_1kb | adjusted | 2 | 2 | 1 | pass | 0.1088 | [0.0711, 0.4701] |
| H2BK15ac | acf_10kb | adjusted | 2 | 0 | 1 | fail | 0.0740 | [0.0945, 0.3311] |
| H2BK15ac | acf_100kb | adjusted | 2 | 0 | 1 | fail | 0.0472 | [0.0520, 0.2086] |
| H2BK15ac | top1_share | adjusted | 2 | 2 | 1 | pass | 0.0927 | [-0.0927, 0.3582] |
| H2BK15ac | gc_slope | adjusted | 2 | 2 | 1 | pass | 2.7805 | [0.2852, 17.5079] |
| H2BK15ac | map_slope | adjusted | 2 | 2 | 1 | pass | -0.8878 | [-1.1806, -0.5364] |
| H2BK15ac | w1_log1p_cpm_25bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H2BK15ac | w1_log1p_cpm_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H2BK15ac | pearson_log1p_cpm_1kb | depth_view | 2 | 2 | 1 | pass | 0.5375 | [0.0576, 0.6795] |
| H2BK15ac | ks_cpm_25bp | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2BK15ac | ks_cpm_1kb | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2BK15ac | zero_frac | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2BK15ac | q50_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2BK15ac | q90_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2BK15ac | q99_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2BK15ac | q999_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H2BK5ac | acf_25bp | adjusted | 6 | 4 | 3 | pass | 0.9183 | [0.8696, 0.9854] |
| H2BK5ac | acf_100bp | adjusted | 6 | 5 | 3 | pass | 0.7484 | [0.3798, 0.9138] |
| H2BK5ac | acf_1kb | adjusted | 6 | 5 | 3 | pass | 0.3635 | [0.0873, 0.5212] |
| H2BK5ac | acf_10kb | adjusted | 6 | 5 | 3 | pass | 0.2450 | [0.0867, 0.3378] |
| H2BK5ac | acf_100kb | adjusted | 6 | 4 | 3 | pass | 0.1912 | [0.0397, 0.2096] |
| H2BK5ac | top1_share | adjusted | 6 | 6 | 3 | pass | 0.1131 | [-0.1572, 0.2811] |
| H2BK5ac | gc_slope | adjusted | 6 | 5 | 3 | pass | 9.8224 | [-2.7355, 14.2173] |
| H2BK5ac | map_slope | adjusted | 6 | 6 | 3 | pass | -0.7446 | [-1.0233, -0.4407] |
| H2BK5ac | w1_log1p_cpm_25bp | thinned | 4 | 4 | 2 | pass | 0.1358 | [n/a, 0.1714] |
| H2BK5ac | w1_log1p_cpm_1kb | thinned | 4 | 2 | 2 | pass | 0.5824 | [n/a, 0.6495] |
| H2BK5ac | pearson_log1p_cpm_1kb | depth_view | 6 | 6 | 3 | pass | 0.6158 | [0.2693, 0.7484] |
| H2BK5ac | ks_cpm_25bp | thinned | 4 | 3 | 2 | report | 0.2355 | [n/a, 0.2472] |
| H2BK5ac | ks_cpm_1kb | thinned | 4 | 3 | 2 | report | 0.2557 | [n/a, 0.2986] |
| H2BK5ac | zero_frac | thinned | 4 | 3 | 2 | report | 0.6298 | [0.4214, 0.7459] |
| H2BK5ac | q50_cpm | thinned | 4 | 3 | 2 | report | 0.0000 | [-0.0205, 0.5780] |
| H2BK5ac | q90_cpm | thinned | 4 | 3 | 2 | report | 1.9486 | [1.4280, 2.4921] |
| H2BK5ac | q99_cpm | thinned | 4 | 3 | 2 | report | 7.0770 | [3.7331, 12.3698] |
| H2BK5ac | q999_cpm | thinned | 4 | 3 | 2 | report | 20.0643 | [5.5906, 34.1808] |
| H3K14ac | acf_25bp | adjusted | 2 | 2 | 1 | pass | 0.9182 | [0.8823, 0.9907] |
| H3K14ac | acf_100bp | adjusted | 2 | 2 | 1 | pass | 0.7095 | [0.3991, 0.9075] |
| H3K14ac | acf_1kb | adjusted | 2 | 2 | 1 | pass | 0.3950 | [0.1484, 0.6134] |
| H3K14ac | acf_10kb | adjusted | 2 | 2 | 1 | pass | 0.2737 | [0.1510, 0.4148] |
| H3K14ac | acf_100kb | adjusted | 2 | 2 | 1 | pass | 0.2179 | [0.1022, 0.2883] |
| H3K14ac | top1_share | adjusted | 2 | 2 | 1 | pass | 0.2060 | [-0.1682, 0.2625] |
| H3K14ac | gc_slope | adjusted | 2 | 2 | 1 | pass | 15.5352 | [5.0624, 21.8506] |
| H3K14ac | map_slope | adjusted | 2 | 2 | 1 | pass | -0.6507 | [-1.1226, -0.5894] |
| H3K14ac | w1_log1p_cpm_25bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K14ac | w1_log1p_cpm_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K14ac | pearson_log1p_cpm_1kb | depth_view | 2 | 2 | 1 | pass | 0.7565 | [0.3630, 0.8187] |
| H3K14ac | ks_cpm_25bp | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K14ac | ks_cpm_1kb | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K14ac | zero_frac | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K14ac | q50_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K14ac | q90_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K14ac | q99_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K14ac | q999_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K23ac | acf_25bp | adjusted | 2 | 0 | 0 | pass | 0.9863 | [0.8385, 0.9600] |
| H3K23ac | acf_100bp | adjusted | 2 | 0 | 0 | pass | 0.8917 | [0.2481, 0.8020] |
| H3K23ac | acf_1kb | adjusted | 2 | 1 | 0 | pass | 0.4965 | [0.0764, 0.4877] |
| H3K23ac | acf_10kb | adjusted | 2 | 2 | 0 | pass | 0.3220 | [0.1047, 0.3465] |
| H3K23ac | acf_100kb | adjusted | 2 | 0 | 0 | pass | 0.2692 | [0.0800, 0.2420] |
| H3K23ac | top1_share | adjusted | 2 | 2 | 0 | pass | 0.2359 | [-0.1289, 0.3179] |
| H3K23ac | gc_slope | adjusted | 2 | 1 | 0 | pass | 21.5860 | [4.8741, 22.0102] |
| H3K23ac | map_slope | adjusted | 2 | 1 | 0 | pass | -0.6026 | [-1.1388, -0.5182] |
| H3K23ac | w1_log1p_cpm_25bp | thinned | 1 | 1 | 0 | pass | 0.0988 | [n/a, 0.1437] |
| H3K23ac | w1_log1p_cpm_1kb | thinned | 1 | 0 | 0 | pass | 0.4931 | [n/a, 0.3853] |
| H3K23ac | pearson_log1p_cpm_1kb | depth_view | 2 | 2 | 0 | pass | 0.7503 | [0.2907, 0.7898] |
| H3K23ac | ks_cpm_25bp | thinned | 1 | 0 | 0 | report | 0.1872 | [n/a, 0.1481] |
| H3K23ac | ks_cpm_1kb | thinned | 1 | 0 | 0 | report | 0.1737 | [n/a, 0.1498] |
| H3K23ac | zero_frac | thinned | 1 | 0 | 0 | report | 0.5230 | [0.5547, 0.7151] |
| H3K23ac | q50_cpm | thinned | 1 | 1 | 0 | report | 0.0000 | [0.0000, 0.0000] |
| H3K23ac | q90_cpm | thinned | 1 | 0 | 0 | report | 2.2806 | [2.6826, 2.9903] |
| H3K23ac | q99_cpm | thinned | 1 | 1 | 0 | report | 6.4908 | [5.2118, 9.2027] |
| H3K23ac | q999_cpm | thinned | 1 | 1 | 0 | report | 12.8062 | [6.2973, 19.7859] |
| H3K27ac | acf_25bp | adjusted | 16 | 11 | 11 | pass | 0.9097 | [0.8814, 0.9983] |
| H3K27ac | acf_100bp | adjusted | 16 | 13 | 11 | pass | 0.6007 | [0.4308, 0.9690] |
| H3K27ac | acf_1kb | adjusted | 16 | 11 | 11 | pass | 0.2366 | [0.1603, 0.5890] |
| H3K27ac | acf_10kb | adjusted | 16 | 16 | 11 | pass | 0.1293 | [0.0618, 0.3107] |
| H3K27ac | acf_100kb | adjusted | 16 | 15 | 11 | pass | 0.0965 | [0.0172, 0.1881] |
| H3K27ac | top1_share | adjusted | 16 | 15 | 11 | pass | 0.0974 | [-0.0411, 0.4101] |
| H3K27ac | gc_slope | adjusted | 16 | 16 | 11 | pass | 5.8028 | [-4.2547, 13.0377] |
| H3K27ac | map_slope | adjusted | 16 | 16 | 11 | pass | -0.7181 | [-1.0543, -0.4248] |
| H3K27ac | w1_log1p_cpm_25bp | thinned | 12 | 11 | 8 | pass | 0.1278 | [n/a, 0.2121] |
| H3K27ac | w1_log1p_cpm_1kb | thinned | 12 | 10 | 8 | pass | 0.3227 | [n/a, 1.1264] |
| H3K27ac | pearson_log1p_cpm_1kb | depth_view | 16 | 11 | 11 | pass | 0.5129 | [0.3662, 0.5452] |
| H3K27ac | ks_cpm_25bp | thinned | 12 | 11 | 8 | report | 0.2484 | [n/a, 0.3284] |
| H3K27ac | ks_cpm_1kb | thinned | 12 | 11 | 8 | report | 0.2271 | [n/a, 0.5013] |
| H3K27ac | zero_frac | thinned | 12 | 11 | 8 | report | 0.5577 | [0.0852, 0.8110] |
| H3K27ac | q50_cpm | thinned | 12 | 10 | 8 | report | 0.0000 | [-0.0624, 0.6579] |
| H3K27ac | q90_cpm | thinned | 12 | 11 | 8 | report | 1.7809 | [0.4587, 2.1551] |
| H3K27ac | q99_cpm | thinned | 12 | 11 | 8 | report | 4.9096 | [1.8190, 14.5307] |
| H3K27ac | q999_cpm | thinned | 12 | 11 | 8 | report | 14.3633 | [2.5513, 93.3936] |
| H3K27me3 | acf_25bp | adjusted | 16 | 7 | 11 | fail | 0.9467 | [0.8519, 0.9491] |
| H3K27me3 | acf_100bp | adjusted | 16 | 9 | 11 | fail | 0.7655 | [0.3776, 0.7930] |
| H3K27me3 | acf_1kb | adjusted | 16 | 10 | 11 | fail | 0.3241 | [0.0766, 0.4852] |
| H3K27me3 | acf_10kb | adjusted | 16 | 12 | 11 | pass | 0.2377 | [0.0703, 0.3717] |
| H3K27me3 | acf_100kb | adjusted | 16 | 11 | 11 | pass | 0.1605 | [0.0371, 0.2190] |
| H3K27me3 | top1_share | adjusted | 16 | 10 | 11 | fail | 0.1302 | [-0.0070, 0.1716] |
| H3K27me3 | gc_slope | adjusted | 16 | 6 | 11 | fail | 9.4802 | [-4.9404, 7.1774] |
| H3K27me3 | map_slope | adjusted | 16 | 14 | 11 | pass | -0.7830 | [-0.9186, -0.4831] |
| H3K27me3 | w1_log1p_cpm_25bp | thinned | 9 | 7 | 6 | pass | 0.1019 | [n/a, 0.1821] |
| H3K27me3 | w1_log1p_cpm_1kb | thinned | 9 | 8 | 6 | pass | 0.7802 | [n/a, 1.4848] |
| H3K27me3 | pearson_log1p_cpm_1kb | depth_view | 16 | 16 | 11 | pass | 0.5319 | [0.3615, 0.6870] |
| H3K27me3 | ks_cpm_25bp | thinned | 9 | 8 | 6 | report | 0.2357 | [n/a, 0.2669] |
| H3K27me3 | ks_cpm_1kb | thinned | 9 | 8 | 6 | report | 0.3122 | [n/a, 0.4557] |
| H3K27me3 | zero_frac | thinned | 9 | 8 | 6 | report | 0.6253 | [0.2422, 0.6910] |
| H3K27me3 | q50_cpm | thinned | 9 | 8 | 6 | report | 0.0000 | [0.0000, 0.6589] |
| H3K27me3 | q90_cpm | thinned | 9 | 8 | 6 | report | 2.0852 | [1.3520, 3.3340] |
| H3K27me3 | q99_cpm | thinned | 9 | 8 | 6 | report | 6.3643 | [2.7815, 10.1646] |
| H3K27me3 | q999_cpm | thinned | 9 | 6 | 6 | report | 20.8519 | [3.4720, 31.0932] |
| H3K36me3 | acf_25bp | adjusted | 16 | 11 | 11 | pass | 0.9290 | [0.8742, 0.9687] |
| H3K36me3 | acf_100bp | adjusted | 16 | 12 | 11 | pass | 0.6773 | [0.4445, 0.8511] |
| H3K36me3 | acf_1kb | adjusted | 16 | 9 | 11 | fail | 0.3641 | [0.1615, 0.5812] |
| H3K36me3 | acf_10kb | adjusted | 16 | 9 | 11 | fail | 0.2676 | [0.1464, 0.4573] |
| H3K36me3 | acf_100kb | adjusted | 16 | 14 | 11 | pass | 0.1316 | [0.0501, 0.2272] |
| H3K36me3 | top1_share | adjusted | 16 | 14 | 11 | pass | 0.1370 | [-0.0046, 0.1697] |
| H3K36me3 | gc_slope | adjusted | 16 | 14 | 11 | pass | 5.5189 | [-5.0218, 7.7321] |
| H3K36me3 | map_slope | adjusted | 16 | 15 | 11 | pass | -0.8025 | [-0.9270, -0.5285] |
| H3K36me3 | w1_log1p_cpm_25bp | thinned | 11 | 11 | 7 | pass | 0.1098 | [n/a, 0.2069] |
| H3K36me3 | w1_log1p_cpm_1kb | thinned | 11 | 7 | 7 | pass | 0.6292 | [n/a, 0.8412] |
| H3K36me3 | pearson_log1p_cpm_1kb | depth_view | 16 | 16 | 11 | pass | 0.5382 | [0.4256, 0.6768] |
| H3K36me3 | ks_cpm_25bp | thinned | 11 | 10 | 7 | report | 0.2295 | [n/a, 0.2811] |
| H3K36me3 | ks_cpm_1kb | thinned | 11 | 10 | 7 | report | 0.2983 | [n/a, 0.4331] |
| H3K36me3 | zero_frac | thinned | 11 | 10 | 7 | report | 0.5794 | [0.0675, 0.6934] |
| H3K36me3 | q50_cpm | thinned | 11 | 10 | 7 | report | 0.0000 | [0.0000, 0.7585] |
| H3K36me3 | q90_cpm | thinned | 11 | 10 | 7 | report | 1.9018 | [1.0437, 2.2734] |
| H3K36me3 | q99_cpm | thinned | 11 | 11 | 7 | report | 7.3923 | [0.7416, 10.9986] |
| H3K36me3 | q999_cpm | thinned | 11 | 10 | 7 | report | 14.7846 | [0.9770, 20.3888] |
| H3K4ac | acf_25bp | adjusted | 4 | 3 | 2 | pass | 0.9234 | [0.8831, 0.9938] |
| H3K4ac | acf_100bp | adjusted | 4 | 4 | 2 | pass | 0.6649 | [0.4256, 0.9417] |
| H3K4ac | acf_1kb | adjusted | 4 | 4 | 2 | pass | 0.3124 | [0.1347, 0.5899] |
| H3K4ac | acf_10kb | adjusted | 4 | 4 | 2 | pass | 0.2102 | [0.1419, 0.4017] |
| H3K4ac | acf_100kb | adjusted | 4 | 4 | 2 | pass | 0.1607 | [0.0749, 0.2565] |
| H3K4ac | top1_share | adjusted | 4 | 4 | 2 | pass | 0.1185 | [-0.2263, 0.2072] |
| H3K4ac | gc_slope | adjusted | 4 | 3 | 2 | pass | 12.9717 | [0.2735, 17.1222] |
| H3K4ac | map_slope | adjusted | 4 | 4 | 2 | pass | -0.6785 | [-1.0288, -0.4849] |
| H3K4ac | w1_log1p_cpm_25bp | thinned | 1 | 1 | 0 | pass | 0.0879 | [n/a, 0.2347] |
| H3K4ac | w1_log1p_cpm_1kb | thinned | 1 | 1 | 0 | pass | 0.2352 | [n/a, 1.4272] |
| H3K4ac | pearson_log1p_cpm_1kb | depth_view | 4 | 4 | 2 | pass | 0.7287 | [0.3466, 0.8123] |
| H3K4ac | ks_cpm_25bp | thinned | 1 | 1 | 0 | report | 0.1862 | [n/a, 0.3197] |
| H3K4ac | ks_cpm_1kb | thinned | 1 | 1 | 0 | report | 0.1127 | [n/a, 0.4194] |
| H3K4ac | zero_frac | thinned | 1 | 1 | 0 | report | 0.4246 | [0.1583, 0.7025] |
| H3K4ac | q50_cpm | thinned | 1 | 1 | 0 | report | 0.3555 | [-0.0508, 0.5392] |
| H3K4ac | q90_cpm | thinned | 1 | 0 | 0 | report | 2.1331 | [1.4565, 2.0609] |
| H3K4ac | q99_cpm | thinned | 1 | 1 | 0 | report | 4.6217 | [2.0443, 12.5477] |
| H3K4ac | q999_cpm | thinned | 1 | 1 | 0 | report | 8.1768 | [2.3196, 33.5908] |
| H3K4me1 | acf_25bp | adjusted | 16 | 12 | 11 | pass | 0.9496 | [0.8867, 0.9820] |
| H3K4me1 | acf_100bp | adjusted | 16 | 12 | 11 | pass | 0.7764 | [0.5043, 0.9142] |
| H3K4me1 | acf_1kb | adjusted | 16 | 9 | 11 | fail | 0.3792 | [0.1552, 0.5778] |
| H3K4me1 | acf_10kb | adjusted | 16 | 15 | 11 | pass | 0.2037 | [0.0609, 0.3711] |
| H3K4me1 | acf_100kb | adjusted | 16 | 10 | 11 | fail | 0.1384 | [0.0222, 0.2054] |
| H3K4me1 | top1_share | adjusted | 16 | 14 | 11 | pass | 0.0931 | [0.0419, 0.2157] |
| H3K4me1 | gc_slope | adjusted | 16 | 10 | 11 | fail | 5.4712 | [-5.7525, 6.7750] |
| H3K4me1 | map_slope | adjusted | 16 | 15 | 11 | pass | -0.7576 | [-0.9395, -0.5261] |
| H3K4me1 | w1_log1p_cpm_25bp | thinned | 11 | 11 | 7 | pass | 0.1137 | [n/a, 0.2668] |
| H3K4me1 | w1_log1p_cpm_1kb | thinned | 11 | 9 | 7 | pass | 0.6247 | [n/a, 1.1526] |
| H3K4me1 | pearson_log1p_cpm_1kb | depth_view | 16 | 7 | 11 | fail | 0.5264 | [0.3124, 0.5243] |
| H3K4me1 | ks_cpm_25bp | thinned | 11 | 11 | 7 | report | 0.2230 | [n/a, 0.3728] |
| H3K4me1 | ks_cpm_1kb | thinned | 11 | 10 | 7 | report | 0.3004 | [n/a, 0.4650] |
| H3K4me1 | zero_frac | thinned | 11 | 11 | 7 | report | 0.5720 | [0.0498, 0.6929] |
| H3K4me1 | q50_cpm | thinned | 11 | 10 | 7 | report | 0.0000 | [-0.0446, 0.6903] |
| H3K4me1 | q90_cpm | thinned | 11 | 11 | 7 | report | 1.8729 | [0.7906, 2.5668] |
| H3K4me1 | q99_cpm | thinned | 11 | 11 | 7 | report | 6.3396 | [0.3558, 16.8700] |
| H3K4me1 | q999_cpm | thinned | 11 | 11 | 7 | report | 9.6062 | [-0.0379, 45.7204] |
| H3K4me2 | acf_25bp | adjusted | 6 | 5 | 3 | pass | 0.9283 | [0.9011, 1.0141] |
| H3K4me2 | acf_100bp | adjusted | 6 | 6 | 3 | pass | 0.6801 | [0.5018, 1.0264] |
| H3K4me2 | acf_1kb | adjusted | 6 | 5 | 3 | pass | 0.3381 | [0.2176, 0.6622] |
| H3K4me2 | acf_10kb | adjusted | 6 | 6 | 3 | pass | 0.1236 | [0.0511, 0.3066] |
| H3K4me2 | acf_100kb | adjusted | 6 | 6 | 3 | pass | 0.0933 | [0.0068, 0.1860] |
| H3K4me2 | top1_share | adjusted | 6 | 4 | 3 | pass | 0.1923 | [0.0505, 0.4866] |
| H3K4me2 | gc_slope | adjusted | 6 | 4 | 3 | pass | 8.1256 | [-2.3998, 14.5044] |
| H3K4me2 | map_slope | adjusted | 6 | 6 | 3 | pass | -0.7061 | [-1.0295, -0.4655] |
| H3K4me2 | w1_log1p_cpm_25bp | thinned | 4 | 3 | 2 | pass | 0.1429 | [n/a, 0.1718] |
| H3K4me2 | w1_log1p_cpm_1kb | thinned | 4 | 3 | 2 | pass | 0.7230 | [n/a, 1.0175] |
| H3K4me2 | pearson_log1p_cpm_1kb | depth_view | 6 | 6 | 3 | pass | 0.5109 | [0.1283, 0.6500] |
| H3K4me2 | ks_cpm_25bp | thinned | 4 | 4 | 2 | report | 0.3045 | [n/a, 0.3337] |
| H3K4me2 | ks_cpm_1kb | thinned | 4 | 2 | 2 | report | 0.4193 | [n/a, 0.4461] |
| H3K4me2 | zero_frac | thinned | 4 | 2 | 2 | report | 0.5077 | [0.4852, 0.7971] |
| H3K4me2 | q50_cpm | thinned | 4 | 3 | 2 | report | 0.2451 | [0.0000, 0.1734] |
| H3K4me2 | q90_cpm | thinned | 4 | 4 | 2 | report | 1.7388 | [0.5795, 2.8321] |
| H3K4me2 | q99_cpm | thinned | 4 | 3 | 2 | report | 5.5246 | [0.6505, 14.3097] |
| H3K4me2 | q999_cpm | thinned | 4 | 2 | 2 | report | 21.8394 | [10.1601, 51.2351] |
| H3K4me3 | acf_25bp | adjusted | 16 | 11 | 11 | pass | 0.9357 | [0.8771, 0.9934] |
| H3K4me3 | acf_100bp | adjusted | 16 | 14 | 11 | pass | 0.7054 | [0.4133, 0.9478] |
| H3K4me3 | acf_1kb | adjusted | 16 | 11 | 11 | pass | 0.2971 | [0.1067, 0.5376] |
| H3K4me3 | acf_10kb | adjusted | 16 | 16 | 11 | pass | 0.0747 | [-0.0288, 0.2214] |
| H3K4me3 | acf_100kb | adjusted | 16 | 16 | 11 | pass | 0.0542 | [-0.0289, 0.1440] |
| H3K4me3 | top1_share | adjusted | 16 | 5 | 11 | fail | 0.2103 | [0.1475, 0.5952] |
| H3K4me3 | gc_slope | adjusted | 16 | 12 | 11 | pass | 8.1766 | [-2.4856, 14.7553] |
| H3K4me3 | map_slope | adjusted | 16 | 16 | 11 | pass | -0.6696 | [-0.9536, -0.3363] |
| H3K4me3 | w1_log1p_cpm_25bp | thinned | 12 | 9 | 8 | pass | 0.1661 | [n/a, 0.2102] |
| H3K4me3 | w1_log1p_cpm_1kb | thinned | 12 | 10 | 8 | pass | 0.3069 | [n/a, 1.0908] |
| H3K4me3 | pearson_log1p_cpm_1kb | depth_view | 16 | 9 | 11 | fail | 0.4334 | [0.3906, 0.5375] |
| H3K4me3 | ks_cpm_25bp | thinned | 12 | 10 | 8 | report | 0.2611 | [n/a, 0.3342] |
| H3K4me3 | ks_cpm_1kb | thinned | 12 | 9 | 8 | report | 0.2406 | [n/a, 0.5847] |
| H3K4me3 | zero_frac | thinned | 12 | 11 | 8 | report | 0.4433 | [0.1177, 0.7099] |
| H3K4me3 | q50_cpm | thinned | 12 | 11 | 8 | report | 0.4242 | [0.0000, 0.7776] |
| H3K4me3 | q90_cpm | thinned | 12 | 10 | 8 | report | 1.5961 | [0.2764, 2.6518] |
| H3K4me3 | q99_cpm | thinned | 12 | 11 | 8 | report | 4.1721 | [1.6671, 9.9583] |
| H3K4me3 | q999_cpm | thinned | 12 | 11 | 8 | report | 35.3145 | [1.1535, 147.9827] |
| H3K79me1 | acf_25bp | adjusted | 2 | 2 | 0 | pass | 0.8869 | [0.8546, 0.9554] |
| H3K79me1 | acf_100bp | adjusted | 2 | 2 | 0 | pass | 0.5171 | [0.4021, 0.8257] |
| H3K79me1 | acf_1kb | adjusted | 2 | 2 | 0 | pass | 0.0765 | [0.0318, 0.4132] |
| H3K79me1 | acf_10kb | adjusted | 2 | 2 | 0 | pass | 0.0659 | [0.0478, 0.3333] |
| H3K79me1 | acf_100kb | adjusted | 2 | 2 | 0 | pass | 0.0385 | [0.0216, 0.1794] |
| H3K79me1 | top1_share | adjusted | 2 | 2 | 0 | pass | 0.0836 | [-0.0128, 0.1636] |
| H3K79me1 | gc_slope | adjusted | 2 | 2 | 0 | pass | 3.3045 | [-1.7636, 10.2446] |
| H3K79me1 | map_slope | adjusted | 2 | 2 | 0 | pass | -0.7079 | [-0.9225, -0.4654] |
| H3K79me1 | w1_log1p_cpm_25bp | thinned | 2 | 2 | 0 | pass | 0.0737 | [n/a, 0.1589] |
| H3K79me1 | w1_log1p_cpm_1kb | thinned | 2 | 2 | 0 | pass | 0.4630 | [n/a, 0.8457] |
| H3K79me1 | pearson_log1p_cpm_1kb | depth_view | 2 | 2 | 0 | pass | 0.4208 | [0.2859, 0.6915] |
| H3K79me1 | ks_cpm_25bp | thinned | 2 | 1 | 0 | report | 0.2234 | [n/a, 0.1663] |
| H3K79me1 | ks_cpm_1kb | thinned | 2 | 1 | 0 | report | 0.2312 | [n/a, 0.3169] |
| H3K79me1 | zero_frac | thinned | 2 | 1 | 0 | report | 0.5597 | [0.4862, 0.7212] |
| H3K79me1 | q50_cpm | thinned | 2 | 2 | 0 | report | 0.2517 | [-0.0239, 0.2540] |
| H3K79me1 | q90_cpm | thinned | 2 | 0 | 0 | report | 3.0602 | [1.6533, 2.9293] |
| H3K79me1 | q99_cpm | thinned | 2 | 1 | 0 | report | 4.9678 | [4.1820, 9.3834] |
| H3K79me1 | q999_cpm | thinned | 2 | 1 | 0 | report | 7.7762 | [6.6447, 17.9726] |
| H3K79me2 | acf_25bp | adjusted | 2 | 1 | 0 | pass | 0.8528 | [0.9140, 1.0058] |
| H3K79me2 | acf_100bp | adjusted | 2 | 1 | 0 | pass | 0.7625 | [0.6253, 1.0232] |
| H3K79me2 | acf_1kb | adjusted | 2 | 1 | 0 | pass | 0.5287 | [0.2428, 0.6793] |
| H3K79me2 | acf_10kb | adjusted | 2 | 1 | 0 | pass | 0.3839 | [0.1974, 0.5193] |
| H3K79me2 | acf_100kb | adjusted | 2 | 2 | 0 | pass | 0.1738 | [0.0429, 0.2287] |
| H3K79me2 | top1_share | adjusted | 2 | 1 | 0 | pass | 0.1741 | [0.0309, 0.1983] |
| H3K79me2 | gc_slope | adjusted | 2 | 1 | 0 | pass | 6.2059 | [-6.7086, 6.3300] |
| H3K79me2 | map_slope | adjusted | 2 | 2 | 0 | pass | -0.6638 | [-0.8582, -0.4912] |
| H3K79me2 | w1_log1p_cpm_25bp | thinned | 1 | 1 | 0 | pass | 0.1565 | [n/a, 0.1959] |
| H3K79me2 | w1_log1p_cpm_1kb | thinned | 1 | 0 | 0 | pass | 1.0330 | [n/a, 0.8029] |
| H3K79me2 | pearson_log1p_cpm_1kb | depth_view | 2 | 2 | 0 | pass | 0.6206 | [0.2259, 0.7052] |
| H3K79me2 | ks_cpm_25bp | thinned | 1 | 1 | 0 | report | 0.2296 | [n/a, 0.3443] |
| H3K79me2 | ks_cpm_1kb | thinned | 1 | 1 | 0 | report | 0.3426 | [n/a, 0.4562] |
| H3K79me2 | zero_frac | thinned | 1 | 1 | 0 | report | 0.6675 | [0.1346, 0.6760] |
| H3K79me2 | q50_cpm | thinned | 1 | 1 | 0 | report | 0.0000 | [0.0000, 0.7805] |
| H3K79me2 | q90_cpm | thinned | 1 | 1 | 0 | report | 1.6389 | [0.5556, 2.9016] |
| H3K79me2 | q99_cpm | thinned | 1 | 1 | 0 | report | 12.1277 | [2.7050, 17.6884] |
| H3K79me2 | q999_cpm | thinned | 1 | 1 | 0 | report | 30.8110 | [2.2825, 34.7557] |
| H3K9me1 | acf_25bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me1 | acf_100bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me1 | acf_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me1 | acf_10kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me1 | acf_100kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me1 | top1_share | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me1 | gc_slope | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me1 | map_slope | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me1 | w1_log1p_cpm_25bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me1 | w1_log1p_cpm_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me1 | pearson_log1p_cpm_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me1 | ks_cpm_25bp | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K9me1 | ks_cpm_1kb | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K9me1 | zero_frac | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K9me1 | q50_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K9me1 | q90_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K9me1 | q99_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K9me1 | q999_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K9me2 | acf_25bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me2 | acf_100bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me2 | acf_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me2 | acf_10kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me2 | acf_100kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me2 | top1_share | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me2 | gc_slope | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me2 | map_slope | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me2 | w1_log1p_cpm_25bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me2 | w1_log1p_cpm_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me2 | pearson_log1p_cpm_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H3K9me2 | ks_cpm_25bp | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K9me2 | ks_cpm_1kb | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K9me2 | zero_frac | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K9me2 | q50_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K9me2 | q90_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K9me2 | q99_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K9me2 | q999_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H3K9me3 | acf_25bp | adjusted | 16 | 11 | 11 | pass | 0.9103 | [0.8497, 0.9491] |
| H3K9me3 | acf_100bp | adjusted | 16 | 12 | 11 | pass | 0.5903 | [0.3623, 0.7823] |
| H3K9me3 | acf_1kb | adjusted | 16 | 15 | 11 | pass | 0.1467 | [0.0109, 0.4048] |
| H3K9me3 | acf_10kb | adjusted | 16 | 15 | 11 | pass | 0.0797 | [-0.0113, 0.2827] |
| H3K9me3 | acf_100kb | adjusted | 16 | 13 | 11 | pass | 0.0426 | [0.0058, 0.1637] |
| H3K9me3 | top1_share | adjusted | 16 | 16 | 11 | pass | 0.0744 | [-0.0212, 0.1562] |
| H3K9me3 | gc_slope | adjusted | 16 | 16 | 11 | pass | -0.9138 | [-8.4924, 3.2826] |
| H3K9me3 | map_slope | adjusted | 16 | 9 | 11 | fail | -0.7520 | [-0.7571, -0.3199] |
| H3K9me3 | w1_log1p_cpm_25bp | thinned | 10 | 10 | 6 | pass | 0.1050 | [n/a, 0.1858] |
| H3K9me3 | w1_log1p_cpm_1kb | thinned | 10 | 6 | 6 | pass | 0.2799 | [n/a, 0.3070] |
| H3K9me3 | pearson_log1p_cpm_1kb | depth_view | 16 | 16 | 11 | pass | 0.4207 | [0.2528, 0.4934] |
| H3K9me3 | ks_cpm_25bp | thinned | 10 | 10 | 6 | report | 0.2003 | [n/a, 0.2817] |
| H3K9me3 | ks_cpm_1kb | thinned | 10 | 7 | 6 | report | 0.1492 | [n/a, 0.2146] |
| H3K9me3 | zero_frac | thinned | 10 | 10 | 6 | report | 0.4839 | [0.1163, 0.6263] |
| H3K9me3 | q50_cpm | thinned | 10 | 10 | 6 | report | 0.1842 | [0.0564, 0.7556] |
| H3K9me3 | q90_cpm | thinned | 10 | 10 | 6 | report | 2.0030 | [1.0673, 2.6695] |
| H3K9me3 | q99_cpm | thinned | 10 | 9 | 6 | report | 4.1626 | [1.7283, 6.3986] |
| H3K9me3 | q999_cpm | thinned | 10 | 10 | 6 | report | 7.1557 | [2.1705, 10.5537] |
| H4K20me1 | acf_25bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K20me1 | acf_100bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K20me1 | acf_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K20me1 | acf_10kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K20me1 | acf_100kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K20me1 | top1_share | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K20me1 | gc_slope | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K20me1 | map_slope | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K20me1 | w1_log1p_cpm_25bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K20me1 | w1_log1p_cpm_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K20me1 | pearson_log1p_cpm_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K20me1 | ks_cpm_25bp | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K20me1 | ks_cpm_1kb | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K20me1 | zero_frac | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K20me1 | q50_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K20me1 | q90_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K20me1 | q99_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K20me1 | q999_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K5ac | acf_25bp | adjusted | 2 | 1 | 1 | pass | 0.8738 | [0.8660, 0.9794] |
| H4K5ac | acf_100bp | adjusted | 2 | 1 | 1 | pass | 0.4754 | [0.3599, 0.8854] |
| H4K5ac | acf_1kb | adjusted | 2 | 2 | 1 | pass | 0.2508 | [0.1132, 0.5580] |
| H4K5ac | acf_10kb | adjusted | 2 | 1 | 1 | pass | 0.1670 | [0.1069, 0.3625] |
| H4K5ac | acf_100kb | adjusted | 2 | 2 | 1 | pass | 0.1252 | [0.0516, 0.2286] |
| H4K5ac | top1_share | adjusted | 2 | 2 | 1 | pass | 0.1036 | [-0.1809, 0.2559] |
| H4K5ac | gc_slope | adjusted | 2 | 1 | 1 | pass | 9.0572 | [-3.5877, 13.3309] |
| H4K5ac | map_slope | adjusted | 2 | 2 | 1 | pass | -0.8018 | [-1.1692, -0.6033] |
| H4K5ac | w1_log1p_cpm_25bp | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K5ac | w1_log1p_cpm_1kb | None | 0 | 0 | 0 | not run | n/a | [n/a, n/a] |
| H4K5ac | pearson_log1p_cpm_1kb | depth_view | 2 | 2 | 1 | pass | 0.7033 | [0.2357, 0.7657] |
| H4K5ac | ks_cpm_25bp | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K5ac | ks_cpm_1kb | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K5ac | zero_frac | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K5ac | q50_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K5ac | q90_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K5ac | q99_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K5ac | q999_cpm | None | 0 | 0 | 0 | report | n/a | [n/a, n/a] |
| H4K8ac | acf_25bp | adjusted | 2 | 1 | 0 | pass | 0.9599 | [0.8544, 0.9727] |
| H4K8ac | acf_100bp | adjusted | 2 | 1 | 0 | pass | 0.8066 | [0.3069, 0.8495] |
| H4K8ac | acf_1kb | adjusted | 2 | 2 | 0 | pass | 0.4091 | [0.0445, 0.4689] |
| H4K8ac | acf_10kb | adjusted | 2 | 2 | 0 | pass | 0.2691 | [0.0705, 0.3176] |
| H4K8ac | acf_100kb | adjusted | 2 | 1 | 0 | pass | 0.2154 | [0.0468, 0.2146] |
| H4K8ac | top1_share | adjusted | 2 | 1 | 0 | pass | 0.2683 | [-0.1666, 0.2762] |
| H4K8ac | gc_slope | adjusted | 2 | 1 | 0 | pass | 23.0263 | [5.8623, 22.9127] |
| H4K8ac | map_slope | adjusted | 2 | 2 | 0 | pass | -0.5526 | [-0.9747, -0.3758] |
| H4K8ac | w1_log1p_cpm_25bp | thinned | 1 | 1 | 0 | pass | 0.0852 | [n/a, 0.2036] |
| H4K8ac | w1_log1p_cpm_1kb | thinned | 1 | 1 | 0 | pass | 0.2564 | [n/a, 0.5108] |
| H4K8ac | pearson_log1p_cpm_1kb | depth_view | 2 | 2 | 0 | pass | 0.7241 | [0.5601, 0.8509] |
| H4K8ac | ks_cpm_25bp | thinned | 1 | 1 | 0 | report | 0.1572 | [n/a, 0.2934] |
| H4K8ac | ks_cpm_1kb | thinned | 1 | 1 | 0 | report | 0.1262 | [n/a, 0.1594] |
| H4K8ac | zero_frac | thinned | 1 | 1 | 0 | report | 0.6446 | [0.3388, 0.7281] |
| H4K8ac | q50_cpm | thinned | 1 | 1 | 0 | report | 0.0000 | [0.0000, 0.5645] |
| H4K8ac | q90_cpm | thinned | 1 | 0 | 0 | report | 1.7807 | [1.9297, 3.0885] |
| H4K8ac | q99_cpm | thinned | 1 | 1 | 0 | report | 7.1229 | [2.5225, 7.7284] |
| H4K8ac | q999_cpm | thinned | 1 | 1 | 0 | report | 16.9169 | [4.6652, 20.4161] |
| H4K91ac | acf_25bp | adjusted | 2 | 2 | 0 | pass | 0.9422 | [0.8539, 0.9737] |
| H4K91ac | acf_100bp | adjusted | 2 | 2 | 0 | pass | 0.7293 | [0.3075, 0.8559] |
| H4K91ac | acf_1kb | adjusted | 2 | 2 | 0 | pass | 0.3404 | [0.0876, 0.5049] |
| H4K91ac | acf_10kb | adjusted | 2 | 2 | 0 | pass | 0.2286 | [0.0918, 0.3361] |
| H4K91ac | acf_100kb | adjusted | 2 | 1 | 0 | pass | 0.1713 | [0.0475, 0.2122] |
| H4K91ac | top1_share | adjusted | 2 | 2 | 0 | pass | 0.1390 | [-0.1381, 0.3067] |
| H4K91ac | gc_slope | adjusted | 2 | 2 | 0 | pass | 14.2376 | [3.6660, 20.7609] |
| H4K91ac | map_slope | adjusted | 2 | 2 | 0 | pass | -0.7371 | [-1.1282, -0.5185] |
| H4K91ac | w1_log1p_cpm_25bp | thinned | 1 | 1 | 0 | pass | 0.0912 | [n/a, 0.1716] |
| H4K91ac | w1_log1p_cpm_1kb | thinned | 1 | 1 | 0 | pass | 0.5989 | [n/a, 1.0659] |
| H4K91ac | pearson_log1p_cpm_1kb | depth_view | 2 | 2 | 0 | pass | 0.7102 | [0.4475, 0.8022] |
| H4K91ac | ks_cpm_25bp | thinned | 1 | 1 | 0 | report | 0.1702 | [n/a, 0.2184] |
| H4K91ac | ks_cpm_1kb | thinned | 1 | 1 | 0 | report | 0.2175 | [n/a, 0.3243] |
| H4K91ac | zero_frac | thinned | 1 | 1 | 0 | report | 0.6226 | [0.4195, 0.7675] |
| H4K91ac | q50_cpm | thinned | 1 | 1 | 0 | report | 0.0000 | [0.0000, 0.6962] |
| H4K91ac | q90_cpm | thinned | 1 | 1 | 0 | report | 2.2275 | [1.9555, 3.1326] |
| H4K91ac | q99_cpm | thinned | 1 | 1 | 0 | report | 8.9101 | [3.5881, 13.0633] |
| H4K91ac | q999_cpm | thinned | 1 | 1 | 0 | report | 24.0572 | [5.5154, 38.0158] |
| chipseq-control | acf_25bp | adjusted | 16 | 12 | 11 | pass | 0.8928 | [0.8653, 0.9456] |
| chipseq-control | acf_100bp | adjusted | 16 | 9 | 11 | fail | 0.5569 | [0.4548, 0.8117] |
| chipseq-control | acf_1kb | adjusted | 16 | 11 | 11 | pass | 0.1197 | [0.1202, 0.2823] |
| chipseq-control | acf_10kb | adjusted | 16 | 10 | 11 | fail | 0.0958 | [0.0996, 0.2315] |
| chipseq-control | acf_100kb | adjusted | 16 | 10 | 11 | fail | 0.0524 | [0.0591, 0.1576] |
| chipseq-control | top1_share | adjusted | 16 | 14 | 11 | pass | 0.0414 | [0.0278, 0.0677] |
| chipseq-control | gc_slope | adjusted | 16 | 16 | 11 | pass | 1.4627 | [-4.1542, 6.3246] |
| chipseq-control | map_slope | adjusted | 16 | 9 | 11 | fail | -0.7670 | [-0.7821, -0.4510] |
| chipseq-control | w1_log1p_cpm_25bp | thinned | 14 | 8 | 9 | fail | 0.1012 | [n/a, 0.1376] |
| chipseq-control | w1_log1p_cpm_1kb | thinned | 14 | 10 | 9 | pass | 0.1074 | [n/a, 0.2589] |
| chipseq-control | pearson_log1p_cpm_1kb | depth_view | 16 | 9 | 11 | fail | 0.6484 | [0.6701, 0.7584] |
| chipseq-control | ks_cpm_25bp | thinned | 14 | 7 | 9 | report | 0.2178 | [n/a, 0.2552] |
| chipseq-control | ks_cpm_1kb | thinned | 14 | 9 | 9 | report | 0.0927 | [n/a, 0.1707] |
| chipseq-control | zero_frac | thinned | 14 | 12 | 9 | report | 0.2871 | [0.0436, 0.3814] |
| chipseq-control | q50_cpm | thinned | 14 | 12 | 9 | report | 0.6478 | [0.3998, 0.7846] |
| chipseq-control | q90_cpm | thinned | 14 | 13 | 9 | report | 1.6165 | [1.1705, 2.2760] |
| chipseq-control | q99_cpm | thinned | 14 | 12 | 9 | report | 2.7377 | [1.7844, 3.8156] |
| chipseq-control | q999_cpm | thinned | 14 | 12 | 9 | report | 3.7423 | [2.3857, 4.8040] |

| assay | syn peak log SD | real peak log SD | syn background log SD | real background log SD |
|---|---|---|---|---|
| ATAC-seq | 0.658 | 0.429 | 0.615 | 0.142 |
| DNase-seq | 0.562 | 0.324 | 0.788 | 0.208 |
| H2AFZ | 0.223 | 0.341 | 0.387 | 0.199 |
| H2AK5ac | 0.083 | 0.381 | 0.152 | 0.439 |
| H2AK9ac | n/a | n/a | n/a | n/a |
| H2BK12ac | 0.372 | 0.358 | 0.868 | 0.407 |
| H2BK15ac | 0.082 | 0.604 | 0.103 | 0.494 |
| H2BK5ac | 0.586 | 0.504 | 0.760 | 0.329 |
| H3K14ac | 0.254 | 0.236 | 0.469 | 0.279 |
| H3K23ac | 0.353 | 0.244 | 0.750 | 0.141 |
| H3K27ac | 0.708 | 0.556 | 0.574 | 0.557 |
| H3K27me3 | 0.521 | 0.451 | 0.735 | 0.430 |
| H3K36me3 | 0.574 | 0.471 | 0.750 | 0.505 |
| H3K4ac | 0.607 | 0.604 | 0.838 | 0.462 |
| H3K4me1 | 0.608 | 0.545 | 0.988 | 0.522 |
| H3K4me2 | 0.909 | 0.542 | 1.841 | 0.581 |
| H3K4me3 | 0.888 | 0.697 | 1.334 | 0.620 |
| H3K79me1 | 0.053 | 0.264 | 0.045 | 0.354 |
| H3K79me2 | 0.894 | 0.614 | 1.485 | 0.612 |
| H3K9me1 | n/a | n/a | n/a | n/a |
| H3K9me2 | n/a | n/a | n/a | n/a |
| H3K9me3 | 0.441 | 0.360 | 0.287 | 0.183 |
| H4K20me1 | n/a | n/a | n/a | n/a |
| H4K5ac | 0.668 | 0.734 | 0.584 | 0.643 |
| H4K8ac | 0.466 | 0.330 | 1.332 | 0.314 |
| H4K91ac | 0.602 | 0.548 | 1.009 | 0.404 |
| chipseq-control | 0.125 | 0.140 | 0.074 | 0.098 |

| cell (assay, run type, read length, lab, platform) | support | syn | gated share | checked by nearest settings |
|---|---|---|---|---|
| ATAC-seq, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | in | 1 | 1.000 | exact |
| DNase-seq, paired-ended, 76, John Stamatoyannopoulos, UW, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K36me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K4me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H3K4me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H2AFZ, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2AK5ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2AK9ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2BK120ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2BK12ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2BK15ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2BK20ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2BK5ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K14ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K18ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K23ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K23me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K4ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K56ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K79me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K79me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K9ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K9me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 0.000 | exact |
| H3K9me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3T11ph, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H4K12ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H4K20me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H4K5ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H4K8ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H4K91ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| chipseq-control, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | in | 3 | 1.000 | exact |
| ATAC-seq, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | in | 2 | 1.000 | exact |
| ATAC-seq, single-ended, 75.0, Joseph Costello, UCSF, NTR:0004974 | in | 1 | 1.000 | exact |
| ATAC-seq, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002001 | in | 1 | 1.000 | exact |
| ATAC-seq, single-ended, 100.0, Peggy Farnham, USC, OBI:0002000 | in | 1 | 1.000 | nearest settings |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0002001 | in | 1 | 1.000 | exact |
| DNase-seq, paired-ended, 76.0, John Stamatoyannopoulos, UW, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0000703,OBI:0002128 | in | 2 | 1.000 | exact |
| DNase-seq, single-ended, 76.0, John Stamatoyannopoulos, UW, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0002000 | in | 2 | 1.000 | exact |
| DNase-seq, paired-ended, 75.0, John Stamatoyannopoulos, UW, OBI:0000703 | extrapolation | 1 | 1.000 | nearest settings |
| H2AFZ, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H2AFZ, paired-ended, 101.0, Bradley Bernstein, Broad, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H2AK5ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H2AK5ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H2AK9ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 0.000 | exact |
| H2AK9ac, paired-ended, 101.0, Joseph Costello, UCSF, NTR:0004974 | extrapolation | 1 | 0.000 | exact |
| H2BK12ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H2BK12ac, paired-ended, 36.0, Bing Ren, UCSD, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H2BK12ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H2BK12ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H2BK15ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | nearest settings |
| H2BK15ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H2BK5ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | nearest settings |
| H2BK5ac, single-ended, 36.0, Michael Snyder, Stanford, OBI:0002001 | in | 1 | 1.000 | exact |
| H2BK5ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H2BK5ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H2BK5ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K14ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | nearest settings |
| H3K14ac, single-ended, 101.0, Peggy Farnham, USC, OBI:0002001 | extrapolation | 1 | 1.000 | nearest settings |
| H3K23ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K23ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 3 | 1.000 | exact |
| H3K27ac, paired-ended, 101.0, John Stamatoyannopoulos, UW, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27ac, single-ended, 101.0, Michael Snyder, Stanford, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27ac, single-ended, 30.0, Bing Ren, UCSD, OBI:0002001 | in | 2 | 1.000 | exact |
| H3K27ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K27ac, single-ended, 101.0, Bing Ren, UCSD, NTR:0004974 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27ac, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K27ac, single-ended, 50.0, Joseph Costello, UCSF, OBI:0002000 | in | 1 | 1.000 | exact |
| H3K27ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K27ac, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27ac, paired-ended, 150.0, Bing Ren, UCSD, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K27me3, paired-ended, 75.0, Michael Snyder, Stanford, OBI:0002001 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27me3, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H3K27me3, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 4 | 1.000 | nearest settings |
| H3K27me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 2 | 1.000 | exact |
| H3K27me3, single-ended, 76.0, Peggy Farnham, USC, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K27me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 3 | 1.000 | nearest settings |
| H3K27me3, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27me3, paired-ended, 75.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27me3, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K36me3, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K36me3, single-ended, 76.0, Joseph Costello, UCSF, OBI:0002049 | in | 1 | 1.000 | exact |
| H3K36me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K36me3, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
| H3K36me3, single-ended, 36.0, Bradley Bernstein, Broad, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K36me3, single-ended, 100.0, John Stamatoyannopoulos, UW, NTR:0004974 | extrapolation | 1 | 1.000 | nearest settings |
| H3K36me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 2 | 1.000 | exact |
| H3K36me3, paired-ended, 50.0, Bing Ren, UCSD, OBI:0002001 | extrapolation | 1 | 1.000 | nearest settings |
| H3K36me3, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K36me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K36me3, paired-ended, 50.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K36me3, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H3K36me3, paired-ended, 50.0, John Stamatoyannopoulos, UW, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K4ac, paired-ended, 76.0, Joseph Costello, UCSF, OBI:0002001 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | nearest settings |
| H3K4me1, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K4me1, single-ended, 101.0, Peggy Farnham, USC, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K4me1, paired-ended, 76.0, Joseph Costello, UCSF, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me1, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 3 | 1.000 | nearest settings |
| H3K4me1, single-ended, 75.0, Bing Ren, UCSD, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K4me1, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K4me1, paired-ended, 36.0, Bradley Bernstein, Broad, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me1, paired-ended, 150.0, Joseph Costello, UCSF, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 1 | 1.000 | exact |
| H3K4me1, single-ended, 150.0, Michael Snyder, Stanford, OBI:0000703 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me1, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H3K4me2, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 3 | 1.000 | exact |
| H3K4me2, paired-ended, 75.0, John Stamatoyannopoulos, UW, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me2, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K4me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 4 | 1.000 | exact |
| H3K4me3, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
| H3K4me3, single-ended, 50.0, Bing Ren, UCSD, OBI:0002049 | in | 1 | 1.000 | exact |
| H3K4me3, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H3K4me3, paired-ended, 50.0, Peggy Farnham, USC, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 2 | 1.000 | exact |
| H3K4me3, single-ended, 36.0, Peggy Farnham, USC, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K4me3, paired-ended, 100.0, Bing Ren, UCSD, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H3K79me1, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K79me1, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002049 | in | 1 | 1.000 | exact |
| H3K79me2, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K79me2, paired-ended, 76.0, Bing Ren, UCSD, OBI:0000703 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me1, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 0.000 | exact |
| H3K9me2, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 0.000 | exact |
| H3K9me2, single-ended, 150.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 0.000 | exact |
| H3K9me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 2 | 1.000 | exact |
| H3K9me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K9me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K9me3, paired-ended, 50.0, Joseph Costello, UCSF, OBI:0002001 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me3, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
| H3K9me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 2 | 1.000 | exact |
| H3K9me3, paired-ended, 101.0, Bradley Bernstein, Broad, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me3, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me3, paired-ended, 76.0, Michael Snyder, Stanford, NTR:0004974 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me3, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H4K20me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 1 | 0.000 | exact |
| H4K20me1, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 0.000 | exact |
| H4K5ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H4K5ac, single-ended, 76.0, Bing Ren, UCSD, OBI:0002002 | in | 1 | 1.000 | exact |
| H4K8ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | nearest settings |
| H4K8ac, single-ended, 150.0, John Stamatoyannopoulos, UW, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H4K91ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H4K91ac, single-ended, 150.0, Joseph Costello, UCSF, OBI:0002001 | extrapolation | 1 | 1.000 | nearest settings |
| chipseq-control, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 2 | 1.000 | exact |
| chipseq-control, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 2 | 1.000 | exact |
| chipseq-control, single-ended, 76.0, Joseph Costello, UCSF, OBI:0002049 | in | 1 | 1.000 | exact |
| chipseq-control, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 3 | 1.000 | exact |
| chipseq-control, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | in | 2 | 1.000 | exact |
| chipseq-control, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| chipseq-control, single-ended, 100.0, Bradley Bernstein, Broad, OBI:0002049 | in | 1 | 1.000 | exact |
| chipseq-control, paired-ended, 101.0, Bradley Bernstein, Broad, OBI:0000703 | extrapolation | 1 | 1.000 | nearest settings |

Effects: depth0.50 not testable, depth0.25 not testable, depth0.125 not testable, nodedup not testable, mapq0 not testable, readlen fail, runtype not testable.
Gate detail: failing assays ['DNase-seq', 'H3K27me3', 'H3K36me3', 'H3K4me1', 'H3K4me3', 'H3K9me3', 'chipseq-control']; missing high-weight ['DNase-seq']; short cells 3; failed components ['readlen']; untested components ['depth', 'dedup', 'mapq']; unwired none.
Nearest settings (D27): 0.443 of tracks gated against real tracks at the nearest settings (64 cells; relaxed axes {'depth': 11, 'read length': 49, 'run type': 57}).

Ungated share: 0.045 (86 extrapolation cells)
Calibration: too strict (qc2 too strict, count model calibrated, effects calibrated)
Assays passing: 1 of 8 high-weight; 6 of 27 all
Gate: uncalibrated
