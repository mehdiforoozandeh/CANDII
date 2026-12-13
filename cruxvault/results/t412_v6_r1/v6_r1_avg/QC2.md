# QC v2 (set-level rule)

Synthetic `/project/compbio-lab/mfa76/t412/synth/v6_r1_avg/tables/synth` against real `/project/compbio-lab/mfa76/t412/data/tables/eic_v1_3_2_c3` (uniform layer, fold of 15 experiments excluded), chromosomes chr21, seed 0, calibration `/project/compbio-lab/mfa76/t412/code_v6_C22/tools/t412/fits/qc2_calibration.json` (alpha 0.1). Per assay, the set of synthetic tracks is compared with the set of real training tracks, both thinned to the set depth; a statistic fails when its min-p adjusted p <= alpha.

| assay | high-weight | syn | gated | real | set log2 depth | validity | marginals | correlation | count model | pass |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | no | 4 | 4 | 3 | 25.25 | pass | not run | not run | fail | fail |
| DNase-seq | yes | 20 | 20 | 16 | 23.75 | pass | fail | fail | pass | fail |
| H2AFZ | no | 6 | 6 | 5 | 23.00 | pass | pass | pass | fail | fail |
| H2AK5ac | no | 4 | 4 | 4 | 22.50 | pass | pass | pass | fail | fail |
| H2AK9ac | no | 4 | 4 | 1 | 24.25 | pass | not run | not run | fail | fail |
| H2BK12ac | no | 6 | 6 | 4 | 23.00 | pass | fail | pass | fail | fail |
| H2BK15ac | no | 8 | 8 | 2 | 23.75 | pass | not run | not run | fail | fail |
| H2BK20ac | no | 6 | 6 | 2 | 22.75 | pass | not run | not run | fail | fail |
| H3K14ac | no | 2 | 2 | 4 | 24.75 | pass | not run | not run | fail | fail |
| H3K23ac | no | 2 | 2 | 3 | 23.75 | pass | not run | not run | fail | fail |
| H3K23me2 | no | 6 | 6 | 2 | 24.25 | pass | not run | not run | fail | fail |
| H3K27ac | yes | 36 | 36 | 17 | 22.50 | pass | fail | pass | fail | fail |
| H3K27me3 | yes | 36 | 36 | 10 | 22.00 | pass | fail | pass | fail | fail |
| H3K36me3 | yes | 36 | 36 | 15 | 22.25 | pass | fail | pass | fail | fail |
| H3K4ac | no | 6 | 6 | 5 | 22.50 | pass | pass | pass | pass | pass |
| H3K4me1 | yes | 36 | 36 | 13 | 22.75 | pass | fail | pass | fail | fail |
| H3K4me2 | no | 6 | 6 | 6 | 22.75 | pass | pass | pass | fail | fail |
| H3K4me3 | yes | 36 | 36 | 23 | 22.75 | pass | fail | fail | fail | fail |
| H3K56ac | no | 2 | 2 | 3 | 23.75 | pass | not run | not run | fail | fail |
| H3K79me1 | no | 2 | 2 | 4 | 24.25 | pass | not run | not run | fail | fail |
| H3K79me2 | no | 4 | 4 | 5 | 24.25 | pass | pass | pass | fail | fail |
| H3K9me1 | no | 8 | 8 | 2 | 24.00 | pass | not run | not run | fail | fail |
| H3K9me3 | yes | 36 | 36 | 13 | 22.50 | pass | fail | pass | fail | fail |
| H3T11ph | no | 6 | 6 | 1 | 23.50 | pass | not run | not run | fail | fail |
| H4K12ac | no | 6 | 6 | 1 | 24.50 | pass | not run | not run | fail | fail |
| H4K20me1 | no | 4 | 4 | 2 | 24.25 | pass | not run | not run | fail | fail |
| H4K5ac | no | 4 | 4 | 3 | 23.25 | pass | not run | not run | fail | fail |
| H4K8ac | no | 8 | 8 | 4 | 23.50 | pass | pass | fail | fail | fail |
| H4K91ac | no | 8 | 8 | 4 | 24.00 | pass | pass | pass | fail | fail |
| chipseq-control | yes | 36 | 36 | 35 | 23.00 | pass | fail | fail | fail | fail |

| assay | statistic | n syn | n real | syn median | real median | real 5-95 % | set distance | p | adjusted p | status |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | acf_25bp | 4 | 3 | 0.7895 | 0.6965 | [0.6729, 0.7018] | n/a | n/a | n/a | not run |
| ATAC-seq | acf_100bp | 4 | 3 | 0.4286 | 0.5433 | [0.4969, 0.5933] | n/a | n/a | n/a | not run |
| ATAC-seq | acf_1kb | 4 | 3 | 0.1114 | 0.2640 | [0.1844, 0.2964] | n/a | n/a | n/a | not run |
| ATAC-seq | acf_10kb | 4 | 3 | 0.0648 | 0.1336 | [0.0908, 0.1433] | n/a | n/a | n/a | not run |
| ATAC-seq | acf_100kb | 4 | 3 | 0.0396 | 0.0925 | [0.0486, 0.1026] | n/a | n/a | n/a | not run |
| ATAC-seq | top1_share | 4 | 3 | 0.0667 | 0.1113 | [0.0694, 0.1895] | n/a | n/a | n/a | not run |
| ATAC-seq | gc_slope | 4 | 3 | 2.8630 | 4.2299 | [3.1928, 4.9812] | n/a | n/a | n/a | not run |
| ATAC-seq | map_slope | 4 | 3 | -0.3903 | 0.0169 | [-0.0533, 0.0673] | n/a | n/a | n/a | not run |
| ATAC-seq | w1_log1p_cpm_25bp | 4 | 3 | 0.0670 | 0.0659 | [0.0489, 0.0684] | n/a | n/a | n/a | not run |
| ATAC-seq | w1_log1p_cpm_1kb | 4 | 3 | 0.1840 | 0.1808 | [0.1319, 0.1941] | n/a | n/a | n/a | not run |
| ATAC-seq | pearson_log1p_cpm_1kb | 4 | 3 | 0.6196 | 0.7747 | [0.7605, 0.7877] | n/a | n/a | n/a | not run |
| ATAC-seq | zero_frac | 4 | 3 | 0.3177 | 0.2545 | [0.2274, 0.2899] | n/a | n/a | n/a | report |
| ATAC-seq | q50_cpm | 4 | 3 | 0.3713 | 0.3541 | [0.3514, 0.6601] | n/a | n/a | n/a | report |
| ATAC-seq | q90_cpm | 4 | 3 | 1.8543 | 1.4164 | [1.4055, 1.7034] | n/a | n/a | n/a | report |
| ATAC-seq | q99_cpm | 4 | 3 | 3.3416 | 4.2493 | [3.2360, 5.4804] | n/a | n/a | n/a | report |
| ATAC-seq | q999_cpm | 4 | 3 | 6.8966 | 14.1644 | [7.6634, 26.3780] | n/a | n/a | n/a | report |
| DNase-seq | acf_25bp | 20 | 16 | 0.7511 | 0.5423 | [0.3604, 0.6696] | 0.2377 | 0.000 | 0.003 | fail |
| DNase-seq | acf_100bp | 20 | 16 | 0.5438 | 0.4457 | [0.3000, 0.5571] | 0.1756 | 0.002 | 0.013 | fail |
| DNase-seq | acf_1kb | 20 | 16 | 0.2639 | 0.1487 | [0.0935, 0.2860] | 0.1112 | 0.003 | 0.020 | fail |
| DNase-seq | acf_10kb | 20 | 16 | 0.1485 | 0.0654 | [0.0410, 0.1671] | 0.0570 | 0.004 | 0.023 | fail |
| DNase-seq | acf_100kb | 20 | 16 | 0.1165 | 0.0420 | [0.0240, 0.1140] | 0.0551 | 0.001 | 0.004 | fail |
| DNase-seq | top1_share | 20 | 16 | 0.2025 | 0.2090 | [0.1103, 0.3245] | 0.0171 | 0.890 | 1.000 | pass |
| DNase-seq | gc_slope | 20 | 16 | 9.3820 | 3.7725 | [1.0406, 5.9018] | 5.7626 | 0.000 | 0.003 | fail |
| DNase-seq | map_slope | 20 | 16 | -0.6885 | -0.7164 | [-0.8855, -0.5590] | 0.0650 | 0.118 | 0.407 | pass |
| DNase-seq | w1_log1p_cpm_25bp | 20 | 16 | 0.0865 | 0.0651 | [0.0410, 0.1138] | 0.0374 | 0.002 | 0.011 | fail |
| DNase-seq | w1_log1p_cpm_1kb | 20 | 16 | 0.3977 | 0.2206 | [0.1619, 0.3167] | 0.4380 | 0.001 | 0.004 | fail |
| DNase-seq | pearson_log1p_cpm_1kb | 20 | 16 | 0.5744 | 0.6352 | [0.5727, 0.6963] | 0.0790 | 0.001 | 0.004 | fail |
| DNase-seq | zero_frac | 20 | 16 | 0.6637 | 0.5963 | [0.5518, 0.6955] | n/a | n/a | n/a | report |
| DNase-seq | q50_cpm | 20 | 16 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| DNase-seq | q90_cpm | 20 | 16 | 1.9105 | 1.9930 | [1.2217, 2.0777] | n/a | n/a | n/a | report |
| DNase-seq | q99_cpm | 20 | 16 | 7.0332 | 6.5006 | [5.0530, 8.9725] | n/a | n/a | n/a | report |
| DNase-seq | q999_cpm | 20 | 16 | 28.9485 | 29.8204 | [12.8887, 50.9833] | n/a | n/a | n/a | report |
| H2AFZ | acf_25bp | 6 | 5 | 0.7123 | 0.4108 | [0.3373, 0.6047] | 0.2321 | 0.028 | 0.167 | pass |
| H2AFZ | acf_100bp | 6 | 5 | 0.4687 | 0.3624 | [0.2219, 0.4511] | 0.1259 | 0.292 | 0.913 | pass |
| H2AFZ | acf_1kb | 6 | 5 | 0.1612 | 0.1677 | [0.0741, 0.2528] | 0.0371 | 0.918 | 1.000 | pass |
| H2AFZ | acf_10kb | 6 | 5 | 0.0692 | 0.0866 | [0.0439, 0.1596] | 0.0293 | 0.472 | 0.998 | pass |
| H2AFZ | acf_100kb | 6 | 5 | 0.0501 | 0.0510 | [0.0274, 0.1098] | 0.0219 | 0.431 | 0.994 | pass |
| H2AFZ | top1_share | 6 | 5 | 0.2196 | 0.1484 | [0.1037, 0.1868] | 0.0581 | 0.095 | 0.465 | pass |
| H2AFZ | gc_slope | 6 | 5 | 10.0099 | 3.1163 | [0.6070, 16.6411] | 6.0891 | 0.089 | 0.442 | pass |
| H2AFZ | map_slope | 6 | 5 | -0.6739 | -0.8672 | [-0.9724, -0.6746] | 0.1933 | 0.039 | 0.208 | pass |
| H2AFZ | w1_log1p_cpm_25bp | 6 | 5 | 0.1016 | 0.0953 | [0.0752, 0.1605] | 0.0170 | 0.885 | 1.000 | pass |
| H2AFZ | w1_log1p_cpm_1kb | 6 | 5 | 0.6804 | 0.2915 | [0.2406, 0.5882] | 0.2169 | 0.143 | 0.630 | pass |
| H2AFZ | pearson_log1p_cpm_1kb | 6 | 5 | 0.4707 | 0.5495 | [0.3580, 0.5715] | 0.0668 | 0.045 | 0.249 | pass |
| H2AFZ | zero_frac | 6 | 5 | 0.7576 | 0.7167 | [0.5896, 0.7633] | n/a | n/a | n/a | report |
| H2AFZ | q50_cpm | 6 | 5 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H2AFZ | q90_cpm | 6 | 5 | 2.3795 | 1.8960 | [1.4835, 2.0471] | n/a | n/a | n/a | report |
| H2AFZ | q99_cpm | 6 | 5 | 9.2157 | 6.1946 | [5.2451, 8.6592] | n/a | n/a | n/a | report |
| H2AFZ | q999_cpm | 6 | 5 | 27.0746 | 16.1629 | [10.2539, 21.3240] | n/a | n/a | n/a | report |
| H2AK5ac | acf_25bp | 4 | 4 | 0.8216 | 0.3930 | [0.2801, 0.5314] | 0.4342 | 0.029 | 0.157 | pass |
| H2AK5ac | acf_100bp | 4 | 4 | 0.7229 | 0.3300 | [0.2262, 0.4057] | 0.4030 | 0.029 | 0.157 | pass |
| H2AK5ac | acf_1kb | 4 | 4 | 0.4204 | 0.1836 | [0.1372, 0.2945] | 0.2158 | 0.029 | 0.157 | pass |
| H2AK5ac | acf_10kb | 4 | 4 | 0.2798 | 0.1362 | [0.1070, 0.2129] | 0.1354 | 0.029 | 0.157 | pass |
| H2AK5ac | acf_100kb | 4 | 4 | 0.2103 | 0.1004 | [0.0733, 0.1396] | 0.1154 | 0.029 | 0.157 | pass |
| H2AK5ac | top1_share | 4 | 4 | 0.1964 | 0.1428 | [0.1002, 0.2151] | 0.0513 | 0.171 | 0.629 | pass |
| H2AK5ac | gc_slope | 4 | 4 | 20.4273 | 11.4050 | [9.2529, 18.7290] | 7.1828 | 0.086 | 0.371 | pass |
| H2AK5ac | map_slope | 4 | 4 | -0.6367 | -0.8330 | [-1.1233, -0.6129] | 0.2339 | 0.200 | 0.714 | pass |
| H2AK5ac | w1_log1p_cpm_25bp | 4 | 4 | 0.0980 | 0.0715 | [0.0640, 0.1589] | 0.0232 | 0.386 | 0.943 | pass |
| H2AK5ac | w1_log1p_cpm_1kb | 4 | 4 | 0.6913 | 0.4245 | [0.3664, 0.8445] | 0.2133 | 0.471 | 0.986 | pass |
| H2AK5ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.7103 | 0.7236 | [0.6235, 0.7325] | 0.0305 | 0.643 | 1.000 | pass |
| H2AK5ac | zero_frac | 4 | 4 | 0.7439 | 0.8106 | [0.7050, 0.8451] | n/a | n/a | n/a | report |
| H2AK5ac | q50_cpm | 4 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H2AK5ac | q90_cpm | 4 | 4 | 2.2423 | 2.9055 | [2.7337, 3.1014] | n/a | n/a | n/a | report |
| H2AK5ac | q99_cpm | 4 | 4 | 9.6384 | 8.4156 | [5.2147, 11.1823] | n/a | n/a | n/a | report |
| H2AK5ac | q999_cpm | 4 | 4 | 20.9751 | 13.9244 | [8.4075, 22.1819] | n/a | n/a | n/a | report |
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
| H2BK12ac | acf_25bp | 6 | 4 | 0.7884 | 0.4965 | [0.4016, 0.5861] | 0.3036 | 0.019 | 0.090 | fail |
| H2BK12ac | acf_100bp | 6 | 4 | 0.6415 | 0.3780 | [0.2559, 0.4122] | 0.3010 | 0.010 | 0.048 | fail |
| H2BK12ac | acf_1kb | 6 | 4 | 0.3326 | 0.1929 | [0.1159, 0.2445] | 0.1572 | 0.014 | 0.071 | fail |
| H2BK12ac | acf_10kb | 6 | 4 | 0.2202 | 0.1309 | [0.0835, 0.1797] | 0.0959 | 0.014 | 0.071 | fail |
| H2BK12ac | acf_100kb | 6 | 4 | 0.1695 | 0.0879 | [0.0615, 0.1248] | 0.0825 | 0.005 | 0.029 | fail |
| H2BK12ac | top1_share | 6 | 4 | 0.2172 | 0.1289 | [0.0991, 0.1742] | 0.0916 | 0.019 | 0.090 | fail |
| H2BK12ac | gc_slope | 6 | 4 | 21.0706 | 16.3564 | [9.2808, 21.4625] | 5.1503 | 0.314 | 0.795 | pass |
| H2BK12ac | map_slope | 6 | 4 | -0.6354 | -0.7879 | [-0.7943, -0.7527] | 0.1609 | 0.005 | 0.029 | fail |
| H2BK12ac | w1_log1p_cpm_25bp | 6 | 4 | 0.0795 | 0.0810 | [0.0631, 0.1360] | 0.0142 | 0.781 | 1.000 | pass |
| H2BK12ac | w1_log1p_cpm_1kb | 6 | 4 | 0.6594 | 0.4989 | [0.4964, 0.5626] | 0.2115 | 0.329 | 0.805 | pass |
| H2BK12ac | pearson_log1p_cpm_1kb | 6 | 4 | 0.7289 | 0.7274 | [0.7045, 0.7358] | 0.0039 | 1.000 | 1.000 | pass |
| H2BK12ac | zero_frac | 6 | 4 | 0.7478 | 0.7608 | [0.6825, 0.7971] | n/a | n/a | n/a | report |
| H2BK12ac | q50_cpm | 6 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H2BK12ac | q90_cpm | 6 | 4 | 2.0300 | 2.1277 | [1.9963, 2.7765] | n/a | n/a | n/a | report |
| H2BK12ac | q99_cpm | 6 | 4 | 10.1524 | 7.0871 | [5.8391, 8.5727] | n/a | n/a | n/a | report |
| H2BK12ac | q999_cpm | 6 | 4 | 24.1516 | 13.1325 | [8.9149, 17.1455] | n/a | n/a | n/a | report |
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
| H3K14ac | acf_25bp | 2 | 4 | 0.8950 | 0.8474 | [0.8303, 0.9038] | n/a | n/a | n/a | not run |
| H3K14ac | acf_100bp | 2 | 4 | 0.6897 | 0.6339 | [0.6034, 0.6760] | n/a | n/a | n/a | not run |
| H3K14ac | acf_1kb | 2 | 4 | 0.3408 | 0.3356 | [0.2841, 0.4596] | n/a | n/a | n/a | not run |
| H3K14ac | acf_10kb | 2 | 4 | 0.2307 | 0.2384 | [0.1957, 0.3429] | n/a | n/a | n/a | not run |
| H3K14ac | acf_100kb | 2 | 4 | 0.1858 | 0.1866 | [0.1515, 0.2506] | n/a | n/a | n/a | not run |
| H3K14ac | top1_share | 2 | 4 | 0.2493 | 0.1257 | [0.0938, 0.1552] | n/a | n/a | n/a | not run |
| H3K14ac | gc_slope | 2 | 4 | 15.8526 | 15.9545 | [7.8515, 22.1685] | n/a | n/a | n/a | not run |
| H3K14ac | map_slope | 2 | 4 | -0.4884 | -0.8602 | [-0.9854, -0.7881] | n/a | n/a | n/a | not run |
| H3K14ac | w1_log1p_cpm_25bp | 2 | 4 | 0.1044 | 0.0554 | [0.0460, 0.0931] | n/a | n/a | n/a | not run |
| H3K14ac | w1_log1p_cpm_1kb | 2 | 4 | 0.3803 | 0.2187 | [0.1900, 0.3258] | n/a | n/a | n/a | not run |
| H3K14ac | pearson_log1p_cpm_1kb | 2 | 4 | 0.6920 | 0.7789 | [0.6128, 0.8083] | n/a | n/a | n/a | not run |
| H3K14ac | zero_frac | 2 | 4 | 0.6888 | 0.5820 | [0.4863, 0.5989] | n/a | n/a | n/a | report |
| H3K14ac | q50_cpm | 2 | 4 | 0.0000 | 0.0000 | [0.0000, 0.4689] | n/a | n/a | n/a | report |
| H3K14ac | q90_cpm | 2 | 4 | 2.0151 | 2.1871 | [1.9849, 2.4306] | n/a | n/a | n/a | report |
| H3K14ac | q99_cpm | 2 | 4 | 9.9442 | 6.3393 | [4.6772, 7.6143] | n/a | n/a | n/a | report |
| H3K14ac | q999_cpm | 2 | 4 | 31.7425 | 13.1450 | [9.6380, 16.6601] | n/a | n/a | n/a | report |
| H3K23ac | acf_25bp | 2 | 3 | 0.8268 | 0.6589 | [0.6518, 0.7144] | n/a | n/a | n/a | not run |
| H3K23ac | acf_100bp | 2 | 3 | 0.6422 | 0.5016 | [0.4206, 0.5229] | n/a | n/a | n/a | not run |
| H3K23ac | acf_1kb | 2 | 3 | 0.3219 | 0.2471 | [0.2038, 0.3402] | n/a | n/a | n/a | not run |
| H3K23ac | acf_10kb | 2 | 3 | 0.2175 | 0.1865 | [0.1557, 0.2540] | n/a | n/a | n/a | not run |
| H3K23ac | acf_100kb | 2 | 3 | 0.1772 | 0.1542 | [0.1263, 0.1872] | n/a | n/a | n/a | not run |
| H3K23ac | top1_share | 2 | 3 | 0.2091 | 0.1081 | [0.0854, 0.1523] | n/a | n/a | n/a | not run |
| H3K23ac | gc_slope | 2 | 3 | 17.1078 | 15.2051 | [7.3089, 20.0881] | n/a | n/a | n/a | not run |
| H3K23ac | map_slope | 2 | 3 | -0.6529 | -0.8830 | [-1.1866, -0.5898] | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_25bp | 2 | 3 | 0.0690 | 0.0745 | [0.0744, 0.1208] | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_1kb | 2 | 3 | 0.4466 | 0.3383 | [0.2495, 0.3629] | n/a | n/a | n/a | not run |
| H3K23ac | pearson_log1p_cpm_1kb | 2 | 3 | 0.7567 | 0.6831 | [0.5502, 0.6993] | n/a | n/a | n/a | not run |
| H3K23ac | zero_frac | 2 | 3 | 0.7204 | 0.7028 | [0.5945, 0.7057] | n/a | n/a | n/a | report |
| H3K23ac | q50_cpm | 2 | 3 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K23ac | q90_cpm | 2 | 3 | 2.0187 | 2.5785 | [2.5721, 2.7187] | n/a | n/a | n/a | report |
| H3K23ac | q99_cpm | 2 | 3 | 9.2891 | 6.8356 | [5.3120, 7.6456] | n/a | n/a | n/a | report |
| H3K23ac | q999_cpm | 2 | 3 | 23.8301 | 9.5698 | [7.8997, 16.0414] | n/a | n/a | n/a | report |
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
| H3K27ac | acf_25bp | 36 | 17 | 0.5090 | 0.3721 | [0.1911, 0.6416] | 0.1378 | 0.015 | 0.087 | fail |
| H3K27ac | acf_100bp | 36 | 17 | 0.3565 | 0.3040 | [0.1646, 0.6021] | 0.0750 | 0.333 | 0.899 | pass |
| H3K27ac | acf_1kb | 36 | 17 | 0.1568 | 0.1391 | [0.0755, 0.4216] | 0.0446 | 0.519 | 0.984 | pass |
| H3K27ac | acf_10kb | 36 | 17 | 0.0679 | 0.0691 | [0.0374, 0.1642] | 0.0154 | 0.632 | 0.998 | pass |
| H3K27ac | acf_100kb | 36 | 17 | 0.0481 | 0.0485 | [0.0195, 0.0833] | 0.0136 | 0.338 | 0.904 | pass |
| H3K27ac | top1_share | 36 | 17 | 0.2075 | 0.1920 | [0.0923, 0.4931] | 0.0348 | 0.523 | 0.985 | pass |
| H3K27ac | gc_slope | 36 | 17 | 7.0138 | 5.4064 | [0.1553, 10.3434] | 2.3110 | 0.017 | 0.100 | pass |
| H3K27ac | map_slope | 36 | 17 | -0.6336 | -0.6929 | [-0.9479, -0.5193] | 0.0708 | 0.048 | 0.249 | pass |
| H3K27ac | w1_log1p_cpm_25bp | 36 | 17 | 0.1100 | 0.1264 | [0.0982, 0.1716] | 0.0141 | 0.264 | 0.821 | pass |
| H3K27ac | w1_log1p_cpm_1kb | 36 | 17 | 0.3847 | 0.4056 | [0.2948, 1.0774] | 0.1060 | 0.421 | 0.954 | pass |
| H3K27ac | pearson_log1p_cpm_1kb | 36 | 17 | 0.4585 | 0.4669 | [0.3794, 0.5335] | 0.0128 | 0.854 | 1.000 | pass |
| H3K27ac | zero_frac | 36 | 17 | 0.7940 | 0.7464 | [0.6423, 0.8728] | n/a | n/a | n/a | report |
| H3K27ac | q50_cpm | 36 | 17 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K27ac | q90_cpm | 36 | 17 | 2.1290 | 1.8343 | [1.4315, 2.9341] | n/a | n/a | n/a | report |
| H3K27ac | q99_cpm | 36 | 17 | 7.8820 | 7.3357 | [4.2831, 11.8951] | n/a | n/a | n/a | report |
| H3K27ac | q999_cpm | 36 | 17 | 24.0387 | 24.7453 | [9.7065, 70.3605] | n/a | n/a | n/a | report |
| H3K27me3 | acf_25bp | 36 | 10 | 0.4145 | 0.2084 | [0.1374, 0.4849] | 0.1872 | 0.005 | 0.033 | fail |
| H3K27me3 | acf_100bp | 36 | 10 | 0.3016 | 0.1505 | [0.0816, 0.4290] | 0.1223 | 0.052 | 0.275 | pass |
| H3K27me3 | acf_1kb | 36 | 10 | 0.0946 | 0.0822 | [0.0336, 0.2965] | 0.0331 | 0.891 | 1.000 | pass |
| H3K27me3 | acf_10kb | 36 | 10 | 0.0685 | 0.0578 | [0.0241, 0.2190] | 0.0200 | 0.955 | 1.000 | pass |
| H3K27me3 | acf_100kb | 36 | 10 | 0.0460 | 0.0334 | [0.0119, 0.1356] | 0.0119 | 0.960 | 1.000 | pass |
| H3K27me3 | top1_share | 36 | 10 | 0.1517 | 0.1407 | [0.0934, 0.2138] | 0.0133 | 0.724 | 1.000 | pass |
| H3K27me3 | gc_slope | 36 | 10 | 7.3935 | 7.6347 | [1.0639, 12.1942] | 1.4737 | 0.509 | 0.988 | pass |
| H3K27me3 | map_slope | 36 | 10 | -0.6230 | -0.7605 | [-1.0946, -0.5457] | 0.1446 | 0.004 | 0.027 | fail |
| H3K27me3 | w1_log1p_cpm_25bp | 36 | 10 | 0.0796 | 0.0635 | [0.0397, 0.1736] | 0.0221 | 0.095 | 0.435 | pass |
| H3K27me3 | w1_log1p_cpm_1kb | 36 | 10 | 0.3678 | 0.1782 | [0.1470, 0.8570] | 0.1341 | 0.237 | 0.778 | pass |
| H3K27me3 | pearson_log1p_cpm_1kb | 36 | 10 | 0.5035 | 0.5191 | [0.4352, 0.5895] | 0.0265 | 0.624 | 1.000 | pass |
| H3K27me3 | zero_frac | 36 | 10 | 0.8140 | 0.8382 | [0.7293, 0.8673] | n/a | n/a | n/a | report |
| H3K27me3 | q50_cpm | 36 | 10 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K27me3 | q90_cpm | 36 | 10 | 2.7551 | 3.6002 | [2.1029, 4.8641] | n/a | n/a | n/a | report |
| H3K27me3 | q99_cpm | 36 | 10 | 8.0612 | 7.4504 | [5.1510, 10.7081] | n/a | n/a | n/a | report |
| H3K27me3 | q999_cpm | 36 | 10 | 14.6453 | 13.8348 | [8.1514, 25.2858] | n/a | n/a | n/a | report |
| H3K36me3 | acf_25bp | 36 | 15 | 0.5415 | 0.3602 | [0.1599, 0.5432] | 0.1975 | 0.002 | 0.013 | fail |
| H3K36me3 | acf_100bp | 36 | 15 | 0.3667 | 0.2576 | [0.1271, 0.4839] | 0.1672 | 0.013 | 0.072 | fail |
| H3K36me3 | acf_1kb | 36 | 15 | 0.2266 | 0.1577 | [0.0593, 0.3925] | 0.0988 | 0.150 | 0.606 | pass |
| H3K36me3 | acf_10kb | 36 | 15 | 0.1678 | 0.1201 | [0.0446, 0.3005] | 0.0652 | 0.211 | 0.745 | pass |
| H3K36me3 | acf_100kb | 36 | 15 | 0.0796 | 0.0640 | [0.0233, 0.1346] | 0.0339 | 0.122 | 0.519 | pass |
| H3K36me3 | top1_share | 36 | 15 | 0.1620 | 0.1458 | [0.0871, 0.2212] | 0.0184 | 0.338 | 0.907 | pass |
| H3K36me3 | gc_slope | 36 | 15 | 6.5550 | 6.8795 | [-0.6294, 10.5935] | 1.2267 | 0.411 | 0.956 | pass |
| H3K36me3 | map_slope | 36 | 15 | -0.6569 | -0.7520 | [-1.0024, -0.6229] | 0.1168 | 0.001 | 0.010 | fail |
| H3K36me3 | w1_log1p_cpm_25bp | 36 | 15 | 0.0904 | 0.0819 | [0.0637, 0.1797] | 0.0083 | 0.717 | 1.000 | pass |
| H3K36me3 | w1_log1p_cpm_1kb | 36 | 15 | 0.4585 | 0.3350 | [0.2605, 0.7367] | 0.2390 | 0.023 | 0.127 | pass |
| H3K36me3 | pearson_log1p_cpm_1kb | 36 | 15 | 0.5219 | 0.5367 | [0.4214, 0.5869] | 0.0247 | 0.723 | 1.000 | pass |
| H3K36me3 | zero_frac | 36 | 15 | 0.7869 | 0.8090 | [0.6915, 0.8640] | n/a | n/a | n/a | report |
| H3K36me3 | q50_cpm | 36 | 15 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K36me3 | q90_cpm | 36 | 15 | 2.4542 | 2.6938 | [1.8408, 4.0915] | n/a | n/a | n/a | report |
| H3K36me3 | q99_cpm | 36 | 15 | 8.3104 | 8.1201 | [5.2796, 11.4156] | n/a | n/a | n/a | report |
| H3K36me3 | q999_cpm | 36 | 15 | 15.5319 | 14.5266 | [8.7012, 21.8126] | n/a | n/a | n/a | report |
| H3K4ac | acf_25bp | 6 | 5 | 0.6608 | 0.4273 | [0.2802, 0.5496] | 0.2217 | 0.110 | 0.517 | pass |
| H3K4ac | acf_100bp | 6 | 5 | 0.5404 | 0.3110 | [0.2170, 0.4482] | 0.1920 | 0.154 | 0.649 | pass |
| H3K4ac | acf_1kb | 6 | 5 | 0.2413 | 0.1469 | [0.0905, 0.3280] | 0.0750 | 0.632 | 1.000 | pass |
| H3K4ac | acf_10kb | 6 | 5 | 0.1575 | 0.1100 | [0.0667, 0.2032] | 0.0441 | 0.699 | 1.000 | pass |
| H3K4ac | acf_100kb | 6 | 5 | 0.1253 | 0.0802 | [0.0516, 0.1216] | 0.0467 | 0.294 | 0.909 | pass |
| H3K4ac | top1_share | 6 | 5 | 0.1907 | 0.1384 | [0.0870, 0.2463] | 0.0497 | 0.184 | 0.740 | pass |
| H3K4ac | gc_slope | 6 | 5 | 13.9162 | 10.6614 | [8.2564, 17.2366] | 1.9913 | 0.851 | 1.000 | pass |
| H3K4ac | map_slope | 6 | 5 | -0.6203 | -0.7709 | [-1.0839, -0.6726] | 0.2079 | 0.037 | 0.203 | pass |
| H3K4ac | w1_log1p_cpm_25bp | 6 | 5 | 0.0902 | 0.1244 | [0.0873, 0.1904] | 0.0335 | 0.392 | 0.974 | pass |
| H3K4ac | w1_log1p_cpm_1kb | 6 | 5 | 0.5367 | 0.4401 | [0.3905, 0.8933] | 0.1542 | 0.524 | 1.000 | pass |
| H3K4ac | pearson_log1p_cpm_1kb | 6 | 5 | 0.6589 | 0.7154 | [0.5408, 0.7230] | 0.0617 | 0.236 | 0.823 | pass |
| H3K4ac | zero_frac | 6 | 5 | 0.7994 | 0.8023 | [0.6586, 0.8499] | n/a | n/a | n/a | report |
| H3K4ac | q50_cpm | 6 | 5 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4ac | q90_cpm | 6 | 5 | 2.8317 | 2.6964 | [2.3564, 2.8110] | n/a | n/a | n/a | report |
| H3K4ac | q99_cpm | 6 | 5 | 8.8312 | 8.0851 | [5.6773, 10.6830] | n/a | n/a | n/a | report |
| H3K4ac | q999_cpm | 6 | 5 | 21.3491 | 13.4751 | [8.2887, 28.1164] | n/a | n/a | n/a | report |
| H3K4me1 | acf_25bp | 36 | 13 | 0.6222 | 0.4807 | [0.1777, 0.6709] | 0.1479 | 0.022 | 0.123 | pass |
| H3K4me1 | acf_100bp | 36 | 13 | 0.4590 | 0.3455 | [0.1470, 0.6242] | 0.1033 | 0.214 | 0.721 | pass |
| H3K4me1 | acf_1kb | 36 | 13 | 0.2340 | 0.1974 | [0.0695, 0.4307] | 0.0598 | 0.431 | 0.953 | pass |
| H3K4me1 | acf_10kb | 36 | 13 | 0.1350 | 0.1009 | [0.0430, 0.2309] | 0.0315 | 0.347 | 0.904 | pass |
| H3K4me1 | acf_100kb | 36 | 13 | 0.0958 | 0.0617 | [0.0183, 0.1558] | 0.0299 | 0.135 | 0.544 | pass |
| H3K4me1 | top1_share | 36 | 13 | 0.1535 | 0.1581 | [0.0677, 0.3260] | 0.0365 | 0.061 | 0.294 | pass |
| H3K4me1 | gc_slope | 36 | 13 | 7.4232 | 4.9162 | [-1.0913, 12.5298] | 2.1031 | 0.072 | 0.336 | pass |
| H3K4me1 | map_slope | 36 | 13 | -0.6333 | -0.7626 | [-0.9797, -0.4951] | 0.1421 | 0.001 | 0.007 | fail |
| H3K4me1 | w1_log1p_cpm_25bp | 36 | 13 | 0.0868 | 0.0926 | [0.0707, 0.2163] | 0.0201 | 0.141 | 0.557 | pass |
| H3K4me1 | w1_log1p_cpm_1kb | 36 | 13 | 0.5564 | 0.4530 | [0.3816, 0.8062] | 0.1215 | 0.227 | 0.742 | pass |
| H3K4me1 | pearson_log1p_cpm_1kb | 36 | 13 | 0.5169 | 0.4499 | [0.4024, 0.5086] | 0.0535 | 0.047 | 0.237 | pass |
| H3K4me1 | zero_frac | 36 | 13 | 0.7592 | 0.7747 | [0.5997, 0.8206] | n/a | n/a | n/a | report |
| H3K4me1 | q50_cpm | 36 | 13 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me1 | q90_cpm | 36 | 13 | 2.2545 | 2.0726 | [1.3587, 2.6793] | n/a | n/a | n/a | report |
| H3K4me1 | q99_cpm | 36 | 13 | 7.7516 | 7.6284 | [4.0207, 14.1034] | n/a | n/a | n/a | report |
| H3K4me1 | q999_cpm | 36 | 13 | 15.0881 | 15.2568 | [6.1618, 37.4806] | n/a | n/a | n/a | report |
| H3K4me2 | acf_25bp | 6 | 6 | 0.5921 | 0.6941 | [0.3666, 0.7570] | 0.0840 | 0.619 | 0.997 | pass |
| H3K4me2 | acf_100bp | 6 | 6 | 0.4623 | 0.5979 | [0.2792, 0.7264] | 0.1114 | 0.429 | 0.982 | pass |
| H3K4me2 | acf_1kb | 6 | 6 | 0.1962 | 0.3458 | [0.1415, 0.4670] | 0.1563 | 0.035 | 0.231 | pass |
| H3K4me2 | acf_10kb | 6 | 6 | 0.0668 | 0.1077 | [0.0540, 0.1274] | 0.0336 | 0.052 | 0.315 | pass |
| H3K4me2 | acf_100kb | 6 | 6 | 0.0527 | 0.0621 | [0.0340, 0.0787] | 0.0071 | 0.896 | 1.000 | pass |
| H3K4me2 | top1_share | 6 | 6 | 0.2594 | 0.3727 | [0.2010, 0.4971] | 0.1361 | 0.041 | 0.263 | pass |
| H3K4me2 | gc_slope | 6 | 6 | 8.6435 | 7.5766 | [4.7681, 8.0337] | 1.2306 | 0.338 | 0.936 | pass |
| H3K4me2 | map_slope | 6 | 6 | -0.6310 | -0.7186 | [-1.0921, -0.4556] | 0.1367 | 0.437 | 0.984 | pass |
| H3K4me2 | w1_log1p_cpm_25bp | 6 | 6 | 0.1013 | 0.0921 | [0.0692, 0.1275] | 0.0158 | 0.413 | 0.977 | pass |
| H3K4me2 | w1_log1p_cpm_1kb | 6 | 6 | 0.5668 | 0.4258 | [0.3291, 0.7573] | 0.1163 | 0.453 | 0.988 | pass |
| H3K4me2 | pearson_log1p_cpm_1kb | 6 | 6 | 0.4245 | 0.4359 | [0.4203, 0.4561] | 0.0210 | 0.781 | 1.000 | pass |
| H3K4me2 | zero_frac | 6 | 6 | 0.7612 | 0.8010 | [0.7137, 0.8728] | n/a | n/a | n/a | report |
| H3K4me2 | q50_cpm | 6 | 6 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me2 | q90_cpm | 6 | 6 | 2.0284 | 1.7036 | [1.5733, 2.6782] | n/a | n/a | n/a | report |
| H3K4me2 | q99_cpm | 6 | 6 | 7.6189 | 13.2130 | [9.2778, 15.9189] | n/a | n/a | n/a | report |
| H3K4me2 | q999_cpm | 6 | 6 | 32.2680 | 44.1246 | [23.9415, 62.3373] | n/a | n/a | n/a | report |
| H3K4me3 | acf_25bp | 36 | 23 | 0.6162 | 0.4654 | [0.2272, 0.7060] | 0.2095 | 0.000 | 0.004 | fail |
| H3K4me3 | acf_100bp | 36 | 23 | 0.4842 | 0.3650 | [0.1784, 0.6090] | 0.1654 | 0.010 | 0.061 | fail |
| H3K4me3 | acf_1kb | 36 | 23 | 0.2237 | 0.1777 | [0.0463, 0.3576] | 0.0872 | 0.072 | 0.345 | pass |
| H3K4me3 | acf_10kb | 36 | 23 | 0.0363 | 0.0298 | [0.0177, 0.0646] | 0.0055 | 0.272 | 0.825 | pass |
| H3K4me3 | acf_100kb | 36 | 23 | 0.0368 | 0.0234 | [0.0088, 0.0539] | 0.0091 | 0.022 | 0.132 | pass |
| H3K4me3 | top1_share | 36 | 23 | 0.4292 | 0.3312 | [0.0906, 0.7554] | 0.0669 | 0.437 | 0.958 | pass |
| H3K4me3 | gc_slope | 36 | 23 | 9.3545 | 6.7139 | [0.1499, 12.2876] | 2.8357 | 0.009 | 0.055 | fail |
| H3K4me3 | map_slope | 36 | 23 | -0.5200 | -0.5838 | [-0.8198, -0.4129] | 0.1029 | 0.013 | 0.081 | fail |
| H3K4me3 | w1_log1p_cpm_25bp | 36 | 23 | 0.1465 | 0.1631 | [0.1125, 0.2004] | 0.0148 | 0.271 | 0.824 | pass |
| H3K4me3 | w1_log1p_cpm_1kb | 36 | 23 | 0.5975 | 0.5653 | [0.4057, 1.2823] | 0.2654 | 0.039 | 0.205 | pass |
| H3K4me3 | pearson_log1p_cpm_1kb | 36 | 23 | 0.3586 | 0.4302 | [0.3423, 0.5064] | 0.0478 | 0.002 | 0.016 | fail |
| H3K4me3 | zero_frac | 36 | 23 | 0.8069 | 0.7852 | [0.6216, 0.9273] | n/a | n/a | n/a | report |
| H3K4me3 | q50_cpm | 36 | 23 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me3 | q90_cpm | 36 | 23 | 1.5977 | 1.5809 | [0.0000, 2.6145] | n/a | n/a | n/a | report |
| H3K4me3 | q99_cpm | 36 | 23 | 7.9474 | 5.6791 | [4.3086, 8.0568] | n/a | n/a | n/a | report |
| H3K4me3 | q999_cpm | 36 | 23 | 66.4529 | 51.1337 | [11.0368, 145.1943] | n/a | n/a | n/a | report |
| H3K56ac | acf_25bp | 2 | 3 | 0.6066 | 0.7179 | [0.5422, 0.8606] | n/a | n/a | n/a | not run |
| H3K56ac | acf_100bp | 2 | 3 | 0.3540 | 0.5153 | [0.3323, 0.6169] | n/a | n/a | n/a | not run |
| H3K56ac | acf_1kb | 2 | 3 | 0.1000 | 0.2318 | [0.1014, 0.2598] | n/a | n/a | n/a | not run |
| H3K56ac | acf_10kb | 2 | 3 | 0.0678 | 0.1483 | [0.0656, 0.1726] | n/a | n/a | n/a | not run |
| H3K56ac | acf_100kb | 2 | 3 | 0.0516 | 0.0985 | [0.0442, 0.1312] | n/a | n/a | n/a | not run |
| H3K56ac | top1_share | 2 | 3 | 0.0962 | 0.0775 | [0.0641, 0.1807] | n/a | n/a | n/a | not run |
| H3K56ac | gc_slope | 2 | 3 | 5.9290 | 5.4064 | [4.0824, 7.0398] | n/a | n/a | n/a | not run |
| H3K56ac | map_slope | 2 | 3 | -0.6124 | -0.7372 | [-1.0918, -0.5800] | n/a | n/a | n/a | not run |
| H3K56ac | w1_log1p_cpm_25bp | 2 | 3 | 0.1025 | 0.1422 | [0.1303, 0.1524] | n/a | n/a | n/a | not run |
| H3K56ac | w1_log1p_cpm_1kb | 2 | 3 | 0.1977 | 0.4010 | [0.3186, 0.4639] | n/a | n/a | n/a | not run |
| H3K56ac | pearson_log1p_cpm_1kb | 2 | 3 | 0.6452 | 0.6269 | [0.5520, 0.6343] | n/a | n/a | n/a | not run |
| H3K56ac | zero_frac | 2 | 3 | 0.6363 | 0.5433 | [0.4176, 0.6549] | n/a | n/a | n/a | report |
| H3K56ac | q50_cpm | 2 | 3 | 0.0000 | 0.0000 | [0.0000, 0.4789] | n/a | n/a | n/a | report |
| H3K56ac | q90_cpm | 2 | 3 | 2.1944 | 2.1286 | [2.0103, 2.3257] | n/a | n/a | n/a | report |
| H3K56ac | q99_cpm | 2 | 3 | 5.3658 | 3.9943 | [3.7520, 6.7379] | n/a | n/a | n/a | report |
| H3K56ac | q999_cpm | 2 | 3 | 9.0258 | 7.9886 | [6.0671, 21.9271] | n/a | n/a | n/a | report |
| H3K79me1 | acf_25bp | 2 | 4 | 0.9412 | 0.8350 | [0.7832, 0.8842] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100bp | 2 | 4 | 0.8294 | 0.6488 | [0.5654, 0.7580] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_1kb | 2 | 4 | 0.4825 | 0.3404 | [0.2606, 0.5457] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_10kb | 2 | 4 | 0.3531 | 0.2499 | [0.2100, 0.4652] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100kb | 2 | 4 | 0.2534 | 0.1620 | [0.1349, 0.2624] | n/a | n/a | n/a | not run |
| H3K79me1 | top1_share | 2 | 4 | 0.1674 | 0.1011 | [0.0700, 0.1661] | n/a | n/a | n/a | not run |
| H3K79me1 | gc_slope | 2 | 4 | 16.2604 | 7.2045 | [6.4880, 16.3737] | n/a | n/a | n/a | not run |
| H3K79me1 | map_slope | 2 | 4 | -0.6330 | -0.8228 | [-0.9151, -0.6588] | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_25bp | 2 | 4 | 0.1074 | 0.1446 | [0.1265, 0.1635] | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_1kb | 2 | 4 | 0.6432 | 0.5900 | [0.5698, 0.7004] | n/a | n/a | n/a | not run |
| H3K79me1 | pearson_log1p_cpm_1kb | 2 | 4 | 0.7006 | 0.6654 | [0.6125, 0.6834] | n/a | n/a | n/a | not run |
| H3K79me1 | zero_frac | 2 | 4 | 0.5978 | 0.5209 | [0.3918, 0.6354] | n/a | n/a | n/a | report |
| H3K79me1 | q50_cpm | 2 | 4 | 0.0000 | 0.2487 | [0.0000, 0.6193] | n/a | n/a | n/a | report |
| H3K79me1 | q90_cpm | 2 | 4 | 2.1725 | 1.9218 | [1.7159, 1.9797] | n/a | n/a | n/a | report |
| H3K79me1 | q99_cpm | 2 | 4 | 8.1329 | 5.7648 | [4.0554, 7.4814] | n/a | n/a | n/a | report |
| H3K79me1 | q999_cpm | 2 | 4 | 18.0222 | 9.2877 | [6.5540, 18.8619] | n/a | n/a | n/a | report |
| H3K79me2 | acf_25bp | 4 | 5 | 0.7622 | 0.7762 | [0.6581, 0.8658] | 0.0482 | 0.849 | 1.000 | pass |
| H3K79me2 | acf_100bp | 4 | 5 | 0.5071 | 0.5994 | [0.5732, 0.7781] | 0.1088 | 0.310 | 0.921 | pass |
| H3K79me2 | acf_1kb | 4 | 5 | 0.1934 | 0.4111 | [0.2866, 0.6739] | 0.2054 | 0.183 | 0.714 | pass |
| H3K79me2 | acf_10kb | 4 | 5 | 0.1411 | 0.2739 | [0.2083, 0.5179] | 0.1609 | 0.167 | 0.690 | pass |
| H3K79me2 | acf_100kb | 4 | 5 | 0.0867 | 0.1544 | [0.0824, 0.2044] | 0.0530 | 0.286 | 0.881 | pass |
| H3K79me2 | top1_share | 4 | 5 | 0.1015 | 0.1719 | [0.0792, 0.2851] | 0.0572 | 0.405 | 0.984 | pass |
| H3K79me2 | gc_slope | 4 | 5 | 6.1029 | 5.0446 | [-0.5304, 16.1430] | 3.5002 | 0.984 | 1.000 | pass |
| H3K79me2 | map_slope | 4 | 5 | -0.6340 | -0.7696 | [-0.9366, -0.6012] | 0.1079 | 0.421 | 0.992 | pass |
| H3K79me2 | w1_log1p_cpm_25bp | 4 | 5 | 0.1316 | 0.1666 | [0.1336, 0.1798] | 0.0368 | 0.175 | 0.706 | pass |
| H3K79me2 | w1_log1p_cpm_1kb | 4 | 5 | 0.4763 | 0.7034 | [0.5556, 0.7651] | 0.2075 | 0.357 | 0.976 | pass |
| H3K79me2 | pearson_log1p_cpm_1kb | 4 | 5 | 0.6012 | 0.5640 | [0.4526, 0.6155] | 0.0333 | 0.921 | 1.000 | pass |
| H3K79me2 | zero_frac | 4 | 5 | 0.5475 | 0.5923 | [0.3317, 0.6854] | n/a | n/a | n/a | report |
| H3K79me2 | q50_cpm | 4 | 5 | 0.0000 | 0.0000 | [0.0000, 0.5141] | n/a | n/a | n/a | report |
| H3K79me2 | q90_cpm | 4 | 5 | 2.0275 | 1.7572 | [1.4725, 2.2225] | n/a | n/a | n/a | report |
| H3K79me2 | q99_cpm | 4 | 5 | 5.1939 | 5.8606 | [3.8956, 13.5907] | n/a | n/a | n/a | report |
| H3K79me2 | q999_cpm | 4 | 5 | 10.0194 | 20.7784 | [7.9461, 30.2452] | n/a | n/a | n/a | report |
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
| H3K9me3 | acf_25bp | 36 | 13 | 0.4472 | 0.2852 | [0.1501, 0.5327] | 0.1686 | 0.007 | 0.049 | fail |
| H3K9me3 | acf_100bp | 36 | 13 | 0.2879 | 0.1965 | [0.0913, 0.4394] | 0.1051 | 0.067 | 0.356 | pass |
| H3K9me3 | acf_1kb | 36 | 13 | 0.0577 | 0.0908 | [0.0409, 0.1843] | 0.0708 | 0.076 | 0.394 | pass |
| H3K9me3 | acf_10kb | 36 | 13 | 0.0274 | 0.0507 | [0.0264, 0.0976] | 0.0180 | 0.232 | 0.806 | pass |
| H3K9me3 | acf_100kb | 36 | 13 | 0.0124 | 0.0296 | [0.0155, 0.0537] | 0.0154 | 0.052 | 0.284 | pass |
| H3K9me3 | top1_share | 36 | 13 | 0.1230 | 0.1061 | [0.0660, 0.1337] | 0.0265 | 0.004 | 0.035 | fail |
| H3K9me3 | gc_slope | 36 | 13 | -0.3182 | 0.2016 | [-3.2341, 10.0443] | 2.8985 | 0.004 | 0.035 | fail |
| H3K9me3 | map_slope | 36 | 13 | -0.5903 | -0.5260 | [-0.7369, -0.3366] | 0.0675 | 0.192 | 0.739 | pass |
| H3K9me3 | w1_log1p_cpm_25bp | 36 | 13 | 0.1083 | 0.1339 | [0.1100, 0.1941] | 0.0298 | 0.053 | 0.287 | pass |
| H3K9me3 | w1_log1p_cpm_1kb | 36 | 13 | 0.2139 | 0.2127 | [0.1640, 0.3043] | 0.2279 | 0.016 | 0.099 | fail |
| H3K9me3 | pearson_log1p_cpm_1kb | 36 | 13 | 0.3749 | 0.4576 | [0.3321, 0.5168] | 0.0581 | 0.055 | 0.299 | pass |
| H3K9me3 | zero_frac | 36 | 13 | 0.7782 | 0.7283 | [0.5799, 0.8026] | n/a | n/a | n/a | report |
| H3K9me3 | q50_cpm | 36 | 13 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K9me3 | q90_cpm | 36 | 13 | 2.4616 | 2.3732 | [1.5253, 2.8933] | n/a | n/a | n/a | report |
| H3K9me3 | q99_cpm | 36 | 13 | 6.9306 | 5.8251 | [3.7099, 8.0614] | n/a | n/a | n/a | report |
| H3K9me3 | q999_cpm | 36 | 13 | 11.5160 | 9.7906 | [5.5918, 14.0932] | n/a | n/a | n/a | report |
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
| H4K5ac | acf_25bp | 4 | 3 | 0.7649 | 0.5058 | [0.3756, 0.6786] | n/a | n/a | n/a | not run |
| H4K5ac | acf_100bp | 4 | 3 | 0.5888 | 0.4236 | [0.2159, 0.5713] | n/a | n/a | n/a | not run |
| H4K5ac | acf_1kb | 4 | 3 | 0.2456 | 0.1513 | [0.1060, 0.4041] | n/a | n/a | n/a | not run |
| H4K5ac | acf_10kb | 4 | 3 | 0.1486 | 0.1101 | [0.0609, 0.2534] | n/a | n/a | n/a | not run |
| H4K5ac | acf_100kb | 4 | 3 | 0.1118 | 0.0843 | [0.0418, 0.1605] | n/a | n/a | n/a | not run |
| H4K5ac | top1_share | 4 | 3 | 0.1594 | 0.1087 | [0.0807, 0.2375] | n/a | n/a | n/a | not run |
| H4K5ac | gc_slope | 4 | 3 | 11.1831 | 8.0655 | [5.6776, 8.1786] | n/a | n/a | n/a | not run |
| H4K5ac | map_slope | 4 | 3 | -0.6526 | -0.9012 | [-1.2076, -0.6741] | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_25bp | 4 | 3 | 0.1038 | 0.1612 | [0.1450, 0.1866] | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_1kb | 4 | 3 | 0.6845 | 0.5965 | [0.5960, 1.0695] | n/a | n/a | n/a | not run |
| H4K5ac | pearson_log1p_cpm_1kb | 4 | 3 | 0.6474 | 0.6056 | [0.4674, 0.6064] | n/a | n/a | n/a | not run |
| H4K5ac | zero_frac | 4 | 3 | 0.7064 | 0.7317 | [0.5749, 0.7869] | n/a | n/a | n/a | report |
| H4K5ac | q50_cpm | 4 | 3 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H4K5ac | q90_cpm | 4 | 3 | 2.2036 | 1.8966 | [1.5850, 1.9944] | n/a | n/a | n/a | report |
| H4K5ac | q99_cpm | 4 | 3 | 7.2897 | 6.0158 | [4.8689, 10.3690] | n/a | n/a | n/a | report |
| H4K5ac | q999_cpm | 4 | 3 | 17.5747 | 10.0263 | [7.8303, 27.5141] | n/a | n/a | n/a | report |
| H4K8ac | acf_25bp | 8 | 4 | 0.8343 | 0.6450 | [0.6356, 0.7505] | 0.1572 | 0.034 | 0.204 | pass |
| H4K8ac | acf_100bp | 8 | 4 | 0.6171 | 0.4647 | [0.4077, 0.5568] | 0.1305 | 0.119 | 0.537 | pass |
| H4K8ac | acf_1kb | 8 | 4 | 0.2801 | 0.2121 | [0.1580, 0.2452] | 0.0776 | 0.103 | 0.493 | pass |
| H4K8ac | acf_10kb | 8 | 4 | 0.1950 | 0.1565 | [0.1143, 0.1633] | 0.0452 | 0.103 | 0.493 | pass |
| H4K8ac | acf_100kb | 8 | 4 | 0.1549 | 0.1179 | [0.0893, 0.1251] | 0.0397 | 0.075 | 0.388 | pass |
| H4K8ac | top1_share | 8 | 4 | 0.2019 | 0.1145 | [0.0725, 0.1568] | 0.1298 | 0.030 | 0.180 | pass |
| H4K8ac | gc_slope | 8 | 4 | 14.9522 | 18.9173 | [8.9152, 20.3868] | 4.5143 | 0.341 | 0.899 | pass |
| H4K8ac | map_slope | 8 | 4 | -0.5728 | -0.6656 | [-0.7427, -0.6037] | 0.0848 | 0.178 | 0.701 | pass |
| H4K8ac | w1_log1p_cpm_25bp | 8 | 4 | 0.1094 | 0.0892 | [0.0592, 0.1757] | 0.0256 | 0.745 | 1.000 | pass |
| H4K8ac | w1_log1p_cpm_1kb | 8 | 4 | 0.4317 | 0.2339 | [0.1724, 0.3920] | 0.3023 | 0.061 | 0.335 | pass |
| H4K8ac | pearson_log1p_cpm_1kb | 8 | 4 | 0.6812 | 0.7712 | [0.7636, 0.7729] | 0.0873 | 0.002 | 0.014 | fail |
| H4K8ac | zero_frac | 8 | 4 | 0.7689 | 0.6964 | [0.4748, 0.7318] | n/a | n/a | n/a | report |
| H4K8ac | q50_cpm | 8 | 4 | 0.0000 | 0.0000 | [0.0000, 0.5152] | n/a | n/a | n/a | report |
| H4K8ac | q90_cpm | 8 | 4 | 2.1847 | 2.7118 | [1.9457, 3.1108] | n/a | n/a | n/a | report |
| H4K8ac | q99_cpm | 8 | 4 | 9.1449 | 5.8403 | [3.8913, 6.8097] | n/a | n/a | n/a | report |
| H4K8ac | q999_cpm | 8 | 4 | 22.9057 | 11.1405 | [6.8674, 18.5434] | n/a | n/a | n/a | report |
| H4K91ac | acf_25bp | 8 | 4 | 0.8099 | 0.7995 | [0.6465, 0.8672] | 0.0378 | 0.723 | 0.998 | pass |
| H4K91ac | acf_100bp | 8 | 4 | 0.5654 | 0.5307 | [0.5131, 0.6409] | 0.0619 | 0.448 | 0.947 | pass |
| H4K91ac | acf_1kb | 8 | 4 | 0.2330 | 0.2493 | [0.1996, 0.4546] | 0.0497 | 0.786 | 1.000 | pass |
| H4K91ac | acf_10kb | 8 | 4 | 0.1619 | 0.1771 | [0.1462, 0.2963] | 0.0339 | 0.691 | 0.998 | pass |
| H4K91ac | acf_100kb | 8 | 4 | 0.1261 | 0.1298 | [0.1099, 0.1815] | 0.0139 | 0.919 | 1.000 | pass |
| H4K91ac | top1_share | 8 | 4 | 0.1346 | 0.1042 | [0.0797, 0.2461] | 0.0375 | 0.554 | 0.992 | pass |
| H4K91ac | gc_slope | 8 | 4 | 10.9818 | 13.1656 | [8.0250, 20.3475] | 1.8433 | 0.994 | 1.000 | pass |
| H4K91ac | map_slope | 8 | 4 | -0.6397 | -0.7287 | [-1.1734, -0.6748] | 0.2045 | 0.053 | 0.295 | pass |
| H4K91ac | w1_log1p_cpm_25bp | 8 | 4 | 0.0927 | 0.1388 | [0.0944, 0.1589] | 0.0312 | 0.438 | 0.937 | pass |
| H4K91ac | w1_log1p_cpm_1kb | 8 | 4 | 0.3747 | 0.4400 | [0.2795, 0.7950] | 0.1275 | 0.677 | 0.998 | pass |
| H4K91ac | pearson_log1p_cpm_1kb | 8 | 4 | 0.6952 | 0.7352 | [0.5436, 0.7501] | 0.0615 | 0.190 | 0.713 | pass |
| H4K91ac | zero_frac | 8 | 4 | 0.6387 | 0.6229 | [0.4847, 0.7227] | n/a | n/a | n/a | report |
| H4K91ac | q50_cpm | 8 | 4 | 0.0000 | 0.0000 | [0.0000, 0.5618] | n/a | n/a | n/a | report |
| H4K91ac | q90_cpm | 8 | 4 | 2.2314 | 1.9779 | [1.9702, 2.5554] | n/a | n/a | n/a | report |
| H4K91ac | q99_cpm | 8 | 4 | 6.8282 | 5.7658 | [4.4572, 10.2445] | n/a | n/a | n/a | report |
| H4K91ac | q999_cpm | 8 | 4 | 14.3978 | 10.3774 | [7.2109, 29.5498] | n/a | n/a | n/a | report |
| chipseq-control | acf_25bp | 36 | 35 | 0.3967 | 0.2736 | [0.1141, 0.5880] | 0.1092 | 0.004 | 0.037 | fail |
| chipseq-control | acf_100bp | 36 | 35 | 0.2416 | 0.1574 | [0.0885, 0.3485] | 0.0542 | 0.038 | 0.245 | pass |
| chipseq-control | acf_1kb | 36 | 35 | 0.0208 | 0.0420 | [0.0309, 0.1150] | 0.0315 | 0.000 | 0.003 | fail |
| chipseq-control | acf_10kb | 36 | 35 | 0.0170 | 0.0330 | [0.0247, 0.0881] | 0.0246 | 0.000 | 0.003 | fail |
| chipseq-control | acf_100kb | 36 | 35 | 0.0080 | 0.0211 | [0.0127, 0.0666] | 0.0193 | 0.000 | 0.003 | fail |
| chipseq-control | top1_share | 36 | 35 | 0.0906 | 0.0675 | [0.0554, 0.0900] | 0.0202 | 0.000 | 0.003 | fail |
| chipseq-control | gc_slope | 36 | 35 | 0.7106 | 0.2732 | [-2.9160, 8.0296] | 1.6982 | 0.005 | 0.043 | fail |
| chipseq-control | map_slope | 36 | 35 | -0.6720 | -0.7326 | [-1.0045, -0.4741] | 0.0779 | 0.018 | 0.131 | pass |
| chipseq-control | w1_log1p_cpm_25bp | 36 | 35 | 0.1171 | 0.1320 | [0.1056, 0.1814] | 0.0145 | 0.098 | 0.499 | pass |
| chipseq-control | w1_log1p_cpm_1kb | 36 | 35 | 0.1323 | 0.1525 | [0.1129, 0.2546] | 0.0267 | 0.204 | 0.773 | pass |
| chipseq-control | pearson_log1p_cpm_1kb | 36 | 35 | 0.5162 | 0.6562 | [0.5377, 0.7101] | 0.1249 | 0.000 | 0.003 | fail |
| chipseq-control | zero_frac | 36 | 35 | 0.6903 | 0.6133 | [0.4960, 0.7224] | n/a | n/a | n/a | report |
| chipseq-control | q50_cpm | 36 | 35 | 0.0000 | 0.0000 | [0.0000, 0.2055] | n/a | n/a | n/a | report |
| chipseq-control | q90_cpm | 36 | 35 | 2.3827 | 2.0548 | [1.6111, 2.6966] | n/a | n/a | n/a | report |
| chipseq-control | q99_cpm | 36 | 35 | 5.3042 | 4.0819 | [2.9664, 5.7849] | n/a | n/a | n/a | report |
| chipseq-control | q999_cpm | 36 | 35 | 7.9339 | 5.7500 | [4.4191, 8.2298] | n/a | n/a | n/a | report |

| assay | syn peak log SD | real peak log SD | syn background log SD | real background log SD |
|---|---|---|---|---|
| ATAC-seq | 0.552 | 0.429 | 0.410 | 0.142 |
| DNase-seq | 0.520 | 0.325 | 0.825 | 0.208 |
| H2AFZ | 0.461 | 0.338 | 0.530 | 0.199 |
| H2AK5ac | 0.112 | 0.376 | 0.495 | 0.440 |
| H2AK9ac | n/a | n/a | n/a | n/a |
| H2BK12ac | 0.188 | 0.358 | 0.467 | 0.406 |
| H2BK15ac | n/a | n/a | n/a | n/a |
| H2BK20ac | n/a | n/a | n/a | n/a |
| H3K14ac | 0.214 | 0.192 | 0.388 | 0.245 |
| H3K23ac | 0.108 | 0.239 | 0.353 | 0.138 |
| H3K23me2 | n/a | n/a | n/a | n/a |
| H3K27ac | 0.569 | 0.550 | 0.746 | 0.544 |
| H3K27me3 | 0.517 | 0.451 | 0.578 | 0.431 |
| H3K36me3 | 0.579 | 0.444 | 0.891 | 0.472 |
| H3K4ac | 0.410 | 0.523 | 0.591 | 0.400 |
| H3K4me1 | 0.481 | 0.546 | 0.992 | 0.523 |
| H3K4me2 | 0.381 | 0.431 | 0.213 | 0.487 |
| H3K4me3 | 0.688 | 0.696 | 0.902 | 0.625 |
| H3K56ac | 0.325 | 0.510 | 0.210 | 0.262 |
| H3K79me1 | 0.115 | 0.281 | 0.372 | 0.403 |
| H3K79me2 | 0.645 | 0.615 | 0.689 | 0.611 |
| H3K9me1 | n/a | n/a | n/a | n/a |
| H3K9me3 | 0.540 | 0.361 | 0.444 | 0.183 |
| H3T11ph | n/a | n/a | n/a | n/a |
| H4K12ac | n/a | n/a | n/a | n/a |
| H4K20me1 | n/a | n/a | n/a | n/a |
| H4K5ac | 0.224 | 0.735 | 0.456 | 0.642 |
| H4K8ac | 0.265 | 0.302 | 0.608 | 0.263 |
| H4K91ac | 0.393 | 0.548 | 0.588 | 0.405 |
| chipseq-control | 0.062 | 0.167 | 0.042 | 0.117 |

| cell (assay, run type, read length, lab, platform) | support | syn | gated share | checked by nearest settings |
|---|---|---|---|---|
| ATAC-seq, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | in | 2 | 1.000 | exact |
| DNase-seq, paired-ended, 76, John Stamatoyannopoulos, UW, OBI:0002049 | extrapolation | 9 | 1.000 | nearest settings |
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
| DNase-seq, paired-ended, 76.0, John Stamatoyannopoulos, UW, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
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
Gate detail: failing assays ['DNase-seq', 'H3K27ac', 'H3K27me3', 'H3K36me3', 'H3K4me1', 'H3K4me3', 'H3K9me3', 'chipseq-control']; missing high-weight none; short cells 0; failed components ['depth', 'dedup', 'mapq', 'readlen']; untested components none; unwired none.
Nearest settings (D27): 0.477 of tracks gated against real tracks at the nearest settings (38 cells; relaxed axes {'depth': 2, 'read length': 172, 'run type': 171}).

Ungated share: 0.000 (41 extrapolation cells)
Calibration: calibrated (qc2 calibrated, count model calibrated, effects calibrated)
Assays passing: 0 of 8 high-weight; 1 of 30 all
Gate: fail
