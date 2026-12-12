# QC v2 (set-level rule)

Synthetic `/project/compbio-lab/mfa76/t412/covfx_work/ablation/v5_no_readlen/tables/synth` against real `/project/compbio-lab/mfa76/t412/data/tables/eic_v1_3_2_c3` (uniform layer, fold of 15 experiments excluded), chromosomes chr21, seed 0, calibration `/project/compbio-lab/mfa76/t412/v6_work/C13s/calibration/qc2_calibration.json` (alpha 0.1). Per assay, the set of synthetic tracks is compared with the set of real training tracks, both thinned to the set depth; a statistic fails when its min-p adjusted p <= alpha.

| assay | high-weight | syn | gated | real | set log2 depth | validity | marginals | correlation | count model | pass |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | no | 6 | 6 | 3 | 25.25 | pass | fail | pass | fail | fail |
| DNase-seq | yes | 10 | 10 | 16 | 24.25 | pass | fail | fail | pass | fail |
| H2AFZ | no | 2 | 2 | 5 | 23.50 | pass | not run | not run | fail | fail |
| H2AK5ac | no | 2 | 2 | 4 | 24.00 | pass | not run | not run | pass | fail |
| H2AK9ac | no | 2 | 2 | 1 | 24.00 | pass | not run | not run | fail | fail |
| H2BK12ac | no | 4 | 4 | 4 | 22.00 | pass | pass | pass | fail | fail |
| H2BK15ac | no | 2 | 2 | 2 | 23.75 | pass | not run | not run | fail | fail |
| H2BK5ac | no | 6 | 6 | 3 | 24.50 | pass | pass | pass | fail | fail |
| H3K14ac | no | 2 | 2 | 4 | 24.25 | pass | not run | not run | fail | fail |
| H3K23ac | no | 2 | 2 | 3 | 24.00 | pass | not run | not run | fail | fail |
| H3K27ac | yes | 16 | 16 | 17 | 23.25 | pass | pass | pass | pass | pass |
| H3K27me3 | yes | 16 | 16 | 10 | 22.50 | pass | fail | pass | fail | fail |
| H3K36me3 | yes | 16 | 16 | 15 | 22.75 | pass | fail | pass | fail | fail |
| H3K4ac | no | 4 | 4 | 5 | 23.00 | pass | pass | pass | fail | fail |
| H3K4me1 | yes | 16 | 16 | 13 | 21.50 | pass | fail | pass | fail | fail |
| H3K4me2 | no | 6 | 6 | 6 | 23.25 | pass | pass | pass | pass | pass |
| H3K4me3 | yes | 16 | 16 | 23 | 22.50 | pass | fail | fail | fail | fail |
| H3K79me1 | no | 2 | 2 | 5 | 21.50 | pass | not run | not run | fail | fail |
| H3K79me2 | no | 2 | 2 | 5 | 24.00 | pass | not run | not run | fail | fail |
| H3K9me1 | no | 2 | 2 | 2 | 24.25 | pass | not run | not run | fail | fail |
| H3K9me2 | no | 2 | 2 | 1 | 23.75 | pass | not run | not run | fail | fail |
| H3K9me3 | yes | 16 | 16 | 13 | 22.75 | pass | fail | pass | fail | fail |
| H4K20me1 | no | 2 | 2 | 2 | 24.25 | pass | not run | not run | fail | fail |
| H4K5ac | no | 2 | 2 | 3 | 24.25 | pass | not run | not run | pass | fail |
| H4K8ac | no | 2 | 2 | 4 | 23.50 | pass | not run | not run | fail | fail |
| H4K91ac | no | 2 | 2 | 4 | 23.75 | pass | not run | not run | fail | fail |
| chipseq-control | yes | 16 | 16 | 35 | 22.25 | pass | fail | fail | fail | fail |

| assay | statistic | n syn | n real | syn median | real median | real 5-95 % | set distance | p | adjusted p | status |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | acf_25bp | 6 | 3 | 0.8167 | 0.6965 | [0.6729, 0.7018] | 0.1441 | 0.012 | 0.060 | fail |
| ATAC-seq | acf_100bp | 6 | 3 | 0.4661 | 0.5433 | [0.4969, 0.5933] | 0.0985 | 0.357 | 0.857 | pass |
| ATAC-seq | acf_1kb | 6 | 3 | 0.1412 | 0.2640 | [0.1844, 0.2964] | 0.0810 | 0.286 | 0.786 | pass |
| ATAC-seq | acf_10kb | 6 | 3 | 0.0710 | 0.1336 | [0.0908, 0.1433] | 0.0432 | 0.071 | 0.310 | pass |
| ATAC-seq | acf_100kb | 6 | 3 | 0.0456 | 0.0925 | [0.0486, 0.1026] | 0.0293 | 0.167 | 0.607 | pass |
| ATAC-seq | top1_share | 6 | 3 | 0.0863 | 0.1113 | [0.0694, 0.1895] | 0.0100 | 0.798 | 1.000 | pass |
| ATAC-seq | gc_slope | 6 | 3 | 3.4119 | 4.2299 | [3.1928, 4.9812] | 0.9375 | 0.643 | 1.000 | pass |
| ATAC-seq | map_slope | 6 | 3 | -0.3083 | 0.0169 | [-0.0533, 0.0673] | 0.2855 | 0.024 | 0.119 | pass |
| ATAC-seq | w1_log1p_cpm_25bp | 6 | 3 | 0.0865 | 0.0659 | [0.0489, 0.0684] | 0.0594 | 0.190 | 0.667 | pass |
| ATAC-seq | w1_log1p_cpm_1kb | 6 | 3 | 0.1332 | 0.1808 | [0.1319, 0.1941] | 0.2225 | 0.738 | 1.000 | pass |
| ATAC-seq | pearson_log1p_cpm_1kb | 6 | 3 | 0.6122 | 0.7747 | [0.7605, 0.7877] | 0.1499 | 0.036 | 0.167 | pass |
| ATAC-seq | zero_frac | 6 | 3 | 0.3552 | 0.2545 | [0.2274, 0.2899] | n/a | n/a | n/a | report |
| ATAC-seq | q50_cpm | 6 | 3 | 0.3885 | 0.3541 | [0.3514, 0.6601] | n/a | n/a | n/a | report |
| ATAC-seq | q90_cpm | 6 | 3 | 1.9686 | 1.4164 | [1.4055, 1.7034] | n/a | n/a | n/a | report |
| ATAC-seq | q99_cpm | 6 | 3 | 3.7598 | 4.2493 | [3.2360, 5.4804] | n/a | n/a | n/a | report |
| ATAC-seq | q999_cpm | 6 | 3 | 9.6657 | 14.1644 | [7.6634, 26.3780] | n/a | n/a | n/a | report |
| DNase-seq | acf_25bp | 10 | 16 | 0.7802 | 0.6459 | [0.4393, 0.7908] | 0.1542 | 0.008 | 0.044 | fail |
| DNase-seq | acf_100bp | 10 | 16 | 0.4877 | 0.5216 | [0.3652, 0.6285] | 0.0862 | 0.189 | 0.623 | pass |
| DNase-seq | acf_1kb | 10 | 16 | 0.1867 | 0.1755 | [0.1185, 0.3255] | 0.0459 | 0.353 | 0.863 | pass |
| DNase-seq | acf_10kb | 10 | 16 | 0.1140 | 0.0826 | [0.0530, 0.1937] | 0.0243 | 0.353 | 0.863 | pass |
| DNase-seq | acf_100kb | 10 | 16 | 0.0863 | 0.0530 | [0.0312, 0.1320] | 0.0292 | 0.107 | 0.434 | pass |
| DNase-seq | top1_share | 10 | 16 | 0.1408 | 0.2069 | [0.1064, 0.3227] | 0.0385 | 0.350 | 0.859 | pass |
| DNase-seq | gc_slope | 10 | 16 | 6.9512 | 3.7813 | [1.0410, 5.8837] | 4.5516 | 0.000 | 0.004 | fail |
| DNase-seq | map_slope | 10 | 16 | -0.7123 | -0.7223 | [-0.8503, -0.5507] | 0.0247 | 0.921 | 1.000 | pass |
| DNase-seq | w1_log1p_cpm_25bp | 10 | 16 | 0.0849 | 0.0719 | [0.0447, 0.1138] | 0.0368 | 0.008 | 0.044 | fail |
| DNase-seq | w1_log1p_cpm_1kb | 10 | 16 | 0.2356 | 0.2180 | [0.1602, 0.3159] | 0.3142 | 0.014 | 0.075 | fail |
| DNase-seq | pearson_log1p_cpm_1kb | 10 | 16 | 0.5784 | 0.6486 | [0.5860, 0.7130] | 0.0658 | 0.004 | 0.026 | fail |
| DNase-seq | zero_frac | 10 | 16 | 0.5617 | 0.5011 | [0.4468, 0.6133] | n/a | n/a | n/a | report |
| DNase-seq | q50_cpm | 10 | 16 | 0.0000 | 0.0000 | [0.0000, 0.7305] | n/a | n/a | n/a | report |
| DNase-seq | q90_cpm | 10 | 16 | 2.1367 | 1.4248 | [1.3442, 1.8526] | n/a | n/a | n/a | report |
| DNase-seq | q99_cpm | 10 | 16 | 5.4729 | 6.5546 | [4.2939, 9.1070] | n/a | n/a | n/a | report |
| DNase-seq | q999_cpm | 10 | 16 | 18.1808 | 29.2428 | [12.7054, 51.0966] | n/a | n/a | n/a | report |
| H2AFZ | acf_25bp | 2 | 5 | 0.7894 | 0.5117 | [0.4304, 0.7240] | n/a | n/a | n/a | not run |
| H2AFZ | acf_100bp | 2 | 5 | 0.5795 | 0.4488 | [0.2825, 0.5278] | n/a | n/a | n/a | not run |
| H2AFZ | acf_1kb | 2 | 5 | 0.2138 | 0.2072 | [0.0919, 0.2960] | n/a | n/a | n/a | not run |
| H2AFZ | acf_10kb | 2 | 5 | 0.0898 | 0.1075 | [0.0573, 0.1902] | n/a | n/a | n/a | not run |
| H2AFZ | acf_100kb | 2 | 5 | 0.0578 | 0.0638 | [0.0352, 0.1320] | n/a | n/a | n/a | not run |
| H2AFZ | top1_share | 2 | 5 | 0.2060 | 0.1402 | [0.0961, 0.1810] | n/a | n/a | n/a | not run |
| H2AFZ | gc_slope | 2 | 5 | 9.3879 | 3.1351 | [0.6076, 16.6364] | n/a | n/a | n/a | not run |
| H2AFZ | map_slope | 2 | 5 | -0.6192 | -0.8775 | [-0.9340, -0.6497] | n/a | n/a | n/a | not run |
| H2AFZ | w1_log1p_cpm_25bp | 2 | 5 | 0.1305 | 0.1046 | [0.0836, 0.1566] | n/a | n/a | n/a | not run |
| H2AFZ | w1_log1p_cpm_1kb | 2 | 5 | 0.7082 | 0.2923 | [0.2396, 0.5900] | n/a | n/a | n/a | not run |
| H2AFZ | pearson_log1p_cpm_1kb | 2 | 5 | 0.4887 | 0.5715 | [0.3696, 0.5911] | n/a | n/a | n/a | not run |
| H2AFZ | zero_frac | 2 | 5 | 0.7396 | 0.6378 | [0.4908, 0.7063] | n/a | n/a | n/a | report |
| H2AFZ | q50_cpm | 2 | 5 | 0.0000 | 0.0000 | [0.0000, 0.5802] | n/a | n/a | n/a | report |
| H2AFZ | q90_cpm | 2 | 5 | 2.2029 | 2.1864 | [1.5756, 2.8212] | n/a | n/a | n/a | report |
| H2AFZ | q99_cpm | 2 | 5 | 8.2352 | 5.4660 | [5.1331, 8.0707] | n/a | n/a | n/a | report |
| H2AFZ | q999_cpm | 2 | 5 | 25.3851 | 15.7131 | [9.9656, 21.1528] | n/a | n/a | n/a | report |
| H2AK5ac | acf_25bp | 2 | 4 | 0.8599 | 0.6847 | [0.5367, 0.7978] | n/a | n/a | n/a | not run |
| H2AK5ac | acf_100bp | 2 | 4 | 0.6350 | 0.5752 | [0.4257, 0.6129] | n/a | n/a | n/a | not run |
| H2AK5ac | acf_1kb | 2 | 4 | 0.2403 | 0.3196 | [0.2623, 0.4475] | n/a | n/a | n/a | not run |
| H2AK5ac | acf_10kb | 2 | 4 | 0.1722 | 0.2407 | [0.2071, 0.3371] | n/a | n/a | n/a | not run |
| H2AK5ac | acf_100kb | 2 | 4 | 0.1296 | 0.1800 | [0.1432, 0.2284] | n/a | n/a | n/a | not run |
| H2AK5ac | top1_share | 2 | 4 | 0.1258 | 0.1094 | [0.0722, 0.1883] | n/a | n/a | n/a | not run |
| H2AK5ac | gc_slope | 2 | 4 | 11.1409 | 11.3274 | [9.2264, 18.6918] | n/a | n/a | n/a | not run |
| H2AK5ac | map_slope | 2 | 4 | -0.5223 | -0.8618 | [-1.0835, -0.6270] | n/a | n/a | n/a | not run |
| H2AK5ac | w1_log1p_cpm_25bp | 2 | 4 | 0.1037 | 0.1163 | [0.0909, 0.1353] | n/a | n/a | n/a | not run |
| H2AK5ac | w1_log1p_cpm_1kb | 2 | 4 | 0.5068 | 0.3878 | [0.3643, 0.8459] | n/a | n/a | n/a | not run |
| H2AK5ac | pearson_log1p_cpm_1kb | 2 | 4 | 0.6602 | 0.7911 | [0.6655, 0.8036] | n/a | n/a | n/a | not run |
| H2AK5ac | zero_frac | 2 | 4 | 0.6092 | 0.6317 | [0.4746, 0.7167] | n/a | n/a | n/a | report |
| H2AK5ac | q50_cpm | 2 | 4 | 0.0000 | 0.0000 | [0.0000, 0.4725] | n/a | n/a | n/a | report |
| H2AK5ac | q90_cpm | 2 | 4 | 2.2726 | 2.0545 | [1.9322, 2.1981] | n/a | n/a | n/a | report |
| H2AK5ac | q99_cpm | 2 | 4 | 6.3144 | 5.9127 | [4.0778, 8.8595] | n/a | n/a | n/a | report |
| H2AK5ac | q999_cpm | 2 | 4 | 13.0794 | 10.8339 | [6.5842, 20.1946] | n/a | n/a | n/a | report |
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
| H2BK12ac | acf_25bp | 4 | 4 | 0.6406 | 0.3183 | [0.2324, 0.3984] | 0.3710 | 0.029 | 0.143 | pass |
| H2BK12ac | acf_100bp | 4 | 4 | 0.5324 | 0.2477 | [0.1485, 0.2797] | 0.3290 | 0.029 | 0.143 | pass |
| H2BK12ac | acf_1kb | 4 | 4 | 0.2546 | 0.1260 | [0.0667, 0.1717] | 0.1261 | 0.029 | 0.143 | pass |
| H2BK12ac | acf_10kb | 4 | 4 | 0.1686 | 0.0839 | [0.0479, 0.1236] | 0.0772 | 0.057 | 0.314 | pass |
| H2BK12ac | acf_100kb | 4 | 4 | 0.1302 | 0.0548 | [0.0350, 0.0825] | 0.0659 | 0.057 | 0.314 | pass |
| H2BK12ac | top1_share | 4 | 4 | 0.2420 | 0.1631 | [0.1286, 0.2069] | 0.0781 | 0.029 | 0.143 | pass |
| H2BK12ac | gc_slope | 4 | 4 | 18.3748 | 16.4129 | [9.2921, 21.2364] | 4.1430 | 0.257 | 0.743 | pass |
| H2BK12ac | map_slope | 4 | 4 | -0.6251 | -0.8562 | [-0.9583, -0.7727] | 0.2551 | 0.029 | 0.143 | pass |
| H2BK12ac | w1_log1p_cpm_25bp | 4 | 4 | 0.0653 | 0.0515 | [0.0352, 0.1097] | 0.0226 | 0.257 | 0.743 | pass |
| H2BK12ac | w1_log1p_cpm_1kb | 4 | 4 | 0.5958 | 0.5084 | [0.4995, 0.5764] | 0.2089 | 0.529 | 0.929 | pass |
| H2BK12ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.6274 | 0.6706 | [0.6387, 0.6731] | 0.0577 | 0.286 | 0.757 | pass |
| H2BK12ac | zero_frac | 4 | 4 | 0.8472 | 0.8581 | [0.8093, 0.8752] | n/a | n/a | n/a | report |
| H2BK12ac | q50_cpm | 4 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H2BK12ac | q90_cpm | 4 | 4 | 2.3836 | 4.0701 | [3.0442, 4.3070] | n/a | n/a | n/a | report |
| H2BK12ac | q99_cpm | 4 | 4 | 10.8172 | 8.1403 | [6.0883, 8.6139] | n/a | n/a | n/a | report |
| H2BK12ac | q999_cpm | 4 | 4 | 26.3848 | 16.1701 | [11.6820, 21.3692] | n/a | n/a | n/a | report |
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
| H2BK5ac | acf_25bp | 6 | 3 | 0.9295 | 0.8050 | [0.6997, 0.8095] | 0.1418 | 0.405 | 0.905 | pass |
| H2BK5ac | acf_100bp | 6 | 3 | 0.7321 | 0.6528 | [0.3812, 0.6731] | 0.1239 | 0.560 | 0.988 | pass |
| H2BK5ac | acf_1kb | 6 | 3 | 0.3063 | 0.2947 | [0.1479, 0.4723] | 0.0616 | 0.929 | 1.000 | pass |
| H2BK5ac | acf_10kb | 6 | 3 | 0.1979 | 0.1989 | [0.0983, 0.2684] | 0.0378 | 0.940 | 1.000 | pass |
| H2BK5ac | acf_100kb | 6 | 3 | 0.1537 | 0.1405 | [0.0651, 0.1584] | 0.0483 | 0.619 | 0.988 | pass |
| H2BK5ac | top1_share | 6 | 3 | 0.1456 | 0.0821 | [0.0780, 0.2271] | 0.0380 | 0.881 | 1.000 | pass |
| H2BK5ac | gc_slope | 6 | 3 | 12.9262 | 5.2110 | [4.0064, 7.7865] | 6.6164 | 0.262 | 0.738 | pass |
| H2BK5ac | map_slope | 6 | 3 | -0.6028 | -0.7778 | [-0.8050, -0.7610] | 0.1720 | 0.036 | 0.155 | pass |
| H2BK5ac | w1_log1p_cpm_25bp | 6 | 3 | 0.1494 | 0.1268 | [0.1194, 0.1495] | 0.0177 | 0.845 | 1.000 | pass |
| H2BK5ac | w1_log1p_cpm_1kb | 6 | 3 | 0.6557 | 0.4817 | [0.3970, 0.6354] | 0.2511 | 0.440 | 0.929 | pass |
| H2BK5ac | pearson_log1p_cpm_1kb | 6 | 3 | 0.5751 | 0.6170 | [0.5598, 0.6203] | 0.0314 | 0.857 | 1.000 | pass |
| H2BK5ac | zero_frac | 6 | 3 | 0.5657 | 0.4801 | [0.3972, 0.6002] | n/a | n/a | n/a | report |
| H2BK5ac | q50_cpm | 6 | 3 | 0.0000 | 0.4624 | [0.0462, 0.7083] | n/a | n/a | n/a | report |
| H2BK5ac | q90_cpm | 6 | 3 | 2.1038 | 1.9478 | [1.8595, 2.1811] | n/a | n/a | n/a | report |
| H2BK5ac | q99_cpm | 6 | 3 | 6.8304 | 4.4140 | [4.1871, 9.2064] | n/a | n/a | n/a | report |
| H2BK5ac | q999_cpm | 6 | 3 | 15.7582 | 8.3237 | [7.4534, 26.5430] | n/a | n/a | n/a | report |
| H3K14ac | acf_25bp | 2 | 4 | 0.8268 | 0.7635 | [0.7191, 0.8127] | n/a | n/a | n/a | not run |
| H3K14ac | acf_100bp | 2 | 4 | 0.5148 | 0.5694 | [0.5234, 0.6114] | n/a | n/a | n/a | not run |
| H3K14ac | acf_1kb | 2 | 4 | 0.2618 | 0.3028 | [0.2455, 0.4108] | n/a | n/a | n/a | not run |
| H3K14ac | acf_10kb | 2 | 4 | 0.1794 | 0.2140 | [0.1684, 0.3040] | n/a | n/a | n/a | not run |
| H3K14ac | acf_100kb | 2 | 4 | 0.1437 | 0.1678 | [0.1314, 0.2215] | n/a | n/a | n/a | not run |
| H3K14ac | top1_share | 2 | 4 | 0.2139 | 0.1301 | [0.0988, 0.1591] | n/a | n/a | n/a | not run |
| H3K14ac | gc_slope | 2 | 4 | 15.3265 | 15.9194 | [7.8578, 22.1388] | n/a | n/a | n/a | not run |
| H3K14ac | map_slope | 2 | 4 | -0.5850 | -0.8954 | [-1.0258, -0.7775] | n/a | n/a | n/a | not run |
| H3K14ac | w1_log1p_cpm_25bp | 2 | 4 | 0.1032 | 0.0640 | [0.0488, 0.0907] | n/a | n/a | n/a | not run |
| H3K14ac | w1_log1p_cpm_1kb | 2 | 4 | 0.4140 | 0.2203 | [0.1918, 0.3267] | n/a | n/a | n/a | not run |
| H3K14ac | pearson_log1p_cpm_1kb | 2 | 4 | 0.6861 | 0.7715 | [0.6076, 0.8013] | n/a | n/a | n/a | not run |
| H3K14ac | zero_frac | 2 | 4 | 0.7324 | 0.6365 | [0.5604, 0.6592] | n/a | n/a | n/a | report |
| H3K14ac | q50_cpm | 2 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K14ac | q90_cpm | 2 | 4 | 2.3567 | 2.3192 | [1.9089, 2.5785] | n/a | n/a | n/a | report |
| H3K14ac | q99_cpm | 2 | 4 | 9.2269 | 6.5027 | [4.8974, 7.2910] | n/a | n/a | n/a | report |
| H3K14ac | q999_cpm | 2 | 4 | 26.0828 | 13.7173 | [9.6638, 17.2732] | n/a | n/a | n/a | report |
| H3K23ac | acf_25bp | 2 | 3 | 0.9076 | 0.7131 | [0.7026, 0.7755] | n/a | n/a | n/a | not run |
| H3K23ac | acf_100bp | 2 | 3 | 0.7745 | 0.5394 | [0.4578, 0.5642] | n/a | n/a | n/a | not run |
| H3K23ac | acf_1kb | 2 | 3 | 0.3971 | 0.2671 | [0.2221, 0.3671] | n/a | n/a | n/a | not run |
| H3K23ac | acf_10kb | 2 | 3 | 0.2723 | 0.2017 | [0.1697, 0.2750] | n/a | n/a | n/a | not run |
| H3K23ac | acf_100kb | 2 | 3 | 0.2221 | 0.1669 | [0.1388, 0.2052] | n/a | n/a | n/a | not run |
| H3K23ac | top1_share | 2 | 3 | 0.1712 | 0.1019 | [0.0818, 0.1494] | n/a | n/a | n/a | not run |
| H3K23ac | gc_slope | 2 | 3 | 15.9525 | 15.1563 | [7.3010, 20.1027] | n/a | n/a | n/a | not run |
| H3K23ac | map_slope | 2 | 3 | -0.5737 | -0.8917 | [-1.1470, -0.5900] | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_25bp | 2 | 3 | 0.0838 | 0.0712 | [0.0712, 0.1132] | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_1kb | 2 | 3 | 0.4786 | 0.3377 | [0.2494, 0.3623] | n/a | n/a | n/a | not run |
| H3K23ac | pearson_log1p_cpm_1kb | 2 | 3 | 0.7698 | 0.6874 | [0.5538, 0.7040] | n/a | n/a | n/a | not run |
| H3K23ac | zero_frac | 2 | 3 | 0.6283 | 0.6748 | [0.5604, 0.6764] | n/a | n/a | n/a | report |
| H3K23ac | q50_cpm | 2 | 3 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K23ac | q90_cpm | 2 | 3 | 2.2855 | 2.1719 | [2.1644, 2.2858] | n/a | n/a | n/a | report |
| H3K23ac | q99_cpm | 2 | 3 | 7.9388 | 5.7460 | [5.1182, 7.4162] | n/a | n/a | n/a | report |
| H3K23ac | q999_cpm | 2 | 3 | 19.3026 | 9.1936 | [7.4102, 15.5800] | n/a | n/a | n/a | report |
| H3K27ac | acf_25bp | 16 | 17 | 0.6647 | 0.5158 | [0.2820, 0.7454] | 0.1381 | 0.038 | 0.223 | pass |
| H3K27ac | acf_100bp | 16 | 17 | 0.4237 | 0.4263 | [0.2415, 0.6848] | 0.0493 | 0.762 | 1.000 | pass |
| H3K27ac | acf_1kb | 16 | 17 | 0.1330 | 0.1854 | [0.1106, 0.4810] | 0.0714 | 0.255 | 0.843 | pass |
| H3K27ac | acf_10kb | 16 | 17 | 0.0611 | 0.1032 | [0.0580, 0.1940] | 0.0276 | 0.219 | 0.785 | pass |
| H3K27ac | acf_100kb | 16 | 17 | 0.0446 | 0.0720 | [0.0312, 0.1016] | 0.0198 | 0.190 | 0.726 | pass |
| H3K27ac | top1_share | 16 | 17 | 0.1502 | 0.1813 | [0.0819, 0.4857] | 0.0350 | 0.785 | 1.000 | pass |
| H3K27ac | gc_slope | 16 | 17 | 6.1451 | 5.4098 | [0.1607, 10.3507] | 2.0361 | 0.293 | 0.885 | pass |
| H3K27ac | map_slope | 16 | 17 | -0.6658 | -0.7054 | [-0.9328, -0.5170] | 0.0444 | 0.568 | 0.993 | pass |
| H3K27ac | w1_log1p_cpm_25bp | 16 | 17 | 0.1371 | 0.1420 | [0.1107, 0.1890] | 0.0061 | 0.981 | 1.000 | pass |
| H3K27ac | w1_log1p_cpm_1kb | 16 | 17 | 0.4343 | 0.4121 | [0.2931, 1.0507] | 0.1646 | 0.253 | 0.840 | pass |
| H3K27ac | pearson_log1p_cpm_1kb | 16 | 17 | 0.4540 | 0.5020 | [0.4006, 0.5678] | 0.0549 | 0.049 | 0.277 | pass |
| H3K27ac | zero_frac | 16 | 17 | 0.7321 | 0.6375 | [0.4890, 0.8134] | n/a | n/a | n/a | report |
| H3K27ac | q50_cpm | 16 | 17 | 0.0000 | 0.0000 | [0.0000, 0.8625] | n/a | n/a | n/a | report |
| H3K27ac | q90_cpm | 16 | 17 | 2.2192 | 1.7041 | [1.1834, 2.2217] | n/a | n/a | n/a | report |
| H3K27ac | q99_cpm | 16 | 17 | 7.0392 | 6.5361 | [4.0758, 11.4513] | n/a | n/a | n/a | report |
| H3K27ac | q999_cpm | 16 | 17 | 17.3003 | 23.1347 | [8.4745, 70.0376] | n/a | n/a | n/a | report |
| H3K27me3 | acf_25bp | 16 | 10 | 0.6090 | 0.2746 | [0.1847, 0.5683] | 0.2964 | 0.003 | 0.019 | fail |
| H3K27me3 | acf_100bp | 16 | 10 | 0.4860 | 0.1969 | [0.1127, 0.5023] | 0.2469 | 0.005 | 0.029 | fail |
| H3K27me3 | acf_1kb | 16 | 10 | 0.2199 | 0.1080 | [0.0430, 0.3474] | 0.0992 | 0.185 | 0.666 | pass |
| H3K27me3 | acf_10kb | 16 | 10 | 0.1552 | 0.0722 | [0.0319, 0.2601] | 0.0573 | 0.286 | 0.828 | pass |
| H3K27me3 | acf_100kb | 16 | 10 | 0.1054 | 0.0457 | [0.0168, 0.1640] | 0.0378 | 0.239 | 0.767 | pass |
| H3K27me3 | top1_share | 16 | 10 | 0.1654 | 0.1226 | [0.0834, 0.2042] | 0.0368 | 0.134 | 0.538 | pass |
| H3K27me3 | gc_slope | 16 | 10 | 9.0745 | 7.6639 | [1.0391, 12.1722] | 3.0577 | 0.186 | 0.667 | pass |
| H3K27me3 | map_slope | 16 | 10 | -0.6610 | -0.6756 | [-0.9469, -0.5640] | 0.0579 | 0.462 | 0.958 | pass |
| H3K27me3 | w1_log1p_cpm_25bp | 16 | 10 | 0.0770 | 0.0698 | [0.0515, 0.1845] | 0.0094 | 0.869 | 1.000 | pass |
| H3K27me3 | w1_log1p_cpm_1kb | 16 | 10 | 0.6523 | 0.1593 | [0.1340, 0.8531] | 0.3959 | 0.009 | 0.057 | fail |
| H3K27me3 | pearson_log1p_cpm_1kb | 16 | 10 | 0.5303 | 0.5456 | [0.4705, 0.6316] | 0.0420 | 0.612 | 0.992 | pass |
| H3K27me3 | zero_frac | 16 | 10 | 0.7865 | 0.7875 | [0.6485, 0.8251] | n/a | n/a | n/a | report |
| H3K27me3 | q50_cpm | 16 | 10 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K27me3 | q90_cpm | 16 | 10 | 2.1869 | 2.6040 | [1.7277, 3.4303] | n/a | n/a | n/a | report |
| H3K27me3 | q99_cpm | 16 | 10 | 8.2965 | 6.6443 | [5.1193, 10.4641] | n/a | n/a | n/a | report |
| H3K27me3 | q999_cpm | 16 | 10 | 15.6626 | 11.6576 | [7.8778, 25.2946] | n/a | n/a | n/a | report |
| H3K36me3 | acf_25bp | 16 | 15 | 0.6905 | 0.4455 | [0.2112, 0.6241] | 0.2077 | 0.003 | 0.021 | fail |
| H3K36me3 | acf_100bp | 16 | 15 | 0.4969 | 0.3160 | [0.1689, 0.5547] | 0.1540 | 0.012 | 0.078 | fail |
| H3K36me3 | acf_1kb | 16 | 15 | 0.2591 | 0.1963 | [0.0793, 0.4498] | 0.0645 | 0.378 | 0.947 | pass |
| H3K36me3 | acf_10kb | 16 | 15 | 0.1901 | 0.1488 | [0.0584, 0.3458] | 0.0371 | 0.626 | 0.998 | pass |
| H3K36me3 | acf_100kb | 16 | 15 | 0.0868 | 0.0788 | [0.0309, 0.1603] | 0.0169 | 0.641 | 0.998 | pass |
| H3K36me3 | top1_share | 16 | 15 | 0.1760 | 0.1315 | [0.0775, 0.2098] | 0.0355 | 0.050 | 0.280 | pass |
| H3K36me3 | gc_slope | 16 | 15 | 5.9887 | 6.8890 | [-0.6191, 10.6283] | 1.4391 | 0.510 | 0.986 | pass |
| H3K36me3 | map_slope | 16 | 15 | -0.6411 | -0.7586 | [-0.9690, -0.5770] | 0.0826 | 0.079 | 0.407 | pass |
| H3K36me3 | w1_log1p_cpm_25bp | 16 | 15 | 0.0935 | 0.0914 | [0.0728, 0.1917] | 0.0114 | 0.805 | 1.000 | pass |
| H3K36me3 | w1_log1p_cpm_1kb | 16 | 15 | 0.6386 | 0.3474 | [0.2484, 0.7364] | 0.3977 | 0.004 | 0.029 | fail |
| H3K36me3 | pearson_log1p_cpm_1kb | 16 | 15 | 0.5249 | 0.5736 | [0.4500, 0.6239] | 0.0697 | 0.061 | 0.333 | pass |
| H3K36me3 | zero_frac | 16 | 15 | 0.8034 | 0.7520 | [0.6007, 0.8217] | n/a | n/a | n/a | report |
| H3K36me3 | q50_cpm | 16 | 15 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K36me3 | q90_cpm | 16 | 15 | 2.1486 | 2.3197 | [1.6475, 2.9668] | n/a | n/a | n/a | report |
| H3K36me3 | q99_cpm | 16 | 15 | 9.2984 | 7.2509 | [3.9000, 11.3922] | n/a | n/a | n/a | report |
| H3K36me3 | q999_cpm | 16 | 15 | 17.3832 | 12.7894 | [7.4448, 21.4834] | n/a | n/a | n/a | report |
| H3K4ac | acf_25bp | 4 | 5 | 0.7729 | 0.5196 | [0.3668, 0.6348] | 0.2466 | 0.048 | 0.349 | pass |
| H3K4ac | acf_100bp | 4 | 5 | 0.5772 | 0.3884 | [0.2825, 0.5132] | 0.1842 | 0.127 | 0.651 | pass |
| H3K4ac | acf_1kb | 4 | 5 | 0.2280 | 0.1854 | [0.1183, 0.3777] | 0.0609 | 0.817 | 1.000 | pass |
| H3K4ac | acf_10kb | 4 | 5 | 0.1550 | 0.1397 | [0.0878, 0.2383] | 0.0380 | 0.794 | 1.000 | pass |
| H3K4ac | acf_100kb | 4 | 5 | 0.1186 | 0.0980 | [0.0687, 0.1457] | 0.0380 | 0.643 | 1.000 | pass |
| H3K4ac | top1_share | 4 | 5 | 0.1512 | 0.1275 | [0.0765, 0.2381] | 0.0398 | 0.563 | 1.000 | pass |
| H3K4ac | gc_slope | 4 | 5 | 12.7600 | 10.7569 | [8.2924, 17.1863] | 3.0853 | 0.778 | 1.000 | pass |
| H3K4ac | map_slope | 4 | 5 | -0.6269 | -0.7443 | [-1.1183, -0.6303] | 0.2268 | 0.103 | 0.548 | pass |
| H3K4ac | w1_log1p_cpm_25bp | 4 | 5 | 0.0969 | 0.1411 | [0.1011, 0.1803] | 0.0419 | 0.135 | 0.667 | pass |
| H3K4ac | w1_log1p_cpm_1kb | 4 | 5 | 0.4754 | 0.4273 | [0.3760, 0.8730] | 0.0797 | 0.929 | 1.000 | pass |
| H3K4ac | pearson_log1p_cpm_1kb | 4 | 5 | 0.6815 | 0.7374 | [0.5575, 0.7493] | 0.0972 | 0.492 | 1.000 | pass |
| H3K4ac | zero_frac | 4 | 5 | 0.7382 | 0.7473 | [0.5745, 0.8121] | n/a | n/a | n/a | report |
| H3K4ac | q50_cpm | 4 | 5 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4ac | q90_cpm | 4 | 5 | 2.2696 | 1.9107 | [1.6686, 1.9933] | n/a | n/a | n/a | report |
| H3K4ac | q99_cpm | 4 | 5 | 8.8521 | 7.6299 | [4.7866, 11.1659] | n/a | n/a | n/a | report |
| H3K4ac | q999_cpm | 4 | 5 | 14.3544 | 13.3523 | [6.9587, 27.1212] | n/a | n/a | n/a | report |
| H3K4me1 | acf_25bp | 16 | 13 | 0.4424 | 0.2824 | [0.0823, 0.5111] | 0.1612 | 0.032 | 0.186 | pass |
| H3K4me1 | acf_100bp | 16 | 13 | 0.2803 | 0.2122 | [0.0677, 0.4854] | 0.0826 | 0.284 | 0.871 | pass |
| H3K4me1 | acf_1kb | 16 | 13 | 0.0674 | 0.1188 | [0.0333, 0.3366] | 0.0474 | 0.436 | 0.971 | pass |
| H3K4me1 | acf_10kb | 16 | 13 | 0.0361 | 0.0543 | [0.0211, 0.1618] | 0.0213 | 0.472 | 0.981 | pass |
| H3K4me1 | acf_100kb | 16 | 13 | 0.0250 | 0.0368 | [0.0072, 0.1000] | 0.0119 | 0.661 | 0.999 | pass |
| H3K4me1 | top1_share | 16 | 13 | 0.2024 | 0.2063 | [0.1013, 0.3454] | 0.0234 | 0.680 | 0.999 | pass |
| H3K4me1 | gc_slope | 16 | 13 | 4.1232 | 4.9359 | [-1.0806, 12.5901] | 1.2454 | 0.766 | 1.000 | pass |
| H3K4me1 | map_slope | 16 | 13 | -0.6710 | -0.7609 | [-1.0934, -0.5330] | 0.1537 | 0.008 | 0.054 | fail |
| H3K4me1 | w1_log1p_cpm_25bp | 16 | 13 | 0.0700 | 0.0613 | [0.0480, 0.1583] | 0.0144 | 0.686 | 0.999 | pass |
| H3K4me1 | w1_log1p_cpm_1kb | 16 | 13 | 0.5969 | 0.4980 | [0.3878, 0.8652] | 0.1420 | 0.203 | 0.747 | pass |
| H3K4me1 | pearson_log1p_cpm_1kb | 16 | 13 | 0.3722 | 0.3849 | [0.3223, 0.4300] | 0.0614 | 0.108 | 0.505 | pass |
| H3K4me1 | zero_frac | 16 | 13 | 0.8733 | 0.8836 | [0.8008, 0.9031] | n/a | n/a | n/a | report |
| H3K4me1 | q50_cpm | 16 | 13 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me1 | q90_cpm | 16 | 13 | 3.9358 | 3.2940 | [0.0000, 5.5975] | n/a | n/a | n/a | report |
| H3K4me1 | q99_cpm | 16 | 13 | 10.1916 | 10.9182 | [6.3686, 15.0587] | n/a | n/a | n/a | report |
| H3K4me1 | q999_cpm | 16 | 13 | 18.5727 | 18.2126 | [9.5530, 40.2557] | n/a | n/a | n/a | report |
| H3K4me2 | acf_25bp | 6 | 6 | 0.7364 | 0.7597 | [0.4433, 0.8374] | 0.1014 | 0.558 | 0.988 | pass |
| H3K4me2 | acf_100bp | 6 | 6 | 0.5987 | 0.6612 | [0.3308, 0.7941] | 0.1199 | 0.541 | 0.988 | pass |
| H3K4me2 | acf_1kb | 6 | 6 | 0.2905 | 0.3839 | [0.1654, 0.5053] | 0.1107 | 0.476 | 0.977 | pass |
| H3K4me2 | acf_10kb | 6 | 6 | 0.0874 | 0.1225 | [0.0655, 0.1442] | 0.0353 | 0.130 | 0.530 | pass |
| H3K4me2 | acf_100kb | 6 | 6 | 0.0671 | 0.0717 | [0.0429, 0.0901] | 0.0121 | 0.732 | 1.000 | pass |
| H3K4me2 | top1_share | 6 | 6 | 0.3147 | 0.3702 | [0.1913, 0.4937] | 0.1100 | 0.320 | 0.870 | pass |
| H3K4me2 | gc_slope | 6 | 6 | 10.7188 | 7.5937 | [4.7648, 8.0377] | 4.1076 | 0.165 | 0.620 | pass |
| H3K4me2 | map_slope | 6 | 6 | -0.5957 | -0.7203 | [-0.9869, -0.4513] | 0.1497 | 0.255 | 0.801 | pass |
| H3K4me2 | w1_log1p_cpm_25bp | 6 | 6 | 0.1211 | 0.1027 | [0.0773, 0.1427] | 0.0199 | 0.450 | 0.962 | pass |
| H3K4me2 | w1_log1p_cpm_1kb | 6 | 6 | 0.7340 | 0.3953 | [0.3390, 0.7696] | 0.4214 | 0.092 | 0.403 | pass |
| H3K4me2 | pearson_log1p_cpm_1kb | 6 | 6 | 0.4577 | 0.4512 | [0.4367, 0.4725] | 0.0436 | 0.289 | 0.835 | pass |
| H3K4me2 | zero_frac | 6 | 6 | 0.7894 | 0.7445 | [0.6451, 0.8398] | n/a | n/a | n/a | report |
| H3K4me2 | q50_cpm | 6 | 6 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me2 | q90_cpm | 6 | 6 | 1.5161 | 1.2036 | [1.1119, 1.8928] | n/a | n/a | n/a | report |
| H3K4me2 | q99_cpm | 6 | 6 | 10.5838 | 13.2395 | [7.3843, 15.5534] | n/a | n/a | n/a | report |
| H3K4me2 | q999_cpm | 6 | 6 | 37.1986 | 43.7614 | [22.4687, 61.6077] | n/a | n/a | n/a | report |
| H3K4me3 | acf_25bp | 16 | 23 | 0.7707 | 0.4287 | [0.1995, 0.6742] | 0.2503 | 0.001 | 0.007 | fail |
| H3K4me3 | acf_100bp | 16 | 23 | 0.6346 | 0.3325 | [0.1551, 0.5875] | 0.1746 | 0.007 | 0.051 | fail |
| H3K4me3 | acf_1kb | 16 | 23 | 0.1853 | 0.1613 | [0.0412, 0.3432] | 0.0616 | 0.265 | 0.841 | pass |
| H3K4me3 | acf_10kb | 16 | 23 | 0.0360 | 0.0278 | [0.0163, 0.0575] | 0.0042 | 0.572 | 0.996 | pass |
| H3K4me3 | acf_100kb | 16 | 23 | 0.0339 | 0.0213 | [0.0077, 0.0473] | 0.0069 | 0.139 | 0.602 | pass |
| H3K4me3 | top1_share | 16 | 23 | 0.4562 | 0.3333 | [0.0963, 0.7564] | 0.0542 | 0.776 | 1.000 | pass |
| H3K4me3 | gc_slope | 16 | 23 | 8.8060 | 6.7344 | [0.1190, 12.3270] | 2.6803 | 0.084 | 0.409 | pass |
| H3K4me3 | map_slope | 16 | 23 | -0.5297 | -0.5878 | [-0.8094, -0.4181] | 0.0838 | 0.055 | 0.294 | pass |
| H3K4me3 | w1_log1p_cpm_25bp | 16 | 23 | 0.1404 | 0.1563 | [0.1072, 0.1936] | 0.0113 | 0.603 | 0.997 | pass |
| H3K4me3 | w1_log1p_cpm_1kb | 16 | 23 | 0.9265 | 0.5731 | [0.4157, 1.2957] | 0.3749 | 0.006 | 0.042 | fail |
| H3K4me3 | pearson_log1p_cpm_1kb | 16 | 23 | 0.3166 | 0.4153 | [0.3294, 0.4891] | 0.0793 | 0.000 | 0.004 | fail |
| H3K4me3 | zero_frac | 16 | 23 | 0.8527 | 0.8125 | [0.6677, 0.9367] | n/a | n/a | n/a | report |
| H3K4me3 | q50_cpm | 16 | 23 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me3 | q90_cpm | 16 | 23 | 1.9222 | 1.7727 | [0.0000, 3.1121] | n/a | n/a | n/a | report |
| H3K4me3 | q99_cpm | 16 | 23 | 7.5986 | 6.1127 | [4.3416, 9.1355] | n/a | n/a | n/a | report |
| H3K4me3 | q999_cpm | 16 | 23 | 77.0626 | 47.9405 | [11.1977, 146.0838] | n/a | n/a | n/a | report |
| H3K79me1 | acf_25bp | 2 | 5 | 0.4961 | 0.2463 | [0.1978, 0.3658] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100bp | 2 | 5 | 0.2980 | 0.1801 | [0.1332, 0.3144] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_1kb | 2 | 5 | 0.0182 | 0.0920 | [0.0559, 0.2243] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_10kb | 2 | 5 | 0.0154 | 0.0768 | [0.0423, 0.1813] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100kb | 2 | 5 | 0.0082 | 0.0462 | [0.0303, 0.0939] | n/a | n/a | n/a | not run |
| H3K79me1 | top1_share | 2 | 5 | 0.2250 | 0.1782 | [0.1236, 0.2211] | n/a | n/a | n/a | not run |
| H3K79me1 | gc_slope | 2 | 5 | 4.3453 | 7.7750 | [6.4822, 17.6762] | n/a | n/a | n/a | not run |
| H3K79me1 | map_slope | 2 | 5 | -0.6517 | -0.7216 | [-0.9276, -0.6199] | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_25bp | 2 | 5 | 0.1007 | 0.0846 | [0.0666, 0.1204] | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_1kb | 2 | 5 | 1.0529 | 0.4922 | [0.3807, 0.6240] | n/a | n/a | n/a | not run |
| H3K79me1 | pearson_log1p_cpm_1kb | 2 | 5 | 0.3225 | 0.5599 | [0.4969, 0.5966] | n/a | n/a | n/a | not run |
| H3K79me1 | zero_frac | 2 | 5 | 0.8923 | 0.8735 | [0.8264, 0.8984] | n/a | n/a | n/a | report |
| H3K79me1 | q50_cpm | 2 | 5 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K79me1 | q90_cpm | 2 | 5 | 2.2136 | 4.3114 | [3.5432, 5.8550] | n/a | n/a | n/a | report |
| H3K79me1 | q99_cpm | 2 | 5 | 13.0703 | 8.6229 | [7.0865, 11.7099] | n/a | n/a | n/a | report |
| H3K79me1 | q999_cpm | 2 | 5 | 21.7663 | 17.2274 | [10.6325, 21.6447] | n/a | n/a | n/a | report |
| H3K79me2 | acf_25bp | 2 | 5 | 0.8219 | 0.7226 | [0.6019, 0.8307] | n/a | n/a | n/a | not run |
| H3K79me2 | acf_100bp | 2 | 5 | 0.6521 | 0.5448 | [0.5312, 0.7475] | n/a | n/a | n/a | not run |
| H3K79me2 | acf_1kb | 2 | 5 | 0.3963 | 0.3798 | [0.2637, 0.6516] | n/a | n/a | n/a | not run |
| H3K79me2 | acf_10kb | 2 | 5 | 0.2732 | 0.2538 | [0.1932, 0.5003] | n/a | n/a | n/a | not run |
| H3K79me2 | acf_100kb | 2 | 5 | 0.1149 | 0.1430 | [0.0750, 0.1951] | n/a | n/a | n/a | not run |
| H3K79me2 | top1_share | 2 | 5 | 0.1989 | 0.1728 | [0.0809, 0.2868] | n/a | n/a | n/a | not run |
| H3K79me2 | gc_slope | 2 | 5 | 6.6535 | 5.0402 | [-0.5450, 16.1752] | n/a | n/a | n/a | not run |
| H3K79me2 | map_slope | 2 | 5 | -0.5861 | -0.7698 | [-0.9396, -0.6034] | n/a | n/a | n/a | not run |
| H3K79me2 | w1_log1p_cpm_25bp | 2 | 5 | 0.1476 | 0.1634 | [0.1302, 0.1801] | n/a | n/a | n/a | not run |
| H3K79me2 | w1_log1p_cpm_1kb | 2 | 5 | 0.8641 | 0.7042 | [0.5557, 0.7681] | n/a | n/a | n/a | not run |
| H3K79me2 | pearson_log1p_cpm_1kb | 2 | 5 | 0.5784 | 0.5580 | [0.4489, 0.6107] | n/a | n/a | n/a | not run |
| H3K79me2 | zero_frac | 2 | 5 | 0.6692 | 0.6241 | [0.3806, 0.7157] | n/a | n/a | n/a | report |
| H3K79me2 | q50_cpm | 2 | 5 | 0.0000 | 0.0000 | [0.0000, 0.6117] | n/a | n/a | n/a | report |
| H3K79me2 | q90_cpm | 2 | 5 | 2.1104 | 1.7130 | [1.4678, 1.8897] | n/a | n/a | n/a | report |
| H3K79me2 | q99_cpm | 2 | 5 | 9.1333 | 6.3395 | [4.0307, 13.6685] | n/a | n/a | n/a | report |
| H3K79me2 | q999_cpm | 2 | 5 | 22.3254 | 20.9204 | [8.2454, 30.8355] | n/a | n/a | n/a | report |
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
| H3K9me3 | acf_25bp | 16 | 13 | 0.6006 | 0.3243 | [0.1754, 0.5948] | 0.2440 | 0.002 | 0.017 | fail |
| H3K9me3 | acf_100bp | 16 | 13 | 0.4175 | 0.2240 | [0.1049, 0.4905] | 0.1572 | 0.043 | 0.262 | pass |
| H3K9me3 | acf_1kb | 16 | 13 | 0.0885 | 0.1041 | [0.0473, 0.2033] | 0.0766 | 0.099 | 0.509 | pass |
| H3K9me3 | acf_10kb | 16 | 13 | 0.0432 | 0.0577 | [0.0310, 0.1095] | 0.0184 | 0.354 | 0.948 | pass |
| H3K9me3 | acf_100kb | 16 | 13 | 0.0224 | 0.0358 | [0.0159, 0.0609] | 0.0141 | 0.211 | 0.793 | pass |
| H3K9me3 | top1_share | 16 | 13 | 0.1205 | 0.0982 | [0.0614, 0.1273] | 0.0244 | 0.013 | 0.097 | fail |
| H3K9me3 | gc_slope | 16 | 13 | -1.0738 | 0.1892 | [-3.2596, 10.0397] | 3.7541 | 0.013 | 0.100 | pass |
| H3K9me3 | map_slope | 16 | 13 | -0.5925 | -0.5124 | [-0.7693, -0.3308] | 0.0672 | 0.287 | 0.893 | pass |
| H3K9me3 | w1_log1p_cpm_25bp | 16 | 13 | 0.1143 | 0.1365 | [0.1115, 0.1918] | 0.0244 | 0.109 | 0.535 | pass |
| H3K9me3 | w1_log1p_cpm_1kb | 16 | 13 | 0.3257 | 0.2044 | [0.1622, 0.2947] | 0.2638 | 0.001 | 0.009 | fail |
| H3K9me3 | pearson_log1p_cpm_1kb | 16 | 13 | 0.3435 | 0.4660 | [0.3437, 0.5282] | 0.0787 | 0.029 | 0.193 | pass |
| H3K9me3 | zero_frac | 16 | 13 | 0.6991 | 0.6904 | [0.5283, 0.7741] | n/a | n/a | n/a | report |
| H3K9me3 | q50_cpm | 16 | 13 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K9me3 | q90_cpm | 16 | 13 | 2.3961 | 2.0579 | [1.7024, 2.5620] | n/a | n/a | n/a | report |
| H3K9me3 | q99_cpm | 16 | 13 | 6.7045 | 5.5914 | [3.9234, 7.2531] | n/a | n/a | n/a | report |
| H3K9me3 | q999_cpm | 16 | 13 | 11.8346 | 9.3165 | [5.0494, 13.4380] | n/a | n/a | n/a | report |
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
| H4K5ac | acf_25bp | 2 | 3 | 0.8486 | 0.7395 | [0.6012, 0.8349] | n/a | n/a | n/a | not run |
| H4K5ac | acf_100bp | 2 | 3 | 0.3721 | 0.6186 | [0.3380, 0.7008] | n/a | n/a | n/a | not run |
| H4K5ac | acf_1kb | 2 | 3 | 0.1441 | 0.2216 | [0.1671, 0.4985] | n/a | n/a | n/a | not run |
| H4K5ac | acf_10kb | 2 | 3 | 0.0967 | 0.1624 | [0.1009, 0.3231] | n/a | n/a | n/a | not run |
| H4K5ac | acf_100kb | 2 | 3 | 0.0714 | 0.1254 | [0.0681, 0.2078] | n/a | n/a | n/a | not run |
| H4K5ac | top1_share | 2 | 3 | 0.1126 | 0.0920 | [0.0684, 0.2274] | n/a | n/a | n/a | not run |
| H4K5ac | gc_slope | 2 | 3 | 8.0125 | 8.0645 | [5.6736, 8.2147] | n/a | n/a | n/a | not run |
| H4K5ac | map_slope | 2 | 3 | -0.7950 | -0.8909 | [-1.1524, -0.6667] | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_25bp | 2 | 3 | 0.0946 | 0.1712 | [0.1403, 0.1830] | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_1kb | 2 | 3 | 0.2313 | 0.5994 | [0.5915, 1.0597] | n/a | n/a | n/a | not run |
| H4K5ac | pearson_log1p_cpm_1kb | 2 | 3 | 0.6350 | 0.6315 | [0.4879, 0.6318] | n/a | n/a | n/a | not run |
| H4K5ac | zero_frac | 2 | 3 | 0.6384 | 0.5726 | [0.4062, 0.6887] | n/a | n/a | n/a | report |
| H4K5ac | q50_cpm | 2 | 3 | 0.0000 | 0.0000 | [0.0000, 0.4270] | n/a | n/a | n/a | report |
| H4K5ac | q90_cpm | 2 | 3 | 2.2473 | 1.8977 | [1.5887, 1.9984] | n/a | n/a | n/a | report |
| H4K5ac | q99_cpm | 2 | 3 | 5.8127 | 5.0240 | [3.9182, 9.5954] | n/a | n/a | n/a | report |
| H4K5ac | q999_cpm | 2 | 3 | 11.4743 | 9.0432 | [6.4550, 26.0851] | n/a | n/a | n/a | report |
| H4K8ac | acf_25bp | 2 | 4 | 0.9066 | 0.6450 | [0.6356, 0.7505] | n/a | n/a | n/a | not run |
| H4K8ac | acf_100bp | 2 | 4 | 0.7094 | 0.4647 | [0.4077, 0.5568] | n/a | n/a | n/a | not run |
| H4K8ac | acf_1kb | 2 | 4 | 0.3335 | 0.2121 | [0.1580, 0.2452] | n/a | n/a | n/a | not run |
| H4K8ac | acf_10kb | 2 | 4 | 0.2262 | 0.1565 | [0.1143, 0.1633] | n/a | n/a | n/a | not run |
| H4K8ac | acf_100kb | 2 | 4 | 0.1795 | 0.1179 | [0.0893, 0.1251] | n/a | n/a | n/a | not run |
| H4K8ac | top1_share | 2 | 4 | 0.2283 | 0.1145 | [0.0725, 0.1568] | n/a | n/a | n/a | not run |
| H4K8ac | gc_slope | 2 | 4 | 18.7617 | 18.9173 | [8.9152, 20.3868] | n/a | n/a | n/a | not run |
| H4K8ac | map_slope | 2 | 4 | -0.5021 | -0.6656 | [-0.7427, -0.6037] | n/a | n/a | n/a | not run |
| H4K8ac | w1_log1p_cpm_25bp | 2 | 4 | 0.0875 | 0.0892 | [0.0592, 0.1757] | n/a | n/a | n/a | not run |
| H4K8ac | w1_log1p_cpm_1kb | 2 | 4 | 0.6284 | 0.2339 | [0.1724, 0.3920] | n/a | n/a | n/a | not run |
| H4K8ac | pearson_log1p_cpm_1kb | 2 | 4 | 0.6805 | 0.7712 | [0.7636, 0.7729] | n/a | n/a | n/a | not run |
| H4K8ac | zero_frac | 2 | 4 | 0.7265 | 0.6964 | [0.4748, 0.7318] | n/a | n/a | n/a | report |
| H4K8ac | q50_cpm | 2 | 4 | 0.0000 | 0.0000 | [0.0000, 0.5152] | n/a | n/a | n/a | report |
| H4K8ac | q90_cpm | 2 | 4 | 1.8826 | 2.7118 | [1.9457, 3.1108] | n/a | n/a | n/a | report |
| H4K8ac | q99_cpm | 2 | 4 | 9.5368 | 5.8403 | [3.8913, 6.8097] | n/a | n/a | n/a | report |
| H4K8ac | q999_cpm | 2 | 4 | 27.9557 | 11.1405 | [6.8674, 18.5434] | n/a | n/a | n/a | report |
| H4K91ac | acf_25bp | 2 | 4 | 0.8465 | 0.7376 | [0.5907, 0.8192] | n/a | n/a | n/a | not run |
| H4K91ac | acf_100bp | 2 | 4 | 0.6386 | 0.4896 | [0.4674, 0.6075] | n/a | n/a | n/a | not run |
| H4K91ac | acf_1kb | 2 | 4 | 0.2889 | 0.2298 | [0.1818, 0.4321] | n/a | n/a | n/a | not run |
| H4K91ac | acf_10kb | 2 | 4 | 0.1934 | 0.1629 | [0.1327, 0.2790] | n/a | n/a | n/a | not run |
| H4K91ac | acf_100kb | 2 | 4 | 0.1475 | 0.1197 | [0.0980, 0.1706] | n/a | n/a | n/a | not run |
| H4K91ac | top1_share | 2 | 4 | 0.1377 | 0.1075 | [0.0818, 0.2481] | n/a | n/a | n/a | not run |
| H4K91ac | gc_slope | 2 | 4 | 13.4674 | 13.1796 | [8.0188, 20.3930] | n/a | n/a | n/a | not run |
| H4K91ac | map_slope | 2 | 4 | -0.5675 | -0.7458 | [-1.1728, -0.6870] | n/a | n/a | n/a | not run |
| H4K91ac | w1_log1p_cpm_25bp | 2 | 4 | 0.0908 | 0.1396 | [0.0926, 0.1629] | n/a | n/a | n/a | not run |
| H4K91ac | w1_log1p_cpm_1kb | 2 | 4 | 0.3980 | 0.4449 | [0.2813, 0.7979] | n/a | n/a | n/a | not run |
| H4K91ac | pearson_log1p_cpm_1kb | 2 | 4 | 0.6960 | 0.7309 | [0.5394, 0.7466] | n/a | n/a | n/a | not run |
| H4K91ac | zero_frac | 2 | 4 | 0.6368 | 0.6546 | [0.5274, 0.7479] | n/a | n/a | n/a | report |
| H4K91ac | q50_cpm | 2 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H4K91ac | q90_cpm | 2 | 4 | 2.2700 | 2.3466 | [2.1417, 2.3530] | n/a | n/a | n/a | report |
| H4K91ac | q99_cpm | 2 | 4 | 7.0109 | 6.1522 | [4.7915, 10.0310] | n/a | n/a | n/a | report |
| H4K91ac | q999_cpm | 2 | 4 | 14.2226 | 10.3773 | [7.4411, 29.8580] | n/a | n/a | n/a | report |
| chipseq-control | acf_25bp | 16 | 35 | 0.2623 | 0.1672 | [0.0673, 0.3701] | 0.1390 | 0.001 | 0.007 | fail |
| chipseq-control | acf_100bp | 16 | 35 | 0.1205 | 0.0955 | [0.0531, 0.2309] | 0.0880 | 0.008 | 0.060 | fail |
| chipseq-control | acf_1kb | 16 | 35 | 0.0162 | 0.0252 | [0.0185, 0.0749] | 0.0154 | 0.003 | 0.023 | fail |
| chipseq-control | acf_10kb | 16 | 35 | 0.0127 | 0.0201 | [0.0144, 0.0588] | 0.0118 | 0.006 | 0.042 | fail |
| chipseq-control | acf_100kb | 16 | 35 | 0.0064 | 0.0129 | [0.0071, 0.0433] | 0.0091 | 0.007 | 0.049 | fail |
| chipseq-control | top1_share | 16 | 35 | 0.1118 | 0.0867 | [0.0725, 0.1122] | 0.0278 | 0.000 | 0.003 | fail |
| chipseq-control | gc_slope | 16 | 35 | 1.5221 | 0.2922 | [-2.8827, 8.0285] | 1.0984 | 0.647 | 0.999 | pass |
| chipseq-control | map_slope | 16 | 35 | -0.6354 | -0.7205 | [-0.9137, -0.4723] | 0.0898 | 0.031 | 0.188 | pass |
| chipseq-control | w1_log1p_cpm_25bp | 16 | 35 | 0.1280 | 0.1147 | [0.0959, 0.1688] | 0.0135 | 0.296 | 0.891 | pass |
| chipseq-control | w1_log1p_cpm_1kb | 16 | 35 | 0.1441 | 0.1662 | [0.1144, 0.2539] | 0.1374 | 0.019 | 0.123 | pass |
| chipseq-control | pearson_log1p_cpm_1kb | 16 | 35 | 0.4589 | 0.6092 | [0.5007, 0.6599] | 0.1534 | 0.000 | 0.003 | fail |
| chipseq-control | zero_frac | 16 | 35 | 0.8007 | 0.7348 | [0.6529, 0.8162] | n/a | n/a | n/a | report |
| chipseq-control | q50_cpm | 16 | 35 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| chipseq-control | q90_cpm | 16 | 35 | 2.8401 | 2.2993 | [1.6911, 3.4638] | n/a | n/a | n/a | report |
| chipseq-control | q99_cpm | 16 | 35 | 7.0894 | 5.0934 | [3.7246, 6.9276] | n/a | n/a | n/a | report |
| chipseq-control | q999_cpm | 16 | 35 | 10.1827 | 7.5970 | [5.7003, 10.8883] | n/a | n/a | n/a | report |

| assay | syn peak log SD | real peak log SD | syn background log SD | real background log SD |
|---|---|---|---|---|
| ATAC-seq | 0.553 | 0.429 | 0.437 | 0.142 |
| DNase-seq | 0.490 | 0.325 | 0.881 | 0.208 |
| H2AFZ | 0.042 | 0.337 | 0.000 | 0.202 |
| H2AK5ac | 0.591 | 0.376 | 0.802 | 0.439 |
| H2AK9ac | n/a | n/a | n/a | n/a |
| H2BK12ac | 0.064 | 0.358 | 0.145 | 0.405 |
| H2BK15ac | n/a | n/a | n/a | n/a |
| H2BK5ac | 0.681 | 0.589 | 0.979 | 0.364 |
| H3K14ac | 0.393 | 0.193 | 0.634 | 0.245 |
| H3K23ac | 0.170 | 0.241 | 0.124 | 0.142 |
| H3K27ac | 0.759 | 0.550 | 0.878 | 0.545 |
| H3K27me3 | 0.550 | 0.450 | 0.827 | 0.430 |
| H3K36me3 | 0.568 | 0.445 | 0.780 | 0.473 |
| H3K4ac | 0.621 | 0.523 | 0.818 | 0.396 |
| H3K4me1 | 0.671 | 0.543 | 1.021 | 0.522 |
| H3K4me2 | 0.803 | 0.431 | 1.842 | 0.485 |
| H3K4me3 | 0.830 | 0.696 | 0.908 | 0.627 |
| H3K79me1 | 0.419 | 0.269 | 0.258 | 0.359 |
| H3K79me2 | 0.682 | 0.615 | 1.543 | 0.613 |
| H3K9me1 | n/a | n/a | n/a | n/a |
| H3K9me2 | n/a | n/a | n/a | n/a |
| H3K9me3 | 0.480 | 0.360 | 0.367 | 0.183 |
| H4K20me1 | n/a | n/a | n/a | n/a |
| H4K5ac | 0.272 | 0.734 | 0.218 | 0.643 |
| H4K8ac | 0.267 | 0.302 | 0.644 | 0.263 |
| H4K91ac | 0.188 | 0.550 | 0.272 | 0.405 |
| chipseq-control | 0.114 | 0.167 | 0.074 | 0.117 |

| cell (assay, run type, read length, lab, platform) | support | syn | gated share | checked by nearest settings |
|---|---|---|---|---|
| ATAC-seq, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | in | 2 | 1.000 | exact |
| DNase-seq, paired-ended, 76, John Stamatoyannopoulos, UW, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H3K27ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
| H3K36me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K4me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H2AFZ, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2AK5ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2AK9ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2BK120ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2BK12ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2BK15ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H2BK20ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2BK5ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K14ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K18ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K23ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K23me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K4ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K4me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K56ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K79me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K79me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K9ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K9me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3T11ph, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H4K12ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H4K20me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H4K5ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H4K8ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H4K91ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| chipseq-control, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | in | 1 | 1.000 | exact |
| ATAC-seq, single-ended, 75.0, Joseph Costello, UCSF, NTR:0004974 | in | 1 | 1.000 | exact |
| ATAC-seq, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002001 | in | 1 | 1.000 | exact |
| ATAC-seq, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | in | 1 | 1.000 | exact |
| ATAC-seq, single-ended, 100.0, Peggy Farnham, USC, OBI:0002000 | in | 1 | 1.000 | exact |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0002001 | in | 1 | 1.000 | exact |
| DNase-seq, paired-ended, 76.0, John Stamatoyannopoulos, UW, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0000703,OBI:0002128 | in | 2 | 1.000 | exact |
| DNase-seq, single-ended, 76.0, John Stamatoyannopoulos, UW, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0002000 | in | 2 | 1.000 | exact |
| DNase-seq, paired-ended, 75.0, John Stamatoyannopoulos, UW, OBI:0000703 | extrapolation | 1 | 1.000 | nearest settings |
| H2AFZ, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H2AFZ, paired-ended, 101.0, Bradley Bernstein, Broad, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H2AK5ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H2AK5ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H2AK9ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H2AK9ac, paired-ended, 101.0, Joseph Costello, UCSF, NTR:0004974 | extrapolation | 1 | 1.000 | nearest settings |
| H2BK12ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H2BK12ac, paired-ended, 36.0, Bing Ren, UCSD, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H2BK12ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H2BK12ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H2BK15ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H2BK5ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H2BK5ac, single-ended, 36.0, Michael Snyder, Stanford, OBI:0002001 | in | 1 | 1.000 | exact |
| H2BK5ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H2BK5ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H2BK5ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K14ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K14ac, single-ended, 101.0, Peggy Farnham, USC, OBI:0002001 | extrapolation | 1 | 1.000 | nearest settings |
| H3K23ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K23ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 3 | 1.000 | exact |
| H3K27ac, paired-ended, 101.0, John Stamatoyannopoulos, UW, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27ac, single-ended, 101.0, Michael Snyder, Stanford, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27ac, single-ended, 30.0, Bing Ren, UCSD, OBI:0002001 | in | 2 | 1.000 | exact |
| H3K27ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K27ac, single-ended, 101.0, Bing Ren, UCSD, NTR:0004974 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27ac, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K27ac, single-ended, 50.0, Joseph Costello, UCSF, OBI:0002000 | in | 1 | 1.000 | exact |
| H3K27ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K27ac, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27ac, paired-ended, 150.0, Bing Ren, UCSD, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K27me3, paired-ended, 75.0, Michael Snyder, Stanford, OBI:0002001 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27me3, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H3K27me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 2 | 1.000 | exact |
| H3K27me3, single-ended, 76.0, Peggy Farnham, USC, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K27me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 3 | 1.000 | exact |
| H3K27me3, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27me3, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27me3, paired-ended, 75.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27me3, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K36me3, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K36me3, single-ended, 76.0, Joseph Costello, UCSF, OBI:0002049 | in | 1 | 1.000 | exact |
| H3K36me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K36me3, single-ended, 36.0, Bradley Bernstein, Broad, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K36me3, single-ended, 100.0, John Stamatoyannopoulos, UW, NTR:0004974 | extrapolation | 1 | 1.000 | nearest settings |
| H3K36me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 2 | 1.000 | exact |
| H3K36me3, paired-ended, 50.0, Bing Ren, UCSD, OBI:0002001 | extrapolation | 1 | 1.000 | nearest settings |
| H3K36me3, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K36me3, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H3K36me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K36me3, paired-ended, 50.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K36me3, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H3K36me3, paired-ended, 50.0, John Stamatoyannopoulos, UW, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K4ac, paired-ended, 76.0, Joseph Costello, UCSF, OBI:0002001 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K4ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me1, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K4me1, single-ended, 101.0, Peggy Farnham, USC, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K4me1, paired-ended, 76.0, Joseph Costello, UCSF, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me1, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 3 | 1.000 | nearest settings |
| H3K4me1, single-ended, 75.0, Bing Ren, UCSD, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K4me1, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H3K4me1, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K4me1, paired-ended, 36.0, Bradley Bernstein, Broad, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me1, paired-ended, 150.0, Joseph Costello, UCSF, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 1 | 1.000 | exact |
| H3K4me1, single-ended, 150.0, Michael Snyder, Stanford, OBI:0000703 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me1, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H3K4me2, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 3 | 1.000 | exact |
| H3K4me2, paired-ended, 75.0, John Stamatoyannopoulos, UW, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me2, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H3K4me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K4me3, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
| H3K4me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 4 | 1.000 | exact |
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
| H3K9me1, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K9me2, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me2, single-ended, 150.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 2 | 1.000 | exact |
| H3K9me3, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 4 | 1.000 | nearest settings |
| H3K9me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K9me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K9me3, paired-ended, 50.0, Joseph Costello, UCSF, OBI:0002001 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 2 | 1.000 | exact |
| H3K9me3, paired-ended, 101.0, Bradley Bernstein, Broad, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me3, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me3, paired-ended, 76.0, Michael Snyder, Stanford, NTR:0004974 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me3, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H4K20me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 1 | 1.000 | exact |
| H4K5ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H4K5ac, single-ended, 76.0, Bing Ren, UCSD, OBI:0002002 | in | 1 | 1.000 | exact |
| H4K8ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H4K8ac, single-ended, 150.0, John Stamatoyannopoulos, UW, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H4K91ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H4K91ac, single-ended, 150.0, Joseph Costello, UCSF, OBI:0002001 | extrapolation | 1 | 1.000 | nearest settings |
| chipseq-control, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 2 | 1.000 | exact |
| chipseq-control, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | in | 4 | 1.000 | exact |
| chipseq-control, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 2 | 1.000 | exact |
| chipseq-control, single-ended, 76.0, Joseph Costello, UCSF, OBI:0002049 | in | 1 | 1.000 | exact |
| chipseq-control, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 3 | 1.000 | exact |
| chipseq-control, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| chipseq-control, single-ended, 100.0, Bradley Bernstein, Broad, OBI:0002049 | in | 1 | 1.000 | exact |
| chipseq-control, paired-ended, 101.0, Bradley Bernstein, Broad, OBI:0000703 | extrapolation | 1 | 1.000 | nearest settings |

Effects: depth0.50 not run, depth0.25 not run, depth0.125 not run, nodedup not run, mapq0 not run, readlen not run, runtype not run.
Gate detail: failing assays ['DNase-seq', 'H3K27me3', 'H3K36me3', 'H3K4me1', 'H3K4me3', 'H3K9me3', 'chipseq-control']; missing high-weight ['DNase-seq']; short cells 0; failed components none; untested components none; unwired none.
Nearest settings (D27): 0.432 of tracks gated against real tracks at the nearest settings (63 cells; relaxed axes {'read length': 53, 'run type': 61}).

Ungated share: 0.000 (86 extrapolation cells)
Calibration: calibrated (qc2 calibrated, count model calibrated, effects not run)
Assays passing: 1 of 8 high-weight; 2 of 27 all
Gate: incomplete
