# QC v2 (set-level rule)

Synthetic `/project/compbio-lab/mfa76/t412/covfx_work/ablation/v5_no_dedup/tables/synth` against real `/project/compbio-lab/mfa76/t412/data/tables/eic_v1_3_2_c3` (uniform layer, fold of 15 experiments excluded), chromosomes chr21, seed 0, calibration `/project/compbio-lab/mfa76/t412/v6_work/C13s/calibration/qc2_calibration.json` (alpha 0.1). Per assay, the set of synthetic tracks is compared with the set of real training tracks, both thinned to the set depth; a statistic fails when its min-p adjusted p <= alpha.

| assay | high-weight | syn | gated | real | set log2 depth | validity | marginals | correlation | count model | pass |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | no | 6 | 6 | 4 | 24.25 | pass | pass | pass | fail | fail |
| DNase-seq | yes | 10 | 10 | 16 | 23.75 | pass | fail | fail | fail | fail |
| H2AFZ | no | 2 | 2 | 5 | 23.50 | pass | not run | not run | fail | fail |
| H2AK5ac | no | 2 | 2 | 4 | 23.75 | pass | not run | not run | fail | fail |
| H2AK9ac | no | 2 | 2 | 1 | 23.75 | pass | not run | not run | fail | fail |
| H2BK12ac | no | 4 | 4 | 4 | 23.25 | pass | pass | pass | fail | fail |
| H2BK15ac | no | 2 | 2 | 2 | 23.75 | pass | not run | not run | fail | fail |
| H2BK5ac | no | 6 | 6 | 4 | 23.50 | pass | pass | pass | fail | fail |
| H3K14ac | no | 2 | 2 | 4 | 22.75 | pass | not run | not run | fail | fail |
| H3K23ac | no | 2 | 2 | 2 | 24.50 | pass | not run | not run | fail | fail |
| H3K27ac | yes | 16 | 16 | 17 | 22.25 | pass | pass | pass | pass | pass |
| H3K27me3 | yes | 16 | 16 | 10 | 22.25 | pass | fail | pass | pass | fail |
| H3K36me3 | yes | 16 | 16 | 15 | 23.00 | pass | pass | pass | pass | pass |
| H3K4ac | no | 4 | 4 | 4 | 24.25 | pass | pass | pass | pass | pass |
| H3K4me1 | yes | 16 | 16 | 13 | 22.25 | pass | pass | pass | pass | pass |
| H3K4me2 | no | 6 | 6 | 7 | 22.25 | pass | pass | pass | fail | fail |
| H3K4me3 | yes | 16 | 16 | 23 | 22.50 | pass | fail | pass | pass | fail |
| H3K79me1 | no | 2 | 2 | 5 | 24.00 | pass | not run | not run | pass | fail |
| H3K79me2 | no | 2 | 2 | 5 | 24.75 | pass | not run | not run | fail | fail |
| H3K9me1 | no | 2 | 2 | 2 | 24.25 | pass | not run | not run | pass | fail |
| H3K9me2 | no | 2 | 2 | 1 | 23.75 | pass | not run | not run | fail | fail |
| H3K9me3 | yes | 16 | 16 | 13 | 23.00 | pass | fail | pass | pass | fail |
| H4K20me1 | no | 2 | 2 | 2 | 22.50 | pass | not run | not run | fail | fail |
| H4K5ac | no | 2 | 2 | 3 | 23.50 | pass | not run | not run | pass | fail |
| H4K8ac | no | 2 | 2 | 4 | 23.50 | pass | not run | not run | pass | fail |
| H4K91ac | no | 2 | 2 | 3 | 24.25 | pass | not run | not run | pass | fail |
| chipseq-control | yes | 16 | 16 | 35 | 23.50 | pass | fail | pass | fail | fail |

| assay | statistic | n syn | n real | syn median | real median | real 5-95 % | set distance | p | adjusted p | status |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | acf_25bp | 6 | 4 | 0.5953 | 0.4902 | [0.4498, 0.6506] | 0.1267 | 0.381 | 0.924 | pass |
| ATAC-seq | acf_100bp | 6 | 4 | 0.3815 | 0.4114 | [0.3258, 0.4592] | 0.0769 | 0.490 | 0.986 | pass |
| ATAC-seq | acf_1kb | 6 | 4 | 0.1336 | 0.1632 | [0.1181, 0.2152] | 0.0410 | 0.538 | 0.995 | pass |
| ATAC-seq | acf_10kb | 6 | 4 | 0.0643 | 0.0828 | [0.0570, 0.0977] | 0.0139 | 0.343 | 0.886 | pass |
| ATAC-seq | acf_100kb | 6 | 4 | 0.0417 | 0.0599 | [0.0299, 0.0693] | 0.0125 | 0.281 | 0.848 | pass |
| ATAC-seq | top1_share | 6 | 4 | 0.0941 | 0.1185 | [0.0786, 0.1888] | 0.0290 | 0.619 | 1.000 | pass |
| ATAC-seq | gc_slope | 6 | 4 | 3.6422 | 4.4988 | [3.2518, 5.0204] | 1.5816 | 0.633 | 1.000 | pass |
| ATAC-seq | map_slope | 6 | 4 | -0.3006 | 0.0211 | [-0.0496, 0.0664] | 0.3790 | 0.014 | 0.105 | pass |
| ATAC-seq | w1_log1p_cpm_25bp | 6 | 4 | 0.0650 | 0.0447 | [0.0439, 0.0751] | 0.0242 | 0.367 | 0.910 | pass |
| ATAC-seq | w1_log1p_cpm_1kb | 6 | 4 | 0.2449 | 0.1526 | [0.1227, 0.1888] | 0.1046 | 0.267 | 0.833 | pass |
| ATAC-seq | pearson_log1p_cpm_1kb | 6 | 4 | 0.6984 | 0.7218 | [0.6895, 0.7480] | 0.1131 | 0.524 | 0.995 | pass |
| ATAC-seq | zero_frac | 6 | 4 | 0.4786 | 0.4771 | [0.4271, 0.4997] | n/a | n/a | n/a | report |
| ATAC-seq | q50_cpm | 6 | 4 | 0.7747 | 0.7052 | [0.6954, 0.7469] | n/a | n/a | n/a | report |
| ATAC-seq | q90_cpm | 6 | 4 | 1.5884 | 1.7951 | [1.4202, 2.1181] | n/a | n/a | n/a | report |
| ATAC-seq | q99_cpm | 6 | 4 | 4.3932 | 4.3857 | [3.5876, 5.4546] | n/a | n/a | n/a | report |
| ATAC-seq | q999_cpm | 6 | 4 | 10.7645 | 14.9732 | [8.7213, 26.1424] | n/a | n/a | n/a | report |
| DNase-seq | acf_25bp | 10 | 16 | 0.8248 | 0.5423 | [0.3604, 0.6696] | 0.2553 | 0.000 | 0.003 | fail |
| DNase-seq | acf_100bp | 10 | 16 | 0.7414 | 0.4457 | [0.3000, 0.5571] | 0.2554 | 0.000 | 0.003 | fail |
| DNase-seq | acf_1kb | 10 | 16 | 0.3727 | 0.1487 | [0.0935, 0.2860] | 0.1614 | 0.000 | 0.003 | fail |
| DNase-seq | acf_10kb | 10 | 16 | 0.1870 | 0.0654 | [0.0410, 0.1671] | 0.0746 | 0.001 | 0.005 | fail |
| DNase-seq | acf_100kb | 10 | 16 | 0.1461 | 0.0420 | [0.0240, 0.1140] | 0.0696 | 0.000 | 0.003 | fail |
| DNase-seq | top1_share | 10 | 16 | 0.3126 | 0.2090 | [0.1103, 0.3245] | 0.0726 | 0.093 | 0.295 | pass |
| DNase-seq | gc_slope | 10 | 16 | 12.9370 | 3.7725 | [1.0406, 5.9018] | 7.5472 | 0.000 | 0.003 | fail |
| DNase-seq | map_slope | 10 | 16 | -0.6301 | -0.7164 | [-0.8855, -0.5590] | 0.0844 | 0.080 | 0.266 | pass |
| DNase-seq | w1_log1p_cpm_25bp | 10 | 16 | 0.1236 | 0.0651 | [0.0410, 0.1138] | 0.0477 | 0.011 | 0.046 | fail |
| DNase-seq | w1_log1p_cpm_1kb | 10 | 16 | 0.9500 | 0.2206 | [0.1619, 0.3167] | 0.6367 | 0.001 | 0.005 | fail |
| DNase-seq | pearson_log1p_cpm_1kb | 10 | 16 | 0.5358 | 0.6352 | [0.5727, 0.6963] | 0.0816 | 0.006 | 0.027 | fail |
| DNase-seq | zero_frac | 10 | 16 | 0.7025 | 0.5963 | [0.5518, 0.6955] | n/a | n/a | n/a | report |
| DNase-seq | q50_cpm | 10 | 16 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| DNase-seq | q90_cpm | 10 | 16 | 1.6899 | 1.9930 | [1.2217, 2.0777] | n/a | n/a | n/a | report |
| DNase-seq | q99_cpm | 10 | 16 | 9.7240 | 6.5006 | [5.0530, 8.9725] | n/a | n/a | n/a | report |
| DNase-seq | q999_cpm | 10 | 16 | 42.9600 | 29.8204 | [12.8887, 50.9833] | n/a | n/a | n/a | report |
| H2AFZ | acf_25bp | 2 | 5 | 0.9154 | 0.5117 | [0.4304, 0.7240] | n/a | n/a | n/a | not run |
| H2AFZ | acf_100bp | 2 | 5 | 0.7153 | 0.4488 | [0.2825, 0.5278] | n/a | n/a | n/a | not run |
| H2AFZ | acf_1kb | 2 | 5 | 0.2879 | 0.2072 | [0.0919, 0.2960] | n/a | n/a | n/a | not run |
| H2AFZ | acf_10kb | 2 | 5 | 0.1081 | 0.1075 | [0.0573, 0.1902] | n/a | n/a | n/a | not run |
| H2AFZ | acf_100kb | 2 | 5 | 0.0688 | 0.0638 | [0.0352, 0.1320] | n/a | n/a | n/a | not run |
| H2AFZ | top1_share | 2 | 5 | 0.2747 | 0.1402 | [0.0961, 0.1810] | n/a | n/a | n/a | not run |
| H2AFZ | gc_slope | 2 | 5 | 11.9889 | 3.1351 | [0.6076, 16.6364] | n/a | n/a | n/a | not run |
| H2AFZ | map_slope | 2 | 5 | -0.6223 | -0.8775 | [-0.9340, -0.6497] | n/a | n/a | n/a | not run |
| H2AFZ | w1_log1p_cpm_25bp | 2 | 5 | 0.1369 | 0.1046 | [0.0836, 0.1566] | n/a | n/a | n/a | not run |
| H2AFZ | w1_log1p_cpm_1kb | 2 | 5 | 0.9179 | 0.2923 | [0.2396, 0.5900] | n/a | n/a | n/a | not run |
| H2AFZ | pearson_log1p_cpm_1kb | 2 | 5 | 0.4955 | 0.5715 | [0.3696, 0.5911] | n/a | n/a | n/a | not run |
| H2AFZ | zero_frac | 2 | 5 | 0.6920 | 0.6378 | [0.4908, 0.7063] | n/a | n/a | n/a | report |
| H2AFZ | q50_cpm | 2 | 5 | 0.0000 | 0.0000 | [0.0000, 0.5802] | n/a | n/a | n/a | report |
| H2AFZ | q90_cpm | 2 | 5 | 1.8145 | 2.1864 | [1.5756, 2.8212] | n/a | n/a | n/a | report |
| H2AFZ | q99_cpm | 2 | 5 | 8.8062 | 5.4660 | [5.1331, 8.0707] | n/a | n/a | n/a | report |
| H2AFZ | q999_cpm | 2 | 5 | 38.4033 | 15.7131 | [9.9656, 21.1528] | n/a | n/a | n/a | report |
| H2AK5ac | acf_25bp | 2 | 4 | 0.8921 | 0.6356 | [0.4901, 0.7541] | n/a | n/a | n/a | not run |
| H2AK5ac | acf_100bp | 2 | 4 | 0.7871 | 0.5338 | [0.3907, 0.5793] | n/a | n/a | n/a | not run |
| H2AK5ac | acf_1kb | 2 | 4 | 0.4776 | 0.2966 | [0.2400, 0.4222] | n/a | n/a | n/a | not run |
| H2AK5ac | acf_10kb | 2 | 4 | 0.3259 | 0.2236 | [0.1893, 0.3171] | n/a | n/a | n/a | not run |
| H2AK5ac | acf_100kb | 2 | 4 | 0.2498 | 0.1657 | [0.1302, 0.2137] | n/a | n/a | n/a | not run |
| H2AK5ac | top1_share | 2 | 4 | 0.1857 | 0.1132 | [0.0756, 0.1914] | n/a | n/a | n/a | not run |
| H2AK5ac | gc_slope | 2 | 4 | 21.1380 | 11.3258 | [9.2090, 18.6071] | n/a | n/a | n/a | not run |
| H2AK5ac | map_slope | 2 | 4 | -0.5943 | -0.8048 | [-1.0858, -0.6196] | n/a | n/a | n/a | not run |
| H2AK5ac | w1_log1p_cpm_25bp | 2 | 4 | 0.0947 | 0.1112 | [0.0895, 0.1397] | n/a | n/a | n/a | not run |
| H2AK5ac | w1_log1p_cpm_1kb | 2 | 4 | 0.7472 | 0.3898 | [0.3646, 0.8476] | n/a | n/a | n/a | not run |
| H2AK5ac | pearson_log1p_cpm_1kb | 2 | 4 | 0.7592 | 0.7819 | [0.6604, 0.7945] | n/a | n/a | n/a | not run |
| H2AK5ac | zero_frac | 2 | 4 | 0.6465 | 0.6646 | [0.5141, 0.7409] | n/a | n/a | n/a | report |
| H2AK5ac | q50_cpm | 2 | 4 | 0.0000 | 0.0000 | [0.0000, 0.5615] | n/a | n/a | n/a | report |
| H2AK5ac | q90_cpm | 2 | 4 | 1.9449 | 2.3535 | [2.0248, 2.4446] | n/a | n/a | n/a | report |
| H2AK5ac | q99_cpm | 2 | 4 | 8.7556 | 6.4507 | [4.2836, 9.3359] | n/a | n/a | n/a | report |
| H2AK5ac | q999_cpm | 2 | 4 | 20.3269 | 11.1150 | [6.5169, 20.5805] | n/a | n/a | n/a | report |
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
| H2BK12ac | acf_25bp | 4 | 4 | 0.8909 | 0.5479 | [0.4544, 0.6361] | 0.3294 | 0.029 | 0.157 | pass |
| H2BK12ac | acf_100bp | 4 | 4 | 0.6780 | 0.4156 | [0.2901, 0.4492] | 0.2953 | 0.029 | 0.157 | pass |
| H2BK12ac | acf_1kb | 4 | 4 | 0.3586 | 0.2130 | [0.1314, 0.2642] | 0.1243 | 0.200 | 0.657 | pass |
| H2BK12ac | acf_10kb | 4 | 4 | 0.2394 | 0.1446 | [0.0959, 0.1947] | 0.0722 | 0.257 | 0.729 | pass |
| H2BK12ac | acf_100kb | 4 | 4 | 0.1865 | 0.0960 | [0.0700, 0.1351] | 0.0666 | 0.171 | 0.629 | pass |
| H2BK12ac | top1_share | 4 | 4 | 0.2434 | 0.1244 | [0.0951, 0.1692] | 0.1099 | 0.086 | 0.343 | pass |
| H2BK12ac | gc_slope | 4 | 4 | 19.7548 | 16.4155 | [9.2935, 21.3340] | 3.6102 | 0.657 | 1.000 | pass |
| H2BK12ac | map_slope | 4 | 4 | -0.5789 | -0.7943 | [-0.9004, -0.7502] | 0.2111 | 0.029 | 0.157 | pass |
| H2BK12ac | w1_log1p_cpm_25bp | 4 | 4 | 0.0903 | 0.0866 | [0.0682, 0.1393] | 0.0110 | 0.914 | 1.000 | pass |
| H2BK12ac | w1_log1p_cpm_1kb | 4 | 4 | 0.6407 | 0.4985 | [0.4927, 0.5521] | 0.2793 | 0.171 | 0.629 | pass |
| H2BK12ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.7070 | 0.7391 | [0.7161, 0.7500] | 0.0634 | 0.343 | 0.857 | pass |
| H2BK12ac | zero_frac | 4 | 4 | 0.7233 | 0.7318 | [0.6454, 0.7737] | n/a | n/a | n/a | report |
| H2BK12ac | q50_cpm | 4 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H2BK12ac | q90_cpm | 4 | 4 | 1.5615 | 1.7895 | [1.6837, 2.3369] | n/a | n/a | n/a | report |
| H2BK12ac | q99_cpm | 4 | 4 | 10.4441 | 6.8096 | [4.9159, 9.0087] | n/a | n/a | n/a | report |
| H2BK12ac | q999_cpm | 4 | 4 | 29.1135 | 11.9064 | [8.5370, 17.7667] | n/a | n/a | n/a | report |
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
| H2BK5ac | acf_25bp | 6 | 4 | 0.8861 | 0.6079 | [0.4502, 0.7432] | 0.1883 | 0.195 | 0.643 | pass |
| H2BK5ac | acf_100bp | 6 | 4 | 0.7381 | 0.5050 | [0.2572, 0.6551] | 0.1910 | 0.338 | 0.886 | pass |
| H2BK5ac | acf_1kb | 6 | 4 | 0.3586 | 0.2506 | [0.1019, 0.3824] | 0.0953 | 0.600 | 0.990 | pass |
| H2BK5ac | acf_10kb | 6 | 4 | 0.2181 | 0.1766 | [0.0668, 0.2221] | 0.0475 | 0.690 | 1.000 | pass |
| H2BK5ac | acf_100kb | 6 | 4 | 0.1678 | 0.1101 | [0.0441, 0.1700] | 0.0475 | 0.519 | 0.962 | pass |
| H2BK5ac | top1_share | 6 | 4 | 0.1836 | 0.0922 | [0.0746, 0.2260] | 0.0574 | 0.405 | 0.929 | pass |
| H2BK5ac | gc_slope | 6 | 4 | 14.8049 | 6.6485 | [4.0530, 10.5652] | 6.3392 | 0.143 | 0.519 | pass |
| H2BK5ac | map_slope | 6 | 4 | -0.6236 | -0.7407 | [-0.7947, -0.5500] | 0.0831 | 0.238 | 0.724 | pass |
| H2BK5ac | w1_log1p_cpm_25bp | 6 | 4 | 0.1244 | 0.1312 | [0.1278, 0.1629] | 0.0130 | 0.929 | 1.000 | pass |
| H2BK5ac | w1_log1p_cpm_1kb | 6 | 4 | 0.7082 | 0.4346 | [0.2647, 0.5536] | 0.3171 | 0.314 | 0.871 | pass |
| H2BK5ac | pearson_log1p_cpm_1kb | 6 | 4 | 0.6041 | 0.5961 | [0.5327, 0.6451] | 0.0299 | 0.824 | 1.000 | pass |
| H2BK5ac | zero_frac | 6 | 4 | 0.6506 | 0.6095 | [0.5124, 0.7287] | n/a | n/a | n/a | report |
| H2BK5ac | q50_cpm | 6 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H2BK5ac | q90_cpm | 6 | 4 | 2.1159 | 1.8978 | [1.3814, 2.7942] | n/a | n/a | n/a | report |
| H2BK5ac | q99_cpm | 6 | 4 | 7.9551 | 4.5822 | [4.4346, 9.5262] | n/a | n/a | n/a | report |
| H2BK5ac | q999_cpm | 6 | 4 | 22.1689 | 9.0377 | [6.8403, 26.7812] | n/a | n/a | n/a | report |
| H3K14ac | acf_25bp | 2 | 4 | 0.7564 | 0.4837 | [0.3981, 0.5008] | n/a | n/a | n/a | not run |
| H3K14ac | acf_100bp | 2 | 4 | 0.5166 | 0.3574 | [0.2893, 0.3874] | n/a | n/a | n/a | not run |
| H3K14ac | acf_1kb | 2 | 4 | 0.2873 | 0.1895 | [0.1343, 0.2560] | n/a | n/a | n/a | not run |
| H3K14ac | acf_10kb | 2 | 4 | 0.1798 | 0.1301 | [0.0890, 0.1784] | n/a | n/a | n/a | not run |
| H3K14ac | acf_100kb | 2 | 4 | 0.1456 | 0.1002 | [0.0705, 0.1264] | n/a | n/a | n/a | not run |
| H3K14ac | top1_share | 2 | 4 | 0.2966 | 0.1551 | [0.1251, 0.1843] | n/a | n/a | n/a | not run |
| H3K14ac | gc_slope | 2 | 4 | 18.7499 | 15.8858 | [7.8907, 22.0967] | n/a | n/a | n/a | not run |
| H3K14ac | map_slope | 2 | 4 | -0.6043 | -0.8625 | [-1.0104, -0.7743] | n/a | n/a | n/a | not run |
| H3K14ac | w1_log1p_cpm_25bp | 2 | 4 | 0.0855 | 0.0538 | [0.0419, 0.0671] | n/a | n/a | n/a | not run |
| H3K14ac | w1_log1p_cpm_1kb | 2 | 4 | 0.4958 | 0.2319 | [0.2124, 0.3305] | n/a | n/a | n/a | not run |
| H3K14ac | pearson_log1p_cpm_1kb | 2 | 4 | 0.6868 | 0.7255 | [0.5710, 0.7529] | n/a | n/a | n/a | not run |
| H3K14ac | zero_frac | 2 | 4 | 0.8250 | 0.7964 | [0.7669, 0.8176] | n/a | n/a | n/a | report |
| H3K14ac | q50_cpm | 2 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K14ac | q90_cpm | 2 | 4 | 2.0955 | 2.3431 | [2.1745, 2.5863] | n/a | n/a | n/a | report |
| H3K14ac | q99_cpm | 2 | 4 | 10.6411 | 7.6219 | [6.7514, 8.5441] | n/a | n/a | n/a | report |
| H3K14ac | q999_cpm | 2 | 4 | 40.7961 | 16.0982 | [11.6236, 20.3220] | n/a | n/a | n/a | report |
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
| H3K27ac | acf_25bp | 16 | 17 | 0.3357 | 0.3379 | [0.1681, 0.6126] | 0.0623 | 0.586 | 1.000 | pass |
| H3K27ac | acf_100bp | 16 | 17 | 0.2376 | 0.2646 | [0.1440, 0.5765] | 0.0525 | 0.777 | 1.000 | pass |
| H3K27ac | acf_1kb | 16 | 17 | 0.1169 | 0.1287 | [0.0645, 0.3996] | 0.0471 | 0.435 | 0.977 | pass |
| H3K27ac | acf_10kb | 16 | 17 | 0.0569 | 0.0611 | [0.0326, 0.1544] | 0.0170 | 0.424 | 0.975 | pass |
| H3K27ac | acf_100kb | 16 | 17 | 0.0396 | 0.0420 | [0.0173, 0.0778] | 0.0085 | 0.799 | 1.000 | pass |
| H3K27ac | top1_share | 16 | 17 | 0.1575 | 0.2008 | [0.0957, 0.4971] | 0.0264 | 0.878 | 1.000 | pass |
| H3K27ac | gc_slope | 16 | 17 | 6.4630 | 5.4084 | [0.1785, 10.3541] | 2.0349 | 0.348 | 0.929 | pass |
| H3K27ac | map_slope | 16 | 17 | -0.6535 | -0.6566 | [-0.9363, -0.5443] | 0.0772 | 0.221 | 0.779 | pass |
| H3K27ac | w1_log1p_cpm_25bp | 16 | 17 | 0.1119 | 0.1170 | [0.0933, 0.1635] | 0.0083 | 0.817 | 1.000 | pass |
| H3K27ac | w1_log1p_cpm_1kb | 16 | 17 | 0.3388 | 0.3999 | [0.2907, 1.0846] | 0.0854 | 0.691 | 1.000 | pass |
| H3K27ac | pearson_log1p_cpm_1kb | 16 | 17 | 0.4424 | 0.4525 | [0.3706, 0.5207] | 0.0163 | 0.931 | 1.000 | pass |
| H3K27ac | zero_frac | 16 | 17 | 0.8316 | 0.7770 | [0.6849, 0.8881] | n/a | n/a | n/a | report |
| H3K27ac | q50_cpm | 16 | 17 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K27ac | q90_cpm | 16 | 17 | 2.7624 | 2.1716 | [1.3573, 3.4333] | n/a | n/a | n/a | report |
| H3K27ac | q99_cpm | 16 | 17 | 8.5875 | 7.1892 | [5.0962, 12.7265] | n/a | n/a | n/a | report |
| H3K27ac | q999_cpm | 16 | 17 | 17.1237 | 23.1360 | [10.0611, 70.2039] | n/a | n/a | n/a | report |
| H3K27me3 | acf_25bp | 16 | 10 | 0.5604 | 0.2411 | [0.1592, 0.5266] | 0.2361 | 0.016 | 0.080 | fail |
| H3K27me3 | acf_100bp | 16 | 10 | 0.3971 | 0.1724 | [0.0943, 0.4658] | 0.2179 | 0.024 | 0.115 | pass |
| H3K27me3 | acf_1kb | 16 | 10 | 0.2379 | 0.0950 | [0.0366, 0.3220] | 0.1243 | 0.075 | 0.317 | pass |
| H3K27me3 | acf_10kb | 16 | 10 | 0.1609 | 0.0644 | [0.0253, 0.2392] | 0.0760 | 0.111 | 0.442 | pass |
| H3K27me3 | acf_100kb | 16 | 10 | 0.1031 | 0.0387 | [0.0138, 0.1503] | 0.0517 | 0.089 | 0.368 | pass |
| H3K27me3 | top1_share | 16 | 10 | 0.1681 | 0.1306 | [0.0905, 0.2085] | 0.0317 | 0.198 | 0.669 | pass |
| H3K27me3 | gc_slope | 16 | 10 | 10.8704 | 7.6518 | [1.0515, 12.1324] | 3.6409 | 0.085 | 0.355 | pass |
| H3K27me3 | map_slope | 16 | 10 | -0.6395 | -0.7158 | [-1.0972, -0.5679] | 0.1218 | 0.069 | 0.291 | pass |
| H3K27me3 | w1_log1p_cpm_25bp | 16 | 10 | 0.0784 | 0.0648 | [0.0455, 0.1799] | 0.0174 | 0.330 | 0.856 | pass |
| H3K27me3 | w1_log1p_cpm_1kb | 16 | 10 | 0.6867 | 0.1609 | [0.1408, 0.8521] | 0.3476 | 0.026 | 0.119 | pass |
| H3K27me3 | pearson_log1p_cpm_1kb | 16 | 10 | 0.5406 | 0.5340 | [0.4566, 0.6105] | 0.0190 | 0.840 | 1.000 | pass |
| H3K27me3 | zero_frac | 16 | 10 | 0.7914 | 0.8151 | [0.6906, 0.8476] | n/a | n/a | n/a | report |
| H3K27me3 | q50_cpm | 16 | 10 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K27me3 | q90_cpm | 16 | 10 | 2.1564 | 3.0247 | [1.7670, 4.0937] | n/a | n/a | n/a | report |
| H3K27me3 | q99_cpm | 16 | 10 | 8.1790 | 6.2535 | [4.3281, 9.9687] | n/a | n/a | n/a | report |
| H3K27me3 | q999_cpm | 16 | 10 | 18.1688 | 13.0738 | [8.6561, 24.9681] | n/a | n/a | n/a | report |
| H3K36me3 | acf_25bp | 16 | 15 | 0.4814 | 0.4927 | [0.2435, 0.6670] | 0.0675 | 0.329 | 0.894 | pass |
| H3K36me3 | acf_100bp | 16 | 15 | 0.4040 | 0.3464 | [0.1937, 0.5912] | 0.0433 | 0.796 | 1.000 | pass |
| H3K36me3 | acf_1kb | 16 | 15 | 0.2634 | 0.2173 | [0.0896, 0.4774] | 0.0511 | 0.551 | 0.990 | pass |
| H3K36me3 | acf_10kb | 16 | 15 | 0.1943 | 0.1623 | [0.0686, 0.3679] | 0.0376 | 0.564 | 0.991 | pass |
| H3K36me3 | acf_100kb | 16 | 15 | 0.0923 | 0.0872 | [0.0351, 0.1719] | 0.0138 | 0.784 | 1.000 | pass |
| H3K36me3 | top1_share | 16 | 15 | 0.1286 | 0.1247 | [0.0718, 0.2049] | 0.0093 | 0.939 | 1.000 | pass |
| H3K36me3 | gc_slope | 16 | 15 | 4.6549 | 6.8900 | [-0.6275, 10.5850] | 1.4154 | 0.546 | 0.989 | pass |
| H3K36me3 | map_slope | 16 | 15 | -0.7133 | -0.7544 | [-0.9455, -0.5871] | 0.0717 | 0.084 | 0.399 | pass |
| H3K36me3 | w1_log1p_cpm_25bp | 16 | 15 | 0.1001 | 0.0930 | [0.0748, 0.1933] | 0.0093 | 0.900 | 1.000 | pass |
| H3K36me3 | w1_log1p_cpm_1kb | 16 | 15 | 0.3568 | 0.3509 | [0.2440, 0.7378] | 0.0915 | 0.409 | 0.947 | pass |
| H3K36me3 | pearson_log1p_cpm_1kb | 16 | 15 | 0.5729 | 0.5879 | [0.4586, 0.6381] | 0.0267 | 0.420 | 0.952 | pass |
| H3K36me3 | zero_frac | 16 | 15 | 0.7286 | 0.7189 | [0.5501, 0.7980] | n/a | n/a | n/a | report |
| H3K36me3 | q50_cpm | 16 | 15 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K36me3 | q90_cpm | 16 | 15 | 2.1491 | 2.0162 | [1.5247, 2.7636] | n/a | n/a | n/a | report |
| H3K36me3 | q99_cpm | 16 | 15 | 6.8926 | 6.6484 | [4.3698, 11.2906] | n/a | n/a | n/a | report |
| H3K36me3 | q999_cpm | 16 | 15 | 11.8824 | 12.0659 | [6.2561, 19.7873] | n/a | n/a | n/a | report |
| H3K4ac | acf_25bp | 4 | 4 | 0.7665 | 0.7546 | [0.6356, 0.8318] | 0.0551 | 0.771 | 1.000 | pass |
| H3K4ac | acf_100bp | 4 | 4 | 0.5340 | 0.6141 | [0.4826, 0.6911] | 0.1006 | 0.543 | 1.000 | pass |
| H3K4ac | acf_1kb | 4 | 4 | 0.2515 | 0.3222 | [0.2055, 0.5112] | 0.0804 | 0.771 | 1.000 | pass |
| H3K4ac | acf_10kb | 4 | 4 | 0.1826 | 0.2381 | [0.1575, 0.3389] | 0.0619 | 0.657 | 1.000 | pass |
| H3K4ac | acf_100kb | 4 | 4 | 0.1395 | 0.1670 | [0.1181, 0.2142] | 0.0287 | 0.771 | 1.000 | pass |
| H3K4ac | top1_share | 4 | 4 | 0.0861 | 0.1010 | [0.0600, 0.2297] | 0.0378 | 1.000 | 1.000 | pass |
| H3K4ac | gc_slope | 4 | 4 | 9.0415 | 9.8544 | [8.2233, 14.8972] | 1.6050 | 0.771 | 1.000 | pass |
| H3K4ac | map_slope | 4 | 4 | -0.6289 | -0.7399 | [-1.0929, -0.6349] | 0.1898 | 0.114 | 0.514 | pass |
| H3K4ac | w1_log1p_cpm_25bp | 4 | 4 | 0.1277 | 0.1545 | [0.1409, 0.1978] | 0.0408 | 0.386 | 0.986 | pass |
| H3K4ac | w1_log1p_cpm_1kb | 4 | 4 | 0.3529 | 0.4734 | [0.4419, 1.0208] | 0.2464 | 0.443 | 0.986 | pass |
| H3K4ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.7547 | 0.7726 | [0.5471, 0.7842] | 0.0621 | 0.657 | 1.000 | pass |
| H3K4ac | zero_frac | 4 | 4 | 0.5091 | 0.5452 | [0.3483, 0.6995] | n/a | n/a | n/a | report |
| H3K4ac | q50_cpm | 4 | 4 | 0.2295 | 0.2006 | [0.0000, 0.6354] | n/a | n/a | n/a | report |
| H3K4ac | q90_cpm | 4 | 4 | 1.9802 | 1.8521 | [1.6149, 2.4325] | n/a | n/a | n/a | report |
| H3K4ac | q99_cpm | 4 | 4 | 4.6393 | 5.3683 | [3.6776, 9.5382] | n/a | n/a | n/a | report |
| H3K4ac | q999_cpm | 4 | 4 | 8.3049 | 9.9010 | [5.4444, 26.3156] | n/a | n/a | n/a | report |
| H3K4me1 | acf_25bp | 16 | 13 | 0.4991 | 0.3969 | [0.1306, 0.5998] | 0.0959 | 0.307 | 0.884 | pass |
| H3K4me1 | acf_100bp | 16 | 13 | 0.3182 | 0.2877 | [0.1082, 0.5642] | 0.0437 | 0.876 | 1.000 | pass |
| H3K4me1 | acf_1kb | 16 | 13 | 0.0784 | 0.1636 | [0.0523, 0.3919] | 0.0648 | 0.339 | 0.908 | pass |
| H3K4me1 | acf_10kb | 16 | 13 | 0.0462 | 0.0798 | [0.0316, 0.2012] | 0.0283 | 0.445 | 0.965 | pass |
| H3K4me1 | acf_100kb | 16 | 13 | 0.0306 | 0.0532 | [0.0136, 0.1330] | 0.0213 | 0.385 | 0.944 | pass |
| H3K4me1 | top1_share | 16 | 13 | 0.1209 | 0.1779 | [0.0835, 0.3315] | 0.0487 | 0.072 | 0.376 | pass |
| H3K4me1 | gc_slope | 16 | 13 | 3.4415 | 4.9152 | [-1.1036, 12.4301] | 1.3970 | 0.625 | 0.999 | pass |
| H3K4me1 | map_slope | 16 | 13 | -0.6556 | -0.7754 | [-1.0502, -0.5318] | 0.1392 | 0.016 | 0.100 | pass |
| H3K4me1 | w1_log1p_cpm_25bp | 16 | 13 | 0.0995 | 0.0740 | [0.0647, 0.1989] | 0.0170 | 0.309 | 0.886 | pass |
| H3K4me1 | w1_log1p_cpm_1kb | 16 | 13 | 0.5757 | 0.4639 | [0.3870, 0.8152] | 0.0984 | 0.478 | 0.977 | pass |
| H3K4me1 | pearson_log1p_cpm_1kb | 16 | 13 | 0.4850 | 0.4282 | [0.3761, 0.4830] | 0.0729 | 0.069 | 0.361 | pass |
| H3K4me1 | zero_frac | 16 | 13 | 0.7953 | 0.8269 | [0.6926, 0.8580] | n/a | n/a | n/a | report |
| H3K4me1 | q50_cpm | 16 | 13 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me1 | q90_cpm | 16 | 13 | 2.3647 | 2.5920 | [1.8806, 3.5516] | n/a | n/a | n/a | report |
| H3K4me1 | q99_cpm | 16 | 13 | 7.1809 | 9.2929 | [4.9285, 13.7456] | n/a | n/a | n/a | report |
| H3K4me1 | q999_cpm | 16 | 13 | 11.2088 | 17.9622 | [7.5833, 38.4887] | n/a | n/a | n/a | report |
| H3K4me2 | acf_25bp | 6 | 7 | 0.8597 | 0.6328 | [0.3195, 0.7675] | 0.1871 | 0.179 | 0.728 | pass |
| H3K4me2 | acf_100bp | 6 | 7 | 0.7826 | 0.5335 | [0.2367, 0.6581] | 0.1916 | 0.171 | 0.710 | pass |
| H3K4me2 | acf_1kb | 6 | 7 | 0.4479 | 0.2980 | [0.0934, 0.4315] | 0.1063 | 0.364 | 0.943 | pass |
| H3K4me2 | acf_10kb | 6 | 7 | 0.0881 | 0.0905 | [0.0290, 0.1099] | 0.0086 | 0.981 | 1.000 | pass |
| H3K4me2 | acf_100kb | 6 | 7 | 0.0708 | 0.0506 | [0.0233, 0.0688] | 0.0143 | 0.294 | 0.892 | pass |
| H3K4me2 | top1_share | 6 | 7 | 0.5073 | 0.3554 | [0.2173, 0.4953] | 0.1246 | 0.170 | 0.706 | pass |
| H3K4me2 | gc_slope | 6 | 7 | 13.0382 | 7.5996 | [4.8362, 12.9375] | 4.1585 | 0.112 | 0.521 | pass |
| H3K4me2 | map_slope | 6 | 7 | -0.5567 | -0.7062 | [-1.0960, -0.4501] | 0.2174 | 0.080 | 0.409 | pass |
| H3K4me2 | w1_log1p_cpm_25bp | 6 | 7 | 0.0815 | 0.0706 | [0.0630, 0.1260] | 0.0117 | 0.804 | 1.000 | pass |
| H3K4me2 | w1_log1p_cpm_1kb | 6 | 7 | 1.0429 | 0.4876 | [0.4085, 0.7740] | 0.4666 | 0.017 | 0.107 | pass |
| H3K4me2 | pearson_log1p_cpm_1kb | 6 | 7 | 0.4635 | 0.4035 | [0.3527, 0.4449] | 0.0496 | 0.209 | 0.777 | pass |
| H3K4me2 | zero_frac | 6 | 7 | 0.8865 | 0.8486 | [0.7764, 0.8984] | n/a | n/a | n/a | report |
| H3K4me2 | q50_cpm | 6 | 7 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me2 | q90_cpm | 6 | 7 | 1.6093 | 2.2973 | [0.3524, 3.8085] | n/a | n/a | n/a | report |
| H3K4me2 | q99_cpm | 6 | 7 | 14.9257 | 13.1918 | [7.4358, 15.6888] | n/a | n/a | n/a | report |
| H3K4me2 | q999_cpm | 6 | 7 | 67.5506 | 47.4492 | [25.1976, 61.5160] | n/a | n/a | n/a | report |
| H3K4me3 | acf_25bp | 16 | 23 | 0.5450 | 0.4287 | [0.1995, 0.6742] | 0.1742 | 0.013 | 0.079 | fail |
| H3K4me3 | acf_100bp | 16 | 23 | 0.4311 | 0.3325 | [0.1551, 0.5875] | 0.1260 | 0.083 | 0.400 | pass |
| H3K4me3 | acf_1kb | 16 | 23 | 0.1716 | 0.1613 | [0.0412, 0.3432] | 0.0630 | 0.274 | 0.852 | pass |
| H3K4me3 | acf_10kb | 16 | 23 | 0.0360 | 0.0278 | [0.0163, 0.0575] | 0.0063 | 0.233 | 0.795 | pass |
| H3K4me3 | acf_100kb | 16 | 23 | 0.0366 | 0.0213 | [0.0077, 0.0473] | 0.0087 | 0.048 | 0.267 | pass |
| H3K4me3 | top1_share | 16 | 23 | 0.2962 | 0.3333 | [0.0963, 0.7564] | 0.0608 | 0.740 | 1.000 | pass |
| H3K4me3 | gc_slope | 16 | 23 | 8.4861 | 6.7344 | [0.1190, 12.3270] | 2.5788 | 0.117 | 0.525 | pass |
| H3K4me3 | map_slope | 16 | 23 | -0.5757 | -0.5878 | [-0.8094, -0.4181] | 0.0423 | 0.516 | 0.988 | pass |
| H3K4me3 | w1_log1p_cpm_25bp | 16 | 23 | 0.1592 | 0.1563 | [0.1072, 0.1936] | 0.0078 | 0.900 | 1.000 | pass |
| H3K4me3 | w1_log1p_cpm_1kb | 16 | 23 | 0.5800 | 0.5731 | [0.4157, 1.2957] | 0.2775 | 0.098 | 0.460 | pass |
| H3K4me3 | pearson_log1p_cpm_1kb | 16 | 23 | 0.3640 | 0.4153 | [0.3294, 0.4891] | 0.0319 | 0.127 | 0.559 | pass |
| H3K4me3 | zero_frac | 16 | 23 | 0.7976 | 0.8125 | [0.6677, 0.9367] | n/a | n/a | n/a | report |
| H3K4me3 | q50_cpm | 16 | 23 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me3 | q90_cpm | 16 | 23 | 1.7994 | 1.7727 | [0.0000, 3.1121] | n/a | n/a | n/a | report |
| H3K4me3 | q99_cpm | 16 | 23 | 6.3928 | 6.1127 | [4.3416, 9.1355] | n/a | n/a | n/a | report |
| H3K4me3 | q999_cpm | 16 | 23 | 50.9261 | 47.9405 | [11.1977, 146.0838] | n/a | n/a | n/a | report |
| H3K79me1 | acf_25bp | 2 | 5 | 0.6389 | 0.8138 | [0.7107, 0.8543] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100bp | 2 | 5 | 0.3775 | 0.5942 | [0.4675, 0.7121] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_1kb | 2 | 5 | 0.0688 | 0.2983 | [0.1937, 0.5087] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_10kb | 2 | 5 | 0.0547 | 0.2147 | [0.1523, 0.4310] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100kb | 2 | 5 | 0.0299 | 0.1387 | [0.1113, 0.2427] | n/a | n/a | n/a | not run |
| H3K79me1 | top1_share | 2 | 5 | 0.0556 | 0.0901 | [0.0725, 0.1661] | n/a | n/a | n/a | not run |
| H3K79me1 | gc_slope | 2 | 5 | 2.7684 | 7.7708 | [6.5028, 17.5808] | n/a | n/a | n/a | not run |
| H3K79me1 | map_slope | 2 | 5 | -0.6630 | -0.7654 | [-0.9482, -0.6713] | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_25bp | 2 | 5 | 0.1696 | 0.1165 | [0.0958, 0.1493] | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_1kb | 2 | 5 | 0.5338 | 0.4395 | [0.3396, 0.5915] | n/a | n/a | n/a | not run |
| H3K79me1 | pearson_log1p_cpm_1kb | 2 | 5 | 0.5307 | 0.6873 | [0.5978, 0.7150] | n/a | n/a | n/a | not run |
| H3K79me1 | zero_frac | 2 | 5 | 0.4437 | 0.6205 | [0.4396, 0.6640] | n/a | n/a | n/a | report |
| H3K79me1 | q50_cpm | 2 | 5 | 0.7800 | 0.0000 | [0.0000, 0.7282] | n/a | n/a | n/a | report |
| H3K79me1 | q90_cpm | 2 | 5 | 1.5600 | 2.0821 | [1.8201, 2.2868] | n/a | n/a | n/a | report |
| H3K79me1 | q99_cpm | 2 | 5 | 3.5091 | 5.2053 | [4.2292, 7.9182] | n/a | n/a | n/a | report |
| H3K79me1 | q999_cpm | 2 | 5 | 5.0691 | 8.3285 | [6.7330, 18.4236] | n/a | n/a | n/a | report |
| H3K79me2 | acf_25bp | 2 | 5 | 0.9235 | 0.8747 | [0.7738, 0.9300] | n/a | n/a | n/a | not run |
| H3K79me2 | acf_100bp | 2 | 5 | 0.8134 | 0.7081 | [0.6513, 0.8332] | n/a | n/a | n/a | not run |
| H3K79me2 | acf_1kb | 2 | 5 | 0.5928 | 0.4770 | [0.3259, 0.7170] | n/a | n/a | n/a | not run |
| H3K79me2 | acf_10kb | 2 | 5 | 0.4213 | 0.3184 | [0.2379, 0.5537] | n/a | n/a | n/a | not run |
| H3K79me2 | acf_100kb | 2 | 5 | 0.1771 | 0.1723 | [0.0978, 0.2234] | n/a | n/a | n/a | not run |
| H3K79me2 | top1_share | 2 | 5 | 0.2240 | 0.1704 | [0.0766, 0.2829] | n/a | n/a | n/a | not run |
| H3K79me2 | gc_slope | 2 | 5 | 7.2789 | 5.0390 | [-0.5405, 16.1790] | n/a | n/a | n/a | not run |
| H3K79me2 | map_slope | 2 | 5 | -0.6214 | -0.7661 | [-0.9347, -0.5934] | n/a | n/a | n/a | not run |
| H3K79me2 | w1_log1p_cpm_25bp | 2 | 5 | 0.1510 | 0.1661 | [0.1390, 0.1874] | n/a | n/a | n/a | not run |
| H3K79me2 | w1_log1p_cpm_1kb | 2 | 5 | 0.7784 | 0.7034 | [0.5556, 0.7637] | n/a | n/a | n/a | not run |
| H3K79me2 | pearson_log1p_cpm_1kb | 2 | 5 | 0.6511 | 0.5729 | [0.4581, 0.6216] | n/a | n/a | n/a | not run |
| H3K79me2 | zero_frac | 2 | 5 | 0.5768 | 0.5305 | [0.2422, 0.6175] | n/a | n/a | n/a | report |
| H3K79me2 | q50_cpm | 2 | 5 | 0.2462 | 0.0000 | [0.0000, 0.5723] | n/a | n/a | n/a | report |
| H3K79me2 | q90_cpm | 2 | 5 | 1.6027 | 1.5532 | [1.1156, 2.0944] | n/a | n/a | n/a | report |
| H3K79me2 | q99_cpm | 2 | 5 | 9.8198 | 6.0240 | [3.8281, 13.4613] | n/a | n/a | n/a | report |
| H3K79me2 | q999_cpm | 2 | 5 | 25.1136 | 20.7075 | [7.6562, 29.8387] | n/a | n/a | n/a | report |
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
| H3K9me3 | acf_25bp | 16 | 13 | 0.6545 | 0.3677 | [0.2042, 0.6605] | 0.2020 | 0.022 | 0.147 | pass |
| H3K9me3 | acf_100bp | 16 | 13 | 0.4454 | 0.2544 | [0.1236, 0.5431] | 0.1440 | 0.044 | 0.269 | pass |
| H3K9me3 | acf_1kb | 16 | 13 | 0.0696 | 0.1151 | [0.0551, 0.2241] | 0.0738 | 0.096 | 0.487 | pass |
| H3K9me3 | acf_10kb | 16 | 13 | 0.0422 | 0.0662 | [0.0372, 0.1197] | 0.0236 | 0.159 | 0.682 | pass |
| H3K9me3 | acf_100kb | 16 | 13 | 0.0259 | 0.0440 | [0.0205, 0.0685] | 0.0165 | 0.109 | 0.531 | pass |
| H3K9me3 | top1_share | 16 | 13 | 0.0959 | 0.0941 | [0.0563, 0.1233] | 0.0100 | 0.279 | 0.884 | pass |
| H3K9me3 | gc_slope | 16 | 13 | -0.7001 | 0.2139 | [-3.2462, 10.0358] | 3.8814 | 0.010 | 0.072 | fail |
| H3K9me3 | map_slope | 16 | 13 | -0.6133 | -0.5230 | [-0.7395, -0.3403] | 0.1019 | 0.061 | 0.347 | pass |
| H3K9me3 | w1_log1p_cpm_25bp | 16 | 13 | 0.1144 | 0.1362 | [0.1118, 0.1844] | 0.0231 | 0.097 | 0.489 | pass |
| H3K9me3 | w1_log1p_cpm_1kb | 16 | 13 | 0.3407 | 0.1982 | [0.1624, 0.2946] | 0.1861 | 0.007 | 0.054 | fail |
| H3K9me3 | pearson_log1p_cpm_1kb | 16 | 13 | 0.3619 | 0.4771 | [0.3559, 0.5414] | 0.0717 | 0.072 | 0.396 | pass |
| H3K9me3 | zero_frac | 16 | 13 | 0.6834 | 0.6489 | [0.4746, 0.7431] | n/a | n/a | n/a | report |
| H3K9me3 | q50_cpm | 16 | 13 | 0.0000 | 0.0000 | [0.0000, 0.8636] | n/a | n/a | n/a | report |
| H3K9me3 | q90_cpm | 16 | 13 | 2.3667 | 1.9506 | [1.6092, 2.8286] | n/a | n/a | n/a | report |
| H3K9me3 | q99_cpm | 16 | 13 | 5.5853 | 4.9180 | [3.3000, 6.0878] | n/a | n/a | n/a | report |
| H3K9me3 | q999_cpm | 16 | 13 | 8.9167 | 8.6600 | [4.8225, 13.6297] | n/a | n/a | n/a | report |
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
| H4K5ac | acf_25bp | 2 | 3 | 0.6504 | 0.5645 | [0.4253, 0.7198] | n/a | n/a | n/a | not run |
| H4K5ac | acf_100bp | 2 | 3 | 0.3083 | 0.4717 | [0.2411, 0.6058] | n/a | n/a | n/a | not run |
| H4K5ac | acf_1kb | 2 | 3 | 0.1365 | 0.1659 | [0.1175, 0.4294] | n/a | n/a | n/a | not run |
| H4K5ac | acf_10kb | 2 | 3 | 0.0911 | 0.1233 | [0.0708, 0.2705] | n/a | n/a | n/a | not run |
| H4K5ac | acf_100kb | 2 | 3 | 0.0690 | 0.0951 | [0.0477, 0.1720] | n/a | n/a | n/a | not run |
| H4K5ac | top1_share | 2 | 3 | 0.1092 | 0.1043 | [0.0769, 0.2339] | n/a | n/a | n/a | not run |
| H4K5ac | gc_slope | 2 | 3 | 8.0466 | 8.0622 | [5.6743, 8.1841] | n/a | n/a | n/a | not run |
| H4K5ac | map_slope | 2 | 3 | -0.7766 | -0.9030 | [-1.1629, -0.6688] | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_25bp | 2 | 3 | 0.1226 | 0.1642 | [0.1457, 0.1814] | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_1kb | 2 | 3 | 0.2178 | 0.5952 | [0.5935, 1.0676] | n/a | n/a | n/a | not run |
| H4K5ac | pearson_log1p_cpm_1kb | 2 | 3 | 0.6621 | 0.6112 | [0.4730, 0.6143] | n/a | n/a | n/a | not run |
| H4K5ac | zero_frac | 2 | 3 | 0.6842 | 0.6965 | [0.5314, 0.7645] | n/a | n/a | n/a | report |
| H4K5ac | q50_cpm | 2 | 3 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H4K5ac | q90_cpm | 2 | 3 | 2.2144 | 2.3918 | [1.7604, 2.5926] | n/a | n/a | n/a | report |
| H4K5ac | q99_cpm | 2 | 3 | 5.9937 | 5.0707 | [4.0948, 9.9209] | n/a | n/a | n/a | report |
| H4K5ac | q999_cpm | 2 | 3 | 11.7213 | 10.1414 | [7.4720, 26.9021] | n/a | n/a | n/a | report |
| H4K8ac | acf_25bp | 2 | 4 | 0.8154 | 0.6450 | [0.6356, 0.7505] | n/a | n/a | n/a | not run |
| H4K8ac | acf_100bp | 2 | 4 | 0.6874 | 0.4647 | [0.4077, 0.5568] | n/a | n/a | n/a | not run |
| H4K8ac | acf_1kb | 2 | 4 | 0.3596 | 0.2121 | [0.1580, 0.2452] | n/a | n/a | n/a | not run |
| H4K8ac | acf_10kb | 2 | 4 | 0.2471 | 0.1565 | [0.1143, 0.1633] | n/a | n/a | n/a | not run |
| H4K8ac | acf_100kb | 2 | 4 | 0.1952 | 0.1179 | [0.0893, 0.1251] | n/a | n/a | n/a | not run |
| H4K8ac | top1_share | 2 | 4 | 0.2237 | 0.1145 | [0.0725, 0.1568] | n/a | n/a | n/a | not run |
| H4K8ac | gc_slope | 2 | 4 | 19.2181 | 18.9173 | [8.9152, 20.3868] | n/a | n/a | n/a | not run |
| H4K8ac | map_slope | 2 | 4 | -0.6036 | -0.6656 | [-0.7427, -0.6037] | n/a | n/a | n/a | not run |
| H4K8ac | w1_log1p_cpm_25bp | 2 | 4 | 0.0845 | 0.0892 | [0.0592, 0.1757] | n/a | n/a | n/a | not run |
| H4K8ac | w1_log1p_cpm_1kb | 2 | 4 | 0.4883 | 0.2339 | [0.1724, 0.3920] | n/a | n/a | n/a | not run |
| H4K8ac | pearson_log1p_cpm_1kb | 2 | 4 | 0.7449 | 0.7712 | [0.7636, 0.7729] | n/a | n/a | n/a | not run |
| H4K8ac | zero_frac | 2 | 4 | 0.6912 | 0.6964 | [0.4748, 0.7318] | n/a | n/a | n/a | report |
| H4K8ac | q50_cpm | 2 | 4 | 0.0000 | 0.0000 | [0.0000, 0.5152] | n/a | n/a | n/a | report |
| H4K8ac | q90_cpm | 2 | 4 | 1.9432 | 2.7118 | [1.9457, 3.1108] | n/a | n/a | n/a | report |
| H4K8ac | q99_cpm | 2 | 4 | 8.9801 | 5.8403 | [3.8913, 6.8097] | n/a | n/a | n/a | report |
| H4K8ac | q999_cpm | 2 | 4 | 27.5439 | 11.1405 | [6.8674, 18.5434] | n/a | n/a | n/a | report |
| H4K91ac | acf_25bp | 2 | 3 | 0.6833 | 0.8084 | [0.6974, 0.9033] | n/a | n/a | n/a | not run |
| H4K91ac | acf_100bp | 2 | 3 | 0.5219 | 0.5572 | [0.5568, 0.6745] | n/a | n/a | n/a | not run |
| H4K91ac | acf_1kb | 2 | 3 | 0.2420 | 0.2786 | [0.2607, 0.4876] | n/a | n/a | n/a | not run |
| H4K91ac | acf_10kb | 2 | 3 | 0.1743 | 0.2051 | [0.1812, 0.3188] | n/a | n/a | n/a | not run |
| H4K91ac | acf_100kb | 2 | 3 | 0.1318 | 0.1571 | [0.1238, 0.1954] | n/a | n/a | n/a | not run |
| H4K91ac | top1_share | 2 | 3 | 0.0812 | 0.1251 | [0.0820, 0.2510] | n/a | n/a | n/a | not run |
| H4K91ac | gc_slope | 2 | 3 | 8.5540 | 9.5658 | [7.9217, 19.9642] | n/a | n/a | n/a | not run |
| H4K91ac | map_slope | 2 | 3 | -0.6354 | -0.7095 | [-1.2321, -0.6758] | n/a | n/a | n/a | not run |
| H4K91ac | w1_log1p_cpm_25bp | 2 | 3 | 0.1438 | 0.1475 | [0.1240, 0.1725] | n/a | n/a | n/a | not run |
| H4K91ac | w1_log1p_cpm_1kb | 2 | 3 | 0.4571 | 0.7452 | [0.5582, 0.8341] | n/a | n/a | n/a | not run |
| H4K91ac | pearson_log1p_cpm_1kb | 2 | 3 | 0.7600 | 0.6256 | [0.5430, 0.6454] | n/a | n/a | n/a | not run |
| H4K91ac | zero_frac | 2 | 3 | 0.4527 | 0.6317 | [0.4438, 0.7004] | n/a | n/a | n/a | report |
| H4K91ac | q50_cpm | 2 | 3 | 0.6329 | 0.0000 | [0.0000, 0.5001] | n/a | n/a | n/a | report |
| H4K91ac | q90_cpm | 2 | 3 | 1.8987 | 1.6669 | [1.6589, 2.4045] | n/a | n/a | n/a | report |
| H4K91ac | q99_cpm | 2 | 3 | 4.4303 | 6.6304 | [4.1636, 10.3621] | n/a | n/a | n/a | report |
| H4K91ac | q999_cpm | 2 | 3 | 7.8835 | 13.2608 | [8.3271, 30.4233] | n/a | n/a | n/a | report |
| chipseq-control | acf_25bp | 16 | 35 | 0.3739 | 0.3696 | [0.1606, 0.7895] | 0.0604 | 0.438 | 0.985 | pass |
| chipseq-control | acf_100bp | 16 | 35 | 0.1993 | 0.2133 | [0.1249, 0.4531] | 0.0342 | 0.604 | 0.999 | pass |
| chipseq-control | acf_1kb | 16 | 35 | 0.0412 | 0.0586 | [0.0435, 0.1483] | 0.0261 | 0.006 | 0.046 | fail |
| chipseq-control | acf_10kb | 16 | 35 | 0.0334 | 0.0472 | [0.0340, 0.1155] | 0.0206 | 0.008 | 0.064 | fail |
| chipseq-control | acf_100kb | 16 | 35 | 0.0184 | 0.0293 | [0.0181, 0.0870] | 0.0164 | 0.014 | 0.100 | pass |
| chipseq-control | top1_share | 16 | 35 | 0.0623 | 0.0593 | [0.0468, 0.0763] | 0.0046 | 0.240 | 0.835 | pass |
| chipseq-control | gc_slope | 16 | 35 | 1.5178 | 0.2971 | [-2.8959, 8.0179] | 1.0496 | 0.706 | 1.000 | pass |
| chipseq-control | map_slope | 16 | 35 | -0.6828 | -0.7308 | [-0.9348, -0.4793] | 0.0568 | 0.296 | 0.900 | pass |
| chipseq-control | w1_log1p_cpm_25bp | 16 | 35 | 0.1252 | 0.1280 | [0.1089, 0.1666] | 0.0046 | 0.860 | 1.000 | pass |
| chipseq-control | w1_log1p_cpm_1kb | 16 | 35 | 0.1091 | 0.1491 | [0.1105, 0.2605] | 0.0552 | 0.012 | 0.089 | fail |
| chipseq-control | pearson_log1p_cpm_1kb | 16 | 35 | 0.6107 | 0.6795 | [0.5553, 0.7356] | 0.0488 | 0.019 | 0.126 | pass |
| chipseq-control | zero_frac | 16 | 35 | 0.5751 | 0.5096 | [0.3794, 0.6438] | n/a | n/a | n/a | report |
| chipseq-control | q50_cpm | 16 | 35 | 0.0000 | 0.0000 | [0.0000, 0.9141] | n/a | n/a | n/a | report |
| chipseq-control | q90_cpm | 16 | 35 | 1.9759 | 1.9638 | [1.4446, 2.8638] | n/a | n/a | n/a | report |
| chipseq-control | q99_cpm | 16 | 35 | 3.9072 | 3.8962 | [2.8430, 4.9740] | n/a | n/a | n/a | report |
| chipseq-control | q999_cpm | 16 | 35 | 5.1546 | 5.0871 | [3.9075, 6.6518] | n/a | n/a | n/a | report |

| assay | syn peak log SD | real peak log SD | syn background log SD | real background log SD |
|---|---|---|---|---|
| ATAC-seq | 0.729 | 0.351 | 0.381 | 0.123 |
| DNase-seq | 0.440 | 0.325 | 1.005 | 0.208 |
| H2AFZ | 0.386 | 0.337 | 0.641 | 0.202 |
| H2AK5ac | 0.252 | 0.376 | 0.718 | 0.438 |
| H2AK9ac | n/a | n/a | n/a | n/a |
| H2BK12ac | 0.474 | 0.355 | 0.941 | 0.405 |
| H2BK15ac | n/a | n/a | n/a | n/a |
| H2BK5ac | 0.626 | 0.503 | 1.083 | 0.331 |
| H3K14ac | 0.431 | 0.190 | 1.047 | 0.244 |
| H3K23ac | n/a | n/a | n/a | n/a |
| H3K27ac | 0.711 | 0.550 | 0.669 | 0.542 |
| H3K27me3 | 0.542 | 0.451 | 0.774 | 0.435 |
| H3K36me3 | 0.484 | 0.445 | 0.626 | 0.473 |
| H3K4ac | 0.430 | 0.606 | 0.584 | 0.462 |
| H3K4me1 | 0.662 | 0.546 | 1.055 | 0.524 |
| H3K4me2 | 0.563 | 0.398 | 1.739 | 0.450 |
| H3K4me3 | 0.875 | 0.696 | 1.154 | 0.627 |
| H3K79me1 | 0.013 | 0.267 | 0.036 | 0.357 |
| H3K79me2 | 0.429 | 0.614 | 1.386 | 0.612 |
| H3K9me1 | n/a | n/a | n/a | n/a |
| H3K9me2 | n/a | n/a | n/a | n/a |
| H3K9me3 | 0.500 | 0.360 | 0.360 | 0.183 |
| H4K20me1 | n/a | n/a | n/a | n/a |
| H4K5ac | 0.364 | 0.736 | 0.278 | 0.643 |
| H4K8ac | 0.133 | 0.302 | 0.313 | 0.263 |
| H4K91ac | 0.011 | 0.564 | 0.106 | 0.467 |
| chipseq-control | 0.126 | 0.167 | 0.074 | 0.117 |

| cell (assay, run type, read length, lab, platform) | support | syn | gated share | checked by nearest settings |
|---|---|---|---|---|
| ATAC-seq, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | in | 1 | 1.000 | exact |
| DNase-seq, paired-ended, 76, John Stamatoyannopoulos, UW, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H3K27ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K36me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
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
| H3K4me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K56ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K79me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K79me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K9ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K9me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3T11ph, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H4K12ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H4K20me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H4K5ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H4K8ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H4K91ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| chipseq-control, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | in | 5 | 1.000 | exact |
| ATAC-seq, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | in | 2 | 1.000 | exact |
| ATAC-seq, single-ended, 75.0, Joseph Costello, UCSF, NTR:0004974 | in | 1 | 1.000 | exact |
| ATAC-seq, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002001 | in | 1 | 1.000 | exact |
| ATAC-seq, single-ended, 100.0, Peggy Farnham, USC, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0002001 | in | 1 | 1.000 | exact |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0000703,OBI:0002128 | in | 2 | 1.000 | exact |
| DNase-seq, single-ended, 76.0, John Stamatoyannopoulos, UW, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0002000 | in | 2 | 1.000 | exact |
| DNase-seq, paired-ended, 76.0, John Stamatoyannopoulos, UW, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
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
| H2BK15ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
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
| H3K27me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 3 | 1.000 | exact |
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
| H3K4me1, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K4me1, single-ended, 101.0, Peggy Farnham, USC, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K4me1, paired-ended, 76.0, Joseph Costello, UCSF, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me1, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 3 | 1.000 | nearest settings |
| H3K4me1, single-ended, 75.0, Bing Ren, UCSD, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K4me1, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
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
| H3K9me3, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 5 | 1.000 | nearest settings |
| H3K9me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K9me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K9me3, paired-ended, 50.0, Joseph Costello, UCSF, OBI:0002001 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 2 | 1.000 | exact |
| H3K9me3, paired-ended, 101.0, Bradley Bernstein, Broad, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me3, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me3, paired-ended, 76.0, Michael Snyder, Stanford, NTR:0004974 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me3, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H4K20me1, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 1 | 1.000 | exact |
| H4K20me1, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H4K5ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H4K5ac, single-ended, 76.0, Bing Ren, UCSD, OBI:0002002 | in | 1 | 1.000 | exact |
| H4K8ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H4K8ac, single-ended, 150.0, John Stamatoyannopoulos, UW, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H4K91ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H4K91ac, single-ended, 150.0, Joseph Costello, UCSF, OBI:0002001 | extrapolation | 1 | 1.000 | nearest settings |
| chipseq-control, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 2 | 1.000 | exact |
| chipseq-control, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 2 | 1.000 | exact |
| chipseq-control, single-ended, 76.0, Joseph Costello, UCSF, OBI:0002049 | in | 1 | 1.000 | exact |
| chipseq-control, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 3 | 1.000 | exact |
| chipseq-control, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| chipseq-control, single-ended, 100.0, Bradley Bernstein, Broad, OBI:0002049 | in | 1 | 1.000 | exact |
| chipseq-control, paired-ended, 101.0, Bradley Bernstein, Broad, OBI:0000703 | extrapolation | 1 | 1.000 | nearest settings |

Effects: depth0.50 not run, depth0.25 not run, depth0.125 not run, nodedup not run, mapq0 not run, readlen not run, runtype not run.
Gate detail: failing assays ['DNase-seq', 'H3K27me3', 'H3K4me3', 'H3K9me3', 'chipseq-control']; missing high-weight ['DNase-seq']; short cells 0; failed components none; untested components none; unwired none.
Nearest settings (D27): 0.438 of tracks gated against real tracks at the nearest settings (63 cells; relaxed axes {'depth': 1, 'read length': 53, 'run type': 61}).

Ungated share: 0.000 (88 extrapolation cells)
Calibration: calibrated (qc2 calibrated, count model calibrated, effects not run)
Assays passing: 3 of 8 high-weight; 4 of 27 all
Gate: incomplete
