# QC v2 (set-level rule)

Synthetic `/project/compbio-lab/mfa76/t412/covfx_work/ablation/v5_no_mapq/tables/synth` against real `/project/compbio-lab/mfa76/t412/data/tables/eic_v1_3_2_c3` (uniform layer, fold of 15 experiments excluded), chromosomes chr21, seed 0, calibration `/project/compbio-lab/mfa76/t412/v6_work/C13s/calibration/qc2_calibration.json` (alpha 0.1). Per assay, the set of synthetic tracks is compared with the set of real training tracks, both thinned to the set depth; a statistic fails when its min-p adjusted p <= alpha.

| assay | high-weight | syn | gated | real | set log2 depth | validity | marginals | correlation | count model | pass |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | no | 6 | 6 | 4 | 24.25 | pass | pass | pass | fail | fail |
| DNase-seq | yes | 10 | 10 | 16 | 24.00 | pass | fail | fail | fail | fail |
| H2AFZ | no | 2 | 2 | 5 | 23.50 | pass | not run | not run | fail | fail |
| H2AK5ac | no | 2 | 2 | 4 | 23.75 | pass | not run | not run | fail | fail |
| H2AK9ac | no | 2 | 2 | 1 | 22.75 | pass | not run | not run | fail | fail |
| H2BK12ac | no | 4 | 4 | 4 | 24.50 | pass | pass | pass | fail | fail |
| H2BK15ac | no | 2 | 2 | 2 | 23.75 | pass | not run | not run | pass | fail |
| H2BK5ac | no | 6 | 6 | 4 | 23.75 | pass | pass | pass | fail | fail |
| H3K14ac | no | 2 | 2 | 4 | 23.75 | pass | not run | not run | fail | fail |
| H3K23ac | no | 2 | 2 | 3 | 22.25 | pass | not run | not run | fail | fail |
| H3K27ac | yes | 16 | 16 | 17 | 23.25 | pass | pass | pass | fail | fail |
| H3K27me3 | yes | 16 | 16 | 10 | 23.00 | pass | fail | pass | fail | fail |
| H3K36me3 | yes | 16 | 16 | 15 | 23.25 | pass | pass | fail | fail | fail |
| H3K4ac | no | 4 | 4 | 5 | 22.50 | pass | pass | pass | fail | fail |
| H3K4me1 | yes | 16 | 16 | 13 | 23.25 | pass | fail | pass | fail | fail |
| H3K4me2 | no | 6 | 6 | 6 | 23.25 | pass | pass | pass | fail | fail |
| H3K4me3 | yes | 16 | 16 | 23 | 22.75 | pass | fail | fail | pass | fail |
| H3K79me1 | no | 2 | 2 | 4 | 24.25 | pass | not run | not run | fail | fail |
| H3K79me2 | no | 2 | 2 | 5 | 25.00 | pass | not run | not run | fail | fail |
| H3K9me1 | no | 2 | 2 | 2 | 24.25 | pass | not run | not run | pass | fail |
| H3K9me2 | no | 2 | 2 | 1 | 23.50 | pass | not run | not run | fail | fail |
| H3K9me3 | yes | 16 | 16 | 13 | 23.50 | pass | fail | fail | fail | fail |
| H4K20me1 | no | 2 | 2 | 2 | 23.25 | pass | not run | not run | fail | fail |
| H4K5ac | no | 2 | 2 | 3 | 24.75 | pass | not run | not run | pass | fail |
| H4K8ac | no | 2 | 2 | 5 | 22.50 | pass | not run | not run | fail | fail |
| H4K91ac | no | 2 | 2 | 4 | 23.75 | pass | not run | not run | pass | fail |
| chipseq-control | yes | 16 | 16 | 35 | 22.00 | pass | fail | fail | fail | fail |

| assay | statistic | n syn | n real | syn median | real median | real 5-95 % | set distance | p | adjusted p | status |
|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | acf_25bp | 6 | 4 | 0.5831 | 0.4902 | [0.4498, 0.6506] | 0.1090 | 0.657 | 1.000 | pass |
| ATAC-seq | acf_100bp | 6 | 4 | 0.3316 | 0.4114 | [0.3258, 0.4592] | 0.0988 | 0.457 | 0.952 | pass |
| ATAC-seq | acf_1kb | 6 | 4 | 0.0875 | 0.1632 | [0.1181, 0.2152] | 0.0615 | 0.295 | 0.848 | pass |
| ATAC-seq | acf_10kb | 6 | 4 | 0.0383 | 0.0828 | [0.0570, 0.0977] | 0.0266 | 0.205 | 0.729 | pass |
| ATAC-seq | acf_100kb | 6 | 4 | 0.0231 | 0.0599 | [0.0299, 0.0693] | 0.0191 | 0.305 | 0.857 | pass |
| ATAC-seq | top1_share | 6 | 4 | 0.0925 | 0.1185 | [0.0786, 0.1888] | 0.0254 | 0.748 | 1.000 | pass |
| ATAC-seq | gc_slope | 6 | 4 | 2.5904 | 4.4988 | [3.2518, 5.0204] | 2.0506 | 0.200 | 0.724 | pass |
| ATAC-seq | map_slope | 6 | 4 | -0.2862 | 0.0211 | [-0.0496, 0.0664] | 0.2951 | 0.019 | 0.124 | pass |
| ATAC-seq | w1_log1p_cpm_25bp | 6 | 4 | 0.0650 | 0.0447 | [0.0439, 0.0751] | 0.0390 | 0.257 | 0.824 | pass |
| ATAC-seq | w1_log1p_cpm_1kb | 6 | 4 | 0.2279 | 0.1526 | [0.1227, 0.1888] | 0.1858 | 0.429 | 0.948 | pass |
| ATAC-seq | pearson_log1p_cpm_1kb | 6 | 4 | 0.5848 | 0.7218 | [0.6895, 0.7480] | 0.1447 | 0.062 | 0.319 | pass |
| ATAC-seq | zero_frac | 6 | 4 | 0.5195 | 0.4771 | [0.4271, 0.4997] | n/a | n/a | n/a | report |
| ATAC-seq | q50_cpm | 6 | 4 | 0.3845 | 0.7052 | [0.6954, 0.7469] | n/a | n/a | n/a | report |
| ATAC-seq | q90_cpm | 6 | 4 | 1.8751 | 1.7951 | [1.4202, 2.1181] | n/a | n/a | n/a | report |
| ATAC-seq | q99_cpm | 6 | 4 | 4.6282 | 4.3857 | [3.5876, 5.4546] | n/a | n/a | n/a | report |
| ATAC-seq | q999_cpm | 6 | 4 | 9.7130 | 14.9732 | [8.7213, 26.1424] | n/a | n/a | n/a | report |
| DNase-seq | acf_25bp | 10 | 16 | 0.8169 | 0.5982 | [0.3978, 0.7230] | 0.2166 | 0.000 | 0.003 | fail |
| DNase-seq | acf_100bp | 10 | 16 | 0.6808 | 0.4835 | [0.3307, 0.5925] | 0.1672 | 0.002 | 0.015 | fail |
| DNase-seq | acf_1kb | 10 | 16 | 0.3258 | 0.1621 | [0.1064, 0.3056] | 0.1085 | 0.000 | 0.003 | fail |
| DNase-seq | acf_10kb | 10 | 16 | 0.1591 | 0.0743 | [0.0474, 0.1806] | 0.0571 | 0.008 | 0.046 | fail |
| DNase-seq | acf_100kb | 10 | 16 | 0.1255 | 0.0480 | [0.0282, 0.1236] | 0.0562 | 0.000 | 0.003 | fail |
| DNase-seq | top1_share | 10 | 16 | 0.2441 | 0.2079 | [0.1083, 0.3238] | 0.0309 | 0.395 | 0.919 | pass |
| DNase-seq | gc_slope | 10 | 16 | 10.6868 | 3.7705 | [1.0419, 5.8894] | 6.0828 | 0.000 | 0.003 | fail |
| DNase-seq | map_slope | 10 | 16 | -0.6762 | -0.7072 | [-0.8379, -0.5621] | 0.0386 | 0.603 | 0.996 | pass |
| DNase-seq | w1_log1p_cpm_25bp | 10 | 16 | 0.1226 | 0.0687 | [0.0431, 0.1150] | 0.0450 | 0.001 | 0.008 | fail |
| DNase-seq | w1_log1p_cpm_1kb | 10 | 16 | 0.7669 | 0.2207 | [0.1619, 0.3175] | 0.4527 | 0.000 | 0.003 | fail |
| DNase-seq | pearson_log1p_cpm_1kb | 10 | 16 | 0.5435 | 0.6431 | [0.5778, 0.7039] | 0.0786 | 0.001 | 0.006 | fail |
| DNase-seq | zero_frac | 10 | 16 | 0.6917 | 0.5494 | [0.4998, 0.6556] | n/a | n/a | n/a | report |
| DNase-seq | q50_cpm | 10 | 16 | 0.0000 | 0.0000 | [0.0000, 0.2095] | n/a | n/a | n/a | report |
| DNase-seq | q90_cpm | 10 | 16 | 2.1460 | 1.6785 | [1.5969, 1.9243] | n/a | n/a | n/a | report |
| DNase-seq | q99_cpm | 10 | 16 | 8.5153 | 6.3994 | [4.2518, 9.1566] | n/a | n/a | n/a | report |
| DNase-seq | q999_cpm | 10 | 16 | 31.0615 | 29.5149 | [12.5458, 51.0857] | n/a | n/a | n/a | report |
| H2AFZ | acf_25bp | 2 | 5 | 0.6771 | 0.5117 | [0.4304, 0.7240] | n/a | n/a | n/a | not run |
| H2AFZ | acf_100bp | 2 | 5 | 0.4809 | 0.4488 | [0.2825, 0.5278] | n/a | n/a | n/a | not run |
| H2AFZ | acf_1kb | 2 | 5 | 0.1619 | 0.2072 | [0.0919, 0.2960] | n/a | n/a | n/a | not run |
| H2AFZ | acf_10kb | 2 | 5 | 0.0790 | 0.1075 | [0.0573, 0.1902] | n/a | n/a | n/a | not run |
| H2AFZ | acf_100kb | 2 | 5 | 0.0523 | 0.0638 | [0.0352, 0.1320] | n/a | n/a | n/a | not run |
| H2AFZ | top1_share | 2 | 5 | 0.1697 | 0.1402 | [0.0961, 0.1810] | n/a | n/a | n/a | not run |
| H2AFZ | gc_slope | 2 | 5 | 8.5170 | 3.1351 | [0.6076, 16.6364] | n/a | n/a | n/a | not run |
| H2AFZ | map_slope | 2 | 5 | -0.7715 | -0.8775 | [-0.9340, -0.6497] | n/a | n/a | n/a | not run |
| H2AFZ | w1_log1p_cpm_25bp | 2 | 5 | 0.1259 | 0.1046 | [0.0836, 0.1566] | n/a | n/a | n/a | not run |
| H2AFZ | w1_log1p_cpm_1kb | 2 | 5 | 0.6268 | 0.2923 | [0.2396, 0.5900] | n/a | n/a | n/a | not run |
| H2AFZ | pearson_log1p_cpm_1kb | 2 | 5 | 0.4892 | 0.5715 | [0.3696, 0.5911] | n/a | n/a | n/a | not run |
| H2AFZ | zero_frac | 2 | 5 | 0.7337 | 0.6378 | [0.4908, 0.7063] | n/a | n/a | n/a | report |
| H2AFZ | q50_cpm | 2 | 5 | 0.0000 | 0.0000 | [0.0000, 0.5802] | n/a | n/a | n/a | report |
| H2AFZ | q90_cpm | 2 | 5 | 2.4085 | 2.1864 | [1.5756, 2.8212] | n/a | n/a | n/a | report |
| H2AFZ | q99_cpm | 2 | 5 | 7.4484 | 5.4660 | [5.1331, 8.0707] | n/a | n/a | n/a | report |
| H2AFZ | q999_cpm | 2 | 5 | 19.5620 | 15.7131 | [9.9656, 21.1528] | n/a | n/a | n/a | report |
| H2AK5ac | acf_25bp | 2 | 4 | 0.9386 | 0.6356 | [0.4901, 0.7541] | n/a | n/a | n/a | not run |
| H2AK5ac | acf_100bp | 2 | 4 | 0.7474 | 0.5338 | [0.3907, 0.5793] | n/a | n/a | n/a | not run |
| H2AK5ac | acf_1kb | 2 | 4 | 0.3786 | 0.2966 | [0.2400, 0.4222] | n/a | n/a | n/a | not run |
| H2AK5ac | acf_10kb | 2 | 4 | 0.2575 | 0.2236 | [0.1893, 0.3171] | n/a | n/a | n/a | not run |
| H2AK5ac | acf_100kb | 2 | 4 | 0.1912 | 0.1657 | [0.1302, 0.2137] | n/a | n/a | n/a | not run |
| H2AK5ac | top1_share | 2 | 4 | 0.1689 | 0.1132 | [0.0756, 0.1914] | n/a | n/a | n/a | not run |
| H2AK5ac | gc_slope | 2 | 4 | 15.7873 | 11.3258 | [9.2090, 18.6071] | n/a | n/a | n/a | not run |
| H2AK5ac | map_slope | 2 | 4 | -0.6235 | -0.8048 | [-1.0858, -0.6196] | n/a | n/a | n/a | not run |
| H2AK5ac | w1_log1p_cpm_25bp | 2 | 4 | 0.1049 | 0.1112 | [0.0895, 0.1397] | n/a | n/a | n/a | not run |
| H2AK5ac | w1_log1p_cpm_1kb | 2 | 4 | 0.6218 | 0.3898 | [0.3646, 0.8476] | n/a | n/a | n/a | not run |
| H2AK5ac | pearson_log1p_cpm_1kb | 2 | 4 | 0.6772 | 0.7819 | [0.6604, 0.7945] | n/a | n/a | n/a | not run |
| H2AK5ac | zero_frac | 2 | 4 | 0.6156 | 0.6646 | [0.5141, 0.7409] | n/a | n/a | n/a | report |
| H2AK5ac | q50_cpm | 2 | 4 | 0.0000 | 0.0000 | [0.0000, 0.5615] | n/a | n/a | n/a | report |
| H2AK5ac | q90_cpm | 2 | 4 | 2.1725 | 2.3535 | [2.0248, 2.4446] | n/a | n/a | n/a | report |
| H2AK5ac | q99_cpm | 2 | 4 | 7.9770 | 6.4507 | [4.2836, 9.3359] | n/a | n/a | n/a | report |
| H2AK5ac | q999_cpm | 2 | 4 | 18.3199 | 11.1150 | [6.5169, 20.5805] | n/a | n/a | n/a | report |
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
| H2BK12ac | acf_25bp | 4 | 4 | 0.9227 | 0.8116 | [0.7674, 0.8841] | 0.1012 | 0.057 | 0.329 | pass |
| H2BK12ac | acf_100bp | 4 | 4 | 0.7614 | 0.6077 | [0.4825, 0.6301] | 0.1902 | 0.029 | 0.200 | pass |
| H2BK12ac | acf_1kb | 4 | 4 | 0.3822 | 0.3097 | [0.2198, 0.3585] | 0.0985 | 0.029 | 0.200 | pass |
| H2BK12ac | acf_10kb | 4 | 4 | 0.2633 | 0.2151 | [0.1634, 0.2680] | 0.0559 | 0.257 | 0.743 | pass |
| H2BK12ac | acf_100kb | 4 | 4 | 0.2081 | 0.1466 | [0.1196, 0.1898] | 0.0583 | 0.057 | 0.329 | pass |
| H2BK12ac | top1_share | 4 | 4 | 0.2120 | 0.1081 | [0.0752, 0.1537] | 0.1007 | 0.029 | 0.200 | pass |
| H2BK12ac | gc_slope | 4 | 4 | 17.3088 | 16.3289 | [9.2889, 21.2386] | 4.2609 | 0.486 | 1.000 | pass |
| H2BK12ac | map_slope | 4 | 4 | -0.7543 | -0.8045 | [-0.8245, -0.7573] | 0.0691 | 0.314 | 0.829 | pass |
| H2BK12ac | w1_log1p_cpm_25bp | 4 | 4 | 0.1022 | 0.1060 | [0.0924, 0.1312] | 0.0032 | 1.000 | 1.000 | pass |
| H2BK12ac | w1_log1p_cpm_1kb | 4 | 4 | 0.5167 | 0.4904 | [0.4784, 0.5400] | 0.0965 | 0.800 | 1.000 | pass |
| H2BK12ac | pearson_log1p_cpm_1kb | 4 | 4 | 0.7496 | 0.7663 | [0.7471, 0.7812] | 0.0167 | 0.900 | 1.000 | pass |
| H2BK12ac | zero_frac | 4 | 4 | 0.6364 | 0.5668 | [0.4432, 0.6431] | n/a | n/a | n/a | report |
| H2BK12ac | q50_cpm | 4 | 4 | 0.0000 | 0.0000 | [0.0000, 0.4329] | n/a | n/a | n/a | report |
| H2BK12ac | q90_cpm | 4 | 4 | 1.9623 | 2.1580 | [2.0471, 2.2909] | n/a | n/a | n/a | report |
| H2BK12ac | q99_cpm | 4 | 4 | 9.3166 | 5.7959 | [4.4508, 7.5808] | n/a | n/a | n/a | report |
| H2BK12ac | q999_cpm | 4 | 4 | 24.5157 | 11.1782 | [6.7908, 16.5726] | n/a | n/a | n/a | report |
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
| H2BK5ac | acf_25bp | 6 | 4 | 0.8994 | 0.6576 | [0.5084, 0.7984] | 0.2258 | 0.024 | 0.114 | pass |
| H2BK5ac | acf_100bp | 6 | 4 | 0.7860 | 0.5438 | [0.2890, 0.7031] | 0.2050 | 0.214 | 0.824 | pass |
| H2BK5ac | acf_1kb | 6 | 4 | 0.4099 | 0.2728 | [0.1138, 0.4051] | 0.1026 | 0.533 | 0.990 | pass |
| H2BK5ac | acf_10kb | 6 | 4 | 0.2449 | 0.1918 | [0.0744, 0.2404] | 0.0502 | 0.710 | 0.995 | pass |
| H2BK5ac | acf_100kb | 6 | 4 | 0.1931 | 0.1204 | [0.0499, 0.1844] | 0.0497 | 0.495 | 0.981 | pass |
| H2BK5ac | top1_share | 6 | 4 | 0.1889 | 0.0876 | [0.0715, 0.2233] | 0.0560 | 0.319 | 0.933 | pass |
| H2BK5ac | gc_slope | 6 | 4 | 16.7853 | 6.6484 | [4.0699, 10.5783] | 7.1697 | 0.105 | 0.486 | pass |
| H2BK5ac | map_slope | 6 | 4 | -0.6725 | -0.7609 | [-0.7941, -0.5675] | 0.0574 | 0.586 | 0.995 | pass |
| H2BK5ac | w1_log1p_cpm_25bp | 6 | 4 | 0.1368 | 0.1208 | [0.1207, 0.1586] | 0.0161 | 0.862 | 1.000 | pass |
| H2BK5ac | w1_log1p_cpm_1kb | 6 | 4 | 0.8465 | 0.4369 | [0.2683, 0.5493] | 0.3564 | 0.176 | 0.733 | pass |
| H2BK5ac | pearson_log1p_cpm_1kb | 6 | 4 | 0.5940 | 0.6029 | [0.5420, 0.6555] | 0.0264 | 0.967 | 1.000 | pass |
| H2BK5ac | zero_frac | 6 | 4 | 0.6464 | 0.5665 | [0.4756, 0.6974] | n/a | n/a | n/a | report |
| H2BK5ac | q50_cpm | 6 | 4 | 0.0000 | 0.0000 | [0.0000, 0.4638] | n/a | n/a | n/a | report |
| H2BK5ac | q90_cpm | 6 | 4 | 2.1576 | 2.2564 | [2.1830, 2.4527] | n/a | n/a | n/a | report |
| H2BK5ac | q99_cpm | 6 | 4 | 8.6208 | 4.8027 | [4.4089, 9.0998] | n/a | n/a | n/a | report |
| H2BK5ac | q999_cpm | 6 | 4 | 21.6089 | 8.5986 | [6.3823, 26.3714] | n/a | n/a | n/a | report |
| H3K14ac | acf_25bp | 2 | 4 | 0.8461 | 0.6699 | [0.6041, 0.7118] | n/a | n/a | n/a | not run |
| H3K14ac | acf_100bp | 2 | 4 | 0.5699 | 0.4987 | [0.4403, 0.5388] | n/a | n/a | n/a | not run |
| H3K14ac | acf_1kb | 2 | 4 | 0.3043 | 0.2661 | [0.2053, 0.3598] | n/a | n/a | n/a | not run |
| H3K14ac | acf_10kb | 2 | 4 | 0.1989 | 0.1866 | [0.1406, 0.2605] | n/a | n/a | n/a | not run |
| H3K14ac | acf_100kb | 2 | 4 | 0.1594 | 0.1450 | [0.1098, 0.1871] | n/a | n/a | n/a | not run |
| H3K14ac | top1_share | 2 | 4 | 0.2567 | 0.1359 | [0.1050, 0.1645] | n/a | n/a | n/a | not run |
| H3K14ac | gc_slope | 2 | 4 | 18.2905 | 15.9534 | [7.8742, 22.3067] | n/a | n/a | n/a | not run |
| H3K14ac | map_slope | 2 | 4 | -0.6688 | -0.8699 | [-1.0410, -0.7869] | n/a | n/a | n/a | not run |
| H3K14ac | w1_log1p_cpm_25bp | 2 | 4 | 0.1028 | 0.0622 | [0.0470, 0.0851] | n/a | n/a | n/a | not run |
| H3K14ac | w1_log1p_cpm_1kb | 2 | 4 | 0.4447 | 0.2232 | [0.1947, 0.3298] | n/a | n/a | n/a | not run |
| H3K14ac | pearson_log1p_cpm_1kb | 2 | 4 | 0.7159 | 0.7628 | [0.5997, 0.7904] | n/a | n/a | n/a | not run |
| H3K14ac | zero_frac | 2 | 4 | 0.7735 | 0.6924 | [0.6344, 0.7175] | n/a | n/a | n/a | report |
| H3K14ac | q50_cpm | 2 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K14ac | q90_cpm | 2 | 4 | 2.2002 | 2.3395 | [2.1757, 2.5858] | n/a | n/a | n/a | report |
| H3K14ac | q99_cpm | 2 | 4 | 10.3263 | 6.9585 | [5.6721, 7.7573] | n/a | n/a | n/a | report |
| H3K14ac | q999_cpm | 2 | 4 | 32.0548 | 14.3096 | [10.3043, 17.9484] | n/a | n/a | n/a | report |
| H3K23ac | acf_25bp | 2 | 3 | 0.8768 | 0.3737 | [0.3534, 0.3747] | n/a | n/a | n/a | not run |
| H3K23ac | acf_100bp | 2 | 3 | 0.7676 | 0.2782 | [0.2181, 0.2882] | n/a | n/a | n/a | not run |
| H3K23ac | acf_1kb | 2 | 3 | 0.3410 | 0.1324 | [0.1053, 0.1917] | n/a | n/a | n/a | not run |
| H3K23ac | acf_10kb | 2 | 3 | 0.2256 | 0.0977 | [0.0801, 0.1341] | n/a | n/a | n/a | not run |
| H3K23ac | acf_100kb | 2 | 3 | 0.1851 | 0.0808 | [0.0653, 0.0935] | n/a | n/a | n/a | not run |
| H3K23ac | top1_share | 2 | 3 | 0.1869 | 0.1522 | [0.1195, 0.1880] | n/a | n/a | n/a | not run |
| H3K23ac | gc_slope | 2 | 3 | 19.2841 | 15.1546 | [7.3124, 20.2974] | n/a | n/a | n/a | not run |
| H3K23ac | map_slope | 2 | 3 | -0.6094 | -0.7444 | [-1.1230, -0.5839] | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_25bp | 2 | 3 | 0.1019 | 0.0750 | [0.0748, 0.1307] | n/a | n/a | n/a | not run |
| H3K23ac | w1_log1p_cpm_1kb | 2 | 3 | 0.7951 | 0.3727 | [0.2691, 0.3813] | n/a | n/a | n/a | not run |
| H3K23ac | pearson_log1p_cpm_1kb | 2 | 3 | 0.6846 | 0.6296 | [0.5063, 0.6435] | n/a | n/a | n/a | not run |
| H3K23ac | zero_frac | 2 | 3 | 0.7670 | 0.8529 | [0.7866, 0.8547] | n/a | n/a | n/a | report |
| H3K23ac | q50_cpm | 2 | 3 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K23ac | q90_cpm | 2 | 3 | 2.3771 | 3.6565 | [2.5479, 3.8449] | n/a | n/a | n/a | report |
| H3K23ac | q99_cpm | 2 | 3 | 9.6905 | 7.7316 | [7.3200, 10.6458] | n/a | n/a | n/a | report |
| H3K23ac | q999_cpm | 2 | 3 | 18.7044 | 15.4631 | [10.2755, 18.0008] | n/a | n/a | n/a | report |
| H3K27ac | acf_25bp | 16 | 17 | 0.8037 | 0.5158 | [0.2820, 0.7454] | 0.1768 | 0.019 | 0.113 | pass |
| H3K27ac | acf_100bp | 16 | 17 | 0.5004 | 0.4263 | [0.2415, 0.6848] | 0.0917 | 0.247 | 0.816 | pass |
| H3K27ac | acf_1kb | 16 | 17 | 0.0906 | 0.1854 | [0.1106, 0.4810] | 0.0702 | 0.253 | 0.827 | pass |
| H3K27ac | acf_10kb | 16 | 17 | 0.0543 | 0.1032 | [0.0580, 0.1940] | 0.0271 | 0.253 | 0.828 | pass |
| H3K27ac | acf_100kb | 16 | 17 | 0.0416 | 0.0720 | [0.0312, 0.1016] | 0.0206 | 0.179 | 0.689 | pass |
| H3K27ac | top1_share | 16 | 17 | 0.1359 | 0.1813 | [0.0819, 0.4857] | 0.0536 | 0.424 | 0.966 | pass |
| H3K27ac | gc_slope | 16 | 17 | 6.3137 | 5.4098 | [0.1607, 10.3507] | 2.2465 | 0.231 | 0.791 | pass |
| H3K27ac | map_slope | 16 | 17 | -0.6659 | -0.7054 | [-0.9328, -0.5170] | 0.0387 | 0.644 | 0.999 | pass |
| H3K27ac | w1_log1p_cpm_25bp | 16 | 17 | 0.1507 | 0.1420 | [0.1107, 0.1890] | 0.0084 | 0.820 | 1.000 | pass |
| H3K27ac | w1_log1p_cpm_1kb | 16 | 17 | 0.5840 | 0.4121 | [0.2931, 1.0507] | 0.3020 | 0.024 | 0.140 | pass |
| H3K27ac | pearson_log1p_cpm_1kb | 16 | 17 | 0.4592 | 0.5020 | [0.4006, 0.5678] | 0.0604 | 0.032 | 0.181 | pass |
| H3K27ac | zero_frac | 16 | 17 | 0.7595 | 0.6375 | [0.4890, 0.8134] | n/a | n/a | n/a | report |
| H3K27ac | q50_cpm | 16 | 17 | 0.0000 | 0.0000 | [0.0000, 0.8625] | n/a | n/a | n/a | report |
| H3K27ac | q90_cpm | 16 | 17 | 2.3558 | 1.7041 | [1.1834, 2.2217] | n/a | n/a | n/a | report |
| H3K27ac | q99_cpm | 16 | 17 | 7.0775 | 6.5361 | [4.0758, 11.4513] | n/a | n/a | n/a | report |
| H3K27ac | q999_cpm | 16 | 17 | 14.8567 | 23.1347 | [8.4745, 70.0376] | n/a | n/a | n/a | report |
| H3K27me3 | acf_25bp | 16 | 10 | 0.6890 | 0.3609 | [0.2469, 0.6535] | 0.2264 | 0.005 | 0.040 | fail |
| H3K27me3 | acf_100bp | 16 | 10 | 0.4642 | 0.2573 | [0.1523, 0.5759] | 0.1545 | 0.065 | 0.322 | pass |
| H3K27me3 | acf_1kb | 16 | 10 | 0.1128 | 0.1397 | [0.0599, 0.3988] | 0.0405 | 0.961 | 1.000 | pass |
| H3K27me3 | acf_10kb | 16 | 10 | 0.0863 | 0.0917 | [0.0420, 0.3046] | 0.0247 | 0.990 | 1.000 | pass |
| H3K27me3 | acf_100kb | 16 | 10 | 0.0608 | 0.0584 | [0.0240, 0.1930] | 0.0167 | 0.965 | 1.000 | pass |
| H3K27me3 | top1_share | 16 | 10 | 0.1339 | 0.1060 | [0.0733, 0.1950] | 0.0243 | 0.524 | 0.987 | pass |
| H3K27me3 | gc_slope | 16 | 10 | 7.5471 | 7.6377 | [1.0318, 12.1489] | 1.4425 | 0.798 | 1.000 | pass |
| H3K27me3 | map_slope | 16 | 10 | -0.7278 | -0.7235 | [-1.0005, -0.5757] | 0.0794 | 0.194 | 0.687 | pass |
| H3K27me3 | w1_log1p_cpm_25bp | 16 | 10 | 0.0878 | 0.0864 | [0.0672, 0.1881] | 0.0088 | 0.952 | 1.000 | pass |
| H3K27me3 | w1_log1p_cpm_1kb | 16 | 10 | 0.3989 | 0.1636 | [0.1299, 0.8559] | 0.2276 | 0.087 | 0.402 | pass |
| H3K27me3 | pearson_log1p_cpm_1kb | 16 | 10 | 0.5464 | 0.5703 | [0.5008, 0.6710] | 0.0604 | 0.176 | 0.653 | pass |
| H3K27me3 | zero_frac | 16 | 10 | 0.7284 | 0.7233 | [0.5550, 0.7732] | n/a | n/a | n/a | report |
| H3K27me3 | q50_cpm | 16 | 10 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K27me3 | q90_cpm | 16 | 10 | 2.3748 | 1.8765 | [1.7490, 2.6221] | n/a | n/a | n/a | report |
| H3K27me3 | q99_cpm | 16 | 10 | 7.0238 | 5.5238 | [4.0630, 9.5963] | n/a | n/a | n/a | report |
| H3K27me3 | q999_cpm | 16 | 10 | 12.8409 | 10.9822 | [6.6303, 24.5512] | n/a | n/a | n/a | report |
| H3K36me3 | acf_25bp | 16 | 15 | 0.7305 | 0.5469 | [0.2788, 0.7095] | 0.1341 | 0.057 | 0.309 | pass |
| H3K36me3 | acf_100bp | 16 | 15 | 0.4736 | 0.3780 | [0.2222, 0.6288] | 0.1053 | 0.204 | 0.737 | pass |
| H3K36me3 | acf_1kb | 16 | 15 | 0.1968 | 0.2400 | [0.1041, 0.5057] | 0.0672 | 0.586 | 0.996 | pass |
| H3K36me3 | acf_10kb | 16 | 15 | 0.1462 | 0.1798 | [0.0787, 0.3916] | 0.0507 | 0.543 | 0.992 | pass |
| H3K36me3 | acf_100kb | 16 | 15 | 0.0674 | 0.0955 | [0.0402, 0.1845] | 0.0219 | 0.531 | 0.992 | pass |
| H3K36me3 | top1_share | 16 | 15 | 0.1236 | 0.1221 | [0.0685, 0.2010] | 0.0140 | 0.794 | 1.000 | pass |
| H3K36me3 | gc_slope | 16 | 15 | 5.0870 | 6.8534 | [-0.6250, 10.5943] | 1.1210 | 0.806 | 1.000 | pass |
| H3K36me3 | map_slope | 16 | 15 | -0.8108 | -0.7575 | [-0.9938, -0.5769] | 0.0398 | 0.703 | 1.000 | pass |
| H3K36me3 | w1_log1p_cpm_25bp | 16 | 15 | 0.1007 | 0.0963 | [0.0758, 0.1932] | 0.0115 | 0.667 | 1.000 | pass |
| H3K36me3 | w1_log1p_cpm_1kb | 16 | 15 | 0.4163 | 0.3527 | [0.2445, 0.7403] | 0.2623 | 0.042 | 0.237 | pass |
| H3K36me3 | pearson_log1p_cpm_1kb | 16 | 15 | 0.5126 | 0.5979 | [0.4669, 0.6490] | 0.0788 | 0.002 | 0.017 | fail |
| H3K36me3 | zero_frac | 16 | 15 | 0.7354 | 0.6855 | [0.4962, 0.7726] | n/a | n/a | n/a | report |
| H3K36me3 | q50_cpm | 16 | 15 | 0.0000 | 0.0000 | [0.0000, 0.2511] | n/a | n/a | n/a | report |
| H3K36me3 | q90_cpm | 16 | 15 | 2.3036 | 2.1490 | [1.6623, 2.8263] | n/a | n/a | n/a | report |
| H3K36me3 | q99_cpm | 16 | 15 | 6.6759 | 6.7867 | [3.6712, 10.9302] | n/a | n/a | n/a | report |
| H3K36me3 | q999_cpm | 16 | 15 | 12.2079 | 11.6052 | [6.1736, 19.5087] | n/a | n/a | n/a | report |
| H3K4ac | acf_25bp | 4 | 5 | 0.6130 | 0.4273 | [0.2802, 0.5496] | 0.2242 | 0.079 | 0.421 | pass |
| H3K4ac | acf_100bp | 4 | 5 | 0.3665 | 0.3110 | [0.2170, 0.4482] | 0.0897 | 0.587 | 1.000 | pass |
| H3K4ac | acf_1kb | 4 | 5 | 0.0842 | 0.1469 | [0.0905, 0.3280] | 0.0901 | 0.222 | 0.817 | pass |
| H3K4ac | acf_10kb | 4 | 5 | 0.0594 | 0.1100 | [0.0667, 0.2032] | 0.0599 | 0.119 | 0.556 | pass |
| H3K4ac | acf_100kb | 4 | 5 | 0.0420 | 0.0802 | [0.0516, 0.1216] | 0.0355 | 0.111 | 0.540 | pass |
| H3K4ac | top1_share | 4 | 5 | 0.1638 | 0.1384 | [0.0870, 0.2463] | 0.0322 | 0.929 | 1.000 | pass |
| H3K4ac | gc_slope | 4 | 5 | 7.2880 | 10.6614 | [8.2564, 17.2366] | 3.7222 | 0.214 | 0.802 | pass |
| H3K4ac | map_slope | 4 | 5 | -0.7275 | -0.7709 | [-1.0839, -0.6726] | 0.1004 | 0.810 | 1.000 | pass |
| H3K4ac | w1_log1p_cpm_25bp | 4 | 5 | 0.1030 | 0.1244 | [0.0873, 0.1904] | 0.0243 | 0.825 | 1.000 | pass |
| H3K4ac | w1_log1p_cpm_1kb | 4 | 5 | 0.5578 | 0.4401 | [0.3905, 0.8933] | 0.0908 | 0.778 | 1.000 | pass |
| H3K4ac | pearson_log1p_cpm_1kb | 4 | 5 | 0.5588 | 0.7154 | [0.5408, 0.7230] | 0.1387 | 0.063 | 0.349 | pass |
| H3K4ac | zero_frac | 4 | 5 | 0.8196 | 0.8023 | [0.6586, 0.8499] | n/a | n/a | n/a | report |
| H3K4ac | q50_cpm | 4 | 5 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4ac | q90_cpm | 4 | 5 | 3.0553 | 2.6964 | [2.3564, 2.8110] | n/a | n/a | n/a | report |
| H3K4ac | q99_cpm | 4 | 5 | 8.4232 | 8.0851 | [5.6773, 10.6830] | n/a | n/a | n/a | report |
| H3K4ac | q999_cpm | 4 | 5 | 15.8377 | 13.4751 | [8.2887, 28.1164] | n/a | n/a | n/a | report |
| H3K4me1 | acf_25bp | 16 | 13 | 0.7454 | 0.5671 | [0.2425, 0.7471] | 0.1940 | 0.000 | 0.004 | fail |
| H3K4me1 | acf_100bp | 16 | 13 | 0.5235 | 0.4054 | [0.1988, 0.6866] | 0.1066 | 0.136 | 0.589 | pass |
| H3K4me1 | acf_1kb | 16 | 13 | 0.1504 | 0.2347 | [0.0965, 0.4721] | 0.0927 | 0.182 | 0.704 | pass |
| H3K4me1 | acf_10kb | 16 | 13 | 0.0843 | 0.1219 | [0.0589, 0.2645] | 0.0371 | 0.360 | 0.927 | pass |
| H3K4me1 | acf_100kb | 16 | 13 | 0.0525 | 0.0749 | [0.0252, 0.1797] | 0.0184 | 0.714 | 1.000 | pass |
| H3K4me1 | top1_share | 16 | 13 | 0.1255 | 0.1474 | [0.0601, 0.3206] | 0.0392 | 0.212 | 0.758 | pass |
| H3K4me1 | gc_slope | 16 | 13 | 4.2321 | 4.9129 | [-1.0936, 12.5152] | 1.3526 | 0.709 | 1.000 | pass |
| H3K4me1 | map_slope | 16 | 13 | -0.7207 | -0.8093 | [-1.0234, -0.5179] | 0.0856 | 0.186 | 0.710 | pass |
| H3K4me1 | w1_log1p_cpm_25bp | 16 | 13 | 0.0978 | 0.1033 | [0.0791, 0.2230] | 0.0144 | 0.651 | 0.997 | pass |
| H3K4me1 | w1_log1p_cpm_1kb | 16 | 13 | 0.5372 | 0.4457 | [0.3754, 0.7899] | 0.1109 | 0.423 | 0.962 | pass |
| H3K4me1 | pearson_log1p_cpm_1kb | 16 | 13 | 0.4240 | 0.4687 | [0.4181, 0.5294] | 0.0626 | 0.080 | 0.410 | pass |
| H3K4me1 | zero_frac | 16 | 13 | 0.7136 | 0.7099 | [0.4932, 0.7772] | n/a | n/a | n/a | report |
| H3K4me1 | q50_cpm | 16 | 13 | 0.0000 | 0.0000 | [0.0000, 0.9483] | n/a | n/a | n/a | report |
| H3K4me1 | q90_cpm | 16 | 13 | 2.4506 | 1.8001 | [1.0797, 2.6393] | n/a | n/a | n/a | report |
| H3K4me1 | q99_cpm | 16 | 13 | 7.1500 | 7.2004 | [3.7935, 13.7422] | n/a | n/a | n/a | report |
| H3K4me1 | q999_cpm | 16 | 13 | 11.9166 | 14.4008 | [5.3103, 36.7297] | n/a | n/a | n/a | report |
| H3K4me2 | acf_25bp | 6 | 6 | 0.9100 | 0.7597 | [0.4433, 0.8374] | 0.1516 | 0.143 | 0.545 | pass |
| H3K4me2 | acf_100bp | 6 | 6 | 0.7224 | 0.6612 | [0.3308, 0.7941] | 0.1131 | 0.571 | 0.996 | pass |
| H3K4me2 | acf_1kb | 6 | 6 | 0.4232 | 0.3839 | [0.1654, 0.5053] | 0.0834 | 0.576 | 0.996 | pass |
| H3K4me2 | acf_10kb | 6 | 6 | 0.0987 | 0.1225 | [0.0655, 0.1442] | 0.0263 | 0.184 | 0.643 | pass |
| H3K4me2 | acf_100kb | 6 | 6 | 0.0746 | 0.0717 | [0.0429, 0.0901] | 0.0046 | 0.931 | 1.000 | pass |
| H3K4me2 | top1_share | 6 | 6 | 0.4542 | 0.3702 | [0.1913, 0.4937] | 0.0795 | 0.554 | 0.996 | pass |
| H3K4me2 | gc_slope | 6 | 6 | 11.4965 | 7.5937 | [4.7648, 8.0377] | 4.5014 | 0.030 | 0.189 | pass |
| H3K4me2 | map_slope | 6 | 6 | -0.6558 | -0.7203 | [-0.9869, -0.4513] | 0.1157 | 0.325 | 0.921 | pass |
| H3K4me2 | w1_log1p_cpm_25bp | 6 | 6 | 0.1127 | 0.1027 | [0.0773, 0.1427] | 0.0136 | 0.641 | 0.999 | pass |
| H3K4me2 | w1_log1p_cpm_1kb | 6 | 6 | 0.8951 | 0.3953 | [0.3390, 0.7696] | 0.4032 | 0.062 | 0.313 | pass |
| H3K4me2 | pearson_log1p_cpm_1kb | 6 | 6 | 0.4876 | 0.4512 | [0.4367, 0.4725] | 0.0314 | 0.320 | 0.920 | pass |
| H3K4me2 | zero_frac | 6 | 6 | 0.8340 | 0.7445 | [0.6451, 0.8398] | n/a | n/a | n/a | report |
| H3K4me2 | q50_cpm | 6 | 6 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me2 | q90_cpm | 6 | 6 | 1.2098 | 1.2036 | [1.1119, 1.8928] | n/a | n/a | n/a | report |
| H3K4me2 | q99_cpm | 6 | 6 | 13.5447 | 13.2395 | [7.3843, 15.5534] | n/a | n/a | n/a | report |
| H3K4me2 | q999_cpm | 6 | 6 | 57.0608 | 43.7614 | [22.4687, 61.6077] | n/a | n/a | n/a | report |
| H3K4me3 | acf_25bp | 16 | 23 | 0.6892 | 0.4654 | [0.2272, 0.7060] | 0.2352 | 0.000 | 0.005 | fail |
| H3K4me3 | acf_100bp | 16 | 23 | 0.4786 | 0.3650 | [0.1784, 0.6090] | 0.1267 | 0.030 | 0.187 | pass |
| H3K4me3 | acf_1kb | 16 | 23 | 0.1667 | 0.1777 | [0.0463, 0.3576] | 0.0454 | 0.532 | 0.995 | pass |
| H3K4me3 | acf_10kb | 16 | 23 | 0.0419 | 0.0298 | [0.0177, 0.0646] | 0.0058 | 0.373 | 0.955 | pass |
| H3K4me3 | acf_100kb | 16 | 23 | 0.0367 | 0.0234 | [0.0088, 0.0539] | 0.0075 | 0.128 | 0.593 | pass |
| H3K4me3 | top1_share | 16 | 23 | 0.3071 | 0.3312 | [0.0906, 0.7554] | 0.0353 | 0.969 | 1.000 | pass |
| H3K4me3 | gc_slope | 16 | 23 | 8.0542 | 6.7139 | [0.1499, 12.2876] | 1.7017 | 0.361 | 0.947 | pass |
| H3K4me3 | map_slope | 16 | 23 | -0.6520 | -0.5838 | [-0.8198, -0.4129] | 0.0552 | 0.395 | 0.967 | pass |
| H3K4me3 | w1_log1p_cpm_25bp | 16 | 23 | 0.1454 | 0.1631 | [0.1125, 0.2004] | 0.0142 | 0.251 | 0.853 | pass |
| H3K4me3 | w1_log1p_cpm_1kb | 16 | 23 | 0.6428 | 0.5653 | [0.4057, 1.2823] | 0.1790 | 0.145 | 0.642 | pass |
| H3K4me3 | pearson_log1p_cpm_1kb | 16 | 23 | 0.3314 | 0.4302 | [0.3423, 0.5064] | 0.0793 | 0.000 | 0.005 | fail |
| H3K4me3 | zero_frac | 16 | 23 | 0.7899 | 0.7852 | [0.6216, 0.9273] | n/a | n/a | n/a | report |
| H3K4me3 | q50_cpm | 16 | 23 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H3K4me3 | q90_cpm | 16 | 23 | 1.8417 | 1.5809 | [0.0000, 2.6145] | n/a | n/a | n/a | report |
| H3K4me3 | q99_cpm | 16 | 23 | 7.7069 | 5.6791 | [4.3086, 8.0568] | n/a | n/a | n/a | report |
| H3K4me3 | q999_cpm | 16 | 23 | 51.6212 | 51.1337 | [11.0368, 145.1943] | n/a | n/a | n/a | report |
| H3K79me1 | acf_25bp | 2 | 4 | 0.6622 | 0.8350 | [0.7832, 0.8842] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100bp | 2 | 4 | 0.4597 | 0.6488 | [0.5654, 0.7580] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_1kb | 2 | 4 | 0.1079 | 0.3404 | [0.2606, 0.5457] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_10kb | 2 | 4 | 0.0870 | 0.2499 | [0.2100, 0.4652] | n/a | n/a | n/a | not run |
| H3K79me1 | acf_100kb | 2 | 4 | 0.0548 | 0.1620 | [0.1349, 0.2624] | n/a | n/a | n/a | not run |
| H3K79me1 | top1_share | 2 | 4 | 0.0744 | 0.1011 | [0.0700, 0.1661] | n/a | n/a | n/a | not run |
| H3K79me1 | gc_slope | 2 | 4 | 4.3630 | 7.2045 | [6.4880, 16.3737] | n/a | n/a | n/a | not run |
| H3K79me1 | map_slope | 2 | 4 | -0.7913 | -0.8228 | [-0.9151, -0.6588] | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_25bp | 2 | 4 | 0.1026 | 0.1446 | [0.1265, 0.1635] | n/a | n/a | n/a | not run |
| H3K79me1 | w1_log1p_cpm_1kb | 2 | 4 | 0.4685 | 0.5900 | [0.5698, 0.7004] | n/a | n/a | n/a | not run |
| H3K79me1 | pearson_log1p_cpm_1kb | 2 | 4 | 0.5852 | 0.6654 | [0.6125, 0.6834] | n/a | n/a | n/a | not run |
| H3K79me1 | zero_frac | 2 | 4 | 0.5007 | 0.5209 | [0.3918, 0.6354] | n/a | n/a | n/a | report |
| H3K79me1 | q50_cpm | 2 | 4 | 0.3291 | 0.2487 | [0.0000, 0.6193] | n/a | n/a | n/a | report |
| H3K79me1 | q90_cpm | 2 | 4 | 2.2700 | 1.9218 | [1.7159, 1.9797] | n/a | n/a | n/a | report |
| H3K79me1 | q99_cpm | 2 | 4 | 4.2110 | 5.7648 | [4.0554, 7.4814] | n/a | n/a | n/a | report |
| H3K79me1 | q999_cpm | 2 | 4 | 6.8017 | 9.2877 | [6.5540, 18.8619] | n/a | n/a | n/a | report |
| H3K79me2 | acf_25bp | 2 | 5 | 0.8963 | 0.9184 | [0.8312, 0.9585] | n/a | n/a | n/a | not run |
| H3K79me2 | acf_100bp | 2 | 5 | 0.7761 | 0.7608 | [0.6867, 0.8578] | n/a | n/a | n/a | not run |
| H3K79me2 | acf_1kb | 2 | 5 | 0.5060 | 0.5106 | [0.3436, 0.7366] | n/a | n/a | n/a | not run |
| H3K79me2 | acf_10kb | 2 | 5 | 0.3643 | 0.3416 | [0.2511, 0.5689] | n/a | n/a | n/a | not run |
| H3K79me2 | acf_100kb | 2 | 5 | 0.1728 | 0.1774 | [0.1054, 0.2322] | n/a | n/a | n/a | not run |
| H3K79me2 | top1_share | 2 | 5 | 0.1778 | 0.1701 | [0.0754, 0.2817] | n/a | n/a | n/a | not run |
| H3K79me2 | gc_slope | 2 | 5 | 7.2482 | 5.0365 | [-0.5412, 16.1513] | n/a | n/a | n/a | not run |
| H3K79me2 | map_slope | 2 | 5 | -0.7495 | -0.7658 | [-0.9559, -0.5931] | n/a | n/a | n/a | not run |
| H3K79me2 | w1_log1p_cpm_25bp | 2 | 5 | 0.1055 | 0.1645 | [0.1406, 0.1886] | n/a | n/a | n/a | not run |
| H3K79me2 | w1_log1p_cpm_1kb | 2 | 5 | 0.5197 | 0.7027 | [0.5556, 0.7625] | n/a | n/a | n/a | not run |
| H3K79me2 | pearson_log1p_cpm_1kb | 2 | 5 | 0.6662 | 0.5771 | [0.4603, 0.6247] | n/a | n/a | n/a | not run |
| H3K79me2 | zero_frac | 2 | 5 | 0.5514 | 0.5018 | [0.2028, 0.5800] | n/a | n/a | n/a | report |
| H3K79me2 | q50_cpm | 2 | 5 | 0.2020 | 0.0000 | [0.0000, 0.4814] | n/a | n/a | n/a | report |
| H3K79me2 | q90_cpm | 2 | 5 | 2.0936 | 1.5679 | [1.2700, 2.2038] | n/a | n/a | n/a | report |
| H3K79me2 | q99_cpm | 2 | 5 | 8.3744 | 6.0149 | [3.7313, 13.3294] | n/a | n/a | n/a | report |
| H3K79me2 | q999_cpm | 2 | 5 | 19.1607 | 20.5772 | [7.6470, 29.7435] | n/a | n/a | n/a | report |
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
| H3K9me3 | acf_25bp | 16 | 13 | 0.7908 | 0.4632 | [0.2782, 0.8032] | 0.2670 | 0.001 | 0.013 | fail |
| H3K9me3 | acf_100bp | 16 | 13 | 0.5610 | 0.3213 | [0.1680, 0.6578] | 0.1418 | 0.073 | 0.399 | pass |
| H3K9me3 | acf_1kb | 16 | 13 | 0.0684 | 0.1454 | [0.0754, 0.2689] | 0.0729 | 0.071 | 0.392 | pass |
| H3K9me3 | acf_10kb | 16 | 13 | 0.0387 | 0.0879 | [0.0499, 0.1474] | 0.0284 | 0.104 | 0.512 | pass |
| H3K9me3 | acf_100kb | 16 | 13 | 0.0264 | 0.0567 | [0.0268, 0.0864] | 0.0175 | 0.114 | 0.544 | pass |
| H3K9me3 | top1_share | 16 | 13 | 0.1127 | 0.0851 | [0.0486, 0.1167] | 0.0253 | 0.004 | 0.033 | fail |
| H3K9me3 | gc_slope | 16 | 13 | -1.0971 | 0.2026 | [-3.2491, 10.0121] | 3.8892 | 0.009 | 0.065 | fail |
| H3K9me3 | map_slope | 16 | 13 | -0.6717 | -0.5203 | [-0.7751, -0.3348] | 0.1456 | 0.006 | 0.047 | fail |
| H3K9me3 | w1_log1p_cpm_25bp | 16 | 13 | 0.1426 | 0.1337 | [0.1135, 0.1686] | 0.0127 | 0.610 | 0.999 | pass |
| H3K9me3 | w1_log1p_cpm_1kb | 16 | 13 | 0.5383 | 0.1944 | [0.1664, 0.2959] | 0.2649 | 0.002 | 0.015 | fail |
| H3K9me3 | pearson_log1p_cpm_1kb | 16 | 13 | 0.3561 | 0.4997 | [0.3676, 0.5609] | 0.1031 | 0.005 | 0.037 | fail |
| H3K9me3 | zero_frac | 16 | 13 | 0.6778 | 0.5568 | [0.3646, 0.6746] | n/a | n/a | n/a | report |
| H3K9me3 | q50_cpm | 16 | 13 | 0.0000 | 0.0000 | [0.0000, 0.7212] | n/a | n/a | n/a | report |
| H3K9me3 | q90_cpm | 16 | 13 | 2.5326 | 2.0921 | [1.6739, 2.8737] | n/a | n/a | n/a | report |
| H3K9me3 | q99_cpm | 16 | 13 | 6.2928 | 4.6375 | [3.0038, 5.9249] | n/a | n/a | n/a | report |
| H3K9me3 | q999_cpm | 16 | 13 | 10.3249 | 7.7372 | [4.5031, 12.9273] | n/a | n/a | n/a | report |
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
| H4K5ac | acf_25bp | 2 | 3 | 0.7518 | 0.8521 | [0.7354, 0.9034] | n/a | n/a | n/a | not run |
| H4K5ac | acf_100bp | 2 | 3 | 0.3827 | 0.7134 | [0.4111, 0.7567] | n/a | n/a | n/a | not run |
| H4K5ac | acf_1kb | 2 | 3 | 0.1623 | 0.2573 | [0.2034, 0.5389] | n/a | n/a | n/a | not run |
| H4K5ac | acf_10kb | 2 | 3 | 0.1142 | 0.1896 | [0.1239, 0.3535] | n/a | n/a | n/a | not run |
| H4K5ac | acf_100kb | 2 | 3 | 0.0850 | 0.1455 | [0.0838, 0.2294] | n/a | n/a | n/a | not run |
| H4K5ac | top1_share | 2 | 3 | 0.0875 | 0.0862 | [0.0646, 0.2243] | n/a | n/a | n/a | not run |
| H4K5ac | gc_slope | 2 | 3 | 7.4087 | 8.0472 | [5.6797, 8.1972] | n/a | n/a | n/a | not run |
| H4K5ac | map_slope | 2 | 3 | -0.7892 | -0.9463 | [-1.1720, -0.6719] | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_25bp | 2 | 3 | 0.1127 | 0.1593 | [0.1361, 0.1911] | n/a | n/a | n/a | not run |
| H4K5ac | w1_log1p_cpm_1kb | 2 | 3 | 0.0734 | 0.6003 | [0.5906, 1.0565] | n/a | n/a | n/a | not run |
| H4K5ac | pearson_log1p_cpm_1kb | 2 | 3 | 0.7099 | 0.6390 | [0.4930, 0.6398] | n/a | n/a | n/a | not run |
| H4K5ac | zero_frac | 2 | 3 | 0.5228 | 0.4825 | [0.3292, 0.6339] | n/a | n/a | n/a | report |
| H4K5ac | q50_cpm | 2 | 3 | 0.0000 | 0.3350 | [0.0335, 0.6728] | n/a | n/a | n/a | report |
| H4K5ac | q90_cpm | 2 | 3 | 2.3116 | 1.6748 | [1.6502, 2.0855] | n/a | n/a | n/a | report |
| H4K5ac | q99_cpm | 2 | 3 | 4.9948 | 4.2624 | [3.4408, 9.3226] | n/a | n/a | n/a | report |
| H4K5ac | q999_cpm | 2 | 3 | 8.3489 | 9.2351 | [6.3498, 26.1299] | n/a | n/a | n/a | report |
| H4K8ac | acf_25bp | 2 | 5 | 0.8468 | 0.4471 | [0.4184, 0.6205] | n/a | n/a | n/a | not run |
| H4K8ac | acf_100bp | 2 | 5 | 0.6641 | 0.3397 | [0.2695, 0.3886] | n/a | n/a | n/a | not run |
| H4K8ac | acf_1kb | 2 | 5 | 0.3121 | 0.1399 | [0.0995, 0.1768] | n/a | n/a | n/a | not run |
| H4K8ac | acf_10kb | 2 | 5 | 0.2059 | 0.1044 | [0.0723, 0.1200] | n/a | n/a | n/a | not run |
| H4K8ac | acf_100kb | 2 | 5 | 0.1645 | 0.0786 | [0.0568, 0.0961] | n/a | n/a | n/a | not run |
| H4K8ac | top1_share | 2 | 5 | 0.2637 | 0.1609 | [0.0902, 0.1751] | n/a | n/a | n/a | not run |
| H4K8ac | gc_slope | 2 | 5 | 20.3018 | 18.4172 | [8.9544, 20.3528] | n/a | n/a | n/a | not run |
| H4K8ac | map_slope | 2 | 5 | -0.6395 | -0.7264 | [-0.7943, -0.6062] | n/a | n/a | n/a | not run |
| H4K8ac | w1_log1p_cpm_25bp | 2 | 5 | 0.0748 | 0.0571 | [0.0404, 0.1870] | n/a | n/a | n/a | not run |
| H4K8ac | w1_log1p_cpm_1kb | 2 | 5 | 0.6927 | 0.2821 | [0.2711, 0.4828] | n/a | n/a | n/a | not run |
| H4K8ac | pearson_log1p_cpm_1kb | 2 | 5 | 0.6767 | 0.7297 | [0.6707, 0.7330] | n/a | n/a | n/a | not run |
| H4K8ac | zero_frac | 2 | 5 | 0.8027 | 0.8199 | [0.6511, 0.8325] | n/a | n/a | n/a | report |
| H4K8ac | q50_cpm | 2 | 5 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H4K8ac | q90_cpm | 2 | 5 | 2.6040 | 2.7505 | [2.4729, 3.1043] | n/a | n/a | n/a | report |
| H4K8ac | q99_cpm | 2 | 5 | 10.4161 | 8.2514 | [5.4792, 9.3130] | n/a | n/a | n/a | report |
| H4K8ac | q999_cpm | 2 | 5 | 32.5460 | 15.8819 | [7.9521, 18.7821] | n/a | n/a | n/a | report |
| H4K91ac | acf_25bp | 2 | 4 | 0.7444 | 0.7376 | [0.5907, 0.8192] | n/a | n/a | n/a | not run |
| H4K91ac | acf_100bp | 2 | 4 | 0.4994 | 0.4896 | [0.4674, 0.6075] | n/a | n/a | n/a | not run |
| H4K91ac | acf_1kb | 2 | 4 | 0.1769 | 0.2298 | [0.1818, 0.4321] | n/a | n/a | n/a | not run |
| H4K91ac | acf_10kb | 2 | 4 | 0.1261 | 0.1629 | [0.1327, 0.2790] | n/a | n/a | n/a | not run |
| H4K91ac | acf_100kb | 2 | 4 | 0.0942 | 0.1197 | [0.0980, 0.1706] | n/a | n/a | n/a | not run |
| H4K91ac | top1_share | 2 | 4 | 0.1078 | 0.1075 | [0.0818, 0.2481] | n/a | n/a | n/a | not run |
| H4K91ac | gc_slope | 2 | 4 | 9.0594 | 13.1796 | [8.0188, 20.3930] | n/a | n/a | n/a | not run |
| H4K91ac | map_slope | 2 | 4 | -0.6593 | -0.7458 | [-1.1728, -0.6870] | n/a | n/a | n/a | not run |
| H4K91ac | w1_log1p_cpm_25bp | 2 | 4 | 0.1095 | 0.1396 | [0.0926, 0.1629] | n/a | n/a | n/a | not run |
| H4K91ac | w1_log1p_cpm_1kb | 2 | 4 | 0.4500 | 0.4449 | [0.2813, 0.7979] | n/a | n/a | n/a | not run |
| H4K91ac | pearson_log1p_cpm_1kb | 2 | 4 | 0.6490 | 0.7309 | [0.5394, 0.7466] | n/a | n/a | n/a | not run |
| H4K91ac | zero_frac | 2 | 4 | 0.6036 | 0.6546 | [0.5274, 0.7479] | n/a | n/a | n/a | report |
| H4K91ac | q50_cpm | 2 | 4 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| H4K91ac | q90_cpm | 2 | 4 | 2.1171 | 2.3466 | [2.1417, 2.3530] | n/a | n/a | n/a | report |
| H4K91ac | q99_cpm | 2 | 4 | 5.9141 | 6.1522 | [4.7915, 10.0310] | n/a | n/a | n/a | report |
| H4K91ac | q999_cpm | 2 | 4 | 10.5170 | 10.3773 | [7.4411, 29.8580] | n/a | n/a | n/a | report |
| chipseq-control | acf_25bp | 16 | 35 | 0.2236 | 0.1444 | [0.0567, 0.3158] | 0.1325 | 0.002 | 0.014 | fail |
| chipseq-control | acf_100bp | 16 | 35 | 0.1346 | 0.0809 | [0.0442, 0.2020] | 0.0723 | 0.009 | 0.064 | fail |
| chipseq-control | acf_1kb | 16 | 35 | 0.0132 | 0.0209 | [0.0149, 0.0631] | 0.0114 | 0.008 | 0.059 | fail |
| chipseq-control | acf_10kb | 16 | 35 | 0.0112 | 0.0157 | [0.0126, 0.0510] | 0.0086 | 0.014 | 0.098 | fail |
| chipseq-control | acf_100kb | 16 | 35 | 0.0062 | 0.0106 | [0.0063, 0.0373] | 0.0078 | 0.009 | 0.062 | fail |
| chipseq-control | top1_share | 16 | 35 | 0.1178 | 0.0943 | [0.0778, 0.1266] | 0.0303 | 0.000 | 0.004 | fail |
| chipseq-control | gc_slope | 16 | 35 | 1.4713 | 0.3213 | [-2.9071, 8.0479] | 1.0838 | 0.676 | 1.000 | pass |
| chipseq-control | map_slope | 16 | 35 | -0.7434 | -0.7408 | [-1.0106, -0.4688] | 0.0782 | 0.115 | 0.510 | pass |
| chipseq-control | w1_log1p_cpm_25bp | 16 | 35 | 0.1203 | 0.1080 | [0.0906, 0.1599] | 0.0153 | 0.234 | 0.806 | pass |
| chipseq-control | w1_log1p_cpm_1kb | 16 | 35 | 0.1595 | 0.1648 | [0.1216, 0.2585] | 0.1283 | 0.050 | 0.271 | pass |
| chipseq-control | pearson_log1p_cpm_1kb | 16 | 35 | 0.4466 | 0.5809 | [0.4823, 0.6359] | 0.1366 | 0.000 | 0.004 | fail |
| chipseq-control | zero_frac | 16 | 35 | 0.8248 | 0.7687 | [0.6981, 0.8421] | n/a | n/a | n/a | report |
| chipseq-control | q50_cpm | 16 | 35 | 0.0000 | 0.0000 | [0.0000, 0.0000] | n/a | n/a | n/a | report |
| chipseq-control | q90_cpm | 16 | 35 | 3.3765 | 2.7374 | [2.0116, 4.1126] | n/a | n/a | n/a | report |
| chipseq-control | q99_cpm | 16 | 35 | 7.2728 | 5.3219 | [4.0233, 8.2252] | n/a | n/a | n/a | report |
| chipseq-control | q999_cpm | 16 | 35 | 10.9092 | 8.5157 | [5.9340, 12.3379] | n/a | n/a | n/a | report |

| assay | syn peak log SD | real peak log SD | syn background log SD | real background log SD |
|---|---|---|---|---|
| ATAC-seq | 0.586 | 0.351 | 0.437 | 0.123 |
| DNase-seq | 0.312 | 0.325 | 0.578 | 0.208 |
| H2AFZ | 0.364 | 0.337 | 0.413 | 0.202 |
| H2AK5ac | 0.609 | 0.376 | 1.564 | 0.438 |
| H2AK9ac | n/a | n/a | n/a | n/a |
| H2BK12ac | 0.135 | 0.356 | 0.332 | 0.407 |
| H2BK15ac | n/a | n/a | n/a | n/a |
| H2BK5ac | 0.598 | 0.504 | 1.001 | 0.329 |
| H3K14ac | 0.120 | 0.193 | 0.227 | 0.244 |
| H3K23ac | 0.200 | 0.241 | 0.505 | 0.140 |
| H3K27ac | 0.820 | 0.550 | 0.888 | 0.545 |
| H3K27me3 | 0.559 | 0.450 | 0.667 | 0.432 |
| H3K36me3 | 0.538 | 0.444 | 0.953 | 0.474 |
| H3K4ac | 0.247 | 0.523 | 0.293 | 0.400 |
| H3K4me1 | 0.614 | 0.546 | 1.066 | 0.522 |
| H3K4me2 | 0.524 | 0.431 | 1.672 | 0.485 |
| H3K4me3 | 0.756 | 0.696 | 0.748 | 0.625 |
| H3K79me1 | 0.258 | 0.281 | 0.185 | 0.403 |
| H3K79me2 | 0.038 | 0.615 | 0.135 | 0.613 |
| H3K9me1 | n/a | n/a | n/a | n/a |
| H3K9me2 | n/a | n/a | n/a | n/a |
| H3K9me3 | 0.425 | 0.362 | 0.301 | 0.183 |
| H4K20me1 | n/a | n/a | n/a | n/a |
| H4K5ac | 0.135 | 0.735 | 0.094 | 0.642 |
| H4K8ac | 0.067 | 0.287 | 0.216 | 0.301 |
| H4K91ac | 0.543 | 0.550 | 0.512 | 0.405 |
| chipseq-control | 0.130 | 0.168 | 0.074 | 0.116 |

| cell (assay, run type, read length, lab, platform) | support | syn | gated share | checked by nearest settings |
|---|---|---|---|---|
| ATAC-seq, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | in | 1 | 1.000 | exact |
| DNase-seq, paired-ended, 76, John Stamatoyannopoulos, UW, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H3K27ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K27me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H3K36me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K4me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K4me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me3, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H2AFZ, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2AK5ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H2AK9ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2BK120ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2BK12ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2BK15ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2BK20ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H2BK5ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K14ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K18ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K23ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K23me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K4ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K4me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H3K56ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K79me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K79me2, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K9ac, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
| H3K9me1, paired-ended, 100, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 0 | n/a | exact |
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
| ATAC-seq, single-ended, 100.0, Peggy Farnham, USC, OBI:0002000 | in | 1 | 1.000 | exact |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0002001 | in | 1 | 1.000 | exact |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0000703,OBI:0002128 | in | 2 | 1.000 | exact |
| DNase-seq, single-ended, 76.0, John Stamatoyannopoulos, UW, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| DNase-seq, single-ended, 36.0, John Stamatoyannopoulos, UW, OBI:0002000 | in | 2 | 1.000 | exact |
| DNase-seq, paired-ended, 76.0, John Stamatoyannopoulos, UW, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| DNase-seq, paired-ended, 75.0, John Stamatoyannopoulos, UW, OBI:0000703 | extrapolation | 1 | 1.000 | nearest settings |
| H2AFZ, single-ended, 36.0, John Stamatoyannopoulos, UW, NTR:0004974 | in | 1 | 1.000 | exact |
| H2AFZ, paired-ended, 101.0, Bradley Bernstein, Broad, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H2AK5ac, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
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
| H2BK5ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H2BK5ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K14ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 1 | 1.000 | exact |
| H3K14ac, single-ended, 101.0, Peggy Farnham, USC, OBI:0002001 | extrapolation | 1 | 1.000 | nearest settings |
| H3K23ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K23ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27ac, single-ended, 36.0, Bing Ren, UCSD, OBI:0002001 | in | 3 | 1.000 | exact |
| H3K27ac, paired-ended, 101.0, John Stamatoyannopoulos, UW, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27ac, single-ended, 101.0, Michael Snyder, Stanford, OBI:0002000 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27ac, single-ended, 30.0, Bing Ren, UCSD, OBI:0002001 | in | 2 | 1.000 | exact |
| H3K27ac, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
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
| H3K27me3, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
| H3K27me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 2 | 1.000 | exact |
| H3K27me3, single-ended, 76.0, Peggy Farnham, USC, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K27me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 3 | 1.000 | exact |
| H3K27me3, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27me3, paired-ended, 75.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K27me3, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K36me3, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K36me3, single-ended, 76.0, Joseph Costello, UCSF, OBI:0002049 | in | 1 | 1.000 | exact |
| H3K36me3, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| H3K36me3, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 2 | 1.000 | nearest settings |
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
| H3K9me1, single-ended, 75.0, Joseph Costello, UCSF, OBI:0002001 | in | 1 | 1.000 | exact |
| H3K9me1, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me2, paired-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me2, single-ended, 150.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 1 | 1.000 | nearest settings |
| H3K9me3, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 2 | 1.000 | exact |
| H3K9me3, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | extrapolation | 3 | 1.000 | nearest settings |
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
| chipseq-control, paired-ended, 100.0, Michael Snyder, Stanford, OBI:0002049 | in | 2 | 1.000 | exact |
| chipseq-control, single-ended, 36.0, Bing Ren, UCSD, OBI:0002000 | in | 2 | 1.000 | exact |
| chipseq-control, single-ended, 76.0, Joseph Costello, UCSF, OBI:0002049 | in | 1 | 1.000 | exact |
| chipseq-control, single-ended, 36.0, Bing Ren, UCSD, OBI:0000703 | in | 3 | 1.000 | exact |
| chipseq-control, single-ended, 76.0, Bradley Bernstein, Broad, OBI:0002002 | in | 1 | 1.000 | exact |
| chipseq-control, single-ended, 100.0, Bradley Bernstein, Broad, OBI:0002049 | in | 1 | 1.000 | exact |
| chipseq-control, paired-ended, 101.0, Bradley Bernstein, Broad, OBI:0000703 | extrapolation | 1 | 1.000 | nearest settings |

Effects: depth0.50 not run, depth0.25 not run, depth0.125 not run, nodedup not run, mapq0 not run, readlen not run, runtype not run.
Gate detail: failing assays ['DNase-seq', 'H3K27ac', 'H3K27me3', 'H3K36me3', 'H3K4me1', 'H3K4me3', 'H3K9me3', 'chipseq-control']; missing high-weight ['DNase-seq']; short cells 0; failed components none; untested components none; unwired none.
Nearest settings (D27): 0.432 of tracks gated against real tracks at the nearest settings (61 cells; relaxed axes {'read length': 53, 'run type': 61}).

Ungated share: 0.000 (87 extrapolation cells)
Calibration: calibrated (qc2 calibrated, count model calibrated, effects not run)
Assays passing: 0 of 8 high-weight; 0 of 27 all
Gate: incomplete
