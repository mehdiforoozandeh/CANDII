# Realism of the version-5 generator (three small sets, side by side)

Three average-mode sets of 8 cells each, generated on Solar from `code_v5` (git sha e7e63c70ab1eee298bfb038c178c8ea3e435080b) and checked with `tools/t412/realism.py` against the real table `eic_v1_3_2_c3` (fold of 15 experiments excluded), chromosome chr21, at most 12 real and 24 synthetic tracks per assay, 718 tracks loaded per set. The real reference sample is the same for all three sets (same seed). Every set uses the fold-free (xpe) anchor Average `aux/eic_v1_3_1_c3_xpe_average.h5` and features `aux/t412_covstudy_features_xpe.h5`.

- `v4_small`: version-4 priors (`priors_calibrated_v3_anchored.json`).
- `v5_small`: `priors_covfx_v5.json`, `map.mapq_param_set` = "calibrated" (the file's value).
- `v5_small_ls`: the same file with `map.mapq_param_set` = "least_squares".

Jobs: generation 513156, 513158, 513160 (each wrote its tables, then failed at the optional `synth_gate.py` step: covstudy `priors.json` is not fold-free, so the gate refused the fold list); realism and digests 513162 (v4_small), 513164 (v5_small), 513163 (v5_small_ls).

## Gate

| set | gate | assays passing checks 1-3 | high-weight assays passing checks 1-3 |
|---|---|---|---|
| v4_small | warn | 8 of 27 (H2BK5ac, H3K36me3, H3K4ac, H3K4me1, H3K4me3, H3K79me2, H4K91ac, chipseq-control) | 4 of 9 (H3K36me3, H3K4me1, H3K4me3, chipseq-control) |
| v5_small | warn | 3 of 27 (H2BK5ac, H3K4me2, H3K4me3) | 1 of 9 (H3K4me3) |
| v5_small_ls | warn | 2 of 27 (H3K4me2, H3K4me3) | 1 of 9 (H3K4me3) |

All three gates are warn. H3K9ac is high-weight and has no synthetic track in any set (8 cells do not cover it).

## Failed checks per statistic (assays outside the real range, of 27)

| statistic | v4_small | v5_small | v5_small_ls |
|---|---|---|---|
| ks_cpm_25bp | 6 | 5 | 6 |
| ks_cpm_1kb | 10 | 8 | 9 |
| acf_25bp | 13 (7 above, 5 below) | 11 (3 above, 7 below) | 17 (7 above, 10 below) |
| acf_100bp | 11 (6 above, 4 below) | 12 (3 above, 9 below) | 14 (4 above, 10 below) |
| acf_1kb | 10 (4 above, 5 below) | 12 (0 above, 12 below) | 16 (1 above, 15 below) |
| acf_10kb | 9 (1 above, 8 below) | 15 (0 above, 15 below) | 17 (1 above, 16 below) |
| acf_100kb | 9 (2 above, 7 below) | 16 (0 above, 16 below) | 17 (3 above, 14 below) |
| top1_share | 13 (10 above, 3 below) | 12 (11 above, 1 below) | 12 (9 above, 2 below) |
| gc_slope | 14 (10 above, 4 below) | 9 (4 above, 4 below) | 11 (4 above, 6 below) |
| map_slope | 10 (6 above, 3 below) | 14 (12 above, 2 below) | 12 (8 above, 2 below) |
| pearson_log1p_cpm_1kb | 8 (2 above, 4 below) | 8 (1 above, 5 below) | 10 (0 above, 8 below) |

## Findings

- Version 5 is less realistic than version 4 on this run: 3 (calibrated) and 2 (least squares)
  of 27 assays pass checks 1-3, against 8 for version 4. The main new failure is the
  autocorrelation at 1 kb to 100 kb, which falls below the real range (acf_100kb below range in
  16 and 14 assays, against 7 for version 4). The version-5 tracks therefore carry less
  long-range structure than real tracks. A likely cause is reads added or removed independently
  of the local signal (the MAPQ-0 uniform part, dedup on units); this cause is not checked.
- map_slope rises above the real range in 12 (calibrated) and 8 (least squares) assays, against
  6 for version 4: the wired MAPQ part puts too much signal in low-mappability strata.
- Mapq set: "calibrated" is more realistic than "least_squares". It passes more assays on
  checks 1-3 (3 against 2), and it fails fewer assays on 9 of the 11 statistics above (both ks_cpm,
  all five acf lags, gc_slope, pearson) and ties on top1_share. "least_squares" is
  closer only on map_slope, the statistic the MAPQ set controls most directly (12 against 14
  assays fail; 8 against 12 above the range), and on the narrow-histone readlen sharpness
  contrast. With 8 cells, the one-assay difference on checks 1-3 is within noise. Keep
  "calibrated" (the file's value). Neither set reaches version 4.
- These are 8-cell sets on chr21 only; per-assay n is at most 24 synthetic tracks.

## All checks, side by side

Rows are assay (synthetic / real tracks) and check; each set shows status and value. KS rows pass
at or below the real-real 90th percentile; other rows pass inside the real 10th to 90th
percentile. Contrast rows (check 4) come last; their n is synthetic / real pairs.

| assay | check | v4_small | value | v5_small | value | v5_small_ls | value | real range |
|---|---|---|---|---|---|---|---|---|
| ATAC-seq (n 6/4) | real_track_copies | pass | 0 | pass | 0 | pass | 0 | [0, 0] |
| ATAC-seq (n 6/4) | ks_cpm_25bp | warn | 0.3749 | pass | 0.2574 | pass | 0.2493 | <= 0.2598 |
| ATAC-seq (n 6/4) | ks_cpm_1kb | warn | 0.3185 | pass | 0.1461 | pass | 0.1847 | <= 0.1952 |
| ATAC-seq (n 6/4) | acf_25bp | pass | 0.9536 | warn | 0.8865 | warn | 0.911 | [0.9214, 0.9595] |
| ATAC-seq (n 6/4) | acf_100bp | pass | 0.7594 | warn | 0.5329 | warn | 0.6172 | [0.6342, 0.8035] |
| ATAC-seq (n 6/4) | acf_1kb | pass | 0.3356 | warn | 0.1736 | pass | 0.24 | [0.2058, 0.4] |
| ATAC-seq (n 6/4) | acf_10kb | pass | 0.1352 | warn | 0.08398 | pass | 0.1036 | [0.1015, 0.2006] |
| ATAC-seq (n 6/4) | acf_100kb | pass | 0.08936 | warn | 0.05124 | pass | 0.07017 | [0.06195, 0.1419] |
| ATAC-seq (n 6/4) | top1_share | warn | 0.2067 | pass | 0.08081 | pass | 0.09738 | [0.07575, 0.1722] |
| ATAC-seq (n 6/4) | gc_slope | warn | 6.037 | warn | 3.412 | warn | 2.964 | [3.425, 4.973] |
| ATAC-seq (n 6/4) | map_slope | warn | -0.08722 | warn | -0.3702 | warn | -0.3719 | [-0.03745, 0.05825] |
| ATAC-seq (n 6/4) | pearson_log1p_cpm_1kb | warn | 0.6444 | warn | 0.5377 | warn | 0.5868 | [0.6992, 0.8027] |
| DNase-seq (n 10/12) | real_track_copies | pass | 0 | pass | 0 | pass | 0 | [0, 0] |
| DNase-seq (n 10/12) | ks_cpm_25bp | warn | 0.3392 | pass | 0.316 | warn | 0.3562 | <= 0.3365 |
| DNase-seq (n 10/12) | ks_cpm_1kb | pass | 0.336 | pass | 0.2828 | pass | 0.2448 | <= 0.3585 |
| DNase-seq (n 10/12) | acf_25bp | pass | 0.9402 | warn | 0.9186 | warn | 0.8795 | [0.9194, 0.9631] |
| DNase-seq (n 10/12) | acf_100bp | pass | 0.7381 | warn | 0.6587 | warn | 0.5122 | [0.6669, 0.8163] |
| DNase-seq (n 10/12) | acf_1kb | pass | 0.3458 | pass | 0.2829 | warn | 0.1594 | [0.2503, 0.4097] |
| DNase-seq (n 10/12) | acf_10kb | pass | 0.1863 | pass | 0.1585 | warn | 0.1097 | [0.1129, 0.2695] |
| DNase-seq (n 10/12) | acf_100kb | pass | 0.1481 | pass | 0.1209 | pass | 0.07801 | [0.0606, 0.1566] |
| DNase-seq (n 10/12) | top1_share | pass | 0.2293 | pass | 0.1913 | pass | 0.1328 | [0.1033, 0.2694] |
| DNase-seq (n 10/12) | gc_slope | warn | 9.97 | warn | 8.292 | warn | 5.718 | [1.462, 5.292] |
| DNase-seq (n 10/12) | map_slope | pass | -0.7263 | pass | -0.6828 | pass | -0.774 | [-0.8413, -0.6316] |
| DNase-seq (n 10/12) | pearson_log1p_cpm_1kb | pass | 0.6039 | pass | 0.6018 | warn | 0.5822 | [0.5905, 0.7817] |
| H2AFZ (n 2/6) | real_track_copies | pass | 0 | pass | 0 | pass | 0 | [0, 0] |
| H2AFZ (n 2/6) | ks_cpm_25bp | pass | 0.3384 | pass | 0.3979 | pass | 0.2747 | <= 0.5047 |
| H2AFZ (n 2/6) | ks_cpm_1kb | warn | 0.318 | warn | 0.4314 | warn | 0.276 | <= 0.2703 |
| H2AFZ (n 2/6) | acf_25bp | warn | 0.9602 | pass | 0.9377 | warn | 0.9617 | [0.8827, 0.9577] |
| H2AFZ (n 2/6) | acf_100bp | pass | 0.7492 | pass | 0.6423 | pass | 0.7679 | [0.4855, 0.8138] |
| H2AFZ (n 2/6) | acf_1kb | pass | 0.3092 | pass | 0.1811 | pass | 0.3361 | [0.1151, 0.4264] |
| H2AFZ (n 2/6) | acf_10kb | pass | 0.117 | pass | 0.07708 | pass | 0.1398 | [0.07488, 0.2595] |
| H2AFZ (n 2/6) | acf_100kb | pass | 0.07625 | pass | 0.05326 | pass | 0.09184 | [0.0456, 0.1738] |
| H2AFZ (n 2/6) | top1_share | warn | 0.2645 | warn | 0.2863 | warn | 0.2252 | [0.08889, 0.1594] |
| H2AFZ (n 2/6) | gc_slope | pass | 12.06 | pass | 8.684 | pass | 10.79 | [1.297, 15.33] |
| H2AFZ (n 2/6) | map_slope | pass | -0.7259 | warn | -0.6171 | pass | -0.6762 | [-0.8857, -0.6611] |
| H2AFZ (n 2/6) | pearson_log1p_cpm_1kb | pass | 0.5224 | pass | 0.3279 | pass | 0.5402 | [0.3229, 0.6812] |
| H2AK5ac (n 2/4) | real_track_copies | pass | 0 | pass | 0 | pass | 0 | [0, 0] |
| H2AK5ac (n 2/4) | ks_cpm_25bp | pass | 0.3076 | pass | 0.2336 | pass | 0.2825 | <= 0.4314 |
| H2AK5ac (n 2/4) | ks_cpm_1kb | pass | 0.2995 | pass | 0.1814 | pass | 0.2315 | <= 0.3238 |
| H2AK5ac (n 2/4) | acf_25bp | warn | 0.9769 | pass | 0.9698 | warn | 0.9302 | [0.9465, 0.9712] |
| H2AK5ac (n 2/4) | acf_100bp | warn | 0.8549 | pass | 0.8138 | warn | 0.6105 | [0.7214, 0.8364] |
| H2AK5ac (n 2/4) | acf_1kb | pass | 0.5105 | pass | 0.4479 | warn | 0.2091 | [0.444, 0.5217] |
| H2AK5ac (n 2/4) | acf_10kb | pass | 0.3443 | warn | 0.3198 | warn | 0.15 | [0.3349, 0.4051] |
| H2AK5ac (n 2/4) | acf_100kb | pass | 0.2584 | warn | 0.2431 | warn | 0.1135 | [0.246, 0.2791] |
| H2AK5ac (n 2/4) | top1_share | warn | 0.1938 | pass | 0.1554 | pass | 0.1419 | [0.06108, 0.1688] |
| H2AK5ac (n 2/4) | gc_slope | warn | 21.55 | warn | 17.98 | pass | 10.29 | [9.493, 17.45] |
| H2AK5ac (n 2/4) | map_slope | warn | -0.6379 | warn | -0.5884 | warn | -0.5822 | [-1.047, -0.6557] |
| H2AK5ac (n 2/4) | pearson_log1p_cpm_1kb | pass | 0.7536 | pass | 0.7694 | warn | 0.5763 | [0.6096, 0.8574] |
| H2AK9ac (n 2/1) | real_track_copies | pass | 0 | pass | 0 | pass | 0 | [0, 0] |
| H2AK9ac (n 2/1) | ks_cpm_25bp | n/a | 0.1849 | n/a | 0.1472 | n/a | 0.3007 | <= nan |
| H2AK9ac (n 2/1) | ks_cpm_1kb | n/a | 0.136 | n/a | 0.1048 | n/a | 0.2463 | <= nan |
| H2AK9ac (n 2/1) | acf_25bp | n/a | 0.9678 | n/a | 0.9329 | n/a | 0.9135 | [0.9339, 0.9339] |
| H2AK9ac (n 2/1) | acf_100bp | n/a | 0.7576 | n/a | 0.6316 | n/a | 0.5851 | [0.6545, 0.6545] |
| H2AK9ac (n 2/1) | acf_1kb | n/a | 0.3406 | n/a | 0.1565 | n/a | 0.1645 | [0.3349, 0.3349] |
| H2AK9ac (n 2/1) | acf_10kb | n/a | 0.214 | n/a | 0.1048 | n/a | 0.1023 | [0.2452, 0.2452] |
| H2AK9ac (n 2/1) | acf_100kb | n/a | 0.1674 | n/a | 0.07938 | n/a | 0.08278 | [0.1947, 0.1947] |
| H2AK9ac (n 2/1) | top1_share | n/a | 0.1323 | n/a | 0.101 | n/a | 0.1492 | [0.08722, 0.08722] |
| H2AK9ac (n 2/1) | gc_slope | n/a | 16.37 | n/a | 7.377 | n/a | 12 | [14.87, 14.87] |
| H2AK9ac (n 2/1) | map_slope | n/a | -0.9108 | n/a | -0.7334 | n/a | -0.813 | [-0.7297, -0.7297] |
| H2AK9ac (n 2/1) | pearson_log1p_cpm_1kb | n/a | 0.8875 | n/a | 0.5939 | n/a | 0.7272 | [nan, nan] |
| H2BK12ac (n 4/4) | real_track_copies | pass | 0 | pass | 0 | pass | 0 | [0, 0] |
| H2BK12ac (n 4/4) | ks_cpm_25bp | pass | 0.2433 | pass | 0.2334 | pass | 0.261 | <= 0.2643 |
| H2BK12ac (n 4/4) | ks_cpm_1kb | warn | 0.3097 | warn | 0.2672 | warn | 0.3172 | <= 0.2154 |
| H2BK12ac (n 4/4) | acf_25bp | warn | 0.9709 | warn | 0.955 | warn | 0.9605 | [0.9065, 0.9505] |
| H2BK12ac (n 4/4) | acf_100bp | warn | 0.8122 | warn | 0.7577 | warn | 0.7643 | [0.5661, 0.7343] |
| H2BK12ac (n 4/4) | acf_1kb | warn | 0.4235 | pass | 0.3469 | pass | 0.3911 | [0.2699, 0.3954] |
| H2BK12ac (n 4/4) | acf_10kb | pass | 0.2794 | pass | 0.2342 | pass | 0.2647 | [0.198, 0.2857] |
| H2BK12ac (n 4/4) | acf_100kb | warn | 0.2105 | pass | 0.1836 | warn | 0.2033 | [0.1431, 0.2008] |
| H2BK12ac (n 4/4) | top1_share | warn | 0.2386 | warn | 0.2016 | warn | 0.2445 | [0.07067, 0.1484] |
| H2BK12ac (n 4/4) | gc_slope | warn | 23.9 | pass | 15.12 | pass | 18.58 | [9.761, 21.16] |
| H2BK12ac (n 4/4) | map_slope | warn | -0.6662 | warn | -0.5677 | warn | -0.6878 | [-0.8302, -0.7644] |
| H2BK12ac (n 4/4) | pearson_log1p_cpm_1kb | warn | 0.7255 | warn | 0.6803 | warn | 0.6989 | [0.7317, 0.8174] |
| H2BK15ac (n 2/3) | real_track_copies | pass | 0 | pass | 0 | pass | 0 | [0, 0] |
| H2BK15ac (n 2/3) | ks_cpm_25bp | pass | 0.2671 | pass | 0.2526 | pass | 0.2123 | <= 0.3883 |
| H2BK15ac (n 2/3) | ks_cpm_1kb | pass | 0.2821 | pass | 0.2239 | pass | 0.2641 | <= 0.2994 |
| H2BK15ac (n 2/3) | acf_25bp | pass | 0.8925 | warn | 0.8593 | pass | 0.8879 | [0.8675, 0.9514] |
| H2BK15ac (n 2/3) | acf_100bp | pass | 0.4894 | warn | 0.3131 | pass | 0.4551 | [0.4189, 0.763] |
| H2BK15ac (n 2/3) | acf_1kb | pass | 0.214 | warn | 0.02385 | warn | 0.1068 | [0.2123, 0.5398] |
| H2BK15ac (n 2/3) | acf_10kb | warn | 0.153 | warn | 0.02161 | warn | 0.07682 | [0.1592, 0.4118] |
| H2BK15ac (n 2/3) | acf_100kb | warn | 0.09645 | warn | 0.0102 | warn | 0.04574 | [0.1144, 0.273] |
| H2BK15ac (n 2/3) | top1_share | warn | 0.0729 | pass | 0.1039 | warn | 0.07057 | [0.07847, 0.146] |
| H2BK15ac (n 2/3) | gc_slope | warn | 2.77 | warn | -0.4684 | warn | 0.3955 | [6.448, 11.94] |
| H2BK15ac (n 2/3) | map_slope | pass | -0.9266 | pass | -0.7381 | pass | -0.8384 | [-1.023, -0.6424] |
| H2BK15ac (n 2/3) | pearson_log1p_cpm_1kb | warn | 0.5982 | warn | 0.2569 | warn | 0.414 | [0.5353, 0.5721] |
| H2BK5ac (n 6/4) | real_track_copies | pass | 0 | pass | 0 | pass | 0 | [0, 0] |
| H2BK5ac (n 6/4) | ks_cpm_25bp | pass | 0.237 | pass | 0.2482 | pass | 0.2709 | <= 0.2986 |
| H2BK5ac (n 6/4) | ks_cpm_1kb | pass | 0.2276 | pass | 0.2214 | pass | 0.3144 | <= 0.3387 |
| H2BK5ac (n 6/4) | acf_25bp | pass | 0.9566 | pass | 0.9234 | pass | 0.9368 | [0.9019, 0.9668] |
| H2BK5ac (n 6/4) | acf_100bp | pass | 0.7859 | pass | 0.6129 | pass | 0.6964 | [0.5457, 0.8399] |
| H2BK5ac (n 6/4) | acf_1kb | pass | 0.384 | pass | 0.2568 | pass | 0.2891 | [0.222, 0.5176] |
| H2BK5ac (n 6/4) | acf_10kb | pass | 0.245 | pass | 0.1797 | pass | 0.186 | [0.1502, 0.3189] |
| H2BK5ac (n 6/4) | acf_100kb | pass | 0.1912 | pass | 0.1372 | pass | 0.1423 | [0.1008, 0.2195] |
| H2BK5ac (n 6/4) | top1_share | pass | 0.1122 | pass | 0.1021 | pass | 0.1536 | [0.06479, 0.1912] |
| H2BK5ac (n 6/4) | gc_slope | pass | 9.82 | pass | 8.731 | warn | 12.36 | [4.269, 10.13] |
| H2BK5ac (n 6/4) | map_slope | pass | -0.7446 | pass | -0.6506 | pass | -0.6794 | [-0.7903, -0.5972] |
| H2BK5ac (n 6/4) | pearson_log1p_cpm_1kb | pass | 0.6642 | pass | 0.66 | pass | 0.6222 | [0.5114, 0.7214] |
| H3K14ac (n 2/4) | real_track_copies | pass | 0 | pass | 0 | pass | 0 | [0, 0] |
| H3K14ac (n 2/4) | ks_cpm_25bp | pass | 0.1746 | warn | 0.3184 | pass | 0.2072 | <= 0.254 |
| H3K14ac (n 2/4) | ks_cpm_1kb | pass | 0.161 | warn | 0.2516 | warn | 0.1848 | <= 0.1709 |
| H3K14ac (n 2/4) | acf_25bp | warn | 0.9266 | warn | 0.8705 | warn | 0.8874 | [0.9289, 0.9545] |
| H3K14ac (n 2/4) | acf_100bp | pass | 0.7165 | warn | 0.4968 | warn | 0.5606 | [0.6421, 0.7517] |
| H3K14ac (n 2/4) | acf_1kb | pass | 0.3989 | warn | 0.2425 | warn | 0.3043 | [0.3122, 0.4999] |
| H3K14ac (n 2/4) | acf_10kb | pass | 0.2765 | warn | 0.1575 | warn | 0.2087 | [0.22, 0.3717] |
| H3K14ac (n 2/4) | acf_100kb | pass | 0.2203 | warn | 0.1261 | warn | 0.1662 | [0.1726, 0.2744] |
| H3K14ac (n 2/4) | top1_share | warn | 0.2058 | warn | 0.2709 | warn | 0.2076 | [0.09445, 0.1484] |
| H3K14ac (n 2/4) | gc_slope | pass | 15.53 | pass | 17.01 | pass | 15.71 | [8.48, 21.87] |
| H3K14ac (n 2/4) | map_slope | warn | -0.65 | warn | -0.6446 | warn | -0.5767 | [-0.9901, -0.8028] |
| H3K14ac (n 2/4) | pearson_log1p_cpm_1kb | pass | 0.7914 | pass | 0.6403 | pass | 0.6825 | [0.5719, 0.8441] |
| H3K23ac (n 2/3) | real_track_copies | pass | 0 | pass | 0 | pass | 0 | [0, 0] |
| H3K23ac (n 2/3) | ks_cpm_25bp | pass | 0.1961 | pass | 0.1993 | warn | 0.2692 | <= 0.2244 |
| H3K23ac (n 2/3) | ks_cpm_1kb | warn | 0.2457 | warn | 0.2377 | warn | 0.3763 | <= 0.1603 |
| H3K23ac (n 2/3) | acf_25bp | warn | 0.9863 | warn | 0.9575 | warn | 0.9694 | [0.9054, 0.9541] |
| H3K23ac (n 2/3) | acf_100bp | warn | 0.8917 | warn | 0.7864 | warn | 0.8221 | [0.5562, 0.7538] |
| H3K23ac (n 2/3) | acf_1kb | warn | 0.4965 | pass | 0.4323 | pass | 0.349 | [0.2708, 0.4819] |
| H3K23ac (n 2/3) | acf_10kb | pass | 0.322 | pass | 0.2839 | pass | 0.2257 | [0.2073, 0.3711] |
| H3K23ac (n 2/3) | acf_100kb | pass | 0.2692 | pass | 0.2348 | pass | 0.1862 | [0.1696, 0.2805] |
| H3K23ac (n 2/3) | top1_share | warn | 0.2359 | warn | 0.1978 | warn | 0.2172 | [0.07224, 0.1349] |
| H3K23ac (n 2/3) | gc_slope | warn | 21.59 | pass | 17.8 | pass | 19.53 | [8.181, 19.55] |
| H3K23ac (n 2/3) | map_slope | warn | -0.6026 | warn | -0.5512 | warn | -0.5873 | [-1.093, -0.606] |
| H3K23ac (n 2/3) | pearson_log1p_cpm_1kb | pass | 0.783 | pass | 0.7522 | pass | 0.5685 | [0.5391, 0.8049] |
| H3K27ac (n 16/12) | real_track_copies | pass | 0 | pass | 0 | pass | 0 | [0, 0] |
| H3K27ac (n 16/12) | ks_cpm_25bp | pass | 0.3051 | pass | 0.3824 | pass | 0.3876 | <= 0.4708 |
| H3K27ac (n 16/12) | ks_cpm_1kb | pass | 0.2502 | pass | 0.2771 | pass | 0.2706 | <= 0.5168 |
| H3K27ac (n 16/12) | acf_25bp | warn | 0.9097 | pass | 0.9175 | warn | 0.9085 | [0.9121, 0.9718] |
| H3K27ac (n 16/12) | acf_100bp | warn | 0.6007 | warn | 0.609 | warn | 0.5647 | [0.6343, 0.8682] |
| H3K27ac (n 16/12) | acf_1kb | warn | 0.2366 | warn | 0.2293 | warn | 0.1332 | [0.2415, 0.5826] |
| H3K27ac (n 16/12) | acf_10kb | warn | 0.1293 | warn | 0.1341 | warn | 0.07025 | [0.1615, 0.2917] |
| H3K27ac (n 16/12) | acf_100kb | pass | 0.09653 | warn | 0.0904 | warn | 0.04965 | [0.09635, 0.175] |
| H3K27ac (n 16/12) | top1_share | pass | 0.09738 | pass | 0.1212 | pass | 0.1438 | [0.07221, 0.2382] |
| H3K27ac (n 16/12) | gc_slope | pass | 5.803 | pass | 6.452 | pass | 6.435 | [0.4342, 10.31] |
| H3K27ac (n 16/12) | map_slope | pass | -0.7181 | pass | -0.6337 | pass | -0.6856 | [-0.7985, -0.5406] |
| H3K27ac (n 16/12) | pearson_log1p_cpm_1kb | pass | 0.536 | pass | 0.4508 | pass | 0.4449 | [0.3963, 0.7136] |
| H3K27me3 (n 16/12) | real_track_copies | pass | 0 | pass | 0 | pass | 0 | [0, 0] |
| H3K27me3 (n 16/12) | ks_cpm_25bp | pass | 0.267 | pass | 0.2805 | pass | 0.2693 | <= 0.468 |
| H3K27me3 (n 16/12) | ks_cpm_1kb | pass | 0.2764 | pass | 0.2613 | pass | 0.2382 | <= 0.4023 |
| H3K27me3 (n 16/12) | acf_25bp | pass | 0.9654 | pass | 0.9536 | pass | 0.9611 | [0.8878, 0.9747] |
| H3K27me3 (n 16/12) | acf_100bp | pass | 0.7822 | pass | 0.709 | pass | 0.7665 | [0.5047, 0.8634] |
| H3K27me3 (n 16/12) | acf_1kb | pass | 0.3309 | pass | 0.3031 | pass | 0.3038 | [0.1993, 0.5753] |
| H3K27me3 (n 16/12) | acf_10kb | pass | 0.2451 | pass | 0.2162 | pass | 0.2156 | [0.1383, 0.4531] |
| H3K27me3 (n 16/12) | acf_100kb | pass | 0.1659 | pass | 0.1548 | pass | 0.1491 | [0.08409, 0.2941] |
| H3K27me3 (n 16/12) | top1_share | pass | 0.1302 | warn | 0.1503 | pass | 0.1306 | [0.04877, 0.1428] |
| H3K27me3 (n 16/12) | gc_slope | warn | 9.48 | warn | 9.44 | warn | 9.183 | [0.6344, 9.099] |
| H3K27me3 (n 16/12) | map_slope | pass | -0.7866 | pass | -0.6625 | pass | -0.7566 | [-1.01, -0.5771] |
| H3K27me3 (n 16/12) | pearson_log1p_cpm_1kb | pass | 0.5206 | pass | 0.4954 | pass | 0.5098 | [0.409, 0.7155] |
| H3K36me3 (n 16/12) | real_track_copies | pass | 0 | pass | 0 | pass | 0 | [0, 0] |
| H3K36me3 (n 16/12) | ks_cpm_25bp | pass | 0.2833 | pass | 0.295 | pass | 0.2858 | <= 0.4369 |
| H3K36me3 (n 16/12) | ks_cpm_1kb | pass | 0.2892 | pass | 0.3115 | pass | 0.3158 | <= 0.4346 |
| H3K36me3 (n 16/12) | acf_25bp | pass | 0.929 | pass | 0.9381 | warn | 0.9632 | [0.8957, 0.9619] |
| H3K36me3 (n 16/12) | acf_100bp | pass | 0.6773 | pass | 0.6792 | pass | 0.8031 | [0.5743, 0.8355] |
| H3K36me3 (n 16/12) | acf_1kb | pass | 0.3641 | pass | 0.3255 | pass | 0.4796 | [0.2624, 0.6308] |
| H3K36me3 (n 16/12) | acf_10kb | pass | 0.2676 | pass | 0.2477 | pass | 0.3484 | [0.1982, 0.5029] |
| H3K36me3 (n 16/12) | acf_100kb | pass | 0.1316 | warn | 0.1098 | pass | 0.1675 | [0.1156, 0.2366] |
| H3K36me3 (n 16/12) | top1_share | pass | 0.137 | pass | 0.1271 | pass | 0.1471 | [0.06077, 0.1745] |
| H3K36me3 (n 16/12) | gc_slope | pass | 5.519 | pass | 5.498 | pass | 5.622 | [0.4087, 8.986] |
| H3K36me3 (n 16/12) | map_slope | pass | -0.8025 | pass | -0.7296 | pass | -0.7355 | [-1.031, -0.6176] |
| H3K36me3 (n 16/12) | pearson_log1p_cpm_1kb | pass | 0.565 | pass | 0.5327 | pass | 0.559 | [0.4698, 0.71] |
| H3K4ac (n 4/5) | real_track_copies | pass | 0 | pass | 0 | pass | 0 | [0, 0] |
| H3K4ac (n 4/5) | ks_cpm_25bp | pass | 0.2128 | pass | 0.1907 | pass | 0.1814 | <= 0.4228 |
| H3K4ac (n 4/5) | ks_cpm_1kb | pass | 0.2301 | pass | 0.2142 | pass | 0.1874 | <= 0.3932 |
| H3K4ac (n 4/5) | acf_25bp | pass | 0.9389 | pass | 0.9594 | pass | 0.9333 | [0.9158, 0.9676] |
| H3K4ac (n 4/5) | acf_100bp | pass | 0.6843 | pass | 0.7672 | pass | 0.6691 | [0.6166, 0.84] |
| H3K4ac (n 4/5) | acf_1kb | pass | 0.3124 | pass | 0.3008 | pass | 0.282 | [0.2695, 0.5359] |
| H3K4ac (n 4/5) | acf_10kb | pass | 0.2102 | warn | 0.2001 | warn | 0.1943 | [0.2019, 0.375] |
| H3K4ac (n 4/5) | acf_100kb | pass | 0.1607 | warn | 0.1526 | warn | 0.1516 | [0.1528, 0.2522] |
| H3K4ac (n 4/5) | top1_share | pass | 0.1183 | pass | 0.1288 | pass | 0.1368 | [0.0499, 0.198] |
| H3K4ac (n 4/5) | gc_slope | pass | 12.97 | pass | 13.22 | pass | 12.6 | [8.456, 16.76] |
| H3K4ac (n 4/5) | map_slope | pass | -0.6812 | warn | -0.6317 | warn | -0.6511 | [-1.024, -0.6642] |
| H3K4ac (n 4/5) | pearson_log1p_cpm_1kb | pass | 0.7242 | pass | 0.6958 | pass | 0.6328 | [0.5125, 0.8081] |
| H3K4me1 (n 16/12) | real_track_copies | pass | 0 | pass | 0 | pass | 0 | [0, 0] |
| H3K4me1 (n 16/12) | ks_cpm_25bp | pass | 0.2968 | pass | 0.2919 | pass | 0.2711 | <= 0.5091 |
| H3K4me1 (n 16/12) | ks_cpm_1kb | pass | 0.2964 | pass | 0.3073 | pass | 0.3048 | <= 0.5592 |
| H3K4me1 (n 16/12) | acf_25bp | pass | 0.9496 | pass | 0.9379 | pass | 0.9446 | [0.9197, 0.9738] |
| H3K4me1 (n 16/12) | acf_100bp | pass | 0.7764 | pass | 0.6842 | pass | 0.7071 | [0.6592, 0.8866] |
| H3K4me1 (n 16/12) | acf_1kb | pass | 0.3792 | warn | 0.208 | warn | 0.2586 | [0.3242, 0.5851] |
| H3K4me1 (n 16/12) | acf_10kb | pass | 0.2037 | warn | 0.1138 | warn | 0.1655 | [0.1738, 0.3007] |
| H3K4me1 (n 16/12) | acf_100kb | pass | 0.1384 | warn | 0.07879 | pass | 0.1137 | [0.09132, 0.1992] |
| H3K4me1 (n 16/12) | top1_share | pass | 0.09314 | pass | 0.1264 | pass | 0.1204 | [0.04485, 0.2951] |
| H3K4me1 (n 16/12) | gc_slope | pass | 5.471 | pass | 5.926 | pass | 6.093 | [-0.9707, 8.779] |
| H3K4me1 (n 16/12) | map_slope | pass | -0.7576 | pass | -0.6715 | pass | -0.676 | [-0.9235, -0.6137] |
| H3K4me1 (n 16/12) | pearson_log1p_cpm_1kb | pass | 0.5371 | pass | 0.4277 | pass | 0.4747 | [0.4038, 0.6343] |
| H3K4me2 (n 6/7) | real_track_copies | pass | 0 | pass | 0 | pass | 0 | [0, 0] |
| H3K4me2 (n 6/7) | ks_cpm_25bp | pass | 0.3046 | pass | 0.232 | pass | 0.233 | <= 0.4345 |
| H3K4me2 (n 6/7) | ks_cpm_1kb | warn | 0.4281 | pass | 0.3381 | pass | 0.389 | <= 0.4112 |
| H3K4me2 (n 6/7) | acf_25bp | pass | 0.9283 | pass | 0.9493 | pass | 0.9338 | [0.8885, 0.9808] |
| H3K4me2 (n 6/7) | acf_100bp | pass | 0.6801 | pass | 0.7108 | pass | 0.6763 | [0.512, 0.9154] |
| H3K4me2 (n 6/7) | acf_1kb | pass | 0.3381 | pass | 0.34 | pass | 0.3206 | [0.2046, 0.5978] |
| H3K4me2 (n 6/7) | acf_10kb | pass | 0.1236 | pass | 0.09656 | pass | 0.09193 | [0.09137, 0.1894] |
| H3K4me2 (n 6/7) | acf_100kb | pass | 0.09327 | pass | 0.07425 | pass | 0.07128 | [0.05535, 0.1183] |
| H3K4me2 (n 6/7) | top1_share | warn | 0.1923 | pass | 0.3545 | pass | 0.3862 | [0.2471, 0.4433] |
| H3K4me2 (n 6/7) | gc_slope | pass | 8.126 | pass | 10.7 | pass | 10.35 | [5.428, 10.91] |
| H3K4me2 (n 6/7) | map_slope | pass | -0.7061 | pass | -0.5965 | pass | -0.6625 | [-1.012, -0.4586] |
| H3K4me2 (n 6/7) | pearson_log1p_cpm_1kb | pass | 0.5198 | pass | 0.4629 | pass | 0.4639 | [0.3474, 0.5463] |
| H3K4me3 (n 16/12) | real_track_copies | pass | 0 | pass | 0 | pass | 0 | [0, 0] |
| H3K4me3 (n 16/12) | ks_cpm_25bp | pass | 0.3301 | pass | 0.3022 | pass | 0.2999 | <= 0.6826 |
| H3K4me3 (n 16/12) | ks_cpm_1kb | pass | 0.4941 | pass | 0.3778 | pass | 0.3732 | <= 0.7131 |
| H3K4me3 (n 16/12) | acf_25bp | pass | 0.9357 | pass | 0.9369 | pass | 0.9539 | [0.8957, 0.9569] |
| H3K4me3 (n 16/12) | acf_100bp | pass | 0.7054 | pass | 0.6972 | pass | 0.7504 | [0.58, 0.8128] |
| H3K4me3 (n 16/12) | acf_1kb | pass | 0.2971 | pass | 0.2383 | pass | 0.2614 | [0.1494, 0.4445] |
| H3K4me3 (n 16/12) | acf_10kb | pass | 0.07473 | pass | 0.05248 | pass | 0.05607 | [0.02995, 0.1123] |
| H3K4me3 (n 16/12) | acf_100kb | pass | 0.05415 | pass | 0.04956 | pass | 0.05019 | [0.02651, 0.06213] |
| H3K4me3 (n 16/12) | top1_share | pass | 0.2103 | pass | 0.3475 | pass | 0.2784 | [0.107, 0.7364] |
| H3K4me3 (n 16/12) | gc_slope | pass | 8.177 | pass | 8.486 | pass | 7.372 | [0.9918, 9.444] |
| H3K4me3 (n 16/12) | map_slope | pass | -0.6696 | pass | -0.5367 | pass | -0.5728 | [-0.8615, -0.4544] |
| H3K4me3 (n 16/12) | pearson_log1p_cpm_1kb | pass | 0.4353 | pass | 0.3541 | pass | 0.3797 | [0.3429, 0.6635] |
| H3K79me1 (n 2/5) | real_track_copies | pass | 0 | pass | 0 | pass | 0 | [0, 0] |
| H3K79me1 (n 2/5) | ks_cpm_25bp | pass | 0.2861 | pass | 0.2113 | pass | 0.1992 | <= 0.3223 |
| H3K79me1 (n 2/5) | ks_cpm_1kb | pass | 0.2782 | pass | 0.1482 | pass | 0.1674 | <= 0.315 |
| H3K79me1 (n 2/5) | acf_25bp | warn | 0.8869 | pass | 0.9544 | pass | 0.9171 | [0.895, 0.9599] |
| H3K79me1 (n 2/5) | acf_100bp | warn | 0.5171 | pass | 0.7752 | pass | 0.5952 | [0.5429, 0.8206] |
| H3K79me1 (n 2/5) | acf_1kb | warn | 0.07649 | pass | 0.3482 | warn | 0.1043 | [0.231, 0.5306] |
| H3K79me1 (n 2/5) | acf_10kb | warn | 0.06591 | pass | 0.2712 | warn | 0.08565 | [0.1856, 0.4548] |
| H3K79me1 (n 2/5) | acf_100kb | warn | 0.03853 | pass | 0.1898 | warn | 0.05101 | [0.1299, 0.2659] |
| H3K79me1 (n 2/5) | top1_share | pass | 0.08358 | pass | 0.1036 | warn | 0.06087 | [0.06783, 0.1517] |
| H3K79me1 (n 2/5) | gc_slope | warn | 3.305 | pass | 9.929 | warn | 3.573 | [6.538, 17.28] |
| H3K79me1 (n 2/5) | map_slope | pass | -0.7079 | warn | -0.5859 | pass | -0.6997 | [-0.9226, -0.6598] |
| H3K79me1 (n 2/5) | pearson_log1p_cpm_1kb | warn | 0.4098 | pass | 0.662 | warn | 0.529 | [0.561, 0.7597] |
| H3K79me2 (n 2/5) | real_track_copies | pass | 0 | pass | 0 | pass | 0 | [0, 0] |
| H3K79me2 (n 2/5) | ks_cpm_25bp | pass | 0.349 | pass | 0.2874 | pass | 0.2225 | <= 0.4314 |
| H3K79me2 (n 2/5) | ks_cpm_1kb | pass | 0.344 | pass | 0.3855 | pass | 0.2209 | <= 0.5636 |
| H3K79me2 (n 2/5) | acf_25bp | pass | 0.972 | pass | 0.9612 | warn | 0.9436 | [0.9482, 0.9735] |
| H3K79me2 (n 2/5) | acf_100bp | pass | 0.863 | pass | 0.8025 | warn | 0.7137 | [0.7422, 0.8778] |
| H3K79me2 (n 2/5) | acf_1kb | pass | 0.5823 | pass | 0.5195 | warn | 0.358 | [0.3644, 0.7366] |
| H3K79me2 (n 2/5) | acf_10kb | pass | 0.4251 | pass | 0.3641 | warn | 0.259 | [0.2732, 0.5734] |
| H3K79me2 (n 2/5) | acf_100kb | pass | 0.1975 | pass | 0.1483 | warn | 0.1218 | [0.1363, 0.2233] |
| H3K79me2 (n 2/5) | top1_share | pass | 0.1727 | pass | 0.2471 | pass | 0.1422 | [0.08207, 0.2703] |
| H3K79me2 (n 2/5) | gc_slope | pass | 6.206 | pass | 8.058 | pass | 5.536 | [0.4274, 14.33] |
| H3K79me2 (n 2/5) | map_slope | pass | -0.6617 | warn | -0.5575 | pass | -0.6472 | [-0.9047, -0.6078] |
| H3K79me2 (n 2/5) | pearson_log1p_cpm_1kb | pass | 0.6454 | pass | 0.5665 | pass | 0.5803 | [0.3617, 0.6834] |
| H3K9me1 (n 2/2) | real_track_copies | pass | 0 | pass | 0 | pass | 0 | [0, 0] |
| H3K9me1 (n 2/2) | ks_cpm_25bp | n/a | 0.2174 | n/a | 0.3103 | n/a | 0.3184 | <= 0.2243 |
| H3K9me1 (n 2/2) | ks_cpm_1kb | n/a | 0.2511 | n/a | 0.2562 | n/a | 0.1371 | <= 0.2062 |
| H3K9me1 (n 2/2) | acf_25bp | n/a | 0.9071 | n/a | 0.9471 | n/a | 0.9095 | [0.9305, 0.9613] |
| H3K9me1 (n 2/2) | acf_100bp | n/a | 0.5353 | n/a | 0.6803 | n/a | 0.5286 | [0.7055, 0.7999] |
| H3K9me1 (n 2/2) | acf_1kb | n/a | 0.1405 | n/a | 0.2703 | n/a | 0.06599 | [0.3341, 0.4843] |
| H3K9me1 (n 2/2) | acf_10kb | n/a | 0.1149 | n/a | 0.2021 | n/a | 0.05311 | [0.2904, 0.4025] |
| H3K9me1 (n 2/2) | acf_100kb | n/a | 0.06239 | n/a | 0.1536 | n/a | 0.03517 | [0.2252, 0.309] |
| H3K9me1 (n 2/2) | top1_share | n/a | 0.04477 | n/a | 0.1252 | n/a | 0.0975 | [0.05895, 0.09324] |
| H3K9me1 (n 2/2) | gc_slope | n/a | 0.304 | n/a | 5.117 | n/a | 1.29 | [3.735, 6.981] |
| H3K9me1 (n 2/2) | map_slope | n/a | -0.831 | n/a | -0.6489 | n/a | -0.7248 | [-0.8211, -0.6594] |
| H3K9me1 (n 2/2) | pearson_log1p_cpm_1kb | n/a | 0.6038 | n/a | 0.6899 | n/a | 0.4599 | [0.6715, 0.6715] |
| H3K9me2 (n 2/1) | real_track_copies | pass | 0 | pass | 0 | pass | 0 | [0, 0] |
| H3K9me2 (n 2/1) | ks_cpm_25bp | n/a | 0.4088 | n/a | 0.4135 | n/a | 0.3153 | <= nan |
| H3K9me2 (n 2/1) | ks_cpm_1kb | n/a | 0.3283 | n/a | 0.3317 | n/a | 0.2229 | <= nan |
| H3K9me2 (n 2/1) | acf_25bp | n/a | 0.983 | n/a | 0.9808 | n/a | 0.972 | [0.9474, 0.9474] |
| H3K9me2 (n 2/1) | acf_100bp | n/a | 0.8668 | n/a | 0.8664 | n/a | 0.832 | [0.7671, 0.7671] |
| H3K9me2 (n 2/1) | acf_1kb | n/a | 0.3297 | n/a | 0.3154 | n/a | 0.2621 | [0.3479, 0.3479] |
| H3K9me2 (n 2/1) | acf_10kb | n/a | 0.1146 | n/a | 0.1124 | n/a | 0.1181 | [0.2532, 0.2532] |
| H3K9me2 (n 2/1) | acf_100kb | n/a | 0.09222 | n/a | 0.08905 | n/a | 0.08455 | [0.1719, 0.1719] |
| H3K9me2 (n 2/1) | top1_share | n/a | 0.08836 | n/a | 0.08903 | n/a | 0.06785 | [0.02931, 0.02931] |
| H3K9me2 (n 2/1) | gc_slope | n/a | -8.456 | n/a | -8.291 | n/a | -5.976 | [-2.485, -2.485] |
| H3K9me2 (n 2/1) | map_slope | n/a | -0.5743 | n/a | -0.4443 | n/a | -0.5736 | [-0.6202, -0.6202] |
| H3K9me2 (n 2/1) | pearson_log1p_cpm_1kb | n/a | 0.6003 | n/a | 0.5967 | n/a | 0.7023 | [nan, nan] |
| H3K9me3 (n 16/12) | real_track_copies | pass | 0 | pass | 0 | pass | 0 | [0, 0] |
| H3K9me3 (n 16/12) | ks_cpm_25bp | pass | 0.2703 | pass | 0.2865 | pass | 0.2252 | <= 0.3901 |
| H3K9me3 (n 16/12) | ks_cpm_1kb | pass | 0.1617 | pass | 0.1906 | pass | 0.1283 | <= 0.2651 |
| H3K9me3 (n 16/12) | acf_25bp | pass | 0.9103 | pass | 0.9334 | pass | 0.9329 | [0.9009, 0.9565] |
| H3K9me3 (n 16/12) | acf_100bp | pass | 0.5903 | pass | 0.6431 | pass | 0.6102 | [0.5393, 0.812] |
| H3K9me3 (n 16/12) | acf_1kb | warn | 0.1467 | warn | 0.125 | warn | 0.1507 | [0.1662, 0.3315] |
| H3K9me3 (n 16/12) | acf_10kb | warn | 0.07967 | warn | 0.0622 | warn | 0.08141 | [0.1117, 0.2516] |
| H3K9me3 (n 16/12) | acf_100kb | warn | 0.04263 | warn | 0.02723 | warn | 0.04466 | [0.05299, 0.142] |
| H3K9me3 (n 16/12) | top1_share | pass | 0.07443 | pass | 0.08466 | pass | 0.07243 | [0.03547, 0.1091] |
| H3K9me3 (n 16/12) | gc_slope | pass | -0.9138 | pass | -0.9091 | pass | -1.16 | [-1.385, 9.433] |
| H3K9me3 (n 16/12) | map_slope | pass | -0.752 | pass | -0.6121 | pass | -0.6772 | [-0.7627, -0.3608] |
| H3K9me3 (n 16/12) | pearson_log1p_cpm_1kb | pass | 0.4093 | pass | 0.3898 | pass | 0.4299 | [0.3251, 0.7241] |
| H4K20me1 (n 2/2) | real_track_copies | pass | 0 | pass | 0 | pass | 0 | [0, 0] |
| H4K20me1 (n 2/2) | ks_cpm_25bp | n/a | 0.2874 | n/a | 0.4076 | n/a | 0.2535 | <= 0.2496 |
| H4K20me1 (n 2/2) | ks_cpm_1kb | n/a | 0.2458 | n/a | 0.2776 | n/a | 0.2346 | <= 0.107 |
| H4K20me1 (n 2/2) | acf_25bp | n/a | 0.9624 | n/a | 0.9212 | n/a | 0.9311 | [0.9489, 0.9642] |
| H4K20me1 (n 2/2) | acf_100bp | n/a | 0.796 | n/a | 0.6348 | n/a | 0.6473 | [0.7838, 0.8387] |
| H4K20me1 (n 2/2) | acf_1kb | n/a | 0.4841 | n/a | 0.2712 | n/a | 0.3015 | [0.4701, 0.5625] |
| H4K20me1 (n 2/2) | acf_10kb | n/a | 0.3686 | n/a | 0.2099 | n/a | 0.2412 | [0.3907, 0.4678] |
| H4K20me1 (n 2/2) | acf_100kb | n/a | 0.2335 | n/a | 0.1445 | n/a | 0.16 | [0.2714, 0.2854] |
| H4K20me1 (n 2/2) | top1_share | n/a | 0.1562 | n/a | 0.1624 | n/a | 0.1018 | [0.08022, 0.1473] |
| H4K20me1 (n 2/2) | gc_slope | n/a | 8.341 | n/a | 6.912 | n/a | 6.159 | [4.81, 6.722] |
| H4K20me1 (n 2/2) | map_slope | n/a | -0.6986 | n/a | -0.5564 | n/a | -0.6983 | [-0.7586, -0.6248] |
| H4K20me1 (n 2/2) | pearson_log1p_cpm_1kb | n/a | 0.7342 | n/a | 0.5621 | n/a | 0.7098 | [0.7134, 0.7134] |
| H4K5ac (n 2/3) | real_track_copies | pass | 0 | pass | 0 | pass | 0 | [0, 0] |
| H4K5ac (n 2/3) | ks_cpm_25bp | pass | 0.221 | pass | 0.1966 | pass | 0.2707 | <= 0.3624 |
| H4K5ac (n 2/3) | ks_cpm_1kb | pass | 0.1879 | pass | 0.08382 | pass | 0.07467 | <= 0.4184 |
| H4K5ac (n 2/3) | acf_25bp | warn | 0.8738 | warn | 0.8725 | warn | 0.8585 | [0.8928, 0.9621] |
| H4K5ac (n 2/3) | acf_100bp | warn | 0.4754 | warn | 0.4092 | warn | 0.3462 | [0.526, 0.8052] |
| H4K5ac (n 2/3) | acf_1kb | pass | 0.2508 | warn | 0.1622 | warn | 0.1344 | [0.2489, 0.5423] |
| H4K5ac (n 2/3) | acf_10kb | pass | 0.167 | warn | 0.1239 | warn | 0.09495 | [0.1574, 0.3611] |
| H4K5ac (n 2/3) | acf_100kb | pass | 0.1252 | warn | 0.08715 | warn | 0.07061 | [0.1094, 0.238] |
| H4K5ac (n 2/3) | top1_share | pass | 0.1036 | warn | 0.06313 | pass | 0.09407 | [0.06382, 0.2067] |
| H4K5ac (n 2/3) | gc_slope | warn | 9.057 | pass | 6.01 | pass | 6.782 | [5.944, 8.19] |
| H4K5ac (n 2/3) | map_slope | pass | -0.8018 | pass | -0.7551 | pass | -0.7732 | [-1.146, -0.7009] |
| H4K5ac (n 2/3) | pearson_log1p_cpm_1kb | pass | 0.7271 | pass | 0.7062 | pass | 0.6187 | [0.4801, 0.7434] |
| H4K8ac (n 2/5) | real_track_copies | pass | 0 | pass | 0 | pass | 0 | [0, 0] |
| H4K8ac (n 2/5) | ks_cpm_25bp | pass | 0.2313 | pass | 0.1864 | pass | 0.2054 | <= 0.4208 |
| H4K8ac (n 2/5) | ks_cpm_1kb | warn | 0.2651 | pass | 0.1939 | warn | 0.246 | <= 0.2083 |
| H4K8ac (n 2/5) | acf_25bp | warn | 0.963 | pass | 0.9454 | warn | 0.9645 | [0.8909, 0.9593] |
| H4K8ac (n 2/5) | acf_100bp | warn | 0.8094 | pass | 0.7162 | pass | 0.7935 | [0.5212, 0.7989] |
| H4K8ac (n 2/5) | acf_1kb | warn | 0.4107 | pass | 0.3253 | warn | 0.3976 | [0.1977, 0.3479] |
| H4K8ac (n 2/5) | acf_10kb | warn | 0.2701 | pass | 0.2237 | warn | 0.2687 | [0.1433, 0.2464] |
| H4K8ac (n 2/5) | acf_100kb | warn | 0.2162 | pass | 0.179 | warn | 0.2124 | [0.1154, 0.1869] |
| H4K8ac (n 2/5) | top1_share | warn | 0.2681 | warn | 0.2051 | warn | 0.2268 | [0.06918, 0.1458] |
| H4K8ac (n 2/5) | gc_slope | warn | 23.04 | pass | 16.57 | warn | 22.3 | [10.67, 20.14] |
| H4K8ac (n 2/5) | map_slope | warn | -0.5532 | warn | -0.477 | warn | -0.5645 | [-0.7693, -0.6154] |
| H4K8ac (n 2/5) | pearson_log1p_cpm_1kb | pass | 0.7121 | pass | 0.6834 | pass | 0.6968 | [0.6466, 0.7959] |
| H4K91ac (n 2/4) | real_track_copies | pass | 0 | pass | 0 | pass | 0 | [0, 0] |
| H4K91ac (n 2/4) | ks_cpm_25bp | pass | 0.1975 | pass | 0.1534 | pass | 0.2197 | <= 0.3917 |
| H4K91ac (n 2/4) | ks_cpm_1kb | pass | 0.1849 | pass | 0.1599 | pass | 0.2044 | <= 0.3477 |
| H4K91ac (n 2/4) | acf_25bp | pass | 0.9422 | pass | 0.9297 | warn | 0.9731 | [0.9145, 0.9494] |
| H4K91ac (n 2/4) | acf_100bp | pass | 0.7293 | pass | 0.6585 | warn | 0.8285 | [0.5992, 0.7544] |
| H4K91ac (n 2/4) | acf_1kb | pass | 0.3404 | pass | 0.2545 | pass | 0.4347 | [0.2422, 0.473] |
| H4K91ac (n 2/4) | acf_10kb | pass | 0.2286 | warn | 0.1717 | pass | 0.2756 | [0.1793, 0.313] |
| H4K91ac (n 2/4) | acf_100kb | pass | 0.1713 | warn | 0.1287 | warn | 0.2075 | [0.1366, 0.1975] |
| H4K91ac (n 2/4) | top1_share | pass | 0.139 | pass | 0.1363 | pass | 0.1852 | [0.07196, 0.2207] |
| H4K91ac (n 2/4) | gc_slope | pass | 14.24 | pass | 11.94 | pass | 18.59 | [8.295, 19.74] |
| H4K91ac (n 2/4) | map_slope | pass | -0.7371 | pass | -0.6854 | warn | -0.6406 | [-1.099, -0.6808] |
| H4K91ac (n 2/4) | pearson_log1p_cpm_1kb | pass | 0.7184 | pass | 0.6653 | pass | 0.7182 | [0.4917, 0.7887] |
| chipseq-control (n 16/12) | real_track_copies | pass | 0 | pass | 0 | pass | 0 | [0, 0] |
| chipseq-control (n 16/12) | ks_cpm_25bp | pass | 0.2451 | pass | 0.303 | pass | 0.2915 | <= 0.3869 |
| chipseq-control (n 16/12) | ks_cpm_1kb | pass | 0.106 | pass | 0.1399 | pass | 0.1262 | <= 0.2195 |
| chipseq-control (n 16/12) | acf_25bp | pass | 0.8928 | pass | 0.9118 | pass | 0.9126 | [0.8879, 0.9426] |
| chipseq-control (n 16/12) | acf_100bp | pass | 0.5569 | pass | 0.5519 | pass | 0.544 | [0.4983, 0.7561] |
| chipseq-control (n 16/12) | acf_1kb | pass | 0.1197 | warn | 0.06085 | warn | 0.07712 | [0.1138, 0.351] |
| chipseq-control (n 16/12) | acf_10kb | pass | 0.09581 | warn | 0.04827 | warn | 0.06276 | [0.09314, 0.2854] |
| chipseq-control (n 16/12) | acf_100kb | pass | 0.05243 | warn | 0.02843 | warn | 0.03323 | [0.05049, 0.1351] |
| chipseq-control (n 16/12) | top1_share | pass | 0.04141 | warn | 0.05544 | warn | 0.05159 | [0.02379, 0.0453] |
| chipseq-control (n 16/12) | gc_slope | pass | 1.463 | pass | 1.501 | pass | 1.53 | [-1.258, 3.802] |
| chipseq-control (n 16/12) | map_slope | pass | -0.767 | pass | -0.706 | pass | -0.7068 | [-0.8893, -0.5666] |
| chipseq-control (n 16/12) | pearson_log1p_cpm_1kb | pass | 0.6714 | warn | 0.559 | pass | 0.564 | [0.5615, 0.8225] |
| accessibility_atac (n 1/4) | contrast_runtype_map | warn | 0.1775 | warn | 0.7005 | warn | -0.6355 | [-0.09555, -0.06185] |
| accessibility_atac (n 1/4) | contrast_runtype_sharp | warn | 1.223 | warn | 1.232 | warn | -1.191 | [-0.2985, -0.02221] |
| broad_histone (n 10/12) | contrast_readlen_map | warn | -0.4927 | warn | -0.8767 | warn | -0.9669 | [-0.7904, -0.5371] |
| broad_histone (n 10/12) | contrast_readlen_sharp | warn | -0.2205 | warn | 0.0908 | warn | 0.2649 | [-0.01653, 0.04693] |
| narrow_histone (n 8/10) | contrast_readlen_map | pass | -0.659 | pass | -0.731 | pass | -0.7226 | [-0.9095, 0.1629] |
| narrow_histone (n 8/10) | contrast_readlen_sharp | warn | -0.06572 | warn | 0.3561 | pass | 0.02471 | [0.01232, 0.04229] |
