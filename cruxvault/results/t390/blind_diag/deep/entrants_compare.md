# miniCANDI against the published EIC entrants on the blind board (MOESM2, raw)

Deep diagnosis of issue 72, aspect "compare against the published entrants". Written 2026-12-02. Light compute: 4 Nibi CPU jobs, 2 CPUs each, each under 15 min. The jobs were 29283149 (ranks), 29283150 (failed on an import path, then fixed), 29283413 (chr21 tracks) and 29284008 (quantile-map check).

Files:
- Scripts are in this folder: `entrants_ranks.py`, `entrants_tracks.py`, `entrants_qmap.py` and `sub_entrants.sh`.
- Outputs are on Nibi in `/scratch/mforooz/eicx_blind/diag2/entrants_compare/`. A copy of the small TSVs (under 11 kB each) is in `entrants_compare_data/` here.

Sources:
- **Entrant values.** These are Max's sprint 04 pe score files, chromosome set all23, at `/project/def-maxwl/maxwl/epi_imputation/s04/scores/pe/<team>/<exp>.csv` on Nibi. They are the same rows that `score_entry.py collect` uses.
- **Check of the entrant values.** This is the sha256-pinned MOESM2 csv (`48ad2e8d…`, Nibi `/project/def-maxwl/mforooz/ONION/eic/published/13059_2023_2915_MOESM2_ESM.csv`), averaged over bootstraps 0-9. The entrants' mean ranks from the two sources agree to within 0.06 ranks for every team (`mean_rank_entrants_A_vs_B.tsv`).
- **miniCANDI.** Its values come from `/scratch/mforooz/eicx_blind/score_raw/board_moesm2.tsv`.

## Results

### 1. Mean rank of 26, over the 51 blind experiments (`mean_rank_A.tsv`)

Method: each experiment and measure ranks the 25 entrants plus miniCANDI, and ties take the average rank. The ranks below then come from the mean over the experiments. These ranks are average ranks among 26. So they differ a little from the board's "rank among entrants", in which ties go to miniCANDI (for example, gwspear 3.69 here and 3.0 there).

| team | gwcorr | gwspear | mse | mse1obs | mse1imp | msevar | gwspear − gwcorr |
|---|---|---|---|---|---|---|---|
| BrokenNodes_v3 | 7.49 | 7.43 | 10.14 | 16.27 | 13.90 | 13.10 | −0.06 |
| Lavawizard | 7.61 | 14.08 | 8.24 | 8.90 | 12.25 | 8.82 | +6.47 |
| Guacamole | 7.69 | 14.10 | 8.47 | 9.39 | 12.35 | 9.10 | +6.41 |
| CUImpute1 | 8.26 | 10.52 | 10.19 | 11.85 | 14.38 | 12.38 | +2.25 |
| CUWA | 8.53 | 7.51 | 9.25 | 12.57 | 10.24 | 12.41 | −1.02 |
| Hongyang Li & Y. Guan | 8.56 | 9.85 | 11.28 | 6.40 | 14.93 | 9.09 | +1.29 |
| Hongyang Li & Y. Guan v1 | 8.89 | 11.95 | 9.97 | 4.60 | 14.42 | 6.99 | +3.06 |
| imp | 10.57 | 7.63 | 9.75 | 11.98 | 9.18 | 14.63 | −2.94 |
| imp1 (eDICE) | 10.65 | 7.33 | 10.65 | 12.71 | 9.76 | 15.84 | −3.31 |
| **Average** | 12.75 | 8.12 | 12.51 | 4.39 | 14.27 | 8.31 | −4.63 |
| Avocado | 18.56 | 20.03 | 18.91 | 17.11 | 18.99 | 14.21 | +1.47 |
| **miniCANDI** | **18.86** | **3.69** | **17.08** | 15.88 | 15.45 | 15.98 | **−15.18** |
| NittanyLions2 | 22.20 | 15.39 | 21.35 | 16.59 | 21.88 | 15.10 | −6.80 |

The full table has all 26 rows and 9 measures.

- **No entrant has miniCANDI's profile.** miniCANDI's gwspear rank is 15.18 places better than its gwcorr rank. The next largest gap of this kind is NittanyLions2 at −6.80, and the Average follows at −4.63. The Spearman-leaning group (imp, imp1, CUWA, BrokenNodes_v3, Average) ranks within 3 places on both measures. Only miniCANDI is first-tier on Spearman and bottom-tier on Pearson.
- **The Pearson and MSE leaders** are BrokenNodes_v3, Lavawizard and Guacamole on gwcorr (7.5-7.7), and Lavawizard and Guacamole on mse (8.2, 8.5). Lavawizard and Guacamole submitted the same tracks for C12M02 (identical values in `tracks_chr21.tsv`).

### 2. Per-assay means of the values: miniCANDI against the best entrant and the Average (`assay_means_A.tsv`)

| assay (n) | gwcorr: miniCANDI / Average / best entrant | miniCANDI's gwcorr rank of 26 | mse: miniCANDI / Average / best entrant | miniCANDI's mse rank of 26 | gwspear: miniCANDI / best entrant |
|---|---|---|---|---|---|
| ATAC-seq (3) | 0.568 / 0.622 / 0.644 Lavawizard | 15 | 122.9 / 105.2 / 102.0 Guacamole | 14 | 0.462 / 0.548 |
| DNase-seq (3) | 0.549 / 0.725 / 0.811 Lavawizard | 21 | 266.9 / 197.9 / 197.9 Average | 13 | 0.486 / 0.521 |
| H3K27ac (7) | 0.431 / 0.388 / 0.523 LiPingChun | 20 | 282.6 / 289.1 / 268.9 HL&YG | 2 | **0.381** / 0.291 |
| H3K27me3 (9) | 0.189 / 0.293 / 0.304 imp1 | 21 | 0.971 / 0.795 / 0.674 imp1 | 24 | **0.343** / 0.319 |
| H3K36me3 (8) | 0.413 / 0.528 / 0.530 imp1 | 21 | 1.531 / 0.933 / 0.933 HL&YG v1 | 24 | **0.454** / 0.414 |
| H3K4me1 (7) | 0.275 / 0.201 / 0.397 Song Lab | 15 | 4.131 / 2.335 / 1.963 HL&YG v1 | 24 | **0.403** / 0.325 |
| H3K4me3 (5) | 0.732 / 0.791 / 0.810 BrokenNodes_v2 | 19 | **1158** / 1246 / 1246 Average | **1** | **0.336** / 0.214 |
| H3K9me3 (9) | 0.096 / 0.218 / 0.231 imp | 22 | 0.547 / 0.351 / 0.324 BrokenNodes_v3 | 24 | **0.344** / 0.304 |

HL&YG means Hongyang Li & Yuanfang Guan.

- The Pearson gap to the best entrant is −0.08 (H3K4me3), −0.09 (H3K27ac), −0.12 (H3K36me3, H3K4me1), −0.12 (H3K27me3), −0.13 (H3K9me3) and −0.26 (DNase-seq). On H3K9me3, miniCANDI's Pearson is 0.42 of the best entrant's (0.096 against 0.231).
- The MSE damage is on the four broad or wide marks. On H3K27me3, H3K36me3, H3K4me1 and H3K9me3, miniCANDI ranks 24 of 26. Its mse is 1.22, 1.64, 1.77 and 1.56 times the Average's. On the punctate marks it is near the top: it ranks 1st on H3K4me3 and 2nd on H3K27ac.

### 3. The round-1 Average baseline against miniCANDI, per experiment (`per_exp_A.tsv`)

The Average is team 100, the organizers' baseline. It takes the per-assay mean of the training tracks and gives the same track to every cell. Its tracks are in Nibi `/project/def-maxwl/mforooz/EIC_REPRO/inputs/average_test`.

| assay (n) | Average beats miniCANDI on gwcorr | median Average / miniCANDI gwcorr | Average beats on mse | median Average / miniCANDI mse | Average beats on gwspear |
|---|---|---|---|---|---|
| ATAC-seq (3) | 3 | 1.11 | 3 | 0.90 | 3 |
| DNase-seq (3) | 2 | 1.53 | 3 | 0.50 | 1 |
| H3K27ac (7) | 1 | 0.87 | 3 | 1.02 | 1 |
| H3K27me3 (9) | 9 | 1.62 | 7 | 0.83 | 0 |
| H3K36me3 (8) | 8 | 1.19 | 8 | 0.73 | 1 |
| H3K4me1 (7) | 1 | 0.72 | 4 | 0.91 | 1 |
| H3K4me3 (5) | 5 | 1.09 | 2 | 1.07 | 0 |
| H3K9me3 (9) | 9 | 2.80 | 9 | 0.75 | 2 |
| **all (51)** | **38** | | **39** | | **9** |

The Average beats miniCANDI on Pearson in 38 of 51 experiments and on MSE in 39 of 51. It is a constant track per assay. miniCANDI keeps the lead only on H3K27ac and H3K4me1 Pearson, and on H3K4me3 and H3K27ac MSE. On Spearman miniCANDI beats the Average in 42 of 51.

### 4. Track shape on chr21: four experiments, one per mark type (`tracks_chr21.tsv`, `qmap_chr21.tsv`)

Every entrant blind submission exists on Nibi, at `/project/def-maxwl/maxwl/epi_imputation/031/submissions/<team_id>/` (23 Synapse teams, 51 bigWigs each). The Average and Avocado tracks are at `/project/def-maxwl/mforooz/EIC_REPRO/inputs/{average_test,avocado_test}`. The truth came from the MOESM2 score cache `/scratch/mforooz/eicx/moesm2/score_cache/pe/truth`. All tracks used the 25 bp grid with the blacklist deleted. The scorer's own loaders read them (`eic_score.load_prediction`). For each experiment, the entrants compared are the two with the highest all23 gwcorr on it.

Value distribution (−log10 p) against the truth:

| exp (assay) | track | q50 | q90 | q99 | q99.9 | mean / truth mean | lag-1 autocorr | Pearson | Spearman | Pearson of log1p |
|---|---|---|---|---|---|---|---|---|---|---|
| C05M17 (H3K27me3) | truth | 0.031 | 0.81 | 2.98 | 11.6 | 1 | 0.973 | | | |
| | miniCANDI | 0.0003 | 0.015 | 0.082 | 2.53 | **0.04** | 0.987 | 0.417 | **0.632** | 0.282 |
| | Average | 0.191 | 0.59 | 2.26 | 7.75 | 1.10 | 0.992 | 0.559 | 0.553 | 0.421 |
| | HL&YG | 0.269 | 0.84 | 2.33 | 8.74 | 1.50 | 0.990 | 0.568 | 0.445 | 0.418 |
| C05M18 (H3K36me3) | truth | 0.027 | 0.86 | 3.63 | 9.2 | 1 | 0.963 | | | |
| | miniCANDI | 0.0001 | 0.012 | 1.12 | 4.63 | **0.13** | 0.990 | 0.504 | **0.634** | 0.467 |
| | Average | 0.218 | 0.49 | 3.29 | 6.64 | 1.12 | 0.992 | 0.574 | 0.584 | 0.552 |
| | imp1 | 0.215 | 0.38 | 4.06 | 8.40 | 1.14 | 0.991 | 0.597 | 0.606 | 0.558 |
| C38M22 (H3K4me3) | truth | 0.010 | 0.26 | 1.76 | 383 | 1 | 0.993 | | | |
| | miniCANDI | 0.002 | 0.024 | 1.42 | **64** | 0.19 | 0.997 | 0.819 | **0.511** | 0.800 |
| | Average | 0.193 | 0.32 | 2.11 | 91 | 0.43 | 0.994 | 0.834 | 0.421 | 0.804 |
| | HL&YG | 0.291 | 0.41 | 1.63 | 64 | 0.45 | 0.996 | 0.883 | 0.415 | 0.825 |
| C12M02 (DNase-seq) | truth | 0.030 | 0.49 | 2.99 | 149 | 1 | 0.929 | | | |
| | miniCANDI | 0.00001 | 0.005 | **8.14** | 89 | 0.54 | 0.990 | 0.589 | 0.565 | 0.562 |
| | Average | 0.163 | 0.64 | 6.78 | 57 | 0.68 | 0.974 | 0.781 | 0.555 | 0.544 |
| | Lavawizard = Guacamole | 0.100 | 0.32 | 1.52 | 40 | 0.39 | 0.972 | 0.840 | 0.561 | 0.733 |

The shape check is a quantile map. It changes only the marginal, i.e. the distribution of values, and keeps the bin order, so Spearman does not change. It maps miniCANDI's chr21 track onto the Average's own chr21 marginal. This map is deployable, because it does not use the truth.

| exp | miniCANDI Pearson | quantile-mapped onto the Average | Average | best entrant |
|---|---|---|---|---|
| C05M17 (H3K27me3) | 0.417 | 0.488 (+0.07) | 0.559 | 0.568 |
| C05M18 (H3K36me3) | 0.504 | **0.599** (+0.10) | 0.574 | 0.597 |
| C38M22 (H3K4me3) | 0.819 | 0.816 (0.00) | 0.834 | 0.883 |
| C12M02 (DNase-seq) | 0.589 | 0.655 (+0.07) | 0.781 | 0.840 |

The nMSE fell with the same map: 0.973 to 0.788 on C05M17, 0.878 to 0.663 on C05M18, 0.764 to 0.677 on C38M22, and 0.755 to 0.719 on C12M02.

The number of each track's top 0.1 % of bins (1,869 bins) that fall inside the truth's top 0.1 % on chr21 was as follows:

| exp | miniCANDI | Average | best entrant |
|---|---|---|---|
| C05M17 | 811 | 1,004 | 1,040 |
| C05M18 | 436 | 415 | 499 |
| C38M22 | 1,029 | 1,122 | 1,250 |
| C12M02 | 864 | 1,000 | 1,192 |

Smoothness did not differ in a way that matters. miniCANDI's lag-1 autocorrelation was 0.987-0.997, against 0.972-0.996 for the entrants and 0.929-0.993 for the truth. So miniCANDI is a little smoother than every other track.

## What the top-Pearson entrants do that miniCANDI does not, in numbers

1. **They put a non-zero background and mid-range signal under the whole genome. miniCANDI predicts almost zero for 90 % of bins.**
   - On chr21 the truth's median is 0.01-0.03 and its 90th percentile is 0.26-0.86. The Average and the top entrants have medians of 0.10-0.29 and 90th percentiles of 0.32-0.84.
   - miniCANDI's median is 0.00001-0.002, and its 90th percentile is 0.005-0.024, which is 30 to 100 times too low.
   - On the broad marks, miniCANDI's genome mean is 0.04 (H3K27me3) and 0.13 (H3K36me3) of the truth's. The Average and the top entrants have 1.0-1.5.
   - The truth's broad-mark domains live in this 0.1-3 range. miniCANDI ranks those bins correctly (Spearman 0.63, the highest of all tracks), but its values are compressed toward zero. So Pearson falls (0.42 against 0.56), and MSE rises to the level of a constant track.
   - This is the same convex p-value effect that BLIND_DIAG finding 3 saw, now measured against the field. The log1p Pearson is also low (0.28 against 0.42), so the error is a strongly convex value map and not a few outliers.
2. **Fixing only the marginal recovers part of the gap, and the rest is placement of the tallest bins.**
   - On H3K36me3, quantile-mapping miniCANDI onto the Average's marginal brings its Pearson from 0.50 to 0.60, which is level with imp1 (0.597) and above the Average (0.574).
   - On H3K27me3 and DNase-seq, the same map recovers 0.07, which is about half of the gap to the best entrant (C05M17: 0.42 → 0.49 against 0.57; C12M02: 0.59 → 0.66 against 0.84).
   - On H3K4me3 the map gives nothing (0.82 → 0.82). There the gap is the tallest bins: miniCANDI's top 0.1 % hits 1,029 truth top-0.1 % bins, and the best entrant hits 1,250.
   - On DNase-seq the counts are 864 against 1,192, and on H3K27me3 811 against 1,040.
   - Pearson is decided by the top bins and Spearman by the background. The entrants place the top 0.1 % about 20-40 % better. miniCANDI orders the background better.
3. **On DNase-seq, miniCANDI over-shoots the shoulder of the distribution.** Its 99th percentile is 8.1, against the truth's 3.0 and Lavawizard's 1.5. Its top 0.1 % of bins carry 76 % of its squared error.

## Cause I believe, with confidence

**Moderate confidence:** I believe that miniCANDI's blind Pearson and MSE gap comes from two parts.
- The first part is a value-scale fault. The count-to-p conversion maps a low predicted mean to almost 0 over most of the genome, and the entrants (which were trained on the p-value tracks directly) do not. This part accounts for about half of the Pearson gap on broad marks and DNase-seq, and for most of the MSE gap.
- The second part is a placement fault at the tallest bins. It is worst on H3K4me3, DNase-seq and H3K27me3, and it is consistent with BLIND_DIAG's count-space false hotspots and saturated H3K4me3 peaks.

**Evidence against:**
- First, the quantile map onto the Average's marginal borrows the Average's level, so part of its gain may be the Average's own information about the marginal, and not a property of miniCANDI.
- Second, the track check covers only 4 experiments on chr21.
- Third, on H3K27ac and H3K4me1 miniCANDI already beats the Average on Pearson (6 of 7 each), so the background fault does not hurt every assay.
- Fourth, on H3K4me3 miniCANDI has the best MSE of all 26 even though its Pearson ranks 19th.

## What would test it next

1. Quantile-map (or fit a per-assay monotone map, trained on training tracks only) miniCANDI's scored tracks for all 51 experiments, and rescore the board. If Pearson rises to the field median on the broad marks and the rank moves up, the value-scale cause holds. This is cheap, with one job per experiment, and it does not need new predictions.
2. Repeat the top-bin overlap on chr9 + chr21 for all 51 experiments, to measure the placement fault per assay.
3. Fit a `tcfloor`-style per-assay affine map of miniCANDI and the Average, on training tracks only (Max's key finding 15: CANDI + `tcfloor` was 1st of 26 on MOESM2). This needs miniCANDI predictions on the training tracks, and those do not exist yet.

## Where I looked and did not find

- Max's notes mirror was not at Fir `/project/def-maxwl/maxwl/epi_imputation/notes_mirror/`: the path does not exist on Fir.
- I used Max's GitHub `notes/key_findings.md` instead.
- Fir `/project/def-maxwl/mforooz/EIC_REPRO/inputs` does not exist. That folder is on Nibi `/project`.
