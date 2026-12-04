# Calibration map of miniCANDI's blind p-value tracks (issue 72), 2026-12-02

The PI chose a calibration map: a monotone map of miniCANDI's scored -log10 p tracks, fitted with no blind truth, then a rescore of the blind board. Two arms ran on all 51 blind experiments and on both boards. MOESM2 scores the raw track against the original 2019 truth. MOESM4 scores the quantile-normalized (QN) track against the qnorm truth.

- **Average quantile map.** Per experiment, each value of miniCANDI's scored track is replaced by the blind Average track's value at the same rank. The rank is genome-wide over the scorer's grid (23 chromosomes, 25 bp bins, blacklist bins deleted). Ties keep the average rank.
- **Validation isotonic map.** Per assay, one isotonic regression (a monotone non-decreasing fit) of truth on miniCANDI's -log10 p, pooled over miniCANDI's validation experiments of that assay. It is applied to the blind tracks of the same assay.

Both arms start from the raw board's scored tracks. The Average quantile map also ran on the 40 M-read capped board's tracks.

## Results

Sources: position and median nMSE from `boards/<scoring>/board_stats.tsv` (organizers' `global_ranks` rule, via `board_stats.py`). Mean combined rank and the rank counts come from the 51 `combined_rank` rows of `boards/<scoring>/board_<board>.tsv`. The table is `calib_summary.tsv` (`python3 calib_report.py`). nMSE is mse(all23) / var(truth).

| scoring | board | position of 26 | mean combined rank | median nMSE | nMSE above 1 | combined rank 3 or better | combined rank 10 or worse |
|---|---|---|---|---|---|---|---|
| raw (reference) | MOESM2 | 17 | 14.49 | 1.034 | 27 | 6 | 39 |
| Average quantile map | MOESM2 | **1** | **8.64** | 0.892 | 18 | 11 | 17 |
| validation isotonic map | MOESM2 | 17 | 13.90 | 0.945 | 15 | 4 | 38 |
| 40 M cap (reference) | MOESM2 | 21 | 17.55 | 0.975 | 22 | 0 | 48 |
| 40 M cap + Average quantile map | MOESM2 | 8 | 10.61 | 0.902 | 19 | 7 | 21 |
| raw (reference) | MOESM4 | 17 | 13.78 | 1.319 | 37 | 3 | 36 |
| Average quantile map | MOESM4 | 18 | 15.48 | 1.827 | 41 | 1 | 40 |
| validation isotonic map | MOESM4 | 18 | 14.97 | 1.445 | 38 | 1 | 39 |
| 40 M cap (reference) | MOESM4 | 16 | 12.75 | 1.086 | 28 | 3 | 32 |
| 40 M cap + Average quantile map | MOESM4 | 19 | 16.21 | 1.832 | 41 | 1 | 41 |

The 40 M cap reference was recollected from its own 102 score files (`boards/frag20m/`, Nibi `diag2/calib/frag20m_recollect`). The board files in `score_frag20m` held 46 and 43 experiments. The recollect reproduced the positions in `score_frag20m/board_stats.tsv` (21 and 16).

### 1. The Average quantile map placed miniCANDI first of 26 on MOESM2

- It improved the MOESM2 combined rank on 37 of 51 experiments and worsened it on 10.
- The leaderboard (`verify_leaderboard.tsv`) put miniCANDI at score_mean 0.2800, ahead of Hongyang Li and Yuanfang Guan v1 (0.2982), Lavawizard (0.3023) and the Average itself (0.3093). The rank_stat (the second-best of 10 bootstrap ranks) was 1.
- Mean rank among the 25 entrants, raw to mapped (`board_moesm2.tsv`): gwcorr 18.86 to 13.41, mse 17.08 to 12.96, mse1obs 15.88 to 5.39, mseprom 17.31 to 13.61, msegene 17.02 to 12.71, msevar 15.98 to 12.51. gwspear stayed at 3.69 to 3.63.
- The map keeps the bin order, so gwspear changed by at most 0.0051 (MOESM2) and 0.0041 (MOESM4). The small change comes from ties: distinct miniCANDI values can map to one Average value.
- On the 40 M cap tracks the same map moved the position from 21 to 8. The raw tracks plus the map remain better (1 of 26), because the cap had already lost Spearman.

### 2. The validation isotonic map did not move the MOESM2 position

- The position stayed at 17. The mean combined rank moved from 14.49 to 13.90 (24 experiments better, 22 worse).
- gwcorr rank improved from 18.86 to 17.16 and mse rank from 17.08 to 15.24. gwspear rank fell from 3.69 to 9.73.
- The map transfers poorly, as `../deep/error_anatomy.md` predicted. The blind bulk is crushed to about 10^-3, below most of the validation prediction range, where the isotonic fit is flat. So many distinct blind values map to one value, and the bin order is lost (H3K4me3 median gwspear 0.347 to 0.176; H3K27me3 0.340 to 0.221).
- ATAC-seq has no validation experiment. Its three tracks were left raw; their raw score files were copied in.

### 3. On MOESM4 both maps made the position worse (17 to 18)

I followed the scorer's QN path on each mapped track: peaks called on the mapped track (threshold 2), then QN with Max's per-assay reference.

- QN replaces each value by the reference value at its rank, separately in peaks and in background. A rank-preserving map therefore changes the QN track only through the peak mask.
- The mapped tracks have more bins at or above 2, so the peaks grew. The median peak coverage was 1.74 times the raw track's (Average quantile map; range 0.76 to 28.96) and 1.23 times (validation isotonic map) (`verify_peaks.tsv`). The raw median was 36.4 Mb; the Average-mapped median was 77.2 Mb.
- More background bins then receive peak reference values. MOESM4 mse rank went from 19.82 to 22.31, while gwcorr rank improved from 11.80 to 10.29.
- A calibrated entry for MOESM4 would call its peaks on the uncalibrated track, or skip the map. I did not test that.

### 4. Per assay, MOESM2: raw / Average quantile map / validation isotonic map (medians)

Source: `calib_assay.tsv`.

| assay | n | gwcorr | gwspear | mse |
|---|---|---|---|---|
| ATAC-seq | 3 | 0.583 / 0.564 / 0.583 (raw) | 0.450 / 0.450 / 0.450 | 77.7 / 74.1 / 77.7 |
| DNase-seq | 3 | 0.522 / 0.610 / 0.568 | 0.479 / 0.479 / 0.460 | 211.9 / 138.0 / 206.1 |
| H3K27ac | 7 | 0.473 / 0.473 / 0.438 | 0.383 / 0.385 / 0.383 | 104.1 / 105.6 / 124.8 |
| H3K27me3 | 9 | 0.171 / 0.227 / 0.208 | 0.340 / 0.341 / 0.221 | 0.863 / 0.683 / 0.583 |
| H3K36me3 | 8 | 0.428 / 0.525 / 0.458 | 0.457 / 0.456 / 0.398 | 1.285 / 0.812 / 1.114 |
| H3K4me1 | 7 | 0.270 / 0.386 / 0.353 | 0.406 / 0.405 / 0.268 | 2.540 / 1.416 / 1.425 |
| H3K4me3 | 5 | 0.745 / 0.748 / 0.726 | 0.347 / 0.347 / 0.176 | 667.6 / 752.8 / 739.1 |
| H3K9me3 | 9 | 0.079 / 0.223 / 0.165 | 0.359 / 0.362 / 0.347 | 0.462 / 0.354 / 0.337 |

The Average quantile map raised the broad-mark Pearson the most (H3K9me3 0.079 to 0.223, H3K4me1 0.270 to 0.386, H3K36me3 0.428 to 0.525). It did little on H3K27ac and H3K4me3, where the loss is the under-scaled peaks. On H3K4me3 its mse rose (667.6 to 752.8).

### 5. Per assay, MOESM4 (same layout)

| assay | n | gwcorr | gwspear | mse |
|---|---|---|---|---|
| ATAC-seq | 3 | 0.613 / 0.616 / 0.613 | 0.443 / 0.443 / 0.443 | 20.2 / 21.1 / 20.2 |
| DNase-seq | 3 | 0.685 / 0.686 / 0.685 | 0.575 / 0.575 / 0.600 | 192.4 / 277.6 / 226.7 |
| H3K27ac | 7 | 0.482 / 0.504 / 0.471 | 0.251 / 0.251 / 0.247 | 18.0 / 29.5 / 16.0 |
| H3K27me3 | 9 | 0.209 / 0.235 / 0.213 | 0.205 / 0.206 / 0.168 | 0.536 / 0.878 / 0.573 |
| H3K36me3 | 8 | 0.459 / 0.467 / 0.456 | 0.292 / 0.292 / 0.300 | 0.599 / 0.782 / 0.681 |
| H3K4me1 | 7 | 0.246 / 0.259 / 0.235 | 0.254 / 0.255 / 0.203 | 1.692 / 2.232 / 1.807 |
| H3K4me3 | 5 | 0.823 / 0.834 / 0.788 | 0.177 / 0.177 / 0.158 | 20.1 / 20.9 / 24.8 |
| H3K9me3 | 9 | 0.194 / 0.185 / 0.194 | 0.210 / 0.211 / 0.216 | 0.328 / 0.361 / 0.330 |

## Checks

- **Identity map.** The Average quantile map's code path, with the track's own marginal as the reference, reproduced the raw board's scores exactly on C05M17 and C38M22. The maximum relative difference was 0 over 9 measures, 11 chromosome sets and both boards (Nibi `diag2/calib/identity/scores` against `score_raw/scores`).
- **Plain numpy recompute.** gwcorr and mse of the mapped C05M17 and C38M22 tracks, recomputed with numpy against the board's truth cache, equal the board values to 10 digits (0.3740436849 / 1.061325739; 0.7477042797 / 601.8162587) (`verify_numpy.tsv`).
- **Marginal.** The sorted mapped values differ from the sorted Average values by at most 0.095 (C05M17) and 0.241 (C38M22) (`verify_numpy.tsv`). The difference comes from the tie rule: a tie group takes the Average value at its average rank.
- **Validation load.** The all23 Pearson of each loaded validation pair equals the validation board's gwcorr to 5 digits (C02M22 0.752746 vs 0.7527391; C17M29 0.199022 vs 0.1989565; C47M18 0.818767 vs 0.8187281) (`valfit/calib_valhist_*.out`, Fir `eicx/val/rcp_combo_w2x_unet_s0_raw/board_validation.tsv`).

## Fairness: no blind truth in any fitted step

- **The Average is the challenge's Average, built from training plus validation tracks.** On chr21 the blind Average track equals the per-bin mean of the training plus validation bigWigs of its assay. The median absolute difference was 3e-9 on C05M17 (19 tracks), C38M22 (33) and C12M02 (37), with Pearson 1.00000000. The mean of training tracks alone differs (Pearson 0.964-0.998) (`avg_provenance.tsv`). The Average is team 100 in the scorer's field (`eic_score.TEAMS`). The fairness rule allows training tracks, validation tracks and the challenge's Average.
- **The isotonic maps** used only the validation scored tracks of the same model weights (Fir `/scratch/mforooz/eicx/val/rcp_combo_w2x_unet_s0_raw/raw`) and the validation truth cache (`/scratch/mforooz/eicx/val/score_cache/truth`). The blind run `seed0_blindavg` has tensor-equal weights; only its average-signal input was rebuilt (run_state LOG, 2026-11-28T17:13Z). The validation inputs were training tracks, the blind inputs training plus validation tracks.
- 21 validation experiments fed the maps: 3 per assay for DNase-seq, H3K27ac, H3K27me3, H3K36me3, H3K4me1, H3K4me3 and H3K9me3 (`valfit/valiso_maps_thin.tsv`).

## Limits

- The Average quantile map borrows the Average's marginal, i.e. its distribution of values. Part of the gain is the Average's own information about that marginal. miniCANDI keeps its own bin order.
- The MOESM4 loss comes from the peak step of the QN path, not from the bin order. I did not test peaks called on the unmapped track.
- The isotonic map is fitted on bin means of 6,000 log-spaced prediction bins (1e-7 to 5,000), not on each bin. Its knots were thinned to block endpoints; the thinned map is identical (maximum difference 0 on 200,000 test points).

## Files

Beside this file:
- `calib_apply.py` maps one track and runs the scorer's steps (MOESM2 score, peaks, QN, MOESM4 score). `calib_valfit.py` builds the validation histograms (Fir) and pools the isotonic maps. `avg_provenance.py` checks the Average. `calib_verify.py` computes the leaderboard, the numpy recompute and the peak counts. `sub_calib.sh` submits all of them. `calib_report.py` builds `calib_summary.tsv` and `calib_assay.tsv`.
- `boards/<scoring>/` holds copies of `board_moesm2.tsv`, `board_moesm4.tsv`, `board_stats.tsv` and `nmse.tsv` for raw, avgq (Average quantile map), valiso (validation isotonic map), frag20m (40 M cap) and avgq_frag20m.
- `valfit/` holds the isotonic maps and the Fir histogram logs. `verify_*.tsv` and `avg_provenance.tsv` hold the checks. In `verify_leaderboard.tsv` the validation isotonic map's MOESM4 rows were computed before the C06M18 rerun (50 of 51 experiments); `boards/valiso/board_stats.tsv` has the final 51-experiment position (18).

Nibi folders: `/scratch/mforooz/eicx_blind/score_calib_avgq`, `score_calib_valiso`, `score_calib_avgq_frag20m` (covariates, raw/, peaks/, qn/, scores/, JOBS.txt, logs). Work files: `/scratch/mforooz/eicx_blind/diag2/calib` on Nibi and Fir. Code root for scoring: `/scratch/mforooz/eicx_blind/entry_atac/code` (score_entry.py md5 equal to this worktree's).

## Cost

Nibi: 158 jobs named calib_*, 2 CPUs each, 106.5 CPU-hours (sacct, the sum of CPUTimeRAW since 2026-12-02 00:00). 153 completed. Three failed at once: the three ATAC-seq tracks of the Average quantile map, because their raw tracks are in `score_atac/raw`; they were rerun from there. Two hit the time limit: the first 40 M cap recollect (1 h) and the C06M18 isotonic job on node c503 (3 h); both were rerun (`boards/valiso/JOBS.txt`). The 40 M cap arm (45 jobs) was beyond the approved ~51 jobs per arm; I judged it cheap. Fir: 3 histogram jobs, 6 CPUs and 24 GB each.

## Decisions (2026-12-02)

1. The isotonic fit uses pooled bin means on log-spaced prediction bins (options: exact isotonic on about 360 M pairs per assay, or binned). Reason: memory and speed; binning keeps 4,663-5,530 knots per assay.
2. Ties take the average rank in the quantile map (options: average rank, or random tie-breaking). Reason: it is the scorer's own rank rule (`eic_score.rank_average`), and it keeps the map deterministic.
3. The 40 M cap arm ran with the Average quantile map only (options: both arms, one arm, none). Reason: the brief asked for the Average arm there, if cheap.
4. The MOESM4 score follows the scorer's QN path unchanged on the mapped track (options: that, or peaks from the unmapped track). Reason: the brief asked for the scorer's path; the alternative is a new entry rule.
