# Blind boards, 49 of 51 EIC blind experiments (2026-12-01)

The final miniCANDI blind predictions (D24 inputs: training plus validation tracks of each cell) were scored on the blind board set. That set has two boards. MOESM2 scores the raw -log10 p track against the original 2019 truth; it is the headline board. MOESM4 scores the quantile-normalized track against the qnorm truth. Each board places the entry among the 25 published entrants. Predictions: Nibi `/scratch/mforooz/eicx_blind/tv_blindavg`. Scores: Nibi `/scratch/mforooz/eicx_blind/score_raw` and `/scratch/mforooz/eicx_blind/score_depthcap20m`. The board files here were copied from those folders.

| Scoring | Board | Position of 26 (all 51 experiments) | Position of 26 (49 scored experiments only) | Mean combined rank (of 26) | Median nMSE | nMSE above 1 | Combined rank 3 or better | Combined rank 10 or worse |
|---|---|---|---|---|---|---|---|---|
| Raw counts through the p-value pipeline | MOESM2 (headline) | 17 | 17 | 14.75 | 1.034 | 26 of 49 | 5 | 38 |
| Raw counts through the p-value pipeline | MOESM4 | 18 | 17 | 14.05 | 1.319 | 36 of 49 | 3 | 36 |
| 20 M ChIP depth cap (the validation primary) | MOESM2 (headline) | 21 | 21 | 20.00 | 0.981 | 19 of 49 | 0 | 47 |
| 20 M ChIP depth cap (the validation primary) | MOESM4 | 16 | 16 | 13.95 | 1.022 | 26 of 49 | 3 | 31 |

Sources: position, median nMSE and nMSE above 1 from `<scoring>/board_stats.tsv`; mean combined rank and the rank counts are the mean and counts of the 49 `combined_rank` rows of `<scoring>/board_<board>.tsv`.

Before the 3 ATAC-seq targets were added (46 scored, commit 9532844c), the positions were the same except capped MOESM4, which was 17 (all 51) and 16 (scored only). The means were 14.86, 14.20, 20.45 and 14.09.

ATAC-seq targets, raw scoring (`raw/board_<board>.tsv`, `raw/nmse.tsv`; capped = raw):

| Target | MOESM2 combined rank (of 26) | MOESM2 nMSE | MOESM4 combined rank (of 26) | MOESM4 nMSE |
|---|---|---|---|---|
| C12M01 | 17 (17-17) | 0.859 | 17 (16-19) | 0.718 |
| C31M01 | 11.7 (9-12) | 0.754 | 13 (10-14) | 0.882 |
| C38M01 | 10.3 (10-13) | 0.735 | 5.3 (4-11) | 0.701 |

- Position is the organizers' leaderboard rule (`eic_score.global_ranks`: per experiment and bootstrap the combined rank r becomes min(0.5, r / 27), summed; rank_stat is the second-best of ten bootstrap ranks). In the first position column, an experiment the entry lacks counts 0.5, the worst. The second column ranks all 26 teams on the 46 scored experiments only. Code: `board_stats.py`.
- Combined rank is the organizers' rank of the entry added alone to the published field on one experiment, the mean over bootstraps 0-9 (`score_entry.py collect`).
- nMSE is mse(all23) divided by the variance of the board's truth (MOESM4: the qnorm truth).
- Against the raw scoring, the depth cap changed the MOESM2 combined rank as follows: 10 experiments better, 31 worse, 8 equal (the 3 DNase-seq and 3 ATAC-seq among them), mean change +5.25 over the 49. On MOESM4: 19 better, 23 worse, 7 equal, mean change -0.10. On validation, the cap had improved the mean combined rank by 1.09 (`../val_boards_final45/BOARDS.md`).
- The cap factor 20 M / depth_reads was 0.067 to 0.151 on the 43 blind ChIP-seq targets (`depthcap20m/cap.tsv`). Every blind ChIP-seq base row is paired-end with depth_reads = 2 x depth_fragments (blind tables). The rule was fitted on training ChIP-seq rows, of which 185 of 198 pooled base rows are single-end.
- The three DNase-seq targets are not capped (DEPTH_RULE.md: DNase-seq gets no cap). Their raw scores were copied into the capped folder, as `cap_cycle.sh` did on validation. The three ATAC-seq targets are not capped either; their raw scores were copied the same way.

## Covariates

`cov_blind.tsv` was built by `blind_cov.py`. It runs `score_entry.py val-cov` unchanged on the blind tables (`/project/def-maxwl/mforooz/ONION/tables/eic_v1_2_blind/measurements.tsv`) and the blind fragment-length table (`/project/def-maxwl/mforooz/ONION/eicx_blind/fraglen_blind_eic_v1_2_blind.tsv`). Each row is the pooled uniform base measurement. All 43 ChIP-seq frag_len values came from the fragment-length table (estimate_kind signal_provenance). The control is the control measurement's store counts.h5.

val-cov leaves frag_len empty for DNase-seq, because the validation board skips QN. The MOESM4 step needs it as the peak minimum length, so the first run of the three DNase-seq targets failed at QN. `blind_cov.py` now sets frag_len = 150 for DNase-seq rows. That is the DNase-seq route's fixed d (`--extsize 150`) and the value the 3-track blind entry used for C12M02. The three targets were then rescored. No file in `tools/eic_entry` was changed.

## ATAC-seq targets (added 2026-12-01, D28)

C12M01, C31M01 and C38M01 were first left out, because `score_entry.py` had no ATAC-seq route (`cov_blind.tsv.missing.tsv`). The route was then added and tested on observed counts (`../atac_route/ATAC_ROUTE.md`: ENCODE atac-seq-pipeline v2.2.3 MACS2 rule; training ATAC-seq nMSE 0.10 to 0.33). Their covariates (`cov_blind_atac.tsv`) came from `blind_cov.py` with the new `val-cov` (frag_len = 150, the route's d). The 46 rows of `cov_blind.tsv` came out identical. They were scored with `run_entry.sh submit` into Nibi `/scratch/mforooz/eicx_blind/score_atac` (jobs 29257896-29257898). The score files were copied into `score_raw` and `score_depthcap20m`, and both folders were recollected with `board_stats.py` rerun (jobs 29259424, 29259425).

## Targets left out (2 of 51)

| Target | Reason | Source |
|---|---|---|
| C19M22, C19M29 | Prediction not finished at the first scoring; cell 19 resume job 29236714 was still running | Nibi `tv_blindavg/counts`: sizes below 485110096 bytes when the covariates were built (2026-12-01) |

Job 29236714 has since COMPLETED (sacct, 2026-12-01). Both counts files now have the finished size, and both signal files exist. They were not scored here; that is left to the PI.

## Cost

ATAC-seq route and scoring: 8 Nibi jobs named eicx_entry_*, 2 CPUs each, 2.06 CPU-hours (`sacct_atac.tsv`, the sum of CPUTimeRAW): the observed-count test, the identity check, 3 scoring jobs (10 to 18 min wall, at most 23.3 GB), the collect, and 2 recollects.

First run: 101 Nibi jobs named eicx_entry_*, 2 CPUs each, 73.00 CPU-hours (`sacct.tsv`, the sum of CPUTimeRAW). A completed scoring job took 11 to 80 min (wall) and at most 23.5 GB. Four jobs failed: the first cap-build test (a wrapper error) and the first run of the three DNase-seq targets.

Files: `<scoring>/SUMMARY.md`, `board_moesm2.tsv`, `board_moesm4.tsv`, `board_stats.tsv`, `nmse.tsv`, `JOBS.txt` for each scoring (`raw`, `depthcap20m`), and `depthcap20m/cap.tsv`.
