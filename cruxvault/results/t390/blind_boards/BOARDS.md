# Blind boards, 51 of 51 EIC blind experiments (2026-12-01)

The final miniCANDI blind predictions (D24 inputs: training plus validation tracks of each cell) were scored on the blind board set. That set has two boards. MOESM2 scores the raw -log10 p track against the original 2019 truth; it is the headline board. MOESM4 scores the quantile-normalized track against the qnorm truth. Each board places the entry among the 25 published entrants. Predictions: Nibi `/scratch/mforooz/eicx_blind/tv_blindavg`. Scores: Nibi `/scratch/mforooz/eicx_blind/score_raw` and `/scratch/mforooz/eicx_blind/score_depthcap20m`. The board files here were copied from those folders.

| Scoring | Board | Position of 26 (all 51 experiments) | Mean combined rank (of 26) | Median nMSE | nMSE above 1 | Combined rank 3 or better | Combined rank 10 or worse |
|---|---|---|---|---|---|---|---|
| Raw counts through the p-value pipeline | MOESM2 (headline) | 17 | 14.49 | 1.034 | 27 of 51 | 6 | 39 |
| Raw counts through the p-value pipeline | MOESM4 | 17 | 13.78 | 1.319 | 37 of 51 | 3 | 36 |
| 20 M ChIP depth cap (the validation primary) | MOESM2 (headline) | 21 | 20.15 | 0.981 | 20 of 51 | 0 | 49 |
| 20 M ChIP depth cap (the validation primary) | MOESM4 | 16 | 13.88 | 1.022 | 27 of 51 | 3 | 32 |

Sources: position, median nMSE and nMSE above 1 from `<scoring>/board_stats.tsv`; mean combined rank and the rank counts are the mean and counts of the 51 `combined_rank` rows of `<scoring>/board_<board>.tsv`. All 51 experiments are scored, so the all-published and scored-only positions are the same.

History. At 49 of 51 (commit b7d331ea; C19M22 and C19M29 absent, each counted 0.5), the positions on all 51 experiments were 17, 18, 21 and 16, and on the 49 scored experiments only they were 17, 17, 21 and 16. The means were 14.75, 14.05, 20.00 and 13.95. At 46 of 51 (commit 9532844c), the positions were the same as at 49 except capped MOESM4, which was 17 (all 51) and 16 (scored only). The means were 14.86, 14.20, 20.45 and 14.09.

C19M22 and C19M29 (added last; `<scoring>/board_<board>.tsv`, `<scoring>/nmse.tsv`):

| Target | Scoring | MOESM2 combined rank (of 26) | MOESM2 nMSE | MOESM4 combined rank (of 26) | MOESM4 nMSE |
|---|---|---|---|---|---|
| C19M22 | raw | 1 (1-1) | 0.451 | 6.1 (6-7) | 0.431 |
| C19M22 | 20 M cap | 25 (25-25) | 0.936 | 4 (4-4) | 0.343 |
| C19M29 | raw | 15.5 (14-22) | 1.933 | 8.5 (8-9) | 1.717 |
| C19M29 | 20 M cap | 23 (23-23) | 1.201 | 20.3 (19-21) | 1.791 |

ATAC-seq targets, raw scoring (`raw/board_<board>.tsv`, `raw/nmse.tsv`; capped = raw):

| Target | MOESM2 combined rank (of 26) | MOESM2 nMSE | MOESM4 combined rank (of 26) | MOESM4 nMSE |
|---|---|---|---|---|
| C12M01 | 17 (17-17) | 0.859 | 17 (16-19) | 0.718 |
| C31M01 | 11.7 (9-12) | 0.754 | 13 (10-14) | 0.882 |
| C38M01 | 10.3 (10-13) | 0.735 | 5.3 (4-11) | 0.701 |

- Position is the organizers' leaderboard rule (`eic_score.global_ranks`: per experiment and bootstrap the combined rank r becomes min(0.5, r / 27), summed; rank_stat is the second-best of ten bootstrap ranks). `board_stats.py` also writes a scored-only position; with 51 of 51 scored it equals the all-published one.
- Combined rank is the organizers' rank of the entry added alone to the published field on one experiment, the mean over bootstraps 0-9 (`score_entry.py collect`).
- nMSE is mse(all23) divided by the variance of the board's truth (MOESM4: the qnorm truth).
- Against the raw scoring, the depth cap changed the MOESM2 combined rank as follows: 10 experiments better, 33 worse, 8 equal (the 3 DNase-seq and 3 ATAC-seq among them), mean change +5.66 over the 51. On MOESM4: 20 better, 24 worse, 7 equal, mean change +0.10. On validation, the cap had improved the mean combined rank by 1.09 (`../val_boards_final45/BOARDS.md`).
- The cap factor 20 M / depth_reads was 0.067 to 0.151 on the 45 blind ChIP-seq targets (`depthcap20m/cap.tsv`). Every blind ChIP-seq base row is paired-end with depth_reads = 2 x depth_fragments (blind tables). The rule was fitted on training ChIP-seq rows, of which 185 of 198 pooled base rows are single-end.
- The three DNase-seq targets are not capped (DEPTH_RULE.md: DNase-seq gets no cap). Their raw scores were copied into the capped folder, as `cap_cycle.sh` did on validation. The three ATAC-seq targets are not capped either; their raw scores were copied the same way.

## Covariates

`cov_blind.tsv` was built by `blind_cov.py`. It runs `score_entry.py val-cov` unchanged on the blind tables (`/project/def-maxwl/mforooz/ONION/tables/eic_v1_2_blind/measurements.tsv`) and the blind fragment-length table (`/project/def-maxwl/mforooz/ONION/eicx_blind/fraglen_blind_eic_v1_2_blind.tsv`). Each row is the pooled uniform base measurement. All 43 ChIP-seq frag_len values came from the fragment-length table (estimate_kind signal_provenance). The control is the control measurement's store counts.h5.

val-cov leaves frag_len empty for DNase-seq, because the validation board skips QN. The MOESM4 step needs it as the peak minimum length, so the first run of the three DNase-seq targets failed at QN. `blind_cov.py` now sets frag_len = 150 for DNase-seq rows. That is the DNase-seq route's fixed d (`--extsize 150`) and the value the 3-track blind entry used for C12M02. The three targets were then rescored. No file in `tools/eic_entry` was changed.

## ATAC-seq targets (added 2026-12-01, D28)

C12M01, C31M01 and C38M01 were first left out, because `score_entry.py` had no ATAC-seq route (`cov_blind.tsv.missing.tsv`). The route was then added and tested on observed counts (`../atac_route/ATAC_ROUTE.md`: ENCODE atac-seq-pipeline v2.2.3 MACS2 rule; training ATAC-seq nMSE 0.10 to 0.33). Their covariates (`cov_blind_atac.tsv`) came from `blind_cov.py` with the new `val-cov` (frag_len = 150, the route's d). The 46 rows of `cov_blind.tsv` came out identical. They were scored with `run_entry.sh submit` into Nibi `/scratch/mforooz/eicx_blind/score_atac` (jobs 29257896-29257898). The score files were copied into `score_raw` and `score_depthcap20m`, and both folders were recollected with `board_stats.py` rerun (jobs 29259424, 29259425).

## C19M22 and C19M29 (added 2026-12-01)

Both were left out of the first scoring, because the cell 19 resume job 29236714 was still running. That job COMPLETED (sacct). Both counts files then had the finished size (485110096 bytes), and both signal files existed. Their covariate rows came from a `blind_cov.py` build with the current deploy (`/scratch/mforooz/eicx_blind/entry_atac/code`), made after the prediction finished. That build listed no missing target, and its other 49 rows were identical to the scored covariates. Both are ChIP-seq. The cap factors were 0.0856 (C19M22, depth_reads 233519054) and 0.0956 (C19M29, depth_reads 209213348). `depth_cap.py` built the capped counts into `depthcap/c19` (job 29260968). They were then moved into `depthcap/all/counts`, and their rows were appended to `depthcap/all/cap.tsv` and `cov.tsv`. Each scoring ran `run_entry.sh submit` with only the two tracks into its own folder (raw: jobs 29260969, 29260970, collect 29260971; capped: 29261413, 29261414, collect 29261415). `board_stats.py` followed the collect (29260993, 29261416).

## Cost

C19M22 and C19M29: 9 Nibi jobs named eicx_entry_*, 2 CPUs each, 2.66 CPU-hours (`sacct_c19.tsv`, the sum of CPUTimeRAW, 9568 s): the cap build, 4 scoring jobs (12 to 21 min wall, at most 23.5 GB), 2 collects and 2 board_stats jobs. All completed.

ATAC-seq route and scoring: 8 Nibi jobs named eicx_entry_*, 2 CPUs each, 2.06 CPU-hours (`sacct_atac.tsv`, the sum of CPUTimeRAW): the observed-count test, the identity check, 3 scoring jobs (10 to 18 min wall, at most 23.3 GB), the collect, and 2 recollects.

First run: 101 Nibi jobs named eicx_entry_*, 2 CPUs each, 73.00 CPU-hours (`sacct.tsv`, the sum of CPUTimeRAW). A completed scoring job took 11 to 80 min (wall) and at most 23.5 GB. Four jobs failed: the first cap-build test (a wrapper error) and the first run of the three DNase-seq targets.

Files: `<scoring>/SUMMARY.md`, `board_moesm2.tsv`, `board_moesm4.tsv`, `board_stats.tsv`, `nmse.tsv`, `JOBS.txt` for each scoring (`raw`, `depthcap20m`), `depthcap20m/cap.tsv`, and `sacct.tsv`, `sacct_atac.tsv`, `sacct_c19.tsv`.
