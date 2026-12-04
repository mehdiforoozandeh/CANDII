# Self-consistent conversion, step 1: the blind board with the prediction's own library size (t390, issue 72)

Date 2026-12-02. CPU only. Nibi output: `/scratch/mforooz/eicx_blind/score_selfdepth` (build inputs in `/scratch/mforooz/eicx_blind/score_selfdepth_build`). Predictions: `/scratch/mforooz/eicx_blind/tv_blindavg` (miniCANDI raw predicted mean, no cap). Nothing is committed.

## Results

| board | arm | position of 26 | mean combined rank (n) | median nMSE |
|---|---|---|---|---|
| MOESM2 | raw (`score_raw`) | 17 | 14.49 (51) | 1.034 |
| MOESM2 | 40 M-read cap (`score_frag20m`) | 21 | 17.81 (46) | 0.975 |
| MOESM2 | **self depth** | **15** | **12.79 (51)** | **1.074** |
| MOESM4 | raw | 17 | 13.78 (51) | 1.319 |
| MOESM4 | 40 M-read cap | 16 | 12.57 (43) | 1.086 |
| MOESM4 | **self depth** | **18** | **14.44 (51)** | **1.799** |

Sources: positions and median nMSE from `board_stats.tsv` (self depth), `compare/raw_board_stats.tsv`, `compare/frag20m_board_stats.tsv`; mean combined rank from `combined_rank.txt` (script `combined_rank.py`, over the `combined_rank` rows of each board TSV).

- MOESM2: self depth moved the entry from 17 to 15 of 26. Its per-experiment combined rank was better than raw on 31 of 51 experiments, equal on 10, worse on 10 (`combined_rank.txt`).
- MOESM4: self depth moved the entry from 17 to 18. It was better than raw on 16, equal on 11, worse on 24.
- The `score_frag20m` board TSVs are partial. `board_moesm2.tsv` lacks C12M01, C19M22, C19M29, C31M01, C38M01 (46 rows); `board_moesm4.tsv` also lacks C40M16, C40M17, C40M18 (43 rows). Its collect ran before those scores were copied in. Its position (from `scores/`, 51 of 51) is complete; its mean combined rank is not. On the 46 (MOESM2) / 43 (MOESM4) common experiments the means are raw 14.86 / 13.69, 40 M cap 17.81 / 12.57, self depth 12.96 / 14.23 (`combined_rank.txt`).

### Per-assay medians (all23), 51 of 51 experiments per arm

From `scores_medians.tsv` (script `scores_medians.py`, reads each arm's `scores/<board>_<exp>.tsv` all23 row, so the partial frag20m board TSV does not affect it). Assay codes: M01 ATAC-seq, M02 DNase-seq, M16 H3K4me3, M17 H3K27me3, M18 H3K36me3, M20 H3K4me1, M22 H3K27ac, M29 H3K9me3.

MOESM2 (raw -log10 p vs the 2019 truth), each cell raw / 40 M cap / self depth:

| assay (n) | gwcorr | gwspear | mse |
|---|---|---|---|
| M01 (3) | 0.583 / 0.583 / 0.581 | 0.450 / 0.450 / 0.490 | 77.69 / 77.69 / 77.56 |
| M02 (3) | 0.522 / 0.522 / 0.521 | 0.479 / 0.479 / 0.514 | 211.9 / 211.9 / 212.0 |
| M16 (7) | 0.473 / 0.465 / 0.476 | 0.383 / 0.330 / 0.388 | 104.1 / 126.4 / 96.02 |
| M17 (9) | 0.171 / 0.214 / 0.214 | 0.340 / 0.280 / 0.333 | 0.863 / 0.562 / 1.165 |
| M18 (8) | 0.428 / 0.502 / 0.496 | 0.457 / 0.384 / 0.480 | 1.285 / 0.963 / 1.988 |
| M20 (7) | 0.270 / 0.346 / 0.338 | 0.406 / 0.333 / 0.417 | 2.540 / 1.590 / 6.704 |
| M22 (5) | 0.745 / 0.742 / 0.748 | 0.347 / 0.290 / 0.339 | 667.6 / 940.5 / 609.5 |
| M29 (9) | 0.079 / 0.182 / 0.167 | 0.359 / 0.278 / 0.371 | 0.462 / 0.393 / 0.499 |
| all (51) | 0.345 / 0.365 / 0.418 | 0.380 / 0.309 / 0.389 | 1.703 / 1.590 / 3.715 |

MOESM4 (quantile-normalized), same order:

| assay (n) | gwcorr | gwspear | mse |
|---|---|---|---|
| M01 (3) | 0.613 / 0.613 / 0.614 | 0.443 / 0.443 / 0.475 | 20.22 / 20.22 / 20.32 |
| M02 (3) | 0.685 / 0.685 / 0.687 | 0.575 / 0.575 / 0.599 | 192.4 / 192.4 / 218.1 |
| M16 (7) | 0.482 / 0.474 / 0.512 | 0.251 / 0.242 / 0.248 | 18.01 / 14.05 / 28.14 |
| M17 (9) | 0.209 / 0.186 / 0.235 | 0.205 / 0.202 / 0.193 | 0.536 / 0.468 / 0.661 |
| M18 (8) | 0.459 / 0.449 / 0.474 | 0.292 / 0.288 / 0.309 | 0.599 / 0.396 / 1.114 |
| M20 (7) | 0.246 / 0.240 / 0.276 | 0.254 / 0.238 / 0.260 | 1.692 / 1.045 / 2.840 |
| M22 (5) | 0.823 / 0.787 / 0.825 | 0.177 / 0.176 / 0.180 | 20.08 / 18.80 / 29.11 |
| M29 (9) | 0.194 / 0.170 / 0.177 | 0.210 / 0.190 / 0.207 | 0.328 / 0.334 / 0.364 |
| all (51) | 0.351 / 0.342 / 0.390 | 0.234 / 0.229 / 0.234 | 0.824 / 0.557 / 1.418 |

In short: self depth kept the raw board's Spearman (MOESM2 0.389 vs 0.380) and reached the 40 M cap's Pearson on the broad marks (M17, M18, M20, M29), so it combined the two arms' strengths on gwcorr and gwspear. It doubled the median mse on the broad marks (MOESM2 M20 2.54 -> 6.70; M18 1.29 -> 1.99). On H3K4me3 and H3K27ac it lowered mse (M22 667.6 -> 609.5). MOESM4 lost a place because its mse rose on every ChIP-seq assay.

### The new depth

Median ratio predicted / original `depth_reads`: **0.592** over 51 rows (range 0.496-0.914); ChIP-seq 0.585 (45 rows, 0.496-0.833), DNase-seq 0.648 (3 rows, 0.512-0.732), ATAC-seq 0.848 (3 rows, 0.604-0.914). ChIP-seq median treatment/control depth ratio fell from 1.927 to 1.039. Source: `libsize.tsv`.

## Method

1. Predicted library size per row = sum of `mu` over all 23 chromosomes in `counts/<T>.h5` (chr1-22, chrX) / kappa, with kappa = (read_length + 25) / 25. This is 5.00 for 100 bp (48 rows) and 4.04 for 76 bp (DNase-seq). The rule comes from the code: the store overlap rule adds 1 to bins `start//25 .. end//25` inclusive (`tools/t112/records.py` `COUNT_RULE`, `tools/t112/bin25.py::counts_from_tagalign`), so a line of length rl touches rl/25 + 1 bins on average; the conversion uses the same divisor (`tools/onion_eval/signal_from_counts.py`, `SPAN_EXTRA = BIN`, `pileup_from_counts`). The observed target's counts were not used for the new depth.
2. Check of the rule (second method, diagnostic only): observed store counts / kappa / original `depth_reads` was 0.999-1.007 on the 45 ChIP-seq rows, so kappa and `depth_reads` agree there. On DNase-seq it was 0.834-0.924 and on ATAC-seq 0.834-0.892 (`libsize.tsv`, column `obs_lines_by_rule_over_depth_reads`). So on those 6 rows `depth_reads` holds 8-17 % more lines than the counts on the 23 chromosomes carry (e.g. off-grid or chrY/chrM lines, or BAM reads for DNase-seq). The same rule was applied there, as the brief asked; a counts-based depth for those rows would be 8-17 % lower in the original arm.
3. Covariates: `covariates.tsv` is `score_raw/covariates.tsv` with `depth_reads` replaced and the original kept in a new column `depth_reads_orig`. No other field changed (checked column by column against `compare/raw_covariates.tsv`). `covariates_diff.tsv` lists both depths per row. Built by `selfdepth_cov.py` (job `selfdepth_cov.sh`, Nibi 29286459).
4. Scoring: the same scorer and options as `score_raw` (plug-in mode, box_d pileup, DNase-seq `macs2_no_control`). ChIP-seq and DNase-seq (48 rows): `ENTRY_ROOT=/scratch/mforooz/eicx_blind/entry bash entry/code/tools/eic_entry/run_entry.sh submit ...`. ATAC-seq (3 rows): the same command with `ENTRY_ROOT=/scratch/mforooz/eicx_blind/entry_atac`, because `entry/code` has no ATAC route; `entry_atac/code/tools/eic_entry/score_entry.py` differs from `entry/code`'s only by the ATAC route, and it has the same md5 as the worktree's `tools/eic_entry/score_entry.py` (71931fea). `signal_from_counts.py` is identical in both roots (598ce7f4). So ATAC-seq was rescored at the new depth; it was not reused from `score_raw`.
5. 12 of 51 first-pass jobs hit the 2 h limit under node load (C05M29, C06M16, C06M17, C06M18, C19M20, C28M22, C28M29, C31M02, C31M16, C39M29, C40M16, C40M17). I resubmitted only those 12 with `--time=7:00:00` and `score_entry.py run`; all completed in 13-31 min. A final `run_entry.sh collect` (29294191) and `board_stats.py` (29294192) followed. All job ids are in `JOBS.txt`.

## Files

`board_moesm2.tsv`, `board_moesm4.tsv`, `board_stats.tsv`, `nmse.tsv`, `SUMMARY.md`, `JOBS.txt`, `covariates.tsv`, `covariates_diff.tsv`, `libsize.tsv` (copies from Nibi `score_selfdepth/` and `score_selfdepth_build/`). Comparison inputs in `compare/` (`raw_*` and `frag20m_*` boards and board stats from `score_raw` and `score_frag20m`, `raw_covariates.tsv`). Scripts: `selfdepth_cov.py`, `selfdepth_cov.sh`, `scores_medians.py`, `compare_boards.py`, `combined_rank.py`. Outputs: `scores_medians.tsv`, `compare_boards.tsv` (board-TSV medians; frag20m columns there are partial, use `scores_medians.tsv`), `combined_rank.txt`.
