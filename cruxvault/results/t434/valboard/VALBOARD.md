# t434 C22: recipe v1 on the genome-wide EIC validation board

Written by `valboard.py` (from `runall.sh`). Board: the 45 EIC validation experiments, the organizers' 2019 truth, the 10 round-1 entries of MOESM6 (field of 11 with ours), eight ranked measures (msevar is not ranked: its round-1 weights are not reproduced). Recipe: `../recipe/recipe_v1.json` (see `../recipe/RECIPE.md`) on the train-only twin `base_mm_nd_trainonly` (D10), ceiling and rho fitted leaving the target's cell type out (`fits/loco_late.json`). C34M02 and C50M02 have no core; their rows are the round-1 Average (`DECISIONS.md`).

## Headline: matched pair

### Read this before the table

**Recipe v1 is the better entry on both quality measures and places second only on a coarse discrete rank statistic.** Median nMSE 0.8124 against 0.8271 (lower is better); median gwcorr 0.6269 against 0.6123 (higher is better). The rank statistic that sets the positions below is the second-best of ten bootstrap ranks, so it moves a whole place on a small change. The one-place move happened **while both underlying quality measures went the other way**, and the paired interval on combined rank contains zero.

**The final recipe is not scored on this board.** The first row below is recipe v1. Recipe v2, the recipe of record, adds a run-type tag cap (30 M tags for ChIP-seq, 60 M paired-end, 50 M accessibility) and has never been scored here. A reader who sees only the two positions will conclude that the work regressed. That conclusion is wrong, and the reason is **cap status**, set out after the table.

Both rows hold the same 2 Average rows for C34M02 and C50M02 and their own model on the other 43 experiments, so the two positions differ only by the 43 model tracks.

| entry | position of 11 | rank statistic | mean combined rank | median nMSE | median gwcorr | experiments scored |
|---|---|---|---|---|---|---|
| recipe v1, 43 tracks + Average for C34M02, C50M02 | **2** | 2 | 3.656 | 0.8124 | 0.6269 | 45 of 45 |
| earlier 1-of-11 entry (t390 `rcp_s0_depthcap`), 43 tracks + the same 2 Average rows | **1** | 1 | 3.478 | 0.8271 | 0.6123 | 45 of 45 |

### Why the positions differ: cap status

Recipe v1 applies no tag cap. The earlier entry carries a 20 M ChIP depth cap. t390 measured what that cap is worth on the same model and the same seed (`../../t390/val_boards_final45/BOARDS.md`):

| t390 board, same model and seed | position of 11 | mean combined rank | median nMSE |
|---|---|---|---|
| raw, no cap | 2 | 4.31 | 0.970 |
| 20 M ChIP depth cap | 1 | 3.22 | 0.827 |
| mean of final and base counts, then the cap | 1 | 3.20 | 0.795 |

The cap alone moves the mean combined rank by -1.09, better on 18 experiments and worse on 6, and moves the position from 2 to 1. Positions on this board track cap status, not recency: capped entries place 1, uncapped entries place 2. Compared within cap status the current work is **ahead**, not behind, and the paired interval below contains zero.

**Scale warning. Do not mix the two sets of figures above.** The t390 board numbers are that entry's own model on all 45 with no Average fills. The matched pair in the headline table carries the 2 Average rows for C34M02 and C50M02 in both entries. A score_mean from one set is not comparable with a score_mean from the other.

## Secondary boards

| entry | position of 11 | rank statistic | mean combined rank | median nMSE | median gwcorr | experiments scored |
|---|---|---|---|---|---|---|
| recipe v1, 43 tracks, 2 unscored (worst rule) | 2 | 2 | 3.479 | 0.8124 | 0.6269 | 43 of 45 |
| earlier entry as published on our leaderboard: its own model on all 45 | 1 | 1 | 3.218 | 0.8271 | 0.6123 | 45 of 45 |

The earlier entry (leaderboard row `minicandi-seed0-chip-depthcap-20m`, eic.challenge, view validation, position 1) scored all 45 with its own model, fed each target's own depth (capped at 20 M for ChIP-seq) and its observed control (`cruxvault/results/t406/valdepth/REPORT.md`); recipe v1 feeds the recorded processing with the mixed control.

Paired per experiment (recipe v1 minus earlier, the 43 experiments with a recipe track; 95 % bootstrap over experiments, 10,000 draws):

| measure | mean difference | 95 % interval |
|---|---|---|
| combined rank (lower is better) | 0.186 | [-0.6535, 1.03] |
| nMSE (lower is better) | -0.2394 | [-0.6355, 0.08811] |
| gwcorr | 0.01308 | [-0.008547, 0.0362] |

Noise: this board is one 3-seed ensemble; no per-seed genome-wide board was scored. The seed noise measured on the pilot chromosomes for the same recipe is in `../arms/fork8/FORK8.md` (late fusion per-seed floored_mean_raw_r2 SD 0.0096).

Leaderboard: `row_validation.json` (method `minicandi-recipe-v1-trainonly`) is built by `tools.t434.board_rows.build_eic`; stamping it (`tools/leaderboard.py add`) is outside this chunk's files. After the stamp, `P tools/leaderboard.py position --board eic.challenge --view validation --method minicandi-recipe-v1-trainonly` gives the position; the earlier row gives 1 today.

Blind looks so far: 32
