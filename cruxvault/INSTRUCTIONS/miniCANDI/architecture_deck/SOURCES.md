# Sources of every number in the deck

The build script `build_deck.py` reads each number from a file and writes it into the page. No number is typed into a slide.
`index.html` holds a manifest with the sha256 of each file that the build read.

Three kinds of source exist.

1. `arch.json`. The script `arch_probe.py` wrote it. The script builds the model from the run configuration on the laptop, counts the parameters, runs one forward pass on a random batch, and reads the constants from the code.
2. `sources/`. The script `snapshot.py` wrote it. `sources/SNAPSHOT.json` gives the branch, the path and the commit of each copy.
3. Report files of this branch under `cruxvault/results/t434/`.

A number that a report states only in prose is tied to an exact quote in `build_deck.py` (function `Q`). The build fails when the quote is gone.

Branch names: "this branch" is `exp/t434-final-recipe`. "Blend lead" is `origin/exp/t434-lead-xcell-blendfix`. "Diagnosis lead" is `origin/exp/t434-lead-xcell-diagnosis`.

| Slide | Number | File (branch) | Line, key or column |
|---|---|---|---|
| 1, 6, 13 | 993,615 parameters; parameters per block | `arch.json` (this branch; from `tools/minicandi/rungs/unet.py`, `tools/minicandi/mm_head.py`) | `params_total`, `blocks`; the same total is in `tests/test_t392_model.py` line 77 |
| 2 | 3 seeds, model share 0.25, 45 experiments, 11 entries, 51 blind experiments, 256 regions | see slides 14, 17, 19, 21, 22, 23 | |
| 3, 4 | window 1,024 bins, 25 bp, 25.6 kb, 36 tracks, 35 assays, 11 covariate columns (5 numeric, 6 categorical), tensor shapes, 25% hidden bins | `arch.json` (from `tools/minicandi/contract.py`, `tools/minicandi/covariates.py`, `tools/minicandi/dataset.py`) | `const`, `in_shapes` |
| 5 | mask probability 0.2 to 0.8, same-view probability 0.5, 25% hidden bins | `arch.json` (from `tools/minicandi/dataset.py` DEFAULTS) | `const.mask_prob_range`, `same_view_prob`, `bin_mask_frac` |
| 7, 9 to 12 | every tensor shape, kernel, width, group count, head count | `arch.json` (forward hooks; `tools/minicandi/components.py`; `tools/t118/ladder/model.py`) | `shapes`, `out_shapes`, `const` |
| 8 | reference depth 2^24, reference fragment length 150, genome size 2.7 billion, clamps | `arch.json` (from `tools/minicandi/components.py`, `tools/minicandi/mm_head.py`) | `const.ref_log2_depth`, `mm_ref_extsize`, `n_clamp`; `pipeline.g_bp` |
| 14 | learning rate 0.001, weight decay 0.01, warm-up 1,000 steps, floor 10%, clip 1, batch 8, 160,000 windows, 20,000 steps, 64 batches | `arch.json` (from `tools/minicandi/configs/t434/base_mm_nd_trainonly.json`, `tools/minicandi/train.py`) | `const` |
| 14 | 3 seeds | `cruxvault/results/t434/recipe/recipe_v1.json` (this branch) | `seeds` |
| 14 | 237 training libraries | `sources/longrun_STATE.md` (copy of the run-state file, this branch) | quote "190 fitted, 47 left out of 237 training libraries" |
| 15 | windows start every 512 bins | `arch.json` (from `tools/t434/core.py`, default of `--stride-bins`) | `pipeline.stride_bins` |
| 16 | 10 million reads, 21 bins, 5 nearest cell types, 5 fit cell types, 400,000 bins, penalty 1 | `arch.json` (from `tools/t406/xcell_regress.py`) | `pipeline.ridge` |
| 16 | 11 of 43 ridges refitted | `sources/blendfix_RESULT.md` (blend lead) | section 8.6, quote "Eleven of 43 validation ridges" |
| 17 | model share 0.25 | `sources/blendfix_RESULT.md` (blend lead) | section 8.8, quote "**Model share**: 0.25." |
| 17 | scale median 1.17, range 0.72 to 2.32 | `sources/blendfix_RESULT.md` (blend lead) | section 8.1 |
| 17 | shrinkage factor 0.617 (sharp active marks) | `sources/blendfix_RESULT.md` (blend lead) | quote "are 0.617 (sharp active), 0.490 (broad active), 0.341 (repressive), 0.740 (accessibility)" |
| 18, 19 | tag cap 30 million (single-end and mixed ChIP-seq), 60 million tags (paired-end ChIP-seq), 50 million (accessibility) | `sources/blendfix_RESULT.md` (blend lead) | section 8, Terms, "Run-type cap" |
| 18 | 42 of 57 deep single-end training tracks at 30 million | `sources/diagnosis_RESULT.md` (diagnosis lead) | quote "42 of 57 deep single-end training tracks sit at 30.0 M" |
| 19, 23 | blind board of the challenge year: cap 60 million tags (ChIP-seq), 100 million (accessibility); corrected board: 30 million, 50 million | `arch.json` (from `tools/t434/recipe.py`, `PIPELINE_2019`, `CORRECTED_TAGS`) | `pipeline.blind_recorded_cap_tags`, `pipeline.corrected_tags` |
| 19, 21 | 45 experiments, 11 entries | `sources/blendfix_RESULT.md` (blend lead) | section 8, Scope |
| 19, 21 | 8 ranked measures on validation, 9 on the blind boards | `cruxvault/results/t434/BLIND_RISK_CHECKS.md` (this branch) | quotes "The blind collect ranks nine measures", "The eight-measure rule exists only on the validation board" |
| 19, 23 | 51 blind experiments, 25 published entries | `cruxvault/results/t434/MAX_RECIPE_COMPARISON.md` (this branch) | quote "51 blind experiments, the 25 published entries" |
| 20, 21 | board means 0.2415 and 0.2089, rank 1, best rival 0.2778 and 0.2865, the three reference arms, difference -0.013, standard error 0.012, repressive marks 0.276 and 0.310 | `sources/blendfix_gw_board.tsv` (blend lead, `tables/gw_board.tsv`) | columns `board`, `rank`, `rival`, `diff`, `se`, `repressive` |
| 20, 21 | resampling noise 0.005 | `sources/blendfix_RESULT.md` (blend lead) | quote "Board noise from resampling chromosomes is about 0.005" |
| 20, 22 | composite rank 1 of 10 rows, 4 rival rows | `sources/leaderboard_rows.json` (this branch; `leaderboard/schema_rows/icc.p256`; rank printed by `python tools/leaderboard.py position --board icc.p256 --method miniCANDI-ensemble3`) | `icc_position_ensemble3`, `icc_rows` |
| 22 | every measure value, the CRPS split, two times the seed standard deviation, "trails on 2 of 11" | `sources/leaderboard_rows.json` (this branch; roles from `leaderboard/registry.json`) | `icc_rows.*.metrics`; the deviation is that of the three-seed row of the same model; the comparison is computed in `build_deck.py` |
| 22 | 256 regions, 41 imputation targets | `cruxvault/results/t434/boards/BOARDS.md` (this branch) | quotes "256 regions", "41 imputation targets" |
| 24 | frozen share 0.625; 3 assays with a ceiling | `cruxvault/results/t434/recipe/recipe_v1.json` (this branch) | `cross_cell.weight`, `cap.values` |
| 24 | best share 0.375 on training libraries, flat up to 0.5 | `sources/longrun_LOG.md` (copy of the run log, this branch) | quote "best share 0.375, flat from 0 to 0.5" |
| 24 | ridge core at 0.85 of the model's mean | `sources/blendfix_RESULT.md` (blend lead) | quote "median of 0.85 on 85 single-end targets" |
| 25 A | 29 of 45, +0.024 | `sources/blendfix_RESULT.md` (blend lead) | quote "the squared error was lower in 29 of 45 left-out training libraries, but the mean log ratio was +0.024" |
| 25 B | 3 proxies, about 20, 17 libraries, about 130 CPU-hours | `sources/blendfix_RESULT.md` (blend lead) | sections 8.8 and "Untested for paired-end targets" |
| 25 C | 8 of 43 lack the ridge | `sources/blendfix_RESULT.md` (blend lead) | section 7 |
| 25 D | 43 of 45 with a model prediction; 0.0076 | `sources/blendfix_gw_board.tsv` column `n_scored`; `sources/longrun_LOG.md` | quote "improve the validation board mean by 0.0076" |
| 25 E | 5 kb, 0.065, step 16,372 | `sources/longrun_LOG.md`, `sources/longrun_DECISIONS.md` | quotes "5 kb correlation on repressive marks rose by 0.065", "timed out at step 16372" |

## Not verified on the laptop

- The number of cell types and assay types of the training set. The tables are on the cluster. The deck gives the library count from the run-state file and says so on slide 14.
- Every board number. The deck copies the recorded values. No score was computed again.
- The track shapes in the five animations are schematic. Each animation says so.
