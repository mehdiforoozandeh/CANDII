# Sources of every number in the deck

The build script `build_deck.py` reads each number from a file and writes it into the page. No number is typed into a slide.
`index.html` holds a manifest with the sha256 of each file that the build read.

Three kinds of source exist.

1. `arch.json`. The script `arch_probe.py` wrote it. The script builds the model from the run configuration on the laptop, counts the parameters, runs one forward pass on a random batch, and reads the constants from the code.
2. `sources/`. The script `snapshot.py` wrote it. `sources/SNAPSHOT.json` gives the branch, the path and the commit of each copy.
3. Report files of this branch under `cruxvault/results/t434/`.

A number that a report states only in prose is tied to an exact quote in `build_deck.py` (function `Q`). The build fails when the quote is gone.

Branch names: "this branch" is `exp/t434-final-recipe`. "Blend lead" is `origin/exp/t434-lead-xcell-blendfix`. "Diagnosis lead" is `origin/exp/t434-lead-xcell-diagnosis`. "Height-shift lead" is `origin/exp/t434-lead-height-shift`.

The build also holds a tripwire on the recipe code: thirteen checks, each naming one step the deck states on a slide. The left-hand side comes from `arch_probe.py`, which reads `tools/t434/recipe.py` and `tools/t434/fusion.py`; the right-hand side is `cruxvault/results/t434/recipe/recipe_v2.json`, the final recipe. The checks cover the run-type tag cap (present as a step, applied by the rendering, switched by the recipe file, and the same four values in the code, in the recipe file and on the slides), the blend (late, mean-matched, model share 0.25, and the same share in the code), the three steps that are absent (shrinkage, the per-assay ceiling, the fitted distribution step), the empty list of fitted steps, and the seeds. Any failure stops the build and names the step.

The cap is read where it lives: the `apply_tag_cap` step, called from `cmd_materialize` under the recipe's `tag_cap` key. An earlier probe searched the validation branch of `processing_for` for `min(`, which was wrong twice over: the cap is deliberately not in that branch, so that it also applies to blind rows and can be switched off by the recipe file, and that branch already uses `min(` for the unrelated 2019 pipeline cap.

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
| 15 | windows start every 512 bins | `arch.json` (from `tools/t434/core.py`, default of `--stride-bins`) | `pipeline.stride_bins` |
| 16 | 10 million reads, 21 bins, 5 nearest cell types, 5 fit cell types, 400,000 bins, penalty 1 | `arch.json` (from `tools/t406/xcell_regress.py`) | `pipeline.ridge` |
| 16 | 11 of 43 ridges refitted | `sources/blendfix_RESULT.md` (blend lead) | section 8.6, quote "Eleven of 43 validation ridges" |
| 17 | model share 0.25 | `sources/blendfix_RESULT.md` (blend lead) | section 8.8, quote "**Model share**: 0.25." |
| 17 | scale median 1.17, range 0.72 to 2.32 | `sources/blendfix_RESULT.md` (blend lead) | section 8.1 |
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
| 24, 29 | the final recipe's version number and the sha256 of its file; the empty list of fitted steps | `cruxvault/results/t434/recipe/recipe_v2.json` (this branch) | `version`, `fits`; the hash is computed by the build over the file's bytes |
| 18, 19, 23 | the four run-type caps, cross-checked against the code | `arch.json` (from `tools/t434/recipe.py`, `cap_tags_for` called once per route) | `pipeline.tag_cap_tags` |
| 24 | best share 0.375 on training libraries, flat up to 0.5 | `sources/longrun_LOG.md` (copy of the run log, this branch) | quote "best share 0.375, flat from 0 to 0.5" |
| 24 | ridge core at 0.85 of the model's mean | `sources/blendfix_RESULT.md` (blend lead) | quote "median of 0.85 on 85 single-end targets" |
| 21, 22 | board means 0.20889 and 0.24148; gaps to the best rival -0.07759 and -0.03630; repressive marks 0.27639 and 0.30972 | `sources/blendfix_gw_board.tsv` (blend lead) | rows "mean-matched 0.25, run-type cap, no shrinkage" and "… training-fitted"; columns `board`, `gap_to_best_rival`, `repressive` |
| 21, 22 | a difference below about 0.02 is a tie | `sources/blendfix_RESULT.md` (blend lead) | quote "A difference below about 0.02 is a tie" |
| 22 | the two correlation changes, the rank loss, the factor ranges, the repressive-mark cost | `sources/longrun_DECISIONS.md` (copy of the decisions register, this branch) | the shrinkage ruling; quotes "largest change over 43 experiments 2.3872137794311854e-08 in gwcorr, 7.06287108000192e-08 in gwspear", "the largest loss is the squared error at the top 1% of observed bins, 2.04651 rank positions", "factors 0.40 to 0.63 inside the rho range 0.34 to 0.74", "The repressive-mark loss 0.27639 to 0.30972 is 0.42 SE on 6 experiments" |
| 25 | every accessibility count, the recovery, the entry rule | `sources/longrun_DECISIONS.md` (this branch) | quotes "38 distinct TRAINING experiments present in some form but only 20 with a primary view", "3 validation experiments with only 1", "Of the 18 training, 14 are complete on disk", "The accessibility training pool is 20 experiments today and becomes 34", "Training was never the constraint: 16 becoming 30 against a threshold of 5", "at least 3 validation tracks with pseudoreplicate halves from at least 3 cells, at least 5 training tracks", "2 after the on-disk recovery, and reaches 3 only with the never-built experiment" |
| 26 | peak heights 26% to 36% and 26% to 47%, held-out loss 1.249 to 1.252, best slopes 1.008, 0.771, 0.929 | `sources/heightshift_DIAGNOSIS.md` (height-shift lead) | quotes "retrains are 26% to 36% taller than the peaks of baseline seed 0", "the height can move by 26% to 47% while the held-out loss stays at 1.249 to 1.252", "best slope 1.008, 0.771, 0.929 for baseline seeds 0, 1, 2" |
| 27 | sequence encoder -0.0022 (noise 0.0052); coarse-scale +0.022 as trained; paired-end fold +0.042 and +0.049 (SE 0.018) over 9 histone libraries | `sources/longrun_LOG.md` (this branch) | quotes "correlation -0.0022 (seed noise 0.0052) at 25 bp", "broad active marks Pearson +0.022 at 25 bp", "plain blend r +0.042 (SE 0.018), mean-matched +0.049 (0.018)", "Histone (9)" |
| 27 | cross-cell statistics -0.0045 (noise 0.0027) and -0.0082, the 0.039 to 0.043 and +0.035 to +0.044 split; coarse-scale +0.008 height-matched | `sources/longrun_DECISIONS.md` (this branch) | quotes "mean + standard deviation -0.0045 in correlation (seed noise 0.0027", "median + interquartile range -0.0082", "a variant alone is 0.039 to 0.043 below the unchanged model with blend", "the blend adds the same +0.035 to +0.044 on top of a variant", "coarse-scale broad-mark gain falls to +0.008 height-matched" |
| 29 | about 1,689 CPU-hours a pass, headroom 405, retries 452, about 46 CPU-hours for one later target, 240 to 2,688 for the build, 44 targets now | `sources/longrun_DECISIONS.md` (this branch) | quotes "genome-wide validation board at 45 targets about 1,689", "Subtotal 1,983 of the 2,388 remaining, headroom 405", "405 of headroom against 452 of expected retries", "costs about 46 CPU-h, not a second full pass of about 1,689", "whether that build is a 240 CPU-h job or a 2,688 one", "the validation board is 44 targets with one experiment still filled" |

## Not verified on the laptop

- **OWED, and the one gap that is a regression.** The size of the training set. Slide 14 named a library count until 2026-12-19, quoted from the run-state page; that page was rewritten without the count, and the count itself is now wrong, because the accessibility recovery adds 14 training experiments. The standing rule of the principal investigator is that every dataset is sized in cell types, assay types and measurements, so the slide must carry those three numbers and not a library count. What to do, once the table rebuild lands and a cluster is reachable: read the training split's cell types, assay types and measurements from the rebuilt table itself, never from a document; read the per-assay training-track counts with the accessibility assays broken out, because that is where the change is; write them into a file under `sources/` that `snapshot.py` refreshes, so the numbers stay bound to the table; restore the figure to slide 14 through `Q`; and delete this entry.
- The accessibility counts of slide 25. They were read from the measurement table on the cluster and are quoted from the decisions register; nothing on the laptop can recount them.
- The pending retrain on the fixed tables. No number in this deck comes from it.
- Every board number. The deck copies the recorded values. No score was computed again.
- The track shapes in the five animations are schematic. Each animation says so.
