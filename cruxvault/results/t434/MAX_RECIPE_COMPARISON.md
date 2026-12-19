# Max's first-ranked recipe against our miniCANDI recipes

Date: 2026-12-18. Read-only comparison. No job was submitted, and no blind data was read by this work.

Sources. Max's side was read from his GitHub repository `mlibbrecht/01_2026-10-19_research` at commit `a031d7ac` (2026-12-11), folder `projects/03_2026-10-20_epi_imputation/` (called MAX below). Our side was read from the worktree `/Users/mforooz/Desktop/research/libbrechteam@sfu/CANDII/.claude/worktrees/finalrecipe` (called OURS below) and from the branch `origin/exp/t434-lead-shrink-train`.

Terms. The **2019 board** is the challenge's original blind board: 51 blind experiments, the 25 published entries, the organizers' rank statistic (the paper's second supplementary table). The **corrected board** is the organizers' later board on the reprocessed, quantile-normalized truth (the fourth supplementary table). The **board score** is the organizers' statistic: the combined rank of an entry on each experiment, divided by the number of entries plus one, capped at 0.5, and averaged; lower is better. The **core value** is the model's predicted read density relative to the genome mean, before any processing is applied. **Rendering** turns a core value into a -log10 p signal track for a stated processing (depth, read length, run type, deduplication). The **requested processing** is the scored experiment's own recorded processing. The **shrinkage factor** of a mark group multiplies the deviation of the rendered track from its own mean.

## 1. Max's first-ranked recipe

Max's first place is the result of his sprint of 2026-12-05 to 2026-12-06 (`MAX/sprints/27_2026-12-05_eic_recipe/report.md`). His later sprint of 2026-12-09 to 2026-12-10 (`MAX/sprints/29_2026-12-09_recipe_prereg/report.md`) tested that recipe and recommended changes; it did not produce a new first place.

### 1.1 The steps

| Step | What Max did | Source |
|---|---|---|
| Model | miniCANDI with his formula head (version 2), arm `avg_kd1_mm`, with the average-signal input. Three trainings, made in his sprint of 2026-11-30. No model was trained in the recipe sprint. | `MAX/sprints/27_2026-12-05_eic_recipe/notes/01_handoff.md` line 9; `MAX/sprints/26_2026-12-04_eic_render/notes/00_brief.md` line 21 |
| Training data | Challenge training libraries only. The 31 validation libraries were held out from training. | `MAX/sprints/27_2026-12-05_eic_recipe/report_details.md` line 563 |
| Ensemble | The mean, bin by bin, of the three trainings' core values. | `report.md` line 59; `report_details.md` line 208 |
| Ceiling | Core value v replaced by min(v, c). One ceiling per assay: the largest ceiling that keeps the correlation on held-out training and validation libraries within 0.005 of the best. Fitted with the plain cross-cell Average as the imputer, then applied unchanged to miniCANDI. Values: ATAC-seq 640, H3K27me3 5, none for the other six assays. | `report.md` lines 61 and 83; `output/fits/ceiling/ceilings.json` |
| Rendering | At the requested processing of each blind experiment (paired-end, about 60 million tags, no single-end deduplication), with the fixed formulas of the head. | `report.md` lines 44, 48 and 61 |
| Shrinkage | track = mean + rho x (rendering - mean). rho per mark group is the correlation that the imputer reaches on validation libraries. For the ensemble, rho is the mean of the three trainings' values: 0.67 sharp active, 0.54 broad active, 0.35 repressive, 0.68 accessibility. | `report.md` line 61; `report_details.md` line 208 |
| Cross-cell blend | None. | whole report |
| Covariate or depth correction outside the rendering | None. | whole report |
| Calibrated count distribution | Not in the final recipe. The recipe that Max registered first used it and failed (mean raw R2 of -0.307 at the requested processing). | `report.md` section 3.1, lines 75 to 77 |
| Quantile normalization | None. The sprint scored the uncorrected 2019 truth only. | `report.md` line 44 |
| What was fitted where | Ceilings: held-out training and validation libraries. rho: validation libraries. No number was fitted on a blind track. | `report.md` line 38 |

### 1.2 Board, scoring and numbers

- Board: the 2019 board only. 51 blind experiments, the 25 published entries plus Max's prediction as a 26th entry, nine measures per experiment, ten resamples of the chromosomes, scored with the exact scorer of his sprint of 2026-10-28 (`report.md` line 120).
- Board score of the ensemble with the final recipe at the requested processing: **0.197** (0.191 to 0.201 over the ten resamples), **first of 26**. The best published entry (Hongyang Li and Yuanfang Guan, version 1) scored 0.301 (`report.md` lines 18 and 131). I confirmed the number in his raw output: `output/exact/metric_positions.txt` line 56 and `output/exact/board.tsv` line 86 give 0.19745, position 1 of 26.
- The three trainings entered alone placed first (0.219), first (0.217) and tenth (0.332) (`report.md` lines 132 to 134).
- Mean raw R2 (1 minus squared error over the variance of the truth) was 0.149, third of 26, level with the best entry at 0.152 (`report.md` line 21).
- By assay group on the board: first on H3K4me3, H3K27ac and the broad marks; at the cap of 0.5 on DNase-seq and ATAC-seq (`report.md` line 139).
- The plain cross-cell Average with the same recipe also placed first, at 0.242 (`report.md` line 129).
- Corrected board: this recipe was never scored there. In the sprint before, every prediction of Max placed 17th to 19th on the corrected board (`MAX/sprints/26_2026-12-04_eic_render/report.md` line 21).

### 1.3 Max's own cautions on that first place

- Neither first place of the final recipe was a registered line. The shrinkage, the ceiling and the ensemble were added in dated amendments, each written after the blind scores of the earlier steps were seen (`report.md` lines 38 and 63).
- One training in three placed tenth. Three further trainings of the same model were worse than the first three (mean correlation 0.528 against 0.560) (`MAX/sprints/29_2026-12-09_recipe_prereg/report.md` line 201).
- In the later sprint Max recommended to drop the ceiling and to mask the ENCODE blacklist (version 2) instead, to keep rho without a claim that it helps, and found that no fitted shrinkage slope transfers between batches of libraries (`MAX/sprints/29_2026-12-09_recipe_prereg/report.md` sections 3.1, 3.5 and 4).
- That later sprint also proposed a second request type that carries one slope measured on the target library's unscored chromosomes. It lifted mean raw R2 from 0.145 to 0.249. It uses the target library's own data. It is not part of the first-ranked recipe.

## 2. Side by side

Our frozen recipe is `OURS/cruxvault/results/t434/recipe/recipe_v1.json`, described in `OURS/cruxvault/results/t434/recipe/RECIPE.md`. It was built from Max's recipe on purpose: the PI's decision record `OURS/cruxvault/INSTRUCTIONS/final_recipe/RECIPE_DECISIONS.md` names Max's head, Max's rendering rule, Max's shrinkage and Max's ceiling rule as the defaults. The candidate recipe is the frozen recipe with the changes listed in `OURS/.longrun/STATE.md` and in the brief for this report; it is not registered.

Marks: (a) same; (b) different and likely to matter on the blind set; (c) different and unlikely to matter.

| Step | Max, first-ranked | Ours, frozen version 1 | Ours, candidate | Mark and reason |
|---|---|---|---|---|
| Output head | His formula head, version 2 | His head on our U-Net, extended counts (`cruxvault/results/t434/base/BASE.md`) | Same as frozen | (a) for the head. The network and the count tables behind it differ, see the next row. |
| Model trainings | Three trainings of `avg_kd1_mm`, made by Max | Three seeds of our 993,615-parameter run `base_mm_nd` | Same as frozen | (b) Max's three trainings differed ten-fold in H3K4me3 peak height and placed first, first and tenth alone. Our trainings are different draws of a different configuration, so their heights are not known to match his. |
| Training data for the blind entry | Training libraries only | Training plus validation libraries | Same as frozen | (b) More data should help or do nothing. No measurement of its size exists, because a model trained on validation data cannot be scored on validation. |
| DNase-seq target | Deduplicated reads; rendering came out at 0.14 of the true height; at the cap of 0.5 on the board | Core trained on undeduplicated DNase-seq reads | Same, and both validation DNase-seq experiments predicted by the model | (b) This targets Max's known DNase-seq weakness. Three of the 51 blind experiments are DNase-seq. |
| Ensemble | Mean of three core values | Same | Same | (a) |
| Ceiling | ATAC-seq 640, H3K27me3 5; fitted with the Average | H3K27me3 5, H3K4me1 10, H4K20me1 10; fitted on our own blended renderings; no ATAC-seq ceiling (no ATAC-seq validation experiment exists) | None | (c) on the board score for the candidate against the frozen recipe: our sweep was flat on validation, and Max found that the ceiling changes his score by 0.0002 once the ENCODE blacklist is masked. One open risk is listed in section 4 (ATAC-seq towers). |
| Rendering | Requested processing | Requested processing on the 2019 board, with two pipeline constants (60 million tag cap, 73 bp accessibility window); corrected processing on the corrected board | Same as frozen | (a) on the 2019 board in design. The implementations are separate code, so equality of the rendered heights is not verified. |
| Control track in the rendering | Formula background from depth | Mixed: half predicted control, half class-average training control | Same as frozen | (c) It won its validation arm by a small margin; the effect on blind is not measured. |
| Shrinkage factors | 0.67 sharp active, 0.54 broad active, 0.35 repressive, 0.68 accessibility; from validation libraries | 0.701, 0.560, 0.312, 0.734; from all 43 validation experiments, on blended renderings | 0.565, 0.385, 0.289, 0.675; from 47 training libraries that a fold model never fitted | (b) for the candidate. The frozen values are close to Max's. The candidate shrinks sharp and broad active marks harder. Max measured that the blind H3K4me3 libraries needed taller tracks (best slope about 1.4) and the blind repressive marks needed shorter ones (0.24 to 0.33). So the candidate values should cost on H3K4me3 and help on broad marks. |
| Cross-cell blend | None | Blend with a neighbor-cell ridge regression, model share 0.625 | Model share 0.25 | (b) This is the largest structural difference. It is the step that moved our validation board most. Its effect on blind is not measured. |
| Calibrated count distribution | Not in the final recipe | In the recipe file, acts only on the imputation board | Dropped | (c) It never touched a challenge track. |
| Quantile normalization on the corrected board | Not applicable (not scored) | None | None | Not comparable. Max has no first place on the corrected board with this recipe. |

## 3. Do we expect the same blind performance?

**Short answer: the evidence does not support "the same". It supports "the same kind of recipe, with an unmeasured result". No formula-head model of ours has a blind score yet.**

### 3.1 What is the same

The frozen recipe contains every step of Max's first-ranked recipe: his head, a three-member ensemble of core values, rendering at the requested processing, and the mark-group shrinkage. Max's own account of why he placed first applies to these steps. The requested processing gave the best squared error of all entries on the 12 H3K4me3 and H3K27ac experiments, and those experiments carry the ranking (`MAX/sprints/27_2026-12-05_eic_recipe/report.md` line 143). At typical processing his margin was 0.010; at the requested processing it was 0.104. So the step that produced his first place is in both of our recipes.

### 3.2 Steps of ours that Max lacks

- The neighbor-cell blend. On our validation board (45 experiments, 11 entries, noise about 0.005) the official board means are: model alone 0.2926, model share 0.625 (frozen) 0.2683, model share 0.25 0.2539, ridge alone 0.2604 (`OURS/cruxvault/results/t434/leads/COMMON.md`; boards in `OURS/cruxvault/results/t434/capsweep/boards_w/`). Avocado, the best rival there, scores 0.2687 (`OURS/cruxvault/results/t434/room_diag/ROOM.md`). With the training-fitted shrinkage the pilot projection at share 0.25 is 0.2478 (`origin/exp/t434-lead-shrink-train:cruxvault/results/t434/leads/shrink-train/RESULT.md`).
- The undeduplicated DNase-seq core and the training on validation data.
- The mixed control.

### 3.3 Steps of Max that we lack

- The ATAC-seq ceiling of 640. Our frozen recipe has no ATAC-seq ceiling and the candidate has no ceiling at all.
- Nothing else. The later recommendations of Max (blacklist mask in place of the ceiling, floored mean as the metric, the slope from unscored chromosomes) are not part of the first-ranked recipe.

### 3.4 Does any of Max's steps use data that our rule forbids?

- No number of his first-ranked recipe was fitted on a blind track. His shrinkage and ceiling come from validation and held-out training libraries. Those libraries are not scored on the blind board, so the PI rule (no step fitted on the scored experiments) is met. The PI's newer wish, shrinkage from training data only, is stricter than Max's recipe; the candidate meets it and Max's recipe does not.
- The design of his recipe was chosen with blind scores in sight. Max states this himself. Our recipe inherits that design, so our blind result is not a clean test of the design either.
- The slope from the target library's unscored chromosomes (his later proposal) uses data of the scored experiment. Our rule forbids it. It is not in the first-ranked recipe.
- Both sides use each blind experiment's recorded processing, which the PI allowed on 2026-12-13.

### 3.5 Are the boards and the scoring the same?

- The 2019 board is the same board: 51 experiments, 25 published entries, the organizers' rank statistic. Max used his exact scorer with nine measures and ten resamples. Our collect step uses `OURS/tools/t399/board_stats.py`. On our validation board one of the nine measures (the variance-weighted squared error) is not ranked, so eight are used. I did not verify whether our blind collect ranks eight or nine. The two scorers were never run on one common prediction as far as I found.
- The validation board is a different test from the blind board. On validation the scored tracks have training-like processing, so the requested-processing step gives no special advantage there. This explains why a recipe close to Max's (our model alone, 0.2926) trails Avocado (0.2687) on validation, while Max's recipe led the 2019 board by 0.104. A validation gain of the blend therefore does not transfer one to one to the blind board.
- No recipe of Max's has a number on our validation board, and our recipes have no number on the 2019 board. The closest common-board evidence is the "model alone" row above, which is Max's three steps applied to our model.
- Corrected board: Max has no first place there with miniCANDI. His first place on the corrected board (0.229 against 0.280) belongs to the full CANDI model with a fitted affine map onto the training average (`MAX/notes/key_findings.md` line 224), which is a different model and a different recipe.

### 3.6 Expected direction and size

Evidence-based statements:

1. The mechanism of Max's first place (requested processing on H3K4me3 and H3K27ac) is present in both of our recipes.
2. First place was not robust even for Max: one of his three trainings placed tenth, and his margin depends on the peak heights that the trainings happen to learn.
3. Our earlier best blind position, 11 of 26 on the 2019 board, came from an older single-seed model with a plain count head and a different rendering (`OURS/cruxvault/results/t406/truthmatched/BLIND.md`). It says nothing about the formula-head recipe.
4. Our port of Max's recipe to that older model failed its validation gate and was never scored blind (`OURS/cruxvault/results/t406/recipe/RECIPE.md`).

Guesses, labeled as guesses:

- Guess: the frozen recipe lands near Max's result on the 2019 board, because its steps and its shrinkage values are close to his, and its extra steps (blend at share 0.625, DNase-seq core) are aimed at his weak groups. I cannot give a size.
- Guess: the candidate is less certain than the frozen recipe on the 2019 board. At model share 0.25 the core is three quarters ridge regression on training tracks. Max's plain Average, which is also built from training tracks, scored 0.242 against 0.197 for his model ensemble under the same recipe. The ridge is a stronger predictor than the Average, but it shares the property that its peak heights come from deduplicated training tracks. The lower sharp-active shrinkage factor (0.565 against 0.67) pushes in the same direction on H3K4me3, where the blind libraries needed taller tracks.
- Guess: the candidate should do better than Max's recipe on broad and repressive marks and on DNase-seq, and may do worse on H3K4me3 and H3K27ac. The net sign on the board score is unknown.
- Guess: on the corrected board neither of our recipes has evidence for first place; Max's own predictions were 17th to 19th there.

The only measurement that settles the question is the registered blind entry. One cheap piece of evidence could be had before it without a blind look: a count of how tall our rendered H3K4me3 and H3K27ac tracks are, relative to Max's, on libraries that are not blind.

## 4. Not found or not verified

- The notes mirror on Fir does not exist at `/project/def-maxwl/maxwl/epi_imputation/notes_mirror/`. The folder `/project/def-maxwl/maxwl/epi_imputation/` on Fir holds only data folders of his sprints; the newest is dated 2026-12-09. GitHub is the newer source: last push 2026-12-11, last commit in the project folder `a031d7ac`. I did not look on Nibi.
- I found no work of Max after 2026-12-11 on the recipe. His last recipe-related commit is a schematic of the recommended recipe (2026-12-11).
- I did not verify the parameter count, the count tables or the window length of Max's `avg_kd1_mm` trainings, so I cannot state how his model differs from our `base_mm_nd` run beyond the points in section 2.
- I did not verify that the two renderings give the same track height for the same core value and processing. The code is separate (`MAX/.../scripts` against `OURS/tools/t434/recipe.py`).
- I did not verify which blacklist our frozen scorer deletes (the challenge's own small one, or ENCODE version 2). Max found that his ensemble's ATAC-seq core reached 64,900 in a few hundred bins, and that without a ceiling and without the ENCODE blacklist mask his mean raw R2 fell to -4.74. Whether our model has such ATAC-seq towers is not recorded anywhere I looked (`OURS/cruxvault/results/t434/`, `OURS/.longrun/`). The blend at share 0.25 damps a tower strongly because it averages in log space, but this is reasoning, not a measurement.
- I did not verify whether our blind collect ranks eight or nine measures.
- I verified the validation numbers 0.2926, 0.2683, 0.2539, 0.2604 and 0.2478 in the files named above. I did not find a file that gives 0.246 for the candidate.
- Our records hold no earlier comparison of the frozen or candidate recipe with Max's blind result. The only earlier comparison is the port of his recipe to the older model, cited above.

## TL;DR

Max's first place is on the 2019 board only: board score 0.197 against 0.301 for the best published entry, first of 26, from a three-training miniCANDI ensemble with three steps (a per-assay ceiling, rendering at each blind experiment's own processing, and shrinkage by the validation correlation of the mark group), trained on training data only, with nothing fitted on blind tracks but with the design chosen in sight of blind scores. Our frozen recipe contains all of those steps with close values and adds a neighbor-cell blend, an undeduplicated DNase-seq core, a mixed control and training on validation data; the candidate moves further away (model share 0.25, no ceiling, lower shrinkage factors from training libraries). The same blind performance cannot be claimed: no formula-head model of ours has a blind score, Max's own single trainings placed first, first and tenth, the validation board does not test the processing step that gave him his margin, and the candidate's changes should help broad marks and DNase-seq but may cost on the H3K4me3 and H3K27ac experiments that carry the ranking. On the corrected board Max has no first place with this recipe, so there is nothing to match there. The registered blind entry is the measurement that decides.
