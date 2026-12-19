# Decisions of the zero-shot baseline agent (cross-cell-type programme, 2026-12-18)

## Rules fixed before any result (copied unchanged from the design, section 3.1)

Source: branch `origin/exp/t434-lead-xcell-design`,
`cruxvault/results/t434/leads/xcell-design/DESIGN.md`, section 3.1.

- **V, validation.** 43 experiments, pilot chromosomes, same code path as the baseline. Statistic:
  the per-experiment paired difference, arm minus baseline with the same seed, of (1) the
  correlation of the rendered track and (2) the log of squared error over variance.
- **Z, zero-shot.** Whole training cell types left out. Proposed set: NCI-H929 (7 libraries, 6 of
  them paired-end or mixed), trophoblast cell (18), DND-41 (9) and K562 (10): 44 libraries (pooled
  table; the builder must confirm the count). KMS-11 stays in training, so that the model keeps 6
  paired-end histone libraries. The mechanism is the one of the existing library fold: a copy of the
  tables with the rows relabeled, and a rebuilt average. No code change.
- **P, processing.** Every paired-end or mixed training library has a single-end deduplicated view
  of the same reads in the store (20 libraries; arm `se` in the measurement table). A left-out
  paired-end library is therefore scored twice: rendered at paired-end processing against the
  paired-end view, and rendered at single-end processing against the single-end view. The biology is
  the same, so the difference is the processing effect. Statistic: the per-library difference,
  paired-end minus single-end, of the correlation and of the log best slope.

Rules, written before any run.

- A gain on V or Z counts when the mean paired difference is above 2 SE over experiments and above
  the largest value of the same statistic between two baseline seeds (seeds 0, 1 and 2 give three
  pairs). The board mean of one seed is not used: its seed spread is about 0.03.
- An arm keeps zero-shot when it is not worse than the agnostic baseline on Z by more than 2 SE.
- An arm is safe for processing when its paired-end minus single-end difference is within 2 SE of
  zero in correlation, and its mean log best-slope difference is below log 1.25 in size.
- One seed gives a direction. The landing arm alone gets three seeds and the genome-wide board.

## Decisions

| date | choice | options | reason |
|---|---|---|---|
| 2026-12-18 | The left-out cell types are NCI-H929, trophoblast cell, DND-41 and K562, as the design proposed. Count confirmed on the measurement table (`/project/def-maxwl/mforooz/ONION/tables/eic_v1_3/measurements.tsv`) and the calibration lead's library table: 7 + 18 + 9 + 10 = 44 training libraries that have a base view and another assay in the cell type; 6 of the 7 NCI-H929 libraries are paired-end or mixed | another set | the design fixed the set before any run |
| 2026-12-18 | "Left out" covers every training row of the four cell types: all 44 libraries in every view, the K562 DNase-seq row (one row, no base view, so it is not one of the 44), and the control experiments of the four cell types. 409 rows changed role from training to validation (`zs0_rows.tsv`, `zs0_check.tsv`); nothing else changed | keep the controls in training, as the library fold did | the task is a new cell type; its control is a library of that cell type, and with the control prediction switched on the control is a loss target. At prediction the control stays an input, as it would be for a new cell type |
| 2026-12-18 | Same code kit, configuration, seed 0 and steps as the scored run. The configuration differs from the run record of the scored run in the path of the average input and in one comment key, and in no other key (checked key by key on Fir) | - | everything else equal |
| 2026-12-18 | The two symbolic links of the calibration lead are reused in my own scratch folder: `genome` beside the tables' parent folder, and `eval/tables_zs0` to the read-only evaluation folder | add configuration keys | the configuration stays equal to the base key for key |
| 2026-12-18 | Training job: 12 CPUs, limit 7 h (84 CPU-h reserved) | 8 h (96 CPU-h); 6 h 15 min plus a resume | runs of this size took 5 h 20 min to 5 h 35 min; 7 h holds a margin of 25%, and leaves 54.5 CPU-h of the 140 for the average, prediction, the ridge and scoring. The job writes a checkpoint every 15 minutes, so a timeout costs one resume job. The training script's own resubmission is switched off (`ONION_RETRY_OF` set), so that no job runs outside the job log |
| 2026-12-18 | Scoring covers chr8 and chr21 (7.67 million bins of 25 bp), with the standard window step of 512 bins | all three pilot chromosomes at step 512 (about 59 CPU-h reserved for the 44 cores alone); all three at a step of 1,024 bins | the cap. The earlier cores of the full model and of the library-fold model were made at step 512 and store each chromosome separately, so with the same step my cores compare with them bin for bin on chr8 and chr21, at no cost. A step of 1,024 would have broken that comparison. chr1 is dropped |
| 2026-12-18 | The core of each left-out library is predicted from all other libraries of its cell type (base views, the control included), by the rule of the evaluation set; the request (the library's own depth, run type, read length and deduplication; typical values of the assay class otherwise) takes its class-typical values from the original tables | class-typical values from the holdout tables | the request is then identical to the one of the full model's cores |
| 2026-12-18 | Zero-shot cost, clean form: the 9 of the 44 libraries that the library fold also left out are predicted a second time by the zero-shot model with the library fold's inputs, and compared with the existing cores of the library-fold model (cell type seen, library not seen) and of the full model, seed 0 (library fitted). Same inputs, same window step, same bins | the full model on all 44 (44 new cores per seed) | the cap. The three-seed full model on training libraries has no stored cores, and 88 more cores do not fit |
| 2026-12-18 | The ridge of each left-out library reads a table and a member list made for that library alone (`zs_ridge_prep.py`): rows of the three other left-out cell types and of the target library are unreadable; the other libraries of the target's cell type are readable as features; fit cell types, nearest cell types and the cross-cell average come from the remaining 47 training cell types only. The member list is the one of the scored run's average file. The fit uses chr8 and chr21 | one shared table (the target library would be a readable row) | the ridge code refuses non-training rows, so the per-library table enforces the rule in code |
| 2026-12-18 | Yardstick P uses, for each view, the observed counts of that view converted to a signal track by the rendering's own conversion and control, as the truth. The core of the single-end view is predicted with the single-end view's own request (6 more cores) | re-render the paired-end core at single-end processing | only the paired-end view has an official track; both views get the same treatment, and the request path of the model is part of the test |
| 2026-12-18 | Measures: correlation, best slope, and squared error over variance of the rendered track, no ceiling, no shrinkage. The eight measures of the frozen scorer are not computed | run the frozen scorer's measures | the rules of the design name correlation, log squared error over variance and log best slope; the cap |
| 2026-12-18 | The full model, seed 0, had stored cores for 5 of the 9 libraries only. The other 4 are predicted now with the library fold's inputs (one job, 2.5 CPU-h reserved) | compare on 5 libraries | 9 paired libraries instead of 5 for the zero-shot cost against the fitted model |
| 2026-12-18 | Two of the 44 libraries have an assay that no remaining training cell type holds: H3F3A in NCI-H929 and H4K12ac in trophoblast cell. The zero-shot model never trained these two output tracks, and the ridge cannot be fitted for them (no fit cell type). They are reported apart; arm comparisons use the 42 libraries with a ridge | drop them silently; keep them in the means | they test a new assay, which is a different question from a new cell type |
| 2026-12-18 | Data fault check: the H3K4me3 training library of KMS-11 (paired-end) has a count track that is empty on chr8 and below 0.2 of its own mean on 18 chromosomes (sibling scan, Fir `/scratch/mforooz/t434/leads/xcell-blendfix/scan.tsv`). KMS-11 is not left out, so this library is a training target and an average member in the full model and in the zero-shot model alike, and it can be a fit cell type of the ridge for H3K4me3. No library of the four left-out cell types has a chromosome below 0.2. I do not correct it; H3K4me3 results on chr8 carry this caveat | drop the library from training | a change of the training set is outside the unchanged-model brief |
| 2026-12-19 | Second scoring round adds the mean-matched blend (the ridge core multiplied by sum(model core) / sum(ridge core), then the blend) at model shares 0.625 and 0.25, and a second depth: the run-type tag cap, min(recorded tags, 30 million single-end and mixed ChIP-seq, 60 million paired-end ChIP-seq, 50 million DNase-seq and ATAC-seq). Code copied in form from the sibling lead's `gwboard.py` (only `tags` changes) | report the plain blend only; cap at one value for all run types | the coordinator asked for this test; the same definition as the sibling keeps the two boards comparable | 
| 2026-12-19 | The mean-match factor is summed over the two scored chromosomes (chr8, chr21). The sibling lead summed over 23 chromosomes | predict more chromosomes | stored cores hold chr8 and chr21 only; a new core run does not fit the cap |
| 2026-12-19 | Count-built truth at the cap: the observed counts are multiplied by capped tags / recorded tags before the conversion. This is the expected value of a subsample, not a real subsample, so the truth at the cap has less noise than a real capped track | draw a binomial subsample | deterministic and cheap; the official-truth route does not depend on it |
| 2026-12-19 | The single-end view of a paired-end library is capped at 30 million tags and its paired-end view at 60 million. Each view takes the cap of its own run type | one cap for both views | this is what the official pipeline does to each run type |
| 2026-12-19 | The headline depth is the run-type cap. The recorded depth is reported beside it | recorded depth as headline | the sibling leads' boards use the cap |
| 2026-12-19 | Tracked score files: `scores2/` (all of the second round) and the three recorded-depth cost folders of `scores/`. The first-round folders `scores/zs`, `scores/pe_view`, `scores/se_view` stay on Fir only; `scores2/zs_rec`, `pe_view_rec`, `se_view_rec` hold the same variants plus the mean-matched blend | track both | no duplicate files |
