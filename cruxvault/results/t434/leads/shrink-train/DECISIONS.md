# Decisions of the shrink-train lead

All entries are dated 2026-12-18. Each entry gives the choice, the options, and the reason.

1. **The training-side fit uses the recipe's own rule and the recipe's own render code.**
   Options: a new estimator (for example a regression slope per library); the recipe's rule.
   Chosen: the recipe's rule (`tools/t406/recipe.py` `fit_rho`, through
   `tools/t434/shrink_train.py` `fit_grid`), on tracks rendered by `tools/t434/recipe.py` `render`
   at each library's recorded processing with the mixed control. Reason: the order asks for the
   same factor fitted on other data, so only the data may change. A test
   (`tests/test_t434_shrink_train.py`) shows that `fit_grid` reproduces the four frozen factors
   from the validation grid to 1e-12.

2. **The observed signal track of a training library is its official challenge bigWig.**
   Options: the existing cache of training tracks (it holds chr1, chr11 and chr21, not chr8);
   binning the official bigWig again on chr1, chr8 and chr21. Chosen: binning again, with the
   frozen scorer's own functions (`bin_bigwig`, `apply_blacklist`), cached under my scratch
   folder. Check: on two validation experiments the correlation from this path equals the stored
   validation grid to 10 digits.

3. **A hidden training library is predicted by a predictor built without the evaluation-set
   checks.** Options: a copy of the evaluation set that lists the training libraries as targets;
   the same predictor class (`tools/t434/core.py` `core_predictor`) built directly. Chosen: built
   directly. Reason: the evaluation set is hash-bound to the unchanged tables, and the fold model
   has its own tables. The forward pass, the request and the file layout are those of
   `tools/t434/core.py`.

4. **Both models read the same inputs for a library.** The inputs are the other training assays
   of the cell type under the fold's tables, so a left-out library is never an input of another
   left-out library. Options: under the training-only model, all other training assays of the
   cell type (more inputs than the fold model gets). Chosen: the same inputs. Reason: the paired
   difference then measures only "the model fitted this library or did not". The cost: the
   in-sample factor is a lower bound of the factor that a naive fit on all training libraries
   would give.

5. **The in-sample reference uses 24 of the 47 left-out libraries, seed 0 of the training-only
   model.** Options: all 47 (about 41 CPU-h used, 52 reserved); 24. Chosen: 24 (all 3
   accessibility, all 7 repressive, every second broad active, every third sharp active, in the
   order of the fold list). Reason: the cap of 120 CPU-h counts reserved time, and the honest fit
   and the board test have priority. The comparison is paired on the same libraries.

6. **The fold model is one seed and is not blended.** The recipe renders the mean of three seeds
   blended with the neighbor-cell regression. Options: train two more fold seeds (not allowed
   here, about 150 CPU-h); build the regression for the left-out libraries (possible, about 20
   CPU-h, not done); use the one-seed factors as they are. Chosen: as they are, with the size of
   both offsets measured on the validation grids and reported (one seed against three: at most
   0.005 except repressive 0.035; blended against not blended: 0.02 to 0.03).

7. **Board test arms.** No shrinkage; the validation-fitted factors that leave the cell type out
   (the arm of the existing model-share sweep, also the anchor of the projection); the
   training-fitted factors from the fold model; the in-sample training-fitted factors. Model
   shares 1.0 and 0.25. No ceiling in any arm, as in the model-share sweep, so that the anchor is
   a genome-wide board that exists.

8. **Compute ledger.** Every job is in `JOBS.tsv` at its reserved CPU-h (tasks x CPUs x time
   limit). Jobs pack two libraries per task to cut the reserved slack.

## Second assignment: the model share of the blend fitted on training libraries (2026-12-18)

Written before any result of this assignment was read. The PI approved the assignment and raised
the cap to 145 CPU-h (112.30 were reserved before it).

9. **The ridge of a left-out library reads only libraries that the fold model fitted.** The
   ridge (`tools/t434/fusion.py` `ridge`) is run with the fold's tables and the fold's cross-cell
   average file. In those tables the 47 left-out libraries are validation rows, and the ridge's
   store refuses every row that is not a training row (`tools/t406/xcell_regress.py` lines
   96-153). So the same-cell inputs, the fit cell types, the nearest cell types and the
   cross-cell mean all exclude the target and the other 46 left-out libraries. Options: the
   unchanged tables (the target itself would then be a training row and is refused by
   `target_of`; a patched version would let other left-out libraries in). Reason: the ridge and
   the model then see exactly the same libraries, as they do for a validation experiment. One
   difference from the recipe's ridge: the fold's average file holds the DNase-seq view without
   deduplication (the model's own base view), where the recipe's file holds the deduplicated
   view.
10. **Share grid.** 0, 0.125, 0.25, 0.375, 0.5, 0.625, 0.75, 1.0 (share = weight of the model).
    Blend rule: the recipe's (`fusion.blend_v`, in log1p of the core).
11. **Render and measures.** The recipe's render at the library's recorded processing, mixed
    control, no ceiling; the frozen scorer's eight board measures (`score_reference`) against the
    library's official signal track on chr1, chr8, chr21.
12. **The shrinkage factor is refitted for each share.** Reason: the factor is the mean
    correlation of the render, and the correlation changes with the share; one fixed factor
    would favor the share at which it was fitted. Rule: for share w and library i, the factor of
    the mark group is the recipe's rule on the renders at share w of the left-out libraries of
    OTHER cell types (no library's own correlation enters its own factor). Method: each render
    is scored at three factors (1, 0.6, 0.3). Every squared-error measure is an exact quadratic
    in the factor (the track is m + rho (x - m); the two top-1% sets and both correlations do not
    change with a positive factor), so the measures at the refitted factor follow exactly. This
    is step 2 of the earlier ranked list, done on the training side.
13. **Selection statistic (fixed now).** A training library has no published rivals, so the
    board mean does not exist for it. Statistic: for each library, the eight shares are ranked
    on each of the eight measures, and the ranks are combined as the organizers do (sum over
    measures of log(rank / 9), then ranked); the score of a share is its mean combined rank over
    libraries. Best share = lowest mean combined rank. Secondary, reported: mean log ratio of
    each error measure and mean difference of each correlation against share 0.25.
14. **Uncertainty.** Bootstrap over libraries (10,000 draws): the distribution of the best
    share, and the SE of the difference in mean combined rank between each share and the best
    share. Per mark group too (the recipe's four groups). Libraries for which the ridge cannot
    be fitted are reported and left out, because their blend equals the model at every share.
15. **Decision rule (fixed now).** The recipe keeps share 0.25 unless the training-side optimum
    excludes it at 2 SE: that is, unless the mean combined rank of share 0.25 minus that of the
    best share is larger than 2 bootstrap SE of that paired difference. The same test is
    reported for 0.625.
16. **Known limit.** The fold model is one seed; the recipe blends a three-seed mean, which is
    a better model, so the training-side optimum is biased toward the ridge (a lower model
    share) relative to the recipe. Stated in the report; not corrected.
17. **Budget plan.** Ridge: 8 tasks of 6 libraries, 5 CPUs (memory: up to 18 GB was measured for
    the ridge), 25 min: 16.7 CPU-h. Scoring: 12 tasks of 4 libraries, 2 CPUs, 30 min: 12 CPU-h.
    Total 28.7 of the 32.7 left. No probe: the budget does not allow one.
18. **Cap raise (2026-12-18).** The PI raised this lead's cap from 120 to 145 CPU-h for the
    model-share fit. `submit_shrink_train.sh` enforces 145.
19. **Job packing used (2026-12-18), in place of the plan of entry 17.** Ridge: 10 tasks of 5
    libraries, 5 CPUs, 0:22:00, 18.33 CPU-h reserved. Scoring: 16 tasks of 3 libraries, 2 CPUs,
    0:25:00, 13.33 CPU-h reserved. Options: the plan of entry 17. Reason: core prediction had
    run slower than planned, so fewer libraries per task lower the risk of a time limit; the
    total, 31.67 CPU-h, fits the 32.7 left.
20. **H3K4me3 and H3K27ac reported separately (2026-12-18, after the scoring job, before the
    analysis ran).** Requested by the main agent: best share and the score at shares 0.25, 0.625
    and 1.0 with SE, for each of the two marks. It is a report, not a rule; the decision rule of
    entry 15 stays on all libraries. No extra compute.
21. **Analysis also run with fixed factors and with no shrinkage (2026-12-18).** Reported as a
    sensitivity check only. The rule of entry 15 uses the refitted factors of entry 12.
