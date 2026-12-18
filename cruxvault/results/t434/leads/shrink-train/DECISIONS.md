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
