# Nearest-training-cell-type test (2026-12-18)

Question: does the cell-type-specific signal of the broad and repressive marks exist in the
same-assay tracks of the training cell types? Scope: the 15 validation experiments of H3K9me3,
H3K27me3, H3K36me3, H4K20me1 and H3K4me1, and the 12 of the sharp active marks (H3K4me3, H3K27ac,
H3K4me2, H3K9ac) as a reference; pilot chromosomes chr1, chr8 and chr21; no training. Numbers come
from `nearest_per_assay.tsv` and `nearest_per_target.tsv` (scripts `nearest.py`,
`nearest_analyze.py`; raw rows in `nearest_raw/`). Terms are those of `RESULT.md`.

## 1. The answer

For H3K9me3 a training cell type does carry the target's cell-type-specific signal at domain scale,
and the model alone does not use it: at 5 kb the nearest training cell type scores 0.67 in Pearson
correlation, against 0.57 for the plain average, 0.54 for the model and 0.60 for the blend. For
H3K27me3, H3K36me3 and H4K20me1 every training cell type is at or below the plain-average level,
even when one is chosen with hindsight, so the missing signal is not in the same-assay tracks; it
must come from the cell type's other assays, or it is absent from the training data. For H3K4me1 a
training cell type with the signal exists, and the model already matches or beats it. No single
track and no mean of 5 comes near the ceiling on any of the five marks: the best case covers 32% of
the distance from the plain average to the ceiling.

## 2. Definitions

- **Prediction from a training cell type**: the organizers' signal file of the same assay in that
  cell type, scored against the validation track with the same grid, blacklist, pooling and
  measures as `RESULT.md`.
- **Nearest**: the ordered list that the neighbor-cell ridge regression of the blend recorded for
  each experiment (`nearest_targets.tsv`). The rule: among training cell types that have the assay,
  the cell types listed as close in the cell ontology table come first, by score; the rest follow
  by the mean, over the assays that the validation cell type has in training, of the Pearson
  correlation of log1p counts on chr21. It uses training tracks only. I did not recompute it.
- **Best single, with hindsight**: the best training cell type per experiment, scale and measure,
  chosen on the truth. It is an upper bound of a one-cell-type choice. It is not a usable method,
  and it is biased up by the selection over 3 to 30 cell types.
- **Mean of the 5 nearest**: the per-bin mean of the first 5 of the list. H4K20me1 has only 3
  training cell types and a list of 2, so its mean is over 2.
- A single track carries its own read noise, and the plain average over 16 to 30 tracks does not.
  At 25 bp this lowers every single-track correlation. At 5 kb the read noise share is 1% to 17%
  (`RESULT.md`), so the 5 kb rows are the fair comparison.

## 3. Table (Pearson correlation against the validation track, mean over 3 experiments per mark)

Gap share = (ceiling - score) / (ceiling - plain average); brackets give the lowest and highest
per-experiment value. A value below 1 beats the plain average.

| mark | training cell types | scale | ceiling | (a) nearest | (b) best single, hindsight | (c) mean of 5 nearest | (d) plain average | (e) model | (f) blend | gap share (a) | gap share (b) | gap share (c) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| H3K9me3 | 17 | 25 bp | 0.706 | 0.263 | 0.276 | 0.291 | 0.291 | 0.265 | 0.301 | 1.07 | 1.04 [0.95, 1.12] | 1.00 [0.93, 1.12] |
| H3K9me3 | 17 | 1 kb | 0.881 | 0.513 | 0.526 | 0.528 | 0.487 | 0.466 | 0.519 | 0.93 | 0.90 [0.73, 1.10] | 0.90 [0.78, 1.16] |
| H3K9me3 | 17 | 5 kb | 0.957 | 0.674 | 0.674 | 0.646 | 0.574 | 0.543 | 0.601 | 0.74 | 0.74 [0.60, 1.04] | 0.81 [0.64, 1.20] |
| H3K27me3 | 16 | 25 bp | 0.767 | 0.187 | 0.281 | 0.316 | 0.330 | 0.305 | 0.335 | 1.33 | 1.11 [1.08, 1.15] | 1.03 [0.89, 1.11] |
| H3K27me3 | 16 | 1 kb | 0.924 | 0.315 | 0.432 | 0.463 | 0.447 | 0.448 | 0.489 | 1.28 | 1.03 [0.98, 1.06] | 0.97 [0.78, 1.06] |
| H3K27me3 | 16 | 5 kb | 0.976 | 0.401 | 0.535 | 0.536 | 0.509 | 0.530 | 0.565 | 1.23 | 0.94 [0.82, 1.04] | 0.94 [0.73, 1.05] |
| H3K36me3 | 22 | 25 bp | 0.912 | 0.487 | 0.644 | 0.643 | 0.707 | 0.718 | 0.713 | 2.07 | 1.31 [1.12, 1.57] | 1.31 [1.16, 1.42] |
| H3K36me3 | 22 | 1 kb | 0.978 | 0.707 | 0.806 | 0.785 | 0.818 | 0.832 | 0.832 | 1.70 | 1.08 [0.90, 1.28] | 1.21 [0.90, 1.45] |
| H3K36me3 | 22 | 5 kb | 0.994 | 0.787 | 0.872 | 0.840 | 0.861 | 0.877 | 0.876 | 1.55 | 0.92 [0.80, 1.13] | 1.15 [0.81, 1.45] |
| H4K20me1 | 3 | 25 bp | 0.847 | 0.331 | 0.337 | 0.397 | 0.401 | 0.388 | 0.493 | 1.16 | 1.14 [1.09, 1.23] | 1.01 [0.98, 1.05] |
| H4K20me1 | 3 | 1 kb | 0.954 | 0.520 | 0.555 | 0.590 | 0.592 | 0.519 | 0.658 | 1.20 | 1.10 [1.03, 1.29] | 1.01 [0.97, 1.08] |
| H4K20me1 | 3 | 5 kb | 0.986 | 0.608 | 0.664 | 0.674 | 0.674 | 0.589 | 0.731 | 1.21 | 1.03 [0.89, 1.29] | 1.00 [0.92, 1.12] |
| H3K4me1 | 18 | 25 bp | 0.841 | 0.280 | 0.365 | 0.366 | 0.345 | 0.457 | 0.399 | 1.13 | 0.96 [0.91, 1.07] | 0.96 [0.76, 1.14] |
| H3K4me1 | 18 | 1 kb | 0.950 | 0.399 | 0.572 | 0.487 | 0.458 | 0.613 | 0.536 | 1.12 | 0.77 [0.63, 0.94] | 0.94 [0.63, 1.19] |
| H3K4me1 | 18 | 5 kb | 0.981 | 0.467 | 0.676 | 0.560 | 0.533 | 0.716 | 0.642 | 1.15 | 0.68 [0.50, 0.86] | 0.94 [0.56, 1.22] |
| sharp active marks | 8 to 30 | 25 bp | 0.944 | 0.561 | 0.689 | 0.608 | 0.650 | 0.720 | 0.730 | 1.30 | 0.87 [0.27, 1.28] | 1.14 [0.70, 2.05] |
| sharp active marks | 8 to 30 | 5 kb | 0.993 | 0.721 | 0.793 | 0.702 | 0.736 | 0.829 | 0.840 | 1.06 | 0.78 [0.38, 1.30] | 1.14 [0.53, 2.72] |

Rank correlation and squared error, and the 200 bp rows, are in `nearest_per_assay.tsv`. They do not
change the reading. Two facts from them: (1) on H3K9me3 at 5 kb the mean of the 5 nearest has a
rank correlation of 0.62 against 0.52 for the plain average and 0.47 for the model; (2) the squared
error of a single track is above that of the plain average on almost every mark, because a single
track has its own depth and scale.

## 4. Per mark

| mark | is the signal in a same-assay training track? | evidence at 5 kb (Pearson; per experiment in the order of `nearest_per_target.tsv`) |
|---|---|---|
| H3K9me3 | Yes, in part, and the model alone does not use it. | Nearest cell type against plain average: 0.62 against 0.63, 0.79 against 0.67, 0.61 against 0.42. Model: 0.60, 0.67, 0.36. The nearest cell type is the best single cell type in all 3 experiments. It beats the model in all 3 and the plain average in 2 of 3. The blend recovers a part in 2 of 3 (0.73, 0.75, 0.32). |
| H3K27me3 | No. Every training cell type is near or below the plain average. | Best single with hindsight against plain average: 0.57 against 0.56, 0.60 against 0.51, 0.44 against 0.46. Only 4 of 48 single tracks beat the plain average. The mean of the 5 nearest beats it in 1 of 3 (0.64 against 0.51). |
| H3K36me3 | No. The plain average is the best same-assay predictor. | Best single with hindsight against plain average: 0.83 against 0.85, 0.85 against 0.81, 0.94 against 0.92. Only 4 of 66 single tracks beat the plain average. The model is level with both. |
| H4K20me1 | No, with 3 training cell types only. | Best single with hindsight against plain average: 0.66 against 0.73, 0.67 against 0.66, 0.67 against 0.63. This test has little power here. |
| H3K4me1 | Yes, and the model already uses at least as much. | Best single with hindsight against plain average: 0.80 against 0.60, 0.53 against 0.46, 0.70 against 0.54. Model: 0.81, 0.60, 0.74. The nearest cell type by the nearness rule is the best one in only 1 of 3. |
| sharp active marks (reference) | Yes, and the model beats the best single track. | Best single 0.79, plain average 0.74, model 0.83. |

## 5. What this means, as a proposal

1. H3K9me3 is the one mark where a cheap gain is on the table: the model alone is below the
   nearest training cell type at domain scale. The existing blend already moves in this direction.
   A direct fix is to give the model the nearest cell types' tracks of the target assay as inputs,
   beside the mean over all training cell types that it receives today.
2. For H3K27me3, H3K36me3 and H4K20me1, more same-assay neighbor information cannot pay, because
   no neighbor holds the signal. A gain must come from the validation cell type's other assays
   (the cross-assay path of the model), or it is out of reach with this training set.
3. For H3K4me1 the model is already past the same-assay bound. The room to the ceiling (0.27 at
   5 kb) is cross-assay room.
These are directions from 3 experiments per mark and one model run. The per-experiment spread is
large (see the brackets).

## 6. Checks and what is not determined

- Check of the script: `nearest.py` recomputes the plain average from the same files, and it agrees
  with the plain average of `RESULT.md` on all 27 experiments, 4 scales (largest difference
  0.00006 in correlation, 0.05% in squared error; `nearest_check.tsv`). The script was also tested
  against the reference measures on mock data before the job ran.
- The nearness list was taken from the ridge regression's records and not recomputed. It ranks by
  ontology first and by chr21 similarity second. Another nearness rule can give another cell type.
- The best single cell type is chosen on the truth. Its values are optimistic.
- A single track's own read noise lowers its correlation, most at 25 bp. A cell type that ties the
  plain average at 25 bp may hold signal that the noise hides. The verdicts use the 5 kb rows.
- The test covers same-assay tracks only. It does not measure how much of the signal is in the
  validation cell type's other assays. That is the open half of the question for H3K27me3,
  H3K36me3 and H4K20me1.
- For H3K27ac the mean of the 5 nearest is poor (Pearson 0.30 to 0.37, squared error 84 at 25 bp),
  which points to one training track with a far larger scale. I did not find which one.
- Three experiments per mark; no noise over seeds or chromosomes.

Compute for this test: 8.0 CPU-h reserved, 2.0 CPU-h used (`JOBS.tsv`, `sacct`). The job completed.

**TL;DR:** Only H3K9me3 has a training cell type that holds the target's cell-type-specific signal
and that the model alone fails to use (nearest cell type 0.67, model 0.54, plain average 0.57 at
5 kb). For H3K27me3, H3K36me3 and H4K20me1 no training cell type beats the plain average in a
consistent way, so the signal is not in the same-assay tracks. For H3K4me1 such a cell type exists
and the model already matches it. No same-assay source covers more than about a third of the
distance to the ceiling.
