# Cross-cell statistics as model inputs: result

Status on 2026-12-19: the code, the tests and the decision rule exist. No score exists yet. The
decision rule below was committed before any score was read.

## The question

The model receives one cross-cell input per 25 bp position and per assay: the average of the
training tracks of that assay over the other training cell types. The PI asked whether a second
statistic of the same values adds value. Two variants are tested, each with one training run
(seed 0) of the unchanged recipe (20,000 steps):

- Variant A: mean and standard deviation across the other training cell types.
- Variant B: median and interquartile range (the 75th percentile minus the 25th percentile) across
  the other training cell types. The median replaces the mean.

## What was changed

- `tools/minicandi/cross_stats.py` (new file): the configuration key `cross_cell_stats`
  (`mean_std` or `median_iqr`), the builder of the statistics files, and the reader.
- `tools/minicandi/dataset.py`, lines 283, 735 to 736 and 1372 to 1378: with the key set, a window
  carries `avg` (mean or median) and `avg_spread` (standard deviation or interquartile range).
- `tools/minicandi/rungs/unet.py`, lines 131, 240 to 253 and 424 to 426: with the key set, the model
  has one more input reader, Linear(1, 8), on log(1 + spread), added to the per-assay features beside
  the reader of the average. It has 16 parameters. Its weights start at zero and its construction
  does not draw random numbers, so the other weights start exactly as in the unchanged model.
- `tests/test_minicandi_cross_stats.py` (new file): 7 tests.

The three rules of the existing average input hold for the new channels, and the code checks them:

1. The target cell type is left out of its own statistic. The existing average does this in
   `OnionDataset.average` (`tools/minicandi/dataset.py`): it reads the sum over all listed training
   experiments and subtracts the experiment of the window's own cell type. The new reader removes
   the same experiment. For the standard deviation it subtracts the experiment's square from a
   stored sum of squares. For the median and the quartiles it uses three stored order statistics
   (values at fixed ranks in the sorted list) per quartile; removing one value shifts the sorted list
   by one place above that value, so the result is exact. The tests compare both with a direct
   computation from the single tracks.
2. Training experiments only. The set of experiments is the list stored in the file of the existing
   average. The reader refuses a list with an experiment that is not a training track.
3. Same normalized space. The values are read counts times one million divided by the library
   depth, as for the average. The model applies log(1 + x) to each channel, as for the average.

With the key absent, nothing is built and no window changes: the bit-exactness gate
(`python tools/golden.py check`) gave 0 ULP, and the tests show equal weights, equal windows and,
for Variant A at the start of training, equal outputs.

## Decision rule (fixed before any score)

Data: the 43 validation experiments that have a model prediction; chromosomes 8 and 21 (see
Deviations); the model alone (no blend with the ridge regression); each track rendered at the
experiment's recorded processing. Baseline: the unchanged model, seeds 0, 1 and 2, same code path.

Measures per experiment: (1) the Pearson correlation of the rendered track with the measured track
at 25 bp; (2) the same after averaging both over blocks of 1 kb; (3) the squared error at both
resolutions.

For a set of experiments and one measure: the baseline value is the mean over the three seeds of
the mean over the experiments. The seed noise is the standard deviation (n - 1 form) of the three
per-seed means. The gain of a variant is its mean over the experiments minus the baseline value.
The change in squared error is the geometric mean over the experiments of the ratio of the variant's
squared error to the mean squared error of the three seeds.

A variant **adds value** if all of the following hold:
1. On all 43 experiments, its gain in correlation at 25 bp is above 2 times the seed noise.
2. In no mark group (sharp active, broad active, other acetylation and H2A.Z, repressive,
   accessibility) does it lose more than 2 times that group's seed noise in correlation, at 25 bp or
   at 1 kb.
3. In no mark group does its squared error rise by more than 5%, at 25 bp or at 1 kb.

A variant **harms** if, on all 43 experiments, it loses more than 2 times the seed noise in
correlation at 25 bp, or its squared error at 25 bp rises by more than 5%. Otherwise the verdict is
**no measured value**. Each variant has one seed, so each verdict is a direction, not a measured
gain. A secondary table gives the paired difference to baseline seed 0 (same starting weights and
same order of training windows) with its standard error over experiments.

## Deviations from the brief

- Scoring uses chromosomes 8 and 21, not chromosomes 1, 8 and 21. Chromosome 1 more than doubles
  the prediction cost, and the cap of 230 CPU-h (reserved time) does not hold two training runs
  plus predictions on three chromosomes. The embedding probe made the same choice.
- The projected board score is not computed yet (see the last section).

## Tables, proposal, next steps

To be written when the scores exist.
