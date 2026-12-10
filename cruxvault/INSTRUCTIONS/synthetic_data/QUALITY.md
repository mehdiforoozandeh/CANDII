# Quality checks: does a synthetic track look like a real one?

A synthetic set must pass these checks before any GPU training. They run on CPU in minutes
(`tools/t412/realism.py`, plus the older `tools/t412/synth_gate.py`). The reference is the real
training tracks of the same assay, with the paired-end fold excluded.

## 1. Count distribution (CDF)

For each assay, compare the distribution of counts per million reads per bin, at 25 bp and at
1 kb, between synthetic and real tracks.

- Statistic: the Kolmogorov-Smirnov (KS) distance, i.e. the largest gap between two CDFs, of
  each synthetic track against each real track.
- Reference range: the KS distances of real tracks against each other (same assay).
- Pass: the median synthetic-vs-real KS distance is inside the real-vs-real range (at or below
  its 90th percentile).
- Also reported: the zero fraction, and the quantiles q50, q90, q99, q99.9 of each CDF.

## 2. Aggregate profiles

- Autocorrelation at lags of 25 bp to 100 kb (peak width and domain length).
- Top-1% share: the fraction of all reads in the top 1% of bins (signal concentration).
- GC curve: mean count by GC bin (GC bias).
- Mappability curve: mean count by mappability stratum (read-length and paired-end effects).
- Pass: each statistic inside the real tracks' range for that assay (from the 10th to the 90th
  percentile).

## 3. Correlation with real tracks

- Statistic: Pearson correlation of log(1 + CPM) at 1 kb of each synthetic track with each real
  track of the same assay.
- Reference range: the same correlation between pairs of real tracks of that assay (different
  cells).
- Pass: the median synthetic-vs-real correlation is inside the real-vs-real range. A median
  above the range means the synthetic tracks are too close to the Average (too clean, no
  library variation). A median below it means the transforms destroyed the signal.

## 4. Covariate contrasts

For two views of one synthetic library that differ in one covariate (for example 36 bp
single-end against 100 bp paired-end), the log ratio of counts per mappability stratum and the
change of peak sharpness must match the same contrast between real views of one experiment
(the augmented views and the covariate study).

## Report

One table per synthetic set: rows are assays, columns are the checks, cells are pass or warn
with the value against the real range. A set goes to training only if every high-weight assay
(the blind assays and the assays with 10 or more training cells) passes checks 1 to 3.
