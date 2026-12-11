# Quality check (version 2): does a synthetic track look like a real one at the same settings?

A synthetic set must pass this check before any training run. The check is
`tools/t412/realism2.py`, with two helper checks: `tools/t412/noisefit.py check` (count model)
and `tools/t412/qc2_effects.py score` (covariate effects). The job script is
`tools/t412/realism2_job.sh` (Solar, CPU only). The check uses chromosome 21.

Version 1 compared every synthetic track with all real tracks of its assay, pooled over
depth, read length and run type. A deep real track and a shallow synthetic track then differ
for a reason that has nothing to do with realism. Version 2 compares each synthetic track with
real tracks at the same settings.

## Real data used

- Real tracks: the EIC table `eic_v1_3_2_c3`, uniform layer, `in_eic = train` only. The 15
  experiments of the paired-end fold are removed. Base tracks and their knob views (the
  depth, deduplication, MAPQ, crop and single-end views made from the same reads) are used.
- High-weight assay: an assay with 10 or more training cells. There are 8: chipseq-control,
  H3K4me3, H3K27ac, DNase-seq, H3K36me3, H3K4me1, H3K9me3, H3K27me3.
- Real support: a synthetic track is inside the real support when the real training rows of
  its assay class have (1) at least 3 rows with its run type, (2) a read-length range that
  contains its read length, and (3) a depth range that contains its depth. Lab and platform
  are not part of the support.
- Gated track: a synthetic track inside the real support. A track outside it is
  "extrapolated". It is scored and reported, but it does not count toward the gate.
- Known gap: a covariate cell with no real track at its exact settings must be checked against
  real tracks at the nearest settings (run type and read length relaxed, depth matched), and
  flagged as such. The current check does not do this yet. It marks such tracks as
  extrapolated.

## The checks (layers), per assay

1. Validity. Counts are non-negative integers with no missing values. Each chromosome has its
   full length. Every covariate is in the real vocabulary. No track is a byte copy of a real
   track.
2. Structure statistics. Autocorrelation at 25 bp, 100 bp, 1 kb, 10 kb and 100 kb; the share
   of reads in the top 1 % of bins; the GC slope; the mappability slope. Reference: a 90 %
   prediction interval at the track's own settings. A least-squares fit over the real rows
   gives the centre (assay, log2 depth, 1 / read length, run type, deduplication, MAPQ 0).
   Leave-one-experiment-out residuals give the width.
3. Count distribution (matched marginals). The Wasserstein-1 distance, i.e. the mean absolute
   gap between two quantile functions, of log(1 + CPM) at 25 bp and at 1 kb. Reference: real
   base tracks of the assay, thinned at random to the synthetic track's depth (each read kept
   with a fixed probability). The synthetic track is thinned to the same depth level. The
   real-against-real distances at that level give the range. KS distance, zero fraction and
   quantiles are reported only.
4. Correlation. Pearson correlation of log(1 + CPM) at 1 kb with real tracks of other cells,
   each at its depth view nearest the synthetic depth (within 0.5 log2). Range: the same
   correlation between real cells. A value above the range means a track that is too close to
   the Average (too clean). A value below it means lost signal.
5. Diversity (report only). The spread across tracks of the peak height and of the
   background, synthetic against real.
6. Count model. Per stratum of local mean count: the variance-to-mean ratio and the zero
   fraction. Reference: the 5th to 95th percentile over real training base tracks of the
   assay. An assay passes when at least 80 % of its grid points with data lie inside.
7. Covariate effects. For a pair of views of one library that differ in one setting (depth,
   deduplication, MAPQ 0, read length, run type): the change of each statistic from parent to
   view. Reference: the same change in real pairs of training experiments (5th to 95th
   percentile). A setting with fewer than 3 real or 3 synthetic pairs in a class is "not
   testable".

## Pass rules

- One statistic: let n be the number of gated tracks of the assay and m the number of gate
  statistics. The statistic passes when at least need(n, m) tracks fall inside the 90 % real
  interval. need(n, m) is the largest c with P(Binomial(n, 0.9) >= c) >= 1 - 0.10 / m.
- One assay: it passes when validity, every structure, count-distribution and correlation
  statistic, and the count model pass.
- The set (the gate), in this order:
  - "uncalibrated" when any of the three calibrations below is outside its band;
  - else "incomplete" when an input is missing, a high-weight assay has fewer than 16 gated
    tracks, or a covariate cell inside the real support has under 80 % gated tracks;
  - else "pass" when every high-weight assay passes and no wired setting fails its
    covariate-effect check (a "not testable" setting is listed, not failed);
  - else "fail".

## Calibration: does the check pass real tracks at the nominal rate?

The check is calibrated on real tracks that it never used. The band is an assay-level pass
rate of 0.80 to 0.97 (nominal 0.90).

- Tuning, training rows only: 5 folds over training cells. Each fold is scored against the
  other 4. One common per-track coverage is chosen for all statistics. Result: per-track
  coverage 0.90, cross-validated assay pass rate 0.923 over 13 assays (240 tracks).
- Held-out check: the `in_eic = val` pooled base tracks, scored once against the training
  reference. 36 val tracks remain after the fold is removed, and 27 of them are gated.
  No assay has 3 or more gated val tracks, so the assay-level pass rate is not measurable
  (n = 0 assays). The code reports this case as "too strict". The correct reading is
  "not measured".
- Per-statistic coverage of the 27 gated val tracks (nominal 0.90; binomial standard error
  0.058): structure statistics 0.815 to 0.926; Wasserstein-1 at 25 bp 0.950 and at 1 kb 0.900
  (20 tracks); correlation 0.704. The correlation interval is too narrow: 0.704 is 3.4
  standard errors below 0.90. The other statistics are within 1.5 standard errors of 0.90.
- Count model: "calibrated" (0.967, on resampled 2-track subsets of 10 val assays; standard
  error about 0.06, so this is weak evidence).
- Covariate effects: "calibrated" (0.917 of 12 testable assay-class cells, 191 val pairs).
  Control, DNase-seq and run type were not testable.

Consequence: until the val calibration is measurable and inside the band, every set gets
the gate "uncalibrated". The repair must change only the interval construction, using
training folds, and then rerun the held-out check once.

## Outputs per synthetic set

`qc2.json` (all layers), `qc2_tracks.tsv` (one row per track) and `QC2.md`. The last four lines
of `QC2.md` give the ungated share, the three calibrations, the assays passing, and the gate.
First results: `cruxvault/results/t412_qc2_baseline/` (`CALIBRATION.md`, `SUMMARY.md`).
