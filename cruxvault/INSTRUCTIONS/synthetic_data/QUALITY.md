# Quality check (version 2): does a synthetic track look like a real one at the same settings?

A synthetic set must pass this check before any training run. The check is
`tools/t412/realism2.py`, with two helper checks: `tools/t412/noisefit.py check` (count model)
and `tools/t412/qc2_effects.py score` (covariate effects). The job script is
`tools/t412/realism2_job.sh` (Solar, CPU only). The check uses chromosome 21.

Version 1 compared every synthetic track with all real tracks of its assay, pooled over
depth, read length and run type. A deep real track and a shallow synthetic track then differ
for a reason that has nothing to do with realism. Version 2 compares synthetic tracks with
real tracks at the same depth. It compares the two sets of tracks as distributions, one
measurement at a time. Real data must pass it at the 0.90 target (PI ruling, 2026-12-10).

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
- Gated track: a synthetic track inside the real support, or a track at the nearest real
  settings. The check relaxes a run type with too few real rows to the class's most common run
  type, and a read length outside the class range to the nearest end of that range. A track
  deeper than the class range is thinned like every other track. Such tracks are flagged
  "nearest settings". A track shallower than the class range is "extrapolated": it is scored
  and reported, but it does not count toward the gate.

## The checks (layers), per assay

1. Validity. Counts are non-negative integers with no missing values. Each chromosome has its
   full length. Every covariate is in the real vocabulary. No track is a byte copy of a real
   track.
2. Matched depth. All tracks of the assay, synthetic and real, are thinned at random (each read
   kept with a fixed probability) to one depth, the set depth. The set depth is the lower of two
   values: the 10 % quantile of the assay's real training depths, and the depth of the
   shallowest synthetic track. A real track shallower than the set depth leaves the real set.
3. Measurements, per track, at the set depth. Structure: autocorrelation at 25 bp, 100 bp,
   1 kb, 10 kb and 100 kb; the share of reads in the top 1 % of bins; the GC slope; the
   mappability slope. Count distribution: the Wasserstein-1 distance (the mean absolute gap
   between two quantile functions) of log(1 + CPM) at 25 bp and at 1 kb, as the median over the
   real tracks of other cells. Correlation: the Pearson correlation of log(1 + CPM) at 1 kb, as
   the median over the real tracks of other cells. A real track is measured against the other
   real tracks.
4. Diversity (report only). The spread across tracks of the peak height and of the
   background, synthetic against real.
5. Count model. Per stratum of local mean count: the variance-to-mean ratio and the zero
   fraction. Reference: the 5th to 95th percentile over real training base tracks of the
   assay. An assay passes when at least 80 % of its grid points with data lie inside.
6. Covariate effects. For a pair of views of one library that differ in one setting (depth,
   deduplication, MAPQ 0, read length, run type): the change of each statistic from parent to
   view. Reference: the same change in real pairs of training experiments (5th to 95th
   percentile). A setting with fewer than 3 real or 3 synthetic pairs in a class is "not
   testable".

## Pass rules

- One measurement. The set distance is the Wasserstein-1 between the synthetic tracks' values
  and the real tracks' values. The margin comes from real-against-real variation: the pooled
  tracks are split at random into two sets of the same sizes (2000 splits, or all splits when
  there are fewer). The p value is the share of splits that are at least as far apart as the
  observed sets. In every split, the two relational measurements (Wasserstein-1 and
  correlation) are measured again against that split's real side. If this is not done, real
  tracks look farther apart than new tracks, and correct sets fail too often.
- Many measurements. A min-p adjustment over the 11 measurements keeps the chance that a real
  set fails any of them at alpha = 0.10. A measurement fails when its adjusted p is at most
  0.10. For tracks that come from the same population, the pass rate is at least 0.90 for every
  set size and every number of real cells.
- Not testable. A set too small to fail in any split (for example, one track against 15) is
  "not run".
- One assay: it passes when validity, every structure, count-distribution and correlation
  measurement, and the count model pass.
- The set (the gate), in this order:
  - "uncalibrated" when any of the three calibrations below is outside its band;
  - else "incomplete" when an input is missing, a high-weight assay has fewer than 16 gated
    tracks, or a covariate cell inside the real support has under 80 % gated tracks;
  - else "pass" when every high-weight assay passes and no wired setting fails its
    covariate-effect check (a "not testable" setting is listed, not failed);
  - else "fail".

## Calibration: does the check pass real tracks at the nominal rate?

The check is calibrated on real tracks that it did not use as reference. The band is a pass
rate of 0.80 to 0.97 (nominal 0.90).

- Training sets: for each high-weight assay, 25 random sets of half its training cells (at most
  16) are tested as if they were synthetic, against the other cells. The only free setting,
  alpha, was chosen on these sets only (0.10).
- Val sets: the `in_eic = val` tracks of each assay, tested once against all training cells.
  Val has 1 to 3 tracks per assay, so only 4 of 21 val sets are large enough to test.
- Result: held-out real sets pass at 0.892 (standard error 0.022, 204 sets): "calibrated".
  Per measurement, the pass rate is 0.89 to 0.93 (standard error about 0.02). The correlation
  passes at 0.932. With the earlier per-track interval rule it passed at 0.758, and a 16-track
  real set passed at only 0.603.
- Power: sets of real tracks of another high-weight assay must fail. They failed at 0.923
  (168 sets). Every pair across assay classes failed. Similar marks did not fail: H3K27ac and
  H3K4me1 pass as each other, and H3K36me3 and H3K27me3 pass as H3K4me1.
- Count model: "calibrated". Covariate effects: "calibrated".

Results: `cruxvault/results/t412_qc2_sets/` (`CALIBRATION_S.md`). With the set rule, v4_small
passes 3 of 8 high-weight assays and v5_small passes 0 of 8. Both gates are "incomplete",
because DNase-seq has only 10 synthetic tracks.

## Outputs per synthetic set

`qc2.json` (all layers), `qc2_tracks.tsv` (one row per track) and `QC2.md`. The last four lines
of `QC2.md` give the ungated share, the three calibrations, the assays passing, and the gate.
Earlier results (per-track rule): `cruxvault/results/t412_qc2_baseline/` and
`cruxvault/results/t412_qc2_repair/`.
