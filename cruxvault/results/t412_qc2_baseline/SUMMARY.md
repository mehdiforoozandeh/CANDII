# QC v2 first results: calibration, and the old sets v4_small and v5_small

Check: `tools/t412/realism2.py` at git ddbb44b0, chromosome 21, seed 0, Solar Slurm jobs
513325 (calibrate), 513326 and 513327 (covariate effects of each set), 513328 and 513329
(score each set). Count model: `cruxvault/results/t412_noise/countmodel_<set>.json`.

## Calibration

- Tuning on training folds: per-track coverage 0.90, cross-validated assay pass rate 0.923
  (13 assays, 240 tracks).
- Held-out val check: 36 val tracks after the fold is removed, 27 gated. No assay has 3 or
  more gated val tracks. The assay-level pass rate is therefore not measured (n = 0). The
  code maps this case to "too strict". The verdict line in `CALIBRATION.md` says "too
  strict", but the correct reading is "not measured".
- Per-statistic val coverage (27 tracks, nominal 0.90, binomial standard error 0.058):
  structure statistics 0.815 to 0.926; Wasserstein-1 0.950 (25 bp) and 0.900 (1 kb), 20
  tracks; correlation 0.704 (19 of 27), 3.4 standard errors below 0.90. The correlation
  interval is too narrow. The other statistics are within 1.5 standard errors of 0.90.
- Count model "calibrated" (0.967, weak: standard error about 0.06). Covariate effects
  "calibrated" (0.917 of 12 cells). Control, DNase-seq and run type were not testable.

## The two old sets, side by side

| | v4_small | v5_small |
|---|---|---|
| old QC (pooled), assays passing checks 1 to 3 | 8 of 27 | 3 of 27 |
| QC v2, high-weight assays passing | 1 of 8 (H3K4me1) | 1 of 8 (H3K4me3) |
| QC v2, all assays passing | 5 of 27 | 3 of 27 |
| tracks scored / gated | 176 / 90 | 176 / 90 |
| ungated share | 0.489 (87 extrapolation cells) | 0.489 (89 extrapolation cells) |
| extrapolated by run type / read length / depth | 61 / 15 / 10 | 61 / 15 / 10 |
| high-weight assays failing structure or count distribution | 7 of 8 | 4 of 8 |
| high-weight assays failing the count model | 1 of 8 | 6 of 8 |
| high-weight assays failing correlation | 0 of 8 | 0 of 8 |
| read-length effect | fail | fail |
| depth, dedup, MAPQ effects | not testable (no arm views) | not testable |
| gate | uncalibrated | uncalibrated |

Failing structure and count-distribution statistics, high-weight assays:

- v4_small: short-range autocorrelation (25 bp to 1 kb) in DNase-seq, H3K27ac, H3K27me3 and
  H3K9me3; acf 1 kb and 10 kb in H3K36me3; acf 100 kb in DNase-seq and chipseq-control; GC
  slope in DNase-seq and H3K27me3; top-1 % share in H3K4me3; Wasserstein-1 at 1 kb in
  DNase-seq.
- v5_small: acf 25 bp to 100 kb in H3K9me3; acf 1 kb to 100 kb in chipseq-control; acf 1 kb
  in H3K27ac; GC slope and Wasserstein-1 at 1 kb in DNase-seq; Wasserstein-1 at 25 bp and
  1 kb in chipseq-control.

## How to read these numbers

- No gate verdict is final. The gate is "uncalibrated" for both sets, because the held-out
  calibration was not measurable. Even with a calibrated check, both sets would be
  "incomplete": every high-weight assay has 5 to 15 gated tracks, below the required 16.
- With 5 to 15 gated tracks, need(n, m) is low, so a single assay pass is weak evidence.
  The differences between the sets (structure failures 7 against 4; count-model failures 1
  against 6) have no noise floor yet: there is one seed per set and no replicate set.
- The correlation layer passed everywhere, but its real range is wide (for example
  H3K36me3 -0.03 to 0.79), and the val coverage shows the interval is miscalibrated.
- Half of the tracks are extrapolated, mostly by run type (setups with fewer than 3 real
  training rows of that run type in the class). The nearest-settings comparison for such
  cells is not implemented in the check yet, so these tracks do not enter the gate.
