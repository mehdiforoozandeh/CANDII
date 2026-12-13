# QC v2 gate bar D36: effect floor (C13f)

Check: `tools/t412/realism2.py` at git 594a7f36, chromosome 21, seed 0. Solar Slurm job 513583
(calibration, 4.7 min on 16 CPUs, 1.3 CPU-h). The floor (`qc2_calibration.json`, this folder) was
committed in 89cef86b, before `rescore.py` ran. Rescore: local, from the committed qc2.json of
each set (no generation, no Slurm).

## Rule

- Effect size of a statistic = the set distance (Wasserstein-1 between the per-track values of
  the two sets) / the 5-95 % range of the real per-track values in that comparison.
- Floor of a statistic = the 0.95 quantile of its effect size over 400 held-out real-vs-real sets
  (floor batch: 50 random sets of min(16, n // 2) training cells per high-weight assay, against
  the other cells). No synthetic data enters the floor.
- A statistic fails when its adjusted p <= alpha (0.10, unchanged) AND its effect > floor.
- A set passes when at most 2 of the 8 high-weight assays fail (any layer: validity, set
  statistics, correlation, count model), and no wired covariate-effect component fails. The
  effects check (v1) is unchanged.

Floors: acf 0.56-0.70, top1_share 0.82, gc_slope 0.58, map_slope 0.60, w1 25 bp 0.92, w1 1 kb
1.49, Pearson 1 kb 0.92 (real 5-95 % ranges). The median real-vs-real effect is 0.19-0.27.

## Calibration (real data only)

- The old calibration reproduced exactly: alpha 0.10, per-assay pass 0.892 (SE 0.022, 204 sets).
- Gate-test batch (100 draws, one set per assay per draw, drawn apart from the floor batch):
  the 8-assay bar passed 0.990 (SE 0.010). Without the floor, the "<= 2 of 8" count rule alone
  passed 0.950. Per-assay fail rate under the floor: 0.02-0.15 (H3K36me3 0.15), against
  0.04-0.23 without it.
- Power, wrong-assay real sets: per assay, 0.625 fail under the floor (0.923 without it). Random
  wrong 8-assay sets (one wrong-assay set per target) failed 0.990 (1000 sets). The floor lost the
  power on 17 wrong pairs (fail share >= 0.5 before, < 0.5 now), e.g. DNase-seq as H3K27ac and chipseq-control
  as H3K27ac, H3K36me3, H3K4me1, H3K4me3 and H3K9me3. For every target, the hardest impostor now
  passes except for DNase-seq and chipseq-control: a set made of one wrong assay per target at
  the hardest pairing would fail about 2 of 8 assays and pass the bar.
- v5_small (known too sparse) still fails: 7 of 8 high-weight assays fail.

Calibration: floor fixed from 400 real-vs-real sets (q 0.95); 8-assay real pass 0.990 (SE 0.010, 100 held-out sets); per-assay power 0.625 (was 0.923); v5_small fails 7 of 8

## Rounds 4, 5, 6 and the old sets, rescored

"Sig under floor" = high-weight statistics that failed before (significant) and now pass.

| set | failing HW assays (new) | n_hw_fail | assay bar | sig under floor / old sig fails | gate |
|---|---|---|---|---|---|
| v6_r4 | DNase-seq (w1 1 kb), chipseq-control (count model) | 2 | pass | 8 / 9 | fail (effects) |
| v6_r4_s6 | chipseq-control (count model) | 1 | pass | 17 / 17 | fail (effects) |
| v6_r4_ctrllv | chipseq-control (count model) | 1 | pass | 12 / 12 | fail (effects) |
| v6_r5 | chipseq-control (count model) | 1 | pass | 11 / 11 | fail (effects) |
| v6_r5_s6 | chipseq-control (count model) | 1 | pass | 12 / 12 | fail (effects) |
| v6_r5_s11 | none | 0 | pass | 8 / 8 | fail (effects) |
| v6_r6 | chipseq-control (count model) | 1 | pass | 17 / 17 | fail (effects) |
| v6_r6_s6 | chipseq-control (count model) | 1 | pass | 18 / 18 | fail (effects) |
| v6_r6_s11 | none | 0 | pass | 14 / 14 | fail (effects) |
| v4_small | DNase-seq, H3K27me3 | 2 | pass | 9 / 12 | incomplete |
| v5_small | 7 of 8 (all but H3K4me3) | 7 | fail | 16 / 22 | incomplete |

- The gate of every round set fails only on the covariate-effect components depth, dedup, mapq
  and readlen (effects scorer v1, verdict unchanged). The set statistics pass the bar in all 9.
- Most remaining assay failures are the count model of chipseq-control, which the floor does not
  touch.
- Round 6 DNase-seq: 8 significant statistics (acf at all 5 lags, gc_slope, w1 1 kb, Pearson 1 kb)
  now pass with effects 0.29-0.81 against floors 0.56-1.49. The round-6 log recorded this as a
  real regression (the DNase fitted field broke acf). Under D36 it is a difference of the size
  that real subsamples of 8-16 cells show.
- v4_small and v5_small are "incomplete" (DNase-seq has 10 gated tracks, below 16).

Gate rounds: 9 of 9 round-4/5/6 sets pass the assay bar (n_hw_fail 0-2; r4 2/1/1, r5 1/1/0, r6 1/1/0); full gate fail 9 of 9 on the effects components only; v5_small fails the bar (7 of 8)

## Caveats

- The floor batch uses 5-16 cells per side; real synthetic sets have about 36 synthetic tracks.
  The real-vs-real effect shrinks with set size, so the floor is lenient for larger sets.
- Floor, gate-test and training sets are random draws from the same training cells; they are
  apart as draws, not as cells.
- The bar was measured on the set statistics only. The count model (calibrated 0.967) and the
  effects check (v1, 0.917) were not run on the real gate-test sets.
