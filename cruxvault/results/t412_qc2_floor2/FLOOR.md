# QC v2 gate bar D37: floor quantile by a real-only rule (C13g)

**The bar changed after one scoring.** The rounds 4-6 sets were first scored under the D36 floor
(quantile 0.95; `results/t412_qc2_floor`, frozen). The PI then ruled D37: choose the quantile by
a real-only rule. This folder holds that second bar and the one rescore under it.

Check: `tools/t412/realism2.py refloor` at git 880b2c8b. Input: the committed D36 calibration
(`../t412_qc2_floor/qc2_calibration.json`, Solar job 513583, chr21, seed 0). The refloor reads its
stored real events; it reloads no track and runs no Slurm job. The new floor
(`qc2_calibration.json`, this folder) was committed in 0ced9f5c, before `rescore.py` ran.

## Rule (D37)

- Floor values: the q quantile of the effect over the same 400 real-vs-real floor-batch sets.
- Tuning batch: the 25 training draws, i.e. real sets apart from the floor and gate-test batches.
  Draw i of every assay forms 8-assay set i.
- Grid q = 0.00, 0.05, ..., 0.95, 0.99. The chosen q gives the tuning pass rate closest to 0.90.
  A tie goes to the lowest q, because equal real pass with a lower floor gives more power.
- The gate-test batch (100 draws) only confirms the choice. alpha (0.10) and "<= 2 of 8" are
  unchanged.

## Result

- The rule chose q = 0.00. Floors became 0.040-0.067 (real 5-95 % ranges), against 0.56-1.49
  at q 0.95. The median real-vs-real effect is 0.19-0.27, so this floor removes almost nothing.
- The 0.90 target cannot be reached by the floor. The floor can only remove failures, so the
  lowest pass rate is the pass rate without a floor. Tuning batch: 0.960 for every q <= 0.70,
  1.000 for q >= 0.75. Gate-test batch: 0.950 for q <= 0.85, 0.970 at q 0.90, 0.990 at q 0.95.
  To reach 0.90 needs another knob (alpha, or the count of failing assays).
- Confirmation (gate-test batch, 100 held-out 8-assay sets): pass 0.950 (SE 0.022). Failing
  assays per set: 0 in 42, 1 in 33, 2 in 20, 3 in 5. Per-assay fail rate 0.04-0.23 (H3K36me3
  0.23). This is the same as the bar without a floor.
- Power, wrong-assay real sets: per-assay fail 0.923 (q 0.95: 0.625). Random wrong 8-assay sets
  fail 1.000 (q 0.95: 0.990; 1000 sets).

| target assay | power q 0.00 | power q 0.95 |
|---|---|---|
| DNase-seq | 1.00 | 1.00 |
| H3K27ac | 0.86 | 0.43 |
| H3K27me3 | 1.00 | 0.67 |
| H3K36me3 | 1.00 | 0.29 |
| H3K4me1 | 0.57 | 0.19 |
| H3K4me3 | 1.00 | 0.71 |
| H3K9me3 | 0.95 | 0.71 |
| chipseq-control | 1.00 | 1.00 |

The full grid (tuning pass, gate-test pass, power per q) is in `CALIBRATION.md`.

Calibration: floor q 0.00 by D37 (tuning pass 0.960, 25 real sets; target 0.90 not reachable, minimum is the no-floor rate); 8-assay real pass 0.950 (SE 0.022, 100 held-out sets; q 0.95 gave 0.990); per-assay power 0.923 (q 0.95 gave 0.625)

## Rounds 4, 5, 6 and the old sets, rescored once

Count-model and covariate-effects verdicts are the stored ones (effects scorer v1).

| set | failing HW assays (D37) | n_hw_fail D37 | n_hw_fail D36 | assay bar D37 | gate |
|---|---|---|---|---|---|
| v6_r4 | DNase-seq, H3K36me3, H3K9me3, chipseq-control | 4 | 2 | fail | fail |
| v6_r4_s6 | DNase-seq, H3K36me3, H3K4me1, H3K4me3, H3K9me3, chipseq-control | 6 | 1 | fail | fail |
| v6_r4_ctrllv | DNase-seq, H3K36me3, H3K4me1, H3K9me3, chipseq-control | 5 | 1 | fail | fail |
| v6_r5 | DNase-seq, H3K36me3, H3K4me1, H3K9me3, chipseq-control | 5 | 1 | fail | fail |
| v6_r5_s6 | DNase-seq, H3K36me3, H3K4me1, H3K4me3, H3K9me3, chipseq-control | 6 | 1 | fail | fail |
| v6_r5_s11 | DNase-seq, H3K4me1, H3K9me3, chipseq-control | 4 | 0 | fail | fail |
| v6_r6 | DNase-seq, H3K36me3, H3K4me1, H3K9me3, chipseq-control | 5 | 1 | fail | fail |
| v6_r6_s6 | DNase-seq, H3K36me3, H3K4me1, H3K4me3, H3K9me3, chipseq-control | 6 | 1 | fail | fail |
| v6_r6_s11 | DNase-seq, H3K36me3, H3K4me3, H3K9me3, chipseq-control | 5 | 0 | fail | fail |
| v4_small | DNase-seq, H3K27me3, H3K36me3, H3K9me3, chipseq-control | 5 | 2 | fail | incomplete |
| v5_small | all 8 | 8 | 7 | fail | incomplete |

- All 9 round sets now fail the assay bar with 4-6 failing high-weight assays. Under D36 all 9
  passed it (0-2). Real 8-assay sets under the same bar fail at most 3 assays (5 of 100 sets).
- No significant statistic now passes under the floor (0 in every set).
- The gate verdicts do not change: the 9 round sets also fail on the covariate-effect components
  depth, dedup, mapq and readlen, as under D36.
- The failing statistics of the round sets have effects 0.15-0.22 (smallest per set) and
  0.22-0.34 (median per set).

Gate rounds: 0 of 9 round-4/5/6 sets pass the assay bar under D37 (n_hw_fail 4-6; r4 4/6/5, r5 5/6/4, r6 5/6/5; D36 had 9 of 9 at 0-2); full gate fail 9 of 9 (D36: 9 of 9); v5_small fails 8 of 8

## Set size (caveat of the D36 floor)

- A matched-size real-vs-real test is not possible. Synthetic sets hold 36 tracks per assay
  (DNase-seq 18-26). The largest real assay, chipseq-control, has 31 training cells, so a real set
  holds at most 16 per side.
- Trend instead (`size.json`): per assay, the median floor-batch effect follows
  sqrt(1/m + 1/n), i.e. the sampling-noise scale of a two-sample distance (correlation 0.93 over
  8 assays, confounded with the assay). Extrapolated to 36 synthetic tracks against each assay's
  training cells: median real-vs-real effect 0.10-0.20, 0.95 quantile 0.25-0.97. The D36 floors
  (0.56-1.49) were therefore lenient for 36-track sets.
- Under D37 the floors (0.040-0.067) lie below the extrapolated matched-size median, so the
  set-size leniency is small. The extrapolation is an assumption, not a measurement.

## Caveats

- The tuning batch has 25 sets, so its pass rate moves in steps of 0.04.
- Floor, tuning and gate-test sets are random draws from the same training cells; they are apart
  as draws, not as cells.
- The bar was measured on the set statistics only. The count model and the effects check were not
  run on the real gate-test sets.
