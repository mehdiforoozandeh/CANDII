# QC v2 calibration, repaired (C13r)

Check: `tools/t412/realism2.py` at git 760281fa, chromosome 21, seed 0. Solar Slurm jobs
513345 (diagnosis, training folds only), 513353 (calibration), 513354 and 513355 (scores of
v4_small and v5_small). Baseline: `cruxvault/results/t412_qc2_baseline` (C13b, job 513325).

## Result

The repaired calibration is measurable. Its verdict is "too strict": on held-out val tracks, a
16-track event passed at 0.603, below the band [0.80, 0.97]. The gate of both old sets stays
"uncalibrated". The foreman reports this to the PI with the per-statistic coverage below.

## Repair 1: the calibration event now has the gate's unit

- The baseline counted one event per val assay with >= 3 gated tracks. No val assay had 3, so
  the rate was not measured, and the code mapped the missing rate to "too strict".
- Now an event is a random subset of 16 gated tracks (the gate's minimum for a high-weight
  assay), pooled over assays, judged by the statistic rule over all 11 gate statistics. The
  check draws 2000 subsets. Val has at most 3 tracks per assay, so a within-assay subset of 16
  cannot exist. Tuning on the training folds uses the same construction.
- A rate that cannot be measured is now "not measurable". It never maps to a verdict, and the
  gate reads it as "uncalibrated".
- Pooling drops the dependence between tracks of one assay. A real gate event has dependent
  tracks (one depth, one reference set), so it fails more often than a pooled event.
- To bring the 16-track CV event rate to 0.90, the tuning chose a per-track coverage of 0.86
  (CV event rate 0.908). At 0.90 per track, the CV event rate was 0.985. The statistic rule
  (need(16, 11) = 11 of 16) is lenient, so intervals are tuned narrower than nominal.

## Repair 2: the correlation interval

Cause, measured on the training CV folds only (job 513345; `diag_analyze.py`):

- The baseline range was the 5-95 % quantile of the N reference cells' median correlations,
  times one tuned factor (3.62). The coverage of that range depends on N. At the factor 3.62,
  CV coverage was 0.56 at N = 3-4, 0.96 at N = 5-6 and 7-9, and 1.00 at N >= 10 (158 CV tracks).
- Val tracks have small N. Their assays have a median of 5.5 training cells, against 13 for the
  CV tracks. A CV-tuned scalar factor therefore under-covers on val.
- Lab sharing adds a smaller effect. A track correlated 0.11 higher with same-lab reference
  cells (112 CV tracks). At N = 3-4, 0.68 of the reference cells shared the track's lab, and the
  share correlated 0.25 with the track's deviation.

Fix: a pooled model, fitted on the training CV tracks. The deviation is d = atanh(value) -
atanh(center), with center = the median of the reference cells' medians. The scale is s(N) =
exp(a + b log N) (fitted a = -1.18, b = -0.74), and the interval uses the pooled 5-95 %
quantiles of d / s(N). In the nested CV (scale and quantiles fitted without the track's fold):

| construction | all | N 3-4 | N 5-6 | N 7-9 | N 10-13 | N >= 14 |
|---|---|---|---|---|---|---|
| pooled d, per class | 0.810 | 0.62 | 0.71 | 0.85 | 0.89 | 0.92 |
| pooled d, all classes | 0.886 | 0.62 | 0.92 | 0.96 | 0.95 | 0.97 |
| t prediction interval, tuned factor | 0.905 | 0.81 | 0.83 | 0.96 | 0.95 | 0.95 |
| pooled d / s(N) (chosen) | 0.886 | 0.84 | 0.92 | 0.89 | 0.87 | 0.92 |

## Repair 3: nearest settings (D27)

A track with no real reference at its exact settings is now scored against the nearest
settings. The run type goes to the class's most common run type, and the read length moves to
the nearest end of the class range. The depth is matched by keeping each read at a fixed rate
(Binomial thinning) down to the highest depth, in 0.25 log2 steps, that has >= 3 reference cells
within 0.5 log2. Such tracks carry the flag `nearest` in `qc2_tracks.tsv`, `n_syn_nearest` and
`nearest_share` in `qc2.json`, and "nearest settings" in the cell table of `QC2.md`. The CV
folds use the run-type and read-length relaxation only; val and `run` also match depth.

## Per-statistic coverage, before and after

SE = sqrt(p (1 - p) / n). The baseline target was 0.90 per track; the repaired target is the
CV coverage 0.867. The last column is (val - CV) / SE.

| statistic | before val | SE | n | after CV | after val | SE | n | val - CV in SE |
|---|---|---|---|---|---|---|---|---|
| acf_25bp | 0.889 | 0.060 | 27 | 0.867 | 0.697 | 0.080 | 33 | -2.1 |
| acf_100bp | 0.926 | 0.050 | 27 | 0.867 | 0.879 | 0.057 | 33 | +0.2 |
| acf_1kb | 0.815 | 0.075 | 27 | 0.867 | 0.818 | 0.067 | 33 | -0.7 |
| acf_10kb | 0.815 | 0.075 | 27 | 0.867 | 0.848 | 0.062 | 33 | -0.3 |
| acf_100kb | 0.852 | 0.068 | 27 | 0.867 | 0.848 | 0.062 | 33 | -0.3 |
| top1_share | 0.926 | 0.050 | 27 | 0.867 | 0.879 | 0.057 | 33 | +0.2 |
| gc_slope | 0.852 | 0.068 | 27 | 0.867 | 0.818 | 0.067 | 33 | -0.7 |
| map_slope | 0.926 | 0.050 | 27 | 0.867 | 0.879 | 0.057 | 33 | +0.2 |
| w1_log1p_cpm_25bp | 0.950 | 0.049 | 20 | 0.866 | 0.950 | 0.049 | 20 | +1.7 |
| w1_log1p_cpm_1kb | 0.900 | 0.067 | 20 | 0.866 | 0.850 | 0.080 | 20 | -0.2 |
| pearson_log1p_cpm_1kb | 0.704 | 0.088 | 27 | 0.867 | 0.758 | 0.075 | 33 | -1.5 |

The val sets differ: 27 gated tracks before, 33 after (6 at the nearest settings). The
correlation gap to its target fell from 3.4 SE (against 0.90, SE at 0.90) to 1.5 SE. The
largest gap is now acf_25bp, at 2.1 SE. Val event pass rates: 0.955 (3 tracks), 0.745 (8),
0.603 (16). The 16-track rate falls far below 0.90 although no statistic is more than 2.1 SE
below its CV coverage; the small per-statistic shortfalls add up over 11 statistics.

## The old sets, rescored

| | v4_small before | v4_small after | v5_small before | v5_small after |
|---|---|---|---|---|
| high-weight assays passing (of 8) | 1 | 1 (H3K27ac) | 1 | 0 |
| all assays passing (of 27) | 5 | 6 | 3 | 1 |
| ungated share | 0.489 | 0.045 | 0.489 | 0.045 |
| share of tracks at the nearest settings | 0 | 0.443 | 0 | 0.443 |
| high-weight assays with >= 16 gated tracks | 0 of 8 | 7 of 8 | 0 of 8 | 7 of 8 |
| gate | uncalibrated | uncalibrated | uncalibrated | uncalibrated |

DNase-seq has 10 gated tracks in both sets. The 8 tracks still ungated have fewer than 3
reference cells within 0.5 log2 at any matched depth. No noise floor exists for the set
differences: one seed per set, no replicate set.

Calibration: too strict (held-out real event pass rate 0.603, event size 16, 33 gated val tracks of 36)
