# MAPQ filter threshold, pipeline id and pipeline version (t412 covfx C3)

Code: `tools/t412/covfx/mapq.py` (transform), `tools/t412/covfx/validate_mapq.py` (Solar run),
`tests/test_t412_covfx_mapq.py`. Result: `result.json` in this folder.

## Sources

1. ENCODE ChIP-seq pipeline filter step:
   [chip-seq-pipeline2 v2.2.2 `src/encode_task_filter.py`](https://github.com/ENCODE-DCC/chip-seq-pipeline2/blob/v2.2.2/src/encode_task_filter.py).
   Single-end: `samtools view -F 1804 -q {mapq_thresh}`. Paired-end: `-F 1804 -f 2 -q {mapq_thresh}`,
   then `samtools fixmate`. Then Picard `MarkDuplicates` (or sambamba) and removal of duplicates.
   [chip.wdl v2.2.2](https://github.com/ENCODE-DCC/chip-seq-pipeline2/blob/v2.2.2/chip.wdl) sets
   `mapq_thresh = 30` and `aligner = 'bowtie2'`. BWA is an option; `bwa mem` is used only for
   paired-end reads of 70 bp or more.
2. ENCODE ATAC-seq pipeline:
   [atac.wdl v2.2.3](https://github.com/ENCODE-DCC/atac-seq-pipeline/blob/v2.2.3/atac.wdl) sets
   `multimapping = 4`, `mapq_thresh = 30`, `filter_chrs = ['chrM', 'MT']`. With `multimapping > 0`,
   [`encode_task_filter.py`](https://github.com/ENCODE-DCC/atac-seq-pipeline/blob/v2.2.3/src/encode_task_filter.py)
   aligns with Bowtie2 `-k 5` and runs `assign_multimappers.py -k 4` in place of the `-q` cut.
   A read with at most 4 hits is kept at one of them. So the ATAC "threshold 30" is a
   multi-mapper rule, and no ATAC MAPQ-0 pair exists.
3. ENCODE DNase-seq pipeline v3.0.0:
   [`wdl/tasks/stampipes.wdl`](https://github.com/ENCODE-DCC/dnase-seq-pipeline/blob/v3.0.0/wdl/tasks/stampipes.wdl)
   calls the Stam lab
   [`filter_reads.py`](https://github.com/StamLab/stampipes/blob/bwa_2.6.0-rc-2/scripts/bwa/filter_reads.py)
   (tag `bwa_2.6.0-rc-2`, the tag the pipeline Dockerfile pulls). It sets QC-fail (0x200) on reads
   with MAPQ < 10 (`--min_mapq` default), more than 2 mismatches, clipping or indels, or an insert
   above 750 bp.
   [`filter_bam_reads_with_qc_fail_flag.wdl`](https://github.com/ENCODE-DCC/dnase-seq-pipeline/blob/v3.0.0/wdl/subworkflows/filter_bam_reads_with_qc_fail_flag.wdl)
   then drops them (`samtools view`, exclude flag 512). The aligner is BWA.
4. BWA aln MAPQ: [`bwase.c` `bwa_approx_mapQ`](https://github.com/lh3/bwa/blob/master/bwase.c).
   More than one best hit gives 0, and the read is placed at one best hit at random. One best hit
   and no second-best hit gives 37. One best hit and `n` second-best hits gives `23 - log(n)`
   (25 when the mismatch count is at the limit). So `-q 30` on BWA aln keeps only the 37 class.
   [BWA manual](https://bio-bwa.sourceforge.net/bwa.shtml).
5. Bowtie2 MAPQ: [`unique.h` `BowtieMapq2`](https://github.com/BenLangmead/bowtie2/blob/master/unique.h).
   End-to-end with no second-best hit: 42 down to 0 by how far the best score is above the
   minimum valid score. With a second-best hit: 0 or 1 when the two scores are equal, up to 39
   by the gap between them. Bowtie2 reports a random one of equal best hits
   ([Bowtie2 manual](https://bowtie-bio.sourceforge.net/bowtie2/manual.shtml), "Mapping quality").
6. The map strata: `cruxvault/results/t412/covstudy/COVSTUDY.md` (the `mapproxy` feature, i.e.
   the per-bin log ratio of MAPQ-0 view to base, built from 257 training MAPQ-0 pairs).

## Mechanism

A MAPQ threshold removes two kinds of reads (sources 4 and 5).

1. True multi-mappers (equal best hits, MAPQ 0 or 1). The aligner places each one at a random
   copy of its repeat. Without the filter, each copy gets the reads of all copies divided by the
   copy number. This added coverage follows the mean signal over the copies, not the local
   signal.
2. Reads with one best hit and a close second hit (BWA MAPQ 23 to 25; Bowtie2 MAPQ below 30).
   These sit at their true locus. This added coverage is proportional to the local signal.

Both kinds concentrate in low-mappability bins. In the ChIP pipeline the filter acts before
duplicate removal. The MAPQ-0 view keeps a superset of distinct read positions, so a bin can
only gain reads.

`pipeline_id` and `pipeline_version_id`. The three ENCODE pipelines differ in the aligner
(Bowtie2 or BWA), the filter rule (MAPQ 30; MAPQ 10 with a mismatch cap; a multi-mapper count),
chrM removal (ATAC), the duplicate tool, and the counting rule (fragment extension for ChIP,
cuts for DNase-seq and ATAC-seq). In the table the labels are confounded with the assay class:
`chip-seq-pipeline2 v2.2.2` (ChIP), `dnase-seq-pipeline v3.0.0` (DNase-seq),
`atac-seq-pipeline v2.2.3` (ATAC-seq), and `native-redacted-bam / bwa-alignment-step-v-1-1`
(the native ChIP layer). No pair in the table holds the same reads under two pipelines (plan,
"Ground truth": native vs uniform pairs = 0). So no effect was measured, and the transform
leaves the track unchanged for these two labels. Their parts in `result.json` are "not testable".

## Formula

Per assay class and map stratum s (`ctx["mapcls"]`, 9 strata), from a filtered track x
(threshold > 0) to the unfiltered track (threshold 0):

    E[x0(i)] = b_s * x(i) + c_s * xbar,     b_s >= 1, c_s >= 0

`xbar` is the mean of x over the valid bins of the chromosome. `b_s - 1` is the local part
(kind 2), `c_s` the uniform part (kind 1). With `rng` (the drawn path), the added reads are a
Poisson draw of mean `E[x0] - x` with the least-squares `b_s`, `c_s`, added to x ("units"
stage). Without `rng` (the expected-value path, the one the pinned scorer calls), the added
reads are scaled by the calibration `k_s` (below). The reverse direction (0 to a threshold) inverts
the mean and thins x by binomial draws. Any threshold above 0 counts as the pipeline filter: the
data hold only 0 vs the pipeline value (30 for ChIP, 10 for DNase-seq). Same threshold, or only a
pipeline label change: the track is returned unchanged.

Fit: per class and stratum, least squares of `o / xbar` on `x / xbar` with an intercept (o: the
MAPQ-0 view), pooled over the fit pairs on chr1, then clipped to `b >= 1`, `c >= 0`. A class
with no fit pair takes the pooled values (class `all`).

Form choice, on train pairs only (dev run, Solar job 513105; 20 train experiments played the
held-out role, fit on at most 30 others; no val row was read). Lower `m_lr_rmse` is better.
Numbers from `dev.json` in this folder.

| form | transform | identity | random |
|---|---|---|---|
| rate only: `x0 = x / kept_s` (the version-4 generator form, `c_s = 0`) | 0.664 | 0.753 | 0.398 |
| local + uniform, least squares only | 0.257 | 0.753 | 0.398 |
| local + uniform, least squares + calibration (frozen) | 0.189 | 0.753 | 0.398 |

The rate-only form fails because the most multi-mapping bins hold almost no reads in the
filtered track: a multiplier of 0 is 0. The least-squares fit left a positive bias of +0.05 to
+0.48 per stratum, because the log of a noisy count lies below the log of its mean. So the
frozen fit adds a calibration step: per class and stratum, a scale `k_s` of the added reads
(`b_s - 1 -> k_s (b_s - 1)`, `c_s -> k_s c_s`), picked from 0.25 to 1.5 so that the stratum's
mean per-bin log ratio on the fit pairs is closest to 0 (2 passes). The form was frozen and
committed (60fc4ec5) before the held-out run. That commit folded `k_s` into `b_s`, `c_s`. The
review retry (this version) stores the least-squares `b_s`, `c_s` and `k_s` apart: the
expected-value path gives the same numbers as the scored run, and the drawn path and the priors
use the least-squares values. `k_s` corrects the log of an expected value; a drawn count does
not need that correction for its mean: k-scaled values give 1 - k_s fewer added reads
in expectation (k_s 0.36 to 0.84 for narrow_histone, i.e. 16 to 64% fewer).

## Measured parameters

Fit on the 60 train experiments that `common.score` selects (seed 0, stratified by class), chr1
only, outside the fold: narrow_histone, broad_histone, control and DNase-seq pairs in proportion
to the 274 train experiments (132 / 84 / 42 / 16). Least squares from Solar job 513097, `k_s`
from job 513105. Job 513138 refit them with the current code: the largest difference from the
committed `default_params()` was 5e-7 (rounding). The held-out run 513125 refit the same
selection. Stratum 0 is the most mappable half of the bins, stratum 8 the top 0.1 % of the
multi-mapping excess. `map.base_log` is the generator key, built from the least-squares values:
the log kept fraction at the pipeline threshold, relative to stratum 0.

| class | parameter | s0 | s1 | s2 | s3 | s4 | s5 | s6 | s7 | s8 |
|---|---|---|---|---|---|---|---|---|---|---|
| narrow_histone | b_s (least squares) | 1.04 | 1.09 | 1.25 | 1.78 | 3.24 | 5.85 | 7.03 | 7.46 | 8.15 |
| narrow_histone | c_s (least squares) | 0.00 | 0.02 | 0.34 | 0.71 | 0.72 | 0.82 | 1.15 | 1.92 | 6.73 |
| narrow_histone | k_s (expected path only) | 0.36 | 0.84 | 0.77 | 0.81 | 0.80 | 0.75 | 0.75 | 0.70 | 0.50 |
| narrow_histone | map.base_log | 0.00 | -0.08 | -0.51 | -1.22 | -1.97 | -3.17 | -4.14 | -5.03 | -6.10 |
| broad_histone | b_s (least squares) | 1.03 | 1.09 | 1.17 | 1.31 | 1.78 | 3.14 | 4.07 | 5.69 | 7.64 |
| broad_histone | c_s (least squares) | 0.01 | 0.02 | 0.25 | 0.67 | 0.94 | 1.16 | 1.47 | 2.10 | 4.09 |
| broad_histone | k_s (expected path only) | 0.55 | 0.84 | 0.81 | 0.81 | 0.80 | 0.76 | 0.75 | 0.70 | 0.55 |
| broad_histone | map.base_log | 0.00 | -0.07 | -0.32 | -0.82 | -1.62 | -3.11 | -4.08 | -5.05 | -6.17 |
| control | b_s (least squares) | 1.01 | 1.02 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.07 | 1.00 |
| control | c_s (least squares) | 0.02 | 0.05 | 0.36 | 0.69 | 0.95 | 1.16 | 1.35 | 1.61 | 2.36 |
| control | k_s (expected path only) | 0.56 | 0.84 | 0.77 | 0.81 | 0.81 | 0.85 | 0.85 | 0.85 | 0.80 |
| control | map.base_log | 0.00 | -0.05 | -0.34 | -0.78 | -1.48 | -2.77 | -3.74 | -4.71 | -5.72 |
| accessibility_dnase | b_s (least squares) | 1.00 | 1.02 | 1.21 | 1.93 | 3.33 | 5.69 | 6.57 | 6.27 | 4.19 |
| accessibility_dnase | c_s (least squares) | 0.00 | 0.02 | 0.30 | 0.64 | 0.71 | 0.84 | 1.07 | 1.58 | 6.68 |
| accessibility_dnase | k_s (expected path only) | 0.38 | 0.58 | 0.85 | 0.85 | 0.85 | 0.80 | 0.76 | 0.71 | 0.55 |
| accessibility_dnase | map.base_log | 0.00 | -0.05 | -0.54 | -1.50 | -2.32 | -3.79 | -5.06 | -6.01 | -7.51 |
| all | b_s (least squares) | 1.03 | 1.08 | 1.21 | 1.53 | 2.60 | 4.88 | 5.95 | 6.85 | 8.03 |
| all | c_s (least squares) | 0.00 | 0.02 | 0.29 | 0.66 | 0.74 | 0.92 | 1.24 | 1.89 | 5.27 |
| all | k_s (expected path only) | 0.74 | 0.98 | 0.81 | 0.81 | 0.81 | 0.80 | 0.76 | 0.71 | 0.52 |

Reading. The control (input) track has `b_s = 1`: all its added reads are uniform, as expected
for a track with no local enrichment. Histone and DNase-seq tracks have both parts. In stratum 8
the kept fraction at MAPQ 30 is about exp(-6) of the unfiltered coverage (narrow_histone
-6.10). ATAC-seq has no
MAPQ-0 pair (source 2); it takes the pooled class `all`.

The map strata (`mapproxy`) were built from 257 training MAPQ-0 pairs (COVSTUDY.md), so the
strata carry information from the training pairs. Only the val experiments, which the strata
did not see, count as held-out evidence.

## Validation

Held-out: the 42 `in_eic = val` experiments with a MAPQ-0 view outside the fold (21
narrow_histone, 19 broad_histone, 1 control, 1 DNase-seq). Prediction of the real MAPQ-0 view
from its real base track, scored on chr8 and chr21 (never fit). Pinned metric `m_lr_rmse`;
identity = base unchanged; random = 20 uniform draws of every parameter inside `PARAM_RANGES`
(upper bounds about 2x the largest train fit, set before the held-out run). 95% bootstrap
intervals over experiments (2,000 resamples). Solar job 513125, 16.6 min, 8.5 s per pair.

| part | mode | n_fit | n_held | transform | identity | random | gain vs identity [95% CI] | gain vs random [95% CI] | verdict |
|---|---|---|---|---|---|---|---|---|---|
| mapq0 | val | 60 | 42 | 0.1836 | 0.7465 | 0.4267 | 0.5629 [0.4989, 0.6153] | 0.2431 [0.2172, 0.2687] | pass |
| pipeline | none | - | 0 | - | - | - | - | - | not testable |
| pipeline_version | none | - | 0 | - | - | - | - | - | not testable |

- Per experiment, the transform beat identity in 42 of 42 and random in 41 of 42.
- Mean log ratio per map stratum, s0 to s8. Transform: 0.01, 0.01, 0.00, -0.01, 0.00, -0.04,
  -0.04, -0.01, 0.04. Identity: 0.07, 0.02, -0.16, -0.45, -0.59, -0.70, -0.83, -1.02, -1.45.
- Secondary metrics (`common.metrics`, mean over the 42), transform / identity / random:
  r1k 0.953 / 0.854 / 0.939; r25 0.942 / 0.914 / 0.926; top1_err 0.039 / 0.116 / 0.049;
  ks1k 0.051 / 0.070 / 0.056; ks25 0.231 / 0.137 / 0.310; zero_frac_err 0.211 / 0.061 / 0.288.
  The scored prediction is the expected value (`rng=None`), which has no zero bins, so ks25 and
  zero_frac_err are worse than identity. These two need the drawn arm (`rng` given), which was
  not scored.
- Depth-matched null (not pinned; Solar job 513145; `result.json` key `depth_null`). The
  pseudocount of `m_lr_rmse` can reward any change of total depth, and the MAPQ-0 view has
  1.21x the base's reads (mean over the 42). Null: the base plus Poisson reads in proportion to
  the local rate, scaled so its total matches the MAPQ-0 view, with no per-stratum change:
  `x + Poisson((T_o / T_x - 1) x)`, T = total over valid bins of chr8 and chr21; 3 seeds (seed SD
  of the null's metric 8e-5). A deterministic `x * T_o / T_x` equals identity under the CPM metric.
  The null scored 0.747, the same as identity (0.746). Transform gain vs the null:
  0.564 [0.500, 0.616]; transform beat the null in 42 of 42 experiments. The literal
  `Poisson(T_o / T_x * x)` null scored 0.752; gain 0.569 [0.507, 0.621]. So the transform's gain
  is not a depth effect.
- Drawn path on the held-out pairs (secondary, same job 513145): the least-squares draw scored
  0.249, gain vs the depth null 0.498 [0.422, 0.569]; it beat the null in 40 of 42.
- Drawn path, train-only dev (secondary; Solar job 513138; the same 20 dev experiments and fit
  as `dev.json`; 2 draw seeds, which differed by 0.0002; output at
  `/project/compbio-lab/mfa76/t412/covfx_work/mapq/out/drawn/dev_drawn.json` on Solar):

  | arm | m_lr_rmse | gain vs identity [95% CI] | zero_frac_err |
  |---|---|---|---|
  | identity | 0.753 | - | 0.060 |
  | expected value, k-scaled (the scored path) | 0.189 | 0.564 [0.477, 0.647] | 0.310 |
  | drawn, least squares (committed drawn path) | 0.240 | 0.513 [0.401, 0.622] | 0.017 |
  | drawn, k-scaled | 0.194 | 0.558 [0.490, 0.623] | 0.012 |

  Both drawn arms beat identity by far. The pinned metric prefers the k-scaled draw (0.194 vs
  0.240). The least-squares draw matches the mean added counts by construction (unit test
  `test_least_squares_unbiased_under_poisson`). The draw here adds independent Poisson reads
  per bin, while the real added reads are extended-read coverage that spans several bins; this
  difference in noise structure likely accounts for the metric's preference. The generator draws
  fragments and covers bins (GENERATOR.md section 4), so its noise is closer to the real noise
  than this per-bin draw is.
- Noise. The scorer has no seed in the transform arm (expected value, fixed fit). The fit
  selection is seeded; the train-only dev run, with a different fit set (30 experiments) and a
  different scored set (20 train experiments), gave 0.189 against the held-out 0.184. The gain
  over random (0.24) is about 50 times this difference (0.005).

## Wiring note for C9a

- Stage: `mapq_threshold` is "units" (added reads on the drawn units of the MAPQ-0 arm);
  `pipeline` and `pipeline_version` are "label" (no track change).
- `to_priors` keys, all from the least-squares `b_s`, `c_s` (no `k_s`): `map.base_log.<cls>.<s>`
  (existing key; replaces the values from `priors_map.py`; for example narrow_histone s8
  -6.10), and two new keys per class and stratum: `map.q0_local.<cls>.<s>` (`b_s - 1`) and
  `map.q0_uniform.<cls>.<s>` (`c_s`, in units of the track mean).
- Drawing: use the least-squares parameters, i.e. `<cls>.b.<s>` and `<cls>.c.<s>` of
  `default_params()` (equal to `map.q0_local + 1` and `map.q0_uniform`). Do not use
  `<cls>.k.<s>`: it belongs to the expected-value path only.
- Change needed in `_gen_view` / `ViewSim`. Version 4 sets the lost reads of the MAPQ-0 arm as
  `lam0 * (1 - m)`, i.e. proportional to the local rate (the rate-only form, which lost to random
  on the dev run). Replace it by `lost(i) = q0_local[s] * lam(i) + q0_uniform[s] * mean(lam)`
  (mean over valid bins of the chromosome), drawn as Poisson and added to the base units, where
  `lam` is the kept rate. The kept rate itself can stay `lam0 * m` with `m` from
  `map.base_log`.
- Limit: thresholds other than 0 and the pipeline value (for example 10 vs 30) are not
  modeled; `apply` returns the track unchanged between two thresholds above 0. ATAC-seq uses the
  pooled values, and its real filter is a multi-mapper count (source 2).

Verdict: pass
