# Fast prototypes of the likelihood and calibration ideas for miniCANDI

Date: 2026-12-22. Branch `exp/t434-proto-lik`. Cluster: Fir. CPU used: 163 CPU-h of the 350 CPU-h
cap (sacct, all `t434_pl_*` jobs). No blind experiment was read. No step was fitted on a scored
experiment. No whole-genome training was started. Every table is in `tables.md`, written by
`python analyze.py` from `evals/*.json` and `single/`.

## 1. The answer

No idea of this set improved miniCANDI. No whole-genome training is recommended for any of them.

| idea | arm | cost (CPU-h) | count CRPS | PIT deviation, pooled | PIT deviation, worst stratum | variance recovered | primary score | d_r | verdict |
|---|---|---|---|---|---|---|---|---|---|
| | baseline, mean of 4 seeds | (existing) | 1.4823 (oracle-scaled 1.4581, scale error 0.0243) | 0.0366 | 0.0874 | 0.5348 | +0.0074 | -0.0052 | |
| | noise floor (2 x seed SD) | | 0.0306 (0.0292, 0.0158) | 0.0167 | 0.0152 | 0.0499 | 0.0362 | 0.0068 | |
| A1: read-start target | not rerun | 0 (earlier test: 836) | | | | | | | does not work, on the earlier test (section 4) |
| A2: per-bin likelihood divided by fragment length / 25 | 1 seed | 36 | +0.0330 (+0.0426, -0.0096) | -0.0020 | -0.0020 | +0.0334 | +0.0351 | -0.0143 | does not work |
| B: NB size = assay constant + per-bin term | seed 0 | 22 | +0.0301 (+0.0417, -0.0117) | -0.0049 | -0.0023 | -0.0147 | -0.0060 | -0.0066 | does not work (a tie) |
| | seed 1 | 39 | -0.0071 (-0.0149, +0.0078) | +0.0018 | +0.0018 | +0.0281 | +0.0218 | -0.0063 | |
| B, extreme: NB size = assay constant only | not finished | 40 | | | | | | | unclear (stopped at 65% of the steps) |
| C: widen by the read-sharing factor, per bin | 4 baseline seeds, no training | 9 | +0.153 (+0.167, -0.014) | +0.061 | +0.042 | 0 (by construction) | not applicable | not applicable | does not work |
| C: the same factor on block sums | 4 baseline seeds, no training | (same jobs) | | 200 bp blocks: 0.134 to 0.070; 800 bp blocks: 0.166 to 0.102 | | | | | works on block sums; board 4 does not score block sums |

Rows of the arms give the difference from the baseline of the same seed, on the proxy. The primary
score and d_r are against the 3-seed baseline ensemble, as for the baseline row. A negative CRPS,
PIT or primary-score difference is better. A positive variance-recovered or d_r difference is better.

## 2. Terms

- **NB size**: the negative binomial parameter n; variance = mean + mean^2 / n.
- **Count CRPS**: continuous ranked probability score of the predicted count distribution; lower
  is better. **Oracle-scaled** is the CRPS after the best single scale factor per track.
  **Scale error** is the difference of the two.
- **PIT deviation**: mean distance of the probability integral transform histogram from uniform;
  0 is a calibrated distribution. **Worst stratum** is the largest value over the genome strata.
- **Variance recovered**: `specific_variance_recovered_above_noise`, i.e. the share of the
  cell-specific signal above replicate noise that the predicted mean explains.
- **Primary score**: mean over experiments of log(squared error of the model / squared error of
  the reference) on the rendered signal track; 0 is a tie. **d_r**: mean difference in Pearson
  correlation. Both come from the shared harness `tools/t434/single.py`.
- **Read-sharing factor**: variance over mean of a sum of k bins, when one read covers d / 25 bins.
- **Noise floor**: 2 times the standard deviation over the 4 baseline seeds.

## 3. The proxy and its noise floor

- **Proxy.** The metric functions of board 4 (`tools/onion_eval/metrics.py`) on the scorer's own
  arrays, for the 35 of the 256 board regions that lie on chromosomes 1, 8 and 21, and the 45
  leave-one-assay-out imputation targets of the tables `eic_v1_7`. Tool: `tools/t434/proto_lik.py`
  (`dump`, `eval`). One model costs 1 CPU-h for the dump and 1 CPU-h for the evaluation.
- **Baseline.** The final recipe at 80,000 windows (`sg_base`), 4 seeds, trained by the
  single-model task. The floor was fixed from these seeds before any arm result was read.
- **Check against the board.** On the stored forwards of the earlier model (3 seeds, 256 regions)
  the tool reproduced the board's score files to 3e-15 on every assay and measure. The 35-region
  proxy gave the same seed order as the 256 regions on 6 of 7 measures (the exception: PIT
  deviation in the worst stratum), with seed means within 0.03 (CRPS) and 0.006 (variance
  recovered) and the same floor size.
- **Challenge-style score.** `tools/t434/single.py` on chromosome 21, 15 validation experiments,
  reference = the 3-seed baseline ensemble.

## 4. Results by idea

**A1, read-start target.** Not rerun. The earlier test of the read-start model
(`../../../t392/SIDE_BY_SIDE.md`, 3 seeds, 836 CPU-h) lost on imputation (0.4568 against 0.4996)
and was more overconfident (deviance calibration ratio 1.3081 against 1.0584). The read-start
data store exists only for older tables (rebuild: 125 CPU-h), and the measurement-model head
refuses that target.

**A2, per-read likelihood.** Implemented as a loss weight 150 / fragment length per track
(`tools/minicandi/mm_lik.py`, `lik_per_read`). A constant divisor does not move the optimum of one
track; it only shifts weight between tracks. Result on 1 seed: CRPS was worse than the baseline
mean by more than the floor (+0.047), d_r was worse by more than the floor (-0.0143 against
-0.0052), and calibration did not move (-0.002). Variance recovered rose by 0.033, inside the
floor of 0.050. A second seed was not run, because no measure improved beyond the floor.

**B, structured NB size.** `1/n = exp(-assay constant) + softplus(per-bin term)`, assay constant
started at 10 (`lik_size: assay_plus_bin`). Two seeds: CRPS +0.030 and -0.007, pooled PIT
deviation -0.005 and +0.002, variance recovered -0.015 and +0.028, d_r -0.007 and -0.006. Every
difference is inside the floor and the signs disagree. In seed 0 the CRPS loss came from
DNase-seq (4.28 to 4.65). The extreme form (assay constant only) ran on a slow node and was
canceled at 65% of its steps to protect the time and the budget.

**C, read-sharing correction.** Per bin, the formula gives a factor of 1 (one bin holds each read
at most once). The naive per-bin widening by d / 25 made the distribution too wide: pooled PIT
deviation rose from 0.037 to 0.097 on every seed. On sums of 8 and 32 bins the model, read as
independent bins, is far too narrow (predicted variance over squared error: 0.13 and 0.05). The
formula on the Poisson part halved the PIT deviation of the block sums. The rest of the gap closed
only when the model's own error was also treated as shared inside the block (ratio 0.90 and 1.04).
Meaning: the per-bin distribution is calibrated; the model has no statement on correlated errors
between bins. Board 4 scores per bin only, so this changes no board number.

## 5. Diagnosis: `specific_variance_recovered_above_noise` (0.4336 against 0.5041)

1. **The gap is mostly a target-set difference.** Our row was scored on 41 targets (two defective
   rows dropped); the row of the reference head was scored on 43. With 2 targets in place of 3,
   H3K4me2 fell to +0.182 (against +0.707) and H3K9ac to +0.486 (against +0.621). On the 7 assays
   with identical targets the two rows tie: 0.462 +/- 0.028 against 0.458 +/- 0.013. Sources:
   `../../icc/scores/base_mm_nd_trainonly_seed{0,1,2}.json` and
   `../../../t408/scores/mm_head_seed{0,1,2}.json`. The CRPS advantage of our row may share this
   difference.
2. **The limit in the model output is missing signal, at fine scales.** After the monotone map of
   the metric, the gain of the cell-specific prediction is 0.97 (correct scale). Its variance is
   0.61 of the cell-specific signal, and it explains 0.58 of that signal. Recovered share by scale:
   0.39 at 50 to 200 bp, 0.53 at 400 bp to 3.2 kb, 0.55 at 6.4 to 102 kb, 0.76 between regions.
   The weak assays are H3K27me3 (-0.03, gain 0.45), H3K27ac (0.33) and H3K4me3 (0.49, with a seed
   range of 0.40).
3. **No likelihood or calibration idea moves it.** The measure reads only the predicted mean. A, B
   and C left it inside the floor. Doubling the training windows (final recipe, 160,000 windows)
   gave 0.586 against 0.578 at all scales: no change. A cheap lever was not found in this set; the
   candidates are on the input side (more informative cell-specific inputs), outside this task.

## 6. Cost of a whole-genome confirmation

No arm earned one. For reference, three seeds of the final recipe cost 161 CPU-h of training
(sacct, `t434_final_to_s{0,1,2}_r1`), plus the board scoring.

## 7. Limits

- A2 rests on 1 seed. B rests on 2 seeds at 80,000 windows, half of the final training length.
- The proxy holds 35 regions. Its floor for variance recovered (0.050) hides any effect below 0.05.
- The challenge-style score used chromosome 21 and 15 experiments only.
- `tools/golden.py check` and the full `pytest tests/` were not run; the tests of the touched
  files passed (section 8).
- The constant-size form of B has no result.

## 8. Decisions (2026-12-22, all by the agent)

1. Proxy = board metric functions on the scorer's arrays, not `score.sh`. Options: the board
   script (8 CPU-h a model), or the functions (2 CPU-h). Reason: speed; equality is tested
   (`tests/test_t434_proto_lik.py`) and was checked on real score files.
2. Board check on the earlier model's stored forwards, not on a new 256-region forward of the
   final seeds. Reason: zero forward cost, and three score files to compare with.
3. A1 not trained. Reason: earlier evidence, 125 CPU-h store rebuild, not ported to the head.
4. A2 as a track weight 150 / d. Reason: equal to 25 / d up to a constant that AdamW ignores.
5. B in two forms; arms trained from scratch at 80,000 windows; weight averaging removed from the
   arm configs (file count on Fir).
6. Second seed for B started before its first result. Reason: queue time; cost 39 CPU-h.
7. A2 got no second seed. Reason: no measure improved beyond the floor.
8. The constant-size training was canceled at 65%. Reason: slow node, time limit, PI priority on
   speed.
9. C evaluated offline in two forms: per bin, and on block sums.
10. The 350 CPU-h cap was read as measured CPU-h of `t434_pl_*` jobs.
11. `tools/t434/budget.py` was not edited; the gate never refused.

Checks: `pytest tests/test_minicandi_mm_lik.py tests/test_minicandi_mm_head.py
tests/test_minicandi_losses.py tests/test_t434_proto_lik.py tests/test_docs.py
tests/test_results_folders.py`.

## 9. State on Fir

`/scratch/mforooz/t434/proto/lik` holds the runs of the two finished arms, the dumps, the
evaluations, the chromosome-21 cores and the harness rows. The code kit (7,168 files, a copy of the
single-model kit synced to this branch) and the unfinished constant-size run were deleted to free
file count. `slurm/t434/submit_proto_lik.sh kit` syncs the branch over a fresh copy of that kit.
