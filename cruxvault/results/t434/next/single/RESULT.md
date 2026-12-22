# One miniCANDI model in place of the 3-seed ensemble

Date: 2026-12-21 to 2026-12-22. Branch `exp/t434-next-single`. Cluster: Fir. CPU used: 391 CPU-h
of the 800 CPU-h cap (sacct, all `t434_sg_*` jobs). No blind experiment was read. No step was
fitted on a scored experiment. Every number below comes from a file in this folder; each table
names its file.

## 1. The answer

1. **The ensemble does not improve the mean score. It removes a height lottery.** A single seed
   ties the 3-seed ensemble in the mean on every measure, on the stored seeds and on four new
   seeds. The seeds place the signal at the same bins (correlation between seeds of the log core:
   0.98). They differ in peak height by 12% (median) and by up to 60%. The ensemble averages that
   height.
2. **No training-side remedy removed the lottery.** A weight average over the last 25% of the
   steps equals the plain model (difference -0.0005 in the primary score). 1.5 times the training
   windows and a model 1.5 times wider tie a baseline seed. Peak height is fixed by 70% of the
   steps: the height moves 2.5 times less along the last 30% of one run than between seeds.
3. **A rendering step with zero training cost removed the lottery, but its mean effect is
   mixed.** The step sets each track's height half way to the height of the training tracks of
   the same assay and then applies the shrink factor fitted on training libraries. It cut the
   seed spread of the squared error from 0.276 to 0.070 (the 3-seed ensemble gives about 0.10 to
   0.16). Its mean score against the ensemble was -0.036 (better) on 43 experiments and +0.042
   (worse) on a 15-experiment subset.
4. **No whole-genome training is recommended.** The next step costs no training: score one final
   seed with and without the height step on the genome-wide validation board (section 8).

## 2. Terms

- **Core**: the model output before rendering, i.e. the predicted read density relative to a
  uniform library, per 25 bp bin.
- **Rendering**: the recipe step that turns the core into the signal track (minus log10 of a
  p-value). Here it is recipe version 2 without the neighbor-cell blend: recorded processing,
  run-type tag cap, mixed control, no ceiling, no shrinkage (`tools/t434/recipe.py render`).
- **Height**: the mean of the top 1% of the core values of one track.
- **Primary score** of a model against a reference model: the mean, over the experiments, of
  log(squared error of the model / squared error of the reference). 0 is a tie. A negative value
  means that the model is better.
- **d_r**: the mean difference in Pearson correlation between the rendered track and the truth.
- **Matched**: the mean of log((1 - r^2) / (1 - r^2) of the reference), i.e. the squared error
  after the best linear map of each track. It does not see height.
- **Spread**: the standard deviation of log(squared error) across seeds, per experiment, as a
  root mean square over the experiments. This is the size of the seed lottery.
- **Worst**: the mean over the experiments of log(squared error of the worst seed / squared
  error of the reference).
- **Noise floor**: 2 times the standard deviation of the primary score over the single seeds of
  the unchanged baseline.

## 3. The ensemble-gain measurement (stored seeds of the previous recipe)

Data: the three stored seeds of `base_mm_nd_trainonly` (tables `eic_v1_3`, full training of
160,000 windows) and their arithmetic mean, 43 validation experiments, chromosomes 1, 8 and 21,
rendered as in section 2. Files: `measure/old_cap/`. Scorer: `tools/t434/single.py`. Check of the
scorer: without the tag cap it reproduces the tracked rows of `../../arms/default/grid` to
5.7e-7 (40 rows, `measure/old_nocap/`).

| quantity | value |
|---|---|
| primary score of each seed against the ensemble | -0.003, +0.114, -0.013 (mean +0.033; noise floor 0.141) |
| d_r of each seed | -0.0070, -0.0067, -0.0019 (mean -0.0052; floor 0.0057) |
| matched, mean of the seeds | +0.010 |
| experiments where the ensemble beats every seed | 7 of 43 |
| rank of the ensemble among the 4 (itself and 3 seeds) by squared error | first 7, second 16, third 20, last 0 |
| correlation between seeds, log core (median over experiments) | 0.983 |
| correlation between seeds, rendered track (median; minimum) | 0.954; 0.774 |
| height: standard deviation / mean over seeds (median; maximum) | 0.121; 0.597 |
| spread of log squared error, single seeds | 0.276 |
| spread of log(1 - r^2), single seeds | 0.055 |
| worst seed against the ensemble | +0.190 |
| correlation of (seed deviation in log height) with (seed deviation in log squared error) | 0.51 |

By mark class (`measure/old_cap/rows.tsv`): the spread is 0.155 for the 23 narrow histone
experiments and 0.379 for the 19 broad histone experiments. Per assay, the ratio of the tallest
seed to the shortest seed in rendered top 1% height is 1.0 to 2.0 for most assays, 3.7 to 4.0 for
H4K20me1 and 3.8 to 5.5 for H3K79me2 (`measure/height_by_assay.tsv`).

Reading. The gain of the ensemble is variance reduction of one quantity, the height. It is not
noise at the level of bins: the seeds agree on where the signal is. The ensemble never ranks last
and rarely ranks first. It is insurance against a seed with a bad height. This agrees with the
height-shift diagnosis (`../../leads/height-shift/DIAGNOSIS.md`) and with the evidence review
(`../EVIDENCE.md`, section 8 and addendum A1).

Consequence for the bar of this task. "One model ties the 3-seed mean within the noise floor" is
already true of a plain single seed. So that bar alone decides nothing. I therefore judge every
variant on two things: (1) the primary score and d_r against the ensemble, and (2) the spread
and the worst-seed value, which must come down to the level of the ensemble.

## 4. The proxy and its noise floor

The earlier proxy (`../../proxy/`) scores one stored model of the old tables with recipe
version 1. It does not apply here. I built a new one by the same method.

- Training: the final training configuration (`final_mm_nd_trainonly.json`, tables
  `eic_v1_7_acc34of34`) at half the windows (80,000; the cosine schedule spans the shorter run).
  Config `tools/minicandi/configs/t434/next_single/sg_base.json`. Four seeds (0, 1, 2, 3).
- Scoring: 15 validation experiments (every third row of the final board's 45 targets: 6 narrow
  histone, 8 broad histone, 1 DNase-seq), chromosomes 1, 8 and 21 whole, rendering of section 2,
  model alone.
- Reference: the arithmetic mean of the cores of seeds 0, 1 and 2 (the recipe's ensemble rule).
- Noise floor (`cycle1/noise_floor.tsv`, four seeds): 0.034 for the primary score, 0.0047 for d_r.
- Cost of one cycle: 18 to 57 CPU-h for a training (the node speed varied 4 times), 14.5 CPU-h for
  the cores of one model, 1 CPU-h for scoring.
- Validation against a full evaluation: the ensemble-gain pattern of the proxy matches the
  pattern of the stored full-length seeds on 43 experiments (section 3 against the first rows of
  section 5): primary score of single seeds +0.008 against +0.033, d_r -0.0056 against -0.0052,
  spread 0.223 against 0.276, worst +0.140 against +0.190. The proxy was not checked against the
  genome-wide board. Every number in section 5 is a proxy number.

## 5. Every variant

Files: `cycle1/rows.tsv`, `cycle1/rows_rho.tsv`, `cycle1/summary.tsv`; table by
`analyze.py`. Reference: the 3-seed ensemble of the proxy baseline. Costs are multiples of one
baseline model at the same window budget. "n/a" marks a family with one seed.

| variant | training cost | inference cost | seeds | primary (each seed) | d_r | spread | worst | verdict |
|---|---|---|---|---|---|---|---|---|
| 3-seed ensemble (reference) | 3 | 3 | 1 | 0 | 0 | about 0.10 to 0.13 (note 1) | +0.044 | reference |
| unchanged single model | 1 | 1 | 4 | +0.008 (-0.017, +0.013, +0.023, +0.012) | -0.0056 | 0.223 | +0.140 | tie in the mean; lottery stays |
| 2-seed ensemble | 2 | 2 | 3 pairs | +0.002 | -0.0015 | 0.115 | +0.064 | tie; half the lottery |
| 4-seed ensemble | 4 | 4 | 1 | -0.002 | +0.0014 | n/a | n/a | tie with 3 seeds |
| weight average over the last 25% of steps | 1 | 1 | 2 | +0.019 (+0.016, +0.023); the same seeds plain: +0.013, +0.023 | -0.0082 | 0.159 (2 seeds) | +0.085 | drop: equals the plain model |
| 1.5 times the windows | 1.5 | 1 | 1 | +0.028 | -0.0178 | n/a | n/a | drop: no gain; d_r below the floor |
| 1.5 times the windows, weight average | 1.5 | 1 | 1 | +0.026 | -0.0124 | n/a | n/a | drop |
| wider model (1,500,338 parameters) | 1.34 | 1.32 | 1 | +0.014 | -0.0099 | n/a | n/a | drop: no gain |
| wider model, weight average | 1.34 | 1.32 | 1 | +0.004 | -0.0087 | n/a | n/a | drop |
| single + training shrink | 1 | 1 | 4 | +0.055 (+0.042 to +0.069) | -0.0056 | 0.158 | +0.144 | mixed (section 6) |
| single + half anchor + training shrink | 1 | 1 | 4 | +0.042 (+0.029 to +0.052) | -0.0056 | 0.107 | +0.104 | mixed (section 6) |
| single + full anchor + training shrink | 1 | 1 | 4 | +0.120 (+0.113 to +0.127) | -0.0056 | 0.044 | +0.153 | drop: too short on average |
| single + quantile map to training + shrink | 1 | 1 | 4 | +0.125 | -0.0008 | 0.041 | +0.152 | drop |

Note 1. Two 3-seed ensembles that share two seeds gave 0.104. Independent seeds would give
0.223 / sqrt(3) = 0.129.

Further facts.

- Weight average, paired on the same seed, all 15 experiments (`cycle1/rows.tsv`; first look in
  job `t434_sg_score_peek`): seed 2 averaged against seed 2 plain: primary -0.0005, d_r -0.0002,
  height +2%. An exponential moving average with a horizon of 1,000 steps was trained and saved
  but not scored, because the uniform tail average already equals the plain model.
- Snapshots of seed 0 at 70%, 80%, 90% and 100% of the steps, chromosome 21, 15 experiments
  (`snapshots/`): spread of log height 0.078 along the run against 0.193 between the four
  seeds; spread of log squared error 0.064 against 0.219. So the height of a run is set before 70% of the steps, and
  an average of late weights cannot move it.
- The held-out loss does not separate the variants: 1.1594 to 1.1631 for the four baseline seeds,
  1.1547 for 1.5 times the windows, 1.1605 for the wider model (`run.json` of each run).
- These three nulls agree with earlier leads: a model 4 times larger tied (`leads/bigger-model`),
  a tuned size and learning rate tied (`leads/hpo`), and 80,000 against 160,000 windows gave no
  gain (`../EVIDENCE.md` section 6).

Not run, with the reason.

- Branch and average (start three short branches from one run at 70% of the steps, then average
  their weights; 1.45 times the training). Code and tests exist (`weight_average.py soup`,
  `single_job.sh fork`). I did not run it: the snapshots show that the weights hardly move after
  70%, so branches from that point would differ as little as the snapshots do.
- Distillation of the 3-seed mean into one student. It needs requests for (cell type, assay)
  pairs that have no training target, because the lottery is in the predictions for unseen
  pairs. That is a change to the dataset code. Training cost: 3 teachers plus a student with
  three extra forward passes per step, about 4.7 times one model in total (about 1.7 times if
  the three final seeds are taken as already paid). See section 8.

## 6. The height anchor (zero training cost)

The coordinator asked for this test during the run, after the evidence review.

Method (`tools/t434/single.py`, option `--anchor-root`; `anchor_rho.py`).

- Reference: for each assay, the mean over its training experiments of their sorted signal
  values (`/scratch/mforooz/t406/pefold/pavg/<assay>/qref.npy`, built by t406 from training
  experiments only; no validation or blind track is a member).
- **Full anchor**: x' = m + b (x - m), with m the mean of the rendered track x and b chosen so
  that (mean of the top 1% of x') - m equals the same contrast of the reference. One number per
  track.
- **Half anchor**: the same with b^0.5, i.e. half way in log height between the model's own
  height and the reference. 0.5 is a fixed midpoint and was not fitted.
- **Quantile map**: every value is replaced by the reference value of the same rank.
- **Training shrink**: x'' = m + rho (x' - m), rho per mark group, fitted on left-out training
  libraries only by the shrink-train lead (0.5653 sharp active, 0.3845 broad active, 0.2893
  repressive, 0.6754 accessibility; `origin/exp/t434-lead-shrink-train`, RESULT.md section 3).
  It is needed because the reference has the height of an observed track, and a prediction with
  correlation r has its least squared error at r times that height.

Stored full-length seeds, 43 experiments (`measure/old_anchor/rows_rho.tsv`), against their
3-seed ensemble:

| entry | primary (each seed) | spread | worst |
|---|---|---|---|
| single seed | +0.033 (-0.003, +0.114, -0.013) | 0.276 | +0.190 |
| single + full anchor, no shrink | +0.658 | 0.084 | +0.721 |
| single + training shrink | -0.007 (-0.002, -0.005, -0.015) | 0.117 | +0.066 |
| single + full anchor + training shrink | +0.073 (+0.082, +0.076, +0.062) | 0.062 | +0.113 |
| single + half anchor + training shrink | -0.036 (-0.031, -0.034, -0.042) | 0.070 | +0.014 |
| ensemble + half anchor + training shrink | -0.046 | n/a | n/a |

Reading.

1. The anchor does what it is built for: the spread falls from 0.276 to 0.06 to 0.08, below the
   level of a 3-seed ensemble. The correlation does not change (the map is linear per track).
2. The anchor alone is far too tall (+0.658). With the training shrink, the half anchor made
   every one of the three seeds better than the unanchored ensemble on 43 experiments.
3. The mean effect is not stable across experiment sets. On the 15-experiment subset the same
   entry is +0.042 with the four new seeds (section 5) and +0.029 with the three stored seeds
   (`anchor_rho.py` on the subset). So the sign of the mean effect depends on which experiments
   are scored. The spread reduction held in every set (0.070, 0.083, 0.107).
4. The ensemble's small correlation gain (d_r about +0.005) is not recovered by any anchor.
5. Limits. The reference was built at the corrected processing (single-end, 30 M tags), not at
   each experiment's recorded depth. The half anchor was one of four height maps that I looked
   at on validation, so its 43-experiment result is optimistic by selection. The step puts a
   shrinkage back into the recipe, which the PI removed on 2026-12-19 (decision D144); the
   factors here come from training data, but adopting it is the PI's decision.

Per-assay height spread in the stored seeds (the request of the coordinator; file
`measure/height_by_assay.tsv`): ratios of the tallest to the shortest seed in core height run from 1.08 (H3K14ac)
to 2.97 (H3K79me2), with H4K20me1 at 2.2 to 2.3 and H3K4me1 at 1.4 to 1.7.

## 7. The best variant

No variant met both conditions of section 3 cleanly.

- By the stated bar (mean within the noise floor), the plain single model already ties the
  ensemble, at 1 times training and 1 times inference. What it gives up is the insurance: the
  worst of 3 or 4 seeds is +0.14 to +0.19 behind the ensemble in log squared error, and every
  seed is about 0.005 lower in correlation.
- The only variant that also removed the lottery is **one model + half anchor + training
  shrink**, at 1 times training and 1 times inference. Its mean effect was -0.036 on 43
  experiments and +0.042 on 15, so I report it as promising and unproven.
- Every training-side variant (weight averaging, longer schedule, wider model) is dropped.

## 8. Recommendation

1. **Do not start a whole-genome training for any variant here.** None of them changed the
   score or the lottery.
2. **Score what already exists, genome-wide.** The final board chain produces the genome-wide
   cores of the three final seeds. Score four entries on the validation board with the frozen
   scorer, model alone and with the blend: each single seed, and each single seed with the half
   anchor and the training shrink. This gives the first per-seed genome-wide board and decides
   the anchor on all 45 experiments. Cost: rendering and scoring only, at most 169 CPU-h for one
   entry array (figure from `../EVIDENCE.md`, section 9, row 1), so about 500 to 700 CPU-h for
   the set; fewer if the seeds are scored model-alone only. No training. The anchor code needs a
   port from `tools/t434/single.py` into `tools/t434/recipe.py materialize`.
3. **If one model must also recover the insurance by training**, the candidate is distillation
   with requests for unseen (cell type, assay) pairs. One student costs about 1.7 times one
   training when the three final seeds are the teachers. A full training took 27 to 120 CPU-h
   on Fir in this run's node mix (20,000 steps at 0.4 to 1.8 s per step on 12 CPUs), so plan
   about 100 to 200 CPU-h for the student and 45 CPU-h for pilot scoring of 45 experiments. It
   needs a design decision first, because the dataset code must build those requests.
4. A PI decision is needed before item 2 changes any recipe: the anchor adds a shrink step that
   decision D144 removed.

## 9. Code and tests

- `tools/minicandi/weight_average.py`: weight averages along a run (exponential moving average,
  uniform tail average, snapshots) and the average of several checkpoints. Hook in
  `tools/minicandi/train.py` (config key `weight_average`; without the key the run is
  bit-identical, checked by a test). The averager only reads the weights.
- `tools/t434/single.py`: the proxy scorer and the height anchor. `analyze.py`,
  `anchor_rho.py` in this folder build the tables.
- `slurm/t434/single_job.sh`, `slurm/t434/submit_single.sh`: job body and submitter (budget
  gate, ledger `JOBS.tsv`). Configs: `tools/minicandi/configs/t434/next_single/`.
- Tests: `tests/test_minicandi_weight_average.py` (6), `tests/test_t434_single.py` (7). They
  pass, together with the existing training tests that share the changed file (section 10,
  decision 12).
- Kit on Fir: `/scratch/mforooz/t434/next/single/kit`, a copy of `kit_T434F2` with the changed
  files laid over it. Before the copy, the md5 of every file under `tools/minicandi`,
  `tools/t434` and the used `tools/t406` files matched this branch, except two files that this
  work does not use (`board_rows.py`, `eic_verify.py`). Nothing was written to `/project`.

## 10. Decisions (all mine, 2026-12-21 and 2026-12-22; the PI can reverse any)

1. The worktree was cut from `main`; I merged `origin/exp/t434-final-recipe` first, as briefed.
2. Primary score: mean log ratio of squared error against the ensemble. Options: board rank,
   floored mean raw R^2, correlation. Reason: six of the eight board measures are squared errors,
   the log ratio is paired per experiment, and it is not dominated by one experiment.
3. The bar was extended with spread and worst-seed (section 3). Reason: the measurement showed
   that the mean bar is met by a plain seed.
4. Model alone, no blend. Reason: the blend gives the model a share of 0.25, which would hide a
   model difference; its ridge files for the new tables were still being built by live jobs.
5. Proxy training at 80,000 windows, 15 experiments. Options: full length, 45 experiments.
   Reason: one cycle then costs about 35 to 70 CPU-h per model, which fits 12 models in the cap.
6. Weight averaging was added so that it rides on the baseline trainings at no extra training.
7. Seed 0 landed on slow nodes three times (4.4, 1.8 and 1.0 s per step against 0.4 on the
   fastest). I cancelled my own first job, resubmitted with that node excluded, and chained two
   resume jobs. A resume is exact on CPU by design. I added seed 3 as a spare, so the baseline
   has four seeds.
8. I cancelled three of my own pending arrays (moving average of seed 0, tail averages of seeds
   0 and 3) after the first paired result showed that the tail average equals the plain model.
9. Branch-and-average and distillation were not run (section 5).
10. Height anchor: reference `qref.npy` of t406, contrast of the top 1%, midpoint 0.5 unfitted,
    training-fitted shrink factors of the shrink-train lead. Options: observed training counts
    per depth, the model's own predictions on training tracks. Reason: the reference existed,
    is training-only, and the test then needed scoring jobs only (2.4 CPU-h).
11. The budget gate counted reservations against the project limit of 28,000 CPU-h. For the
    cap of this task I counted measured CPU time (391 CPU-h) and kept live reservations plus
    measured use near 800.
12. Tests run: the two new files and `test_minicandi_all_rungs.py`,
    `test_minicandi_fair_chance.py`, `test_minicandi_iteration1_arms.py`,
    `test_minicandi_recipe_arms.py`, `test_minicandi_ladder_configs.py`. The full suite was not
    run on the laptop.
13. This folder is not converted to the tracked-evidence contract (no `runall.sh`, no
    `MANIFEST.tsv`). The row files are small and committed; the cores stay on Fir under
    `/scratch/mforooz/t434/next/single`.

**TL;DR:** The 3-seed ensemble gives no better mean score than one seed; it averages a peak
height that differs between seeds by 12% to 60% while the seeds agree on where the signal is.
Weight averaging, a longer schedule and a wider model did not change this, because the height
of a run is fixed before 70% of the steps. A rendering step with no training cost (half way to
the training height of the assay, then the training-fitted shrink) cut the seed lottery below
the level of the ensemble, and its mean effect was better on 43 experiments and worse on a
15-experiment subset. The next step is to score single final seeds with and without that step on
the genome-wide validation board, with no new training, and to ask the PI whether a
training-fitted shrink may return to the recipe.
