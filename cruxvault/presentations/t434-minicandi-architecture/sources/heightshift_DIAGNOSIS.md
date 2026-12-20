# The shared height shift of this week's retrains: diagnosis (2026-12-19)

Terms. The **core** is the model output before rendering: the predicted read density relative to a
uniform library. **Rendering** turns the core into the signal track (minus log10 of a p-value) at
the recorded processing of the experiment. The **height** of a run is the mean of the top 1% of its
core values. The **best slope** is the regression slope of the measured track on the rendered
track; 1 is the right height, and a value below 1 means that the rendered peaks are too tall. The
**kit** is the copy of the code that a job runs on the cluster. A **same-start run** is a run with
seed 0, that is, with the initial weights and the batch order of baseline seed 0. The **swap** is
my second method: it keeps the rank order of the core of one run (where the peaks are) and gives it
the sorted values of another run (how tall the peaks are).

All numbers are for the 43 validation experiments, model alone, chromosomes 8 and 21, one scorer
for every run (`fam.py`, `swap.py`), unless a line says otherwise. No blind data was read.

## 1. The cause

**The three symptoms are one effect: the value distribution of the core.** The peaks of the three
retrains are 26% to 36% taller than the peaks of baseline seed 0. The taller peaks alone give the
lower best slope, the higher squared error, and about 70% of the higher core correlation.
The kit, the data tables, the hardware, the prediction path, the scorers and the rendering are
ruled out as the source of the taller peaks. The taller peaks are in the trained weights.

**The source inside training is not decided.** Two candidates remain (section 1.3). The data
do not separate them. One control retrain separates them (section 3).

### 1.1 The three symptoms are one effect (swap test, `swap_summary.tsv`)

Each cell is the difference from baseline seed 0, mean over 43 experiments. Squared error is the
mean log ratio. The first line of each run is the run as trained.

| Run | Core variant | Core correlation | Rendered correlation (SE) | Median best slope (seed 0: 1.008) | Squared error, log ratio (SE) |
|---|---|---|---|---|---|
| Embedding probe | as trained | +0.022 | +0.007 (0.006) | 0.669 | +0.205 (0.061) |
| | order of seed 0, heights of the probe | +0.015 | +0.005 (0.003) | 0.669 | +0.200 (0.063) |
| | order of the probe, heights of seed 0 | +0.005 | -0.000 (0.004) | 0.975 | +0.010 (0.013) |
| DNA encoder | as trained | +0.020 | -0.001 (0.005) | 0.675 | +0.168 (0.046) |
| | order of seed 0, heights of the encoder run | +0.014 | -0.000 (0.003) | 0.673 | +0.208 (0.055) |
| | order of the encoder run, heights of seed 0 | +0.004 | -0.005 (0.004) | 1.097 | -0.015 (0.013) |
| Coarse-scale loss (corrected term) | as trained | +0.018 | +0.007 (0.004) | 0.680 | +0.310 (0.078) |
| | order of seed 0, heights of the coarse run | +0.014 | +0.001 (0.003) | 0.650 | +0.316 (0.077) |
| | order of the coarse run, heights of seed 0 | +0.003 | +0.005 (0.003) | 1.034 | -0.006 (0.010) |
| Baseline seed 1 | as trained | -0.001 | -0.001 (0.007) | 0.771 | +0.247 (0.099) |
| | order of seed 1, heights of seed 0 | +0.003 | +0.003 (0.006) | 1.049 | -0.005 (0.013) |
| Baseline seed 2 | as trained | -0.002 | +0.004 (0.006) | 0.929 | +0.034 (0.066) |

Readings.
- Seed 0 with the heights of a retrain shows the slope of the retrain (0.65 to 0.67), its squared
  error (+0.20 to +0.32) and most of its core correlation (+0.014 to +0.015 of +0.018 to +0.022).
- A retrain with the heights of seed 0 has the slope of seed 0 (0.98 to 1.10), the squared error of
  seed 0 (-0.015 to +0.010) and a core correlation that is +0.003 to +0.005 above seed 0. Seed 1
  under the same swap is at +0.003. So the remaining difference is at the level of a seed.
- Sharp active marks (12 experiments): the squared error of the three retrains is +0.29 to +0.55
  as trained, and -0.06 to +0.01 with the heights of seed 0.
- The core correlation is a Pearson correlation between a linear density and a log p-value, so a
  taller core scores higher without any change of where the peaks are. With the logarithm of the
  core the retrains are at 0.235 to 0.247 on chromosome 21, and the baseline seeds at 0.219 to
  0.232 (`runs_chr21.tsv`).

### 1.2 What is ruled out, and by what

| Candidate | Verdict | Evidence |
|---|---|---|
| (a) Training code differs between the kits | Ruled out | The baseline kit and the retrain kits differ in two files of the training and model code. `tools/minicandi/mm_head.py`: the new kit adds two outputs (`core`, `n_core`) and one constant; `mu` and `n` are unchanged. `tools/minicandi/dataset.py`, lines 476 to 522: a listed defective experiment is never a source of the average; in training mode it was already deleted, so training is unchanged. `train.py`, `losses.py`, `contract.py`, `extra_inputs.py`, the configuration file and `src/` have equal MD5 sums. |
| (a) Data, settings, hardware | Ruled out | `run.json` of baseline seed 0 against each retrain: `tables_sha256` equal (`8a1b1b32...`), `torch` 2.6.0, `workers` 11, 20,000 steps, 160,000 windows, no configuration key differs outside the key of the arm. Learning rate equal at every logged step. All nodes have the same CPU type (`turin`). Both wrappers set the thread count to the CPU count. |
| (a) Training, second method | Ruled out | The training loss of step 1 is 1.174571 in baseline seed 0 and in every same-start retrain. At step 50 the embedding probe and the first cross-cell statistics run agree with baseline seed 0 to six decimals (1.449911). At step 20,000 the same batch gives 0.960 to 0.968 in all runs. The mean loss of the last 2,000 steps is 1.107 to 1.113 in all same-start runs (baseline seed 0: 1.109). |
| (a) The current kit makes taller models | Ruled out | Two retrains of this week with a current kit (cross-cell statistics) have heights of 1.16 and 1.11 times seed 0, and best slopes of 0.72 and 0.93 (36 and 27 experiments). Baseline seeds 1 and 2 are at 1.04 to 1.10. Three short runs of the unchanged configuration with a current kit (2,500 steps) are at 0.99 to 1.09. |
| (b) A rendering step fitted on the baseline | Ruled out as the cause | The shift is in the stored cores, before any rendering. The scorers of the embedding and DNA leads apply no ceiling and no shrinkage. The frozen recipe has a shrinkage factor per mark group (0.31 to 0.73) that was fitted for the baseline; it is the same linear map for every run. |
| (c) A different prediction path | Ruled out | The stored request of every core file (covariates of the target, list of input experiments, evaluation set) is equal between baseline seeds 0 and 1 and the embedding and DNA runs for all 43 experiments. The checkpoint hash stored in the baseline cores equals the hash of the checkpoint file for seeds 0, 1 and 2. Two leads (embedding probe, hyperparameter search) predicted a baseline core again with their kit and got the stored core exactly (largest difference 0.0). |
| (c) Different scorers | Ruled out | One scorer on all runs gives the numbers of the leads: best slope 1.008, 0.771, 0.929 for baseline seeds 0, 1, 2 and 0.669, 0.675, 0.680 for the three retrains. |
| (d) Seed 0 is unusual | Partly true | Seed 0 has the right height (slope 1.008) and seeds 1 and 2 are a little taller (0.771, 0.929; height 1.04 to 1.10). But the three retrains are taller than all three seeds (height 1.26 to 1.36). Seed 0 is low on repressive marks: seeds 1 and 2 are +0.048 and +0.043 above it in rendered correlation, as the retrains are (+0.033 to +0.057). |
| (e) The retrains start from trained baseline weights | Ruled out | "The weights of baseline seed 0" means the untrained initial weights of seed 0. The loss of step 1 (1.17) is the loss of an untrained model. |
| Deduplication saturates the peaks, so the loss cannot see the height | Ruled out | At the top 1% of core bins the expected counts rise by 0.97 of a rise of the core (median of 42 experiments; lowest 0.76). The count likelihood sees the height. |

### 1.3 The two remaining candidates

Heights against baseline seed 0 (median ratio over experiments; share of experiments taller):

| Run | Kit | Height | Share taller | Median best slope |
|---|---|---|---|---|
| Baseline seed 1 | baseline | 1.04 to 1.10 | 53% | 0.771 |
| Baseline seed 2 | baseline | 1.09 to 1.10 | 67% to 70% | 0.929 |
| Cross-cell statistics, median and interquartile range (27 experiments) | current | 1.10 to 1.11 | 67% | 0.931 |
| Cross-cell statistics, mean and standard deviation (36 experiments) | current | 1.15 to 1.16 | 100% | 0.715 |
| DNA encoder | current | 1.25 to 1.26 | 100% | 0.675 |
| Coarse-scale loss | current | 1.34 to 1.35 | 100% | 0.680 |
| Embedding probe | current | 1.36 | 98% | 0.669 |
| Model with four times the parameters | current | 1.45 to 1.47 | 100% | 0.570 |

1. **The arms themselves (ranked first).** The two runs that change the model least are the least
   shifted, and the largest model is the most shifted. Three of the four shifted runs add
   capacity (embedding, encoder, parameters). Against it: the coarse-scale loss adds no capacity
   and is as tall as the embedding probe, and the changes are unrelated.
2. **Variation between runs of one global height factor.** Between same-start runs the height
   differs by nearly one factor for all experiments (standard deviation of the log ratio over
   experiments 0.08 to 0.13; between different seeds 0.23 to 0.32, `pairs_chr21.tsv`). So "taller
   in every experiment" is one observation per run, not 43. The first cross-cell statistics run
   starts exactly as the unchanged model and adds 16 parameters, and it is 15% taller in every
   experiment. Baseline seed 0 would be the lowest of seven such runs, which has a chance of 1 in 7
   if the runs are exchangeable. Against it: four arms sit above both cross-cell runs.

The distance between checkpoints does not separate the candidates: baseline seed 0 is 0.20 to
0.23 from each same-start run, and the same-start runs are 0.21 to 0.23 from each other
(`wdist.tsv`; different seeds are at 1.27).

## 2. Which results are affected

Height-matched differences below are "order of the run, heights of seed 0, minus seed 0".

| Lead | Correlation verdict | Squared-error statement | Change |
|---|---|---|---|
| Embedding probe | Stands. Tie as trained (+0.007, SE 0.006) and height-matched (-0.000, SE 0.004). Own row against unknown row is inside one run and is not touched. | "Worse by 0.21" is height only (+0.010 height-matched). | The gain on repressive marks (+0.057) is seed 0 being low, as that lead wrote. This arm is same-seed too, so its height-matched values are decompositions, not corrections (2026-12-20). The verdict does not turn on it: the arm is a tie under both readings. |
| DNA encoder | Stands: no value. Height-matched -0.005 (SE 0.004). | The loss on sharp marks (+0.29) is height only (-0.06 height-matched). | None for the verdict. This arm is same-seed too, so its height-matched values are decompositions, not corrections (2026-12-20). The verdict does not turn on it: the arm is a tie under both readings. |
| Coarse-scale loss | **Withdrawn for this arm on 2026-12-20, and only for this arm, because the arm is same-seed.** The coarse run is seed 0 and training is deterministic at a fixed seed (the control retrain of section 3, read in section 4), so the as-trained gain of +0.020 on broad active marks (12 of 13 experiments) is caused by the term and is read as trained. The height-matched +0.008 (SE 0.003, 10 of 13) is the rank-ordering part of that gain, not a corrected value. | **Withdrawn on the same ground.** The loss on sharp marks (+0.55 here, +34% in that lead's table) is height in mechanism (-0.02 height-matched), but the taller peaks are the term's own doing, so the loss is real. | "Trades sharp-mark error for broad-mark correlation" is shown, with both sides measured. See `../coarse-loss/RESULT.md` section 11. No recipe change either way. |
| Cross-cell statistics | Not affected by a kit effect. | Its two runs are 11% and 16% taller, so their squared errors carry a height part of about +0.03 to +0.10. | Compare squared errors height-matched. |
| Hyperparameter search | The proxy rounds compare runs of this week with each other and are not affected. | The rule for finalists allows a loss of 5% in squared error against the stored seeds. Height alone moves the squared error by 20% to 35% (and by 25% between baseline seeds 0 and 1). | **Narrowed on 2026-12-20 to across-seed comparisons, as for the coarse-scale loss.** Judge a finalist against a different seed on correlation and on height-matched squared error. Judge a same-seed finalist as trained: determinism makes its height a reproducible property of that configuration, so a raw worsening counts against the setting. **The finished verdict does not change and needs no recomputing.** The full-length run came back a tie, 1.072971650657464 seed noise against a threshold of 2, and the guard's threshold is built on across-seed spread, which determinism does not touch. |
| Model with four times the parameters | Not checked beyond this table. | It is the tallest run (1.46); its squared error is +0.28 as trained and -0.01 height-matched. | Same as above. |

Proposal (the PI decides): a squared error of one run against the stored seeds is not a
measure of the change under test. Report it height-matched, or report the best slope beside it.

## 3. The cheapest decisive test

**A control retrain of the unchanged configuration, seed 0, with a current kit.** Not run by this
lead: it was above my cap. It was run on 2026-12-19 and its reading is in section 4, item 1.
Cost: training about 63 CPU-h used (96 reserved, 12 CPUs for 8 hours), prediction of
43 experiments on chromosomes 8 and 21 about 16 CPU-h used (32 reserved), scoring with `fam.py`
0.5 CPU-h. Total about 80 CPU-h used, 128 reserved.

Reading, fixed now. Height of the control against stored baseline seed 0:
- 1.16 or lower, and not taller in every experiment: the shift belongs to the arms (candidate 1).
  Each arm then needs its own explanation, and capacity near the input is the first suspect.
- 1.25 or higher: the height varies between runs (candidate 2). Then no squared error of a single
  run can be read, and the baseline needs more than one same-start control.
- Between: not decided; a second control with another seed (the same cost) is needed.

## 4. What I could not verify

1. Which candidate of section 1.3 is true. This needs the control retrain. **Settled on
   2026-12-19 by that retrain: candidate 1, the arms themselves.** The control trained seven hours
   from scratch, on another node and with another code kit, and produced a checkpoint
   byte-identical to stored baseline seed 0, md5 `bf0a08290e10e916ca760afd4ad13a74` for both. Its
   height ratio is 1.000 on chromosomes 8 and 21 with no experiment taller
   (`ctrl/ctrl_reading.tsv` on Fir under
   `/scratch/mforooz/t434/leads/height-shift/ctrl/`). Training is deterministic at a fixed seed,
   so candidate 2 is falsified and the height shift of each arm belongs to that arm. The
   height-matching rule of this diagnosis is narrowed to across-seed comparisons (PI, 2026-12-20);
   see the amended rows of section 2.
2. Why the height can move by 26% to 47% while the held-out loss stays at 1.249 to 1.252.
   Deduplication does not hide it. I did not measure the predicted size or the loss at the peaks.
3. The cross-cell statistics runs had 36 and 27 of 43 stored cores when my job ran.
4. Chromosome 1 and the frozen scorer's board were not used. The coarse-scale lead's own tables
   (three chromosomes, frozen scorer) show the same sharp-mark loss.
5. The height-matched differences use baseline seed 0 only, not the mean of three seeds.
6. The swap keeps the predicted size of the run that gives the order. Its effect was not separated.

## Compute and files

Two jobs on Fir, 8.0 CPU-h reserved of 15, 1.4 CPU-h used (`JOBS.tsv`). No job is running.
Scripts: `fam.py` (one scorer, pairwise heights), `swap.py` (the swap), `wdist.py` (checkpoint
distances), `analyze.py`, `analyze_swap.py`. Tables: `runs_chr21.tsv`, `runs_chr8.tsv`,
`pairs_*.tsv`, `groups_*.tsv`, `per_experiment_chr21.tsv`, `swap_summary.tsv`, `wdist*.tsv`.
Per-experiment files are on Fir under `/scratch/mforooz/t434/leads/height-shift/{fam,swap}`.
Baseline kit: `/project/def-maxwl/mforooz/onion_kit/T434C7`. Retrain kits: the folders
`T434L*` beside it. Baseline runs:
`/project/def-maxwl/mforooz/ONION/runs_t434/base_mm_nd_trainonly/seed{0,1,2}`.

**TL;DR:** The lower slope, the higher squared error and most of the higher core correlation are
one effect: the cores of the three retrains have peaks 26% to 36% taller than baseline seed 0.
Giving seed 0 the heights of a retrain reproduces the symptoms, and giving a retrain the heights of
seed 0 removes them. The kit, the data, the hardware, the prediction path, the scorers and the
rendering are ruled out; two retrains made with a current kit are only 11% and 16% taller. The
correlation verdicts of the embedding probe and the DNA encoder stand. Whether the arms cause the
taller peaks or the height varies between runs needs one control retrain of the unchanged
configuration (about 80 CPU-h used, 128 reserved), which I did not run.

**Amended 2026-12-20.** The control retrain was run and reproduced baseline seed 0 byte for byte
(section 4, item 1), so training is deterministic at a fixed seed and the arms cause the taller
peaks. The height-matching rule is narrowed to across-seed comparisons. For the coarse-scale loss,
which is a same-seed arm, the cut of the broad-mark gain from +0.020 to +0.008 and the reading of
its sharp-mark loss as height only are both withdrawn: the term caused the taller peaks, so both
sides of its trade are real. The withdrawal is for that arm, on the ground that it is same-seed,
and not for across-seed comparisons, where this diagnosis's correction still holds. The reopened
reading is `../coarse-loss/RESULT.md` section 11.
