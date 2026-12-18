# Lead: a bigger model (about 4 million parameters, one seed)

Date: 2026-12-18. All numbers come from the files in this folder; each table names its file.

## 1. The answer

A model with 4,005,705 parameters, trained once with the configuration of the scored model
(993,615 parameters) and only the parameter budget changed, tied with the unchanged model on the
pilot board: its projected board value was 0.2830, and the three seeds of the unchanged model gave
0.2731, 0.2904 and 0.3050. The larger model had a slightly lower held-out loss (1.2487 against
1.2498 to 1.2511), a higher rank correlation in every group of experiments, and larger squared
errors on the sharp active marks. One seed gives a direction only, and the measured direction is
"no gain on the board from size alone".

## 2. The comparison

Terms. The pilot board is the validation board scored on chromosomes 1, 8 and 21 only, with the
frozen scorer, on 43 experiments that the model predicts. The projected board value is the
genome-wide board value that an arm would have if its ratio to the three-seed mean on the pilot
chromosomes held genome-wide (`analyze.py`, part 2); lower is better. The combined rank is the mean
rank among 11 entries (10 published entries and the arm). Every arm was rendered with no blend
with the neighbor-cell regression and no ceiling, through one code path
(`slurm/t434/lead_bigger_model_job.sh`). The seed range is the largest minus the smallest value of
the three seeds of the unchanged model. It is the yardstick: a difference smaller than the seed
range is a tie.

Board (files `by_group.tsv`, `board45.tsv`):

| quantity | 1 M seed 0 | 1 M seed 1 | 1 M seed 2 | 4 M seed 0 | 4 M minus 1 M seed 0 | seed range (noise) |
|---|---|---|---|---|---|---|
| projected board value, 45 experiments | 0.2904 | 0.3050 | 0.2731 | 0.2830 | -0.0074 | 0.0319 |
| projected board value, 43 model experiments | 0.2820 | 0.2973 | 0.2640 | 0.2742 | -0.0078 (95% interval over experiments -0.051 to +0.033) | 0.0333 |
| combined rank, 43 model experiments | 3.73 | 4.23 | 3.56 | 3.77 | +0.04 | 0.67 |

The eight ranked measures on the pilot chromosomes, paired over the 43 experiments
(`pilot_paired.tsv`). For the six squared-error measures the entry is the mean log ratio (positive
is worse); for the two correlations it is the mean difference (positive is better). The noise
column is the largest of the three seed-against-seed values of the same statistic.

| measure | 4 M seed 0 against 1 M seed 0 | noise (largest seed against seed) | verdict |
|---|---|---|---|
| squared error, all bins | +0.122 | 0.177 | tie |
| linear correlation | +0.002 | 0.006 | tie |
| rank correlation | +0.048 | 0.025 | better, outside the seed values |
| squared error, promoters | +0.192 | 0.277 | tie |
| squared error, gene bodies | +0.121 | 0.185 | tie |
| squared error, enhancers | +0.183 | 0.258 | tie |
| squared error, top 1% of bins by truth | -0.012 | 0.146 | tie |
| squared error, top 1% of bins by prediction | +0.247 | 0.342 | tie |

The ninth measure of the scorer (squared error weighted by the variance of the truth across cell
types) is not in the table. The frozen board does not rank it, and the pilot scoring path does not
compute it.

Second route, without the projection (`rank_among_four.tsv`): the four single-seed models were
ranked against each other on the eight measures in every experiment (1 is best, 2.5 is chance).
The mean ranks were 2.63, 2.85 and 2.38 for the three seeds of the unchanged model and 2.14 for the
4 M model. The 4 M model beat seed 0 of the unchanged model in 22 of 43 experiments. This agrees
with the board: no separation beyond the seeds.

Third route, the loss (`curves_heldout.tsv`, `curves_tail.tsv`, figure `curves.svg`). The held-out
loss is the training loss on 128 fixed windows, the same windows for every run.

| run | held-out loss at the end | mean of the last quarter | training loss, mean of the last quarter |
|---|---|---|---|
| 1 M seed 0 | 1.2511 | 1.2520 | 1.1262 |
| 1 M seed 1 | 1.2501 | 1.2519 | 1.1361 |
| 1 M seed 2 | 1.2498 | 1.2498 | 1.1449 |
| 4 M seed 0 | 1.2487 | 1.2500 | 1.1246 |

The 4 M model ended 0.0011 below the best seed of the unchanged model; the seed range was 0.0013.
With the same seed the two sizes saw the same windows in the same order, and the training loss of
the 4 M model followed that of the 1 M model within 0.002 in the last quarter. The 4 M model was
not improving faster at the end: its held-out loss fell 0.0009 per 1,000 steps in the last
quarter, against 0.0002 to 0.0010 for the unchanged model. The learning rate decays to zero at
step 20,000 in both, so both curves flatten by schedule.

## 3. By mark group and by availability

Projected board value and combined rank (`by_group.tsv`). n is the number of experiments.

| set | n | board, 1 M seeds 0 / 1 / 2 | board, 4 M | seed range | rank, 1 M seeds 0 / 1 / 2 | rank, 4 M |
|---|---|---|---|---|---|---|
| sharp active (H3K4me3, H3K27ac, H3K4me2, H3K9ac) | 12 | 0.212 / 0.204 / 0.215 | 0.242 | 0.011 | 2.54 / 2.44 / 2.58 | 3.37 |
| other acetylation and H2A.Z | 11 | 0.209 / 0.291 / 0.239 | 0.217 | 0.082 | 2.51 / 3.55 / 2.86 | 2.61 |
| broad active (H3K4me1, H3K36me3, H3K79me2, H3K79me1, H4K20me1) | 13 | 0.387 / 0.382 / 0.306 | 0.339 | 0.081 | 5.25 / 6.19 / 4.42 | 5.05 |
| repressive (H3K27me3, H3K9me3) | 6 | 0.346 / 0.332 / 0.332 | 0.318 | 0.014 | 5.32 / 5.15 / 5.15 | 4.20 |
| accessibility (DNase-seq) | 1 | 0.183 / 0.183 / 0.183 | 0.183 | 0.000 | 2.20 / 2.20 / 2.20 | 2.20 |
| cell type with more than 12 training assays | 21 | 0.283 / 0.350 / 0.293 | 0.300 | 0.066 | 3.73 / 4.85 / 3.96 | 4.05 |
| cell type with 12 or fewer training assays | 22 | 0.281 / 0.247 / 0.237 | 0.250 | 0.044 | 3.73 / 3.65 / 3.17 | 3.51 |
| assay carried by 3 or fewer training cell types | 4 | 0.323 / 0.417 / 0.240 | 0.350 | 0.177 | 4.53 / 8.50 / 2.88 | 5.73 |
| assay carried by more than 3 training cell types | 39 | 0.278 / 0.285 / 0.267 | 0.267 | 0.019 | 3.65 / 3.79 / 3.63 | 3.57 |

Two sets fell outside the seed values, in opposite directions.
- Sharp active marks: the 4 M model was worse (board 0.242 against 0.204 to 0.215; rank 3.37
  against 2.44 to 2.58). Its squared errors were about 20% larger (mean log ratio +0.12 to +0.23
  on the six error measures, seed values at most 0.10; `pilot_paired_by_group.tsv`).
- Repressive marks: the 4 M model was better (board 0.318 against 0.332 to 0.346; rank 4.20
  against 5.15 to 5.32), with linear correlation +0.070 (seed values at most 0.044) and rank
  correlation +0.097 (at most 0.068). This set has 6 experiments.

The rank correlation was higher for the 4 M model in every set except accessibility (+0.02 to
+0.10; seed values at most 0.07). The measures per set are in `pilot_paired_by_group.tsv`.

Neither availability split showed a gain: the cell types with many training assays did not
benefit more than the others, and the assays carried by few training cell types have 4 experiments
and a seed range of 0.18.

## 4. Proposal

1. Do not change the model size in the recipe. Size alone did not move the pilot board beyond the
   seed spread, and the 4 M model costs 2.9 times the compute per window at prediction.
2. Treat the model as limited by something other than capacity at 160,000 training windows: the
   training loss of the 4 M model was within 0.002 of the 1 M model on the same data order.
3. The seed spread on the pilot board (0.032) is 6 times the genome-wide resampling noise (0.005).
   A single-seed arm cannot resolve a gain below about 0.03 on this board. Every lead that compares
   one seed with one seed has this limit; the three-seed mean is the safer baseline.

## 5. What existed before (search result)

Larger models had been trained before, and the earlier diagnosis missed them. On Fir,
`/project/def-maxwl/mforooz/ONION/runs_rcp/` holds a 2 M run (2,029,660 parameters) and a 4 M run
(4,005,689 parameters), 3 seeds each, from 2026-11-23, on an earlier recipe: 80,000 training
windows, no cross-cell average input, the earlier output head, the earlier data tables. They were
scored on a 16-region development board only. Their held-out losses were 0.8627 (1 M), 0.8611
(2 M) and 0.8612 (4 M), mean of 3 seeds, with seed ranges of 0.001 to 0.002, and the recorded
reading at the time was "no gain beyond range". No larger run exists for the current
configuration in `runs_t434` or in the other run folders (search: every `run.json` three levels
deep under `ONION/runs*` with a parameter budget of 2 million or more). So three sizes, two
recipes and two training lengths now agree.

## 6. Next steps, ranked

1. More training windows at 1 M and at 4 M, one seed each (about 2 x 160,000 more windows; about
   60 CPU-h for training plus 55 CPU-h for pilot prediction per arm). The earlier recipe search
   gave its highest score to doubled windows and none to size; the interaction (a larger model needs
   more windows) is untested.
2. Two more seeds of the 4 M model (about 85 CPU-h each with pilot prediction and scoring), only if
   the sharp-active loss and the repressive gain matter for a decision. They would show whether the
   two opposite effects are real.
3. A genome-wide score of the existing 4 M model (about 350 CPU-h of prediction) is not worth its
   cost before step 1 or 2 shows a gain.

## 7. What I could not determine

- Whether the opposite effects on sharp active and repressive marks are real. One seed of the 4 M
  model against three seeds of the 1 M model cannot separate them from seed noise.
- Whether the pilot board agrees with the genome-wide board for this arm. The projection assumes
  it; the three-seed mean projects onto its own genome-wide value by construction.
- The ninth measure, as stated above.
- The cause of the larger squared errors on sharp marks. With no shrinkage at all the gap was
  larger (mean log ratio of squared error +0.31 against +0.12 with the recipe's shrinkage), which
  points to prediction amplitude and not to peak position, but this was not tested.
- The effect of size together with a longer schedule, a different depth, or a wider context. Only
  the width changed (25 to 55 channels at the finest level; 4 levels in both).

## Compute

Reserved 282 of 300 CPU-h; used 90.0 CPU-h (`JOBS.tsv`; `sacct` on Fir). Training took 2 h 34 min
on 12 CPUs (0.44 s per step; the unchanged model's seed 0 took 5 h 17 min on a slower node).
Prediction took 34 to 48 min per experiment on 2 CPUs. No job is running.
