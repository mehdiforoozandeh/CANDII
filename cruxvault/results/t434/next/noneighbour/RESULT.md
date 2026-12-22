# A miniCANDI that needs no neighbor cell types: result

Status: COMPLETE (2026-12-22). Sections "The proxy", "The rule" and "Decisions" 1 to 9 were written and
committed before any score was read. Branch `exp/t434-next-noneighbour`.

## Answer

1. **No model alone meets the bar.** The three trained variants close 20% to 28% of the gap
   between the model alone and the recipe's blend in correlation. The gap is 0.040 for seed 0;
   the noise floor is 0.004.
2. **The neighbor definition can be removed and the blend kept.** A ridge with no nearest-cell
   predictors, fitted on every training cell type that has the target assay, loses 0.005 in
   correlation against the recipe's blend (floor 0.004) and ties it in squared error.
3. **Best variant: the unchanged model blended with that all-cell ridge.** It needs no new
   training and no definition of neighboring cell types. It still needs a blend. Its price is
   0.005 in correlation, about one seventh of the blend's gain of 0.034.
4. **Equal assay weight did not replicate.** Seed 0 gained 0.011 in correlation alone and tied
   the recipe's blend with the all-cell ridge. Seed 1 lost 0.013 alone and fell below the bar.
   The two-seed mean is no effect.
5. **No full training is recommended.** No trained variant earned it.
6. **The low-rank cell code ties the plain cross-cell mean** inside the blend (+0.0006 in
   correlation). It is ahead on the two outlier cell types C25 and C31.

## The question

The final recipe blends the model's prediction with a ridge regression (a linear model with a
penalty on large weights) at model share 0.25. The ridge is fitted per target on up to 5 training
cell types, and it has 5 "nearest cell type" predictors. The PI wants a variant that needs no
definition of neighboring cell types and that scores at least as well.

## The proxy

- Data: the 43 validation experiments that have a model prediction; chromosomes 8 and 21, every
  bin that the frozen scorer keeps (the dead start of chromosome 21 is never sampled alone);
  tables `eic_v1_3` (decision 1).
- Rendering: as recipe version 2 renders. The tag cap of the run type, no shrinkage, no ceiling,
  the mixed control. Nothing is fitted on a scored experiment.
- Measures per experiment: (1) Pearson correlation of the rendered track with the measured track
  at 25 bp; (2) log of the squared error over the variance of the measured track at 25 bp. Both at
  1 kb as secondary measures. The proxy score of a model is the mean over the 43 experiments.
- Baseline: the unchanged model, seeds 0, 1 and 2, full training (20,000 steps), stored cores.
  The blended baseline is the recipe's blend of the same seed: model share 0.25, mean-matched, the
  ridge of the validation board.
- Noise floor: 2 times the standard deviation (n - 1 form) of the three per-seed means of the
  baseline, computed for the form that is the reference of the comparison.
- Script: `score_v.py` (on Fir), `analyze.py` (here).

## The rule (fixed before any score)

A candidate is judged on the two primary measures against the blended baseline of its own seed.

- **Meets the bar**: on both primary measures the candidate is not worse than the blended baseline
  by more than the noise floor ("ties"), or is better by more than the floor on both ("beats").
- **Below the bar**: otherwise. For a candidate below the bar the report gives the share of the
  gap between the model alone and the blended baseline that the candidate closes.
- A candidate with one seed gives a direction. A verdict needs the candidate's second seed.
- A ridge rule without neighbors is judged the same way, with the blended baseline as reference,
  and also against the shipped rule refitted on the same two chromosomes.

## Candidates of cycle 1

| Candidate | What it is | Needs at prediction time |
|---|---|---|
| Linear cross-assay skip (`lxs`) | The model gets the ridge's own path inside the network: one log-linear map per target assay from the visible assays of the same cell type and from the cross-cell mean, at 25 bp, shared by all cell types, trained with the model (`tools/minicandi/lxs_head.py`, 5,072 new weights). | The model alone. No ridge, no reference panel beyond the cross-cell mean that the model already reads. |
| Equal assay weight (`lossbal`) | The unchanged model trained with the same gradient scale for every assay (`loss_assay_weight = equal`), so that assays held by few cell types are not outweighed. | The model alone. |
| Both (`lxsbal`) | The two changes together. | The model alone. |
| Ridge, 5 fit cell types by shared assays (`top5`) | The recipe's ridge without its nearest-cell predictors and without any ranking of cell types: predictors are the same cell type's assays and the cross-cell mean; the 5 fit cell types are those with the most assays in common, ties by cell id (`tools/t434/nn_ridge.py`). | The blend stays. No neighbor definition. |
| Ridge, all cell types (`all`) | The same, fitted on every training cell type that has the target assay. | The blend stays. No neighbor definition. |
| Ridge, all cell types, low-rank cell code (`lowrank`) | The all-cell ridge with the cross-cell mean replaced by the mean plus 3 directions of variation over cell types, weighted by a code of the cell type that is solved from its own measured assays. | The blend stays. No neighbor definition. |

## Results

Source of every number: `analyze.py` on `score_all/` (43 files, one per experiment), tables
`verdict.tsv`, `proxy.tsv`, `noise.tsv`, `by_group.tsv`, `proxy_check.tsv`. "r" is the Pearson
correlation at 25 bp, higher is better. "log mse" is the log of squared error over variance at
25 bp, lower is better. A difference is candidate minus reference, with the standard error of the
paired difference over the 43 experiments (SE).

### The proxy is validated, and its noise floor

- Check on 7 variants with known genome-wide results (the plain blend at model shares 0, 0.1,
  0.25, 0.45, 0.625, 0.8, 1): the Spearman rank correlation between the proxy mean and the
  genome-wide board value is 0.929 for r and 0.929 for squared error. The brief asks for at
  least 5 variants. The proxy is not labeled provisional.
- Noise floor (2 x SD of the three baseline seed means): r 0.0040 and log mse 0.0260 for the
  recipe's blend; r 0.0053 and log mse 0.0914 for the model alone.
- The gap to close, model alone minus its own blend: r -0.0400, -0.0379, -0.0383 for seeds 0, 1,
  2; log mse +0.062, +0.121, +0.065.

### Trained variants, model alone (seed 0, paired with baseline seed 0)

| Variant | r alone | vs recipe's blend: r (SE) | vs recipe's blend: log mse (SE) | vs baseline alone: r (SE) | Share of the r gap closed | Verdict |
|---|---|---|---|---|---|---|
| Baseline, seed 0 | 0.5589 | -0.0400 (0.0085) | +0.062 (0.037) | 0 | 0% | below the bar |
| Equal assay weight | 0.5702 | -0.0286 (0.0070) | +0.058 (0.037) | +0.0114 (0.0052) | 28% | below the bar |
| Linear cross-assay skip | 0.5677 | -0.0311 (0.0080) | +0.025 (0.050) | +0.0089 (0.0048) | 22% | below the bar |
| Both | 0.5670 | -0.0319 (0.0079) | +0.030 (0.043) | +0.0081 (0.0063) | 20% | below the bar |

Each variant improves the model alone in r by more than the floor of the model alone (0.0053).
The two changes do not add. The linear skip gives the model the ridge's linear path with weights
shared over cell types. The ridge fits its weights per target, on the cell types that have the
target assay. The result says that the per-target fit, not the linear path, carries the gain.

### Ridge rules without a neighbor definition (blend at model share 0.25, three-seed ensemble)

| Ridge rule | Fit cell types (median) | r of the blend | vs recipe's blend: r (SE) | vs recipe's blend: log mse (SE) | Verdict |
|---|---|---|---|---|---|
| Recipe's stored ridge (reference) | 5 | 0.6011 | 0 | 0 | reference |
| Shipped rule refitted on chromosomes 8 and 21 | 5 | 0.6004 | -0.0007 (0.0014) | -0.005 | ties |
| Shipped fit cells, no nearest-cell predictors | 5 | 0.5945 | -0.0066 (0.0029) | +0.012 | below the bar |
| 5 fit cells by shared assays, no nearest-cell predictors | 5 | 0.5964 | -0.0047 (0.0029) | +0.012 | below the bar |
| All cell types, no nearest-cell predictors | 11 (3 to 29) | 0.5959 | -0.0053 (0.0033) | -0.020 (0.028) | below the bar in r by 0.0013 past the floor; ties in squared error |
| All cell types, low-rank cell code (3 directions) in place of the mean | 11 | 0.5964 | -0.0047 (0.0046) | -0.026 (0.055) | below the bar in r by 0.0007; ties in squared error |

Without any model, the all-cell ridge alone scores r 0.5888 and log mse -0.275. The cross-cell
mean alone scores r 0.4517.

### Trained variants blended with the all-cell ridge (no neighbor definition; seed 0)

| Model | r | vs recipe's blend of baseline seed 0: r (SE) | log mse (SE) | Verdict |
|---|---|---|---|---|
| Baseline seed 0 | 0.5935 | -0.0053 | -0.023 | below the bar |
| Equal assay weight | 0.5978 | -0.0011 (0.0039) | -0.033 (0.036) | ties: meets the bar (one seed: a direction) |
| Linear cross-assay skip | 0.5913 | -0.0075 (0.0037) | -0.022 (0.035) | below the bar |
| Both | 0.5948 | -0.0040 (0.0036) | -0.043 (0.044) | at the floor |

With the recipe's own ridge, the equal-assay-weight model scores r 0.6030, that is, +0.0041
(SE 0.0023) against the recipe's blend of baseline seed 0: at the floor, a tie.

### The second seed of equal assay weight (paired with baseline seed 1)

| Form | Seed 0: r diff (SE) | Seed 1: r diff (SE) | Mean r diff | Seed 0: log mse diff | Seed 1: log mse diff | Verdict |
|---|---|---|---|---|---|---|
| Alone, vs baseline alone | +0.0114 (0.0052) | -0.0131 (0.0047) | -0.0009 | -0.004 | +0.067 | no effect; the seeds disagree |
| Alone, vs recipe's blend | -0.0286 | -0.0510 | -0.0398 | +0.058 | +0.188 | below the bar |
| With the all-cell ridge, vs recipe's blend | -0.0011 (0.0039) | -0.0057 (0.0038) | -0.0034 | -0.033 | -0.030 | seed 1 below the bar in r; no better than the unchanged model with the same ridge (-0.0053, -0.0051) |
| With the recipe's ridge, vs recipe's blend | +0.0041 (0.0023) | -0.0003 (0.0015) | +0.0019 | -0.010 | -0.011 | ties |

The two seeds of the equal-assay-weight model alone differ by 0.022 in r (0.5702 and 0.5481).
The three baseline seeds span 0.005. Equal assay weight makes the training less stable.

### The low-rank cell code (the coordinator's lead candidate)

The code was tested as a ridge rule (`nn_ridge.py`, mode `lowrank`, rank 3). The basis is the top
3 directions of variation of the target assay over the other training cell types. The target
experiment and the cell type that is predicted are excluded from the basis. The code of a cell
type (3 numbers) is solved from that cell type's own measured assays, so it works for a new cell
type. The data study (`next/gaze/GAZE.md`) fitted the code on the target itself, which is an
upper bound.

- Predictor alone against the cross-cell mean alone: r +0.0130 (SE 0.0110), log mse -0.018.
  The direction is a gain, and it is inside its SE.
- Inside the ridge and the blend, against the plain mean: r +0.0006 (SE 0.0039), log mse -0.005.
  A tie.
- Rank 6 was not run. The in-model form (the code as a model input) was not built: the offline
  form ties, and a second statistic of the other cell types as a model input tied before
  (`leads/xcell-stats`).

### Outlier cell types C25 and C31 (3 of the 43 experiments)

| Form | r, C25 and C31 | log mse, C25 and C31 | r, the other 40 | log mse, the other 40 |
|---|---|---|---|---|
| Baseline ensemble alone | 0.6675 | -0.118 | 0.5601 | -0.218 |
| Recipe's blend | 0.6992 | -0.229 | 0.5938 | -0.270 |
| Blend with the all-cell ridge | 0.7095 | -0.397 | 0.5873 | -0.279 |
| Blend with the low-rank ridge | 0.7232 | -0.521 | 0.5869 | -0.276 |
| Cross-cell mean alone | 0.5261 | +0.003 | | |
| Low-rank predictor alone | 0.5936 | -0.212 | | |
| Equal assay weight alone (seed 0) | 0.6483 | +0.043 | 0.5644 | -0.226 |
| Linear skip alone (seed 0) | 0.6918 | -0.206 | 0.5584 | -0.242 |
| Equal assay weight with the all-cell ridge (seed 0) | 0.7018 | -0.475 | 0.5900 | -0.285 |

On the two outlier cell types the neighbor-free forms are ahead of the recipe's blend. The 5
neighbors of an outlier cell type are poor matches, and a fit on all cell types is not hurt by
that. Three experiments are a small sample. The loss of the neighbor-free forms is in the other
40 experiments (r -0.006).

## Best variant, cost, and recommendation

- **Best variant:** keep the trained model, and replace the neighbor ridge by the all-cell ridge
  (`tools/t434/nn_ridge.py --mode all`): predictors are the same cell type's assays and the
  cross-cell mean; fit cells are every training cell type with the target assay. Blend as recipe
  version 2 (model share 0.25, mean-matched). Against the recipe's blend: r -0.0053 (SE 0.0033,
  floor 0.0040), log mse -0.020 (SE 0.028, floor 0.026). By the rule it is below the bar in r by
  0.0013, and it ties in squared error. It is ahead on the outlier cell types C25 and C31.
- **Cost of the ridge:** on chromosomes 8 and 21, 137 s and 10.5 GB for the largest target (29
  fit cells), against 84 s and 7.3 GB for the shipped rule.
- **Recommendation on a full 3-seed whole-genome training:** no. The trained variants do not meet the bar alone, and equal assay
  weight did not replicate. The all-cell ridge needs no training: it can be fitted for the models
  of the final recipe at the cost of one ridge pass. For reference, a full training set costs,
  by the reservations of `slurm/t434/submit_final.sh`: 88 CPU-h per training, 3 seeds, the
  train-only and the train-plus-validation sets, so 6 x 88 = 528 CPU-h. None was started.
- **Open choice for the PI:** accept 0.005 in correlation to remove the neighbor definition, or
  keep the shipped ridge. A genome-wide board run of the all-cell ridge would settle the size of
  the price; it was not run here.
- **The PI's wish is met in part.** The neighbor definition is gone. The blend with a per-target
  linear fit remains, and that fit needs the other cell types that have the target assay. No
  tested change lets the model alone replace it.

## Compute

Cap 800 CPU-h. Measured by `sacct` on 2026-12-22: 388 CPU-h, of which 4 full trainings and one
cancelled start took about 300. Every job is in `JOBS.tsv`. Nothing
was written to /project on Fir.

## Tests

`pytest tests/test_minicandi_lxs_head.py tests/test_minicandi_mm_head.py
tests/test_t434_nn_ridge.py tests/test_t406_xcell_regress.py tests/test_docs.py`: 35 passed.
The full suite and `tools/golden.py check` were not run. The new code is reached only through a
new `model_file` and a new tool, so no existing number moves.

## TL;DR

No change to the model lets it drop the blend: the best closes 28% of the gap on one seed, and
that gain did not hold on a second seed. The neighbor definition can be removed today with no
training: a ridge on all cell types with no nearest-cell predictors costs 0.005 in correlation,
ties in squared error, and is better on the outlier cell types. The low-rank cell code ties the
plain mean. No full training is recommended.

## Decisions

1. **2026-12-21. The proxy uses tables `eic_v1_3`, not the new tables `eic_v1_7_acc34of34`.**
   Options: (a) new tables, short trainings of baseline and candidates; (b) old tables, full
   trainings of the candidates only. Chose (b). On the old tables three baseline seeds at full
   length, their cores on chromosomes 8 and 21, the validation ridge and a scorer already exist,
   so the baseline costs nothing and the noise floor comes from three full-length seeds. On the
   new tables no trained model exists yet (the final trainings were still running), so (a) needs
   about 130 CPU-h for two short baselines and gives a weaker yardstick. The new tables differ
   from the old ones in accessibility rows and control rows; the question here (can the model use
   same-cell assays and the cross-cell mean as well as a per-target ridge) does not depend on
   them. The recommended full training uses the new tables.
2. **2026-12-21. Full-length trainings (160,000 windows), not short ones.** The baseline seeds are
   full-length, and a candidate with a fast-learning linear path would be favored by a short run.
   Cost: 78 CPU-h reserved per training.
3. **2026-12-21. The proxy score is correlation and squared error, not the board rank.** The board
   rank needs the 10 rival tracks; the two measures are the board's own main ingredients (the
   board holds one correlation and six squared-error measures). The proxy is checked against the
   genome-wide boards of seven model shares (`proxy_check.tsv`).
4. **2026-12-21. Ideas not repeated, with the evidence.** A second statistic of the other cell
   types as an input (tie, `leads/xcell-stats`); a learned cell-type vector (tie, own row equals
   unknown row, `leads/xcell-embed`); attention over all training cell types after prediction
   (lost to the ridge by 0.027 on the board, `xcell_attn/RESULT.md`); training with the board's
   task (tie, `leads/masking`); a model four times larger (tie). Attention over all cell types
   inside the model was built and never trained; it is not run here because the nearest cell
   types add 0.002 to the ridge (`xcell_attn/RIDGE_SPLIT.md`), inside the noise of 0.005.
5. **2026-12-21. Why the linear skip.** `RIDGE_SPLIT.md` shows that the whole gain of the blend
   comes from fitting the same-cell assays and the cross-cell mean together, per target. The model
   receives both. The ridge has a direct bin-by-bin linear path between assays; the model mixes
   assays only through the U-Net trunk, and the cross-cell mean enters through one log layer
   (finding f419). The skip gives the model that path, with weights shared over cell types.
6. **2026-12-21. The skip starts at zero and draws no random number from the global stream**, so
   the run starts as baseline seed 0 with the same weights and the same training windows, and the
   comparison with baseline seed 0 is paired.
7. **2026-12-21. The ridge refits use chromosomes 8 and 21 only** (the scored chromosomes), and
   they never read the defective H3K4me3 library of KMS-11. The shipped rule is refitted the same
   way, so that the comparison of rules shares chromosomes and bins.
8. **2026-12-21. One seed per trained candidate in cycle 1; the best one gets a second seed** if
   it is within reach of the bar. Reserve: 424 of 800 CPU-h after the first submissions.
9. **2026-12-21. Kit.** `/scratch/mforooz/t434/next/noneighbour/kit` is a copy of
   `kit_T434F2` plus `lxs_head.py`, `nn_ridge.py` and their tests. Nothing is written to /project.
10. **2026-12-21. The low-rank cell code is tested offline first, as a ridge rule,** after the
    coordinator named it the lead candidate. Options: (a) offline, in the ridge; (b) as a model
    input, which needs a predictor store, a dataset hook and a training. Chose (a): it costs
    a few CPU-h and decides whether (b) is worth a training. Result: a tie with the plain mean, so
    (b) was not built.
11. **2026-12-21. The cell code is solved from the cell type's own measured assays,** never from
    the target track. A code fitted on the target is a fit on the scored experiment (PI rule).
12. **2026-12-21. Budget accounting.** The cap check uses measured CPU-h of finished jobs plus the
    caps of live jobs (`USED_CPU_H`), because array caps overstate use by a factor of about 10.
    The global gate `tools.t434.budget` ran before every submission with the full cap.
13. **2026-12-22. The linear-skip training was cancelled at 47 minutes and resumed on another
    node.** Its node ran at 60% of the speed of the two other trainings and would have passed the
    time limit. The node is in the exclude list.
14. **2026-12-22. The second seed goes to equal assay weight** (decision 8). It is the best model
    alone, and its blend with the all-cell ridge is the only neighbor-free form that ties the
    recipe's blend. The linear skip gets no second seed: it does not add to equal assay weight.
15. **2026-12-22. The audit that the session hook asked for was not run.** It belongs to another
    run (synthetic data), closed on 2026-12-12.
16. **2026-12-22. The coordinator reported a raised global limit (34,000 CPU-h).** The gate
    never refused a job of this lead, so `tools/t434/budget.py` was not edited.
