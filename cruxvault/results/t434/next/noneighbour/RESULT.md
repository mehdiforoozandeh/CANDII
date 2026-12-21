# A miniCANDI that needs no neighbor cell types: result

Status: IN PROGRESS. Sections "The proxy", "The rule" and "Decisions" 1 to 9 were written and
committed before any score was read.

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
