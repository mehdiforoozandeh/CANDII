# The two DNase-seq validation experiments that the entry filled with an average

Date: 2026-12-18. All numbers are genome-wide, on the validation board of 45 experiments and
11 entries (the 10 round-1 entries plus ours). Lower is better. The board mean is the mean over
experiments and bootstraps of min(0.5, rank / 12), where rank is our combined rank among the 11.
The noise of the board mean from resampling chromosomes is about 0.005.

## 1. The answer

The two experiments (DNase-seq in OCI-LY7 and DNase-seq in vagina tissue) had no model prediction
because of a gap in the data table, and no property of the model or of the two cell types blocks a
prediction. The model predicted both with the existing recipe steps (one seed, seed 0): the
vagina experiment moved from rank 9.8 to rank 1.0, and the OCI-LY7 experiment moved from rank 5.1
to rank 6.4 to 7.1, which is worse than the average fill. The board mean improved by 0.0076 at
model shares 1.0 and 0.625 and by 0.0080 at model share 0.25 (0.2539 to 0.2459), which is
1.5 to 1.6 times the noise, and all of the gain came from the vagina experiment.

Why the two had no target row. The data table (`measurements.tsv` of tables `eic_v1_3` on Fir)
holds one row per processed view of an experiment. The step that builds the list of prediction
targets (`tools/onion_eval/evalset.py`, `imputation_targets`) accepts only the base view of an
experiment, i.e. the view with an empty `arm_knob`. For these two experiments the base view was
never built into the count store that the table reads: `missing.tsv` of the same tables lists
both as "not built (no provenance.json)". The table holds only their pooled single-end view
(`arm_knob se`: single-end, 36 bp, deduplicated; 170.0 M reads for OCI-LY7, 77.8 M for vagina).
The target builder skipped that view, so the prediction step never saw the two experiments.
Both cell types have training inputs: OCI-LY7 has 9 histone marks and a control, and vagina has
H3K4me3, H3K27ac and a control.

## 2. The comparison

Board mean, from `reboard.tsv` (script `reboard.py`). "Before" is the existing board
(`../../capsweep/boards_w/`), reproduced by the script to 6 decimals (`reboard_check_old.tsv`).
"After" replaces only the two score files.

| model share in the blend | before | after | gain | noise | position before, after |
|---|---|---|---|---|---|
| 1.0 (model alone) | 0.2926 | 0.2850 | 0.0076 | 0.005 | 2, 2 |
| 0.625 (frozen recipe) | 0.2683 | 0.2607 | 0.0076 | 0.005 | 1, 1 |
| 0.25 (best share) | 0.2539 | 0.2459 | 0.0080 | 0.005 | 1, 1 |

Combined rank of each experiment among the 11 entries (mean over 10 bootstraps):

| experiment | average fill | model, share 1.0 | share 0.625 | share 0.25 |
|---|---|---|---|---|
| DNase-seq, vagina | 9.8 | 1.0 | 1.0 | 1.0 |
| DNase-seq, OCI-LY7 | 5.1 | 7.1 | 6.8 | 6.4 |
| DNase-seq, the one experiment already predicted (unchanged baseline, same code path) | 2.2 | 2.2 | 2.2 | 2.3 |

The baseline row is the same experiment on the same boards and was not rescored. The scoring
code path was checked by the reproduction of all three existing board means.

Per-measure values (`per_measure.tsv`, mean over bootstraps; gwcorr is the genome-wide Pearson
correlation, mse1obs is the squared error over the top 1 % of observed bins):

| experiment | measure | average fill | model, share 0.25 | best round-1 entry |
|---|---|---|---|---|
| vagina | mse | 118.5 | 2.77 | 4.19 |
| vagina | gwcorr | 0.678 | 0.623 | 0.719 |
| vagina | mse1obs | 10,294 | 211 | 316 |
| OCI-LY7 | mse | 473 | 579 | 386 |
| OCI-LY7 | gwcorr | 0.522 | 0.616 | 0.767 |
| OCI-LY7 | mse1obs | 46,169 | 57,820 | 37,990 |

Vagina: the gain is a gain of scale. The observed track is low, the average fill is far too high
(squared error 118.5 against 2.8), and the model's correlation is lower than the fill's (0.62
against 0.68). OCI-LY7: the model has the better shape (correlation 0.54 to 0.62 against 0.52;
its Spearman correlation, 0.54 to 0.56, is above every round-1 entry's 0.53), but its squared
error is 22 to 24 % above the fill's genome-wide and 25 to 34 % above it in the top 1 % bins. The observed track is high there (even the best entry has
a squared error of 386), and the model's rendered track is too low at the peaks.

## 3. Breakdown by mark group

Only the accessibility group changes. Its three experiments have a mean board term of 0.369
before and 0.256 after at model share 0.625 ((0.183 + 0.425 + 0.500) / 3 against
(0.183 + 0.500 + 0.083) / 3). Sharp active, broad active and repressive marks are unchanged.

## 4. Proposal for the recipe

(a) Predict the two experiments with the model, through the same steps as the other 43, and
replace the average fill. The expected board mean at model share 0.25 is 0.246, and at the
frozen share 0.625 it is 0.261. This needs one of two small changes, and the PI chooses and
registers: let the target builder take the pooled single-end view when an experiment has no base
view (a change of `imputation_targets`, behind a flag), or build the two missing base views.
(b) Do not mix "model for vagina, fill for OCI-LY7". That mix would gain 0.0093, but it is a
choice per experiment made on validation scores.
(c) The OCI-LY7 loss is a peak-height problem, the same kind that the calibration lead studies.
The accessibility shrinkage factor (0.734) was fitted on one DNase-seq experiment only, and it
lowers the rendered peaks here. No change is proposed from this lead: two experiments cannot fit
a factor.

## 5. Next steps, ranked

1. Predict both experiments with seeds 1 and 2 and score the three-seed mean, as the other 43
   are scored: about 31 CPU-h reserved (4 core tasks of 2 CPUs at 3 h, 2 scoring tasks of 5 CPUs
   at 45 min). This removes the one-seed caveat.
2. Add the flag to the target builder with a test, so that the blind entry cannot lose an
   experiment in the same way: about 1 h of work, no compute. Check the blind target list for
   experiments with no base view first.
3. Score the OCI-LY7 rendering without the shrinkage (factor 1) as a diagnosis of the height
   loss, not as a fit: about 4 CPU-h reserved.

## 6. What this lead could not determine

- The three-seed result. One seed gives a direction, not a measured gain. The other 43
  experiments use the mean of three seeds, so these two predictions are slightly weaker.
- Why the base views of the two experiments were not built into the count store. The table's
  record says only "not built". For OCI-LY7, a paired-end base view (399.9 M reads) exists in
  an older store folder; for vagina, no base view exists there.
- Whether the single-end view's recorded processing (depth, read length) is the best
  description of the challenge's own track for these two. The rendering used the recorded values.
- The spread of the gain over the 10 bootstraps. The vagina experiment ranks 1 in every
  bootstrap (mean 1.00), and the OCI-LY7 change is bounded by 0.075 / 45 = 0.0017, so the gain is
  stable, but no interval was computed.

Compute: 19.5 CPU-h reserved of the 20 CPU-h cap; 15.6 CPU-h used (`JOBS.tsv`, `DECISIONS.md`).
Files on Fir: `/scratch/mforooz/t434/leads/dnase-fills` (cores, ridge, score files, logs).
