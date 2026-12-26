# A per-experiment enrichment level at promoters may be half of the pilot model's promoter error, and the cell type's other tracks may predict part of it

Conjecture 2 · gaze `gaze4_rna` · 2026-12-25 · status: conjecture, not confirmed

Fairness flag: (i). Usable now. RNA-seq is used only as a yardstick to show that the level is a nuisance. The proposed change uses the training tracks of the cell type, which a model has at run time.

## Significance if true

Call the "enrichment level" of a track the slope, over protein-coding promoters, of its signal on the cross-cell average of its assay. It is one number per experiment.
If the level is a nuisance that the model predicts badly, a share of the promoter error is a calibration error and not a pattern error. miniCANDI could then (1) receive the level as an explicit output-side covariate during training, and
(2) at run time set it from the levels of the cell type's known tracks, which is fair because it uses no data of the target experiment. An evaluation that splits promoter error into level and pattern would show which part a new recipe improves.

## What is new

The project already splits CRPS into an oracle-scaled part and a scale error. Signal-to-noise differences between ChIP-seq experiments are known [1], and the challenge organizers reported that experiment quality affects scores [2].
This conjecture adds three things: the level is not a function of assay or lab; it is partly a property of the cell type's experiments (so cell-mates predict it); and removing it makes tracks agree better with the cell type's own expression, which marks it as technical.

## How sure

Moderate for the size of the level error of this pilot model (it passed its written prediction). Low for the gain that a real model would get, because only one small pilot model trained on chr1 was tested, and the realized gain from cell-mates was small.

## Summary

Over 262 tracks the enrichment level spans 0.45 to 1.50 (5% to 95%). Assay and lab do not predict it (leave-one-out R2 of 0.04 or below); the cell type does (0.31 on discovery, 0.34 on confirmation).
On the 45 validation targets, an oracle affine rescale of the pilot model's promoter means removed a median 47% of its squared error there on discovery and 52% on confirmation.
The mean level of the cell type's training tracks predicted the true level as well as the pilot model did (r = 0.61 against 0.59; 0.58 against 0.64 on confirmation), and their mean lowered the absolute error of the log level by 16% and 9%.
Removing the level and a CpG-island term from a track raised the share of tracks whose own cell type's expression is the best match of 40 from 37% to 50% (34% to 49% on confirmation). The main limit is the single pilot model.

## Evidence

### An oracle rescale removes half of the pilot model's squared error of promoter means

![oracle rescale](../figs/pilot_error_removed_by_oracle_rescale.png)

Median over 26 cell types (45 validation targets), bootstrap 95% interval of the median.

| share of squared error removed | discovery (chr8 + chr21) | confirmation (chr12 + chr17) |
|---|---|---|
| offset and slope | 0.472 [0.413, 0.595] | 0.522 [0.419, 0.609] |
| offset only | 0.333 [0.278, 0.445] | 0.354 [0.282, 0.456] |
| slope, after the offset | 0.122 [0.106, 0.175] | 0.124 [0.104, 0.181] |
| the same rescale applied to the linear baseline | 0.078 [0.064, 0.125] | 0.074 [0.060, 0.113] |

**Limitations.** The rescale is an oracle: it is fitted on the truth. It is an upper bound on the gain of a perfect level prediction. The linear baseline was fitted on the target track by the third gaze, so its small level error is by construction and is not a fair comparison.

- **Data**: 45 validation targets; pilot-model predictions on tiles over protein-coding loci.
- **Inputs**: `/project/compbio-lab/mfa76/gaze4_rna/pred/`, `cache/ps_*`.
- **Method**: `code/pred4.py`, `code/predsum.py`, `code/y_gain.py`.
- **Outputs**: `numbers.json` keys `gain.share_removed_*`, `gain_conf.share_removed_*`.

### The cell type's training tracks predict the level as well as the pilot model does, and the two errors are complementary

![predicted against true level](../figs/promoter_enrichment_level_predicted_vs_true.png)

| predictor of the log level (45 targets) | Pearson r, discovery | mean abs. error | Pearson r, confirmation | mean abs. error |
|---|---|---|---|---|
| level = 1 for every experiment | none | 0.333 | none | 0.353 |
| pilot model | 0.594 | 0.261 | 0.643 | 0.249 |
| mean level of the cell type's training tracks | 0.608 | 0.242 | 0.584 | 0.262 |
| mean of the two | 0.697 | 0.218 | 0.701 | 0.228 |
| mean level of the same lab and assay | -0.026 | 0.345 | 0.102 | 0.336 |

The pilot model's level error correlated with (cell-mates minus pilot) at r = 0.49 on discovery and 0.37 on confirmation. The pilot model compresses the range of levels: it predicts too high a level for low-level experiments.

**Limitations.** The unit is the target (45), with 26 cell types; no interval is given for the correlations. The realized gain of the simple mean is small (16% and 9% of the absolute log error).

- **Method**: `code/y_gain.py`. **Outputs**: `numbers.json` keys `gain.lg_*`, `gain.mean_of_pilot_and_mates`, `gain.pilot_gain_error_vs_mates_minus_pilot`; per target in `numbers_tracks.json` under `gain_targets`.

### The level is a property of the cell type's experiments, and not of the assay or the lab

Leave-one-out R2 of the log level over 262 tracks: by assay -0.26 (discovery) and -0.26 (confirmation); by lab 0.04 and 0.03; by assay and lab -0.23 and -0.24; by cell type 0.31 and 0.34.
The level, after the assay and lab means are removed, correlates with sequencing depth at -0.20 (n = 262) and with the normalized strand cross-correlation coefficient (a signal-to-noise score of a ChIP-seq library) at 0.37 (n = 40; 0.40 on confirmation).

- **Method**: `code/x_extra.py`. **Outputs**: `numbers.json` keys `extra.summary.gain`, `extra_conf.summary.gain`.

### Removing the level makes a track agree better with its own cell type's expression

![identity](../figs/expression_identifies_the_cell_type_of_a_track.png)

Each track's deviation from the cross-cell average at promoters was correlated with the cell-specific expression of each of 40 cell types. The statistic is the share of tracks for which the track's own cell type ranks first (chance 2.5%).

| deviation used (212 tracks with a lab-matched average) | discovery | confirmation |
|---|---|---|
| cross-cell average removed | 36.8% | 34.4% |
| lab-matched average removed | 35.8% | 35.4% |
| level and CpG-island term removed | 49.5% | 48.6% |

In the third of tracks with the largest level and CpG-island term, the share rose from 11% to 39% (7% to 43% on confirmation). By cell type the gain is weak: 12 cell types up and 2 down of 40 on discovery (Wilcoxon p = 0.048), 11 up and 4 down on confirmation (p = 0.16).

**Limitations.** The gain is concentrated in a few cell types with many tracks. The fit of the level and the CpG-island term uses the same genes as the correlation with expression.

- **Method**: `code/x_extra.py`. **Outputs**: `numbers.json` keys `extra.summary.variants_on_tracks_with_a_lab_matched_average`, `extra.summary.identity_gain_by_nuisance_tertile`, `identity_per_cell`, and the `_conf` forms.

### Confirmation test

Predictions P1 to P4 in `ATTACK.md`, written before chr12 and chr17 were opened.
P1 (oracle rescale removes at least 30%, lower end above 20%): passed, 52% [42%, 61%].
P2 (pilot r below 0.75; cell-mates at least 0.45; lab and assay below 0.3; the mean of the two beats the pilot model; error correlation at least 0.3): passed, 0.64; 0.58; 0.10; 0.228 against 0.249; 0.37.
P3 (R2 by cell type at least 0.2; by lab at most 0.1; by assay and lab at most 0.1): passed, 0.34; 0.03; -0.24.
P4 (identity share at least 8 points higher; more cell types up than down): passed as written, +14 points and 11 against 4; the by-cell-type test is not significant.

## Explanations ruled out

| Boring explanation | Test | Result |
|---|---|---|
| The level is sequencing depth | Spearman with log depth after assay and lab | -0.20; small against a spread of 0.37 log units |
| The level is a lab or assay constant | leave-one-out R2 | 0.04 or below |
| Circularity between cell-mates and target | cell-mates are training tracks, targets are validation tracks, the cross-cell average excludes the cell type | independent by construction |
| A lab-matched average does the same | identity share with a lab-matched average | no gain (36%) |
| The pilot model is too small or under-trained | none possible here | open; the main limit |

## Potential follow-ups

1. **Computation**: on the current miniCANDI recipe, report the promoter error with the oracle rescale split. If the share is far below 47%, the conjecture applies to the pilot model only.
2. **Computation**: add the mean log level of the cell type's input tracks as a scalar condition (training: the level of the target track; run time: the cell-mates' mean), and score on the validation set.
3. **New data**: Epi4D replicates of the same cell type and assay from one lab. If the level differs between replicates as much as between cell types, it is technical.

## References

1. Landt et al., 2012, Genome Research, "ChIP-seq guidelines and practices of the ENCODE and modENCODE consortia": the strand cross-correlation scores as signal-to-noise measures.
2. Schreiber et al., 2023, Genome Biology, "The ENCODE Imputation Challenge": the challenge and the effect of experiment quality on scores.

## Data

- EIC tracks through `/project/compbio-lab/mfa76/gaze3/` (read only). Pilot model: `/project/compbio-lab/mfa76/t434_iter/runs/c1_base/seed0`.
- RNA-seq: `downloads.tsv`, `cell_match.tsv`.
