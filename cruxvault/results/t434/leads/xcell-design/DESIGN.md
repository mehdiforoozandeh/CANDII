# Design: cross-cell-type information in miniCANDI that survives a change of read processing

Date: 2026-12-18. Branch `exp/t434-lead-xcell-design`. This is a design round. No model was trained.
One small read-only measurement ran on Fir (3.5 CPU-h reserved, 0.8 CPU-h used). Every number names
its file or its code line.

Terms used in this document.

- The **core value** is the model's predicted read density relative to a uniform library. It is
  defined before any read processing.
- **Rendering** turns a core value into a signal track at a stated processing.
- **Processing** is the run type (single-end or paired-end), the read depth, and the removal of
  duplicate reads (deduplication).
- The **cross-cell average input** is the mean of the target assay over the other training cell
  types, which the model receives as an input.
- The **ridge** is the per-target linear regression (with a penalty on large weights) that the
  recipe blends with the model after prediction. The **model share** is the model's weight in that
  blend.
- **Zero-shot** means prediction for a cell type that was never in training, with no gradient step.
- A **rich cell type** has more than 12 training assays.
- The **pilot chromosomes** are chr1, chr8 and chr21.
- The **scale** is the six-step scale of the programme brief, from step 0 (fully cell-type
  agnostic) to step 5 (fully cell-type dependent).

---

## 0. Four facts that change the question

All four were checked in code or in tables in this round.

1. **miniCANDI already receives cross-cell information.** The run record has `average_input: true`
   (`run.json` of the scored run, seed 0, on Fir). `OnionDataset.average`
   (`tools/minicandi/dataset.py`, lines 1441 to 1493) builds the mean over the other training cell
   types. The model adds it to the per-assay input features (`tools/minicandi/rungs/unet.py`,
   line 406). The model has no per-cell-type representation and no learned similarity of cell types.
2. **The model already holds a hidden lookup that is close to a cell-type lookup.** It reads six
   categorical codes per library, one of which is the donor (`tools/minicandi/covariates.py`,
   `CATEGORICAL`). 13 of the 14 validation donors are training donors (my count on the measurement
   table). The synthetic-libraries lead measured what this lookup does: it stores a level per fitted
   library, and it carries no measurable information on the mean of a validation library (+0.035,
   SE 0.048).
3. **The validation board can test neither constraint of the PI's goal.** Every validation cell
   type is a training cell type: the 25 cell types of the 43 scored experiments have 2 to 25
   training assays each (my count). So the board never scores a new cell type. 41 of the 43
   experiments are single-end with deduplication, so the board does not score a change of
   processing either. Both constraints need yardsticks built from training libraries (section 3).
4. **The two ends of the scale already have a value on the validation board, and the dependent end
   is not ahead.** Board mean, lower is better, noise about 0.005: step 0 (model alone) 0.2926;
   step 2 (blend at model share 0.25) 0.2539; ridge alone 0.2604; Avocado, which is a published
   step-5 method, 0.2687 (`cruxvault/results/t434/capsweep/boards_w/`,
   `cruxvault/results/t434/room_diag/ROOM.md`). More cell-type dependence is therefore not the
   evident direction on this board.

---

## 1. How cross-cell information reaches a prediction today, and where processing enters

### 1.1 Path A: the cross-cell average input

Mechanism. For each assay, the dataset sums `counts x 1e6 / depth_reads` over one base library per
training cell type, subtracts the window's own cell type, and divides by the number that is left
(`_rate`, `average`; file `eic_v1_3_nd_average.h5`). The model reads `log1p` of this value.

Where processing enters.

- The counts are read pile-ups of each library after its own deduplication, with each library's own
  fragment length. Nothing is inverted. 198 of the 218 pooled training libraries are single-end with
  deduplication; 20 are paired-end or mixed (my count on the measurement table).
- Deduplication of a single-end library lowers tall bins. The head's own formula gives the kept
  share (1 - exp(-L)) / L with L = v x N / (2 x 2.7e9), for a core value v and N reads
  (`tools/minicandi/mm_head.py`, `kept_share`; the fragment length cancels). At v = 50 this is 0.87
  for 30 million reads and 0.65 for 100 million reads. At v = 200 and 30 million reads it is 0.60.
  So each member of the average is lowered by a factor that depends on its own depth.
- The scaling by reads ignores the fragment length, and a paired-end library counts both mates.
- The mix differs by assay. All 4 ATAC-seq training libraries are paired-end. H3K9me3 has 0
  paired-end libraries of 13.
- No covariate of the member libraries reaches the model. The channel is one fixed mix.

Severity: low for the target's processing. The channel is an input. The network learns the map from
this fixed mix to the core value, and the head renders the core value at any target processing. The
channel for a paired-end target is built exactly as in training. The channel shifts only when the
window's own cell type is one of the two paired-end cell types, because the subtraction then removes
paired-end members.

### 1.2 Path B: the ridge blend after prediction

Code trace (`tools/t406/xcell_regress.py`, `tools/t434/fusion.py`).

- Features: `log1p(counts x 1e7 / depth_reads)` of each same-cell training library and its 21-bin
  mean, of the cross-cell average, and of the 5 nearest training cell types (`Store.counts`,
  `features`).
- Fit target: `log1p(counts x 1e7 / depth_reads)` of the same assay in up to 5 other training cell
  types (`run_target`, pass 1).
- Prediction: `expm1` of the mean fitted value, then `ridge_core`: multiply by
  2.7e9 / (1e7 x d), with d the target's fragment length.
- Blend: `expm1(w log1p(v_model) + (1 - w) log1p(v_ridge))`, then rendering at the target's
  processing.

**Answer to the brief's question: the ridge is fitted and applied on processing-dependent tracks.
The "core value" of the ridge is a change of unit, not an inversion of processing.** Five entries:

| # | Where | Effect |
|---|---|---|
| 1 | The fit target is a deduplicated single-end pile-up in 198 of 218 libraries. | The ridge predicts the height of an average deduplicated single-end library. Tall bins are already lowered. |
| 2 | Rendering of a single-end target applies the deduplication formula to the blend again. Rendering of a paired-end target applies none. | A single-end target gets the lowering twice. A paired-end target gets a track that is too low. |
| 3 | The fragment length of the fit libraries never enters. Only the target's d does. | The height carries the ratio of fit fragment length to target fragment length. |
| 4 | The fit is in `log1p` at a fixed depth of 10 million reads, with no correction on the way back (the code states this). | Peaks are flattened. This part does not depend on processing, but it lowers the track, and single-end validation rewards a lower track. |
| 5 | The weights are learned on the fit cell types' own inputs, mostly single-end, and applied to the target cell type's inputs. | When the target cell type's inputs are paired-end, the features are shifted. |

Entry 5 matters for the reading of the one paired-end validation experiment (H3K9ac in KMS-11). 6
of the 8 training inputs of that cell type are paired-end or mixed (my count). The blind
experiments are different: their inputs are training libraries, mostly single-end, and only the
target is paired-end. So this experiment tests entry 5 and entries 1 to 3 together, and the blind
set has mostly entries 1 to 3.

### 1.3 New measurement: how much of the blend's gain is shape, and how much is height

Method (`shape.py`, `shape_analyze.py`; Fir jobs in `JOBS.tsv`). For the 43 validation experiments
on the pilot chromosomes, I rendered the model alone, the blend at model shares 0.625, 0.25 and 0,
and a **shape-only blend**: the rank order of the blend with the value distribution of the model
(quantile matching, i.e. the k-th highest bin of the blend gets the k-th highest value of the
model). In the shape-only blend the cross-cell step decides which bins are high, and the model
decides every height. Each rendering used the experiment's recorded processing, the recipe's
control, and no ceiling. Measures: Pearson correlation with the validation track, the best slope
(the multiplier of the rendering that fits the truth; 1 is the right height), and raw R2 with no
shrinkage, floored at -1. Differences are paired by experiment; SE is over the 43 experiments. The
frozen scorer was not run, so no board value exists for these variants.

| Variant | Correlation | Change against the model (SE) | Experiments better | Raw R2 change (SE) |
|---|---|---|---|---|
| Model alone | 0.578 | | | |
| Blend, model share 0.625 | 0.604 | +0.027 (0.005) | 37 of 43 | +0.046 (0.017) |
| Shape-only blend, share 0.625 | 0.595 | +0.017 (0.003) | 34 of 43 | +0.014 (0.004) |
| Blend, model share 0.25 | 0.610 | +0.032 (0.009) | 33 of 43 | +0.102 (0.036) |
| Shape-only blend, share 0.25 | 0.596 | +0.018 (0.006) | 33 of 43 | +0.015 (0.007) |
| Ridge alone | 0.602 | +0.024 (0.011) | 30 of 43 | +0.102 (0.047) |
| Ridge rank order, model heights | 0.587 | +0.010 (0.007) | 31 of 43 | +0.007 (0.009) |

Source: `shape_by_group.tsv`, `shape_paired.tsv`.

Readings.

1. **About 60% of the blend's correlation gain is shape.** The slope of the shape-only gain on the
   blend gain over the 43 experiments is 0.62 at share 0.625 and 0.59 at share 0.25. The shape-only
   gain is 5 SE at share 0.625 and 3 SE at share 0.25. So the ridge does carry real information on
   which bins are high.
2. **About 40% of the correlation gain, and about 85% of the squared-error gain before shrinkage,
   come from the value distribution.** The shape-only blend loses 0.009 (SE 0.002) to 0.014
   (SE 0.004) in correlation against its blend, and keeps 0.015 of 0.102 in raw R2. This is the part
   that entries 1 to 4 of the table above expose to processing. The ridge lowers the mean core value
   of the top 1% of bins by a median of 15% at share 0.25 (lower in 30 of 43 experiments).
3. **By mark group** (share 0.25, shape-only gain in correlation): other acetylation marks and
   H2A.Z +0.038 (SE 0.007, 11 of 11 better); repressive +0.020 (SE 0.009); broad active +0.016
   (SE 0.014); sharp active -0.000 (SE 0.010). The shape information sits in the acetylation marks
   of rich cell types. On the sharp active marks, which carried the 2019 ranking, the ridge adds no
   shape at share 0.25.
4. **The paired-end experiment (H3K9ac in KMS-11).** Model alone: correlation 0.752, best slope
   0.97. Blend at share 0.25: 0.708 and 1.45. Shape-only blend at share 0.25: 0.685 and 0.93
   (`shape_pe.tsv`). The shape-only blend repairs the height. It does not repair the correlation.
   So on this experiment the ridge's rank order is itself worse than the model's. One experiment
   cannot tell entry 5 (paired-end inputs) from an ordinary harm case: the blend lowers the
   correlation by more than 0.005 in 10 of the 43 experiments at share 0.25, and the shape-only
   blend in 10.

Second route for the headline. (1) The model-alone best slope of the first H3K4me3 experiment is
0.2986 here and 0.299 in the stored pilot grid quoted in `BLIND_RISK_CHECKS.md`. (2) The best slope
of the paired-end experiment at share 0.625 is 1.264 here and 1.26 (pilot chromosomes) in the same
document. (3) The room-for-improvement report found by another method that miniCANDI leads Avocado
on linear correlation and trails on all six squared-error measures (`ROOM.md`, section 2), which
agrees with reading 2.

### 1.4 What a processing-free cross-cell step needs

1. A fit target in core units. The clean form fits **through the head**: the regression predicts a
   core value, the head's fixed formulas render it at the fit library's own run type, depth,
   fragment length and removal depth, and the likelihood compares the rendering with that library's
   observed counts. Then no fitted weight absorbs a processing effect.
2. Features in core units, or features that do not depend on processing. Options: divide by the
   fragment length and invert the kept share; or use the model's own denoised core value of each
   input library; or use ranks.
3. A log link with an offset in place of `log1p` at a fixed depth, so that the way back has no
   bias.
4. The height from the model. The shape-only blend does this today with no fit and no training.

### 1.5 Is the gap to Avocado a lack of cross-cell information?

The evidence says mostly no.

- The information is present (fact 1 of section 0).
- The ridge's whole gain comes from one step: the same-cell assays and the cross-cell average
  fitted together per target. The 5 nearest cell types add 0.002
  (`cruxvault/results/t434/xcell_attn/RIDGE_SPLIT.md`). Both inputs are inputs of the model.
- Of that gain, about 40% in correlation and about 85% in squared error before shrinkage is value
  distribution, not information (section 1.3).
- The remaining shape gain sits where Avocado leads: acetylation marks in rich cell types.

So the gap has two parts: a height part, and a part in which the model uses the same-cell assays of
rich cell types worse than a per-target linear fit. Whether a learned cell-type representation
closes the second part is not known. No run exists (the embedding arm was built on 2026-11-18 and
never trained). Section 3 tests it with one run.

---

## 2. Candidate approaches

Common cost units: one training run is about 63 CPU-h; with scoring on the pilot chromosomes it is
about 110 CPU-h. "Gain" is my estimate in board-mean units on the single-end validation board,
unless stated. Every estimate is an inference from the cited result, not a measurement.

Summary.

| # | Approach | Step | Zero-shot | Exposed to the target's processing | Expected gain | First-test cost |
|---|---|---|---|---|---|---|
| A | Cross-cell average in core units, with spread statistics | 0 to 1 | Kept in full | No | 0 to 0.005 | about 130 CPU-h |
| B | Nearest training cell types as input channels, by attention | 1 | Kept in full | No | 0 to 0.01, mostly H3K9me3 | 177 to 213 CPU-h (built) |
| C | The ridge prediction as an input channel | 1 | Kept in full | No on the target side; the input side needs core units | Up to the shape part of the blend, about 0.02 | about 190 CPU-h |
| D | A processing-free step after prediction (shape-only blend; ridge fitted through the head) | 2 | Kept in full | No by construction | Shape-only keeps about 60% of the blend's correlation gain | 0 for the first form; about 60 CPU-h for the second |
| E | Cell-type encoder with no gradient step | 3 | Kept: one forward computation | Through the descriptor, unless it uses ranks | Unknown; small prior | about 200 CPU-h |
| F | Learned cell-type embedding; one row fitted for a new cell type | 4 (5 for training cell types) | Needs a short fit per new cell type | Yes, through the fitted row | Unknown | about 160 CPU-h (flag only) |
| G | Gate with a fall-back to the agnostic path | overlay | Sets the worst case to step 0 | Removes the exposure when the gate is closed | At most 0.01 by itself | 30 CPU-h for the blend form |

### A. Cross-cell average in core units, with spread statistics (step 0 to 1)

- Mechanism. Each member library is converted to a core estimate before the mean: divide by reads
  and fragment length, and invert the kept share for single-end deduplicated libraries. Beside the
  mean, the model receives the spread over cell types (SD of the log core estimate), the maximum,
  and the number of cell types. No cell type is selected.
- Zero-shot. Kept in full. A new cell type needs nothing more than today. Four tracks per assay
  ship with the model, built from training data.
- Processing. Not exposed to the target. It removes the dependence of Path A on the mix of member
  libraries.
- Expected gain. Small. The spread tells the model where cell types disagree, so that it can lean
  on the cell type's own assays there. The evidence does not promise more: on H3K27me3, H3K36me3 and
  H4K20me1 no training cell type beats the plain average
  (`origin/exp/t434-lead-headroom`, `NEAREST.md`).
- Code. `tools/minicandi/rebuild_average.py` (new subcommand), `tools/minicandi/dataset.py` (batch
  key `avg_stats`), `tools/minicandi/rungs/unet.py` (`avg_in` widened). Flags `avg_space`,
  `avg_stats`, absent by default.
- Cost. About 20 CPU-h to build, then 110 CPU-h.
- Risks. The inversion of the kept share is noisy in single bins. The gain can be inside the noise.

### B. Nearest training cell types as input channels, by attention (step 1)

- Mechanism. The query is the cell type's own visible assays. The keys are the same assays in each
  training cell type. The model receives the attention-weighted mean of the target assay beside the
  plain average. The code exists on `origin/exp/t434-lead-attn-inmodel` (flag `xcell_panel`, 928
  added parameters, bit-exact when off). This covers the attention option of the brief.
- Zero-shot. Kept in full; a test on that branch confirms that no parameter is indexed by a cell
  type. The panel of training tracks ships with the model (about 305 tracks, 10.8 GB as stored
  counts, by that lead's report).
- Processing. Not exposed to the target: the channel is an input and the head sets the height. The
  panel tracks carry their own processing, as in Path A.
- Expected gain. Small. The nearest cell types add 0.002 to 0.008 to the ridge. An attention step
  after prediction lost to the ridge (0.283 against 0.256). An earlier attention over 8 neighbors
  at the input gave a gain inside the noise. The one positive case is H3K9me3 at 5 kb: nearest
  training cell type 0.67, model 0.54, plain average 0.57, on 3 experiments.
- Cost. 177 to 213 CPU-h reserved (that lead's figure). Memory is at the limit of the node class.
- Risks. A gain confined to one mark with 3 validation experiments cannot be resolved by one seed.

### C. The ridge prediction as an input channel (step 1)

- Mechanism. For every training library, a ridge is fitted with that library's cell type in the
  place of the target, from training tracks only. Its prediction enters the model as one more input
  channel for the target assay, beside the average. The model keeps the head, so the height comes
  from the model.
- A leak that the design must avoid. The channel of assay a is a linear function of the other
  assays of the cell type. If those assays are hidden targets in the same window, the model can read
  them back from the channel. Remedy: the channel is present only in windows where exactly one assay
  is hidden (the board's task), and it is a learned null token elsewhere. The leave-one mask exists
  on `origin/exp/t434-lead-masking` (`mask_scheme: leave_one`, `mask_loo_prob`).
- Zero-shot. Kept in full, in the ChromImpute sense. A new cell type needs its own assays and a
  closed-form fit on the training panel, with no gradient step on the network. The panel ships. A
  new cell type with one assay gets a ridge of that assay and the average. A new cell type with no
  assay gets the null token, i.e. the agnostic model.
- Processing. The target side is not exposed. The input side is exposed through entry 5 of
  section 1.2, unless the ridge uses core units.
- Expected gain. At most the shape part of the blend: +0.018 in correlation on the pilot
  chromosomes, which I place near 0.02 on the board. The evidence for the mechanism: the ridge beats
  the model on information that the model already has, most clearly in rich cell types (0.313 to
  0.233, 21 experiments). The evidence against: the leave-one mask alone gave no gain (-0.007,
  SE 0.006), and a model four times larger tied. So the model may ignore the channel.
- Code. New `tools/t434/ridge_channel.py` (weights per training library, predictor set same-cell
  assays plus average, which ties the full ridge: 0.256 against 0.254), dataset key `x_prior`,
  `prior_in` in `unet.py` started at zero. Flags `ridge_prior`, `ridge_prior_dropout`.
- Cost. Ridge fits for about 236 training libraries: about 50 CPU-h if the weights are fitted on
  the pilot chromosomes and applied in the dataset (estimate from the 0.66 CPU-h per target of the
  ridge split). Then 110 CPU-h, and 30 CPU-h for the prediction-time channel of the 43 targets.
- Risks. The leak above. The cost estimate is not measured.

### D. A processing-free step after prediction (step 2)

- Mechanism, first form: the shape-only blend of section 1.3. The blend sets the rank order and the
  model sets every value. Second form: the ridge fitted through the head in core units
  (section 1.4).
- Zero-shot. Kept as today.
- Processing. First form: not exposed in height, by construction; measured on the paired-end
  experiment (best slope 0.93 against 1.45). Exposed in rank order through entry 5. Second form:
  not exposed in the fit target; the features need core units.
- Expected gain. First form: 55% to 64% of the blend's correlation gain on single-end validation,
  and none of its height gain. The board value is not measured. The lost height gain must then come
  from the model's own calibration, which is the PI's rule in force.
- Code. `tools/t434/fusion.py`: a blend mode `--height model`; recipe key `cross_cell.height`,
  default unchanged. Second form: new `tools/t434/ridge_core_fit.py`.
- Cost. First form: no training; about 15 CPU-h to score it on the board with the frozen scorer.
  Second form: about 60 CPU-h (43 refits and scoring).
- Risks. The shape-only blend still harms 10 of 43 experiments in correlation. It needs approach G.

### E. Cell-type encoder with no gradient step (step 3)

- Mechanism. A fixed descriptor is computed once per cell type from its own assays: for each
  available assay, ranks at 5 kb over about 20,000 loci of high variance over cell types, projected
  on a basis fitted on training cell types. A small set encoder pools over the available assays into
  one vector. The vector modulates the trunk through the existing `CellState` module, whose
  `x_cell_vec` slot was built for an expression vector (`tools/minicandi/extra_inputs.py`).
- Zero-shot. Kept: one forward computation, no gradient step. The descriptor basis ships. Training
  must drop assays from the descriptor at random, so that a cell type with one assay is in range. A
  cell type with no assay gets the learned null code, i.e. the agnostic model.
- Processing. Ranks remove depth and most of the deduplication effect. Without ranks, the
  descriptor would carry the processing of the cell type's libraries.
- Expected gain. Unknown, with a small prior. The model sees 25.6 kb; the descriptor adds the
  genome-wide identity of the cell type. That helps only where identity predicts the track beyond
  the local inputs. H3K9me3 is the one mark with such evidence. The identity lookup that the model
  already has gave no information on validation (fact 2 of section 0).
- Code. New `tools/minicandi/cell_descriptor.py`; dataset key reuse (`x_cell_vec`); flag
  `cell_vector: descriptor`.
- Cost. About 30 CPU-h for descriptors, then 110 CPU-h, and 60 CPU-h on the cell-type holdout.
- Risks. With 51 training cell types (25 of them with 2 assays or fewer), the encoder can learn a
  lookup in disguise. The cell-type holdout of section 3 is the test.

### F. Learned cell-type embedding, one row fitted for a new cell type (step 4; step 5 inside training)

- Mechanism. One embedding row per training cell type modulates the covariate embedding. The arm
  exists and was never trained: `cell_embedding: true`, `cell_state_dropout` (default 0.1), with a
  control that forces the unknown row at scoring (`cell_id_eval: unknown`,
  `tools/minicandi/cell_embedding_audit.py`). For a new cell type, every weight is frozen and one
  row is fitted on the cell type's own assays: hide one assay and predict it from the others. This
  is the Avocado procedure (freeze almost all parameters, fit the new axis factors).
- A point for the challenge. Every validation cell type is a training cell type, and the challenge
  design gives the same for the blind set. So their rows are learned in the main training, as
  Avocado's are, and no fitting step is needed for the challenge entry. The fitting step is needed
  only for a cell type outside the training set.
- A new cell type with few assays. With several assays: the leave-one-assay-out fit, about 500
  steps, about 1 CPU-h (estimate from 0.66 s per step). With one assay: the only loss is denoising
  of that assay (one half of the reads from the other half), so the row is weakly determined; a
  penalty pulls it to the unknown row. With no assay: the unknown row, i.e. the agnostic model.
- Processing. Exposed. The row is fitted to reproduce the cell type's own libraries, and the
  model's existing lookup shows that such rows store library levels (a fit gap of 0.11 in squared
  error over variance, synthetic-libraries lead). The two paired-end cell types would get rows that
  encode their processing. The fit goes through the head, which limits the leak but does not remove
  it.
- Expected gain. Unknown. For: Avocado leads in rich cell types (mean rank 2.1 against 3.3). Against:
  the existing identity lookup adds nothing on validation, and Avocado as a whole (0.2687) is behind
  the step-2 blend (0.2539).
- Code. None for step 5. For step 4: new `tools/minicandi/fit_cell_row.py`.
- Cost. 63 CPU-h training, 47 CPU-h scoring, 47 CPU-h for the unknown-row control: about 160 CPU-h.
- Risks. Whether the embedding flag runs with the measurement head is not checked; a 300-step smoke
  run settles it (6 CPU-h).

### G. Gate with a fall-back to the agnostic path (overlay on B to F)

- Mechanism. Every cross-cell component enters through a gate, and training drops the component at
  random, so that the closed gate gives the agnostic model exactly. The gate reads the number of the
  cell type's assays, the assay, the processing covariates of the inputs, and the spread statistic.
  For approach D the gate is a table of model shares by mark group and by number of assays.
- Zero-shot. It sets the worst case of any approach to step 0.
- Processing. A closed gate removes the exposure. The gate can close on paired-end inputs.
- Expected gain. At most 0.01 by itself: same-cell predictors are best on acetylation marks (0.206)
  and cross-cell predictors on repressive marks (0.293) (`RIDGE_SPLIT.md`).
- Code. For D: a share table in the recipe, fitted on training libraries held out as pseudo-targets.
  For C, E, F: the dropout flags named above.
- Cost. About 30 CPU-h for the blend form (that lead's figure).
- Risks. A share table fitted on training libraries inherits their single-end processing.

---

## 3. The binary search over the scale

### 3.1 Three yardsticks, the same for every arm

- **V, validation.** 43 experiments, pilot chromosomes, same code path as the baseline. Statistic:
  the per-experiment paired difference, arm minus baseline with the same seed, of (1) the
  correlation of the rendered track and (2) the log of squared error over variance.
- **Z, zero-shot.** Whole training cell types left out. Proposed set: NCI-H929 (7 libraries, 6 of
  them paired-end or mixed), trophoblast cell (18), DND-41 (9) and K562 (10): 44 libraries (pooled
  table; the builder must confirm the count). KMS-11 stays in training, so that the model keeps 6
  paired-end histone libraries. The mechanism is the one of the existing library fold: a copy of the
  tables with the rows relabeled, and a rebuilt average. No code change.
- **P, processing.** Every paired-end or mixed training library has a single-end deduplicated view
  of the same reads in the store (20 libraries; arm `se` in the measurement table). A left-out
  paired-end library is therefore scored twice: rendered at paired-end processing against the
  paired-end view, and rendered at single-end processing against the single-end view. The biology is
  the same, so the difference is the processing effect. Statistic: the per-library difference,
  paired-end minus single-end, of the correlation and of the log best slope.

Rules, written before any run.

- A gain on V or Z counts when the mean paired difference is above 2 SE over experiments and above
  the largest value of the same statistic between two baseline seeds (seeds 0, 1 and 2 give three
  pairs). The board mean of one seed is not used: its seed spread is about 0.03.
- An arm keeps zero-shot when it is not worse than the agnostic baseline on Z by more than 2 SE.
- An arm is safe for processing when its paired-end minus single-end difference is within 2 SE of
  zero in correlation, and its mean log best-slope difference is below log 1.25 in size.
- One seed gives a direction. The landing arm alone gets three seeds and the genome-wide board.

### 3.2 The search

| Round | Experiment | Halves the range how | Cost | Wall-clock |
|---|---|---|---|---|
| 0 (done) | Shape-only blend against the blend, 43 experiments | Splits the step-2 gain into information (60% of the correlation gain) and height | 0.8 CPU-h | done |
| 1a | Processing test of the ridge on the 20 paired-end or mixed training libraries, both views; for the two paired-end cell types also with single-end views as inputs | Decides whether step 2 can be made safe: separates entries 1 to 3 (height) from entry 5 (inputs) | about 25 CPU-h, no training | half a day |
| 1b | Agnostic baseline on the cell-type holdout; then the ridge, the blend and the shape-only blend on the left-out cell types | Gives step 0 and step 2 on Z and P; every later arm needs it | 63 + about 60 = 125 CPU-h | 1 day |
| 1c | Far-end probe: the existing cell-type embedding arm on the full training tables, with the unknown-row control | Tests the top of the scale first. Steps 3 and 4 are restricted forms of step 5 on training cell types, so no gain at step 5 prunes steps 3 to 5 | about 160 CPU-h | 1 day |
| 2, lower half | Approach C on the full tables and on the cell-type holdout | Midpoint of steps 0 to 2: can the model absorb the shape information of the ridge? | about 300 CPU-h | 2 days |
| 2, upper half (only if 1c shows a gain) | Embedding arm on the cell-type holdout; one row fitted per left-out cell type, leaving the scored assay out | Midpoint of steps 3 to 5: does a fitted row keep the gain on a new cell type? | 63 + 44 + 60 = about 170 CPU-h | 2 days |
| 3 | Three seeds and the genome-wide board for the landing arm | Confirms rank 1 | about 330 CPU-h plus scoring | 2 days |

Rounds 1a, 1b and 1c are independent and run in parallel (two training jobs of 12 CPUs and one
array job). Round 1 costs about 310 CPU-h in total.

Decision rules.

- **1c.** If the embedding arm shows a gain on V (all 43, or the 21 experiments in rich cell
  types) and the gain disappears with the unknown row: the upper half is alive; run round 2, upper
  half. If the gain stays with the unknown row: it is not cell-type information; count it as a
  step-0 change. If there is no gain: prune steps 3 to 5 and stay in steps 0 to 2. The pruning rests
  on one assumption that I state: an inferred or fitted representation cannot beat a jointly trained
  lookup on the lookup's own cell types.
- **1a.** If the ridge's log best slope differs between the two views by more than log 1.25: the
  blend as shipped is not safe, and only the shape-only form or the fit through the head may ship.
  If the correlation rises by more than 2 SE when the paired-end inputs are replaced by their
  single-end views: entry 5 is real, and the cross-cell step needs core-unit features.
- **1b.** If the blend or the shape-only blend shows no gain on Z: the step-2 gain belongs to seen
  cell types and seen libraries, and the search moves to step 0 with the height from the model.
- **Round 2, lower half.** If approach C reaches at least half of the shape-only blend's gain on V,
  keeps zero-shot on Z and is safe on P: land at step 1 and drop the blend. If not: land at step 2
  with the processing-free form of approach D and the gate of approach G.
- **Round 2, upper half.** If the fitted row keeps at least half of the step-5 gain on Z and is safe
  on P: land at step 4 with the unknown row as the fall-back, then test approach E as the step-3
  form. If not: the gain is a lookup of seen cell types; the PI decides whether a lookup with an
  agnostic fall-back is acceptable.

The sweet spot is the lowest step that is first on the genome-wide validation board with three
seeds, keeps zero-shot on Z, and is safe on P. The blind board is scored once, by the PI's
registration, and is not part of the search.

---

## 4. Recommendation and open points

Ranked first experiments, the cheapest decisive one first.

1. **Round 1a, the processing test of the ridge with the two views of the same reads** (about
   25 CPU-h, no training). It is the first direct test of the PI's worry with more than one
   library, and it decides which form of the cross-cell step may ship at all.
2. **Score the shape-only blend on the validation board with the frozen scorer** (about 15 CPU-h,
   no training). Round 0 measured correlation and raw R2 only. This gives the board value of a
   blend whose height is the model's.
3. **Round 1b, the agnostic baseline on the cell-type holdout** (about 125 CPU-h). It gives the
   first true zero-shot number of miniCANDI, and it is the baseline of every later arm.
4. **Round 1c, the far-end probe with the existing embedding arm** (about 160 CPU-h, flag only).
   One run decides whether the upper half of the scale is worth any design work.
5. **Then approach C**, only if items 1 to 3 leave a shape gain that is safe.

I do not recommend approach B or approach E as a first run. Their expected gain is small on the
present evidence.

What I could not determine.

- The board value of the shape-only blend. The frozen scorer was not run.
- Whether the correlation loss of the blend on the paired-end validation experiment comes from
  paired-end inputs or is an ordinary harm case. One experiment cannot tell.
- How much of the ridge's lower height is deduplication and how much is the `log1p` fit. The kept
  share at the top 1% of bins is about 0.95 at 30 million reads and 0.84 at 100 million reads for a
  core value of 19, which is the same size as the measured 15%; the measurement does not separate
  them.
- Whether the embedding flag runs with the measurement head. No smoke run was made.
- The number of training inputs of the blind cell types. I did not open a blind table. The project
  record states a median of 2 against 11 on validation; if so, the same-cell part of the ridge has
  little to work with there (in cell types with 12 or fewer assays the ridge only ties the model,
  0.261 against 0.264).
- The cost of the ridge channel of approach C. It is an estimate from the ridge split.
- Whether the single-end views of all 20 libraries are readable in the count store. The table lists
  them; I did not open the files.
- All of section 1.3 is on the pilot chromosomes, and the agreement of the pilot chromosomes with
  the genome-wide board is not established. For the paired-end experiment the genome-wide
  correlations on record are 0.761 (model) and 0.652 (blend at share 0.25), against 0.752 and 0.708
  here.

Compute: 3.5 CPU-h reserved of 10, 0.8 CPU-h used (`JOBS.tsv`). No job is running. Files on Fir are
under `/scratch/mforooz/t434/leads/xcell-design/` only.

**TL;DR:** miniCANDI already receives cross-cell information (the average input), and the ridge is
fitted on processing-dependent tracks, so its "core value" is only a change of unit. A new
measurement on the 43 validation experiments shows that about 60% of the blend's correlation gain
is real information on which bins are high (+0.018, SE 0.006, with every height taken from the
model), and that about 40% of that gain and about 85% of the squared-error gain before shrinkage
are height, which is the part exposed to processing. Taking the height from the model repairs the
height of the one paired-end validation experiment (best slope 0.93 against 1.45) but not its
correlation. The validation board cannot test zero-shot or processing, so the plan adds two
yardsticks from training data: whole cell types left out, and the paired-end and single-end views
of the same reads. The first experiments are a no-training processing test of the ridge (25 CPU-h),
the board score of the shape-only blend (15 CPU-h), an agnostic baseline on left-out cell types
(125 CPU-h), and one run of the existing cell-type embedding arm as the far end of the scale
(160 CPU-h); their results decide whether the model lands at step 1 (ridge as an input), stays at
step 2 with a processing-free blend, or moves to a fitted cell-type row with an agnostic fall-back.
