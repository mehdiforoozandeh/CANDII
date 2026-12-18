# Design: how training can make every target look like a library the model has never fitted

Date: 2026-12-18. Branch `exp/t434-lead-synthetic-libraries`. This round is a design round.
No model was trained. All measurements are forward passes of the frozen model or statistics
of count tables. Every number names its file in `tables/` or its source document.

Terms used in this document:

- A **library** is the set of reads of one sequencing experiment (one cell type, one assay).
- A **seen library** is a library that the model fitted as a loss target in training. An
  **unseen library** is a library that the model never fitted.
- The **enrichment strength** of a library is the height of its signal regions above its
  background, i.e. one number per library.
- The **identity covariates** are the six categorical codes that the model reads for a
  library: pipeline, pipeline version, lab, platform, antibody and donor.
- **Squared error over variance** is the mean squared error of the predicted mean count,
  divided by the variance of the observed counts of that library. Lower is better.
- **PIT deviation** is the mean distance between the observed and the ideal cumulative
  distribution of the probability integral transform. Zero is a calibrated distribution.
- The **frozen model** is seed 0 of the current model that trained on challenge training
  data only (U-Net with the measurement-model head, 993,615 parameters).
- All checks use the **imputation condition**: the target assay is hidden from the inputs,
  and the target is the second half of the library's reads.

---

## 1. One-page answer

**The mechanism.** The model stores one level and one enrichment strength for each library
that it fits. It looks these numbers up through the identity covariates of the target. Four
measurements on the frozen model show this (section 4).

1. A training library that is given the identity covariates of other training libraries of
   the same assay scores like a validation library. Its squared error over variance rose
   from 0.541 to 0.672 (+0.131, standard error 0.032, 38 libraries). The validation libraries
   scored 0.681 with their own identity covariates (`tables/identity_mixture.tsv`).
2. The same change did not move the validation libraries: +0.035 (standard error 0.048, 42
   libraries), and the Pearson correlation was 0.642 before and after. The identity
   covariates carry no measurable information on the mean of an unseen library.
3. The depth covariate is not the key. Hiding it from the output encoder changed the training
   libraries by 0.000 (standard error 0.002) (`tables/shortcut_paired_change.tsv`).
4. One number per library, the enrichment strength, is 73% of the seen-against-unseen gap in
   squared error. The oracle strength (fitted on the target, a diagnostic only) lowered the
   validation libraries from 0.681 to 0.567 and the training libraries from 0.571 to 0.538.
   The gap fell from 0.110 to 0.030 (`tables/strength_oracle.tsv`). A second route gave 70%:
   the per-library offset-and-slope part of the calibration lead's 64-region table is 0.080
   of its gap of 0.114.

**What this means for the goal.** The validation libraries are ordinary libraries. They are
not out of range in covariates or in strength (section 4b). The model is overconfident on
them because training never shows it a target whose stored numbers are missing. A training
scheme can remove this overconfidence. No training scheme can supply the strength of a
library that it has not seen: this lead found no predictor of strength above an R-squared of
0.10 that is available without the target's reads. I therefore expect the options below to
repair the predicted distribution (coverage, PIT deviation, likelihood) and the small
systematic part of the mean. I do not expect them to recover most of the 0.03 correlation
and the 16% squared-error loss. That loss is mostly the unknown strength of each validation
library.

**Recommended first experiment: anonymous targets.** Retrain one seed with the six identity
covariates removed from the output side only, on the calibration lead's table set in which
47 of the 237 training libraries are left out. The deciding measure is the seen-against-unseen
gap itself: the 190 fitted libraries against the 47 left-out libraries. The change is one
configuration key and about 20 lines behind a flag. The cost is about 115 CPU-h. The
baseline is the left-out-fold model that the calibration lead already trains, so the
baseline costs nothing more. The frozen-model checks predict the result for unseen
libraries: the mean stays the same, and the distribution improves (negative log likelihood
1.261 to 1.250, pooled PIT deviation 0.0109 to 0.0068 on validation libraries). The open
risk is that the retrained model finds the library through its inputs instead. Only the
left-out libraries can show that, and that is the reason for the fold.

**Is a mechanically robust measurement layer possible?** It is possible in part. The layer
already handles sequencing depth, fragment length and deduplication with fixed formulas, and
these terms are identifiable from the request or the metadata. The background shape is
identifiable from the control. The enrichment strength is not identifiable for a library
whose reads the model may not use: it enters the fold-enrichment signal as a pure multiplier
of the excess over background, it enters the p-value signal with a power between 1 and 2,
and metadata and control do not predict it. The layer can therefore do two things for an
unseen library. First, it can integrate over the population of library effects, so that the
predicted distribution is honest and the mean is the correct average. This lead measured
that on the frozen model with nothing fitted: the 90% interval in the peak stratum covered
0.878 of the counts before and 0.945 after, against 0.918 for a calibrated distribution.
Second, it can hold the strength as an explicit per-library parameter in training, so that
the network has no need to store it. The layer cannot recover the height of the individual
unseen library, so the squared error of the mean stays where it is. Among the challenge
measures, only the Pearson correlation on fold enrichment is exactly free of strength.

---

## 2. What already exists in the project on this topic

Where I looked: the main checkout's `cruxvault/INSTRUCTIONS/synthetic_data/` (all top-level
documents and the PI folder), `git log --all` for synthetic, augmentation, downsampling and
thinning (87 commits), the merged synthetic-data branch, the vault's question and finding
pages on synthetic data and on covariates, `cruxvault/results/t412_*`, `tools/t412/`,
`tools/minicandi/` (dataset, covariates, measurement head, strength input, synthetic
loader, configurations), the three sibling leads of this round, the calibration diagnosis,
and the PI's notes. The notes mirror path on Fir that the project front page names did not
exist on 2026-12-18. I read the same notes from the PI's GitHub repository.

| topic | what exists | result | where |
|---|---|---|---|
| Synthetic tracks from a generator | Six generator versions. The last three start from the per-assay training average, apply one transform per covariate and sample counts. | The realism gate was not passed. A 10% synthetic share left imputation flat (-0.029, seed range 0.033) and raised calibration by 0.113 on the chr21 pilot. | `cruxvault/INSTRUCTIONS/synthetic_data/`, closed 2026-12-12 |
| Library variation term of the generator | A per-library peak factor and a smooth field. Per-assay log spreads were measured. | Wired into the generator only. Never applied to real targets. | `cruxvault/results/t412_libvar/LIBVAR.md` |
| Augmented views of real reads | Depth views at 0.125, 0.25 and 0.5 for all 272 base training libraries, a no-deduplication view, a mapping-quality 0 view (268), replicate views (176 pairs), single-end views (38), read crops to 36 and 50 bases (29 and 27). | In the training tables. The frozen model already trains on read-disjoint halves. | training tables on Fir, counted in the previous step of this lead |
| Thinning of inputs to a fixed depth | A dataset key that thins the inputs by a binomial draw. | Exists. It acts on inputs, not on targets. | `tools/minicandi/dataset.py` |
| Removing covariates | Keys for covariate dropout, per-field removal (both sides together), hidden depth, scrambled covariates, numeric-only embedding. | Earlier arms on an older board: numeric-only lowered the U-Net correction measure by 0.133; dropout 0.1 changed nothing; removing all covariates on both sides lowered imputation from 0.447 to 0.407. None was scored on seen against unseen libraries. | `cruxvault/results/ablations_closeout/ABLATIONS_READ.md`; `cruxvault/INSTRUCTIONS/peeling_the_onion/onion deviance eval set.md` |
| Strength as a model input | The target's own strand cross-correlation, added to the output covariate embedding. | Stopped. It lost on validation (-0.0064, interval -0.0220 to 0.0073). It also reads the target's own reads, which the PI's rule of 2026-12-18 forbids for imputation. | `tools/minicandi/strength_input.py`; `cruxvault/results/t434/arms/fork5_strength` |
| The seen-against-unseen gap | The calibration lead measured it and trains one left-out fold (47 of 237 training libraries). | Validation libraries: coverage 0.960 against 0.970, low-band ratio 2.59, peak-band ratio 0.72, squared error over variance 0.689 against 0.575 for the model trained on both sets. | branch `exp/t434-lead-calibration`, `RESULT.md` section 7 |
| The PI's findings on strength | Strength varies 2.5-fold (one standard deviation) within an assay. Recorded covariates, antibody, lab and the cell type's other libraries do not predict it. A per-assay distribution of the ratio of true to predicted signal, fitted on held-out libraries, gives honest intervals. | Consistent with this lead (section 4d). | PI's notes: `key_findings.md`, `measurement_model_v2.md` sections 6 and 7 |

No earlier experiment in the project trained with targets held out, with anonymous targets,
or with the strength of real targets randomised.

---

## 3. The option table

"Rule" is the challenge-data-only rule. Training cost is for one seed with the left-out
fold and the pilot scoring; one seed of the current model trained and scored costs about
110 CPU-h. "Mean" is the predicted mean for an unseen library. "Spread" is its predicted
distribution.

| # | option | mechanism | predicts for the mean | predicts for the spread | broad marks | assay-rich cell types | risk | rule | code | training cost | cheapest decisive experiment |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1a | Left-out-target folds, used to measure | Some training libraries are never fitted. They are scored as unseen. | No change. It is a measuring device. | No change. | Shows the gap where it is largest (broad active: 0.571 fitted against 0.808 unseen). | No effect. | 47 libraries is a small sample per mark group. | Respected. | Exists (calibration lead). | 75 CPU-h, already running. | Already running. |
| 1b | Folds over all libraries, with a layer fitted on the unseen predictions | K models; each training library has one prediction from a model that never fitted it. A spread or shrink layer is fitted on these. | Small gain from the fitted shrink only. | Calibrated on average. | The layer can be fitted per mark group. | No effect. | K times the training cost. The layer is a second stage, not the model. | Respected, if the PI accepts a layer fitted on training libraries (fork 3). | Small. | 5 folds: about 375 CPU-h. | The one fold that is running. |
| 2a | Strength-randomised real targets | For each training window, the target's reads are re-weighted so that its strength is a random draw: background reads replace a share of the reads (weaker), or the reads are thinned with a keep probability that rises with the signal (stronger). | Small gain: the mean becomes the correct average over strength. | Wider, toward calibrated. The injected spread must match the unseen spread. | Same direction; the transform is weaker for broad marks (section 4c). | No effect expected. | The stored number of each library stays learnable as the center of the draws. The upward transform leaves the real range above about +1 log2. | Respected: training reads only. | Dataset code, about 120 lines, one flag. | About 115 CPU-h. | Experiment 2. |
| 2b | Depth thinning, read halves, read crops, single-end views of targets | Existing views. | None. The frozen model has them, and the gap is there. | None. | None. | None. | None. | Respected. | None. | None. | Not needed: depth is not the key (section 4a). |
| 3a | Count-level mixtures of two cell types | Reads of two training libraries of one assay are mixed. The target is the mixture. | Unclear. It teaches linear combinations of cell types. | It narrows strength: the spread across mixtures is 0.68 of the parents' spread. | No specific effect. | It adds pseudo cell types, mostly for assay-poor cells. | A mixture is closer to the average than any real library (correlation with the average 0.750 against 0.656). | Respected. | Dataset code, about 150 lines. | About 115 CPU-h. | Not in the first round (fork 5). |
| 3b | Generator tracks (the earlier line) | Synthetic counts from the average with transforms. | Flat in the earlier pilot. | Up in the earlier pilot (+0.113). | Unknown. | Unknown. | The realism gate was not passed. | Respected. | Exists. | About 115 CPU-h. | Not recommended as a first experiment. |
| 3c | Samples from the model as targets | The model's own predictive samples under random identity become extra targets. | None: it adds no information. | It copies the model's present error. | None. | None. | Self-confirmation. | Respected. | Medium. | About 115 CPU-h. | Not recommended. |
| 4a | **Anonymous targets** | The six identity covariates are removed from the output side in training and at inference. The lookup key that section 4a found is gone. | No change (frozen check: +0.035, standard error 0.048). | Better (frozen check: likelihood 1.261 to 1.250). | The gap is largest there, so the largest effect is expected there. | No effect expected (section 4e). | The model can find the library through its inputs instead. The left-out fold measures this. | Respected. | One new key, about 20 lines, one test. | About 115 CPU-h. | **Experiment 1.** |
| 4b | Remove the cross-cell average, the control, or the cell's other assays as inputs | Fewer inputs from which the cell can be recognised. | Lower. These inputs carry the signal: the sibling leads found that the mean rests on the same-cell assays and the cross-cell average. | Unknown. | Lower. | Lower. | It removes the information that imputation uses. | Respected. | Flag only. | About 115 CPU-h. | Not recommended. |
| 4c | Hide the depth covariate from the encoders | Removes the exact depth as a fingerprint. | None. | None. | None. | None. | None. | Respected. | Flag exists. | None. | Done on the frozen model: no effect (section 4a). |
| 5a | **Identity-integrated prediction** (measurement layer, no retraining) | The prediction is the equal-weight mixture of the model's predictions over K training identities of the same assay. Nothing is fitted. | No change (+0.035, standard error 0.048). | Better on validation libraries (section 5.4). | Coverage in the peak stratum of broad active marks 0.842 to 0.951 (calibrated 0.917). | No effect. | Inference costs K forward passes. The low band is over-corrected (ratio 2.19 to 0.66). | Respected: no fitted parameter. | A wrapper, about 60 lines. | None. | **Experiment 3, step 1**, 30 CPU-h. |
| 5b | Strength-integrated distribution (measurement layer, no retraining) | The mean is `background x (1 + k (core - 1))` and the distribution integrates k over a log-normal population. The spread of k comes from left-out training libraries. | No change. | The peak stratum improves in part (0.877 to 0.894 at a log spread of 0.25). The low band does not change. | Same. | No effect. | One parameter cannot repair the low band. | Respected, if fork 3 is accepted. | About 60 lines. | None. | Measured in this round (section 5.4). |
| 5c | **Library strength as an explicit parameter of the measurement layer** | One free number per training library in the head, with zero mean per assay. The network predicts the profile at the typical strength. At inference the layer uses the population of fitted values. | Small gain: the correct average over strength. | Calibrated on average, from the model and with no second stage. | Same. | No effect. | The network can still store the strength as well. The spread of the fitted values shows this early in training. | Respected. | Head code, about 80 lines, one flag, one test. | About 115 CPU-h; a failed run stops at about 15 CPU-h. | **Experiment 3, step 2.** |
| 5d | Predict strength from metadata and control | A formula or a small model for k from covariates. | A gain only if k is predictable. | Narrower. | Same. | Same. | Refuted twice: the PI's analysis, and section 4d (R-squared at most 0.10). | Respected. | Small. | None. | Not recommended. |
| 5e | Make the scored quantity free of strength | Score or render a quantity in which strength cancels. | Not applicable. | Not applicable. | Not applicable. | Not applicable. | The challenge fixes the scored tracks and measures (section 5.3). | Respected. | None. | None. | Not possible, except for the Pearson correlation on fold enrichment. |

---

## 4. Feasibility measurements

Compute used: 8.3 CPU-h (section 8). Sample: the 89 libraries of the calibration lead's
forward-pass set (46 training, 43 validation; two validation libraries with a defect are
reported apart and are not in the means), 24 of the 256 confirmation regions on chr1, chr8
and chr21, 384 windows per library, seed 0. One seed gives a direction, not a measured gain.
With 24 regions the unchanged model reproduces the calibration lead's 64-region numbers:
squared error over variance 0.571 for training libraries and 0.683 for validation libraries
(theirs: 0.587 and 0.689).

### 4a. Can a training library be identified from the model's inputs alone?

Yes, from its covariates. Within an assay, the six identity covariates name one training
library uniquely for 93% of the libraries (`tables/covariate_id.tsv`). The exact depth names
89% of them. The question that matters is which key the model uses. I changed the covariates
of the frozen model and scored the same windows (`tables/shortcut_by_variant.tsv`,
`tables/shortcut_paired_change.tsv`; changes are paired within a library, with the standard
error across libraries).

| change to the covariates that the model reads | training libraries, squared error over variance | validation libraries | training, PIT deviation per library | validation |
|---|---|---|---|---|
| none | 0.571 | 0.683 | 0.015 | 0.031 |
| output side: depth hidden from the encoder | +0.000 (0.002) | -0.012 (0.008) | +0.000 | +0.001 |
| output side: six identity covariates set to "unknown" | +0.169 (0.031) | +0.131 (0.059) | +0.042 (0.004) | +0.016 (0.006) |
| output side: all covariates neutral | +0.182 (0.031) | +0.139 (0.060) | +0.036 | +0.011 |
| both sides: all covariates neutral | +0.223 (0.036) | +0.191 (0.067) | +0.039 | +0.012 |
| output side: identity covariates of one other training library of the assay | +0.174 (0.035) | +0.225 (0.072) | +0.029 | +0.008 |
| output side: mixture over 8 other training libraries of the assay | +0.131 (0.032) | +0.035 (0.048) | +0.024 | -0.003 |

Findings:

1. The identity covariates of the target are the key. A training library without its own
   identity loses 0.13 to 0.17 and lands at or above the level of a validation library
   (0.672 to 0.753 against 0.683). Its low-band ratio of observed to predicted counts moved
   from 0.92 to 4.40 when the identity was "unknown".
2. The depth covariate is not the key.
3. For validation libraries the identity carries no usable information on the mean, once the
   noise of a single wrong identity is averaged out (+0.035, standard error 0.048; Pearson
   0.6419 against 0.6418). A single wrong identity costs them 0.225, as much as it costs a
   training library. The model's prediction for one bin differs by a factor of about 1.5
   between identities (log standard deviation 0.37 to 0.40,
   `tables/identity_mixture.tsv`).
4. The "unknown" code was never seen in training, because the run did not use covariate
   dropout. The rows with "unknown" and "neutral" therefore mix two effects: the lost
   identity and an input outside the training range. The last two rows use codes that the
   model has seen, and they give the same answer.

Implication for the ranking: the cheapest way to remove the lookup key is to remove the
identity covariates from the output side (option 4a). Depth-based ideas (option 4c, option
2b) are ruled out as remedies.

### 4b. Are the validation libraries out of range?

No (`tables/val_covariates.tsv`, `tables/enrichment_by_assay.tsv`,
`tables/enrichment_pooled.tsv`).

- Covariates: every categorical value of the 37 validation base libraries occurs in the
  training set for at least 36 of them. Within the same assay, the lab occurs for 36, the
  platform for 30, the antibody for 27 and the donor for 21. The complete identity is the
  same as that of a training library of the assay for 15 of 37. The depth is inside the
  assay's training range for 29 of 37.
- Strength: I measured the contrast of each library, i.e. log2 of its read rate in the top
  1% of 1 kb blocks of the assay's training average (built without its own cell type) over
  its rate in the bottom half. The validation libraries have a mean z-score of 0.02 inside
  the training distribution of their assay. 3 of 31 are beyond 2 standard deviations (10%;
  the training libraries, each scored against the others: 7%). 6 of 31 are outside the
  training range, all in assays with 4 to 8 training libraries.

Implication: the gap is not a shift of the validation set. A library is hard because it is
unseen, so the remedy must act on training.

### 4c. Do count-level mixtures and perturbations of real reads have realistic statistics?

Source: `tables/mix_summary.tsv` (7 core assays, 12 pairs of training libraries each, chr1,
chr8 and chr21). "In range" is the share of samples inside the 10th to 90th percentile of
the real training libraries of the assay; depth-matched real parents score 0.79 for the
contrast. KS is the median Kolmogorov-Smirnov distance of the 1 kb count distribution to 8
real libraries; parents score 0.204.

| synthetic library | contrast change, log2 | contrast in range | KS | spread of contrast across samples, relative to parents |
|---|---|---|---|---|
| mixture of two cell types, weights 0.5 and 0.5 | +0.05 | 0.90 | 0.196 | 0.68 |
| mixture, weights 0.25 and 0.75 | +0.09 | 0.90 | 0.194 | 0.76 |
| background reads replace 25% of the reads | -0.48 (assays: -0.73 to -0.25) | 0.76 | 0.216 | 0.83 |
| background reads replace 50% | -1.00 (-1.48 to -0.55) | 0.67 | 0.256 | 0.66 |
| thinning with keep probability (average signal)^0.5 | +1.66 (+0.99 to +2.31) | 0.51 | 0.218 | 0.97 |
| thinning with exponent 1.0 | +3.31 (+1.98 to +4.60) | 0.14 | 0.267 | 0.93 |

Findings: mixtures are realistic on count statistics, but they narrow the strength
distribution and they are closer to the average than real libraries. They do not address the
gap. The two strength transforms move the contrast by a controlled amount and stay realistic
for shifts up to about 1 log2 in each direction (replacement share up to 0.5, exponent up to
about 0.3). The effect is smaller for repressive marks (-0.25 and +0.99 for H3K9me3).

### 4d. How large is the within-assay variance of strength, and is it predictable?

Source: `tables/enrichment_pooled.tsv`, `tables/enrichment_predictors.tsv`,
`tables/strength_oracle.tsv`, `tables/enrichment_vs_oracle.tsv`.

- The pooled within-assay standard deviation of the contrast over 191 training libraries of
  22 assays is 1.33 log2, a factor of 2.5. By mark group: accessibility 0.88, broad active
  1.27, repressive 1.17, sharp active 1.46, control 0.68. This agrees with the PI's 2.5-fold.
  The contrast also contains real differences between cell types, so it is an upper bound on
  the technical spread.
- The strength error of the frozen model, on its own scale: the oracle log strength has a
  standard deviation of 0.09 over training libraries and 0.24 over validation libraries.
  The model knows the strength of the libraries that it fitted.
- For validation libraries the oracle strength correlates with the library's contrast
  z-score (r = 0.44, 31 libraries). For training libraries it does not (r = 0.03). The model
  gives an unseen library a strength near the typical one, and a fitted library its own.
- Predictors of a library's contrast z-score that need no reads of the target: the mean of
  the same cell type's other assays R-squared 0.09, the same lab and cell type 0.10, the same
  donor 0.09, the lab 0.002, depth 0.02, read length 0.03.

Implication: strength is large, and at most 10% of it is predictable without the target.
Any honest model must carry it as spread. A training draw of strength needs a log2 standard
deviation near 1.3 to cover the population, which is at the edge of the realistic range of
the transforms in 4c.

### 4e. Two further readings

- By mark group, the gap in squared error over variance between fitted and unseen libraries
  is 0.24 for broad active marks (0.571 against 0.808), 0.12 for repressive marks (0.722
  against 0.840) and 0.02 for sharp active marks (0.555 against 0.574). With the oracle
  strength the broad active validation libraries fall to 0.628 and the sharp active ones to
  0.473.
- Assay-rich cell types: validation libraries in cell types with more than 17 training
  assays score 0.598, and the others 0.732. The strength part of the error is the same in
  both groups (0.108 and 0.116). More assays of the cell type help the shape and do not
  reveal the strength. This split was computed on the laptop from `tables/`; some cell codes
  did not match between the two tables, so it is an indication only.

---

## 5. The measurement layer: can it make the model robust to unseen libraries?

### 5.1 What the measurement head does now

Source: `tools/minicandi/mm_head.py`, `tools/t434/recipe.py`,
`tools/onion_eval/signal_from_counts.py`.

The network output is read as a **core**, i.e. the fold enrichment before deduplication,
where 1 is a uniform library. Fixed formulas then give the count mean:

| library effect | handled by | from what |
|---|---|---|
| sequencing depth | fixed formula, linear in the number of tags | the request or the metadata |
| fragment length | fixed formula, `mean x d / d_ref` | the track table |
| single-end deduplication | fixed saturation formula with a matched dispersion | the run type and deduplication flags |
| background shape | network, from the control input, and a predicted control | the cell's control |
| library level and background share | network, through the covariate embedding | learned per library |
| enrichment strength | network, through the covariate embedding | learned per library |
| read length, mappability, lab effects | network, through the covariate embedding | learned |

The recipe then converts counts to the scored signal with the fixed conversion of the peak
caller, applies a per-assay ceiling, and shrinks the track toward the class mean by a factor
that equals the validation correlation of the mark group. So the layer is mechanical for
depth, fragment length and deduplication. It leaves strength and level to a learned lookup,
and section 4a shows that this lookup is where the model stores the fitted libraries.

### 5.2 A candidate measurement equation, term by term

For bin i of library l, with all profiles scaled to a genome mean of 1:

```
E[count_il] = (T_l w / G) x (d_l / d_ref) x K_l(.) x [ (1 - f_l) b_il + f_l s_i ]
```

| term | meaning | identifiable for an unseen library? | from what |
|---|---|---|---|
| T_l | number of tags | yes | request or metadata |
| w, G | bin width, genome size | yes | constants |
| d_l | fragment length | yes | metadata; for single-end data from the read strands |
| K_l | deduplication saturation | yes | run type and flags, with the local rate |
| b_il | background profile (copy number, mappability, open chromatin bias) | yes, in part | the cell's control, or the predicted control |
| s_i | the profile of the assay in this cell type, free of the library | yes | the network: the cell's other assays and the cross-cell average |
| f_l | signal fraction, i.e. the enrichment strength | **no** | only the library's own reads. Metadata and control predict at most 10% (section 4d) |

Only `f_l` is not identifiable. Three ways to treat it:

1. **Integrate it out** (options 5a, 5b). The prediction for an unseen library is the
   average over the population of `f`. This needs the population, which training libraries
   give. It is possible, and it is honest.
2. **Hold it as an explicit parameter in training** (option 5c). One number per training
   library, with zero mean per assay, so that `s_i` is defined at the typical strength. At
   inference the layer uses the fitted population. This is possible. Its weak point is that
   the network can still store a part of the strength; the equation does not forbid that.
3. **Predict it from metadata and control** (option 5d). This is not possible to a useful
   degree. The PI's analysis found +0.002 R-squared from recorded covariates. This lead
   found at most 0.10 from the cell's other libraries.

The earlier strength-input arm took a fourth way: it read `f_l` from the target's own reads.
That arm stopped because it lost on validation, and for imputation the PI's rule now forbids
it. In the correction condition the library's reads are the input, so there a measured
`f_l` remains legal.

### 5.3 Can the scored quantity be made free of strength? The algebra

With the control scaled to the library's depth, the expected local background count is
`lambda_i = (T w / G) b_i`. Write `r_i = s_i / b_i`.

- **Fold enrichment.** `FE_i = count_i / lambda_i = 1 + f (r_i - 1)`. Strength is a pure
  multiplier of the excess over 1. A Pearson correlation between two tracks does not change
  under such a map, so the Pearson correlation on fold enrichment is exactly free of `f`.
  The squared error is not: an error `df` in strength adds `df^2 x mean((r_i - 1)^2)`. In
  units of the track's variance this is about the squared coefficient of variation of the
  strength error. For a log standard deviation of 0.24 to 0.33 that is 0.06 to 0.11. The
  measured strength part of the validation error is 0.114, so the two agree.
- **The p-value signal.** For a Poisson test, `-log10 p` is close to
  `lambda_i x g(FE_i) / ln 10` with `g(x) = x ln x - x + 1`. Depth enters linearly through
  `lambda_i`; the recipe handles that mechanically. Strength enters through `g`: for a weak
  excess `g` is about `(f (r_i - 1))^2 / 2`, a power of 2, and for a strong excess it is
  slightly above a power of 1. A 2.5-fold strength error therefore becomes a 2.5-fold to
  6-fold error in the p-value signal. Neither the Pearson correlation nor the squared error
  of the p-value signal is free of `f`. The rank correlation is free of `f` only where
  `lambda_i` is constant.
- **Quantile normalisation to an assay reference** would cancel every monotone library
  effect, as the PI's notes say. The challenge scores fixed tracks with fixed measures, so
  this is not available for the scored quantity.

Consequence: the scored quantity cannot be made free of strength. The layer can choose the
best point prediction under an unknown strength. Because `g` is convex, the mean of the
p-value signal over the strength population is higher at peaks than the signal at the mean
strength. A layer that renders the signal at several strengths and averages them is the
correct deterministic form of this; it would replace the present shrink factor, which is
fitted on validation correlations.

### 5.4 What each option predicts for the measured gap, and the checks on the frozen model

Measured gap on validation libraries (calibration lead, 64 regions): low-band ratio 2.59,
peak-band ratio 0.72, coverage 0.960 against 0.970, correlation -0.03, squared error +16%.
This lead's 24-region values for the unchanged model: 2.19, 0.71 (0.73 on the mixture
subset), 0.961 against 0.970.

| option | low-band ratio | peak stratum coverage (calibrated: 0.914 to 0.919) | coverage, all bins | likelihood | PIT deviation, pooled / per library | squared error over variance |
|---|---|---|---|---|---|---|
| unchanged model | 2.19 | 0.878 | 0.961 (0.970) | 1.2605 | 0.0109 / 0.0309 | 0.681 |
| 5a identity-integrated (8 identities), measured | 0.66 | 0.945 | 0.976 (0.968) | 1.2497 | 0.0068 / 0.0280 | 0.716 (tie) |
| 5b strength-integrated, log spread 0.25, measured | no change | 0.894 | 0.968 (0.968) | 1.2526 | 0.0111 / 0.0305 | no change |
| 5b, log spread 0.5, measured | no change | 0.927 | 0.973 (0.967) | 1.2534 | 0.0129 / 0.0303 | no change |
| 5c explicit strength parameter, predicted | toward 1 | near calibrated | near calibrated | lower | lower pooled; per library stays above the fitted level | at most 0.03 lower |
| oracle strength per library (not a method) | not measured | not measured | not measured | not measured | not measured | 0.567 |

Sources: `tables/identity_mixture.tsv`, `tables/strength_marginal.tsv`,
`tables/strength_oracle.tsv`. For option 5b the row to read must use a spread taken from
left-out training libraries. That number does not exist yet; it comes from the calibration
lead's fold. The value 0.25 is close to the oracle spread of the validation libraries
(0.24), and I show it for orientation only. It is not a choice.

Readings:

1. Integrating over the library identity repairs most of the distribution error with nothing
   fitted. It over-corrects the low band (0.66) and the peak stratum (0.945 against 0.918),
   because 8 identities of other cell types are a wider population than needed.
2. Integrating over strength alone repairs the peak stratum in part and leaves the low band.
   The low-band error is a second number per library (the background level), not strength.
3. On training libraries both integrations make the scores worse (likelihood 1.188 to
   1.257), as they must: those libraries are known to the model.
4. No option moves the mean. The per-library PIT deviation stays near 0.03 against 0.015
   for fitted libraries. This part is the individual library's unknown strength, and it is
   not reducible without the target's reads.

### 5.5 Answer

A mechanically robust measurement layer is possible in part: fully for depth, fragment
length and deduplication (done), and for an honest distribution over the unknown strength
and level (measured here on the frozen model, to be confirmed on the board). It is not
possible for the per-library height of the mean.

---

## 6. Ranked plan: three first experiments

Common to all three:

- Data: challenge training data only. The table set of the calibration lead's left-out fold:
  47 of the 237 training target libraries are never fitted (3 of 14 accessibility, 10 of 54
  broad active, 7 of 33 repressive, 27 of 136 sharp active; 20 of 32 cell types have at
  least one), and 190 are fitted. The whole training table holds 37 cell types, 30 assay
  types and 212 measurements, plus 54 controls (`tables/set_sizes.tsv`, base libraries
  without a recorded defect).
- Baseline: the calibration lead's fold model (same tables, seed 0, no new key). It exists
  when that lead's training job ends.
- Seed 0 first. A second seed only if the decision rule returns a tie.
- Scoring regions: the 256 confirmation regions on chr1, chr8 and chr21, and the pilot
  board. Validation experiments are scored only.
- Measures, all in the imputation condition with the second read half as target:
  (1) **the seen-against-unseen gap**: the 47 left-out libraries against a mark-group-matched
  sample of 47 fitted libraries, per library: squared error over variance, Pearson
  correlation, negative log likelihood, PIT deviation, 90% coverage against its calibrated
  value, low-band and peak-band ratios; (2) the pilot board; (3) the board's calibration
  measures.
- G0 is the gap of the baseline in squared error over variance, and P0 its gap in
  per-library PIT deviation. From the validation comparison I expect G0 near 0.11 and P0
  near 0.016.

### Experiment 1 (recommended first): anonymous targets

- Change: a new configuration key `covariate_drop_fields_output`, off by default, that
  removes listed columns from the output-side covariates only. The existing key removes them
  on both sides. Value: the six identity covariates. About 20 lines in
  `tools/minicandi/covariates.py` and one test. The same key is active at inference.
- Decision rule, written before the result:
  - **Works** if the gap in squared error over variance is at most 0.5 x G0, the gap in
    PIT deviation is at most 0.5 x P0, the left-out libraries are not worse than under the
    baseline by more than 2 standard errors of the paired difference, and the pilot board's
    primary measure is not lower than the baseline's by more than the seed standard
    deviation.
  - **Fails** if the gap is 0.8 x G0 or more. Then the model finds the library through its
    inputs, and experiment 2 is the next step.
  - Anything between is a tie; run the second seed.
- Expected: the left-out libraries keep their mean and gain in likelihood; the fitted
  libraries lose their advantage.
- Cost: training about 70 CPU-h, forward passes about 10, pilot board about 35. Total about
  115 CPU-h.

### Experiment 2: strength-randomised real targets

- Change: a dataset key `target_strength_draw`, off by default. For each training window
  and loss target, draw a shift u from a normal distribution with the standard deviation
  of the measured unseen strength error of the mark group (from the baseline fold model,
  left-out libraries only), limited to plus or minus 1 log2. For u below 0, keep a share of
  the target's reads by binomial thinning and add Poisson reads with the shape of the
  training control average. For u above 0, thin the target's second read half with a keep
  probability `min(1, (smoothed first half / its mean)^e)`, with e at most 0.3. The first
  half is independent of the second, so the thinning adds no bias toward the target's noise.
  The depth covariate is set to the resulting read count. About 120 lines in
  `tools/minicandi/dataset.py` and one test.
- It runs with the key of experiment 1 if experiment 1 was a tie or a failure, and alone
  otherwise.
- Decision rule: the rule of experiment 1, plus a guard: at least 0.7 of the transformed
  targets stay inside the 10th to 90th percentile range of real libraries on the contrast
  (measured for 12 pairs per assay before training; section 4c gives 0.76 at -0.48 log2).
- Expected: the fitted libraries carry an injected strength spread, so their distribution
  is as wide as that of unseen libraries. The stored center of each library can remain.
- Cost: about 115 CPU-h, plus about 2 CPU-h for the guard.

### Experiment 3: the measurement layer

- Step 1, no training (about 30 CPU-h): the identity-integrated prediction (option 5a) and
  the strength-integrated distribution (option 5b) on the three seeds of the frozen model,
  64 confirmation regions, all 89 libraries of the forward-pass set. The number of
  identities (2, 4, 8) and the strength spread are chosen on the 47 left-out training
  libraries of the baseline fold model, never on validation libraries.
  Decision rule: the layer **works** if, on validation libraries and in all three seeds,
  the likelihood and the pooled PIT deviation improve by more than 2 standard errors of the
  paired per-library difference, the coverage is within 0.005 of its calibrated value, and
  the squared error over variance is not higher by more than 2 standard errors.
- Step 2, one training run (about 115 CPU-h; a failed run stops near 15 CPU-h): the explicit
  strength parameter (option 5c). A key `mm_library_strength`, off by default: one free
  number per training library in the head, mean zero per assay, used as
  `background x max(1 + k_l (core - 1), 0.05)` with the track total kept. It runs with the
  key of experiment 1. At inference the layer mixes over the fitted values of the assay.
  About 80 lines in `tools/minicandi/mm_head.py` and one test.
  Early rule: if the standard deviation of the fitted log strengths is under 0.1 at step
  4,000 of 20,000, the network has kept the strength for itself, and the run stops.
  Decision rule at the end: the rule of experiment 1.
- Step 2 runs only if step 1 works.

Total for the three experiments: about 375 CPU-h for one seed each.

---

## 7. Forks that are the PI's to decide

1. **Which experiment runs first.**
   - (Recommended) Anonymous targets, with the frozen measurement-layer check (experiment
     3, step 1) beside it. Reason: it removes the measured lookup key with one key, and the
     check costs 30 CPU-h. Together about 145 CPU-h.
   - Strength-randomised real targets first. It is the augmented-library path that the PI
     approved. It costs the same and needs more code, and the stored center of each library
     can survive it.
   - The explicit strength parameter first. It is the cleanest equation, with a risk that
     the network ignores it. About 115 CPU-h.
   - Folds over all libraries (5 models, about 375 CPU-h). It is the only scheme that
     guarantees unseen predictions, and it gives a second-stage layer, not a better model.

2. **The goal for the mean of an unseen library.**
   - (Recommended) Accept that the strength of an unseen library is unknown. The goal is an
     honest distribution and a correctly averaged mean. Reason: no predictor above an
     R-squared of 0.10 exists in the allowed inputs. The expected gain in squared error over
     variance is at most about 0.03 of 0.68.
   - One more search for a strength predictor in the control and the cell's other libraries.
     About 20 CPU-h; two analyses already say no.
   - Report the Pearson correlation on fold enrichment as the headline, because strength
     cancels there. This changes the claim of the paper.

3. **Does a layer whose parameters come from left-out training libraries count as
   "calibration from the model"?**
   - (Recommended) Yes. It uses training data only and never the scored experiment.
   - Only layers with no fitted parameter count (the identity-integrated prediction).
   - No. Then only a retrained model (experiments 1 and 2, and step 2 of experiment 3) can
     carry the calibration.

4. **The recipe's shrink toward the class mean, whose factor is the validation correlation.**
   - (Recommended) Keep it in the registered recipe, and test its replacement by the
     model's own average over strength in the pilot. Reason: the registered recipe is
     frozen, and the replacement is not measured yet.
   - Remove it now, because it is fitted on scored experiments.
   - Keep it without a test.

5. **Cell-type mixtures.**
   - (Recommended) Not in the first round. Reason: they are realistic, but they narrow the
     strength distribution to 0.68 of the real spread and do not address the gap.
   - One arm in the first round, about 115 CPU-h, for the separate question of new cell
     types.

---

## 8. What I could not determine, and the record of the compute

Not determined:

- Whether a model retrained without the output identity finds the library through its
  inputs. A frozen model cannot answer this. Experiment 1 answers it.
- How much of the cost of the "unknown" code is the lost identity and how much is an input
  outside the training range. The checks with seen codes agree with it, so the conclusion
  does not rest on it.
- The effect of any option on the scored signal tracks. All checks here are on counts.
- The spread to use for a strength-integrated layer. It must come from left-out training
  libraries, and the fold model is still training.
- The technical part of the 2.5-fold strength spread. The contrast also contains real
  differences between cell types.
- Any option that raises the mean of broad or repressive marks. The gap is largest there,
  and the sibling lead found the model at the level of the plain average on 4 of 5 such
  marks. This lead offers them a better distribution only.
- Stability across seeds and regions: one seed, 24 regions. Accessibility has 3 training
  libraries and 1 validation library in the sample.
- The PI's notes mirror on Fir. The path in the project front page did not exist; the
  GitHub copy was read.

Compute (limit 55 CPU-h: 40 plus 15 for the measurement-layer checks):

| job | reserved CPU-h | used CPU-h |
|---|---|---|
| library statistics and mixtures | 5.00 | 0.60 |
| covariate changes and strength checks on the frozen model | 16.00 | 4.06 |
| identity-integrated prediction on the frozen model | 12.00 | 3.61 |
| total | 33.00 | 8.27 |

Scripts: `libstats.py`, `shortcut.py`, `identity_mix.py`, `job.sh`, `summarize.py`. Job log:
`JOBS.tsv`. Choices: `DECISIONS.md`. Raw outputs: Fir,
`/scratch/mforooz/t434/leads/synthetic-libraries/`.

---

**TL;DR:** The model stores the level and the enrichment strength of every library that it
fits, and it looks them up through the six identity covariates of the target. A training
library without its identity scores like a validation library (0.672 against 0.681), and one
number per library is 73% of the gap. The validation libraries are ordinary, so the remedy
is in training. I recommend one retraining with the identity covariates removed from the
output side, scored on the 47 left-out training libraries (about 115 CPU-h), with a
30 CPU-h check of the measurement layer on the frozen model beside it. A mechanically
robust measurement layer is possible in part: it can make the distribution honest for an
unseen library, and it cannot recover that library's height. I expect a calibration gain
and at most a small gain in the mean.
