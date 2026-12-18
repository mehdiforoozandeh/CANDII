# Is the gap between miniCANDI and Avocado on the validation board a lack of cross-cell-type information?

Date: 2026-12-18. Diagnosis only. No model was trained. The recipe, the scorer, the boards and the registration were not changed. Compute: 17.5 CPU-h reserved and 3.1 CPU-h used of the 40 CPU-h cap (Fir).

## Terms

- **Model alone**: the miniCANDI three-seed mean, rendered with no ceiling, with no blend (model share 1).
- **Ridge**: the per-target ridge regression across cell types, fitted on training tracks only. **Blend**: the mix of model and ridge in log space; "the blend" below means model share 0.25.
- **Average**: the challenge's baseline entry, the mean of the target assay's signal tracks over the training cell types.
- **Correlation**: the genome-wide Pearson correlation of a track with the official track. **Rank correlation**: the Spearman correlation, which the low-signal bins dominate.
- **Squared error over variance**: the mean squared error divided by the variance of the official track. A flat track at the mean scores 1.
- **Shape part**: 1 minus the squared correlation. It is the least squared error over variance that any choice of height can reach at that correlation. **Height part**: the rest, that is, the error from a wrong slope and a wrong offset.
- **Best slope**: the multiplier of the rendered track's deviation from its mean that fits the official track best. **Shrinkage factor**: the multiplier the recipe applies. A shrunk track is "too tall" when the factor is above the best slope.
- **Rare assay**: an assay that 10 or fewer training cell types have (21 of the 43 experiments). **Common assay**: the other 22.
- **Core value**: the model's predicted read density relative to the genome mean, before any processing.
- **Board value**: an experiment's capped rank divided by 12, the unit of the board mean. Lower is better.
- Every gap below is "the other entry minus the model alone" in the direction where positive means the other entry is better. SE is the standard error of the mean over experiments. p is the Wilcoxon signed-rank test over experiments.

## 1. The answer in three sentences

The net gap between the model alone and Avocado (board mean 0.2926 against 0.2687) is not a lack of cross-cell-type information: the two entries have the same mean correlation (Avocado minus model -0.007, SE 0.011, 43 experiments), and 94% of the net board gap (1.34 of 1.43 board values) sits in 5 experiments whose rendered track is 3 to 8 times too tall, a height error that follows library depth and not the cell type or the assay. Under the net there is a real structured gap in shape: Avocado has the better correlation on rare assays (+0.035, SE 0.015, 21 experiments) and the model has the better correlation on common assays (+0.047, SE 0.011, 22 experiments), so the gap sits where the target assay was seen in few training cell types, which is where cross-cell information about that assay is poor, not rich. The ridge closes the rare-assay part completely with inputs that the model already receives (Avocado minus blend on rare assays -0.019, SE 0.014), so the missing piece is the model's use of its inputs on rare assays; the only edge that Avocado keeps over the blend is track height (29 of 43, p 0.03) and rank correlation (+0.028, SE 0.018), and both point at rendering and the background, not at cell-type information.

## 2. What cross-cell information each method has

| Method | Cross-cell information at one genomic position | Per-cell-type or per-assay parameters | New cell type |
|---|---|---|---|
| miniCANDI today | The leave-one-cell-out mean rate of every one of the 35 tracks over the other training cell types, as an input and as the baseline of the output (`tools/minicandi/dataset.py:1441-1490`, `:1369`; `tools/minicandi/components.py:541-561`; `average_input: true` in `run.json` of the base run). No cross-cell attention (the `cross_cell` reader at `dataset.py:732` is off; no key for it in `run.json`). | None. | Zero-shot. |
| miniCANDI plus the ridge | The same mean, the other assays of the target cell, and the target assay in the 5 most similar training cell types, in one regression per target (`tools/t406/xcell_regress.py:287-302`, `:380-420`). | One regression per target, fitted on up to 5 training cell types. | Needs a refit per target; no gradient step. |
| Avocado | A learned vector for every genomic position at 25 bp, 250 bp and 5 kb, fitted from every training track at that position (`cruxvault/wiki/avocado.md`, lines 17-20). | A learned vector per cell type and per assay. | A short fitting step for the new cell type's vector (same page, line 43). |
| eDICE | Attention over the observed tracks at the position (`cruxvault/wiki/edice.md`, line 17). | Learned assay and cell representations. | Transfer learning. |
| ChromImpute | The same assay in other samples and other assays in the same sample, in regression trees per target (`cruxvault/wiki/chromimpute.md`, line 19). | One tree ensemble per target. | A fit per target. |

Correction to the premise. miniCANDI is not without cross-cell information. It receives the cross-cell mean of all 35 tracks at every position. It lacks (1) any learned similarity between cell types, (2) any per-cell-type or per-assay parameter, and (3) a per-position memory of the training tracks, which is the largest thing Avocado has. I did not verify from a primary source how the challenge's Avocado baseline was trained; the wiki pages describe the published models.

## 3. The comparison table (43 experiments with a model prediction)

Sources: `tests.tsv` (script `analyze.py`, board files only) and `decomp_tests.tsv` (script `decomp_analyze.py`, Fir job on the rendered tracks). The two routes agree (section 9).

| Measure | Model alone | Avocado | Avocado better by (SE) | Experiments where Avocado is better | p |
|---|---|---|---|---|---|
| Combined rank (of 11) | 3.88 | 3.29 | 0.59 (0.53) | 25 of 43 | 0.39 |
| Board value | | | 0.033 (0.034) | 24 of 43 | 0.48 |
| Correlation | 0.576 | 0.569 | -0.007 (0.011) | 19 | 0.46 |
| Rank correlation | 0.207 | 0.266 | **0.059 (0.018)** | 28 | 0.003 |
| Squared error over variance, mean | 1.123 | 0.849 | 0.27 (0.17) | 21 | 0.45 |
| Squared error over variance, median | 0.794 | 0.761 | 0.000 (median gap) | | |
| Shape part | 0.632 | 0.641 | -0.009 (0.015) | 19 | 0.51 |
| Height part, mean | 0.491 | 0.208 | 0.28 (0.17) | 28 | 0.035 |
| Height part, median | 0.155 | 0.120 | 0.030 (median gap) | | |
| Error from the top 1% of bins by truth | 0.645 | 0.537 | 0.11 (0.08) | 21 | 0.42 |
| Error from the other 99% of bins | 0.478 | 0.312 | 0.17 (0.10) | 23 | 0.25 |
| Squared error over variance if the model had its best slope | 0.647 | 0.849 | -0.20 (0.05) | 11 | < 0.001 |

Noise. The chromosome-resampling SD of one experiment's correlation is about 0.001, so the per-experiment gaps are real; the SE above is the spread over experiments. The board mean has a resampling SD of about 0.005.

Readings.

1. **Shape is a tie on average.** The correlation and the shape part differ by less than one SE.
2. **The mean squared-error gap is a height gap, and it is a tail.** The whole mean gap in squared error over variance (0.27) equals the height gap (0.28); the shape gap is -0.01. The medians are equal. Five experiments carry it (next table). Without them the mean height gap is -0.009 (SE 0.031, 38 experiments) and the mean board-value gap is 0.002 (SE 0.035).
3. **With its best slope the model alone would beat Avocado on squared error in 32 of 43 experiments.** The best slope uses the truth, so it is a diagnostic and not a method. Avocado could not gain as much from its own best slope, because its floor is its shape part (0.641), which equals the model's.
4. **Rank correlation is the one measure on which Avocado leads across the board.**

The five experiments with the largest height gap (`per_experiment.tsv`, `decomp.tsv`):

| Experiment | Depth (million tags) | Rendered height over true height, before shrinkage | Best slope | Shrinkage factor used | Squared error over variance, model alone | Avocado |
|---|---|---|---|---|---|---|
| H3K4me2 in KMS-11 (run type "mixed", rendered as single-end) | 59.8 | 4.62 | 0.12 | 0.70 | 7.95 | 1.33 |
| H3K79me2 in NCI-H929 | 151.4 | 4.28 | 0.15 | 0.55 | 3.54 | 0.70 |
| H3K4me2 in trophoblast cell | 88.4 | 2.73 | 0.28 | 0.69 | 1.73 | 0.60 |
| H4K20me1 in OCI-LY7 | 68.2 | 2.81 | 0.11 | 0.58 | 2.63 | 1.56 |
| H3K4me2 in H9 | 26.4 | 2.33 | 0.31 | 0.70 | 1.32 | 0.40 |

These five hold 1.34 of the 1.43 board values that separate the model alone from Avocado over the 43 experiments. The over-shoot follows library depth (Spearman +0.51, p < 0.001) and not assay rarity (joint rank regression: depth +0.51, SE 0.12; number of training cell types with the assay -0.06, SE 0.13).

## 4. Where the gap sits (the PI's question)

Spearman correlations of "Avocado better than the model alone" with each covariate, 43 experiments, 95% bootstrap interval (`covariates.tsv`):

| Covariate (training data only) | Gap in combined rank | Gap in correlation | Gap in rank correlation | Gap in log squared error |
|---|---|---|---|---|
| (a) Training cell types that hold the target assay | -0.50 [-0.68, -0.28] | **-0.68 [-0.81, -0.46]** | -0.29 [-0.55, 0.00] | -0.63 [-0.76, -0.43] |
| (b) Training assays in the validation cell type | +0.52 [0.22, 0.73] | +0.49 [0.20, 0.71] | +0.33 [0.03, 0.60] | +0.55 [0.30, 0.73] |
| (c) Similarity to the nearest training cell types | +0.22 [-0.11, 0.47] | +0.22 [-0.10, 0.54] | +0.21 [-0.12, 0.52] | +0.19 [-0.14, 0.50] |
| (e) Depth of the target library | +0.05 [-0.27, 0.36] | -0.09 [-0.36, 0.18] | +0.12 [-0.21, 0.42] | +0.05 [-0.28, 0.34] |
| (e) Read length of the target library | -0.30 [-0.55, 0.00] | -0.32 [-0.54, -0.09] | -0.19 | -0.42 [-0.71, -0.07] |

Similarity (c) is the mean, over the 5 training cell types that the ridge fits on, of the correlation of log counts on chr21 over shared training assays (`inputs/ridge_fit_rows.tsv`).

By availability (`group.tsv`), Avocado better by, mean (SE):

| Set | n | Combined rank | Correlation | Rank correlation |
|---|---|---|---|---|
| Assay in 1 to 3 training cell types | 4 | 3.30 (1.85) | +0.046 (0.013) | +0.092 (0.046) |
| Assay in 4 to 10 | 17 | 1.85 (0.78) | +0.032 (0.019) | +0.091 (0.033) |
| Assay in 11 to 25 | 18 | -0.49 (0.74) | -0.042 (0.013) | +0.040 (0.024) |
| Assay in more than 25 | 4 | -2.65 (0.64) | -0.069 (0.019) | -0.026 (0.039) |
| Cell type with 4 or fewer training assays | 6 | -3.37 (0.69) | -0.054 (0.010) | -0.039 (0.029) |
| Cell type with more than 12 | 21 | 2.21 (0.71) | +0.026 (0.018) | +0.094 (0.026) |
| Similarity, low third | 15 | 0.28 (0.96) | -0.017 (0.017) | +0.042 (0.023) |
| Similarity, high third | 14 | 2.02 (0.89) | +0.016 (0.023) | +0.111 (0.035) |

Readings.

1. **The gap does not sit where cross-cell information about the target assay is rich. It sits where it is poor.** The more training cell types hold the target assay, the more the model leads. If Avocado's edge were cross-cell information about the assay, the sign would be the opposite.
2. **The gap grows with the number of assays in the validation cell type.** This is same-cell information, and it is also what lets Avocado fit a good cell-type vector. The two covariates (a) and (b) are confounded (Spearman -0.61). A joint rank regression gives the correlation gap to assay rarity (-0.62, SE 0.16) and not to the number of assays in the cell (+0.07, SE 0.17). For the combined rank the two are not separable (-0.28, SE 0.16, and +0.33, SE 0.20).
3. **Similarity to the nearest training cell types has no resolved relation with the gap** (+0.22, interval includes 0).
4. **Depth of the target has no relation with the standing against Avocado**, although it drives the height over-shoot. Only two experiments are not single-end, so run type cannot be tested as a covariate.

## 5. Does the ridge close the gap where Avocado leads, and is Avocado's edge the plain average?

| Question | Result (`covariates.tsv`, `tests.tsv`) |
|---|---|
| Per-experiment relation of "Avocado minus model" with "blend minus model", combined rank | Spearman +0.52 [0.23, 0.72] |
| Same, correlation | +0.51 [0.23, 0.71] |
| Same, rank correlation (ridge alone) | +0.38 [0.09, 0.65] |
| On the 19 experiments where Avocado leads on correlation: Avocado lead, blend gain, rest | +0.061 (0.010), +0.055 (0.015), +0.006 (0.012) |
| On the 21 rare-assay experiments: Avocado lead, blend gain, rest | +0.035 (0.015), +0.053 (0.013), -0.019 (0.014) |
| On the 22 common-assay experiments: the same | -0.047 (0.011), +0.004 (0.013), -0.051 (0.015) |
| All 43: Avocado against the blend, correlation | -0.036 (0.010), p 0.001 (the blend is better) |
| All 43: Avocado against the blend, rank correlation | +0.028 (0.018), p 0.09 |
| All 43: Avocado against the blend, height part | Avocado better in 29 of 43, p 0.03 |
| All 43: Avocado against the blend, combined rank | 3.29 against 3.20, difference 0.09 (0.39) |

The ridge gains where Avocado leads, and on correlation it closes the lead in full. An earlier result (`../../xcell_attn/RIDGE_SPLIT.md`) showed that this gain comes from the same-cell assays fitted together with the cross-cell mean, and that the nearest cell types add 0.002. Both inputs are already inputs of the model.

The plain average does not explain Avocado's edge on correlation. The Average entry has a lower correlation than the model alone in 36 of 43 experiments (-0.072, SE 0.014). Avocado beats the Average by +0.065 (SE 0.022) and by +0.170 (SE 0.029) on the 19 experiments where it leads the model. The per-experiment gap of Avocado to the model is negatively related to the gap of the Average to the model (Spearman -0.35, p 0.02).

The plain average does track Avocado's edge on rank correlation: the two gaps are related at Spearman +0.60 [0.34, 0.78]. Where a mean of official signal tracks orders the low-signal bins better than our rendering does, Avocado does too. Both are built from official signal tracks. This points at the background of the rendered track and not at cell-type information.

## 6. Competing explanations

| Explanation | Verdict | Evidence |
|---|---|---|
| Track height and rendering | **Ruled in. It carries the net board gap.** | Section 3: the whole mean squared-error gap is the height part; five experiments, all 2.3 to 4.6 times too tall, hold 94% of the net board gap. The over-shoot follows depth (+0.51). The model's best slope ranges from 0.11 to 3.0, so one shrinkage factor per mark group cannot fit. One of the five has run type "mixed" and is rendered as single-end. |
| Low-signal background | **Ruled in for rank correlation; size on the board is small.** | Avocado leads on rank correlation by 0.059 (0.018). After shrinkage the model alone is too high in the bottom 90% of bins by truth (+62% of the true mean there, SE 8%, 41 of 43) and too low in the top 1% (-50%, SE 8%). The earlier what-if in `../../room_diag/ROOM.md` puts matching Avocado on rank correlation at 0.006 to 0.013 of board mean. I could not test the link to the integer step of the conversion. |
| Calibration of the shrinkage | **Ruled in as part of height.** | The factor in use is below the best slope in 26 of 43 experiments (too short) and above it in 17 (too tall); mean factor minus best slope -0.57 (SE 0.15). Too short costs little (the error stays below 1); too tall costs a lot. |
| Smoothness and resolution | **Not determined against Avocado.** | The rendered track is smoother than the truth (autocorrelation at 100 bp +0.22 above the truth, SE 0.03, 42 of 43), and its correlation rises by 0.127 (SE 0.009) when both tracks are pooled to 1 kb. No Avocado validation track exists on Fir, so I cannot say if Avocado is sharper. |
| Cross-cell-type information | **Ruled out for the net gap; a structured part exists on rare assays and the ridge closes it.** | Sections 4 and 5. |

## 7. By mark group (Avocado better than the model alone, mean with SE)

| Mark group | n | Board value | Correlation | Shape part | Height part, median gap | Rank correlation | Of the 5 height failures |
|---|---|---|---|---|---|---|---|
| Sharp active | 12 | -0.004 (0.065) | -0.023 (0.016) | -0.035 (0.024) | -0.006 | +0.051 (0.047) | 3 |
| Other acetylation marks and H2A.Z | 11 | **+0.116 (0.036)** | **+0.055 (0.022)** | +0.075 (0.033) | +0.040 | +0.060 (0.024) | 0 |
| Broad active | 13 | +0.087 (0.073) | -0.030 (0.023) | -0.049 (0.026) | +0.055 | **+0.096 (0.027)** | 2 |
| Repressive | 6 | -0.110 (0.090) | -0.038 (0.009) | -0.021 (0.006) | -0.023 | +0.023 (0.035) | 0 |
| Accessibility | 1 | -0.284 | -0.013 | -0.017 | -0.317 | -0.136 | 0 |

The acetylation group is the one group where Avocado leads on shape. All its assays are rare, and all its experiments are in cell types with many assays. The ridge gains +0.058 (SE 0.016) in correlation there, which equals Avocado's lead. On broad active marks Avocado's lead is height (2 of the 5 failures) and rank correlation, not correlation.

## 8. The processing question

**Where single-end against paired-end processing enters the ridge and the blend.**

1. `tools/t406/xcell_regress.py:149-165` (`Store.counts`). Every feature and every fit target is the observed count track of a training library times 10 million over its `depth_reads`. That is the only normalization. The counts are after each library's own deduplication, at its own fragment length and run type. No run type, no deduplication term and no fragment length enters.
2. `xcell_regress.py:287-302` (`features`) and `:401` (the fit target). The regression is fitted on log(1 + count) of the fit cell types and applied to log(1 + count) of the target cell type's own training tracks. If the target cell type's tracks were processed differently from the fit cell types' tracks, the fitted coefficients meet inputs from another distribution.
3. `xcell_regress.py:417-420`. The prediction is the mean over the fit cell types in log space, back-transformed with no correction, so it is biased low (stated in the file header, lines 20-22).
4. `tools/t434/fusion.py:237-249` (`ridge_core`). The predicted count is turned into a core value as count x genome length / (10 million x d), with d the target's fragment length. This treats a deduplicated count at the fit libraries' fragment lengths as a processing-free density. The fit libraries' deduplication and fragment lengths stay inside the value.
5. `fusion.py:227-234` (`blend_v`). The model core and the ridge core are mixed in log space. Then `tools/t434/recipe.py:288-299` applies single-end deduplication to the blend only if the target is single-end. For a single-end target the ridge part is deduplicated twice; for a paired-end target once. The measured effect of deduplication is small: the kept share in the top 1% of bins is 0.95 on average (SE 0.01), so this step is not the main cause of a height loss.

**Why the paired-end H3K9ac experiment in KMS-11 lost correlation and height.** Three facts, measured on all 43 experiments (`decomp.tsv`):

- **Height: the ridge lowers the track in general, and this experiment was the one that did not need it.** The ridge lowers the rendered height in 29 of 43 experiments (mean log ratio -0.25, SE 0.09). The model alone is too tall in 23 of the 42 other experiments (median best slope 0.77), so a lower track helps or is absorbed by the shrinkage there. On the paired-end experiment the model alone had the right height (best slope 1.02), and the ridge cut it by a factor of 2.9 (height ratio 0.75 to 0.26). That cut is the fourth largest of 43 and 1.4 SD from the single-end mean, so the size of the cut is not special to paired-end. The harm is.
- **Correlation: the loss is unusual, and it is shared by the other KMS-11 experiment.** The ridge changed the correlation by -0.19 on H3K9ac in KMS-11 (2.9 SD below the single-end mean of +0.023; second worst of 43) and by -0.11 on H3K4me2 in KMS-11 (third worst). Both are in the same cell type.
- **KMS-11's own training tracks are mostly not single-end.** Six of its 8 training input tracks are paired-end or mixed (`measurements.tsv`; only one other cell type, NCI-H929, has this). The 5 cell types the ridge was fitted on are single-end. So the regression was fitted on single-end inputs and applied to paired-end and mixed inputs (entry point 2). The model does not have this problem by construction, because it reads each input track with its own depth, read length and run type as covariates.

I could not separate the processing of KMS-11's inputs from the cell type itself. KMS-11 also has the lowest similarity to its fit cell types of all 43 targets (0.373; range 0.373 to 0.591), and the similarity is computed from the same count tracks, so it may be low for the same processing reason. The worst correlation loss of all (-0.26, H3K4me1 in CD4-positive memory T cell) is on a single-end target, so a large ridge loss does not need a processing mismatch.

**Left-out paired-end training libraries of the fold model.** Of the 47 left-out libraries, 2 are paired-end (H3K4me1 in NCI-H929, DNase-seq in urinary bladder) and 1 is mixed (H3F3A in NCI-H929). No ridge prediction exists for them: the ridge code refuses a training row as a target. Model-alone grids exist (pilot chromosomes, one seed, branch `origin/exp/t434-lead-shrink-train`). Their best slopes are 0.13 (paired-end H3K4me1), 2.49 (paired-end DNase-seq) and 0.02 (mixed, correlation 0.004). The 38 single-end left-out libraries with a known run type have a median best slope of 0.97 with a log SD of 1.38. Two paired-end libraries inside that spread decide nothing.

## 9. Verification by a second route

1. The Fir job recomputed, from the cores and the official tracks, the correlation and the squared error over variance of each experiment at four model shares. Against the stored boards (`check.tsv`, 172 rows): the largest difference in correlation is 0.002, the largest relative difference in squared error over variance is 2e-7, and the error on the top 1% of bins agrees within 2%.
2. The headline gaps were computed twice: from board files alone (`tests.tsv`) and from the job's own variance and moments (`decomp_tests.tsv`). They agree to four decimals (squared error over variance 0.2745, shape -0.0086, height 0.2831).
3. The rank-based table of the earlier report (`../../room_diag/ROOM.md`, section 2.1; another agent's script, 45 experiments, ranks among 11 entries) says the same: the model alone ranks better than Avocado on correlation (2.75 against 3.63) and worse on rank correlation (4.14 against 2.50) and on every squared-error measure.

## 10. What this means, as a proposal

1. **Do not expect a cell-type representation to close the gap to Avocado.** The net gap is height in a few deep libraries. The structured gap is on rare assays, where the scarce thing is the assay and not the cell type. On the PI's scale, the evidence gives no reason to move past level 2 (an agnostic model plus a separate cross-cell step) for accuracy on this board; level 1 (richer cross-cell inputs) has a measured ceiling of about +0.006 (SE 0.012) in correlation beyond the ridge on the experiments where Avocado leads.
2. **Height first.** A rendering that does not over-shoot on deep libraries would remove most of the net gap of the model alone. The test is direct: best slope against depth on left-out training libraries. A run type of "mixed" must not be rendered as single-end.
3. **Make the model do what the ridge does on rare assays.** The ridge's gain is a per-target fit of inputs the model has. Candidates are training-side (sampling of rare assays, the mask that almost never shows the board's "one hidden, all others visible" case); other agents hold these leads.
4. **If the ridge stays, move it to core values.** Fit and apply it on processing-free densities (each training count divided by its own depth, fragment length and kept share), so that a paired-end input or target is not read through single-end coefficients. Until then, the blend is a risk on any target whose own cell type was sequenced paired-end, which is the case of the blind set.
5. The model's own cross-cell mean input is also a mean of observed rates (`dataset.py:1441-1447`). The model can correct for it through its covariates, and its paired-end validation result (rank 1 on H3K9ac in KMS-11) says it does. I did not test this input in isolation.

## 11. Ranked next steps

| # | Step | Cost | Decides |
|---|---|---|---|
| 1 | Fit the ridge for the 3 left-out paired-end or mixed training libraries of the fold model and for about 6 single-end left-out libraries of the same assays; compare the ridge's change in correlation and height by run type. Needs the fold tables and the training-side truth of the shrinkage lead. | about 18 CPU-h | Whether the ridge fails on paired-end targets or inputs in general, or only in KMS-11. |
| 2 | Best slope of the model alone against depth on the 47 left-out training libraries, three pilot chromosomes, existing grids plus 2 more seeds of prediction. | about 10 CPU-h, no training | Whether a depth term in the rendering removes the five height failures. |
| 3 | A ridge in core space (proposal 4), validation board at model share 0.25, with the paired-end experiment as the test. | about 30 CPU-h | Whether the blend's risk on paired-end targets goes away. |
| 4 | Rebuild Avocado's validation tracks (the published scores exist, the tracks do not), or obtain them from the organizers. | GPU days, or a request | Smoothness, background and offset of Avocado, which this report could not measure. |

## 12. What I could not determine

1. **Avocado's own slope, offset, background and smoothness.** Fir holds Avocado's blind tracks only, and the rules forbid them. Avocado's height part is known only as a total, from its published correlation and squared error. Its error is a mean over 10 chromosome resamples, so its split is approximate; for our entry the same approximation changes nothing beyond the fourth decimal.
2. **Rare assay against rich cell type.** The two are confounded on this board. The correlation gap goes with assay rarity in a joint regression; the rank gap is not separable.
3. **Whether the ridge's failure on KMS-11 is a processing effect.** One cell type, two experiments. The fold test (next step 1) was not run because it would have passed the compute cap.
4. **Whether the background over-prediction lowers the rank correlation.** I measured both and found no per-experiment relation between them (Spearman +0.12, p 0.45). No rendering was changed.
5. **Similarity to all training cell types.** The similarity is to the 5 fit cell types only, on chr21 only.
6. **Seed noise.** All numbers are the three-seed mean. The spread over experiments is the SE given; no seed-to-seed SE exists for the genome-wide board.
7. The two DNase-seq experiments that the entry fills with the plain average are outside every number here.

## 13. Follow-up: why deep libraries are too tall, and a fix from recorded metadata

Terms for this section. The **tag cap** is the largest number of reads that the 2019 pipeline kept when it made a signal track. The **left-out training libraries** are the 47 training libraries that the fold model never fitted. **Observed counts** are the library's own read counts per bin, taken in place of the model's prediction; they test the rendering formulas with no model in them. **Height** in this section is the standard deviation of the rendered track over that of the official track, before shrinkage. All numbers are on three pilot chromosomes (chr1, chr8, chr21); the fold model has one seed.

### 13.1 Answer

1. **The over-shoot on deep libraries is a defect of one rendering input: the depth.** The official tracks were made from at most 30 million reads for ChIP-seq. Our validation rendering used the full recorded depth (`tools/t434/recipe.py:192-201`, no cap), while the blind rendering has a cap (`:189`).
2. **The predicted core value errs in the opposite direction.** In the 1% of bins with the highest official signal, the model predicts 0.52 times the observed count on validation and 0.45 times on the left-out training libraries. The recorded-depth error hid this on deep libraries.
3. **The fix, a 30 million tag cap, removes four of the five failures and does not move the projected board alone.** With the cap and no shrinkage, the projected board value of the model alone goes from 0.296 to 0.264, against 0.265 to 0.274 for Avocado. The choice between shrinkage rules is not settled by the training libraries (13.5).
4. **The "mixed" run type is not the cause of any failure.** Rendering each replicate at its own run type changes the height by 3% on the left-out mixed training library and makes the mixed validation experiment worse.

### 13.2 The cap, read off training tracks

The background level and the step spacing of an official track give its depth and fragment length (`tools/t406/blindtruth.py`; chr21 and chr22). Source: `ladder_fits.tsv`, `cap_evidence.tsv`.

| Official tracks | Read | Recorded depth above the cap | Track at the cap (within 0.5%) | Track below the cap | Track above the cap | Deepest track |
|---|---|---|---|---|---|---|
| Training, ChIP-seq (cap 30 M) | 75 of 85 | 57 | 42 | 12 | 3 | 60.0 M |
| Training, DNase-seq and ATAC-seq (cap 50 M) | 16 of 16 | 14 | 8 | 2 | 4 | 100.0 M |
| Validation, ChIP-seq (not used to set the cap) | 35 of 42 | 24 | 17 | 7 | 0 | 30.0 M |

For the training ChIP-seq libraries recorded above 30 M, the median track depth is 0.47 times the recorded depth. Libraries recorded below the cap have a median track depth of 0.94 times the recorded depth. The 50 M value for DNase-seq is less firm (8 of 14 at the cap, 4 above). The blind set's 60 M ChIP-seq cap is a different constant; 3 training tracks sit above 30 M, the deepest at 60 M.

### 13.3 Evidence per rendering term

Mean log height with SE; a value of 0 is the right height. Source: `terms_summary.tsv`, `regress.tsv`.

| Term | Test | Validation (43) | Left-out training (47) | Verdict |
|---|---|---|---|---|
| Depth (tag cap) | Observed counts at recorded processing | +0.41 (0.07), too tall in 38 | +0.23 (0.07), too tall in 38 | Defect. |
| | Observed counts at the capped depth | +0.06 (0.06) | -0.03 (0.07) | The cap removes it. |
| | Slope of log height on log depth, model | +0.73 (0.18) recorded, +0.19 (0.17) capped | +0.55 (0.28) recorded, +0.09 (0.26) capped | The depth trend goes away. |
| Single-end deduplication kept share | Model with and without it | -0.13 (0.02), lower in 43 of 43 | -0.10 (0.02) | Not the cause; it lowers the track. |
| Control and background | Recorded control against genome background alone | -0.45 (0.03), lower in 43 of 43 | -0.57 (0.03) | Not the cause; it lowers the track. |
| P-value conversion | Observed counts at the capped depth, all formulas together | within 6% | within 3% | No evidence of a defect. Not tested as a separate arm. |
| Predicted core value | Model over observed count, top 1% of bins (log) | -0.66 (0.07), lower in 39 | -0.81 (0.08), lower in 45 | Defect, opposite sign: peaks are too low. Mean count over all bins is right (0.00, SE 0.01). |
| Fragment length | Slope of log height per 100 bp, model | +0.27 (0.23) | +0.49 (0.37) | Not significant. |
| Run type (not single-end) | Coefficient on log height, model | +0.67 (0.54), 2 libraries | -0.46 (0.64), 3 libraries | Not significant; too few libraries. |

With the model at recorded processing, 7 validation renderings are more than twice too tall and 17 are less than half the right height. At the capped depth the counts are 3 and 23.

### 13.4 The five failing validation experiments

Squared error over variance of the model alone with the frozen shrinkage. Source: `fix_validation.tsv`.

| Experiment | Recorded depth | Height, recorded | Height, capped | Error, recorded | Error, capped | Note |
|---|---|---|---|---|---|---|
| H3K79me2 in NCI-H929 | 151.4 M | 3.98 | 0.90 | 2.95 | 0.57 | Fixed. |
| H3K4me2 in trophoblast cell | 88.4 M | 2.77 | 1.00 | 1.82 | 0.43 | Fixed. |
| H4K20me1 in OCI-LY7 | 68.2 M | 2.94 | 1.40 | 2.81 | 1.11 | Mostly fixed. |
| H3K4me2 in KMS-11 (mixed) | 59.8 M | 4.55 | 2.36 | 7.64 | 1.81 | Half fixed. Observed counts at the capped depth are also 3.2 times too tall. |
| H3K4me2 in H9 | 26.4 M | 2.35 | 2.35 | 1.33 | 1.33 | Below the cap. The official track reads as 18.8 M tags at a 130 bp fragment length; the record says 26.4 M and 252 bp. |

Two residues are not explained. In KMS-11, the formulas applied to observed counts stay 2.3 times (paired-end H3K9ac) and 3.2 times (mixed H3K4me2) too tall at the capped depth; the 3 non-single-end left-out training libraries do not show this (coefficient -0.05, SE 0.28). For H3K4me2 in H9 the recorded metadata disagree with the track. A fix for either would need a per-track reading of the scored track, which the rules forbid.

### 13.5 The fix, tested on training libraries first

**Proposed rendering: tags = min(recorded depth, 30 M) for ChIP-seq and min(recorded depth, 50 M) for DNase-seq and ATAC-seq.** It uses the recorded depth of the target and one pipeline constant read from training tracks. Three height rules were compared: the frozen shrinkage; no shrinkage; a slope per mark group, the median best slope over the left-out training libraries (leave-one-out on those libraries). Gain is the frozen rendering's squared error over variance minus the new one; positive is better. Source: `fix_rules.tsv`.

| Libraries | Depth | Height rule | Mean error | Gain (SE) | Better / worse |
|---|---|---|---|---|---|
| Left-out training, 47 | recorded | frozen shrinkage | 1.18 | 0 | reference |
| | capped | frozen shrinkage | 0.92 | +0.26 (0.12) | 14 / 12 |
| | capped | no shrinkage | 1.08 | +0.10 (0.09) | 33 / 14 (p 0.05) |
| | capped | slope from training libraries | 1.10 | +0.08 (0.08) | 29 / 18 |
| | recorded | no shrinkage | 1.77 | -0.59 (0.25) | 25 / 22 |
| Validation, 43 | capped | frozen shrinkage | 0.85 | +0.26 (0.15) | 10 / 17 |
| | capped | no shrinkage | 1.00 | +0.11 (0.13) | 29 / 14 (p 0.03) |
| | capped | slope from training libraries | 1.00 | +0.10 (0.14) | 29 / 14 (p 0.01) |
| Validation, five failures | capped | frozen shrinkage | 1.05 (from 3.31) | +2.26 (0.97) | 4 / 0 |
| | capped | no shrinkage | 2.00 | +1.31 (0.93) | 4 / 1 |
| Validation, other 38 | capped | frozen shrinkage | 0.82 (from 0.81) | -0.007 (0.018) | 6 / 17 |
| | capped | no shrinkage | 0.86 | -0.050 (0.064) | 25 / 13 |

The training libraries pick the capped depth under every rule. They do not pick one height rule: the frozen shrinkage has the lowest mean error, and no shrinkage improves the most libraries. The board ranks per experiment, so the count of improved experiments is the closer guide. The validation rows repeat the training pattern; no rule was chosen on them.

**Projected board** (model alone, 45 experiments, ranks among the 10 published entries plus ours). Source: `fix_rules_board.tsv`. The projection scales each stored genome-wide squared-error measure of our entry by its pilot-chromosome ratio, shifts the correlation by its pilot change, and leaves the rank correlation unchanged. It is not a run of the frozen scorer.

| Depth | Height rule | Ours | Avocado | Gap to Avocado | Change on the five | Change on the other 38 (SE) |
|---|---|---|---|---|---|---|
| recorded | frozen shrinkage (stored board) | 0.296 | 0.265 | +0.031 | 0 | 0 |
| capped | frozen shrinkage | 0.296 | 0.261 | +0.035 | -0.187 | +0.025 (0.018) |
| capped | slope from training libraries | 0.274 | 0.271 | +0.003 | -0.143 | -0.007 (0.013) |
| capped | no shrinkage | 0.264 | 0.274 | -0.010 | -0.135 | -0.020 (0.012) |
| recorded | no shrinkage | 0.288 | 0.268 | +0.021 | +0.033 | -0.013 (0.020) |

Lower is better. With the cap and the frozen shrinkage, the five failures gain and the other 38 lose the same total, because the cap makes tracks that were already too short shorter. The board noise is about 0.005, so the projected gap of -0.010 is two noise units and needs the frozen scorer to confirm it.

### 13.6 The "mixed" run type

1. **Recorded metadata** (`measurements.tsv` of the challenge tables). A mixed library is a pool of one paired-end and one single-end replicate. H3K4me2 in KMS-11 (validation): 27.0 M paired-end tags at 220 bp plus 32.8 M single-end tags at 185 bp, pooled 59.8 M. H3F3A in NCI-H929 (left-out training): 35.9 M single-end tags at 215 bp plus 51.2 M paired-end tags at 175 bp, pooled 87.0 M. The fragment count of the pool is recorded by two different conventions in the two rows.
2. **Our code.** "mixed" is not in the paired-end set (`tools/t434/recipe.py:113`, `tools/minicandi/covariates.py:78`). The rendering treats the pool as single-end and applies the deduplication kept share at the pooled depth (`recipe.py:193-201`, `:294`). The model reads its paired-end covariate as 0 (`covariates.py:125`).
3. **The right rendering in principle** renders each replicate at its own run type (kept share on the single-end replicate only) and sums the expected counts.
4. **Test.** One mixed library exists among the left-out training libraries.

| Library | Rendering | Height | Correlation | Error |
|---|---|---|---|---|
| H3F3A in NCI-H929 (training), observed counts | recorded depth | 2.61 | 0.57 | 1.56 |
| | capped depth | 1.04 | 0.62 | 0.62 |
| H3F3A in NCI-H929, model | as single-end, recorded depth (frozen) | 0.17 | 0.00 | 1.11 |
| | per replicate, recorded depth | 0.17 | 0.01 | 1.11 |
| | per replicate, capped depth | 0.19 | 0.07 | 1.02 |
| H3K4me2 in KMS-11 (validation), model | as single-end, recorded depth (frozen) | 4.55 | 0.59 | 7.64 |
| | per replicate, recorded depth | 5.59 | 0.58 | 12.16 |
| | as single-end, capped depth | 2.36 | 0.59 | 1.81 |
| | per replicate, capped depth | 2.88 | 0.58 | 2.78 |

The per-replicate rendering is not better on either library. The cap is the correction that matters for a mixed library, as for any deep library. The model's prediction for H3F3A in NCI-H929 has no correlation with the official track under the recorded control and 0.31 with the genome background alone; H3F3A is an assay with few training libraries, and this one library cannot test the run type. **Recommendation: leave the mixed handling as it is.**

### 13.7 Verification by a second route

Source: `followup_check.tsv`. (1) The new job's rendering of the 47 left-out training libraries at recorded processing matches the shrinkage lead's stored grids: largest correlation difference 0.000005, largest height difference 0.02%. (2) The pilot-chromosome values of the 43 validation experiments agree with the genome-wide job of section 9: rank correlation 0.995 for correlation and 0.997 for height, median height ratio 1.000. (3) The cap was read from the tracks by one method and confirmed by a second: the formulas on observed counts reach the right height only at the capped depth.

### 13.8 Not determined

1. The frozen scorer was not run on the capped rendering (about 29 CPU-h, above the remaining cap). The board numbers of 13.5 are a projection.
2. The rank correlation under the cap was not recomputed.
3. The residue in KMS-11 and the metadata of H3K4me2 in H9 (13.4).
4. The fold model has one seed. The 47 libraries hold 2 paired-end and 1 mixed library.
5. The cap value was set after I had seen partial readings that included validation tracks. The training tracks alone give the same value (13.2).
6. The effect of the cap on the ridge blend. The ridge lowers every track, so a blend on a capped rendering will be shorter still.

### 13.9 Next steps

| # | Step | Cost | Decides |
|---|---|---|---|
| 1 | Run the frozen scorer on the model alone with the cap, under the frozen shrinkage and under no shrinkage, 43 experiments. | about 60 CPU-h | Whether the projected board change holds. |
| 2 | Re-fit the shrinkage on the left-out training libraries at the capped depth, with a criterion that counts libraries (the shrinkage lead owns this). | laptop, from `terms/*.json` | The height rule. |
| 3 | Raise the predicted peaks: the core value is half the observed count in the top 1% of bins on libraries the model never fitted. | training | The remaining height error after the cap. |
| 4 | Re-score the blend share sweep on the capped rendering. | as step 1 per share | Whether the best model share moves. |

## 14. Confirmation run: the capped rendering on the validation board

The main agent approved this run and raised the compute cap to 190 CPU-h in total. The arms and the criterion were written to `DECISIONS.md` (item 16) before any refit or score.

### 14.1 Height rule, fitted on the 47 left-out training libraries at the capped depth

Two rules per mark group: the recipe's rule (the mean of max(r, 0)) and the least-squares slope (sum(r s) / sum(s^2)). Each library was scored with the factor fitted without it. Source: `height_rule.py`, `height_rule_factors.tsv`, `height_rule.tsv`.

| Mark group | Libraries | Recipe rule, capped depth | Least-squares slope, capped depth | Training-fitted at recorded depth (shrinkage lead) | Frozen, validation-fitted |
|---|---|---|---|---|---|
| Sharp active | 26 | 0.566 | 0.455 | 0.565 | 0.701 |
| Broad active | 11 | 0.389 | 0.361 | 0.385 | 0.560 |
| Repressive | 7 | 0.293 | 0.644 | 0.289 | 0.312 |
| Accessibility | 3 | 0.492 | 3.03 | 0.675 | 0.734 |

The recipe rule depends on the correlation alone, so the cap does not move it (0.566 against 0.565). The accessibility factor rests on 3 libraries here; the shrinkage lead's value of 0.675 rests on 12, and one validation experiment with a model prediction is in this group.

| Rule, capped depth, leave-one-library-out | Mean log error (primary) | Mean error (secondary) |
|---|---|---|
| Recipe rule | -0.121 | 0.902 |
| Least-squares slope | -0.105 | 0.917 |
| Frozen, validation-fitted | -0.116 | 0.923 |
| No shrinkage | -0.055 | 1.077 |

**Both criteria pick the recipe rule.** The paired difference in log error between the two rules is -0.016 (SE 0.008); the slope is better in 17 of 47 libraries. One rule is carried to the board. On these libraries, no shrinkage is the worst of the four under both criteria; this disagrees with the board projection of section 13.5, and the frozen scorer will decide.

### 14.2 Arms submitted

**Genome-wide, frozen scorer, model alone, three-seed mean, no ceiling** (`fir/board.py gw`, the rendering call of `recipe materialize` with one change, the depth):

| Arm | Depth | Shrinkage |
|---|---|---|
| `rec_frozen` | recorded | frozen leave-one-cell-out factors (the baseline on the same code path) |
| `cap_frozen` | min(recorded, 30 M ChIP-seq, 50 M DNase-seq and ATAC-seq) | same |
| `cap_train` | capped | recipe rule refitted on training libraries at the capped depth (14.1) |
| `cap_none` | capped | none |

Check already done: for one experiment (H3K9me3 in a validation cell type), the `rec_frozen` score file of the smoke job equals the stored model-alone score file exactly (largest relative difference 0 over 8 measures and 11 rows).

**Pilot chromosomes, the frozen scorer's measures** (`fir/board.py pilot`), projected to the genome-wide board by the method on record (projection error at most 0.006 in the design lead's check): model, plain blend at model share 0.25, shape-only blend at 0.25 and 0.625, each at recorded and at capped depth with the frozen shrinkage; and the model at capped depth under the three shrinkage rules, to measure the projection error against the genome-wide arms. The two KMS-11 experiments use the ridge refitted without the defective H3K4me3 library. That refit exists on the pilot chromosomes only, which is why the blend arms are pilot arms.

### 14.3 Does the blind entry change?

No. `tools/t434/recipe.py:182-190` gives a blind "recorded" row `tags = min(treatment_reads_reported, cap_tags)` with the 2019 pipeline constants of lines 74-93 (60 M tags for ChIP-seq, 100 M for DNase-seq and ATAC-seq, inferred from the blind truth's read counts). The "corrected" processing uses 30 M and 50 M (line 67). Only the validation branch (lines 191-201) has no cap. The fix is a validation-only correction of the rendering. Two consequences: (1) every validation-fitted quantity (shrinkage, model share, ceiling) was fitted on tracks that were too tall for deep libraries, and those choices carry to the blind entry; (2) the blind cap (60 M) and the training and validation cap (30 M) are different constants, which agrees with the blind-truth report. I did not open blind data.

### 14.4 Jobs and proof-of-finish files

| Job name | Job id | Tasks | CPU-h reserved | Finished when |
|---|---|---|---|---|
| `t434_xcell-diagnosis_board_gw` | 11616246 | 43 (at most 12 at once), 5 CPUs, 24 min | 86.0 | `board/<arm>/scores/validation_C*M*.tsv`: 43 files in each of the 4 arm folders |
| `t434_xcell-diagnosis_board_pilot` | 11616247 | 9, 2 CPUs, 16 min | 4.8 | `pilot/C*M*.tsv`: 43 files |
| `t434_xcell-diagnosis_board_collect` | 11616251 | 1, after the board job | 0.67 | `board/<arm>/SUMMARY.md` and `board_validation.tsv` in each arm folder |

All paths are under Fir `/scratch/mforooz/t434/leads/xcell-diagnosis/`. A task that passed its time limit leaves its finished arms in place; the same command resubmitted under a new job name skips them. After the jobs finish: pull the score files with the two `rsync` lines at the top of `board_analyze.py`, then run `python cruxvault/results/t434/leads/xcell-diagnosis/board_analyze.py`. It writes `board_gw.tsv` (board mean among the 11 entries, rank, gap to the best rival, the five former failures and the other 38 paired with SE, the paired-end H3K9ac experiment), `board_gw_groups.tsv` (by mark group), `board_gw_per_experiment.tsv`, `board_pilot.tsv` and `board_check.tsv` (baseline against the stored board; projection error).

### 14.5 Result: genome-wide board, model alone (frozen scorer, 45 experiments, 11 entries)

Lower is better. Board noise is about 0.005. Changes are paired against the recorded-depth baseline over the 43 experiments with a model prediction. Source: `board_gw.tsv`, `board_gw_groups.tsv`, `board_gw_per_experiment.tsv`, `board/*/scores/`.

| Arm | Board mean | Rank | Best rival | Gap to best rival | Better / worse | Five former failures, change (SE) | Other 38, change (SE) | Paired-end H3K9ac in KMS-11, board value |
|---|---|---|---|---|---|---|---|---|
| Recorded depth, frozen shrinkage (baseline) | 0.2957 | 2 | Avocado 0.2652 | +0.031 | reference | 0 | 0 | 0.083 (rank 1) |
| Capped, frozen shrinkage | 0.2867 | 2 | Avocado 0.2652 | +0.022 | 6 / 11 | -0.202 (0.093) | +0.016 (0.020) | 0.408 |
| Capped, training-refitted shrinkage | 0.2774 | 2 | Avocado 0.2641 | +0.013 | 9 / 16 | -0.323 (0.056) | +0.021 (0.021) | 0.475 |
| Capped, no shrinkage | 0.2622 | 1 | Avocado 0.2750 | -0.013 | 17 / 6 | -0.157 (0.096) | -0.019 (0.014) | 0.083 (rank 1) |

By mark group (board mean of the group):

| Arm | Sharp active (12) | Other acetylation and H2A.Z (11) | Broad active (13) | Repressive (6) | Accessibility (3) |
|---|---|---|---|---|---|
| Recorded depth, frozen shrinkage | 0.208 | 0.245 | 0.383 | 0.336 | 0.375 |
| Capped, frozen shrinkage | 0.226 | 0.258 | 0.337 | 0.308 | 0.375 |
| Capped, training-refitted shrinkage | 0.197 | 0.269 | 0.327 | 0.299 | 0.375 |
| Capped, no shrinkage | 0.197 | 0.220 | 0.310 | 0.312 | 0.372 |

1. **The cap lowers the board mean under every shrinkage rule**, by 0.009 (frozen), 0.018 (training-refitted) and 0.034 (none). The gain is in the five former failures and in broad active and repressive marks.
2. **Only the capped rendering with no shrinkage passes Avocado** (gap -0.013, about 2.5 noise units). No shrinkage was the worst rule on the training libraries under the criterion fixed in advance (14.1), so this choice is not supported by training data.
3. With shrinkage, the cap costs the other 38 experiments about +0.02 (SE 0.02) each, and it moves the paired-end H3K9ac experiment from rank 1 to about rank 5 of 11.
4. Per experiment, the five former failures under the three capped arms (frozen, refitted, none): H3K79me2 in NCI-H929 0.500 to 0.083, 0.092, 0.092; H3K4me2 in trophoblast cell 0.500 to 0.083, 0.150, 0.125; H4K20me1 in OCI-LY7 0.500 to 0.325, 0.083, 0.500; H3K4me2 in KMS-11 0.333 to 0.333, 0.225, 0.333; H3K4me2 in H9 0.500 to 0.500, 0.167, 0.500.

**Checks** (`board_check.tsv`). The baseline on the new code path reproduces the stored model-alone board: largest relative difference 5e-9 over all experiments, measures and resamples. The pilot projection differs from the genome-wide board mean by -0.002 (frozen), -0.001 (refitted) and +0.0004 (none). My earlier moment-based projection (section 13.5) was wrong for the frozen shrinkage (0.296 against 0.287 measured) and right for no shrinkage (0.264 against 0.262).

### 14.6 Result: blend arms (pilot chromosomes, projected; projection error at most 0.002 on the model arms)

The two KMS-11 experiments use the refitted ridge. Frozen shrinkage in every arm. Source: `board_gw.tsv`, `board_pilot.tsv`.

| Arm | Recorded depth | Capped depth | Change on the five (SE), capped | Change on the other 38 (SE), capped | Paired-end H3K9ac, recorded then capped |
|---|---|---|---|---|---|
| Model alone | 0.2957 | 0.2848 | -0.213 (0.092) | +0.015 (0.021) | 0.083, 0.408 |
| Plain blend, model share 0.25 | 0.2531 | 0.2513 | -0.327 (0.035) | -0.010 (0.028) | 0.417, 0.467 |
| Shape-only blend, share 0.25 | 0.2759 | 0.2600 | -0.258 (0.080) | -0.008 (0.025) | 0.083, 0.375 |
| Shape-only blend, share 0.625 | 0.2839 | 0.2657 | -0.240 (0.088) | -0.004 (0.023) | 0.083, 0.358 |

1. The cap helps the shape-only blend by 0.016 to 0.018, because that blend keeps the model's heights. It helps the plain blend by 0.002, because the ridge had already lowered the tall tracks.
2. At the capped depth the plain blend at share 0.25 (0.251) stays ahead of the shape-only blend (0.260). Both pass the best rival (0.267 to 0.271 in these fields).
3. The blend-fix lead reports a mean-matched blend at 0.233 (recorded) and 0.241 (capped) by projection; that arm is its work and is not scored here.
4. No blend arm was run without shrinkage. Given result 2 of 14.5, that arm is the open one.

### 14.7 The paired-end experiment and the pipeline's cap by run type

Depth of official training tracks whose library is not single-end (`ladder_not_single_end.tsv`; training tracks only):

| Library type | Readable training tracks | Track depth |
|---|---|---|
| Paired-end ChIP-seq | 3 (H2AFZ and H3K36me3 in NCI-H929, H3K27ac in a third cell type; recorded 97 to 106 M tags) | 60.0 M tags each |
| Mixed ChIP-seq (one paired-end and one single-end replicate) | 6 (recorded 61 to 87 M tags) | 30.0 M tags in 5, 29.1 M in 1 |
| Paired-end ATAC-seq | 4 | 100.0 M, 86.8 M, 57.8 M, 30.5 M (the last two are below their recorded depth) |
| Paired-end DNase-seq | 2 | 50.0 M and 64.7 M |

1. **The pipeline kept 30 M reads for a single-end or mixed library and 30 M read pairs (60 M tags) for a paired-end library.** This is one rule, and it is the blind set's constant: the blind truth sits at 60 M tags because the blind libraries are paired-end (`cruxvault/results/t406/blindtruth/REPORT.md`, line 7).
2. **The official track of the paired-end H3K9ac experiment reads as 30.0 M tags at a 220 bp fragment length.** That is the mixed-library depth, the same as the six mixed training tracks of KMS-11 and NCI-H929. Our table records this target as replicate 1 alone, paired-end, 48.8 M tags. The track was probably made from the pool of both replicates as a mixed library. The record and the track disagree, and the record is the only allowed input.
3. Under the run-type rule (30 M for single-end and mixed, 60 M for paired-end ChIP-seq), this experiment is recorded as paired-end with 48.8 M tags, below 60 M, so its rendering does not change. No other validation experiment is recorded as paired-end. The board means with this one experiment at its recorded depth are exact for our entry (per-experiment values): frozen shrinkage 0.2794, training-refitted 0.2687, none 0.2622; plain blend 0.2502, shape-only 0.2535 (share 0.25) and 0.2596 (share 0.625).
4. The experiment's uncapped height was right for a wrong reason. The model's peaks are too low (section 13.3), and the depth of 48.8 M in place of 30 M made up the difference. With no shrinkage, the capped rendering keeps rank 1 (height 0.49 against 0.55 at recorded depth with shrinkage).

### 14.8 Recommendation

1. **Cap the validation rendering, by run type: 30 M tags for single-end and mixed ChIP-seq, 60 M tags for paired-end ChIP-seq; 50 M for single-end DNase-seq.** Reasons: 42 of 57 deep single-end training tracks sit at 30.0 M; 3 of 3 readable paired-end training tracks sit at 60.0 M; the rule equals the constant already in the blind rendering; the genome-wide board improves under every shrinkage rule. The loss on the paired-end H3K9ac experiment does not occur under the run-type rule. The accessibility constants touch no validation experiment that has a model prediction above the cap, so they are untested here.
2. **Shrinkage: the training-refitted factors are the choice that the rules support** (sharp active 0.566, broad active 0.389, repressive 0.293; for accessibility the shrinkage lead's 0.675 from 12 libraries is better founded than my 0.492 from 3). Board: 0.2774 with the uniform cap, 0.2687 with the run-type cap, rank 2, within about one noise unit of Avocado. **No shrinkage scores best on validation (0.2622, rank 1), and I do not recommend adopting it on that evidence alone**, because it was chosen by no training criterion. This is a decision for the main agent and the PI: the training criterion (squared error of one fold model with one seed) and the board (ranks among rivals) disagree about shrinkage once the depth is right.
3. **For the blind entry.** (a) The blind rendering itself does not change; it already has the paired-end cap. (b) The validation state that resembles the blind set is the capped one. Every validation-fitted choice should be refitted on the capped rendering before registration: the model share (the plain blend's lead over the model alone shrinks from 0.043 to 0.034 under the cap, and the shape-only blend closes to 0.009 of it) and the shrinkage. (c) The frozen shrinkage factors came from correlations, so the cap does not move them; the risk is their use. On correctly capped tracks the model's peaks are about half the observed height, and shrinkage lowers them further. The capped validation board says shrinkage costs 0.015 to 0.025; the same is likely on the blind set, where no depth error compensates. (d) The lasting fix is in the model: raise the predicted peaks (section 13.9, step 3). Then shrinkage and blend can be judged without a height error in either direction.

## Compute and jobs

| Job name | Job id | Tasks | CPU-h reserved | State |
|---|---|---|---|---|
| `t434_xcell-diagnosis_smoke` | 11602354 | 1 (chr21) | 0.33 | completed |
| `t434_xcell-diagnosis_decomp` | 11602750 | 43 (genome-wide) | 17.2 | completed, 43 of 43 result files |
| `t434_xcell-diagnosis_ladder` | 11610658 | 8 (144 official tracks) | 6.67 | completed, 144 of 144 result files |
| `t434_xcell-diagnosis_terms_smoke` | 11610889 | 2 | 0.53 | completed |
| `t434_xcell-diagnosis_terms` | 11612720 | 15 | 0 | cancelled by me before it started (its input files were missing) |
| `t434_xcell-diagnosis_terms2` | 11612769 | 15 (90 libraries) | 3.0 | completed, 90 of 90 result files |
| `t434_xcell-diagnosis_board_smoke` | 11614842 | 1 | 1.0 | completed; baseline equals the stored score file |
| `t434_xcell-diagnosis_pilot_smoke` | 11614848 | 1 | 0.4 | completed (a timing test) |
| `t434_xcell-diagnosis_board_gw` | 11616246 | 43 | 86.0 | completed, 43 of 43 tasks, 4 arms of 43 score files |
| `t434_xcell-diagnosis_board_pilot` | 11616247 | 9 | 4.8 | completed, 43 of 43 files |
| `t434_xcell-diagnosis_board_collect` | 11616251 | 1 | 0.67 | completed, 4 boards |

Reserved: 120.6 CPU-h of 190 (cap raised by the main agent). Used: 55 CPU-h (48.6 CPU-h by the board jobs). No job is running. Files on Fir: only under `/scratch/mforooz/t434/leads/xcell-diagnosis/`.

Files in this folder: `analyze.py` (board-level gaps; writes `per_experiment.tsv`, `tests.tsv`, `covariates.tsv`, `group.tsv`), `fir/decomp.py` and `fir/job.sh` (the Fir job), `decomp/*.json` (its 43 outputs), `decomp_analyze.py` (writes `decomp.tsv`, `decomp_tests.tsv`, `check.tsv`, `decomp_group_median.tsv`), `inputs/ridge_fit_rows.tsv`, `JOBS.tsv`, `DECISIONS.md`. Follow-up: `fir/ladder_job.sh` and `fir/ladder_list.tsv` (depth and fragment length of official tracks; `ladder_fits.tsv`), `fir/terms.py`, `fir/terms_job.sh`, `fir/arms.json`, `fir/terms_list.tsv` (renderings per term; `terms/*.json`, 90 files), `followup_analyze.py` (writes `terms.tsv`, `terms_summary.tsv`, `fix_validation.tsv`, `fix_board.tsv`), `followup_fix.py` (writes `cap_evidence.tsv`, `regress.tsv`, `fix_rules.tsv`, `fix_rules_validation.tsv`, `fix_rules_board.tsv`), `followup_check.tsv`, `inputs/libraries.tsv`.

**TL;DR:** The gap between the model alone and Avocado is not a lack of cross-cell-type information. The two have the same mean correlation; 94% of the net board gap sits in 5 experiments whose rendered track is 3 to 8 times too tall, and the over-shoot follows library depth. A structured shape gap does exist: Avocado is better on assays that few training cell types have, the model is better on common assays, and the ridge closes the rare-assay side in full with inputs the model already has. What Avocado keeps over the blend is height and the order of the low-signal bins, both properties of a method that predicts the official signal track directly. The blend failed on the paired-end H3K9ac experiment because the ridge lowers every track (harmless where the model alone is too tall, harmful where it was right) and because the ridge was fitted on single-end cell types and applied to KMS-11, whose own inputs are mostly paired-end; the second cause is not proven. Next: fix the height on deep libraries, teach the model the ridge's rare-assay gain, and either move the ridge to core values or keep it off paired-end targets. **Follow-up (section 13):** the over-shoot on deep libraries is one wrong rendering input. The official tracks were made from at most 30 million reads, and our validation rendering used the full recorded depth. A 30 million tag cap, a pipeline constant read from training tracks, removes the depth trend on the left-out training libraries and on validation and repairs four of the five failures. It also exposes that the model's peaks are about half the observed height, so the cap alone does not move the projected board (0.296); the cap with no shrinkage projects to 0.264 against 0.274 for Avocado. That projection needs a run of the frozen scorer, and the height rule must be chosen on training libraries. The mixed run type needs no change. **Confirmation run (section 14):** the frozen scorer confirms the cap. The genome-wide board of the model alone goes from 0.2957 to 0.2867 with the frozen shrinkage, 0.2774 with shrinkage refitted on training libraries, and 0.2622 with no shrinkage, which is rank 1 and 0.013 ahead of Avocado. No shrinkage was the worst rule on training libraries, so that choice needs a ruling. Training tracks show one pipeline rule: 30 M reads for single-end and mixed libraries, 30 M pairs for paired-end libraries. The blind rendering already follows it, so the blind entry does not change, and the paired-end H3K9ac experiment stays at its recorded depth under the run-type cap. Next: adopt the run-type cap for validation, refit the model share and shrinkage on capped renderings, and decide the shrinkage question before registration.
