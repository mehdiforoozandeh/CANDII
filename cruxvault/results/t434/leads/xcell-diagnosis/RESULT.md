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

## Compute and jobs

| Job name | Job id | Tasks | CPU-h reserved | State |
|---|---|---|---|---|
| `t434_xcell-diagnosis_smoke` | 11602354 | 1 (chr21) | 0.33 | completed |
| `t434_xcell-diagnosis_decomp` | 11602750 | 43 (genome-wide) | 17.2 | completed, 43 of 43 result files |

Used: 3.1 CPU-h. No job is running. Files on Fir: only under `/scratch/mforooz/t434/leads/xcell-diagnosis/`.

Files in this folder: `analyze.py` (board-level gaps; writes `per_experiment.tsv`, `tests.tsv`, `covariates.tsv`, `group.tsv`), `fir/decomp.py` and `fir/job.sh` (the Fir job), `decomp/*.json` (its 43 outputs), `decomp_analyze.py` (writes `decomp.tsv`, `decomp_tests.tsv`, `check.tsv`, `decomp_group_median.tsv`), `inputs/ridge_fit_rows.tsv`, `JOBS.tsv`, `DECISIONS.md`.

**TL;DR:** The gap between the model alone and Avocado is not a lack of cross-cell-type information. The two have the same mean correlation; 94% of the net board gap sits in 5 experiments whose rendered track is 3 to 8 times too tall, and the over-shoot follows library depth. A structured shape gap does exist: Avocado is better on assays that few training cell types have, the model is better on common assays, and the ridge closes the rare-assay side in full with inputs the model already has. What Avocado keeps over the blend is height and the order of the low-signal bins, both properties of a method that predicts the official signal track directly. The blend failed on the paired-end H3K9ac experiment because the ridge lowers every track (harmless where the model alone is too tall, harmful where it was right) and because the ridge was fitted on single-end cell types and applied to KMS-11, whose own inputs are mostly paired-end; the second cause is not proven. Next: fix the height on deep libraries, teach the model the ridge's rare-assay gain, and either move the ridge to core values or keep it off paired-end targets.
