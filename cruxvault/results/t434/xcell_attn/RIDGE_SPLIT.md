# The ridge's gain by predictor group

Date: 2026-12-18. Scope: pilot chromosomes (chr1, chr8, chr21), 43 validation experiments, the pilot board of `RESULT.md`. Compute: 28.2 CPU-h (Fir job 11462501, 43 tasks, all completed). Total for this folder: 48.6 CPU-h of 400.

## Answer

**No single predictor group carries the gain. The gain appears when the same-cell assays and the cross-cell mean of the target assay are in one regression. The nearest cell types add almost nothing.**

- Same-cell assays only: no gain over the model alone (board mean 0.302 at model share 0.25, against 0.296 for the model alone).
- Adding the cross-cell mean: 0.302 to 0.256. This one step is the whole gain of the ridge blend.
- Adding the 5 nearest cell types (the full ridge): 0.256 to 0.254. The change is -0.002, inside the noise (0.005).
- Nearest cell types only: no gain (0.307).

**Is the ridge's edge the per-target same-cell regression? Partly.** The same-cell regression alone is not enough: alone it helps only in cell types with many assays and it harms elsewhere. The edge is the per-target fit of the same-cell assays together with the cross-cell mean. Both inputs are already inputs of the miniCANDI model. So the ridge has no information that the model lacks; it uses the same information better, target by target. My inference in `RESULT.md` ("the edge is the same-cell regression, not the neighbor cell types") was right about the neighbors and incomplete about the same-cell assays.

## Method

The ridge was refitted for each target on the pilot chromosomes exactly as `tools/t434/fusion.py` fits it (same kept inputs, same fit cell types, same ontology ordering, 400,000 bins, same penalty), with four predictor sets (`tools/t434/ridge_split.py`). Three sets are the nested fits that the ridge code already makes; the set "nearest cell types only" was added. Training experiments only. Each set was blended with the model at shares 0.625, 0.25 and 0, rendered and scored on the pilot board, and projected to the genome-wide board mean as in `RESULT.md`. Noise: the chromosome-resampling SD of the board mean is 0.005, and the projection error is at most 0.004. Intervals are 95% bootstraps over experiments.

Check: the full ridge fitted on the pilot chromosomes projects to 0.2707, 0.2537 and 0.2598, against 0.2713, 0.2557 and 0.2606 for the shipped ridge (fitted genome-wide, true board). The differences are -0.001 to -0.002.

## Table (board mean, lower is better; model alone 0.296)

| Predictors of the ridge | Model share 0.625 | Model share 0.25 | Model share 0 (ridge alone) |
|---|---|---|---|
| (a) Same-cell assays only | 0.285 | 0.302 | 0.334 |
| (b) Same-cell assays + cross-cell mean | 0.278 | 0.256 | 0.264 |
| (c) Same-cell + mean + 5 nearest cell types (full ridge) | 0.271 | 0.254 | 0.260 |
| (d) Nearest cell types only | 0.297 | 0.307 | 0.327 |
| Shipped ridge (true genome-wide board) | 0.271 | 0.256 | 0.261 |

Steps, with intervals (`split_steps.tsv`):

| Step | Share 0.625 | Share 0.25 | Share 0 |
|---|---|---|---|
| Model alone to (a) | -0.011 [-0.059, +0.037] | +0.006 [-0.052, +0.064] | +0.038 [-0.017, +0.094] |
| (a) to (b): add the cross-cell mean | -0.006 [-0.028, +0.016] | **-0.046 [-0.083, -0.016]** | **-0.071 [-0.111, -0.036]** |
| (b) to (c): add the nearest cell types | -0.008 [-0.018, +0.000] | -0.002 [-0.016, +0.017] | -0.004 [-0.013, +0.006] |
| (d) minus (c) | +0.026 [-0.006, +0.057] | +0.053 [+0.013, +0.095] | +0.067 [+0.021, +0.112] |

Adding the cross-cell mean improves 13 experiments and worsens 3 at share 0.25 (16 and 1 at share 0). Adding the nearest cell types improves 9 and worsens 5 at share 0.25. At share 0.625 the nearest cell types add 0.008, which is 1.6 times the noise; this is the largest effect of the nearest cell types anywhere.

Fit quality on the training cell types that stand in for the target (mean correlation of fitted and observed log counts, `split_fit_rows.tsv`): same-cell 0.70; plus mean 0.75; full 0.76; nearest only 0.65.

## By mark group and by availability (model share 0.25)

Board mean of each set (`split_by_group.tsv`; the other shares are in the file).

| Set | n | Model alone | (a) Same-cell | (b) + mean | (c) Full | (d) Nearest only |
|---|---|---|---|---|---|---|
| All model experiments | 43 | 0.288 | 0.294 | 0.246 | 0.244 | 0.299 |
| Sharp active | 12 | 0.208 | 0.235 | 0.197 | 0.194 | 0.236 |
| Broad active | 13 | 0.383 | 0.324 | 0.285 | 0.296 | 0.301 |
| Repressive | 6 | 0.336 | 0.497 | 0.331 | 0.306 | 0.293 |
| Other acetylation and H2A.Z | 11 | 0.245 | 0.206 | 0.211 | 0.208 | 0.379 |
| Accessibility | 1 | 0.183 | 0.350 | 0.192 | 0.192 | 0.192 |
| Assay in 3 or fewer training cell types | 4 | 0.404 | 0.238 | 0.208 | 0.196 | 0.265 |
| Cell type with more than 12 training assays | 21 | 0.313 | 0.233 | 0.215 | 0.226 | 0.330 |
| Cell type with 12 or fewer training assays | 22 | 0.264 | 0.352 | 0.274 | 0.261 | 0.269 |

Same-cell only minus nearest only, with intervals: acetylation and H2A.Z -0.173 [-0.265, -0.082]; repressive +0.204 [+0.065, +0.343]; cell types with more than 12 assays -0.097 [-0.175, -0.018]; cell types with 12 or fewer +0.083 [+0.000, +0.164]; broad active +0.024 [-0.082, +0.131]; sharp active -0.001 [-0.091, +0.090]. Group sets are small, so only the first four differences are outside their intervals.

Readings.

1. **Cell types with many assays: the same-cell assays carry the gain** (0.313 to 0.233; the full ridge reaches 0.226). The cross-cell inputs alone give nothing there (0.330). This is where miniCANDI loses to Avocado, and the model has the same assays as inputs.
2. **Cell types with few assays: the same-cell regression alone harms** (0.264 to 0.352), and the cross-cell mean repairs it (0.274). The full ridge only ties the model there (0.261 against 0.264).
3. **Acetylation marks and H2A.Z: same-cell assays only** (0.206; nearest only 0.379).
4. **Repressive marks: cross-cell inputs only** (nearest only 0.293; same-cell only 0.497). These marks are not predicted by the other assays of the cell type.
5. **Broad active marks and rare assays: both groups help**, and the combination is best (0.285 and 0.208).

## What this means for the next step

1. **The lever is in the model's use of its own inputs, not in a new cross-cell input.** The combination that carries the gain (same-cell assays and the cross-cell mean) is already fed to the model. The largest slice is the 21 experiments in cell types with many assays, where a linear regression on the same-cell assays beats the model by 0.08. That supports the training-mask and sampling lever of the room-for-improvement report. Cost of a test: one seed on the pilot chromosomes, about 110 CPU-h.
2. **In-model attention over the nearest cell types has a small expected gain.** After the fact, the nearest cell types add 0.002 to 0.008 on top of the mean. The attention module of `RESULT.md` gave the same message. I recommend that an in-model attention run is not the first training run.
3. **A cheaper ridge can ship.** Set (b) needs no nearest-cell search and no ontology table, and it scores 0.256 against 0.254 for the full ridge at share 0.25 (a tie). At share 0.625 the full ridge keeps a gain of 0.008. This is an option, not a need.
4. **Per-group predictor choice is a possible gain of the blend itself.** Same-cell only is best on acetylation marks, cross-cell only on repressive marks. A rule by mark group would have to be fitted on training tracks held out as pseudo-targets, not on validation. Cost: about 30 CPU-h with the code of this folder. Expected gain: at most 0.01, from the two groups.

## Not determined

- The cross-cell mean alone, with no same-cell assay. It was not in the order. The published Average entry is last or near last on most experiments, so the mean alone is unlikely to carry the gain, but the ridge with the mean as its only predictor was not fitted.
- Genome-wide board values of sets (a), (b) and (d). They are projected from the pilot chromosomes; the full set agrees with the true board within 0.002.
- Whether the model fails on same-cell assays in rich cell types because of the training mask, the sampling, or its size. This result locates the gap and does not give its cause.
- Seed noise does not apply (the ridge is deterministic). The intervals over experiments are wide (about 0.05) because single experiments move by up to 0.4.

**TL;DR:** The ridge's gain comes from one step: fitting the same-cell assays and the cross-cell mean together, per target (0.302 to 0.256 at model share 0.25). Same-cell assays alone and nearest cell types alone give no gain, and the nearest cell types add 0.002 on top (noise 0.005). The model already receives both inputs, so the gap is in how the model uses them, most clearly in cell types with many assays. The next training run should target that, not a new cross-cell attention input.
