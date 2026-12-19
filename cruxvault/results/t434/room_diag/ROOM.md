# Where miniCANDI has room to improve on the challenge validation board

Date: 2026-12-17. Diagnosis only. No model, recipe, board or scorer code was changed. No cluster job was submitted (0 of the 60 CPU-h allowed). All numbers come from existing score files, logs and records; each table names its script.

## Terms

- **Board mean**: the organizers' score on the validation board. For each of the 45 experiments and each of 10 chromosome bootstraps, the 11 entries are ranked on a combination of 8 measures. The rank is divided by 12 and capped at 0.5. The board mean is the mean of these values. Lower is better. The floor is 0.083 (first on every experiment). One rank step on one experiment is worth 0.0019.
- **The cap at 0.5**: an entry at rank 6 or worse on an experiment gets 0.5. A move from rank 10 to rank 7 gains nothing.
- **Model share**: the weight of the miniCANDI prediction in the blend with the cross-cell regression. Share 1 is the model alone. Share 0 is the regression alone.
- **Cross-cell regression**: a ridge regression fitted per target on training data only. Its predictors are the other assays of the target cell type, the mean of the target assay over the other training cell types, and the target assay in the 5 nearest cell types.
- **Rich cell type**: a cell type with more than 12 assays in the training set. **Rare assay**: an assay that 10 or fewer training cell types have.
- **Noise**: the standard deviation (SD) over the 10 chromosome bootstraps of a board mean is about 0.005. A difference between two entries below 0.01 is a tie. No seed-to-seed SD exists for the genome-wide board, because the entry is a 3-seed average.

**Reproduction check.** My recomputation of the board mean from the per-bootstrap score files gives 0.2713 for the recipe with no ceiling, against 0.2683 in the official board file, and 0.2957 against 0.2926 for the model alone. Three experiments differ by less than one rank (ties in the rank sum). I use my values for all breakdowns and the official values for headlines. The gap of 0.003 is inside the noise.

## 1. One-page answer

1. **miniCANDI and Avocado tie, and they win in opposite places.** With no ceiling and model share 0.625, miniCANDI scores 0.2713 and Avocado 0.2687. The difference is +0.0026 with a bootstrap SD of 0.0050. miniCANDI leads on linear correlation (mean rank 2.3 against 3.6). Avocado leads on rank correlation (2.5 against 3.3) and on all 6 squared-error measures by 0.3 to 0.8 rank.
2. **The deficit follows data availability, more than mark type.** Avocado is strong in rich cell types (mean rank 2.1 on 21 experiments; miniCANDI 3.3) and weak in cell types with 4 or fewer training assays (5.3; miniCANDI 2.5). The model alone is worst on assays that 3 or fewer training cell types have (mean rank 6.8; Avocado 3.4). The gap between the model alone and Avocado correlates with the number of training assays in the target cell type (Spearman +0.53, p < 0.001).
3. **The cross-cell regression alone beats the model alone.** On the 37 experiments scored at every share, the board mean is 0.273 for the model alone, 0.252 for the regression alone, 0.242 at share 0.25, and 0.257 for Avocado. The optimum is now bracketed between shares 0.25 and 0.45. The gain of the blend sits in broad active marks (0.372 to 0.275) and in rare assays. It is concentrated in about 8 experiments, and the blend harms about 5 others.
4. **The error on our own top 1% of bins is not a special weakness of miniCANDI.** The entries that win that measure are the worst on correlation (mean rank 1.5 on that measure, 10.9 on correlation). Every strong entry ranks 5.8 to 6.9 on it. The gap between miniCANDI and Avocado on it (0.8 rank) is the same as on the other error measures.
5. **The largest leads are on the model side, and they are about how the model uses other cell types and many inputs.** The three largest: (a) make the model learn what the regression knows (room 0.03 to 0.04 on the board mean for the model alone); (b) close the gap in rich cell types and rare assays (room up to 0.04); (c) replace the two DNase-seq experiments that are now filled with the plain average by model predictions (room about 0.01, almost free).
6. **Small or closed leads**: ceiling and shrinkage (measured flat, at most 0.006), more training steps (held-out loss fell 0.2% in the last 20% of training), a pretrained sequence encoder (a Nucleotide Transformer arm was a null; the Flashzoi arm never ran and cannot enter the final entry under the data rule), metadata conditioning, the loss function.
7. **Two facts in the project documents are wrong.** The model has 993,615 parameters, not 2.35 M (`run.json` of the base run). The model does receive a cross-cell input, the mean of each assay over the other training cell types; the literature report in `../broad_marks_research/RESEARCH.md` states the opposite.

## 2. miniCANDI versus Avocado and the field

Scripts: `long_table.py` (Fir, builds `long.tsv.gz`), `board_analysis.py`, `compare.py`, `field.py`. miniCANDI here is the 3-seed recipe with no ceiling.

### 2.1 Mean rank per measure, 45 experiments, 11 entries

| measure | miniCANDI, share 0.625 | miniCANDI, model alone | Avocado | miniCANDI wins all 10 bootstraps | Avocado wins all 10 | mixed |
|---|---|---|---|---|---|---|
| linear correlation, genome-wide | **2.34** | 2.75 | 3.63 | 26 | 14 | 5 |
| rank correlation, genome-wide | 3.34 | 4.14 | **2.50** | 16 | 27 | 2 |
| squared error, all bins | 3.77 | 4.02 | **3.48** | 18 | 24 | 3 |
| squared error, promoters | 4.39 | 4.50 | **3.82** | 17 | 23 | 5 |
| squared error, gene bodies | 4.09 | 4.12 | **3.51** | 17 | 23 | 5 |
| squared error, enhancers | 3.97 | 4.30 | **3.37** | 17 | 26 | 2 |
| squared error, top 1% of bins by truth | 5.06 | 4.95 | **4.23** | 15 | 27 | 3 |
| squared error, top 1% of bins by own prediction | 6.61 | 6.62 | **5.82** | 16 | 26 | 3 |
| combined rank | 3.69 | 4.07 | 3.47 | | | |
| board mean | 0.2713 (SD 0.0016) | 0.2957 (SD 0.0057) | 0.2687 (SD 0.0043) | | | |

The win columns compare the share-0.625 entry with Avocado on each experiment. A win needs all 10 bootstraps.

Readings. (1) miniCANDI has the better shape (linear correlation) and the worse height and background order (squared errors, rank correlation). (2) The pattern is systematic: Avocado wins 23 to 27 of 45 experiments on each of the 7 other measures. (3) The 6 error measures move together, so one cause can explain all of them.

### 2.2 The field on the two extreme measures

| entry | board mean | linear correlation rank | error on own top 1% rank |
|---|---|---|---|
| Avocado | 0.27 | 3.63 | 5.82 |
| miniCANDI, share 0.625 | 0.27 | 2.34 | 6.61 |
| Hongyang Li and Yuanfang Guan | 0.33 | 3.38 | 6.94 |
| BrokenNodes | 0.36 | 3.66 | 6.66 |
| KKT model 1 | 0.38 | 8.76 | 3.23 |
| KKT model 2 | 0.43 | 10.86 | 1.48 |
| LiPingChun | 0.44 | 8.29 | 4.34 |
| Average baseline | 0.42 | 4.97 | 7.42 |

An entry with a flat, low prediction has a small error on its own top bins and a poor correlation. The rank of 6.6 on that measure is the price of a peaked prediction, and all four leading entries pay it. This revises the earlier reading that this measure is the main weakness.

### 2.3 By mark group (mean combined rank; board value per experiment in brackets)

| mark group | n | miniCANDI, share 0.625 | miniCANDI, model alone | Avocado | who leads |
|---|---|---|---|---|---|
| sharp active (H3K4me3, H3K27ac, H3K4me2, H3K9ac) | 12 | 2.35 (0.20) | 2.52 (0.21) | 2.47 (0.21) | tie |
| other acetylation marks and H2A.Z | 11 | 2.81 (0.23) | 2.94 (0.24) | 1.82 (0.13) | **Avocado** |
| broad active (H3K4me1, H3K36me3, H3K79me1, H3K79me2, H4K20me1) | 13 | 4.65 (0.33) | 5.55 (0.38) | 4.16 (0.31) | Avocado, small |
| repressive (H3K27me3, H3K9me3) | 6 | 4.85 (0.31) | 5.22 (0.34) | 5.65 (0.46) | **miniCANDI** |
| accessibility (DNase-seq) | 3 | 5.77 (0.38) | 5.77 (0.38) | 6.20 (0.49) | miniCANDI |

Summed over the board, miniCANDI loses 1.16 board units to Avocado on the other acetylation marks and 0.32 on broad active marks, and gains 0.92 on repressive marks, 0.33 on DNase-seq and 0.12 on sharp marks. One board unit is 0.022 of board mean.

Avocado is first on all 8 acetylation marks that have one validation experiment each (H2AK5ac, H2BK5ac, H2BK12ac, H2BK15ac, H3K4ac, H3K14ac, H4K8ac, H4K91ac). miniCANDI is second on 7 of them. On these marks miniCANDI has the worse squared error (median 18% higher) at nearly the same correlation.

Per assay, miniCANDI leads clearly on H3K27ac (1.3 against 2.7), H3K4me3 (1.7 against 4.2) and H3K27me3 (4.0 against 5.7). Avocado leads clearly on H3K79me1 (1.1 against 8.8), H3K4me2 (1.6 against 3.5), H3K9ac (1.3 against 2.9) and H3K18ac (2.0 against 6.0). Each assay has 1 to 3 experiments, so a per-assay number is weak evidence.

### 2.4 Room by mark group

If miniCANDI were first on every experiment of a group, the board mean would fall by: broad active 0.072, other acetylation and H2A.Z 0.037, sharp active 0.030, repressive 0.030, accessibility 0.019. The total is 0.188. Broad and repressive marks hold 54% of the total room; 9 experiments sit at the cap of 0.5.

### 2.5 What if miniCANDI matched Avocado on one measure

Script `whatif.py` replaces the miniCANDI value by the Avocado value where Avocado is better, and recomputes the board mean (0.2713 at share 0.625).

| matched measure | board mean | change |
|---|---|---|
| rank correlation | 0.2652 | -0.006 |
| squared error, all bins | 0.2612 | -0.010 |
| the three region errors together | 0.2354 | -0.036 |
| both top-1% errors together | 0.2567 | -0.015 |
| all six error measures | 0.2210 | -0.050 |

The room is in the height of the signal across the genome, which all six error measures share. It is not in one special measure.

## 3. Where the deficit sits: assay, cell type, availability

Script: `availability.py`. Availability is read from the training rows of the data table (`train_pairs.tsv`: 52 cell types, 35 assays, 268 cell type and assay pairs without the controls). 43 experiments have a model prediction.

### 3.1 By number of training assays in the target cell type (mean combined rank)

| training assays in the cell type | n | model alone | share 0.625 | Avocado |
|---|---|---|---|---|
| 4 or fewer | 6 | **1.97** | 2.48 | 5.30 |
| 5 to 8 | 11 | 3.16 | 3.81 | 3.65 |
| 9 to 12 | 5 | 6.32 | 5.18 | 5.42 |
| more than 12 | 21 | 4.29 | 3.25 | **2.10** |

### 3.2 By number of training cell types that have the target assay

| training cell types with the assay | n | model alone | share 0.625 | Avocado |
|---|---|---|---|---|
| 1 to 3 | 4 | 6.80 | 3.22 | 3.35 |
| 4 to 10 | 17 | 4.05 | 3.54 | **2.14** |
| 11 to 25 | 18 | 3.61 | 3.93 | 4.10 |
| more than 25 | 4 | **1.83** | 1.80 | 4.47 |

### 3.3 Rank correlations with the covariates (Spearman, 43 experiments)

| covariate | miniCANDI rank, model alone | Avocado rank | gap (model alone minus Avocado) |
|---|---|---|---|
| training cell types with the assay | -0.25 (p 0.11) | +0.49 (p 0.001) | -0.50 (p 0.001) |
| training assays in the cell type | +0.25 (p 0.11) | -0.57 (p < 0.001) | +0.53 (p < 0.001) |
| sequencing depth of the target | +0.16 (p 0.30) | +0.09 | +0.05 (p 0.75) |
| read length of the target | -0.24 (p 0.12) | +0.27 | -0.30 (p 0.05) |

Readings. (1) Avocado gains from every extra assay in the target cell type. miniCANDI does not: its rank gets worse, not better, as the cell type gets richer. (2) Avocado is at its best on rare assays in rich cell types. The 21 experiments in rich cell types are in six cell types: H1, IMR-90, mesenchymal stem cell, trophoblast cell, neural stem progenitor cell and H9. (3) The two covariates are confounded: rare assays exist almost only in rich cell types. The board cannot separate "rare assay" from "rich cell type". (4) Depth of the target does not explain the standing. I did not compute a distance to the nearest cell type.

### 3.4 Experiments at or near the cap for the model alone

H3K27me3 in K562 (rank 10 at every share; Avocado 5.1), H3K9me3 in H1 (9.1), H4K20me1 in H1 (9.8) and in OCI-LY7 (10), H3K79me1 in mesenchymal stem cell (10), H3K36me3 in peripheral blood mononuclear cell (6.6), H3K79me2 in NCI-H929 (6.0), H3K4me1 in neural stem progenitor cell (6.0), H3K4me2 in H9 (6.0) and in trophoblast cell (6.3), H3K18ac in mesenchymal stem cell (6.0), DNase-seq in vagina (9.8).

The two DNase-seq experiments in OCI-LY7 and vagina are not miniCANDI predictions. The data table has no target row for them, so the entry fills them with the plain average of the training set (`../valboard/DECISIONS.md`, entry 3). They rank 5.3 and 9.8. The one DNase-seq experiment that the model does predict ranks 2.2.

## 4. The levers

Board numbers below are board means. "Room" is my assessment; where it is a number it is a bound from the tables above, not a forecast.

Cost basis, measured: one training run took 5.3 hours on 12 CPUs, about 63 CPU-h (`run.json`, wall 18,997 s). Prediction of the three pilot chromosomes costs about 1 CPU-h a target (`../valpilot/VALPILOT.md`). One seed, trained and scored on the pilot chromosomes, is about 110 CPU-h. The pilot board has not been shown to agree with the genome-wide board.

### D. The blend clue: what the regression has that the model lacks

**Evidence (measured).** Script `blend.py`, 37 experiments scored at every share:

| model share | board mean | broad active (10) | repressive (6) | other acetylation, H2A.Z (10) | sharp active (10) | rank correlation rank | error on own top 1% rank |
|---|---|---|---|---|---|---|---|
| 1 (model alone) | 0.2730 | 0.372 | 0.336 | 0.228 | 0.191 | 4.37 | 6.27 |
| 0.8 | 0.2574 | 0.328 | 0.332 | 0.224 | 0.183 | 3.74 | 6.26 |
| 0.625 | 0.2462 | 0.292 | 0.306 | 0.224 | 0.193 | 3.51 | 6.29 |
| 0.45 | 0.2432 | 0.280 | 0.306 | 0.216 | 0.203 | 3.55 | 6.13 |
| 0.25 | 0.2423 | 0.275 | 0.310 | 0.217 | 0.200 | 3.44 | 6.18 |
| 0.1 | 0.2473 | 0.260 | 0.314 | 0.215 | 0.233 | 3.58 | 6.32 |
| 0 (regression alone) | 0.2520 | 0.266 | 0.318 | 0.215 | 0.242 | 3.75 | 6.42 |
| Avocado, same 37 | 0.257 | | | | | | |

On all 45 experiments the model alone minus share 0.625 is +0.0244 (bootstrap SD 0.0054). A bootstrap over experiments gives a 95% interval of [-0.013, +0.064] for the same difference, because the gain comes from few experiments: 12 improve, 5 get worse, 28 do not move.

Where the gain sits. Model alone to share 0.25: H4K20me1 in H1 (rank 9.8 to 1.0) and in DND-41 (5.4 to 1.0), H3K79me1 in mesenchymal stem cell (10 to 5), H3K4me2 in H9 (6.0 to 2.0) and trophoblast cell (6.3 to 2.6), H3K4me1 in neural stem progenitor cell (6.0 to 2.0), H3K79me2 in NCI-H929 (6.0 to 2.0), H4K91ac in trophoblast cell (5.0 to 2.6). Where the blend harms: H3K4me1 in CD4 memory T cell (2.0 to 7.0), H3K9ac in KMS-11 (1.0 to 6.0), H3K36me3 in upper lobe of left lung (3.5 to 7.8). By availability: on assays with 1 to 3 training cell types the board value falls from 0.404 to 0.208; on assays with more than 25 it does not move (0.152 to 0.150).

**What the regression has (read from the code, `tools/t406/xcell_regress.py`, `tools/t434/fusion.py`).** It sees the same inputs as the model (the other assays of the target cell type and the cross-cell mean) plus the target assay in the 5 nearest cell types, one by one. It is fitted for each target on 400,000 bins of up to 5 training cell types that have the assay. The model gets the cross-cell mean only (`average_input` in the run config, `tools/minicandi/dataset.py:1369`), and it has no cross-cell attention.

**Inference.** The regression is a specialist fitted per target; the model is one generalist that sees a rare assay as a target in few windows. Training draws a cell type uniformly (`dataset.py:1086`), so an assay that 3 of 52 cell types have is a masked target in about 3% of windows. The regression also wins where the nearest cell types carry more than the mean does (broad active marks). The gain is absent on the repressive marks and the top-1% measures, so the regression does not repair those.

**Room.** For the model alone: 0.03 to 0.04 (0.2926 to about 0.254, the level that the blend already reaches). Beyond the blend: a perfect per-experiment choice between shares gives 0.222 against 0.256 at share 0.25, an upper bound of 0.034 that no rule can reach in full. **Confidence**: high that the gap exists; moderate on the cause.

**Cheapest decisive test.** No training: split the regression's gain by predictor group (fit it with the same-cell predictors only, with the cross-cell mean only, with the nearest cell types only) on the pilot chromosomes for the 8 experiments above. The code already has these predictor groups. About 10 CPU-h. If "same-cell only" gives the gain, the model under-fits rare assays (a sampling fix). If "nearest cell types" gives it, the model needs the nearest cell types as an input.

### C1. More training iterations

**Evidence.** `curve.tsv` (script `curve.py`, the three seed logs). The held-out loss (128 windows at loci held out of training, same training tracks) fell from 1.263 at step 10,000 to 1.251 at step 20,000 for seed 0, and from 1.2536 to 1.2511 over the last 4,000 steps (0.2%). Seeds 1 and 2 are the same within 0.001. The learning rate had decayed to 10% by then, so the flat end does not prove convergence. On record, doubling the windows from 80,000 to 160,000 gave no gain outside the seed range on the 256-region measures (imputation 0.503 against 0.500, seed range 0.035).

Coverage arithmetic: 160,000 windows of 25,600 bp are 1.35 genome lengths, and each window shows one cell type of 52. So each cell type and locus pair is seen with probability about 2.6% (160,000 / (52 x 118,400)).

**Room**: small for the common case; possibly moderate for rare assays, which is lever D. **Confidence**: moderate. **Test**: one seed at 320,000 windows, pilot chromosomes, about 170 CPU-h. Read the rare-assay experiments first.

### C2. More training data (more regions)

**Evidence.** Training already draws windows uniformly from all of chr1 to chr22 and chrX (`dataset.py:1055`). 128 windows (0.11% of the genome) are held out. No region subset exists to widen. On record, no region selection rule beat uniform sampling. **Room**: none as a separate lever; it is the same lever as C1. More experiments are closed by the rule of challenge data only. **Confidence**: high.

### C3. A bigger model

**Evidence.** The base run has 993,615 parameters (`run.json`, `param_count`), set by a budget of 1.0 M in the config. The figure of 2.35 M in the project documents does not describe this model. The only size comparison on record is one log line ("2 M and 4 M pass with no gain beyond range, not confirmed"), with no results folder. Four architectures of equal size tied on the older screening score. **Room**: not determined. **Confidence**: low. **Test**: the width is one config key. One seed at 4 M parameters on the pilot chromosomes costs about 250 to 300 CPU-h. A cheaper pre-check is the training loss on the rare-assay targets: if a larger model does not lower it, stop.

### C4. Longer context

**Evidence.** The window is 1,024 bins (25,600 bp). The convolutions see 196 bins (4,900 bp); two attention layers at the bottleneck see the whole window. Window length was never varied. Broad domains are longer than the window. Against context as the limit: on record, the predictions for broad marks are already too smooth (autocorrelation half-width 60 bins against 6 for the truth), and the cross-cell mean input carries the domain position at every bin. **Room**: small on this board, by inference; not measured. **Confidence**: low to moderate. **Test**: score the stored pilot predictions against the truth after pooling both to 1 kb and 10 kb. If miniCANDI is still weak on broad marks at 10 kb, context or domain-level information is missing; if it is strong there, the loss is at fine scale and context is not the lever. About 5 CPU-h, no training.

### C5. The deterministic post-processing

**Evidence.** (1) The ceiling and the shrinkage were swept genome-wide on 2026-12-18. Both are flat: no setting gains more than 0.006. (2) On record for an earlier model, the share of correlation lost in count prediction was 0.282 and the share lost in the conversion was 0.071; a perfect monotone rescale gained 0.005 in correlation. (3) The conversion takes the integer part of the predicted mean count before the Poisson tail (`tools/onion_eval/signal_from_counts.py:301`). In background bins the predicted mean is below 1 or 2, so the track takes few distinct values there. (4) miniCANDI is weakest against Avocado on rank correlation, which the background bins dominate. Two experiments have a negative rank correlation with a linear correlation above 0.7 (H3K79me2 in K562, H3K4me2 in H9).

**Inference.** Points (3) and (4) may be linked. That link is not tested.

**Room.** Height steps: none (measured). Background order: at most 0.006 at share 0.625 and 0.013 at share 0.25 (the what-if on rank correlation). **Confidence**: high for the height steps; low for the background order. **Test**: render the pilot chromosomes with a continuous Poisson tail in place of the integer part, and score rank correlation. About 10 CPU-h, no training.

On the question about the top-1%-own-prediction error and small count excesses over a low background: I found no evidence that the transform creates it, and section 2.2 shows the measure is not a special weakness. I did not run a rendering experiment.

### C6. Input and output format

**Evidence on record.** Other input transforms were worse or tied. A read-start target was worse on every term. A signal-space target was worse (one seed, older model). The measurement-model head tied the plain head on shape and fixed the scale. The calibration diagnosis (`../calibration_diag/DIAGNOSIS.md`) reports that one negative binomial per bin has the wrong shape at a low mean. Bin size was never varied. **Room**: small on this board; not determined for a zero-inflated output. **Confidence**: moderate. **Test**: none cheap; a zero-inflated head needs a retrain (110 CPU-h a seed).

One format fact matters for lever D: Avocado and the other leading entries train on the signal track of every training experiment directly. miniCANDI trains on counts and converts. The height errors of section 2.5 pass through that conversion.

### C7. Architecture and metadata conditioning

**Evidence on record.** Scrambling the covariates lowered the correction task and left imputation inside the seed range. Other injection forms tied. Re-predicting validation targets with different covariate prompts moved correlation by 0.009. An extra covariate for library strength was a null (-0.0064, interval [-0.022, +0.007]). **Room**: none to small for conditioning. The architecture question that matters is cross-cell input, which is lever D. An attention arm across cell types was planned and never trained. **Confidence**: moderate.

### C8. Training objective, loss and masking

**Evidence.** The loss is the plain negative binomial likelihood. Alternative losses tied on record. The masking draws a probability p uniformly from 0.2 to 0.8 for each window and masks each assay of the cell type whole with probability p (`dataset.py:306`, `:1120`). The mask range was never varied.

The board task is "all other assays visible, one hidden". Under the training mask, the probability that at most one assay of a cell type is masked is 0.19 for a cell type with 6 assays, 0.037 for 12, 0.0085 for 18 and 0.0016 for 25 (`whatif.py`). A rich cell type shows on average half of its assays. So the model almost never trains in the situation it is scored in for the 21 experiments in rich cell types. This matches section 3.1: miniCANDI does not improve as the cell type gets richer, and Avocado does. On record, thinning the inputs of validation targets moved the median correlation by only -0.003 [-0.009, +0.001], which says the model draws little from the extra inputs.

**Inference.** The mismatch is a candidate cause of the rich-cell gap. It is not proven; rare assays are confounded with rich cell types.

**Room**: up to 0.04 (the 21 rich-cell experiments at Avocado's level: 21 x (0.247 - 0.16) / 45). **Confidence**: moderate that the gap exists, low to moderate on the cause. **Test**: no training first: predict the 21 rich-cell targets on the pilot chromosomes with half of the inputs removed at random, about 25 CPU-h. If the score does not fall, the model does not use the extra inputs. Then one seed with a mask that puts weight on "one or two assays hidden", about 110 CPU-h.

### C9. Control experiments

**Evidence.** The control is one more track of the model: an input when visible and a predicted output. The conversion uses a background rate from half the predicted control and half the class-average training control. On record: the predicted control alone lowered the median correlation from 0.632 to 0.568 (interval of the difference [-0.071, +0.004]) on the pilot chromosomes. The predicted control correlates 0.49 with the observed control at 25 bp and 0.88 at 10 kb. With an observed control and a predicted treatment the correlation changed by 0.010. The board reports two background sources: the predicted control for ChIP-seq and the local background for DNase-seq, as designed.

**Room**: small (about 0.01 in correlation from a perfect control, on record). The mixed control already takes most of it. **Confidence**: moderate. **Test**: none needed before the leads above. The control may matter for the background order in C5; the same rendering test can add one arm with the class-average control alone.

### C10. The sequence encoder

**Evidence.** The encoder is one convolution of 15 bp on one-hot DNA, pooled to 25 bp, 2,777 parameters, trained from scratch, followed by a tower of 116,600 parameters (`tools/minicandi/components.py:259`). On record: removing DNA left the U-Net inside the seed range; frozen Nucleotide Transformer embeddings were inside the seed range on all three models and all four measures. Flashzoi embeddings were built genome-wide (31 GB a chromosome set), the config exists, and the arm never ran. A project ruling makes it an ablation only, because Flashzoi was trained on data that overlap the challenge. The literature report finds that sequence models are weakest on the broad and repressive marks.

**Room**: small, by two nulls and by the literature; not measured for Flashzoi. **Confidence**: moderate. **What a swap involves**: set `dna` to `precomputed` with the embedding file in the existing config; no code change. **Test**: one seed with the existing Flashzoi config on the pilot chromosomes, about 110 CPU-h plus reading the embeddings. The result cannot enter the final entry under the data rule.

### A lead outside the ten levers: the two DNase-seq experiments filled with the average

**Evidence.** Section 3.4. The two filled experiments score 0.44 and 0.50 of board value. The model's one DNase-seq prediction scores 0.18. **Room**: about 0.008 to 0.012 if the model reaches rank 2 to 3 on both ((0.44 + 0.50 - 2 x 0.21) / 45). This is larger than the current margin over Avocado. **Confidence**: moderate (one DNase-seq experiment is the only evidence of model quality there). **Test**: add the two target rows and predict; about 15 CPU-h for 3 seeds genome-wide, no training.

## 5. Ranked leads

| # | lead | lever | room on the board mean | evidence strength | cheapest test and cost |
|---|---|---|---|---|---|
| 1 | Teach the model what the cross-cell regression knows (rare assays, nearest cell types) | D, C7, C8 | 0.03 to 0.04 for the model alone; up to 0.034 beyond the blend (upper bound) | strong that the gap exists (0.0244, SD 0.0054; regression alone beats model alone); moderate on cause | split the regression's gain by predictor group, pilot chromosomes, 10 CPU-h, no training |
| 2 | Rich cell types: the model does not use many visible assays | C8 | up to 0.04 | moderate (Spearman +0.53 with assay count, p < 0.001; 0.9% of training windows match the board task for 18 assays); confounded with rare assays | input-thinning check, 25 CPU-h, no training; then one seed with a changed mask, 110 CPU-h |
| 3 | Predict the two DNase-seq experiments now filled with the average | recipe | 0.008 to 0.012 | moderate | add two target rows and predict, 15 CPU-h |
| 4 | Background order of the signal track (integer part of the mean in the conversion; control) | C5, C9 | at most 0.006 to 0.013 | weak (inference from rank correlation) | continuous-tail rendering on pilot chromosomes, 10 CPU-h |
| 5 | Longer training, read on rare assays | C1 | small; part of lead 1 | moderate (loss nearly flat; earlier doubling was a null) | one seed at 320,000 windows, 170 CPU-h |
| 6 | Bigger model | C3 | not determined | none on record | one seed at 4 M parameters, 250 to 300 CPU-h |
| 7 | Longer context | C4 | small, by inference | weak | pooled-resolution scoring of stored pilot predictions, 5 CPU-h |
| 8 | Pretrained sequence encoder | C10 | small | moderate (two nulls) | existing Flashzoi config, 110 CPU-h; cannot enter the final entry |
| 9 | Output distribution shape (zero inflation) | C6 | small on this board | weak | retrain, 110 CPU-h a seed |
| 10 | Ceiling, shrinkage, metadata conditioning, loss function, more regions | C5, C7, C8, C2 | none (at most 0.006) | strong (measured flat) | none |

Leads 1 and 2 may be one lead. The two no-training tests (35 CPU-h together) separate them.

## 6. What I could not determine

1. Whether rare assays or rich cell types drive the gap to Avocado. They are confounded on this board.
2. The seed-to-seed SD of the genome-wide board mean. Only the chromosome-bootstrap SD (about 0.005) exists. A bootstrap over experiments gives much wider intervals (about 0.04 half-width), so no difference between shares is significant at 95% across experiments.
3. The regression alone on all 45 experiments. 37 were scored when I read the folder; the jobs were still running.
4. Whether the integer part in the conversion lowers the rank correlation. I ran no rendering.
5. Any direct measure of error by genomic scale for the current model. The rendered tracks of the sweeps are not kept on disk, only their scores.
6. The effect of model size, window length, bin size and mask range. None was ever varied in a scored run that I found.
7. Whether the pilot chromosomes order entries as the genome-wide board does. Every test cost above assumes they do.
8. The distance from each target cell type to its nearest training cell type. I did not compute it.
9. Avocado's per-bin behavior. Only its published scores were read; its tracks were not.
10. I did not use the Gemini lane. Three Sonnet agents read code and records; I re-checked their load-bearing claims (parameter count, mask range, cross-cell mean input, integer part in the conversion, blend formula) in the files myself.

## Files in this folder

| file | content |
|---|---|
| `long_table.py`, `long.tsv.gz` | per experiment, entry, measure and bootstrap: the ten published entries and eight miniCANDI variants |
| `board_analysis.py`, `field_*.tsv` | combined rank of every entry in a field of 11, per variant |
| `compare.py`, `per_experiment_*.tsv` | miniCANDI against Avocado per measure, group and assay |
| `availability.py`, `train_pairs.tsv`, `availability_noceil_w0.625.tsv` | availability covariates and their relation to rank |
| `blend.py`, `blend_by_group.tsv`, `combined_rank_by_weight_named.tsv` | the model-share sweep by group and by experiment |
| `field.py`, `whatif.py` | field view, bootstrap noise, what-if sizing, masking arithmetic |
| `curve.py`, `curve.tsv` | training curve of the three seeds |
| `JOBS.tsv` | empty: no job was submitted |

**TL;DR:** miniCANDI and Avocado tie on the board mean (difference 0.003, noise 0.005), but they win in opposite places: miniCANDI on common assays and sparse cell types, Avocado on rare assays in rich cell types. The model alone loses 0.024 to its own blend, and a per-target ridge regression alone beats the model alone, so the largest room (0.03 to 0.04) is in how the model learns from other cell types and from many visible assays. Two no-training tests of 35 CPU-h together will say which of these two causes to fix first; filling the two averaged DNase-seq experiments with model predictions is a nearly free 0.01.
