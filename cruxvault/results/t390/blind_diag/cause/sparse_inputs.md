# Aspect `sparse_inputs`: do few inputs shrink miniCANDI's blind output? (issue 72), 2026-12-02

Brief: `BRIEF.md` in this folder. Scripts: `sparse_inputs/probe.py` (GPU probe), `sparse_inputs/blind_vs_avg.py` (CPU, existing blind predictions), `sparse_inputs/sub.sh`. Small outputs: `sparse_inputs/out/` (5 probe JSONs, `blind_vs_avg.tsv`). Cluster copies and the chr21 arrays per arm (`probe/<target>_mu.npz`): Nibi `/scratch/mforooz/eicx_blind/cause/sparse_inputs/`. Jobs: Nibi 29331109 (GPU MIG 1g.10gb, 8 min 40 s), 29331111 (CPU, 10 min). Earlier submits 29322934/5 and 29323249/50 failed at environment setup in 0-2 s (no Python module loaded; then `set -u` with `module load`); they ran no code.

## Answer

The hypothesis is refuted. Sparse inputs do not shrink the output. The output scale comes almost entirely from the Average input, and the model reproduces the Average's total but flattens its peaks. The blind total deficit is the gap between the Average and the blind truth. The peak deficit is the Average's own blunt peaks plus the model's compression of them. Neither depends on the number of inputs.

## Results

### 1. How the Average and missing inputs enter (code, kit `/scratch/mforooz/eicx_blind/kit/onion_kit/RCP9`, the kit that made the blind predictions)

- The Average is a leave-one-cell-out mean rate per million reads of the other training cells' base views (`tools/minicandi/dataset.py` `average`, from `average_h5`). It is not in the target's count units: it ignores read length, so a 100 bp paired-end target holds about 2 times its counts per read (5.03 against 2.44, `../deep/inputs_shift.md`).
- It enters once, as `h + avg_in(log1p(avg))` on every track's per-track features, after the mask (`tools/minicandi/rungs/unet.py` line 351; `avg_in` = Linear(1, 32-wide track features)). For an imputed target this is the only per-track signal at that track. It reaches the head through the count skip (`head_skip`).
- The output is not anchored on the Average. The NB mean is a Pearson add-back around a per-track constant: mu = s λ_a + η sqrt(s λ_a + (s λ_a)² / r_a) (`components.py` `CountTransform.add_back`, `count_transform pearson` in the run's `run.json`). So the network must rebuild a linear count range from a log1p input.
- Missing inputs: a missing track gets a learned `missing_token`, a hidden bin a `hidden_token` (`MaskHandler`, `mask_mode token`). Training masks each track of a window with p ~ U(0.2, 0.8), keeps at least one input, and draws the cell uniformly (`dataset.py` `plan`, `_masked_set`, DEFAULTS).
- Training cells (tables `eic_v1_2`, `in_eic = train`, control counted as a track): 52 cells, median 3.5 tracks, 14 cells with 1 track. A simulation of the sampler (200,000 windows; it ignores view compatibility) gave: 47.5 % of training windows have 1 visible input; among imputation targets, 20.1 % have 1 input, 33.6 % have at most 2; 2.7 % have DNase-seq as the only input, 9.3 % have no histone input. So sparse windows are common in training. DNase-only-to-histone imputation is rare. Validation cells had a median 11 inputs, blind cells 2 (`../deep/inputs_shift.md`).

### 2. Existing blind predictions against the model's own Average input (51 targets, `out/blind_vs_avg.tsv`)

Average = the exact input of the blind run (`OnionDataset.average` under `seed0_blindavg`'s config, file `eic_v1_2_blind_average.h5`), expressed as counts at the target's depth. Medians over targets, chr21 (chr9 in brackets):

| | all 51 | DNase-only (22) | 2-3 inputs (21) | 5-12 inputs (8) |
|---|---|---|---|---|
| predicted / observed total | 0.59 (0.60) | 0.57 | 0.59 | 0.72 |
| predicted / Average total | 0.94 (0.94) | 0.88 | 0.95 | 0.96 |
| observed / Average total | 1.60 (1.64) | 1.60 | 1.63 | 1.38 |
| top 1 % truth bins: predicted / observed | 0.33 (0.31) | 0.33 | 0.36 | 0.33 |
| top 1 % truth bins: Average / observed | 0.42 (0.38) | 0.43 | 0.42 | 0.26 |
| top 1 % Average bins: predicted / Average | 0.60 (0.60) | 0.56 | 0.59 | 0.72 |
| Pearson predicted vs observed | 0.68 (0.69) | 0.71 | 0.71 | 0.60 |
| Pearson Average vs observed | 0.57 (0.56) | 0.56 | 0.57 | 0.58 |
| Pearson predicted vs Average | 0.84 (0.82) | 0.85 | 0.84 | 0.76 |
| slope of log predicted on log Average (upper half of Average) | 0.59 (0.59) | 0.60 | 0.58 | 0.70 |

- The prediction's total equals the Average's total (0.94), in every input group. The truth holds 1.60 times the Average. So the 0.59 total ratio is the Average-to-truth gap, not an input effect.
- At the Average's top 1 % bins the prediction is 0.60 of the Average; the truth is 2.14 (H3K4me3), 1.39 (H3K27ac) and 2.45 (DNase-seq) times the Average there. The model flattens the Average's peaks (log slope 0.59) where the truth amplifies them.
- Within one assay, the DNase-only targets have a lower predicted/Average total (0.80-0.89) than the 2-3-input targets (0.93-1.16). This is a 10-15 % effect, far smaller than the 1.60 gap.

### 3. GPU probe on chr21: thinned inputs and the Average removed (`out/<target>.json`)

Five validation targets, seed-0 weights, tables `eic_v1_2`, Average file `eic_v1_average.h5`, stride 512. Arms: full (the validation inputs); thinA and thinB (blind-like: DNase-seq alone, or DNase-seq + H3K4me3 + control; for the H3K4me3 target ATAC-seq alone, or ATAC-seq + H3K27ac + control; for the DNase-seq target H3K27ac + control, or H3K4me3 + H3K27ac + control); each with the Average set to 0 (`noavg`) or doubled (`avg2x`); and no observed input (`avgonly`). An arm drops a track by zeroing its counts, `x_avail` flag and `c_in` row; this matched `OnionDataset.window` on a subset exactly (max |Δmu| = 0, logged per target).

Total ratio to the full arm (chr21):

| target | assay, inputs | thinA | thinB | avgonly | full_noavg | thinA_noavg | full_avg2x |
|---|---|---|---|---|---|---|---|
| C46M18 | H3K36me3, 19 | 0.96 | 0.95 | 0.97 | 0.48 | 0.02 | 1.54 |
| C16M17 | H3K27me3, 4 | 1.03 | 1.00 | 1.07 | 0.05 | 0.02 | 1.52 |
| C32M20 | H3K4me1, 19 | 0.88 | 0.95 | 0.90 | 0.67 | 0.10 | 1.20 |
| C20M22 | H3K4me3, 7 | 1.03 | 0.99 | 1.03 | 0.41 | 0.13 | 1.15 |
| C03M02 | DNase-seq, 7 | 0.99 | 0.98 | 1.11 | 0.32 | 0.23 | 1.36 |

Peaks: mean over the full arm's own top 1 % bins, arm / full: thinA 0.62-1.03, thinB 0.64-1.00, avgonly 0.53-0.98; full_noavg 0.02-0.67; full_avg2x 1.31-1.69. Top 0.1 %: thinA 0.23 on C46M18 (the only target where thinning cut the extreme peaks 2 times or more), 0.78-1.03 elsewhere.

Against the truth (full arm): top 1 % truth bins predicted/observed 0.31-0.77, so the peak deficit exists on validation with full inputs too. Thinning left it unchanged (thinA 0.32-0.74). Pearson vs truth: full 0.47-0.85, thinA 0.48-0.83, avgonly 0.49-0.82, full_noavg 0.01-0.60.

Pre-stated expectation: (1) thinning to 2 inputs drops the total by at least 20 % and the top 1 % bins by at least 2 times; (2) without the Average the scale does not change. Both failed on 5 of 5 targets. Thinning moved the total by -12 % to +3 % and the top 1 % by at most 1.6 times. Removing the Average cut the total to 0.02-0.67 of the full arm.

On validation, the H3K4me3 target shows the same flattening as blind: at the Average's top 1 % bins, the prediction's relative height is 0.28 of the Average's, the truth's 0.80 (log slopes 0.41 and 0.70). For the broad marks and H3K4me1 the model follows the Average's shape (slope 0.92-1.42).

### 4. Second method

The central claim is that the output scale follows the Average and not the input count. Two methods agree. First, the probe intervenes: doubling the Average raised the total 1.15-1.63 times, removing it collapsed the output, and thinning to one input changed the total by at most 12 %. Second, the 51 existing blind predictions, observed without intervention: predicted/Average total is 0.88-0.96 in every input group, and the prediction correlates more with the Average (0.84) than with the truth (0.68). chr9 repeated chr21 to two decimals.

## Cause I believe, with confidence

Sparse inputs are not the cause (confidence: high for the total, moderate for peaks). The blind scale failure has two parts, both rooted in how the Average enters:

1. **Total.** The model copies the Average's total. The Average is a per-read rate of mostly 36 bp single-end training tracks, so at a 100 bp paired-end, deep target it under-states the counts by about 1.6 times (measured obs/Average 1.60). The model has no read-length term to correct it (this agrees with the sibling finding that 100 bp counts per read were learned at 1.14x instead of 2.06x).
2. **Peaks.** The Average is a cross-cell mean, so its peaks are already low against any one cell (top 1 % truth bins: Average/observed 0.42). The model then compresses the Average's peaks further (log slope 0.59; prediction 0.60 of the Average at its top bins), because the Average enters as log1p through one linear layer and the output is a residual around a constant, not around the Average. Observed inputs do not restore the peaks: full inputs on validation still gave 0.31-0.77 of the truth at the top bins.

Evidence against: (1) the validation Fir predictions are not reproduced exactly. The probe's full-arm chr21 totals are 3-15 % above `runs_rcp/eic_val/rcp_combo_w2x_unet_s0/counts` (Pearson vs truth agrees within 0.013: 0.670 vs 0.667, 0.846 vs 0.859). I did not find the cause; candidates are the input list (rebuilt from `../deep/inputs_shift/val_inputs.tsv`, not the Fir eval set) or the Fir copy of `eic_v1_average.h5`. All arm comparisons use one consistent setup, so the ratios hold. (2) Only 5 validation targets and one chromosome were probed. (3) The DNase-only blind targets do run 10-15 % lower against the Average than 2-3-input targets of the same assay, so inputs have a small effect. (4) C46M18's top 0.1 % fell to 0.23 with DNase alone; extreme peaks of some marks may need a histone input.

## Implied training or architecture change

1. **Anchor the output on the Average.** Use the Average as the NB offset: mu = (target bins per read) × (target depth / 1e6) × Average × exp(η), or the Pearson add-back around that value instead of s λ_a. The network then learns a cell-specific ratio to the Average, and the Average's peak heights pass through at slope 1 unless the inputs say otherwise. This removes the compression (slope 0.59) by construction.
2. **Put the Average and the inputs in count-per-read units that include read length** (divide by the bins per read, 1 + read length / 25, and multiply back at the target's read length). This fixes the 1.6 times total gap, which the Average cannot fix while it is a per-read rate of 36 bp tracks.
3. **Average dropout in training** (for example 20 % of windows with Average = 0). The model now collapses without it (total 0.02-0.67), which shows it never learned scale from inputs and C'. This is a robustness change, not the main fix.

Cheap tests, no training first: (a) on the 51 blind predictions, rescale each prediction by (truth-free) bins-per-read ratio of target to Average sources and rescore; this tests part 2. (b) Post-hoc, replace the prediction by Average × (prediction / Average)^(1/0.59) per assay on validation chromosomes held out from the fit, and score peaks; this approximates part 1. A small retrain with the offset head on the 160k-window recipe would then test parts 1 and 3 together.
