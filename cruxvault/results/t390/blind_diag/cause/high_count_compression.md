# Does miniCANDI's training compress high counts? (issue 72, cause study, aspect `high_count_compression`)

2026-12-02. Shared brief: `BRIEF.md` beside this file. Scripts, small outputs and logs: `high_count_compression/`. Cluster copies: Fir and Nibi `/scratch/mforooz/eicx_blind/cause/high_count_compression/`. CPU only; no GPU was used.

## Hypothesis under test

The NB mean head, the count transform and the size factor s learn a saturating map. So peaks above the training count range are under-predicted on any target, not only on blind. Pre-stated expectation: (1) on held-out training or validation targets, mean predicted / mean observed falls below 0.6 in the top 0.1 % observed bins; (2) the code holds a scale factor or transform that bounds mu relative to the inputs.

## Results

### 1. Three calibration measures, and why the third one decides

All curves use mu normalized to the observed genome total (mu_n = mu · Σy / Σmu), so only the shape is compared. Bins are 25 bp, chr1-22 and chrX, all bins. Ties are broken at random (seed 0). Script: `calib_curve.py`.

- **A, by observed count.** Mean mu_n / mean y in the top bins of y. This mixes three things: count noise in y, missing information (an imputation cannot know every peak), and real compression. It is not a calibration test.
- **A', replicate ceiling.** Bins chosen on the pr1 half; ceiling = pr2 / pr1 in those bins. It gives the A value of a perfect mean under the same count noise.
- **B, by predicted count.** Mean y / mean mu_n in the top bins of mu. A calibrated conditional mean gives B = 1 at every quantile, whatever its information. B > 1 at the top means the model ranks the bins right but predicts them too low. This is the direct test of a saturating map. B < 1 means over-predicted top bins.

Jobs: Fir 7969073-7969077 (43 validation targets, raw seed-0 counts in `/project/def-maxwl/mforooz/ONION/runs_rcp/eic_val/rcp_combo_w2x_unet_s0/counts`, C25M26 from `val3/out/counts`); Nibi 29322264, 29322278, 29322282, 29322283 (51 blind targets, `/scratch/mforooz/eicx_blind/tv_blindavg/counts`). Observed counts and halves: each target's `counts.h5`, `pr1.h5`, `pr2.h5` (paths in `val_targets.tsv`, `blind_targets.tsv`). Tables: `high_count_compression/summary.md`, `summary.tsv` (`python3 summarize.py high_count_compression`).

Medians per assay, top 0.1 % / top 0.01 % of bins:

| set | assay | n | A | A' ceiling | B |
|---|---|---|---|---|---|
| validation | H3K4me3 | 3 | 0.53 / 0.45 | 0.89 / 0.80 | 1.54 / 1.63 |
| validation | H3K27ac | 3 | 0.81 / 0.54 | 0.74 / 0.74 | 0.37 / 0.41 |
| validation | DNase-seq | 1 | 0.78 / 0.79 | 0.90 / 0.81 | 1.05 / 1.11 |
| validation | H3K36me3 | 3 | 0.40 / 0.36 | 0.65 / 0.63 | 1.41 / 1.42 |
| validation | H3K4me1, H3K27me3 | 3, 3 | 0.28, 0.26 / 0.24, 0.29 | 0.69, 0.32 / 0.65, 0.46 | 0.58, 0.57 / 0.64, 0.35 |
| validation | H3K9me3 | 3 | 0.17 / 0.17 | 0.45 / 0.74 | 2.10 / 2.55 |
| blind | H3K4me3 | 5 | 0.18 / 0.11 | 1.00 / 1.00 | **4.17 / 4.77** |
| blind | H3K27ac | 7 | 0.26 / 0.17 | 0.99 / 0.99 | **1.52 / 2.26** |
| blind | DNase-seq | 3 | 0.15 / 0.12 | 1.00 / 0.99 | **4.56 / 5.56** |
| blind | ATAC-seq | 3 | 0.21 / 0.16 | 0.98 / 0.99 | **2.32 / 2.96** |
| blind | H3K4me1 | 7 | 0.38 / 0.24 | 0.92 / 0.94 | 0.37 / 0.32 |
| blind | H3K36me3 | 8 | 0.40 / 0.24 | 0.92 / 0.96 | 0.60 / 0.55 |
| blind | H3K27me3 | 9 | 0.25 / 0.14 | 0.92 / 0.94 | 0.50 / 0.55 |
| blind | H3K9me3 | 9 | 0.39 / 0.28 | 0.77 / 0.87 | 0.51 / 0.35 |

Over all targets, B at the top 0.01 % had a median of 0.97 on validation (43 targets; below 1 on 23) and 0.90 on blind (51; below 1 on 27). So there is no general compression. The sign depends on the assay.

### 2. Blind peak assays are compressed 2-6 times; validation shows a milder, mixed pattern

- On the four peak assays of the blind set (H3K4me3, H3K27ac, DNase-seq, ATAC-seq; 18 targets), B at the top 0.01 % was 2.3-5.6 (assay medians). The model put the right bins on top, but predicted them 2-6 times too low after total normalization.
- On validation, the same assays gave B = 1.63 (H3K4me3), 1.11 (DNase-seq) and 0.41 (H3K27ac, over-predicted). So the blind compression is 3-5 times stronger than on validation, and on H3K27ac its sign is reversed.
- On the broad marks, B < 1 on blind (0.32-0.55). Their top predicted bins are too high. This is the false-spike signature of `../deep/error_anatomy.md`, not compression.
- The blind replicate ceiling was 0.94-1.00 (deep targets, little count noise). So the blind A values of 0.11-0.28 are 4-9 times below what a perfect mean would score.

### 3. Second method: the predicted dynamic range stays near the training range

Fold of the top 0.01 % bins over the track mean, each track ranked by itself (no cross-selection noise). Script `dynrange.py`; table `high_count_compression/dynrange.md`, `dynrange.tsv`. Genome-wide medians:

| assay | validation observed | validation predicted | blind observed | blind predicted |
|---|---|---|---|---|
| H3K4me3 | 47 | 24 | 245 | 49 |
| H3K27ac | 64 | 28 | 151 | 37 |
| DNase-seq | 68 | 57 | 344 | 50 |
| ATAC-seq | -- | -- | 172 | 40 |
| H3K36me3, H3K27me3, H3K9me3 | 29, 19, 46 | 11, 18, 12 | 24, 22, 14 | 13, 12, 11 |

The blind peak-assay truths have 2.4-5 times the validation fold. The predicted fold rose from 24-57 to 37-50. So the model's output dynamic range barely moved while the truth's grew. On chr21 the same shift holds against training tracks: q99.99 / mean was 134 (blind narrow histone, 11 tracks) and 343 (blind DNase-seq, 3) against 52 (training H3K4me3), 77 (H3K27ac) and 90 (DNase-seq), 8 sampled tracks each (`../deep/inputs_shift/countrange.json`). Some training tracks reach the blind range (training H3K4me3 range 29-2307), so the blind fold is rare in training, not absent.

This agrees with result 2 by a method with no cross-selection: on blind peak assays the prediction is 4-7 times narrower in range than the truth.

### 4. Training-fit probe: the head can output high folds when the input carries them

Script `train_fit_probe.py`; Fir jobs 7973852 (imputation arms) and 7973889 (same-track input arms); chr21; final seed-0 weights; tables `eic_v1_2`. (Jobs 7970010, 7970838 and 7972576 failed at setup or input selection and wrote nothing.) Targets are training rows, so the model was trained on these exact counts. Inputs are the cell's other training base views, one per assay (the deepest).

| target (chr21) | arm | A top 0.1 / 0.01 % | ceiling | B top 0.1 / 0.01 % | fold observed / predicted, top 0.01 % |
|---|---|---|---|---|---|
| C24 H3K4me3 (76 bp SE, 58 M), 11 inputs | imputation | 0.61 / 0.55 | 0.97 / 0.93 | 1.44 / 1.48 | 116 / 69 |
| C05 H3K4me3 (36 bp SE, 38 M), DNase + control | imputation | 0.53 / 0.46 | 0.95 / 0.88 | 1.30 / 1.35 | 217 / 124 |
| C38 H3K27ac (100 bp PE, 104 M), control only | imputation | 0.09 / 0.07 | 0.99 / 1.00 | 0.71 / 0.74 | 181 / 66 |
| C24 H3K4me3 + its own depth0.25 view as input | same-track input | 1.00 / 0.86 | 0.97 / 0.93 | 0.95 / 1.01 | 116 / 104 |
| C38 H3K27ac + its own .se view as input | same-track input | 0.58 / 0.38 | 0.99 / 1.00 | 1.48 / 0.99 | 181 / 84 |

- On training targets, imputation already compresses H3K4me3 mildly: B = 1.35-1.48 at the top 0.01 %, and the predicted fold is 0.57-0.59 of the observed. This is the in-distribution part of the hypothesis. It is about one third of the blind effect (B 4.8).
- With the same track's other view as input, the C24 prediction reached the replicate ceiling (A 0.86 vs 0.93; B 1.01; fold 104 vs 116). So the NB head, the add-back and s do not saturate within the training range. A fold above 100 is reachable.
- C38 H3K27ac is a training target in the blind regime (100 bp paired-end, deep, fold 181). With the control as the only input the model had little information (Pearson 0.43, B 0.74): its low A is missing information, not compression.

### 5. The input clip compresses the top only when the target's own track is an input

`--noclip` set `PEARSON_CLIP` to 1e9 at inference only (the model was trained with the clip, so this arm is off-distribution).

- Imputation arms: no change (A top 0.01 % 0.554 to 0.558, 0.464 to 0.464, 0.072 to 0.072; B within 0.02).
- Same-track input arms: A top 0.01 % rose from 0.86 to 1.00 (C24) and from 0.38 to 0.68 (C38); the predicted fold rose from 104 to 120 and from 84 to 124.
- Where the clip binds (`probe/*.json` `input_clip`): at 65-160 times the track's own mean count. It touched 0.04-0.14 % of chr21 bins and 1.1-4.5 % of the count mass on H3K4me3 and H3K27ac, and none on the control or broad marks.

So the clip is a real bound on the input, at the exact top bins, but it does not cause the imputation shortfall. Its effect on the blind cells' deep paired-end inputs was not measured; that needs a blind prediction pass.

## The code path, step by step

Final model: `/project/def-maxwl/mforooz/ONION/runs_rcp/rcp_combo_w2x_unet/seed0/run.json` (rung 4 U-Net, `count_transform pearson`, `average_input true`, `train_halves pairs`, `windows_seen 160000`, no `loss` key, so NB NLL). Code: kit `/project/def-maxwl/mforooz/onion_kit/RCP9/tools/minicandi/`. Its `components.py`, `losses.py` and `dataset.py` are byte-identical to this worktree's (md5); its `rungs/unet.py` differs only by the read-start arm, which is off in this run.

| step | code | can it bound or shrink high predictions? |
|---|---|---|
| input transform | `components.py` CountTransform `pearson`: z = (y − s·l_a) / sqrt(s·l_a + (s·l_a)²/r_a), **clipped to ±30** (`PEARSON_CLIP`, line 66) | **Yes, on the input.** l_a 0.28-0.72 and r_a 0.10-0.29 for most tracks (checkpoint buffers), so the clip sits at y ≈ s·l_a·(1 + 30·3.2). Measured: 65-160 × the track mean (result 5) |
| size factor | s = 2^(log2 depth_reads − 24), `size_factor` | Linear in depth, no saturation. It counts lines, not counts per line, so a 100 bp target holds 2.06 × the counts s assumes (`../deep/inputs_shift.md` result 4). This sets the global total (0.58), not the shape |
| output head | `NBHead`: eta = Linear(GELU MLP(features)) + track bias; mu = pos(s·l_a + eta·sqrt(s·l_a + (s·l_a)²/r_a)), clamp [1e-4, 1e6] | No bound in the range seen. mu is linear in eta; at depth the fold over the mean is about 1 + eta/sqrt(r_a), i.e. 1 + (1.9 to 3.2)·eta. MU_MAX 1e6 never binds (blind mu max 203-476) |
| Average input | `rungs/unet.py` (kit line 351): `avg_in(log1p(avg))`, added to every track's features | Log-compresses the Average before a piecewise-linear network. Not tested here; it needs a retrain |
| trunk | ConvBlocks with GroupNorm (per window), skip FiLM, head skip `Linear(D_HEAD + D_TRACK + 1)` | Per-window normalization removes absolute amplitude; not tested |
| loss | `contract.nb_nll`, mean over masked bins; no peak weight; no y clamp | No bound, but weak pressure on rare peaks: the learned NB size n at the top predicted bins was 0.9-3.0 in imputation (sd ≈ 0.6-1 × mu), and the top 0.01 % of bins are 0.01 % of the masked bins that the loss averages |
| sampling | `dataset.py` lines 961-962: chromosome by length, start uniform, genome mask ≥ half valid; no `train_regions` | Peak windows are neither over- nor under-sampled |
| targets | `train_halves pairs`: kind 2/3 targets read the pr2 half at depth 0.5; no capping or thinning of targets | No cap. Training targets are half-depth, so their counts are smaller still |

## Cause I believe

The hypothesis as stated is **mostly refuted**. The NB head, the add-back and s do not form a saturating map. When the input holds the peak, the model reproduces folds above 100 at the replicate ceiling (result 4). On validation there is no general compression (B median 0.97 over 43 targets, with both signs).

What I believe instead, with moderate confidence: in imputation, the model outputs a peak height near the typical fold of its training targets for that assay. This is shrinkage toward the training prior, learned from targets that are about 2-4 times less sharp than the blind targets. Nothing in the inputs or the prompt C′ tells the model that a blind target is sharper (36 of 51 blind antibodies are unknown; 100 bp paired-end histone targets are 8 of about 1,800 training rows). So the blind peak assays come out 2-6 times too flat at the top (B 2.3-5.6), while the rank order holds. A mild in-distribution version exists on H3K4me3 (B 1.35-1.63 on training and validation targets). The input clip at |z| = 30 is a second, smaller bound: it costs 14-44 % of the top 0.01 % when the target's own track is an input, and nothing in pure imputation.

The pre-stated expectation, checked: (1) met as stated (A top 0.1 % median 0.48 on 43 validation targets, 0.53 on 3 training targets), but A is not a calibration test and the replicate ceiling there is 0.65-0.90. (2) Partly met: the input clip bounds the input; nothing bounds mu.

Evidence against my reading:
- Validation has only 3 targets per assay and 1 DNase-seq target. The training probe has 3 targets, all on chr21.
- I did not separate "sharper truth" from "fewer inputs" on blind. The C38 probe shows that few inputs alone give low A but B < 1, which is not the blind peak-assay pattern; that supports a sharpness shift, but it is one target.
- The log1p Average path and GroupNorm were not tested. Either could limit the fold in imputation; only a retrain can tell.
- The clip effect on the blind deep paired-end inputs is unmeasured.

## Training or architecture change it implies

1. **Anchor the output on the Average's shape (architecture, recommended).** Today the add-back centres mu on a flat per-track mean s·l_a, so in weak-input imputation every peak must be built by the network, and it shrinks to the training fold. Make the Average a multiplicative baseline instead: mu = s·k_a·avg_norm(bin)·exp(eta), with eta the learned log-ratio (zero-initialised). The quantile map onto the Average (`../calib/CALIB.md`, 1st of 26 on MOESM2) indicates that the Average's value distribution is close to the blind truth's; this change would make the Average's shape the default and let the network learn deviations. I did not measure the Average's fold in count units.
2. **Remove the hard input clip.** Replace `clamp(±30)` by a smooth, unbounded squash (for example asinh of z) or raise it above any observed fold (about 1,000). Cheap; it matters for correction, denoising and deep inputs.
3. **Train on sharper targets.** Upweight the deep, long-read, paired-end rows (and DNase-seq paired-end base views) as targets, or add their sharpness as a prompt covariate (FRiP is in the tables, but `qc_on_input` is false and a blind target's FRiP comes from its own reads, so the second option needs a ruling).
4. **Put weight on peak heights in the loss.** The existing arms `loss_bin_equal`, `loss_shape_weight` and `loss_multiscale` (`losses.py`) do this.

How to test cheaply, in order:
1. CPU, no new prediction: run `calib_curve.py` and `dynrange.py` on the validation counts of any stage-3 loss arm or transform arm that already has validation predictions. A change that moves validation H3K4me3 B (1.63) toward 1 and the predicted fold (24) toward the observed (47) is a candidate.
2. CPU, chr21: retrain nothing; rerun `train_fit_probe.py` with a raised clip on the C38 and C24 same-track arms at other clip values to price change 2.
3. Short retrain (needs the PI's yes): change 1 at the recipe's 160k windows, then this report's B and fold on the 43 validation targets and 3 training probes, before any blind pass.

## TL;DR

On blind peak assays (H3K4me3, H3K27ac, DNase-seq, ATAC-seq) miniCANDI ranks the top bins right but predicts them 2-6 times too low after total normalization (calibration ratio B 2.3-5.6; predicted fold 37-50 against an observed 151-344). Two methods agree. On validation and on training targets the same effect is mild (H3K4me3 B 1.35-1.63) and not general (median B 0.97 over 43 validation targets). With the target's own view as input, the model reaches the replicate ceiling, so the NB head and transform do not saturate. The input Pearson clip at |z| = 30 is the only hard bound; it matters only when the target's own track is an input. The cause is shrinkage toward the training targets' peak sharpness in imputation, and the blind targets are 2-4 times sharper. The implied change is to anchor mu on the Average's shape (a multiplicative baseline) and to remove the hard input clip; a CPU check of existing loss and transform arms with `calib_curve.py` should come first.
