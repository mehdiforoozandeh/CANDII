# Iterative refinement in miniCANDI: search for a lead on Solar (2026-12-25)

Branch `exp/t434-iter-leads` (cut from `exp/t434-iter`). Solar folder `/project/compbio-lab/mfa76/t434_iter`: code in `code_leads/`, runs in `runs/`, scores in `out/pL_*.json` (trainings) and `out/pLE_*.json` (evaluation only), logs in `logs/t434_i_L*`.
Every number below is a proxy number: sampled windows of chr21, negative-binomial negative log-likelihood (NLL) per 25 bp bin, 45 validation targets, dataset version eic_v1_7_acc34of34. No blind track was read. Lower NLL is better.

## 1. Terms
- Pass: one forward call of the model. Pass 2 reads the prediction of pass 1 in 3 extra input channels per track (the self-conditioning model of `tools/minicandi/selfcond_head.py`).
- chr21 pilot: 4,000 training steps (32,000 windows) on the first 70% of chr21, scored on 96 windows of the last 30%.
- chr1 pilot: 8,000 steps (64,000 windows) on chr1, scored on 96 windows of the whole chr21.
- Equal-compute bar: the plain model trained on as many more windows as the arm costs (twice for 2 passes with gradient, three times for 3).
- Within-model paired error: the standard error over targets of the difference between two pass counts of one checkpoint. It is 0.001 to 0.003.
- Between-model paired error: the standard error over targets of the difference between two checkpoints. It is 0.010 to 0.031 on the chr21 pilot (section 3). The bar of this search uses this error, because the bar compares two checkpoints.
- Assay groups: accessibility (ATAC-seq, DNase-seq; 3 targets), narrow histone marks (23 targets), broad histone marks (19 targets; `contract.BROAD_HISTONE`).

## 2. The loop and its measured step times
| step | wall time | note |
|---|---|---|
| change the head, laptop smoke and 25 unit tests | 30 s per run | `tests/test_minicandi_iterative.py` |
| sync to `code_leads/` and submit | under 1 min | rsync |
| queue wait | 0 to 20 min | 3 GPUs for this line; a fourth is used by another line of ours |
| train, chr21 pilot | 630 to 682 s (passes without gradient), 906 s (3 passes with gradient) | 9 loader workers on 6 CPUs |
| score, 45 targets | 223 s (1 spec) to 572 s (5 specs) | |
| read | under 1 min | `tools/t434/iter_leads_read.py` |
One cycle is 15 to 25 minutes. The limit of the loop is the resolution of the proxy, with time second: the paired difference between two checkpoints has a standard error of 0.010 to 0.034 NLL, so an arm must be about 0.04 better to pass on 2 seeds. One error cost 30 minutes: the first comparison used baseline files scored on 400 windows against arms scored on 96, which showed a false loss of 0.05 to 0.07; the baselines were then scored on the same 96 windows.

## 3. Free checks on existing checkpoints
All files are in `solar:/project/compbio-lab/mfa76/t434_iter/out/`. Reader: `tools/t434/iter_leads_read.py [--metric M] [--ref "<run>/<seed>|<spec>"] FILES`.

### 3.1 The chr1 pilot, complete (45 targets, both seeds; `pB_c1_*.json`)
| model | seed | NLL pass 1 | change at pass 2 (se) | change with the wide request at 2 passes (se) |
|---|---|---|---|---|
| plain | 0, 1 | 1.3647, 1.3663 | - | - |
| self-conditioning | 0 | 1.3759 | +0.0004 (0.0006) | +0.0053 (0.0132) |
| self-conditioning | 1 | 1.3734 | -0.0016 (0.0017) | +0.0249 (0.0099) |
| no uncertainty channel | 0 | 1.3736 | +0.0001 (0.0004) | +0.0208 (0.0135) |
| no uncertainty channel | 1 | 1.3617 | -0.0014 (0.0013) | +0.0840 (0.0695) |
Reading: with 64,000 chr1 windows the pass-2 gain on imputation is zero in 4 of 4 checkpoints. The wide request at evaluation (each pass also requests the cell's other missing assays) is not a gain: it is +0.005 to +0.084 on chr1, and on the chr21 pilot it is -0.0061 (0.0171) and +0.0091 (0.0121) for the two seeds of the self-conditioning model (`pB_c21_sc_s*.json`). The earlier figure of about -0.007 was one seed inside its own error.

### 3.2 Per assay group (same files)
The pass-2 change of the self-conditioning model on the chr21 pilot, seeds 0 and 1: accessibility -0.031 (0.027), -0.015 (0.003); narrow marks -0.0037 (0.0015), -0.0051 (0.0015); broad marks -0.0016 (0.0019), -0.0023 (0.0030). On the chr1 pilot every group is within 2 standard errors of zero, except broad marks of seed 0 at +0.0017 (0.0006). No group hides a gain. The 3 accessibility targets carry most of the between-model noise (their standard error is 0.1 to 0.4).

### 3.3 Coarse scale (job 532459, `pLE_c21_impute.json`; chr21 pilot checkpoints, 96 windows)
NLL of block sums (the sizes and means of the bins of a block are added; an approximation). Pass-2 change of the self-conditioning model, seeds 0 and 1: 1 kb blocks -0.289 (0.096) and -0.170 (0.072) on levels of 13.9 and 12.6; 5 kb blocks -1.28 (0.40) and -0.90 (0.37) on levels of 46.2 and 40.1. That is 2% to 3% of the level, against 0.25% at 25 bp, and above 2 within-model standard errors in both seeds. Against the plain model with twice the windows at 5 kb the same checkpoints are +1.3 (2.6) and -1.4 (2.4): no gain above the between-model error. Fed-back predictions on the plain models (no training for it) are worse at every scale.
Reading: the second pass mostly corrects the regional level of the prediction. It is a within-model effect only. It was not measured on chr1-trained checkpoints at coarse scale.

### 3.4 Denoising proxy (jobs 532460 and 532505; `pLE_c21_denoise.json`, `pLE_c1_denoise.json`)
The target enters as a binomial half and the other half is scored (decision L5). Pass-2 change in NLL:
| checkpoint | seed 0 | seed 1 |
|---|---|---|
| self-conditioning, chr21 pilot | -0.0153 (0.0021) | -0.0042 (0.0009) |
| self-conditioning, chr1 pilot | -0.0091 (0.0014) | -0.0066 (0.0009) |
| no uncertainty channel, chr1 pilot | -0.0027 (0.0005) | -0.0058 (0.0008) |
| plain model with fed-back predictions, chr1 pilot | +0.0267 (0.0057) | +0.0038 (0.0039) |
Levels on the chr1 pilot at 2 passes: self-conditioning 1.4498 and 1.4365; plain model 1.4584 and 1.4223 (values on the 42 targets common when read; the pass-2 rows above are on 45).
Reading: on denoising the pass-2 gain does not vanish with more training data, unlike on imputation (section 3.1), and it is above 4 within-model standard errors in 6 of 6 checkpoints. It is 0.2% to 0.7% of the level, and the levels of the self-conditioning and plain models differ by -0.009 and +0.014, so it is not a gain over the plain model above the seed spread. Limits: the pilots were trained without the pseudo-replicate halves (`train_halves` is dropped), so a half-depth copy of the target is not a trained input; on the chr21 pilot the plain model with twice the windows is 0.08 to 0.21 worse than the plain model on this proxy, so the proxy is not stable between checkpoints. At 5 kb blocks the pass-2 change on denoising is zero (+0.02 (0.02), -0.004 (0.024)).


## 4. Arms trained
All arms: chr21 pilot, 1 M parameters, seeds 0 and 1, scored on 96 windows (the earlier files `pB_c21_*.json` used 400 windows; they are not comparable with these, and the baselines were scored again on the 96 windows in `pLE_c21_impute.json`). The plain model rerun through the new job script (jobs 532541, 532542) reproduced the stored plain checkpoint to 4 decimals (2.0419, seed 0), so the new script and the old one give the same model.
Levels of the baselines (NLL, seeds 0 and 1): plain 2.0419, 2.0095; twice the windows 2.0223, 1.9963; three times the windows 2.0066, 1.9955 (jobs 532468, 532469).

| arm (config in `tools/minicandi/configs/t434/iter/`) | read at | cost in plain steps | jobs | NLL seed 0, seed 1 | difference to the bar, seed 0 (se) | seed 1 (se) | verdict |
|---|---|---|---|---|---|---|---|
| self-conditioning (existing checkpoints) | 2 passes | about 1.35 | 532459 | 2.0229, 2.0088 | +0.0006 (0.0170) | +0.0124 (0.0152) | no lead |
| wide recycle in training (`scwidetr`) | 2 passes, wide request | about 1.35 | 532455, 532456 | 2.0057, 2.0085 | -0.0166 (0.0230) | +0.0122 (0.0154) | no lead |
| wide drafts, narrow last pass (`scwn`) | 2 passes, wide drafts | about 1.35 | 532482, 532483 | 2.0295, 2.0134 | +0.0072 (0.0148) | +0.0170 (0.0159) | no lead |
| the same form at evaluation only, existing self-conditioning checkpoints (spec `wide=2`) | 2 passes | 0 | 532480, 532481 | change against plain 2 passes: chr21 +0.0021, +0.0002; chr1 +0.0005, +0.0011 | - | - | no effect |
| ordered imputation (`scorder`) | 3 steps | 3 | 532457, 532458 | 2.0343, 1.9950 | +0.0277 (0.0218) against three times the windows | -0.0005 (0.0172) | no lead |
| low-dimensional draft, weight 1 (`sccode8`) | 2 passes | 2 | 532466, 532467 | 2.0242, 2.0409 | +0.0019 (0.0338) | +0.0446 (0.0154) | no lead; worse in seed 1 |
| low-dimensional draft, weight 0.1 | 2 passes | 2 | 532506, 532507 | 2.0092, 2.0705 | -0.0131 (0.0285) | +0.0742 (0.0309) | no lead; worse in seed 1 |
The bar is the plain model with twice the windows of the same seed, except for ordered imputation (three times). The difference is paired over the 45 targets.
Within-model pass-2 change of the two wide forms: `scwidetr` with the wide request -0.0092 (0.0033) and -0.0083 (0.0082); `scwn` -0.0027 (0.0013) and -0.0028 (0.0013). The plain pass-2 change of the same checkpoints is -0.0024 and -0.0025 (`scwidetr`), -0.0042 and -0.0027 (`scwn`).
No arm beat the bar by 2 standard errors in any seed, so no arm was repeated on the chr1 pilot.

## 4b. Conclusions
1. No lead. Four families were tested (free checks; the wide recycle in 3 forms; ordered imputation; a low-dimensional draft at 2 weights). None beat the equal-compute plain model on the chr21 pilot.
2. The reading "recycling the model's own output on the same inputs adds no information" held in every test. The arms that route more of the model's own imputations into the loop (wide, ordered, code) did not change it.
3. The chr21 pilot cannot resolve the effects in play. The between-model paired error is 0.010 to 0.034 and the plain model gains only 0.02 from twice the windows and 0.00 to 0.02 more from three times. Every within-model pass-2 effect is under 0.01. A lead on this proxy would need an effect of about 0.04, or about 10 seeds per arm.
4. Two within-model signals survive and are small: the second pass corrects the regional level (2% to 3% of the block NLL at 1 to 5 kb on the chr21 pilot), and on the denoising proxy the pass-2 gain persists on chr1-trained checkpoints (-0.007 to -0.009). Neither is a gain over the plain model at equal compute.
5. Not tested, and the one design left that changes the information in the loop: a draft made from the flanking windows (a wider genomic context), read by the pass on the centre window. A config-only probe comes first: the plain model at 2,048 bins of context against 1,024 at equal compute. It needs a scorer that pairs the two on the same regions.

## 4c. Not verified
- Coarse-scale and group reads were not made on chr1-trained checkpoints for the new arms (none was trained on chr1).
- The denoising proxy uses an input the pilots were not trained on (section 3.4).
- The block NLL treats bins as independent.
- The new head code has a laptop smoke test and the 25 existing unit tests pass; no new unit test and no `golden.py` check were run.
- Nothing here was scored on a board; all numbers are proxy numbers.

## 5. Decisions
| id | date | choice | options | reason |
|---|---|---|---|---|
| L1 | 2026-12-25 | The bar uses the between-model paired error with the same seed on both sides. | within-model error (0.001 to 0.003); between-model error | The bar compares two checkpoints. The within-model error applies only to two pass counts of one checkpoint. A model of the self-conditioning family and the plain model of the same seed share their initial weights. |
| L2 | 2026-12-25 | Ordered imputation uses 3 fixed classes: accessibility and control, narrow marks, broad marks. Each track's output comes from its own step, so the usual loss supervises every step. | confidence order; one assay per step; 3 classes | 3 steps keep the cost at 3 passes; the classes are those of `contract.assay_class`. |
| L3 | 2026-12-25 | The low-dimensional draft is 8 channels per 200 bp, taken from the decoder features of pass 1, supervised by the mean squared error on log1p of the block means of every observed track; pass 2 reads it after the stem. | a code supervised by a segmentation; principal components of the Average | No external target is needed, and the diff is 3 linear maps. |
| L4 | 2026-12-25 | Coarse scores use block sums of 40 and 200 bins (1 kb and 5 kb) on the first 1,000 bins of a window. | 32 and 256 bins | The window is 1,024 bins; 40 and 200 match the scales named in the brief. |
| L5 | 2026-12-25 | Denoising proxy: the target enters as a binomial half (p = 0.5) at half depth, and the complement half is scored at half depth. | the stored pseudo-replicate halves | The halves are independent given the rate and need no extra file on Solar. |
| L6 | 2026-12-25 | After the wide recycle in training lost 0.05 to 0.07 NLL, one more form was added to the same family: wide drafts with a narrow last pass. | stop the family; add the form | A widened last pass changes the pooled output condition that steers the decoder skips (`unet.py`, `g_out` is the mean over requested tracks). The loss could come from that side effect and not from the recycled content. The bar is unchanged. |
| L7 | 2026-12-25 | New jobs ask 6 CPUs, 40 GB and 3 h, and keep 9 loader workers. | 5 workers | The training stream does not depend on the worker count (`train.py`: batch k has its own generator). |
| L8 | 2026-12-25 | Arms are compared with baselines scored again on the same 96 windows (`pLE_c21_impute.json`), not with the stored `pB_c21_*.json`. | score the arms again on 400 windows | The stored files used 400 windows; the level differs by about 0.05. Scoring 6 old checkpoints once was cheaper than scoring every new arm again. |
| L9 | 2026-12-25 | The low-dimensional draft was run once more at weight 0.1. | stop at weight 1 | One cheap repeat; the draft loss was 0.15 against a main loss of 1.2, so the weight was not expected to matter, and it did not. |
| L10 | 2026-12-25 | Stop after four families; the wider-context draft was not built. | build it in the remaining time | The stop rule of the brief; the arm needs a loader change for flanking windows and a paired scorer. |

# Round 2 (2026-12-25, evening): the chr1 pilot as the proxy

## R1. Resolution of the chr1 pilot, written before any round-2 arm was read
Scorer of this round: 200 regions of 2,048 bins of chr21 (400 windows of 1,024 bins), the same regions for every file (`iter_pilot.py --region-bins 2048 --windows 200`), 45 targets. Files: `out/pLE2_c1_r400.json` (stored plain checkpoints, job 532592), `out/pL_c1_base2x_s{0,1}.json` (plain, 128,000 windows, jobs 532588 and 532589).
| pair | mean difference in NLL | paired standard error over 45 targets |
|---|---|---|
| plain seed 1 minus plain seed 0, 400 windows | +0.0061 | 0.0121 |
| the same two checkpoints, 96 windows (`pB_c1_base_s*.json`) | +0.0016 | 0.0125 |
| twice the windows minus plain, seed 0 | -0.0163 | 0.0133 |
| twice the windows minus plain, seed 1 | -0.0175 | 0.0074 |
| twice the windows, seed 1 minus seed 0 | +0.0048 | 0.0119 |
| mean of 2 seeds, twice the windows minus plain | -0.0169 | 0.0089 |
Levels: plain 1.3184, 1.3244; twice the windows 1.3021, 1.3069.
Resolution (twice the paired standard error): 0.024 for one checkpoint against one checkpoint (range 0.015 to 0.027), and 0.018 for a 2-seed mean against a 2-seed mean. It is not near 0.01.
- More windows do not help: 400 windows gave 0.0121 against 0.0125 at 96. The error comes from the targets (the largest single-target difference between two seeds is 0.35 NLL), not from the windows. Without the 3 accessibility targets the error is 0.006 to 0.012.
- The small spread of the seed means (0.0016 at 96 windows) was luck of the mean; the per-target differences are large.
- To reach 0.01: the error falls with the square root of the seeds averaged on each side. (0.0125 / 0.005) squared is about 6, so 6 seeds per arm and 6 seeds of the bar. Cost: about 0.5 GPU-hour per plain 64,000-window seed and 0.8 per 128,000-window seed, so about 5 GPU-hours once for the bar and 3 to 5 per arm; 2 to 3 hours of wall time on 4 GPUs per arm.
- Consequence for this round: the chr1 pilot is used as asked, with 2 seeds, and it can show only an effect above about 0.025 per seed. The gain of twice the windows itself (-0.017) is under that.
Cycle time on the chr1 pilot: train 64,000 windows 13 to 17 min (128,000 windows 35 min; 2,048-bin context at 32,000 windows 12.5 min), score 400 windows 7 to 8 min, queue 0 to 30 min.

## R2. Arms of round 2 (chr1 pilot, 2 seeds, scorer of R1, 45 targets, NLL)
The bar is unchanged: better than the equal-compute plain model by more than twice the paired standard error, in both seeds.

### R2a. Context probe (config only; jobs 532590, 532591; `out/pL_c1_ctx2048_s*.json`)
Plain model at 2,048 bins of context and 32,000 windows (the same bins seen as 1,024 bins and 64,000 windows).
| comparison | seed 0 (se) | seed 1 (se) |
|---|---|---|
| level, 2,048 bins | 1.3287 | 1.3275 |
| minus plain at 1,024 bins, equal bins seen (1.3184, 1.3244) | +0.0103 (0.0094) | +0.0030 (0.0074) |
| minus plain with twice the windows (1.3021, 1.3069) | +0.0266 (0.0112) | +0.0206 (0.0105) |
| broad marks only, minus plain at 1,024 bins | +0.0134 (0.0202) | -0.0034 (0.0132) |
Read on 39 targets while the stored file was still being scored, at 5 kb blocks: -1.0 (2.1) and -3.3 (1.7) on a level of 28. Verdict: no gain from twice the context at equal compute on this pilot.

### R2b. Flanking-window draft
Skipped, as the brief says: (a) is null.

### R2c. Self-conditioning trained with the denoising task (jobs 532593 to 532598; `out/pL_c1h_*.json` and `*_denoise.json`)
All 6 models keep `train_halves: pairs` and read the complete dataset copy (`root_full`), chr1 only. Plain 64,000 windows, self-conditioning 64,000 windows, plain 128,000 windows.
| quantity | seed 0 | seed 1 |
|---|---|---|
| imputation: plain, self-conditioning at 2 passes, plain twice the windows | 1.3412, 1.3508, 1.3450 | 1.3028, 1.2965, 1.2995 |
| imputation: self-conditioning at 2 passes minus plain twice the windows | +0.0057 (0.0166) | -0.0030 (0.0089) |
| imputation: pass 2 minus pass 1, same checkpoint | -0.0015 (0.0009) | -0.0009 (0.0004) |
| denoising: plain, self-conditioning at 2 passes, plain twice the windows | 0.9666, 0.9736, 0.9667 | 0.9528, 0.9468, 0.9522 (37 targets when read) |
| denoising: self-conditioning at 2 passes minus plain twice the windows | +0.0069 (0.0086) | -0.0053 (0.0068) |
| denoising: pass 2 minus pass 1, same checkpoint (45 targets) | -0.0002 (0.0003) | -0.0001 (0.0002) |
Verdict: no lead. Once the model is trained on the denoising task, the pass-2 gain on denoising is zero. The gain seen in round 1 (-0.0091, -0.0066) was a second pass repairing a task the checkpoint had never been trained on. Training with the halves lowers the denoising NLL of every model from about 1.44 to about 0.96, in one pass.
Side result: with the halves in training, twice the windows gave the plain model nothing on either task (-0.0038 and +0.0033 on imputation the other way round: plain minus twice the windows).

### R2d. Arm of my own choice
None was run. No result of this round opened one: both the context probe and the trained-denoising arm are null inside the resolution.

## R3. Conclusions of round 2
1. No lead on the chr1 pilot.
2. The chr1 pilot resolves 0.024 per checkpoint pair (0.018 for 2-seed means). Every effect measured in this round is under it. The equal-compute step itself (twice the windows) is worth 0.017 without the halves and 0.00 with them.
3. The within-model pass-2 effect is now small or zero in every trained setting: imputation -0.001 to -0.002, denoising 0.000.
4. A search for effects of this size needs about 6 seeds per arm and per bar on this pilot (R1), or the boards on Fir.

## R4. Decisions of round 2
| id | date | choice | options | reason |
|---|---|---|---|---|
| L11 | 2026-12-25 | One scorer for the round: 200 regions of 2,048 bins, each model predicting a region in its own windows. | score each model on its own window grid | Models with 1,024 and 2,048 bins of context are then scored on the same bins. |
| L12 | 2026-12-25 | The context probe uses 32,000 windows of 2,048 bins, batch 8. | 64,000 windows against the twice-the-windows bar | The brief asks for equal bins seen; both comparisons are in the table. |
| L13 | 2026-12-25 | The trained-denoising arm reads the complete dataset copy, and has its own plain controls from the same copy. | add half files to the chr1 slices | The chr1 slices hold `counts.h5` only; the complete copy holds the halves. |
| L14 | 2026-12-25 | The denoising score stays the binomial half of round 1 (decision L5). | score the stored `pr1`/`pr2` halves | It keeps round 1 and round 2 comparable. |
| L15 | 2026-12-25 | No extra arm; no extra seeds. | 4 more seeds of the trained-denoising arm | The within-model pass-2 effect is zero to 4 decimals, which more seeds of the level cannot change. |
