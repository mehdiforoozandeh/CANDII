# Iterative imputation with miniCANDI: design, checks and where the results will be

Date: 2026-12-22. Branch `exp/t434-iter`. Ledger `JOBS.tsv`, dependencies `CHAIN.tsv`, cancelled jobs `CANCELLED.tsv`, decisions `DECISIONS.md` (I1 to I16), blind commands `BLIND_COMMANDS.txt`.

K is the number of forward passes at inference. K = 1 is the control in every comparison.

## 1. The variants

### 1.1 Fed-back predictions with the existing models (no training)
Code: `tools/minicandi/iterative.py`, switched on by the environment variable `MINICANDI_ITER` inside `registry.load_run`, so the three prediction paths use it unchanged.
The model first predicts the other missing assays of the cell. These predictions are then presented as inputs, at class-typical covariates (50 M reads), and the model predicts the target again. A prediction is never made with itself visible. The options are: the presented value is the mean or a random draw; all missing assays are filled at once (in two alternating halves) or the most confident fraction first; the target's own first prediction is also fed back; the depth of the presented fill.
Status: tested on Solar (section 3.1). Every arm was worse than one pass. Nothing was queued at full scale (decision I9).

### 1.2 Self-conditioning model (trained for iteration)
Code: `tools/minicandi/selfcond_head.py`, configs `tools/minicandi/configs/t434/iter/sc_{trainonly,trainval}.json`.
The model is the final recipe plus 3 extra input channels per requested track: the previous pass's depth-free prediction, its uncertainty (from the dispersion of the negative binomial), and a flag. The map from these channels starts at zero, so the model starts identical to the final recipe. In training, each step first runs 0 to 3 passes without gradient (probabilities 0.4, 0.3, 0.2, 0.1) and trains the last pass. This variant covers two of the PI's ideas: refinement by repeated inference, and feeding the predicted uncertainty back.
Status: queued at full scale on Fir (section 2).

### 1.3 Self-conditioning without the uncertainty channel
Configs `scnu_{trainonly,trainval}.json` (the uncertainty channel is zero). It is the ablation that tells if the uncertainty feedback matters. Status: tested on Solar (section 3.2) and queued at full scale on Fir (seeds 0 and 1, both twins, K = 1 and 2; results under the same folders with `scnu` in place of `sc`).

### 1.4 Not built
Diffusion (a different objective and sampler; no time for a tested build today) and one-assay-at-a-time training (the confident-first order of 1.1 is its inference-only form). Both are in decision I5.

## 2. What is queued on Fir
Variant: self-conditioning with the uncertainty channel. Seeds 0 and 1, train-only and train-plus-validation twin (4 trainings, each a trio of jobs that resume each other).
Scoring of the train-only models: validation board at K = 1, 2, 4 (both seeds, seed mean, alone and blended with the final ridge); board (4) (imputation, correction and calibration) at K = 1 for both seeds and at K = 2 for seed 0.
Count: 96 live jobs, 144 array tasks, cap 16,851 CPU-h (training 3,456). Job names start with `t434_i_`.

Where each result will be in January (Fir, `/scratch/mforooz/t434/iter`):
- trained models: `runs/sc_{trainonly,trainval}/seed{0,1}/` (`ckpt.pt`, `run.json` with `done: true`);
- validation board per K: `board/sc_k<K>/BOARDS.tsv`, and per entry `board/sc_k<K>/entry/<source>_<alone|blend>/board_validation.tsv`;
- board (4): `icc/score/sc_k<K>/seed<k>/scores.json`;
- logs: `logs/` (one appended file per job group).

## 3. What was tested
### 3.0 On the laptop
- `python tools/golden.py check`: 0 ULP against the parent branch (the base model does not move).
- `pytest tests/test_minicandi_iterative.py`: 8 passed. The tests cover: K = 1 equals a plain forward bit-exactly; pass counts per option; the predicted control is one plain pass; a self-conditioning model with one pass equals the final head bit-exactly with the same weights; the new map receives gradient; exact resume of training; the environment hook in `load_run`; the wide option.
- `build_check.py` in this folder: every config and option builds.
- `DRY_RUN=1 slurm/t434/submit_iter.sh ...`: the job lines and the CPU-h total.

### 3.1 Solar, fed-back predictions (proxy)
Proxy: 96 random windows of chr21 per validation target, 45 targets, 3 seeds of the final train-only model, counts at the target's own covariates. The proxy was not validated against the board. Seed sd of the one-pass level: NLL 0.0162, Pearson 0.0049.
Change against one pass, per seed (NLL, lower is better):
| arm | seed 0 | seed 1 | seed 2 |
|---|---|---|---|
| K=2, mean | +0.054 | +0.052 | +0.060 |
| K=4, mean | +0.066 | +0.079 | +0.087 |
| K=8, mean | +0.095 | +0.127 | +0.145 |
| K=2, random draw | +0.053 | +0.050 | +0.058 |
| K=4, confident first | +0.060 | +0.067 | +0.076 |
| K=2, own prediction fed back | +0.064 | +0.066 | +0.079 |
| K=2, fill depth e^21 reads | +0.025 | +0.015 | +0.037 |
| K=2, most confident quarter only | -0.002 | +0.015 | +0.010 |
Pearson fell in every arm and seed (K=2 mean: -0.010, -0.012, -0.011). Files: `solar:/project/compbio-lab/mfa76/t434_iter/out/pA_chr21_s{0,1,2}.json` and `pA2_chr21_s{0,1,2}.json`.
Reading: a model that never saw its own predictions as inputs treats them as measurements and becomes overconfident. More passes make it worse.

### 3.2 Solar, pilot trainings (proxy)
Trained 4,000 steps on the first 70% of chr21, scored on the last 30%, 34 common validation targets. NLL: baseline 1.960 and 1.914 (2 seeds); self-conditioning with uncertainty 1.941 at 1 pass, 1.935 at 2, no change at 4 or 8; without uncertainty 1.936 at 1 pass, 1.932 at 2. The 2-pass gain is paired within one model and is below the seed spread of the level, so it is a weak lead. Details and the longer pilots: decision I16. Files: `solar:/project/compbio-lab/mfa76/t434_iter/out/pB_c21_*.json` and `pB_c1_*.json`.

## 4. What is NOT verified on the cluster
- No full-scale self-conditioning training has run. The run folders, the resume across the trio and the 24 h limits are untested at scale. The pilot on Solar trained the same code for 4,000 steps on one chromosome.
- The chunked core arrays and the one-job sweepers (`slurm/t434/iter_sweep.sh`) were tested on the laptop with a dummy body only. The time limits (10(K+1) h per 5-track chunk, 60 h per sweeper) come from one measurement: one track at two passes took 1:55 to 2:49.
- The board (4) path with `MINICANDI_ITER` set was never run on a cluster.
- The file-count guard (`slurm/t434/iter_guard.sh`) was never triggered.
- The blind commands were never run, not even as a dry run.

## 5. How to read the K comparison
1. Open `board/sc_k1/BOARDS.tsv`, `board/sc_k2/BOARDS.tsv`, `board/sc_k4/BOARDS.tsv`. Compare the same entry (seed mean, alone; then blend) across K. K = 1 of the self-conditioning model is the control for iteration.
2. Compare `board/sc_k1` with the holiday baseline of the same recipe (`/scratch/mforooz/t434/holiday/board/base*/BOARDS.tsv`). This tells if training with recycling costs or gains at one pass.
3. The noise floor is the seed-to-seed difference at the same K (seeds 0 and 1 are scored separately as sources). A K effect smaller than that is a tie.
4. Board (4): compare `icc/score/sc_k2/seed0/scores.json` with `icc/score/sc_k1/seed0/scores.json`; the seed floor is `sc_k1/seed0` against `sc_k1/seed1`. Never compare absolute deltas between the validation and blind splits.
5. Only if K = 2 or K = 4 beats K = 1 above the floor on the validation board: ask the PI to register the looks in `BLIND_COMMANDS.txt`.

## 6. Model size (PI question, 2026-12-22)
Question: does the gain from self-conditioning grow with the number of parameters.
Solar pilot: the protocol of section 3.2 at parameter budgets 0.5 M, 1 M, 2 M and 4 M (config key `param_budget`; the width search does the rest), baseline and self-conditioning with the uncertainty channel, 2 seeds each. Files `solar:/project/compbio-lab/mfa76/t434_iter/out/pB_c21_p<budget>k_{base,sc}_s{0,1}.json`; read with `cmp.py` in that folder. Results: section 8.
Full scale on Fir (PI yes, 2026-12-22): self-conditioning at 4 M parameters (`sc4x`, seeds 0 and 1, both twins, validation board and board (4) at K = 1 and 2) and the same-size model without self-conditioning (`base4x`, seed 0 only, both twins, K = 1). The baseline has one seed because two did not fit the 27,000 CPU-h limit (18,647 + 6,047 = 24,694). Time limits are 1.5 times those of the 1 M chain: on the laptop CPU the 4 M model took 1.27 times the step time of the 1 M model (0.42 s against 0.33 s, batch 8, 1,024 bins). Results in January: `runs/`, `board/`, `icc/score/` as in section 2, with `sc4x_k<K>` and `base4x_k1`.
January comparison: `sc4x_k1` against `base4x_k1` separates self-conditioning from size; `base4x_k1` against the holiday baseline gives the effect of size alone; `sc4x_k2` against `sc4x_k1` gives the gain of the second pass at 4 M, to compare with `sc_k2` against `sc_k1` at 1 M.

## 7. Intermediate drafts (the chain-of-thought analogy)
PI framing (2026-12-22): "I'm seeing and looking at the self-conditioning idea as something similar to chain of thought in LLMs." The analogy: the model first writes an intermediate result that is easier than the final answer and is itself supervised, then reads it to write the answer.
All arms live in `tools/minicandi/selfcond_head.py` behind three config keys (default off; the base model does not move, golden check 0 ULP; 12 tests pass).

Arms built and running on Solar (protocol of section 3.2, 1 M parameters, 2 seeds, evaluated at 1, 2 and 3 rounds):
| arm (config in `tools/minicandi/configs/t434/iter/`) | what round 1 writes | what is supervised | candidate |
|---|---|---|---|
| `scfix` | the 25 bp prediction, always 2 rounds in training | last round only | control of the next three |
| `scdeep` | the 25 bp prediction | both rounds (deep supervision) | (d) |
| `sccoarse16` | 400 bp block means of the prediction | round 1 on 400 bp block sums, round 2 at 25 bp | (a) |
| `sccoarse64` | 1.6 kb block means | round 1 on 1.6 kb block sums, round 2 at 25 bp | (a) |
| `sclat` | the prediction and the decoder features (latent scratchpad) | last round only | (c) |
| baseline with twice the training windows | - | - | equal-compute control |
The supervised arms run both rounds with gradient, so one step costs about two baseline steps; the equal-compute control is the plain model trained on 64,000 windows against 32,000.
The coarse loss is the negative binomial likelihood of the block sums, with the block's mean as the sum of the bin means and its size as the sum of the bin sizes (an approximation: bins are treated as independent).

Arms designed, not built:
- (b) Biological order of assays. Round 1 predicts the anchor assays of the cell that are missing (accessibility, H3K4me3, H3K27ac) at class-typical covariates; round 2 reads them in the recycled channels and writes the dependent marks. The inference half exists (the wide option, section 3.2: it lowered NLL and lowered Pearson, untrained). The training half needs the loader to request anchors that are measured but hidden, so that round 1 is supervised. That is a change of the masking in `tools/minicandi/dataset.py`, which was not safe to make and test tonight.
- (c, supervised form) A low-dimensional chromatin-state code as the draft. It needs a target for the code (for example a segmentation or the first principal components of the training Average). Not started.

My ranking before the results, as intent: (a) coarse-to-fine first, because the gazing session found the model's largest gap to the ridge at 5 to 25 kb on broad marks and a supervised coarse draft targets that scale; then (d), which is nearly free once (a) exists; then (b), which has the clearest biology and the largest build cost; then (c), which has no supervised target yet.

How to read: for each arm, (1) the paired within-model change from round 1 to round 2 on the same targets; (2) the level at 2 rounds against the baseline with twice the windows; (3) for the coarse arms, the same two numbers at coarse scale are not computed by the proxy yet (it scores 25 bp bins only). Results: section 8.

## 8. Solar results (proxy; 4,000 training steps on the first 70% of chr21; 45 validation targets on the last 30%)
NLL at pass 1 and the paired change from pass 1 to pass 2 (standard error over targets). The seed spread of the baseline level is about 0.03 NLL.
| size | arm | seed | NLL pass 1 | pass-2 change in NLL | pass-2 change in MSE on log1p |
|---|---|---|---|---|---|
| 0.5 M | baseline | 0 | 1.959 | - | - |
| 0.5 M | self-conditioning | 0 | 1.969 | -0.0022 (0.0022) | -0.0045 (0.0014) |
| 1 M | baseline | 0, 1 | 1.978, 1.949 | - | - |
| 1 M | self-conditioning | 0 | 1.966 | -0.0046 (0.0022) | -0.0090 (0.0014) |
| 1 M | self-conditioning | 1 | 1.952 | -0.0046 (0.0015) | -0.0095 (0.0014) |
| 1 M | no uncertainty channel | 0 | 1.962 | -0.0041 (0.0014) | -0.0063 (0.0008) |
| 1 M | no uncertainty channel | 1 | 1.951 | -0.0030 (0.0012) | -0.0055 (0.0008) |
| 2 M | baseline | 0 | 1.981 | - | - |
| 2 M | self-conditioning | 0 | 1.980 | -0.0022 (0.0012) | -0.0065 (0.0012) |
| 4 M | baseline | 0 | 1.973 | - | - |
| 4 M | self-conditioning | 0 | 1.950 | +0.0004 (0.0006) | +0.0009 (0.0004) |
Reading (2026-12-22, one seed per new size):
- The second pass gives a small paired gain at 0.5 M to 2 M, in both seeds at 1 M, and none at 4 M. Passes beyond 2 change nothing.
- The gain is larger with the uncertainty channel (MSE gain about 1.5 times).
- No arm beats the baseline level by more than the seed spread.
- The pass-2 gain does not grow with size in this pilot. The baseline does not improve with size either at this training length, so the pilot is too short to answer the size question; the Fir pair (section 6) is the test.
Still running on Solar when this was written: seed 1 of each size, the draft arms of section 7, and pilots trained on chr1 (`pB_c1_*.json`, held behind the others; release with `scontrol release <id>` if still held). Read any of them with:
`ssh solar '/project/compbio-lab/mfa76/envs/t412/bin/python /project/compbio-lab/mfa76/t434_iter/gain.py /project/compbio-lab/mfa76/t434_iter/out/pB_c21_<arm>_s*.json'`
