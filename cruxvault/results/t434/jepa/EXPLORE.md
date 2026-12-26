# A JEPA variant of miniCANDI: search for a lead on Solar (2026-12-25)

Branch `exp/t434-jepa` (cut from `exp/t434-iter-leads`). Solar folder `/project/compbio-lab/mfa76/explore/jepa`: code in `code/`, runs in `runs/`, scores in `out/`, logs in `logs/`.
Every number in this file is a pilot number: training on chr1 only, 1 M parameters, scored on sampled regions of chr21, 45 validation targets, dataset version eic_v1_7_acc34of34. No blind track was read.

## 1. Terms
- JEPA: joint-embedding predictive architecture, i.e. a model trained to predict the latent of the hidden part of its input, where a slowly updated copy of the encoder writes that latent.
- Context pass: the usual forward of miniCANDI. The hidden assays of the window are missing tracks.
- Target encoder: an exponential moving average (EMA) of the online per-track input path, stem and count tower. It runs without gradient and only in training.
- Target latent: the bottom of the target encoder's count tower, one vector of 100 channels per 400 bp (16 bins), layer-normalised.
- Predictor: a 2-layer perceptron per 400 bp position. It reads the context pass's bottleneck features (after the transformer) and a linear embedding of the set of hidden tracks.
- Hidden unit: in training, a window hides whole assays of one cell (`dataset.py::plan`, `_masked_set`; the count loss reads them as kind 1). A second, smaller unit is a set of bins of a visible track (kind 3).
- Plain model: the final miniCANDI recipe with the measurement-model head (`tools/minicandi/mm_head.py`), no JEPA term.
- Collapse: the state where the latent has the same value for every input. Its diagnostics here are the per-channel standard deviation and the effective rank (participation ratio of the covariance spectrum) of the latents.

## 2. Expectation, written before any result
1. Prior: the 25 bp negative-binomial negative log-likelihood (NLL) will not move beyond the resolution of the pilot (0.024 for one checkpoint against one, 0.018 for 2-seed means). Reason: the count loss already supervises every hidden assay at every bin. The JEPA term adds no new information; it adds a second target for the same hidden assays, at 400 bp, with less read-sampling noise.
2. If JEPA helps, the gain should show in two places. (a) Broad histone marks at 1 kb and 5 kb blocks, because a 400 bp latent target is smoother than counts and the plain model is weak there. (b) Targets with few input assays (thinned inputs), because a predictor that must name the latent of hidden assays from a small context is pushed to use the sequence and the Average input. The check of (b) needs the shared scoring kit.
3. JEPA pretraining followed by a count phase is expected to lose to the plain model at equal windows, because half of the windows carry no count loss and the decoder is untrained in that half. The frozen-encoder form is expected to be clearly worse than the plain model; its size tells how much count information the JEPA latent holds.
4. Collapse is not expected in the auxiliary form, because the count loss keeps the encoder informative. It is possible in the JEPA-only phase.
5. A lead is: better than the plain model at equal training compute by more than the resolution, on 6 seeds, on NLL or on the aggregate challenge rank, under full or thinned inputs.

## 3. Forms
| form | arm | what differs from the plain model |
|---|---|---|
| A. auxiliary loss | hidden-assay target | loss = count loss + 1.0 x smooth L1 between the prediction and the target latent; the target encoder reads only the assays hidden in the window (no Average, no sequence) |
| A. auxiliary loss | full-cell target | the same; the target encoder reads the visible inputs, the hidden assays and the Average |
| C. coarser target | 3.2 kb target | the hidden-assay arm with the target latent and the context latent mean-pooled over 8 positions (3.2 kb) |
| B. pretraining | fine-tuned | 32,000 windows with the JEPA loss only (the count outputs are detached), then 32,000 windows with the count loss only, from those weights |
| B. pretraining | frozen encoder | the same first phase; in the second phase the encoder (input path, towers, fusion, transformer) is frozen, and the decoder and head train |
Code: `tools/minicandi/jepa_head.py` (a `model_file`; in evaluation mode its forward is the plain forward, checked equal on a synthetic batch). Config: `tools/minicandi/configs/t434/jepa/jepa_trainonly.json`. Job script: `slurm/t434/jepa_solar.sh`.
Scoring-time safety: the target encoder runs only when `model.training` is true, so no scored target can reach it. In training it reads `y_counts` of the training window only; the pilot configs train on training tracks only.

## 4. The loop
Decision of the loop: keep or drop one JEPA arm, by its NLL against the plain model at equal compute.
Steps (times to be measured in section 5): edit and laptop smoke -> rsync to Solar -> queue -> train 64,000 chr1 windows -> score 200 regions of 2,048 bins of chr21 on 45 targets (`iter_pilot.py`, the scorer of round 2 of `../iter/LEADS.md`) -> read.
Known from `../iter/LEADS.md`: train 13 to 17 min, score 7 to 8 min; the resolution limits the loop, with time second. Fix chosen before the first cycle: every arm and seed of a wave runs at the same time (6 jobs on the shared partition), so one cycle reads 3 arms.

## 5. Decisions
| id | date | choice | options | reason |
|---|---|---|---|---|
| J1 | 2026-12-25 | The target latent is the bottom of the EMA count tower (400 bp, 100 channels). | decoder features at 25 bp; the bottleneck after the transformer | It is the coarsest latent that depends on counts only. A 25 bp latent would keep the read-sampling noise that the target should filter. |
| J2 | 2026-12-25 | The main target view is the hidden assays alone, with the Average zeroed and no sequence. The full-cell view is a second arm. | full cell only | A target that also reads the inputs can be predicted from the shared inputs, which teaches nothing about the hidden assays. |
| J3 | 2026-12-25 | EMA rate 0.99, layer-normalised targets, smooth L1, weight 1. No variance term at the start. | rate 0.996; a variance or covariance term from the start | A run has 8,000 steps, so 0.99 gives a 100-step memory. The variance term is added only if the diagnostics show collapse. |
| J4 | 2026-12-25 | The pretraining form splits the windows 32,000 + 32,000, as two runs joined by `init_from`. | one run with a switch at mid-schedule | Equal total windows to the plain model; the second run has its own warm-up and learning-rate schedule. |
| J5 | 2026-12-25 | The frozen form freezes the encoder and trains the decoder and head. | train the per-track head only | The JEPA-only phase does not train the decoder, so a frozen random decoder would test nothing. |
| J6 | 2026-12-25 | All jobs go to the shared preemptible partition on 2080 Ti cards. | the lab node | The lab node was full with our other lines. The stored plain pilots also ran on 2080 Ti cards. |
| J7 | 2026-12-25 | The bar reuses the stored plain checkpoints of seeds 0 and 1 (`t434_iter/out/pLE2_c1_r400.json`, `pL_c1_base2x_s*.json`), after one plain rerun through the new job script reproduces seed 0. | train all plain seeds again | Training is deterministic for one seed (`../iter/LEADS.md` section 4). |

## 6. Measured loop (wave 1, jobs 532920 to 532925)
| step | wall time | note |
|---|---|---|
| edit, laptop smoke on synthetic tables | 1 min | 5 configurations; evaluation forward equal to the plain forward |
| rsync and submit | under 1 min | |
| queue | 0 min | 2080 Ti cards of the shared partition were idle |
| train 64,000 chr1 windows | 2,721 s on cs-gpu3; about 3,600 s on cs-venus-02 | the slowest step. The stored plain run took 1,008 s on the lab node. FLOPs per window are 1.052 times the plain model (112.8e12 against 107.2e12 for the run, `log.jsonl`), so the node is the cause: its loader shares CPUs with the jobs of our other lines |
| pilot scorer, 45 targets | 9 to 15 min | |
| shared kit, 45 targets, full and thinned inputs | 3.5 min per run | |
Fix applied from wave 2 on: 10 CPUs per job in place of 6, the kit run inside the training job, and the 6 slots always full. The node choice is not ours, so the training time stays the limit.
Training cost of the auxiliary arms for the equal-compute comparison: 1.052 times the plain model in FLOPs.

## 7. Results, wave 1 (2 seeds; forms A and C)
### 7.1 Pilot scorer (`out/c1_*_s{0,1}.json`; plain from `t434_iter/out/pLE2_c1_r400.json`, twice the windows from `pL_c1_base2x_s*.json`; reader `tools/t434/jepa_read.py --ref c1_base --groups`)
Difference to the plain model of the same seed, mean of 2 seeds, paired standard error over the 45 targets in brackets. Lower is better for NLL.
| arm | NLL at 25 bp (plain 1.3184, 1.3244) | NLL of 1 kb block sums (plain 9.28, 9.52) | NLL of 5 kb block sums (plain 27.94, 28.41) | Pearson of log1p at 5 kb |
|---|---|---|---|---|
| plain, twice the windows | -0.0169 (0.0089) | -0.56 (0.32) | -2.72 (1.42) | +0.0167 (0.0067) |
| A, hidden-assay target | -0.0042 (0.0086) | -0.50 (0.23) | -2.70 (1.08) | +0.0060 (0.0038) |
| A, full-cell target | +0.0041 (0.0085) | -0.12 (0.26) | -0.66 (1.26) | -0.0071 (0.0052) |
| C, 3.2 kb target | +0.0034 (0.0135) | -0.26 (0.27) | -1.63 (1.08) | +0.0073 (0.0077) |
Per seed, hidden-assay arm: NLL -0.0093 (0.0095), +0.0010 (0.0133); 5 kb -3.13 (1.84), -2.26 (1.11).
By assay group, hidden-assay arm, 5 kb block NLL: accessibility (3 targets) -12.9 (3.5); narrow marks (23) -1.42 (0.83); broad marks (19) -2.64 (2.11).
Reading: at 25 bp no arm differs from the plain model. The hidden-assay arm has a coarse-scale signal of the size of twice the windows (at 1.052 times the compute), 2.5 standard errors on the 2-seed mean, and most of it is in the 3 accessibility targets. Two seeds do not settle it. The full-cell target gives nothing, as decision J2 expected. The 3.2 kb target is not better than the 400 bp target.

### 7.2 Collapse diagnostics (job logs, lines `jepa:`)
| arm, seed 0 | target latent, per-channel sd (steps 750 to 7,750) | effective rank of the target latent, of 100 | effective rank of the context latent | JEPA loss at the end |
|---|---|---|---|---|
| A, hidden-assay target | 0.41 to 0.82 | 1.6 to 4.3 | 3.7 to 12.1 | 0.04 to 0.06 |
| A, full-cell target | 1.7 to 2.0 at the end | 3.4 to 5.1 at the end | 8.6 to 9.2 | 0.10 to 0.12 |
| C, 3.2 kb target | 0.36 to 0.56 at the end | 1.3 at the end | 2.4 to 2.7 | 0.05 |
No collapse to a constant: the target variance does not fall to zero. The latent is low-rank in every arm: 2 to 5 directions carry the variance of 100 channels. The target is therefore close to a regional level of the hidden assays, which agrees with a gain that shows only in block sums.

## 8. Results on the shared kit (the ruler for verdicts)
Kit: `/project/compbio-lab/mfa76/explore/evalkit` (`score.sh`, `rank.py`; its `REFERENCE.md` holds the plain-model table). Score files of this line: `explore/jepa/out/ek_<arm>_s<seed>.json`. Reader: `tools/t434/jepa_kit_read.py` (difference of seed means, paired over the 45 targets). Plain model: 5 seeds (`evalkit/out/plain_s{0..4}.json`). Twice the windows: 2 seeds (`plain2x_s{0,1}.json`).
Kit resolution for 5 seeds against 5 seeds (its 1-against-1 figure over the square root of 5): genome-wide correlation 0.0051 with full inputs and 0.0065 with thinned inputs; ln mse 0.056; NLL 0.024.
The rank is a position among these pilot entries and the training-average reference. It is not a position on the challenge board: no entrant validation prediction is on Solar.

### 8.1 Form A, hidden-assay target, 5 seeds (jobs 532920, 532923, 533070 to 533072; kit jobs 533069, 533153)
| measure | inputs | plain, 5 seeds | hidden-assay arm, 5 seeds | difference (paired se) | twice the windows, 2 seeds: difference (paired se) |
|---|---|---|---|---|---|
| genome-wide correlation | full | 0.5716 | 0.5743 | +0.0027 (0.0025) | +0.0190 (0.0037) |
| genome-wide correlation | thinned | 0.5586 | 0.5617 | +0.0031 (0.0029) | +0.0145 (0.0053) |
| ln mse | full | 0.2685 | 0.3127 | +0.0443 (0.0223) | -0.1598 (0.0411) |
| ln mse | thinned | 0.2356 | 0.2741 | +0.0385 (0.0226) | -0.0903 (0.0417) |
| Spearman correlation | full | 0.3429 | 0.3503 | +0.0074 (0.0045) | +0.0122 (0.0039) |
| NLL | full | 1.3197 | 1.3125 | -0.0072 (0.0059) | -0.0152 (0.0126) |
| NLL | thinned | 1.3416 | 1.3305 | -0.0110 (0.0120) | -0.0265 (0.0223) |
| CRPS | full | 0.9722 | 0.9649 | -0.0073 (0.0082) | -0.0301 (0.0201) |
Mean combined rank among 13 entries (5 plain, 2 twice the windows, 5 of this arm, the training average; `rank.py`): full inputs, this arm 7.27 (seeds 6.73, 6.91, 7.80, 7.64, 7.27), plain 7.45 (6.80, 7.47, 8.24, 7.11, 7.63), twice the windows 4.61; thinned inputs, this arm 7.08, plain 7.32, twice the windows 5.58.
Verdict: no lead. Every difference is inside the resolution. The sign is in favour of the arm on correlation, NLL and rank and against it on mse; the size is about one seventh of the effect of twice the windows, at 1.052 times the compute. The expectation of a larger gain under thinned inputs did not hold: +0.0031 against +0.0027.
CRPS split, as the quoting rule asks: oracle-scaled CRPS and scale error are in the score files; the CRPS difference is not resolved, so the split is not read.

### 8.2 Form A, full-cell target, 5 seeds (jobs 532921, 532924, 533154, 533155, 533180)
| measure | inputs | plain, 5 seeds | full-cell arm, 5 seeds | difference (paired se) |
|---|---|---|---|---|
| genome-wide correlation | full | 0.5716 | 0.5764 | +0.0048 (0.0026) |
| genome-wide correlation | thinned | 0.5586 | 0.5616 | +0.0030 (0.0019) |
| ln mse | full | 0.2685 | 0.2920 | +0.0235 (0.0205) |
| ln mse | thinned | 0.2356 | 0.2539 | +0.0183 (0.0190) |
| Spearman correlation | full | 0.3429 | 0.3465 | +0.0036 (0.0032) |
| NLL | full | 1.3197 | 1.3174 | -0.0023 (0.0040) |
| NLL | thinned | 1.3416 | 1.3347 | -0.0068 (0.0081) |
Verdict: no lead. The correlation gain with full inputs, +0.0048, is just under the 5-seed resolution of 0.0051 and is one quarter of the effect of twice the windows (+0.0190). The 2-seed read of section 8.4 (+0.0101) was the luck of seeds 0 and 1: plain seeds 0 and 1 alone are +0.0050 above the 5-seed plain mean.

### 8.3 Rank table, 18 entries (`out/rank_5seeds.md`; 5 plain, 2 twice the windows, 5 hidden-assay, 5 full-cell, the training average)
| entry | mean combined rank, full inputs (mean of seeds; seeds) | mean combined rank, thinned inputs |
|---|---|---|
| plain, twice the windows | 6.13 (5.64, 6.62) | 7.45 (6.91, 7.98) |
| A, full-cell target | 9.60 (8.56, 8.22, 11.40, 10.11, 9.69) | 9.62 (8.98, 9.00, 10.76, 10.16, 9.22) |
| A, hidden-assay target | 9.82 (9.11, 9.44, 10.73, 10.13, 9.71) | 9.60 (9.02, 9.36, 11.04, 9.49, 9.09) |
| plain | 10.11 (9.20, 10.24, 10.91, 9.93, 10.27) | 9.92 (9.89, 10.09, 10.11, 9.53, 9.96) |
| average of the training signal | 11.07 | 10.42 |
No JEPA checkpoint is at position 1 or 2: the two twice-the-windows plain checkpoints hold them under both input conditions. The JEPA arms are 0.3 to 0.5 rank better than the plain model on average; the spread between plain seeds is 1.7.

### 8.4 Form C, 3.2 kb target, 2 seeds (jobs 532922, 532925)
Against the 5 plain seeds: correlation +0.0048 (0.0025) full and +0.0039 (0.0033) thinned; ln mse -0.040 (0.025); NLL +0.0051 (0.0079). Plain seeds 0 and 1 alone give +0.0050 on the same comparison, so the arm is at zero against its own seeds. Verdict: no lead; not given more seeds, because it is not better than the 400 bp target on any measure.

### 8.5 Form B, pretraining, 2 seeds (jobs 533098, 533099; half-windows plain control 533199, 533200)
Difference to plain seeds 0 and 1 at 64,000 windows (paired se).
| arm | windows with count loss | correlation, full | correlation, thinned | ln mse, full | NLL, full |
|---|---|---|---|---|---|
| plain, half the windows (no pretraining) | 32,000 | -0.0231 (0.0045) | -0.0173 (0.0052) | +0.092 (0.022) | +0.0036 (0.0072) |
| JEPA only 32,000, then fine-tuned | 32,000 | -0.0326 (0.0060) | -0.0324 (0.0067) | +0.054 (0.028) | +0.0136 (0.0084) |
| JEPA only 32,000, then frozen encoder | 32,000 | -0.1112 (0.0223) | -0.0995 (0.0169) | +0.031 (0.053) | +0.3056 (0.0323) |
Verdict: negative. The fine-tuned model is not better than a plain model that simply skips the first 32,000 windows (correlation 0.5440 against 0.5534), so the JEPA-only phase transferred nothing to the count task. With the encoder frozen the model is far below the plain model and below the training-average reference (correlation 0.465 against 0.538).
Collapse diagnostics of the JEPA-only phase at step 4,000 (seeds 0, 1): target latent sd 0.88, 2.09; effective rank of the target latent 1.70, 1.07 of 100; of the context latent 2.22, 1.45; loss 0.017, 0.048. The latent did not go constant, and it fell to one direction. This is dimensional collapse, and it explains the frozen result. No remedy (covariance term) was run: the three forms were read, which is the stop rule.

### 8.6 Coarse scale, hidden-assay arm, 5 seeds against 5 plain seeds (pilot scorer; `out/c1_hid_s*.json`, `out/plain_s2to5.json` from job 533137, `t434_iter/out/pLE2_c1_r400.json`)
| measure | all 45 targets | broad marks (19) | accessibility (3) |
|---|---|---|---|
| NLL at 25 bp | -0.0072 (0.0059) | +0.0003 (0.0079) | -0.107 (0.037) |
| NLL of 1 kb block sums (plain 9.12) | -0.35 (0.24) | -0.05 (0.31) | -4.56 (1.58) |
| NLL of 5 kb block sums (plain 26.94) | -1.90 (1.18) | -0.49 (1.45) | -23.3 (9.0) |
| Pearson of log1p at 5 kb | +0.0105 (0.0067) | +0.0012 (0.0014) | +0.145 (0.069) |
Reading: the 2-seed coarse signal of section 7.1 shrank with 5 seeds to 1.6 standard errors over all targets. Broad marks do not move, so expectation 2(a) failed. The 3 accessibility targets (ATAC-seq and DNase-seq) keep a gain: the 5 kb block NLL per seed is 45, 61, 58, 34, 34 for the arm against 65, 67, 117, 53, 47 for the plain model (better in 5 of 5 seeds). It rests on 3 targets and on a block NLL that treats bins as independent, so it is a clue and not a result.

## 9. Verdicts and conclusions
| form | arm | seeds | verdict |
|---|---|---|---|
| A | hidden-assay target | 5 | no lead; all differences inside the resolution |
| A | full-cell target | 5 | no lead; correlation +0.0048 at a resolution of 0.0051 |
| C | 3.2 kb target | 2 | no lead |
| B | pretrained, fine-tuned | 2 | negative; no transfer from the JEPA-only phase |
| B | pretrained, frozen encoder | 2 | negative; dimensional collapse of the latent |
1. No JEPA form is a lead on this pilot, and none reaches the first position: the plain model with twice the windows stays first under full and thinned inputs.
2. The auxiliary forms are harmless and cheap (1.052 times the compute) and lean positive on correlation, rank and NLL by about one quarter or less of the effect of twice the windows. They lean negative on mse. A decision on such a size needs about 20 seeds per side or the full board.
3. The latent that the count tower offers as a target is low-rank (1 to 5 directions of 100). With a count loss beside it the latent stays informative; alone, it falls to one direction. The JEPA target here is close to a regional level, and the one place with a repeatable gain is the regional level of accessibility tracks.
4. Thinned inputs did not raise the JEPA effect.

## 10. Not verified
- Nothing was scored on a board, on a blind track, or genome-wide; the kit's rank is among pilot entries only.
- The accessibility clue rests on 3 targets.
- No covariance or variance remedy was run for the JEPA-only phase, and no weight other than 1 and no EMA rate other than 0.99 was tried.
- Plain seeds 2 to 4 were trained by a sister line from its own code copy with an identical config (`gaze3/arms/runs/plain`, compared by `diff` of `pilot_config.json`); they were not retrained here. The plain rerun planned in decision J7 was not run; the half-windows plain control did run through the new job script.
- The JEPA jobs ran on the shared partition (cs-gpu3, cs-venus-02) and the plain seeds on the lab node; both are 2080 Ti cards.
- `jepa_head.py` has a laptop smoke on synthetic tables; no unit test and no `golden.py` check were added.

## 11. Decisions after the first results
| id | date | choice | options | reason |
|---|---|---|---|---|
| J8 | 2026-12-25 | Jobs ask 10 CPUs. | 6 CPUs | Training fell from 2,721 s to 1,022 s for 64,000 windows; the loader was the limit on the shared nodes. |
| J9 | 2026-12-25 | Verdicts use the shared kit; screens read correlation, ln mse and rank; NLL is reported and not claimed. | the pilot scorer | Instruction of the coordinator; the kit resolves correlation with 1 to 2 seeds and NLL only with about 11. |
| J10 | 2026-12-25 | Both auxiliary arms got 5 seeds, against the 5 plain seeds that exist. | 6 seeds | Plain seed 5 had no kit score when the wave was planned; 5 against 5 pairs every seed. |
| J11 | 2026-12-25 | A plain run with 32,000 windows was added as the control of the pretraining form. | compare with the 64,000-window plain model only | It separates "pretraining helped less than count windows" from "pretraining did nothing". |
| J12 | 2026-12-26 | Stop after the three forms. No remedy arm for the collapse and no weight sweep. | one more cycle | The stop rule of the task; the auxiliary effect is under the resolution at 5 seeds. |
| J13 | 2026-12-25 | Three of my own jobs (533070 to 533072) were cancelled during a redundant thinned-input pilot score and replaced by one kit job (533153). | let them finish | The kit already scores thinned inputs; it freed 2 slots. |

# Round 2 (2026-12-26): repair the collapse, then read the forms again

## R1. Bar, written before any round-2 run was read
- Effective rank: the participation ratio of the covariance spectrum of a latent over the positions of one batch (8 windows x 64 positions of 400 bp, or 8 x 8 positions with the 3.2 kb pooling). It is printed every 250 steps for the raw target latent, the prediction, the context latent and the normalised target.
- A remedy works if, in the JEPA-only phase (32,000 windows, seed 0), the effective rank of the raw target latent is above 20% of its channels at the end of training (above 20 of 100 channels; above 3.2 of 16; above 6.4 of 32). The reading uses the mean of the last 3 printed steps, because one batch is noisy. Round 1 gave 1.1 to 1.7 of 100.
- With the 3.2 kb pooling a batch has 64 rows, so the rank cannot pass 63; the bar stays 20 of 100.
- A lead, as in round 1 with the kit as ruler: better than the plain model beyond the resolution on genome-wide correlation, the mse family or the combined rank, under full or thinned inputs, with no loss beyond the resolution elsewhere. Yardstick: the plain model with twice the windows.
- Expectation: the variance and covariance terms will raise the rank, because they act on it directly. A low-dimensional projection alone will not, because a linear map of a rank-1 latent is rank 1. A higher rank is not expected to turn pretraining into a gain over the plain model: the count loss already supervises every hidden assay.

## R2. Remedy screen (JEPA-only phase, 32,000 chr1 windows, seed 0)
| remedy | config keys beyond the base |
|---|---|
| a1, a2, a3: variance and covariance terms | `jepa_var_w`, `jepa_cov_w` = (1, 0.04), (5, 0.2), (25, 1); the terms act on the online count-tower bottom and on the prediction |
| b16, b32: low-dimensional target | `jepa_dim` 16 or 32 (online linear projector with an EMA copy), `jepa_norm` batch |
| c: full cell at 3.2 kb | `jepa_target` full, `jepa_pool` 8 |

## R3. Remedy screen, read (jobs 533225 to 533230; job logs `logs/jepa_r2_<remedy>-*.out`, lines `jepa:`)
Effective rank of the raw target latent / of the prediction, at 3 points and at the end (the last 3 printed steps; one batch each). JEPA loss at the end.
| remedy | channels | step 1,000 | step 2,000 | last 3 steps (3,500 to 4,000): target | last 3 steps: prediction | context latent, end | JEPA loss, end | bar (above 20%) |
|---|---|---|---|---|---|---|---|---|
| round 1, no remedy | 100 | - | - | 1.1 to 1.7 | not printed | 1.5 to 2.2 | 0.02 to 0.05 | fails |
| a1: variance 1, covariance 0.04 | 100 | 69.9 / 42.6 | 71.8 / 47.4 | 69.5, 70.3, 73.1 | 51.9, 48.7, 47.9 | 9.9 to 11.3 | 0.56 to 0.60 | passes |
| a2: variance 5, covariance 0.2 | 100 | 77.4 / 79.9 | 77.0 / 81.8 | 77.9, 77.5, 79.4 | 83.1, 82.7, 84.5 | 22.2 to 22.5 | 0.69 to 0.70 | passes |
| a3: variance 25, covariance 1 | 100 | 77.9 / 80.4 | 78.9 / 81.1 | 79.4, 78.3, 78.4 | 84.3, 83.4, 83.5 | 28.2 to 28.5 | 0.71 | passes |
| b16: 16 channels, batch norm | 16 | 1.7 / 1.7 | 1.5 / 1.7 | 2.1, 1.1, 2.7 | 3.0, 1.1, 2.5 | 2.1 to 5.2 | 0.11 to 0.15 | fails (bar 3.2) |
| b32: 32 channels, batch norm | 32 | 1.5 / 1.6 | 1.2 / 1.5 | 1.1, 2.0, 2.0 | 1.4, 2.6, 2.4 | 2.5 to 3.5 | 0.09 to 0.14 | fails (bar 6.4) |
| c: full cell, 3.2 kb | 100 | 1.3 / 1.4 | 2.9 / 3.1 | 2.1, 2.3, 1.9 | 2.6, 2.3, 2.2 | 2.2 to 2.6 | 0.006 to 0.011 | fails |
Reading: only the variance and covariance terms pass the bar, at every weight (70 to 79 of 100). The low-dimensional target and the coarse full-cell target stay at rank 1 to 3, as expected for a linear map of a rank-1 latent.
Caveat seen in the same lines: with the terms on, the JEPA loss is 0.56 to 0.71, against about 0.4 for a prediction that is constant on a unit-variance target. The prediction therefore explains little of the high-rank target. A high rank does not show that the target holds information about the hidden assays that the context can predict; the frozen-encoder readout tests that.
Decision J14 (2026-12-26): the forms are read again with the lightest working remedy, a1 (variance 1, covariance 0.04). Options: a2, a3. Reason: it passes the bar with the lowest JEPA loss, so its target is the most predictable of the three.
Decision J15: step (d) runs as complete pretraining-form jobs on seed 0 (loss weight 10 and 0.1, EMA rate 0.996, each on a1), with the fine-tuned and frozen-encoder readouts on the kit. Options: rank-only screens. Reason: the frozen readout measures the representation; the rank is only a proxy.
Decision J16: the jobs stay on 2080 Ti cards with 10 CPUs and read the data in place. Options: stage the data in node memory and move to L40S cards (a sister line measured 0.08 s per step that way). Reason: the 2080 Ti jobs of this line started at once and run at 0.13 s per step; a move to L40S would need new plain references on that card type.

## R4. Step (d) on remedy a1: EMA rate and loss weight (seed 0; jobs 533251, 533253, 533254, 533255)
Each job ran 32,000 JEPA-only windows, then 32,000 fine-tuning windows and a frozen-encoder readout of 32,000 windows. Rank is the effective rank of 100 channels at step 4,000 of the JEPA-only phase (one batch). Kit genome-wide correlation, full inputs / 3 input assays.
| setting | target rank | context rank | prediction rank | JEPA loss | fine-tuned gwcorr | frozen gwcorr | frozen nll |
|---|---|---|---|---|---|---|---|
| a1 (weight 1, EMA 0.99) | 73.1 | 9.9 | 47.9 | 0.555 | 0.5545 (seed 1: 0.5343) | 0.5139 / 0.4690 (seed 1: 0.4973 / 0.4724) | 1.4663 |
| loss weight 10 | 43.9 (35.6, 37.0, 42.2 at steps 1,000 to 3,000) | 14.4 | 12.5 | 0.325 | 0.5468 | 0.5395 / 0.5203 | 1.3936 |
| loss weight 0.1 | 80.7 | 22.3 | 85.3 | 0.697 | 0.5430 | 0.5164 / 0.4976 | 1.4314 |
| EMA rate 0.996 | 74.8 | 15.0 | 50.5 | 0.509 | 0.5606 | 0.5241 / 0.5063 | 1.3706 |
References on the same kit: plain model with 32,000 windows 0.5506, 0.5563 (seeds 0, 1); plain model with 64,000 windows 0.5798 / 0.5611 (seed 0), nll 1.3184; average training signal 0.5377; round-1 frozen readout 0.4806 / 0.4738.
Reading: every setting passes the rank bar. The frozen readout rose from 0.48 to 0.51-0.54, so the repaired target carries more signal. It stays below the average-training-signal reference in 3 of 4 settings and 0.04 to 0.07 below the plain model. The best frozen readout (loss weight 10) has the lowest rank of the four: rank and readout quality do not move together.

## R5. Pretraining then fine-tuning, with remedy a1 (2 seeds; jobs 533251, 533257; kit files `out/ek_r2v_ft_s{0,1}.json`, `ek_r2v_fz_s{0,1}.json`)
Paired difference from the plain model with 64,000 windows (seeds 0, 1), mean over 45 targets (standard error).
| arm | gwcorr full | gwcorr 3 inputs | nll full |
|---|---|---|---|
| pretrained 32,000 + fine-tuned 32,000 | -0.0322 (0.0047) | -0.0260 (0.0055) | +0.0139 (0.0109) |
| frozen encoder + 32,000 readout windows | -0.0710 (0.0171) | -0.0894 (0.0155) | +0.1214 (0.0157) |
The fine-tuned model (0.5545, 0.5343) is not above the plain model that skips the JEPA windows (0.5506, 0.5563). Verdict: negative, as in round 1. The repaired collapse did not turn pretraining into a gain at equal total compute.

## R6. Auxiliary loss with remedy a1 (kit; 64,000 windows; compute 1.052 times plain)
Paired difference from the plain seeds, mean over 45 targets (standard error over targets). Hidden-assay target: 6 seeds against 6 plain seeds (jobs 533256, 533332, 533340, 533412, 533413, 533534; plain seed 5 scored by job 533535 into `out/ek_plain_s5.json`). Full-cell target: 5 against 5 (jobs 533341, 533342, 533507 to 533509). Twice the windows: 2 seeds against the 5 plain seeds.
| measure, inputs | hidden-assay target, 6 seeds | full-cell target, 5 seeds | plain, twice the windows |
|---|---|---|---|
| gwcorr, full | +0.0050 (0.0025) | +0.0083 (0.0033) | +0.0190 (0.0037) |
| gwcorr, 3 inputs | +0.0005 (0.0023) | +0.0047 (0.0031) | +0.0145 (0.0053) |
| ln mse, full | -0.036 (0.015) | -0.029 (0.021) | -0.160 (0.041) |
| ln mse, 3 inputs | -0.023 (0.015) | -0.004 (0.021) | -0.090 (0.042) |
| gwspear, full | +0.0047 (0.0026) | +0.0028 (0.0033) | +0.0122 (0.0039) |
| nll, full | -0.0002 (0.0057) | +0.0618 (0.0623) | -0.0152 (0.0126) |
| nll, 3 inputs | -0.0069 (0.0092) | +0.0280 (0.0291) | -0.0265 (0.0223) |
| crps, full | -0.0038 (0.0053) | -0.0026 (0.0085) | -0.0301 (0.0201) |
| mean combined rank, full (plain 12.36) | 11.08 | 10.46 | 7.82 |
| mean combined rank, 3 inputs (plain 11.82) | 11.32 | 10.61 | 8.77 |
Per-seed gwcorr, full inputs: plain 0.5798, 0.5733, 0.5657, 0.5694, 0.5696, 0.5790; hidden-assay 0.5878, 0.5726, 0.5729, 0.5786, 0.5797, 0.5753; full-cell 0.5893, 0.5754, 0.5750, 0.5830, 0.5766. Rank table of 22 entries: `out/rank_round2.md` (`rank.py`; a rank among pilot models, not a challenge position).
Resolution for a mean of 5 seeds against 5: gwcorr 0.0051 (full), 0.0065 (3 inputs); ln mse 0.056; nll 0.024.
- Hidden-assay target: at 5 seeds the gwcorr gain was +0.0067 (0.0027), above the resolution. The sixth seed lowered it to +0.0050, at the resolution (0.0047 for 6 seeds). No other measure is beyond the resolution. No measure is worse.
- Full-cell target: gwcorr full +0.0083 is above the resolution and positive in 5 of 5 seeds. The nll is worse by 0.062 because of one seed (seed 2: 1.6516 against 1.29 to 1.34 for the other four). Without that seed the nll difference is +0.001.
- Both gains are 26% and 44% of the gain from twice the windows, for 5.2% more compute. With 3 input assays neither is beyond the resolution.
- Round 1 without the remedy gave +0.0027 (hidden-assay) and +0.0048 (full-cell) on the same measure. The remedy moved both up by about 0.003, which is inside the resolution.
Aux-phase effective rank with the remedy (seed 0; target / context / prediction at steps 2,000, 4,000, 6,000, 8,000): hidden-assay 68.9/26.4/57.1, 65.7/34.4/62.5, 59.1/32.0/54.0, 65.1/26.7/51.4 (JEPA loss 0.47 to 0.54); full-cell 66.4/58.4/60.1, 70.6/57.2/71.0, 62.5/49.0/69.3, 62.3/47.8/67.0 (loss 0.23 to 0.27). The rank stays above the bar through the auxiliary phase.

## R7. The accessibility clue on 16 held-out training tracks (pilot scorer; jobs 533484 to 533487, 533510, 533536; scores 533523, 533524, 533571)
Design: 17 (cell, accessibility assay) training tracks were removed from training (`--holdout-keys`, list in `holdkeys.txt`); 16 have a file on Solar and are scored as hidden targets from the other training assays of their cell (`evalset_acc3.json`; 3 ATAC-seq, 13 DNase-seq; 200 chr21 windows of 2,048 bins). No validation or blind track is used. Arms: plain model and the round-1 hidden-assay auxiliary loss (no remedy), 3 seeds each. Difference = auxiliary minus plain, paired over the 16 targets on seed means.
| measure | plain | auxiliary | difference (se) | targets better | per seed |
|---|---|---|---|---|---|
| NLL per 25 bp bin | 3.983 | 3.453 | -0.530 (0.154) | 14 of 16 | -0.452, -0.308, -0.831 |
| NLL of 5 kb block sums | 372.6 | 279.0 | -93.6 (27.4) | 14 of 16 | -85.0, -42.3, -153.3 |
| Pearson of log1p, 25 bp | 0.487 | 0.565 | +0.078 (0.017) | 13 of 16 | -0.077, +0.025, +0.286 |
| Pearson of log1p, 5 kb | 0.496 | 0.641 | +0.144 (0.033) | 13 of 16 | -0.170, +0.038, +0.564 |
Reading: the lower NLL holds on 16 targets and in 3 of 3 seeds, so the round-1 clue was not an artifact of 3 targets. The gain is in the likelihood only: the correlation difference changes sign across seeds, and the plain seed 2 is an outlier (its correlation is 0.29 below the auxiliary run). On seeds 0 and 1 alone the NLL difference is -0.380 (0.138), 13 of 16. The 2 targets without a gain are ATAC-seq. The absolute NLL (3.5 to 4.0) is far above the kit NLL (1.3) because these DNase-seq tracks are deep; the mean is led by 4 tracks with NLL above 5.
Limits: the arm is the round-1 loss, not the remedy; the scorer is the pilot scorer, not the kit; the kit shows no NLL effect on validation targets at 6 seeds (-0.0002).

## R8. Round 2 verdicts
1. Collapse: repaired by the variance and covariance terms only (rank 70 to 80 of 100, bar 20). A low-dimensional normalized target and a coarse full-cell target stay at rank 1 to 3.
2. Pretraining then fine-tuning: negative again. Frozen-encoder readout improved (gwcorr 0.48 to 0.51-0.54) and stays below the plain model (0.58) and near the average-training-signal reference (0.54).
3. Auxiliary loss with the remedy: a small gain in genome-wide correlation with full inputs, at the resolution for the hidden-assay target (6 seeds) and above it for the full-cell target (5 seeds, with one bad-NLL seed). By the stated rule the full-cell arm is a marginal lead candidate on one measure under one input condition; it is a quarter to a half of the twice-the-windows effect. It does not put a pilot model first in the rank table.
4. Accessibility: the auxiliary loss lowers NLL on 14 of 16 held-out accessibility tracks in 3 of 3 seeds. This is the one robust positive of the line, and it is a calibration effect on deep DNase-seq tracks.

## R9. Decisions and events of round 2 (2026-12-26)
- J17: the hidden-assay arm got a sixth seed because its 5-seed gwcorr gain was above the resolution. Options: stop at 5. Reason: the coordinator's rule gives a promising arm 5 to 6 seeds.
- J18: the accessibility check used the round-1 loss. Options: the remedy arm. Reason: the clue came from the round-1 arm; the check had to repeat that arm on more targets.
- J19: one input per assay in the hold-out evaluation set (`evalset_acc3.json`). Reason: the scorer rejects two inputs of one assay; the first two evaluation sets failed for that and for a missing file (C07).
- The 6-job cap on the shared partition was exceeded twice by 2 jobs for a few minutes. I cancelled my own newest jobs (533521, 533522; earlier 533199, 533200) and resubmitted them. One job landed on the lab node while another held a lab GPU; I cancelled it (533252) and all later jobs exclude that node.
- I deleted only my own partial outputs of the cancelled jobs.

## R10. Not verified in round 2
- Step (d) ran on one seed per setting. The differences between settings are inside the 1-seed resolution.
- The frozen readout of remedies a2 and a3 was not run.
- The full-cell arm has no sixth seed, and its seed-2 NLL outlier was not rerun.
- The accessibility check was not run with the remedy, and not on the kit.
- The rank resolution of the mean combined rank was not measured.
- All numbers are pilot numbers (chr1 training windows, chr21 scoring regions).
