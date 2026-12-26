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
