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
