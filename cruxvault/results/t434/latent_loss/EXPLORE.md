# Latent regularization and loss variations for miniCANDI: pilot search on Solar (2026-12-25)

Branch `exp/t434-latent-loss` (cut from `exp/t434-iter-leads`). Solar folder
`/project/compbio-lab/mfa76/explore/latent_loss`: code in `code/`, runs in `runs/<arm>/seed<k>/`,
scores in `out/ll_<arm>_s<k>.json`, logs in `logs/`. Jobs: `JOBS.tsv`.
Every number in this file is a pilot number: training on chr1 for 64,000 windows, scoring on 200
regions of 2,048 bins of chr21 (the same regions for every file), 45 validation targets, dataset
version eic_v1_7_acc34of34. No blind track was read. Nothing was scored on a board.

## 1. Terms
- Plain model: the final-recipe miniCANDI (1 M parameters, measurement-model head) with no key of
  this search. Config: `tools/minicandi/configs/t434/holiday/base_trainonly.json` without
  `train_halves` and `heldout_loss` (the chr1 slices on Solar hold no half files).
- Arm: the plain model plus the config keys of one row of `slurm/t434/latent_loss_arms.json`.
- NLL: negative-binomial negative log-likelihood per 25 bp bin, mean over the 45 targets. Lower is better.
- CRPS: continuous ranked probability score of the predicted negative binomial, in counts, on
  50,000 drawn bins per target. `crps_oracle_scaled` is the lowest CRPS over one multiplier of the
  mean per target (in-sample, a diagnostic that is never applied). `scale_error` is the difference.
- Coverage: the share of observed counts inside the central 90% and 50% predictive intervals.
- Resolution (from `../iter/LEADS.md` R1): 0.024 NLL for one checkpoint against one, 0.018 for
  2-seed means, about 0.01 for 6-seed means.
- Lead: an arm that beats the plain model at equal training windows on NLL or on the challenge
  metrics beyond the resolution, with no loss on the other metric families beyond the resolution,
  confirmed with 6 seeds.

## 2. The loop (tight-loop map)
Decision of one cycle: keep or drop one arm against the plain model.
Steps: edit the head or the loss -> laptop smoke (12 arms, synthetic tables) -> rsync to Solar ->
sbatch -> queue -> train (2 seeds as 2 processes on one GPU) -> score -> read (`tools/t434/ll_read.py`).
Measured step times are in section 6.
Overlap fix applied before the first cycle: one job trains both seeds of an arm on one GPU with 12
CPUs, so 6 jobs on the shared partition run 12 trainings.

## 3. What is new against scVI, and what was not run
scVI infers a latent of one cell from that cell's own counts and reconstructs the same counts; the
batch covariates enter the decoder. miniCANDI's target is hidden from the encoder, and the
experimental covariates already enter both sides. Three consequences set the designs:
1. A latent inferred from the inputs alone carries no information that the deterministic trunk
   lacks. It can act only as a noise regularizer (a variational information bottleneck). Arm
   `vib_*` tests that, with a KL weight sweep.
2. A latent that adds information must have a posterior that reads the target, and a prior that
   does not (a conditional variational autoencoder). Arm `level_*` is the smallest such latent:
   one scalar per (window, target track) that scales the predicted mean. It is the analogue of
   scVI's library-size latent, on top of the observed depth covariate. It also makes the bins of a
   window dependent, which the per-bin likelihood ignores.
3. A per-cell latent inferred from the cell's observed assays was not run. Reason: the learned
   cell embedding gave no gain, the cross-cell statistics variants met no bar (vault finding f419),
   and the cell's observed assays are already the model input in every window.
A depth latent in place of the observed depth covariate was not run as a separate arm. Reason:
hiding the depth covariate was tested earlier (vault h1), and `level_*` covers the latent part.

## 4. Arms, order, and expectations (written before any result was read)
Order: first the arms with a new mechanism (latent, thinning, dispersion form, CRPS term), then
the cheap config-only arms. Reason: the gazing record says the plain model does not overfit
(train loss equals held-out loss), so I expect the plain regularizers to be null.

| arm | keys | mechanism | expected effect on the pilot |
|---|---|---|---|
| `plain` | none | reference | NLL about 1.32 (earlier chr1 pilot: 1.3184, 1.3244) |
| `thin` | `ll_thin_prob` 0.5, keep fraction log-uniform in [0.25, 1] | binomial thinning of input tracks in training, depth covariate lowered to match | NLL within 0.018 of plain. A gain is expected only under low-depth or thinned inputs, which this proxy does not test. |
| `level_b1`, `level_b01` | `ll_level_beta` 1 and 0.1 | window-level scale latent, KL weight 1 (the evidence lower bound) and 0.1 | NLL null to +0.02 worse: the plain model already fits the per-bin marginal directly. Correlation metrics equal or slightly better. Learned sigma between 0.1 and 0.4. Chance of an NLL gain above 0.018: about 25%. |
| `vib_b001`, `vib_b01`, `vib_b1` | `ll_vib` 32, `ll_vib_beta` 0.01, 0.1, 1 | variational bottleneck after the bottleneck transformer | Null at 0.01 and 0.1. At 1 the bottleneck collapses (few active channels) and NLL is worse by up to 0.03, because the encoder skips carry the signal around it. |
| `shared` | `head` nb_shared_size | one dispersion per track | NLL worse by more than 0.03: the per-bin dispersion carries the imputation uncertainty. Correlations unchanged. |
| `sharedlink` | `head` nb_shared_size + `ll_size_link` | dispersion = function of track and predicted mean | NLL worse than plain by 0.00 to 0.02, and much better than `shared`. If it equals plain, the per-bin dispersion head is only a function of the mean. |
| `sizelink` | `ll_size_link` | free dispersion plus the mean link | Null (the free head can already express it). Run only if `sharedlink` is close to plain. |
| `crps1` | `loss_crps_weight` 1 | NLL plus a CRPS term scaled by the predicted standard deviation | CRPS better by 1% to 3%, Pearson correlation in count space better, NLL within 0.018. A trade is possible: worse coverage. |
| `corr05` | `loss_corr_weight` 0.5 | NLL plus 1 - Pearson of log1p(mean) with log1p(count) per (window, track) | `pearson_log1p` better by 0.005 to 0.02, NLL worse by 0.01 to 0.03, coverage worse: the term is not a proper score. A trade, not a lead. |
| `robust8` | `loss_robust_tau` 8 | per-bin NLL above 8 nats grows only logarithmically | NLL equal or slightly worse (the scored NLL is not robust), coverage of the 90% interval slightly lower. Null. |
| `winsum01` | `loss_multiscale` [1024], weight 0.1, fixed pooled size | likelihood of the window sum of each target | NLL at 5 kb blocks better by 1% to 3%, NLL at 25 bp within the resolution. Differs from the coarse loss queued on Fir (block sizes 8, 40, 200): this term sees the window sum only. |
| `drop` | `ll_dropout` 0.1 | dropout on the decoder features before the head | Null or slightly worse (no overfitting on record). |
| `attndrop` | `attn_dropout` 0.1 | dropout in the bottleneck transformer | Null. |
| `wd10` | `weight_decay` 0.1 (ten times the default 0.01) | weight decay | Null. |

Not run, with reason:
- Zero-inflation head: dead on record.
- Peak weighting, coarse multi-scale input, the coarse loss at 8, 40 and 200 bins: queued at full scale on another cluster.
- Poisson mean with detached size, CRPS as the only loss, equal bin weight: tested in November (vault q54, findings f96, f107, f133): null on three models.
- Poisson at low mean with negative binomial above: a negative binomial with a large size is a Poisson, so `sharedlink` (size as a function of the mean) contains it.
- Label smoothing through the pseudo-replicate halves: the halves are already in the final recipe (`train_halves: pairs`); the chr1 slices on Solar hold no half files.
- Stochastic depth: lowest prior; left for the end if time remains.

## 5. Interim results (2026-12-25 23:35 MST; the final tables are in section 7)
Ruler: the shared scoring kit (`explore/evalkit/score.sh`), 45 targets, full inputs. Difference to the plain model (standard error over targets).
- NLL plus CRPS term (`crps1`), 6 seeds: gwcorr +0.0105 (0.0029), ln mse -0.038 (0.031), NLL +0.0036 (0.0026), CRPS +0.0011 (0.0032).
- Input thinning (`thin`), 6 seeds: gwcorr +0.0037 (0.0016), gwspear +0.0079 (0.0030), ln mse +0.004 (0.017), NLL -0.0028 (0.0030). The 2-seed reading of ln mse was -0.098 (0.041); it did not hold.
- Window scale latent (`level_b1`, `level_b01`, `level_ema_b1`), 2 seeds: gwcorr +0.015, +0.025, +0.006; scale_error +0.33, +0.75, +0.14; NLL +0.14, +0.28, +0.08. Dead on calibration.
- Variational bottleneck, KL weight 0.1, 2 seeds: the posterior collapsed (0 of 32 active channels, KL 0.0005 nats per position); gwcorr -0.0078 (0.0030), ln mse +0.089 (0.029), NLL +0.003 (0.005).
- One dispersion per track (`shared`), 2 seeds: gwcorr +0.0128 (0.0051), ln mse -0.061 (0.041), NLL +0.020 (0.014). Sent to 6 seeds.
- Dispersion from track and mean (`sharedlink`), 2 seeds: gwcorr +0.0121 (0.0043), NLL +0.052 (0.045), scale_error +0.075 (0.081; one seed at 0.17).
- Correlation term (`corr05`), 2 seeds: gwcorr +0.0050 (0.0046), gwspear +0.026 (0.015), NLL +0.001 (0.009).
- Window-sum likelihood (`winsum01`), 2 seeds: gwcorr -0.030 (0.010), NLL +0.095 (0.018). Dead.
