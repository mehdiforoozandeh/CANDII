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

## 6. Measured loop times (job accounting in `JOBS.tsv`)
| step | time | note |
|---|---|---|
| laptop smoke of 12 arms on synthetic tables | 40 s | |
| rsync and sbatch | under 1 min | |
| queue, 2080 Ti on the shared partition | estimated 4 h | all 12 cards were held by our other lines; the jobs were cancelled before they started |
| queue, L40S on the shared partition | 0 to 8 min | 8 idle cards; every arm and the plain model ran on L40S |
| train 8,000 steps, data read from the project file system | 0.5 to 0.8 s per step (estimated 70 to 110 min) | the loader workers waited on NFS; GPU at 0% (jobs 532971 to 532976, cancelled) |
| train 8,000 steps, data staged in node memory (4.6 GB, 40 s once per node) | 664 to 698 s for 2 seeds on one GPU; 730 s for 4 seeds; 881 to 885 s with the CRPS term (4 seeds) | 0.08 s per step |
| evalkit score, full and thinned inputs | 363 s per run | |
| pilot score with coverage and CRPS (`iter_pilot.py`) | about 545 s per run | |
| one job, 2 seeds, both scores | 21 to 28 min | |
Bottleneck fixes, in order: (1) GPU type with a free queue (4 h to 0 min); (2) staging (about 90 min to 11 min per training); (3) 2 or 4 seeds per GPU. Before: no result in 4 h. After: 6 arms per 25 minutes.

## 7. Final results (pilot numbers; evalkit ruler; raw tables in `final_read_2026-12-26.txt`)
Score files on Solar: `explore/latent_loss/ek/<arm>_s<k>.json` (evalkit) and `out/ll_<arm>_s<k>.json` (coverage). Cells: difference to the plain model, seed means paired over the 45 targets (standard error over targets). The mse family is ln(value). Yardstick, from `explore/evalkit/REFERENCE.md`: the plain model with twice the windows gives gwcorr +0.0140, ln mse -0.136, NLL -0.017. Resolution of the kit for 6 seeds per side (its 1-against-1 figure over the square root of 6): gwcorr 0.0047, ln mse 0.051, NLL 0.022.

### 7.1 Arms with 6 seeds (plain: gwcorr 0.5722, ln mse 0.2600, NLL 1.3139, CRPS 0.9686, 90% coverage 0.9604, 50% coverage 0.7884)
| arm | gwcorr, full inputs | gwcorr, thinned inputs | gwspear | ln mse | NLL | CRPS | oracle-scaled CRPS | scale error | 90% coverage | 50% coverage | mean combined rank (plain 19.4; twice the windows 12.6) | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| CRPS term, weight 3 (`crps3`) | +0.0175 (0.0037) | +0.0174 (0.0034) | +0.0038 (0.0020) | -0.082 (0.044) | +0.0068 (0.0042) | -0.0108 (0.0090) | -0.0122 (0.0101) | +0.0014 (0.0025) | +0.0002 (0.0011) | +0.0005 (0.0017) | 14.7 | LEAD on gwcorr and rank; no calibration loss above the resolution |
| CRPS term, weight 1 (`crps1`) | +0.0105 (0.0029) | +0.0116 (0.0028) | +0.0039 (0.0022) | -0.038 (0.031) | +0.0036 (0.0026) | +0.0011 (0.0032) | +0.0028 (0.0035) | -0.0017 (0.0018) | -0.0015 (0.0009) | -0.0004 (0.0012) | 16.5 | same direction, smaller |
| one dispersion per track (`shared`) | +0.0132 (0.0045) | +0.0126 (0.0037) | +0.0114 (0.0058) | -0.035 (0.033) | +0.0443 (0.0328) | +0.0093 (0.0090) | +0.0097 (0.0060) | -0.0004 (0.0058) | +0.0005 (0.0028) | +0.0088 (0.0039) | 16.6 | trade: gwcorr gain, NLL loss of twice the resolution |
| input thinning (`thin`) | +0.0037 (0.0016) | +0.0052 (0.0015) | +0.0079 (0.0030) | +0.004 (0.017) | -0.0028 (0.0030) | -0.0048 (0.0065) | -0.0059 (0.0075) | +0.0011 (0.0014) | -0.0003 (0.0006) | +0.0007 (0.0014) | not computed (one seed fell outside the printed table) | weak positive, under the resolution on full inputs; no cost |
The combined rank is the kit's rank among 30 pilot checkpoints and the training-average reference. It is not a challenge position.

### 7.2 Arms with 2 seeds (plain seeds 0 and 1: gwcorr 0.5752, ln mse 0.2433, NLL 1.3242)
| arm | gwcorr | ln mse | NLL | scale error | 90% coverage | diagnostics | verdict |
|---|---|---|---|---|---|---|---|
| CRPS term, weight 0.3 | +0.0079 (0.0041) | +0.020 (0.024) | -0.0066 (0.0052) | +0.0021 (0.0046) | +0.0009 (0.0010) | | dose step 1 |
| CRPS term, weight 10 | +0.0170 (0.0052) | -0.021 (0.053) | +0.0091 (0.0097) | -0.0078 (0.0027) | -0.0035 (0.0015) | | no gain over weight 3; coverage starts to fall |
| CRPS term 1 + thinning | +0.0127 (0.0046) | -0.075 (0.039) | +0.0024 (0.0051) | +0.0107 (0.0097) | -0.0058 (0.0015) | | not additive |
| CRPS term 1 + one dispersion per track | +0.0127 (0.0049) | -0.087 (0.048) | +0.052 (0.037) | +0.033 (0.039) | -0.0031 (0.0039) | | not additive; NLL loss |
| dispersion from track and mean (`sharedlink`) | +0.0121 (0.0043) | +0.006 (0.024) | +0.052 (0.045) | +0.075 (0.081) | -0.0008 (0.0045) | one seed has scale error 0.17 | unstable |
| correlation term 0.5 | +0.0050 (0.0046) | +0.011 (0.020) | +0.0008 (0.0088) | -0.0021 (0.0035) | -0.0006 (0.0023) | gwspear +0.026 (0.015) | null |
| robust loss, cap 8 nats | -0.0020 (0.0034) | -0.003 (0.016) | -0.0081 (0.0082) | +0.0086 (0.0078) | -0.0005 (0.0016) | | null |
| dropout 0.1 before the head | -0.0005 (0.0036) | +0.053 (0.023) | -0.0037 (0.0078) | +0.0005 (0.0025) | +0.0010 (0.0015) | | null |
| weight decay 0.1 | -0.0056 (0.0023) | +0.094 (0.034) | -0.0169 (0.0086) | -0.0035 (0.0031) | +0.0036 (0.0023) | | trade the wrong way for the challenge measures; the NLL figure is under the 2-seed resolution |
| variational bottleneck, KL weight 0.1 | -0.0078 (0.0030) | +0.089 (0.029) | +0.0031 (0.0050) | +0.0023 (0.0026) | -0.0007 (0.0014) | 0 of 32 active channels; KL 0.0004 to 0.0005 nats per position | posterior collapse; worse |
| window-sum likelihood 0.1 | -0.0299 (0.0099) | +0.126 (0.057) | +0.095 (0.018) | +0.009 (0.016) | +0.0035 (0.0030) | | dead |
| window scale latent, KL weight 1 | +0.0150 (0.0068) | +0.266 (0.077) | +0.139 (0.025) | +0.330 (0.080) | +0.0127 (0.0037) | KL 2.8 nats per (window, track); sigma 0.46 | dead on calibration |
| window scale latent, KL weight 0.1 | +0.0250 (0.0069) | +0.837 (0.129) | +0.283 (0.041) | +0.750 (0.160) | not read | KL 5.0; sigma 0.42 | dead on calibration |
| window scale latent, evaluated on the aggregated posterior | +0.0061 (0.0066) | -0.028 (0.053) | +0.077 (0.023) | +0.140 (0.055) | +0.0084 (0.0044) | | dead on calibration |
Not run from the plan: KL weights 0.01, 0.001 and 1 of the bottleneck (weight 0.1 already collapsed to zero information, so 1 is the same, and the lower weights were dropped for the confirmation seeds), attention dropout, the free dispersion plus mean link, stochastic depth.

## 8. Expectations against results
- CRPS term: expected a CRPS gain of 1% to 3% and a count-space Pearson gain. Found: Pearson of the pilot scorer +0.0093 (0.0026) and gwcorr +0.0175 at weight 3; CRPS -1.1% (inside its error). The gain grows with the weight from 0.3 to 3 and stops at 10.
- Thinning: expected null on full inputs. Found: a small gain in both conditions, a little larger under thinned inputs.
- Scale latent: expected NLL null to +0.02. Found: +0.08 to +0.28. The latent is used (KL 3 to 5 nats), and gwcorr rises, but the moment integration at evaluation puts the mean too high (PIT mean 0.42 to 0.45). The calibration cannot be repaired without a fit on scored data, so the arm is closed.
- Variational bottleneck: expected null at 0.1. Found: full collapse, and a small loss, so the bottleneck transformer carries a little signal for the challenge measures and none for NLL.
- One dispersion per track: expected NLL worse by more than 0.03 and equal correlations. Found: NLL +0.044 (noisy), and a gwcorr gain that was not expected.
- Window-sum likelihood: expected a coarse-scale gain. Found: worse at every scale.
- Dropout, weight decay, robust loss, correlation term: null or a trade, as expected.

## 9. Conclusions
1. One lead: the NLL plus a CRPS term, scaled per (window, track) by the predicted standard deviation, at weight 3 (`loss_crps_weight` in `tools/minicandi/losses.py`). With 6 seeds it gives gwcorr +0.0175 (0.0037) on full inputs and +0.0174 (0.0034) on thinned inputs. That is 3.7 times the 6-seed resolution and larger than the gain of twice the training windows (+0.0140). NLL, CRPS, scale error and coverage do not move beyond the resolution. The mse family moves in the right direction but is not resolved (ln mse -0.082, error 0.044; twice the windows gives -0.136). Cost: the same windows, and about 21% more training wall time in a 4-seed job (883 s against 732 s).
2. A common pattern, as a conjecture: three different arms that take pressure off the per-bin NLL fit of the dispersion or of the level raised gwcorr (CRPS term, one dispersion per track, the scale latent). Only the CRPS term kept the calibration.
3. Input thinning is free and slightly positive (gwcorr +0.004 to +0.005, gwspear +0.008, 6 seeds). It is under the bar for a lead. It did not add to the CRPS term in 2 seeds.
4. Latent regularization gave no lead. A latent that reads only the inputs collapses. A latent that reads the target (the scale latent) improves the correlation and breaks the calibration.
5. A 2-seed reading of the mse family is not safe: thinning read ln mse -0.098 (0.041) with 2 seeds and +0.004 (0.017) with 6.

## 10. Not verified
- The lead is a pilot result (chr1 training, 64,000 windows, chr21 regions). It was not trained at full scale, not with the pseudo-replicate halves of the final recipe, and not scored on a board.
- The CRPS term was compared at equal windows, not at equal wall time or FLOPs.
- The training of the arms ran on L40S cards; the kit's own plain references ran on 2080 Ti. Every difference above uses the plain seeds trained in this search on L40S.
- The 6-seed resolution figures are the kit's 1-against-1 figures scaled by the square root of 6, not measured on 6-seed groups.
- No unit test and no `golden.py` check was added for the new keys; the laptop smoke showed that the new head without keys equals `mm_head.py` bit for bit, and 58 existing tests pass.
- The combined rank is among pilot checkpoints, not a challenge position.

## 11. Decisions
| id | date | choice | options | reason |
|---|---|---|---|---|
| D1 | 2026-12-25 | All arms and the plain model train on L40S cards of the shared partition. | wait for a 2080 Ti | The 2080 Ti queue was 4 h; paired arms need one GPU type, not a specific one. |
| D2 | 2026-12-25 | Stage the pilot data in /dev/shm once per node; the last job removes it. | read from NFS; local disk | NFS reads were the bottleneck (0.5 to 0.8 s per step). The local scratch disk was 96% full. |
| D3 | 2026-12-25 | One job trains 2 or 4 seeds on one GPU. | one seed per job | The cap is 6 jobs; the model uses 0.5 GB of GPU memory. |
| D4 | 2026-12-25 | The model-side arms are in a new `model_file` (`ll_head.py`); the loss arms are 3 keys in `losses.py`. | edit `unet.py` | No existing config changes; the head without keys is bit-identical to `mm_head.py`. |
| D5 | 2026-12-25 | The CRPS term is divided by the detached mean predicted standard deviation of its (window, track), on 20,000 random bins per step. | raw CRPS in counts | Raw CRPS is dominated by deep tracks; the subsample bounds the cost. |
| D6 | 2026-12-25 | The scale latent is integrated out by moments at evaluation; a second form uses the running posterior moments of training. | evaluate at the prior mean | No fit on scored data is allowed. Both forms failed on calibration. |
| D7 | 2026-12-25 | Verdicts use the evalkit, screened on gwcorr, ln mse and rank with 2 seeds; NLL claims only with 6 seeds. | the pilot scorer | Instruction of the coordinator at 22:30; the pilot scorer is kept for coverage. |
| D8 | 2026-12-25 | 6 seeds for the CRPS term (weights 1 and 3), thinning, and one dispersion per track. | 6 seeds for every arm | Only these were at or better than plain on gwcorr or NLL with 2 seeds. |
| D9 | 2026-12-26 | Stop after 18 arms and one lead. | add stochastic depth, more KL weights | The stop rule of the brief (about 12 arms). |

# Round 2 (2026-12-26): hardening the one lead (NLL plus CRPS term, weight 3)

## R2.0 Cleanup check of round 1
Batch jobs 533247 to 533249 listed `/dev/shm` on cs-venus-16, 18 and 20: the staged data were gone; one empty lock file of ours per node remained and was removed. The job for cs-venus-15 (533246) waited for resources when this was written; its result is in R2.6. From round 2 on, each job stages to `/dev/shm/mfa76_ll_<job id>` and removes it in a trap on EXIT; a copy left by a killed job is removed by the next job of this search on that node.

## R2.1 The bar (written and pushed before any round-2 result was read)
Terms: "CRPS arm" = the plain model plus `loss_crps_weight` 3. Resolution = the evalkit's one-against-one figure divided by the square root of the seeds per side: gwcorr 0.0115, NLL 0.0535, CRPS 0.0736, scale error 0.0118 for 1 seed; so 0.0047, 0.022, 0.030, 0.0048 for 6 seeds; 0.0058, 0.027, 0.037, 0.0059 for 4; 0.0066, 0.031, 0.042, 0.0068 for 3. Coverage has no kit figure; I use twice the paired standard error of the comparison.
The lead survives a test if the gwcorr gain of the CRPS arm over its plain partner (full inputs) is above the resolution for the seeds used, and NLL, CRPS, scale error and coverage do not get worse by more than the resolution. Tests:
- (a) Equal compute: CRPS arm at 64,000 windows (6 existing seeds) against the plain model at 77,440 windows (1.21 times; 6 new seeds).
- (b) Final recipe: both arms with `train_halves: pairs`, 4 seeds each, chr1, on a slice built from the complete dataset copy (same measurement set as the pilot slice, plus the half files). Scored on imputation (kit) and on the denoising proxy of `iter_pilot.py --task denoise` (count-space measures only: the kit has no denoising condition).
- (c) Another chromosome: both arms trained on chr8, 4 seeds each, scored on the same chr21 regions. And the chr1-trained checkpoints of round 1 (6 seeds each) scored on 200 regions of chr8 with the pilot scorer. The kit cache holds chr21 only, so the chr8 regions have count-space measures only (Pearson and Spearman of the mean with the counts, NLL, CRPS, coverage); the bar there uses the Pearson correlation and twice its paired standard error.
- (d) Longer training: both arms at 128,000 and 256,000 windows, 3 seeds each. The lead survives if the gain at 256,000 windows is above the 3-seed resolution. I also report whether it shrinks.
- (e) Breadth (no bar; a description): the gain per assay group and the count of targets improved of 45, from the round-1 files.
Expectations: (a) survives (the gain was larger than that of twice the windows); (b) survives, smaller; (c) survives; (d) the gain shrinks with windows, and I give it a 50% chance to stay above the 3-seed resolution at 256,000; (e) broad over histone marks, weaker on accessibility.
