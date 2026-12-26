# The training mask of miniCANDI: a search for a lead on Solar (2026-12-25)

Branch `exp/t434-masking` (cut from `exp/t434-iter-leads`). Solar folder
`/project/compbio-lab/mfa76/explore/masking` (`code/`, `runs/`, `out/`, `logs/`, `queue.tsv`).
Every number in this file is a pilot number: training on chr1 for 64,000 windows, scores on 96
sampled windows of chr21, 45 validation targets, dataset version eic_v1_7_acc34of34. No blind
track was read. Lower negative log-likelihood (NLL) is better.

## 1. Terms
- Track: one assay of one cell type. View: one measurement of a track (a replicate, the pooled
  file, or a processing variant). The pilot has 256 tracks in 27 cell types on chr1; 214 of the
  256 tracks have 3 views (`out/stats_base2.json`, `views_per_track_hist`).
- Imputation entry (kind 1): a track with no input; the loss covers every bin.
- Correction entry (kind 2): the input is one view and the target is another view of the same
  track; the loss covers every bin.
- Same-view entry (kind 3): the input and the target are one view; a bin mask hides some input
  bins and the loss covers only the hidden bins.
- Full condition: a validation target is predicted with every other training assay of its cell
  visible (the validation board's task). Thinned condition: the control and n other assays stay
  visible, n uniform in 1 to 3 and the assays uniform, fixed by the target's track name
  (`iter_pilot.py --max-inputs 3`; my rule until the shared scoring kit exists).
- Denoising score: the target enters as a binomial half at half depth and the other half is
  scored (`iter_pilot.py --task denoise`), with all other assays visible.
- Plain: the unchanged recipe (`tools/minicandi/configs/t434/holiday/base_trainonly.json`,
  `train_halves` and `heldout_loss` dropped, as every earlier pilot).

## 2. The current protocol, read from the code
Source: `tools/minicandi/dataset.py` (`plan`, `_masked_set`, `_candidates`, `materialize`,
`_bin_mask`, `DEFAULTS`), `tools/minicandi/contract.py::loss_mask`, `tools/minicandi/losses.py`.
1. One window is one cell type, one locus of 1,024 bins (25.6 kb), and all training tracks of
   the cell.
2. The unit hidden is the whole track. One probability p is drawn per window, uniform in 0.2 to
   0.8 (`mask_prob_range`), and each track is hidden with probability p, independently
   (`mask_scheme` uniform). At least one track stays visible. A hidden track is an imputation
   entry.
3. Each visible track draws one input view. With probability 0.5 (`same_view_prob`) the target
   is the same view (same-view entry), else another view (correction entry). A same-view entry
   gets a bin mask: each bin is hidden with probability 0.25, independently (`bin_mask_frac`,
   `bin_mask_shape` random). The mask differs between tracks.
4. The loss is the mean NB NLL over the loss-mask bins: all bins of kinds 1 and 2, and the hidden
   bins of kind 3. Visible bins of a same-view entry carry no loss. All weights are 1.
5. Denoising enters only through the correction entries (a replicate predicts the pooled file,
   for example). The pseudo-replicate halves (`train_halves: pairs`) are off in the pilot. With
   the key on, the code still scores a same-view pair only on its hidden bins.
6. Measured on 20,000 sampler draws (`out/stats_base2.json`): entries are 49.1% imputation, 25.0%
   correction, 25.8% same-view. Same-view hidden bins are 0.258 x 0.25 = 6.5% of all entry-bins,
   i.e. 6.5 / (49.1 + 25.0 + 6.5) = 8% of the loss bins. The mean hidden share of tracks is 0.47.
7. Visible assays of the same cell (control excluded) per target:

| quantity | training targets (pilot sampler) | validation, 45 targets | blind, 51 targets |
|---|---|---|---|
| minimum / quartile / median / quartile / maximum | 0 / 2 / 5 / 8 / 24 | 2 / 6 / 11 / 18 / 25 | 1 / 1 / 1 / 2 / 11 |
| share with at most 3 | 0.39 | 0.13 (6 of 45) | 0.84 (43 of 51) |
| share with 10 or more | 0.20 | 0.51 (23 of 45) | 0.04 (2 of 51) |

The blind column is quoted from `origin/exp/t434-gaze2:cruxvault/results/t434/next/gaze2/GAZE2.md`
(metadata only); the Solar tables hold only 7 blind rows, so I could not recompute it here. The
training column is the pilot's 27 cell types (median 7 tracks per cell type), not the full 52.
Reading: the training task lies between the two scored tasks. It is poorer in inputs than the
validation board and richer than the blind boards.

## 3. What the record already holds
- Leave-one-assay mask in a quarter of the windows, full scale, 1 seed: a tie on rich cell types
  (`origin/exp/t434-lead-masking`, `leads/masking/RESULT.md`).
- Blind input profile as mask in half of the windows, full scale, 1 seed: a tie on the thinned
  validation set, -0.002 [-0.010, +0.009] (crux t407). Queued again with a blind-assay loss on
  Fir (`blindtask` in `origin/exp/t434-gz2-variants`).
- Learned mask token against zeros: no difference (`ablations_closeout/ABLATIONS_READ.md`).
Not on record: chunk masks, whole-position masks, count-native corruption, co-masking, a loss on
the imputation entries only, a schedule. These are the arms below.

## 4. New config keys (all off by default; `tests/test_minicandi_mask_arms_t434.py`, 6 tests)
`mask_class_odds`, `mask_comask_prob` (groups in `dataset.COMASK_GROUPS`), `position_mask_prob`
(+ `position_mask_frac`, `position_mask_span_bins`), `split_prob` (+ `split_range`),
`mask_prob_schedule`. The module docstring of `dataset.py` defines each. With every key absent
the plans equal the pinned digest of `tests/test_minicandi_mask_profile.py`, and the batches
equal those of a config that names the keys at their off values.

## 5. Arms, in order, with the expectation written before any result
Order rule: first the arms that move the largest share of the loss bins or change the task in
kind; last the arms that touch only the same-view entries (8% of the loss bins).

| # | arm | keys | expected before the result |
|---|---|---|---|
| 1 | few inputs | `mask_prob_range` 0.5 to 0.95 | Thinned better by 0.01 to 0.03; full worse by about 0.01. |
| 2 | binomial split, half of the same-view entries | `split_prob` 0.5 | Denoising better by more than 0.05 (the plain pilot never sees a half of the target as input). Imputation a tie; thinned perhaps slightly better, because inputs of low depth are seen. |
| 3 | whole positions, 1 kb spans, 25% of the window, in half of the windows | `position_mask_prob` 0.5, span 40 | The model must use sequence, flanks and the cross-cell average at hidden positions. Thinned better by up to 0.01; full a tie. |
| 4 | co-masking | `mask_comask_prob` 0.5 | Thinned better by about 0.01 (targets lose their near-copies in training); full worse by about 0.01. |
| 5 | many inputs | `mask_prob_range` 0.05 to 0.5 | Full better by up to 0.01; thinned worse by 0.02 or more. |
| 6 | both extremes | `mask_scheme` dirichlet, alpha 0.5 | The visible share is U-shaped. Both conditions a tie or slightly better. |
| 7 | 1 kb chunks in an assay | `bin_mask_shape` span, 40 bins | A tie in all conditions: it changes 8% of the loss bins. |
| 8 | half-window chunk | span 512 bins, `bin_mask_frac` 0.5 | A tie, or a small gain on thinned (a long hidden stretch is close to imputation). |
| 9 | loss on imputation entries only | `loss_weights` same 0, correct 0 | Full and thinned better by up to 0.01 (all gradient goes to the scored task); denoising much worse. |
| 10 | schedule from many inputs to few | `mask_prob_schedule` | A tie with arm 1 or between arms 1 and 5. |
| 11 | accessibility hidden more often | `mask_class_odds` accessibility 4 | Accessibility targets better; other targets slightly worse in the full condition. Mean a tie. |
| 12 | binomial split of every same-view entry, wide range | `split_prob` 1, `split_range` 0.02 to 0.98 | Denoising as arm 2 or better; imputation a tie or slightly worse (no bin mask is left). |
10 kb chunks (span 400) were dropped from the first list: arms 7 and 8 bracket it.

Lead rule (from the brief): the thinned condition improves beyond the resolution with no loss
beyond the resolution in the full condition, or both improve. Screen: 2 seeds per arm. Any arm
at or better than plain gets 6 seeds before a verdict. All arms train 64,000 windows, so the
training compute is equal.

## 6. The loop
Decision of one cycle: keep or drop one masking arm.
Steps: edit and laptop tests; rsync to `code/`; append the arm to `queue.tsv`; a lane job takes
it (train, then 3 scores); read with `tools/t434/iter_leads_read.py`.
Measured step times: see section 8 (filled from the job logs).

### 5b. Arms added after the first seed of arms 1 to 6 was read (expectations written before their results)
First read (1 seed against 2 plain seeds, kit): the whole-position arm had the largest gain in
`gwcorr` (+0.011 full) and the binomial split lowered the denoising NLL by 0.28. Three follow-up
arms, and seeds 2 to 5 of both:
| # | arm | keys | expected before the result |
|---|---|---|---|
| 13 | whole positions in every window | `position_mask_prob` 1.0, span 40, 25% | If the gain of arm 3 comes from the position mask, this arm is at least as good. A loss would say that the per-track bin mask is also needed. |
| 14 | whole positions, 10 kb spans, 40% of the window | `position_mask_prob` 0.5, span 400, frac 0.4 | Harder task. Thinned at least as good as arm 3; full a tie with arm 3. |
| 15 | whole positions and binomial split | arm 3 + arm 2 | The two changes touch different entries. Expected: the signal gain of arm 3 and the denoising gain of arm 2 together. |

### 5c. Arms added after 2 seeds of arms 1 to 11 were read (expectations written before their results)
Second read (2 seeds against 7 plain seeds, kit): the two arms with 1 kb contiguous spans (arm 3,
whole positions; arm 7, chunks in an assay) gained about +0.013 in `gwcorr` and -0.13 in ln mse
under full inputs. Arm 7 contradicted its expectation (a tie). The half-window chunk (arm 8) did
not gain. Follow-up: seeds 2 to 5 of arm 7, and the span length and share:
| # | arm | keys | expected before the result |
|---|---|---|---|
| 16 | 200 bp chunks in an assay | span 8 bins, 25% | Between the random mask and arm 7: about half the gain of arm 7. |
| 17 | 4 kb chunks in an assay | span 160 bins, 25% | Equal to arm 7 or lower; arm 8 (12.8 kb) showed no gain. |
| 18 | 1 kb chunks, half of the bins | span 40 bins, `bin_mask_frac` 0.5 | Signal gain at least that of arm 7; the denoising score may get worse (arm 7 lost 0.06). |

### 5d. Combination with the lead of the loss line (asked by the coordinator; expectations before results)
The loss line reported +0.0175 in `gwcorr` (6 seeds) from a CRPS term (`loss_crps_weight` 3,
`tools/minicandi/losses.py` of `origin/exp/t434-latent-loss`). On Solar these arms run from
`code_crps/` = my tree with that one file. 3 seeds each.
| # | arm | keys | expected before the result |
|---|---|---|---|
| 19 | CRPS term alone (control of the combination, on my GPU type) | `loss_crps_weight` 3 | About +0.017 in `gwcorr`, as the loss line found. |
| 20 | CRPS term and 1 kb chunks in an assay | arm 19 + arm 7 | Partly additive: +0.02 to +0.03 in `gwcorr` against plain; above arm 19 by about +0.005 to +0.01. |
| 21 | CRPS term and whole positions | arm 19 + arm 3 | As arm 20. |

## 7. Results (all pilot numbers)
Ruler: the shared scoring kit (`/project/compbio-lab/mfa76/explore/evalkit`; 200 regions of
chr21, 45 validation targets; full inputs and thinned inputs with at most 3 same-cell inputs).
Reference: 11 plain seeds = my 6 (`out/kit/plain_s2..s7.json`, same GPU type as the arms) and the
kit's 5 (`evalkit/out/plain_s0..s4.json`, trained on the lab node). Each cell is the difference to
plain: the mean over the 45 targets of the seed-averaged difference, then in brackets the paired
standard error over targets and the standard error between the two sets of seed levels.
`gwcorr` is the challenge's genome-wide correlation (higher is better). NLL is the count
likelihood (lower is better). The denoising NLL is my score of section 1, against my 8 plain
seeds (`denoise_table.tsv`; its bracket is the paired standard error over targets).
Full table with ln mse, `gwspear` and CRPS: `kit_table.tsv`. Rank table: `rank_table.md`.

| # | arm | seeds | `gwcorr`, full | `gwcorr`, thinned | NLL, full | NLL, thinned | denoising NLL | verdict |
|---|---|---|---|---|---|---|---|---|
| - | plain (level) | 11 | 0.5696 | 0.5561 | 1.3197 | 1.3422 | 1.4171 | |
| 3 | whole positions, 1 kb, half of the windows | 6 | +0.0115 (0.0032; 0.0035) | +0.0074 (0.0021; 0.0027) | -0.0069 (0.0046; 0.0082) | -0.0128 (0.0100; 0.0123) | +0.0107 (0.0098) | LEAD on `gwcorr`, both conditions; NLL a tie |
| 2 | binomial split, half of the same-view entries | 6 | +0.0036 (0.0040; 0.0020) | -0.0020 (0.0027; 0.0023) | +0.0082 (0.0063; 0.0076) | +0.0043 (0.0085; 0.0116) | -0.2904 (0.0333) | denoising only; imputation a tie; see the limit below |
| 7 | 1 kb chunks in an assay | 6 | +0.0056 (0.0027; 0.0036) | +0.0022 (0.0019; 0.0029) | -0.0040 (0.0039; 0.0107) | -0.0092 (0.0105; 0.0140) | +0.0079 (0.0072) | no lead: under the resolution at 6 seeds (it was +0.0145 at 2 seeds) |
| 13 | whole positions in every window | 2 | +0.0142 (0.0036; 0.0020) | +0.0101 (0.0054; 0.0026) | +0.0041 (0.0058; 0.0070) | -0.0030 (0.0098; 0.0118) | +0.0728 (0.0192) | open: as arm 3 on signal, worse on denoising; 2 seeds |
| 18 | 1 kb chunks, half of the bins | 2 | +0.0108 (0.0034; 0.0019) | +0.0096 (0.0036; 0.0019) | -0.0044 (0.0109; 0.0082) | -0.0095 (0.0189; 0.0117) | +0.0034 (0.0124) | open: 2 seeds |
| 17 | 4 kb chunks in an assay | 2 | +0.0100 (0.0041; 0.0018) | +0.0094 (0.0047; 0.0017) | +0.0105 (0.0096; 0.0158) | +0.0168 (0.0150; 0.0291) | +0.0695 (0.0234) | open on `gwcorr`; denoising worse; 2 seeds |
| 10 | schedule from many inputs to few | 2 | +0.0083 (0.0038; 0.0021) | +0.0095 (0.0039; 0.0016) | +0.0131 (0.0077; 0.0202) | -0.0000 (0.0065; 0.0200) | +0.0128 (0.0198) | open: 2 seeds |
| 11 | accessibility hidden more often | 2 | +0.0086 (0.0043; 0.0047) | +0.0044 (0.0040; 0.0015) | -0.0154 (0.0118; 0.0078) | -0.0200 (0.0200; 0.0118) | +0.0498 (0.0224) | no lead at 2 seeds |
| 15 | whole positions and binomial split | 2 | +0.0126 (0.0034; 0.0040) | +0.0021 (0.0035; 0.0049) | +0.0120 (0.0099; 0.0107) | +0.0014 (0.0126; 0.0135) | -0.2726 (0.0401) | keeps the denoising gain and the full-input gain; the thinned gain is lost; 2 seeds |
| 14 | whole positions, 10 kb spans | 2 | +0.0064 (0.0043; 0.0039) | +0.0029 (0.0054; 0.0035) | -0.0000 (0.0055; 0.0071) | +0.0003 (0.0108; 0.0110) | +0.0424 (0.0135) | no lead |
| 1 | few inputs | 2 | +0.0034 (0.0049; 0.0017) | +0.0089 (0.0044; 0.0029) | +0.0222 (0.0073; 0.0139) | +0.0013 (0.0125; 0.0149) | +0.0136 (0.0163) | no lead: thinned `gwcorr` up as expected, full NLL worse |
| 5 | many inputs | 2 | +0.0012 (0.0032; 0.0053) | -0.0137 (0.0048; 0.0017) | +0.0059 (0.0061; 0.0074) | +0.0344 (0.0274; 0.0427) | +0.0101 (0.0166) | no lead: thinned worse, as expected; full not better |
| 6 | both extremes | 2 | +0.0041 (0.0038; 0.0022) | +0.0011 (0.0040; 0.0016) | +0.0023 (0.0056; 0.0065) | -0.0084 (0.0120; 0.0121) | +0.0587 (0.0193) | tie |
| 4 | co-masking | 2 | +0.0020 (0.0037; 0.0017) | -0.0009 (0.0045; 0.0018) | +0.0118 (0.0063; 0.0140) | +0.0109 (0.0064; 0.0170) | +0.0352 (0.0142) | tie; expectation not met |
| 9 | loss on imputation entries only | 2 | +0.0037 (0.0035; 0.0062) | +0.0024 (0.0040; 0.0069) | -0.0056 (0.0104; 0.0185) | -0.0167 (0.0195; 0.0235) | -0.1006 (0.0455) | tie; the denoising figure has a seed error of 0.13 |
| 8 | half-window chunk | 2 | -0.0003 (0.0034; 0.0037) | -0.0020 (0.0033; 0.0035) | +0.0103 (0.0086; 0.0078) | +0.0058 (0.0142; 0.0115) | +0.0681 (0.0190) | tie on imputation, worse on denoising |
| 16 | 200 bp chunks in an assay | 2 | +0.0014 (0.0040; 0.0039) | +0.0017 (0.0033; 0.0066) | +0.0106 (0.0090; 0.0110) | +0.0070 (0.0083; 0.0157) | +0.0688 (0.0180) | tie |
| 12 | binomial split of every same-view entry | 2 | +0.0070 (0.0050; 0.0055) | +0.0013 (0.0047; 0.0024) | -0.0043 (0.0139; 0.0099) | -0.0067 (0.0196; 0.0122) | -0.2992 (0.0403) | as arm 2 |
| 19 | CRPS term of the loss line, alone | 3 | +0.0206 (0.0057; 0.0061) | +0.0199 (0.0052; 0.0023) | +0.0078 (0.0050; 0.0098) | +0.0166 (0.0088; 0.0256) | +0.0067 (0.0112) | reproduces the loss line's lead |
| 21 | CRPS term and whole positions | 3 | +0.0210 (0.0054; 0.0057) | +0.0201 (0.0057; 0.0038) | +0.0083 (0.0051; 0.0071) | -0.0017 (0.0098; 0.0119) | +0.0324 (0.0106) | not additive: +0.0004 and +0.0002 over arm 19 |
| 20 | CRPS term and 1 kb chunks | 3 | +0.0181 (0.0056; 0.0052) | +0.0164 (0.0058; 0.0032) | +0.0203 (0.0124; 0.0109) | +0.0080 (0.0059; 0.0167) | +0.0638 (0.0149) | not additive |

Mean combined rank of the kit among 33 entries (`rank_table.md`; mean over each arm's seeds,
computed by hand from the per-seed rows; full / thinned): plain (my 6 seeds) 19.6 / 18.7; whole
positions 16.1 / 15.9; 1 kb chunks 17.2 / 17.9; binomial split 19.0 / 18.7; CRPS term 14.4 / 15.1;
CRPS term and whole positions 14.2 / 13.7; plain with twice the windows (the kit's 2 checkpoints)
12.1 / 14.0. The rank is relative to these entries; it is not a challenge position.

## 8. Conclusions
1. One lead: a whole-position mask. In half of the training windows, 1 kb spans that cover 25% of
   the window are hidden in every visible assay at once. Over 6 seeds `gwcorr` rose by 0.0115
   under full inputs and by 0.0074 under thinned inputs, 3.3 and 2.7 seed-level standard errors.
   That is 0.8 times the gain of twice the training windows (+0.0140, kit `REFERENCE.md`), at
   equal compute. The per-seed levels are in `kit_table.tsv` source files: plain 0.559 to 0.577,
   whole positions 0.572 to 0.589 (full).
2. The lead is in the signal measures only. NLL moved by -0.007 (full) and -0.013 (thinned), both
   under one seed-level standard error. No NLL claim is made. ln mse moved by -0.046 in both
   conditions (about 2 paired standard errors).
3. The lead does not add to the CRPS term of the loss line: with the term, the position mask gave
   +0.0004 (full) and +0.0002 (thinned) in `gwcorr` (3 seeds per side). The mean rank under
   thinned inputs improved from 15.1 to 13.7, which 3 seeds do not resolve.
4. The binomial split lowered the denoising NLL by 0.29 (6 seeds) with imputation a tie.
   Limit: the pilot drops the pseudo-replicate halves that the real recipe trains on
   (`train_halves: pairs`), and the earlier pilot with those halves reached a denoising NLL near
   0.96 on its own scorer (`../iter/LEADS.md`, R2c). So this is not a lead over the real recipe.
   It is a way to get the denoising task without half files, and it is count-native.
5. The distribution of the number of visible assays moved the trade as expected and gave no net
   gain: few inputs helped thinned `gwcorr` (+0.009) and cost full NLL (+0.022); many inputs cost
   thinned `gwcorr` (-0.014). The default range lies between them.
6. Two-seed screens over-read. The 1 kb chunk arm fell from +0.0145 to +0.0056 between 2 and 6
   seeds. Four arms with 2 seeds sit between +0.008 and +0.014 (arms 13, 18, 17, 10); with 18
   arms screened, the best 2-seed figures are inflated. They are open, not leads.
7. Expectations that failed: co-masking (no thinned gain), the loss on imputation entries only
   (no gain), the whole-position arm under full inputs (a tie was expected; it gained).

## 9. The loop, measured
| step | time before | time after | note |
|---|---|---|---|
| queue wait | 0 to 15 min | 0 to 1 min | the 2080 Ti nodes of the shared partition were full of our own jobs; A5000 nodes were free |
| train 64,000 windows | 55 to 68 min on the shared partition (0.41 to 0.51 s a step; the loader waited on the network file system) | 7.2 to 8.3 min (0.055 s a step) | fix: copy the 3.8 GB of chr1 files and the genome to `/localscratch` once per lane (35 s); 12 CPUs |
| score | 693 s (3 passes of `iter_pilot.py`) | 150 to 200 s (kit) + 100 s (denoising) | the kit replaced my full and thinned passes |
| one item | about 70 min | about 12 min | 63 items ran in 6 lanes that share one work list (`queue.tsv`) |
Errors that cost time: (1) the staged tables first lacked the genome folder (30 items failed in
2 minutes; restarted); (2) I replaced the job script while lanes ran, which broke the scoring of 6
items (rescored); (3) a checkpoint trained from the staged copy keeps the staged paths in its
config, so `iter_pilot.py` needs `--remap` for it (the job script now adds it; the kit needed no
change).

## 10. Decisions
| id | date | choice | options | reason |
|---|---|---|---|---|
| M1 | 2026-12-25 | Thinned rule before the kit existed: control + 1 to 3 random assays by track name. Verdicts use the kit's rule. | blind-profile rule | The kit was not ready; the brief names the kit for verdicts. |
| M2 | 2026-12-25 | All arms and their plain seeds on A5000 GPUs of the shared partition, 12 CPUs, no lab-node GPU. | 2080 Ti | The 2080 Ti nodes were full; one GPU type for all paired arms. |
| M3 | 2026-12-25 | Training files staged on node-local disk, removed by a trap at lane exit (verified: 0 folders left on cs-venus-06, 22, 23). | node memory | Same bytes, so the same batch stream; 7.5 times faster. |
| M4 | 2026-12-25 | Reference = 11 plain seeds (6 mine, 5 of the kit). | my 6 only | More seeds; the two sets agree (0.5679 against 0.5716 in `gwcorr`). The kit's 5 ran on another GPU type. |
| M5 | 2026-12-26 | The binomial split is not called a lead. | call it a denoising lead | The real recipe already trains on halves; the pilot does not. |
| M6 | 2026-12-26 | Stop after 21 arms and about 7 hours. The four open 2-seed arms were not extended. | 4 more seeds each | The stop rule of the brief. |
| M7 | 2026-12-26 | Arms 19 to 21 ran from a second code tree with `losses.py` of the loss line; that file is not on this branch. | merge the loss branch | One file; no merge of a sister branch into this one. |

## 11. Not verified
- No full-scale training and no board: every figure is a 64,000-window chr1 pilot.
- The lead was not tested with `train_halves` on, at more windows, or with a longer context.
- The arms' denoising score matches the split arm's own corruption (a binomial half).
- The kit's 5 plain seeds were trained on a 2080 Ti; my seeds on A5000.
- `mask_prob_schedule` needs loader workers (the progress is set per batch in the workers).
- `tools/golden.py check` was not run (the change does not touch `src/candi`). 76 tests of the
  dataset, mask and iteration test files passed on the laptop.
- The blind column of section 2 is quoted, not recomputed.

# Round 2 (2026-12-26): the open arms, and hardening of the whole-position mask

Written before any round-2 result was read. All numbers will be pilot numbers on the shared kit.
"Lead setting" = arm 3 (whole positions, 1 kb spans, 25% of the window, half of the windows),
unless the sweep of R2.1 gives a setting that is better by more than the 6-seed resolution.
Resolution used: 0.0047 in `gwcorr` for 6 seeds against 6 (0.0115 / sqrt(6), kit `REFERENCE.md`);
0.0066 for 3 against 3. "Inside the resolution" for NLL, CRPS, scale error and coverage = the
difference is under 2 seed-level standard errors.

## R2.0 What changed in the loop
- Data: `explore/masking/root_h` = the chr1 pilot tree plus chr8 and the pseudo-replicate halves
  (`tools/t434/masking_slice.py`, datasets copied from the full dataset copy; chr1 counts are the
  same bytes, so the round-1 stream is unchanged). Staged to node-local disk as before.
- Every item also writes the full-input pass of `iter_pilot.py`, which holds the coverage of the
  central 90% and 50% predictive intervals and the mean probability integral transform.
- Extra scores of existing runs: `slurm/t434/masking_eval_solar.sh` (coverage; the kit with the
  DNA set to N or the cross-cell average set to zero, `tools/t434/masking_adapters.py`; the kit
  on every region of chr21).
- Under `train_halves`, `split_prob` now keeps the stored halves of a chosen same-view pair and
  moves its loss to every bin (test `test_split_under_halves_keeps_the_stored_halves`).

## R2.1 Open arms and the sweep: the bar
- Four open arms (13, 18, 17, 10) get seeds 2 to 5. An arm becomes a lead if its 6-seed `gwcorr`
  gain is above 0.0047 under both input conditions and above 2 seed-level standard errors, with no
  NLL loss above 2 seed-level standard errors. Expected: at most one passes; the 2-seed figures
  shrink by about half, as arm 7 did.
- Sweep around the lead setting, one factor at a time, 2 seeds: span 250 bp (10 bins) and 4 kb
  (160 bins); hidden fraction 10% and 50%; all windows (= arm 13). The best goes to 6 seeds if
  its 2-seed gain is above the lead's 6-seed gain (+0.0115 full). Expected: a flat optimum; 250 bp
  loses most of the gain (arm 16, 200 bp chunks, was a tie).

## R2.2 Hardening: the bar (from the coordinator)
The lead survives a condition if its `gwcorr` gain over the plain model of the same condition
stays above 0.0047 (0.0066 with 3 seeds), with NLL, CRPS, scale error and coverage inside the
resolution.
- (a) Halves on (`train_halves: pairs`), both arms, 6 seeds. Expected: the gain holds, because
  the position mask acts on the input side and the halves on the target side.
- (b) Twice and four times the windows, 3 seeds per arm. Expected: the gain shrinks with more
  training (a harder task is a regulariser for a short run); it may fall under the bar at 4 times.
- (c) Training on chr8 in place of chr1, 6 seeds; and the round-1 checkpoints scored on every
  region of chr21 (`--whole-chrom`). Expected: both hold.
- (d) Per target and per assay group, with the number of the 45 targets improved.

## R2.3 Mechanism: expectation
Scored with the DNA set to N, the lead's checkpoints lose more `gwcorr` than the plain
checkpoints (the position mask leaves only flanks, the cross-cell average and DNA at a hidden
span). Expected: lead loses at least 0.005 more than plain from DNA, and also more from the
average. Both ablations are out-of-distribution inputs, so the trained pair is the direct read:
plain and lead, each with `dna: off`, 6 seeds. Expected: (lead minus lead-without-DNA) is larger
than (plain minus plain-without-DNA).

## R2.4 Binomial split with the halves on: expectation
Pair: halves on, against halves on with `split_prob` 0.5; 3 seeds. With the halves on, the plain
model already trains the denoising task on cross-view pairs. Expected: the split lowers the
denoising NLL by under 0.05 (against 0.29 without the halves).

# Round 2 results (2026-12-26; all pilot numbers)

Sources: `pairs_r2.tsv` (arm minus its own reference; written by `tools/t434/masking_pairs.py`),
`kit_table_r2.tsv` (arm minus 11 plain seeds; `masking_kit_read.py`), `breakdown_*.tsv`,
`sacct_r2.txt`. A cell reads "difference (seed-level standard error)". `gwcorr` is given for
the full-input condition and then for the 3-input condition. All 79 training items and all 48
extra-score items finished; no item is in `failed/`.

## R2.5 Open arms and the sweep (against 11 plain seeds)
| arm | seeds | gwcorr full | gwcorr 3 inputs | verdict against R2.1 |
|---|---|---|---|---|
| whole positions, every window | 6 | +0.0099 (0.0028) | +0.0052 (0.0026) | passes; not better than the lead setting |
| 4 kb chunks in one assay | 6 | +0.0068 (0.0021) | +0.0064 (0.0019) | passes; smaller than the lead setting |
| 1 kb chunks, 50% of the track | 6 | +0.0055 (0.0027) | +0.0041 (0.0027) | fails (3 inputs under 0.0047) |
| many-to-few schedule | 6 | +0.0038 (0.0024) | +0.0063 (0.0018) | fails (full under 0.0047) |
| whole positions, 50% of the window | 6 | +0.0125 (0.0029) | +0.0097 (0.0018) | equal to the lead setting (+0.0009 / +0.0023 against it); denoising NLL +0.0312 (0.0190) |
| whole positions, 10% of the window | 2 | +0.0107 | +0.0058 | not above the lead setting |
| whole positions, 250 bp spans | 2 | +0.0105 | +0.0026 | scale error +0.0107; dropped |
| whole positions, 4 kb spans | 2 | +0.0028 | -0.0003 | gain lost |
The expectations held: the 2-seed figures shrank, and the optimum is flat. The lead setting
stays (1 kb spans, 25% of the window, half of the windows).

## R2.6 Hardening of the lead setting (arm minus the plain model of the same condition)
| condition | seeds | gwcorr full | gwcorr 3 inputs | NLL full | scale error full | 90% coverage | verdict |
|---|---|---|---|---|---|---|---|
| pilot recipe, 200 regions | 6 v 6 | +0.0132 (0.0039) | +0.0096 (0.0031) | -0.0069 (0.0105) | -0.0022 (0.0022) | -0.0005 (0.0025) | survives |
| (a) halves on, both arms | 6 v 6 | +0.0052 (0.0028) | -0.0005 (0.0029) | -0.0026 (0.0080) | -0.0027 (0.0041) | +0.0002 (0.0032) | fails with 3 inputs; at the bar with full input |
| (b) twice the windows | 3 v 3 | +0.0073 (0.0035) | +0.0025 (0.0045) | -0.0072 (0.0184) | +0.0008 (0.0042) | -0.0016 (0.0040) | survives with full input only |
| (b) four times the windows | 3 v 3 | +0.0123 (0.0036) | +0.0123 (0.0053) | +0.0107 (0.0101) | -0.0026 (0.0050) | -0.0040 (0.0021) | survives; coverage at 2 standard errors |
| (c) trained on chr8 | 6 v 6 | +0.0086 (0.0032) | +0.0028 (0.0016) | +0.0018 (0.0107) | +0.0034 (0.0017) | -0.0009 (0.0026) | survives with full input only |
| (c) all 912 regions of chr21 | 6 v 6 | +0.0130 (0.0039) | +0.0092 (0.0032) | -0.0053 (0.0100) | -0.0028 (0.0020) | not scored | survives |
- (d) Targets improved of 45 (`gwcorr`): pilot recipe 40 full and 36 with 3 inputs
  (accessibility 3/3, narrow marks 22/23, broad marks 15/19 at full input); halves on 29 and 19;
  chr8 34 and 29; twice the windows 27; four times the windows 29.
- CRPS and the oracle-scaled CRPS were inside 2 seed-level standard errors in every row.
- The halves alone raised `gwcorr` by +0.0090 full and +0.0099 with 3 inputs over the plain
  pilot model (6 seeds against 11). With the halves on, the position mask added +0.0052 at full
  input and nothing with 3 inputs. The expectation of R2.2 (a) was wrong.
- The gain did not shrink with more training (the expectation of R2.2 (b) was wrong); the
  4-times pair was trained with the halves off.
- Verdict: the lead holds on the pilot recipe across regions, training chromosome and training
  length. It fails the condition that matters most for the real recipe (halves on).

## R2.7 Mechanism
Loss of `gwcorr` when an input is removed at scoring time (same checkpoints, 6 seeds each):
| input removed | lead, full | plain, full | lead, 3 inputs | plain, 3 inputs |
|---|---|---|---|---|
| DNA set to N | -0.0055 | -0.0083 | -0.0191 | -0.0163 |
| cross-cell average set to zero | -0.3451 | -0.2970 | -0.5215 | -0.4608 |
- The position mask did not make the model lean on DNA more (difference +0.0028 full and
  -0.0028 with 3 inputs; seed-level standard errors 0.004 to 0.005).
- The position mask made the model lean on the cross-cell average more (extra loss 0.048 full
  and 0.061 with 3 inputs; seed-level standard errors 0.016 and 0.018).
- Trained pair, 6 seeds each: with DNA minus without DNA was +0.0012 (0.0041) full and +0.0049
  (0.0031) with 3 inputs under the position mask, and -0.0032 (0.0056) and -0.0005 (0.0039) under
  plain training. No DNA effect on `gwcorr` was resolved in either. CRPS was lower with DNA by
  0.018 to 0.020 in both (1 standard error). The position-mask gain without DNA was +0.0088
  (0.0057) full and +0.0041 (0.0039) with 3 inputs.
- The expectation of R2.3 was wrong for DNA and right for the average.

## R2.8 Binomial split with the halves on
Denoising NLL: -0.0038 (0.0046), 3 seeds against 6. `gwcorr` +0.0020 full and -0.0023 with 3
inputs. The halves alone moved the denoising NLL of the plain model from 1.417 to 0.983. The
split adds nothing once the halves are on. The expectation held.

## R2.9 The loop, measured
- Serial lanes on the slower A5000 nodes: 22 to 34 minutes per item. Fix: 3 items share one GPU
  (`masking_plane_solar.sh`); 5 such lanes finished 50 items in 2 h 20 min.
- Per 64,000-window training: 7 to 8 minutes alone on a GPU, about 10 minutes with 3 on one GPU
  of cs-venus-06, 15 to 17 minutes on cs-venus-22 and cs-venus-23. Kit score 150 to 230 s.
  Whole-chromosome kit score 632 s.
- GPU job hours of round 2: 25.4 (`sacct_r2.txt`, jobs 533439 to 533763), of which about 9 h
  were lost in the cancelled serial lanes.

## R2.10 GPU-hours for a full-scale test of the lead on Solar
Assumptions: the real recipe (`configs/t434/holiday/base_trainonly.json`: 160,000 windows =
20,000 steps of batch 8, halves on, whole genome), one pair (plain, position mask), 6 seeds each.
- Step rate measured: 0.055 s per step with the data on node-local disk; 0.41 to 0.51 s per step
  from the network file system. The whole-genome tree is 234 GB (`t434_iter/root_full`).
- Training: 12 runs x 20,000 steps = 3.7 GPU-hours if the tree is staged on local disk, or 27 to
  34 GPU-hours from the network file system.
- Scoring on chr21 (whole chromosome, 45 targets, 2 conditions): 632 s x 12 = 2.1 GPU-hours.
- Total: about 6 GPU-hours staged, about 35 GPU-hours not staged. Whole-genome scoring was not
  measured; a linear scale-up from chr21 gives about 12 GPU-hours per checkpoint.

## R2.11 Decisions (2026-12-26)
- Reference of each hardening pair = the plain model of the same condition, same GPU type;
  options were the 11 plain pilot seeds; reason: the condition itself moves the score.
- The 50% setting went to 6 seeds, because its 2-seed gain exceeded the lead's +0.0115.
- Three items share one GPU; options were more serial lanes (limit of 6 jobs); reason: time.
- Five staged copies of the cancelled serial lanes were found on the nodes after the run and
  were removed (jobs 533443 to 533446 and 533503); the three nodes now hold none.

## R2.12 Not verified
- The halves-on pair at four times the windows, and the lead on the whole genome.
- Another set of scoring chromosomes (the kit scores chr21 only).
- `tools/golden.py check` was not run. Tests for the mask arms passed on the laptop (7 tests).
- The 2-times and 4-times pairs have 3 seeds; their resolution is 0.0066.
- The removal tests (DNA set to N, average set to zero) are out-of-distribution inputs.
