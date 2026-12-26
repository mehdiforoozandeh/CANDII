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
