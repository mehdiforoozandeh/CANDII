# t399 report: Average-anchored miniCANDI on extension counts

Written by the coordinator from the build agent's hand-back (2026-12-04), with the PI's yes. Branch exp/t399-average-anchor, head cc941816.

The blind and validation boards are done for both seed-0 models. At 1 seed, the verdict on the anchor hypothesis is **against**. The metrics on the 256 held-out regions still wait on Fir.

## Results

"Anchored" means mu = s·(Average·2^24/1e6 + 0.1·l_a)·exp(eta) with avg_dropout 0.3. "Plain retrain" means the extension-count retrain, seed 0. Both read tables eic_v1_3 and used the same scorer.

**Blind boards (51 experiments, 25 teams plus the entry; model inputs from the uncapped blind reads).** Sources: blind_summary.tsv, blind_*/board_stats.tsv.

| entry | original-truth position | normalized-truth position | mean combined rank, original / normalized | median gwcorr | median gwspear | median mse |
|---|---|---|---|---|---|---|
| anchored | 17/26 | 20/26 | 16.30 / 18.59 | 0.351 / 0.363 | 0.296 / 0.197 | 3.32 / 2.31 |
| plain retrain | 17/26 | 18/26 | 16.02 / 16.41 | 0.358 / 0.384 | 0.363 / 0.225 | 5.16 / 1.93 |
| observed-count floor | 17/26 | 2/26 | 12.26 / 8.18 | 0.838 / 0.707 | 0.664 / 0.481 | 5.10 / 1.60 |

Per assay, by mean combined rank:
- Original truth: the anchored model beat the plain retrain on 3 of 8 assays: H3K36me3 (M16) 9.1 vs 12.7, M20 19.2 vs 19.6, H3K4me3 (M22) 1.2 vs 2.7. It was worse on the other 5.
- Normalized truth: it beat the plain retrain on 2 of 8 assays: H3K27me3 (M17) 19.6 vs 20.3, M20 18.1 vs 18.3. It was worse on the other 6.
- Full per-assay medians: blind_summary.tsv.

**Validation board (45 experiments, 10 round-1 entries plus the entry).** Sources: val_summary.tsv, val_*/SUMMARY.md.

| entry | position | scored | mean combined | median combined | median gwcorr | median gwspear | median mse |
|---|---|---|---|---|---|---|---|
| anchored | 2/11 | 43/45 | 4.38 | 3.0 | 0.595 | 0.356 | 1.44 |
| plain retrain | 2/11 | 43/45 | 4.60 | 4.0 | 0.599 | 0.328 | 1.12 |
| floor | 1/11 | 45/45 | 2.17 | 1.0 | 0.923 | 0.650 | 0.528 |

On the same 43 experiments the floor's mean is (2.167 × 45 − 2 × 1.0) / 43 = 2.221, because both dropped rows ranked 1.0. The models' means are over their 43 scored experiments. The position counts the 2 unscored experiments as worst.

**Anchor-hypothesis measures (blind, 102 rows; median over rows).** Source: h99/h99_summary.tsv.

| measure | anchored | plain retrain | overlap-count model | expectation |
|---|---|---|---|---|
| slope of log prediction on log Average | 0.80 | 0.78 | 0.59 | ≥ 0.9 |
| predicted / observed total | 0.87 | 0.86 | 0.59 | 0.8 to 1.25 |
| top-1 % predicted / observed | 0.47 | 0.50 | 0.31 | ≥ 0.5 |
| log correlation, prediction vs observed | 0.62 | 0.87 | 0.87 | none |
| position, original / normalized | 17 / 20 | 17 / 18 | 17 / 17 | ≤ 5 on both |

Verdict, 1 seed: against.
- The anchor did not move the slope, the total ratio or the top-1 % ratio clearly past the plain retrain.
- The anchor lowered the log correlation with the observed track from 0.87 to 0.62.
- The blind position did not move.
- Most of the gain over the overlap-count model came from extension counts, which the plain retrain shares.

**Held-out-region (p256) validation metrics:** not yet available. The eic_v1_3 baseline jobs 8481338-8481341 stalled while Fir was down and ended TIMEOUT, so the dependency cancelled 8481564. Resubmitted: baselines 8493749-8493752, anchored two-step 8493838, plain-retrain seeds 8493753-8493755. The legacy-form job 8247669 timed out at 24 h.

## Checks

- pytest on Fir (8127725 for this branch, 8127726 for main): the same 40 failures on both; 7307 passes on this branch, 7298 on main. Logs: /project/def-maxwl/mforooz/ONION/aux_t399/pytest/.
- golden.py check: 0 ULP against origin/main.
- Store parity with the plain retrain: both hold 1574 requests; requests_sha256 prefix 873a8a8c9c43 and evalset_sha256 prefix 4ece1ab354f2 match.
- Blind Average rebuild: on chr21, kept plus dropped equals stored, max error 1.0e-7; SHA-256 480678b8… (blind/FREEZE.md).
- Blind run dirs: weights matched the training checkpoints tensor by tensor.
- The floor ran through the same scorer on every board.

## Caveats

- Each model had 1 seed, so seed noise is not measured. The plain retrain's 3 seeds give a noise floor once their p256 metrics land.
- The floor is far above both models (original-truth gwcorr 0.84 vs 0.35-0.36). The model limits the score, not the conversion.
- The blind boards here used uncapped blind reads. The 50 M read cap (PR 80) moved the floor to 1 of 26 on both boards; the models have not been rescored on capped inputs.
- The blind Average's DNase-seq group covers 25 of 34 cells; the 9 single-end views are dropped. The other 35 groups are unchanged.
- C34M02 and C50M02 (validation DNase, single-end) have no prediction from either model; both models lose them equally.
- ENCSR806XIU has a truncated source FASTQ, so its rows carry that defect.

## Files and jobs

- Validation outputs on Fir: /scratch/mforooz/t399/entry/val_{anchor,t401}_seed0; collect jobs 8493627 and 8493671.
- Validation predictions: /scratch/mforooz/t399/val_pred/.
- Decisions: DECISIONS.md on this branch.
