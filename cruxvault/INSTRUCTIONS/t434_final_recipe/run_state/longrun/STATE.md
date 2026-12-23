# State (t434). Rewritten, never appended. Cap 5 KB. 2026-12-22 evening (outage starts 2026-12-23).

## Goal now
Have, when access returns (about 2027-01-06), the four boards for the final model AND every
variant (PI, D302). Boards (PI wording, D296): (1) the challenge's validation board, (2) the
blind board as originally released, (3) the blind board with the corrected tracks, (4) our
own imputation, correction and calibration board. Meanwhile, on Solar (stays reachable):
explore trained intermediate drafts, the PI's chain-of-thought analogy (G52, D323).

## Fixed facts
Branch exp/t434-final-recipe (PR 88; the PI merges). Compute limit 391,000 CPU-h, GPUs
allowed (D329, PI); raises PI only; about 389,300 reserved. miniCANDI has about 1 M
parameters (param_budget 1000000.0), NOT 2.35 M. The only dataset version to use:
eic_v1_7_acc34of34 (hash 00b1d61e...); Fir /scratch/mforooz/t434_rebuild_v2/tables/...;
Solar /project/compbio-lab/mfa76/eic/eic_v1_7_acc34of34 (tables_solar; verification was
PENDING at last read). Old versions: cruxvault/results/t434/final/EIC_RETIREMENT_PLAN.md.
/scratch/mforooz/onion on Fir holds the CURRENT count stores; never pack or remove it.
Globus works Fir, Nibi, Solar (D317). Collision rules with the other session: D309, D322.
Recipe v2 unchanged: 3-seed mean; run-type tag cap; mean-matched blend with the
neighbour-cell ridge at model weight 0.25; no shrinkage; `fits` {} (D97 holds).

## Queued on Fir (nothing can be fixed until access returns)
| family | what | ledger (branch) |
|---|---|---|
| t434_final, fboard, ficc, frival, b2 | final model: last training resume, validation board, board 4, rivals | results/t434/final/**/JOBS.tsv (final-recipe) |
| t434_h_* | peakw, lxs, coarse_ms (seeds 0,1), base (seeds 3-7) | results/t434/holiday/JOBS.tsv (exp/t434-holiday) |
| t434_g_* | longctx, coreassay, blindtask, longctx_coarse (seeds 0-2), avgdrop, reqdrop (0,1), longctx2048 (0) | results/t434/gz2/JOBS.tsv (exp/t434-gz2-variants) |
| t434_i_* | self-conditioning 1 M (K 1,2,4), without uncertainty (K 1,2), 4 M (K 1,2), plain 4 M; draft set (D329): coarse 400 bp, deep supervision, equal-compute baseline, coarse 1.6 kb, latent scratchpad; all queued (678 jobs) | results/t434/iter/JOBS.tsv (exp/t434-iter) |
| t434_h_blind_* | blind boards: final + 4 first variants (queued, 37356ad2); 10 second-wave entries queued (c514f9fc, D328) | results/t434/final/holiday_blind/JOBS.tsv |
Registered looks: 32 (D320, D327). longctx2048's two looks are registered and NOT queued.
Guards: t434_guard_w1/w2, t434_g_guard/guard2 hold pending jobs at 975K scratch files.
Fir's job table is cluster-wide (500,000); submissions retry, never cancel to make room.

## When access returns, in this order (decision rows D1-D333: log/LOG-20261223T032523Z.md)
1. `hpc up fir`; ONE `sacct` over the ledger ids per family; list FAILED, TIMEOUT, CANCELLED.
2. Check each blind log prints TABLES = eic_v1_7_acc34of34 and, for iterative entries, the
   pass count (MINICANDI_ITER) that was registered. A mismatch voids that entry's score.
3. Validation: `bash slurm/t434/submit_finalboard.sh status`, then `pull`; variants under
   /scratch/mforooz/t434/{holiday,gz2,iter}/...; stamp rows (`tools/leaderboard.py add`, `check`).
4. Blind: fir:/scratch/mforooz/t434/holiday_blind/<entry>/entry/board_moesm{2,4}.tsv. If a
   collect failed, rerun collect from the per-track scores; never rescore with new settings.
5. Rival rows from scores.json (`results/t434/final/rivals/runall.sh`).
6. Board 4: confirm every entry uses one identical target set (41 against 43 explained an
   earlier gap). Read coreassay and blindtask on the 18 core-mark validation experiments.
7. Untar what is needed from /scratch/mforooz/t434/_packed and the per-entry tars.
8. Retire the "after the outage" rows of the retirement plan (PI approval per row).
9. Test the recorded-lab request on the validation board (PI yes, D334; `predict --lab own`,
   exp/t434-proto-train; under 170 CPU-h; a test, not a recipe change).
10. Report to the PI: 15 entries on four boards; longctx2048 and the draft set have no blind boards.

## What the prototypes and pilots said
Rendering, likelihood, peak height: recipe v2 stays; low signal peaks are the price of a
squared-error score. No single model replaces the blend. Gazing 2: the model loses most to
the ridge at 5-25 kb on broad marks; the blend gain sits in assays absent from blind.
Iteration with untrained models is worse (Solar). Self-conditioning: a paired pass-2 gain of
about 0.005 NLL at 1 M, +0.0004 and -0.0027 at 4 M (D330), not above the baseline's seed spread; too short a pilot.

## Open
Solar: rounds curve and training depth (D331); coarse-draft, deep-supervision and scratchpad arms
(exp/t434-iter: results/t434/iter/DESIGN.md; full-scale on Solar allowed, 2 GPU jobs, D330). Dataset copy on Solar: verify.
Training-side prototype summaries: fir:/scratch/mforooz/t434/proto/train/summary_*.txt.
Verified on Fir by a test run: training of peakw, lxs, coarse_ms, base (D335). Unverified:
gazing, iterative and draft variants; scoring from a variant kit; every blind step.
