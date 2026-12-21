# Why miniCANDI may not rank first, and what the record says about the neighbor blend and the ensemble

Date: 2026-12-21. Read-only review. No job was submitted and no code was changed. Every number
below is copied from a file, and the path follows it. Paths are relative to
`cruxvault/results/t434/` unless they start with another folder. A path of the form
`origin/exp/t434-lead-X:...` is a file on that branch, read with `git show`.

## 0. Coverage of this review: read this first

**Two of the four sources were NOT read. The report is incomplete on them.**

| Source | Status |
|---|---|
| 1. Our recipe, boards, leads, run log, findings `f4*.md` | Read. 20 lead reports on `origin/exp/t434-lead-*` were read too. |
| 2. Architecture deck | Read: `cruxvault/presentations/t434-minicandi-architecture/` (`deck_src.html`, `SOURCES.md`). |
| 3. Older vault `~/Desktop/research/libbrechteam@sfu/CANDI/cruxvault` | **Not read.** The read-only agent that I gave this source to was stopped by a model safeguard (biology filter) before it returned anything. The stop message told me not to do that agent's work myself, so I did not. The same agent had `results/t390`, `results/t406`, `results/t370` and `results/t412_covfx` of the current vault; those folders are also unread. I cite them only where a t434 file or a finding file quotes them. |
| 4. Max's notes | **Not read directly.** `hpc` worked (no exit 69), but the path `/project/def-maxwl/maxwl/epi_imputation/notes_mirror/` does not exist on Fir; the folder holds only sprint data folders (`s02` to `s29`, `brk26`). I cloned his GitHub repository (commit `b07a2fe7`, 2026-12-20) to the scratchpad. The read-only agent that I gave it to was stopped by the same safeguard after it read only the opening of `notes/project_state.md` and `notes/key_findings.md`. I did not redo its work. Everything below on Max comes second-hand from our own `MAX_RECIPE_COMPARISON.md`, which read his repository at commit `a031d7ac` (2026-12-11). His sprints 30 to 34 of 2026-12-19 (scorer calibration, recalibration pilot, coverage breakdown, calibration benchmark) are unread by anyone on our side as far as I found. |

Pointers from the stopped agent, not verified: `notes/key_findings.md` sections Z (line 424) and
AA (line 445) for ensembles and the current recipe; sections Y to AA and sprints 26 and 27 for
rendering and the corrected board; `sprints/30_2026-12-19_break/*/report.md` for calibration;
`sprints/29_2026-12-09_recipe_prereg/prereg_draft.md` for untested ideas.

Decisions I made, because the brief left them open:

1. I used the GitHub clone when the Fir mirror was absent. Reason: `MAX_RECIPE_COMPARISON.md` section 4 records the same absence and the same substitute.
2. I did not repeat the two stopped reads. Reason: the stop message forbids it. Cost: sections on Max and on pre-t434 results are thin.
3. I read the lead reports from their branches and did not merge them. Reason: read-only brief.
4. The per-experiment rank table of section 1 is the board of **recipe version 1** (model share 0.625, ceiling, shrinkage, no tag cap). `valboard/board/SUMMARY.md` names its folder `entry_v2`, which is the second entry stage and not recipe version 2. Recipe version 2 has no score on any board (`.longrun/STATE.md`: "V2 is UNSCORED").

A caution that applies to every number: every result below was trained on tables `eic_v1_3`.
The audit found that 37 histone experiments in those tables had total counts 0.75 to 1.43 times
the correct value, and that only 16 of 34 accessibility training experiments were present
(`.longrun/LOG.md`, entries D244 and D253: "no old-vs-new difference may be attributed to the
recipe"). The six final models train on `eic_v1_7_acc34of34`. No old number transfers exactly.

## 1. Board 1: the challenge validation board (45 experiments, 10 published entries plus ours)

State. Recipe version 1 placed 2 of 11 on the organizers' statistic (score mean 0.273889); an
earlier single-seed entry with a 20 M depth cap placed 1 of 11 at 0.255185 (`.longrun/DECISIONS.md`
D183; `valboard/VALBOARD.md`). The nearest scored arm to recipe version 2 (mean-matched blend,
model share 0.25, run-type tag cap, no shrinkage, three seeds, old tables) scored 0.2089, rank 1,
0.078 ahead of Avocado (`origin/exp/t434-lead-xcell-blendfix:cruxvault/results/t434/leads/xcell-blendfix/RESULT.md`, section 8.2).
Noise: chromosome resampling SD about 0.005; a bootstrap over experiments gives a half-width of
about 0.04 (`room_diag/ROOM.md`, Terms and section 6).

Ranked reasons for not being first:

1. **The final models are a new draw on new data, and the seed spread is larger than the margin.** Three single seeds of the unchanged model alone projected to 0.2904, 0.3050 and 0.2731, a range of 0.0319 (`origin/exp/t434-lead-bigger-model:.../leads/bigger-model/RESULT.md`, section 2). The lead over Avocado was -0.013 for the model alone with the cap and no shrinkage, and +0.0026 (SD 0.0050) for the three-seed blend at share 0.625 with no ceiling (`ROOM.md` section 1).
2. **Rare acetylation marks in cell types with many assays.** Avocado is first on all 8 acetylation marks that have one validation experiment; miniCANDI is second on 7. Mean combined rank on "other acetylation and H2A.Z" (11 experiments): 2.81 against 1.82. In cell types with more than 12 training assays (21 experiments): model alone 4.29, blend 3.25, Avocado 2.10 (`ROOM.md` sections 2.3 and 3.1).
3. **Broad active and repressive marks sit at or near the rank cap.** From `valboard/board/SUMMARY.md` (recipe version 1), mean combined rank by assay: H3K79me1 8.8 (1 experiment), H3K36me3 6.27 (3), H3K18ac 6.0 (1), H3K9me3 5.7 (3), H3K27me3 4.0 (3; K562 at 10.0), H3K79me2 4.0 (3), H4K20me1 3.67 (3). Sharp marks are fine: H3K27ac 1.33, H3K4me3 1.67. Thirteen of 45 experiments have a combined rank of 5 or worse; 9 are first. These marks are not noise-limited: ceilings are 0.71 to 0.91 (Pearson, 25 bp) and the model is at 0.27 to 0.72, level with the plain average on four of five marks (`origin/exp/t434-lead-headroom:.../leads/headroom/RESULT.md`).
4. **The squared error on tall bins, and the order of background bins.** Mean rank per measure over the 45 (same file): error on the top 1% of bins by our own prediction 6.58; error on the top 1% by truth 5.09; promoters 4.47; gene bodies 4.16; enhancers 4.09; all bins 3.80; rank correlation 3.36; linear correlation 2.33. Nineteen experiments rank 9 or worse on the first measure, with H3K36me3 (10, 11, 11), H4K8ac, H4K91ac and H2BK12ac at 11. `ROOM.md` section 2.2 shows that every strong entry pays on that first measure (Avocado 5.82), so the real gap is the common height error: matching Avocado on all six error measures would move the board mean by -0.050 (section 2.5).
5. **Cells that lose.** By cell (same file): K562 (C24: H3K27me3 10.0, H3K79me2 5.0), C36 (H3K36me3 7.9), C09 (H3K4me1 7.0), C31 (H3K79me2 6.0), C47 (H3K36me3 5.9), mesenchymal stem cell (C27: H3K79me1 8.8, H3K18ac 6.0), H1 (C17: H3K9me3 9.1).
6. **Two DNase-seq experiments were filled with the plain average** (ranks 5.1 and 9.8). With model predictions the board mean improved by 0.0076 (1.5 times the noise); vagina went to rank 1.0, and OCI-LY7 got worse (6.7 to 7.1) (`origin/exp/t434-lead-dnase-fills:.../leads/dnase-fills/RESULT.md`). The final tables hold all three validation accessibility experiments (`.longrun/LOG.md` D267), so this gain should arrive, and the OCI-LY7 loss with it.
7. **Without the neighbor blend the model is second at the recorded depth** (0.2957, rank 2, gap +0.031 to Avocado) and first only with the tag cap and no shrinkage (0.2622, gap -0.013) (blend-fix report, section 8.2). See section 7.

## 2. Board 2: the blind board as released in 2019 (51 experiments, 25 published entries)

State. **No formula-head recipe of ours has a blind score.** Blind entry 1 (recipe version 1) was
registered, stopped at the blend, and its two looks are spent with no score
(`final/BLIND_REGISTRATION.md`, line 21). Our only positions are from an older single-seed model:
11 of 26 (`cruxvault/f441_*.md`; `.longrun` D79), after 16 of 26 and 17 of 26
(`cruxvault/f436_*.md`, `cruxvault/f423_*.md`). Max's three-training ensemble scored 0.197, first
of 26, against 0.301 for the best published entry; his single trainings placed first (0.219),
first (0.217) and tenth (0.332) (`MAX_RECIPE_COMPARISON.md` section 1.2, second-hand).

Ranked reasons for not being first:

1. **Track height at the blind processing.** All 51 blind targets are paired-end at a median 213.5 M reads against 43.6 M single-end on validation (`cruxvault/f438_*.md`). The truth was made at exactly 60 M tags with each experiment's own fragment length (`cruxvault/f439_*.md`). Max's margin was 0.010 at typical processing and 0.104 at the requested processing, carried by 12 H3K4me3 and H3K27ac experiments (`MAX_RECIPE_COMPARISON.md` section 3.1). The squared-error measures set the rank: with a correlation above the Average on 34 of 51 targets the position moved only from 17 to 16 (`cruxvault/f433_*.md`).
2. **The blend lowers height on paired-end targets.** The ridge is fitted on mostly single-end training tracks. On the one paired-end validation experiment (H3K9ac) the model alone ranked 1 with best slope 1.02; the plain blend at share 0.25 ranked 6 with best slope 2.10 (`BLIND_RISK_CHECKS.md` section 4). The mean-matched form moved it back to rank 1 or 2, but "its safety on paired-end targets rests on three experiments" (blend-fix report, TL;DR). In a fold test the mean-matched blend made heights worse than the model alone on all 3 paired-end histone libraries (`origin/exp/t434-lead-pe-fold:.../leads/pe-fold/RESULT.md`, TL;DR). On the 51 blind targets the ridge level is low on H3K27ac, H3K4me3 and H3K4me1 (median 0.44 to 0.54) and the model's core mean is low (median 0.85; 14 below 0.8) (same file, section 8).
3. **H3K4me3.** The older model lost to the Average on all 5 blind H3K4me3 targets (`cruxvault/f431_*.md`). Max measured that blind H3K4me3 needed taller tracks (best slope about 1.4) (`MAX_RECIPE_COMPARISON.md` section 2). Best slopes on validation at share 0.25 run from 0.44 to 2.2, so no single height rule fits (`BLIND_RISK_CHECKS.md` section 3).
4. **Seed luck.** One of Max's three trainings placed tenth; his three trainings differed ten-fold in H3K4me3 peak height (`MAX_RECIPE_COMPARISON.md` sections 1.3 and 2).
5. **Accessibility.** Max's recipe sat at the cap of 0.5 on DNase-seq and ATAC-seq; his ATAC-seq core reached about 64,900 in a few hundred bins. Our ATAC-seq towers are not measured: no non-blind ATAC-seq core exists (`BLIND_RISK_CHECKS.md` section 2). Recipe version 2 has no ceiling.
6. **A table mismatch.** The blind tables, the blind Average drop list and the class-average control derive from `eic_v1_3`; the final models come from `eic_v1_7_acc34of34` (`final/BLIND_REGISTRATION.md` section 6; `.longrun/LOG.md` D280, D281).
7. **Nine measures on blind, eight on validation.** The variance-weighted error is ranked on blind only, so validation never tested it (`BLIND_RISK_CHECKS.md` section 1).

## 3. Board 3: the blind board with corrected tracks

State. Our older row is 9 of 26 (`cruxvault/f441_*.md`; `.longrun` D79). Every prediction of Max
placed 17th to 19th; his one first place there (0.229 against 0.280) is the full CANDI model with
a fitted affine map onto the training average, a different model and recipe
(`MAX_RECIPE_COMPARISON.md` sections 1.2 and 3.5, second-hand). Not found: any score of a
formula-head model of ours on this board (looked in `blind1/`, `blind2/`, `final/`, `.longrun/`).

Ranked reasons for not being first:

1. **The truth is quantile-normalized and our track is not.** Recipe version 2 keeps `moesm4_qn: false`. On validation the arm with quantile normalization did not win: floored mean raw R2 +0.0442 [-0.0222, 0.1125], median correlation -0.0308 [-0.0456, 0.0505]; verdict keep the default (`arms/fork4/FORK4.md`). That test normalized over 3 chromosomes, not the genome, and measured no seed noise.
2. **The organizers' corrected tracks and normalization code are not public**, so exact reproduction of the truth is testable only on training, validation and uncorrected blind tracks (`.longrun/STATE.md`, "Limits on reproduce exactly").
3. **Broad marks lose to the Average on the normalized truth** (model minus Average, median correlation -0.020 [-0.037, -0.006]); 33 of 51 blind targets are broad marks (`cruxvault/f431_*.md`). A per-group shrinkage gained 5 to 7 median rank places on background errors here and lost 5 to 10 on the top-1% error (`cruxvault/f436_*.md`). Recipe version 2 has no shrinkage.
4. **All reasons of board 2 that concern the model** (seed luck, blend on unseen processing, accessibility) apply. The processing differs: single-end, deduplicated, 30 M ChIP-seq, 50 M DNase-seq (`blind1/stamps/blind1_moesm4.json`), which is close to the training tracks, so reason 1 of board 2 is weaker here.

## 4. Board 4: our imputation, correction and calibration board (256 regions)

State (old tables, `boards/BOARDS.md`): composite rank interval [1, 8]; **strict first place
fails**.

Ranked reasons for not being first:

1. **`specific_variance_recovered_above_noise`: ours 0.4336, Max's head on our U-Net 0.5041, gap -0.0705 against a floor of 0.0478** (`boards/BOARDS.md`; `icc/ICC.md`). This one metric denies strict first place. Cause: not found in the files I read.
2. **Against the rivals alone the strict test fails on `depth_law_abs_log2_error_never_trained`** (ours 0.1489, ChromImpute 0.0004, floor 0.0341). The file calls the metric degenerate for a rival (`boards/BOARDS.md`).
3. **eDICE is 0.0281 better on the scale-corrected count CRPS** (1.1208 against 1.1489; floor 0.0304; a tie at 92% of the threshold). On the headline `count_crps` we lead eDICE by 0.1330 against a floor of 0.0446 (`boards/BOARDS.md`).
4. **Calibration comes from the model alone.** The calibrated distribution step is dropped by ruling (`recipe/RECIPE.md`). The distributions are too narrow: 90% coverage 0.941 to 0.943 per seed, 0.952 for the ensemble, 0.961 calibrated (`calibration_diag/DIAGNOSIS.md`, finding 1). A new head on the frozen model moved the pooled PIT deviation by -0.0006 against a seed SD of 0.010 (`origin/exp/t434-lead-calibration:.../leads/calibration/RESULT.md`).
5. **The rival rows are on the old tables** (section 9). The new board version `icc.p256.v1_7` refuses them (`.longrun/LOG.md` D276), so until they are rebuilt there is no field to be first in.

## 5. Every idea tested

Board mean: lower is better. "r" is the Pearson correlation of the rendered track.

| Idea | Where | Effect, with its noise | Verdict |
|---|---|---|---|
| Neighbor ridge blend, share 0.625 against model alone | `room_diag/ROOM.md` D | -0.0244 board mean (bootstrap SD 0.0054; over experiments [-0.013, +0.064]) | works on validation |
| Share 0.25 against 0.625 | `capsweep/w/SWEEP.tsv`; `ROOM.md` D | combined rank 3.20 against 3.48 (43 experiments); board 0.2423 against 0.2462 (37) | works; share also fitted on training libraries: best 0.375, 0.25 within 1.8 SE (lead shrink-train) |
| Mean-matched blend against plain blend | blend-fix report 8.2 | -0.013 (SE 0.012) to -0.031 (SE 0.017) | direction only, 1 to 2 SE; adopted |
| Run-type tag cap, model alone | diagnosis lead, section 14; `.longrun` D123 | 0.2957 to 0.2867 (frozen shrinkage), 0.2622 (no shrinkage); noise 0.005 | works for the model alone; +0.014 (SE 0.013) for the blends |
| No shrinkage against training-fitted shrinkage | blend-fix 8.2 | 0.2089 against 0.2415 | best on validation; was the worst rule on training libraries (diagnosis lead) |
| Per-assay ceiling sweep | `capsweep/SWEEP.tsv` | combined rank 3.4767 from ceiling 80 to none; worse below 20 | no effect; dropped |
| Shrinkage factor sweep 0.55 to 1.3 | `capsweep/rho/SWEEP.tsv` | combined rank 3.34 to 3.56 | flat |
| Model predicts the 2 filled DNase-seq experiments | lead dnase-fills | -0.0076 (noise 0.005) | works (one experiment gains, one loses) |
| Mixed control against predicted control | `ROOM.md` C9; `arms/fork7` | predicted alone: median r 0.632 to 0.568 [-0.071, +0.004] | mixed kept |
| Quantile normalization on corrected processing | `arms/fork4/FORK4.md` | R2 +0.044 [-0.022, +0.113]; r -0.031 [-0.046, +0.051] | not adopted |
| Geometric seed mean, no ceiling | `arms/fork6_smooth/FORK6S.md` | ensemble delta 0.0008, inside 2 x seed SD 0.0043 | no effect |
| Attention over cell types after prediction (replaces ridge) | `xcell_attn/RESULT.md` | 0.283 against 0.256 for the ridge (noise 0.005, projection error 0.004) | does not work |
| Ridge predictor groups | `xcell_attn/RIDGE_SPLIT.md` | same-cell only 0.302; plus cross-cell mean 0.256; plus 5 nearest cells 0.254; nearest only 0.307 | the 5 neighbors add 0.002 (noise 0.005) |
| Attention over cell types inside the model | lead attn-inmodel | built, never trained | not tested |
| Learned cell-type embedding | lead xcell-embed | r +0.007 (SE 0.006, seed noise 0.005); rich cells -0.007 (SE 0.005) | does not work |
| Cross-cell SD, median, interquartile range as inputs | lead xcell-stats | r -0.0045 and -0.0082 (seed noise 0.0027) | does not work |
| Training mask that matches the scored task | lead masking | rich cells r at 800 bp -0.007 (SE 0.006) | does not work |
| Model 4 times larger (4.0 M parameters) | lead bigger-model | 0.2830 against seeds 0.2731 to 0.3050 | tie |
| Tuned size and learning rate (1.4 M, 0.002) | `origin/exp/t434-lead-hpo:.../leads/hpo/RESULT.md` | r +0.0224 against seed SD 0.0209 (1.07 SD) | tie |
| Coarse-scale loss term | `leads/coarse-loss/RESULT.md` | board 0.279 against 0.280 (seed SD 0.019); broad r +0.02; sharp squared error +31% to +42% | trade, not adopted |
| Redesigned DNA encoder | lead dna-encoder | r -0.002 at 25 bp (seed noise 0.005) | no value |
| Continuous Poisson tail in rendering | `origin/exp/t434-lead-rendering:.../leads/rendering/RESULT.md` | model alone -0.0106 [-0.027, +0.002]; at share 0.25 +0.0006; rank correlation -0.044 | small gain only without the blend |
| Shrinkage fitted on training libraries | lead shrink-train | -0.0004 (model alone), -0.0080 (share 0.25); noise 0.005 | tie with validation-fitted |
| New head or cross-fitted head for calibration | lead calibration | PIT deviation -0.0006 (seed SD 0.010) | does not work |
| Synthetic or anonymous training libraries | lead synthetic-libraries; lead strength-targets | no layer passed in all 3 seeds; anonymous targets closed the gap only by making fitted libraries worse | does not work; one weak positive (PIT -0.0088, SE 0.0026, one seed) |
| Shape-only blend | lead xcell-design, RESULTS section 0 | 0.2781 against 0.2554 for the full blend | keeps about 40% of the gain; not first |
| More training (80,000 to 160,000 windows) | `ROOM.md` C1 | imputation 0.503 against 0.500, seed range 0.035 | no gain |
| Max: ensemble of 3, ceiling, requested processing, shrinkage | `MAX_RECIPE_COMPARISON.md` 1.2 (second-hand) | 0.197, first of 26; range 0.191 to 0.201 | works on the 2019 board; not registered lines |
| Max: calibrated count distribution in the recipe | same, 1.1 | mean raw R2 -0.307 | failed |
| Max: three more trainings | same, 1.3 | mean r 0.528 against 0.560 | worse than the first three |
| Max: slope from the target's unscored chromosomes | same, 1.3 | mean raw R2 0.145 to 0.249 | uses target data; our rule forbids it |

## 6. Ideas never tested (found no result; looked in `leads/`, all lead branches, `arms/`, `.longrun/`)

- One model in place of three by weight averaging, a running average of weights, or distillation of the three-seed mean into one model. Not found; `tools/minicandi/train.py` has no such option.
- The ridge output, or the same-cell-plus-mean regression, as an input channel of the model ("the ridge as an input", named as next work in the xcell-embed report).
- Attention across cell types inside the model (code exists, +10% operations, no run).
- Window length, bin size and mask range (`ROOM.md` section 6, item 6).
- Recipe version 2 on any board; any formula-head model on either blind board.
- An ATAC-seq tower check on a non-blind library.
- Two more seeds of the zero-shot fold (`origin/exp/t434-lead-xcell-zeroshot`, TL;DR).
- A rule that picks ridge predictors by mark group (expected gain at most 0.01, `RIDGE_SPLIT.md`).
- Quantile normalization of the final recipe genome-wide against a training-assay reference on the corrected board.

## 7. Evidence on removing the neighbor blend

For removing it:

- With the tag cap and no shrinkage the model alone was first on validation: 0.2622, 0.013 ahead of Avocado (noise 0.005) (blend-fix report 8.2).
- The 5 nearest cell types add 0.002 at share 0.25 (noise 0.005) and 0.008 at share 0.625. The gain is one step: same-cell assays and the cross-cell mean fitted together per target (0.302 to 0.256). Both are already inputs of the model (`xcell_attn/RIDGE_SPLIT.md`). A ridge without any neighbor search scores 0.256 against 0.254.
- The gap to Avocado is not a lack of cross-cell information: 94% of the net gap sat in 5 experiments rendered 3 to 8 times too tall (diagnosis lead, TL;DR).
- The blend harms about 5 experiments (H3K4me1 in CD4 memory T cell 2.0 to 7.0; H3K9ac in KMS-11 1.0 to 6.0; H3K36me3 in lung 3.5 to 7.8) and lowered height on the paired-end proxy (`ROOM.md` D; `BLIND_RISK_CHECKS.md` section 4).
- Max's first place on the 2019 board used no blend (`MAX_RECIPE_COMPARISON.md` 1.1).
- Board 4 has no blend in the recipe version 2 row, so removal costs nothing there (`.longrun/LOG.md` D276).

Against removing it:

- At equal settings the blend is the largest single gain on validation: 0.2957 to 0.2557 (share 0.25), and to 0.2089 in the mean-matched, capped, unshrunk form against 0.2622 for the model alone (blend-fix 8.2). The gain sits in broad active marks (0.372 to 0.275) and in assays with 1 to 3 training cell types (0.404 to 0.208) (`ROOM.md` D).
- The ridge alone beats the model alone (0.2520 against 0.2730 on 37 experiments, `ROOM.md` D).
- Every attempt to move the gain into the model failed or tied: mask, size, embedding, cross-cell statistics, attention after prediction (section 5).
- On 4 cell types fully left out of training the blend still added +0.052 r (SE 0.011; 36 of 42 libraries; one seed) (zero-shot lead). So the blend does not break on an unseen cell type that has its own assays; it needs training cell types that carry the target assay, as the model's own average input does.
- Training libraries exclude the model alone: best share 0.375, model alone 2.9 SE away (`.longrun` D117).

Not measured: the model alone on either blind board; the no-blend arm of the final models
(`arms/fork8_noridge/NOTES.md`: "Set up, not run").

## 8. Evidence on removing the three-seed ensemble

- **Validation, mean effect: none found.** Three-seed model alone 0.2926 (official) or 0.2957; single seeds projected 0.2904, 0.3050, 0.2731, mean 0.2895 (bigger-model lead). On the 2 DNase-seq experiments one seed and three seeds gave 0.2850 and 0.2850 (dnase-fills lead, section 2a). Pilot floored mean raw R2 with the blend: seeds 0.2158, 0.2008, 0.2187; ensemble 0.2075 (`arms/fork8/FORK8.md`). The earlier 1-of-11 entry was one seed (`valboard/VALBOARD.md`).
- **Validation, spread: large.** Board range 0.0319 over seeds; group-mean r 0.5498, 0.5081, 0.5305, SD 0.0209 (hpo lead). The ensemble buys insurance against a bad seed, not a better mean.
- **Blind 2019 (Max, second-hand): the ensemble beat every member.** 0.197 against 0.219, 0.217 and 0.332; one member alone placed tenth (`MAX_RECIPE_COMPARISON.md` 1.2).
- **Board 4: a gain at about 1.3 seed SD.** `count_crps` seeds 1.1900, 1.1457, 1.1721 (mean 1.169, SD 0.0223); ensemble 1.1414. Scale-corrected: 1.1597, 1.1315, 1.1556 against 1.1284. Pooled PIT deviation 0.0420, 0.0228, 0.0257 against 0.0264 (`icc/scores/*.json`; `icc/ICC.md`). Coverage of the 90% interval rises from 0.941 to 0.952 (`calibration_diag/DIAGNOSIS.md`).
- **Training is deterministic at a fixed seed**, and peak height differs between seeds and between arms by 11% to 36% (`leads/height-shift/DIAGNOSIS.md`). The seed-to-seed difference is mostly height.
- Not found: any test of a cheaper substitute (section 6, first item); per-seed genome-wide validation boards ("no per-seed genome-wide board was scored", `valboard/VALBOARD.md`).

## 9. Fairness check: the rivals of board 4

All four rivals (Average, Avocado, ChromImpute, eDICE) were fitted on the **old tables
`eic_v1_3`**. Evidence: each rival's training columns are the training base views of the run
`runs_t408/rcp_combo_w2x_unet_ext_mm/seed0` (`rivals/average/DECISIONS.md` item 2;
`rivals/avocado/DECISIONS.md` item 1; `rivals/chromimpute/DECISIONS.md` item 2: 305 tracks, 52
cells, 36 assays; `rivals/edice/DECISIONS.md` items 1 and 8); the string `eic_v1_3` is the only
table version in the four folders; the board rows carry the `eic_v1_3` evaluation set of 41
targets and 1,408 correction pairs (`boards/BOARDS.md`). The final chain submits no rival job
(`final/icc/JOBS.tsv` holds the two reference baselines and our three seeds only).

To rebuild for a fair board 4 on `icc.p256.v1_7` (74 targets, 1,588 correction pairs,
`.longrun/LOG.md` D270, D276):

1. An identity run whose training set is the `eic_v1_7_acc34of34` base views (the old one reads the old tables).
2. The Average store, with its pair files (the other three copy them).
3. The position panels of Avocado, eDICE and ChromImpute (256 scored and 16 fit regions) from the new training base views, including the added accessibility experiments (16 of 34 before, 34 of 34 now, `.longrun/LOG.md` D267) and the recounted histone rows (D244).
4. Each rival's training at its published length (Avocado 60 epochs, eDICE 50 epochs on the GPU slice, ChromImpute defaults), the per-assay dispersion fit on the new validation targets, the prediction store and the metrics job.
5. Max's head on our U-Net and the older miniCANDI row, if they stay in the field: both were trained on the old tables too.

## 10. Top 8 leads, by expected gain per unit cost

| # | Lead | Board | Expected gain | Cost |
|---|---|---|---|---|
| 1 | Score the final models four ways on validation: full recipe, no blend, each single seed, single seed with no blend. Cores per seed already exist in the chain (`final/board/JOBS.tsv`). This measures both things the PI dislikes on the final data. | 1, and 4 for the seeds | decides sections 7 and 8; model alone with cap was already first by 0.013 | rendering and scoring only; one entry array is at most 169 CPU-h (`arms/fork8_noridge/NOTES.md`) |
| 2 | Replace the ridge by its neighbor-free form (same-cell assays plus cross-cell mean). | 1, 2, 3 | keeps 0.256 of 0.254; removes the neighbor search and the ontology table | about 30 CPU-h pilot, then one board |
| 3 | Rebuild the four rivals on the new tables. | 4 | required for any claim | GPU slice hours for Avocado and eDICE; ChromImpute cap was 80 CPU-h |
| 4 | One model in place of three: distill the three-seed mean, or average weights. Never tested. | all | removes 3x inference; the risk is the 0.03 seed spread | one training, about 63 CPU-h, plus pilot scoring |
| 5 | Continuous-tail rendering, only if the blend is removed. | 1 | -0.0106 for the model alone (2 x noise) | 10 CPU-h |
| 6 | Feed the regression's output to the model as an input and retrain one seed. Never tested; every other in-model route was a null. | 1, 2, 3 | up to 0.03 to 0.04 for the model alone (`ROOM.md` lead 1) | about 110 CPU-h a seed |
| 7 | Before any blind look: ATAC-seq tower check and core-mean check of the final models on paired-end training libraries. | 2, 3 | avoids a wasted look | prediction only, 4 libraries |
| 8 | Read Max's sprints 30 to 34 and the older vault for calibration and corrected-board results, which this review could not read. | 3, 4 | unknown | reading only |

## 11. Items that need the PI

1. Sources 3 and 4 are unread because of the safeguard stops. A person, or a session on a model that the safeguard does not stop, must read them.
2. Board 3 has no evidence for first place from anyone with miniCANDI. The PI decides whether quantile normalization returns as an arm.
3. Blind looks are the PI's to register. An arm without the blend and a single-seed arm each need their own look if they are to be measured on boards 2 and 3.
4. The blind tables derive from `eic_v1_3` (`final/BLIND_REGISTRATION.md` section 6). Rebuilding them is the PI's decision.

**TL;DR:** On validation the recipe is first only inside the noise: the margin over Avocado is
smaller than the seed spread (0.03), and the losses sit in rare acetylation marks of rich cell
types, in H3K36me3, H3K9me3, H3K79me1 and K562 H3K27me3, and in the squared error on tall bins.
On the two blind boards no current recipe of ours has a score; the main risks are track height
at paired-end processing, the blend on unseen processing, and seed luck. On our own board strict
first place fails on one metric, and all four rivals were fitted on the old tables and must be
rebuilt. The neighbor blend is the largest validation gain, but its 5 neighbors add 0.002; the
model alone with the tag cap was already first by 0.013. The ensemble does not improve the mean
on validation; it reduces seed risk, and it helped on Max's blind board and on our own board.
The cheapest next step is to score the final models with and without each of the two steps.
Max's newest sprints and the older vault were not read.
