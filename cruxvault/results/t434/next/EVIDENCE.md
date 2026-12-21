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

## Addendum: Max's sprints and the older experiments

Date: 2026-12-21. Read-only. No job was submitted and no code was changed. This addendum covers
the two sources that section 0 lists as not read. Where it disagrees with the second-hand text
above, this addendum is the direct reading.

Path prefixes used below:

- `MAX:` is Max's GitHub repository at commit `b07a2fe` (2026-12-20), folder
  `projects/03_2026-10-20_epi_imputation/`, cloned to the session scratchpad.
- `OLD:` is the read-only older vault `~/Desktop/research/libbrechteam@sfu/CANDI/cruxvault/`.
- Paths with no prefix are in this repository under `cruxvault/results/`.

### A0. What was read, and what was not

| Source | Read |
|---|---|
| `MAX:notes/project_state.md` | The proposed new top synthesis of 2026-12-19 (`MAX:sprints/30_2026-12-19_break/31_2026-12-19_notes_refresh/output/proposed/notes/project_state.md`, lines 1 to 34) and the proposed `corrections.md` in full. The dated log of the live file was searched by keyword, not read in full. |
| `MAX:notes/key_findings.md` | Part 1 sections 1, 2 and 10; Part 2 sections B, C, D, G, K, O (panel and ensemble items), X, Y, Z and AA in full. Other sections were searched by keyword. |
| Sprint reports | The repository holds 14 `report.md` files, not 15. Read in full: sprints 26, 27, 29, 30, 31, 32, 33, 34. Read as summary plus the matching `key_findings.md` section: sprints 28, 24, 23, 19, 16, 04. Sprint 25 has no report (an `INSTRUCTIONS.md` only). Sprints before 16 have no `report.md`, except sprint 04. |
| `MAX:sprints/27_2026-12-05_eic_recipe/report_details.md` | Section 4.6 on single trainings only (128 KB file, not read in full). |
| `OLD:` | The front matter (title, status, verdict, metric) of all 83 hypothesis files; `h25`, `h27`, `h74` and synthesis `s1` in full; the Verifiables and Findings of 18 more hypotheses. Not read: `OLD:wiki/`, `OLD:raw/`, `OLD:results/` files other than through the hypothesis pages. |
| `t412_covfx/` | `SUMMARY.md` in full. |
| `t406/` | `CLOSEOUT_2026-12-12.md`, `STATE_2026-12-11.md`, the three `ideas/*.md`, `baselines/TCFLOOR_NOTES.txt`, `baselines/tcfloor.tsv`, `corrfix/CORRFIX.md` in full; the openings of `DIAGNOSIS.md`, `rankloss/RANKLOSS.md`, `shrink_blind/BLIND.md`, `iso/ISO.md`, `clamp/CLAMP.md`, `pconv/REPORT.md`; `retrain_pilots/compare_bin_equal_vs_sparse.tsv`. Not read: `ORCHESTRATE_PLAN_AND_LOG.md` (173 KB). |
| `t390/` | The openings of `blind_diag/BLIND_DIAG.md` and `depth_rule/DEPTH_RULE.md`. The other 30 files were not read. |
| `t370/` | The openings of `recal_study/recal_study.md`, `recal_study/peak_coverage.md`, `control/control_read.md`. |

Decisions I made because the brief left them open:

1. I read the proposed 2026-12-19 synthesis and not the live top section of `project_state.md`. Reason: the live one is dated 2026-11-14 and the notes-refresh report calls it out of date.
2. For the six older sprint reports I read the summary and the `key_findings.md` section, not the full text (about 400 KB). Reason: they predate the challenge recipe, and their numbers were corrected later (`corrections.md`, entries L1 to L9).
3. I appended only. I did not edit sections 0 to 11. The status rows for sources 3 and 4 in section 0 are now out of date.

A caution on names. In Max's sprints 26, 27 and 29, "miniCANDI" is his own three trainings of the
small model with his formula head (version 2) and the average-signal input
(`MAX:notes/key_findings.md` section Y, "miniCANDI `avg_kd1_mm`"). They are not our final models.
In sprints 30 to 34, "CANDI" is the full model with a Gaussian signal head, not the count head.

### A1. What gave Max first place on the 2019 blind board, and the seed sensitivity

Source for all of A1 unless stated: `MAX:sprints/27_2026-12-05_eic_recipe/report.md`, sections 2,
3.2, 3.3 and the Summary table.

The recipe has three steps. (1) Cap the predicted core value per assay: 640 for ATAC-seq, 5 for
H3K27me3, no cap for the other six assays. (2) Render at each blind experiment's own processing:
paired-end, 60 million tags, own fragment length. (3) Shrink toward the track mean by the
correlation that the model reached on validation libraries of the same mark group (0.35 to 0.70).
The input is the mean core value of three trainings. No neighbor blend is in the recipe.

Which step carried the place:

| Variant, three-training ensemble | Board score (lower is better) | Position of 26 |
|---|---|---|
| Final recipe, requested processing | 0.197 (ten resamples 0.191 to 0.201); best published entry 0.301 | 1 |
| Same recipe, typical training processing | 0.285; best published entry 0.295 | 1, by 0.010 |
| Plain point rendering, typical processing, no recipe (`MAX:sprints/26_2026-12-04_eic_render/report.md` section 4.4) | two of three trainings first, one 11th; the plain Average of training tracks 0.288 against 0.298, first | 1 for 2 of 3 |
| Calibrated distribution in place of the point rendering (same file) | not given as a score | 11 to 21 |

So the rendering at the requested processing produced the margin (0.285 to 0.197). The first
place itself is weak evidence for the model: the plain Average of the training tracks also placed
first with the same recipe (0.243 against 0.300, no cap; 0.242 with the cap). Max's own reading
is that the board caps the cost of a bad track at 0.5 and that two of its nine measures are
correlations, so it rewards a consistent middle (section 3.3; sprint 26 section 4.4).

By assay group the ensemble was first on every H3K4me3 track, first on H3K27ac (0.088 against
0.178) and first on broad marks (0.190 against 0.245), and at the cap of 0.5 on DNase-seq and
ATAC-seq (section 3.3). On mean raw R2 it tied the best entry: 0.149 against 0.152, difference
-0.003 [-0.054, +0.039] (section 3.2).

Seed sensitivity:

| Quantity | Training 1 | Training 2 | Training 3 | Ensemble | Source |
|---|---|---|---|---|---|
| Board score, final recipe | 0.332 (10th) | 0.219 (1st) | 0.217 (1st) | 0.197 (1st) | report 3.3 |
| Mean raw R2 | 0.089 | 0.122 | 0.161 | 0.149 | `report_details.md` 4.6 |
| H3K4me3 height as a share of the best height | 0.07 to 0.14 | 0.20 to 0.47 | 0.64 to 1.25 | not given | `report_details.md` 4.6 |
| Pearson correlation with truth | 0.44 to 0.45 for all three | | | | `report_details.md` 4.6 |

- The mean of the three single scores is 0.256. The ensemble's 0.197 is better than each member.
- The three trainings place the signal equally well. They differ in peak height, ten-fold for H3K4me3, and seven of the nine board measures are squared errors. The tenth-placed training is 18th on H3K4me3 and 12th on H3K27ac, and second on broad marks.
- When each track's height is set from the chromosomes that are not scored, the three trainings agree: 0.209, 0.223, 0.231 mean raw R2, against 0.091, 0.124, 0.165 with the shrink (48 tracks; `MAX:sprints/29_2026-12-09_recipe_prereg/report.md` section 3.3). So most of the seed effect is height.
- Three more trainings of the same model were worse than the first three: correlation 0.528 against 0.560, median height ratio 1.84 against 1.29, and the mean core of all six was no better than that of the first three (sprint 29 report, section 3.7).
- A library-strength number in the head cut the spread between trainings in log height from 0.37 to 0.16, with no change in correlation (0.561 against 0.560), and deviance explained fell by 0.025. Without the number the model renders weak libraries 14 to 29 times too tall (same section).

Two risks that bear on our recipe version 2, which has no ceiling:

- Without the cap the ensemble scored -4.74 mean raw R2 under the challenge's own scoring, and 0.145 with ENCODE's blacklist version 2 masked. ATAC-seq correlation without a cap was 0.111 unmasked and 0.608 masked. All 113 ATAC-seq bins above 640 lie in blacklist version 2; only 15 lie in the challenge's own blacklist of 686 bins, which is all that the board removes (sprint 29 report, section 3.5). One training had 249 ATAC-seq bins near 500,000 times the uniform level (sprint 26 report, section 3). Max did not check whether the training loss masks these regions.
- On the training batch's own libraries the frozen recipe had a median raw R2 of +0.135 and a mean of -0.251; 16 of 79 sharp-assay libraries were rendered more than twice too tall. On the 31 validation libraries one training had median +0.07 and mean -1.54 (sprint 27 report, section 4). The blind sharp-assay libraries are all strong, so the blind board does not test this.

### A2. The corrected-tracks board

What Max tried, and where it placed:

| Entry | Board score | Position of 26 | Source |
|---|---|---|---|
| A 3.1 M parameter CANDI (8 assays, Gaussian p-value head, mean of 3 seeds) plus a per-assay map `a + b x CANDI + c x Average`, fitted on training tracks only | 0.2287 against 0.2795 for the best entry; worst resample 0.236 against the runner-up's best 0.273 | 1 | `MAX:sprints/04-2026-10-28_eic/scripts/report/report.md` section 5; `MAX:notes/key_findings.md` sections B item 8 and K |
| The same CANDI with no map | not given | 16 | same |
| The same CANDI plus map on the original 2019 truth | 0.179 against 0.306 | 1 | same |
| The same CANDI plus map on the single-end truth before quantile normalization | not given | 6 | sprint 04 report, S4 |
| Formula-head predictions of the Average and of each small-model training, quantile-normalized with the organizers' method: point, calibrated at typical processing, calibrated at requested processing | not given | 17 to 19 (the challenge's Average baseline is 17 to 18) | `MAX:sprints/26_2026-12-04_eic_render/report.md` section 4.4 |

A correction to section 3 above: the model behind the first place is not the full-size CANDI. It
is a 3.1 M parameter CANDI trained on the challenge data with a p-value head
(`MAX:notes/key_findings.md` section B item 8), close to miniCANDI in size.

The map (`t406/baselines/TCFLOOR_NOTES.txt`, read from Max's code on Nibi): ordinary least
squares of each training target's truth on [1, CANDI, leave-one-out Average] in raw -log10 p, on
chr1, chr11 and chr21, for 133 training targets; then the unweighted mean of the coefficients per
assay; then applied frozen to the blind tracks. Weights (CANDI / Average): H3K4me1 1.32 / 0.24,
H3K27me3 0.94 / 0.41, H3K9me3 0.82 / 0.65, H3K27ac 0.65 / 0.32, H3K36me3 0.49 / 0.87, DNase-seq
0.40 / 0.85, H3K4me3 0.10 / 0.98, ATAC-seq -0.07 / 0.87. Median correlation on the 2019 truth
rose from 0.252 to 0.467 (`t406/baselines/tcfloor.tsv`). Max's caveats: the map is largely an
ensemble with the Average; eight on/off choices per assay already reached first (0.2825); the
same map applied to all 25 entries improved every one and raised the DNase-seq squared error for
18 of 25 (`MAX:notes/key_findings.md` section C items 16 and 17). I found no application of this
map to miniCANDI in Max's repository or in `t406/`. The PI ruled "skip" on it on 2026-12-11
(`t406/STATE_2026-12-11.md`, "Max's ideas already tried").

Why his formula-head entries stayed at 17 to 19. After quantile normalization every prediction had
a negative R2 on the asinh scale against the corrected truth (-0.16 to -0.46). The normalization
gives each bin a reference value by rank, separately inside and outside the track's peaks, so a
prediction that calls the wrong bins peaks pays there. The share of bins called peaks, relative
to the truth: point prediction 2.06 (Average) and 1.14 (small model); calibrated 0.45 and 0.32
(sprint 26 report, S3 and S5). The requested processing changed nothing there (-0.001).

What first place needs there, from the files:

- The score to beat is 0.2795 in Max's table and 0.2765 in ours (`t406/rankloss/RANKLOSS.md`).
- Our truth-matched entry was 9 of 26. Its median ranks on the corrected board were good for correlation on four histone marks (1 to 3) and poor for: background squared errors on broad marks (15 to 23), the top-1%-of-prediction error (7 to 25 by assay), Spearman on sharp marks and DNase-seq (21 to 23), and correlation and squared errors on H3K27me3 (18 to 20) (`t406/STATE_2026-12-11.md`, table).
- The shrink gained 5 to 7 rank places on the background errors of the corrected board and lost 5 to 10 on the top-1%-of-truth error; the truth-matched render fixed peaks. "They were never combined" (`t406/shrink_blind/BLIND.md`; `t406/STATE_2026-12-11.md`).
- Quantile normalization of our own entry was a tie on validation: +0.0064 [+0.0018, +0.0108] on the sparse set, -0.0041 [-0.0088, +0.0085] on the paired-end fold (`t406/corrfix/CORRFIX.md`). That test did not use the organizers' peak-aware normalization.
- Max's first place there put the Average's shape and level under the weak assays. Our mean-matched ridge blend does a similar job per target. The part of his map that we have not tested is a per-assay model share fitted on training tracks in -log10 p (ours is one share, 0.25).

### A3. One model in place of an ensemble; cross-cell information without a fixed neighbor list

One model in place of an ensemble:

- Not found: any test of distillation, weight averaging or a running weight average. I searched `MAX:notes/*.md` and all 14 reports for "distill", "weight averag" and "SWA". The one hit is a plan line, "ensembles and distillation", in the 2026-11-11 entry of `MAX:notes/project_state.md`. No later entry reports it.
- Full CANDI: averaging N runs gains about +0.036 x (1 - 1/N) in his cell-type-specific correlation; five runs 0.333 against 0.303 for one (`MAX:notes/key_findings.md` section O). A different route reached the same score with different runs: networks trained on panels chosen with hindsight, then given panels ranked by the model's own prediction, 0.334; the two kinds averaged, 0.350 (same section). That route still runs three networks.
- Small model: averaging three trainings raised deviance explained by +0.010 [+0.008, +0.014]. The disagreement between trainings is not a map of errors: ranking bins by it finds errors worse than ranking by the predicted mean (0.403 against 0.303, lower is better) (`MAX:notes/key_findings.md` section X, item of 2026-12-01 16:58).
- The disagreement between runs is far too small to widen the intervals: 0.10 between runs against 0.44 within a run in the top decile of signal (`MAX:sprints/30_2026-12-19_break/30_2026-12-19_scorer_calibration/report.md` section 5).
- From A1: on the 2019 board the ensemble's gain over a single training is mostly an average of peak heights. This suggests that a height anchor could replace the ensemble there. That is my inference; Max did not test it.

Cross-cell information:

- Max's full model reads a panel: attention over the 32 training cell types most similar to the target by accessibility. That is a neighbor list. It gained +0.056 over giving the reference tracks as input channels, "mostly from choosing similar references" (`MAX:notes/key_findings.md` Part 1 section 2).
- The identity of the neighbors matters little at prediction time: a random panel cost -0.016 [-0.022, -0.010]; panel size had no effect (8 cells -0.005, 128 cells -0.005); a gate +0.001; ranking by RNA -0.004 (section O). Similarity by accessibility ranks references poorly (median Spearman 0.31 with the hindsight ranking).
- About 60% of that model's lead over a cell-embedding model comes from the target cell's own tracks and about 40% from the panel; on H3K27ac about 85% from its own tracks (`MAX:notes/key_findings.md` Part 1 section 10).
- A learned cell vector with no neighbor list lost: 0.082 [0.063, 0.101] below the panel model when accessibility is an input. With RNA-seq only it won by 0.044 [0.020, 0.072] in R2 (section 10; `corrections.md` L12).
- The small model needed the cross-cell average as an input to get peak heights right and to beat the Average (`MAX:sprints/23_2026-11-28_planning/report.md`, Summary). That input has no neighbor list. Our model has it.
- A cell type's distance to its nearest training cell type does not predict how well it is imputed: -0.10 [-0.27, +0.10] (`MAX:notes/key_findings.md` section X, line `dist`).
- Older vault: predicting the residual over a leave-one-out cross-cell mean tied the raw target, +0.016 CRPS [-0.015, +0.049], and neither arm beat the cross-cell mean itself; both lost to it on blind (`OLD:s1_deviation_training_does_not_unlock_imput.md`). The gain of the residual arm grew with the number of cells in the reference: -2.6% at 3 to 9, +2.8% at 10 to 19, +6.4% at 20 to 34 (same file, a lead only). A cell-identity embedding was a null: +0.007 [-0.029, +0.063] (`OLD:h73_*.md`). An ontology code hurt zero-shot prediction 7.3 times less than a raw identity (`OLD:h70_*.md`).
- t406: the late-fusion pilot gave +0.0119 [+0.0048, +0.0176] with model weight 0.625; the intermediate-fusion retrain (about 470 core-hours) was put on hold and never run (`t406/STATE_2026-12-11.md`; `t406/CLOSEOUT_2026-12-12.md`).

### A4. Calibration and coverage (Max's sprints 30 to 34)

Scope first. All of this is the full CANDI's Gaussian signal head on asinh(-log10 p), four runs
combined, on targets in cell types held out of training. The count head's dispersion is dropped
by his prediction-dumping code, so sprints 30 to 34 say nothing about a negative binomial head
(`MAX:.../34_2026-12-19_calibration_full_benchmark/report.md` section 6).

Coverage of the 50 / 80 / 90 / 95% intervals:

| Setting | Coverage | Width of the 90% interval | Source |
|---|---|---|---|
| Model as is, 37 tracks, chr21 | 57.0 / 86.9 / 90.0 / 91.9 | 1.00 | sprint 30 report, section 4 |
| Single runs, same set | 55.3 / 85.8 / 89.1 / 91.1 | not given | same |
| Model as is, 283 tracks, 45 cell types, six chromosomes | 57.9 / 88.6 / 91.6 / 93.4 | 1.00 | sprint 34 report, section 2 |
| One width factor for everything | 49.0 / 86.9 / 90.3 / 92.2 | 0.93 | sprint 34 report, S4 |
| Empirical map of the standardized residual, no signal groups | 50.2 / 80.2 / 90.2 / 95.2 | 1.22 | same |
| The same map in ten groups of predicted signal, fitted on other cell types | 49.8 / 79.9 / 89.9 / 95.0 | 1.24 | sprint 34 report, section 2 |
| The same, fitted on other chromosomes | 49.9 / 79.9 / 89.9 / 94.9 | not given | same |
| The same, fitted per depth group (post hoc) | 49.8 / 79.8 / 89.8 / 94.8 | 1.24 | sprint 34 report, section 4 |

- The winning correction is one map for all assays: within each tenth of predicted signal, the interval ends are the percentiles of (measured - predicted) / predicted SD seen on the fitting cell types. It passed the two lines written before the fit (every level within 2 points; width at most 1.5 times). It failed the per-assay line: 8 / 9 / 13 / 13 of 15 assay types within 4 points at the four levels.
- A width factor cannot work, because the shape is wrong: too wide in the middle, too narrow in the tails (sprint 32 report, section 3). Per-assay maps made coverage worse on four cell types: 40.5% and 37.7% at the 50% level (same section).
- The spread across tracks does not shrink. After correction the middle half of tracks covers 39 to 62% at the 50% level and 87 to 95% at the 90% level. Each track has its own offset: mean -0.39 predicted SDs, 254 of 283 negative; the cell type explains 40% of its variance and the assay 12% (sprint 34 report, section 4).
- Usable fragments (-0.57) and sequencing depth (-0.37) predict the offset, but a correction conditioned on depth changed nothing.
- Where the corrected intervals still fail on chr21: active promoters 85.1% and active enhancers 86.8% at the 90% level; the weakest tenth of predicted signal 83.2% (sprint 33 report, sections 3 and 4). On the full set the weakest tenth covers 86.5% and the strongest 88.1%. Coverage by chromatin state was not run on the full set.
- Of the reported 53.1% coverage in the top tenth of measured signal, 70 to 75% was selection on the measurement's own noise; the real shortfall is 8 to 10 points (sprint 32 report, section 5).
- The stated variance matches the error about the underlying signal only below the median predicted signal (0.93 to 1.25 times); above it, it is 0.49 to 0.78 times (sprint 32 report, section 6).
- More input does not narrow the intervals: two extra histone marks raised R2 by +0.039 and moved the predicted SD by -0.006 (sprint 30 report, section 5).
- Ceilings on chr21: a single replicate beats the model by 0.255 [0.207, 0.304] in level-corrected R2 (35 targets); the model beats a second lab's experiment by 0.159 [0.108, 0.209] (27 targets) (sprint 30 report, section 6).

Earlier results on counts, which are closer to our head:

- Max, sprint 24, full CANDI, 283 targets: 90% intervals of the calibrated distribution cover 0.898 [0.892, 0.903] of held-out counts and 0.87 to 0.90 in every band of the prediction; "a negative binomial with one dispersion per stratum is as calibrated for counts"; the widths carry no information on where the model errs beyond the predicted mean (`MAX:notes/key_findings.md` section X).
- Max, sprint 27, small model, blind tracks: 90% intervals hold 0.938 against 0.962 expected (0.923 to 0.965 across trainings); 0.580 at predicted H3K4me3 peaks (report, section 3.6).
- Ours, `t370/recal_study/recal_study.md`: one dispersion factor per assay fitted on other cells moved the pooled PIT deviation from 0.0200 to 0.0185, with a range over three seeds of 0.0076 to 0.0091. That is a null, and it agrees with Max: a single width factor does not fix a shape error.
- Older vault: the likelihood alone did not give coverage (about 78% of searched candidates failed the calibration floor; counts over-confident); explicit second-moment, CRPS or dispersion-cap terms recovered it (`OLD:h28_*.md`). The v1 model was reliable at 0.9 to 0.95 and over-confident below 0.5 (`OLD:h3_*.md`).

A limit for our board 4: every calibration gain in Max's sprints is a step fitted after training
on other cell types. Our recipe drops such a step by ruling (`t434/recipe/RECIPE.md`, cited in
section 4 above). Whether a map fitted on training cell types only counts as "from the model" is
a PI decision.

### A5. Ideas Max tested, and ideas he proposed and did not test

R2 is higher-is-better. Board score is lower-is-better. Brackets are his 95% intervals.

| Idea | Where (`MAX:`) | Effect, with its noise | Verdict |
|---|---|---|---|
| Render at the requested processing, small-model ensemble, with cap and shrink | sprint 27 report 3.2, 3.3 | mean raw R2 +0.040 [+0.021, +0.054]; board 0.285 to 0.197 | works on the 2019 board |
| The same with the plain Average | sprint 27 report 3.2 | -0.019 [-0.054, +0.013]; H3K4me3 gains, 33 broad tracks lose | no gain in R2; board first |
| The same on the asinh scale with the calibrated distribution | sprint 26 report 4.1 | Average -0.010 [-0.025, +0.004]; small model +0.008 [-0.005, +0.020] | does not work |
| The same with height removed | sprint 29 report 3.4 | +0.001 (ensemble), +0.006 (Average on 320 fresh tracks) | the processing changes height only |
| Requested depth on 320 fresh tracks, with the shrink | sprint 29 report 3.4 | -0.041 floored mean | does not transfer |
| Shrink by validation correlation against no shrink | sprint 29 report 3.1 | ahead in 2 of 5 transfer tests, behind in 3, never by more than 0.035; share of tracks below zero falls in all 5 (27% to 14%) | kept, no claim |
| Slope per assay fitted on other libraries | sprint 29 report 3.1; sprint 27 report 3.5 | best plain mean in 4 of 5 tests, never the best floored mean; H3K4me3 slope 0.1 to 0.2 where blind needed 1.4 | does not transfer |
| Slope from the target's chromosomes that are not scored | sprint 29 report 3.3 | ensemble 0.145 to 0.249, +0.104 [+0.071, +0.142], 48 of 51 tracks | works; uses target data, so our rule forbids it |
| Slope predicted from the library's measured enrichment | sprint 29 report S6 | floored mean 0.30 against 0.19, labs held out | works; uses target reads |
| Cap per assay | sprint 27 report 3.2; sprint 29 report 3.5 | ensemble -4.74 without, 0.149 with; under the ENCODE blacklist mask +0.0002 [-0.0003, +0.0007] | a stand-in for the blacklist |
| H3K27me3 cap at 5 | sprint 27 report 3.3 | an extra shrink; costs 4 board places for the Average at typical processing | not a tower filter |
| Ensemble of three against one training | sprint 27 report 3.2, 3.3 | +0.025 [+0.016, +0.032] raw R2; board 0.197 against a mean of 0.256 | works |
| Six trainings against three | sprint 29 report 3.7 | mean core of six no better; second three worse (r 0.528 against 0.560) | no gain |
| Library strength as a head input | sprint 29 report 3.7 | height spread 0.37 to 0.16; r 0.561 against 0.560; count deviance -0.025 | not adopted |
| Calibrated distribution as the point prediction | sprint 27 report 3.1; sprint 26 report 4.3, 4.4 | raw R2 -0.307 at requested processing; asinh R2 +0.095; board 11th to 21st | fails on the raw scale and on the board |
| Average rebuilt from reads without deduplication | sprint 27 report 3.5 | DNase-seq height 0.14 to 0.98; ATAC-seq and H3K9me3 wrecked by towers; board 7th | not a fix |
| Deduplicate, then invert the kept-fraction formula | sprint 29 report 3.6 | +0.006 [-0.007, +0.018]; H3K4me3 0.447 to 0.494; DNase-seq height only 0.14 to 0.23 | no significant gain |
| One height number per assay for the blind batch | sprint 27 report 4 | ensemble 0.149 to 0.189 (estimated) or 0.212 (exact); DNase-seq 0.121 to 0.51 to 0.57 | works; uses blind data |
| Cell type's other libraries predict strength | sprint 29 report S6 | r +0.54, but a slope from it gives mean raw R2 -2.1 | does not work |
| Lab as a covariate for the slope | sprint 29 report S1, line S5 | -0.016 [-0.132, +0.060] | does not work |
| Recorded covariates beyond depth | proposed `project_state.md` point 5 | +0.002 R2 [-0.008, +0.011] | no value |
| Observed control as the local background in rendering | `notes/key_findings.md` section X | -0.024 [-0.048, -0.004] on single-replicate tracks | hurts imputed tracks |
| Rendering against a calibration curve with a depth term, fresh tracks | `corrections.md` L1 | +0.015 [-0.017, +0.053] shallow; -0.035 [-0.056, -0.006] deep | the formula head is not more accurate |
| Deep requests rendered at typical depth | sprint 24 report, Summary | own depth minus typical depth: -0.038 [-0.068, -0.002] | supported for paired-end requests |
| Training on the core value against p-values | `notes/key_findings.md` section X | -0.013 to -0.017 on pooled tracks; a tie on single-replicate tracks | possible small cost |
| Coarser training loss (full CANDI) | `notes/key_findings.md` Part 1 section 2 | not given | did not help |
| Conditioning on transcription-factor expression; noise as a regularizer | same | +0.011 to +0.024 at one seed; -0.000 [-0.005, +0.004] at two runs | did not reproduce |
| Two-head loss | same | +0.008 to +0.009, inside run noise (SD 0.008) | not adopted |
| Reference dropout 0.3 | `notes/key_findings.md` section O | -0.004 [-0.016, +0.007]; variant-effect score +0.096 | adopted for variant effects |
| Panel size, gate, RNA ranking | section O | -0.005, -0.005, +0.001, -0.004 | no effect |
| Panels ranked by the model's own prediction | section O | +0.030 [+0.015, +0.045] | works; needs three networks |
| Sequence encoder (frozen Flashzoi) | Part 1 section 2; `corrections.md` L14 | about +0.04; +0.018 of it larger at loci the encoder trained on | works; part is leakage |
| U-Net port with the sequence encoder | sprint 23 report, update box | small gain outside peaks; no difference in peaks or in R2; lower peaks | partial |
| Correction map of the residual by predicted signal | sprint 34 report | see A4 | works on average, not per assay |

Proposed by Max and not tested (each with where it is written):

- Distillation of an ensemble into one model (`MAX:notes/project_state.md`, 2026-11-11 entry, "Next").
- Masking ENCODE's blacklist in the training loss (`MAX:sprints/29_2026-12-09_recipe_prereg/prereg_draft.md` section 3.1, "Open").
- A strength input that scales only the enrichment above background, with more than three trainings per arm and a rule for requests without the number (`prereg_draft.md` section 9, item 2).
- A number of usable read positions per assay for DNase-seq in the head (`prereg_draft.md` section 9, item 3).
- A DNase-seq core built from reads without deduplication and bounded by a cap, inside the recipe (sprint 27 report, section 6, next step 3).
- Rescaling after rendered deduplication to exactly the requested read count (sprint 26 report, section 6, next step 1).
- A check of the calibrated distribution's upper tail on the raw scale (same, next step 3).
- An ensemble's own validation correlation as its shrink factor, and more than three trainings to measure the spread between ensembles (sprint 27 report, section 6, next step 4).
- The frozen recipe on libraries that took part in no design choice, with our model (sprint 29 report, section 5; `prereg_draft.md` section 9, item 1). Every test on new libraries so far used the Average.
- A predictive distribution with a floor at zero and a right tail, in place of the Gaussian (sprint 30 report, section 8).
- A per-assay calibration map fitted on many cell types; coverage by chromatin state on the full set; calibration of the count head (sprint 34 report, section 6).
- The fraction of reads in peaks as the per-library height number on blind libraries (sprint 27 report, section 4).

### A6. Architecture and training changes tested before t434 (source B)

Older vault (`OLD:`), the 42 M parameter CANDI and its sandbox versions. The verdict is the
vault's own field. Numbers are given where the page has them.

| Change | Page | Result | Verdict |
|---|---|---|---|
| Predict the residual over a leave-one-out cross-cell mean | `h74`, `s1` | +0.016 CRPS [-0.015, +0.049]; neither arm beats the cross-cell mean; both lose to it on blind (+0.164 and +0.109) | partial; the question is answered no |
| Five harness fixes together (early stop, imputation-weighted loss and others) | `s1` | +0.039 [+0.0002, +0.090] | larger than the objective change; not a controlled test |
| Early stopping | `s1` | held-out imputation was best at epoch 8 to 11 of 25, then got worse | adopted |
| Cell-identity embedding | `h73` | +0.007 [-0.029, +0.063]; a random-identity control fails on blind | partial; null |
| Ontology code in place of raw identity | `h70` | zero-shot harm 7.3 times smaller | partial |
| More capacity | `h25` | decoder capacity helps denoising (+0.256 R2) and wrecks imputation; transformer capacity does the reverse | refuted |
| Deviation from an average reference found by program search | `h27`, `h26` | crosses the vault's marginal baseline (score +0.018 over about 281 candidates); decoder GroupNorm and CRPS do not add | supported, later narrowed by `s1` |
| Explicit calibration terms (second moment, CRPS, dispersion cap) | `h28` | recover coverage where the likelihood alone does not | partial |
| Other signal likelihoods (Laplace, Student-t, Gamma, constant variance) | `h5` | implemented; no winner recorded | inconclusive |
| One feature-wise modulation of the latent in place of one per decoder layer | `h18` | best multi-head run of its sweep | supported |
| Decoders that decode only the queried assays | `h11` | built; no parity benchmark was run | partial |
| Unified loss variants with assay reweighting | `h13` | trained; no winner recorded | inconclusive |
| p-value head trained alone | `h16` | variance collapse | refuted |
| Latent pretraining then frozen decoding | `h21`, `h22` | trails end-to-end training | refuted |
| log1p input scaling; SGD | `h14` | removes late divergence, not the depth collapse | partial |
| Gradient clipping | `h15` | needed at the full learning rate | supported |
| No weight decay; decay on the trunk only | `h47`, `h51` | CRPS 1.495 to 1.341 with none; the trunk-only split is inside seed noise (+0.005 and -0.016) | partial; neutral |
| Remove the fusion LayerNorm; change the conditioning gain 100-fold | `h75`, `h76` | held-out CRPS 0.431 / 0.436 / 0.440, 0.40 SD | refuted |
| Platform and lab covariates | `h44`, `h60` | no covariate resolvable above 1.17 times the noise floor | refuted |
| Per-assay conditioning for output steering | `h34` | 0.50 against 0.02 pooled | supported, on a testbed |
| Still at the idea stage, never run | `h38`, `h39`, `h50`, `h52` to `h58`, `h79` to `h82` | foreground and background loss weights, per-assay output factor, conditioning dropout, grouped decoder, per-assay sequence prior, and others | no result |

This repository, before t434:

| Change | Where | Result | Verdict |
|---|---|---|---|
| Convolutional autoencoder, the same with attention, U-Net (three seeds each) | `t370/control/control_read.md` | held-out control skill 0.022, -0.020, 0.131 (seed ranges 0.019, 0.023, 0.017) | the U-Net wins; attention added to the autoencoder does not help |
| Control as a shared head, with loss weight 4, or as a separate head (U-Net) | same | 0.131, 0.115, 0.134 | no difference beyond seed range |
| Dispersion factor per assay fitted on other cells | `t370/recal_study/recal_study.md` | pooled PIT deviation 0.0200 to 0.0185; seed range 0.008 | null |
| Loss with equal weight per bin | `t406/retrain_pilots/compare_bin_equal_vs_sparse.tsv` | correlation -0.0001 [-0.0086, +0.0101], 22 of 43 worse | null |
| Rank-normalized inputs | `t406/ideas/model_training.md` (cites finding f97) | imputation fell 0.09 to 0.11 | refuted |
| Input clamp at 30 SD | `t406/clamp/CLAMP.md` | 0.0013% of top-1% bins clipped | no retrain |
| Target's own covariates at prediction | `t406/STATE_2026-12-11.md` | 17 of 26; class-typical covariates 16 and 15 of 26 | refuted |
| Truth-matched render (60 M tags, class fragment length, mixed control) | same | 11 and 9 of 26 | best entry before t434 |
| Linear shrink on blind | `t406/shrink_blind/BLIND.md` | 16 and 15, no change; see A2 | no position change |
| Isotonic calibration; expected p-value render; mode render | `t406/CLOSEOUT_2026-12-12.md` | all failed the validation gate; expected p-value raw R2 -0.732 [-1.201, -0.299] | failed |
| Mean scale 4 for broad marks before conversion | `t406/corrfix/CORRFIX.md` | correlation +0.0197 [+0.0113, +0.0326] on 6 fold targets; squared error +49 | partial |
| Quantile-normalized entry | same | +0.0064 [+0.0018, +0.0108] sparse; -0.0041 [-0.0088, +0.0085] fold | partial |
| Peak-raising maps | same | power 1.5: -0.031 and -0.045 | hurt |
| Observed control in place of predicted | `t406/pconv/REPORT.md` | height unchanged; correlation -0.010 [-0.026, -0.002] | no gain |
| Depth cap for the conversion | `t390/depth_rule/DEPTH_RULE.md` | best cap on training 20 M reads (mean nMSE 0.406 against 1.094 uncapped) | adopted then |
| Covariate transforms for synthetic data | `t412_covfx/SUMMARY.md` | depth, read length, mapping quality and deduplication passed; run type, lab and platform, and library failed; the wired generator became less realistic (3 of 27 assays pass against 8 of 27) | mixed |

Never tested before t434 and still listed: an auxiliary p-value head on the official training
tracks; longer context for broad marks; a gradient-boosted tree member; a copy-number prior from
the cell's control; a paired-end duplicate view for all experiments (`t406/ideas/*.md`); the
per-mark level calibration to a typical truth enrichment, a heterochromatin-mark fix and
DNase-seq scale matching (`t406/CLOSEOUT_2026-12-12.md`).

### A7. The five leads I consider most promising

| # | Lead | Board | Evidence | Cost |
|---|---|---|---|---|
| 1 | Before any blind look, count the ATAC-seq core bins above 640 in each final model and in their mean. If any exist, keep the ATAC-seq ceiling of 640, or set predictions to the track background inside ENCODE's blacklist version 2. | 2, and 3 for the three ATAC-seq tracks | Without a cap Max's ensemble scored -4.74; the challenge's board removes only 15 of the 113 tower bins (A1). Recipe version 2 has no ceiling. | Counting only, on stored cores (my estimate: under 5 CPU-h) |
| 2 | Measure each final seed's H3K4me3 and H3K27ac height ratio on the paired-end fold and validation libraries, and compare one seed with the mean. Then test a per-assay height anchor per seed (match the seed's median height on training libraries to the Average's). | 1, 2 | The seeds place signal equally (r 0.44 to 0.45) and differ ten-fold in height; with height fixed they agree (0.209 to 0.231); one training in three was 10th (A1). The anchor is my proposal and is untested. | Rendering and scoring on about 30 stored libraries; about 30 CPU-h (my estimate) |
| 3 | A per-assay model share in the blend, fitted on training tracks in -log10 p, scored on validation and on the corrected-board analog of the paired-end fold. | 3, and 1 | Max's only first place on the corrected board used this form; the Average took 0.85 to 0.98 of the weight on H3K4me3, ATAC-seq, DNase-seq and H3K36me3 (A2). Our single share is 0.25. Watch DNase-seq: the map raised its squared error for 18 of 25 entries. Needs the PI, who ruled "skip" on the plain map on 2026-12-11. | CPU only: predictions of training targets on three chromosomes, about 200 CPU-h (`t406/ideas/outputs_ensembles.md`) |
| 4 | The neighbor-free blend: same-cell assays plus the cross-cell mean (lead 2 of section 10). | 1, 2, 3 | New support from Max: panel size has no effect, a random panel costs only 0.016, and 60% of the gain is the cell's own tracks (A3). In our files the 5 neighbors add 0.002. | About 30 CPU-h pilot, then one board |
| 5 | One correction of the count distribution by tenth of predicted mean, pooled over assays, fitted on training cell types only: the percentiles of the randomized PIT per group. | 4 | The same form took Max's coverage from 57.9 / 88.6 / 91.6 / 93.4 to 49.8 / 79.9 / 89.9 / 95.0 across cell types, where a width factor and per-assay maps failed (A4). Our per-assay dispersion factor was a null. Not tested on a count head by anyone. It is a fitted step after training, so it needs a PI ruling. | CPU only on stored predictions; a few CPU-h (my estimate) |

Not in the five, and why: distillation of three seeds into one model has no evidence from anyone
(A3); a strength input needs target data at prediction time (A1); quantile normalization tied on
our validation and Max's normalized entries placed 17 to 19 (A2).

### A8. Items that need the PI (from this addendum only)

1. Lead 3 reverses the ruling of 2026-12-11 to skip the per-assay map with the Average. A yes or no is needed before it runs.
2. Lead 5 is a correction fitted after training on training cell types. A ruling is needed on whether that counts as calibration "from the model".
3. Recipe version 2 has no ceiling. If lead 1 finds towers, the recipe changes before the blind look, and the registration text changes with it.

**TL;DR (addendum):** Max's first place on the 2019 board came from rendering at each blind
experiment's own processing (board 0.285 to 0.197), with a cap and a shrink; the board's rank
statistic is kind, and the plain Average also placed first. Single trainings placed 1, 1 and 10
because they differ ten-fold in H3K4me3 peak height while they place signal equally well, so the
ensemble there is a height average. On the corrected board his formula-head entries placed 17 to
19, and his one first place used a 3.1 M parameter CANDI with a per-assay map onto the training
Average, which no one has applied to miniCANDI. Nobody tested distillation. His panel results say
that neighbor identity matters little. His calibration sprints show that one pooled map by
predicted signal fixes average coverage and a width factor does not, on a Gaussian head only.
The next steps I would take are the ATAC-seq tower count, the per-seed height check, and a PI
decision on the per-assay blend share and on a pooled calibration map.
