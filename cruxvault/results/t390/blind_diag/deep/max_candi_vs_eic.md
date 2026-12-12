# Max Libbrecht's work on old CANDI versus the EIC blind board (issue 72, deep diagnosis)

Written 2026-12-02. Mostly reading. Sources: Max's GitHub repo `mlibbrecht/01_2026-10-19_research`, folder `projects/03_2026-10-20_epi_imputation` (read with `gh api`; called **GH** below), and his Nibi folder `/scratch/maxwl/epi_imputation` (called **NIBI-MAX**). The Fir notes mirror named in the brief (`/project/def-maxwl/maxwl/epi_imputation/notes_mirror/`) does not exist; `/project/def-maxwl/maxwl/epi_imputation` holds only work folders (`s02` ... `s24`). GH `notes/project_state.md` was read in its place.

New measurement (one): per-measure ranks of old CANDI, computed from Max's sprint-04 per-experiment scores. Script `max_candi/permeasure_ranks.py`, output `max_candi/permeasure_ranks.out` (Nibi copy `/scratch/mforooz/eicx_blind/diag2/max_candi_vs_eic/`). Second method: `max_candi/permeasure_ranks_pub.py` ranks against the published MOESM2 csv values (mean over the 10 bootstraps) in place of Max's rescored entrant files. Both gave identical mean ranks.

"Old CANDI" = experiment 006's `eic8_on_s{0,1,2}`, about 3.1 M parameters, Dataset 2 counts as input, Gaussian head on arcsinh(-log10 p) trained against the challenge's own training p-value tracks, 3-seed mean (GH `sprints/04-2026-10-28_eic/notes/candi.md`; key_findings B.8).

## 1. Results

### 1.1 Per-measure ranks of old CANDI on the blind board (rank of 26; 50 experiments with all 25 entrants)

| board (truth) | arm | mse | gwcorr | gwspear | mse1obs | mse1imp | msevar |
|---|---|---|---|---|---|---|---|
| MOESM2 (2019 truth, raw) | CANDI, true covariates, uncorrected | 12.0 | 17.3 | 12.0 | 16.9 | 10.7 | 18.5 |
| MOESM2 | CANDI, 30 M depth prompt, uncorrected | 12.6 | 17.3 | 12.1 | 17.2 | 11.2 | 18.6 |
| MOESM2 | CANDI + tcfloor | 5.9 | 6.4 | 3.8 | 4.6 | 14.5 | 7.2 |
| MOESM4 (SE + qnorm) | CANDI, uncorrected | 12.6 | 17.0 | 14.0 | 17.6 | 10.6 | 14.5 |
| MOESM4 | CANDI + tcfloor | 10.2 | 6.2 | 5.6 | 3.8 | 14.5 | 6.3 |

Source: `max_candi/permeasure_ranks.out`, from NIBI-MAX `s04/scores/{pe,qn}/<entry>/<exp>.csv`, row `chrom_set == all23`.

Medians over experiments, MOESM2 (same source), set beside miniCANDI (`../../blind_boards/raw/board_moesm2.tsv`, 51 experiments, rank among the 25 entrants):

| measure | old CANDI (uncorrected) | miniCANDI | field median | best entrant |
|---|---|---|---|---|
| gwcorr, median value | 0.251 | 0.345 | 0.394 (old-CANDI set) / 0.404 (miniCANDI set) | 0.477 / 0.487 |
| gwspear, median value | 0.285 | 0.380 | 0.279 / 0.280 | 0.328 / 0.328 |
| mse, median value | 1.312 | 1.703 | 1.200 / 1.202 | 1.094 / 1.100 |
| mean rank gwspear / gwcorr / mse | 12.0 / 17.3 / 12.0 | 3.7 / 18.9 / 17.1 | | |

**Answer to question (1).** Old CANDI shows the Pearson-low half of the split and not the Spearman-high half. Its gwcorr rank (17.3) is its worst measure and its gwcorr median (0.251) sits far below the field (0.394). Its gwspear (rank 12.0, median 0.285) is only at the field median. miniCANDI has a higher Pearson than old CANDI (0.345 against 0.251) and a much higher Spearman (0.380, above the best entrant's 0.328). So miniCANDI's rank order of bins is new; its Pearson deficit is a problem that old CANDI had in a worse form. Its MSE is worse than old CANDI's (1.70 against 1.31). Old CANDI predicted p-values directly; miniCANDI converts counts to p-values at the row's depth, so the MSE gap fits the depth fault in BLIND_DIAG.md finding 1.

### 1.2 Max's causes and fixes for old CANDI's blind result

Leaderboard numbers are `score_mean` (lower is better) and position of 26. "KF" = GH `notes/key_findings.md`; bracketed codes are Max's experiment numbers.

| # | cause or fix | what Max measured (board, truth) | effect | source |
|---|---|---|---|---|
| 1 | Baseline: uncorrected old CANDI | official 9-measure, 23-chromosome board | 14th (0.3512) on MOESM2; 17th on MOESM3; 16th (0.3629) on MOESM4; beats 13 of 25 entrants; strong on H3K4me1, H3K27ac, H3K4me3, weak on H3K36me3, DNase-seq, ATAC-seq | KF B.8, K; GH `sprints/04-2026-10-28_eic/output/candi_placement.tsv` |
| 2 | Cause tested: training objective (arcsinh, learned variance) against raw-MSE scoring | 2x2 retrainings, 2 seeds, 8-measure board | refuted; control 13/26, best arm 16/26; raw-MSE training 9.6% worse on mse | KF B.9 [013] |
| 3 | Cause tested: covariates (run type, depth, read length, lab) | flip run_type; true vs 30 M depth prompt | level changes, shape does not (Pearson between protocols 0.99974); position unchanged (14th / 14th on MOESM2; 16th / 15th on MOESM4); no gain over assay identity in 5-6 measurements | KF B.10 [006, 010, 014, 015]; placement table |
| 4 | Cause: thin input panel on blind cells | 29 of 51 blind experiments have one observed input track; 0 of 6 accessibility targets have an accessibility input | median gwcorr 0.25 with 1 input against 0.40 with 6 | KF B.11 [006] |
| 5 | Cause: peak amplitude far too low | one H3K27ac locus | max 15.8 against 372 (1-2 orders of magnitude) | KF B.10 [024] |
| 6 | Cause: train-to-blind level shift is processing, not biology | 11 blind experiments in both 2019 and SE truth | blind level offset H3K4me3 3.28x, H3K27ac 1.67x, ATAC 1.52x, DNase 1.10x, broad marks 0.87-1.02x; mechanism a monotone transfer function (SE deduplication plus depth) | KF A.5 [015, 016] |
| 7 | Cause: 2019 blind truth depth | ladder fit on 45 ChIP-seq truth tracks | blind truth at 60 M tags (30 M pairs, both mates counted), median 59.3 M, SD 0.17 log2; training tracks at min(library, 30 M) SE tags; blind/training in tags 2.08 [1.97, 2.28]; in background rate about 3x | GH `sprints/23_2026-11-28_planning/notes/blind_depth.md` 18:40, 19:36 |
| 8 | Cause: level error dominates the 2019 board | one 3-parameter per-assay map applied to all 25 entrants (blind-side LOO fit, diagnostic only) | every entrant improves 0.077-0.252; spread halves (0.189 to 0.092); about half of the board's spread was level error | KF C.17 [021, 026] |
| 9 | Fix: pilot transform (`rawms`), fitted on blind chr22 | 8-measure board | CANDI +8.0 / +1.1 / +2.4% (punctate / broad / accessibility); Average gains more (+15.3 / +6.3 / +3.1%); `avg.rawms.pilot` reaches 1st. Uses blind truth: not deployable | KF C.12 [010] |
| 10 | Fix: everyone pilot-corrected (chr22 of each blind experiment) | 22 chromosomes | CANDI 13th to 1st (0.3482 to 0.2429); Average 5th to 26th. Uses blind truth | KF C.18 [026, 029] |
| 11 | Fix: `tcfloor` (training-only affine map of CANDI and Average) | official boards, exact truths | 1st of 26 on MOESM2 (0.1792 vs 0.3061, all 10 bootstraps), MOESM3 (0.159 vs 0.215), MOESM4 (0.2287 vs 0.2795); per-measure ranks in 1.1 (MOESM2 gwcorr 17.3 to 6.4, gwspear 12.0 to 3.8, mse 12.0 to 5.9) | KF C.15, K; placement table; 1.1 |
| 12 | Fix: 8 bits (CANDI or Average per assay, chosen on training) | 8-measure, 22-chromosome board | already 1st (0.2825 vs best real 0.292) | KF C.16 [017] |
| 13 | Fix: more parameters in the correction (`rawcombo`, 44 statistics, `tcfree`) | 8-measure board | worse; `rawpair` (3 parameters) beats 11-coefficient map about 3x; statistic sets chosen on blind do not transfer to a training-only fit (34% of headroom) | KF C.14 [014, 017] |
| 14 | Fix: re-render entries' predictions with fixed formulas (depth, dedup) for the blind truth | sprint 04 CANDI and all 25 entrants, 51 tracks | old CANDI MSE 259 to 230 overall; H3K4me3 1,322 to 1,004 (5 of 5 tracks improve); broad marks worse by 2-11% (0 of 26 improve); level with Average at T0 | GH `sprints/23_.../notes/eic_render.md` 21:00 |

Fixes Max tried on miniCANDI-type models (his sprints 19, 23) on the EIC blind truth (51 items, 32 development regions, R² of asinh(-log10 p)):

| # | cause or fix | effect | source |
|---|---|---|---|
| 15 | Wrong conversion depth (sprint 19 told one replicate's read count: 1.57x too high on ChIP-seq, 3.96x on DNase-seq) | depth step costs R² -0.307 at the told depth, -0.127 at the 60 M cap (three seeds, `ref`) | `blind_depth.md` 21:56, 10:29 |
| 16 | Background too high on blind cells | `ref` non-peak level 0.341 against truth 0.243 (H3K4me3 0.709 against 0.119); predicted peaks 5-15% of truth | `blind_depth.md` 21:56 |
| 17 | Fix: average-signal input (`avg_kd1`) | plain R² +0.073 against -0.130 (three seeds); non-peak level 0.259 against 0.243; Pearson 0.360 against 0.231 (H3K4me3 0.695); peaks still 6-18% of truth; depth step at the cap -0.069 | `blind_depth.md` 00:06, 10:29; KF section 12 |
| 18 | Fix: one enrichment number per library; render over the predicted distribution | ties the plain output (+0.013 [-0.009, +0.038]); the p-value step on the distribution lowered R² and raised the background, so the p-value step stays on the mean | KF section 12 |
| 19 | Diagnosis: squared error rewards shrunk heights (R² = 2r-1 for right heights, r² for shrunk) | proposed fix: calibrated distribution per assay and prediction stratum, rendered and averaged (sprint 24 `calib`, results pending at reading) | GH `sprints/24_2026-11-30/notes/calib.md`, `note_for_mehdi.md` item 3 |

### 1.3 tcfloor: how it was fitted (question 3)

- **Form.** Y' = max(0, b0 + b1·Y + b2·A) in raw -log10 p, per assay. Y = old CANDI's mean track (3 seeds; `exp(var/2)·sinh(mu)` of its Gaussian head), A = Average baseline (NIBI-MAX `018_ws/scripts/replicate.py` lines 8-27, 100-133).
- **Data.** 133 EIC **training** experiments (21 validation experiments dropped, as CANDI held those out), fitted on chr1, chr11, chr21 (about 15% of the genome), blacklist deleted. Per assay: ATAC-seq 4, DNase-seq 19, H3K27ac 18, H3K27me3 14, H3K36me3 20, H3K4me1 16, H3K4me3 27, H3K9me3 15 (`n_train` in GH `sprints/04-2026-10-28_eic/scripts/inputs/tcfloor_coefficients.csv`; sum 133). Truth = the challenge's original training bigWigs.
- **Estimator.** Per training experiment, the least-squares optimum W_i* (tiny ridge, intercept free); tcfloor W_a = the plain mean of W_i* over the assay's training experiments ("every training experiment gets one vote"). No thin-assay fallback for tcfloor (the fallback applies to `tcfree`), so ATAC-seq's coefficients are a mean of 4.
- **Average.** Training side: leave-one-out pool over training cell types, (S - Z_i)/(n_pool - 1). Blind side: the challenge's own Average submission.
- **Coefficients (b0, b1 CANDI, b2 Average).** H3K4me1 -0.184, 1.322, 0.241; H3K27me3 -0.097, 0.941, 0.409; H3K9me3 -0.145, 0.824, 0.647; H3K27ac -0.057, 0.652, 0.320; H3K36me3 -0.120, 0.493, 0.869; DNase-seq -0.069, 0.401, 0.852; H3K4me3 -0.049, 0.103, 0.984; ATAC-seq 0.091, -0.067, 0.870. H3K4me3 and ATAC-seq return the Average. NIBI-MAX `018/betas.csv` holds the same values per blind experiment.
- **CANDI side of the fit is in-sample.** Max predicted each training target from a view with that assay removed, but CANDI's weights trained on those tracks (`017_ws/inputs/select_gate_targets.py`, `10_fir_trainfit_predict.sh`). He named this in advance: the training-side level-tracking slope is +0.590 [+0.24, +0.79] against blind +0.378, so W was expected to under-correct.

**Fairness under "no blind truth in any fitted step".** It passes on the parameters: no blind truth enters W, and the blind Average is the published baseline. It does not pass a stricter test on design. The form (three features, the Average as the second one, the mean of per-experiment optima) was chosen after experiments 010, 014 and 017 fitted W on blind tracks with leave-one-out and scored six rungs on blind. That is a selection effect, not a leak of values. Two facts limit its size: the 8-bit choice (CANDI or Average per assay, from training) is already 1st, and Max states that tcfloor "is largely an ensemble with the Average baseline" (KF C.16). The board's `msevar` weights come from the blind truth's variance, but that is the scorer, not a fitted step.

### 1.4 Paired-end rows, depth, controls and the p-value conversion (question 4)

- 2019 blind ChIP-seq truth = exactly 60 M tags (30 M pairs, both mates counted), at the ChIP's own depth, on all 45 ChIP-seq tracks. DNase-seq about 50 M (48.5-48.7 M); ATAC-seq blind below training (0.71x). (`blind_depth.md` 18:40; `note_for_mehdi.md` item 2.)
- The 2019 truth's background was not scaled to a smaller control (C06: control 45.7 M, ladder 59.3 M). ENCODE3 uses min(ChIP, control) tags; ENCODE4 uses the ChIP's tags. (`blind_depth.md` 18:42; `note_for_mehdi.md` item 1.)
- MACS2 truncates the pileup to an integer (largest integer strictly below the float32 value); copying this step is worth about +0.04 R². (`note_for_mehdi.md` item 1.)
- Max wrote, unprompted: "A challenge route that caps at 20 M reads predicts a different experiment." (`note_for_mehdi.md` item 2.)
- Blind libraries are deeper and sharper than training ones: the PE test libraries are about twice as concentrated at their top bins as SE ones; fragment lengths are 1.15-1.35x longer on blind (KF W; `blind_depth.md` 19:36).
- The SE correction changed broad-mark truth strongly: original against SE median arcsinh r is H3K36me3 0.58, H3K4me1 0.56, H3K27me3 0.46, H3K9me3 0.37 (KF K).
- Blind truth carries copy-number artifacts: BE2C (C05) MYCN window at 37x flank, peaks to -log10 p 1,945; SJSA1 MDM2/CDK4 (KF A.6).
- For the conversion, Max keeps the p-value step on the predicted mean (on the distribution it lowered blind R² and raised the background), and proposes a calibrated per-assay distribution for rendering (KF section 12; `calib.md`).

## 2. Where Max's findings agree and disagree with BLIND_DIAG.md (question 5)

**Agreement.**
- Finding 1 (truth behaves like about 60 M reads; PE rows at about 220 M give the wrong conversion): Max's ladder gives 60 M tags exactly, by a different method (the p-value floor ladder against our thinning-to-best-nMSE). Training SE tracks at about 25-29 M tags in his measurement; ours gave about 25 M.
- Finding 2 (a 20 M read cap is 3x too low on PE rows): Max says the same in one line.
- Re-prompt probe (depth prompt only rescales): Max found the same for old CANDI's covariates (level, not shape; Pearson 0.99974).
- Finding 5's H3K4me3 saturation (mu 150-170 against about 1,000 observed): Max found the same in his miniCANDI configurations (peaks 6-18% of truth even with the average input).

**Disagreement or gap.**
- Finding 4 names covariate shift (deep PE rows outside training) as "the most likely reason" for 1 of 11 on validation against 17 of 26 on blind. Max's evidence, and our own re-prompt probe, show covariates move level, not shape. Max names other causes of a weak blind shape that BLIND_DIAG.md does not list: (a) the thin input panel of blind cells (29 of 51 with one input; gwcorr 0.25 against 0.40); (b) blind libraries about twice as sharp as typical ones, which a model that imputes a typical library cannot match; (c) a broad-mark truth that the PE processing reshapes (the SE truth correlates only 0.37-0.58 with it). I believe (a) and (b) explain more of the Pearson deficit than the covariate shift. Confidence moderate: neither was measured on miniCANDI.
- BLIND_DIAG.md's ensemble probe (validation, 3 experiments per assay) found Average ensembling helped 2 of 7 assays. Max's tcfloor, fitted on 133 training experiments, moved old CANDI from 14th to 1st on MOESM2. The two do not conflict: our probe is too small to fit 3 coefficients stably, as BLIND_DIAG.md says. Max's coefficients also give H3K4me3 to the Average almost entirely, which matches our H3K4me3 result (Average alone 0.375 against miniCANDI 0.748).
- Max did not see the Spearman-high pattern in old CANDI. So the split is not a property of the EIC board alone; it is a property of miniCANDI (good bin order) under a wrong value scale.
- Max's level picture differs in sign from ours on background. His miniCANDI configurations had a background too high on blind (0.34 against 0.24) until the average input (0.26). BLIND_DIAG.md reports a predicted total 0.60 of observed. These are different units (p-value level against count total), so this is not a contradiction; it is untested.

## 3. Which of Max's findings likely transfer to miniCANDI

| Max's item | transfers? | reason |
|---|---|---|
| Depth rule: 60 M tags for PE ChIP-seq, 50 M DNase-seq/ATAC-seq, as the conversion depth | yes, directly | deployable from the pipeline settings; it is the fault in BLIND_DIAG.md finding 1. Max's own miniCANDI step improved by 0.18 R² with it (#15) |
| Average-signal input | already in | `rcp_combo_w2x_unet/seed0/run.json` on Nibi has `average_input: true` (`eic_v1_average.h5`) |
| tcfloor-style affine map of miniCANDI and the Average, fitted on training tracks | likely, after a fair fit | old CANDI's Pearson rank 17.3 became 6.4 and its MSE rank 12.0 became 5.9 with it. miniCANDI has the better bin order, so the shape floor the Average gives should help Pearson the same way. It needs miniCANDI predictions on the training tracks with the target masked (in-sample, as in Max's fit) |
| Per-assay switch to the Average (8 bits) | likely, for H3K4me3 at least | our validation probe and Max's coefficients both give H3K4me3 to the Average |
| Re-rendering with dedup/depth formulas | partly | helps H3K4me3 (old CANDI MSE 1,322 to 1,004) and hurts broad marks (#14) |
| Calibrated predictive distribution for rendering | open | sprint 24 line, results pending; Max's blind test said the p-value step must stay on the mean |
| Covariate changes, objective changes | no | refuted for old CANDI (#2, #3) and for miniCANDI by our re-prompt probe |
| One enrichment number per library, rendering on the distribution | no gain on blind | ties the plain output (#18) |

## 4. What would test this next

1. Rescore the board with the 60 M tag depth for PE ChIP-seq and 50 M for DNase-seq/ATAC-seq in the conversion (no new prediction). Expect mse rank to improve and gwcorr to move little.
2. Predict a subset of training tracks with the target masked, fit tcfloor exactly as `replicate.py` does (mean of per-experiment optima, chr1/11/21), apply to blind, and score. This is Max's method on our model.
3. Split miniCANDI's blind gwcorr by the number of input tracks per cell (1 against more), to test Max's thin-panel cause.

## Where I looked and did not find

- Fir notes mirror at the brief's path: absent; used GH `notes/project_state.md` and `sprints/24_2026-11-30/` instead.
- Max's own per-measure ranks for old CANDI: not in GH tables (only `score_mean` positions); computed here from his per-experiment csvs.
- A written record of the 2019 PE subsampling setting: Max also did not find one; 60 M tags rests on his ladder fit (`blind_depth.md` 18:42, marked unverified there).
