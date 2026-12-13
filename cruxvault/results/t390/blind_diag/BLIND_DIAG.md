# Why miniCANDI places 1 of 11 on EIC validation but 17 of 26 on blind (issue 72)

Diagnosis, 2026-12-01/02. No new predictions. Per blind target (40 of the 46 scored; the other 6 were queued at writing), `blind_floor.py` pushed two count tracks through the same mean-mode count-to-p-value conversion that the board used (`tools/eic_entry/diag_scale.signal`), at thinning fractions f = 1, 1/2, 1/4, 1/8, 1/16, 1/32 (counts × f, depth_reads × f):

- **observed**: the experiment's own store counts of the predicted row (the conversion's floor).
- **pred**: miniCANDI's predicted mean `mu` (Nibi `/scratch/mforooz/eicx_blind/tv_blindavg`).

Each was scored on chr9 + chr21 (25 bp, blacklist deleted) against two truths: **orig** = the original 2019 truth (the MOESM2 board, `/scratch/maxwl/epi_imputation/data/synapse/blind_truth`) and **se** = Jacob Schreiber's single-end reprocessing, before quantile normalization (`/scratch/mforooz/onion/eic/truth/se_unnormalized`). Per-track output: `floor/<track>.json`. Jobs: Nibi `/scratch/mforooz/eicx_blind/diag/JOBS.txt`, 46 jobs of 1-2 CPU-min each.

## Board-level signature (from `../blind_boards/raw/board_moesm2.tsv`)

Mean rank of 26 over the 46 scored experiments, raw scoring, MOESM2: gwspear 3.0, gwcorr 19.2, mse 17.6. On validation (`../val_boards_final45/rcp_combo_w2x_unet_s0_raw`, of 11): gwspear 1.6, gwcorr 2.8, mse 5.3. On blind, miniCANDI's genome-wide Spearman beats the best entrant on most experiments (e.g. C05M29: 0.375 against best 0.309), but its Pearson is far below the median (0.050 against 0.167). Spearman is unchanged by any monotone transform; Pearson and MSE are not. So the bin order is good and the values are wrong.

## Table (medians over tracks; orig truth)

| assay | n | row depth (M reads) | observed nMSE, full depth | observed best depth (M reads) | observed nMSE, best | observed r | prediction nMSE, full depth | prediction nMSE, 60 M reads | prediction r | prediction Spearman | predicted / observed total |
|---|---|---|---|---|---|---|---|---|---|---|---|
| DNase-seq | 3 | 304 | 18.46 | 45 | 0.15 | 0.94 | 0.53 | 0.83 | 0.69 | 0.54 | 0.74 |
| H3K27ac | 6 | 185 | 3.07 | 73 | 0.10 | 0.98 | 0.87 | 0.93 | 0.49 | 0.51 | 0.61 |
| H3K27me3 | 8 | 211 | 1.51 | 56 | 0.54 | 0.71 | 1.27 | 1.05 | 0.23 | 0.53 | 0.56 |
| H3K36me3 | 7 | 242 | 3.51 | 60 | 0.39 | 0.80 | 1.09 | 0.87 | 0.46 | 0.59 | 0.58 |
| H3K4me1 | 6 | 247 | 4.35 | 63 | 0.35 | 0.82 | 1.63 | 1.02 | 0.29 | 0.54 | 0.63 |
| H3K4me3 | 4 | 216 | 5.93 | 58 | 0.05 | 0.98 | 0.76 | 0.93 | 0.77 | 0.46 | 0.59 |
| H3K9me3 | 6 | 214 | 0.90 | 65 | 0.65 | 0.63 | 1.49 | 1.17 | 0.12 | 0.51 | 0.61 |
| all | 40 | 220 | 2.87 | 61 | 0.34 | 0.82 | 1.05 | 0.97 | 0.39 | 0.53 | 0.60 |

"r" is Pearson on chr9 + chr21 at f = 1. "Prediction nMSE, 60 M reads" uses the grid fraction nearest to 60 M / depth_reads. Against the se truth, the observed best depth is a median 24 M reads (the SE reprocessing's 30 M single-end cap), and the observed nMSE at full depth is 15.20.

## Findings

1. **The conversion depth is wrong for the blind rows (a pipeline fault).** Every blind ChIP-seq row is paired-end, 100 bp, median 220 M reads (both mates counted). The 2019 truth behaves like about 60 M reads, i.e. about 30 M read pairs: the experiment's own reads, thinned to 61 M (median best), score nMSE 0.34 and r 0.82 against the truth; at full depth they score 2.87. This agrees with Max Libbrecht's independent estimate (his sprint 23 `notes/blind_depth.md`: "30 M pairs counted as 60 M tags"). Training and validation ChIP-seq rows are single-end, so there the same truth looks like about 25 M reads (`../depth_rule/DEPTH_RULE.md`).
2. **This explains the depth-cap reversal.** The 20 M cap counts reads. On a single-end row 20 M reads is 20 M fragments, near the truth. On a paired-end blind row it is 10 M pairs, 3x below the truth's 30 M pairs. The cap fractions on blind were 0.067 to 0.151 (`../blind_boards/depthcap20m/cap.tsv`); the truth wants about 0.28. At such low depth many bins tie at the p-value floor, which is why the capped board's Spearman rank fell from 3.0 to 21.5.
3. **The prediction itself is weak on blind cells (a model fault), and depth alone does not fix it.** The prediction's Pearson with the truth is 0.39 against the observed reads' 0.82; on H3K9me3 it is 0.12 and on H3K27me3 0.23. At the truth's depth (60 M reads) the prediction's median nMSE is 0.97, barely below a constant. Its Spearman (0.53) is still high, so the rank of bins is right and the size of the values is wrong. The predicted genome total is 0.60 of the observed total (median), so the model does not follow the depth prompt at 220 M reads.
4. **The blind rows are outside the training distribution of the depth and run-type covariates.** In `eic_v1_2_blind` (uniform base rows, no arm), ChIP-seq training rows are 488 single-end (mean 30-32 M reads) and 23 paired-end (mean 54-60 M); the blind ChIP-seq rows are 135 paired-end with means 134-143 M and up to 296 M. miniCANDI conditions on these covariates by FiLM (feature-wise affine modulation) on both input and output sides, so blind predictions ask the model to extrapolate on depth and run type. On validation the rows matched training, which is the most likely reason the model placed 1 of 11 there.

5. **In count space the prediction is decent; the damage sits in a few loci.** `countcheck.py` (job 29259193, 5 targets, chr9 and chr21) gives Pearson of `mu` with the observed counts 0.54-0.85 and log-scale Pearson 0.79-0.93. Two error types dominate: (a) on broad marks (C05M17, C05M29, C39M17, C07M20) the top predicted bins are false hotspots, e.g. mu 67-88 where the observed count is 8-25, and some loci recur across targets of different marks (chr9 bins 3784417 and 997572; chr21 bins 328798-328801); (b) on H3K4me3 (C38M22) the predicted mean saturates near 150-170 where the observed counts are about 1,000. The convex p-value transform enlarges both. That a hotspot recurs across marks points to an input shared by the targets of a cell (the control or the average-signal track), not to the target's own assay.

## Candidate causes of issue 72, ruled

| cause in the issue | ruling |
|---|---|
| 1. different fields (10 round-1 vs 25 final entrants) | contributes to the size of the drop; does not explain the Spearman-versus-Pearson split; not tested here |
| 2. paired-end depth in the cap and the conversion | **confirmed** (findings 1-2) |
| 3. covariate row versus truth processing | **confirmed as a depth mismatch**: the rows' reads match the truth well once thinned to 60 M (r 0.82) |
| 4. rebuilt rows and new inputs | partly: the new rows are paired-end and deep (finding 4) |
| 5. generalization | **confirmed in part**: even at the right depth the prediction is weak (finding 3), most likely through covariate shift |

## Not done

- 6 of 46 targets still queued at writing; the count-space outlier check (`countcheck.py`, job 29259193) was queued.
- No rescoring of the board with a corrected depth rule, and no re-prediction with in-distribution output covariates.

## Re-prompt probe (2026-12-02)

Nibi job 29271652 predicted the 4 targets of cell C05 on chr21 with the output depth prompt at 40 M reads (20 M fragments) and every input binomially thinned to 40 M reads (`predict.py --prompt-depth-reads 4e7 --input-max-reads 4e7`, kit RCP9_i72). Against the original prediction (`probecheck.py`, job 29273922):

| target | depth factor f | sum(new) / sum(old) | 99.9 % quantile new / (f × old) | Pearson(new, observed) | Pearson(old, observed) |
|---|---|---|---|---|---|
| C05M17 | 0.184 | 0.180 | 0.98 | 0.737 | 0.738 |
| C05M18 | 0.166 | 0.173 | 0.83 | 0.796 | 0.819 |
| C05M20 | 0.161 | 0.162 | 1.03 | 0.725 | 0.729 |
| C05M29 | 0.179 | 0.175 | 0.98 | 0.706 | 0.707 |

The depth prompt and the input depth only rescale the predicted mean; its shape does not change. So the depth covariate shift does not explain the weak blind shape (finding 3), and the full re-prompt array was not run (D34). In both, the predicted total is 0.57-0.61 of the observed total times f.

## Average ensemble probe on validation (2026-12-02)

`ens_fit.py` (Fir jobs 7775327-7775348, `ens/FIT.json`): per assay, T ~ a + b1·C + b2·A on chr9 + chr21 of the 21 validation experiments of the 7 blind assays (3 per assay; no ATAC-seq in validation), where C = miniCANDI's scored track of the 20 M cap board and A = the per-bin mean of the assay's training bigWigs (the round-1 Average). Leave-one-experiment-out nMSE, median over the 3 experiments:

| assay | miniCANDI (affine) | Average (affine) | miniCANDI + Average | full-fit coefficients a, b1, b2 |
|---|---|---|---|---|
| DNase-seq | 0.648 | 1.592 | 0.837 | -0.315, 1.711, 0.459 |
| H3K27ac | 0.862 | 0.936 | 1.198 | 0.198, 0.399, 0.023 |
| H3K27me3 | 1.090 | 1.619 | 1.912 | 0.141, 0.244, 0.591 |
| H3K36me3 | 0.521 | 0.509 | 0.589 | -0.300, 0.716, 1.328 |
| H3K4me1 | 1.010 | 1.471 | 1.222 | -0.062, 1.324, 0.155 |
| H3K4me3 | 0.748 | 0.375 | 0.298 | 0.293, -0.963, 0.639 |
| H3K9me3 | 0.979 | 0.926 | 0.919 | 0.122, 0.622, 0.417 |

The ensemble beat miniCANDI alone on 2 of 7 assays (H3K4me3, H3K9me3) and was worse on 5. On H3K4me3 the affine Average alone (0.375) beat miniCANDI (0.748). Three experiments per assay make the fit unstable (a negative miniCANDI weight on H3K4me3), so it was not applied to blind. A fair, stable fit needs miniCANDI predictions on the training tracks (14-27 per assay, as in Max's tcfloor), which do not exist yet.
