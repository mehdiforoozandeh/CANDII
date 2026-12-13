# Conversion and scoring audit on the blind board (issue 72, deep pass)

Aspect: silent errors between miniCANDI's predicted mean `mu` and the scored track. Date 2026-12-02. Light compute only: 9 Nibi CPU jobs (`/scratch/mforooz/eicx_blind/diag2/conversion_audit/JOBS.txt`; variants 29283664-29283668, rescore 29283300 and 29283302, QN mask 29283301 and 29283303). The first variant submission (29283266-29283299) failed at import, because `entry/code` has no `tools/eic_decomp`; the rerun used `/scratch/mforooz/eicx_blind/diag/code`, whose `signal_from_counts.py`, `diag_scale.py`, `pval_from_counts.py` and `eic_score.py` have the same md5 as `entry/code`. Outputs (all small) are in `conversion_audit/` beside this file.

## Results

No silent error in the conversion form or in the scorer explains the low blind Pearson. The only confirmed conversion error is the depth, which earlier work found. It has three parts (E1-E3 below). Fixing it moves the prediction's chr21 Pearson by -0.03 to +0.13 (median +0.05) and does not lift miniCANDI to the entrants' median. The observed reads, pushed through the same conversion at the truth's depth, reproduce the 2019 truth at Pearson 0.84-0.99. So the conversion is right, and the gap sits in the predicted counts.

### Confirmed errors

| # | error | evidence | effect on the prediction |
|---|---|---|---|
| E1 | The conversion depth (lambda_bg, i.e. MACS2's genome-wide background rate d x N / 2.7e9) is the pooled library's, not the truth's. Board lambda_bg / truth ladder lambda_bg: ChIP-seq median 3.71 (2.38-6.09, 45 tracks), DNase-seq 5.76-7.33, ATAC-seq 2.30-3.66. | `conversion_audit/lambda_board_vs_truth.tsv` (truth lambda_bg from Max's sprint 23 ladder fit, `max_s23_depth_compare.tsv`). The truth's own depth N_T = lambda_bg x 2.7e9 / d is a median 59.1 M reads on ChIP-seq (40.0-64.5 M), i.e. 30 M pairs with both mates counted; about 48.6 M on DNase-seq. | 5 tracks, chr21 (`conversion_audit/variants/*.json`), board depth -> truth depth: Pearson C05M17 0.417 -> 0.488, C19M22 0.864 -> 0.861, C38M22 0.819 -> 0.819, C40M16 0.372 -> 0.382, C12M02 0.589 -> 0.573; nMSE 0.973 -> 1.004, 0.390 -> 0.794, 0.764 -> 0.902, 0.891 -> 0.949, 0.755 -> 0.956. Second method, 46 tracks on chr9 + chr21 (`conversion_audit/floor_summary.txt`): Pearson median 0.383 -> 0.438 (change -0.027 to +0.134), nMSE median 1.075 -> 0.972, worse on 21 of 46 (all 3 DNase-seq). |
| E2 | DNase-seq and ATAC-seq (6 of 51 targets) are never depth-corrected: `depth_cap.py` caps only `route == "chip"`, and the capped boards copied their raw scores. | `tools/eic_entry/depth_cap.py` line `f = a.cap / d if (r["route"] == "chip" ...)`; BOARDS.md. | C12M02 at the truth depth: nMSE 0.755 -> 0.956, Pearson 0.589 -> 0.573. The inflated depth hid the prediction's low peaks, so this error helped DNase-seq. |
| E3 | The "corrected" 20 M-fragment cap (`score_frag20m`, 40 M reads) is still 0.67 of the truth's 60 M reads; the 20 M-read cap (`score_depthcap20m`) is 0.33 of it. | `depthcap/frag20m/cap.tsv` (C05M17 factor 0.184) against f_truth 0.263 from the ladder. | On chr21 the cap20m track's Spearman is near 0 or negative (C05M17 0.073, C19M22 -0.045, C38M22 0.016, C40M16 -0.107); frag20m keeps Pearson within 0.06 of the truth-depth track. So the capped-board placements (21 of 26 and the frag20m run) test a depth below the truth, not the truth's depth. |

### Ruled out (with the check that rules each out)

| candidate | check | result |
|---|---|---|
| The conversion's pileup form, read length, PE counting | observed store counts at the truth depth vs truth, chr21 | Pearson 0.837 / 0.986 / 0.987 / 0.983 (ChIP), 0.920 (DNase); nMSE 0.311 / 0.030 / 0.026 / 0.039, 0.223. Treatment and control both count every mate (`depth_reads` = 2 x `depth_fragments` for target ENCSR780XZD and control ENCSR377FNA, `eic_v1_2_blind/measurements.tsv`), as the truth does (Max: lambda_bg x 9 is an integer on 28 of 45 tracks at N = 60 M). |
| The conversion vs a real MACS2 run | the store's own MACS2 `signal.h5` of the same reads (full depth) vs truth | Pearson 0.833 / 0.994 / 0.995 / 0.992 / 0.903, equal within 0.02 to the conversion of the same counts at the same depth (0.814 / 0.986 / 0.987 / 0.983 / 0.920). |
| Fragment length d | board `frag_len` vs ENCODE's cross-correlation d of the same reads | difference -0.5 to +0.5 bp on all 45 ChIP-seq targets (`lambda_board_vs_truth.tsv`). |
| The control (ENCODE's 2020 control in place of the unknown 2019 one) and its scaling | observed at truth depth with vs without control; prediction with ratio x 0.5 and x 2 | Without control the observed nMSE rises (0.311 -> 0.457, 0.030 -> 0.034, 0.026 -> 0.152, 0.039 -> 0.250), so the control is a good proxy. The ratio is consistent (both PE, both per read). Changing it moves the prediction's Pearson by -0.14 to +0.07; doubling it drives the prediction's Spearman negative (-0.22, -0.11, -0.02, -0.28), because most predicted bins then fall under lambda. |
| A 25 bp bin offset | lag scan of observed-at-truth-depth vs truth, shifts -4..+4 bins, raw grid | maximum at lag 0 on all 5 tracks (e.g. C05M17 0.8367 at 0, 0.8350 at -1). |
| The scoring pipeline reproduces itself | the conversion recomputed from `mu` vs the scored `.npy`, chr21 | max abs difference 1.0e-9 to 9.5e-7 on all 5. |
| The MOESM2 scorer (bins, chromosome order, blacklist, chrX) | independent rescore: pyBigWig truth, own 25 bp binning and own blacklist parse, no repo code (`convaudit_rescore.py`), all23 | C05M17: mse, gwcorr relative difference 2.8e-10, 3.0e-10; gwspear 2.8e-7 (tie handling). C19M22: 2.5e-10, 1.2e-11, 1.2e-6. Bin counts equal on all 23 chromosomes (121,240,998 bins after the blacklist). chrX is present and scored (per-chromosome Pearson 0.145 and 0.843). |
| The MOESM4 scorer | all23 mse / gwcorr of the board's QN track recomputed with the repo loader | equal to `score_raw/scores/moesm4_<t>.tsv` to 12 digits (C05M17 0.53614905 / 0.28168029; C19M22 20.07698 / 0.83988). |
| Plug-in (mean) mode vs expected -log10 p | expectation mode at the truth depth, NB size from the prediction | nMSE 1.004 -> 0.903, 0.794 -> 0.770, 0.902 -> 0.883, 0.949 -> 0.929, 0.956 -> 0.948; Pearson -0.07 to +0.04. Not material. |
| The prediction's total below the observed total | `mu` rescaled by k = sum(observed) / sum(mu) on chr21 (oracle), at the truth depth | k = 1.38-2.08. nMSE falls by 0.03-0.17; Pearson moves -0.01 to +0.05. Even rescaled, the predicted top 1 % bins are 3-8 times below the truth (C38M22 13.7 vs 106.6; C40M16 13.3 vs 44.9). |

### MOESM4 (QN) path

The QN step (quantile normalization against Max's per-assay reference, with peak and background bins normalized separately) uses a peak mask called on the raw track itself (threshold 2). The depth error reaches MOESM4 only through that mask. The mask is far from the truth's own peaks (`conversion_audit/qnmask/`): C05M17 has 235,222 peak bins against 943,808 on the single-end truth before QN (Jaccard 0.10); C19M22 has 1,878,967 against 1,311,376 (Jaccard 0.53). With the truth's peak mask in place of the entry's own (an oracle bound, not a legal fix): C05M17 gwcorr 0.282 -> 0.548 and mse 0.536 -> 0.483; C19M22 gwcorr 0.840 -> 0.836 and mse 20.08 -> 15.47. So the mask is a large lever on MOESM4, and it fails where the prediction is flat (broad marks).

## Cause I believe

The board's low Pearson comes from the predicted counts, not from the conversion or the scorer (confidence high for the scorer, moderate-high for the conversion). The predicted peaks are too low relative to the background even after the total is rescaled, and the convex p-value transform punishes that. The depth error (E1-E3) is real and should be fixed for a fair entry, but it is worth about +0.05 Pearson at the median and it hides low peaks on the sharp marks and DNase-seq.

Evidence against: the audit used 5 targets on chr21 for the variants and 2 targets genome-wide for the scorer; the 46-target second method covers only the depth. The 2019 control is not public, so the control check shows only that the 2020 control is a good proxy for the observed reads. Max's ladder lambda_bg is less certain on 7 of 51 tracks with a single rung.

## What would test it next

1. Rescore the whole blind board with ChIP-seq at N_T = 60 M reads (lambda_bg from the ladder, per track) and DNase-seq / ATAC-seq at their ladder depths, mu scaled by N_T / depth_reads. This places the entry under the correct conversion; the expected change is small.
2. For MOESM4, call the QN mask from the converted prediction at the truth depth and compare with the oracle mask bound above.
3. Put the prediction-side questions (low peaks, false hotspots) to the count-space aspects of this pass.

## Files

Scripts: `convaudit_variants.py`, `convaudit_rescore.py`, `convaudit_qnmask.py`, `convaudit_sub.sh`, `convaudit_lambda.py`, `convaudit_floor_summary.py`. Outputs: `conversion_audit/variants/<t>.json`, `conversion_audit/rescore/<t>.json`, `conversion_audit/qnmask/*.json`, `conversion_audit/lambda_board_vs_truth.tsv`, `conversion_audit/floor_summary.txt`, inputs `conversion_audit/covariates_score_raw.tsv` (Nibi `score_raw/covariates.tsv`) and `conversion_audit/max_s23_depth_compare.tsv` (GitHub `mlibbrecht/01_2026-10-19_research`, sprint 23 `output/blind_depth/depth_compare.tsv`). Cluster copies: Nibi `/scratch/mforooz/eicx_blind/diag2/conversion_audit/`.
