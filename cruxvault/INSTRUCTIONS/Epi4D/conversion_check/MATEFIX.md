# Paired-end mate fix and third fresh batch

Written 2026-12-19. This file records the fix of the paired-end trace that the source-detection test found (`SOURCE_DETECTION.md`), and its validation. The revised recipe is in `METHODS.md` section 3 (revision of 2026-12-19). Every number names its source file. Fir folder: `/scratch/mforooz/epi4d_matefix` (call it MF below).

Terms used below:
- Track 2 is the reference BAM reads turned into ChIP-Atlas-style coverage, then the recipe. Track 3 is the real ChIP-Atlas bigWig, then the recipe. The reference is the ENCODE BAM, piled with fragment boxes.
- The floor is the nMSE of half the reads against the other half, i.e. the noise between two equal halves of the reference.
- The frozen pass rule (ruling 18) holds for a track when its nMSE in peak bins is at most the floor nMSE and its background variance/mean ratio (call it the background ratio) is in 0.8 to 1.4. A pair passes when tracks 2 and 3 both hold.
- The odd share is the share of nonzero bins with an odd count. The zero share is the share of bins with count 0. Both are window features of the source-detection classifier.
- AUC is the area under the ROC curve of the source-detection classifier, i.e. how well it tells a converted track from a reference thinned to the same depth. AUC 0.5 means it cannot tell them apart.
- `localp1` is the strand rule of the frozen recipe (METHODS.md section 3, step 5).

## 1. Summary

1. **Cause confirmed** on 2 of 3 paired-end pairs. Independent strand draws for the two mates of a fragment cause the paired-end trace. Giving the recipe the true strands removed it (25 kb AUC 0.98 to 0.60 and 0.95 to 0.46). The POLR2A pair has a second cause (section 2).
2. **Design.** Sparse reads are paired into fragments before the strand draw (rule fifo, implied fragment 0.75 d to 1.5 d, only reads with at most 2 reads of strand evidence). Reads in peaks keep the `localp1` draw. This was chosen among 22 measured candidates on 5 spent pairs (section 3).
3. **Regression.** No pair that passed fails (13 of 15 before and after). Paired-end nMSE over the floor moved by at most 0.006; the background ratio moved by at most 0.068 and stayed in band. Single-end output is bit-identical (section 4).
4. **Source detection.** Paired-end main AUC fell from 0.681 / 0.872 to 0.512 / 0.521 (2.5 kb / 25 kb), and the whole-chromosome AUC from 0.990 to 0.437. The conversion-only control fell to 0.500 / 0.505. The odd-share excess fell by 81% and the zero-share deficit by 50%. With the paired-end trace gone, the classifier finds more of the single-end trace (single-end AUC 0.565 to 0.628 at 25 kb, with unchanged tracks) (section 5).
5. **Third fresh batch.** 4 of 5 pairs pass; 3 of 4 paired-end pairs pass. The fail (CTCF) is in track 3 with every strand rule and is not from the fix. No broad-mark paired-end pair met the selection rule (section 6).
6. **Extra checks.** Input controls: 0 of 3 pass with the recipe d, 1 of 3 with the reference d. Variable read length: track 2 passes on 3 of 3, and the pair passes on 1 of 3; the two histone fails are on the track 3 background ratio (section 7).

## 2. Cause test

**Claim tested** (`SOURCE_DETECTION.md` section 5.2). In paired-end data, the reference extends both mates of a fragment. The plus mate box and the minus mate box nearly coincide, so the counts move in steps of 2. The recipe draws the strand of each decoded read independently, so this coupling is lost.

**Method** (`scripts/matefix_cause.py`, `scripts/matefix_cause.sbatch`, array job 11710653; scoring `scripts/matefix_cause_score.py`, job 11710654, rerun on the Fir login node with a second classifier). Each arm changes one thing, starting from the true reads of the reference BAM:
1. `ref_indep`: the reference, but the strand of each read is drawn independently by the `localp1` rule. Only the coupling is removed.
2. `r1only`: read 1 of each fragment only, true strand, compared with half the fragments with both mates (the same number of reads). Coupling is removed with no strand error.
3. `t2like`: track 2 rebuilt from the true leftmost positions with the recipe. It must reproduce track 2.
4. `t2true`: as `t2like`, but every read keeps its true strand. It differs from `t2like` only in the strand.

The classifier is the main classifier of the source-detection test (normalized features, L2 logistic regression), trained on the other 21 main pairs. The second method is shrinkage linear discriminant analysis on the same features.

**Result** (`results/matefix_cause.tsv`; AUC at 2.5 kb / 25 kb windows; logistic regression, then LDA):

| pair | track 2 | `t2like` | `t2true` | `ref_indep` | `r1only` vs half | half vs half |
|---|---|---|---|---|---|---|
| SRX10976518 H3K27ac PE | 0.72 / 0.98 | 0.71 / 0.99 | 0.55 / 0.60 | 0.68 / 0.98 | 0.82 / 1.00 | 0.50 / 0.50 |
| SRX3322641 CTCF PE | 0.68 / 0.95 | 0.67 / 0.94 | 0.48 / 0.46 | 0.70 / 0.95 | 0.83 / 1.00 | 0.50 / 0.51 |
| SRX3322800 POLR2A PE | 0.75 / 0.81 | 0.75 / 0.81 | 0.71 / 0.72 | 0.59 / 0.71 | 0.75 / 0.95 | 0.50 / 0.50 |
| SRX7509294 CTCF SE (control) | 0.46 / 0.55 | 0.46 / 0.56 | 0.47 / 0.45 | 0.48 / 0.59 | n/a | 0.51 / 0.50 |

LDA gave the same picture on every row (largest difference 0.08, on SRX3322800 at 2.5 kb). Odd share at 25 kb, track 2 against the thinned reference: SRX10976518 0.535 against 0.411 (`t2true` 0.424); SRX3322641 0.564 against 0.468 (`t2true` 0.459). Zero share: 0.111 against 0.166 (`t2true` 0.163); 0.204 against 0.261 (`t2true` 0.257).

**Conclusion.** The claimed cause is confirmed for 2 of 3 paired-end pairs. First, removing the coupling from the true reference (`ref_indep`) reproduces the trace (AUC 0.95 to 0.98 at 25 kb). Second, giving the recipe the true strands (`t2true`) removes it (AUC 0.46 to 0.60), and the odd share and zero share return to the reference values. Third, the single-end control shows no trace in any arm. For SRX3322800 (POLR2A), the true strands remove only part of the trace (0.81 to 0.72 at 25 kb). This pair has a second cause that is not the strand. Its recipe d is 85 bp and its reference d is 100 bp (route B), which is the likely second cause; this was not tested further.

## 3. Design of the mate-aware decoder

**Constraint.** ChIP-Atlas coverage has no strand and no mate information. A decoded read at leftmost position l can only be paired with another decoded read by position.

**Candidates** (`scripts/recipe.py`: `extend_bins_pe`, kernel `_mate_pair`). Every candidate sweeps the decoded reads left to right and pairs a read at x with an open read at y when the implied fragment length x + L - y lies in a window [lo x d, hi x d]. The left read becomes a plus read, the right read a minus read. Reads that are not paired get the `localp1` draw. The candidates differ in:
- Pairing rule: `fifo` (the leftmost open read in the window first) or `near` (the open read whose implied fragment is closest to d first).
- Window: 0.5 to 2.0, 0.4 to 3.0, 0.75 to 1.5, 0.85 to 1.25 (times d).
- Gate: none; sign gate (a pair forms only when the `localp1` strand evidence agrees, P(+) of the left read >= 0.5 >= P(+) of the right read); sparse gate K (only reads with at most K reads of strand evidence in the two 51 bp `localp1` windows take part).
- `matebox`: every read gets one box of width d centred on its fragment, i.e. no strand at all.

**Measurement** (`scripts/matefix_dev.py`, `scripts/matefix_dev.sbatch`, `scripts/matefix_dev_summary.py`, `scripts/matefix_dev_score.py`). Five spent paired-end main pairs (SRX10976518, SRX3322469, SRX3322641, SRX3322800, SRX5457440), pilot chromosomes chr1, chr8, chr21, tracks 2 and 3, the recipe exactly as `build_pair.py` (the rebuilt `localp1` tracks were bit-equal to the stored arrays on every chromosome and both tracks). Jobs: 11711269 (round 1), 11712310 (round 2), 11714945 (round 3, with classifier features), classifier scoring on the Fir login node. Metrics: nMSE over the floor (pilot chromosomes), background ratio, odd share and zero share minus those of the reference at 25 kb, and the AUC of the main classifier (trained on the other 21 main pairs) against the thinned reference on the feature windows of the pilot chromosomes. A simulation with known fragments (`scripts/matefix_sim.py`) was used first to rule out designs.

Result (`results/matefix_design.tsv`, `results/matefix_dev_pairs.tsv`, `results/matefix_dev2_pairs.tsv`, `results/matefix_dev_auc.tsv`). Median over 5 pairs; nMSE over the floor as median (maximum); background ratio as median (minimum); AUC at 2.5 kb / 25 kb; pairs = pairs where the track meets the rule on the pilot chromosomes.

| candidate | track 3 nMSE/floor | track 3 bg | track 3 odd - ref | track 3 zero - ref | track 3 AUC | track 2 nMSE/floor | track 2 AUC | pairs (t3, t2) |
|---|---|---|---|---|---|---|---|---|
| `localp1` (frozen) | 0.48 (0.92) | 0.97 (0.95) | +0.051 | -0.054 | 0.68 / 0.84 | 0.20 (0.84) | 0.66 / 0.83 | 5, 5 |
| `matebox` | 0.67 (1.14) | 1.32 (1.25) | -0.414 | +0.096 | not scored | 0.44 (0.98) | not scored | 3, 3 |
| fifo 0.5-2.0, no gate | 0.69 (1.32) | 0.85 (0.83) | +0.003 | -0.049 | not scored | 0.86 (1.05) | not scored | 3, 4 |
| fifo 0.75-1.5, no gate | 0.68 (1.13) | 0.99 (0.92) | -0.010 | -0.025 | 0.39 / 0.37 | 0.44 (0.86) | 0.40 / 0.32 | 4, 5 |
| fifo 0.75-1.5, sign gate | 0.80 (2.79) | 1.09 (1.02) | +0.026 | -0.018 | not scored | 0.64 (2.84) | not scored | 4, 4 |
| fifo 0.5-2.0, sparse K=4 | 0.48 (0.92) | 0.90 (0.85) | +0.015 | -0.050 | 0.54 / 0.51 | 0.20 (0.84) | 0.52 / 0.46 | 5, 5 |
| fifo 0.5-2.0, sparse K=8 | 0.49 (0.92) | 0.86 (0.84) | +0.002 | -0.049 | 0.53 / 0.48 | 0.20 (0.85) | 0.51 / 0.44 | 5, 5 |
| **fifo 0.75-1.5, sparse K=2 (chosen)** | 0.48 (0.92) | 1.00 (0.95) | +0.038 | -0.027 | 0.55 / 0.56 | 0.20 (0.84) | 0.53 / 0.51 | 5, 5 |
| fifo 0.75-1.5, sparse K=4 | 0.49 (0.93) | 1.00 (0.94) | +0.006 | -0.025 | 0.48 / 0.40 | 0.20 (0.84) | 0.46 / 0.36 | 5, 5 |
| fifo 0.75-1.5, sparse K=8 | 0.48 (0.93) | 0.99 (0.93) | -0.008 | -0.025 | 0.42 / 0.36 | 0.20 (0.84) | 0.42 / 0.33 | 5, 5 |
| fifo 0.85-1.25, sparse K=8 | 0.48 (0.92) | 1.00 (0.96) | +0.031 | -0.028 | 0.51 / 0.60 | 0.20 (0.84) | 0.51 / 0.58 | 5, 5 |

The `near` rule gave the same numbers as `fifo` within 0.02 on every metric and setting tested (`results/matefix_design.tsv`).

**Choice: fifo, window 0.75 to 1.5, sparse gate K = 2.** Reasons:
1. Pairing without a gate or with the sign gate raised the nMSE in peaks (up to 2.8 times the floor) and failed the rule on 1 to 2 of 5 pairs. Inside peaks, many reads overlap, and position-based pairing makes wrong pairs. The sparse gate keeps peak reads on the `localp1` draw. All sparse-gated candidates kept the nMSE of `localp1` within 0.01 and met the rule on 5 of 5 pairs.
2. An AUC far below 0.5 is also a trace: the classifier then sees the opposite sign of the same features (fewer odd counts than the reference). The target is an AUC near 0.5, not the lowest AUC. With window 0.75 to 1.5, K = 4 and K = 8 overshoot (25 kb AUC 0.36 to 0.40). K = 2 is the candidate closest to 0.5 at both window sizes (0.55 / 0.56 on track 3; 0.53 / 0.51 on track 2).
3. With window 0.5 to 2.0, the background ratio fell to 0.84 to 0.86 (minimum), close to the 0.8 limit. With window 0.75 to 1.5, it stayed at 0.93 to 1.00.

The choice was made on the 5 development pairs and the pilot chromosomes only. The regression (section 4) and the source-detection rerun (section 5) use all chromosomes and all spent paired-end pairs, so they also test this choice.

## 4. Regression on the spent pairs

**Method** (`scripts/matefix_pair.sbatch`, array job 11717632; `scripts/summarize.py`, then `scripts/matefix_regress.py`; second method `scripts/verdict.py` then the standard-library script `scripts/fresh_side.py`). Genome-wide (chr1 to chr22, chrX), with the d tables, seeds and options of the earlier runs (`--knee-span`, the near-repeat mask), plus `--mate-aware`. Pairs: the 9 main paired-end pairs, the 3 Mint-ChIP-seq paired-end pairs, and 3 single-end pairs as a bit check (SRX213495, SRX6367365, SRX136977). "Before" is the earlier run (`results/fresh2_regress_metrics.tsv`, `results/fresh2_metrics.tsv`).

**Single-end decoding is bit-identical.** For the 3 single-end pairs, all 115 of 115 stored arrays (reference, two halves, track 2, track 3; every chromosome) were equal to the arrays of the source-detection build (`MF/npz/<SRX>.bitcheck.json`), and every deciding metric was equal (`results/matefix_regress.tsv`, column `deciding_metrics_equal`). The other 10 spent single-end main pairs were not rebuilt. Their code path did not change (`build_pair.py` calls the unchanged `extend_bins` when the layout is single-end), so they keep their earlier result. For the paired-end pairs, the reference and the two halves were also bit-equal (69 of 115 arrays); only tracks 2 and 3 changed.

**Result** (`results/matefix_regress.tsv`; nMSE over the floor and background ratio, before / after):

| pair | assay, layout | track 2 nMSE/floor | track 2 bg | track 3 nMSE/floor | track 3 bg | pair |
|---|---|---|---|---|---|---|
| SRX10976518 | H3K27ac PE | 0.146 / 0.146 | 0.940 / 0.962 | 0.185 / 0.184 | 0.981 / 1.004 | pass / pass |
| SRX24345799 | H3K27ac PE | 0.182 / 0.182 | 1.046 / 1.041 | 0.292 / 0.293 | 1.033 / 1.027 | pass / pass |
| SRX3322469 | H3K27ac PE | 0.378 / 0.378 | 0.957 / 0.997 | 0.564 / 0.563 | 1.044 / 1.086 | pass / pass |
| SRX3322641 | CTCF PE | 0.184 / 0.183 | 0.977 / 1.004 | 0.857 / 0.856 | 1.025 / 1.053 | pass / pass |
| SRX3322964 | CTCF PE | 0.185 / 0.185 | 0.946 / 0.947 | 0.400 / 0.400 | 1.138 / 1.139 | pass / pass |
| SRX3322800 | POLR2A PE | 0.719 / 0.719 | 0.878 / 0.879 | 0.533 / 0.533 | 1.226 / 1.226 | pass / pass |
| SRX5457440 | POLR2A PE | 0.196 / 0.196 | 1.060 / 1.059 | 0.651 / 0.657 | 1.271 / 1.269 | pass / pass |
| SRX3322195 | POLR2A PE | 0.089 / 0.089 | 0.986 / 0.974 | 0.362 / 0.360 | 1.131 / 1.120 | pass / pass |
| SRX13006714 | H3K4me1 PE | 0.084 / 0.084 | 1.016 / 1.011 | 0.434 / 0.432 | 1.137 / 1.132 | pass / pass |
| SRX11167171 | H3K36me3 PE, Mint | 0.480 / 0.478 | 1.036 / 1.098 | 0.668 / 0.666 | 1.158 / 1.226 | pass / pass |
| SRX11167263 | H3K27ac PE, Mint | 0.950 / 0.949 | 0.935 / 0.948 | 1.023 / 1.022 | 0.917 / 0.929 | fail / fail |
| SRX11159914 | H3K36me3 PE, Mint | 2.284 / 2.284 | 0.731 / 0.737 | 2.808 / 2.806 | 1.522 / 1.534 | fail / fail |
| SRX213495 | H3K27me3 SE | 0.354 / 0.354 | 1.074 / 1.074 | 0.376 / 0.376 | 1.119 / 1.119 | pass / pass |
| SRX6367365 | H3K4me3 SE | 0.931 / 0.931 | 1.017 / 1.017 | 0.904 / 0.904 | 1.034 / 1.034 | pass / pass |
| SRX136977 | H3K9me3 SE | 0.675 / 0.675 | 1.089 / 1.089 | 0.660 / 0.660 | 1.114 / 1.114 | pass / pass |

13 of 15 pairs passed before and 13 pass after. No pair that passed fails. The nMSE over the floor changed by at most 0.006 on any paired-end track. The background ratio rose by up to 0.068 (SRX11167171 track 3, 1.158 to 1.226); every ratio stayed inside 0.8 to 1.4 except on the pair that failed before. `fresh_side.py` agreed with `verdict.py` on all 15 pairs (`results/matefix_regress_side.tsv`).

**Share of reads paired** (`MF/npz/<SRX>.json`, key `mate`, track 2 with the recipe d): SRX10976518 0.46, SRX3322641 0.45, SRX3322469 0.45, SRX3322195 0.42, SRX3322964 0.37, SRX24345799 0.36, SRX13006714 0.26, SRX5457440 0.22, SRX11167171 0.22, SRX11159914 0.18, SRX11167263 0.08, SRX3322800 0.04. For SRX3322800 (POLR2A, read length 101), the recipe d is 85 bp, shorter than the read and than most fragments (BAM fragment length median 122 bp, quartiles 96 and 164; `results/matefix_dev2_pairs.tsv`). The window then holds implied fragments of 102 to 128 bp only, and the two strand-evidence windows sit 16 bp from the read, so few reads pass the sparse gate. This is a likely explanation; it was not tested. The fix does almost nothing for this pair. The low share of SRX11167263 (Mint-ChIP-seq, recipe d 115 bp) was not examined.

## 5. Source-detection test after the fix

**Method.** The code and the pair table of `SOURCE_DETECTION.md` did not change. Window features (`srcdet_features.py`, array job 11726462) were recomputed for the 12 rebuilt paired-end pairs from the new tracks (`MF/npz`). The 15 other pairs (single-end) kept their earlier feature files; their tracks are bit-identical (section 4). Then `srcdet_classify.py` ran on the 27 feature files (job 11728192, `scripts/matefix_srcdet.sbatch`; outputs `results/matefix_srcdet/`). `scripts/matefix_srcdet_compare.py` builds the before/after tables (`results/matefix_srcdet_auc.tsv`, `_chrom.tsv`, `_shares.tsv`). Second method: shrinkage LDA (rows `method = lda`) and the label-permutation null (`results/matefix_srcdet/srcdet_perm.tsv`).

**Result.** Median leave-one-pair-out AUC over the main pairs (9 paired-end, 13 single-end), normalized features, all windows, at 2.5 kb / 25 kb windows; and the whole-chromosome AUC:

| comparison | layout | before, windows | after, windows | before, chromosomes | after, chromosomes |
|---|---|---|---|---|---|
| main: track 3 vs thinned reference (logistic) | PE | 0.681 / 0.872 | **0.512 / 0.521** | 0.990 | **0.437** |
| main (LDA, second method) | PE | 0.651 / 0.880 | 0.507 / 0.473 | n/a | n/a |
| main: track 3 vs thinned reference (logistic) | SE | 0.528 / 0.565 | 0.548 / 0.628 | 0.715 | 0.741 |
| main (LDA, second method) | SE | 0.519 / 0.491 | 0.559 / 0.593 | n/a | n/a |
| control (b), conversion only: track 2 vs thinned reference | PE | 0.682 / 0.889 | 0.500 / 0.505 | 0.958 | 0.752 |
| control (b) | SE | 0.520 / 0.559 | 0.548 / 0.649 | 0.809 | 0.888 |
| control (c), pipeline: track 3 vs track 2 | PE | 0.530 / 0.580 | 0.534 / 0.574 | 0.813 | 0.836 |
| control (c) | SE | 0.519 / 0.542 | 0.518 / 0.541 | 0.705 | 0.711 |
| control (a): half vs half | all | 0.499 / 0.499 | 0.499 / 0.499 | 0.497 | 0.497 |

The label-permutation null gave median AUC 0.486 to 0.493 (2.5 kb) and 0.492 to 0.517 (25 kb) after the fix (3 permutations each, normalized features).

Odd share and zero share (mean over the 9 paired-end main pairs, 25 kb windows; `results/matefix_srcdet_shares.tsv`): odd share of track 3 0.551 before and 0.505 after, against 0.494 for the thinned reference; zero share 0.178 before and 0.201 after, against 0.224. At 2.5 kb: odd 0.538 to 0.504 (reference 0.494), zero 0.126 to 0.143 (reference 0.165). The excess odd share fell by 81% at 25 kb (0.057 to 0.011), and the zero deficit by 50% (0.046 to 0.023). A direct mean over the feature files (`MF/feat`, second method) gave the same four values at both window sizes. Track 3 still has a higher odd share than the reference on 5 of 9 pairs (8 of 9 before) and a lower zero share on 8 of 9 (9 of 9 before).

Per pair (25 kb windows, before to after): SRX10976518 0.98 to 0.67; SRX13006714 0.97 to 0.57; SRX3322641 0.95 to 0.56; SRX3322195 0.94 to 0.47; SRX3322964 0.87 to 0.45; SRX3322469 0.86 to 0.54; SRX3322800 0.76 to 0.44; SRX24345799 0.64 to 0.52; SRX5457440 0.55 to 0.46. The 3 Mint-ChIP-seq pairs (not main pairs) stayed detectable: 0.72 to 0.80 at 25 kb, 0.85 to 0.93 by chromosome.

**Reading.**
1. The paired-end trace is gone at the level the test can see. Paired-end AUC (0.512 / 0.521) is now at or below the single-end level (0.548 / 0.628 after; 0.528 / 0.565 before), and near the conversion-only control (b) (0.500 / 0.505). It is 0.012 / 0.016 above control (b), and 0.019 / 0.004 above the largest permutation median. The whole-chromosome AUC fell from 0.990 to 0.437.
2. The single-end AUC rose (0.565 to 0.628 at 25 kb) although no single-end track changed. The classifier is trained on all main pairs; with the paired-end trace gone, it fits the single-end trace (the loss of autocorrelation near one fragment length; the top features are now `acf3` and `acf7`, `results/matefix_srcdet/srcdet_importance.tsv`). The single-end trace is therefore larger than the earlier test showed. The fix did not cause it.
3. A residual paired-end trace remains in the zero share (half the deficit) and on SRX10976518 (0.67 at 25 kb).

## 6. Third fresh batch

**Order.** The revised recipe was written into `METHODS.md` section 3 (revision of 2026-12-19) before the draw. The pass rule did not change.

**Selection** (`scripts/select_pairs.py fresh3`, `CLASSES_FRESH3`, seed 20261219, run on the Fir login node; `results/matefix_fresh3_pairs.tsv`, `results/matefix_fresh3_select_log.tsv`). ENCODE-linked conventional ChIP-seq (Mint-ChIP-seq excluded), the FRESH2 rule (every FASTQ of the reference BAM carries an SRA run of the SRX, and the reference runs equal the SRX runs), every earlier pair and calibration experiment excluded, and the used cell types excluded. The table of pairs was rebuilt on Fir (`scripts/matefix_pairs_table.py`) because the earlier copy is on Solar, which was not connected. Check: `select_pairs.py verify` reproduced all 13 logged eligible counts of the first and second fresh batches exactly. Eligible and drawn:

| class | eligible | drawn |
|---|---|---|
| transcription factor PE, 2 draws | 34 | SRX3322772 (CTCF, PE 101), SRX5457523 (POLR2A, PE 76) |
| narrow mark PE, 2 draws | 19 | SRX3322717 (H3K27ac, PE 101), SRX3322164 (H3K27ac, PE 101) |
| broad mark PE, 2 draws | 10 | none: all 10 failed the FRESH2 rule (the BAM FASTQs carry no SRA run of the SRX, 2 of 2) |
| single-end control | 1,635 | SRX134745 (H3K4me3, SE 36) |

The batch therefore has 4 paired-end pairs, not 5 to 6, and no broad mark. The reference check (`scripts/fresh_refcheck.py`) found 0 reads from other FASTQs on all 5 pairs (`results/matefix_fresh3_refcheck.tsv`).

**d** (`results/matefix_fresh3_dtable.tsv`; route B job 11718052; reference d from `encode_fraglen.py pairs`, `results/matefix_fresh3_enc_fraglen.tsv`). Recipe d against reference d: SRX3322772 151 against 125 (route C: the stream stopped at 1,901,536 reads of read 1, under the 2,000,000 limit); SRX5457523 82 against 95; SRX3322717 346 against 360; SRX3322164 356 against 350; SRX134745 166 against 160 (route B for the last 4).

**Tracks and verdict** (download job 11718053, `scripts/matefix_download.sbatch`; build job 11721998, `scripts/matefix_pair.sbatch` with `--mate-aware`; `summarize.py`, `verdict.py`, then `fresh_side.py`; `results/matefix_fresh3_verdict.tsv`, `results/matefix_fresh3_side.tsv`, `results/matefix_fresh3_metrics.tsv`):

| pair | track 2 nMSE/floor, bg | track 3 nMSE/floor, bg | pair | share of reads paired (track 3) |
|---|---|---|---|---|
| SRX3322772 CTCF PE | 0.22, 1.08 | **4.26**, 1.01 | **fail** | 0.39 |
| SRX5457523 POLR2A PE | 0.43, 0.90 | 0.53, 1.23 | pass | 0.05 |
| SRX3322717 H3K27ac PE | 0.47, 0.99 | 0.53, 1.08 | pass | 0.28 |
| SRX3322164 H3K27ac PE | 0.63, 0.97 | 0.93, 0.94 | pass | 0.20 |
| SRX134745 H3K4me3 SE (no-change control) | 0.36, 1.13 | 0.38, 1.14 | pass | n/a |

**4 of 5 pairs pass; 3 of 4 paired-end pairs pass.** `fresh_side.py` agreed with `verdict.py` on all 5 pairs. Every track 2 passes.

**The fail is not from the mate fix.** On SRX3322772, track 3 is far from the reference with every strand rule, including the pre-fix rules that the build also computes: raw nMSE 14.0 (mate-aware `localp1`), 13.4 (`random`), 13.9 (`center`), against a floor of 2.77. The reference d does not rescue it (4.58x the floor). Track 2 from the same reference passes (0.22x). So the ChIP-Atlas bigWig differs from the ENCODE BAM in peak bins. This reference has almost no signal: the half-against-half Pearson correlation is 0.077 (0.40 to 0.98 on every other pair of this file and of section 4), and its floor nMSE is 2.77. The cause was not found.

**Source-detection score of the fresh pairs** (`scripts/matefix_fresh3_score.py`, run on the Fir login node; features job 11728386; classifier trained on all 22 main pairs after the fix; `results/matefix_fresh3_srcdet.tsv`). AUC at 2.5 kb / 25 kb, logistic regression (LDA):

| pair | main: track 3 vs thinned reference | control (b): track 2 vs thinned reference |
|---|---|---|
| SRX3322772 CTCF PE | 0.51 / 0.78 (0.53 / 0.64) | 0.51 / 0.74 |
| SRX5457523 POLR2A PE | 0.86 / 0.92 (0.71 / 0.70) | 0.85 / 0.89 |
| SRX3322717 H3K27ac PE | 0.55 / 0.56 (0.55 / 0.57) | 0.55 / 0.57 |
| SRX3322164 H3K27ac PE | 0.49 / 0.53 (0.50 / 0.51) | 0.47 / 0.49 |
| SRX134745 H3K4me3 SE | 0.61 / 0.78 (0.56 / 0.61) | 0.61 / 0.79 |

The two H3K27ac pairs are near 0.5. SRX5457523 (POLR2A) stays detectable; its recipe d (82 bp) is close to its read length (76 bp), and only 5% of its reads were paired, as for the spent POLR2A pair SRX3322800 (section 4). SRX3322772 (CTCF) has the opposite sign of the old trace: its odd share is below the reference (0.488 against 0.519 at 25 kb). The single-end control shows the single-end trace (section 5). There is no "before" score for these pairs, because they were built only with the revised recipe.


## 7. Two extra checks (not part of the paired-end verdict)

### 7.1 Input controls

**Selection** (`scripts/select_pairs.py control`, seed 20261219, the FRESH2 rule: reference runs equal the SRX runs; all earlier pairs and the third fresh batch excluded; `results/matefix_control_pairs.tsv`, `results/matefix_control_select_log.tsv`). Eligible: 576 single-end and 590 paired-end ENCODE-linked control experiments. Drawn: SRX3322735 (SE 50), SRX10478470 (SE 75), SRX16499314 (PE 101), all K562. The reference check found 0 reads from other FASTQs on all 3.

**d.** ENCODE has no `estimated_fragment_len` for control BAMs (`encode_fraglen.py pairs` returned none for all 3). So the reference d is the strand cross-correlation of the BAM in `build_pair.py`, as for the experiments without an ENCODE BAM (`HELDOUT_CAONLY.md`): 59, 170 and 177 bp. The recipe d came from route C for all 3, because the route B streams failed (the European Nucleotide Archive returned an error page; 0 reads of read 1). Route C gave the group median 150 bp. The oracle rows use the reference d on both sides.

**Result** (`results/matefix_control_side.tsv`, `results/matefix_control_metrics.tsv`; job 11720113; `fresh_side.py` agreed with `verdict.py` on all 3):

| pair | track 2 nMSE/floor, bg | track 3 nMSE/floor, bg | pair | oracle d: track 2, track 3 | pair, oracle d |
|---|---|---|---|---|---|
| SRX3322735 SE 50 (reference d 59) | 7.62, 1.61 | 0.44, 0.65 | fail | 0.18, 1.04; 0.18, 1.06 | pass |
| SRX10478470 SE 75 (reference d 170) | 1.19, 1.14 | 0.91, 1.25 | fail | 1.03, 1.17; 0.84, 1.13 | fail |
| SRX16499314 PE 101 (reference d 177) | 0.27, 0.88 | 1.45, 1.01 | fail | 0.09, 1.00; 1.28, 0.97 | fail |

0 of 3 controls pass with the recipe d, and 1 of 3 with the reference d. Facts that limit this check:
1. A control has almost no peaks, so the nMSE in peak bins rests on few bins (3,116 peak bins for SRX10478470; 55,459 and 283,965 for the others) and is noisy.
2. The reference d of SRX3322735 (59 bp) is near the lower search bound. An input has no fragment peak in its cross-correlation, so this d is likely a failed estimate, as for SRX7267241 in `HELDOUT_CAONLY.md`. The fail of this pair comes from d (the oracle passes).
3. SRX16499314 fails on track 3 also with the oracle d (1.28x the floor) while its track 2 passes (0.09x). The cause was not examined.

### 7.2 Strongly variable read length

**Selection** (`results/matefix_varlen_pairs.tsv`, from `results/fresh2_kept_readlength.tsv`). Three kept ChIP-Atlas single-end experiments whose runs have different read lengths: SRX9350345 (H3K4me3; runs of mean length 49 and 96 bp), SRX9350346 (H3K27ac; same design), SRX4001804 (POLR2A; 3 runs). The reference is our own alignment of all runs of the SRX (`scripts/matefix_align.sbatch`, job 11715429; the pipeline of `HELDOUT_CAONLY.md`: fastp, bowtie2, MAPQ >= 30, duplicates removed). The first alignment job (11712927) used only the first run of each multi-run experiment because of a loop bug; it was cancelled and its BAMs were set aside. The recipe d is route C for all 3 (the streams stopped early: 0.11 to 1.50 million reads of read 1; `results/matefix_varlen_dtable.tsv`): 263, 205 and 132 bp. The reference d is the cross-correlation of our BAM: 160, 148 and 143 bp. These pairs are single-end, so the mate fix does not touch them.

**Result** (`results/matefix_varlen_side.tsv`, `results/matefix_varlen_metrics.tsv`; job 11720641; `fresh_side.py` agreed with `verdict.py` on all 3):

| pair | knee L | track 2 nMSE/floor, bg | track 3 nMSE/floor, bg | track 3 reads / reference reads | pair | pair, oracle d |
|---|---|---|---|---|---|---|
| SRX4001804 POLR2A | 84 | 0.44, 0.94 | 0.33, 1.00 | 1.10 | pass | pass |
| SRX9350345 H3K4me3 | 100 | 0.97, 1.16 | 0.62, 0.51 | 1.61 | fail | fail |
| SRX9350346 H3K27ac | 100 | 0.44, 1.17 | 0.58, 0.63 | 1.59 | fail | fail |

The knee rule handled the mixed read lengths: track 2 decoded 0.990 to 0.995 reads per true read, and track 2 passed on all 3. Track 3 failed only on the background ratio (0.51 and 0.63) for the two histone experiments; its nMSE was under the floor. These two bigWigs carry 1.6 times the reads of our reference (`t3_reads_over_ref_reads`), against 1.10 for SRX4001804 and 1.14 to 1.16 for the controls. The fresh pair SRX5457523 has a similar gap (1.40) and a background ratio of 1.23, so the depth gap alone does not explain the low ratio. The cause was not found.

## 8. Files, edits and decisions

**Edits to existing scripts.**
- `scripts/recipe.py`: new `MATE_RULES`, `MATE_DEFAULT` (rule fifo, lo_f 0.75, hi_f 1.5, gate 2, sparse_k 2), numba kernel `_mate_pair`, `mate_window`, `extend_bins_pe`. `local_plus_share` gained the argument `counts=False` (returns the evidence count when true); its default output is unchanged. `extend_bins` is unchanged.
- `scripts/build_pair.py`: new flag `--mate-aware`. When it is set and the pair is paired-end ChIP-seq, variant `localp1` of tracks 2 and 3 calls `extend_bins_pe` with `MATE_DEFAULT`; the pair counts go to the JSON (`mate_aware`, and `mate` per chromosome). All other calls of `extend_bins` are unchanged.
- `scripts/select_pairs.py`: modes `verify`, `fresh3` and `control`; `CLASSES_FRESH3`, `CLASSES_CONTROL`; `load_excluded`. Modes `fresh` and `fresh2` are unchanged.

**New scripts** (`scripts/`): `matefix_cause.py`, `matefix_cause.sbatch`, `matefix_cause_score.py`, `matefix_cause_score.sbatch`, `matefix_sim.py`, `matefix_dev.py`, `matefix_dev.sbatch`, `matefix_dev_summary.py`, `matefix_dev_score.py`, `matefix_dev_score.sbatch`, `matefix_pairs_table.py`, `matefix_pair.sbatch`, `matefix_regress.py`, `matefix_srcdet.sbatch`, `matefix_srcdet_compare.py`, `matefix_download.sbatch`, `matefix_align.sbatch`, `matefix_fresh3_score.py`.

**Results** (`results/`): `matefix_cause.tsv`, `matefix_design.tsv`, `matefix_dev_pairs.tsv`, `matefix_dev2_pairs.tsv`, `matefix_dev_summary.tsv`, `matefix_dev2_summary.tsv`, `matefix_dev_auc.tsv`, `matefix_regress*.tsv`, `matefix_srcdet_*.tsv`, `matefix_srcdet/` (outputs of `srcdet_classify.py`; `srcdet_effect_pairs.tsv.gz` compressed to stay under 1 MB), `matefix_fresh3_*.tsv`, `matefix_control_*.tsv`, `matefix_varlen_*.tsv`. Arrays and BAMs stay on Fir under MF.

**Jobs** (Fir): cause 11710653, 11710654; design 11711269, 11712310, 11714945; regression 11717632; features 11726462; classifier 11728192; variable-length alignment 11712927 (cancelled, loop bug), 11715429; route B 11715483, 11718052, 11718112; downloads 11718053, 11718115; builds 11720113 (controls), 11720641 (variable length), 11721998 (third fresh batch); features 11728386. Cancelled before use: 11714907, 11714946, 11716640.

**Decisions made in this task** (2026-12-19):
1. Design choice by the AUC closest to 0.5 on both window sizes, with the nMSE and the rule held, not by the lowest AUC. Reason: an AUC far below 0.5 is also a detectable trace.
2. The 10 spent single-end main pairs that were not rebuilt keep their earlier result. Reason: their code path did not change, and 3 rebuilt single-end pairs were bit-identical on 115 of 115 arrays.
3. The broad-mark paired-end class of the third fresh batch stayed empty, and no other class replaced it. Reason: adding a class after seeing the draw changes the selection rule.
4. Failed or short route B streams went to route C, as the recipe says (third fresh batch SRX3322772; all controls; all variable-length experiments). No stream was rerun. Reason: the recipe is frozen, including its fallback.
5. Control reference d from the cross-correlation of the BAM, because ENCODE has no fragment length for control BAMs; oracle rows reported.
6. The table of all pairs was rebuilt on Fir from the survey and experimentList.tab, because Solar was not connected; verified by 13 of 13 logged counts.
7. The cause-test and design scores used the classifier of the source-detection test, trained leave-one-pair-out on the other 21 main pairs; the third fresh batch used the classifier trained on all 22. Second method: shrinkage LDA.

## 9. What was not checked

- The 10 spent single-end main pairs were not rebuilt (decision 2).
- A broad-mark paired-end pair in the fresh batch (none met the rule).
- The second cause of the POLR2A trace. With a recipe d close to the read length (SRX3322800, SRX5457523), few reads pair, and the fix does almost nothing. The d mismatch is the likely cause; it was not tested.
- The cause of the track 3 fail of SRX3322772 (CTCF), of the control fails, and of the low track 3 background ratio of the two variable-length histone experiments.
- Route B streams failed or stopped early for 7 experiments (the archive returned an error page or closed the stream). Up to 8 streams ran at once, but the 3 variable-length streams ran alone and also stopped early. The cause was not checked.
- The design was chosen on 5 pairs and 3 pilot chromosomes. The fresh batch tests it on 4 new paired-end pairs only.
- The stand-alone CLI of `recipe.py` does not apply the mate fix.
- The single-end trace that the classifier now finds (section 5) was not examined.
- ATAC-seq and DNase-seq: out of scope; their path is unchanged.
