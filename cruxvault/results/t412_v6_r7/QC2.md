# Generator version 6, round 7: covariate-effect repairs (QC v2, D40 gate)

Sets (Solar `/project/compbio-lab/mfa76/t412/synth/<set>`): chr21 only, 18 cells, 2 views, 3 extra assays per cell, arms depth0.50/0.25/0.125, mapq0, nodedup, crop36, crop50, allocation `tools/t412/fits/allocation.json`, seeds 1, 6 and 11 (v6_r7, v6_r7_s6, v6_r7_s11). Priors: `tools/t412/priors_v6_r7.json` (make_priors.py). The default is round 6 without the DNase-seq library field. The fitted field stays on H3K4me1 and chipseq-control (LIBVAR=fitted, library.var_only). The covariate-effect repairs below are added. Scoring used the committed checks at code e3588597: the count model, the v1 effects check (`tools/t412/fits/effects_ref.json`, unchanged since 669d4844), the set-level check, and the D40 gate. The D40 gate passes a set when at most 2 of 8 high-weight assays fail at alpha 0.10. Its floor is q 0.00 (`cruxvault/results/t412_qc2_floor2/qc2_calibration.json`), and no wired covariate component may fail. Round 6 is shown under the same D40 bar (C13g rescore, `../t412_qc2_floor2/rescore.json`). Slurm jobs: 513587 (diagnosis; failed in its summary step, my bug), 513588 (diagnosis rerun), 513590, 513591, 513592 (sets). Cost: 17.6 CPU-h (`sacct -j 513587,513588,513590,513591,513592 -X -o cputimeraw`).

## Diagnosis before the change (job 513588, diag_summary.json)

Each failing effect was compared with its real reference before any generator change.

- **Depth.** I scored the round-6 pairs with the unchanged scorer (`score_values`), split by the parent's run type. Single-end parents failed 0 of 34 statistics in broad histone, narrow histone and control at depth0.50, in all 3 seeds. Paired-end parents failed 16, 13-14 and 18-20 of 34. The real train depth pairs of broad and narrow histone are single-end only (198 and 357 pairs; 0 paired-end). The control has 6 paired-end pairs of 105. The paired-end depth fails of broad and narrow histone are therefore a reference gap: their pairs have no real reference. The generator was not at fault. Fragment thinning of paired-end views lowers the pseudocount log ratio against the per-read null (Jensen). This matches the real paired-end ATAC arms (test `test_atac_thinning_drops_both_cuts_of_a_fragment`).
- **Dedup (nodedup arm).** The round-6 arm put about 3 times the real signal-dependent duplicate excess into the top signal strata (narrow lr_sig_11 0.28 vs real median 0.080; ATAC 0.84 vs 0.022). Its duplicate exponent had been fitted without the depth-matched null (D4). The excess raised acf at every lag; the real nodedup views lower it. The dedup cap on the base stays off (C21). The repair acts on the nodedup arm only, so the base tracks and the count model are not touched.
- **MAPQ-0.** The lost reads had no GC dependence. Synthetic d_gc_slope was about 0; the real range is DNase [0.30, 0.99] and broad [0.16, 0.84]. Real MAPQ-0 extra reads rise from about 0.4-0.7 to about 1.2-1.7 of the mean share from the lowest to the high GC deciles. The round-6 synthetic profile was flat or reversed.
- **Read length.** 0-3 of 34 statistics fail. Real crop views have 0.09-0.3 % of their reads in bins where the parent is zero (shorter reads align where longer ones failed). The synthetic crop is a strict subset of the base and has 0 %. I made no repair, because the gain process was not measured well enough to wire.

## Repairs (fits_r7.json, fit_r7.py; EIC train data only, fixed before any round-7 set)

1. **Dedup.** The duplicate weight is w = (1 - a) + a (rate / mean)^e, with a rate-weighted mean of 1 (`dup.mix.<class>` = a, `dup.<class>.signal_exp` = e). It was fitted by least squares to the real train medians of the depth-null-corrected log ratio per signal stratum (strata 4-11). The round-6 synthetic medians were used only to map the local rate to the strata. Fits: narrow e 0.95, a 0.21 (119 real pairs); broad 0.60, 0.35 (66); ATAC 0.75, 0.15 (4); DNase 1.35, 0.99 (16). PCR copies per molecule are NB with size k from real PBC2 (1/k = PBC2 - 1/r, `dup.cluster_size.<class>`): ATAC k 0.105 (PBC2 19.4, 4 pairs) and broad 0.50 (PBC2 14.3, 14 pairs). For narrow histone, PBC2 4.45 < 1/r = 7.1 implies no valid NB, so it keeps Poisson copies. DNase records no PBC2. The control fit sits at the grid edge (e 2.5), so it is weak, and the control keeps its round-6 keys.
2. **MAPQ-0 GC weights.** `map.q0_gc.<class>.<decile>` = real share / round-6 synthetic share of the extra reads per GC decile (35-119 real pairs per class, 108-488 synthetic). The weights are renormalized so the lost-read total per chromosome is unchanged. ATAC has no real MAPQ-0 pairs and is unchanged.
3. **Depth arms.** `arms.depth_pe.<class>` = 0 for broad and narrow histone only, where the real depth reference has no paired-end pair (the rule of crop_applies for the crop arms). The control and ATAC keep their paired-end depth arms, because real paired-end pairs exist for them.

New keys are added in `synthgen.py`. Without them, the round-6 output is bit-exact (`test_round7_neutral_keys_are_bit_exact`; the version-5 digests also pass).

## Result
| set | gate | high-weight assays failing | failing assays | failed components | failing (assay, statistic) pairs |
|---|---|---|---|---|---|
| v6_r6 | fail | 5 | DNase-seq, H3K36me3, H3K4me1, H3K9me3, chipseq-control | depth, dedup, mapq, readlen | 17 |
| v6_r6_s6 | fail | 6 | DNase-seq, H3K36me3, H3K4me1, H3K4me3, H3K9me3, chipseq-control | depth, dedup, mapq, readlen | 18 |
| v6_r6_s11 | fail | 5 | DNase-seq, H3K36me3, H3K4me3, H3K9me3, chipseq-control | depth, dedup, mapq, readlen | 14 |
| v6_r7 | fail | 4 | DNase-seq, H3K36me3, H3K9me3, chipseq-control | depth, dedup, mapq, readlen | 9 |
| v6_r7_s6 | fail | 6 | DNase-seq, H3K36me3, H3K4me1, H3K4me3, H3K9me3, chipseq-control | depth, dedup, mapq, readlen | 13 |
| v6_r7_s11 | fail | 3 | DNase-seq, H3K9me3, chipseq-control | depth, dedup, mapq, readlen | 6 |

Covariate effects: failing statistics of the testable ones, per key and class (n.t. = not testable).

| key | class | v6_r6 | v6_r6_s6 | v6_r6_s11 | v6_r7 | v6_r7_s6 | v6_r7_s11 |
|---|---|---|---|---|---|---|---|
| depth0.50 | accessibility_atac | 9/34 | 5/34 | 8/34 | 11/34 | 13/34 | 13/34 |
| depth0.50 | accessibility_dnase | 0/34 | 0/34 | 0/34 | 0/34 | 0/34 | 0/34 |
| depth0.50 | broad_histone | 10/34 | 11/34 | 9/34 | 0/34 | 0/34 | 0/34 |
| depth0.50 | control | 12/34 | 14/34 | 12/34 | 12/34 | 14/34 | 12/34 |
| depth0.50 | narrow_histone | 10/34 | 9/34 | 10/34 | 0/34 | 0/34 | 0/34 |
| depth0.25 | accessibility_atac | 7/34 | 4/34 | 8/34 | 12/34 | 12/34 | 9/34 |
| depth0.25 | accessibility_dnase | 1/34 | 1/34 | 1/34 | 1/34 | 0/34 | 0/34 |
| depth0.25 | broad_histone | 12/34 | 12/34 | 11/34 | 0/34 | 0/34 | 0/34 |
| depth0.25 | control | 10/34 | 12/34 | 11/34 | 10/34 | 12/34 | 11/34 |
| depth0.25 | narrow_histone | 9/34 | 8/34 | 9/34 | 0/34 | 0/34 | 0/34 |
| depth0.125 | accessibility_atac | 11/34 | 12/34 | 9/34 | 11/34 | 16/34 | 7/34 |
| depth0.125 | accessibility_dnase | 2/34 | 1/34 | 1/34 | 0/34 | 0/34 | 0/34 |
| depth0.125 | broad_histone | 13/34 | 13/34 | 13/34 | 0/34 | 0/34 | 0/34 |
| depth0.125 | control | 11/34 | 11/34 | 9/34 | 10/34 | 12/34 | 9/34 |
| depth0.125 | narrow_histone | 11/34 | 8/34 | 10/34 | 0/34 | 0/34 | 0/34 |
| nodedup | accessibility_atac | 25/34 | 26/34 | 22/34 | 7/34 | 11/34 | 9/34 |
| nodedup | accessibility_dnase | 3/34 | 2/34 | 1/34 | 2/34 | 1/34 | 1/34 |
| nodedup | broad_histone | 5/34 | 5/34 | 5/34 | 0/34 | 0/34 | 0/34 |
| nodedup | control | 6/34 | 6/34 | 6/34 | 6/34 | 6/34 | 6/34 |
| nodedup | narrow_histone | 3/34 | 3/34 | 4/34 | 0/34 | 0/34 | 0/34 |
| mapq0 | accessibility_dnase | 5/34 | 3/34 | 4/34 | 2/34 | 1/34 | 1/34 |
| mapq0 | broad_histone | 1/34 | 1/34 | 1/34 | 0/34 | 0/34 | 0/34 |
| mapq0 | control | 1/34 | 2/34 | 2/34 | 1/34 | 1/34 | 2/34 |
| mapq0 | narrow_histone | 0/34 | 0/34 | 0/34 | 0/34 | 0/34 | 0/34 |
| readlen | broad_histone | 3/34 | 2/34 | 0/34 | 1/34 | 1/34 | 0/34 |
| readlen | narrow_histone | 2/34 | 3/34 | 2/34 | 2/34 | 3/34 | 1/34 |

| key | status | v6_r6 | v6_r6_s6 | v6_r6_s11 | v6_r7 | v6_r7_s6 | v6_r7_s11 |
|---|---|---|---|---|---|---|---|
| depth0.50 | status | fail | fail | fail | fail | fail | fail |
| depth0.25 | status | fail | fail | fail | fail | fail | fail |
| depth0.125 | status | fail | fail | fail | fail | fail | fail |
| nodedup | status | fail | fail | fail | fail | fail | fail |
| mapq0 | status | fail | fail | fail | fail | fail | fail |
| readlen | status | fail | fail | fail | fail | fail | fail |

Target statistics (synthetic median per set; real 5-95 % range of the v1 reference).

| key | class | statistic | real range | v6_r6 | v6_r6_s6 | v6_r6_s11 | v6_r7 | v6_r7_s6 | v6_r7_s11 |
|---|---|---|---|---|---|---|---|---|---|
| nodedup | narrow_histone | lr_sig_11 | [-0.0123, 0.283] | 0.278 | 0.264 | 0.284 | 0.0805 | 0.0763 | 0.0833 |
| nodedup | narrow_histone | d_acf_10kb | [-0.031, -0.00103] | 0.00058 | -4.32e-05 | 0.000221 | -0.00192 | -0.0017 | -0.0019 |
| nodedup | broad_histone | d_acf_1kb | [-0.0428, 0.00262] | 0.00602 | 0.00575 | 0.0052 | -0.00071 | -0.000875 | -0.000693 |
| nodedup | accessibility_atac | lr_sig_11 | [0.0131, 0.0767] | 0.887 | 0.604 | 0.836 | 0.0482 | 0.0518 | 0.0537 |
| nodedup | accessibility_atac | d_top1_share | [0.000838, 0.00818] | 0.0578 | 0.0602 | 0.0618 | 0.00397 | 0.0047 | 0.00488 |
| nodedup | control | d_acf_25bp | [-0.00176, -1.39e-05] | 0.000463 | 0.000348 | 0.000369 | 0.000475 | 0.000349 | 0.000384 |
| mapq0 | accessibility_dnase | d_gc_slope | [0.302, 0.991] | -0.00548 | -0.0122 | -0.0583 | 0.369 | 0.394 | 0.435 |
| mapq0 | broad_histone | d_gc_slope | [0.163, 0.835] | -0.051 | -0.0356 | -0.0833 | 0.282 | 0.236 | 0.206 |
| depth0.50 | narrow_histone | lr_sig_8 | [-0.00773, 0.00934] | -0.0601 | -0.0259 | -0.0437 | -0.000128 | 0.000593 | 0.000178 |
| depth0.50 | control | lr_map_2 | [-0.0127, 0.00521] | -0.042 | -0.0435 | -0.0357 | -0.0417 | -0.0491 | -0.0368 |

Count model: 7 of 8 high-weight assays pass in each round-7 seed (round 6: 7, 7, 8).

## Round 7 against round 6 (3 seeds each; seed spread = max - min)

- **Covariate effects, per class (the target of this round).** These are the effects that changed beyond the 3-seed spread, as failing statistics of 34 per class:
  - depth, broad and narrow histone: 9-13 fell to 0 at all three fractions (round-6 spread 0-5).
  - nodedup: ATAC 22-26 fell to 7-11 (spread 4); broad 5 fell to 0; narrow 3-4 fell to 0.
  - mapq0: DNase 3-5 fell to 1-2 (round-6 spread 2; borderline); broad 1 fell to 0.
  - The target medians moved inside the real ranges. For example, nodedup narrow lr_sig_11 went 0.26-0.28 to 0.076-0.083 (real median 0.080), and mapq0 DNase d_gc_slope went -0.06 to -0.01 to 0.37-0.44 (real range [0.30, 0.99]).
  - Unchanged: control depth 9-14 (paired-end control views, with a real reference of 6 paired-end pairs in 105); control nodedup 6 (round-6 keys kept); read length 0-3.
  - ATAC depth went 5-9 to 7-16. ATAC has 4-5 synthetic and 4 real pairs, and the round-6 spread was 4, so this is within noise.
- **Every covariate component still fails** in every seed (depth, dedup, mapq, readlen). Each key still has at least one class that fails: control depth, ATAC and control dedup, DNase and control MAPQ-0, and narrow and broad read length.
- **High-weight assays failing:** round 7: 4, 6, 3 (mean 4.3, spread 3); round 6: 5, 6, 5 (mean 5.3, spread 1). The change of -1.0 is within the round-7 seed spread. Failing (assay, statistic) pairs: round 7: 9, 13, 6 (mean 9.3); round 6: 17, 18, 14 (mean 16.3; spread 4). The change of -7.0 is beyond both spreads. Dropping the DNase field removed the DNase acf and 1 kb Pearson failures of round 6 in 2 of 3 seeds. DNase top1_share is now too low again, in 3 of 3 seeds. That was the round-5 failure, which the field had fixed.

## Known limits

- The dedup and MAPQ-0 fits use the same real train pairs that set the v1 effects reference bands. A pass of those classes is therefore not independent of the fit; only the val-pair calibration of the check is independent.
- The ATAC fits rest on 4 real pairs. The control dedup fit is weak and was not applied.
- `arms.depth_pe` removes the paired-end histone depth arms from the synthetic sets (fewer depth-augmentation views for training). It is reversible by key.

Gate: fail
