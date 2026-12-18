# Diagnosis of the held-out failures, and the revised recipe

Written 2026-12-17. Paths are relative to `cruxvault/INSTRUCTIONS/Epi4D/conversion_check/`. The pass rule is the frozen rule of `../VISION.md` section 7. It was not changed, and the deciding rows are still `t2_localp1_assay` and `t3_localp1_assay@mm`. Solar work folder: `/project/compbio-lab/mfa76/epi4d_conversion/` (call this `S`). Fir work folder: `/scratch/mforooz/epi4d_caonly/` (call this `F`).

**Spent data.** The 8 development pairs, the 5 ENCODE-linked held-out pairs and the 5 ChIP-Atlas-only held-out experiments are spent. All of them were used freely for the diagnosis and for the choice of the fix. Their before/after numbers (section 5) therefore do not test the fix. Only the fresh batch (section 6) tests it.

**Scope (PI, 2026-12-17).** ATAC-seq and DNase-seq are out of scope. Their failure is accepted, and they go through FASTQ alignment. This document covers ChIP-seq only.

## 1. Summary

1. **Cause of the two ENCODE-linked held-out failures (CTCF paired-end 101 bp, H3K9me3 single-end 51 bp).** ChIP-Atlas keeps reads with mapping quality (MAPQ) below 30, and ENCODE drops them. These reads pile up in a few repeat regions (pericentromeric satellites). An emulation of the ChIP-Atlas read set from ENCODE's unfiltered BAM reproduced each failure, and the MAPQ >= 30 filter alone removed it (section 2).
2. **Fix.** A near-repeat mask, built once per read length from a bowtie2 simulation of the genome, drops decoded reads that start in it (section 3.1). Genome-wide, both failures now pass: CTCF track 3 went from 2.48x to 0.92x its floor, and H3K9me3 from 1.04x to 0.53x.
3. **Spent pairs, before and after (section 5).** 10 of 14 ChIP-seq pairs pass, against 9 before. The fix gained 2 pairs and lost 1 (CTCF single-end: background variance/mean 1.38 before, 1.45 after, band 0.8 to 1.4).
4. **Remaining failures.** Three of the four remaining failures are fragment-length failures: with the reference's own d, all three pass with the mask. The fourth (H3K9me3 single-end 36 bp, ChIP-Atlas-only) is a failed reference estimate, not a recipe failure. The fragment length now belongs to a separate agent (`FRAGLEN.md`).
5. **Fresh held-out batch.** Not drawn. The coordinator holds it until the fragment-length method is ready, so that one combined recipe is tested once.

## 2. Cause of each held-out failure

Four ChIP-seq experiments failed the frozen rule. Two have one cause (reads with a low mapping quality). One has a fragment-length cause, and one a reference cause.

### 2.1 CTCF, paired-end 101 bp (SRX3322641, ENCODE-linked)

Before: `t3_localp1_assay@mm` nMSE 0.1612 against the floor 0.0649 (2.48x), background variance/mean 1.403 (`results/metrics_heldout.tsv`). Track 2 passed (0.0567, 0.87x).

**Cause: ChIP-Atlas keeps reads with MAPQ < 30, and ENCODE drops them.** MAPQ is the aligner's mapping quality, i.e. its confidence that the reported position is the true origin. ChIP-Atlas v1 runs no MAPQ filter. ENCODE keeps MAPQ >= 30 only.

Measurements:
1. The error sits in a few regions. Genome-wide, the top 1% of peak regions hold 91% of the track 3 squared error, against 20% for the floor (`results/diag_where.tsv`). Chromosome 16 alone has nMSE 3.0 against a floor of 0.063. The largest region is chr16:46,389,650-46,390,900, a pericentromeric satellite. It holds 33% of the error; there, track 3 reaches 6,071 against a reference maximum of 2,130.
2. In the ENCODE unfiltered BAM (ENCFF281KTZ, all aligned reads before the ENCODE filters), 66% to 98% of the reads in the 12 largest error regions have MAPQ < 30 (`results/top_regions_gw.tsv`).
3. Second method: an emulation of the ChIP-Atlas read set. We took the ENCODE unfiltered BAM, applied the ChIP-Atlas filters (duplicate removal only), and passed the reads through the same coverage and recipe (`scripts/diag_unf.py`, chr1, chr8, chr21). The emulation reproduced the bigWig: 4,354,018 decoded reads against 4,360,167 from the bigWig on chr1, and nMSE 0.0425 against 0.0470 for the bigWig. Adding the ENCODE filter MAPQ >= 30 to the emulation gave nMSE 0.0064 and background variance/mean 0.946 (floor 0.0646). So the MAPQ filter alone accounts for the gap between track 3 and track 2.

Ruled out, genome-wide (`results/diag_gw.tsv`): the decoder, the mixed read spans (read 1 is 100 bp and read 2 is 102 bp in the FASTQ; a range decoder gave the same reads), the local strand rule, and the counting of both mates. Track 2 pushed through `@mm` (nMSE 0.0057), true read positions with the recipe strand (0.0056), and spans mixed 100/102 (0.0062) are all far below the floor.

### 2.2 H3K9me3, single-end 51 bp (SRX2410031, ENCODE-linked)

Before: `t3_localp1_assay@mm` nMSE 1.316 against the floor 1.268 (1.04x). Track 2 passed (0.408).

**Cause: the same as in section 2.1.** Genome-wide, the top 1% of peak regions hold 69% of the error (floor 15%). The chromosomes with the largest error are chr4 (nMSE 11.1), chr21 (9.1) and chr16 (7.6), against floors of 1.1 to 2.2. In the 12 largest error regions, 59% to 93% of the unfiltered reads have MAPQ < 30. The emulation (chr1, chr8, chr21) gave nMSE 1.298 without the MAPQ filter (bigWig 1.347) and 0.443 with it (floor 1.413).

### 2.3 H3K9me3, single-end 36 bp (SRX7267241, ChIP-Atlas-only)

This is a failure of the reference, not of the recipe. This experiment has no ENCODE BAM, so its reference fragment length came from our own strand cross-correlation. That estimate hit its lower search bound (50 bp). With the reference's own d on both sides, both tracks pass (`HELDOUT_CAONLY.md`). No recipe can predict a failed estimate. The revised recipe still fails this experiment, as expected (section 5).

### 2.4 H3K4me3, single-end 51 bp (SRX6367365, ChIP-Atlas-only)

**Cause: one fragment length per target.** The reference d was 255 bp, and the recipe used the H3K4me3 median, 200 bp. The track 2 mass ratio was 0.777, which equals 200 / 255. The mask cannot fix this; the fragment-length work (section 3.2) can.

## 3. The fix

The revised recipe has one change, the near-repeat mask (section 3.1). The full recipe is in `METHODS.md` section 3.

### 3.1 Near-repeat mask (step 4b)

A decoded read whose leftmost base lies in the near-repeat mask is dropped. The mask is a property of the genome and the read length only. It needs no data from the experiment.

How the mask is made (`scripts/mapq_sim.sbatch`, `scripts/xs_mask.py`, Fir): every K-mer of GRCh38 (stride 1, K = 36, 50, 75, 100) is aligned as an error-free read with the ChIP-Atlas v1 aligner settings (bowtie2 end-to-end, default sensitivity) to the GRCh38 index without alternate contigs. A base is masked when the K-mer that starts there has (1) MAPQ < 30, or (2) a second-best alignment score within 6 of its best score (AS - XS <= 6, i.e. another copy within about one high-quality mismatch). The bases where such a K-mer is reported are masked too. The recipe uses the largest K that is not above the read length.

Why the second condition: on chr21, the mask from condition (1) alone caught 79% of the H3K9me3 reads with MAPQ < 30, but the pericentromeric piles stayed. There, only 28% to 73% of the low-MAPQ reads were masked. These reads come from copies that differ from the reference by a mismatch or two. An error-free read from the reference copy aligns uniquely, but a sample read from a variant copy does not.

Choice of the gap (chr21, `results/mask_gap_chr21.tsv`; spent pairs):

| mask | H3K9me3 track 3 nMSE (floor 1.65) | H3K9me3 track 2 nMSE | CTCF track 3 nMSE (floor 0.0625) | CTCF track 2 nMSE | low-MAPQ reads caught (H3K9me3 / CTCF) | MAPQ >= 30 reads lost (H3K9me3 / CTCF) |
|---|---|---|---|---|---|---|
| none | 9.83 | not run | 0.0529 | not run | 0 | 0 |
| MAPQ < 30 only | 4.35 | 0.760 | 0.0214 | 0.0341 | 0.79 / 0.73 | 0.003 / 0.013 |
| gap 6 (chosen) | 1.287 | 1.266 | 0.0224 | 0.0448 | 0.88 / 0.85 | 0.064 / 0.072 |
| gap 12 | 1.144 | 1.490 | 0.0274 | 0.0489 | 0.89 / 0.87 | 0.079 / 0.079 |
| gap 18 | 1.194 | 1.678 | 0.0303 | 0.0517 | 0.91 / 0.88 | 0.095 / 0.091 |
| gap 24 | 1.466 | 1.884 | 0.0424 | 0.0617 | 0.93 / 0.90 | 0.121 / 0.112 |
| gap 30 | 1.895 | 2.315 | 0.0681 | 0.0726 | 0.96 / 0.92 | 0.165 / 0.146 |

Track 3 is `@mm`. Track 2 is raw, as in the rule, and uses ENCODE's d, so that only the mask differs between rows. Gap 6 is the smallest gap that puts all four values under their floors.

Genome-wide, the CTCF pair (101 bp reads, so K = 100) still failed narrowly with gap 6: track 3 nMSE 0.0677 against the floor 0.0649 (1.04x). For K = 100, gap 6 adds almost nothing to the MAPQ < 30 condition. The residual error sat on chr15 (nMSE 0.35) and chr16 (0.59); the top 1% of peak regions still held 85% of it (`results/fix_where_ctcf_pe.tsv`). A longer read collects more mismatches, so the gap should grow with K. Genome-wide variants on this pair (`results/mask_variants_ctcf_pe_gw.tsv`; same build as the table above):

| mask for 101 bp reads | track 3 nMSE (floor 0.0649) | track 3 background variance/mean | track 2 nMSE, raw |
|---|---|---|---|
| K = 100, gap 6 | 0.0677 | 1.064 | 0.0374 |
| K = 100, gap 12 (chosen) | 0.0548 | 1.039 | 0.0399 |
| K = 100, gap 18 | 0.0533 | 1.027 | 0.0425 |
| K = 50, gap 6 | 0.0488 | 1.055 | 0.0546 |

The rule chosen is G = 6 x ceil(K / 50): one high-quality mismatch per started 50 bases. It gives gap 6 for K = 36 and 50 (as tested on H3K9me3) and gap 12 for K = 75 and 100. Gap 18 and the K = 50 mask remove slightly more error on track 3 but cost track 2 more, and they have no such rule behind them. A larger gap removes more of the piles but also more good reads, and track 2 (raw) then loses mass. The masks of this table were made with K = 50 for both experiments.

The mask costs track 2. Without the mask, track 2 is the ENCODE read set and it matches the reference closely. With the mask, track 2 loses the 6% to 7% of good reads that start in masked bases, so its error rises toward the floor (CTCF chr21: 0.0341 with the MAPQ-only mask, 0.0448 with gap 6). Without any mask, track 2 with `@mm` was 0.0054 (CTCF) and 0.448 (H3K9me3) on chr1, chr8 and chr21 (`results/diag_chr1_8_21.tsv`, `t3e_uni_old@mm`).

### 3.2 Fragment length per experiment (handed over)

On 2026-12-17 the coordinator moved the per-experiment fragment length to a separate agent (`FRAGLEN.md`). The recipe of this document keeps step 7 unchanged (the target median). The work done here before the hand-over is a preliminary input to that agent, not a result of this document:

1. A calibration set of 925 ENCODE-linked ChIP-Atlas experiments (seed 7), with ENCODE's `estimated_fragment_len` of the matched replicate BAM and the MACS2 d of the ChIP-Atlas `bed05` peak file (its shortest peak; `scripts/fraglen_calib.py`, `results/fraglen_calib.tsv`).
2. A per-(target, layout) model on the MACS2 d (`scripts/fraglen_model.py`, `results/fraglen_model.tsv`, `results/fraglen_loo.tsv`). Leave-one-out share within 15% of ENCODE's d: 0.85 single-end and 0.71 paired-end, against 0.75 and 0.15 for the target median.
3. ENCODE's d is bimodal for paired-end histone marks (about 105 to 150 bp and 250 to 370 bp). The best rule found puts 0.61 of them within 15%.
4. The autocorrelation of decoded read starts did not separate the two modes (440 paired-end experiments; best area under the curve 0.68; `scripts/calib_acf.py`, `results/calib_acf.tsv`).
5. In one genome-wide run of the 14 spent pairs with this model and the mask (`results/fix_fraglen_verdict.tsv`), the model fixed the H3K4me3 single-end fail (d 247 against 255; previous 200) and broke three pairs: both paired-end H3K27ac pairs (d 115 against 260, and 350 against 197) and CTCF single-end (d 160 against 215, background variance/mean 1.587).

## 4. Class that the recipe does not fix reliably

With the mask, the only recipe failures left on the spent pairs are fragment-length failures (section 5). Whether a class stays unfixed therefore depends on the fragment-length work (`FRAGLEN.md`). One class is at risk on the evidence of section 3.2, and is named here so that it can be counted:

- **Class: paired-end histone ChIP-seq.** ENCODE's d for these experiments is bimodal (about 105 to 150 bp and 250 to 370 bp, 300 calibration experiments), and no feature of the ChIP-Atlas files tried here predicts the mode reliably (best rule: 0.61 within 15%).
- **Identification from metadata alone:** layout PAIRED and a histone target (H3K4me1, H3K4me2, H3K4me3, H3K9ac, H3K9me3, H3K27ac, H3K27me3, H3K36me3, H3K79me2, H2AFZ, H4K20me1). Read length does not identify it. Library strategy was not joined; the in-scope and survey tables do not carry it.
- **Count:** 3,146 of the 10,941 kept ChIP-Atlas ChIP-seq measurements (controls included; ATAC-seq and DNase-seq excluded). By target: H3K4me3 780, H3K27ac 752, H3K27me3 520, H3K4me1 516, H3K9me3 259, H3K36me3 182, H3K4me2 56, H3K9ac 48, H3K79me2 21, H2AFZ 8, H4K20me1 4. Source: `../evidence/tables/R6_chipatlas_in_scope_experiments.tsv.gz` (kept = 1) joined on exp_id with `1_survey_all_experiments.tsv.gz` (branch `origin/data-acquisition/t405-epi4d-build`) for the layout; all 10,941 rows joined.

A reference-side class also exists. When the reference has no ENCODE fragment length and the experiment has little enrichment, our strand cross-correlation can fail (section 2.3). This is not a recipe class; it is a limit of the check.

## 5. Before and after, spent pairs, genome-wide

Before: the recipe of `METHODS.md` section 3 as frozen on 2026-12-16 (sources `results/metrics_genome.tsv`, `metrics_heldout.tsv`, `metrics_heldout_caonly.tsv`). After: the same recipe plus the near-repeat mask, with the same fragment length (target median); Fir array job 11409606, tag `mask` (`results/before_after_mask_gw.tsv`, `results/mask_verdict.tsv`, `results/metrics_mask.tsv`). Genome-wide (chr1 to chr22, chrX). Each cell is before / after. nMSE is given as a multiple of the pair's floor; the rule needs 1 or less. The background band is 0.8 to 1.4. Track 2 is `t2_localp1_assay`, track 3 is `t3_localp1_assay@mm`. All 14 pairs are spent; these numbers do not test the fix.

| set | experiment | assay | track 2 nMSE / floor | track 3 nMSE / floor | track 2 background | track 3 background | pair |
|---|---|---|---|---|---|---|---|
| development | SRX10187520 | H3K27ac SE | 0.45 / 0.53 | 0.39 / 0.36 | 1.08 / 1.11 | 1.19 / 1.25 | pass / pass |
| development | SRX10976518 | H3K27ac PE | 0.48 / 0.50 | 0.73 / 0.20 | 0.84 / 0.85 | 1.08 / 1.04 | pass / pass |
| development | SRX213495 | H3K27me3 SE | 0.43 / 0.50 | 0.54 / 0.38 | 1.12 / 1.15 | 0.83 / 1.07 | pass / pass |
| development | SRX2636010 | H3K4me3 SE | 0.27 / 0.36 | 0.37 / 0.37 | 1.13 / 1.15 | 1.14 / 1.17 | pass / pass |
| development | SRX3322800 | POLR2A PE | 2.44 / 2.47 | 0.90 / 0.49 | 1.21 / 1.22 | 1.20 / 1.06 | fail / fail |
| development | SRX7509294 | CTCF SE | 0.47 / 0.57 | 0.62 / 0.40 | 1.18 / 1.21 | 1.38 / 1.45 | pass / **fail** |
| held-out, ENCODE-linked | SRX2156857 | H3K36me3 SE | 0.30 / 0.47 | 0.48 / 0.47 | 1.08 / 1.08 | 0.90 / 1.15 | pass / pass |
| held-out, ENCODE-linked | SRX2409784 | H3K4me1 SE | 0.33 / 0.40 | 0.30 / 0.32 | 1.16 / 1.18 | 0.95 / 1.09 | pass / pass |
| held-out, ENCODE-linked | SRX2410031 | H3K9me3 SE | 0.32 / 0.53 | 1.04 / 0.53 | 1.12 / 1.16 | 1.06 / 1.23 | fail / **pass** |
| held-out, ENCODE-linked | SRX3322641 | CTCF PE | 0.87 / 0.96 | 2.48 / 0.92 | 0.84 / 0.85 | 1.40 / 1.11 | fail / **pass** |
| held-out, ChIP-Atlas-only | SRX24345799 | H3K27ac PE (CUT&Tag) | 0.28 / 0.29 | 0.39 / 0.30 | 1.09 / 1.10 | 1.06 / 1.02 | pass / pass |
| held-out, ChIP-Atlas-only | SRX6367365 | H3K4me3 SE | 2.24 / 2.67 | 0.97 / 1.00 | 0.90 / 0.90 | 1.10 / 1.16 | fail / fail |
| held-out, ChIP-Atlas-only | SRX6780885 | H3K27ac SE | 0.54 / 0.59 | 0.42 / 0.36 | 1.03 / 1.04 | 1.14 / 1.20 | pass / pass |
| held-out, ChIP-Atlas-only | SRX7267241 | H3K9me3 SE | 6.57 / 4.44 | 1.24 / 1.51 | 1.84 / 1.90 | 0.43 / 0.53 | fail / fail |

Pairs passing: 9 of 14 before, 10 of 14 after. The verdict was recomputed by a second script (`scripts/caonly_verdict_check.py`, standard library only); it agreed on all 14.

What the mask costs: track 2 error rose on 13 of 14 pairs (by 0.01x to 0.43x of the floor), because track 2 loses the good reads that start in masked bases. Track 3 background variance/mean rose by 0.03 to 0.25 on 10 of 14 pairs. On CTCF single-end this pushed it out of the band (1.38 to 1.45).

The four remaining failures, with the reference's own d (`t2_localp1_oracle`, `t3_localp1_oracle@mm`, same `mask` run):
1. CTCF SE (recipe d 180, reference 215): track 2 0.30x, track 3 0.32x, backgrounds 1.24 and 1.24. It passes; the failure is the fragment length plus the mask's background cost.
2. POLR2A PE (recipe d 132.5, reference 100): track 2 0.15x, track 3 0.46x, backgrounds 0.98 and 1.15. It passes; the failure is the fragment length.
3. H3K4me3 SE, ChIP-Atlas-only (recipe d 200, reference 255): track 2 0.93x, track 3 0.90x, backgrounds 1.02 and 1.03. It passes, narrowly; the failure is the fragment length.
4. H3K9me3 SE 36, ChIP-Atlas-only: a failed reference estimate (section 2.3).

## 6. Fresh held-out batch

Not drawn. On 2026-12-17 the coordinator asked to hold it until the fragment-length method is ready, so that one combined recipe (this mask plus that method) is tested on it once. The selection code is ready: `python select_pairs.py fresh pairs_all2.tsv.gz OUTDIR`, seed 20261217, six classes weighted to what failed (CTCF paired-end, POLR2A paired-end, a paired-end histone mark, H3K9me3 or H3K27me3 single-end, a single-end transcription factor, one mark not checked before). It excludes every development and held-out experiment and cell type, the ChIP-Atlas-only held-out experiments, and the fragment-length calibration experiments. The list must be recorded before any download, after the combined recipe is written into `METHODS.md` section 3.

## 7. What was not checked

- The fresh held-out batch. The coordinator holds it until the fragment-length result is in, so that one combined recipe is tested once.
- A mask simulated with mismatches injected into the K-mers. The AS - XS gap stands in for it.
- K = 150 for reads of 150 bp; they use the K = 100 mask, which masks more than needed.
- Whether the mask removes true signal at peaks inside segmental duplications. The mask costs track 2 about 6% to 8% of its good reads on chr21, and the before/after table carries that cost.
- Input controls, and transcription factors other than CTCF and POLR2A.
- ChIP-Atlas v2 files (fastp, bwa-mem2): the mask was simulated for bowtie2 v1 settings only.
- The exact ChIP-Atlas index. The Fir index (`/cvmfs/ref.mugqic/genomes/species/Homo_sapiens.GRCh38/genome/bowtie2_index/`) has 195 contigs and no alternate contigs. It holds all 191 contigs of the ChIP-Atlas bigWig header, plus chrEBV and three small unplaced contigs (chrUn_KI270530v1, chrUn_KI270539v1, chrUn_KI270752v1). A K-mer whose second copy is on one of these four contigs is masked here but not in ChIP-Atlas; the effect was not measured.

## 8. Decisions

All decisions are dated 2026-12-17 and were made by the agent. The PI can reverse any of them.

1. **Near-repeat mask with G = 6 x ceil(K / 50).** Options: no mask; MAPQ < 30 only; a fixed gap of 6 to 30; a gap that grows with K; a mask from each experiment's own reads (not possible: the bigWig has no MAPQ). Reason: gap 6 was the smallest gap that put the H3K9me3 pair under the floor on both tracks (K = 50, chr21), and gap 12 removed the CTCF residual for K = 100 genome-wide (section 3.1). The rule was tuned on spent data.
2. **Mask K by read length.** Options: one K for all; K per read length. Reason: a read longer than K is at least as unique as its first K bases, so the largest simulated K not above the read length masks the fewest good reads. K = 36, 50, 75 and 100 were simulated; a 150 bp read uses K = 100.
3. **The mask is applied at the leftmost base of each decoded read, on both tracks.** Reason: track 2 is our reads through the recipe, so it must see the same recipe.
4. **The before/after table uses the mask with the previous fragment length (target median).** Reason: the coordinator moved the fragment length to another agent; the combined recipe will be tested once on the fresh batch.
5. **No new reference for the ChIP-Atlas-only H3K9me3 SE 36 experiment.** Options: rerun its reference with a wider cross-correlation search; keep it. Reason: its failure is in the reference (section 2.3), and a new reference chosen after the result was seen would be tuning.
6. **The fresh batch selection excludes the fragment-length calibration experiments** as well as all development and held-out experiments and cell types (`scripts/select_pairs.py`, mode `fresh`; not run). Reason: a calibration set may fit the recipe.

## 9. Jobs and disk

Solar (`S`, account compbio-lab): 515796 (range-decoder test), 515797 (failed: Umap header), 515803 (diagnosis tracks, chr1, chr8, chr21), 515808 (unfiltered BAM download), 515809 and 515810 (unfiltered-BAM emulation), 515811 (diagnosis tracks, genome-wide), 515827 and 515828 (MAPQ mask, chr21), 515829 and 515831 (where the error sits), 515839 (top regions against the unfiltered BAM), 515841 (gap masks, chr21), 515813 and 515826 (fragment-length calibration, handed over).

Fir (`F`, account def-maxwl): 11371285 and 11371286 (first chr21 simulations), 11376312 (data copy of the 14 spent pairs), 11377601, 11378075, 11380600, 11380602 (plain simulations, cancelled and replaced), 11381450 (chr21 XS simulation), 11386757, 11386828, 11386859, 11386860 (genome-wide XS simulations, K = 36, 50, 75, 100), 11390241 to 11390244, 11404511, 11404512, 11408921 (mask builds), 11390653 (14 spent pairs with the mask and the handed-over fragment-length model, tag `fix`), 11403975 (where the CTCF error sits after gap 6), 11404515 and 11407421 (mask variants for CTCF paired-end, genome-wide), 11409606 (14 spent pairs with the final mask, tag `mask`), 11381451 (autocorrelation calibration, handed over).

Disk after clean-up: Solar `S` 45 GB (was 64 GB at the start of this work; the scored npz files were deleted; the BAMs and bigWigs of the spent pairs are kept, as the fragment-length agent uses them; `S/data/unf` holds 6.6 GB of ENCODE unfiltered BAMs that can go when that agent is done). Fir `F` 90 GB: the 14 spent pairs' data 29 GB, the XS simulations 21 GB (`F/mapq/k*xs`, needed to rebuild a mask), the final masks in `F/mapq/masks` and `F/mapq/masks_final`, and older pair outputs in `F/out`.

Scripts added or changed under `scripts/`: `mapq_sim.sbatch` (XS mode), `xs_mask.py`, `mapq_mask.py` (superseded by `xs_mask.py ... 0`), `build_pair.py` (`--mapq-mask-dir`; also `--fraglen-model`, `--peaks` for the handed-over model), `fix_pair.sbatch`, `maskvar.sbatch`, `diag_pair.py`, `diag.sbatch`, `diag_unf.py`, `diag_where.py`, `test_decode_range.py`, `recipe.py` (range decoder; not used by the final recipe), `select_pairs.py` (fresh mode), `fir_download.sbatch`.
