# ChIP-Atlas conversion check: development results

Date: 2026-12-16. Cluster: Solar. Full record: `METHODS.md`. Every number below names its source file in `results/`.
The development sections are measurements only. The held-out set (`results/heldout_list.tsv`) was chosen before any download and was opened only after the PI froze the pass rule on 2026-12-17. Section "Held-out results" gives the pass or fail.

## What the recipe is now

The recipe converts one ChIP-Atlas bigWig into the Epi4D count space, i.e. the fragment-extended pileup sampled at base 25i+12.
1. N = 1e6 / (smallest nonzero bigWig value). D(x) = round(c(x) N / 1e6) is the integer read coverage.
2. A left-to-right decoder recovers the leftmost base of every read from the changes of D. It assumes one read span L (the read length) and absorbs reads of another span.
3. Each read gets a strand. For ChIP-seq, the strand is drawn with P(+) = (R + a) / (R + Lf + 2a), where R and Lf are the read counts in 51 bp windows at l + (d - L) and l - (d - L), and a is the mean read count per window (call this "local strand with prior"). For ATAC-seq and DNase-seq, the strand is random with P(+) = 0.5.
4. Each read becomes the box of the Epi4D convention for its strand: [5', 5'+d) for ChIP-seq, and 150 bp centred on the cut for ATAC-seq (Tn5 shift +4/-5) and DNase-seq. The pileup is sampled at 25i+12.
5. d is the ENCODE median cross-correlation fragment length of the target (`results/enc_fraglen_by_target.tsv`), e.g. H3K27me3 190, H3K4me3 200, H3K27ac 215, CTCF 180, POLR2A 132.5 bp.
6. The track carries two depths: N, and the mass in uniquely mappable bins (Umap k = the largest of 24, 36, 50, 100 not above L).

Code: `scripts/recipe.py` (module and CLI).

## How close each track gets (chr1, chr8, chr21)

Track 2 is our ENCODE BAM pushed through ChIP-Atlas-style coverage, then the recipe. It isolates the loss of the count space. Track 3 is the real ChIP-Atlas bigWig, then the recipe. "Floor" is half against half of the reference reads. nMSE is the normalized squared error in peak bins. Source: `results/before_after_dev_chr1_8_21.tsv`.

| assay, layout, L | floor nMSE | track 3 nMSE before / after | summit ratio before / after | background variance/mean after |
|---|---|---|---|---|
| H3K27me3 SE 36 | 0.293 | 0.253 / 0.190 | 0.70 / 0.76 | 0.84 |
| H3K4me3 SE 76 | 0.230 | 0.596 / 0.094 | 0.63 / 0.97 | 1.14 |
| H3K27ac SE 76 | 0.299 | 0.859 / 0.127 | 0.56 / 0.96 | 1.18 |
| H3K27ac PE 101 | 0.221 | 0.705 / 0.053 | 0.49 / 0.93 | 1.00 |
| CTCF SE 76 | 0.837 | 1.083 / 0.367 | 0.63 / 0.96 | 1.39 |
| POLR2A PE 76 | 0.062 | 0.252 / 0.064 | 1.12 / 0.88 | 1.00 |
| ATAC-seq PE 101 | 0.034 | 0.186 / 0.137 | 0.70 / 0.77 | 2.27 |
| DNase-seq PE 76 | 0.140 | 0.171 / 0.120 | 1.08 / 0.86 | 1.91 |

"Before" is the recipe of VISION section 6 (a box centred on the read, the T400 class d of 150 or 179 bp, depth by N). "After" is the recipe above, with depth by mappable mass.
- For the six ChIP-seq pairs, track 3 is at or below 2x its floor after the fixes. Five of six are below the floor itself.
- For ATAC-seq, track 3 is 4.0x its floor. For both cut assays, the background is about 2x over-dispersed.
- Track 2 has a median nMSE of 0.21x the floor for ChIP-seq with the reference d (`results/variants_it3.tsv`, row t2|localp1_oracle). The count-space loss is small. Most of the remaining error of track 3 comes from the pipeline difference.

## Genome-wide

Track 3 (the real ChIP-Atlas bigWig), final recipe with depth by mappable mass, chr1 to chr22 and chrX, 118,412,737 bins per pair. Job array 515632 on Solar (2026-12-16 to 2026-12-17). Sources: `results/before_after_dev_genome.tsv`, `results/metrics_genome.tsv`, `results/variants_genome.tsv`.

| assay, layout | floor nMSE | nMSE | nMSE / floor | peak mass ratio | summit ratio | background variance/mean |
|---|---|---|---|---|---|---|
| H3K27me3 SE | 0.274 | 0.149 | 0.54 | 0.83 | 0.76 | 0.83 |
| H3K4me3 SE | 0.239 | 0.088 | 0.37 | 0.98 | 0.97 | 1.14 |
| H3K27ac SE | 0.284 | 0.112 | 0.39 | 0.96 | 0.95 | 1.19 |
| H3K27ac PE | 0.222 | 0.161 | 0.73 | 0.95 | 0.93 | 1.08 |
| CTCF SE | 0.758 | 0.473 | 0.62 | 0.94 | 0.96 | 1.38 |
| POLR2A PE | 0.061 | 0.055 | 0.90 | 0.98 | 0.88 | 1.20 |
| ATAC-seq PE | 0.036 | 0.122 | 3.41 | 0.89 | 0.78 | 1.99 |
| DNase-seq PE | 0.131 | 0.113 | 0.86 | 0.84 | 0.86 | 1.23 |

All six ChIP-seq pairs are below their floor genome-wide; the median nMSE is 0.58 times the floor (0.43 on chr1, chr8 and chr21). The largest change from the three chromosomes is H3K27ac PE (0.24 to 0.73 times the floor). ATAC-seq stays at 3.4 times its floor. The PI ruled on 2026-12-17 that ChIP-Atlas ATAC-seq and DNase-seq are aligned from FASTQ, so the two cut-assay rows are a record only.

## Held-out results

Date: 2026-12-17. The four held-out ChIP-seq pairs and the held-out ATAC-seq pair were scored genome-wide (chr1 to chr22, chrX) with the final recipe and the frozen pass rule of VISION section 7. The recipe and the rule were not changed after the results. Job array 515763 on Solar. Sources: `results/heldout_verdict.tsv` (made by `scripts/verdict.py` from `results/metrics_heldout.tsv`), `results/variants_heldout.tsv`.

The rule decides per pair, outside low-mappability bins, with two rows: (1) the nMSE in peak bins is at or below the half-against-half floor; (2) the background variance/mean ratio is in 0.8 to 1.4. The rule applies to track 2 and to track 3 against track 1. A pair passes when both rows hold for both tracks.

| pair | floor nMSE | track 3 nMSE (x floor) | track 3 background variance/mean | track 2 nMSE (x floor) | track 2 background variance/mean | verdict |
|---|---|---|---|---|---|---|
| H3K9me3 SE 51 (SRX2410031) | 1.268 | 1.316 (1.04) | 1.060 | 0.408 (0.32) | 1.124 | **fail** (track 3 error) |
| H3K4me1 SE 51 (SRX2409784) | 0.700 | 0.208 (0.30) | 0.952 | 0.233 (0.33) | 1.158 | pass |
| CTCF PE 101 (SRX3322641) | 0.065 | 0.161 (2.48) | 1.403 | 0.057 (0.87) | 0.838 | **fail** (track 3 error and background) |
| H3K36me3 SE 36 (SRX2156857) | 1.142 | 0.554 (0.48) | 0.896 | 0.341 (0.30) | 1.081 | pass |

Two of the four held-out ChIP-seq pairs pass. Two fail. Track 2 passes both rows for all four pairs, so the count-space loss alone does not cause a fail. Both fails come from track 3, i.e. from the difference between the ChIP-Atlas and ENCODE pipelines after the recipe.
- H3K9me3 fails by a small margin: 1.04 times the floor. The per-target fragment length (195 bp) is close to the reference's own (200 bp). With the reference's own fragment length, track 3 is still 1.02 times the floor (`metrics_heldout.tsv`, t3_localp1_oracle@mm, 1.293).
- CTCF PE fails clearly: 2.48 times the floor, and a background ratio of 1.403 against the limit of 1.4. Its floor is the lowest of the four (0.065). The decoder corrected 52% of the ChIP-Atlas reads, and the fitted span was 102 bp against 101 bp in the metadata (`metrics_heldout.tsv`, t3_share_corrected, L_ca). With the reference's own fragment length, track 3 is still 2.45 times the floor (t3_localp1_oracle@mm, 0.159). So the fragment length does not explain the fail.

Reported rows of track 3 (flagged, they do not decide; `heldout_verdict.tsv`):
- Integer share is 1 for all pairs. The off-modal span share of the reference is 0% to 1.8%, in band.
- Mass ratio: peak mass is below 0.95 for H3K36me3 (0.85), H3K9me3 (0.90) and H3K4me1 (0.91). CTCF is in band.
- Summit ratio is below 0.85 for H3K36me3 (0.846).
- Rebuilt equal is below 99% for CTCF (94.0%).
- The p-value Pearson (0.67 to 0.92) and F1 (0.44 to 0.68) are below their bands for all four pairs. The floor itself reaches only 0.22 to 0.90 Pearson.

ATAC-seq PE 79 (SRX10660956) is a record only. Track 3 nMSE is 0.085 against a floor of 0.073 (1.16 times). Its background variance/mean ratio is 48.2. This value was not investigated. Track 2 is 0.46 times the floor, with a ratio of 1.06.

## Held-out results, ChIP-Atlas-only experiments

Date: 2026-12-17. Four held-out experiments that have no ENCODE counterpart were scored on Fir (alignment job 11325039, tracks and metrics job 11325040). The reference is our own alignment of the FASTQ (fastp, Bowtie2, the ENCODE read filters). The full record is `HELDOUT_CAONLY.md`; sources are `results/caonly_verdict.tsv` and `results/metrics_heldout_caonly.tsv`.

| experiment | floor nMSE | track 3 nMSE (x floor) | track 3 background variance/mean | track 2 nMSE (x floor) | track 2 background variance/mean | verdict |
|---|---|---|---|---|---|---|
| H3K9me3 SE 36 (SRX7267241) | 1.404 | 1.739 (1.24) | 0.430 | 9.224 (6.57) | 1.845 | **fail** (all four values) |
| H3K4me3 SE 51 (SRX6367365) | 0.0785 | 0.0763 (0.97) | 1.099 | 0.176 (2.24) | 0.896 | **fail** (track 2 error) |
| H3K27ac SE 75 (SRX6780885) | 0.306 | 0.128 (0.42) | 1.138 | 0.166 (0.54) | 1.033 | pass |
| H3K27ac PE 150 (SRX24345799) | 0.227 | 0.089 (0.39) | 1.062 | 0.063 (0.28) | 1.095 | pass |

Two pass and two fail. Both fails trace to the fragment length, not to the ChIP-Atlas bigWig.
- H3K9me3: the strand cross-correlation of our BAM had no fragment peak, so the reference fragment length stopped at the search bound (50 bp) against 195 bp in the recipe. With 50 bp on both sides, track 2 is 0.07 times the floor and track 3 is 0.93 times. This experiment has little enrichment (half-against-half p-value Pearson 0.067).
- H3K4me3: the reference fragment length was 255 bp against the per-target median of 200 bp. Track 3 passes, because its depth is matched by mappable mass. Track 2 has no such scaling and fails. This is the known limit of one fragment length per target.
- The paired-end H3K27ac experiment is CUT&Tag, so its pass does not test paired-end ChIP-seq.

Over all eight held-out ChIP-seq experiments: four pass and four fail.

## Diagnosis of the held-out failures, and the near-repeat mask (2026-12-17)

Full record: `DIAGNOSIS.md`. All 14 ChIP-seq pairs used here are spent; these numbers do not test the fix.
- The CTCF paired-end and H3K9me3 single-end 51 bp held-out failures have one cause: ChIP-Atlas keeps reads with MAPQ < 30, which ENCODE drops, and they pile up in a few repeat regions. An emulation from ENCODE's unfiltered BAM reproduced both failures, and the MAPQ >= 30 filter alone removed them (`results/diag_unfiltered_emulation.tsv`).
- Fix: a near-repeat mask per read-length class, from a bowtie2 simulation of every K-mer of GRCh38 (`METHODS.md` section 3, step 4b). Genome-wide, CTCF paired-end track 3 went from 2.48x to 0.92x its floor, and H3K9me3 from 1.04x to 0.53x (`results/before_after_mask_gw.tsv`).
- Spent pairs: 10 of 14 pass with the mask, against 9 of 14 before. CTCF single-end now fails on background variance/mean (1.38 before, 1.45 after).
- Three of the four remaining failures pass with the reference's own fragment length; the fourth is a failed reference estimate. The per-experiment fragment length is handled separately (`FRAGLEN.md`). The fresh held-out batch waits for it.

## Fresh held-out results (2026-12-18)

Full record: `FRESH.md`. The combined recipe (the near-repeat mask plus a fragment length per experiment, `METHODS.md` section 3) was written down first, then tested once on 6 fresh ENCODE-linked ChIP-seq pairs, genome-wide, under the frozen rule. Sources: `results/fresh_verdict.tsv`, `results/fresh_side.tsv`.

- **4 of 6 pairs pass**: CTCF PE, POLR2A PE, CTCF SE, H3K27ac PE. Two independent scripts agreed.
- **H3K9me3 SE 36 (SRX2156897) fails on track 3** (nMSE 1.05x the floor, background 1.67). The cause is the reference: the ENCODE BAM adds two FASTQs (38% of its reads) that are not in the SRX, so the two tracks hold different reads. d was exact (170 against 170 bp). Rescored against a reference of the SRX's own reads (diagnosis only), it passes: 0.71x and 0.65x the floor, backgrounds 1.19 and 1.22.
- **H3K36me3 PE, Mint-ChIP-seq (SRX11167171) fails on track 2** (1.22x the floor); track 3 passes (0.69x). The cause is new: its reads have many lengths, and the single-span decoder makes 1.36 decoded reads per true read. d was within 7% (265 against 285 bp).
- **Side rows**: d from the MACS2 model only, 4 of 6; the per-target median of before, 3 of 6; the reference's own d, 4 of 6.
- **Step 0** (14 spent pairs, development evidence): 13 of 14 pass with the combined recipe, against 10 of 14 with the mask only.
- **Cost of route B** (the FASTQ prefix step): 8 to 18 min per experiment on 16 CPUs, 131 to 326 MB streamed, nothing stored.
- **Proposed fixes, not applied**: build the check's reference from the SRX's own runs only; decode with a long span (a high quantile of the span distribution); else align ChIP-Atlas Mint-ChIP-seq from FASTQ. A fix needs a new fresh batch.

## Second fresh held-out results (2026-12-18)

Full record: `FRESH2.md`. The recipe was revised once more (the decoder span from the read-count knee of the coverage, `METHODS.md` section 3, step 3), written down, and then tested once on 7 new ENCODE-linked ChIP-seq pairs, genome-wide, under the frozen rule. The selection rule now also requires every FASTQ of the reference BAM to carry an SRA run of the SRX. Sources: `results/fresh2_verdict.tsv`, `results/fresh2_side.tsv`, `results/fresh2_regress.tsv`.

- **5 of 7 pairs pass**: H3K9me3 SE 36, POLR2A PE, CTCF SE 50, H3K4me3 SE 76, H3K4me1 PE. Two independent scripts agreed. Both Mint-ChIP-seq pairs fail.
- **The decoder fault is fixed.** Track 2 decoded 0.997 to 1.006 reads per true read on all 7 pairs. On the spent Mint-ChIP-seq pair it went from 1.36 to 1.00, its track 2 from 1.22x to 0.48x the floor, and the pair now passes.
- **Regression on the 20 spent pairs: no pass became a fail** (17 passed before, 18 now). 17 pairs kept their spans and reproduced every deciding metric exactly.
- **H3K36me3 Mint-ChIP-seq (SRX11159914) fails both tracks** (2.28x and 2.81x the floor). The main cause is d: route C gave 120 bp against ENCODE's 240 bp. With the reference's own d, track 2 passes and track 3 is still 1.34x the floor.
- **H3K27ac Mint-ChIP-seq (SRX11167263) fails track 3 by a small margin** (1.02x the floor, background 0.92); d is within 5%, and the reference's own d does not rescue it (1.07x). The cause was not found.
- **Production size**: 0 of the 10,941 kept ChIP-Atlas ChIP-seq and control measurements are Mint-ChIP-seq (ENA text; no kept measurement has an ENCODE link). 2,306 (21.1%) have variable read length in ENA metadata; the knee rule handles them from the bigWig. A FASTQ fallback for Mint-ChIP-seq would cover 0 kept measurements.

## Paired-end mate fix and third fresh batch (2026-12-19)

Full record: `MATEFIX.md`. The source-detection test (`SOURCE_DETECTION.md`) found a trace in paired-end tracks: the odd share of bin counts was too high and the zero share too low. The recipe was revised once more for paired-end ChIP-seq only (`METHODS.md` section 3, step 5, revision of 2026-12-19), written down, and then tested on a third fresh batch under the frozen rule.

- **The cause is confirmed.** The recipe drew the strand of each mate of a fragment independently, so the two mates lost their coupling. Giving the recipe the true strands removed the trace on 2 of 3 paired-end pairs (25 kb AUC 0.98 to 0.60 and 0.95 to 0.46). The POLR2A pair has a second cause, likely its short d.
- **The fix.** Reads with sparse strand evidence (at most 2 reads in the two `localp1` windows) are paired into fragments of 0.75 d to 1.5 d; the left read of a pair is plus and the right read minus. Reads in peaks keep the `localp1` draw. This was chosen among 22 candidates on 5 spent pairs; ungated pairing raised the nMSE in peaks up to 2.8 times the floor.
- **Regression: no pass became a fail** (13 of 15 before and after). Paired-end nMSE over the floor moved by at most 0.006, and the background ratio by at most 0.068, inside the band. Single-end output is bit-identical (115 of 115 arrays on 3 pairs).
- **Source detection after the fix.** Paired-end AUC fell from 0.681 / 0.872 to 0.512 / 0.521 (2.5 kb / 25 kb), near the conversion-only control (0.500 / 0.505); the whole-chromosome AUC fell from 0.990 to 0.437. The odd-share excess fell by 81% and the zero-share deficit by 50%. The single-end AUC rose from 0.565 to 0.628 at 25 kb with unchanged tracks: the classifier now finds more of the single-end trace.
- **Third fresh batch: 4 of 5 pairs pass; 3 of 4 paired-end pairs pass.** The fail (CTCF PE, track 3 at 4.26 times the floor) occurs with every strand rule and with the reference d, so it is not from the fix; its reference has almost no signal (half-against-half Pearson 0.077). No broad-mark paired-end pair met the selection rule. The two H3K27ac pairs score 0.49 to 0.57 in the source-detection test; the POLR2A pair stays detectable (0.86 / 0.92), because few of its reads pair.
- **Extra checks.** Input controls: 0 of 3 pass with the recipe d, 1 of 3 with the reference d; controls have few peak bins and no ENCODE fragment length. Variable read length (runs of 49 and 96 bp): track 2 passes on 3 of 3, and the pair on 1 of 3; the two histone fails are on the track 3 background ratio (0.51 and 0.63), cause not found.

## Which failures were fixed, and the gain of each

Each step below adds one fix to the previous one. The values are medians over the six ChIP-seq pairs, for track 3: nMSE over its floor, peak mass ratio, summit ratio. Sources: `results/variants_pilot.tsv` (first row), `results/variants_it3.tsv` (other rows).

| recipe | nMSE / floor | peak mass ratio | summit ratio | background variance/mean |
|---|---|---|---|---|
| VISION section 6: centred box, T400 class d, depth by N | 2.75 | 0.64 | 0.63 | 0.83 |
| + ENCODE per-target d | 0.97 | 0.80 | 0.73 | 0.90 |
| + depth by mappable mass | 0.45 | 0.92 | 0.86 | 0.99 |
| + local strand with prior (final) | 0.43 | 0.95 | 0.94 | 1.07 |

1. Fragment length. The T400 class values (150, 179 bp) differ from the ENCODE values of these BAMs (100 to 260 bp, `results/enc_fraglen_dev.tsv`) by -42% to +50%. Mass scales with d.
2. Depth. ChIP-Atlas keeps multi-mapped reads, so it holds 14% to 46% more reads than the ENCODE BAM on the same chromosomes for ChIP-seq (`metrics_it3.tsv`, t3_reads_over_ref_reads). Low-mappability bins hold 3.6x to 35x the reference mass.
3. Strand. The centred box blurs peaks. The local strand with prior restores the summit. Local strand without the prior over-disperses the background (1.18; prior of 4: 1.02 with summit 0.91).
4. Paired-end. ChIP-Atlas counts both mates as separate reads over their own length: N = 2 x spots x mapped x (1 - duplicates) within 0.1% for both ChIP-seq PE pairs (`dev_pairs.tsv`, `metrics_it3.tsv`). The template is not filled.

Tried and rejected: (a) a fragment length estimated from the bigWig itself; the autocorrelation peak is the decoder echo at multiples of L, and the estimate missed d by up to 150 bp (`metrics_it3.tsv`, d_est_t3). (b) a duplicate cap of 1 or 2 reads per position; it removed real stacks in peaks and raised nMSE for every pair. (c) the expected-value box (half weight per strand); it is not an integer and it under-disperses the background (0.74).

## What stays broken

- Fragment length per experiment. A fixed d per target leaves a mass error equal to d_target / d_experiment (0.83 to 1.32 on these pairs). No estimate from a single-end bigWig worked.
- ATAC-seq and DNase-seq. ChIP-Atlas aligns end-to-end without adapter trimming; only 54.5% and 52.9% of reads mapped (`dev_pairs.tsv`). Its tracks keep about 2x background over-dispersion and, for ATAC-seq, 4x the floor nMSE. No fix in count space recovered this.
- Spans. ENCODE POLR2A, ATAC-seq and DNase-seq BAMs, and the ChIP-Atlas PE cut-assay bigWigs, have 26% to 77% of reads off the modal span. The proposed decoder row (5% or less) fails there, although the decoder still rebuilds 82% to 99% of bases.
- Low-mappability bins. ChIP-Atlas holds 3.6x to 35x the reference mass there. They must be masked. Reads with MAPQ < 30 inside mappable bins are now handled by the near-repeat mask (2026-12-17).

## Cost per bigWig

The recipe alone took 241 to 325 s of wall time per bigWig genome-wide (chr1 to chr22, chrX) on one core, with 9.5 to 9.6 GB peak memory (`results/recipe_cost.tsv`, job 515633). At about 5 min per file, 1,000 ChIP-Atlas files cost about 85 CPU-hours. The development jobs used 1,016 to 5,828 CPU-seconds per pair and iteration, and at most 26.6 GB of memory (`results/sacct_dev.tsv`).

## What was not checked

- The ChIP-Atlas-only ATAC-seq experiment of the held-out set (ruling 17 moves that assay to FASTQ alignment).
- Controls, and single-end ATAC-seq or DNase-seq. H3K36me3, H3K9me3 and H3K4me1 were checked only in the held-out set.
- The cause of the two held-out fails (H3K9me3, CTCF PE), and of the ATAC-seq background ratio of 48.2.
- MACS2 peak calls: the p-value rows use the MACS2 no-control Poisson rule on bins, not a MACS2 run.
- The ChIP-Atlas v2 pipeline.
- One pair per assay class only: no spread across experiments.
