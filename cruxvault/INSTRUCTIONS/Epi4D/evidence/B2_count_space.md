# B2: which count space for Epi4D

Written 2026-12-16. Read-only analysis plus one local simulation (`/private/tmp/claude-501/s/873877945596/scratchpad/findings/B2/sim.py`, output `out.json`, `out.txt` in the same folder). "Not measured" marks silence in the evidence.

Short names for sources:
- SPEC = `cruxvault/INSTRUCTIONS/BigDataSet-Dec01/SPEC.md` (current branch).
- BG = `cruxvault/INSTRUCTIONS/BigDataSet-Dec01/BACKGROUND.md` (current branch).
- T400 = `cruxvault/results/t400/REPORT.md` on branch `origin/implementation/t401-retrain-extended-counts`.
- T401J = `cruxvault/results/t401/count_compare/ext_vs_overlap.json`, same branch.
- T392 = `cruxvault/results/t392/SIDE_BY_SIDE.md`; T394 = `cruxvault/results/t394/INVESTIGATION.md`; T395 = `cruxvault/results/t395/SMOOTHING.md` (origin/main).
- T399 = `cruxvault/results/t399/REPORT.md` on `origin/exp/t399-average-anchor`.
- E2 = `cruxvault/results/closeout_E2/FORMULA_EXTENSION.md` (origin/main).
- R1 = `/private/tmp/claude-501/s/873877945596/scratchpad/findings/R1_chipatlas.md`.
- S19, S24, S28 = Max's sprints in `/private/tmp/claude-501/s/873877945596/scratchpad/max_sprints/`.

## 1. Definitions

Notation. A read has leftmost aligned base `l`, aligned span `L`, strand, and 5' base `p` (`p = l` on plus, `p = l + L - 1` on minus). `d` is the fragment length estimate. Bin `i` covers bases 25i to 25i+24. Its centre is base 25i+12.

| code | name | value of bin i | per read, bins touched | PI phrase |
|---|---|---|---|---|
| (a) | read-overlap bin count | number of reads whose span `[l, l+L)` overlaps any base of the bin (`tools/t112/records.py:42` COUNT_RULE, origin/main) | (L+24)/25 on average | "read count overlap" |
| (b) | read-coverage pileup at the bin centre | number of reads whose span covers base 25i+12; no extension | L/25 on average, exactly | also "read count overlap", the per-base form. ChIP-Atlas has this one |
| (c) | read-start count | number of reads with `p` in the bin, per strand or strand-summed | exactly 1 | "read start count" |
| (d) | fragment-extended pileup at the bin centre | number of reads whose extended fragment covers 25i+12: `[p, p+d)` on plus, `(p-d, p]` on minus. This is MACS2 `treat_pileup` without `--SPMR` (SPEC:59-64) | d/25 on average | "read start extended by frag len", and for single-end reads also "read count overlap extended by frag len" |
| (e) | cut-centred window, ATAC/DNase | as (d) with shift -75, extsize 150: the 150 bp window centred on the cut (SPEC:61-62) | 6.00 (T400:39-40) | the accessibility case of (d) |

- (a) and (b) are two different objects. (a) counts a read in every bin it touches. (b) counts it only where it covers the bin centre. (a) has mass N(L+24)/25, and Max's expected-reads factor (L+24)/G belongs to (a) (S24:51, S24:98). (b) has mass N·L/25.
- "Overlap extended by fragment length" and "start extended by fragment length" are the same object for a single-end read: both cover `[p, p+d)` in the strand direction. They differ in two cases. First, paired-end data: a true-fragment pileup (MACS2 BEDPE mode) counts each fragment once over its real length; the ENCODE convention extends each mate one by one by the cross-correlation `d` (SPEC:63), so each fragment counts twice. Second, the bin rule: any-overlap (a) against bin-centre sampling (b, d).
- All five values are integers. In (b), (c), (d), (e) one read adds 0 or 1 to a bin.

## 2. Attainability, source by space

ENCODE (filtered BAMs) and EpiATLAS (BAMs we filter) hold every read with position, span and strand. Every space is exact for them. The cost is one scan per BAM; filter, cross-correlation and pileup from a BAM took 37 to 55 min per product (R1 section 4, quoting task t112 line 71). One scan can write two spaces: the t400 builder rebuilt the overlap counts in the same scan as the extended counts (T400:11). The extended count matched real MACS2 on 14 tracks with 0 differing bins (T400:8).

ChIP-Atlas bigWig: value `c(x) = 1e6/N x` (number of deduplicated alignments covering base x), no strand, no extension, mates separate (R1 section 2).

| space | ENCODE | EpiATLAS | ChIP-Atlas from the bigWig |
|---|---|---|---|
| (b) coverage at centre | exact | exact | **exact**: `D(x) = round(c(x) N / 1e6)`, sampled at 25i+12. N is the reciprocal of the smallest nonzero value (S19:333: 5 of 6 tracks within 0.1%, the sixth exactly 2x, mates against pairs). bedGraph run-length merging loses nothing. Rounding: bedtools prints about 6 significant digits, so D is exact while D < about 5e5 (derived, not checked on files). |
| (a) overlap count | exact | exact | approximate. It needs leftmost positions (below). With them and a constant L it is exact. Max's simulation: with 3% length variation about 8% of low bins were off by one read (S24:1075). |
| leftmost positions, strand-summed | exact | exact | exact if every span equals L; approximate otherwise. Simulation below. |
| (c) 5' starts | exact | exact | **not attainable.** The strand is lost. A minus read's 5' base is `l + L - 1`, so treating leftmost as 5' misplaces half the reads by L-1 bp. Simulated Pearson with the true strand-summed 25 bp start count in narrow peaks: 0.64 at L=50, 0.38 at L=100. Per-strand starts: no route. |
| (d) extended pileup | exact (0 of 123,530,780 bins differ, T400:8-9) | exact (same code) | approximate. Best estimate: symmetric extension (below). Mass exact by construction; background distribution correct; narrow peaks blurred. |
| (e) cut-centred 150 bp | exact | exact | approximate. The cut is at `l` or at `l+L-1`. Centring the window on the read centre puts it (L-1)/2 bp from the true cut: about 1 bin at L=50, about 3 bins at L=150. Not simulated. |

### Derivation and simulation for ChIP-Atlas

Setup: 4 Mb, 0.01 fragments per bp background, 100 point-source peaks, 20 kb domains at 4x, fragment length 200 +- 30 bp, `d` = 200, true strands kept as the reference.

**Leftmost positions by differencing.** `D(x) - D(x-1) = n(x) - n(x-L)`, where n(x) is the number of reads with leftmost base x. So `n(x) = dD(x) + n(x-L)`.

| case | plain recursion, wrong starts per read | left-to-right decoder that tolerates odd spans |
|---|---|---|
| single-end, every span = 50 | 0.00 (one chromosome-edge read in another seed corrupted 3 of the 50 residue classes: 5.1 wrong per read) | 0.00000 |
| 3% of reads with another span (trimmed, indel) | 285 | 0.019 |
| paired-end 2x100, mates separate | 13.6 | 0.00000 |
| paired-end 2x150, fragments shorter than the read | 308 | 0.0023 |

- The plain recursion is exact but fragile: one read of another span corrupts every later position of its residue class.
- What breaks it: trimmed or soft-clipped reads (ChIP-Atlas v1 aligns end-to-end, so no soft clips; v2 uses fastp and bwa-mem2 and will have both, R1 section 2), indels (genomecov without `-split` counts the reference span), several runs of different L in one experiment, and paired-end fragments shorter than L.
- Even when exact, the result is leftmost positions without strand. It is not space (c).

**Estimating (d).** In expectation over a strand-symmetric locus, coverage of a read centred on its own centre and widened to d equals the true (d) convolved with two spikes at +-(l_f - L)/2, where l_f is the true fragment length. For L=50 and 200 bp fragments this is a blur of +-75 bp, i.e. +-3 bins. Mass is N·d/25, exact. The error is zero where the signal is flat over 150 bp and largest at sharp summits.

Estimators against the true (d), single-end L=50 (noise floor = an independent replicate of the same density):

| estimator | narrow point-source peaks: summit ratio, nMSE | peaks 2.4 kb wide (histone-like): nMSE | background: variance vs true (mean 2.00) | integer |
|---|---|---|---|---|
| D x d/L | 1.32, 0.53 | 0.064 | 8.04 vs 2.01 (4x too dispersed, factor d/L) | no |
| D box-smoothed to mass d | 0.72, 0.23 | 0.019 | 2.38 vs 2.01 | no |
| **recovered leftmost, box of d on the read centre ("symmetric extension")** | 0.80, 0.27 | 0.017 | 2.02 vs 2.01 | **yes** |
| replicate noise floor | 1.00, 0.006 | 0.033 | 2.00 vs 2.01 | yes |

- At 20x depth the narrow-peak nMSE of symmetric extension stays 0.26. It is bias, not noise.
- Other read lengths, symmetric extension, narrow peaks: L=36 nMSE 0.33; L=100 nMSE 0.09; paired-end 2x150 nMSE 0.011.
- Per-bin background agreement is r = 0.63 (L=50), because each box moves 75 bp. The background distribution (mean, variance) is correct, so it is an equivalent sample.
- `d` cannot be estimated by strand cross-correlation from an unstranded track. My autocorrelation attempt on recovered leftmost positions failed (returned the search boundary, 40 bp, against a true 150). Use a fixed `d` per assay for ChIP-Atlas rows (the ENCODE medians are 150 to 179 bp, T400:39-43).
- Verdict: the recipe is within replicate noise for marks whose features are wider than about 1 kb, and it is clearly biased for point-source features (summit 0.8). Real-data sizes: not measured.

## 3. Each space as THE Epi4D space

| | (a) overlap | (b) coverage at centre | (c) starts | (d)/(e) ENCODE extension |
|---|---|---|---|---|
| ENCODE, EpiATLAS cost | one scan | one scan | one scan; store exists for EIC (8,220 of 8,220 files gated, T392:29) | one scan; built and gated on 2,740 EIC rows (T400:7-8) |
| ChIP-Atlas from bigWig | approximate | exact | not attainable | approximate, error in narrow peaks |
| confound inside the counts | read length: mass and shape scale with (L+24)/25 (BG:86; S19:16); wrong read length cost 0.116 p-value R2 (S19:132) | read length: mass N·L/25, 36 to 150 bp is a 4.2x range; narrow peaks become two lobes d-L apart | none from L or d; mappability only | fragment length: mass N·d/25; d is 105 to 755 bp, medians 150 to 179 (T400:39-43). Read length leaves the mass (A3 finding line 39) |
| paired-end | mates count separately | mates count separately, overlap when the fragment is shorter than 2L | 2 starts per fragment | each fragment counts twice: simulated background variance/mean = 3.78/2.00 = 1.9 |
| depth offset | N(L+24)/G | N·L/G | N·25/G | N·d/G |
| NB likelihood | integer; a read in 2.4 bins (T400:39-43) | integer; 0/1 per read per bin, so Poisson marginal for single-end | integer; sparsest: zero fraction 0.886 vs 0.621, half-vs-half r 0.248 vs 0.499 (T394:35-36) | integer; 0/1 per read per bin; a read in 6 to 7 bins, lag-1 autocorrelation 0.987 to 0.995 vs 0.967 to 0.984 for overlap (T401J). Neighbour covariance is ignored by a per-bin likelihood |
| model evidence | reference recipe: imputation 0.4996, seed range 0.035 (T392:16) | not measured | lost to (a) on 16 regions, 3 seeds: imputation 0.457 vs 0.500, deviance skill 0.375 vs 0.543, calibration ratio 1.31 vs 1.06; all start seeds below all reference seeds (T392:16-23). Max: mixed design, cannot yet reject starts; his own test -0.009 deviance explained, interval -0.025 to +0.005 (S24:615, S24:1069) | blind EIC, 1 seed each, seed noise not measured (T399:63): predicted/observed total 0.86 vs 0.59, log slope on Average 0.78 vs 0.59, board position 17/18 vs 17/17 (T399:38-42). A within-space validation table against the overlap arm: not found on any branch I searched |
| to MACS2 p-value / fold change | rescale by d/(L+25), then approximate: ChIP Pearson 0.831 in-bin, 0.921 with a box spread (E2:35-36) | approximate, same class as (a) | exact for observed data (convolve stranded starts); for predictions it needs a variance model (moment match overconfident, T394:23-26) | direct: the count is the MACS2 pileup (SPEC:71); nMSE of the bin mean vs the centre value 0.0003 to 0.026 (T400:54) |
| to 5' cut counts | not reachable | not reachable | identity | not reachable from (d); reachable from the stored starts |

## 4. Recommendation

**Recommended: (d)/(e) as the one Epi4D model space, with two stored records beside it.** Reason, two sentences: (d) is the only space in which the model's output is already the MACS2 pileup, so every p-value and fold-change comparison is direct, and it is built, gated at 0 differing bins and already carries the only retrain evidence we have. Choosing (b) would make ChIP-Atlas exact but would move the approximation from one flagged source into every headline comparison and would bring read length back into the counts.

- Record 1, ENCODE and EpiATLAS: stranded read starts plus d and L (SPEC:65, unchanged), and the (b) view written in the same scan. The (b) view gives a paired (b),(d) example on every BAM-backed track. That is a free calibration set and a "ChIP-Atlas emulation" view.
- Record 2, ChIP-Atlas: the mirrored bigWig and the exact (b) pileup `D` at bin centres. The model space is derived from it by the recipe: de-normalize, recover leftmost positions with the tolerant decoder, place a box of d (fixed per assay) on each read centre, sample at 25i+12. Flag these rows with a processing covariate.

Second line of reasoning (independent of the cost argument). Count where each choice puts its error. Under (d), the error sits in ChIP-Atlas rows only, it has zero mass error, a correct background distribution, and a known form (a +-(l_f - L)/2 blur). Under (b), ENCODE and EpiATLAS test targets, which carry the comparisons with other methods, need an approximate conversion of the model's predictions, in the class that reached Pearson 0.83 to 0.92 (E2:35-36). The simulation also shows the (d) recipe is inside replicate noise for wide features, which most of a histone panel is. Both lines agree.

What would change my mind:
1. The recipe check fails in peaks for the panel's narrow assays (see pass rule). Then use alternative 2.
2. The panel gains many point-source assays (CTCF, POLR2A, transcription factors). The bias (summit 0.8, nMSE 0.27) then hits the main targets.
3. A model trained with recipe rows scores worse on ENCODE validation than without them.

### Alternatives for the PI

| option | what | main trade-off |
|---|---|---|
| 1. (Recommended) One space: (d)/(e). ChIP-Atlas by the symmetric-extension recipe. (b) and starts stored. | as above | ChIP-Atlas narrow peaks are blurred by about +-3 bins; ChIP-Atlas 5' starts do not exist |
| 2. Two spaces with a covariate: ENCODE/EpiATLAS in (d), ChIP-Atlas kept in exact (b), plus a (b) view of ENCODE/EpiATLAS tracks so the model learns (b) to (d) from paired examples | no lossy recipe; the model does the conversion | one more covariate and one more view per track; ChIP-Atlas test targets are scored in (b), outside the competitor spaces |
| 3. One space: (b) everywhere | all three sources exact in count space | read length returns as a 4.2x mass confound and a shape confound; every p-value comparison becomes approximate; reverses the 2026-12-01 ruling; no model has been trained in (b) |

### What the ChIP-Atlas recipe check must measure

Tracks, 5 experiments: single-end 36 bp broad mark (H3K27me3 or H3K9me3); single-end 50 bp narrow mark (H3K4me3); single-end 75 bp H3K27ac; paired-end 100 to 150 bp histone; paired-end ATAC-seq. With only 2: the single-end 50 bp H3K4me3 and the paired-end ATAC-seq. Add the ENCODE-linked ChIP-Atlas experiments (9,980 links, R1 section 4 d1) as a wide check that needs no FASTQ work.

Three tracks per experiment, so the error splits into its two causes:
- T: our convention from FASTQ, space (d), with pseudoreplicate halves.
- E: our BAM pushed through a ChIP-Atlas-style coverage (unstranded, no extension), then the recipe. T vs E isolates the count-space loss.
- C: the real ChIP-Atlas bigWig, then the recipe. E vs C isolates the pipeline (no MAPQ filter, Bowtie2, rmdup, mate counting).

Metrics, each in strata (peak bins from T, flank bins within 1 kb of a peak, background, low-mappability bins; and by read layout and read length across experiments):
1. De-normalization: share of nonzero bases where c·N/1e6 is within 0.01 of an integer.
2. Decoder validity: share of reads the decoder flags as non-modal span; share of bases where coverage rebuilt from the recovered leftmost positions equals D.
3. Mass ratio recipe/T after dividing each by its own N.
4. nMSE and Pearson of log1p counts at 25 bp, against the half-vs-half floor of T (each half x2).
5. Peak summit ratio and summit offset in bins.
6. Background variance/mean ratio, recipe vs T.
7. In comparison space: MACS2 signal p-value from recipe counts vs from T (Pearson, and peak-tile F1 at -log10 p >= 2).

Pass rule, fixed before the run. All must hold on E vs T, and on C vs T outside low-mappability bins:
- metric 1 >= 0.999; metric 2: non-modal reads <= 5% and rebuilt coverage equal on >= 99% of bases;
- mass ratio within 0.95 to 1.05 in every stratum;
- peak-stratum nMSE <= 2x the half-vs-half floor;
- median summit ratio within 0.85 to 1.15;
- background variance/mean within 10% of T;
- p-value Pearson >= 0.95 and peak-tile F1 >= 0.85.
An assay class that fails keeps its ChIP-Atlas rows in exact (b) with a covariate (alternative 2) for that class. The rule is not tuned after the run.
