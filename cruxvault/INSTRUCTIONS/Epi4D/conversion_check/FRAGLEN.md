# Fragment length per experiment for ChIP-Atlas ChIP-seq

Written 2026-12-17. Paths are relative to `cruxvault/INSTRUCTIONS/Epi4D/conversion_check/`. The Fir work folder is `/scratch/mforooz/epi4d_fraglen/` (call this `W`). Scope: ChIP-seq only (histone marks and transcription factors, single-end and paired-end).

Terms used below:
- d is the fragment length, i.e. the length to which the recipe extends each read (`METHODS.md` section 3, step 7).
- Strand cross-correlation is the correlation of the plus-strand read 5' ends with the minus-strand read 5' ends, as a function of the shift between them. Its peak sits at d.
- The phantom peak is a second peak of that curve at the read length L. It comes from mappability, not from fragments.
- ENCODE's d is `estimated_fragment_len` of the ENCODE BAM. It is the truth here, because the reference track (and so the Epi4D count space) is piled up with it.
- "Within 15%" means |d / truth - 1| <= 0.15.

## 1. Result

1. **Established pipeline.** The standard is the ENCODE cross-correlation step: phantompeakqualtools `run_spp.R` on read 1, trimmed to 50 bp, 15 M reads, MAPQ >= 30, with peaks below max(L + 10, 100) bp excluded for histone marks (section 2). MACS2 also estimates d, but from the strongest peaks only and with no phantom-peak exclusion. ChIP-Atlas publishes its MACS2 d in a per-experiment log (section 2.2).
2. **Our numpy copy of the ENCODE step matched ENCODE's d within 10 bp on all 10 ENCODE BAMs** (section 3). It also repaired the failed reference of SRX7267241: 200 bp, not 50 bp.
3. **Route A (bigWig only) does not work.** The fragment signal is about 2% of the unstranded start autocorrelation, and the strand-rule variant returns its own start value (section 4).
4. **Route B (first 5 M reads of the FASTQ) works for conventional ChIP-seq.** With a smoothed SPP peak rule, it was within 15% of the truth on 13 of 13 test experiments and 15 of 16 out-of-sample calibration experiments, and within 10% on 26 of 29 (section 5). It fails on Mint-ChIP-seq, a barcoded ENCODE4 protocol that ChIP-Atlas lists as ChIP-seq (3 of 20).
5. **Tolerance.** Track 2 of the conversion tolerates a d error of 11% to 29% (median 22%); an error within 10% passed on every scored experiment (section 8).
6. **Comparison.** On the 29 conventional experiments, route B was within 10% on 26. The per-target median of today was within 10% on 16 (4 of 13 test, 12 of 16 calibration). The MACS2 model of `DIAGNOSIS.md` was within 10% on 20 (9 of 13 and 11 of 16) at no download cost, and it is the better rule for Mint-ChIP-seq (13 of 20 within 15%).

**Recommendation** (section 9): route B for conventional ChIP-seq, the MACS2 model for Mint-ChIP-seq and as the fallback. Cost for about 11,000 tracks: about 2.3 TB streamed from ENA (none stored), about 10 min per experiment, and 6,500 to 29,000 core-hours depending on how the job is packed.

## 2. Established tools (question 1)

### 2.1 What each tool does

| tool | input | method | phantom peak | low enrichment, broad marks | paired-end | source read |
|---|---|---|---|---|---|---|
| phantompeakqualtools `run_spp.R` (SPP), as the ENCODE ChIP-seq pipeline calls it | tagAlign of read 1, trimmed to 50 bp, subsampled to 15 M reads, MAPQ >= 30, deduplicated | strand cross-correlation at shifts -500 to 1500 bp in 5 bp steps; local maxima; the highest peak outside an exclusion range | peaks in [-500, xmax] are dropped: xmax = max(L + 10, 100) for histone marks, max(L + 10, 50) for transcription factors | no special rule. NSC and RSC (below) and a quality tag of -2 to 2 report a weak fragment peak; the pipeline still uses d | read 1 only, aligned as single-end (`xcor_trim_bp` = 50, `use_filt_pe_ta_for_xcor` = false) | `run_spp.R` lines 13-15, 700-786; `encode_task_xcor.py` `get_exclusion_range_max`; `chip.wdl` lines 175-185, 721-730, 1366-1380 (github.com/kundajelab/phantompeakqualtools, github.com/ENCODE-DCC/chip-seq-pipeline2, master, read 2026-12-17) |
| MACS2 / MACS3 `callpeak` model and `predictd` | BAM or BED of single-end tags | find regions with fold enrichment 5 to 50 (`-m`) in 300 bp windows (`--bw`), pile the plus and minus tags there, cross-correlate the two piles | no exclusion range is documented. In the ChIP-Atlas logs, 172 of 925 models returned d <= tag size + 20 bp; the log also prints "alternative fragment length(s)" | needs paired peaks; when the model fails, `--extsize` is used only with `--fix-bimodal`, else `--nomodel --extsize` | `BAMPE` uses the real fragments; `predictd` in PE mode reports the mean insert length | MACS3 docs `callpeak` and `predictd` pages (macs3-project.github.io/MACS, read 2026-12-17) |
| csaw `correlateReads` and `maximizeCcf` (Bioconductor) | BAM | strand cross-correlation per chromosome, averaged with read-count weights | the read-length spike is named a mapping artefact; the doc page read did not describe how `maximizeCcf` ignores it | none named | proper pairs only; the doc advises `pe="first"` to treat PE data as single-end | rdrr.io/bioc/csaw/man/correlateReads.html |
| deepTools `bamPEFragmentSize` | paired-end BAM | the distribution of insert sizes | not relevant | not relevant | yes; single-end gives read lengths only. No deepTools tool for single-end d was found in the page read | deeptools.readthedocs.io, `bamPEFragmentSize` |
| HOMER `makeTagDirectory` | tags | autocorrelation of tags | not checked | not checked | not checked | homer.ucsd.edu refused the connection (2026-12-17); not read |

NSC (normalized strand coefficient) = cross-correlation at the fragment peak / its value at the largest shift. RSC (relative strand coefficient) = (fragment peak - that value) / (phantom peak - that value). `run_spp.R` sets the quality tag from RSC: -2 below 0.25, -1 below 0.5, 0 below 1, 1 below 1.5, else 2 (lines 774-785).

Availability: phantompeakqualtools, SPP, MACS2/MACS3, HOMER and deepTools are not modules on Fir (`module spider`, 2026-12-17). R 4.3.1 to 4.6.1 is a module; whether `spp` is installed in it was not checked. MACS3 3.0.4 is in the Solar environment. No package was installed. The SPP rule was therefore re-implemented in numpy (`scripts/fraglen_xcor.py`, `estimate`). To run the real SPP, the PI would have to approve an R library with `spp` (Bioconductor/GitHub `kundajelab/phantompeakqualtools`) on Fir.

### 2.2 Does ChIP-Atlas publish a per-experiment d?

Yes, as MACS2 output. ChIP-Atlas v1 serves a processing log per experiment at `https://chip-atlas.dbcls.jp/data/hg38/log/<SRX>.log.txt` (found by URL probing; not listed in the wiki's file table). The log holds the MACS2 2.1.1 `callpeak -f BAM -g hs -q 1e-<05|10|20>` output with the model on: "number of paired peaks", "predicted fragment length is D bps", "alternative fragment length(s)" and "tag size". `scripts/fraglen_calog.py` parses it.

Checked and not found: no `d` column in `experimentList.tab`; no MACS2 `.xls` file; `eachData/log/` answers 404. Places looked: the wiki file-URL section (lines 593-682 of the wiki home page), `sraTailor.sh` line 283 (the MACS2 command), and URL probes under `data/hg38/` (2026-12-17).

Second method for the existing MACS2 rule. `DIAGNOSIS.md` section 3.2 reads the MACS2 d as the width of the shortest peak in the bed05 file. The log d equals that width for 915 of 915 calibration experiments with both values (`results/fraglen_calog_calib.tsv`). So the inference of `DIAGNOSIS.md` holds. The log adds the paired-peak count and the alternative lengths. The PE CUT&Tag experiment SRX24345799 has no MACS2 run in its log.

## 3. Truth check: our cross-correlation against ENCODE's value

Ground truth required by the brief: our cross-correlation must reproduce ENCODE's d on at least 3 development BAMs before it can be the truth for the ChIP-Atlas-only experiments. `scripts/fraglen_xcor.py` ran on the 10 ENCODE BAMs and on our 4 ChIP-Atlas-only BAMs, genome-wide (chr1-22, chrX), read 1 only, MAPQ >= 30 (job 11406468, `results/fraglen_bam.tsv`). It gives three estimates from one curve:
1. the rule of `build_pair.py` (argmax of the raw sum over [max(L + 10, 50), 1000));
2. the SPP emulation (section 2.1);
3. the SPP peak rule on the curve after a 51 bp running mean (call this "smoothed SPP"; `fraglen_xcor.smooth_argmax`). It was added after the first route B results (section 5) and is applied to the saved curves.

| experiment | target, layout, L | ENCODE d | SPP emulation | smoothed SPP | `build_pair.py` rule | RSC |
|---|---|---|---|---|---|---|
| SRX213495 | H3K27me3 SE 36 | 170 | 165 | 172 | 168 | 1.68 |
| SRX2636010 | H3K4me3 SE 76 | 205 | 205 | 202 | 196 | 1.24 |
| SRX10187520 | H3K27ac SE 76 | 245 | 255 | 243 | 231 | 1.32 |
| SRX10976518 | H3K27ac PE 101 | 260 | 260 | 260 | 263 | 1.61 |
| SRX7509294 | CTCF SE 76 | 215 | 210 | 218 | 217 | 1.00 |
| SRX3322800 | POLR2A PE 76 | 100 | 105 | 104 | 106 | 1.04 |
| SRX2410031 | H3K9me3 SE 51 | 200 | 190 | 195 | **61** | 0.59 |
| SRX2409784 | H3K4me1 SE 51 | 180 | 180 | 184 | 181 | 1.15 |
| SRX3322641 | CTCF PE 101 | 215 | 215 | 221 | 219 | 1.55 |
| SRX2156857 | H3K36me3 SE 36 | 190 | 200 | 185 | 188 | 0.73 |
| SRX7267241 | H3K9me3 SE 36 | none | 200 | 200 | **50** | 0.58 |
| SRX6367365 | H3K4me3 SE 51 | none | 255 | 256 | 255 | 1.32 |
| SRX6780885 | H3K27ac SE 75 | none | 240 | 244 | 257 | 1.41 |
| SRX24345799 | H3K27ac PE 150 (CUT&Tag) | none | 380 | 208 | 197 | 1.25 |

Findings:
1. The SPP emulation reproduced ENCODE's d within 10 bp on all 10 ENCODE BAMs (4 exact). The smoothed SPP was within 6 bp on all 10. This verifies the emulation against an independent implementation (ENCODE's own SPP run).
2. The `build_pair.py` rule was within 14 bp on 9 of 10. It failed on the low-enrichment H3K9me3 SE 51 experiment (61 bp, next to its lower bound). It also gave the failed 50 bp for SRX7267241 (`HELDOUT_CAONLY.md`). Both failures come from the bound max(L + 10, 50): ENCODE uses max(L + 10, 100) for histone marks, which removes the tail of the phantom peak.
3. Truth for the ChIP-Atlas-only experiments is therefore the SPP emulation: 200, 255 and 240 bp. For SRX7267241 the reference of `HELDOUT_CAONLY.md` used 50 bp; ENCODE's rule gives 200 bp, close to the H3K9me3 median of 195 bp. SRX24345799 has two peaks of near-equal height (205 and 380 bp; insert-size median 335 bp). It is a CUT&Tag experiment (`HELDOUT_CAONLY.md`, deviation 3), so its truth is ambiguous. It is listed but not counted in the summaries.
4. NSC and RSC from the emulation are not on SPP's scale. SPP computes its correlation over windows of tags; the emulation uses the whole chromosome. Only the peak position was checked against ENCODE.

## 4. Route A: d from the bigWig alone (question 2)

Method (`scripts/fraglen_bw.py`, job 11406468, `results/fraglen_routeA.tsv`). The recipe decoder recovers the leftmost read positions from the bigWig, genome-wide. Two estimators were tested:
- (i) the autocorrelation of the decoded starts at lags 0 to 1500. A plus read at l and the minus reads of its fragments start d - L apart, so a bump is expected at lag d - L. The estimator removes the smooth trend (running median of 101 lags), masks lags within 3 bp of a multiple of L (the decoder echo), and takes the argmax for d in [50, 400) (the rule of `build_pair.py`, `est_d_from_positions`). A variant smooths the curve by 11 lags and detrends by 151 lags.
- (ii) the strand cross-correlation after the recipe's strand rule (`localp1`), run with a start value d0 of 120, 200 and 300 bp.

| estimator | experiments within 15% (ENCODE truth, n = 10) | ChIP-Atlas-only (n = 3) | median absolute error, ENCODE truth |
|---|---|---|---|
| (i) start autocorrelation | 6 | 0 | 31 bp |
| (i) smoothed variant | 1 | 0 | 69 bp |
| (ii) strand rule, d0 = 120 | 0 | 0 | 84 bp |
| (ii) strand rule, d0 = 200 | 6 | 1 | 18 bp |
| (ii) strand rule, d0 = 300 | 2 | 0 | 89 bp |
| per-target median (for comparison) | 6 | 2 | 25 bp |

Estimator (ii) is circular. With smoothed SPP on its curve, it returned 117 to 123 bp for d0 = 120 (13 of 13 experiments), 199 bp for d0 = 200 (12 of 13), and 283 to 299 bp for d0 = 300 (12 of 13). The only exception was POLR2A PE (decoder corrections on 38% of reads). The strand rule places the opposite strand at d0, so the cross-correlation finds d0. It cannot estimate d.

Estimator (i) is no better than the per-target median, and it failed on all 3 ChIP-Atlas-only experiments (95, 106 and 81 bp against 200, 255 and 240 bp). Its peak height (a robust z-score of 2.7 to 6.9) did not separate the correct estimates from the wrong ones, so it gives no usable confidence measure.

Why (i) fails, measured on the exact read positions of the BAMs (no decoder). In an unstranded autocorrelation, a pair of starts at lag k is a plus-minus pair or a same-strand pair. Under pure background, half of all pairs are plus-minus at every lag. At lag d - L, the plus-minus share was 0.466 to 0.520 for the 13 ChIP-seq BAMs (0.794 for the CUT&Tag experiment; `startacf_cross_share_at_peak` in `results/fraglen_bam.tsv`). So the fragment signal is at most about 2% of the autocorrelation. The remaining 98% is same-strand and background clustering, whose shape is not known without strand. The same estimator on the exact BAM positions was within 15% for 0 of 13 experiments (`bam_startacf_d`). The decoder is therefore not the cause. This agrees with the earlier failures (`METHODS.md` section 4; `DIAGNOSIS.md` section 3.2, paired-end).

Other ideas were not tested: a fit of peak shapes in the coverage, and a joint fit of the recipe output to the reference. Both need a model of the same-strand clustering, which the bigWig does not hold.

Verdict: route A does not work. No unstranded bigWig estimator separated the fragment peak from same-strand clustering, and none gave a confidence measure.

## 5. Route B: d from the first N reads of the FASTQ (question 3)

Method (`scripts/fraglen.sbatch` MODE=fastq, `scripts/fraglen_fastq.py`; jobs 11407764 and 11413472; `results/fraglen_routeB.tsv`). It copies the ENCODE cross-correlation step on a prefix of the FASTQ:
1. Stream read 1 of the largest run from ENA over HTTP and keep the first 5 M reads (`curl | gzip -dc | head`). The transfer stops when `head` has its reads. Nothing is stored after the job.
2. Align with bowtie2 2.5.4 (default end-to-end settings, `--reorder`), trimmed to 50 bp from the 3' end (`-3 L-50`), as the ENCODE step (`xcor_trim_bp` = 50). Paired-end data use read 1 only, as ENCODE does.
3. Keep MAPQ >= 30, drop secondary, supplementary and QC-failed records, and remove duplicates by (chromosome, strand, 5' end).
4. Cross-correlate genome-wide (chr1-22, chrX) and apply the SPP emulation and the smoothed SPP (section 3). Prefixes of 0.5, 1, 2 and 5 M reads come from the same alignment.
5. Paired-end data: also stream the first 1 M reads of read 2, align the pairs (`-X 2000`), and take the insert-size median of proper pairs.

Error against the truth (ENCODE's d, n = 10; SPP emulation on our full BAM for the ChIP-Atlas-only experiments, n = 3):

| reads | SPP emulation within 15% (ENCODE / ChIP-Atlas-only) | SPP emulation median absolute error (ENCODE) | smoothed SPP within 15% (ENCODE / ChIP-Atlas-only) | smoothed SPP median absolute error (ENCODE) | smoothed SPP worst error (ENCODE) |
|---|---|---|---|---|---|
| 0.5 M | 3 / 1 | 50 bp | 7 / 2 | 8 bp | 34% |
| 1 M | 4 / 1 | 30 bp | 7 / 2 | 12 bp | 27% |
| 2 M | 8 / 2 | 18 bp | 8 / 3 | 7 bp | 24% |
| 5 M | 8 / 2 | 15 bp | 10 / 3 (POLR2A at exactly 15%) | 5 bp | 15% |

At 5 M reads, the smoothed SPP was within 10% of the truth for 9 of 10 ENCODE experiments and 2 of 3 ChIP-Atlas-only experiments. The two largest errors were POLR2A PE (85 against 100 bp, -15%) and H3K27ac SE 75 (213 against 240 bp, -11%). POLR2A has no clear fragment peak: its curve falls from the phantom peak onward (`results/fraglen_bam.tsv`, RSC 1.04, second and third SPP peaks at 765 and 835 bp). Its d is the first small local maximum after the exclusion bound: 100 bp for ENCODE, 105 bp on our full BAM (bound 86 bp), and 80 to 85 bp on 5 M reads trimmed to 50 bp (bound 60 bp).

Without smoothing, the SPP peak rule is unstable on 5 M reads. Histone curves have a flat top (for example SRX6780885: within 1% of the maximum from 220 to 280 bp), so the raw argmax moved by 20 to 55 bp between the two halves of the same 5 M reads (below). ENCODE runs SPP on 15 M reads; the rule is expected to be steadier there (not measured).

The smoothed SPP was chosen after the first look at the 5 M results (window 51 bp; windows of 21 and 81 bp gave the same count within 15%). Counting the POLR2A error of exactly 15% as within, windows of 21, 51 and 81 bp put 12, 13 and 13 of the 13 experiments within 15%. The rule was then tested out of sample on 36 calibration experiments (below).

Stability and confidence (job 11413472). The same 5 M reads were split into two halves by read parity, and each half was scored alone:
- The two halves differed by 1 to 24 bp (median 4 bp). Every half was within 16% of the truth (worst: POLR2A, 84 bp).
- A full rerun from a new stream gave the same 5 M estimate for 12 of 13 experiments. CTCF SE gave 213 bp in the rerun and 208 bp in the first run (the cause was not checked).
- RSC did not detect bad estimates: the three experiments with RSC < 0.5 (CTCF SE, two H3K9me3) were all within 5% of the truth. With 50 bp reads, the phantom peak of a transcription factor is high, so RSC is low even when the fragment peak is right.
- Proposed failure test: a half-split disagreement above 10% of d, or no local maximum of the smoothed curve outside the exclusion range. No test experiment met either condition, so the test is untested on real failures.

Paired-end insert size (1 M pairs): 262, 122 and 253 bp against ENCODE's 260, 100 and 215 bp. The insert size is a different quantity from ENCODE's read-1 cross-correlation, and it was within 15% for 1 of 3. It is not a substitute for ENCODE's d.

Cost per experiment (5 M reads; medians over 13, range in brackets): stream 222 MB (104 to 450 MB) of read 1 in 109 s (15 to 177 s); paired-end read 2 for the insert, 64 MB more. Alignment 109 s (76 to 303 s) on 16 CPUs. One genome-wide cross-correlation 357 s (295 to 565 s) on 1 CPU with the current FFT code. Peak memory (MaxRSS) was 4.7 to 8.0 GB (`sacct`, job 11413472).

Out-of-sample test on 36 calibration experiments (job 11421837; `results/fraglen_routeB_calib.tsv`). The experiments were drawn with numpy seed 20261217 from the ENCODE-linked histone-mark rows of `results/fraglen_calib.tsv`: 24 paired-end and 12 single-end. Truth is ENCODE's d. The route B rule was fixed before this run. The MACS2 model numbers are its leave-one-out predictions (`results/fraglen_loo.tsv`). Twelve experiments had fewer than 5 M reads in their largest run (2.2 M to 3.5 M); for them route B used the 2 M prefix. ENCODE's assay label comes from `results/fraglen_encode_xcor_qc.tsv`.

| class (ENCODE label, layout) | n | route B within 15% | route B within 10% | MACS2 model within 15% | per-target median within 15% | median absolute error: route B, model, target median |
|---|---|---|---|---|---|---|
| ChIP-seq, single-end | 12 | 11 | 11 | 10 | 11 | 7.5, 12, 17.5 bp |
| ChIP-seq, paired-end | 4 | 4 | 4 | 2 | 3 | 4.5, 21, 20 bp |
| Mint-ChIP-seq, paired-end | 20 | 3 | 2 | 13 | 0 | 78, 15, 87.5 bp |

1. On conventional ChIP-seq, route B was within 10% of ENCODE's d on 15 of 16 experiments. The one failure was H3K36me3 SE 76 (SRX7509235): 217 bp against 170 bp. ENCODE's RSC for it was 0.24, our RSC 0.26. Neither failure test of this section flagged it (the halves were not run on this set; a local maximum existed).
2. Route B fails on Mint-ChIP-seq: 3 of 20 within 15%. ENCODE's d for these experiments is bimodal (105 to 155 bp, or 255 to 375 bp), and route B returned 102 to 405 bp with no clear relation to it. Eleven of the 20 had fewer than 5 M reads in their largest run and used the 2 M prefix, which is less stable (section 5 table); this confound was not separated. ENCODE's phantom peak for them sits at 40 to 55 bp, so ENCODE aligned reads shorter than the 67 bp in SRA; the protocol adds a barcode to the reads (inferred from the phantom position, not checked). The MACS2 model was better on this class (13 of 20).
3. The insert-size median of paired-end data was within 15% of ENCODE's d on 3 of 19.
4. Cost on this set: read 1 stream 206 MB median (97 to 342 MB) in 145 s (11 to 262 s); alignment 98 s (37 to 176 s); one cross-correlation 316 s (128 to 433 s).

## 6. Route C: the MACS2 d of ChIP-Atlas

Route C uses the MACS2 d that ChIP-Atlas already computed (section 2.2). It costs one small HTTPS request per experiment (the log is about 15 kB; the bed05 file also works). Two forms were scored:
1. the raw MACS2 d of the log;
2. the per-(target, layout) model of `DIAGNOSIS.md` section 3.2 (`scripts/fraglen_model.py`, `results/fraglen_model.tsv` as of 2026-12-17 14:24), which maps the MACS2 d to ENCODE's d.

Calibration set (`results/fraglen_loo.tsv`, `results/fraglen_calog_calib.tsv`; 882 ENCODE-linked experiments with ENCODE's d; the model numbers are leave-one-out):

| layout | n | raw MACS2 d within 15% | model within 15% | per-target median within 15% | median absolute error: model, target median |
|---|---|---|---|---|---|
| single-end | 456 | 179 (39%) | 389 (85%) | 343 (75%) | 12.5 bp, 15 bp |
| paired-end | 426 | 145 (34%) | 302 (71%) | 65 (15%) | 15 bp, 70 bp |

The raw MACS2 d is a poor estimate of ENCODE's d for histone marks. MACS2 builds its model in the strongest peaks only, and with no exclusion range it falls on the phantom peak: 172 of 925 logs gave d <= tag size + 20 bp. The alternative lengths of the log did not help: on 111 such experiments, the first alternative above tag size + 20 was within 15% of ENCODE's d for 28% (model: 78%; target median: 75%). The paired-peak count (1,852 to 147,013; median 34,885) did not predict the error either: for CTCF and POLR2A the lowest and highest quartiles had the lower shares within 15% (0.67 and 0.74 against 0.95 and 0.95).

Where the paired-end weakness comes from (`results/fraglen_encode_xcor_qc.tsv`, from ENCODE's `ChipAlignmentEnrichmentQualityMetric` records, read 2026-12-17; RSC computed from its `corr_estimated_fragment_len`, `corr_phantom_peak` and `min_corr`). Of the 440 paired-end calibration experiments, ENCODE lists 293 as Mint-ChIP-seq (a barcoded, multiplexed ChIP protocol) and 147 as ChIP-seq; ChIP-Atlas lists all of them as ChIP-seq. The model was within 15% for 61% of the Mint-ChIP-seq experiments, 83% of the paired-end ChIP-seq experiments and 84% of the single-end ones. Mint-ChIP-seq has weak fragment peaks: median RSC 0.78, against 1.39 for paired-end ChIP-seq. Across all paired-end experiments, the model's share within 15% rose with ENCODE's RSC:

| ENCODE RSC | n | model within 15% |
|---|---|---|
| <= 0.5 | 37 | 46% |
| 0.5 to 0.8 | 143 | 55% |
| 0.8 to 1 | 124 | 73% |
| 1 to 1.5 | 59 | 75% |
| > 1.5 | 77 | 95% |

My reading (not tested): when the fragment peak is weak, ENCODE's d is the highest of several near-equal local maxima, so it carries sampling noise that no outside estimate can reproduce.

On the 13 test experiments, see section 7. The model failed on the paired-end H3K27ac experiment SRX10976518 (115 bp against 260 bp): its "split" rule chose the low mode. This is the paired-end histone weakness that `DIAGNOSIS.md` already names (0.48 to 0.78 within 15% by target).

## 7. All methods on the 14 test experiments (question 4)

Table: d in bp per experiment (`results/fraglen_compare.tsv`). Truth: ENCODE's d for the first 10 rows, the SPP emulation on our full BAM for the 3 ChIP-Atlas-only rows. Bold marks an error above 15%.

| experiment | target, layout | truth | per-target median (today) | MACS2 d, raw (route C) | MACS2 model (route C, `DIAGNOSIS.md`) | start autocorrelation (route A) | 5 M reads, smoothed SPP (route B) |
|---|---|---|---|---|---|---|---|
| SRX213495 | H3K27me3 SE | 170 | 190 | **199** | **200** | **228** | 170 |
| SRX2636010 | H3K4me3 SE | 205 | 200 | 217 | 205 | **157** | 201 |
| SRX10187520 | H3K27ac SE | 245 | 215 | 243 | 230 | 248 | 240 |
| SRX10976518 | H3K27ac PE | 260 | **215** | 273 | **115** | 222 | 250 |
| SRX7509294 | CTCF SE | 215 | **180** | **158** | **160** | 239 | 208 |
| SRX3322800 | POLR2A PE | 100 | **132.5** | **116** | 91 | **161** | 85 |
| SRX2410031 | H3K9me3 SE | 200 | 195 | **50** | 200 | 214 | 205 |
| SRX2409784 | H3K4me1 SE | 180 | 200 | **221** | 184 | 163 | 181 |
| SRX3322641 | CTCF PE | 215 | **180** | 222 | 218 | 229 | 222 |
| SRX2156857 | H3K36me3 SE | 190 | 190 | **291** | **219** | **235** | 185 |
| SRX7267241 | H3K9me3 SE | 200 | 195 | **36** | 200 | **95** | 195 |
| SRX6367365 | H3K4me3 SE | 255 | **200** | 268 | 247 | **106** | 255 |
| SRX6780885 | H3K27ac SE | 240 | 215 | 271 | 230 | **81** | 213 |
| SRX24345799 | H3K27ac PE, CUT&Tag | 380 or 205 (two peaks) | 215 | no MACS2 run | 130 | not scored | 201 |

Summary over the 13 ChIP-seq rows (CUT&Tag left out):

| method | within 15% | within 10% | median absolute error | failures (no estimate) |
|---|---|---|---|---|
| per-target median (today) | 8 | 4 | 25 bp | 0 |
| MACS2 d, raw | 6 | 5 | 29 bp | 0 (2 at the phantom peak: 50, 36) |
| MACS2 model | 9 | 9 | 8 bp | 0 |
| start autocorrelation | 6 | 4 | 45 bp | 0 |
| 5 M reads, smoothed SPP | 13 (POLR2A at exactly 15%) | 11 | 5 bp | 0 |

Against the tolerance of section 8, an error within 10% passes all 11 scored experiments. Route B was within 10% on 11 of 13 and within 15% on 13 of 13. The per-target median was within 10% on 4 of 13.

## 8. Error in d that the conversion tolerates (question 4)

Method (`scripts/fraglen_tolerance.py`, `results/fraglen_tolerance.tsv`). For each experiment, the rows `t2_localp1_assay` (recipe d = per-target median) and `t2_localp1_oracle` (recipe d = reference d) differ only in d. A wrong d scales the extended mass. The measured peak mass ratio (assay over oracle) equalled d_assay / d_ref within 0.013 on 13 of 14 experiments. The exception is SRX7267241, whose 50 bp reference boxes do not scale linearly. The nMSE then grows as nMSE(oracle) + Q (m - 1)^2, with m the mass ratio and Q fitted per experiment from the two rows. The frozen rule (nMSE <= floor; background variance/mean ratio in [0.8, 1.4]) then gives the largest |d error| that still passes on track 2.

| experiment | target, layout | ENCODE or reference d | tolerated d too short | tolerated d too long | limited by |
|---|---|---|---|---|---|
| SRX10187520 | H3K27ac SE | 245 | 24% | 24% | nMSE; 1.4 bound |
| SRX10976518 | H3K27ac PE | 260 | 15% | 27% | 0.8 bound; nMSE |
| SRX213495 | H3K27me3 SE | 170 | 22% | 22% | nMSE |
| SRX2636010 | H3K4me3 SE | 205 | 29% | 23% | 0.8 bound; 1.4 bound |
| SRX3322800 | POLR2A PE | 100 | 18% | 20% | 0.8 bound; nMSE |
| SRX7509294 | CTCF SE | 215 | 27% | 16% | nMSE; 1.4 bound |
| SRX2409784 | H3K4me1 SE | 180 | 26% | 28% | 0.8 bound; nMSE |
| SRX3322641 | CTCF PE | 215 | 15% | 18% | 0.8 bound; nMSE |
| SRX24345799 | H3K27ac PE | 197 | 22% | 23% | 0.8 bound; nMSE |
| SRX6367365 | H3K4me3 SE | 255 | 11% | 11% | nMSE |
| SRX6780885 | H3K27ac SE | 257 | 27% | 27% | nMSE |

Two rows are left out: SRX2156857 (the two d values were equal, so Q is unknown) and SRX2410031 (|m - 1| = 0.026 is too small for a stable Q). SRX7267241 is left out because its reference d (50 bp) was a failed estimate.

Result: track 2 tolerates a d error of 11% to 29% (median 22% too short, 23% too long; n = 11). An error within 10% passes on all 11 experiments. An error of 15% passes on 10 of 11; it fails SRX6367365 (tolerance 11%).

Track 3 (`@mm`) depends little on d, because the mappable-mass depth scaling absorbs the mass error. Over the same pairs, the d error of 2% to 22% changed the track 3 nMSE by 0% to 17% (relative). No track 3 verdict changed because of d alone, except for SRX7267241. Production data have no reference to scale against. So the track 2 tolerance applies to any use of the counts without depth rescaling.

## 9. Recommendation and cost (question 5)

**Rule.**
1. Conventional ChIP-seq, single-end and paired-end: route B. Stream the first 5 M reads of read 1 of the largest run; align trimmed to 50 bp; MAPQ >= 30; deduplicate; smoothed SPP (51 bp running mean, highest local maximum above max(L + 10, 100) bp for histone marks and max(L + 10, 50) bp for transcription factors). Code: `scripts/fraglen_fastq.py` with `fraglen_xcor.smooth_argmax`.
2. Mint-ChIP-seq: the MACS2 model of `DIAGNOSIS.md` (route C). Route B failed on 17 of 20 of them. ChIP-Atlas has no field for the protocol, so these experiments must be found another way (for example their ENCODE link, or the SRA library description); this was not built.
3. Fallback to the MACS2 model when route B has no local maximum, when fewer than 2 M reads are available, or when the stream fails. The two halves of the 5 M reads can serve as a stability check (disagreement above 10% of d), but this check was never triggered on 13 test experiments, so its value is unknown.
4. Paired-end data: do not use the insert size. It was within 15% of ENCODE's d on 1 of 3 test and 3 of 19 calibration experiments, because ENCODE's d comes from read 1 alone.
5. Controls (input DNA): not tested. My intent is to give a control the d of its ChIP experiment, because the control has no fragment enrichment to measure.

**Error, rule against today.** Conventional ChIP-seq (29 experiments): route B within 15% on 28 and within 10% on 26, median error 5 to 7.5 bp; the per-target median within 10% on 16; the MACS2 model within 15% on 21 and within 10% on 20.

**Cost for about 11,000 tracks** (measured on the 13 test and 36 calibration experiments; the production job would compute one curve instead of three or four):

| item | per experiment (median, range) | 11,000 tracks |
|---|---|---|
| ENA transfer, read 1 only | 206 to 222 MB (97 to 450 MB) | about 2.3 TB streamed, nothing stored |
| stream time | 109 to 145 s (11 to 262 s) | depends on ENA; 1 to 10 MB/s per stream here |
| alignment, 16 CPUs | 98 to 109 s (37 to 303 s) | about 4,800 core-hours |
| one cross-correlation, 1 CPU | 316 to 357 s (128 to 565 s) | about 1,000 core-hours |
| wall time per experiment | about 10 min | about 100 h at 18 parallel jobs |

Core-hours: about 6,500 if alignment and cross-correlation are packed as separate steps; about 29,000 if each job holds 16 CPUs for its whole 10 min, as the test job did. The cross-correlation runs an FFT over the whole genome; it needs only lags up to 600 bp, so a direct pair count would be faster (not built).

**Cheaper alternative.** The MACS2 model costs one 15 kB request per experiment. On conventional ChIP-seq it was within 15% on 21 of 29 and within 10% on 20 of 29, so about a quarter of experiments would exceed the tolerance. Route B is the better rule where it applies, at the cost above.

**Decisions made here** (2026-12-17; the PI can reverse any; logged here because the brief allows no other file):
1. Smoothed SPP (51 bp running mean) in place of the raw SPP argmax for route B. Options: raw SPP rule; smoothing of 21, 51 or 81 bp. Reason: at 5 M reads the raw rule moved by 20 to 55 bp between halves of the same reads; 51 and 81 bp gave 13 of 13 within 15%, 21 bp gave 12. The choice was made on the test set and then tested on 36 calibration experiments.
2. 5 M reads. Options: 0.5, 1, 2, 5 M. Reason: the smallest prefix that put every test experiment within 15%.
3. Truth for the ChIP-Atlas-only experiments: our SPP emulation on the full BAM. Reason: it matched ENCODE within 10 bp on 10 BAMs, and the `build_pair.py` rule failed on two low-enrichment experiments.
4. The CUT&Tag experiment SRX24345799 is listed but not counted. Reason: its curve has two near-equal peaks (205 and 380 bp), and CUT&Tag is not ChIP-seq.

## 10. What was not checked

- The real SPP (`run_spp.R`) was not run; it is not installed on Fir or Solar. The numpy emulation matched ENCODE's d within 10 bp on 10 BAMs, but its NSC and RSC are not on SPP's scale.
- Route B on 15 M reads (ENCODE's subsample size) was not run. Whether the unsmoothed SPP rule then matches ENCODE's d as closely as the smoothed rule does at 5 M is not known.
- The proposed failure test of route B (half-split disagreement above 10%, or no local maximum) never fired. The one conventional failure (SRX7509235) had a local maximum, and the halves were not run on the calibration set. So route B has no proven failure detector.
- Controls (input DNA) were not tested. They have no enrichment, so their cross-correlation may have no fragment peak.
- Transcription factors other than CTCF and POLR2A, and histone marks absent from the test and calibration draws.
- ChIP-Atlas v2 files (MACS3 `BAMPE` for paired-end) and the effect of v2 trimming on the MACS2 log route.
- The end-to-end effect on the conversion: no recipe track was rebuilt with the route B d. Section 8 relates the d error to nMSE through the existing oracle and assay rows only.
- Why the CTCF SE rerun gave 213 bp against 208 bp in the first run.
- ENA throughput at scale: up to 18 parallel streams here ran at about 1 to 10 MB/s each; 11,000 streams were not tested.
- How to find Mint-ChIP-seq experiments among the ChIP-Atlas rows, and how many there are.
- Whether route B on Mint-ChIP-seq improves with 5 M reads (11 of its 20 calibration runs had fewer) or with barcode trimming.
- HOMER and csaw `maximizeCcf` internals (docs not read; see section 2.1).

## 11. Scripts, tables and jobs

Scripts (`scripts/`):
- `fraglen_xcor.py`: strand cross-correlation of a BAM; the SPP emulation (`estimate`) and the smoothed SPP (`smooth_argmax`) shared by all routes.
- `fraglen_bw.py`: route A on a ChIP-Atlas bigWig.
- `fraglen_fastq.py`: route B on the first N reads (prefixes, or two halves with `hN`).
- `fraglen.sbatch`: Fir array job; MODE=bam (BAM check and route A) or MODE=fastq (route B); TABLE, NS and OUTTAG select the experiments, the read counts and the output name.
- `fraglen_calog.py`: route C, the ChIP-Atlas log parser.
- `fraglen_tolerance.py`: section 8.
- `fraglen_analyze.py`: all tables below from the Fir outputs.
The earlier `fraglen_calib.py`, `fraglen_model.py` and `fraglen_eval.py` belong to `DIAGNOSIS.md` and were not changed.

Tables (`results/`):
- `fraglen_experiments.tsv`, `fraglen_experiments_calib.tsv`: the 14 test and 36 calibration experiments, ENA runs and URLs.
- `fraglen_bam.tsv`: section 3. `fraglen_routeA.tsv`: section 4. `fraglen_routeB.tsv`, `fraglen_routeB_calib.tsv`: section 5. `fraglen_calog_test.tsv`, `fraglen_calog_calib.tsv`, `fraglen_encode_xcor_qc.tsv` (ENCODE's cross-correlation QC of the calibration BAMs; written by an inline pandas step from the ENCODE search `type=ChipAlignmentEnrichmentQualityMetric`, not by a script): section 6. `fraglen_compare.tsv`, `fraglen_summary.tsv`: section 7. `fraglen_tolerance.tsv`: section 8.

Jobs (Fir, account def-maxwl):
- 11406468 (MODE=bam, 14 tasks, 4 CPUs, 32,000 MB): BAM cross-correlation 19 to 38 min, then route A 22 to 33 min per experiment; MaxRSS up to 12.1 GB.
- 11406469: first route B array, cancelled. Its byte count read the whole FASTQ (`tee` kept reading after `head` closed); fixed in the script.
- 11407764 (MODE=fastq, 14 tasks, 16 CPUs, 64,000 MB): route B at 0.5, 1, 2 and 5 M reads.
- 11413472 (same, NS=5000000,h5000000): route B at 5 M and its two halves; a second stream of every experiment.
- 11414912 and 11421047: first runs on the 36 calibration experiments; cancelled and their outputs deleted. The array script read its table row with `IFS=$'\t' read`, which merges empty tab-separated fields. The calibration table has an empty `bam` column, so the fields shifted: paired-end tasks streamed read 2 and treated a URL as the class, and single-end tasks fell back to a wrong local FASTQ. The script now reads the row with a `|` separator. The 14 test experiments were not affected: their shifted field (`url2` of single-end rows) comes after every field the route B step uses, and no test task used the local fallback except SRX24345799, whose fields were complete.
- 11421837 (MODE=fastq, TABLE=fraglen_experiments_calib.tsv, NS=1000000,2000000,5000000, at most 18 tasks at once): route B on the 36 calibration experiments.
Outputs: `W/out/*.json`, logs `W/logs/`. The JSON files (1.8 MB for the test set) were copied to the laptop scratch space for `fraglen_analyze.py`; no FASTQ, BAM or bigWig left the cluster.
