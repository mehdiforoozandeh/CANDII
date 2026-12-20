# Second fresh held-out test: the variable-span decoder

Written 2026-12-18. Paths are relative to `cruxvault/INSTRUCTIONS/Epi4D/conversion_check/`. The Fir work folder is `/scratch/mforooz/epi4d_fresh2/` (call this `F2`). The recipe is `METHODS.md` section 3 as revised on 2026-12-18, before this batch was drawn. The pass rule is the frozen rule of `../VISION.md` section 7 (PI ruling 18); it was not changed.

Terms used below (as in `FRESH.md`):
- Track 1 is the reference (the ENCODE filtered BAM, piled up with ENCODE's own d). Track 2 is the same reads passed through ChIP-Atlas-style coverage and the recipe. Track 3 is the real ChIP-Atlas bigWig through the recipe, depth-matched by mappable mass.
- The floor is the nMSE of one random half of the reference reads against the other half. "x floor" is nMSE divided by the floor.
- A pair passes when, for track 2 and for track 3, (1) nMSE in peak bins is at or below the floor and (2) the background variance/mean ratio, recipe over reference, is in 0.8 to 1.4.
- The decoder span L is the read span that the decoder (`METHODS.md` section 3, step 4) assumes. The knee span is the L chosen by the new rule of step 3 (section 3 below).
- Mint-ChIP-seq is the barcoded, multiplexed ChIP-seq protocol of the Bernstein lab that ENCODE lists under that `assay_title`.

## 1. Result

1. **Second fresh batch: 5 of 7 pairs pass** (`results/fresh2_verdict.tsv`). `scripts/verdict.py` and the independent standard-library script `scripts/fresh_side.py` agreed on all 7. The 5 pairs that are not Mint-ChIP-seq pass. Both Mint-ChIP-seq pairs fail.
2. **The decoder fix works.** With the knee span, track 2 decoded 0.997 to 1.006 reads per true read on all 7 fresh pairs (`t2_reads_over_ref_reads` in `results/fresh2_metrics.tsv`), and on the spent Mint-ChIP-seq pair SRX11167171 1.000 in place of 1.362. Track 3 of that pair decoded 1.066 reads per reference read, where ChIP-Atlas holds 1.067 times the reference's reads (N_ca / N_ref): the decoded reads equal N. Its track 2 went from 1.22x to 0.48x the floor, and track 3 from 0.69x to 0.67x. The pair now passes.
3. **Regression, 20 spent pairs: no pair that passed fails** (17 passed before, 18 pass now; `results/fresh2_regress.tsv`). On 17 pairs the knee chose the old spans, and every deciding metric was equal to the old run, so the code path reproduces the old recipe. Three pairs changed span: SRX11167171 (now passes), and two pairs whose track 2 nMSE moved by about 0.01x the floor (SRX3322469, SRX6780885). The two old fails stay fails, for their known reference causes (`FRESH.md` section 4.1; reference d of SRX7267241).
4. **Why the two Mint-ChIP-seq pairs fail** (section 5): SRX11159914 (H3K36me3) has a route C fragment length of 120 bp against ENCODE's 240 bp; with the reference's own d, track 2 passes and track 3 still fails (1.34x the floor). SRX11167263 (H3K27ac) fails track 3 by a small margin (1.02x the floor; background 0.92); d is within 5%, and with the reference's own d it still fails (1.07x). The decoder is not the cause in either pair: decoded reads equal the true reads on track 2 and N on track 3.
5. **Size of the class in production** (section 6): 0 of the 10,941 kept ChIP-Atlas ChIP-seq and control measurements are Mint-ChIP-seq by ENA text, and none can be by ENCODE link (row 12 removed every ENCODE-linked experiment). 2,306 of them (21.1%) have variable read length in ENA metadata. The knee rule handles both cases from the bigWig. So the FASTQ fallback for Mint-ChIP-seq is not needed for the kept set.

## 2. Procedure

1. **Fix of the check.** `scripts/select_pairs.py` (mode `fresh2`) rejects a pair unless every FASTQ in the `derived_from` list of the chosen ENCODE BAM carries an SRA run of the SRX (`CHECK_BAM_FASTQS`). The pass rule was not touched.
2. **Development of the decoder fix** on spent data only (section 3): 8 spent pairs, chr8 and chr21, job 11515861 (`scripts/fresh2_decoder_dev.py`, `fresh2_decoder_dev.sbatch`; `results/fresh2_decoder_dev.tsv`, `fresh2_decoder_dev_spans.tsv`, `fresh2_knee_dev.tsv`).
3. **Recipe written first.** The knee rule went into `METHODS.md` section 3, step 3, and the selection rule into section 5, before the draw (METHODS.md saved at 12:44:34 UTC; the first draw started at 12:44:46 UTC by the Solar clock).
4. **Regression.** All 20 spent pairs, genome-wide, with the d tables and seeds of `FRESH.md` and `--knee-span` (job 11518203; `scripts/fresh2_pair.sbatch`; `scripts/fresh2_regress.py`).
5. **Draw.** `select_pairs.py fresh2`, seed 20261218, on Solar (`pairs_all2.tsv.gz`), with 8 classes (section 4). Excluded: the 20 spent experiments, their ENCODE experiments and cell types, the ChIP-Atlas-only held-out experiments, and the 925 fragment-length calibration experiments. The first draw found no Mint-ChIP-seq pair in 50 tries: most Mint-ChIP-seq ENCODE replicates hold the runs of several SRX, so the one-replicate test fails. Before any download, the two Mint-ChIP-seq classes were restricted to rows whose ChIP-Atlas runs equal all runs of the ENCODE experiment (a necessary condition of that test; `../DECISIONS.md` row ai). The redraw picked the same pairs in the five other classes (`results/fresh2_select_log_draw1.tsv`, `results/fresh2_select_log.tsv`).
6. **Reference check, second method.** `scripts/fresh_refcheck.py` on the 7 pairs: every reference FASTQ carries an SRA run; 0 reads from other FASTQs (`results/fresh2_refcheck.tsv`).
7. **d.** Route B streams (`fraglen.sbatch` MODE=fastq, NS=2000000,5000000, job 11519629; `results/fresh2_ena_runs.tsv`), then `scripts/fresh_dtable.py` (`results/fresh2_dtable.tsv`). Reference d: `encode_fraglen.py pairs` (`results/fresh2_enc_fraglen.tsv`).
8. **Tracks and metrics.** `scripts/fresh2_download.sbatch` (job 11519600), `scripts/fresh2_pair.sbatch` (job 11522758), then `summarize.py`, `verdict.py`, `fresh_side.py`.

## 3. The decoder fix

Cause (`FRESH.md` section 4.2). The decoder assumes one span L. A read longer than L leaves coverage after l + L, and the decoder opens a new read there. A read shorter than L is ended early by the cancel step and counts once. The spent Mint-ChIP-seq pair has two read spans, 58 bp (45%) and 76 bp (40%), i.e. read 1 after ENCODE's barcode trimming and read 2 (`results/fresh2_decoder_dev_spans.tsv`). ChIP-Atlas lists 67 bp, the mean of the two mates; the SRA spots hold 134 bases, so the metadata shows a fixed length.

Method. The decoded read count r(L), as a function of the decoder span, is a survival curve of the span distribution: each step L to L + 1 removes about the reads of span L + 1, and above the longest common span r(L) is nearly flat. So the last large step marks the span the decoder needs, and it is visible in the coverage alone. Rule (`recipe.knee_L`): scan L0 - 15 to L0 + 31 on the last chromosome; L = 1 + the largest L whose step removes at least 0.5% of the decoded reads. The rule is applied to track 2 and to track 3 the same way, from the metadata read length L0. A high quantile of the BAM spans was not used, because production has only the bigWig.

Development (chr8 and chr21, `results/fresh2_knee_dev.tsv`):

| pair | spans of the reference reads | knee L, track 2 / track 3 | decoded per true read, track 2 at the knee | old L, track 2 / track 3 |
|---|---|---|---|---|
| SRX11167171 H3K36me3 PE, Mint-ChIP-seq | 58 (45%), 76 (40%) | 76 / 76 | 1.000 (1.36 at 58) | 58 / 64 |
| SRX213495 H3K27me3 SE 36 | 36 only | 36 / 36 | 1.000 | 36 / 36 |
| SRX24345799 H3K27ac PE 150 | 150 (86%), shorter | 150 / 150 | 1.007 | 150 / 150 |
| SRX3322469 H3K27ac PE | 100 (97%), up to 110 | 101 / 102 | 1.006 | 100 / 102 |
| SRX3322800 POLR2A PE 76 | 76 (68%), 75, 74 | 76 / 76 | 1.002 | 76 / 76 |
| SRX5457440 POLR2A PE 76 | 76 (68%), 75, 74 | 76 / 76 | 1.003 | 76 / 76 |
| SRX6780885 H3K27ac SE 75 | 75 (68%), 74, 73 | 76 / 75 | 1.001 | 75 / 75 |
| SRX7509294 CTCF SE 76 | 76 (99%) | 76 / 76 | 1.004 | 76 / 76 |

The knee step removed 0.66% to 38% of the decoded reads; every step above the knee removed 0.47% or less. Besides the Mint-ChIP-seq pair, four spent pairs have variable read length (14% to 33% off the modal span, mostly shorter reads); the knee kept their decoding at 1.001 to 1.007 reads per true read.

Regression (genome-wide, `results/fresh2_regress.tsv`):

| pair | span change, track 2 / track 3 | track 2 x floor, old / new | track 3 x floor, old / new | pair, old / new |
|---|---|---|---|---|
| SRX11167171 H3K36me3 PE, Mint-ChIP-seq | 58 to 76 / 64 to 76 | 1.22 / 0.48 | 0.69 / 0.67 | fail / pass |
| SRX3322469 H3K27ac PE | 100 to 101 / none | 0.371 / 0.378 | 0.56 / 0.56 | pass / pass |
| SRX6780885 H3K27ac SE | 75 to 76 / none | 0.621 / 0.635 | 0.37 / 0.37 | pass / pass |
| 17 other pairs | none | equal | equal | 15 pass, 2 fail, unchanged |

Track 3 background of SRX11167171 went from 1.12 to 1.16. Side rows over the 20 pairs: MACS2 model only 15 of 20, per-target median 13 of 20, the reference's own d 19 of 20 (`results/fresh2_regress_side.tsv`).

## 4. Second fresh list and verdict

| class | experiment | ENCODE experiment, BAM | target, layout, read length | ENCODE assay | cell type |
|---|---|---|---|---|---|
| Mint-ChIP-seq, narrow mark | SRX11167263 | ENCSR398QLU, ENCFF816ZWO | H3K27ac PE 67 | Mint-ChIP-seq | CD8 T cells |
| Mint-ChIP-seq, broad mark | SRX11159914 | ENCSR245KON, ENCFF572SKH | H3K36me3 PE 67 | Mint-ChIP-seq | natural killer cells |
| H3K9me3 or H3K27me3, single-end 36 bp | SRX136977 | ENCSR035QNZ, ENCFF689IUG | H3K9me3 SE 36 | Histone ChIP-seq | pancreas |
| transcription factor, paired-end | SRX3322195 | ENCSR401ORC, ENCFF170ZWT | POLR2A PE 101 | TF ChIP-seq | vagina |
| transcription factor, single-end | SRX2636093 | ENCSR619IUE, ENCFF104MGD | CTCF SE 50 | TF ChIP-seq | bipolar spindle neurons |
| histone, single-end | SRX3010209 | ENCSR785DJD, ENCFF301NCN | H3K4me3 SE 76 | Histone ChIP-seq | gastrocnemius medialis |
| histone, paired-end | SRX13006714 | ENCSR358AOC, ENCFF882MMT | H3K4me1 PE 101 | Histone ChIP-seq | motor neurons |

The "other mark" class (H3K79me2, H3K4me2, H3K9ac, H2AFZ, H4K20me1) had 0 eligible rows again.

d and spans per experiment (`results/fresh2_dtable.tsv`, `results/fresh2_enc_fraglen.tsv`, `results/fresh2_metrics.tsv`):

| experiment | route, reason | recipe d | ENCODE d | error | knee L, track 2 / track 3 | modal span of the BAM, share off it |
|---|---|---|---|---|---|---|
| SRX11167263 | C, Mint-ChIP-seq | 115 | 110 | +5% | 76 / 76 | 58, 52% |
| SRX11159914 | C, Mint-ChIP-seq | 120 | 240 | -50% | 76 / 76 | 58, 53% |
| SRX136977 | B, 5 M reads | 155 | 145 | +7% | 36 / 36 | 36, 0% |
| SRX3322195 | C, stream gave 1.72 M reads | 156 | 150 | +4% | 100 / 101 | 100, 1.3% |
| SRX2636093 | B, 5 M reads | 104 | 105 | -1% | 50 / 50 | 50, 0.3% |
| SRX3010209 | B, 2 M prefix (stream 2.38 M reads) | 201 | 195 | +3% | 76 / 76 | 76, 0.7% |
| SRX13006714 | B, 5 M reads | 168 | 165 | +2% | 100 / 101 | 100, 1.9% |

Verdict, revised recipe (`results/fresh2_side.tsv`, kind `assay`; tracks `t2_localp1_assay` and `t3_localp1_assay@mm`):

| experiment | floor nMSE | track 2 x floor | track 2 background | track 3 x floor | track 3 background | pair |
|---|---|---|---|---|---|---|
| SRX11167263 H3K27ac PE, Mint-ChIP-seq | 0.0902 | 0.95 | 0.94 | **1.02** | 0.92 | **fail** |
| SRX11159914 H3K36me3 PE, Mint-ChIP-seq | 0.628 | **2.28** | **0.73** | **2.81** | **1.52** | **fail** |
| SRX136977 H3K9me3 SE 36 | 2.24 | 0.68 | 1.09 | 0.66 | 1.11 | pass |
| SRX3322195 POLR2A PE | 0.198 | 0.09 | 0.99 | 0.36 | 1.13 | pass |
| SRX2636093 CTCF SE 50 | 0.0919 | 0.33 | 1.05 | 0.36 | 1.10 | pass |
| SRX3010209 H3K4me3 SE 76 | 0.131 | 0.43 | 1.12 | 0.42 | 1.09 | pass |
| SRX13006714 H3K4me1 PE | 1.67 | 0.08 | 1.02 | 0.43 | 1.14 | pass |

Side rows (pairs passing of 7): MACS2 model only 4; per-target median 4; the reference's own d 5, with the same two fails.

## 5. Cause of each fail

### 5.1 SRX11159914, H3K36me3 Mint-ChIP-seq: route C d is half the reference d

1. The decoder is right: track 2 decoded 1.000 reads per true read, and track 3 1.112 reads per reference read, where ChIP-Atlas holds 1.123 times the reference's reads.
2. d is wrong: route C (the MACS2 model, used for every Mint-ChIP-seq experiment) gave 120 bp; ENCODE's d is 240 bp. The MACS2 d of ChIP-Atlas was 286 bp, and the model mapped it to 120. Route B, which the recipe does not use for Mint-ChIP-seq, gave 344 bp. Peak mass of track 2 was 0.51 of the reference, as d 120 / 240 predicts.
3. With the reference's own d, track 2 passes (0.56x the floor, background 1.01), and track 3 still fails (1.34x, background 1.07). So a second, smaller cause is on track 3 only. It was not found. Candidates, not tested: the ChIP-Atlas read set (it keeps reads with MAPQ < 30 and deduplicates single mates), and the placement of minus reads of 58 bp with the span 76 (18 bp too far right).

### 5.2 SRX11167263, H3K27ac Mint-ChIP-seq: track 3 just above the floor

1. The decoder is right: 0.997 decoded reads per true read on track 2; track 3 decoded 1.081 reads per reference read against 1.082 for N.
2. d is close: 115 bp against 110 bp. With the reference's own d, track 3 is 1.07x the floor and track 2 1.03x, so d is not the cause.
3. Track 2 passes at 0.95x the floor, close to it. This pair has a small floor (0.090; a narrow mark at high depth), so a small placement error weighs more. One candidate is the span: minus reads of read 1 (58 bp) get the end l + 76, 18 bp too far right. The cause was not tested.

Class question. Both fresh Mint-ChIP-seq pairs fail and the spent one passes. The decoder fault of `FRESH.md` is fixed, but Mint-ChIP-seq is not yet reliable in the check: route C d failed once (-50%), and a residual error of about 1.0x to 1.3x the floor remained on track 3 with the correct d. Section 6 gives the size of this class in production.

## 6. Mint-ChIP-seq and variable read length among the kept measurements

Source: `../evidence/tables/R6_chipatlas_in_scope_experiments.tsv.gz` (kept = 1; ATAC-seq and DNase-seq excluded; 10,941 measurements), joined with `1_survey_all_experiments.tsv.gz` (branch `origin/data-acquisition/t405-epi4d-build`) for layout and read length, and with ENA run metadata (`portal/api/search`, `result=read_run`; 14,107 runs; `scripts/fresh2_ena_meta.py`, `scripts/fresh2_kept_summary.py`; `results/fresh2_kept_readlength.tsv`).

1. **Mint-ChIP-seq: 0 of 10,941.** By ENA text ("mint-chip", "mintchip" or "mint chip" in the experiment title, library name, construction protocol, study title or sample title): 0. Second method, the ENA text of the survey table (`ena_blob`): 0. No kept measurement shares a run with an ENCODE experiment (row 12 drops those), so none can be Mint-ChIP-seq by ENCODE link. ENCODE lists 987 Mint-ChIP-seq experiments (survey table and ENCODE search agree; `results/fresh2_encode_mint_experiments.tsv`); all are ENCODE copies.
2. **Variable read length: 2,306 of 10,941 (21.1%)**, i.e. at least one run whose base_count is not a multiple of its read_count (1,726 single-end, 580 paired-end). An awk recount of the run table gave the same 2,306. 9 measurements have no read counts in ENA. In most of them the mean read length is within 1% of the listed length; in 6 it differs by more than 5% (for example SRX9350344: listed 72 bp, mean 53.8 bp).
3. How to identify them from metadata: Mint-ChIP-seq from the ENCODE `assay_title` (ENCODE-linked) or the ENA text above; variable read length from ENA base_count and read_count. Metadata misses paired-end runs whose mates have two different fixed lengths: the Mint-ChIP-seq pairs here have 58 + 76 = 134 bases per spot, a multiple of the spot count, and ChIP-Atlas lists their mean, 67 bp. The knee rule finds these from the bigWig, and the production check "decoded reads over N" (`METHODS.md` section 3, step 3) flags a wrong span.
4. Size of a FASTQ fallback for Mint-ChIP-seq in the kept set: 0 measurements.

## 7. Deviations

1. The Mint-ChIP-seq classes were restricted after the first draw (section 2, item 5). No data had been downloaded or opened.
2. The batch has 7 pairs; the "other mark" class had 0 eligible rows.
3. 5 paired-end histone candidates were rejected by the new rule: their newest BAM derives from re-uploaded ENCODE FASTQs with no SRA run (`results/fresh2_select_log.tsv`). The rule tests only the newest BAM.
4. Two route B streams stopped early again (1.72 M reads of 51.8 M; 2.38 M of 15.1 M). By the written rule, SRX3322195 took route C and SRX3010209 the 2 M prefix.
5. The pending regression tasks and the fresh jobs used 30 CPUs and 120,000 MB, not 40 and 160,000 (peak memory 96 GB).
6. The knee is scanned on chrX (the last chromosome of the genome-wide run), as `best_L` was; `METHODS.md` says so.

## 8. What was not checked

- The cause of the track 3 residual of the two fresh Mint-ChIP-seq pairs with the reference's own d (section 5).
- Whether route C d is reliable for Mint-ChIP-seq: 1 good (SRX11167263, +5%), 1 bad (SRX11159914, -50%), and the spent pair -7%.
- A decoder that keeps a separate end per read (each minus read placed at its own end); it was not built.
- Whether the knee rule finds the span of ChIP-Atlas-only experiments with strongly variable reads (for example SRX9350344); no such pair was scored.
- Controls, the "other mark" class, single-end reads of 100 bp or longer.
- Why route B streams stop early.

## 9. Scripts, tables, jobs, disk

New scripts (`scripts/`): `fresh2_decoder_dev.py`, `fresh2_decoder_dev.sbatch` (span study), `fresh2_pair.sbatch` (tracks and metrics with `--knee-span`), `fresh2_download.sbatch`, `fresh2_regress.py` (regression table), `fresh2_ena_meta.py`, `fresh2_kept_summary.py` (section 6). Changed: `recipe.py` (`knee_L`, `KNEE_SCAN`, `KNEE_DELTA`, CLI `--knee-L`), `build_pair.py` (`--knee-span`; `L_t2_decoder` and `knee` in the JSON), `summarize.py` (columns `L_t2`, `t2_reads_over_ref_reads`), `select_pairs.py` (mode `fresh2`, `CLASSES_FRESH2`, `CHECK_BAM_FASTQS`, the Mint-ChIP-seq run-set filter).

Tables (`results/`): `fresh2_list.tsv`, `fresh2_select_log.tsv`, `fresh2_select_log_draw1.tsv`, `fresh2_refcheck.tsv`, `fresh2_ena_runs.tsv`, `fresh2_enc_fraglen.tsv`, `fresh2_dtable.tsv`, `fresh2_metrics.tsv`, `fresh2_verdict.tsv`, `fresh2_side.tsv`; regression: `fresh2_regress.tsv`, `fresh2_regress_metrics.tsv`, `fresh2_regress_verdict.tsv`, `fresh2_regress_side.tsv`; development: `fresh2_decoder_dev.tsv`, `fresh2_decoder_dev_spans.tsv`, `fresh2_knee_dev.tsv`; metadata: `fresh2_kept_readlength.tsv` (646 kB), `fresh2_encode_mint_experiments.tsv`. All under 1 MB.

Jobs (Fir, account def-maxwl): 11515861 (span study, 8 spent pairs), 11518203 (regression, 20 spent pairs), 11519600 (downloads), 11519629 (route B, 7 experiments), 11522758 (fresh tracks and metrics). Wall time per pair about 36 to 48 min; peak memory 96 GB.

Disk: Fir `F2/data` 19 GB (7 ENCODE BAMs, 7 bigWigs, peaks); npz files deleted after scoring. Solar `/project/compbio-lab/mfa76/epi4d_conversion/fresh2/` holds only the selection tables.
