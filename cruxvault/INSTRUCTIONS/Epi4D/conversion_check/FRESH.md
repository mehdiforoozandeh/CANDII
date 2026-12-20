# Fresh held-out test of the combined ChIP-seq recipe

Written 2026-12-18. Paths are relative to `cruxvault/INSTRUCTIONS/Epi4D/conversion_check/`. The Fir work folder is `/scratch/mforooz/epi4d_fresh/` (call this `F`). The recipe is `METHODS.md` section 3, as written on 2026-12-17 before the fresh batch was drawn. The pass rule is the frozen rule of `../VISION.md` section 7; it was not changed.

Terms used below:
- The combined recipe is the frozen recipe plus the near-repeat mask (step 4b) and the fragment length d per experiment (step 7).
- Route B is d from a strand cross-correlation on the first 5 M reads of read 1 of the FASTQ. Route C is d from the MACS2 model, i.e. a per-(target, layout) mapping of the MACS2 d that ChIP-Atlas computed (`FRAGLEN.md` sections 5, 6).
- Track 1 is the reference (the ENCODE filtered BAM, piled up with ENCODE's own d). Track 2 is the same reads passed through ChIP-Atlas-style coverage and the recipe. Track 3 is the real ChIP-Atlas bigWig through the recipe, depth-matched by mappable mass (`@mm`).
- The floor is the nMSE of one random half of the reference reads against the other half, at full depth. "x floor" is nMSE divided by the floor.
- A pair passes when, for track 2 and for track 3, (1) nMSE in peak bins is at or below the floor and (2) the background variance/mean ratio, recipe over reference, is in 0.8 to 1.4.

## 1. Result

1. **Fresh batch: 4 of 6 pairs pass** (`results/fresh_verdict.tsv`). `scripts/verdict.py` and the independent standard-library script `scripts/fresh_side.py` agreed on all 6.
2. **The two fails have no fragment-length cause.** With the reference's own d, both still fail.
   - H3K9me3 single-end 36 bp (SRX2156897): the reference is wrong. The ENCODE BAM merges the SRX's run with two more FASTQs (38% of the reads) that ChIP-Atlas never had. The check therefore compared two different read sets. A diagnosis rescore against a reference of the SRX's own reads passed both rows on both tracks (0.71x and 0.65x the floor; section 4.1). The verdict stays fail.
   - H3K36me3 paired-end, Mint-ChIP-seq (SRX11167171): track 2 fails and track 3 passes. The ENCODE reads of this protocol have many lengths (55% off the 58 bp modal span), and the single-span decoder makes 1.36 decoded reads per true read on track 2 (section 4.2). This is a new failure mode.
3. **Step 0, the 14 spent pairs (development evidence, not a test):** the combined recipe passed 13 of 14, against 10 of 14 for the mask-only recipe. The one fail is SRX7267241, whose reference d failed (50 bp) as known (`results/fresh_step0_side.tsv`).
4. **Side rows on the fresh batch** (same tracks, only d differs): MACS2 model only 4 of 6; per-target median 3 of 6; the reference's own d 4 of 6.
5. **Cost of route B:** 478 to 1,089 s of wall time per experiment on 16 CPUs (median 729 s), 131 to 326 MB streamed from ENA, nothing stored.

## 2. Procedure

1. **Recipe written first.** The combined recipe went into `METHODS.md` section 3 on 2026-12-17 before step 0 and before the draw. Open details were resolved there and logged in `../DECISIONS.md` rows ac to ae.
2. **Code path check.** The step 0 job builds, beside the recipe tracks, a side kind with the per-target median d and the same random seed. For CTCF paired-end SRX3322641, that kind reproduced the mask-only run (job 11409606) in every metric column: track 3 nMSE 0.05956 against the floor 0.0649 (0.918x), background 1.109. It was run alone first (job 11430329), and the other 13 pairs after it (job 11434784). For all 14 pairs, the per-target median kind reproduced the mask-only verdicts (10 of 14; the same 4 fails).
3. **Step 0.** The d of route B for the 14 spent pairs came from the existing route B outputs of `FRAGLEN.md` (job 11407764, the first stream of each experiment). No spent experiment is Mint-ChIP-seq (ENCODE `assay_title`; ENA text for the 4 ChIP-Atlas-only ones), so all 14 used route B (`results/fresh_step0_dtable.tsv`).
4. **Draw.** `scripts/select_pairs.py fresh`, seed 20261217, on Solar (`pairs_all2.tsv.gz`). Excluded: every development and held-out experiment and their cell types, the ChIP-Atlas-only held-out experiments, and the 925 fragment-length calibration experiments (the union of the three calibration tables; it holds all 36 route B calibration experiments). Two more paired-end histone slots were added before the draw. The "other mark" class had 0 eligible rows; a paired-end fallback with the same five marks was added before any download, and it also had 0 eligible rows. The first paired-end histone class (H3K4me3 first) resolved no pair in 25 tries (23 without a replicate whose SRA runs equal the SRX's runs, 2 without a released GRCh38 BAM). The list was written to `results/fresh_list.tsv` at 22:23 on 2026-12-17; the first download started after it.
5. **Reference.** The ENCODE filtered GRCh38 BAM of the matched replicate, with ENCODE's own `estimated_fragment_len` (`scripts/encode_fraglen.py pairs`; `results/fresh_enc_fraglen.tsv`), as in development.
6. **d.** Route B streams (`scripts/fraglen.sbatch` MODE=fastq, NS=2000000,5000000, job 11451590; ENA runs in `results/fresh_ena_runs.tsv`), then `scripts/fresh_dtable.py` (`results/fresh_dtable.tsv`).
7. **Tracks and metrics.** `scripts/fresh_pair.sbatch` (job 11457837): `build_pair.py --mapq-mask-dir masks_final --d-table`, genome-wide (chr1 to chr22, chrX), then `metrics.py`, `summarize.py`, `verdict.py`, and `fresh_side.py` (`results/fresh_metrics.tsv`, `results/fresh_verdict.tsv`, `results/fresh_side.tsv`). The side kinds use the local strand variant and the seed of the recipe track, so that only d differs.

## 3. Fresh list and verdict

| class | experiment | ENCODE experiment, BAM | target, layout, read length | ENCODE assay | cell type |
|---|---|---|---|---|---|
| paired-end transcription factor | SRX3322964 | ENCSR970UZD, ENCFF827ULG | CTCF PE 101 | TF ChIP-seq | upper lobe of left lung |
| paired-end transcription factor | SRX5457440 | ENCSR844PVS, ENCFF212ORP | POLR2A PE 76 | TF ChIP-seq | breast epithelium |
| H3K9me3 or H3K27me3, single-end | SRX2156897 | ENCSR189AGR, ENCFF510IPL | H3K9me3 SE 36 | Histone ChIP-seq | OCI-LY1 |
| single-end transcription factor | SRX7509663 | ENCSR846JKO, ENCFF443NBQ | CTCF SE 76 | TF ChIP-seq | ascending aorta |
| paired-end histone (extra slot 1) | SRX3322469 | ENCSR391NPE, ENCFF176QGA | H3K27ac PE 101 | Histone ChIP-seq | 22Rv1 |
| paired-end histone (extra slot 2) | SRX11167171 | ENCSR469QEM, ENCFF031IQQ | H3K36me3 PE 67 | Mint-ChIP-seq | CD4-positive, alpha-beta memory T cell |

d per experiment (bp; `results/fresh_dtable.tsv`, `results/fresh_enc_fraglen.tsv`):

| experiment | route, reason | recipe d | ENCODE d | error | MACS2 model d | per-target median |
|---|---|---|---|---|---|---|
| SRX3322964 | B, 5 M reads | 196 | 205 | -4% | 200 | 180 |
| SRX5457440 | B, 2 M prefix (stream 4.98 M reads) | 122 | 110 | +11% | 119 | 132 |
| SRX2156897 | B, 5 M reads | 170 | 170 | 0% | 200 | 195 |
| SRX7509663 | B, 2 M prefix (stream 4.78 M reads) | 166 | 160 | +4% | 172 | 180 |
| SRX3322469 | B, 2 M prefix (stream 3.89 M reads) | 324 | 330 | -2% | 350 | 215 |
| SRX11167171 | C, Mint-ChIP-seq | 265 | 285 | -7% | 265 | 190 |

Three streams stopped before 5 M reads although each run holds 20 M to 55 M reads (the cause was not checked); by the written rule they used the 2 M prefix.

Verdict, combined recipe (`results/fresh_side.tsv`, kind `assay`; tracks `t2_localp1_assay` and `t3_localp1_assay@mm`):

| experiment | floor nMSE | track 2 x floor | track 2 background | track 3 x floor | track 3 background | pair |
|---|---|---|---|---|---|---|
| SRX3322964 CTCF PE | 0.0889 | 0.19 | 0.95 | 0.40 | 1.14 | pass |
| SRX5457440 POLR2A PE | 0.296 | 0.20 | 1.06 | 0.65 | 1.27 | pass |
| SRX2156897 H3K9me3 SE 36 | 1.84 | 0.73 | 1.19 | **1.05** | **1.67** | **fail** |
| SRX7509663 CTCF SE | 0.0960 | 0.30 | 1.19 | 0.34 | 1.14 | pass |
| SRX3322469 H3K27ac PE | 0.0439 | 0.37 | 0.96 | 0.56 | 1.04 | pass |
| SRX11167171 H3K36me3 PE, Mint-ChIP-seq | 0.559 | **1.22** | 1.33 | 0.69 | 1.12 | **fail** |

Side rows (pairs passing of 6; `results/fresh_side.tsv`):
- d from the MACS2 model only (route C for all; no FASTQ): 4 of 6, the same two fails. On the paired-end H3K27ac pair it needed d 350 against ENCODE's 330, and track 2 rose from 0.37x to 0.61x the floor.
- d = per-target median (the previous recipe): 3 of 6. It also fails the paired-end H3K27ac pair (track 2 5.34x the floor; d 215 against 330).
- d = the reference's own d (oracle): 4 of 6, the same two fails.

## 4. Cause of each fail

### 4.1 SRX2156897, H3K9me3 single-end 36 bp: the reference holds other reads

Measurements:
1. d is not the cause: the recipe d equals ENCODE's d (170 bp), so the oracle row is the recipe row.
2. Track 2 passes (0.73x the floor), so the count space and the recipe handle these reads.
3. The ENCODE BAM ENCFF510IPL derives from three FASTQs. One is the SRX's run SRR4235611 (55,480,848 reads). Two are ENCODE FASTQs from another flowcell (H7A40ADXX), with no SRA run (17,239,335 and 17,041,956 reads). So 38.2% of the reference's input reads are not in ChIP-Atlas (`results/fresh_refcheck.tsv`, `scripts/fresh_refcheck.py`). The selection rule compared SRA run accessions only, and a FASTQ with no SRA accession escaped it.
4. Consistent with this: ChIP-Atlas holds 0.81x the reference's reads, where every other pair holds 1.08x to 1.46x (ChIP-Atlas keeps reads with MAPQ < 30). Scaling a track up by depth s multiplies its variance/mean by about s; the `@mm` scale here is about 1 / 0.62 = 1.6, and the track 3 background ratio was 1.67.
5. No other development, held-out or fresh pair has such FASTQs (16 pairs checked, `results/fresh_refcheck.tsv`).
6. Diagnosis rescore (job 11511133; not a verdict, the pair stays a fail): the reference rebuilt from the ENCODE BAM without the reads of flowcell H7A40ADXX (read names carry the flowcell; 35,989,251 records kept of 59,248,705). The reference d stayed ENCODE's 170 bp, which was estimated on the merged BAM. Result (`results/fresh_diagref_metrics.tsv`): floor nMSE 2.364; track 2 0.71x the floor, background 1.19; track 3 0.65x, background 1.22. Both deciding rows hold on both tracks, and ChIP-Atlas now holds 1.34x the reference's reads, as for the other pairs. So the merged reference explains the whole fail.

Class question. H3K9me3 single-end 36 bp failed twice, but on two different reference defects: SRX7267241 had a failed reference d (50 bp; with its own d it passes), and SRX2156897 has a merged reference. Neither failure is in the recipe. The spent H3K9me3 SE 36 data show no class failure; the evidence does not show that the recipe cannot serve 36 bp reads in heterochromatin. The class is small: 74 of the 10,941 kept ChIP-Atlas ChIP-seq measurements are H3K9me3 single-end with reads of 36 bp or less (H3K27me3: 126; all targets: 891). Source: `../evidence/tables/R6_chipatlas_in_scope_experiments.tsv.gz` (kept = 1, ATAC-seq and DNase-seq excluded) joined on exp_id with `1_survey_all_experiments.tsv.gz` (branch `origin/data-acquisition/t405-epi4d-build`) for layout and read length; all 10,941 rows joined.

### 4.2 SRX11167171, H3K36me3 paired-end, Mint-ChIP-seq: variable read spans break the decoder on track 2

Measurements (`results/fresh_metrics.tsv`, pair JSON in `F/out`):
1. d is not the cause. With the reference's own d (285 bp), track 2 is worse (1.53x the floor) than with the recipe d (265 bp, 1.22x). The per-target median (190 bp) passes track 2 (0.94x) but fails track 3 (1.08x, background 1.37).
2. Track 2 has too much mass: peak mass ratio 1.25 with the reference's d, where d alone predicts 1.00.
3. The extra mass comes from the decoder. 55% of the reference reads have a span other than the modal span (58 bp; ChIP-Atlas lists 67 bp), and the decoder made 1.362 decoded reads per true read on track 2. The decoder assumes one span L: a read longer than L leaves coverage after its expected end, and the decoder counts a new read there. Pairs with mostly shorter off-modal reads decode correctly: POLR2A paired-end, 32% off the modal span, 1.003 decoded reads per true read (fresh) and 1.002 (development).
4. Track 3 passes (0.69x the floor, background 1.12), because the `@mm` depth scaling absorbs a uniform mass excess. Track 2 has no such scaling in the frozen rule.

This is a new failure mode: the protocol, not d. ENCODE trims the Mint-ChIP-seq barcodes, so the reference reads have many lengths. ENCODE lists 293 of the 440 paired-end calibration experiments as Mint-ChIP-seq (`FRAGLEN.md` section 6). ChIP-Atlas has no protocol field, and the count of Mint-ChIP-seq experiments among the 10,941 was not made.

## 5. Proposed fixes (not applied; the batch was not rescored)

1. **Check, reference side.** In `select_pairs.py`, require that every FASTQ of the ENCODE replicate carries an SRA run of the SRX; or build the reference only from the reads of the SRX's runs. This repairs the check; it does not change the recipe.
2. **Recipe, decoder span.** Decode with L = a high quantile of the span distribution (for example the longest span that holds at least 5% of reads) in place of the modal span, so that longer reads end where the decoder expects. Shorter reads are already handled by the cancel step. Track 3 decodes with the fitted read length (64 bp here; metadata 67 bp) and made 1.42 decoded reads per reference read. Part of that excess is ChIP-Atlas's extra reads with MAPQ < 30, so the decoder share on track 3 is not known, and the effect of the fix on track 3 was not measured.
3. **Class, Mint-ChIP-seq.** If fix 2 does not close the gap, route ChIP-Atlas Mint-ChIP-seq experiments to FASTQ alignment, as ATAC-seq and DNase-seq are. They are identified by their ENCODE link.
4. Any fix must be tested on a new fresh batch; this batch is now spent.

## 6. Cost per experiment of the combined recipe

| step | per experiment (6 fresh experiments) | source |
|---|---|---|
| route B: ENA stream of read 1 | 131 to 326 MB, 34 to 134 s | job 11451590 logs |
| route B: bowtie2 on 16 CPUs | 44 to 142 s | same |
| route B: two cross-correlations (2 M and 5 M prefixes), 1 CPU | 281 to 831 s | same; production needs one |
| route B: total wall time | 478 to 1,089 s (median 729 s); CPU time 24 to 55 min; peak memory 4.2 to 8.6 GB | `sacct` |
| route C | one 15 kB HTTPS request | `FRAGLEN.md` section 6 |
| recipe on the bigWig (mask included) | about 5 min on 1 core, 9.6 GB (`REPORT.md`, without the mask) | not re-measured with the mask |

The check itself (three tracks, the floor and the metrics) took 40 to 46 min per pair on 40 CPUs held for 86 to 96 GB of memory (jobs 11434784, 11457837). Production does not run the check.

## 7. Deviations

1. The "other mark" slot is empty: 0 eligible rows in either layout. The batch has 6 pairs, as the brief allowed ("about 6").
2. The first paired-end histone class gave no pair in 25 tries; the two extra slots supplied the paired-end histone pairs. One of them is Mint-ChIP-seq, so it tested route C, not route B.
3. The first pair array (job 11455704) failed in its first seconds: its job list held the class name in place of the SRX. The list was fixed and the same jobs were resubmitted (job 11457837). Nothing was scored by the failed job.
4. Three route B streams stopped early (3.89 M to 4.98 M reads); the 2 M prefix was used, as the recipe says.
5. The step 0 route B d came from the existing `FRAGLEN.md` outputs, not from new streams.
6. The step 0 jobs and the fresh jobs requested 40 CPUs and 160,000 MB (the mask-only run: 30 CPUs, 120,000 MB), because the side kinds add tracks.

## 8. What was not checked

- Whether the decoder fix of section 5 restores track 2 for Mint-ChIP-seq, and how many of the 10,941 measurements are Mint-ChIP-seq.
- A real "other mark" pair (H3K79me2, H3K4me2, H3K9ac, H2AFZ, H4K20me1): none was eligible.
- Why three ENA streams stopped early.
- Whether ChIP-Atlas-only experiments (no ENCODE link) can be Mint-ChIP-seq; the ENA text rule was not tested on a positive case.
- Controls (input DNA).
- The recipe's run time with the mask on a single bigWig.
- Bit-equality of the Fir environment with Solar (as in `HELDOUT_CAONLY.md`).

## 9. Scripts, tables, jobs, disk

Scripts (`scripts/`): `fresh_dtable.py` (step 7, d table), `fresh_ena.py` (ENA runs for route B), `fresh_pair.sbatch` (tracks and metrics), `fresh_download.sbatch` (ENCODE BAM, bigWig, bed05), `fresh_side.py` (rule per d kind; independent verdict check), `fresh_refcheck.py` (reference FASTQs against the SRX runs), `fresh_diagref.sbatch` (diagnosis rescore). Changed: `build_pair.py` (`--d-table`, `--extra-variants`), `select_pairs.py` (two extra paired-end histone classes, one fallback class, no duplicate picks, ENCODE `assay_title` recorded).

Tables (`results/`): `fresh_list.tsv`, `fresh_select_log.tsv`, `fresh_ena_runs.tsv`, `fresh_enc_fraglen.tsv`, `fresh_dtable.tsv`, `fresh_metrics.tsv`, `fresh_verdict.tsv`, `fresh_side.tsv`, `fresh_refcheck.tsv`, `fresh_diagref_metrics.tsv`; step 0: `fresh_step0_exps.tsv`, `fresh_step0_dtable.tsv`, `fresh_step0_metrics.tsv`, `fresh_step0_verdict.tsv`, `fresh_step0_side.tsv`. All under 100 kB.

Jobs (Fir, account def-maxwl): 11430329 (step 0, CTCF paired-end, code path check), 11434784 (step 0, other 13 pairs), 11451589 (fresh downloads), 11451590 (route B, 6 experiments), 11455704 (failed: bad job list), 11457837 (fresh tracks and metrics), 11511133 (diagnosis rescore of SRX2156897).

Disk: Fir `F` 25 GB (6 ENCODE BAMs 21 GB, 6 bigWigs 3.4 GB, the filtered diagnosis BAM about 2 GB; the npz files are deleted after scoring). Solar `/project/compbio-lab/mfa76/epi4d_conversion/fresh/` holds only the selection tables (under 1 MB); Solar total 45 GB.
