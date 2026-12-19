# Methods: conversion of ChIP-Atlas bigWig files into the Epi4D count space

Written 2026-12-16. This is the full record of the conversion check, for reuse in the methods and supplement of a manuscript. `REPORT.md` is the short summary. Every number names its source file. Paths in `results/` and `scripts/` are relative to `cruxvault/INSTRUCTIONS/Epi4D/conversion_check/`. Cluster paths are on Solar, under `/project/compbio-lab/mfa76/epi4d_conversion/` (call this the work folder, `W`).

The development analysis covers 8 calibration pairs on chr1, chr8 and chr21. Section 8.2 gives the genome-wide run. The held-out set was chosen by a written rule before any download. It was opened only after the PI froze the pass rule of VISION section 7 (2026-12-17); section 8.3 gives its results and the pass or fail.

## 1. The problem and the two count spaces

Epi4D stores one integer count per 25 bp bin i and per measurement. The bin value is the **fragment-extended pileup** at the bin centre, base 25i + 12 (0-based), i.e. the number of extended reads that cover that base (`cruxvault/INSTRUCTIONS/BigDataSet-Dec01/SPEC.md`, section 4; VISION section 6). A read is placed at its 5' base p and extended as MACS2 does in BED mode without `--SPMR`:
- ChIP-seq (histone marks, transcription factors, controls): shift 0, extension d, i.e. the box [p, p + d) on the plus strand and [e - d, e) on the minus strand, where e is the read's end coordinate (exclusive). d is the cross-correlation fragment length of the experiment.
- ATAC-seq: Tn5 shift, i.e. p + 4 on plus and e - 5 on minus, then the 150 bp window [cut - 75, cut + 75).
- DNase-seq: the 150 bp window [cut - 75, cut + 75) around the 5' cut (p on plus, e on minus).
- Paired-end mates are extended one by one (BED mode), so a fragment counts twice.
- Boxes that start below 0 are clipped at 0.

ChIP-Atlas serves the **unextended read coverage** in reads per million: c(x) = (1e6 / N) x D(x), where D(x) is the number of deduplicated alignments whose aligned extent covers base x, and N is the number of those alignments (section 2). D carries no strand and no extension. The task is to map c to the Epi4D pileup.

Notation used below: l is the leftmost aligned base of a read, L its aligned span (the read length for end-to-end alignments), n(x) the number of reads with leftmost base x, d the fragment length.

## 2. What ChIP-Atlas serves, and its pipeline

Sources, read on 2026-12-16 (`../evidence/R1_chipatlas.md`):
- Wiki: https://github.com/inutano/chip-atlas/wiki (lines 593-682, file URL patterns).
- v1 per-experiment script: https://github.com/shinyaoki/chipatlas/blob/master/sh/sraTailor.sh (last push 2019-08-02).
- v2 plan: https://github.com/inutano/chip-atlas-pipeline-v2.
- Metadata: https://chip-atlas.dbcls.jp/data/metadata/experimentList.tab (Last-Modified 2026-12-05).
- bigWig URL pattern: `https://chip-atlas.dbcls.jp/data/hg38/eachData/bw/<SRX>.bw`.

v1 pipeline (all current hg38 files): Bowtie2 2.2.2 end-to-end, default settings, `--no-unal`; no mapping-quality filter; `samtools rmdup` (0.1.19; `-s` for single-end); N = `samtools view -c` of the deduplicated BAM, so each mate counts; `bedtools genomecov -bg -ibam -scale 1e6/N` (bedtools 2.17.0) with no extension; `bedGraphToBigWig` at base resolution. No adapter trimming.

Measured here:
- The bigWig files hold zero-valued intervals, so the header minVal is 0. The smallest nonzero value must come from the intervals (`scripts/recipe.py`, `min_nonzero`).
- N from the smallest nonzero value equals 2 x spots x (% mapped / 100) x (1 - % duplicates / 100) of experimentList.tab within 0.1% for both ChIP-seq paired-end pairs (H3K27ac: 2 x 27,804,956 x 0.986 x 0.955 = 52.37 M against 52,374,942; POLR2A: 2 x 40,467,274 x 0.892 x 0.968 = 69.88 M against 69,937,408; `results/dev_pairs.tsv`, `results/metrics_it3.tsv` column N_ca). So both mates are in the coverage.
- The decoder (section 3) rebuilds 98.1% of the covered bases of the ChIP-seq PE bigWig with one span L = 101 (`results/metrics_it3.tsv`, t3_rebuilt_equal_min of SRX10976518). So each mate is covered over its own span; the insert is not filled.

## 3. The recipe (final form)

Code: `scripts/recipe.py`, functions named in brackets. CLI: `python recipe.py in.bw out.npz --mode {chip,atac,dnase} --L <read length> --d <fragment length> --variant {localp1,random,...} [--chroms ...] [--fit-L]`. The output is one array per chromosome of 25 bp bin counts (int32).

Revision of 2026-12-17, the combined recipe (`DIAGNOSIS.md`, `FRAGLEN.md`, `FRESH.md`). Two steps changed for ChIP-seq: step 4b (the near-repeat mask) is new, and step 7 (the fragment length d) is now estimated per experiment. Both are implemented in `build_pair.py` (`--mapq-mask-dir`, and `--d-table` for the d of step 7), which builds tracks 2 and 3; the stand-alone CLI of `recipe.py` applies neither yet. The d of step 7 is computed before the bigWig is touched, by `scripts/fresh_dtable.py` from the outputs of `scripts/fraglen.sbatch` (MODE=fastq) and `scripts/fraglen_calog.py`. This combined recipe was written down before the fresh held-out batch was drawn, and it is the recipe that batch tests. ATAC-seq and DNase-seq are out of scope (PI, 2026-12-17) and keep the previous recipe.

Test result (2026-12-18, `FRESH.md`): on the fresh batch, 4 of 6 pairs passed the frozen rule; on the 14 spent pairs, 13 of 14 (development evidence only). Neither fresh fail had a fragment-length cause. One was a defect of the check (a reference BAM that merges reads ChIP-Atlas never had). The other is a known limit of step 4: the decoder assumes one read span L, and with many reads longer than L (Mint-ChIP-seq reads after ENCODE's barcode trimming; 55% off the modal span) it decodes extra reads (1.36 per true read on track 2).

Revision of 2026-12-18, the variable-span recipe (`FRESH2.md`). One step changed: step 3, the decoder span L, now comes from the read-count knee of the coverage itself (`recipe.knee_L`), for track 2 and for track 3 by the same rule. The modal span of the reference BAM (track 2) and `best_L` (track 3) are no longer used. Steps 4b and 6 use this L. It is implemented in `build_pair.py --knee-span` and in the CLI of `recipe.py` (`--knee-L`). This revision was written down before the second fresh batch was drawn, and it is the recipe that batch tests. The selection rule of the check also changed (section 5); the pass rule did not. Test result (`FRESH2.md`): 5 of 7 fresh pairs passed; the 5 that are not Mint-ChIP-seq passed, and both Mint-ChIP-seq pairs failed, one on a route C d of half the reference d and one on track 3 at 1.02x the floor. On the 20 spent pairs no pair that passed failed, and the spent Mint-ChIP-seq pair now passes.

Revision of 2026-12-19, the mate-aware recipe for paired-end ChIP-seq (`MATEFIX.md`). One step changed: step 5 (strand), for paired-end ChIP-seq only. Sparse reads are now paired into fragments before the strand draw. Single-end ChIP-seq, ATAC-seq and DNase-seq are unchanged, bit for bit. It is implemented in `build_pair.py --mate-aware` with `recipe.extend_bins_pe` and its settings `recipe.MATE_DEFAULT`; the stand-alone CLI of `recipe.py` does not apply it yet. The cause it fixes (`MATEFIX.md` section 2): the two mates of a paired-end fragment are one plus read and one minus read at a distance near d, but `localp1` draws the strand of each read independently, so two reads of one fragment often get the same strand. This shifts the odd share and the zero share of the pileup, which the source-detection test (`SOURCE_DETECTION.md`) found. This revision was written down before the third fresh batch was drawn, and it is the recipe that batch tests. The pass rule did not change.

1. **N** [`min_nonzero`]: N = 1e6 / m, where m is the smallest positive interval value of the bigWig (on chrX in the CLI; on chr21 in `build_pair.py`).
2. **Integer coverage** [`bw_chrom`, `denormalize`]: D(x) = round(c(x) N / 1e6). The check statistic is the share of nonzero bases with |c N / 1e6 - D| <= 0.01.
3. **Decoder span L** [`knee_L`] (revised 2026-12-18): L0 is the read length of experimentList.tab (for paired-end, the mean length of the two mates, as ChIP-Atlas lists it). On the last chromosome of the run (chrX genome-wide), decode D (step 4) with every span L from max(20, L0 - 15) to L0 + 31 and count the decoded reads r(L). A read of span s > L is decoded as two reads, and a read of span s <= L as one, so r(L) falls at each step L to L + 1 by about the number of reads of span L + 1, and it is nearly flat above the longest common span. A step is a knee step when r(L) - r(L + 1) >= 0.005 r(L). L = 1 + the largest L of a knee step. With no knee step, L = the smallest span of the scan. The curve r(L), the chosen L, and a flag for a knee at the upper end of the scan are written per track (`knee` in the pair JSON). Production check: the decoded reads over all chromosomes, divided by N of step 1, should be near 1. Before 2026-12-18, track 3 used `best_L` (L0 - 3 ... L0 + 3 by the rebuild test) and track 2 used the modal span of the BAM.
4. **Leftmost positions** [`decode`, numba kernel `_decode`]: scan x left to right with a schedule of expected read ends. At x, v = (D(x) - D(x - 1)) + (reads scheduled to end at x). If v > 0, set n(x) = v and schedule v ends at x + L. If v < 0, more reads ended than expected (shorter spans): cancel the -v nearest pending ends in (x, x + L]. The statistics are the share of reads that needed a correction ("share_corrected") and the share of bases with D(x) > 0 or R(x) > 0 where the coverage R rebuilt from n with span L equals D ("share_bases_rebuilt_equal").
4b. **Near-repeat mask** (ChIP-seq; new 2026-12-17, `DIAGNOSIS.md` section 3.1) [`build_pair.py`, `mapq_mask`]: set n(x) = 0 where base x is in the near-repeat mask of read-length class K, K = the largest of 36, 50, 75, 100 not above L (L of step 3). The mask of class K holds every base whose K-mer, aligned error-free with bowtie2 end-to-end default settings to GRCh38 without alternate contigs, has MAPQ < 30 or AS - XS <= G, and every base where such a K-mer is reported. G = 6 x ceil(K / 50), i.e. one high-quality mismatch per started 50 bases: G = 6 for K = 36 and 50, G = 12 for K = 75 and 100 (`scripts/mapq_sim.sbatch` with XS=1, then `scripts/xs_mask.py SIMDIR FAI OUT G`). It removes most of the reads that ChIP-Atlas keeps and the ENCODE MAPQ >= 30 filter drops. Masked bases, genome-wide: K = 36, 599,053,897; K = 50, 417,479,436; K = 75, 270,062,527; K = 100, 204,650,483 (Fir logs `/scratch/mforooz/epi4d_caonly/logs/mask_k*.out`; Fir folder `/scratch/mforooz/epi4d_caonly/mapq/masks_final/`).
5. **Strand** [`extend_bins`, `local_plus_share`]:
   - ChIP-seq (final: variant `localp1`): P(+) at position l = (R + a) / (R + Lf + 2a), where R = reads with leftmost base in the 51 bp window centred at l + (d - L), Lf = the same at l - (d - L), and a = 1 x (mean reads per base of the chromosome) x 51. The n(l) reads at l are split by a binomial draw with P(+). The opposite-strand reads of a plus read's fragments sit near l + d - L; this is the evidence.
   - Paired-end ChIP-seq (revised 2026-12-19; `extend_bins_pe`, kernel `_mate_pair`, settings `MATE_DEFAULT` = rule fifo, window 0.75 to 1.5, sparse gate K = 2). Layout PE is the layout of experimentList.tab. (1) A read position l is eligible when its strand evidence is sparse: R + Lf <= K = 2, with R and Lf the read counts of the two 51 bp windows of `localp1` above. (2) Sweep the positions left to right. A read at x pairs with an open (not yet paired) eligible read at y < x when the implied fragment length x + L - y lies in [round(0.75 d), round(1.5 d)], with d of step 7; each offset is at least 1. Among the open reads in range, the leftmost pairs first (rule fifo). (3) The left read of a pair is a plus read and the right read is a minus read. (4) Every read that is not paired gets the `localp1` binomial draw above, with the same P(+) and the same seed. Reads with dense strand evidence (R + Lf > 2, i.e. peaks) are never paired, so the peak signal is that of `localp1`. Boxes and pileup are those of step 6. The pair counts are written per chromosome (`mate` in the pair JSON).
   - ATAC-seq and DNase-seq (final: variant `random`): binomial split with P(+) = 0.5.
   - Random seed: `numpy.random.default_rng(seed)`; `build_pair.py` uses seed = 17 + the variant's index in the variant list; the CLI uses seed 0.
6. **Boxes and sampling** [`plus_minus_boxes`, `pile_centres`]: plus reads get the box of section 1 with p = l; minus reads with e = l + L (L of step 3; a minus read shorter than L is placed L - s bases too far right). The pileup is evaluated only at the bin centres 25i + 12: value(q) = (boxes with start <= q) - (boxes with start + width <= q), by binary search over sorted starts. Bins run to floor(chromosome length / 25).
7. **Fragment length d** (ChIP-seq; per experiment from 2026-12-17, `FRAGLEN.md` sections 5, 6 and 9). Two routes, chosen per experiment:
   - **Route B, the default.** It copies the ENCODE cross-correlation step on a prefix of the FASTQ. (1) Ask ENA (`portal/api/filereport`, `result=read_run`) for the runs of the SRX; take the run with the most reads. Stream read 1 of that run over HTTP (the SE file, or `_1` for PE) and keep the first 5,000,000 reads; nothing is stored after the job. (2) Align with bowtie2 2.5.4, end-to-end default settings, `--reorder`, trimmed from the 3' end to 50 bp (`-3 L-50` when L > 50). (3) Keep MAPQ >= 30; drop the flags 0x4, 0x100, 0x200, 0x400, 0x800; remove duplicates by (chromosome, strand, 5' end). (4) Strand cross-correlation of the 5' ends on chr1 to chr22 and chrX, as the tag-weighted per-chromosome Pearson correlation of SPP (`fraglen_xcor.Xcor`). (5) d = the smoothed SPP rule (`fraglen_xcor.smooth_argmax`): a 51 bp running mean of the curve, then the highest local maximum at lags above xmax and below 574 bp, with xmax = max(L' + 10, 100) for histone marks and max(L' + 10, 50) for all other targets; L' = min(L, 50) is the aligned length and L the experimentList read length. A histone mark is a target whose name starts with H2, H3 or H4. When the stream gave at least 2,000,000 but fewer than 5,000,000 reads, the 2,000,000-read prefix is used, as in the calibration of `FRAGLEN.md` section 5. Code: `scripts/fraglen.sbatch` MODE=fastq with NS=2000000,5000000, then `scripts/fraglen_fastq.py`.
   - **Route C, the MACS2 model.** d = `fraglen_model.predict` (`scripts/fraglen_model.py`; model table `results/fraglen_model.tsv`, md5 e43e44e2059c53a5e83cb098091f4d7e) of the target, the layout, the read length, the MACS2 d of ChIP-Atlas, and the target median below. The MACS2 d is the "predicted fragment length" of the ChIP-Atlas processing log (`https://chip-atlas.dbcls.jp/data/hg38/log/<SRX>.log.txt`, `scripts/fraglen_calog.py`; it equals the width of the shortest bed05 peak for 915 of 915 calibration experiments). When the log has no d, the shortest bed05 peak width is used; when neither exists, `predict` returns its group median.
   - **Which route.** Route C is used (a) for Mint-ChIP-seq, (b) when route B has no local maximum of the smoothed curve, (c) when the stream gave fewer than 2,000,000 reads of read 1, including a failed or empty stream. Route B is used otherwise, including for experiments that are not ChIP-seq in the strict sense (for example CUT&Tag). An experiment is Mint-ChIP-seq when its linked ENCODE experiment has `assay_title` "Mint-ChIP-seq"; for an experiment with no ENCODE link, when the ENA `experiment_title`, `library_name` or `library_construction_protocol` contains "mint-chip" or "mintchip" (case ignored). The route, the reason and the Mint-ChIP-seq source are written per experiment (`d_route`, `d_reason`, `mint_source` in the d table).
   - One stream per experiment; there is no rerun and no half-split check. d is rounded to the nearest integer.
   - **Target median** (the previous step 7; now an input of route C and a reported side row only): the median of ENCODE's `estimated_fragment_len` (`ChipAlignmentEnrichmentQualityMetric`) over released GRCh38 `alignments` BAMs of the same target (`scripts/encode_fraglen.py assays`; `results/enc_fraglen_by_target.tsv`): H3K27me3 190 (460 BAMs), H3K9me3 195 (404), H3K36me3 190 (420), H3K4me1 200 (438), H3K4me3 200 (651), H3K27ac 215 (543), H3K9ac 205 (136), H3K4me2 200 (153), H3K79me2 190 (94), H4K20me1 200 (110), H2AFZ 185 (91), CTCF 180 (652), POLR2A 132.5 (188). A target with fewer than 20 BAMs falls back to the T400 class value (broad 179, narrow 150; transcription factors 150, an assumption) (`scripts/build_pair.py`, `per_assay_d`).
   - Controls (input DNA) were not tested. The intent is to give a control the d of its ChIP experiment.
8. **Depth covariates**: N (step 1), and the mappable mass, i.e. the sum of the track over bins with at least half of their 25 bases in Umap uniquely mappable regions (k = the largest of 24, 36, 50, 100 not above L; https://bismap.hoffmanlab.org/raw/hg38/k<k>.umap.bed.gz). Low-mappability bins are masked in every comparison of track 3 (section 9).

Per-assay settings: chip mode for histone marks, CTCF, POLR2A and controls, with d from step 7 and variant `localp1`; atac mode (Tn5 shift, 150 bp window) and dnase mode (150 bp window), variant `random`, no d.

## 4. Variants tested

Every variant is a named option in one code path (`scripts/recipe.py`, `scripts/build_pair.py`). Tables: `results/variants_pilot.tsv`, `results/variants_it2.tsv`, `results/variants_it3.tsv` (medians over pairs per group, chip = 6 pairs, cut = 2 pairs; counts of pairs inside the proposed bands). Per pair: `results/metrics_<iteration>.tsv`.

Track names: `t2_<variant>_<d kind>` and `t3_<variant>_<d kind>`; suffix `@mm` means depth by mappable mass; `t3cap<k>` means a cap of k reads per leftmost position before the extension.

| dimension | options | result (ChIP-seq track 3 unless named) |
|---|---|---|
| strand / box | `center` (box of d on the read centre, VISION section 6); `half` (0.5 weight on each strand; not integer); `random`; `local` (no prior); `localp1`, `localp4` (prior a of 1 or 4 window means) | `localp1` best nMSE with background variance/mean near 1 (it3: nMSE/floor 0.43, summit 0.94, variance/mean 1.07); `local` over-disperses (1.18); `localp4` 1.02 but summit 0.91; `center` summit 0.86; `half` under-disperses (0.74 in it2, `t3|half_oracle@mm`); `random` nMSE/floor 0.54. Cut assays: `random` and `center` best; `local*` worse (summit 0.74 to 0.82) because the cut-assay fragment-length prior does not hold |
| d kind | `assay` (T400 class value in the pilot; ENCODE per-target median from it2 on); `oracle` (the reference's own d); `est` (from the bigWig, below) | per-target median: 0.43 against oracle 0.40 (nMSE/floor); `est` failed: 0.49 to 1.91 |
| d estimate from the bigWig | autocorrelation of the decoded leftmost positions, detrended by a 101-lag running median, lags within 3 of a multiple of L masked, argmax of d in [50, 400] | estimates 111 to 339 bp against 100 to 260 bp (`metrics_it3.tsv`, d_est_t3 and d_ref); the autocorrelation shows only the decoder echo at multiples of L (pilot JSONs, `autocorr_t3_head`) |
| depth | N; mappable mass | mappable mass: peak mass 0.92 against 0.80 (centre box) |
| duplicate cap | none; 1; 2 reads per leftmost position | cap 1 raised nMSE/floor to 0.69 to 1.28; cap 2 to 0.39 to 0.73. Cut assays: variance/mean fell from 2.1 to 1.0 to 1.5, but peak mass fell to 0.53 to 0.76 and nMSE/floor rose 3x to 6x (`variants_it3.tsv`) |
| unextended coverage | `cov` (D at the bin centre, no recipe) | nMSE/floor 5.7 to 6.1; mass d/L too small |

Iterations (each a full rebuild of 8 pairs on chr1, chr8, chr21):

| iteration | change | jobs | wall time per pair | CPU-seconds, all pairs |
|---|---|---|---|---|
| pilot | first recipe, own cross-correlation d for the reference, T400 d | 515543 | 8.5 to 19.8 min | 14,892 |
| it2 | ENCODE d for the reference; per-target d; `localp1`, `localp4`; p-score cap; Umap k by L; mappable-mass depth | 515555 | 9.8 to 25.6 min | 20,294 |
| it3 | duplicate caps; per-position read histograms | 515564 (+515620) | 10.7 to 48.6 min | 37,628 |

Source: `results/sacct_dev.tsv` (CPUTimeRAW summed). The it3 wall time was dominated by the metric step (scipy `poisson.logsf` on 10 M bins per track); replacing it with `scipy.special.pdtrc` and falling back to `logsf` only for p < 1e-300 cut the metric step of one pair from about 45 min to 6 min 20 s (job 515620; maximum difference 1.4e-14 on a 2 M-bin test).

Stopping rule: two rounds without a gain larger than the floor. it2 brought large gains (section 8). it3 (caps) brought no gain for any pair. A fourth round was not run: the cut-assay shortfall is a read-set difference (section 9), which a count-space transform cannot undo.

## 5. Development pairs and held-out list

**Candidate table.** ChIP-Atlas x ENCODE rows that share a read-set component in the survey table `1_survey_all_experiments.tsv.gz` (branch `origin/data-acquisition/t405-epi4d-build`, `cruxvault/INSTRUCTIONS/BigDataSet-Dec01/metadata/`), 12,180 rows, joined to the experimentList.tab processing log (spots, % mapped, % duplicates). On Solar: `W/work/pairs_all2.tsv.gz`.

**Rule** (`scripts/select_pairs.py`, written before any download): every ChIP-Atlas run is an ENCODE run of the experiment; 10 M to 60 M ChIP-Atlas spots (80 M for ATAC-seq and DNase-seq); one ENCODE biological replicate whose SRA runs equal the SRX's runs (ENCODE fastq `dbxrefs`); a released GRCh38 `alignments` BAM of that replicate (the newest); the ChIP-Atlas bigWig answers HTTP 200. Order: a random permutation of the eligible rows of a class (numpy seed 1 for development, 20261216 for held-out); the first row that resolves is taken, at most 25 tries. Log: `results/select_log.tsv`. From the second fresh batch on (2026-12-18, `FRESH2.md`), a pair is also eligible only when every FASTQ that the ENCODE BAM derives from (`derived_from`) carries an SRA run (`dbxrefs`) of the SRX; the first fresh batch showed that a FASTQ with no SRA run escapes the run-set test (`FRESH.md` section 4.1).

Development pairs (`results/dev_pairs.tsv`, `results/enc_fraglen_dev.tsv`):

| class (why chosen) | ChIP-Atlas SRX | ENCODE experiment / replicate / BAM | assay | biosample | layout, L | ChIP-Atlas spots / % mapped / % dup | ENCODE reads in BAM | ENCODE d |
|---|---|---|---|---|---|---|---|---|
| single-end 36 bp broad mark | SRX213495 | ENCSR954ZUG / 1 / ENCFF243CLW | H3K27me3 | muscle of leg | SE 36 | 38.5 M / 75.3 / 6.9 | 21,161,578 | 170 |
| single-end 50-76 bp H3K4me3 | SRX2636010 | ENCSR515PKY / 2 / ENCFF710SYI | H3K4me3 | smooth muscle cell | SE 76 | 30.4 M / 97.1 / 4.8 | 25,268,301 | 205 |
| single-end H3K27ac | SRX10187520 | ENCSR531VWS / 1 / ENCFF128PUS | H3K27ac | skin epidermis | SE 76 | 37.0 M / 98.1 / 6.3 | 30,641,023 | 245 |
| paired-end histone mark | SRX10976518 | ENCSR637ISS / 1 / ENCFF304ADA | H3K27ac | foreskin keratinocyte | PE 101 | 27.8 M / 98.6 / 4.5 | 47,292,934 | 260 |
| CTCF | SRX7509294 | ENCSR230ORT / 2 / ENCFF675YNM | CTCF | prostate gland | SE 76 | 32.5 M / 98.3 / 3.2 | 27,605,038 | 215 |
| POLR2A | SRX3322800 | ENCSR930CPA / 1 / ENCFF921MVX | POLR2A | transverse colon | PE 76 | 40.5 M / 89.2 / 3.2 | 49,752,330 | 100 |
| ATAC-seq, paired-end | SRX13006641 | ENCSR345XUN / 2 / ENCFF370ADM | ATAC-seq | HCT116 | PE 101 | 58.5 M / 54.5 / 28.8 | 51,454,554 | n/a |
| DNase-seq | SRX10475140 | ENCSR730IHD / 1 / ENCFF513GGQ | DNase-seq | posterior cingulate gyrus | PE 76 | 61.1 M / 52.9 / 18.7 | 93,477,586 | n/a |

"ENCODE reads in BAM" is the mapped record count of the BAM index (mates count). The ENCODE d is ENCODE's own `estimated_fragment_len` of the BAM. Our own strand cross-correlation on chr1, chr8 and chr21 gave 169, 211, 239, 276, 199, 104 bp in the same order (pilot JSONs, `xcor_d`), and MACS3 `predictd` gave 203, 257, 261, 265, 260, 185 bp (`results/predictd.tsv`, job 515552).

Held-out list (`results/heldout_list.tsv`): 5 calibration pairs by the same rule with seed 20261216, excluding the development ENCODE experiments and cell types: H3K9me3 SE 51 (SRX2410031), H3K4me1 SE 51 (SRX2409784), CTCF PE 101 (SRX3322641), ATAC-seq PE 79 (SRX10660956), and H3K36me3 SE 36 (SRX2156857). H3K36me3 is a fallback class: the planned H3K4me3 PE class found no resolvable pair in 25 tries; the fallback was added before any download. Plus 5 ChIP-Atlas-only experiments (kept by the redundancy rule, test band, 15 M to 60 M reads, one seeded draw per design row of VISION section 7): SRX7267241 (H3K9me3 SE 36), SRX6367365 (H3K4me3 SE 51), SRX6780885 (H3K27ac SE 75), SRX24345799 (H3K27ac PE 150), SRX14286740 (ATAC-seq PE 151). Their reference is our own alignment of the FASTQ, built on Fir for the four ChIP-seq experiments (`HELDOUT_CAONLY.md`).

## 6. Reference, the three tracks, and the noise floor

Code: `scripts/build_pair.py`. Reads: every BAM record with none of the flags 0x4, 0x100, 0x200, 0x400, 0x800 (the ENCODE BAMs are already filtered).
- **Track 1, the reference**: the pileup of section 1 from the ENCODE BAM, with d = ENCODE's `estimated_fragment_len` of that BAM (from it2 on; the pilot used our own cross-correlation, which differed by -16 to +16 bp).
- **Noise floor**: the reads split into two halves by `crc32(read name) & 1` (mates stay together); each half piled up the same way. The floor is the metric of 2 x half 1 against 2 x half 2, on the strata of the full reference. Recipe and reference share all reads, so their difference is bias; the floor is sampling noise at half depth.
- **Track 2**: the same reads as unextended coverage [l, e) per record, scaled by 1e6 / N_ref, rounded to 6 significant digits (as bedtools prints a bedGraph), stored as float32 (as bigWig), then the recipe with N = 1e6 / float32(round6(1e6 / N_ref)) and L = the knee span of step 3, found on this track's own coverage from the experimentList read length (before 2026-12-18: the modal span of the BAM). It isolates the loss of the count space.
- **Track 3**: the ChIP-Atlas bigWig, then the recipe. It adds the pipeline difference.
- Track 3 is depth-matched before comparison, two ways: x N_ref / N_ca, and x (reference mass in mappable bins) / (track mass in mappable bins) (`@mm`).

## 7. Metrics

Code: `scripts/metrics.py`. Bins: 25 bp at 25i + 12 on the chromosomes of the run. Bins with any overlap with the ENCODE GRCh38 exclusion list ENCFF356LFX are dropped.

Strata, all from the reference:
- lowmap: fewer than 13 of the bin's 25 bases (share < 0.5) in Umap k uniquely mappable regions, k as in section 3 step 8.
- peak: not lowmap and reference p-score >= 5.
- flank: not lowmap, not peak, within 40 bins (1 kb) of a peak bin.
- background: the other mappable bins.
- Peak regions: maximal runs of consecutive peak bins.

P-score (the MACS2 no-control rule at bin resolution; `src/candi/store/pval_from_counts.py`): lambda_i = max(lambda_bg, mean of the track over the 401 bins centred on i), lambda_bg = the track's mean over all kept bins; score_i = -log10 P(Poisson(lambda_i) > floor(x_i)), capped at 1000. Each track gets its own lambda. The 401-bin window crosses chromosome joins in the concatenated array (2 joins in about 10.6 M bins).

For a track e against the reference t (sums over the named bins):
- mass ratio per stratum: sum e / sum t.
- nMSE in peak bins: sum (e - t)^2 / sum (t - mean t)^2.
- summit ratio: per peak region, max e / max t (regions with max t > 0); the median over regions. Summit offset: |argmax e - argmax t| in bins, median.
- background variance over mean: (var e / mean e) / (var t / mean t) over background bins.
- p-score Pearson over mappable bins; peak-overlap F1 = 2 |A and B| / (|A| + |B|), A and B the mappable bins with p-score >= 2.
- Pearson and Pearson of log1p over mappable bins; Spearman over 2,000,000 mappable bins drawn without replacement (numpy seed 0).
- From the decoder (section 3 step 4): integer share; share corrected; share of bases rebuilt equal. For the reference BAM: share of reads whose span is not the modal span.

Proposed bands of VISION section 7 (reported as counts of pairs inside them, not as a decision): integer share >= 0.999; off-modal reads <= 5%; rebuilt equal >= 99%; mass ratio 0.95 to 1.05; nMSE <= 2x floor; summit ratio 0.85 to 1.15; background variance/mean within 10% (0.9 to 1.1); p-score Pearson >= 0.95; F1 >= 0.85.

## 8. Results

### 8.1 Development, chr1, chr8, chr21

Each pair keeps 17,307,771 bins on the three chromosomes after the exclusion list (`results/metrics_it3.tsv`, n_bins); 1.44 M to 2.18 M of them are lowmap, depending on k (lowmap_bins). Full table: `results/before_after_dev_chr1_8_21.tsv`.

Track 3, final recipe (ChIP-seq: `localp1`, per-target d, mappable-mass depth; cut assays: `random`, mappable-mass depth), against the floor:

| pair | floor nMSE | nMSE | peak mass | background mass | summit | variance/mean | p-score Pearson (floor) | F1 (floor) |
|---|---|---|---|---|---|---|---|---|
| H3K27me3 SE 36 | 0.293 | 0.190 | 0.840 | 1.024 | 0.756 | 0.840 | 0.745 (0.415) | 0.387 (0.238) |
| H3K4me3 SE 76 | 0.230 | 0.094 | 0.977 | 1.007 | 0.970 | 1.141 | 0.965 (0.875) | 0.609 (0.270) |
| H3K27ac SE 76 | 0.299 | 0.127 | 0.962 | 1.004 | 0.955 | 1.184 | 0.918 (0.743) | 0.574 (0.252) |
| H3K27ac PE 101 | 0.221 | 0.053 | 0.947 | 1.010 | 0.931 | 1.001 | 0.858 (0.772) | 0.707 (0.267) |
| CTCF SE 76 | 0.837 | 0.367 | 0.937 | 1.001 | 0.958 | 1.393 | 0.777 (0.359) | 0.401 (0.106) |
| POLR2A PE 76 | 0.062 | 0.064 | 0.988 | 1.001 | 0.881 | 1.000 | 0.942 (0.925) | 0.676 (0.329) |
| ATAC-seq PE 101 | 0.034 | 0.137 | 0.891 | 1.101 | 0.774 | 2.268 | 0.834 (0.940) | 0.725 (0.575) |
| DNase-seq PE 76 | 0.140 | 0.120 | 0.843 | 1.062 | 0.863 | 1.906 | 0.830 (0.852) | 0.600 (0.413) |

Track 2 (count-space loss alone) with the same recipe: nMSE 0.041 to 0.380, i.e. 0.28x to 2.4x the floor; with the reference's own d, the ChIP-seq median is 0.21x the floor (`results/variants_it3.tsv`, `t2|localp1_oracle`).

Decoder and de-normalization (`results/metrics_it3.tsv`): integer share 1.0 on every chromosome of every bigWig. ChIP-Atlas share corrected: 0.006 to 0.037 for single-end and PE ChIP-seq except POLR2A (0.383); 0.259 (ATAC-seq) and 0.443 (DNase-seq). Rebuilt equal: 0.981 to 0.997 for ChIP-seq except POLR2A 0.930; 0.920 (ATAC-seq), 0.824 (DNase-seq). The ENCODE BAMs themselves have 0.0% to 1.2% off-modal reads for ChIP-seq except POLR2A (32.4%); 42.8% (ATAC-seq) and 68.8% (DNase-seq).

Low-mappability bins: track 3 holds 3.6x (ATAC-seq) to 35x (H3K27ac PE) the reference mass there (`metrics_it3.tsv`, mass_ratio_lowmap of the final tracks).

Gains per fix (ChIP-seq medians, track 3): see `REPORT.md`, table "Which failures were fixed"; sources `results/variants_pilot.tsv`, `results/variants_it3.tsv`.

### 8.2 Genome-wide

Track 3 (the real ChIP-Atlas bigWig), final recipe with depth by mappable mass, chr1 to chr22 and chrX, 118,412,737 bins per pair. Job array 515632 on Solar (2026-12-16 to 2026-12-17). Sources: `results/before_after_dev_genome.tsv`, `results/metrics_genome.tsv`, `results/variants_genome.tsv`.

Variants built: center, random, localp1; 110 GB and 2 CPUs per task; 50 min 44 s to 2 h 48 min 51 s of wall time per pair, tracks and metrics together (`sacct -j 515632`). Summarized with `python scripts/summarize.py <out dir> genome results`.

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

### 8.3 Held-out pairs, genome-wide

Run on 2026-12-17, after the PI froze the pass rule (VISION section 7, ruling 18). The recipe, the code and the build options were those of section 8.2 (`--no-est --variants center,random,localp1`, so the seed of `localp1` is 19 as before). Nothing was changed after the results. Chromosomes chr1 to chr22 and chrX, 118,412,737 bins per pair (`results/metrics_heldout.tsv`, n_bins).

Pairs (`results/heldout_list.tsv`; on Solar `W/work/heldout_pairs.tsv`, the same rows without the rule column). Reference d is ENCODE's `estimated_fragment_len` of the BAM (`results/enc_fraglen_heldout.tsv`, `encode_fraglen.py pairs`). Recipe d is the per-target median of `results/enc_fraglen_by_target.tsv`; every target has 20 or more BAMs there. N, L and Umap k are from `results/metrics_heldout.tsv`.

| task | ChIP-Atlas SRX | ENCODE experiment / BAM | assay, layout | biosample | N_ref / N_ca | L metadata / fitted | reference d / recipe d | Umap k |
|---|---|---|---|---|---|---|---|---|
| 0 | SRX2410031 | ENCSR936UEX / ENCFF429FQH | H3K9me3 SE | A549 | 46,395,547 / 54,807,734 | 51 / 51 | 200 / 195 | 50 |
| 1 | SRX2409784 | ENCSR529YKU / ENCFF012NSD | H3K4me1 SE | A549 | 33,821,363 / 38,226,738 | 51 / 51 | 180 / 200 | 50 |
| 2 | SRX3322641 | ENCSR492ZIW / ENCFF634WCM | CTCF PE | thyroid gland | 40,488,440 / 46,250,688 | 101 / 102 | 215 / 180 | 100 |
| 3 | SRX10660956 | ENCSR096VEO / ENCFF004CBW | ATAC-seq PE | HG03135 | 72,560,498 / 68,116,641 | 79 / 79 | n/a | 50 |
| 4 | SRX2156857 | ENCSR000FCV / ENCFF066NXX | H3K36me3 SE | SK-N-SH | 19,514,005 / 23,733,746 | 36 / 36 | 190 / 190 | 36 |

The fitted span of CTCF (102) comes from `best_L` (section 3, step 3), as in development. The four ChIP-seq `caonly_*` rows were scored on Fir; the procedure, the results and the deviations are in `HELDOUT_CAONLY.md` (two pass, two fail; both fails trace to the reference fragment length). The ATAC-seq row was not scored.

Commands (Solar; `W` as above):
1. `python encode_fraglen.py pairs heldout_pairs.tsv enc_fraglen_heldout.tsv` (head node, ENCODE REST API).
2. `PAIRS=W/work/heldout_pairs.tsv sbatch --export=ALL download.sbatch` (job 515762; 5 min 16 s; `W/data` grew from 21 GB to 33 GB).
3. `TAG=heldout CHROMS=chr1,...,chr22,chrX EXTRA="--no-est --variants center,random,localp1" PAIRS=W/work/heldout_pairs.tsv ENCFL=W/work/enc_fraglen_heldout.tsv sbatch --dependency=afterok:515762 --mem=110G -t 6:00:00 --export=ALL --array=0-4 pair.sbatch` (job array 515763). `pair.sbatch` got one change for this run: the reference d table is the variable `ENCFL`, with the development table as the default.
4. `python summarize.py W/out heldout W/results_heldout` gave `results/metrics_heldout.tsv` and `results/variants_heldout.tsv`.
5. `python scripts/verdict.py results/metrics_heldout.tsv results/heldout_verdict.tsv` applied the frozen rule. A second script, written apart from `verdict.py` with the csv module only, recomputed the two deciding rows and the pair verdicts from `metrics_heldout.tsv`: 0 mismatches in 10 rows.
6. The five `W/out/*.heldout.npz` arrays (5.3 GB to 8.2 GB each) were deleted after the metrics existed. The JSON and metrics files stay. The work folder was 52 GB after the run.

Cost (`results/sacct_heldout.tsv`; node cs-venus-03, 2 CPUs and 110 GB requested per task, 2 tasks at a time): wall time 1 h 34 min 24 s, 1 h 33 min 16 s, 1 h 11 min 52 s, 52 min 30 s and 1 h 7 min 0 s for tasks 0 to 4; peak memory (MaxRSS) 68.3, 68.3, 79.7, 55.8 and 76.8 GiB; 45,484 CPU-seconds in total. The array ran from 04:04:55 to 07:38:49.

Verdict (`results/heldout_verdict.tsv`). The rule applies to track 2 (`t2_localp1_assay`) and track 3 (`t3_localp1_assay@mm`) against track 1. A pair passes when both deciding rows hold for both tracks.

| pair | floor nMSE | track 3 nMSE | track 3 nMSE / floor | track 3 background variance/mean | track 2 nMSE / floor | track 2 background variance/mean | verdict |
|---|---|---|---|---|---|---|---|
| H3K9me3 SE 51 | 1.268 | 1.316 | 1.04 | 1.060 | 0.32 | 1.124 | fail (track 3 nMSE) |
| H3K4me1 SE 51 | 0.700 | 0.208 | 0.30 | 0.952 | 0.33 | 1.158 | pass |
| CTCF PE 101 | 0.065 | 0.161 | 2.48 | 1.403 | 0.87 | 0.838 | fail (track 3 nMSE and background) |
| H3K36me3 SE 36 | 1.142 | 0.554 | 0.48 | 0.896 | 0.30 | 1.081 | pass |
| ATAC-seq PE 79 (record only) | 0.073 | 0.085 | 1.16 | 48.24 | 0.46 | 1.064 | the rule does not apply |

Reported rows of track 3 (`results/heldout_verdict.tsv`): integer share 1 for every pair (in band); reference off-modal span 0.0% to 1.8% for ChIP-seq (in band) and 31.0% for ATAC-seq (flagged); rebuilt equal 99.1% to 99.7% for the single-end pairs (in band) and 94.0% for CTCF (flagged); mass ratio of the peak stratum 0.85 (H3K36me3), 0.91 (H3K4me1), 0.90 (H3K9me3), all flagged, and 0.958 for CTCF (in band); summit ratio 0.846 for H3K36me3 (flagged) and 0.885 to 0.935 for the others (in band); p-value Pearson 0.67 to 0.92 and F1 0.44 to 0.68, flagged for every pair. The floor reaches a p-value Pearson of 0.22 to 0.90 (`metrics_heldout.tsv`, floor_h1x2).

Facts that bear on the two fails (`results/metrics_heldout.tsv`):
- With the reference's own d (`t3_localp1_oracle@mm`), track 3 nMSE is 1.293 for H3K9me3 (1.02 times the floor) and 0.159 for CTCF (2.45 times). The fragment length does not explain either fail.
- The decoder corrected 52.0% of the ChIP-Atlas CTCF reads (`t3_share_corrected`), against 0.6% to 1.7% for the single-end pairs.
- ChIP-Atlas holds 1.13 to 1.21 times the reference reads for the ChIP-seq pairs (`t3_reads_over_ref_reads`). Low-mappability bins hold 3.8 to 12.3 times the reference mass (`mass_ratio_lowmap`); they are masked by the rule.
- The ATAC-seq background ratio of 48.24 was not investigated.

## 9. Known failure modes

1. **Fragment length per experiment** (all ChIP-seq). A fixed per-target d gives a mass error of d_target / d_experiment: 0.83 to 1.32 on these pairs (section 5). The spread of ENCODE d within a target has an inter-quartile range of about 40 to 80 bp (`results/enc_fraglen_by_target.tsv`). No estimate from an unstranded bigWig worked (section 4).
2. **Multi-mapped reads** (all; strongest for 36 bp reads). ChIP-Atlas has no mapping-quality filter. Low-mappability bins carry 3.6x to 35x the reference mass; N is inflated by the same reads, so depth by N under-states peaks. Mask the bins; use the mappable mass as the depth.
3. **Cut assays from adapter-containing libraries** (ATAC-seq and DNase-seq, paired-end). ChIP-Atlas aligns end-to-end without trimming. Only 54.5% and 52.9% of spots mapped (`dev_pairs.tsv`), against 89.2% to 98.6% for the ChIP-seq pairs. Background variance/mean stays about 2x the reference, and ATAC-seq nMSE is 4.0x its floor. ChIP-Atlas holds fewer reads than the ENCODE BAM for these two (0.84x, 0.79x of the reference reads on chr1, chr8, chr21; `metrics_it3.tsv`, t3_reads_over_ref_reads). The reads lost are the short fragments; this was inferred, not measured.
4. **Variable spans** (paired-end cut assays; ENCODE POLR2A). The decoder absorbs them but corrects 26% to 44% of reads; narrow summits lose up to 14% (POLR2A summit 0.88).
5. **Broad marks with short reads** (H3K27me3 SE 36). Peak mass 0.84 and summit 0.76 after all fixes. The nMSE is still below the floor, because the floor of a broad mark at this depth is large.
6. **Background over-dispersion of the local strand** (CTCF 1.39, H3K27ac SE 1.18). The prior of 1 window mean leaves some; a prior of 4 removes it at the cost of summit height (section 4).

## 10. Software, commands, jobs, cost

Environment: conda prefix `/project/compbio-lab/mfa76/envs/epi4d_conv` (built by job 515535 with miniforge mamba; numba added on 2026-12-16). Key versions (`results/env_key_versions.txt`): python 3.11.18, numpy 2.4.6, scipy 1.17.1, pandas 3.1.2, pysam 0.24.1, pybigwig 0.3.30, numba 0.68.1, samtools 1.25, htslib 1.25, bedtools 2.31.1, macs3 3.0.4. Full export: `results/env_epi4d_conv_export.txt`.

Cluster: Solar (SFU), account compbio-lab, node cs-venus-03 (48 CPUs, 256 GB).

Commands (all from `scripts/`, copied to `W/code/`):
1. Candidate table: built locally from the survey table and experimentList.tab (pandas join on the read-set component; `W/work/pairs_all2.tsv.gz`).
2. `python select_pairs.py pairs_all2.tsv.gz .` (Solar head node; ENCODE REST API, ChIP-Atlas HEAD requests, generic User-Agent).
3. `sbatch download.sbatch` (job 515536; 7 min 7 s; 21 GB in `W/data`).
4. `python encode_fraglen.py pairs dev_pairs.tsv enc_fraglen_dev.tsv`; `encode_fraglen.py assays enc_fraglen_by_target.tsv` (job 515554).
5. `sbatch predictd.sbatch` (job 515552).
6. `TAG=<tag> CHROMS=<list> EXTRA=<options> sbatch --array=0-7 pair.sbatch` (build_pair.py, then metrics.py): pilot 515543, it2 515555, it3 `EXTRA="--caps 1,2 --variants center,random,local,localp1,localp4"` 515564, genome `EXTRA="--no-est --variants center,random,localp1"` 515632.
7. `python summarize.py W/out <tag> results/`.
8. Recipe cost alone: `sbatch recipe_cost.sbatch` (job 515633).
9. Synthetic checks (jobs 515668, 515669): `python test_recipe.py` simulates 200,000 reads of span 50 on 2 Mb with 1.5% odd spans; the decoder recovered the leftmost positions with 0.016 absolute error per read and corrected 4.5% of reads; the bin mass x 25 per read was 201.4 for every strand variant at d = 200; de-normalization of float32 coverage was exact (share 1.0). `python test_pile.py` compares the bin-centre pileup with a per-base pileup for every mode and variant on 30,000 random reads: maximum absolute difference 0.
10. Everything at once, skip-if-exists: `bash W/code/runall.sh <tag>` (tag it3 or genome; it sets the build options of that round). Pilot and it2 used earlier states of `build_pair.py`; only it3 and genome are reproducible from the code as it is now.

Cost (`results/sacct_dev.tsv`): see the iteration table in section 4. Peak memory per development task: 14.5 to 26.6 GB (MaxRSS). Recipe cost per bigWig genome-wide (job 515633, one CPU, 24 GB requested, all 8 bigWigs in series, 38 min 58 s in total, 4,676 CPU-seconds): 241 to 325 s wall time and 9.49 to 9.57 GB peak memory per bigWig (`results/recipe_cost.tsv`; `/usr/bin/time -v`). The time is mostly bigWig reading and the decoder; it grows with N only weakly (276 s at 27 M reads, 316 s at 70 M).

Disk: `W/data` 21 GB (8 BAMs with index, 8 bigWigs, Umap k24/k36/k50/k100, exclusion list); `W/out` holds the per-pair npz files (pilot and it2 arrays deleted). Manifest: `results/MANIFEST.tsv`.

## 11. What was not checked

- The ChIP-Atlas-only ATAC-seq experiment of the held-out set.
- The ATAC-seq background ratio of 48.24 (section 8.3). The cause of the two ChIP-seq held-out fails (H3K9me3 SE 51, CTCF PE 101) was found on 2026-12-17 (`DIAGNOSIS.md`).
- More than one pair per assay class, so the spread across experiments is unknown.
- Controls (input), H3K79me2 (H3K36me3, H3K9me3 and H3K4me1 only in the held-out set, section 8.3), transcription factors other than CTCF, single-end ATAC-seq and DNase-seq, single-end reads of 100 bp or longer.
- A MACS2 run: p-scores use the no-control Poisson rule on bins; peaks are reference bins with p-score >= 5.
- ChIP-Atlas v2 files (fastp, bwa-mem2, MACS3): soft clips and trimming will break the fixed-span decoder.
- Whether the lost reads of the cut assays are the short fragments (inferred from the mapping rates).
- The effect of the recipe on a model trained with ChIP-Atlas rows.
