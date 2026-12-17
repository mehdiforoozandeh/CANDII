# Held-out ChIP-Atlas-only experiments: conversion check on Fir

Written 2026-12-17. Paths are relative to `cruxvault/INSTRUCTIONS/Epi4D/conversion_check/`. The cluster work folder is `/scratch/mforooz/epi4d_caonly/` on Fir (call this `W`). The recipe and the pass rule are the frozen forms of `METHODS.md` section 3 and `../VISION.md` section 7. Nothing was tuned after a result was seen.

## Result

Two of the four experiments pass. Two fail. Sources: `results/caonly_verdict.tsv`, `results/metrics_heldout_caonly.tsv`. The verdict was recomputed by a second, independent script (`scripts/caonly_verdict_check.py`, standard library only); it agreed on all four.

| experiment | assay, layout, L | floor nMSE | track 2 nMSE | track 3 nMSE | track 2 bg var/mean | track 3 bg var/mean | verdict |
|---|---|---|---|---|---|---|---|
| SRX7267241 | H3K9me3 SE 36 | 1.404 | 9.224 | 1.739 | 1.845 | 0.4295 | **fail** (all four deciding values out) |
| SRX6367365 | H3K4me3 SE 51 | 0.07851 | 0.1756 | 0.07627 | 0.8958 | 1.099 | **fail** (track 2 error above the floor) |
| SRX6780885 | H3K27ac SE 75 | 0.3062 | 0.1662 | 0.1277 | 1.033 | 1.138 | pass |
| SRX24345799 | H3K27ac PE 150 | 0.2265 | 0.06312 | 0.08912 | 1.095 | 1.062 | pass |

Thresholds: nMSE in peak bins at or below the floor nMSE; background variance over mean, recipe over reference, 0.8 to 1.4. Track 2 is `t2_localp1_assay`; track 3 is `t3_localp1_assay@mm`; the floor is `floor_h1x2`.

Reported rows outside their bands (flagged, not deciding; `results/caonly_verdict.tsv`):
- SRX7267241: mass ratio (track 2: peak 1.79, flank 4.05, background 3.85; track 3: peak 0.55, flank 1.15); summit ratio (1.57, 0.41); p-value Pearson and F1 (0.51 and 0.27; 0.37 and 0.05).
- SRX6367365: rebuilt equal of track 3 (0.987); mass ratio (track 2: 0.78, 0.83, 0.79; track 3: peak 0.92, background 1.056); summit ratio of track 2 (0.79); F1 (0.71, 0.70; Pearson 0.968 and 0.965 in band).
- SRX6780885: off-modal span 0.33; rebuilt equal (0.968, 0.947); mass ratio (track 2: 0.83 to 0.86; track 3: peak 0.93); p-value Pearson (0.92, 0.91) and F1 (0.62, 0.59).
- SRX24345799: off-modal span 0.14; rebuilt equal (0.854, 0.900); mass ratio (track 2: 1.08 to 1.10; track 3: peak 0.946); F1 (0.79, 0.71); p-value Pearson of track 3 (0.82).
- In band for all four: integer share of track 3 (1.0 on every chromosome).

## Why the two experiments failed

**SRX7267241 (H3K9me3 SE 36).** The reference fragment length failed. The strand cross-correlation of our BAM fell from the lower edge of its search range onward and had no fragment peak. So `build_pair.py` returned d = 50, its search bound (`max(L + 10, 50)` with L = 36; `out/SRX7267241.heldout_caonly.json`, `xcor_curve_head`: 111,363 at lag 50, 109,894 at lag 195). The reference was therefore piled with 50 bp boxes, and the recipe with the H3K9me3 median of 195 bp. The expected mass ratio is 195 / 50 = 3.9; track 2 measured 3.85 in the background bins. With the reference's own d (50) on both sides, track 2 passes (`t2_localp1_oracle`: nMSE 0.0972, background ratio 1.033), and track 3 is under the floor (`t3_localp1_oracle@mm`: 1.306 against 1.404, background 0.932). This experiment also has little enrichment: 28,280 peak bins of 118,412,737, and the half-against-half p-value Pearson is 0.067 (`results/metrics_heldout_caonly.tsv`, `peak_bins`, `floor_h1x2`).

**SRX6367365 (H3K4me3 SE 51).** This is known failure mode 1 of `METHODS.md` section 9: one fragment length per target. The reference d was 255 bp, and the H3K4me3 median is 200 bp. The expected mass ratio is 200 / 255 = 0.78; track 2 measured 0.777 (peak) and 0.788 (background). Track 3 passes because the `@mm` scaling matches its depth by mappable mass. Track 2 has no such scaling in the frozen rule. With the reference's own d, track 2 is at 0.0449 (`t2_localp1_oracle`).

## What was run

**Experiments** (`results/heldout_list.tsv`, rows `caonly_*`; `caonly_ATAC_PE` skipped as instructed). The European Nucleotide Archive runs and the ChIP-Atlas records are in `results/caonly_pairs.tsv` and `results/caonly_experimentList_rows.tsv` (hg38 rows of experimentList.tab, read on 2026-12-17).

| experiment | run | FASTQ bytes (ENA) | ChIP-Atlas spots, % mapped, % dup | ENA instrument |
|---|---|---|---|---|
| SRX7267241 | SRR10587258 | 1,581,754,104 | 41,171,066, 90.6, 4.1 | HiSeq 2000 |
| SRX6367365 | SRR9602080 | 1,306,483,010 | 38,521,789, 98.1, 15.0 | HiSeq 2500 |
| SRX6780885 | SRR10046314 | 2,547,580,341 | 56,436,604, 93.0, 72.0 | NextSeq 500 |
| SRX24345799 | SRR28781181 | 2,364,217,955 + 2,519,980,283 | 31,607,965, 90.6, 18.7 | HiSeq X Ten |

**Reference BAM** (`scripts/caonly_align.sbatch`, array job 11325039, 16 CPUs, 64,000 MB):
1. FASTQ from ENA, md5 checked against the ENA `fastq_md5`.
2. `fastp` 0.24.0, default settings (`--detect_adapter_for_pe` for PE).
3. `bowtie2` 2.5.4, `--mm`, PE `-X 2000`. Index: `/cvmfs/ref.mugqic/genomes/species/Homo_sapiens.GRCh38/genome/bowtie2_index/Homo_sapiens.GRCh38`. Its 195 sequences have `chr` names and the headers of the GRCh38 no-alt analysis set (GCA_000001405.15, with chrEBV; `bowtie2-inspect -s`), i.e. the assembly that ENCODE uses. It is not Ensembl-named. The lengths of chr1 to chr22 and chrX equal the bigWig header for all four experiments (`CHROMCHECK ok 23 of 23` in each pair log).
4. ENCODE ChIP-seq pipeline filters. SE: `samtools view -F 1804 -q 30`, sort, Picard 3.1.0 `MarkDuplicates` (`REMOVE_DUPLICATES=false`), `samtools view -F 1804`. PE: `samtools view -F 1804 -f 2 -q 30`, sort by name, `samtools fixmate -r`, `samtools view -F 1804 -f 2`, sort, `MarkDuplicates`, `samtools view -F 1804 -f 2`. samtools 1.22.1.

| experiment | reads after fastp | bowtie2 overall rate (ours) | ChIP-Atlas % mapped | records after MAPQ 30 | Picard duplicate share | final records (N_ref) |
|---|---|---|---|---|---|---|
| SRX7267241 | 38,960,744 | 95.71% | 90.6% | 27,412,604 | 0.0132 | 27,049,472 |
| SRX6367365 | 38,148,618 | 98.28% | 98.1% | 32,518,584 | 0.156 | 27,449,918 |
| SRX6780885 | 55,897,294 | 93.43% | 93.0% | 47,368,972 | 0.733 | 12,655,336 |
| SRX24345799 | 61,554,846 mates | 99.15% | 90.6% | 55,011,288 | 0.199 | 44,084,674 |

Source: `results/caonly_aln_<SRX>.txt`. Our rate is over the reads after fastp; the ChIP-Atlas rate is over the raw spots, without trimming.

**Tracks and metrics** (`scripts/caonly_pair.sbatch`, array job 11325040). The same code and options as the genome-wide development run (`METHODS.md` section 8.2): `build_pair.py --no-est --variants center,random,localp1 --chroms chr1..chr22,chrX --assay-fraglen enc_fraglen_by_target.tsv`, then `metrics.py`, then `summarize.py out heldout_caonly results`, then `verdict.py`, then `scripts/caonly_verdict.py` (adds the alignment facts). The shared scripts were not changed. The only adapter is the pair table `results/caonly_pairs.tsv`: its `enc_bam` column names our BAM (`<SRX>.ref`), so `build_pair.py` reads it from `W/data/bam/` as it reads an ENCODE BAM. Recipe fragment length: the ENCODE per-target median (`results/enc_fraglen_by_target.tsv`): H3K9me3 195, H3K4me3 200, H3K27ac 215. Umap k by read length: 36, 50, 50, 100.

**Masks.** Umap k36, k50, k100 and the exclusion list ENCFF356LFX from the URLs of `scripts/download.sbatch` (`scripts/caonly_refs.sbatch`, job 11303750). Their byte sizes equal the Solar copies in `results/MANIFEST.tsv` (18,933,698; 7,969,055; 1,870,831; 8,211).

**Environment.** Modules `StdEnv/2023 python/3.11.5`, and a virtualenv at `W/venv` from the Alliance wheelhouse: numpy 2.4.2, scipy 1.17.1, pandas 3.0.5, pysam 0.24.0, pyBigWig 0.3.25, numba 0.65.1 (`results/caonly_pip_freeze.txt`). Solar has python 3.11.18, numpy 2.4.6, scipy 1.17.1, pandas 3.1.2, pysam 0.24.1, pyBigWig 0.3.30, numba 0.68.1 (`results/env_key_versions.txt`). The wheelhouse had no closer versions for Python 3.11.

**Cost** (`sacct`).

| step | job | wall time per experiment | peak memory (MaxRSS) |
|---|---|---|---|
| alignment and filters | 11325039_0 to _3 | 13 min 19 s, 13 min 30 s, 21 min 3 s, 39 min 56 s | 25.1, 25.4, 26.7, 47.8 GB |
| tracks and metrics | 11325040_0 to _3 | 33 min 19 s, 30 min 27 s, 33 min 48 s, 31 min 28 s | 79.8, 79.7, 78.9, 78.6 GB |

The pair jobs requested 30 CPUs and 120,000 MB, because Fir gives 4,000 MB per core on its standard nodes; the code uses about 2 CPUs. Scratch use: 48 GB in `W` (FASTQ, BAMs, npz).

**Failed attempts** (no result came from them). Job 11301187: ENCODE answered HTTP 405 to a browser-like User-Agent; the refs job now uses the User-Agent of `download.sbatch`. Job 11301188: HTTPS to `ftp.sra.ebi.ac.uk` did not connect from Fir. Jobs 11303751, 11309064 and 11314357: the ENA HTTP connection dropped in compute jobs (wget exit 4 and 8). The final FASTQ files were fetched with a resumable `wget -c` on the Fir login node into `W/fastq/` and passed the md5 check in job 11325039. Pair jobs 11301189, 11303752, 11309065 and 11314358 were cancelled before they started.

## Deviations from the development procedure

1. **Reference fragment length.** The development references used ENCODE's own `estimated_fragment_len` of the BAM. These experiments have no ENCODE BAM, and SPP (the ENCODE tool) is not on Fir. So the reference d is the strand cross-correlation of `build_pair.py` (read 1 for PE), the method of the pilot (`METHODS.md` section 6). On the development pairs it differed from ENCODE's d by -16 to +16 bp. Here it gave 50 (the search bound; a failed estimate), 255, 257 and 197 bp. This deviation decides the H3K9me3 fail.
2. **Adapter trimming.** fastp trims adapters and low-quality ends; the ENCODE histone pipeline does not. Trimming gives reads of several lengths: the off-modal span share is 0.33 for SRX6780885 and 0.14 for SRX24345799.
3. **SRX24345799 is CUT&Tag.** ChIP-Atlas lists its library strategy as OTHER, and its GEO title reads "S1D2 H3K27ac rep1,CUT&Tag". The rule scored it as ChIP-seq. Its pass does not test the paired-end ChIP-seq class.
4. **Cluster and environment.** Fir in place of Solar, with the package versions above. The Fir environment was not checked for bit-equal output against Solar on a development pair.
5. **Duplicate and orphan removal.** Picard `MarkDuplicates` as in ENCODE; for PE, `fixmate -r` and `-f 2` in place of the ENCODE orphan-removal script.

## What was not checked

- A reference built with a working fragment length for SRX7267241. A rerun with another reference d after this result would be a post-hoc change, so it was not run. The oracle rows above show the size of the effect.
- Bit-equality of the Fir environment with Solar.
- The ATAC-seq row `caonly_ATAC_PE` (skipped by instruction).
- Whether ChIP-Atlas and our pipeline keep the same reads: ChIP-Atlas holds 1.08 to 1.31 times our reads (`t3_reads_over_ref_reads`), as expected without a MAPQ filter.
- A MACS2 peak call; peaks are reference bins with p-score 5 or more, as in development.
