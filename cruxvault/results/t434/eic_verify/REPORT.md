# Reproducing the EIC's published tracks from our data (pilot, chr21)

Date: 2026-12-20. Code: `tools/t434/eic_verify.py`, job script `slurm/t434/eic_verify_pilot.sh`. Rerun: `bash runall.sh`.

## 1. How a published track was made (evidence)

- **File.** Each Synapse file is a bigWig of base-resolution intervals that tile each chromosome from 0. Values carry 5 decimals, with no arcsinh or other transform. Probe on chr21 of C01M16, C05M02, C02M01, C02M22 and C05M17: the minimum is 0 or 1e-5, and the DNase-seq maximum is 1,216. This is the `macs2 bdgcmp -m ppois` output of the ENCODE pipelines.
- **Producer.** The Synapse files are not ENCODE's released files. C01M16 is 528,425,471 bytes; ENCODE's GRCh38 signal p-value files of ENCSR082SHT are 507,872,073 and 538,518,120 bytes, and no md5 matches. The paper (Schreiber et al. 2023, Methods, "Data processing") says the organizers ran the ENCODE pipelines on FASTQs themselves:
  - histone ChIP-seq: chip-seq-pipeline2, MACS2 against the pooled control, reads extended 5' to 3' by the fragment length;
  - DNase-seq and ATAC-seq: atac-seq-pipeline, MACS2 without control on read 5' ends with a 150 bp window (`--shift -75 --extsize 150`);
  - in both: MAPQ < 30 removed, duplicates removed, replicates pooled, depth subsampled to at most 50 M reads.
- **Scoring grid.** The challenge takes the mean over each 25 bp bin, with missing = 0, on a ceil(len/25) grid (`eic_score.bin_bigwig`, ported from the organizers' `bw_to_npy.py`). We compare on the first floor(len/25) bins.
- **Fragment length (new).** The published tracks used short fragment lengths, like ENCODE3's estimates, not ENCODE4's (`screen.fraglen.tsv`). We tested 9 histone tracks where the ENCODE3 and ENCODE4 values differ by 98 to 327 bp:
  - ENCODE3's released p-value track matched the published track better on 9 of 9 by Pearson (0.71 to 0.99, against 0.52 to 0.83) and on 8 of 9 by Spearman. The exception is C17M25, at 0.42 against 0.44.
  - The lag-2-bin autocorrelation of the published track equals ENCODE3's (for example, C18M23: 0.522 published, 0.521 ENCODE3, 0.871 ENCODE4). Autocorrelation measures peak width, which is set by the fragment length.
  - On 4 control tracks where the two values agree, the two releases score alike.
  - Our counts use the ENCODE4-like value (`ours` = `encode4` in `../eic_audit/fraglen_vs_encode.tsv`). The worst pilot track is C17M29 (H3K9me3; ours 240 bp, ENCODE3 92 bp). It reaches Pearson 0.61 from our counts against 0.88 from ENCODE3's file.

## 2. Reproducer and pilot (chr21, 27 tracks; `pilot.fir_pilot.tsv`)

The reproducer has three routes:

| route | input | what it does |
|---|---|---|
| `counts` | our counts plus the control's counts | MACS2 ppois at each bin centre. Our counts are MACS2's treatment pileup at the bin centre. |
| `counts_cap50` | the same | the same, with depths capped at 50 M reads |
| `macs2_ours` | our alignments | our pipeline's own base-resolution MACS2 track, mean-binned. It exists for validation and blind rows only. |

Depth check, a second way: sum(pileup) × 25 / extsize recovers the table's read depth within 0.5% on every track.

| measure, median over tracks | counts | counts_cap50 |
|---|---|---|
| Pearson against the published track | 0.884 | 0.884 |
| Spearman against the published track | 0.787 | 0.782 |
| exact-match fraction of bins | 0.0014 | 0.0013 |

Results by split:

- **Training (14 tracks).** Pearson ranges 0.71 to 0.997. DNase-seq and ATAC-seq lie between 0.74 and 0.99. Broad marks are lowest (H3K36me3 0.71, H3K9me3 0.80).
- **Validation (6 tracks).** Our base-resolution MACS2 against the published track gives Pearson 0.99 (C02M22, C12M16), 0.98 (C09M20), 0.93 (C16M17), 0.79 (C03M02) and 0.62 (C17M29). The counts route against our own MACS2 gives a median Pearson of 0.983. So the bin-centre shortcut costs little. Most of the gap comes from the data, not the route.
- **Blind (7 tracks).** We compared our single-end testbed tracks with the original paired-end blind truth on Synapse. Pearson is 0.42 to 0.84, as expected, because the two are processed differently. The test against the organizers' single-end truth (Zenodo, on Nibi) is Nibi job 30854378. It was still queued at this writing, and it will write `nibi:/scratch/mforooz/t434/eic_verify/out/pilot.nibi_blind_se.tsv`.

**Exactness ceiling.** Exact bin-for-bin reproduction is not possible. Even our own base-resolution MACS2 matches only 0.07% to 1.4% of bins.

Some rows show 43% to 52% "exact" bins. These are flat background bins where both tracks hold the same lambda-floor constant, so they are not evidence of a match.

Four causes limit exactness:
1. The fragment length convention (section 1). This cause is fixable.
2. The pipeline's seeded 50 M subsample of the organizers' own tagAlign. It cannot be reproduced, because our reads differ.
3. Aligner and filter versions at repeats. All the largest disagreements sit at chr21 pericentromeric repeats: 8.23 Mb (blacklisted) and 10.33 Mb (not blacklisted, because the challenge blacklist is tiny). For example, C03M02 reads 1,686 published against 68 ours.
4. The MACS2 version: 2.1.x in 2019 against our 2.2.4.

## 3. Identity test of the seven defective DNase-seq rows

**Positive and negative controls (`identity.fir.tsv`).** For non-defective tracks, a track's own experiment reproduces it at Pearson 0.918 from our counts and 0.930 from old-store counts. Another cell type scores 0.34.

**Named experiment from our counts against the alternatives:**

| track | named experiment, our counts | best alternative |
|---|---|---|
| C35M02 | **0.978** | successor 0.66 |
| C39M02 | **0.988** | sibling 0.64 |
| C47M02 | **0.983** | the old store's other-donor experiment ENCSR909YET (donor ENCDO520EJG), 0.44 |
| C49M02 | **0.985** | successor 0.84 |
| C17M02 | **0.815** | sibling 0.62 |

The published tracks were made from the experiments the challenge named. The record's "different donor" finding came from our OLD store's file choice, not from the challenge's track:
- The old store took ENCFF646WNW (ENCSR541JMK, donor ENCDO528BHB) for C02M02.
- The old store took ENCFF824KSF (ENCSR909YET, donor ENCDO520EJG) for C47M02.
- Both files belong to experiments other than the named one, and the portal confirms this.

**Screen of all census candidates (`screen.fir_all.tsv`).** The screen compares each candidate's released ENCODE signal (read-depth normalized, so only rank and shape count) with the published track on chr21. It read 85 files remotely by byte ranges, with no download.
- The named experiment ranks first for 6 of 7 rows (C02M02, C17M02, C24M02, C35M02, C39M02, C49M02).
- For C47M02, the named experiment ranks last of 4 (log Pearson 0.63 against 0.65 to 0.72). The direct test above overrides the screen: the named experiment reproduces C47M02 at 0.983.

**C02M02.** No read-level source of the named ENCSR191FOV is tested yet.

| C02M02 candidate | source | Pearson of log values | Spearman |
|---|---|---|---|
| named ENCSR191FOV | screen | 0.60 | 0.64 |
| successor ENCSR277KRY | screen | 0.54 | 0.44 |
| donor ENCDO451RUA experiments | screen | 0.50 to 0.52 | |
| ENCSR541JMK (other donor) | old-store counts | 0.65 (raw Pearson) | |

So the evidence does not support ENCSR277KRY as the entrants' track. The named experiment's own archived filtered alignment, ENCFF621NOA (4.48 GB), is the decisive test. ENCSR277KRY's ENCFF303KPU should run beside it.

**C24M02.** The screen ranks the named ENCSR921NMD first (0.83), ahead of its successor ENCSR000EOT (0.78). The build of the named experiment that is running is the right source.

## 4. Full-run plan

Measured cost:
- The pilot (Fir job 12094813, 2 cores) ran in 159 s for 27 tracks. That is about 5 s per track on chr21, with 3.9 GB peak memory.
- chr21 is 1.5% of the genome. So one track genome-wide takes about 5.5 min, which is about 0.2 CPU-h on 2 cores.
- All 363 tracks genome-wide therefore cost about 70 CPU-h. If chr1 needs 4 cores for memory, the cost is about 140 CPU-h.
- The remote screen is network-bound, at about 2.5 s per file.

A cheaper equivalent exists. The pilot chromosomes chr1, chr8 and chr21 cover about 14% of the genome, so they cost about 10 CPU-h for all tracks. A disagreement large enough to matter shows on any chromosome. We recommend those three chromosomes for every track, and genome-wide only for flagged tracks.

## 5. Addendum (2026-12-20): C02M02 tested from reads, and where the re-extension inputs live

**C02M02 (`identity.c02.tsv`, Fir job 12100206).** We fetched four alignments with the project's fetcher (`fastq_uniform.fetch_many`); all were md5-checked. They are staged at Fir `/scratch/mforooz/onion/work_candidates/C02M02_identity/`, which no table reads. Each BAM was filtered as the challenge did (`-F 1804 -f 2 -q 30`). Every mate was extended as DNase-seq reads are (shift -75, extension 150), and we scored it on chr21.

| source | Pearson | Spearman | Pearson, 50 M cap | mean ratio |
|---|---|---|---|---|
| named ENCSR191FOV, ENCFF730MFU (2018 filtered) | **0.887** | **0.830** | 0.892 | 1.80 |
| named ENCSR191FOV, ENCFF621NOA (2016 filtered) | 0.795 | 0.658 | 0.796 | 2.29 |
| named ENCSR191FOV, ENCFF013QBP (2018 unfiltered) | 0.672 | 0.787 | 0.631 | 0.93 |
| successor ENCSR277KRY, ENCFF303KPU | 0.725 | **0.371** | 0.726 | 5.52 |

For scale, the reference points are:
- a track's own experiment: Pearson 0.92 to 0.93;
- another donor's adrenal experiment (old store): Pearson 0.65;
- another cell type: Pearson 0.34.

The named experiment's 2018 read set reproduces C02M02 almost at the own-experiment level. The successor does not: its Spearman of 0.37 is the lowest of all candidates, and its peaks are 5.5 times too tall.

One open inconsistency: after the same filter, the "filtered" ENCFF730MFU keeps 461.6 M reads, while its "unfiltered" partner ENCFF013QBP keeps 292.7 M. This needs a look at the files' own flags before either file becomes a source.

**Re-extension inputs for the 92 fragment-length-sensitive experiments (`tagalign_census_fraglen.tsv`).** Every tagAlign that the extended-count store read for these experiments is on disk on Fir, under `/scratch/mforooz/t400/work/onion/work/`:

| inputs | tagAligns | size | on disk |
|---|---|---|---|
| treatment, 92 experiments | 2,072 | 153.5 GB | 2,072 |
| control, 31 experiments | 492 | 50.7 GB | 492 |

None needs tape. The Nibi nearline tars (`onion-work__*`) also hold copies. The Fir files are dated 2026-11-12, so Fir's 60-day scratch purge puts them at risk from about 2027-01-11.

## 6. Addendum: C24M02 (K562 DNase-seq) from reads, and the adrenal file inconsistency

**C24M02 (`identity.k562.tsv`, Fir job 12102122).** We staged 8 alignments with `fetch_many`; all were md5-checked: 84.8 GB in 243 s, at Fir `/scratch/mforooz/onion/work_candidates/C24M02_identity/`. Replicates were pooled, the challenge filter was applied (paired files: `-F 1804 -f 2 -q 30`; single-end or mixed files: `-F 1804 -q 30`), and each source was scored on chr21.

| source | Pearson | Spearman | Pearson, 50 M cap | Spearman, 50 M cap |
|---|---|---|---|---|
| named ENCSR921NMD, unfiltered ENCFF162YGR + ENCFF371IMB (2018) | **0.966** | **0.858** | 0.966 | 0.760 |
| named ENCSR921NMD, filtered ENCFF538GKX + ENCFF299TOZ (2018) | 0.949 | 0.854 | 0.948 | 0.775 |
| successor ENCSR000EOT, unfiltered ENCFF325RTP + ENCFF860XAE (2020) | 0.906 | 0.645 | 0.906 | 0.577 |
| successor ENCSR000EOT, filtered ENCFF205FNC + ENCFF425WDA (2020) | 0.896 | 0.633 | 0.895 | 0.574 |

A track's own experiment scores Pearson 0.92 to 0.93 on this test. The named experiment's archived alignments reproduce C24M02 above that level. So the row can be filled from them without the running build.

**The adrenal "filtered keeps more than unfiltered" result (`bamdiag_C02M02.txt`).** This is not a filtering anomaly. The two files are not a matched pair:
- According to the portal, ENCFF730MFU (`dnase-filter-pe-step-v-2-0`) derives from TWO unfiltered alignments: ENCFF013QBP and ENCFF482VGY.
- The flowcells confirm it. In the first 2 M records, ENCFF730MFU holds reads from HISEQ-2500-1:128 (337,173 reads) and HISEQ-2500-1:93 (21,561 reads). ENCFF013QBP has neither flowcell.
- The flagstats agree. ENCFF730MFU holds 496.5 M reads, all properly paired. ENCFF013QBP holds 553.9 M reads, of which only 343.3 M (62%) are properly paired. So `-f 2` keeps fewer reads from ENCFF013QBP than ENCFF730MFU holds.
- The full unfiltered input of the named experiment is ENCFF013QBP + ENCFF482VGY. ENCFF013QBP alone scored 0.672 in section 5 for this reason.
- Neither file carries duplicate flags: flagstat reports 0 duplicates in both.
- Read names differ in format: ENCFF013QBP keeps a `#barcode` suffix that the filtered file drops. So a name-level comparison between the two files matched 0 names by construction.
