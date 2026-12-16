# R1: ChIP-Atlas format, pipeline, and routes into the Epi4D count space

Read-only research, 2026-12-16. Every fact has a source. "Unverified" marks what I could not check.

Sources used (short names):
- WIKI = https://github.com/inutano/chip-atlas/wiki (raw: https://raw.githubusercontent.com/wiki/inutano/chip-atlas/Home.md), fetched 2026-12-16.
- V1SRC = https://github.com/shinyaoki/chipatlas/blob/master/sh/sraTailor.sh (the v1 per-experiment script; last push 2019-08-02).
- V2 = https://github.com/inutano/chip-atlas-pipeline-v2 (README.md, docs/v1-pipeline-survey.md, docs/v2-initial-plan.md, docs/v2-final-architecture.md, docs/benchmark-results.md, scripts/pipeline-v2.sh; last commit 2026-06-09).
- S19 = Max, sprint 19, `notes/readcount.md` and `output/readcount/chipatlas.tsv` (repo mlibbrecht/01_2026-10-19_research, projects/03_2026-10-20_epi_imputation/sprints/19_2026-11-18/).
- S28 = Max, sprint 28, `report.md` (same repo, sprints/28_2026-12-09_epi4d_split/).
- AVAIL = CANDII `cruxvault/results/t399/AVAILABILITY.md` (branch origin/data-acquisition/t405-epi4d-build).
- T112 = CANDII `cruxvault/tasks/t112_build_the_counterfactual_arms_for_t.md` (branch chunk/t405-C1).

I did not open the 2018/2022/2024 papers. The wiki and the two pipeline repos cover the same methods in more detail.

## 1. What ChIP-Atlas distributes per hg38 experiment

| file | URL pattern | content |
|---|---|---|
| bigWig | `https://chip-atlas.dbcls.jp/data/hg38/eachData/bw/<SRX>.bw` | RPM read coverage, base resolution |
| peak BED4 | `.../eachData/bed<T>/<SRX>.<T>.bed`, T = 05, 10, 20 | MACS2 peaks at q < 1e-5, 1e-10, 1e-20; column 4 = -10 log10 q |
| peak bigBed | `.../eachData/bb<T>/<SRX>.<T>.bb` | the same peaks, BED9 colour-coded |
| genome-wide peak sets | `.../hg38/assembled/...` and "lighter" all-peak files at q 1e-5/1e-10/1e-20/1e-50 | peaks only |
| metadata | `https://chip-atlas.dbcls.jp/data/metadata/experimentList.tab` | column 8 = "processing logs": 4 numbers (reads, % mapped, % duplicates, peaks) |

- Source: WIKI lines 593-682 (URL patterns), 717-740 (assembled files), 781-797 (experimentList schema).
- HTTP HEAD on 2026-12-16 with a generic User-Agent, experiment SRX4615437 (H3K27me3, CLL): `bw` 200, 117,455,502 bytes, Last-Modified 2024-06-27; `bed05`, `bed10`, `bed20` 200; `bb05` 200 (13,498 bytes); `bed50` per experiment 404; `eachData/bam/SRX4615437.bam` 404.
- No BAM, no alignment, no p-value track, no fold-change track, and no count file are served. V2 docs/benchmark-results.md line 152 states it directly: "BAM files are not kept".
- **Answer to the PI.** ChIP-Atlas holds no p-value track. The bigWig is RPM coverage. The peak files carry MACS2 q-values. The roadmap line "ChIP-Atlas holds p-values only" (`cruxvault/INSTRUCTIONS/BigDataSet-Dec01/BACKGROUND.md:54`) is wrong. ChIP-Atlas holds a de-normalizable read coverage, i.e. close to a count.

## 2. The pipeline behind the bigWig (v1, which serves all current hg38 files)

| step | v1 setting | source |
|---|---|---|
| FASTQ | SRA toolkit; runs of one SRX concatenated; PE split into 2 files | WIKI step 1; V1SRC l.168 |
| aligner | Bowtie2 2.2.2, default (end-to-end, `--sensitive`), `--no-unal`; PE with `-1/-2` | WIKI step 2; V1SRC l.226-228 |
| reference | hg38 (exact FASTA, alt contigs or not: unverified) | WIKI step 2 |
| MAPQ filter | **none**. Multi-mapped reads (MAPQ 0-1) are kept | V1SRC l.226-253 (no `-q` anywhere) |
| other flag filter | none beyond `--no-unal` | V1SRC |
| duplicates | SAMtools 0.1.19 `rmdup`; `rmdup -s` for SE, paired `rmdup` for PE | WIKI step 3; V1SRC l.111-113, 250 |
| N (RPM divisor) | `samtools view -c` of the deduplicated BAM, i.e. alignment records; for PE each mate counts | V1SRC l.253, 261 |
| coverage | `bedtools genomecov -bg -ibam -scale 1e6/N` (bedtools 2.17.0) | V1SRC l.305; WIKI step 4 |
| extension | **none**: no `-fs`, no `-pc`, no `-5`. Each read counts over its aligned length L. PE mates count separately; the insert is not filled | V1SRC l.305 |
| bin size | none: bedGraph runs at base resolution, then `bedGraphToBigWig` | V1SRC; V2 benchmark l.152 ("binSize=1") |
| peaks | MACS2 2.1.0 (script: 2.1.1) `callpeak -f BAM -q 1e-X`, **no control** (by policy), PE also as `-f BAM` | WIKI step 6; V1SRC l.283; V2 v2-initial-plan.md l.101-108 |

So the bigWig value at base x equals 1e6/N times the number of deduplicated alignments whose aligned extent covers x. It is coverage of full reads. It is neither extended fragments, nor 5' ends, nor a p-value.

- The wiki itself calls the bigWig "integer-valued read coverage" once de-normalized. ChIP-Atlas's own Diff Analysis does that: "Raw read coverage is reconstructed using total mapped read counts", then edgeR (WIKI section 8, lines 470-525).
- Column 8 caveat. V1SRC computes `alPercent` as post-rmdup records / spots (l.254). S19 found N = reads x %mapped x (1 - %dup) to within 0.1% on 5 of 6 tracks. That fits %mapped measured before dedup. So the production script differs from the 2019 copy (unverified which field definition is current). This does not matter: N is exact from the bigWig itself, because the smallest nonzero value is 1e6/N (S19 "RPM step").

**ChIP-Atlas v2 is coming (risk).** DBCLS is reprocessing all 400K experiments with fastp, bwa-mem2 2.3, `samtools markdup -r`, MACS3, and the same `genomecov -bg` + RPM step (still no MAPQ filter, still no extension) (V2 scripts/pipeline-v2.sh l.94-151; README l.16-20, 49). On 2026-05-26 hg38 had not started (V2 v2-final-architecture.md, status table). The plan archives v1 data after a ~6-month dual-serving window (V2 v2-initial-plan.md l.369-372). Consequence: any v1 bigWig we use must be mirrored now, and "ChIP-Atlas pipeline" will become two processing versions.

## 3. Can our counts be recovered from the bigWig?

Epi4D stores two views per 25 bp bin (`tools/epi4d/store.py:73` on the build branch): (1) starts, the 5' base // 25 per strand; (2) extended, MACS2 `treat_pileup` without `--SPMR`, sampled at base 25i+12.

Arithmetic. Let c(x) be the bigWig value. Then D(x) = c(x) x N / 1e6 is an integer, the number of alignments covering x. Sample D at 25i+12 and you get an integer pileup on our sampling grid. For SE end-to-end alignments of length L, D equals a MACS2 pileup with `--extsize L` and no shift. So **the ChIP-Atlas track is our extended view with the extension set to L instead of the fragment length d**, on a different read set. Genome-wide mass: sum_x D = N x L, against N x d for our view; the expected rescaling is d/L (e.g. 200/50 = 4).

What is lost or different:
1. Fragment extension. Extension = L (36-150 bp; ChIP-Atlas histone median 52 bp, AVAIL l.99) instead of d (~150-250 bp). Rescaling by d/L restores the mass, not the shape. For narrow targets (CTCF, POLR2A, TF-like peaks) the coverage is two strand-shifted lobes, not one centered peak. For broad histone marks at 25 bp the difference is small.
2. Strand and the 5' position. Coverage is strand-blind, so the starts view is not recoverable directly. One untested idea is in section 4(d).
3. MAPQ. ChIP-Atlas keeps multi-mappers; we drop MAPQ < 30. Signal appears in repeats and segmental duplications where our view is near zero. Mask low-mappability bins, or carry "MAPQ 0" as a covariate (CANDI's t112 arm 6 already varies MAPQ).
4. Duplicates. `samtools rmdup -s` (SE) is close to Picard on SE reads. Old `rmdup` on PE is known to mishandle some pairs. Not quantified.
5. Paired-end. Mates count as 2 reads, each over its own length; the insert gap is not filled. N counts mates (S19's 2x track SRX16498450 fits this).
6. Aligner. Bowtie2 end-to-end against ENCODE's bwa. Small effect on unique regions (unverified for these versions).
7. ATAC/DNase. Our view is a 150 bp window centred on the cut (`ACCESS_EXT = (-75, 150)`); ChIP-Atlas covers L bases inward from the cut. Off-centre by ~L/2, narrower.

S19 verified the de-normalization: N from the RPM step equals column 8 within 0.1% on 5 of 6 tracks; the sixth is exactly 2x (PE mates vs pairs). Only 6 hg38 histone tracks were checked.

## 4. Routes into count space

| route | preserves | breaks | cost per experiment |
|---|---|---|---|
| (a) full ENCODE pipeline from SRA FASTQ | everything: same aligner, filters, xcor d, both views | nothing | median 13.4 h, max 30.6 h **Caper leader wall time** (not core-hours), plus ~22 GB FASTQ download |
| (b) de-normalize the v1 bigWig | integer extended-type pileup on our grid; depth N exactly; cell type, lab, date | starts view; extension (L not d); MAPQ; PE handling; dedup tool; v1 files will be archived | ~120 MB download (117 MB measured), well under 0.1 core-h to read and sample |
| (c) light realignment: aligner + our filters + our counting only | identical to (a) for both count views, if we use ENCODE's aligner | ENCODE peaks, IDR, signal tracks (not needed for CANDI) | estimate 10-15 core-h, ~2-3 h wall at 8 cores |
| (d1) paired calibration set | ChIP-Atlas and ENCODE processing of the same reads | n/a | (b)-cost per pair |
| (d2) strand-less start recovery from bp coverage | leftmost positions, if exact | strand; fails with indels, mixed L, multi-run SRX | untested |

Sources and arithmetic:
- (a) The 13.4 h is from T112 l.68: "Median leader wall 13.4 h, max 30.6 h measured". It covered 42 Caper leaders (7 EIC tracks x 6 FASTQ arms: PE, no-dedup, crop 36/50, MAPQ 0/10), each a full ENCODE ChIP pipeline run (bwa, filter, xcor, MACS2, peaks) on Nibi, with child-job queue waits inside the leader wall time. FASTQs ~22 GB each (T112 l.64). It is restated in `INSTRUCTIONS/peeling_the_onion/onion data plan.md:91`, `notes/mini_candi_design_inputs.md:91` and DECISIONS row 9. S28 multiplied it out: 17,735 x 13.4 = 237,649, which S28 reports as "about 240,000 job-hours" and later as "240,000 core-hours". That label is wrong: these are leader wall-hours; the true core-hours were not measured.
- (c) ChIP-Atlas v2 benchmark (V2 docs/benchmark-results.md l.141-148): 20 M reads, 8 cores, bwa-mem2 alignment through markdup 39 min, total with bigWig and MACS3 54 min = 432 core-min = 7.2 core-h. Scaled to the ChIP-Atlas median depth of 32-39 M reads (S28 Figure 6 text), alignment is ~8-10 core-h. Our filter, xcor and pileup from a BAM took 37-55 min per product in T112 (l.71). Total about 10-15 core-h per experiment (estimate). For 17,735 experiments that is ~180,000-270,000 core-h: similar to S28's figure, so (c) saves wall time and queue, not the bulk compute. For a 300-1,000 experiment test set it is ~3,000-15,000 core-h.
- (d1) AVAIL l.25: 9,980 ChIP-Atlas experiments link to ENCODE by ENCODE accession; 19 of 20 spot-checked links confirmed (AVAIL l.38). For each pair we have our counts (from the ENCODE BAM) and the ChIP-Atlas track (from the same reads).
- (d2) For SE end-to-end alignments of fixed length L, the coverage difference is dD(x) = n(x) - n(x - L), where n(x) is the number of reads with leftmost base x. So n follows by recursion from the chromosome start. Strand stays unknown, and one indel or mixed read length breaks the recursion. Idea only; not tested.
- ENA submitted BAMs: not checked (unverified). GEO submitters rarely deposit BAMs for ChIP-seq.

## 5. Recommendation

- **Test set: route (c)**, i.e. realign the chosen post-cutoff ChIP-Atlas experiments (and their controls) from SRA with ENCODE's aligner, then run the exact Epi4D filter and count code. Reason: a test target must be in the same count space as the model's output. Otherwise the score mixes imputation error with pipeline mismatch. The cost is small at test scale (~3,000-15,000 core-h).
- **Training: route (b)** as a separate processing type. Store the de-normalized pileup at 25i+12 with covariates "ChIP-Atlas v1", extension = L, MAPQ 0, read length, layout. Calibrate and check it on the paired set (d1) before training. Mirror every v1 bigWig used, because DBCLS will archive v1.
- Keep the PI's targeted realignment (~200 experiments, DECISIONS row 9) for rare rungs, on route (c).

Second line of reasoning (checks the recommendation from the data, not the pipeline):
1. S28 l.113: 90% of dated ChIP-Atlas panel experiments are from 2017 or later. With a 2018-2019 cutoff, most ChIP-Atlas data falls after the cutoff, so it lands in test/dev. The exact route is needed exactly where ChIP-Atlas matters most, and the cheap route is needed only for the smaller pre-cutoff part. This agrees with (c) for test and (b) for train.
2. CANDI already treats extension, MAPQ and depth as processing knobs (T112 arms 6 and 10). A ChIP-Atlas track is the extended view with extension L and MAPQ 0. So (b) adds a covariate setting the model is designed to absorb. A test score, by contrast, has no covariate to absorb a mismatch.
3. Risk that reverses this: if (d1) shows the (b) tracks hurt the model more than they add, drop (b) and train on ENCODE/EpiATLAS only. The test route does not change.
