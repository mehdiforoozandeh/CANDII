# R7: cost of aligning ChIP-Atlas ATAC-seq and DNase-seq from FASTQ on Fir

Date: 2026-12-16 to 2026-12-17. Cluster: Fir. Slurm array job 11210414.

## Why
The conversion recipe does not fix ChIP-Atlas ATAC-seq and DNase-seq (`../conversion_check/REPORT.md`, "What stays broken"). ChIP-Atlas aligns these reads without adapter trimming, and 54.5% and 52.9% of reads mapped on the two development pairs. This note measures the cost of our own alignment.

## What was run
Three paired-end ATAC-seq experiments in scope, at the 25th, 50th and 90th percentile of bases: SRX6647336, SRX5020221, SRX7070026 (`tables/R7_timing_experiments.tsv`). Each job: 8 cores, 32,000 MB. Steps: FASTQ download from the European Nucleotide Archive with one `wget` stream per file; `fastp` 0.24.0 adapter trimming; `bowtie2` 2.5.4 (`-X 2000`, 8 threads); `samtools sort` and `index`. Script: `scripts/fastq_align_timing.sbatch`. The index is the Ensembl GRCh38 Bowtie2 index on CVMFS; it served the timing only and is not the Epi4D reference.

## Measured (`tables/R7_fir_alignment_timing.tsv`)
| experiment | FASTQ | queue wait | download | alignment and sorting | job total | reads aligned |
|---|---|---|---|---|---|---|
| SRX6647336 | 1.03 GB | 2 min | 14.5 min | 17.7 min | 33 min | 99.03% |
| SRX5020221 | 2.69 GB | 2 min | 43.3 min | 57.5 min | 1 h 42 min | 99.14% |
| SRX7070026 | 12.42 GB | 2 min | 3 h 39 min | 2 h 15 min | 5 h 58 min | 99.32% |

Rates: download 1.18, 1.04 and 0.95 MB per second; alignment and sorting 1.36, 1.35 and 1.71 million bases per second.

## Projection to the 225 kept experiments
Sizes are from the archive's file report (`tables/R7_chipatlas_atac_dnase_fastq_sizes.tsv`): 225 experiments (214 ATAC-seq, 11 DNase-seq; 143 paired-end, 82 single-end), 847 GB of FASTQ, 1,429 Gbases. Assumed rates: 1.0 MB per second download; 1.4 million bases per second alignment, plus 3% for trimming and indexing.
- Job time: median 1.72 h, 90th percentile 5.0 h, maximum 16.3 h (6.8 h download, 9.5 h alignment). No job over 24 h.
- Total: 527 job-hours = 4,219 core-hours at 8 cores. Download is 235 of the 527 job-hours.
- Wall time as one job array: the longest job, 16.3 h, plus queue wait. Queue wait of our CPU jobs on Fir over the 14 days before 2026-12-16: median 22 min, 90th percentile 75 min, maximum 135 min (400 jobs, `sacct`).

## Not measured
1. The queue wait when 225 jobs request 1,800 cores at once.
2. The download rate with 225 concurrent streams.
3. Single-end and DNase-seq experiments (all three timed experiments are paired-end ATAC-seq).
4. The step from BAM to the count track.
