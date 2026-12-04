# Epi4D Phase 0 pilot (Solar cs-venus-03)

Task t399. Plan: `cruxvault/INSTRUCTIONS/BigDataSet-Dec01/PLAN.md`, Phase 0. Spec: `SPEC.md` in the same folder.

## 0. Pass thresholds, fixed before any result was seen (2026-12-02, 09:25 UTC)

This section was written before the first gate number was computed. It was not changed afterwards.

**Gate (a), reproduction of the released signal tracks.** For each pilot experiment, our MACS2 signal p-value track and fold-change track (from our filtered, pooled tagAlign, through the chip-seq-pipeline2 v2.2.2 task scripts) are compared with the released bigwig of the same experiment. Both tracks are averaged to 25 bp bins on chr1-22, chrX and chrY. An uncovered base counts as 0.
- An assay passes when every one of its ENCODE experiments has Pearson r >= 0.99 on the p-value track and Pearson r >= 0.99 on the fold-change track.
- Reason for 0.99: the reads, the filters, the MACS2 version (2.2.4) and the commands are the same as ENCODE's. The expected residual differences are small: (1) the fragment length can differ by a few bp, because ENCODE's paired-end cross-correlation runs on read 1 trimmed to 50 bp and realigned, which a BAM cannot reproduce; (2) control subsampling uses a seed from the file size. A real convention error (no extension, a wrong control, no dedup, wrong MAPQ) moves r far below 0.99 at 25 bp. Spearman and the median absolute difference are reported beside r, but they do not decide pass or fail, because about half of the bins are tied near 0.
- EpiATLAS experiments use the same threshold. A miss there is expected to come from a pipeline difference (IHEC container v1.1.4, an already-filtered `noseq.bam`), and it is reported with its diagnosis. It does not fail the ENCODE assay.
- DNase-seq: ENCODE releases no MACS2 p-value or fold-change bigwig for DNase-seq (only the DNase pipeline's read-depth normalized signal). So gate (a) does not apply to DNase-seq. The Spearman correlation of our MACS2 p-value track with the read-depth normalized signal is reported as a diagnostic only.

**Gate (b), our extended counts against MACS2.** For the base view of every experiment, our extended count (t400 builder, `read_starts.scan(..., ext=(shift, extsize))`) must equal MACS2 2.2.4's `treat_pileup` (no `--SPMR`, no control, the same `--shift` and `--extsize`) at the bin-centre base 25 i + 12 on every bin. Pass = 0 differing bins. The rule is integer and exact, so no tolerance applies.

**Filtered read count.** Our filtered read count per replicate is compared with ENCODE's filtered BAM (its samtools flagstat quality metric). It is reported, and a difference above 1% is diagnosed. It is not a pass/fail gate.

## 1. Run record (closed out 2026-12-04)

- The pick list is in `pilot/picks.tsv` (20 experiments: 18 ENCODE, 2 EpiATLAS) and `pilot/files.tsv` (every BAM, control BAM and comparison bigwig, with md5). ENCSR506IRD (H3K9ac) was replaced by ENCSR000EXC, because its control BAM is not public (HTTP 403). With the 14 controls, the pilot has 34 units (experiments plus controls) and 56 BAMs.
- Environment: `epi4d` (python 3.7, macs2 2.2.4); `epi4d_py` (python 3.11, because the t400 builder uses python 3.8+ syntax); the chip-seq-pipeline2 v2.2.2 image (sha256 74f1e9c4...ccf04) runs every ENCODE step. Versions: `/localscratch/mfa76/epi4d_pilot/env/versions.txt`.
- Every pilot job is finished (one `sacct -j <all ids in pilot/jobids.txt> -X` from cs-star2, 2026-12-04). The final state is COMPLETED for 34 prep, 34 build, 2 pe2se jobs and the download job 489403. The first-round failures (12 prep jobs FAILED, 3 build jobs OUT_OF_MEMORY at 16G, 12 build and 2 pe2se jobs CANCELLED before they started) were resubmitted as listed in `pilot/jobids.txt`.
- Outputs are on cs-venus-03 under `/localscratch/mfa76/epi4d_pilot/` (`out/` holds 34 unit folders, `work/`, `logs/`).
- Evidence for every number below is in `pilot/closeout/`: `collect/*.tsv` is the output of `python collect.py /localscratch/mfa76/epi4d_pilot/closeout/collect` run on cs-venus-03 (srun job 497151); `samstats_base.tsv` holds every `*.samstats.qc` of our filter outputs; `filtered_counts_vs_encode.tsv` and `cost_summary.txt` are computed locally from those files.

## 2. Gate results

### Gate (b), extended counts against MACS2 treat_pileup

All 34 units pass. Every unit has 0 differing bins out of 123,530,780 bins (`collect/experiments.tsv`, columns `gate_b`, `gate_b_n_bins`, `gate_b_n_differing`).

### Gate (a), reproduction of the released signal tracks

Threshold: Pearson r >= 0.99 on both the p-value and the fold-change track (section 0). Source: `collect/gate_a.tsv` (`compare_bw.py`, run inside each build job).

| assay | experiment | r p-value | r fold change | result |
|---|---|---|---|---|
| H3K4me1 | ENCSR011CSR | 0.99990 | 0.99993 | pass |
| H3K4me2 | ENCSR834LCU | 0.99956 | 0.99918 | pass |
| H3K4me3 | ENCSR003SSR | 1.00000 | 1.00000 | pass |
| H3K4me3 | ENCSR975GZA | 1.00000 | 1.00000 | pass |
| H3K9ac | ENCSR000EXC | 1.00000 | 1.00000 | pass |
| H3K9me3 | ENCSR021FSY | 1.00000 | 1.00000 | pass |
| H3K27ac | ENCSR250EHC | 0.99999 | 0.99998 | pass |
| H3K27me3 | ENCSR687FDK | 1.00000 | 1.00000 | pass |
| H3K36me3 | ENCSR616VTK | 1.00000 | 1.00000 | pass |
| H3K79me2 | ENCSR000AOM | 1.00000 | 1.00000 | pass |
| H4K20me1 | ENCSR000AMH | 0.99232 | 0.99316 | pass |
| H2AFZ | ENCSR000AOK | 1.00000 | 1.00000 | pass |
| CTCF | ENCSR558HTE | 1.00000 | 1.00000 | pass |
| POLR2A | ENCSR000DLQ | 1.00000 | 1.00000 | pass |
| ATAC-seq | ENCSR632VDU | 1.00000 | 1.00000 | pass |
| ATAC-seq | ENCSR946MAI | 1.00000 | 1.00000 | pass |
| DNase-seq | ENCSR006XED | diagnostic only: Spearman 0.751, Pearson 0.946 against the read-depth normalized signal | | not applicable |
| DNase-seq | ENCSR175OHT | diagnostic only: Spearman 0.040, Pearson 0.852 against the read-depth normalized signal | | not applicable |
| H3K27ac (EpiATLAS) | IHECRE00000004.H3K27ac | 0.95740 | 0.94444 | miss, expected class |
| H3K4me3 (EpiATLAS) | IHECRE00001002.H3K4me3 | 0.97753 | 0.96079 | miss, expected class |

All 14 ENCODE assays with a released MACS2 track pass. In 12 of the 16 ENCODE experiments with a track pair, our tracks are identical to the released ones at 25 bp: r = 1.0 and the mean absolute difference is 0.0 on both tracks.

The 4 ENCODE experiments with r below 1 have a known cause, from section 0:
- ENCSR011CSR, ENCSR250EHC and ENCSR834LCU: our xcor fragment length differs from ENCODE's on 4 replicates (ENCFF919HIO 230 vs 235; ENCFF828QUI 215 vs 210; ENCFF142CQF 210 vs 190; ENCFF848RJZ 315 vs 310; ours from `collect/replicates.tsv`, ENCODE's from `pilot/encode_filtered_counts.tsv`). All other replicates match ENCODE's fragment length.
- ENCSR000AMH: both fragment lengths match (120, 120). Its control ENCSR000AMI has 264,535,621 filtered lines, so the control is subsampled to 200,000,000 (`ctl_subsample` in `collect/experiments.tsv`), and the subsample differs from ENCODE's. This experiment is the lowest pass (0.99232).

EpiATLAS misses: section 0 classes these as an expected pipeline difference, and they do not fail the ENCODE assay. The EpiATLAS `noseq.bam` is already filtered: our base, mapq0 and nodedup arms keep nearly the same lines (IHECRE00000004.H3K27ac: 19,695,990 base, 19,695,990 mapq0, 19,698,166 nodedup; `collect/experiments.tsv`). The scale differs as well (ratio of means of the p-value track: 1.205 for IHECRE00000004.H3K27ac, 0.656 for IHECRE00001002.H3K4me3; `collect/gate_a.tsv`). The exact cause inside the IHEC container v1.1.4 was not isolated.

### Second method for gate (a)

`verify_gate.py` recomputes r from per-base values for all 38 track pairs. It runs as Solar job 497150 (cs-venus-03); its output is `pilot/closeout/verify_gate.sorted.tsv` (copied from `/localscratch/mfa76/epi4d_pilot/closeout/`). Result: the second method reproduces all 38 values of the first method to 5 decimals, so every pass and miss above stands. The chr1-only r agrees with the genome-wide r within 0.006 on every ChIP-seq and ATAC-seq pair (largest gap: IHECRE00000004.H3K27ac fold change, 0.9444 genome-wide, 0.9501 on chr1).

Later finding (2026-12-04, build task): the EpiATLAS noseq BAMs store every read as CIGAR `1M`, so the pilot's EpiATLAS tagAligns hold 1 bp reads with minus-strand 5' ends at the left end of the read. This is a defect on our side and a likely cause of the 2 EpiATLAS misses. The build repairs it (Epi4D decision A43) and reruns the EpiATLAS gate.

## 3. Filtered read count against ENCODE (PLAN.md section 2 step 4)

Our count is the `total` line of the `samstats.qc` that `encode_task_filter.py` writes for the base arm (`closeout/samstats_base.tsv`). ENCODE's count is the flagstat `total` of the released filtered BAM (`pilot/encode_filtered_counts.tsv`). The pipeline version is the `analysis` column of `pilot/files.tsv`. Per-replicate rows: `closeout/filtered_counts_vs_encode.tsv`.

| ENCODE pipeline version | replicates | exact matches | max abs difference |
|---|---|---|---|
| ENCODE4 v1.4.0 | 1 | 1 | 0 |
| ENCODE4 v1.5.1 | 28 | 28 | 0 |
| ENCODE4 v1.6.0 | 2 | 2 | 0 |
| ENCODE4 v1.6.1 | 10 | 10 | 0 |
| ENCODE4 v1.8.0 (ATAC) | 2 | 2 | 0 |
| ENCODE4 v1.8.1 | 6 | 6 | 0 |
| ENCODE4 v1.9.1 (ATAC) | 1 | 1 | 0 |
| ENCODE4 v3.0.0-alpha.2 (DNase) | 2 | 0 | 9,604,084 |

All 50 ChIP-seq and ATAC-seq replicates match exactly, over 7 pipeline versions. Under step 4, these versions use the released filtered BAM as the base.

The 2 DNase-seq replicates do not match: ENCFF788WSX 10,423,282 ours vs 11,575,032 ENCODE; ENCFF673XKZ 6,467,002 ours vs 16,071,086 ENCODE. ENCODE's count is larger than our mapq0 arm (7,033,156 for ENCFF673XKZ), and it is 81% of the unfiltered BAM (19,741,110). So the DNase pipeline's "filtered" BAM probably keeps reads that it only flags. Under step 4, DNase-seq (v3.0.0-alpha.2) falls back to our filter on the unfiltered BAM.

## 4. Cost

Convention: 1 job-h = 1 wall hour of a 4-CPU job, as in PLAN.md section 1 (job-h x 4 = CPU-h). The `job_hours` column of `collect/jobs.tsv` is CPU-h (ElapsedRaw x AllocCPUS / 3600), so every job figure below is that column / 4. Step figures are the `wall_s` column of `collect/steps.tsv` / 3600; the pe2se steps ran on 8 CPUs and count x 2. All arithmetic: `closeout/cost_summary.txt`.

### Totals

- All 89 pilot jobs (3 environment jobs, the download, 46 prep, 37 build, 2 pe2se): 280.65 job-h (1,122.6 CPU-h).
- Split: gate-only steps 132.32; production steps 103.62; pe2se probe 6.41; time outside logged steps in completed jobs 1.07 (it includes the download job, 0.46); failed or out-of-memory jobs 37.23. Check: 132.32 + 103.62 + 6.41 + 1.07 + 37.23 = 280.65.
- Gate-only steps: MACS2 treat_pileup for gate (b) 106.16 (32 logged calls), MACS2 signal tracks for gate (a) 21.90 (ChIP) + 0.82 (ATAC and DNase), `compare_bw.py` 2.61, the gate (b) check 0.83. The largest single gate (b) MACS2 call took 16.20 h (IHECRE00001002.H3K4me3).
- Failures: 37.23 job-h = 13.3% of the total. 24.48 job-h are 3 builds that ran out of memory at 16G, and 12.59 job-h are 12 first-round prep failures.

### Unit costs

- Filter + Picard pass, filter step only: base 18.23 h over 46 logged BAMs = 0.396 h per BAM (the other 10 BAMs were filtered inside failed first-round jobs); nodedup 27.40 h over 56 BAMs = 0.489; mapq0 33.57 h over 56 BAMs = 0.599. Scaled to 56 BAMs: 0.396 x 56 + 27.40 + 33.57 = 83.17 job-h for 3 passes. Per pass per unit: 83.17 / (3 x 34) = 0.815 job-h. Per arm: base 0.653, nodedup 0.806, mapq0 0.987. With bam2ta added, a pass is 0.78 to 1.11 job-h.
- Other production per unit: 103.62 - (18.23 + 27.40 + 33.57) = 24.42 job-h; 24.42 / 34 = 0.718. With the download (0.46 / 34 = 0.014): 0.73 job-h.
- pe2se filter pass (no realignment, as DESIGN.md defines pe2se): `filter_se` took 1,965.6 s + 1,055.7 s on 8 CPUs, i.e. 3,021.3 x 2 / 3600 = 1.68 job-h for 2 replicates = 0.84 job-h per replicate. The pilot probe also realigned with bwa aln (4.33 job-h for 2 replicates), which the production view does not do.
- Gates per unit: 132.32 / 34 = 3.89 job-h.

### Against the hand tally and PLAN.md section 1

| quantity | hand tally / PLAN.md | measured |
|---|---|---|
| total pilot job-h | 164 | 280.65 (243.42 in completed jobs) |
| gate job-h | 64 | 132.32 |
| 3 filter passes | 77 | 79.20 logged; 83.17 scaled to 56 BAMs |
| one filter pass per unit | 0.75 | 0.815 |
| other production per measurement | 0.7 | 0.73 |
| production per measurement | 1.5 | 1.6 |

Revised production per measurement, with PLAN.md's fractions: 0.73 + 0.40 x 0.815 (EpiATLAS filter) + 0.37 x 0.84 (pe2se) + 0.10 x 0.806 (accessibility nodedup) + 0.10 x (0.806 + 0.987) (the 10% sample) = 0.73 + 0.326 + 0.311 + 0.081 + 0.179 = 1.63 job-h. For 5,420 measurements: 5,420 x 1.63 = about 8,830 job-h (about 35,300 CPU-h), against PLAN.md's 8,100. Reproduction gates: 110 x 3.89 = about 430 job-h, inside PLAN.md's bound of 2,000. The pilot lost 13% to failures; most of it is avoidable with the memory below.

With the fractions of the capped set instead (recount of 2026-12-04, `recount/recount.log`: EpiATLAS 0.281, paired-end 0.323, accessibility 0.103): 0.73 + 0.281 x 0.815 + 0.323 x 0.84 + 0.103 x 0.806 + 0.10 x 1.793 = 0.73 + 0.229 + 0.271 + 0.083 + 0.179 = 1.49 job-h, i.e. 5,420 x 1.49 = about 8,080 job-h. ENCODE DNase-seq falls back to our filter (section 3), which adds at most 0.103 x 0.653 = 0.067 job-h per measurement (bound: all accessibility measurements), i.e. at most 1.56 job-h and about 8,450 job-h. PLAN.md's 1.5 job-h holds.

### Peak memory

- `scan` (counts per view, production): 3.91 GB peak ru_maxrss (`rss_kb` in `collect/steps.tsv`).
- prep (filter, Picard with a 10G heap, bam2ta, xcor): all 34 completed at 16G. sacct MaxRSS reads 16.0 GB, equal to the request; this is the cgroup figure and probably includes page cache, so the true peak is at most 16 GB.
- build (gate MACS2 calls and scan): 3 jobs ran out of memory at 16G (ENCSR000AMI, ENCSR055XHN, ENCSR000AMH). At 64G they completed with MaxRSS 55.67 GB (ENCSR000AMI, 264.5 M control lines), 54.21 GB (ENCSR000AMH, signal against a 200 M-line control subsample) and 33.31 GB (ENCSR055XHN). The memory goes to the gate MACS2 calls on deep units, not to production steps.
- pe2se (8 CPUs, 32G): 32.0 GB (equal to the request) and 23.74 GB.
- download (8G): 8.01 GB, equal to the request.

## 5. Transfer

### Download throughput (node to ENCODE, curl, wall time includes the md5 check)

1 stream 49.8 MB/s (1.82 GB in 36.5 s); 4 streams 80.1 MB/s (3.94 GB in 49.2 s); 8 streams 84.6 MB/s (15.6 GB in 184.6 s).

### Transfer rate Solar to Nibi: pending

Feasibility (tested 2026-12-04 from srun jobs 497149 and 497156 on cs-venus-03):
- TCP port 22 of nibi.alliancecan.ca and robot.nibi.alliancecan.ca is reachable from cs-venus-03.
- `ssh -o BatchMode=yes mforooz@nibi.alliancecan.ca true` fails. Nibi answers "Multifactor authentication is now mandatory" and "Permission denied (publickey,keyboard-interactive,hostbased)".
- Solar has no `~/.ssh` directory (no key, no config) and no Globus command-line tool.
- So no non-interactive path from Solar to Nibi exists now. One of two setups is needed: (1) a Globus Connect Personal endpoint on Solar, with a one-time browser login by the user, transferring to Nibi's Globus collection; or (2) an Alliance automation key, registered in CCDB and restricted to the robot node robot.nibi.alliancecan.ca, which needs an Alliance support request.
