---
title: Epi4D build plan
kind: build plan
created: 2026-12-20
status: draft for PI review; no build step has started (ruling 23)
vision: "[[VISION]]"
decisions: "[[DECISIONS]]"
---

# Epi4D build plan

This file is the plan to build the dataset that `VISION.md` fixes. It is stage 2 of ruling 23. No step of it has started. Rulings 31 to 34 and agent rows ap to ax of `DECISIONS.md` were made for this plan.

Each number is marked [m] measured, [d] derived from measured numbers with the arithmetic shown, or [u] not measured. The pilot (step P) measures every [u] number before full scale.

## 1. Summary

| item | value |
|---|---|
| clusters | Nibi does every step that downloads. Fir converts, scores and holds the corpus. Solar has no part (ruling 31) |
| wall time, plan approval to verified corpus | 4.6 weeks if nothing goes wrong; **8.3 weeks realistic, i.e. a verified corpus on 2027-02-17**; 11.3 weeks if a pilot stop rule fires (section 7a) |
| core-hours, Nibi | about 34,100 to 57,800 [d] |
| core-hours, Fir | about 2,500 to 3,000 for the conversion, plus the QC score and the store build [u] |
| peak storage, Nibi /scratch | about 9.5 TB of build data on top of the 5.8 TB in use, i.e. 15.3 TB of the 20 TB limit [d] |
| peak storage, Fir /scratch | about 8.7 TB of 11.4 TiB free [d] |
| corpus home | Fir `/project/def-maxwl/mforooz/CANDI_STORE/epi4d`, beside the existing store; it needs file slots that Fir /project does not have now (section 5, blocker 1) |
| bigWig mirror | 12,255 files, 3.90 TB ± 0.28 TB [m, 400 random files, section 3]; archived on Fir /nearline |

## 2. Where each part is built (ruling 31)

| part | cluster | reason |
|---|---|---|
| every download (bigWig mirror, ENA streams for the fragment length, FASTQ, ENCODE and EpiATLAS BAMs) | Nibi compute nodes | Nibi compute nodes download at 40 to 50 MB/s per task, and 240 MB/s over 24 tasks [m, Max's notes, 2026-10-24]. Fir compute nodes reached 0.11 MB/s [m, Max's notes, 2026-11-09], and ENA connections dropped in our Fir jobs 11303751, 11309064 and 11314357 (`conversion_check/HELDOUT_CAONLY.md`) |
| fragment length, FASTQ alignments, ENCODE and EpiATLAS counting, 2 x 2 experiment | Nibi | each step reads data that it downloads in the same job; moving the inputs to Fir first would double the transfer |
| conversion of the ChIP-Atlas bigWig files, QC score, anchor scoring, corpus store | Fir | the inputs are the mirror (copied once), the near-repeat masks and the classifier are on Fir /scratch, the CPU queue wait is shorter (median 10.8 min, against 30.3 min on Nibi, [m] `sacct`, 2026-12-06 to 2026-12-20, N = 6,147 and 1,126), and the corpus store and training live on Fir |
| archive of the mirror | Fir /nearline | 279 TiB free [m]; the v1 files will be archived by ChIP-Atlas (R1, section 2) |
| Solar | none | Solar cannot send data to Fir or Nibi without 2FA, so a share built there could not be merged without the PI |

**Transfer.** Globus moves the mirror and the finished count tracks from Nibi `/scratch` to Fir `/scratch`. The Globus rate between the two clusters was not measured [u]; step P measures it on the pilot files.

## 3. Verified inputs to this plan

Every rate below was read from its primary source, not from the summary table of `VISION.md` section 14. The differences are listed after the table.

| rate | value | source |
|---|---|---|
| bigWig size | 400 random in-scope files (seed 20261220): mean 318.3 MB, median 255.8 MB, 0.19 MB to 1,263 MB [m]. 12,255 x 318.3 MB = 3.90 TB; 95% interval ± 0.28 TB (2 standard errors of the mean, x 12,255). The 10,935 kept ChIP-seq and control tracks: 371 of the sample, mean 318.4 MB, so 10,935 x 318.4 MB = 3.48 TB [d] | `evidence/tables/bigwig_head_sample_2026-12-20.tsv`, `evidence/scripts/bigwig_head_sample.py` (HTTP HEAD only) |
| pipeline of the served files | 380 of 400 files last modified in 2024, 20 in September 2026. Two logs read: the 2026 file (SRX14330419) was made by Bowtie2 and MACS2 on 2026-09-11, i.e. the v1 pipeline [m] | the same table; `https://chip-atlas.dbcls.jp/data/hg38/log/<SRX>.log.txt` |
| recipe per bigWig | 276 to 325 s on one core for the 6 ChIP-seq files, 9.49 to 9.57 GB peak memory [m, without the near-repeat mask and the mate-aware step] | `conversion_check/results/recipe_cost.tsv` |
| fragment length, route B | 478 to 1,089 s on 16 CPUs, median 729 s [m, 6 experiments]. This time includes two cross-correlations (2 M and 5 M prefixes); production runs one | `conversion_check/FRESH.md` lines 107 to 110 |
| ENA stream | 1 to 10 MB/s per stream, up to 18 streams at once, 97 to 450 MB of read 1 per experiment [m, 49 experiments, Fir] | `conversion_check/FRAGLEN.md` lines 250, 251, 276 |
| stream failures | 7 of 11 in the third round [m]. The 11 are 5 fresh pairs (1 failed), 3 controls (3 failed, ENA error page) and 3 variable-length experiments (3 stopped early). For plain ChIP-seq the rate was 1 of 5 | `conversion_check/MATEFIX.md` lines 158 to 250 |
| ChIP-seq alignment from FASTQ (anchor set) | 13 min 19 s to 39 min 56 s on 16 CPUs, 25.1 to 47.8 GB peak memory, FASTQ 1.3 to 4.9 GB [m, 4 experiments, Fir]. FASTQ was fetched on the login node | `conversion_check/HELDOUT_CAONLY.md` lines 63 to 72 |
| ATAC-seq alignment from FASTQ | 33 min, 1 h 42 min, 5 h 58 min on 8 cores, download included at 0.95 to 1.18 MB/s [m, 3 paired-end experiments, Fir compute nodes] | `evidence/R7_fastq_alignment_timing.md` |
| ENCODE and EpiATLAS counting | 1.04 job-hours per measurement under ruling 10, i.e. 4.16 core-hours [d from m: 1.49 job-hours measured on the Solar pilot of 2026-12-04, minus 0.179 and 0.271 for the views that ruling 10 does not build] | `evidence/R4_costs.md` section 2; `results/t399/pilot/closeout/cost_summary.txt` on branch `data-acquisition/t405-epi4d-build` |
| ENCODE download | Nibi: 149 to 189 MB/s with 8 streams per file; EpiATLAS (IHEC) 52 MB/s [m, 3 files, 25 s each] | `results/t405/setup/download_rate_nibi.tsv` on the t405 branch |
| store size per track | 90 MB per track for counts and peaks [m: 272.68 GB / 3,026 tracks of the merged corpus]; 79 MB for EIC (34.29 GB / 436) | `STORE.md`, "Using the store" and the pval section |
| queue wait | Fir median 10.8 min (p90 6.0 h, N = 6,147); Nibi median 30.3 min (p90 10.2 h, N = 1,126) [m, `sacct`, 2026-12-06 to 2026-12-20] | cluster survey of 2026-12-20 |

**Differences from `VISION.md`.** (1) The mirror is 3.90 TB, not 5.2 TB. The 34 files behind 5.2 TB were deeper than the population (median 39.3 M reads, against 31.3 M for the 10,941 kept tracks). (2) The recipe range 241 to 325 s includes the ATAC-seq and DNase-seq files; the ChIP-seq range is 276 to 325 s. (3) The check jobs of the second and third rounds used 30 CPUs and 120 GB, not 40 CPUs. (4) The 7 of 11 stream failures are mostly controls and variable-length experiments. In this plan a control takes the fragment length of its ChIP experiment and streams nothing (ruling 30), and the 6 tracks of strongly variable read length are dropped (agent row al). `VISION.md` is not changed (the PI's rule); this section records the differences.

**What is reusable** from branch `data-acquisition/t405-epi4d-build` (draft PR 81, head `f658a0e3`; no wave or canary ran). Kept as is: `tools/epi4d/ids.py`, `config.py`, `download.py` (md5 checks and resume), `verify.py`, `collect.py` (cost tables from `sacct`), `compare_bw.py`, `build.py`, and `slurm/epi4d/` (job, submit, environment). Adapted: `registry.py` (the view list of ruling 10), `catalogue.py`, `scope.py` (the cap inside each band with the pick rule of ruling 14), `inputs.py` (ChIP-Atlas and ENA added), `reads.py` (no-duplicate-removal, MAPQ 0 and crop paths removed), `store.py` (the ChIP-Atlas writer added), `gates.py`, and `configs/epi4d/nibi.json`; a `fir.json` is new. Not reused: `groups.py`, `split.py` and `emulate.py` (the split by similarity group and the crop views are superseded), and `configs/epi4d_v1/*.tsv` (the old scope). About 4,500 lines of tests come with the kept files.

**Not reusable without new code.** A production converter does not exist. The command line of `recipe.py` applies neither the near-repeat mask nor the mate-aware step; `build_pair.py` applies both but needs an ENCODE BAM, because it builds the check (MATEFIX section 9). Step D1 writes the converter.

## 4. Steps and dependencies

The step names are used in sections 6 to 9. A step starts only when each step in its "after" column is done.

| step | what | cluster | after | requirement of VISION section 14 |
|---|---|---|---|---|
| **D1** | Write the production converter: one bigWig, d, the mask and the layout in, one count track out. It runs the six steps of METHODS section 3 (revision of 2026-12-19) by calling the functions of `recipe.py` as `build_pair.py` calls them. Gate: on the 15 spent pairs of the MATEFIX regression, its tracks are bit-identical to the track 3 arrays of `build_pair.py` | laptop, then Fir | plan approved | (a), (c) |
| **D2** | Write the fragment-length pipeline: route B with the retry rule of section 8, route C, and the log of the route per track (`d_route`, `d_reason`, `attempts`). Gate: it reproduces the d tables of the three fresh batches | laptop, then Nibi | plan approved | (b) |
| **D3** | Write the QC scorer of section 8 and freeze its reference distribution on the exact reference tracks of the check (`/scratch/mforooz/epi4d_srcdet` and `epi4d_matefix` on Fir) | Fir | plan approved | (a) |
| **D4** | Adapt the t405 code (listed in section 3): inputs for the three sources, counting of ENCODE and EpiATLAS, the ChIP-Atlas writer of the store. Gate: `pytest tests/ -q` green | laptop | plan approved | none |
| **D5** | Rescue the artifacts that production needs from Fir /scratch, which purges after 60 days (earliest about 2027-02-14): the near-repeat masks (`epi4d_caonly/mapq/masks_final/`), the classifier and its reference scores, and the Python environment recipe. Copy them to Nibi `/project` and to Fir /nearline. Delete nothing | Fir, Nibi | plan approved | none |
| **D6** | Resolve every input without downloading it: ENCODE and IHEC file URLs, bytes and md5; ENA run lists for the 9,654 ChIP experiments that stream, the 225 FASTQ-route measurements and the anchor pool; HTTP HEAD of the 12,255 bigWig files. Output: exact download bytes per source (replaces the derived figures of section 6) | Nibi login node | D4 | none |
| **C1** | Catalogue: join the dates, harmonize the cell-state names over the three sources, apply the redundancy rule, drop the 6 tracks of agent row al and any track found to be Mint-ChIP-seq, redraw the split by date with the cap inside each band, and run both leak joins (Borzoi family; AlphaGenome stays an open gap). Output: the frozen build list and the new size table. **Checkpoint CP2** | laptop | D6 | none |
| **M** | Mirror the 12,255 in-scope bigWig files (agent row ap: it starts with the pilot, because ChIP-Atlas will archive the v1 files). Check each file against its HEAD size, then copy to Fir by Globus and archive on Fir /nearline in tar bundles of about 40 GB | Nibi, then Fir | D6 | none (VISION section 14, first bullet) |
| **P** | The pilot of section 9 | both | D1, D2, D3, D4, D5, D6 | (c), (d), and a trial of (a), (b), (e), (g) |
| **CP3** | PI gate on the pilot report | PI | P | |
| **F2** | Fragment length for the 9,654 ChIP experiments of the build list | Nibi | CP3, C1 | (b) |
| **F3** | Convert the 10,935 ChIP-Atlas ChIP-seq and control tracks (each control takes the d of its ChIP experiment) | Fir | F2 (per batch), M | none |
| **F4** | QC score per converted track; watch the fail fraction (section 8) | Fir | F3 (per batch) | (a) |
| **G** | Align the 225 ChIP-Atlas ATAC-seq and DNase-seq measurements from FASTQ, and count them | Nibi | CP3 | (g) |
| **E** | Count the ENCODE and EpiATLAS measurements of the build list from their BAMs, with the views of ruling 10; delete each BAM after its track passes verification | Nibi | CP3, C1 | none |
| **A** | Draw the 300 anchor experiments (ruling 26) before any model is scored, align them from FASTQ with the ENCODE read filters, convert their bigWig files by F3, and score each pair by the frozen pass rule | Nibi (align), Fir (score) | CP3, C1, F3 for the anchors | (e) |
| **X** | The 2 x 2 run-type experiment under its frozen pass rule (ruling 27); the paired-end to single-end view is built for DNase-seq and ATAC-seq only on a "run type" verdict | Nibi | CP3 | (f) |
| **T** | Globus: count tracks from Nibi to Fir | Nibi, Fir | E, G, A | none |
| **S** | Build the corpus store (`build-biosample` per unit, then `build-manifest`, then `verify`), with the metadata of ruling 32 (lab, release date, a strength value per measurement and chromosome). **Checkpoint CP7** | Fir | F4, T, X | (e): the three-way report reads the anchor pairs and the source columns that S writes |

**Order in short.** D1 to D6 run in parallel. C1 and M follow D6. The pilot needs D1 to D6. After the PI gate (CP3), the streams F2 and the downloads E, G, A and X run at once on Nibi, while F3 and F4 convert and score on Fir behind F2. S closes the build.

## 5. Storage and file-count budgets

### Nibi /scratch (limit 20 TB per the PI, 5.8 TB in use on 2026-12-20; 224K of 1,000K files in use)

| item | peak size | basis | files |
|---|---|---|---|
| bigWig mirror | 3.90 TB | section 3 [m] | 12,255; kept until the Fir copy and the nearline archive are verified, then released only with the PI's yes |
| ENCODE and EpiATLAS BAMs in flight | 3 TB at most | rolling waves, each BAM deleted after its track verifies (agent row as) | about 1,500 at most |
| ATAC-seq and DNase-seq FASTQ in flight | 0.5 TB | 40 jobs x 12.4 GB, the largest FASTQ [m, R7] | transient |
| anchor FASTQ in flight | 0.2 TB | 40 jobs x 4.9 GB [m, CAONLY] | transient |
| count tracks of E, G and A | 1.9 TB | (5,972 + 225 + 300) measurements x 0.3 GB [u; 0.3 GB is a bound of 3 arrays of 90 MB plus the two pseudoreplicate halves; the pilot measures it] | 10 per measurement at most, i.e. 65K |
| **peak** | **9.5 TB, so 15.3 TB with the 5.8 TB in use** [d] | 3.90 + 3 + 0.5 + 0.2 + 1.9 | under 100K |

Stop rule: no new download starts while Nibi /scratch is above 18 TB.

### Fir /scratch (11.4 TiB and 296K files free on 2026-12-20; purge after 60 days)

| item | size | files |
|---|---|---|
| working copy of the mirror (kept tracks) | 3.48 TB [d, section 3] | 10,935 |
| converted tracks | 3.3 TB [u: 10,935 x 0.3 GB] | about 22K (track and QC record) |
| count tracks copied from Nibi | 1.9 TB [u] | 65K |
| **total** | **8.7 TB** [d] | under 100K |

The build must finish, or its outputs must move to /project or /nearline, within 60 days of each file's last access. Stop rule: no new step writes to Fir /scratch while it has less than 1.5 TB free.

### Fir /project and /nearline

- **The corpus** (agent row au) is built under `/project/def-maxwl/mforooz/CANDI_STORE/epi4d`. Size: about 17,138 tracks x 90 MB = 1.5 TB for counts and peaks [d], plus 33% for a p-value layer if built (`STORE.md`). Files: about 3 per unit, i.e. 2,342 x 3 = 7,000 [d]. **Fir /project holds 4,983K of its 5,000K file slots (99.7%) and 24 of 28 TiB [m].** The corpus fits the space and only just fits the file slots. This is blocker 1 for the PI.
- **The mirror archive** goes to Fir /nearline (80 KiB used of 279 TiB; 20 of 5,000 files): 3.90 TB in about 100 tar bundles of 40 GB, so the file limit of /nearline is met.

## 6. Time and core-hour estimates

Each row shows its arithmetic. A job-hour is one wall hour of a 4-CPU job.

| step | cluster | core-hours | wall time | arithmetic |
|---|---|---|---|---|
| M, mirror | Nibi | under 100 | 22 h at 50 MB/s; 4.5 days at 10 MB/s [u: the ChIP-Atlas rate] | 3.90e12 B / 50e6 B/s = 78,000 s = 21.7 h |
| F2, fragment length | Nibi | 5,700 to 25,500 | 3.7 days at 18 streams | FRAGLEN's 6,500 to 29,000 core-hours for 11,000 experiments, x 9,654 / 11,000 = 0.8776. Wall: 9,654 x 10 min / 18 streams = 89.4 h. Streamed: 2.3 TB x 0.8776 = 2.0 TB, not stored |
| F3, conversion | Fir | 840 to 990 CPU; 2,520 to 2,960 charged | 3.3 h at 300 concurrent jobs | 10,935 x 276 to 325 s = 838 to 987 core-hours. A job of 9.6 GB is charged as 3 cores at 4,000 MB per core, so x 3. Wall: 10,935 x 325 s / 300 = 3.3 h. The mask and the mate-aware step are [u] |
| F4, QC score | Fir | [u] | [u] | the pilot measures it |
| G, ATAC-seq and DNase-seq | Nibi | 2,340 to 4,220 | 16.3 h, the longest job, plus the queue | Upper: 527 job-hours x 8 cores = 4,216 (R7, with the Fir download at 1 MB/s). Lower: (527 - 235 download job-hours) x 8 = 2,336, with the Nibi download (847 GB / 40 MB/s = 5.9 h in all). Single-end and DNase-seq runs are [u] |
| E, ENCODE and EpiATLAS | Nibi | 24,840 | about 2 days | 5,972 x 1.04 job-hours = 6,211 job-hours x 4 = 24,843. Wall: 6,211 / 250 concurrent jobs = 24.8 h. Download: about 15.6 TB [d: 11.54 TB of filtered BAMs for 5,421 measurements x 5,972 / 5,421 = 12.7 TB, plus 2.9 TB of unfiltered DNase-seq BAMs = 478 x 17.156 TB / 2,827 files] at 240 MB/s = 18.1 h, overlapped. D6 replaces this with exact bytes |
| A, anchor set | Nibi, Fir | 1,080 to 3,180, plus the step from BAM to count track [u] | about 1 day | 300 x 3.6 to 10.6 core-hours. FASTQ: 300 x 1.3 to 4.9 GB = 0.39 to 1.47 TB, transient |
| X, 2 x 2 experiment | Nibi | [u: core-hours of the ENCODE pipeline were never measured] | 13.4 to 30.6 h of leader wall time per run | 3 FASTQ runs x 13.4 h = 40 h of leader wall time (median), in parallel, plus 1.7 job-hours (VISION section 9) |
| T and S | Nibi, Fir | small [u] | about 2 days | the genome layer of the store exists; `build-biosample` per unit was not timed for a corpus of this size |
| **Nibi total** | | **about 34,100 to 57,800** [d] | | 100 + 5,700 + 2,340 + 24,840 + 1,080 = 34,060; 100 + 25,500 + 4,220 + 24,840 + 3,180 = 57,840 |
| **Fir total** | | **about 2,500 to 3,000, plus F4 and S** [d, u] | | |

For scale: the whole group used 79,307 core-hours on Fir from 2025-10 to 2026-10 (Max's `drac_rrg_2027/usage/fir.txt`). The build is about half of a year of group use, spread over two clusters.

## 7. Schedule and checkpoints

| week | work | checkpoint, with its QC check and stop rule |
|---|---|---|
| 1 | D1 to D6 | **CP1, code ready.** D1 is bit-identical to `build_pair.py` on the 15 spent pairs; D2 reproduces the d tables of the three fresh batches; `pytest` green. Stop rule: any mismatch is fixed before P; the recipe is not changed |
| 1 to 2 | C1 | **CP2, split redrawn.** The new size table is set beside the table of VISION section 5. Stop rule: if a split total moves by more than 5%, or an assay changes its "testable" status, the PI sees it before P |
| 2 | M starts; P | **CP-M, mirror complete.** 12,255 files, each equal to its HEAD size; Globus checksum on the Fir copy; the archive bundles listed. Stop rule (agent row aw): if ChIP-Atlas serves a file made by the v2 pipeline (bwa-mem2 or MACS3 in its log), that file is not converted and is listed; if more than 1% of the files are v2, stop and ask |
| 2 to 3 | P, then **CP3, PI gate** | the pilot report (section 9). Stop rules in section 9 |
| 3 to 4 | F2, F3, F4, G, E, A, X | **CP4, each batch of about 1,000 tracks.** Job failures, the fail fraction of the QC score, the stream failures and the storage against the stop rules of sections 5 and 8. **CP5, anchors scored.** **CP6, 2 x 2 verdict** |
| 4 | T, S | **CP7, corpus verified.** `python -m candi.store verify` exits 0; every track of the build list is present or listed as missing with a reason; the manifest has the pipeline covariate, the d route, the QC score, the lab, the release date and the strength value per track |

## 7a. Calendar

The table assumes approval on Monday 2026-12-21. The best case adds the work of section 7 end to end with no wait. The realistic case adds the waits that this project has met before.

| phase | steps | best case | realistic | slow case |
|---|---|---|---|---|
| code and catalogue | D1 to D6, C1, CP1, CP2 | 2026-12-21 to 2027-01-01 | 2026-12-21 to 2027-01-08 | 2026-12-21 to 2027-01-15 |
| mirror | M | 2027-01-04 to 2027-01-06 | 2027-01-11 to 2027-01-15 | 2027-01-18 to 2027-01-29 |
| pilot | P | 2027-01-04 to 2027-01-08 | 2027-01-11 to 2027-01-19 | 2027-01-18 to 2027-02-05 |
| PI gate | CP3 | 2027-01-11 | 2027-01-20 to 2027-01-22 | 2027-02-08 to 2027-02-10 |
| full scale | F2 to F4, G, E, A, X, CP4 to CP6 | 2027-01-12 to 2027-01-20 | 2027-01-25 to 2027-02-10 | 2027-02-11 to 2027-03-03 |
| transfer and store | T, S, CP7 | 2027-01-21 to 2027-01-22 | 2027-02-11 to 2027-02-17 | 2027-03-04 to 2027-03-10 |
| **verified corpus** | | **2027-01-22, 4.6 weeks** | **2027-02-17, 8.3 weeks** | **2027-03-10, 11.3 weeks** |

**Why the realistic case is longer.** (1) The holiday closure, 2026-12-24 to 2027-01-01 (assumed), halves the work on code and the speed of the PI's answers. (2) The p90 queue wait on Nibi is 10.2 h [m], so each step of the pilot can wait about a day. (3) Each round of the conversion check needed one or two reruns of failed jobs; the realistic case allows one rerun of the pilot's failed jobs. (4) Subagents stopped twice at the 5-hour usage limit while their cluster jobs ran (the handoff of 2026-12-19). (5) The realistic case allows one pause at CP4 of about 2 days for the PI. The fragment-length streams (3.7 days at 18 streams) set the length of the full-scale phase.

**The slow case** is one pilot stop rule (section 9) that fires, one round of fixes, and a second pilot of the failed stratum. It adds about 3 weeks.

**Purge dates.** The research outputs on Fir /scratch can purge from about 2027-02-14; step D5 rescues what production needs in the first week. Build outputs written to Fir /scratch in late January can purge from late March, so step S must finish by then in every case.

## 8. Quality control and stop rules

**Requirement (a): the QC score of each converted track (ruling 33).** Two numbers are computed for every track of F3, and the thresholds are frozen before P.
1. The source-detection score: the median probability "converted", over the 25 kb windows of the track, from the classifier of the MATEFIX rerun (logistic regression, normalized features, trained on the 22 main pairs). A track fails when its score is above the 95th percentile of the same score on the exact reference tracks of those pairs.
2. The background ratio: the variance over mean of the background bins, divided by the median of the same value over the ENCODE tracks of the same assay. A track fails outside 0.8 to 1.4, the band of the frozen pass rule.

A track that fails is kept, with both scores in the manifest; the PI decides later whether such tracks enter training and testing (ruling 33). The build watches the fail fraction. The pilot fixes the expected fraction p0. At full scale, a batch of about 1,000 tracks is unusual when its fail fraction is above max(10%, 2 x p0), or when one assay, layout or read-length class fails above 25% (agent row at). Then the build pauses, and the PI gets the counts and examples before more tracks are converted.

**Requirement (b): retry rule for streams (agent row aq).** A stream that fails, or gives fewer than 2,000,000 reads, is retried up to 2 more times, at least 1 hour apart, at most 18 streams at once. The second retry takes the next-largest run of the experiment when the experiment has one. After 3 failed attempts, route C gives d. Each track records `d_route` (B or C), `d_reason` (for example "stream stopped at 1.9 M reads"), `attempts`, and the run used. Stop rule: if more than 25% of a batch ends on route C for a stream failure, the build pauses and the cause is examined before more streams run.

**Requirement (d): the control rule (ruling 34, frozen).** A control pair passes when its background ratio against the ENCODE copy is within 0.8 to 1.4, and its genome-wide Pearson correlation at 25 bp, outside bins of low mappability, is at least 0.9 times the half-against-half correlation of the ENCODE copy. If fewer than 8 of 10 pairs pass, the build stops before full scale and the controls go back to the PI.

**Verification of every track.** (1) A downloaded file matches its md5 or its HEAD size. (2) A converted track decodes 0.98 to 1.02 reads per read of N (METHODS section 3, step 3: "should be near 1"; agent row av). (3) A counted ENCODE or EpiATLAS track matches the MACS2 pileup of its BAM on a pilot sample (gate (b) of the t405 code: 0 of 123,530,780 bins differed on its pilot). (4) The store passes `verify`.

**Global stop rules.** The build pauses and the PI is told when: (1) the core-hours of a step pass 1.5 times its upper estimate in section 6; (2) more than 10% of the jobs of a batch fail for a cause other than a known one (out of memory, then requeued at twice the memory); (3) a storage stop rule of section 5 fires; (4) ChIP-Atlas begins to serve v2 files for in-scope experiments.

## 9. The pilot (requirements (c) and (d))

**Tracks.** About 100 ChIP-Atlas tracks from the kept list of R6, drawn with a fixed seed before any is opened, spread over assay, layout and read length (agent row ar).

| stratum | tracks |
|---|---|
| each of the 11 testable ChIP-seq assays, single-end | 4 each, 44 |
| the same, paired-end | 3 each, 33 |
| H2AFZ and H4K20me1 | 2 each, 4 |
| input controls of the kept list, both layouts | 9 |
| read length 36 bp or less, and 100 bp or more, inside the rows above | at least 10 each |
| **total** | **about 90 kept tracks**, plus the 10 control pairs below |

**Control pairs (d).** About 10 ChIP-Atlas input controls of K562, HepG2 and other cell lines that have an ENCODE copy (they are in the calibration set, so they are not build tracks), both layouts, scored by the frozen control rule.

**Also in the pilot** (to measure the rates of section 6): 5 ENCODE and 5 EpiATLAS measurements through E; 5 ATAC-seq and DNase-seq measurements through G, including 2 single-end and 2 DNase-seq; 5 anchor experiments through A; the first 500 files of M; and one Globus transfer from Nibi to Fir of the pilot outputs.

**What the pilot measures.** The recipe time and memory with the mask and the mate-aware step; the QC score time and the fail fraction p0; the stream failure rate after retries; the size of a count track per measurement; the BAM-to-count-track time; the ChIP-Atlas, ENA and Globus rates; and the queue wait of a batch of 100 jobs on each cluster.

**Pilot stop rules.** The build goes to the PI at CP3, and does not reach full scale, when any of these holds: (1) fewer than 8 of 10 control pairs pass; (2) more than 10% of the pilot tracks fail the QC score; (3) more than 25% of the streams end on route C for a stream failure; (4) the recipe with the mask and the mate-aware step takes more than 3 times the 325 s measured without them; (5) a count track is larger than 0.5 GB per measurement, which breaks the storage budget of section 5.

## 10. Requirements of VISION section 14, by step

| | requirement | step |
|---|---|---|
| (a) | QC score per converted track, thresholds fixed before the pilot, the fate of a failing track | D3, F4; section 8; ruling 33 |
| (b) | retry rule for failed streams, and the log of the d method per track | D2, F2; section 8; agent row aq |
| (c) | a pilot of about 100 tracks, spread over assay, layout and read length | P; section 9 |
| (d) | about 10 control pairs in the pilot with a rule fixed before it | P; section 8; ruling 34 |
| (e) | the 300 anchor experiments in both forms, and the three-way report | A, S |
| (f) | the 2 x 2 run-type experiment under its frozen rule | X |
| (g) | the 225 ChIP-Atlas ATAC-seq and DNase-seq measurements from FASTQ | G |

The other steps of VISION section 14 map as follows: the mirror is M; the catalogue, names, redundancy, redraw and leak joins are C1; the corpus is S.

## 11. Not measured, and measured by the pilot

1. The recipe time and memory with the near-repeat mask and the mate-aware step.
2. The QC score cost per track.
3. The size of a count track per measurement (bounded here at 0.3 GB).
4. The time from BAM to count track (anchor set, FASTQ route).
5. The ChIP-Atlas download rate, the ENA rate at 18 streams on Nibi, and the Globus rate from Nibi to Fir.
6. The stream failure rate of plain ChIP-seq at scale, after retries.
7. Single-end and DNase-seq FASTQ alignment.
8. The queue wait at full scale.
9. The core-hours of the ENCODE pipeline (step X).
10. The time of `build-biosample` per unit for 2,342 units.

## 12. Decisions behind this plan

Rulings 31 to 34 and agent rows ap to ax of `DECISIONS.md`.
