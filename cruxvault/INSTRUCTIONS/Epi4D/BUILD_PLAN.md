---
title: Epi4D build plan
kind: build plan
created: 2026-12-20
status: approved 2026-12-20 (ruling 39), running since 2026-12-20 11:25 UTC; amended the same evening by rulings 42 to 44 (download deadline, downloads first, fragment-length cutoff)
vision: "[[VISION]]"
decisions: "[[DECISIONS]]"
---

# Epi4D build plan

This file is the plan to build the dataset that `VISION.md` fixes. It is stage 2 of ruling 23. No step of it has started. Rulings 31 to 38 and agent rows ap to bc of `DECISIONS.md` were made for this plan. Ruling 38 (three clusters in parallel) replaces ruling 31. Ruling 35 changes the order of `VISION.md` section 14: downloads and fragment-length streams start at hour 0, before the pilot; conversion waits for the pilot gate. `VISION.md` itself is not edited.

**Amendment, 2026-12-20 evening (rulings 42 to 44).** (1) Every download finishes by **2026-12-22 08:00 UTC** (the start of Tuesday in Vancouver); processing may run over the break. (2) Downloads win any resource they share with processing: on Fir the ENCODE downloads come first; each stream is split into a download part (the first 5 M reads saved to disk) and an alignment part; bigWig conversion is CPU only and runs at full speed after the pilot gate. (3) The fragment-length cutoff moves from hour 24 to 2026-12-22 08:00 UTC; the time-box job is rescheduled to that time. Where this note and a later section disagree on the cutoff hour or on download order, this note wins.

**Target (PI, 2026-12-20): a verified corpus 48 hours after the start; one week is the limit.** Hour 0 is the moment the PI approves the plan and the three tunnels are up.

Each number is marked [m] measured, [d] derived from measured numbers with the arithmetic shown, or [u] not measured. The hour-1 probes and the pilot measure every [u] number that the schedule depends on.

## 1. Summary

| item | value |
|---|---|
| clusters | Fir, Nibi and Solar build at the same time, each on the routes its network allows; one aggregation step on Fir merges the outputs (ruling 38) |
| target | verified corpus at hour 48; one week at most (section 7) |
| critical path | the fragment-length streams from ENA (time-boxed at 2026-12-22 08:00 UTC, ruling 44), then the conversion, the transfer to Fir and the store build |
| core-hours, all clusters | about 36,600 to 60,800 [d, section 6]; the same at any speed |
| peak concurrency | about 1,200 to 2,000 cores over hours 10 to 40 [d]: 36,600 to 60,800 core-hours over a window of about 30 hours |
| peak storage | Fir /scratch about 6.5 TB, Nibi /scratch about 5 TB of new data, Solar /project about 3 TB [d, section 5] |
| corpus home | Fir `/project/def-maxwl/mforooz/CANDI_STORE/epi4d`; it needs file slots that Fir /project does not have now (blocker 1) |
| after the corpus, inside the week | the 2 x 2 run-type experiment, the harmonization of cell-state names, and the mirror archive on Fir /nearline (ruling 37) |

## 2. Where each part is built (ruling 38)

Every route is split into **work units**, one per track (one experiment for a stream). A unit downloads its own input and writes its own output, so a unit can run on any cluster whose network reaches its source. Each cluster runs worker arrays that take units from its share. A ledger of units (one TSV per route, in the repo) records the cluster and state of each unit. The ledger is pulled from each cluster every hour, and at hours 1, 6, 12, 18 and 24 the units not yet started move from the slower cluster to the faster one (agent row ba).

| route | units | can run on | first share (before the hour-1 probes) | reason |
|---|---|---|---|---|
| ChIP-Atlas bigWig: download, convert, QC score | 10,935 kept tracks (plus the other 1,320 in-scope files, mirror only) | Fir, Solar, Nibi | Fir 60%, Solar 40% | Fir compute nodes download ChIP-Atlas at 7 to 13 MB/s per stream [m]; Solar holds the recipe environment; Nibi is kept free for ENA and ENCODE |
| fragment length: ENA stream, align, cross-correlation | 9,654 ChIP experiments | Nibi; Solar if its hour-1 probe reaches ENA | Nibi 70%, Solar 30% | ENA connections dropped in Fir compute jobs (`conversion_check/HELDOUT_CAONLY.md`) |
| ENCODE and EpiATLAS: download the BAM, count, views | 5,972 measurements | Nibi, Solar; Fir if its hour-1 probe reaches 20 MB/s per job | Nibi 60%, Solar 40% | Nibi: 240 MB/s over 24 tasks [m, Max's notes]; Solar: 84.6 MB/s at 8 streams [m] |
| FASTQ route (ATAC-seq, DNase-seq) and anchor set | 225 + 300 experiments | Nibi, Solar | Nibi 100%, Solar takes overflow | ENA FASTQ downloads |
| 2 x 2 run-type experiment | 3 pipeline runs | Nibi | Nibi | the ENCODE pipeline setup of task t112 is on Nibi; off the critical path (ruling 37) |
| aggregation, store build, verification | the corpus | Fir | Fir | the corpus store and training live on Fir |

**Transfers to the aggregation site.** Nibi to Fir by Globus. Solar to Fir by `rsync` over SSH from Solar, which needs one Duo approval by the PI on Solar (PI action 3). The fragment-length table is a small file; it is copied to Fir and Solar every hour as streams finish, so that conversion can start per batch.

**Cross-cluster identity gate (CP1b, hour 6 to 10).** Each cluster runs the same 5 calibration tracks of each route that it will run. The count arrays must be bit-identical across clusters (the environments differ: a Fir virtualenv, the Solar conda environment, the Nibi container). A cluster whose arrays differ does not run that route, and its units move to the others.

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
| ChIP-Atlas download on compute nodes | about 7 to 13 MB/s per stream, one stream at a time, on Fir compute nodes [m: Fir jobs 11451589, 11519600 and 11718053 took 7 to 15 min; file times, e.g. 881 MB in about 2 min]. Parallel throughput is [u] | `sacct` and file times under `/scratch/mforooz/epi4d_fresh*/data/bw` on Fir |
| Solar capacity | `compbio-lab` node: 48 cores, idle; `cs-gpu-research` (preemptible): 17 idle nodes of 32 cores or more, and 4 in use [m, `sinfo`, 2026-12-20]; ENCODE download 49.8 / 80.1 / 84.6 MB/s at 1 / 4 / 8 streams [m, t405 pilot]; recipe environment `/project/compbio-lab/mfa76/envs/epi4d_conv` exists [m] | cluster checks of 2026-12-20 |
| near-repeat masks | 4 files, 228 MB in all [m] | Fir `/scratch/mforooz/epi4d_caonly/mapq/masks_final/` |
| queue wait | Fir median 10.8 min (p90 6.0 h, N = 6,147); Nibi median 30.3 min (p90 10.2 h, N = 1,126) [m, `sacct`, 2026-12-06 to 2026-12-20] | cluster survey of 2026-12-20 |

**Differences from `VISION.md`.** (1) The mirror is 3.90 TB, not 5.2 TB. The 34 files behind 5.2 TB were deeper than the population (median 39.3 M reads, against 31.3 M for the 10,941 kept tracks). (2) The recipe range 241 to 325 s includes the ATAC-seq and DNase-seq files; the ChIP-seq range is 276 to 325 s. (3) The check jobs of the second and third rounds used 30 CPUs and 120 GB, not 40 CPUs. (4) The 7 of 11 stream failures are mostly controls and variable-length experiments. In this plan a control takes the fragment length of its ChIP experiment and streams nothing (ruling 30), and the 6 tracks of strongly variable read length are dropped (agent row al). `VISION.md` is not changed (the PI's rule); this section records the differences.

**What is reusable** from branch `data-acquisition/t405-epi4d-build` (draft PR 81, head `f658a0e3`; no wave or canary ran). Kept as is: `tools/epi4d/ids.py`, `config.py`, `download.py` (md5 checks and resume), `verify.py`, `collect.py` (cost tables from `sacct`), `compare_bw.py`, `build.py`, and `slurm/epi4d/` (job, submit, environment). Adapted: `registry.py` (the view list of ruling 10), `catalogue.py`, `scope.py` (the cap inside each band with the pick rule of ruling 14), `inputs.py` (ChIP-Atlas and ENA added), `reads.py` (no-duplicate-removal, MAPQ 0 and crop paths removed), `store.py` (the ChIP-Atlas writer added), `gates.py`, and `configs/epi4d/nibi.json` and `solar.json`; a `fir.json` is new. Not reused: `groups.py`, `split.py` and `emulate.py` (the split by similarity group and the crop views are superseded), and `configs/epi4d_v1/*.tsv` (the old scope). About 4,500 lines of tests come with the kept files.

**Not reusable without new code.** A production converter does not exist. The command line of `recipe.py` applies neither the near-repeat mask nor the mate-aware step; `build_pair.py` applies both but needs an ENCODE BAM, because it builds the check (MATEFIX section 9). Step D1 writes the converter.

## 4. Steps and dependencies

A step starts only when each step in its "after" column is done. "Per batch" means the step starts on each batch of about 1,000 units as its input batch is done, not on the whole route.

| step | what | cluster | hours | after | requirement of VISION section 14 |
|---|---|---|---|---|---|
| **H0** | Preflight: tunnels, quotas, environments, push the code, copy the masks (228 MB) and the classifier to Solar and Nibi | all | 0 to 1 | plan approved | none |
| **M, E-dl, G-dl, F2** | Start with existing code: the bigWig mirror (t405 `download.py`), the ENCODE and EpiATLAS BAM waves, the FASTQ downloads, and the fragment-length streams (`fraglen.sbatch` MODE=fastq). Downloads only; nothing is converted | all | from 0 | H0 | (b), (g) |
| **R** | Rate probes, 30 min each: ChIP-Atlas at 10 parallel streams per cluster; ENA at 18, 36 and 72 streams on Nibi and Solar; ENCODE on a Fir compute node; access to the Solar `cs-gpu-research` partition; Globus Nibi to Fir; `rsync` Solar to Fir. They set the shares of section 2 | all | 0 to 1 | H0 | none |
| **D1 to D5** | Code, five agents in parallel, each in its own worktree: D1 the production converter (one bigWig, d, mask and layout in, one count track out; gate: bit-identical to `build_pair.py` on the 15 spent pairs); D2 the stream retry wrapper and the ledger; D3 the QC scorer and its frozen reference distribution; D4 the ENCODE and EpiATLAS counting (t405 code, adapted); D5 the aggregation writer of the store. Gate for all: `pytest tests/ -q` green | laptop, then all | 0 to 8 | plan approved | (a), (b), (c) |
| **C1** | Build list: the R6 kept lists, minus the 6 tracks of agent row al and any Mint-ChIP-seq track; redraw the split by date with the cap inside each band; both leak joins. The name harmonization moves after the corpus (ruling 37) | laptop | 0 to 6 | none | none |
| **CP1b** | Cross-cluster identity gate (section 2) | all | 6 to 10 | D1 to D4 | none |
| **E, G, A** | Count ENCODE and EpiATLAS, align and count the FASTQ route, align the anchor set. These routes are exact and checked by gate (b) of the t405 code, so they start after CP1b and do not wait for the pilot (agent row bb) | Nibi, Solar | 10 to 36 | CP1b, per batch | (e), (g) |
| **P** | The pilot of section 9 | Fir, Solar | 10 to 14 | CP1b | (c), (d) |
| **CP3** | The PI's gate on the pilot report, answered within 2 hours (ruling 35) | PI | 14 to 16 | P | |
| **F3, F4** | Convert the 10,935 tracks and score each one; each control takes the d of its ChIP experiment | Fir, Solar | 16 to 36 | CP3, F2 per batch | (a) |
| **TB** | Time box: every ChIP experiment with no stream result takes route C (ruling 36) | Nibi | 24 | F2 | (b) |
| **A-score** | Convert the 300 anchor bigWig files and score each pair by the frozen pass rule | Fir | 30 to 38 | F3 for the anchors, A | (e) |
| **T** | Transfers to Fir, per batch, from hour 16 on | Nibi, Solar to Fir | 16 to 40 | per batch | none |
| **S** | Store build (`build-biosample` per unit as an array, `build-manifest`, `verify`), with the metadata of ruling 32 | Fir | 38 to 46 | F4, T | (e) |
| **CP7** | Verified corpus and the build report | Fir | 46 to 48 | S | |
| **X, N, AR** | After the corpus, inside the week (ruling 37): X the 2 x 2 run-type experiment (started at hour 0, 13 to 31 h of pipeline time); N the harmonization of cell-state names and the final reporting strata; AR the mirror archive on Fir /nearline (the Solar and Nibi shares copied to Fir) | Nibi, laptop, Fir | 0 to 168 | none | (f) |

## 5. Storage and file-count budgets

The shares of section 2 split the data. Sizes below are for the first shares; the rebalancing moves them by at most the units not yet started.

| cluster, space | free now | peak during the build | items [d] |
|---|---|---|---|
| Fir /scratch | 11.4 TiB, 296K files [m] | about 6.5 TB, under 60K files | 60% of the mirror (2.34 TB) + 60% of the converted tracks (10,935 x 0.6 x 0.3 GB = 2.0 TB) + incoming tracks from Nibi and Solar (about 2 TB) |
| Nibi /scratch | 14.2 TB below the PI's 20 TB limit (5.8 TB in use) [m] | about 5 TB | BAMs in flight (3 TB at most) + FASTQ in flight (0.7 TB) + 60% of the ENCODE and EpiATLAS tracks and the FASTQ and anchor tracks (about 1.2 TB) |
| Solar /project | 10 TB (91% of 100 TB used) [m] | about 3 TB | 40% of the mirror (1.56 TB) + 40% of the converted tracks (1.3 TB) + 40% of the ENCODE and EpiATLAS tracks (0.7 TB), with BAMs in flight on node-local `/localscratch` |
| Fir /project | 24 of 28 TiB; 4,983K of 5,000K files [m] | the corpus: about 1.5 TB and 7,000 files | 17,138 tracks x 90 MB; 2,342 units x 3 files (blocker 1) |

The size of a count track is bounded here at 0.3 GB [u]; the pilot stops the build when it is above 0.5 GB. Stop rules: no new download on Nibi above 18 TB in use; no new write to Fir /scratch below 1.5 TB free; no new download on Solar below 2 TB free on /project. Fir /scratch purges after 60 days, so the corpus moves to /project at step S.

## 6. Time and core-hour estimates

The core-hours do not change with the deadline; the deadline sets how many cores run at once. A job-hour is one wall hour of a 4-CPU job.

| step | core-hours | wall time at the concurrency of the plan | arithmetic |
|---|---|---|---|
| M, mirror | under 100 | about 12 h | 3.90 TB at about 90 MB/s (about 10 streams of 9 MB/s over Fir and Solar) = 3.90e12 / 9e7 s = 12.0 h. Parallel ChIP-Atlas throughput is [u]; probe R measures it |
| F2, fragment length | 5,700 to 25,500 | 24 h at 67 streams; 12 h at 134 | 9,654 x 10 min / 1,440 min = 67 streams for 24 h. Core-hours: FRAGLEN's 6,500 to 29,000 for 11,000 experiments x 9,654 / 11,000. ENA above 18 streams is [u]; the time box ends the step at hour 24 in every case |
| F3, conversion | 2,520 to 2,960 charged | about 2 h | 10,935 x 276 to 325 s = 838 to 987 core-hours, charged x 3 for 9.6 GB of memory. 10,935 x 325 s / 500 jobs = 2.0 h. The mask and the mate-aware step are [u] |
| F4, QC score | [u] | [u] | the pilot measures it |
| E, ENCODE and EpiATLAS | 24,840 | about 18 h | 5,972 x 1.04 job-hours x 4 = 24,843 core-hours. Download about 15.6 TB at 240 + 85 MB/s (Nibi + Solar) = 15.6e12 / 3.25e8 s = 13.3 h; counting overlaps it |
| G, FASTQ route | 2,340 to 4,220 | about 6 h | 847 GB at 40 MB/s = 5.9 h of download in all; the longest alignment 9.5 h on 8 cores, about 2.5 h on 32 cores |
| A, anchor set | 1,080 to 3,180 | about 4 h | 300 x 3.6 to 10.6 core-hours; 0.39 to 1.47 TB of FASTQ |
| T, transfers | small | about 4 to 8 h, overlapped | about 4 TB to Fir; Globus and `rsync` rates are [u] |
| S, store build | [u] | about 4 to 8 h | 2,342 units as one array; the time per unit is [u] |
| **all steps** | **about 36,600 to 60,800** | | 100 + 5,700 + 2,520 + 24,840 + 2,340 + 1,080 = 36,580; 100 + 25,500 + 2,960 + 24,840 + 4,220 + 3,180 = 60,800 |
| X, after the corpus | [u] | 13.4 to 30.6 h of pipeline time | 3 runs in parallel |

**Cores needed.** Most core-hours fall between hours 10 and 40. 36,600 to 60,800 core-hours over about 30 hours is about 1,200 to 2,000 cores at once [d]. Solar can give about 550 or more (section 3); Fir and Nibi give the rest. The whole group used 79,307 core-hours on Fir in one year (Max's `drac_rrg_2027/usage/fir.txt`), so the burst lowers the group's fair-share priority for some weeks. Max should know before hour 0 (PI action 4).

## 7. Schedule, checkpoints and the one-week fallback

| hour | work | checkpoint, with its check and stop rule |
|---|---|---|
| 0 to 1 | H0, R; downloads and streams start | **CP0, rates.** If ENA fails above 18 streams, the time box (2026-12-22 08:00 UTC, ruling 44) bounds the loss. If ChIP-Atlas throttles below 30 MB/s in all, the mirror moves to the critical path (12 h becomes up to 36 h) |
| 0 to 8 | D1 to D5, C1 | **CP1, code.** D1 bit-identical on the 15 spent pairs; tests green. Stop rule: the recipe is not changed; a mismatch is fixed before CP1b |
| 6 to 10 | CP1b | **CP1b, identity across clusters.** A cluster with a different array leaves that route |
| 10 to 14 | P; E, G, A start | **CP2, split redrawn.** If a split total moves more than 5% or an assay changes its testable status, the PI sees it at CP3 |
| 14 to 16 | **CP3, PI gate** | the pilot report and its five stop rules (section 9) |
| 16 to 40 | F3, F4, T per batch; TB at 2026-12-22 08:00 UTC (ruling 44) | **CP4, every batch of about 1,000 tracks**: job failures, the QC fail fraction (section 8), stream failures, storage stop rules. **CP5, anchors scored** at about hour 38 |
| 38 to 48 | S, CP7 | **CP7, verified corpus**: `verify` exits 0; every track of the build list is present or listed as missing with a reason; the manifest holds the pipeline covariate, the d route, the QC scores, the lab, the release date and the strength value per track |
| 48 to 168 | X, N, AR; reruns | **CP6, the 2 x 2 verdict**; the final reporting strata; the mirror archive verified |

**The one-week fallback.** The 48-hour schedule has no slack. Each event below moves the end, and the week absorbs it:

| event | delay | what happens |
|---|---|---|
| a pilot stop rule fires, one round of fixes, a second pilot of the failed stratum | about 1 to 2 days | conversion waits; downloads and streams continue |
| the PI answers the gate late | hour for hour | |
| the queue gives fewer cores (the Nibi p90 wait is 10.2 h [m]) | up to about 1 day | units move to the cluster whose jobs start (section 2) |
| ChIP-Atlas or ENA throttles | up to about 1 day | the time box holds the streams at 2026-12-22 08:00 UTC (ruling 44); the mirror runs longer |
| a batch fails at CP4 | about 0.5 to 1 day | that batch is rerun; the others continue |

The research outputs on Fir /scratch can purge from about 2027-02-14; step H0 copies the masks and the classifier to Solar and Nibi in the first hour.

## 8. Quality control and stop rules

**Requirement (a): the QC score of each converted track (ruling 33).** Two numbers are computed for every track of F3, and the thresholds are frozen before P.
1. The source-detection score: the median probability "converted", over the 25 kb windows of the track, from the classifier of the MATEFIX rerun (logistic regression, normalized features, trained on the 22 main pairs). A track fails when its score is above the 95th percentile of the same score on the exact reference tracks of those pairs.
2. The background ratio: the variance over mean of the background bins, divided by the median of the same value over the ENCODE tracks of the same assay. A track fails outside 0.8 to 1.4, the band of the frozen pass rule.

A track that fails is kept, with both scores in the manifest; the PI decides later whether such tracks enter training and testing (ruling 33). The build watches the fail fraction. The pilot fixes the expected fraction p0. At full scale, a batch of about 1,000 tracks is unusual when its fail fraction is above max(10%, 2 x p0), or when one assay, layout or read-length class fails above 25% (agent row at). Then the build pauses, and the PI gets the counts and examples before more tracks are converted.

**Requirement (b): retry rule for streams (agent row aq).** A stream that fails, or gives fewer than 2,000,000 reads, is retried up to 2 more times, at least 1 hour apart. The concurrency starts at 18 streams per cluster and is doubled each hour while fewer than 10% of streams fail (agent row az). **Time box (ruling 36, cutoff moved by ruling 44):** at 2026-12-22 08:00 UTC, every ChIP experiment whose reads are not on disk takes route C; one whose reads are on disk keeps its measured fragment length, with `d_reason` "time box". The second retry takes the next-largest run of the experiment when the experiment has one. After 3 failed attempts, route C gives d. Each track records `d_route` (B or C), `d_reason` (for example "stream stopped at 1.9 M reads"), `attempts`, and the run used. Stop rule: if more than 25% of a batch ends on route C for a stream failure, the build pauses and the cause is examined before more streams run.

**Requirement (d): the control rule (ruling 34, frozen).** A control pair passes when its background ratio against the ENCODE copy is within 0.8 to 1.4, and its genome-wide Pearson correlation at 25 bp, outside bins of low mappability, is at least 0.9 times the half-against-half correlation of the ENCODE copy. If fewer than 8 of 10 pairs pass, the build stops before full scale and the controls go back to the PI.

**Verification of every track.** (1) A downloaded file matches its md5 or its HEAD size. (2) A converted track decodes 0.98 to 1.02 reads per read of N (METHODS section 3, step 3: "should be near 1"; agent row av). (3) A counted ENCODE or EpiATLAS track matches the MACS2 pileup of its BAM on a pilot sample (gate (b) of the t405 code: 0 of 123,530,780 bins differed on its pilot). (4) The store passes `verify`.

**Global stop rules.** The build pauses and the PI is told when: (1) the core-hours of a step pass 1.5 times its upper estimate in section 6; (2) more than 10% of the jobs of a batch fail for a cause other than a known one (out of memory, then requeued at twice the memory); (3) a storage stop rule of section 5 fires; (4) ChIP-Atlas begins to serve v2 files for in-scope experiments.

## 9. The pilot (requirements (c) and (d)), hours 10 to 14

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

**Also in the pilot** (to measure the rates of section 6): 5 ENCODE and 5 EpiATLAS measurements through E; 5 ATAC-seq and DNase-seq measurements through G, including 2 single-end and 2 DNase-seq; 5 anchor experiments through A; and one transfer of the pilot outputs from each cluster to Fir. The pilot tracks are spread over Fir and Solar, so that it also tests both conversion sites.

**What the pilot measures.** The recipe time and memory with the mask and the mate-aware step; the QC score time and the fail fraction p0; the stream failure rate after retries; the size of a count track per measurement; the BAM-to-count-track time; the ChIP-Atlas, ENA and Globus rates; and the queue wait of a batch of 100 jobs on each cluster.

**Pilot stop rules.** The pilot report goes to the PI at CP3, about hour 14. Conversion at full scale waits for the PI's yes (ruling 35). The report recommends a stop when any of these holds: (1) fewer than 8 of 10 control pairs pass; (2) more than 10% of the pilot tracks fail the QC score; (3) more than 25% of the streams end on route C for a stream failure; (4) the recipe with the mask and the mate-aware step takes more than 3 times the 325 s measured without them; (5) a count track is larger than 0.5 GB per measurement, which breaks the storage budget of section 5.

## 10. Requirements of VISION section 14, by step

| | requirement | step |
|---|---|---|
| (a) | QC score per converted track, thresholds fixed before the pilot, the fate of a failing track | D3, F4; section 8; ruling 33 |
| (b) | retry rule for failed streams, and the log of the d method per track | D2, F2, TB; section 8; agent rows aq, az; ruling 36 |
| (c) | a pilot of about 100 tracks, spread over assay, layout and read length | P; section 9 |
| (d) | about 10 control pairs in the pilot with a rule fixed before it | P; section 8; ruling 34 |
| (e) | the 300 anchor experiments in both forms, and the three-way report | A, A-score, S |
| (f) | the 2 x 2 run-type experiment under its frozen rule | X, after the corpus (ruling 37) |
| (g) | the 225 ChIP-Atlas ATAC-seq and DNase-seq measurements from FASTQ | G |

The other steps of VISION section 14 map as follows: the mirror is M (archive: AR); the catalogue, redundancy, redraw and leak joins are C1, and the names are N; the corpus is S.

## 11. Not measured, and measured at hour 1 or in the pilot

1. Parallel throughput of ChIP-Atlas, and of ENA above 18 streams (probe R).
2. Whether Solar compute nodes reach ENA, and whether Fir compute nodes reach ENCODE at a useful rate (probe R).
3. The Globus rate from Nibi to Fir and the `rsync` rate from Solar to Fir (probe R).
4. The recipe time and memory with the near-repeat mask and the mate-aware step (pilot).
5. The QC score cost per track (pilot).
6. The size of a count track per measurement, bounded here at 0.3 GB (pilot).
7. The time from BAM to count track for the FASTQ route and the anchor set (pilot).
8. Single-end and DNase-seq FASTQ alignment (pilot).
9. The queue wait for about 2,000 cores over three clusters (hours 10 to 40).
10. The time of `build-biosample` per unit for 2,342 units (step S).
11. The core-hours of the ENCODE pipeline (step X).

## 12. What the PI does

1. Approve the plan; hour 0 starts then.
2. Fir /project file slots: 4,983K of 5,000K are used, and the corpus needs about 7,000. A cleanup or a larger quota is needed before step S, at about hour 38.
3. Be reachable for: `hpc up` on Fir, Nibi and Solar at hour 0; one Duo approval on Solar for the `rsync` to Fir; one Globus login; the pilot gate at about hour 14, answered within 2 hours.
4. Tell Max about the compute burst before hour 0.

## 13. Decisions behind this plan

Rulings 31 to 38 and agent rows ap to bc of `DECISIONS.md`.
