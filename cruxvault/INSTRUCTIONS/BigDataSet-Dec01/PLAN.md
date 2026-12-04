---
title: Epi4D build plan (2 weeks)
kind: plan
created: 2026-12-02
rewritten: 2026-12-04
status: written for PI review; build not started (PI, 2026-12-04)
spec: "[[SPEC]]"
design: "[[DESIGN]]"
decisions: "[[DECISIONS]]"
---

# Epi4D build plan

PI ruling (2026-12-03): all Epi4D data preparation gets at most 2 weeks of wall time. The decisions of 2026-12-04 (`DECISIONS.md`) fit the build into that limit. Size: **330 cell types, 15 assays + control, 5,420 measurements**. FASTQ-level work is deferred. The build starts only on the PI's go.

## 1. Budget

All numbers are estimates from the Solar pilot (34 units, 164 job-hours at 4 CPUs; `cruxvault/results/t399/PILOT.md`). The canary (section 3) measures them again before the wave.

Unit costs from the pilot:
- One ENCODE filter + Picard pass: 77 job-h / (3 passes x 34 units) = about 0.75 job-h.
- Everything else in production (download, tagAlign, view scans): 100 - 77 = 23 job-h / 34 = about 0.7 job-h per measurement.

Per measurement, averaged over the scope (fractions from the in-scope catalogue before the cap):

| part | applies to | job-h |
|---|---|---|
| base path and the cheap views | all | 0.7 |
| our filter pass | EpiATLAS (40%) | 0.40 x 0.75 = 0.30 |
| pe2se filter pass | paired-end (37%) | 0.37 x 0.75 = 0.28 |
| nodedup pass | accessibility (10%) | 0.10 x 0.75 = 0.08 |
| nodedup and mapq0 passes | the 10% sample | 0.10 x 1.5 = 0.15 |
| **total** | | **about 1.5** |

- Production: 5,420 x 1.5 = about 8,100 job-h (about 32,500 CPU-h).
- Reproduction gates: about 110 measurements; the gate MACS2 call takes up to 18 h on a deep experiment, so at most about 2,000 job-h.
- Emulation gates: 83 crop and 49 single-end EIC rows plus 2 pilot realignments; about 150 views at well under 1 job-h each.
- Wall time: at about 150 concurrent 4-CPU jobs across Fir, Nibi and Solar, 10,000 job-h is about 67 h, i.e. 3 days of compute.
- Download: computed exactly by the catalogue step. Rough bound: about 30 to 40 TB, split across the 3 clusters; at the measured 85 MB/s per cluster with 8 streams, 3 clusters give about 250 MB/s, i.e. about 2 days for 40 TB.
- Output: about 0.9 GB of views per measurement, i.e. about 5 TB; the kept filtered reads add about the same again, tarred to nearline after the build.

The earlier draft estimated 6,000 to 7,000 job-h. The pe2se and EpiATLAS filter passes raise it to about 8,100; this is still inside the 2-week cap.

## 2. Steps before the build (metadata and setup only)

These steps write no data products. They wait for the PI's go, like the build.

1. **Catalogue.** Build `cell_types.tsv`, `assays.tsv`, `measurements.tsv` and `views.tsv` (`DESIGN.md` section 1) from the survey's unit table: panel, cell types with 3 or more assays, the greedy cap of 3, the input files per measurement (`DESIGN.md` section 5), and the exact download bytes per cluster.
2. **Similarity groups and split.** Map cell types to CL or Uberon ids, form the groups, draw the split with both test sets, and freeze it (`DESIGN.md` section 6). Report the group table and the split balance to the PI.
3. **Cluster setup.** Pull the pinned chip-seq-pipeline2 v2.2.2 image onto Fir and Nibi (apptainer), port the pilot environment, and write one config per cluster. Work directories: Solar `/localscratch/mfa76`, Fir `/scratch`, Nibi `/scratch`. Nothing runs on a login node.
4. **Filtered-BAM check.** For every pilot replicate, compare our filtered read count with ENCODE's (`cruxvault/results/t399/pilot/encode_filtered_counts.tsv`). Any pipeline version that does not match exactly falls back to our filter on the unfiltered BAM for that version.
5. **Code.** `epi4d build`, `epi4d verify`, the view recipes and the emulation views, with tests, on a task branch (one task, one PR).

## 3. Canary (2 days)

- About 100 measurements, at least 2 per assay x source x pipeline version, spread over the 3 clusters. Test-set measurements are taken first.
- It runs the reproduction gates (sample), the emulation gates, the store checks and the transfer check to Nibi.
- It measures job-h, peak memory, download rate and output size per measurement on each cluster.
- **PI checkpoint.** The wave starts if every gate passes (or its stratum is set aside with a stated reason) and the measured cost is within 1.5x of section 1. Otherwise the PI decides.

## 4. Wave (about 8 days)

- All remaining measurements, in this order: test measurements, then cell types with 8 or more assays, then the rest.
- Each cluster downloads its own share straight from ENCODE or IHEC to its scratch, builds there, and verifies its manifest.
- One status check per cluster per step; no scheduler polling.
- A cost overrun above 1.5x pauses the wave for the PI.

## 5. Consolidation (2 days)

- Copy every cluster's output to Nibi `/scratch` (Solar by rsync over a Duo-opened SSH master; Fir by Globus), and check the sha256 of every file against the manifest.
- Run `epi4d verify` on the whole store.
- Tar the kept filtered reads to nearline.
- Write the release package draft (`DESIGN.md` section 3) and a final report as a deck.

## 6. Timeline from the PI's go

| days | work |
|---|---|
| 1 | catalogue, groups, split, cluster setup, filtered-BAM check (section 2) |
| 2 to 3 | canary and PI checkpoint (section 3) |
| 4 to 11 | wave (section 4) |
| 12 to 13 | consolidation (section 5) |
| 14 | buffer |

The code (section 2, step 5) is written in parallel with day 1.

## 7. Risks

- **Fair share.** Fir's GPU fair share was exhausted on 2026-10-29 and Nibi's CPU fair share was 0.11 on 2026-12-02. CPU jobs still started within minutes on 2026-10-31. If a cluster's queue stalls, its share moves to the other two.
- **ENCODE download limits.** Three clusters downloading at once may be throttled. The canary measures the combined rate.
- **Storage.** Nibi `/scratch` has a 20 TB soft quota (PI); output and kept reads are about 10 TB. Solar `/localscratch` has 6.5 TB, which caps Solar's concurrent downloads.
- **Emulation gates.** If crop or pe2se fails its gate, that view is dropped and Epi4D teaches read length and run type only through the EIC rows. The PI then decides whether to bring the FASTQ question forward.

## 8. Open items for the PI

1. The go to start (section 2 onward).
2. The release host (`DESIGN.md` section 3), before release; not needed to start.
