---
title: Epi4D build plan (phased)
kind: plan
created: 2026-12-02
status: draft, to be rewritten after the pilot; PI ruling 2026-12-03: at most 2 weeks for all data preparation
spec: "[[SPEC]]"
---

# Epi4D build plan

PI ruling (2026-12-03): the whole Epi4D data preparation gets at most 2 weeks of wall time. The phase plan below does not meet that limit: the pilot measured about 20 CPU-h per experiment, i.e. about 7 months for about 13,400 experiments on `cs-venus-03` alone. After the pilot ends, this plan is rewritten. The first lever (PI) is to exclude redundant experiments and cell types that add nothing for imputation or correction, and to keep the data high quality, big and diverse. Other levers are to run Solar, Fir and Nibi at the same time for maximum throughput, and options still to be listed.

PI ruling (2026-12-02): the build runs in phases, never all at once. Each phase must pass its gate before the next one starts. A 1-day pilot comes first, and its measurements set the budget for later phases.

## Gates that every phase must pass

1. **Reproduction gate.** For a sample of experiments in the phase, our pipeline runs from the released BAM to ENCODE's released processed files. Those files are the signal p-value and fold-change bigwigs, and the filtered BAM read counts. The agreement must be reported per assay, at 25 bp, and must meet a threshold fixed in the pilot before results are seen. This gate checks that our BAM-to-count step follows the ENCODE convention (SPEC sections 4 and 7). It runs on the reproduction path, i.e. ENCODE filters, `fraglen` from cross-correlation, and MACS2.
2. **View checks.** Every view passes the store checks: pseudoreplicate halves sum to the whole, depth-thinned views nest inside their parent, the totals match the read counts in provenance, and the per-view size is in line with the pilot.
3. **Cost check.** The measured job-hours, download rate and output size per experiment stay within 1.5 times the pilot values. Otherwise the plan is revised before the next phase.
4. **Transfer check.** The phase's output reaches Nibi `/scratch`, and its checksums match the source.

## Phase 0: pilot (1 day, Solar `cs-venus-03`)

- **Sample.** About 20 experiments with released BAMs. It covers every panel assay (6 core marks, 5 second-tier marks, DNase-seq, ATAC-seq, CTCF, POLR2A, control), single-end and paired-end runs, at least 3 labs, and 2 EpiATLAS BAMs from non-ENCODE centres.
- **Setup.** A conda environment in `/project/compbio-lab/mfa76` with the pinned tools of the ENCODE pipelines (samtools, bedtools, MACS2 at the pipeline's version, phantompeakqualtools). Jobs work in `/localscratch`.
- **Steps.**
  1. Download each unfiltered BAM with checksum verification. Measure throughput at 1, 4 and 8 parallel streams.
  2. Apply the ENCODE filters to get the filtered reads, then build the base view and every view arm (SPEC section 3). Reuse the extended-count builder from the EIC recount task, so EIC and Epi4D share one code path.
  3. Run the reproduction gate on all pilot experiments.
  4. Measure job-hours, peak memory and output size per experiment and per view.
  5. Transfer the pilot output to Nibi `/scratch` with the chosen method (Globus Connect Personal, or rsync over a Duo-authenticated SSH master). Measure the rate.
- **Output.** A pilot report in `cruxvault/results/t399/PILOT.md` with the measured rates, the gate results, and a revised time and size estimate for each later phase.
- **Depends on.** The extended-count builder from the EIC recount task.

## Later phases (sizes revised after the pilot)

| phase | scope | purpose |
|---|---|---|
| 1 | the cell types with 8 or more assays and released BAMs (139) | the densest slice, which is enough to train and test the headline regime |
| 2 | the rest of the cell types with 5 or more assays (290 in total) | the main training set |
| 3 | the remaining released BAMs, plus the EpiATLAS non-ENCODE BAMs | breadth, the cross-lab ladder, and test tracks outside AlphaGenome |
| 4 | targeted ChIP-Atlas alignment (about 1,000 experiments) | the accessibility cross-lab rung, the second-tier marks, more non-ENCODE test tracks |

The split (SPEC section 6) is drawn once the phase 1 catalogue is fixed. Later phases add training data only, so the test set never changes after it is drawn.
