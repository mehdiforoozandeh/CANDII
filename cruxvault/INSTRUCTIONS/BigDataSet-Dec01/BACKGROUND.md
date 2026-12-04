---
title: big dataset background
kind: background
created: 2026-12-01
status: background for the spec session; the spec itself is not written yet
---

# Big dataset: background for the spec

This file collects what was already planned for the new extended dataset, and the result of the fragment-extension check. Every entry names its source.

## Decisions

- 2026-12-01, PI: the dataset is named **Epi4D** (cell type × assay × measurement). It replaced EpiCAM, which the PI chose first the same day. Open to-do: check Epi4D for a name collision in the literature.
- 2026-12-01, PI: Epi4D and the EIC data both follow the ENCODE counting convention (5' start, then extension). The current EIC counts will be rebuilt. See SPEC.md sections 4 and 8.
- 2026-12-01, PI: CANDI's input and output stay in count space. Comparisons convert counts to each competitor's space by the ENCODE rule. See SPEC.md section 5.
- 2026-12-01, PI: inclusion needs aligned reads (BAM). The build has two phases: acquire BAMs, then process each BAM into a base view and variant views.
- 2026-12-01, PI: the split is balanced on cell type, assay and measurement, with no biosample or replicate leakage.
- 2026-12-01, agent (reversible): store strand-specific read starts plus fraglen as the primary record, and derive extended counts from them. Options were storing extended counts only, or storing both. Reason: every counting convention and ablation can be derived from the starts.

- 2026-12-02, PI: sources are released BAMs first, then targeted ChIP-Atlas alignment to fill gaps.
- 2026-12-02, PI: after the EIC recount, retrain the settled miniCANDI recipe plus a read-overlap ablation; rerun other ablations only if scores move beyond the noise floor.

- 2026-12-02, PI: bulk RNA-seq is an input only; CTCF and POLR2A are added as assays; other TFs and WGBS are excluded. Options were also WGBS and all TF ChIP-seq.

- 2026-12-02, PI: the Corgi+ comparison reports CANDI with RNA-seq input (headline) and without it.

- 2026-12-02, PI: assay panel waits on an availability survey; controls are input and target; views are BAM-level arms on all BAMs, paired-end to single-end on a subset, and control mixing (read-length crops dropped).

- 2026-12-02, PI: histone marks = 6 core + 5 second-tier marks (options were core only, or every mark in 50+ cell types). Survey: `cruxvault/results/t399/AVAILABILITY.md`.

- 2026-12-02, PI: a 1-day Solar pilot comes first; the build runs in phases with gates; every phase reproduces published ENCODE processed files from BAMs. See PLAN.md.

- 2026-12-02, agent (reversible; t400): the 25 bp extended count is MACS2's treatment pileup without `--SPMR`, sampled at the bin-centre base 25 i + 12. Options were the bin-centre sample or the mean over the bin. Reason: the sample is an integer, so the count likelihoods stay on integers and the gate against MACS2 is exact equality; the bin mean is reported beside it. Code: `tools/onion_data/extended_counts.py`.

## What was planned

Sources: `peeling_the_onion/peeling the onion.md` (data section), `peeling_the_onion/long-horizon decisions.md` (D4–D7, D11, D11b), `long-horizon notepad.md` on origin/main (rulings 5, 34b; source reports of 2026-11-11), `closeout-dec01/ROADMAP.md`.

- **Purpose.** The dataset adds a 4th axis, "measurement", to the cell type × assay × position tensor. One instance is one genome-wide track for (cell type c, assay a, measurement m).
- **Inclusion rule.** A track enters if it helps to separate one variation source from another. Examples are pseudoreplicates, technical and biological replicates, isogenic and anisogenic pairs, cross-lab pairs, and processing variants.
- **Targets (D4).** The targets are (1) measurement counterfactuals, i.e. biology fixed and only measurement covariates varied, (2) a balanced distribution along the measurement axis, and (3) every data view that separates variation sources.
- **Sources (D4).** ENCODE, ChIP-Atlas and EpiATLAS (public data only, ruling 5), plus any other portal that helps. EED (the old MERGED corpus) is retired.
- **Processing (D5), three layers.**
  1. Uniform base: the most standard ENCODE-DCC pipeline per assay (chip-seq-pipeline2, atac-seq-pipeline, dnase-seq-pipeline v3.0.0), with repository, tag and image digest recorded.
  2. Native views: each source's own processed version, with its pipeline recorded as a covariate.
  3. Designed counterfactual arms: depth thinning, read-length crops, paired-end to single-end, duplicate removal off, MAPQ 0.
- **Covariates (D6).** The default arm uses recorded metadata only. Read-derived QC enters the input side only, never the output side.
- **Use of views (D7).** Designed views are training augmentations. A held-out slice of views is the covariate-correction test set.
- **Split (D11).** Whole biosample groups go to validation or test. Biosamples that share an ENCODE term or a donor go together. The split is stratified on the measurement and assay axes. There is no chromosome split.
- **Test regimes (D11b).** Leave-one-assay-out is the headline. Accessibility-only is the second table.
- **Replicate ladder (D12).** Collection targets enough pairs on every rung, for every assay, to give a usable interval.
- **AlphaGenome 2 (ruling 34b).** The test set must hold enough tracks outside AlphaGenome 2's training set.
- **Roadmap (2026-12-01).** Find the big dataset and decide the train/dev/test split (Fig 2–3). ChIP-Atlas holds p-values only in its processed form; Max works on the p-value-to-count options.

## What the source reports found (2026-11-11)

- EpiATLAS: 5,339 observed experiments of 6 histone marks; 894 (16.7%) have public reads. Imputed rows never enter training or truth. 1,207 are ENCODE or Roadmap data re-run through the IHEC pipeline, so each gives a pipeline counterfactual. It has no ATAC-seq or DNase-seq.
- ChIP-Atlas: 91,441 non-control experiments and 18,504 controls on hg38, for 34 of 35 panel assays. Reads are public (300 of 300 in a spot check). 4,823 (cell type, assay) groups hold 2 or more experiments; their replicate status is not confirmed.
- ENCODE: since 2025-08-19, 2,079 new experiments in the queried assays (1,680 DNase-seq, 399 RNA-seq), and no new ChIP-seq or ATAC-seq.
- Evidence: `cruxvault/results/t157/source_report.md`.

## Fragment extension check (2026-12-01)

### How our EIC counts are built

- `eic_v1_2` counts use the store overlap rule: each tagAlign line adds 1 to bins floor(start/25) to floor(end/25), inclusive. Source: `tools/t112/records.py` `COUNT_RULE`, `tools/t112/bin25.py::counts_from_tagalign` (origin/main).
- There is no fragment extension. A 36 bp read covers about 2.4 bins; its fragment (about 150–250 bp) is not covered.
- For paired-end data, the chip-seq-pipeline2 tagAlign holds each mate as its own line. So each mate counts its own read span, and the gap between mates is not counted.
- A read-start store also exists (5' base per strand, per 25 bp bin). Source: `STORE.md`, "read-start store" (origin/main).

### How ENCODE pipelines build signal

Read from the pipeline source on GitHub (chip-seq-pipeline2 and atac-seq-pipeline default branch, dnase-seq-pipeline v3.0.0 with Altius/hotspot2).

- **ChIP-seq.** The tagAlign is the full aligned read. The signal step is `macs2 callpeak -f BED --nomodel --shift 0 --extsize {fraglen} --keep-dup all -B --SPMR`. Each read is extended from its 5' end to `fraglen`, i.e. the cross-correlation fragment length from `run_spp.R`. Paired-end mates are also extended one by one, as BED, and not as true fragments. Only fold-enrichment and p-value bigwigs are released.
- **ATAC-seq.** Reads get the Tn5 shift (+4 on +, −5 on −). Signal uses `--shift -75 --extsize 150`, i.e. a 150 bp window centred on each cut site. Only fold-enrichment and p-value bigwigs are released.
- **DNase-seq.** Cuts are the 5' base of each read (`cutcounts.bash`). Density is the sum of cuts in a 150 bp window, every 20 bp. A per-million normalized density is also made.
- **No pipeline releases a raw per-bin count track for ChIP-seq or ATAC-seq.**

### What follows

- Our `eic_v1_2` counts do not follow the ENCODE convention for any assay. The ENCODE convention is 5'-end based, followed by a fixed smoothing: `fraglen` downstream on the read's strand for ChIP-seq, 150 bp centred for ATAC-seq and DNase-seq.
- The ENCODE-convention count for ChIP-seq is the MACS2 treatment pileup without `--SPMR`. It equals the strand-specific read starts convolved with a box of length `fraglen`.
- The read-start store holds starts per strand at 25 bp resolution. An extended count can therefore be approximated from it with no new pass over the reads. An exact version needs base-pair starts, i.e. the tagAligns.
- Read length enters our current counts as a confound, because counts scale with (L + 25)/25 (see `onion data plan.md#counting-rule`). Extension to `fraglen` replaces that confound with a `fraglen` dependence.
