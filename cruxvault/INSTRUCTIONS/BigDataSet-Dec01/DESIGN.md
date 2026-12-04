---
title: Epi4D build design
kind: design
created: 2026-12-04
status: written for PI review; build not started (PI, 2026-12-04)
spec: "[[SPEC]]"
decisions: "[[DECISIONS]]"
plan: "[[PLAN]]"
---

# Epi4D build design

This file says how Epi4D is built so that it (1) can grow along each CAM axis later, (2) can be released and reproduced from public inputs, and (3) follows established protocols for every view. The choices behind it are in `DECISIONS.md`; the schedule is in `PLAN.md`.

## 1. Data model

Every object has a stable key. Nothing is keyed by a row number or by a build date.

| object | key | what it holds |
|---|---|---|
| cell type | `cell_key`: the normalized biosample term name (lower case, letters and digits only) plus its ontology id (CL or Uberon) | name, ontology id, similarity group |
| similarity group | `group_id`: the ontology node that defines the group | member cell types; split assignment |
| assay | the panel name (for example `H3K27ac`, `DNase-seq`, `control`) | assay class (narrow histone, broad histone, TF, accessibility, control), counting convention (SPEC section 4) |
| measurement | `measurement_id`: source + source accession + replicate unit (for example `ENCODE.ENCSR011CSR.pooled`) | every covariate of SPEC section 1, the input files with their md5, the read-set component |
| view | `view_id` = `measurement_id` + view name + view recipe version | one count track and its pseudoreplicate halves |

Four tables hold the catalogue. Each is a TSV with one row per key, under version control as a small text file, plus a sha256 in the release manifest:

1. `cell_types.tsv`: one row per cell type, with its group.
2. `assays.tsv`: one row per panel assay, with its class and counting parameters.
3. `measurements.tsv`: one row per measurement (the CAM catalogue), with covariates, inputs, split, and build status.
4. `views.tsv`: the view registry, i.e. one row per view recipe (name, version, parameters, the ENCODE operation it follows, its gate).

A view's output path is a pure function of its `view_id`. A view's content is a pure function of the measurement's input files, the view recipe, the container image digest and the code commit. Every random seed is derived from the `view_id` (a hash), never from a global counter, so building one view never changes another.

## 2. Growth along each CAM axis

The rule: adding to one axis never rebuilds or renumbers anything that exists, and never moves a frozen test item.

- **More cell types.** Append rows to `cell_types.tsv` and `measurements.tsv`. A new cell type joins an existing similarity group, or opens a new one. A new group is assigned to a split by a deterministic rule (a hash of `group_id`, with the target split fractions), so the assignment does not depend on build order. A new cell type in an existing group inherits the group's split. Test A (held-out groups) can only gain groups.
- **More assays.** Append a row to `assays.tsv` with its class and counting convention, then the measurements. No existing view changes. Test B (held-out tracks) gains tracks by the same per-track rule.
- **More views.** Append a recipe to `views.tsv` and build it for the measurements it targets. This needs the reads, so each measurement's filtered reads are kept after the build (decision A3): the base tagAlign and, where downloaded, the unfiltered BAM's filtered arms. They are kept on cluster storage during the build, then tarred to nearline (Nibi `/nearline`, 10 TB; Fir `/nearline`). A new counting convention needs no reads, because the read-start store (SPEC section 4) already holds the strand-specific 5' starts.
- **Versions.** A table change is a new catalogue version (`epi4d_v1`, `epi4d_v1_1`, ...), as the EIC tables are (`eic_v1_2`, `eic_v1_3`). A training run records the catalogue version and its sha256.

## 3. Reproducibility and release

Epi4D will be released (PI, 2026-12-04). A user must be able to rebuild any view from public inputs and get the same bytes.

- **Inputs.** Every input file is named by its source accession, URL and md5 (ENCODE ENCFF accessions; EpiATLAS uuid and file path). The catalogue snapshot records the date and the sha256 of every metadata file read (`cruxvault/results/t399/inputs_manifest.tsv` already does this for the survey).
- **Software.** The ENCODE steps run inside the chip-seq-pipeline2 v2.2.2 image, pinned by digest (the pilot used it on Solar). Our steps (view recipes, counting) run from one code commit. Each output records the image digest and the commit.
- **One command per unit.** `epi4d build <measurement_id> [--views ...]` builds one measurement on any of the 3 clusters. It skips a view whose output exists and whose sha256 matches the manifest. Cluster-specific settings (paths, account) live in one small config file per cluster, not in the code.
- **Manifest.** `MANIFEST.tsv` lists every output with its size, sha256 and `view_id`. `epi4d verify` rechecks it. The pilot's checks become the store checks: halves sum to the whole, depth views nest, totals match provenance.
- **Release package.** (1) the four catalogue tables and the manifest; (2) the count store (h5, as the EIC store); (3) the code at the build commit and the container digest; (4) a one-page README with the rebuild command. The host is OPEN: about 5 TB is too large for Zenodo; candidates are a public Globus collection on an Alliance cluster or FRDR (the Canadian Federated Research Data Repository). The PI decides the host before release.
- **Licences.** ENCODE and IHEC public data are released for reuse with citation; the README cites each source and lists the accessions.

## 4. View recipes

Each recipe names the established operation that it follows. Parameters are the pilot's (`cruxvault/results/t399/pilot/pilot_run.py`, docstring), unless stated.

| view | applies to | recipe | established operation |
|---|---|---|---|
| base | all | ENCODE: the released filtered BAM, converted to tagAlign (`bam2ta`). EpiATLAS: the assay's ENCODE filter on the noseq BAM, then `bam2ta`. Counts: SPEC section 4. | chip-seq-pipeline2 v2.2.2 `filter` and `bam2ta` tasks; dnase-seq-pipeline v3.0.0 filter settings for DNase |
| pr1, pr2 | all | split the base reads into two halves | `encode_task_spr.py` (ENCODE pseudoreplication) |
| depth50, depth25, depth10 | all | nested Bernoulli thinning of the base reads (per fragment for paired-end) | ENCODE subsampling, as in `choose_ctl` and the pilot |
| ctlmix25, ctlmix50 | ChIP | replace a fraction of the ChIP reads with control reads at equal depth; labelled synthetic | the antibody-efficiency proxy of the t112 testbed |
| nodedup | accessibility: all; others: 10% sample | the ENCODE filter with `--no-dup-removal` | chip-seq-pipeline2 `filter` option |
| mapq0 | 10% sample | the ENCODE filter with `--mapq-thresh 0` (ATAC also `--multimapping 0`) | chip-seq-pipeline2 `filter` option |
| crop36, crop50 | all | keep a base read only if its 5' k-mer (k = 36 or 50) is uniquely mappable, by the Umap single-read mappability track for k = 36 or 50 on GRCh38; re-estimate fraglen by xcor on the kept reads | the Umap mappability tracks (Karimzadeh et al. 2018); ENCODE's own xcor step. With extended counts the 5' start and the extension do not depend on read length, so cropping changes a count only through the reads it makes non-unique. |
| pe2se | paired-end | from the unfiltered paired-end BAM, take both mates as independent single-end reads; apply the single-end ENCODE filter (MAPQ, `-F 1804`, no `-f 2`), single-end Picard dedup; extend by the single-end xcor fraglen | chip-seq-pipeline2 single-end `filter` and `xcor`; the EIC single-end reprocessing treated both ends as single-end reads |

**Emulation gates (PI condition, 2026-12-04).** crop36, crop50 and pe2se are emulations of FASTQ re-runs, so each must match the real FASTQ-built track before it is built at scale:

- References: the 83 crop rows and 49 single-end rows of `eic_v1_3` (on Fir and Nibi), and the pilot's 2 real paired-end-to-single-end realignments (ENCSR011CSR, ENCSR975GZA, on Solar).
- Pass rule, fixed before any result is seen: the emulated view and the real view differ by no more than the base view's two pseudoreplicate halves do, on (1) the genome-wide Pearson r of 25 bp counts and (2) the peak-height log2 ratio over the base's top 1% bins (the t133 metric).
- Known gaps: the crop emulation does not reproduce alignment changes other than uniqueness; the pe2se emulation keeps the paired-end MAPQ, which mate rescue can raise. The gate measures whether these gaps matter.
- A view that fails is dropped from the build and reported. Its rule is not tuned until it passes.

## 5. Inputs per measurement

| measurement | files downloaded |
|---|---|
| ENCODE, single-end, not accessibility, not in the 10% sample | the released filtered BAM |
| ENCODE, paired-end (pe2se) or accessibility (nodedup) or in the 10% sample | the released filtered BAM and the unfiltered BAM |
| EpiATLAS | the public `noseq.bam` (one file type) |

Before the cap, 4,520 of the 12,140 in-scope measurements are paired-end (37%) and 1,268 are accessibility. The catalogue step computes the exact download in bytes for the capped 5,420 before the canary.

## 6. Similarity groups and the split

- Groups come from the ontology: each cell type maps to its CL or Uberon id, and cell types that share a parent at a fixed depth form one group. The depth is chosen so that groups are not larger than a set maximum (agent's choice, logged with the group table). After the canary, a group whose members' signals correlate poorly is split; two groups whose members correlate highly are reported to the PI, not merged silently.
- The split is drawn on the capped catalogue, before any signal is built. Rules: SPEC section 6 (no donor or biosample leakage, a whole group in one split, per-covariate balance, enough tracks outside AlphaGenome 2's training set) and the two test sets (Test A groups, Test B tracks). Validation mirrors both.
- The split is frozen and committed (sha256 in the manifest) before the canary starts. Test measurements are built first.
