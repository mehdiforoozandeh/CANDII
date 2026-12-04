---
title: Epi4D decision record
kind: decision log
created: 2026-12-04
spec: "[[SPEC]]"
design: "[[DESIGN]]"
plan: "[[PLAN]]"
---

# Epi4D decision record

The PI walked these forks on 2026-12-04, one question at a time, after the PI ruling of 2026-12-03 capped all Epi4D data preparation at 2 weeks of wall time. Each row gives the choice, the options that were offered, and the reason. Rows marked "agent" are implementation choices that I made and logged; the PI can reverse any row.

Sizes use the CAM system: cell types, assay types, measurements. All counts come from the availability survey (`cruxvault/results/t399/`, unit table `work/units.tsv`), restricted to released BAMs, with one measurement per read set (records that share reads count once).

## Size after the decisions

| stage | cell types | assays | measurements |
|---|---|---|---|
| all candidate assays, released BAMs | 643 | 37 + control | 13,355 |
| the PI's panel, released BAMs | 646 | 15 + control | 13,214 |
| panel, cell types with 3 or more panel assays | 330 | 15 + control | 12,140 |
| the same, at most 3 measurements per cell type x assay | **330** | **15 + control** | **5,420** |

Arithmetic of the cap: 2,828 cell type x assay pairs; 12,140 measurements before the cap; 5,420 after (a 55% cut). Most of the removed measurements are extra Blueprint donors in EpiATLAS (for example, 171 classical-monocyte H3K27ac measurements become 3) and K562 controls (276 become 3).

## Decisions (PI, 2026-12-04)

| # | fork | choice | options offered | reason |
|---|---|---|---|---|
| 1 | cell-type scope | cell types with 3 or more panel assays (330) | 3+, 5+ (290), 8+ (139), all (644) | Keeps the most cell-type diversity for about 3% more measurements than 5+. |
| 2 | redundancy cap | at most 3 measurements per cell type x assay; the kept ones are picked greedily for covariate spread (lab first, then run type, read length, donor, source) | cap 1, 2, 3, none | Correction learns from several measurements of one cell type x assay; 3 keeps that ladder and cuts 55% of the work. The PI reopened this fork once and kept cap 3. |
| 3 | views on every measurement | depth ladder (50%, 25%, 10%), pseudoreplicate halves, control mixing (25%, 50%; ChIP only) | cheap views on all and filter views on a sample; every view on all; base and halves only on all | The cheap views come from the base reads in minutes; nodedup and mapq0 each need an extra filter and Picard pass. |
| 4 | views on a sample | nodedup and mapq0 on a stratified 10% sample (about 540 measurements) | (as row 3) | Enough to teach these two covariates at about one tenth of their cost. |
| 5 | extra views | (a) read-length crop emulation at 36 and 50 bp on every measurement; (b) paired-end to single-end emulation on every paired-end measurement; (c) nodedup on every accessibility measurement | the three above, and fragment-length perturbation (not chosen) | In the knob ranking (`cruxvault/results/t133/ranking.tsv`, 192 base-to-arm pairs), depth, the antibody-efficiency proxy (control mixing), the 36 bp crop, MAPQ 0 and run type are the strongest covariates; dedup is second for DNase. The EIC failed on the single-end vs paired-end imbalance. |
| 6 | PI constraints on the views | every view follows an established protocol (no new method where one exists); each emulated view must pass a gate against real FASTQ-built EIC rows before it scales; cost estimates must not be badly wrong | (PI condition) | Methodological defensibility, and a budget that holds. |
| 7 | ENCODE base-view source | ENCODE's released filtered BAM, on condition that our ENCODE filter reproduces ENCODE's filtered read count exactly on the pilot, per pipeline version | released filtered BAM; our filter on the unfiltered BAM | It is ENCODE's own output, it skips one filter pass, and it cuts the download by about a third (46.5 vs 70.4 TB over all ENCODE). Unfiltered BAMs are downloaded only where a view needs them: the 10% sample, accessibility (nodedup), and paired-end measurements (pe2se emulation; `DESIGN.md` section 5). |
| 8 | EpiATLAS processing | the assay's ENCODE filter and every agreed view, applied to the public `noseq.bam`; aligner and centre are recorded as covariates and gated as their own stratum | ENCODE filters on noseq; the cap prefers ENCODE; exclude EpiATLAS | Non-ENCODE labs and primary cells at no alignment cost; the pilot ran 4 IHEC files end to end. |
| 9 | ChIP-Atlas | none in this build; its candidates stay in the catalogue | none; a targeted set of about 200 now | Every ChIP-Atlas track needs FASTQ alignment (median 13.4 h per product), which the PI deferred. |
| 10 | reproduction gates | a stratified sample: at least 2 measurements per assay x source x pipeline version (about 110) | stratified sample; every measurement | The gates were 39% of pilot job-hours (64 of 164); gate (b) had 0 differing bins on every track checked. A failure blocks only its stratum. |
| 11 | compute placement | Fir, Nibi and Solar at once; each cluster downloads its own share; outputs consolidate on Nibi `/scratch` | 3 clusters; Fir and Nibi; Solar only | Parallel downloads remove the single-stream bottleneck; Solar alone breaks the 2-week cap. |
| 12 | rollout | a canary of about 100 measurements over every stratum, then one wave, dense cell types first; a cost overrun above 1.5x pauses the wave for the PI | canary then one wave; gated phases | Phases serialize the clusters and lose days. |
| 13 | cell-type redundancy | keep all 330 cell types; ontology similarity groups (CL, Uberon; refined later by signal correlation) decide split membership and training sampling weight (inverse group size) | keep all with groups and reweighting; cap cell types per group; no grouping | Near-duplicate cell types add contrasts for the onion analysis; groups control the bias and the split leakage; a dropped cell type needs a rebuild. |
| 14 | split timing | draw the split now from catalogue metadata; freeze the test set; build test tracks first | now; after the build | Every split rule needs only metadata; no signal is seen before the split. |
| 15 | test design | two test sets. Test A: whole similarity groups held out (zero-shot, the headline). Test B: held-out cell type x assay tracks inside training cell types (EIC-style, competitor-comparable) | both; groups only; EIC-style only | Zero-shot to new cell types is CANDI's claim; Avocado-type competitors need a trained cell embedding, so only Test B compares them. |
| 16 | scalability and release | each CAM axis (cell types, assays, views) can grow later without rebuilding what exists; Epi4D will be released and must be reproducible from public inputs | (PI requirement) | See `DESIGN.md` sections 2 and 3. |
| 17 | start | do not start building yet | (PI) | The PI reviews the written spec first. |

FASTQ-level work (single-end realignment, ChIP-Atlas alignment) stays deferred (PI, 2026-12-04).

## Agent decisions (logged, 2026-12-04)

| # | choice | options | reason |
|---|---|---|---|
| A1 | the validation set mirrors both test designs (held-out groups and held-out tracks) | mirror both; mirror Test B only | Model selection must see the same two regimes that are reported. |
| A2 | quote the panel figure (13,214) for Epi4D from now on, not the all-assay figure (13,355) | (reporting) | The 26 non-panel marks are out by the PI's ruling of 2026-12-02. |
| A3 | keep each measurement's filtered reads (base tagAlign) after the build, on cluster storage, then tar to nearline | keep; delete after counting | A new view or counting convention can then be built without a new download (`DESIGN.md` section 2). |
| A4 | keep run state in `BigDataSet-Dec01/run_state/` (STATE.md, JOBS.tsv, LOG.md), not a repo-root `.longrun/` | `.longrun/`; `run_state/` | The PI named `run_state/` in the foreman brief (2026-12-04); one home per meaning. |
| A5 | do the pilot close-out (collect, gate check, filtered-count comparison) with one Opus subagent that runs the Solar jobs and returns conclusions only | inline; one subagent | Keeps job logs out of the foreman context; the steps are sequential. |
| A6 | greedy cap of 3 implemented as written in row 2 (lab, then run type, read length, donor, source), ties broken by measurement uid; code will move into the catalogue step of the build branch | uid tie-break; random seed; file size | No greedy-cap code existed (old counts used a plain clip at 3, which gives the count but no pick); a uid tie-break is deterministic and reproducible from public inputs (row 16). |
| A7 | cost estimate uses the capped-set fractions (EpiATLAS 28.1%, paired-end 32.3%, accessibility 10.3%), not the pre-cap fractions PLAN.md section 1 used (40%, 37%, 10%) | capped; pre-cap | The work is on the capped set; recount 2026-12-04. |
| A8 | base view source per pipeline version: ENCODE released filtered BAM for every ChIP-seq and ATAC-seq version in the pilot (v1.4.0 to v1.9.1, 50 of 50 replicates exact); our filter on the unfiltered BAM for DNase-seq (v3.0.0-alpha.2, 0 of 2 exact) and for any version absent from the pilot until a canary replicate matches | as chosen; our filter everywhere | Applies PI row 7 to the measured counts (`results/t399/pilot/closeout/filtered_counts_vs_encode.tsv`). |
| A9 | convert `results/t399/` to the runall contract (AGENTS.md section 4.11) so PILOT.md, the pilot code and the close-out evidence can be committed | convert; commit only PILOT.md with a gitignore exception | The folder is gitignored and was never committed; the contract is the repo rule for tracked results. |
| A10 | pilot cost is quoted as measured by collect.py (280.65 job-h), replacing the hand tally (164 job-h); production per measurement uses capped-set fractions (1.49 to 1.56 job-h) | (reporting) | The handoff asked for collect.py numbers; the hand tally missed the failed jobs and the 12/03 builds. |

## Decisions after the pilot close-out (PI, 2026-12-04)

| # | fork | choice | options offered | reason |
|---|---|---|---|---|
| 18 | start | go: day 1 setup, then the canary of about 100 measurements and the PI checkpoint (supersedes row 17) | go; go metadata only; not yet | Every ENCODE gate passed; measured cost 8,080 to 8,450 job-h fits the plan. |
| 19 | EpiATLAS stratum after its gate (a) miss (r 0.944 to 0.978; gate (b) exact) | keep it in the canary; diagnose the p-value scale gap on day 1 (about 20 job-h); drop it only if the cause is a convention error on our side | keep and diagnose; keep as is; drop EpiATLAS | The miss was expected from IHEC's own pipeline; EpiATLAS is 1,525 of 5,420 measurements and holds the non-ENCODE labs and primary cells. |
| 20 | Solar-to-Nibi transfer | the PI approves one Duo push for an SSH master opened inside a job on cs-venus-03 at consolidation; rsync runs while that job lives | Duo master on node; Globus Connect Personal on Solar; Solar output stays separate | The plan assumed it; nothing to install. Nibi MFA refuses unattended ssh from Solar (job 497156). |

## Agent decisions after the go (2026-12-04)

| # | choice | options | reason |
|---|---|---|---|
| A11 | the survey's raw metadata (568 MB) and work tables (112 MB) and the recount inputs, now only in laptop session scratchpads under /private/tmp, are copied to Nibi `/project/def-maxwl/mforooz/epi4d/survey_inputs/` | Nibi /project; Fir /project (Fir refuses sessions); leave in /private/tmp | /private/tmp is purged on reboot; these are metadata, not datasets; row 16 requires reproducibility. |
| A12 | the recount's unit table is authoritative for the catalogue | recount table; survey table | Both give identical counts at every stage (13,355 / 13,214 / 12,140 / 5,420) and an identical dedup partition; they differ only in 3 component labels. |
| A13 | build task is t405 (crux gave t404, which PR 80's branch already uses); branch `data-acquisition/t405-epi4d-build` cut from the spec branch (PR 73, unmerged), in worktree `.orchestrate-wt/CANDII/t405-build`; run state lives on this branch from now on | cut from spec branch; cut from origin/main | The build needs the spec, pilot code and decisions that only the spec branch holds; a fresh-main branch would lack them. Exception to "a branch starts at fresh origin/main", logged. |
| A14 | build code in `tools/epi4d/` (torch-free, python 3.11 on the clusters); catalogue tables in `configs/epi4d_v1/`; evidence in `cruxvault/results/t405/` | (planner, 2026-12-04) | Catalogue tables exceed the 1 MB cap on tracked results files; tools/ needs no torch import. |
| A15 | `cell_key` stays the unit table's normalized name, with the CL/Uberon id as a column; `pr1`/`pr2` are halves of the base view only; split, build spec and inputs are separate tables keyed by `measurement_id` | (planner) | Keeps the recount join exact; each CAM axis grows without rewriting the others (row 16). |
| A16 | merge origin/main into the build branch first (7 commits behind; it lacks the `ext=` count builder the pilot used); conflicts only in root DECISIONS.md and TASKHUB.md | merge; cherry-pick the builder | Global rule: merge origin/main as you go; never rebase. |
| A17 | the day-1 plan adds a 6-measurement parity smoke on Solar and Nibi (about 10 job-h) before the canary | smoke first; canary directly | A failed released-BAM parity on the smoke reverses A8 for about 10 job-h, before the canary spends about 500. |
| A18 | stop rule for download: total above 60 TB (1.5 x PLAN.md's 40 TB bound) goes to the PI. Known so far: 22.51 + 21.58 = 44.09 TB ENCODE before EpiATLAS | (planner) | PLAN.md section 1 said 30 to 40 TB; 44 TB already exceeds it, inside 1.5x. |
| A19 | plan-review rulings of 2026-12-04: halves for every view per DESIGN.md section 1 (base only for a view whose halves cost > 0.1 job-h, logged); 10% sample = 10% of all 5,420; EpiATLAS diagnosis capped at 20 job-h; no 56 GB count tier, pe2se 48 GB, prep 16 GB with one requeue at 32 GB; Solar reads only as cs-venus-03 jobs; cross-cluster parity by sha256 digest files; canary strata include aligner and centre; canary cost from its own view mix | as reviewed | Plan review findings; each restores a PI row or DESIGN/SPEC text, or follows the pilot's measured memory. |
| A20 | emulation gates use Fir's eic_v1_3 reference views when Fir reconnects, else a Nibi nearline restore of the EIC_REPRO BAMs run on a Nibi login node (cp/tar only; /nearline is not mounted on compute nodes); they do not block the canary base build | wait for Fir; restore; skip | Row 6 requires the gates before an emulated view scales; Fir is down. |
| A21 | EpiATLAS paired-end pe2se (521 measurements, `noseq.bam` already filtered): established method if one exists, gated as its own stratum; otherwise set aside with a reason and raised at the canary checkpoint | as stated | Row 5(b) applies to every paired-end measurement, but DESIGN section 4 assumes an unfiltered BAM. |
| A22 | the within-component duplicate pick uses a stable sort by source preference, then uid (order-independent); the capped count moves from 5,420 to 5,421 (55 measurements in, 54 out; 330 cell types unchanged; 2,829 pairs) | keep pandas' unstable sort (5,420, reproducible only from the exact bytes and library versions); deterministic tie-break | Row 16 requires reproducibility from public inputs; the old pick changed 106 to 113 uids under a row shuffle or a stable sort. A change of about 3 measurements is not a scope change. |
| A23 | core library conventions (builder of the core library): a verb runs `epi4d.<module>.main(argv)`, a `*-check` verb runs `check_main(argv)`; views.tsv `needs` uses `|` for one-of (`unfiltered|noseq`); every view carries halves pr1/pr2 by the ENCODE `encode_task_spr.py` method with a seed from the view id; accessibility = class accessibility or assay ATAC/DNase; `split_changes.tsv` is strict (old split must match); config runtime is apptainer or singularity | as stated | Implementation choices; one rule per concern; reproducible seeds (row 16). |
| A24 | the EpiATLAS diagnosis adds the arm that reruns MACS2 2.1.1 inside the ENCODE chip-seq-pipeline v1.1.4 image (the IHEC container's version), about 2.7 job-h, after the cluster-setup builder returns; total diagnosis about 11 job-h, under the 20 job-h cap | add it; skip it (a drop verdict stays provisional) | Without it, a drop of 1,525 EpiATLAS measurements rests on a provisional verdict. Leading suspect from metadata: fragment length (IHEC 185 and 190 bp; pilot 140 and 110 bp); read counts match within 0.011%. |
| A25 | the depth ladder is nested: depth50 = base thinned at 0.5, depth25 = depth50 thinned at 0.5, depth10 = depth25 thinned at 0.4, each with a seed from its view id | nested; independent thinning of base per view | Nested subsamples are the usual depth-ladder protocol (row 6: established protocol), and every shallower view is then a strict subset of the deeper one. |
| A26 | ctlmix applies only to assay classes narrow_histone, broad_histone and TF; an unknown class is an error | as stated; any non-accessibility, non-control class | A typo or a new class must fail loudly, not silently gain ChIP views. |
| A27 | accept the cluster-setup scripts on their test and on the outcome of their own setup jobs, without a separate code review (527 lines, mostly shell) | review now; judge by the jobs | The setup jobs exercise every line that matters (internet, runtime, env solve, download rate); a reviewer reading shell cannot see the cluster. |
| A28 | Solar runs singularity-ce 4.1.2 (no apptainer on cs-venus-03); the same image digest is pinned on both clusters, and a runtime difference with Nibi is recorded and checked by the parity smoke | force one runtime; pin the image and test parity | Ruling 17 asked for the same runtime; Solar has only singularity, so image identity plus the smoke's digest parity is the defensible substitute. |
| A29 | similarity groups anchor at the ENCODE cell slims (CL) and organ slims (Uberon): each cell type starts at its most specific slim ancestor; a group above 20 cell types splits one level down; cancer cell lines are groups of one under their EFO id; unmapped keys are groups of one. Result: 330 cell types in 106 groups (64 of one; largest fibroblast 20) | fixed ancestor depth with cap 12 (216 groups, 188 of one, mixed organs); slims with cap 12 or 16 (split CD4 T cells into 6 groups) | Shortest-path depth is uneven across ontology branches; the slims are ENCODE's own curated levels. The PI reviews the group table with the split (PLAN.md section 2 step 2). |
| A30 | accept the similarity-group code on its tests, two byte-identical reruns and the PI's own review of the group table at the split checkpoint, without a separate code review | review now; PI table review | The group table itself is what the PI reviews; a code review adds little to a deterministic, table-checked output. |
| A31 | crop emulation keeps a read when its 5' k-mer (k = 36 or 50) lies inside one interval of the Umap single-read mappability BED for that k; kept reads are cropped to k bp; the emulation gate decides whether the known gap (a non-unique k-mer covered by two overlapping unique k-mers is kept) matters | BED rule, gate decides; exact per-position Umap minimum-k files now (a new view version) | Umap is the established protocol (row 6); the exact rule costs a larger input and a recipe change before any evidence that the gap matters. |
