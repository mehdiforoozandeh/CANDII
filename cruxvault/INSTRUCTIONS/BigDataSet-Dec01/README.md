# Epi4D: start here

Epi4D is a new training and evaluation data set for CANDI, our epigenome imputer. It has 330 cell types × 15 assays plus control, and 5,421 measurements. Every measurement comes from a released ENCODE or EpiATLAS BAM. From each BAM, the build makes several views. Each view changes one processing covariate (depth, read length, single-end versus paired-end, deduplication, mapping-quality filter). Epi4D has two test splits:
- **Split A (zero-shot):** whole cell types are held out.
- **Split B (EIC-format):** single cell type × assay cells are held out inside training cell types.

This folder is the contract for the build. Everything linked below is on branch `data-acquisition/t405-epi4d-build` (draft PR [#81](https://github.com/mehdiforoozandeh/CANDII/pull/81)). The spec branch, PR [#73](https://github.com/mehdiforoozandeh/CANDII/pull/73), is merged into it.

## Where it stands (2026-12-04)

- **Done:** the spec, the pilot on Solar, the 2-week plan, the catalogue, the similarity groups, the cluster setup on Solar and Nibi, the build code with tests, and a first split.
- **Under review:** the split. An adversarial audit found that Split A is not balanced. The options are on the last slide of the [splits deck](../../presentations/epi4d-splits/DECK.md).
- **Not started:** the data download, the canary run and the full build wave. Nothing will download before the split is approved.
- **Open technical item:** EpiATLAS p-value tracks did not reproduce at r ≥ 0.99. The likely cause is "noseq" BAMs, whose CIGAR strings make every read 1 bp long. A repair is built, and a rerun is on Solar ([diagnosis plan](../../results/t405/epiatlas_diag/PLAN.md)).

The live status is [run_state/STATE.md](run_state/STATE.md).

## Reading order

1. [BACKGROUND.md](BACKGROUND.md): the first decisions (2026-12-01 and 2026-12-02), what was already planned, and the fragment-extension check.
2. [SPEC.md](SPEC.md): what Epi4D must be: scope, views, split rules and gates.
3. [DECISIONS.md](DECISIONS.md): every decision, in order, with the options and the reason. It has two parts. The PI rows (1 to 24) are the decisions that the PI made. The A rows (A1 to A47) are the decisions made during the build. Read this file before you change anything.
4. [DESIGN.md](DESIGN.md): how the build works: stages, store layout and gates.
5. [PLAN.md](PLAN.md): the 2-week plan, the cost and the cluster assignment.
6. [HANDOFF_2026-12-04_epi4d-build.md](HANDOFF_2026-12-04_epi4d-build.md): the brief that started the build run, with its rules and stop conditions.

`INSTRUCTION.md` is an empty placeholder.

## Evidence and results

| topic | file |
|---|---|
| Data availability survey (ENCODE, EpiATLAS, ChIP-Atlas) | [results/t399/AVAILABILITY.md](../../results/t399/AVAILABILITY.md) |
| Pilot on Solar, and its gates | [results/t399/PILOT.md](../../results/t399/PILOT.md) |
| Build results index | [results/t405/README.md](../../results/t405/README.md) |
| Scope (the 5,421 measurements) | [results/t405/scope/SCOPE.md](../../results/t405/scope/SCOPE.md) |
| Input BAMs, sizes, checksums | [results/t405/inputs/INPUTS.md](../../results/t405/inputs/INPUTS.md) |
| Similarity groups (CL and Uberon ontologies) | [results/t405/groups/GROUPS.md](../../results/t405/groups/GROUPS.md) |
| The split as drawn | [results/t405/split/SPLIT.md](../../results/t405/split/SPLIT.md) |
| Split A balance report | [results/t405/split/SPLIT_A_BALANCE.md](../../results/t405/split/SPLIT_A_BALANCE.md) |
| Split B balance report | [results/t405/split/SPLIT_B_BALANCE.md](../../results/t405/split/SPLIT_B_BALANCE.md) |
| Adversarial audit (12 findings) | [results/t405/split/audit/audit.md](../../results/t405/split/audit/audit.md) |
| How other methods split their data | [results/t405/split/literature_splits.md](../../results/t405/split/literature_splits.md) |
| Emulation gates (our pipeline against released ENCODE tracks) | [results/t405/gates/GATES.md](../../results/t405/gates/GATES.md) |
| Cluster setup (Solar, Nibi) | [results/t405/setup/SETUP.md](../../results/t405/setup/SETUP.md) |
| EpiATLAS p-value diagnosis | [results/t405/epiatlas_diag/PLAN.md](../../results/t405/epiatlas_diag/PLAN.md) |
| Splits deck (13 slides; open `index.html` from a clone) | [presentations/epi4d-splits/](../../presentations/epi4d-splits/) |

## Experiment metadata

The tables in [metadata/](metadata/README.md) cover every experiment we considered. The first is the full survey of 139,020 experiments. The last is the 5,421 selected measurements, each with its split arm and processing covariates.

## How the build was run

- [orchestration/BUILD_PLAN.md](orchestration/BUILD_PLAN.md): the build plan in work chunks (C1 to C18). Each chunk has a brief, an acceptance test and a log of reviews and retries. It was kept outside git until now, and it is a snapshot from 2026-12-04.
- [orchestration/BUILDER_BRIEF.md](orchestration/BUILDER_BRIEF.md): the common brief given to every builder agent.
- [run_state/](run_state/): `STATE.md` (where we are), `JOBS.tsv` (every cluster job id, with purpose and status) and `LOG.md` (dated events).
- Crux tasks: [Epi4D spec and pilot](../../tasks/t399_epi4d_build_the_extended_dataset_ba.md), [2-week plan rewrite](../../tasks/t403_rewrite_the_epi4d_build_plan_to_fit.md), [Epi4D build](../../tasks/t405_epi4d_build_catalogue_similarity_gr.md).

## Code and configuration

| what | where |
|---|---|
| Build package: catalogue, scope, groups, split, reads, store, gates, verify | [tools/epi4d/](../../../tools/epi4d/) (run as `python -m tools.epi4d`) |
| Cluster job scripts and the submitter | [slurm/epi4d/](../../../slurm/epi4d/) |
| Frozen catalogue and split tables | [configs/epi4d_v1/](../../../configs/epi4d_v1/) |
| Per-cluster settings (Solar, Nibi) | [configs/epi4d/](../../../configs/epi4d/) |
| Tests | `tests/test_epi4d_*.py` and [tests/fixtures/epi4d/](../../../tests/fixtures/epi4d/) |
| Pilot code (Solar) | [results/t399/pilot/](../../results/t399/pilot/), [results/t399/scripts/](../../results/t399/scripts/) |

## Clusters and data

- **Solar** (SFU): node cs-venus-03 only, account compbio-lab, working directory `/localscratch/mfa76`. It ran the pilot and the smoke tests.
- **Nibi** (Alliance): the main build. The survey inputs are in `/project/def-maxwl/mforooz/epi4d/`.
- **Fir** (Alliance): emulation-gate references.
- **Data movement:** data never passes through a laptop. Data moves between clusters through Globus.
