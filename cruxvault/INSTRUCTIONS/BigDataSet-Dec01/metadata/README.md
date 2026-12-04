# Epi4D experiment metadata

This folder holds the metadata of every experiment we considered for Epi4D. The data run from the full survey down to the 5,421 selected measurements. Each file is one stage of the selection. No reads or signal are here.

| file | stage | rows |
|---|---|---|
| `1_survey_all_experiments.tsv.gz` | Every experiment surveyed: ENCODE, EpiATLAS (IHEC) and ChIP-Atlas (GEO/SRA) | 139,020 |
| `2_scope_before_cap.tsv.gz` | The PI's 15-assay panel plus control, released BAMs, cell types with 3 or more panel assays | 12,140 |
| `3_epi4d_selected_measurements.tsv` | Epi4D: at most 3 measurements per cell type × assay, with split arm and build covariates | 5,421 |
| `4_epi4d_cell_types.tsv` | The 330 Epi4D cell types, with ontology id and similarity group | 330 |

## The selection

| stage | cell types | assays | measurements |
|---|---|---|---|
| all candidate assays, released BAMs | 643 | 37 + control | 13,355 |
| the PI's panel, released BAMs | 646 | 15 + control | 13,214 |
| panel, cell types with 3 or more panel assays | 330 | 15 + control | 12,140 |
| the same, at most 3 measurements per cell type × assay | 330 | 15 + control | 5,420 |

The stage counts come from the scope table in `../DECISIONS.md`. The final row in file 3 has 5,421 measurements. Of those, 5,392 are in the build. The other 29 were set aside by a catalogue rule (decision A40).

In file 1, a `source` value tells where an experiment comes from: ENCODE 12,301, EpiATLAS 7,764, ChIP-Atlas 118,955. The `status` column tells whether a released hg38 BAM exists (`bam`). Only ENCODE and EpiATLAS experiments with `status = bam` are eligible for Epi4D. ChIP-Atlas was surveyed for coverage only.

## Columns of file 3 that matter most

- `split`: the final arm. The values are `train`, `test_a`, `val_groups` (Split A, zero-shot), `test_b`, `val_tracks` (Split B, EIC-format) and `set_aside`.
- `split_drawn`, `set_aside_reason`: the arm before the donor rule and the catalogue rule, and the reason a track was set aside.
- `run_type`, `read_length`, `rl_bin`, `lab`, `platform`, `depth_reads`, `pipeline`, `base_source`: the processing covariates that the balance audit checks.
- `group_id`: the similarity group (from the CL and Uberon ontologies). Split A holds out whole groups.
- `component`: the read-set component. Experiments that share reads share a component and stay in one arm.
- `views`: the augmentation views that the build makes for this measurement.

## Provenance

- File 1 is `work/units.tsv`, and file 2 is `scope_precap.tsv`. Both are in Nibi `/project/def-maxwl/mforooz/epi4d/survey_inputs/units/`. They were compressed without other change. The sha256 values of the uncompressed files are `baad81ab…c8e245` (file 1) and `a82f4783…909d4309` (file 2). File 1 matches `configs/epi4d_v1/inputs_pin.tsv`.
- Files 3 and 4 are joins of `configs/epi4d_v1/` (`measurements.tsv`, `split.tsv` with `split_changes.tsv` applied, `build_spec.tsv`, `cell_types.tsv`) at branch commit b52e3024.
- The split is under review and is not final (see `../../../presentations/epi4d-splits/` and `../../../results/t405/split/`).
