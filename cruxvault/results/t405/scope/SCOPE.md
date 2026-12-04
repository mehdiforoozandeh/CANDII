# Epi4D scope tables (t405, chunk C1)

## What this is

`tools/epi4d/scope.py` moves the t399 recount (`cruxvault/results/t399/recount/recount.py`) into the repo.
It keeps the recount logic unchanged (decision rows 1, 2, A6, A12):

1. Select BAM rows of the 15 panel assays plus control, with one row per read-set component (the unit
   table's `component` value), sorted by source so that ENCODE is kept before EpiATLAS.
2. Keep the cell types with 3 or more non-control panel assays.
3. Keep at most 3 measurements per cell type x assay. The pick is greedy for covariate spread over the
   keys lab, run type, read length bin, donor and source, in that order. Ties go to the uid.

It writes `configs/epi4d_v1/measurements.tsv` (5,420 rows) and `configs/epi4d_v1/assays.tsv` (16 rows),
and `stage_counts.tsv` in this folder.

## Command

```bash
PYTHONPATH=tools /Users/mforooz/miniforge3/envs/candii/bin/python -m epi4d.scope \
    --survey-root <SURVEY> --out configs/epi4d_v1 --results cruxvault/results/t405/scope
```

`<SURVEY>` is the unit-table folder. The authoritative copy is Nibi
`/project/def-maxwl/mforooz/epi4d/survey_inputs/units/`. The run used the laptop copy, whose sha256 values
equal the Nibi copy (checked with `sha256sum` on Nibi, 2026-12-04). The command exits with `refuse:` when
an input differs from `configs/epi4d_v1/inputs_pin.tsv`. It asserts the counts below and that the kept uid
set equals `scope_capped.tsv` of the survey. It ran in 2.0 s wall on the laptop.

Pinned inputs (`configs/epi4d_v1/inputs_pin.tsv`):

| path | bytes | sha256 |
|---|---|---|
| `work/units.tsv` | 55947915 | `baad81abc9d4b21b983c78fa4fda766616222f3d98c1290a50d37cfd02c8e245` |
| `scope_capped.tsv` | 1648184 | `bb10b2b232dcd48b4fa2ccf02d5276c59bc5816fb5c99a2f80db77d066a00adf` |

## Counts (from `stage_counts.tsv`)

| stage | measurements |
|---|---|
| candidate (all candidate assays, one row per component) | 13,355 |
| panel (15 assays + control, one row per component) | 13,214 |
| cell types with 3+ panel assays | 12,140 |
| capped at 3 per cell type x assay | 5,420 |

The capped set has 330 cell types, 16 assays (15 + control) and 2,828 cell type x assay pairs. The cap
removes no pair. By source: ENCODE 3,895, EpiATLAS 1,525. By run type: SE 3,006, PE 1,748, mixed 139,
unknown 527. By assay class: broad histone 2,382, narrow histone 1,406, control 715, accessibility 557,
TF 360.

## Table conventions

- `measurement_id` is the uid with `|` replaced by `.`, plus `.pooled`; any character outside
  `[A-Za-z0-9._-]` becomes `_` (EpiATLAS uids hold a `:`). The ids are unique.
- `assay_class` follows `DESIGN.md` section 1: `narrow_histone` (H2AFZ, H3K27ac, H3K4me2, H3K4me3,
  H3K9ac, the ENCODE narrow marks), `broad_histone` (the other 6 marks), `TF` (CTCF, POLR2A),
  `accessibility` (ATAC-seq, DNase-seq), `control`.
- `read_length` is an integer string; a missing value is `unknown` (527 rows). A missing `donor` is
  `unknown` (244 rows).
- `assays.tsv` takes its values from the docstring of `cruxvault/results/t399/pilot/pilot_run.py` and
  `SPEC.md` section 4. ChIP-seq and control: MAPQ 30, multimapping 0, extension shift 0 and extsize
  `fraglen`. ATAC-seq: multimapping 4 (atac.wdl does not apply the MAPQ 30 threshold when multimapping
  is above 0), `chrM` filtered, Tn5 shift, shift -75 and extsize 150. DNase-seq: MAPQ 10, `chrM,chrEBV`
  filtered, shift -75 and extsize 150. `filter_chrs` is `none` when no chromosome is filtered.

## Reproducibility limit

The component dedup step (`sort_values("source").drop_duplicates("component")`) uses pandas' default
sort, which is not stable. 145 components have 2 or more BAM rows of the same source, and for those the
kept row depends on the row order of `units.tsv` and on the sort implementation. A probe on 2026-12-04
measured this. With a stable sort, the kept set differed from the 5,420 set in 113 uids (symmetric
difference), and the counts became 12,143 after the 3+ filter and 5,423 after the cap. With the rows of
`units.tsv` shuffled (seed 1), the set differed in 106 uids, and the counts became 12,142 and 5,422. The
counts move because some components hold rows of different cell types. The 5,420 set is
therefore reproducible only from the pinned `units.tsv` bytes with the same sort code. The run used
pandas 2.2.3 and numpy 1.26.4. The plan requires the recount logic unchanged, so the code keeps the
unstable sort.
