# Epi4D frozen split (epi4d_v1)

Drawn on 2026-12-04 by `python -m epi4d split` (`tools/epi4d/split.py`) from catalogue metadata only. No signal was read. Every number below comes from `configs/epi4d_v1/split.tsv`, `split_changes.tsv`, `groups.tsv`, `cell_types.tsv` and `balance.tsv`.

## What the split is

- **Test A** holds out whole similarity groups. It measures zero-shot imputation on cell types the model has never seen. It is the headline test.
- **Test B** holds out cell type x assay tracks inside training cell types, as the EIC did. Only this test can compare Avocado-type competitors.
- **Validation** mirrors both: `val_groups` holds out whole groups, `val_tracks` holds out tracks.
- Fractions: 10% of groups each for Test A and `val_groups`, by a hash of the group id; then 10% of the remaining non-control cells each for Test B and `val_tracks`, by a hash of the cell. A hash threshold gives about these fractions, not exactly them. A new group or cell gets its split from the same hash later, with no redraw.
- A cell type keeps at least 2 training assays. Control cells stay in training inside training cell types, because a control is an input.
- The salt search tried 20 salts and kept salt 4 (`epi4d_v1_split:4`), whose imbalance is 0.471. The imbalance of a draw is the largest standardized mean difference over covariates, levels and arms.

## Arms

| arm | groups | cell types | non-control cells | measurements | controls | outside AlphaGenome 2 (estimate) |
|---|---|---|---|---|---|---|
| train | 84 | 256 | 1535 | 3372 | 550 | 771 |
| test_a | 6 | 41 | 306 | 624 | 80 | 206 |
| val_groups | 12 | 24 | 191 | 350 | 38 | 73 |
| test_b | 58 | 123 | 181 | 359 | 0 | 92 |
| val_tracks | 61 | 132 | 185 | 342 | 0 | 78 |
| set_aside | | | | 374 | | |

Total: 5421 measurements = 5047 in an arm + 374 set aside. A cell type can sit in two arms (training tracks and Test B tracks).

## Set aside at the freeze

`split_changes.tsv` carries these rows. `split.tsv` gives their drawn arm; `catalogue.load` applies the change.

- 29 measurements have no build_spec row (decision A40).
- 345 measurements fall to the donor rule, from 43 donors. A donor whose measurements sit both in training and in a held-out group keeps its largest side, and its other measurements are set aside. By drawn arm: train 67, test_a 124, val_groups 143, test_b 6, val_tracks 5.
- 2 drawn cells stayed in training to keep a cell type at 2 training assays.

## AlphaGenome 2

Test A and Test B hold 298 measurements outside AlphaGenome 2's training set (Test A 206, Test B 92). A measurement counts as outside when it is an EpiATLAS record whose project is not ENCODE or NIH Roadmap; this is the rule of the t399 estimate (`AVAILABILITY.md` section 8), and it is an upper bound, because AlphaGenome 2's training list was not read. Over the whole survey, the t399 estimate counted 111,194 of 121,631 deduplicated read sets as outside.

## Similarity groups

106 groups hold 330 cell types (decision A29).

| cell types per group | groups |
|---|---|
| 1 | 64 |
| 2 | 11 |
| 3 | 10 |
| 4 | 3 |
| 5 | 3 |
| 6 | 3 |
| 7 | 2 |
| 11 | 2 |
| 13 | 1 |
| 14 | 1 |
| 16 | 1 |
| 17 | 2 |
| 18 | 2 |
| 20 | 1 |

Held-out groups:

| arm | group | name | cell types | measurements | kept after the donor rule |
|---|---|---|---|---|---|
| test_a | CL:0000236 | B cell | 18 | 286 | 276 |
| test_a | CL:0000624 | CD4-positive, alpha-beta T cell | 17 | 320 | 281 |
| test_a | EFO:0001203 | MCF-7 | 1 | 29 | 29 |
| test_a | EFO:0002782 | H54 | 1 | 4 | 4 |
| test_a | UBERON:0001043 | esophagus | 3 | 72 | 0 |
| test_a | UBERON:0002240 | spinal cord | 1 | 10 | 8 |
| test_a | UBERON:0016887 | entire extraembryonic component | 3 | 32 | 26 |
| val_groups | CL:0000056 | myoblast | 2 | 20 | 15 |
| val_groups | CL:0000084 | T cell | 7 | 121 | 105 |
| val_groups | CL:0000192 | smooth muscle cell | 1 | 13 | 0 |
| val_groups | CL:0000312 | keratinocyte | 2 | 53 | 33 |
| val_groups | CL:0002320 | connective tissue cell | 6 | 82 | 48 |
| val_groups | EFO:0001186 | 0001186 | 1 | 12 | 12 |
| val_groups | EFO:0002067 | K562 | 1 | 32 | 32 |
| val_groups | EFO:0002330 | SJSA1 | 1 | 9 | 9 |
| val_groups | EFO:0005718 | Ishikawa | 1 | 7 | 7 |
| val_groups | UBERON:0000995 | uterus | 1 | 24 | 1 |
| val_groups | UBERON:0001987 | placenta | 2 | 37 | 24 |
| val_groups | UBERON:0002107 | liver | 2 | 58 | 37 |
| val_groups | UBERON:0002371 | bone marrow | 1 | 30 | 27 |

- In test_a, the two largest groups (CL:0000624, CL:0000236) hold 557 of its 624 kept measurements (89%).
- In val_groups, the two largest groups (CL:0000084, CL:0002320) hold 153 of its 350 kept measurements (44%).

## Balance

`balance.tsv` has one row per covariate x level x arm. Each row compares a held-out arm with `train`. For depth (log10 of `depth_reads`, unknown left out) the value is the absolute difference of means over the pooled standard deviation. For each level of a categorical covariate with 20 or more training measurements it is |p_arm - p_train| / sqrt((p_arm (1 - p_arm) + p_train (1 - p_train)) / 2). Covariates: run type, read length bin, lab, source, assay class, platform, pipeline with its version, depth. Dedup is the same on every base view, so it is not a covariate. A common rule of thumb calls a value above 0.1 imbalanced and above 0.25 large.

Largest value per covariate and arm (level in brackets):

| covariate | test_a | val_groups | test_b | val_tracks |
|---|---|---|---|---|
| log10_depth | 0.041 (mean) | 0.071 (mean) | 0.118 (mean) | 0.082 (mean) |
| run_type | 0.383 (PE) | 0.123 (unknown) | 0.119 (PE) | 0.130 (SE) |
| rl_bin | 0.424 (76-100) | 0.376 (76-100) | 0.102 (<=36) | 0.160 (51-75) |
| lab | 0.331 (DEEP) | 0.309 (BLUEPRINT) | 0.193 (John Stamatoyannopoulos, UW) | 0.178 (CEEHRC_[CEMT]) |
| source | 0.184 (EpiATLAS) | 0.041 (ENCODE) | 0.077 (EpiATLAS) | 0.054 (ENCODE) |
| assay_class | 0.145 (TF) | 0.160 (control) | 0.186 (accessibility) | 0.140 (accessibility) |
| platform | 0.360 (Illumina NextSeq 500) | 0.471 (Illumina HiSeq 2500) | 0.181 (Illumina Genome Analyzer IIx) | 0.199 (Illumina NovaSeq 6000) |
| pipeline | 0.423 (chip-seq-pipeline2 v1.8.0) | 0.333 (chip-seq-pipeline2 v1.8.1) | 0.131 (atac-seq-pipeline v1.10.0) | 0.151 (dnase-seq-pipeline v3.0.0) |

Every value above 0.25 (19 rows):

| covariate | level | arm | p or mean in arm | in train | value |
|---|---|---|---|---|---|
| platform | Illumina HiSeq 2500 | val_groups | 0.009 | 0.122 | 0.471 |
| rl_bin | 76-100 | test_a | 0.127 | 0.296 | 0.424 |
| pipeline | chip-seq-pipeline2 v1.8.0 | test_a | 0.269 | 0.107 | 0.423 |
| rl_bin | 51-75 | test_a | 0.346 | 0.168 | 0.418 |
| pipeline | chip-seq-pipeline2 v1.5.1 | test_a | 0.083 | 0.230 | 0.412 |
| run_type | PE | test_a | 0.478 | 0.294 | 0.383 |
| rl_bin | 76-100 | val_groups | 0.143 | 0.296 | 0.376 |
| platform | Illumina NextSeq 500 | test_a | 0.232 | 0.101 | 0.360 |
| pipeline | chip-seq-pipeline2 v1.8.1 | val_groups | 0.077 | 0.010 | 0.333 |
| lab | DEEP | test_a | 0.079 | 0.011 | 0.331 |
| lab | Bing Ren, UCSD | test_a | 0.000 | 0.051 | 0.328 |
| platform | Illumina HiSeq 2500 | test_a | 0.035 | 0.122 | 0.326 |
| lab | BLUEPRINT | val_groups | 0.037 | 0.119 | 0.309 |
| rl_bin | 37-50 | test_a | 0.255 | 0.138 | 0.298 |
| pipeline | chip-seq-pipeline2 v1.6.0 | val_groups | 0.089 | 0.022 | 0.293 |
| run_type | unknown | test_a | 0.032 | 0.103 | 0.285 |
| rl_bin | unknown | test_a | 0.032 | 0.103 | 0.285 |
| platform | Illumina Genome Analyzer IIx | test_a | 0.022 | 0.085 | 0.280 |
| rl_bin | 51-75 | val_groups | 0.274 | 0.168 | 0.259 |

Whole groups carry their labs, platforms and pipelines with them, so the group arms cannot match training on every level. The salt search picks the least imbalanced of 20 draws; it cannot remove imbalance that a group itself carries.

Imbalance of every salt tried: 0 0.579, 1 0.742, 2 0.677, 3 0.974, 4 0.471, 5 0.669, 6 0.621, 7 0.579, 8 0.786, 9 0.805, 10 0.902, 11 1.398, 12 0.499, 13 0.777, 14 1.092, 15 0.634, 16 0.497, 17 0.696, 18 0.919, 19 0.899.

## Checks

`python -m epi4d split-check --dir configs/epi4d_v1` recomputes the group, donor, component and track rules on the split after `split_changes.tsv`.
`(cd configs/epi4d_v1 && shasum -a 256 -c SPLIT_FROZEN.sha256)` checks the frozen files.
