# Epi4D frozen split (epi4d_v1)

Drawn on 2026-12-04 by `python -m epi4d split` (`tools/epi4d/split.py`) from catalogue metadata only. No signal was read. Every number below is computed from `configs/epi4d_v1/split.tsv`, `split_changes.tsv`, `groups.tsv`, `cell_types.tsv`, `measurements.tsv` and `balance.tsv`. The split follows PI decision rows 21 (donor-linked groups merge into one split unit) and 22 (a diverse Test A).

## Split sizes

| arm | measurements | cell types | split units | similarity groups | non-control cells | controls |
|---|---|---|---|---|---|---|
| train | 3939 | 288 | 5 | 66 | 1737 | 627 |
| test_a | 550 | 30 | 28 | 28 | 290 | 63 |
| val_groups | 117 | 12 | 12 | 12 | 72 | 20 |
| test_b | 383 | 136 | 3 | 49 | 188 | 0 |
| val_tracks | 403 | 151 | 4 | 54 | 208 | 0 |
| set_aside | 29 | | | | | |

Total: 5421 measurements = 5392 in an arm + 29 set aside (decision A40: no build_spec row). No measurement is set aside under a donor rule. A cell type of a training unit can sit in train, test_b and val_tracks at once, because those arms hold tracks, so the cell type and unit columns overlap.

## Split units

A split unit is a connected set of similarity groups: two groups are linked when they share a known donor or a read-set component. 106 groups form 45 units. A group arm holds whole units, so `unit_leak`, `donor_leak` and `component_leak` are 0 by construction.

- Test A targets 10% of the 5392 buildable measurements (539). A unit with more than 15% of that target (81 measurements) cannot enter a group arm and stays in train.
- 1 unit(s) exceed the cap and stay in train. The largest (CL:0000034) joins 62 groups and 281 cell types and holds 4637 measurements (86.0% of the buildable total). Donors with samples in many tissues (ENTEx and other ENCODE donors) link nearly every tissue and primary-cell group into it.
- The other 44 units hold 755 measurements (14.0%). Test A and `val_groups` are drawn from them only. Train keeps 88 of them, in 4 units.
- `val_groups` targets 2% of the buildable measurements (108), not 10%. Test A at 10% and `val_groups` at 10% would need 1078 measurements from a pool of 755.

## Test A units

| unit | lineage | cell types | measurements | share |
|---|---|---|---|---|
| UBERON:0000178 blood | hematopoietic | capillary blood, venous blood | 42 | 7.6% |
| EFO:0001086 A549 | epithelial | A549 | 40 | 7.3% |
| EFO:0002824 HCT116 | epithelial | HCT116 | 36 | 6.5% |
| EFO:0001187 HepG2 | epithelial | HepG2 | 33 | 6.0% |
| EFO:0002067 K562 | hematopoietic | K562 | 32 | 5.8% |
| EFO:0001203 MCF-7 | epithelial | MCF-7 | 29 | 5.3% |
| EFO:0003072 SK-N-SH | neural | SK-N-SH | 29 | 5.3% |
| EFO:0002791 HeLa-S3 | epithelial | HeLa-S3 | 27 | 4.9% |
| UBERON:0002371 bone marrow | hematopoietic | BLaER1 | 27 | 4.9% |
| CL:0000523 mononuclear cytotrophoblast cell | trophoblast | mononuclear cytotrophoblast cell | 21 | 3.8% |
| CL:0008036 extravillous trophoblast | trophoblast | extravillous trophoblast | 21 | 3.8% |
| CL:0000525 syncytiotrophoblast cell | trophoblast | syncytiotrophoblast cell | 20 | 3.6% |
| CL:0000988 hematopoietic cell | hematopoietic | KMS-11, hematopoietic cell | 19 | 3.5% |
| EFO:0001099 Caco-2 | epithelial | Caco-2 | 19 | 3.5% |
| UBERON:0001132 parathyroid gland | epithelial | parathyroid adenoma | 17 | 3.1% |
| EFO:0001221 NCI-H929 | hematopoietic | NCI-H929 | 15 | 2.7% |
| EFO:0002713 Panc1 | epithelial | Panc1 | 14 | 2.5% |
| EFO:0005907 OCI-LY1 | hematopoietic | OCI-LY1 | 13 | 2.4% |
| EFO:0006710 OCI-LY3 | hematopoietic | OCI-LY3 | 13 | 2.4% |
| EFO:0002860 SK-N-MC | neural | SK-N-MC | 12 | 2.2% |
| EFO:0006711 OCI-LY7 | hematopoietic | OCI-LY7 | 12 | 2.2% |
| EFO:0005715 WERI-Rb-1 | neural | WERI-Rb-1 | 11 | 2.0% |
| EFO:0002819 Calu3 | epithelial | Calu3 | 10 | 1.8% |
| EFO:0007598 HAP-1 | other | HAP-1 | 9 | 1.6% |
| EFO:0005236 NT2/D1 | neural | NT2/D1 | 8 | 1.5% |
| EFO:0007070 ACC112 | epithelial | ACC112 | 8 | 1.5% |
| EFO:0002234 MG63 | mesenchymal | MG63 | 7 | 1.3% |
| EFO:0002798 NB4 | hematopoietic | NB4 | 6 | 1.1% |
| total | 6 lineages | 30 | 550 | |

By lineage: epithelial 233 (42%), hematopoietic 179 (33%), trophoblast 62 (11%), neural 60 (11%), other 9 (2%), mesenchymal 7 (1%).

## val_groups units

| unit | lineage | cell types | measurements | share |
|---|---|---|---|---|
| EFO:0002847 PC-9 | epithelial | PC-9 | 15 | 12.8% |
| EFO:0009375 0009375 | epithelial | 184-hTERT | 14 | 12.0% |
| UBERON:0000029 lymph node | hematopoietic | lymph node | 13 | 11.1% |
| EFO:0001186 0001186 | epithelial | HepaRG | 12 | 10.3% |
| EFO:0002106 A673 | mesenchymal | A673 | 10 | 8.5% |
| EFO:0002793 HL-60 | hematopoietic | HL-60 | 10 | 8.5% |
| EFO:0005725 BE2C | neural | BE2C | 10 | 8.5% |
| EFO:0002330 SJSA1 | mesenchymal | SJSA1 | 9 | 7.7% |
| EFO:0005722 SJCRH30 | mesenchymal | SJCRH30 | 9 | 7.7% |
| EFO:0005718 Ishikawa | epithelial | Ishikawa | 7 | 6.0% |
| CL:0009004 retinal cell | epithelial | retinal pigment epithelial cell | 4 | 3.4% |
| EFO:0002782 H54 | neural | H54 | 4 | 3.4% |
| total | 4 lineages | 12 | 117 | |

By lineage: epithelial 52 (44%), mesenchymal 28 (24%), hematopoietic 23 (20%), neural 14 (12%).

## Draw rules

- A group arm needs at least 10 units, no unit over 15% of its measurements, at least 4 lineages, no lineage over 50%, and a size within 10% of its target.
- Lineage is a coarse cell-of-origin class (hematopoietic, epithelial, neural, mesenchymal, trophoblast, other), assigned by hand per group in `split.py` (`LINEAGE`), because `groups.tsv` and `cell_types.tsv` carry no lineage column. A cell line takes the lineage of its tumour or tissue of origin.
- For each of 20 salts, `val_groups` and then Test A take eligible units in the order of a hash of salt and unit id until each target is met; then the track draw runs. The search kept salt 4 (`epi4d_v1_split:4`), the valid draw with the smallest imbalance (0.591). Imbalance per salt (inf = a group arm failed its checks): 0 inf, 1 0.600, 2 0.722, 3 inf, 4 0.591, 5 inf, 6 0.655, 7 0.644, 8 0.641, 9 inf, 10 inf, 11 0.686, 12 0.825, 13 inf, 14 inf, 15 inf, 16 inf, 17 0.598, 18 0.640, 19 0.787.
- Test B and `val_tracks`: 10% each of the non-control cells of train-side cell types, by a hash of the cell. A cell type keeps at least 2 training assays; 1 drawn cells stayed in train for that.
- Determinism: the draw is a deterministic function of the unit table and the salt constant in code. It is not a function of one group id, because the constraints couple the units. A group added later that joins an existing unit inherits that unit's split; a new unit goes to train unless an appended `split_changes.tsv` row says otherwise.

## Balance values above 0.25

Each value compares a held-out arm with train: |difference| over the pooled standard deviation for log10 depth, and |p_arm - p_train| / sqrt((p_arm (1 - p_arm) + p_train (1 - p_train)) / 2) for each level of a categorical covariate with 20 or more training measurements. `balance.tsv` has all 214 rows. 37 rows are above 0.25.

| covariate | level | arm | p or mean in arm | in train | value |
|---|---|---|---|---|---|
| pipeline | chip-seq-pipeline2 v1.8.0 | val_groups | 0.000 | 0.149 | 0.591 |
| platform | Illumina NextSeq 500 | val_groups | 0.000 | 0.133 | 0.553 |
| run_type | mixed | val_groups | 0.162 | 0.015 | 0.538 |
| lab | Bradley Bernstein, Broad | val_groups | 0.179 | 0.407 | 0.515 |
| pipeline | chip-seq-pipeline2 ENCODE3 GRCh38 | val_groups | 0.000 | 0.108 | 0.492 |
| platform | Illumina HiSeq 2000;Illumina HiSeq 2500 | val_groups | 0.154 | 0.020 | 0.487 |
| run_type | unknown | val_groups | 0.000 | 0.102 | 0.475 |
| rl_bin | unknown | val_groups | 0.000 | 0.102 | 0.475 |
| run_type | SE | val_groups | 0.333 | 0.559 | 0.466 |
| platform | Illumina HiSeq 4000 | val_groups | 0.222 | 0.066 | 0.456 |
| platform | Illumina HiSeq 2500 | val_groups | 0.009 | 0.116 | 0.455 |
| lab | AMED-CREST | test_a | 0.107 | 0.011 | 0.414 |
| rl_bin | 101-150 | test_a | 0.105 | 0.013 | 0.400 |
| run_type | PE | val_groups | 0.504 | 0.325 | 0.370 |
| lab | Michael Snyder, Stanford | val_groups | 0.188 | 0.069 | 0.362 |
| log10_depth | mean | val_groups | 7.849 | 7.708 | 0.360 |
| lab | DEEP | val_groups | 0.103 | 0.019 | 0.356 |
| lab | NIH_Roadmap_Epigenomics | test_a | 0.000 | 0.058 | 0.352 |
| lab | NIH_Roadmap_Epigenomics | val_groups | 0.000 | 0.058 | 0.352 |
| run_type | mixed | test_a | 0.089 | 0.015 | 0.340 |
| lab | Bing Ren, UCSD | test_a | 0.000 | 0.048 | 0.317 |
| lab | Bing Ren, UCSD | val_groups | 0.000 | 0.048 | 0.317 |
| pipeline | chip-seq-pipeline2 v1.5.1 | val_groups | 0.342 | 0.203 | 0.316 |
| pipeline | chip-seq-pipeline2 v1.8.1 | test_a | 0.062 | 0.006 | 0.311 |
| platform | Illumina NextSeq 500 | test_a | 0.045 | 0.133 | 0.310 |
| platform | Illumina HiSeq 2000;Illumina HiSeq 2500 | test_a | 0.089 | 0.020 | 0.306 |
| pipeline | chip-seq-pipeline2 ENCODE3 GRCh38 | test_a | 0.033 | 0.108 | 0.297 |
| platform | Illumina Genome Analyzer | test_a | 0.129 | 0.046 | 0.295 |
| lab | Joseph Costello, UCSF | test_a | 0.000 | 0.042 | 0.295 |
| lab | Joseph Costello, UCSF | val_groups | 0.000 | 0.042 | 0.295 |
| run_type | unknown | test_a | 0.031 | 0.102 | 0.287 |
| rl_bin | unknown | test_a | 0.031 | 0.102 | 0.287 |
| pipeline | chip-seq-pipeline2 v1.8.0 | test_a | 0.062 | 0.149 | 0.285 |
| rl_bin | 101-150 | val_groups | 0.068 | 0.013 | 0.283 |
| pipeline | chip-seq-pipeline2 v1.6.1 | test_a | 0.175 | 0.082 | 0.280 |
| platform | Illumina Genome Analyzer | val_groups | 0.120 | 0.046 | 0.268 |
| lab | John Stamatoyannopoulos, UW | test_b | 0.057 | 0.134 | 0.262 |

Whole units carry their labs, sources and pipelines with them. The group arms are drawn from cell lines and a few primary-cell units, while train is mostly tissues and primary cells, so the group arms cannot match train on every level.

## Outside AlphaGenome 2

| arm | measurements outside AlphaGenome 2 (estimate) |
|---|---|
| train | 892 |
| test_a | 118 |
| val_groups | 39 |
| test_b | 94 |
| val_tracks | 98 |

A measurement counts as outside when it is an EpiATLAS record whose project is not ENCODE or NIH Roadmap. This is the rule of the t399 estimate (`AVAILABILITY.md` section 8). It is an upper bound, because AlphaGenome 2's training list was not read. Over the whole survey, the t399 estimate counted 111,194 of 121,631 deduplicated read sets as outside.

## Checks

`python -m epi4d split-check --dir configs/epi4d_v1` recomputes the group, unit, donor, component and track rules and the Test A and `val_groups` diversity checks on the split after `split_changes.tsv`. `(cd configs/epi4d_v1 && shasum -a 256 -c SPLIT_FROZEN.sha256)` checks the frozen files.
