# Epi4D frozen split (epi4d_v1)

Drawn on 2026-12-04 by `python -m epi4d split` (`tools/epi4d/split.py`) from catalogue metadata only. No signal was read. Every number below is computed from `configs/epi4d_v1/split.tsv`, `split_changes.tsv`, `groups.tsv`, `cell_types.tsv`, `measurements.tsv` and `balance.tsv`. The split follows PI decision rows 22 (a diverse Test A) and 24 (track-level donor set-aside; read-set components keep groups together).

## Split sizes

| arm | measurements | cell types | split units | similarity groups | non-control cells | controls |
|---|---|---|---|---|---|---|
| train | 3337 | 246 | 55 | 55 | 1482 | 531 |
| test_a | 551 | 34 | 22 | 22 | 270 | 71 |
| val_groups | 533 | 39 | 28 | 28 | 287 | 70 |
| test_b | 375 | 137 | 44 | 44 | 197 | 0 |
| val_tracks | 363 | 121 | 41 | 41 | 176 | 0 |
| set_aside | 262 | | | | | |

Total: 5421 measurements = 5159 in an arm + 262 set aside (29 by decision A40, no build_spec row; 233 by the donor rule). Test A holds 10.2% and `val_groups` 9.9% of the 5392 buildable measurements. A cell type of a training unit can sit in train, test_b and val_tracks at once, because those arms hold tracks.

## Donor set-asides

A donor with live measurements on more than one side of {train, test_a, val_groups} keeps its largest side; its measurements on the other sides are set aside. The rule runs before the track draw, so test_b and val_tracks share donors with train by design. `donor_leak` is then 0.

- The chosen salt sets aside 233 measurements (imbalance 0.417). Over the 16 valid salts of 20, donor set-asides range 233 to 321 and imbalance 0.396 to 0.544. The search minimizes set-asides first, then imbalance.
- By the arm the measurement was drawn into: test_a 36, test_b 3, train 53, val_groups 139, val_tracks 2.

| donor | kept side | set aside, by drawn arm | set aside |
|---|---|---|---|
| ENCDO222AAA | train | test_a 10, val_groups 31 | 41 |
| ENCDO221AAA | train | test_a 5, val_groups 10 | 15 |
| ENCDO341XKY | val_groups | train 13 | 13 |
| ENCDO000AAW | train | test_a 11 | 11 |
| ENCDO150YZC | val_groups | train 10, val_tracks 1 | 11 |
| ENCDO190HXC | train | val_groups 11 | 11 |
| ENCDO336AAA | train | test_a 10 | 10 |
| 11-18 | train | val_groups 7 | 7 |
| 43_Hm03 | val_groups | train 7 | 7 |
| CEMT_35-38_pool | train | val_groups 7 | 7 |
| ENCDO119ASK | test_a | val_groups 7 | 7 |
| 14-17 | val_groups | test_b 3, train 2, val_tracks 1 | 6 |
| ENCDO028NGF | train | val_groups 6 | 6 |
| ENCDO424HVB | train | val_groups 6 | 6 |
| ENCDO463PIS | val_groups | train 6 | 6 |
| ENCDO478OMA | train | val_groups 6 | 6 |
| ENCDO651ROT | train | val_groups 6 | 6 |
| ENCDO976NED | train | val_groups 6 | 6 |
| ENCDO553CCA | train | val_groups 5 | 5 |
| ENCDO922TOC | train | val_groups 5 | 5 |
| ENCDO157PKH | val_groups | train 4 | 4 |
| ENCDO187BUH | train | val_groups 4 | 4 |
| ENCDO227AAA | test_a | train 4 | 4 |
| ENCDO271OUW | train | val_groups 4 | 4 |
| ENCDO836ICQ | train | val_groups 4 | 4 |
| ENCDO058AAA | train | val_groups 3 | 3 |
| C000S5 | val_groups | train 2 | 2 |
| ENCDO022PVU | train | val_groups 2 | 2 |
| ENCDO451RUA | train | val_groups 2 | 2 |
| ENCDO555CMC | test_a | train 1, val_groups 1 | 2 |
| ENCDO793LXB | train | val_groups 2 | 2 |
| C0010K | train | val_groups 1 | 1 |
| C0011I | val_groups | train 1 | 1 |
| CTL01 | val_groups | train 1 | 1 |
| ENCDO087TLK | test_a | val_groups 1 | 1 |
| ENCDO094AAA | val_groups | train 1 | 1 |
| ENCDO258PRN | train | val_groups 1 | 1 |
| ENCDO273TST | test_a | train 1 | 1 |
| ENCDO845WKR | train | val_groups 1 | 1 |

## Test A

By biosample class: primary cell or non-cancer line 254 (46%), cancer line 230 (42%), tissue 67 (12%). The class comes from `cell_types.tsv`: a cancer line has ontology_source cancer_line, a tissue has an UBERON ontology id, and the rest are primary cells or non-cancer lines, which the table cannot tell apart.

| unit | lineage | cell types | measurements | share |
|---|---|---|---|---|
| CL:0000842 (mononuclear leukocyte) | hematopoietic | lymphocyte of B lineage, mononuclear cell, mononuclear cell of bone marrow, peripheral blood mononuclear cell, plasma cell | 67 | 12.2% |
| UBERON:0000059 (large intestine) | epithelial | large intestine, mucosa of large intestine, mucosa of rectum | 54 | 9.8% |
| CL:0000451 (dendritic cell) | hematopoietic | conventional dendritic cell, dendritic cell, immature conventional dendritic cell, mature conventional dendritic cell | 51 | 9.3% |
| CL:0000115 (endothelial cell) | mesenchymal | brain microvascular endothelial cell, endothelial cell of umbilical vein | 43 | 7.8% |
| EFO:0001086 (A549) | epithelial | A549 | 40 | 7.3% |
| EFO:0001187 (HepG2) | epithelial | HepG2 | 33 | 6.0% |
| EFO:0002067 (K562) | hematopoietic | K562 | 32 | 5.8% |
| EFO:0003072 (SK-N-SH) | neural | SK-N-SH | 29 | 5.3% |
| CL:0000048 (multi fate stem cell) | stem and progenitor | mesenchymal stem cell, mesenchymal stem cell of the bone marrow | 27 | 4.9% |
| CL:0008036 (extravillous trophoblast) | trophoblast | extravillous trophoblast | 21 | 3.8% |
| CL:0000988 (hematopoietic cell) | hematopoietic | KMS-11, hematopoietic cell | 19 | 3.4% |
| EFO:0001099 (Caco-2) | epithelial | Caco-2 | 19 | 3.4% |
| EFO:0002074 (PC-3) | epithelial | PC-3 | 15 | 2.7% |
| EFO:0002713 (Panc1) | epithelial | Panc1 | 14 | 2.5% |
| EFO:0009375 (0009375) | epithelial | 184-hTERT | 14 | 2.5% |
| EFO:0006710 (OCI-LY3) | hematopoietic | OCI-LY3 | 13 | 2.4% |
| UBERON:0000029 (lymph node) | hematopoietic | lymph node | 13 | 2.4% |
| EFO:0001186 (0001186) | epithelial | HepaRG | 12 | 2.2% |
| EFO:0002106 (A673) | mesenchymal | A673 | 10 | 1.8% |
| EFO:0007598 (HAP-1) | other | HAP-1 | 9 | 1.6% |
| EFO:0005236 (NT2/D1) | neural | NT2/D1 | 8 | 1.5% |
| EFO:0005726 (LNCaP clone FGC) | epithelial | LNCaP clone FGC | 8 | 1.5% |
| total | 7 lineages | 34 | 551 | |

By lineage: epithelial 209 (38%), hematopoietic 195 (35%), mesenchymal 53 (10%), neural 37 (7%), stem and progenitor 27 (5%), trophoblast 21 (4%), other 9 (2%).

## val_groups

| unit | lineage | cell types | measurements | share |
|---|---|---|---|---|
| CL:0000576 (monocyte) | hematopoietic | CD14-positive monocyte, CD14-positive, CD16-negative classical monocyte, monocyte | 59 | 11.1% |
| CL:0002320 (connective tissue cell) | mesenchymal | adipocyte, osteoblast, stromal cell, stromal cell of endometrium | 48 | 9.0% |
| CL:0000623 (natural killer cell) | hematopoietic | CD16-positive, CD56-dim natural killer cell, human, immature natural killer cell, natural killer cell | 44 | 8.3% |
| UBERON:0002108 (small intestine) | epithelial | duodenal mucosa, muscle layer of duodenum | 40 | 7.5% |
| EFO:0001203 (MCF-7) | epithelial | MCF-7 | 29 | 5.4% |
| UBERON:0002371 (bone marrow) | hematopoietic | BLaER1 | 27 | 5.1% |
| UBERON:0016887 (entire extraembryonic component) | trophoblast | amnion, chorion, chorion membrane | 26 | 4.9% |
| UBERON:0001013 (adipose tissue) | mesenchymal | subcutaneous abdominal adipose tissue | 23 | 4.3% |
| CL:0000523 (mononuclear cytotrophoblast cell) | trophoblast | mononuclear cytotrophoblast cell | 21 | 3.9% |
| CL:0002494 (cardiocyte) | mesenchymal | cardiac fibroblast, cardiac muscle cell | 21 | 3.9% |
| CL:0000525 (syncytiotrophoblast cell) | trophoblast | syncytiotrophoblast cell | 20 | 3.8% |
| UBERON:0001132 (parathyroid gland) | epithelial | parathyroid adenoma | 17 | 3.2% |
| CL:0000056 (myoblast) | mesenchymal | skeletal muscle myoblast | 15 | 2.8% |
| EFO:0001221 (NCI-H929) | hematopoietic | NCI-H929 | 15 | 2.8% |
| EFO:0002847 (PC-9) | epithelial | PC-9 | 15 | 2.8% |
| EFO:0006711 (OCI-LY7) | hematopoietic | OCI-LY7 | 12 | 2.3% |
| UBERON:0000483 (epithelium) | neural | germinal neuroepithelium | 12 | 2.3% |
| EFO:0005715 (WERI-Rb-1) | neural | WERI-Rb-1 | 11 | 2.1% |
| EFO:0002793 (HL-60) | hematopoietic | HL-60 | 10 | 1.9% |
| EFO:0002819 (Calu3) | epithelial | Calu3 | 10 | 1.9% |
| EFO:0002330 (SJSA1) | mesenchymal | SJSA1 | 9 | 1.7% |
| EFO:0005722 (SJCRH30) | mesenchymal | SJCRH30 | 9 | 1.7% |
| EFO:0007070 (ACC112) | epithelial | ACC112 | 8 | 1.5% |
| UBERON:0002240 (spinal cord) | neural | spinal cord | 8 | 1.5% |
| EFO:0002234 (MG63) | mesenchymal | MG63 | 7 | 1.3% |
| EFO:0005718 (Ishikawa) | epithelial | Ishikawa | 7 | 1.3% |
| EFO:0002798 (NB4) | hematopoietic | NB4 | 6 | 1.1% |
| CL:0009004 (retinal cell) | epithelial | retinal pigment epithelial cell | 4 | 0.8% |
| total | 5 lineages | 39 | 533 | |

By lineage: hematopoietic 173 (32%), mesenchymal 132 (25%), epithelial 130 (24%), trophoblast 67 (13%), neural 31 (6%).

## Split units and the draw

- A split unit is a connected set of similarity groups that share a read-set component. 106 groups form 106 units. Donors do not join groups (PI row 24); the donor rule above handles them.
- Test A and `val_groups` each target 10% of the 5392 buildable measurements (539). A unit is counted by what it is expected to keep after the donor rule: a measurement counts when its donor has at least as many measurements inside the unit as outside it, or no known donor.
- A unit may enter a group arm when it keeps at most 15% of the target (81 measurements) and at least 50% of its own measurements. 11 units (2433 measurements) are over the size cap and 31 units (1242 measurements) would lose over half to the donor rule; these stay in train (rule `unit_ineligible`).
- A group arm is valid when, on its live measurements, it has at least 10 units, no unit over 15%, at least 4 lineages, no lineage over 50%, and a size within 10% of its target.
- For each of 20 salts, Test A and then `val_groups` take eligible units in the order of a hash of salt and unit id until each target is met; then the donor rule and the track draw run. The search kept salt 15 (`epi4d_v1_split:15`). Per salt (valid, donor set-asides, imbalance): 0 invalid 263 0.426; 1 valid 321 0.531; 2 valid 298 0.544; 3 valid 286 0.407; 4 valid 279 0.484; 5 valid 244 0.479; 6 valid 311 0.414; 7 valid 278 0.495; 8 invalid 343 0.418; 9 valid 255 0.422; 10 valid 283 0.401; 11 invalid 236 0.443; 12 valid 237 0.407; 13 valid 264 0.474; 14 valid 295 0.396; 15 valid 233 0.417; 16 invalid 303 0.451; 17 valid 272 0.450; 18 valid 298 0.437; 19 valid 236 0.493.
- Test B and `val_tracks`: 10% each of the non-control cells of train-side cell types, by a hash of the cell. A cell type keeps at least 2 training assays; 5 drawn cells stayed in train for that.
- Determinism: the draw is a deterministic function of the unit table and the salt constant in code. It is not a function of one group id, because the constraints couple the units. A group added later that joins an existing unit inherits that unit's split; a new unit goes to train unless an appended `split_changes.tsv` row says otherwise.

## Balance values above 0.25

Each value compares a held-out arm with train: |difference| over the pooled standard deviation for log10 depth, and |p_arm - p_train| / sqrt((p_arm (1 - p_arm) + p_train (1 - p_train)) / 2) for each level of a categorical covariate with 20 or more training measurements. `balance.tsv` has all 212 rows; 19 are above 0.25.

| covariate | level | arm | p or mean in arm | in train | value |
|---|---|---|---|---|---|
| rl_bin | 37-50 | test_a | 0.298 | 0.130 | 0.417 |
| lab | AMED-CREST | val_groups | 0.098 | 0.007 | 0.412 |
| platform | Illumina NextSeq 500 | test_a | 0.031 | 0.138 | 0.394 |
| pipeline | chip-seq-pipeline2 v1.8.0 | test_a | 0.042 | 0.153 | 0.382 |
| rl_bin | 76-100 | test_a | 0.158 | 0.316 | 0.378 |
| lab | BLUEPRINT | test_a | 0.225 | 0.104 | 0.332 |
| lab | Bing Ren, UCSD | test_a | 0.000 | 0.051 | 0.328 |
| lab | Bing Ren, UCSD | val_groups | 0.000 | 0.051 | 0.328 |
| pipeline | chip-seq-pipeline2 v1.8.1 | val_groups | 0.066 | 0.006 | 0.323 |
| source | ENCODE | test_a | 0.590 | 0.737 | 0.314 |
| source | EpiATLAS | test_a | 0.410 | 0.263 | 0.314 |
| platform | unknown | test_a | 0.410 | 0.263 | 0.314 |
| pipeline | ihec-chipseq-container v1.1.4 | test_a | 0.410 | 0.263 | 0.314 |
| pipeline | chip-seq-pipeline2 v1.8.0 | val_groups | 0.058 | 0.153 | 0.313 |
| lab | Bradley Bernstein, Broad | test_a | 0.281 | 0.428 | 0.310 |
| rl_bin | 101-150 | val_groups | 0.079 | 0.014 | 0.309 |
| platform | Illumina NextSeq 500 | val_groups | 0.051 | 0.138 | 0.303 |
| rl_bin | 76-100 | val_groups | 0.191 | 0.316 | 0.289 |
| lab | DEEP | test_a | 0.073 | 0.015 | 0.286 |

## Outside AlphaGenome 2

| arm | measurements outside AlphaGenome 2 (estimate) |
|---|---|
| train | 696 |
| test_a | 206 |
| val_groups | 124 |
| test_b | 88 |
| val_tracks | 96 |

A measurement counts as outside when it is an EpiATLAS record whose project is not ENCODE or NIH Roadmap. This is the rule of the t399 estimate (`AVAILABILITY.md` section 8). It is an upper bound, because AlphaGenome 2's training list was not read. Over the whole survey, the t399 estimate counted 111,194 of 121,631 deduplicated read sets as outside.

## Checks

`python -m epi4d split-check --dir configs/epi4d_v1` recomputes the group, unit, donor, component and track rules and the Test A and `val_groups` diversity checks on the split after `split_changes.tsv`. `(cd configs/epi4d_v1 && shasum -a 256 -c SPLIT_FROZEN.sha256)` checks the frozen files.

## Lineage map

Hand-assigned in `split.py` (`LINEAGE`), because `groups.tsv` and `cell_types.tsv` carry no lineage column. A cell line takes the lineage of its tumour or tissue of origin; a tissue takes the lineage of its main compartment. Please check these.

| group | name | lineage | cell types | measurements |
|---|---|---|---|---|
| CL:0000066 | epithelial cell | epithelial | 18 | 229 |
| CL:0000312 | keratinocyte | epithelial | 2 | 52 |
| CL:0009004 | retinal cell | epithelial | 1 | 4 |
| EFO:0001086 | A549 | epithelial | 1 | 40 |
| EFO:0001099 | Caco-2 | epithelial | 1 | 19 |
| EFO:0001186 | 0001186 | epithelial | 1 | 12 |
| EFO:0001187 | HepG2 | epithelial | 1 | 33 |
| EFO:0001203 | MCF-7 | epithelial | 1 | 29 |
| EFO:0002074 | PC-3 | epithelial | 1 | 15 |
| EFO:0002713 | Panc1 | epithelial | 1 | 14 |
| EFO:0002791 | HeLa-S3 | epithelial | 1 | 27 |
| EFO:0002819 | Calu3 | epithelial | 1 | 10 |
| EFO:0002824 | HCT116 | epithelial | 1 | 36 |
| EFO:0002847 | PC-9 | epithelial | 1 | 15 |
| EFO:0005718 | Ishikawa | epithelial | 1 | 7 |
| EFO:0005726 | LNCaP clone FGC | epithelial | 1 | 8 |
| EFO:0007070 | ACC112 | epithelial | 1 | 8 |
| EFO:0009375 | 0009375 | epithelial | 1 | 14 |
| UBERON:0000059 | large intestine | epithelial | 3 | 54 |
| UBERON:0000310 | breast | epithelial | 1 | 27 |
| UBERON:0000945 | stomach | epithelial | 4 | 90 |
| UBERON:0000996 | vagina | epithelial | 1 | 20 |
| UBERON:0001043 | esophagus | epithelial | 3 | 72 |
| UBERON:0001132 | parathyroid gland | epithelial | 1 | 17 |
| UBERON:0001155 | colon | epithelial | 7 | 165 |
| UBERON:0001255 | urinary bladder | epithelial | 1 | 6 |
| UBERON:0001264 | pancreas | epithelial | 3 | 79 |
| UBERON:0002046 | thyroid gland | epithelial | 1 | 32 |
| UBERON:0002048 | lung | epithelial | 6 | 119 |
| UBERON:0002097 | skin of body | epithelial | 2 | 29 |
| UBERON:0002107 | liver | epithelial | 2 | 58 |
| UBERON:0002108 | small intestine | epithelial | 3 | 64 |
| UBERON:0002113 | kidney | epithelial | 2 | 53 |
| UBERON:0002367 | prostate gland | epithelial | 1 | 21 |
| UBERON:0002369 | adrenal gland | epithelial | 1 | 32 |
| CL:0000084 | T cell | hematopoietic | 7 | 120 |
| CL:0000236 | B cell | hematopoietic | 18 | 286 |
| CL:0000451 | dendritic cell | hematopoietic | 4 | 51 |
| CL:0000576 | monocyte | hematopoietic | 3 | 73 |
| CL:0000623 | natural killer cell | hematopoietic | 3 | 73 |
| CL:0000624 | CD4-positive, alpha-beta T cell | hematopoietic | 17 | 315 |
| CL:0000625 | CD8-positive, alpha-beta T cell | hematopoietic | 11 | 215 |
| CL:0000763 | myeloid cell | hematopoietic | 11 | 208 |
| CL:0000842 | mononuclear leukocyte | hematopoietic | 5 | 67 |
| CL:0000988 | hematopoietic cell | hematopoietic | 2 | 19 |
| EFO:0001221 | NCI-H929 | hematopoietic | 1 | 15 |
| EFO:0002067 | K562 | hematopoietic | 1 | 32 |
| EFO:0002793 | HL-60 | hematopoietic | 1 | 10 |
| EFO:0002798 | NB4 | hematopoietic | 1 | 6 |
| EFO:0005724 | MM.1S | hematopoietic | 1 | 14 |
| EFO:0005907 | OCI-LY1 | hematopoietic | 1 | 13 |
| EFO:0006710 | OCI-LY3 | hematopoietic | 1 | 13 |
| EFO:0006711 | OCI-LY7 | hematopoietic | 1 | 12 |
| NTR:0000662 | 0000662 | hematopoietic | 1 | 8 |
| UBERON:0000029 | lymph node | hematopoietic | 1 | 13 |
| UBERON:0000178 | blood | hematopoietic | 2 | 42 |
| UBERON:0001744 | lymphoid tissue | hematopoietic | 1 | 30 |
| UBERON:0002106 | spleen | hematopoietic | 1 | 33 |
| UBERON:0002370 | thymus | hematopoietic | 1 | 17 |
| UBERON:0002371 | bone marrow | hematopoietic | 1 | 27 |
| CL:0000056 | myoblast | mesenchymal | 2 | 20 |
| CL:0000057 | fibroblast | mesenchymal | 20 | 209 |
| CL:0000115 | endothelial cell | mesenchymal | 3 | 53 |
| CL:0000192 | smooth muscle cell | mesenchymal | 1 | 13 |
| CL:0002320 | connective tissue cell | mesenchymal | 6 | 82 |
| CL:0002372 | myotube | mesenchymal | 1 | 14 |
| CL:0002494 | cardiocyte | mesenchymal | 3 | 37 |
| EFO:0002106 | A673 | mesenchymal | 1 | 10 |
| EFO:0002234 | MG63 | mesenchymal | 1 | 7 |
| EFO:0002330 | SJSA1 | mesenchymal | 1 | 9 |
| EFO:0005722 | SJCRH30 | mesenchymal | 1 | 9 |
| UBERON:0000383 | musculature of body | mesenchymal | 5 | 71 |
| UBERON:0000948 | heart | mesenchymal | 6 | 115 |
| UBERON:0000992 | ovary | mesenchymal | 1 | 26 |
| UBERON:0000995 | uterus | mesenchymal | 1 | 24 |
| UBERON:0001013 | adipose tissue | mesenchymal | 2 | 32 |
| UBERON:0002101 | limb | mesenchymal | 2 | 42 |
| UBERON:0003509 | arterial blood vessel | mesenchymal | 5 | 89 |
| CL:0000148 | melanocyte | neural | 2 | 31 |
| CL:0002319 | neural cell | neural | 13 | 142 |
| EFO:0002782 | H54 | neural | 1 | 4 |
| EFO:0002860 | SK-N-MC | neural | 1 | 12 |
| EFO:0003072 | SK-N-SH | neural | 1 | 29 |
| EFO:0005236 | NT2/D1 | neural | 1 | 8 |
| EFO:0005715 | WERI-Rb-1 | neural | 1 | 11 |
| EFO:0005725 | BE2C | neural | 1 | 10 |
| UBERON:0000483 | epithelium | neural | 1 | 12 |
| UBERON:0000955 | brain | neural | 17 | 292 |
| UBERON:0001021 | nerve | neural | 1 | 30 |
| UBERON:0002240 | spinal cord | neural | 1 | 10 |
| EFO:0007598 | HAP-1 | other | 1 | 9 |
| UBERON:0000473 | testis | other | 1 | 20 |
| CL:0000034 | stem cell | stem and progenitor | 16 | 203 |
| CL:0000048 | multi fate stem cell | stem and progenitor | 4 | 53 |
| CL:0000221 | ectodermal cell | stem and progenitor | 1 | 7 |
| CL:0000222 | mesodermal cell | stem and progenitor | 1 | 10 |
| CL:0000223 | endodermal cell | stem and progenitor | 1 | 25 |
| CL:0000723 | somatic stem cell | stem and progenitor | 1 | 5 |
| CL:0011026 | progenitor cell | stem and progenitor | 14 | 191 |
| UBERON:0000922 | embryo | stem and progenitor | 3 | 49 |
| CL:0000351 | trophoblast cell | trophoblast | 1 | 14 |
| CL:0000523 | mononuclear cytotrophoblast cell | trophoblast | 1 | 21 |
| CL:0000525 | syncytiotrophoblast cell | trophoblast | 1 | 20 |
| CL:0008036 | extravillous trophoblast | trophoblast | 1 | 21 |
| UBERON:0001987 | placenta | trophoblast | 2 | 37 |
| UBERON:0016887 | entire extraembryonic component | trophoblast | 3 | 32 |

## Cell types per arm

Live measurements per cell type in each arm (set-asides left out).

### train

| cell type | lineage | class | measurements |
|---|---|---|---|
| adrenal gland | epithelial | tissue | 32 |
| thyroid gland | epithelial | tissue | 32 |
| transverse colon | epithelial | tissue | 32 |
| Peyer's patch | hematopoietic | tissue | 30 |
| body of pancreas | epithelial | tissue | 29 |
| foreskin keratinocyte | epithelial | primary cell or non-cancer line | 29 |
| HCT116 | epithelial | cancer line | 29 |
| heart left ventricle | mesenchymal | tissue | 29 |
| stimulated activated naive CD8-positive, alpha-beta T cell | hematopoietic | primary cell or non-cancer line | 27 |
| activated CD4-positive, alpha-beta T cell | hematopoietic | primary cell or non-cancer line | 26 |
| activated naive CD4-positive, alpha-beta T cell | hematopoietic | primary cell or non-cancer line | 26 |
| colonic mucosa | epithelial | tissue | 26 |
| esophagus muscularis mucosa | epithelial | tissue | 26 |
| esophagus squamous epithelium | epithelial | tissue | 26 |
| kidney | epithelial | tissue | 26 |
| naive thymus-derived CD4-positive, alpha-beta T cell | hematopoietic | primary cell or non-cancer line | 26 |
| upper lobe of left lung | epithelial | tissue | 26 |
| foreskin fibroblast | mesenchymal | primary cell or non-cancer line | 25 |
| hepatocyte | epithelial | primary cell or non-cancer line | 25 |
| right lobe of liver | epithelial | tissue | 25 |
| brain | neural | tissue | 24 |
| gastrocnemius medialis | mesenchymal | tissue | 24 |
| H9 | stem and progenitor | primary cell or non-cancer line | 24 |
| spleen | hematopoietic | tissue | 24 |
| tibial nerve | neural | tissue | 24 |
| breast epithelium | epithelial | tissue | 23 |
| caudate nucleus | neural | tissue | 23 |
| CD4-positive, CD25-positive, alpha-beta regulatory T cell | hematopoietic | primary cell or non-cancer line | 23 |
| effector memory CD4-positive, alpha-beta T cell | hematopoietic | primary cell or non-cancer line | 23 |
| fibroblast of mammary gland | mesenchymal | primary cell or non-cancer line | 23 |
| naive thymus-derived CD8-positive, alpha-beta T cell | hematopoietic | primary cell or non-cancer line | 23 |
| ovary | mesenchymal | tissue | 23 |
| dorsolateral prefrontal cortex | neural | tissue | 22 |
| HeLa-S3 | epithelial | cancer line | 22 |
| temporal lobe | neural | tissue | 22 |
| B cell | hematopoietic | primary cell or non-cancer line | 21 |
| CD38-negative naive B cell | hematopoietic | primary cell or non-cancer line | 21 |
| endodermal cell | stem and progenitor | primary cell or non-cancer line | 21 |
| GM23338 | stem and progenitor | primary cell or non-cancer line | 21 |
| H1 | stem and progenitor | primary cell or non-cancer line | 21 |
| inflammatory macrophage | hematopoietic | primary cell or non-cancer line | 21 |
| keratinocyte | epithelial | primary cell or non-cancer line | 21 |
| left frontal lobe | neural | tissue | 21 |
| lung | epithelial | tissue | 21 |
| pancreas | epithelial | tissue | 21 |
| psoas muscle | mesenchymal | tissue | 21 |
| sigmoid colon | epithelial | tissue | 21 |
| activated naive CD8-positive, alpha-beta T cell | hematopoietic | primary cell or non-cancer line | 20 |
| effector memory CD8-positive, alpha-beta T cell | hematopoietic | primary cell or non-cancer line | 20 |
| liver | epithelial | tissue | 20 |
| mammary epithelial cell | epithelial | primary cell or non-cancer line | 20 |
| neural progenitor cell | stem and progenitor | primary cell or non-cancer line | 20 |
| right atrium auricular region | mesenchymal | tissue | 20 |
| stomach | epithelial | tissue | 20 |
| astrocyte | neural | primary cell or non-cancer line | 19 |
| foreskin melanocyte | neural | primary cell or non-cancer line | 19 |
| GM12878 | hematopoietic | primary cell or non-cancer line | 19 |
| layer of hippocampus | neural | tissue | 19 |
| T-helper 17 cell | hematopoietic | primary cell or non-cancer line | 19 |
| tibial artery | mesenchymal | tissue | 19 |
| vagina | epithelial | tissue | 19 |
| activated CD8-positive, alpha-beta T cell | hematopoietic | primary cell or non-cancer line | 18 |
| amygdala | neural | tissue | 18 |
| basal-myoepithelial cell of mammary gland | epithelial | primary cell or non-cancer line | 18 |
| capillary blood | hematopoietic | tissue | 18 |
| CD4-positive, alpha-beta memory T cell | hematopoietic | primary cell or non-cancer line | 18 |
| CD4-positive, alpha-beta T cell | hematopoietic | primary cell or non-cancer line | 18 |
| CD4-positive helper T cell | hematopoietic | primary cell or non-cancer line | 18 |
| CD8-positive, alpha-beta memory T cell | hematopoietic | primary cell or non-cancer line | 18 |
| CD8-positive, alpha-beta T cell | hematopoietic | primary cell or non-cancer line | 18 |
| central memory CD4-positive, alpha-beta T cell | hematopoietic | primary cell or non-cancer line | 18 |
| cingulate gyrus | neural | tissue | 18 |
| colon | epithelial | tissue | 18 |
| heart right ventricle | mesenchymal | tissue | 18 |
| IgD-negative memory B cell | hematopoietic | primary cell or non-cancer line | 18 |
| IMR-90 | mesenchymal | primary cell or non-cancer line | 18 |
| lower lobe of left lung | epithelial | tissue | 18 |
| MCF 10A | epithelial | primary cell or non-cancer line | 18 |
| neutrophilic metamyelocyte | stem and progenitor | primary cell or non-cancer line | 18 |
| neutrophilic myelocyte | stem and progenitor | primary cell or non-cancer line | 18 |
| precursor B cell | hematopoietic | primary cell or non-cancer line | 18 |
| segmented neutrophil of bone marrow | hematopoietic | primary cell or non-cancer line | 18 |
| skeletal muscle tissue | mesenchymal | tissue | 18 |
| T-cell | hematopoietic | primary cell or non-cancer line | 18 |
| testis | other | tissue | 18 |
| tonsil germinal center B cell | hematopoietic | primary cell or non-cancer line | 18 |
| uterus | mesenchymal | tissue | 18 |
| angular gyrus | neural | tissue | 17 |
| endocrine pancreas | epithelial | tissue | 17 |
| thymus | hematopoietic | tissue | 17 |
| bipolar neuron | neural | primary cell or non-cancer line | 16 |
| gastroesophageal sphincter | epithelial | tissue | 16 |
| naive B cell | hematopoietic | primary cell or non-cancer line | 16 |
| stomach smooth muscle | epithelial | tissue | 16 |
| ascending aorta | mesenchymal | tissue | 15 |
| band form neutrophil | hematopoietic | primary cell or non-cancer line | 15 |
| CD34-negative, CD41-positive, CD42-positive megakaryocyte cell | hematopoietic | primary cell or non-cancer line | 15 |
| cerebellum | neural | tissue | 15 |
| myeloid cell | hematopoietic | primary cell or non-cancer line | 15 |
| nephron | epithelial | tissue | 15 |
| neurosphere | stem and progenitor | primary cell or non-cancer line | 15 |
| placenta | trophoblast | tissue | 15 |
| prostate gland | epithelial | tissue | 15 |
| right frontal lobe | neural | tissue | 15 |
| venous blood | hematopoietic | tissue | 15 |
| erythroblast | stem and progenitor | primary cell or non-cancer line | 14 |
| esophagus | epithelial | tissue | 14 |
| fibroblast of breast | mesenchymal | primary cell or non-cancer line | 14 |
| fibroblast of lung | mesenchymal | primary cell or non-cancer line | 14 |
| macrophage | hematopoietic | primary cell or non-cancer line | 14 |
| stimulated activated naive B cell | hematopoietic | primary cell or non-cancer line | 14 |
| suprapubic skin | epithelial | tissue | 14 |
| thoracic aorta | mesenchymal | tissue | 14 |
| central memory CD8-positive, alpha-beta T cell | hematopoietic | primary cell or non-cancer line | 13 |
| common myeloid progenitor, CD34-positive | stem and progenitor | primary cell or non-cancer line | 13 |
| DND-41 | hematopoietic | primary cell or non-cancer line | 13 |
| double-positive, alpha-beta thymocyte | hematopoietic | primary cell or non-cancer line | 13 |
| MM.1S | hematopoietic | cancer line | 13 |
| mucosa of stomach | epithelial | tissue | 13 |
| neuronal stem cell | neural | primary cell or non-cancer line | 13 |
| activated CD4-positive, alpha-beta memory T cell | hematopoietic | primary cell or non-cancer line | 12 |
| activated T-cell | hematopoietic | primary cell or non-cancer line | 12 |
| alternatively activated macrophage | hematopoietic | primary cell or non-cancer line | 12 |
| aorta | mesenchymal | tissue | 12 |
| ascending colon | epithelial | tissue | 12 |
| chorionic villus | stem and progenitor | tissue | 12 |
| class switched memory B cell | hematopoietic | primary cell or non-cancer line | 12 |
| effector memory CD4-positive, alpha-beta T cell, terminally differentiated | hematopoietic | primary cell or non-cancer line | 12 |
| epithelial cell of endometrial gland | epithelial | primary cell or non-cancer line | 12 |
| fibroblast of dermis | mesenchymal | primary cell or non-cancer line | 12 |
| Karpas-422 | hematopoietic | primary cell or non-cancer line | 12 |
| lower leg skin | epithelial | tissue | 12 |
| mature neutrophil | hematopoietic | primary cell or non-cancer line | 12 |
| motor neuron | neural | primary cell or non-cancer line | 12 |
| muscle layer of colon | epithelial | tissue | 12 |
| myoepithelial cell of mammary gland | epithelial | primary cell or non-cancer line | 12 |
| neural stem cell | neural | primary cell or non-cancer line | 12 |
| neutrophil | hematopoietic | primary cell or non-cancer line | 12 |
| OCI-LY1 | hematopoietic | cancer line | 12 |
| osteoclast | hematopoietic | primary cell or non-cancer line | 12 |
| skeletal muscle satellite cell | stem and progenitor | primary cell or non-cancer line | 12 |
| trophoblast | stem and progenitor | tissue | 12 |
| activated B cell | hematopoietic | primary cell or non-cancer line | 11 |
| GM23248 | mesenchymal | primary cell or non-cancer line | 11 |
| left lung | epithelial | tissue | 11 |
| Loucy | hematopoietic | primary cell or non-cancer line | 11 |
| neural cell | neural | primary cell or non-cancer line | 11 |
| SU-DHL-6 | hematopoietic | primary cell or non-cancer line | 11 |
| UCSF-4 | stem and progenitor | primary cell or non-cancer line | 11 |
| activated T-helper 1 cell | hematopoietic | primary cell or non-cancer line | 10 |
| glutamatergic neuron | neural | primary cell or non-cancer line | 10 |
| heart | mesenchymal | tissue | 10 |
| HFFc6 | mesenchymal | primary cell or non-cancer line | 10 |
| mature eosinophil | hematopoietic | primary cell or non-cancer line | 10 |
| placental basal plate | trophoblast | tissue | 10 |
| SK-N-MC | neural | cancer line | 10 |
| smooth muscle cell | mesenchymal | primary cell or non-cancer line | 10 |
| stimulated activated effector memory CD8-positive, alpha-beta T cell | hematopoietic | primary cell or non-cancer line | 10 |
| substantia nigra | neural | tissue | 10 |
| activated CD8-positive, alpha-beta memory T cell | hematopoietic | primary cell or non-cancer line | 9 |
| BE2C | neural | cancer line | 9 |
| coronary artery | mesenchymal | tissue | 9 |
| DOHH2 | hematopoietic | primary cell or non-cancer line | 9 |
| iPS-20b | stem and progenitor | primary cell or non-cancer line | 9 |
| lower lobe of right lung | epithelial | tissue | 9 |
| memory B cell | hematopoietic | primary cell or non-cancer line | 9 |
| mucosa of descending colon | epithelial | tissue | 9 |
| naive T cell | hematopoietic | primary cell or non-cancer line | 9 |
| progenitor cell of endocrine pancreas | stem and progenitor | primary cell or non-cancer line | 9 |
| right cardiac atrium | mesenchymal | tissue | 9 |
| RWPE2 | epithelial | primary cell or non-cancer line | 9 |
| upper lobe of right lung | epithelial | tissue | 9 |
| WTC11 | mesenchymal | primary cell or non-cancer line | 9 |
| adult endothelial progenitor cell | stem and progenitor | primary cell or non-cancer line | 8 |
| HEK293 | epithelial | primary cell or non-cancer line | 8 |
| HUES64 | stem and progenitor | primary cell or non-cancer line | 8 |
| iPS DF 6.9 | stem and progenitor | primary cell or non-cancer line | 8 |
| left ventricle myocardium inferior | mesenchymal | tissue | 8 |
| mesendoderm | stem and progenitor | tissue | 8 |
| mesodermal cell | stem and progenitor | primary cell or non-cancer line | 8 |
| muscle of trunk | mesenchymal | tissue | 8 |
| T-helper 2 cell | hematopoietic | primary cell or non-cancer line | 8 |
| trophoblast cell | trophoblast | primary cell or non-cancer line | 8 |
| type B pancreatic cell | epithelial | primary cell or non-cancer line | 8 |
| activated T-helper 17 cell | hematopoietic | primary cell or non-cancer line | 7 |
| activated T-helper 2 cell | hematopoietic | primary cell or non-cancer line | 7 |
| colon epithelial cell | epithelial | primary cell or non-cancer line | 7 |
| induced pluripotent stem cell | stem and progenitor | primary cell or non-cancer line | 7 |
| iPS DF 19.11 | stem and progenitor | primary cell or non-cancer line | 7 |
| luminal epithelial cell of mammary gland | epithelial | primary cell or non-cancer line | 7 |
| megakaryocyte-erythroid progenitor cell | stem and progenitor | primary cell or non-cancer line | 7 |
| melanocyte | neural | primary cell or non-cancer line | 7 |
| muscle of leg | mesenchymal | tissue | 7 |
| nephron progenitor cell | stem and progenitor | primary cell or non-cancer line | 7 |
| rectal smooth muscle tissue | mesenchymal | tissue | 7 |
| Brodmann (1909) area 46 | neural | tissue | 6 |
| ectodermal cell | stem and progenitor | primary cell or non-cancer line | 6 |
| erythroid progenitor cell | stem and progenitor | primary cell or non-cancer line | 6 |
| germinal matrix | neural | tissue | 6 |
| HUES48 | stem and progenitor | primary cell or non-cancer line | 6 |
| HUES6 | stem and progenitor | primary cell or non-cancer line | 6 |
| kidney epithelial cell | epithelial | primary cell or non-cancer line | 6 |
| left temporal lobe | neural | tissue | 6 |
| neuron | neural | primary cell or non-cancer line | 6 |
| rectum smooth muscle tissue | mesenchymal | tissue | 6 |
| right temporal lobe | neural | tissue | 6 |
| T-helper 1 cell | hematopoietic | primary cell or non-cancer line | 6 |
| unswitched memory B cell | hematopoietic | primary cell or non-cancer line | 6 |
| WI38 | mesenchymal | primary cell or non-cancer line | 6 |
| AG04450 | mesenchymal | primary cell or non-cancer line | 5 |
| BJ | mesenchymal | primary cell or non-cancer line | 5 |
| CD34-positive, CD38-negative hematopoietic stem cell | stem and progenitor | primary cell or non-cancer line | 5 |
| ES-I3 | stem and progenitor | primary cell or non-cancer line | 5 |
| GM06990 | hematopoietic | primary cell or non-cancer line | 5 |
| iPS-15b | stem and progenitor | primary cell or non-cancer line | 5 |
| KOPT-K1 | hematopoietic | primary cell or non-cancer line | 5 |
| mammary gland epithelial cell | epithelial | primary cell or non-cancer line | 5 |
| mid-neurogenesis radial glial cells | neural | primary cell or non-cancer line | 5 |
| right occipital lobe | neural | tissue | 5 |
| stimulated activated memory B cell | hematopoietic | primary cell or non-cancer line | 5 |
| urinary bladder | epithelial | tissue | 5 |
| AG09319 | mesenchymal | primary cell or non-cancer line | 4 |
| bronchial epithelial cell | epithelial | primary cell or non-cancer line | 4 |
| CD34-positive, CD38-positive common myeloid progenitor OR CD34-positive, CD38-positive common lymphoid progenitor | stem and progenitor | primary cell or non-cancer line | 4 |
| choroid plexus epithelial cell | neural | primary cell or non-cancer line | 4 |
| epithelial cell of esophagus | epithelial | primary cell or non-cancer line | 4 |
| epithelial cell of proximal tubule | epithelial | primary cell or non-cancer line | 4 |
| fibroblast of pulmonary artery | mesenchymal | primary cell or non-cancer line | 4 |
| fibroblast of villous mesenchyme | mesenchymal | primary cell or non-cancer line | 4 |
| granulocyte monocyte progenitor cell | stem and progenitor | primary cell or non-cancer line | 4 |
| H7 | stem and progenitor | primary cell or non-cancer line | 4 |
| iPS-18a | stem and progenitor | primary cell or non-cancer line | 4 |
| AG04449 | mesenchymal | primary cell or non-cancer line | 3 |
| AG09309 | mesenchymal | primary cell or non-cancer line | 3 |
| AG10803 | mesenchymal | primary cell or non-cancer line | 3 |
| astrocyte of the spinal cord | neural | primary cell or non-cancer line | 3 |
| effector memory CD8-positive, alpha-beta T cell, terminally differentiated | hematopoietic | primary cell or non-cancer line | 3 |
| epithelial cell of prostate | epithelial | primary cell or non-cancer line | 3 |
| fibroblast of the aortic adventitia | mesenchymal | primary cell or non-cancer line | 3 |
| GM12864 | hematopoietic | primary cell or non-cancer line | 3 |
| GM12865 | hematopoietic | primary cell or non-cancer line | 3 |
| H54 | neural | cancer line | 3 |
| HFF-Myc | mesenchymal | primary cell or non-cancer line | 3 |
| neuroepithelial stem cell | stem and progenitor | primary cell or non-cancer line | 3 |
| radial glial cell | neural | primary cell or non-cancer line | 3 |
| RWPE1 | epithelial | primary cell or non-cancer line | 3 |

### test_a

| cell type | lineage | class | measurements |
|---|---|---|---|
| A549 | epithelial | cancer line | 40 |
| endothelial cell of umbilical vein | mesenchymal | primary cell or non-cancer line | 34 |
| HepG2 | epithelial | cancer line | 33 |
| K562 | hematopoietic | cancer line | 32 |
| SK-N-SH | neural | cancer line | 29 |
| mucosa of rectum | epithelial | tissue | 23 |
| peripheral blood mononuclear cell | hematopoietic | primary cell or non-cancer line | 23 |
| extravillous trophoblast | trophoblast | primary cell or non-cancer line | 21 |
| mucosa of large intestine | epithelial | tissue | 21 |
| plasma cell | hematopoietic | primary cell or non-cancer line | 21 |
| Caco-2 | epithelial | cancer line | 19 |
| immature conventional dendritic cell | hematopoietic | primary cell or non-cancer line | 19 |
| mature conventional dendritic cell | hematopoietic | primary cell or non-cancer line | 18 |
| PC-3 | epithelial | cancer line | 15 |
| 184-hTERT | epithelial | primary cell or non-cancer line | 14 |
| mesenchymal stem cell of the bone marrow | stem and progenitor | primary cell or non-cancer line | 14 |
| Panc1 | epithelial | cancer line | 14 |
| lymph node | hematopoietic | tissue | 13 |
| mesenchymal stem cell | stem and progenitor | primary cell or non-cancer line | 13 |
| OCI-LY3 | hematopoietic | cancer line | 13 |
| HepaRG | epithelial | primary cell or non-cancer line | 12 |
| KMS-11 | hematopoietic | primary cell or non-cancer line | 12 |
| lymphocyte of B lineage | hematopoietic | primary cell or non-cancer line | 11 |
| A673 | mesenchymal | cancer line | 10 |
| dendritic cell | hematopoietic | primary cell or non-cancer line | 10 |
| large intestine | epithelial | tissue | 10 |
| brain microvascular endothelial cell | mesenchymal | primary cell or non-cancer line | 9 |
| HAP-1 | other | cancer line | 9 |
| LNCaP clone FGC | epithelial | cancer line | 8 |
| NT2/D1 | neural | cancer line | 8 |
| hematopoietic cell | hematopoietic | primary cell or non-cancer line | 7 |
| mononuclear cell of bone marrow | hematopoietic | primary cell or non-cancer line | 7 |
| mononuclear cell | hematopoietic | primary cell or non-cancer line | 5 |
| conventional dendritic cell | hematopoietic | primary cell or non-cancer line | 4 |

### val_groups

| cell type | lineage | class | measurements |
|---|---|---|---|
| MCF-7 | epithelial | cancer line | 29 |
| BLaER1 | hematopoietic | tissue | 27 |
| subcutaneous abdominal adipose tissue | mesenchymal | tissue | 23 |
| CD16-positive, CD56-dim natural killer cell, human | hematopoietic | primary cell or non-cancer line | 21 |
| duodenal mucosa | epithelial | tissue | 21 |
| monocyte | hematopoietic | primary cell or non-cancer line | 21 |
| mononuclear cytotrophoblast cell | trophoblast | primary cell or non-cancer line | 21 |
| CD14-positive, CD16-negative classical monocyte | hematopoietic | primary cell or non-cancer line | 20 |
| syncytiotrophoblast cell | trophoblast | primary cell or non-cancer line | 20 |
| muscle layer of duodenum | epithelial | tissue | 19 |
| natural killer cell | hematopoietic | primary cell or non-cancer line | 19 |
| CD14-positive monocyte | hematopoietic | primary cell or non-cancer line | 18 |
| parathyroid adenoma | epithelial | tissue | 17 |
| NCI-H929 | hematopoietic | cancer line | 15 |
| PC-9 | epithelial | cancer line | 15 |
| skeletal muscle myoblast | mesenchymal | primary cell or non-cancer line | 15 |
| adipocyte | mesenchymal | primary cell or non-cancer line | 14 |
| stromal cell of endometrium | mesenchymal | primary cell or non-cancer line | 14 |
| amnion | trophoblast | tissue | 13 |
| cardiac muscle cell | mesenchymal | primary cell or non-cancer line | 13 |
| osteoblast | mesenchymal | primary cell or non-cancer line | 13 |
| germinal neuroepithelium | neural | tissue | 12 |
| OCI-LY7 | hematopoietic | cancer line | 12 |
| WERI-Rb-1 | neural | cancer line | 11 |
| Calu3 | epithelial | cancer line | 10 |
| HL-60 | hematopoietic | cancer line | 10 |
| SJCRH30 | mesenchymal | cancer line | 9 |
| SJSA1 | mesenchymal | cancer line | 9 |
| ACC112 | epithelial | cancer line | 8 |
| cardiac fibroblast | mesenchymal | primary cell or non-cancer line | 8 |
| spinal cord | neural | tissue | 8 |
| chorion | trophoblast | tissue | 7 |
| Ishikawa | epithelial | cancer line | 7 |
| MG63 | mesenchymal | cancer line | 7 |
| stromal cell | mesenchymal | primary cell or non-cancer line | 7 |
| chorion membrane | trophoblast | tissue | 6 |
| NB4 | hematopoietic | cancer line | 6 |
| immature natural killer cell | hematopoietic | primary cell or non-cancer line | 4 |
| retinal pigment epithelial cell | epithelial | primary cell or non-cancer line | 4 |

### test_b

| cell type | lineage | class | measurements |
|---|---|---|---|
| H1 | stem and progenitor | primary cell or non-cancer line | 10 |
| alternatively activated macrophage | hematopoietic | primary cell or non-cancer line | 9 |
| heart right ventricle | mesenchymal | tissue | 9 |
| sigmoid colon | epithelial | tissue | 9 |
| GM12878 | hematopoietic | primary cell or non-cancer line | 7 |
| activated T-cell | hematopoietic | primary cell or non-cancer line | 6 |
| ascending colon | epithelial | tissue | 6 |
| CD8-positive, alpha-beta T cell | hematopoietic | primary cell or non-cancer line | 6 |
| fibroblast of breast | mesenchymal | primary cell or non-cancer line | 6 |
| gastroesophageal sphincter | epithelial | tissue | 6 |
| luminal epithelial cell of mammary gland | epithelial | primary cell or non-cancer line | 6 |
| nephron | epithelial | tissue | 6 |
| stomach | epithelial | tissue | 6 |
| tibial artery | mesenchymal | tissue | 6 |
| upper lobe of left lung | epithelial | tissue | 6 |
| venous blood | hematopoietic | tissue | 6 |
| foreskin melanocyte | neural | primary cell or non-cancer line | 5 |
| HCT116 | epithelial | cancer line | 5 |
| lung | epithelial | tissue | 5 |
| muscle layer of colon | epithelial | tissue | 5 |
| neural progenitor cell | stem and progenitor | primary cell or non-cancer line | 5 |
| adult endothelial progenitor cell | stem and progenitor | primary cell or non-cancer line | 4 |
| aorta | mesenchymal | tissue | 4 |
| breast epithelium | epithelial | tissue | 4 |
| left lung | epithelial | tissue | 4 |
| mature eosinophil | hematopoietic | primary cell or non-cancer line | 4 |
| thoracic aorta | mesenchymal | tissue | 4 |
| activated naive CD8-positive, alpha-beta T cell | hematopoietic | primary cell or non-cancer line | 3 |
| amygdala | neural | tissue | 3 |
| body of pancreas | epithelial | tissue | 3 |
| brain | neural | tissue | 3 |
| capillary blood | hematopoietic | tissue | 3 |
| CD34-positive, CD38-positive common myeloid progenitor OR CD34-positive, CD38-positive common lymphoid progenitor | stem and progenitor | primary cell or non-cancer line | 3 |
| CD4-positive helper T cell | hematopoietic | primary cell or non-cancer line | 3 |
| central memory CD4-positive, alpha-beta T cell | hematopoietic | primary cell or non-cancer line | 3 |
| cingulate gyrus | neural | tissue | 3 |
| effector memory CD8-positive, alpha-beta T cell | hematopoietic | primary cell or non-cancer line | 3 |
| H9 | stem and progenitor | primary cell or non-cancer line | 3 |
| heart left ventricle | mesenchymal | tissue | 3 |
| hepatocyte | epithelial | primary cell or non-cancer line | 3 |
| IgD-negative memory B cell | hematopoietic | primary cell or non-cancer line | 3 |
| inflammatory macrophage | hematopoietic | primary cell or non-cancer line | 3 |
| layer of hippocampus | neural | tissue | 3 |
| mature neutrophil | hematopoietic | primary cell or non-cancer line | 3 |
| naive B cell | hematopoietic | primary cell or non-cancer line | 3 |
| naive thymus-derived CD8-positive, alpha-beta T cell | hematopoietic | primary cell or non-cancer line | 3 |
| neurosphere | stem and progenitor | primary cell or non-cancer line | 3 |
| pancreas | epithelial | tissue | 3 |
| placenta | trophoblast | tissue | 3 |
| prostate gland | epithelial | tissue | 3 |
| right frontal lobe | neural | tissue | 3 |
| right lobe of liver | epithelial | tissue | 3 |
| segmented neutrophil of bone marrow | hematopoietic | primary cell or non-cancer line | 3 |
| skeletal muscle tissue | mesenchymal | tissue | 3 |
| spleen | hematopoietic | tissue | 3 |
| suprapubic skin | epithelial | tissue | 3 |
| T-cell | hematopoietic | primary cell or non-cancer line | 3 |
| T-helper 1 cell | hematopoietic | primary cell or non-cancer line | 3 |
| tibial nerve | neural | tissue | 3 |
| tonsil germinal center B cell | hematopoietic | primary cell or non-cancer line | 3 |
| trophoblast | stem and progenitor | tissue | 3 |
| activated CD4-positive, alpha-beta memory T cell | hematopoietic | primary cell or non-cancer line | 2 |
| activated CD8-positive, alpha-beta memory T cell | hematopoietic | primary cell or non-cancer line | 2 |
| AG04450 | mesenchymal | primary cell or non-cancer line | 2 |
| ascending aorta | mesenchymal | tissue | 2 |
| astrocyte | neural | primary cell or non-cancer line | 2 |
| bronchial epithelial cell | epithelial | primary cell or non-cancer line | 2 |
| CD34-positive, CD38-negative hematopoietic stem cell | stem and progenitor | primary cell or non-cancer line | 2 |
| coronary artery | mesenchymal | tissue | 2 |
| DOHH2 | hematopoietic | primary cell or non-cancer line | 2 |
| effector memory CD4-positive, alpha-beta T cell, terminally differentiated | hematopoietic | primary cell or non-cancer line | 2 |
| effector memory CD8-positive, alpha-beta T cell, terminally differentiated | hematopoietic | primary cell or non-cancer line | 2 |
| erythroblast | stem and progenitor | primary cell or non-cancer line | 2 |
| gastrocnemius medialis | mesenchymal | tissue | 2 |
| GM23248 | mesenchymal | primary cell or non-cancer line | 2 |
| GM23338 | stem and progenitor | primary cell or non-cancer line | 2 |
| HEK293 | epithelial | primary cell or non-cancer line | 2 |
| HUES48 | stem and progenitor | primary cell or non-cancer line | 2 |
| induced pluripotent stem cell | stem and progenitor | primary cell or non-cancer line | 2 |
| lower lobe of right lung | epithelial | tissue | 2 |
| mammary epithelial cell | epithelial | primary cell or non-cancer line | 2 |
| mesendoderm | stem and progenitor | tissue | 2 |
| mucosa of descending colon | epithelial | tissue | 2 |
| muscle of leg | mesenchymal | tissue | 2 |
| myoepithelial cell of mammary gland | epithelial | primary cell or non-cancer line | 2 |
| nephron progenitor cell | stem and progenitor | primary cell or non-cancer line | 2 |
| neuroepithelial stem cell | stem and progenitor | primary cell or non-cancer line | 2 |
| neuronal stem cell | neural | primary cell or non-cancer line | 2 |
| neutrophil | hematopoietic | primary cell or non-cancer line | 2 |
| neutrophilic myelocyte | stem and progenitor | primary cell or non-cancer line | 2 |
| radial glial cell | neural | primary cell or non-cancer line | 2 |
| right occipital lobe | neural | tissue | 2 |
| RWPE2 | epithelial | primary cell or non-cancer line | 2 |
| skeletal muscle satellite cell | stem and progenitor | primary cell or non-cancer line | 2 |
| substantia nigra | neural | tissue | 2 |
| testis | other | tissue | 2 |
| type B pancreatic cell | epithelial | primary cell or non-cancer line | 2 |
| UCSF-4 | stem and progenitor | primary cell or non-cancer line | 2 |
| WTC11 | mesenchymal | primary cell or non-cancer line | 2 |
| activated T-helper 17 cell | hematopoietic | primary cell or non-cancer line | 1 |
| AG09309 | mesenchymal | primary cell or non-cancer line | 1 |
| AG10803 | mesenchymal | primary cell or non-cancer line | 1 |
| astrocyte of the spinal cord | neural | primary cell or non-cancer line | 1 |
| B cell | hematopoietic | primary cell or non-cancer line | 1 |
| BE2C | neural | cancer line | 1 |
| bipolar neuron | neural | primary cell or non-cancer line | 1 |
| Brodmann (1909) area 46 | neural | tissue | 1 |
| CD4-positive, alpha-beta T cell | hematopoietic | primary cell or non-cancer line | 1 |
| colonic mucosa | epithelial | tissue | 1 |
| DND-41 | hematopoietic | primary cell or non-cancer line | 1 |
| endodermal cell | stem and progenitor | primary cell or non-cancer line | 1 |
| epithelial cell of prostate | epithelial | primary cell or non-cancer line | 1 |
| erythroid progenitor cell | stem and progenitor | primary cell or non-cancer line | 1 |
| fibroblast of the aortic adventitia | mesenchymal | primary cell or non-cancer line | 1 |
| glutamatergic neuron | neural | primary cell or non-cancer line | 1 |
| granulocyte monocyte progenitor cell | stem and progenitor | primary cell or non-cancer line | 1 |
| HeLa-S3 | epithelial | cancer line | 1 |
| HFF-Myc | mesenchymal | primary cell or non-cancer line | 1 |
| iPS-15b | stem and progenitor | primary cell or non-cancer line | 1 |
| iPS DF 19.11 | stem and progenitor | primary cell or non-cancer line | 1 |
| left temporal lobe | neural | tissue | 1 |
| mammary gland epithelial cell | epithelial | primary cell or non-cancer line | 1 |
| mesodermal cell | stem and progenitor | primary cell or non-cancer line | 1 |
| MM.1S | hematopoietic | cancer line | 1 |
| muscle of trunk | mesenchymal | tissue | 1 |
| neural cell | neural | primary cell or non-cancer line | 1 |
| placental basal plate | trophoblast | tissue | 1 |
| progenitor cell of endocrine pancreas | stem and progenitor | primary cell or non-cancer line | 1 |
| right atrium auricular region | mesenchymal | tissue | 1 |
| SK-N-MC | neural | cancer line | 1 |
| smooth muscle cell | mesenchymal | primary cell or non-cancer line | 1 |
| stimulated activated memory B cell | hematopoietic | primary cell or non-cancer line | 1 |
| T-helper 2 cell | hematopoietic | primary cell or non-cancer line | 1 |
| trophoblast cell | trophoblast | primary cell or non-cancer line | 1 |
| unswitched memory B cell | hematopoietic | primary cell or non-cancer line | 1 |
| urinary bladder | epithelial | tissue | 1 |
| vagina | epithelial | tissue | 1 |

### val_tracks

| cell type | lineage | class | measurements |
|---|---|---|---|
| naive T cell | hematopoietic | primary cell or non-cancer line | 12 |
| B cell | hematopoietic | primary cell or non-cancer line | 10 |
| activated T-cell | hematopoietic | primary cell or non-cancer line | 9 |
| class switched memory B cell | hematopoietic | primary cell or non-cancer line | 9 |
| common myeloid progenitor, CD34-positive | stem and progenitor | primary cell or non-cancer line | 9 |
| epithelial cell of endometrial gland | epithelial | primary cell or non-cancer line | 9 |
| fibroblast of lung | mesenchymal | primary cell or non-cancer line | 7 |
| liver | epithelial | tissue | 7 |
| band form neutrophil | hematopoietic | primary cell or non-cancer line | 6 |
| CD4-positive, alpha-beta memory T cell | hematopoietic | primary cell or non-cancer line | 6 |
| CD4-positive, alpha-beta T cell | hematopoietic | primary cell or non-cancer line | 6 |
| gastrocnemius medialis | mesenchymal | tissue | 6 |
| myeloid cell | hematopoietic | primary cell or non-cancer line | 6 |
| naive B cell | hematopoietic | primary cell or non-cancer line | 6 |
| pancreas | epithelial | tissue | 6 |
| spleen | hematopoietic | tissue | 6 |
| stomach | epithelial | tissue | 6 |
| uterus | mesenchymal | tissue | 6 |
| CD8-positive, alpha-beta memory T cell | hematopoietic | primary cell or non-cancer line | 5 |
| H1 | stem and progenitor | primary cell or non-cancer line | 5 |
| left lung | epithelial | tissue | 5 |
| T-cell | hematopoietic | primary cell or non-cancer line | 5 |
| trophoblast cell | trophoblast | primary cell or non-cancer line | 5 |
| gastroesophageal sphincter | epithelial | tissue | 4 |
| HeLa-S3 | epithelial | cancer line | 4 |
| neural progenitor cell | stem and progenitor | primary cell or non-cancer line | 4 |
| activated naive CD8-positive, alpha-beta T cell | hematopoietic | primary cell or non-cancer line | 3 |
| angular gyrus | neural | tissue | 3 |
| ascending colon | epithelial | tissue | 3 |
| astrocyte | neural | primary cell or non-cancer line | 3 |
| basal-myoepithelial cell of mammary gland | epithelial | primary cell or non-cancer line | 3 |
| central memory CD4-positive, alpha-beta T cell | hematopoietic | primary cell or non-cancer line | 3 |
| colon | epithelial | tissue | 3 |
| colon epithelial cell | epithelial | primary cell or non-cancer line | 3 |
| dorsolateral prefrontal cortex | neural | tissue | 3 |
| effector memory CD8-positive, alpha-beta T cell | hematopoietic | primary cell or non-cancer line | 3 |
| endodermal cell | stem and progenitor | primary cell or non-cancer line | 3 |
| esophagus muscularis mucosa | epithelial | tissue | 3 |
| esophagus squamous epithelium | epithelial | tissue | 3 |
| H9 | stem and progenitor | primary cell or non-cancer line | 3 |
| heart right ventricle | mesenchymal | tissue | 3 |
| kidney | epithelial | tissue | 3 |
| mammary epithelial cell | epithelial | primary cell or non-cancer line | 3 |
| mature neutrophil | hematopoietic | primary cell or non-cancer line | 3 |
| MCF 10A | epithelial | primary cell or non-cancer line | 3 |
| motor neuron | neural | primary cell or non-cancer line | 3 |
| muscle layer of colon | epithelial | tissue | 3 |
| nephron | epithelial | tissue | 3 |
| neural cell | neural | primary cell or non-cancer line | 3 |
| neutrophilic metamyelocyte | stem and progenitor | primary cell or non-cancer line | 3 |
| ovary | mesenchymal | tissue | 3 |
| placenta | trophoblast | tissue | 3 |
| precursor B cell | hematopoietic | primary cell or non-cancer line | 3 |
| prostate gland | epithelial | tissue | 3 |
| psoas muscle | mesenchymal | tissue | 3 |
| right cardiac atrium | mesenchymal | tissue | 3 |
| right frontal lobe | neural | tissue | 3 |
| right lobe of liver | epithelial | tissue | 3 |
| sigmoid colon | epithelial | tissue | 3 |
| skeletal muscle tissue | mesenchymal | tissue | 3 |
| stimulated activated naive B cell | hematopoietic | primary cell or non-cancer line | 3 |
| stomach smooth muscle | epithelial | tissue | 3 |
| tibial nerve | neural | tissue | 3 |
| trophoblast | stem and progenitor | tissue | 3 |
| activated CD4-positive, alpha-beta memory T cell | hematopoietic | primary cell or non-cancer line | 2 |
| activated CD8-positive, alpha-beta T cell | hematopoietic | primary cell or non-cancer line | 2 |
| adult endothelial progenitor cell | stem and progenitor | primary cell or non-cancer line | 2 |
| ascending aorta | mesenchymal | tissue | 2 |
| CD8-positive, alpha-beta T cell | hematopoietic | primary cell or non-cancer line | 2 |
| chorionic villus | stem and progenitor | tissue | 2 |
| DND-41 | hematopoietic | primary cell or non-cancer line | 2 |
| fibroblast of dermis | mesenchymal | primary cell or non-cancer line | 2 |
| GM23338 | stem and progenitor | primary cell or non-cancer line | 2 |
| granulocyte monocyte progenitor cell | stem and progenitor | primary cell or non-cancer line | 2 |
| H7 | stem and progenitor | primary cell or non-cancer line | 2 |
| HCT116 | epithelial | cancer line | 2 |
| iPS-18a | stem and progenitor | primary cell or non-cancer line | 2 |
| keratinocyte | epithelial | primary cell or non-cancer line | 2 |
| left ventricle myocardium inferior | mesenchymal | tissue | 2 |
| lower lobe of left lung | epithelial | tissue | 2 |
| luminal epithelial cell of mammary gland | epithelial | primary cell or non-cancer line | 2 |
| neuronal stem cell | neural | primary cell or non-cancer line | 2 |
| osteoclast | hematopoietic | primary cell or non-cancer line | 2 |
| smooth muscle cell | mesenchymal | primary cell or non-cancer line | 2 |
| stimulated activated memory B cell | hematopoietic | primary cell or non-cancer line | 2 |
| substantia nigra | neural | tissue | 2 |
| WTC11 | mesenchymal | primary cell or non-cancer line | 2 |
| activated T-helper 2 cell | hematopoietic | primary cell or non-cancer line | 1 |
| AG04449 | mesenchymal | primary cell or non-cancer line | 1 |
| bipolar neuron | neural | primary cell or non-cancer line | 1 |
| BJ | mesenchymal | primary cell or non-cancer line | 1 |
| bronchial epithelial cell | epithelial | primary cell or non-cancer line | 1 |
| CD34-negative, CD41-positive, CD42-positive megakaryocyte cell | hematopoietic | primary cell or non-cancer line | 1 |
| DOHH2 | hematopoietic | primary cell or non-cancer line | 1 |
| ectodermal cell | stem and progenitor | primary cell or non-cancer line | 1 |
| glutamatergic neuron | neural | primary cell or non-cancer line | 1 |
| GM06990 | hematopoietic | primary cell or non-cancer line | 1 |
| GM12864 | hematopoietic | primary cell or non-cancer line | 1 |
| GM12865 | hematopoietic | primary cell or non-cancer line | 1 |
| GM12878 | hematopoietic | primary cell or non-cancer line | 1 |
| H54 | neural | cancer line | 1 |
| HEK293 | epithelial | primary cell or non-cancer line | 1 |
| hepatocyte | epithelial | primary cell or non-cancer line | 1 |
| HUES6 | stem and progenitor | primary cell or non-cancer line | 1 |
| IMR-90 | mesenchymal | primary cell or non-cancer line | 1 |
| iPS-15b | stem and progenitor | primary cell or non-cancer line | 1 |
| Karpas-422 | hematopoietic | primary cell or non-cancer line | 1 |
| Loucy | hematopoietic | primary cell or non-cancer line | 1 |
| memory B cell | hematopoietic | primary cell or non-cancer line | 1 |
| mesodermal cell | stem and progenitor | primary cell or non-cancer line | 1 |
| muscle of leg | mesenchymal | tissue | 1 |
| nephron progenitor cell | stem and progenitor | primary cell or non-cancer line | 1 |
| neuron | neural | primary cell or non-cancer line | 1 |
| OCI-LY1 | hematopoietic | cancer line | 1 |
| right temporal lobe | neural | tissue | 1 |
| RWPE1 | epithelial | primary cell or non-cancer line | 1 |
| SK-N-MC | neural | cancer line | 1 |
| SU-DHL-6 | hematopoietic | primary cell or non-cancer line | 1 |
| T-helper 1 cell | hematopoietic | primary cell or non-cancer line | 1 |
| T-helper 2 cell | hematopoietic | primary cell or non-cancer line | 1 |
| upper lobe of right lung | epithelial | tissue | 1 |
