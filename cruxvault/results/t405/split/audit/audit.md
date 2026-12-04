# Adversarial audit of the Epi4D split (epi4d_v1, build worktree at 35303408)

Auditor: subagent, 2026-12-04. Read-only on the repo. All numbers come from my scripts in this folder (`load.py`, `a1_balance.py`, `a2_splitb.py`, `a4_comp.py`, `a5_neardup.py`, `a6_null.py`). They read `configs/epi4d_v1/*.tsv` and apply the last `new_split` per measurement from `split_changes.tsv`.

Arm counts match the brief: train 3337, test_a 551, val_groups 533, test_b 375, val_tracks 363, set_aside 262.

SMD is the SPLIT.md formula, i.e. |p_arm - p_train| / sqrt((p_arm(1-p_arm) + p_train(1-p_train))/2) for a level, and the pooled-SD formula for log10 depth. The B arms are compared with non-control train. "Within assay" uses the train tracks of the same assay. "Cancer line" below adds the 9 lines that `cell_types.tsv` maps into CL or Uberon groups (DND-41, KOPT-K1, Loucy, DOHH2, Karpas-422, SU-DHL-6, KMS-11, RWPE2, BLaER1) to the 32 with `ontology_source` cancer_line.

## Findings

| # | sev | split | what | numbers | suggested fix |
|---|---|---|---|---|---|
| 1 | high | A | Test A is 44% cancer lines, and train has almost none. K562 (ENCODE tier 1) and HepG2, A549, SK-N-SH, MCF-7 (tier 2) are all held out. | Cancer-line share: test_a 242/551 (44%), val_groups 175/533 (33%), train 168/3337 (5.0%). By SPLIT.md's own class rule: 41.7% vs 2.9%, chi-square p = 5e-210. Cause: each cancer line is a singleton group of 10 to 40 measurements, so it passes the 81-measurement cap; 11 large primary/tissue units (2433 measurements) are ineligible. | Stratify the group draw by biosample class (target each arm's cancer share near train's), or cap cancer lines per arm. Report Test A results split by class. |
| 2 | high | A | Within-assay processing shift in Test A (EIC pattern, reversed direction). The pooled check hides it. Test A carries old ENCODE2 single-end 36 bp data; train for the same assay is newer paired-end. | POLR2A: test_a 13/14 SE and <=36 bp; train 13/70 SE, 57/70 PE, SMD 2.25 (run type), 2.45 (read length), 1.10 (depth). DNase-seq: test_a 63% SE vs train 32% (SMD 0.70). CTCF: 60% <=36 bp vs 23% (SMD 0.80), depth SMD 0.83. ATAC-seq: test_a has 2 SE and 3 at 51-75 bp; train has 1 SE and 0 at 51-75 bp. Pooled run_type SMD for test_a is only 0.20. Of test_a's <=36 bp measurements, 125 of 173 are cancer lines, so findings 1 and 2 are confounded. | Balance within assay, not pooled: make the draw objective the max within-assay SMD (run_type, rl_bin, depth, base_source) for assays with >=10 test tracks. Report per-assay results with the run_type and read length of each test track. Add the per-assay average baseline computed only from train tracks of matching run_type/read length as a second baseline. |
| 3 | high | A | Test A is not clean zero-shot. The grouping (shared parent at a fixed depth) puts ancestor terms in groups apart from their descendants, and cancer lines are not grouped with their tissue or tumour type. | Strict near-duplicates of train cell types (auditor judgment, ancestor/descendant or same tumour type): large intestine, mucosa of large intestine, mucosa of rectum (54) vs colon, colonic mucosa in train; lymphocyte of B lineage, PBMC, mononuclear cell, mononuclear cell of bone marrow (46) vs B cell, T-cell; hematopoietic cell (7) vs HSC; extravillous trophoblast (21) vs trophoblast cell; 184-hTERT (14) vs mammary epithelial cell, MCF 10A; KMS-11 (12) vs MM.1S; OCI-LY3 (13) vs OCI-LY1. Sum 167/551 (30%); with plasma cell vs memory B cell, 188 (34%). A looser map (same organ or tumour of origin) covers 500/551 (91%). val_groups: 106/533 (20%) strict (trophoblast subtypes, chorion vs chorionic villus, germinal neuroepithelium vs germinal matrix, NCI-H929 vs MM.1S, OCI-LY7 vs OCI-LY1, cardiac muscle cell vs heart). | Build units from ontology ancestry (a group and any group under it join one unit), and map cancer lines to their tissue/tumour CL or Uberon term before grouping. Report Test A split by "has a strict relative in train" vs not. Check my map against the pinned cl-basic.obo / uberon-basic.obo. |
| 4 | medium | B | Test B is easy for a nearest-sibling copy baseline. This inflates absolute Test B scores; the ranking against Avocado-type methods is less affected. | 165 of 197 test_b cells (84%) have another train cell type of the same group with the same assay (median 5 such cell types). 59/197 (30%) have a same-group sibling from the same donor with the same assay (e.g. activated T cell vs T-cell, sigmoid vs transverse colon). 120/197 have a same-donor, same-assay train track in any cell type. | Add a "copy the closest same-group train track" baseline beside the average baseline. Report Test B split by sibling present / absent. |
| 5 | medium | B | Test B is well characterized, unlike the EIC blind set. The wiki records that 9 of 12 EIC test cell types had <=2 training experiments. | Test B cell types keep a median of 6 training assays (min 2); only 18 of 137 keep <=3. 46 of 197 test_b cells sit in cell types that keep >=8 assays. | Call Test B "EIC-format", not "EIC-like". Report results by number of kept assays (<=3, 4-7, >=8), or reserve part of Test B for poorly characterized cell types. |
| 6 | medium | B | Probable duplicate read data across sources. ENCODE "Roadmap" records (Costello UCSF, Bernstein Broad; run type, read length and depth unknown) and EpiATLAS NIH_Roadmap records share donor, cell type and assay. The component rule cannot link them, because the ENCODE side has no read-set identity. | 59 ENCODE x EpiATLAS-NIH_Roadmap pairs with same donor, same ontology id and same assay; 64 with same group. Cross-arm: mammary gland epithelial cell H3K4me3 (EpiATLAS, test_b) vs mammary epithelial cell H3K4me3 (ENCODE ENCSR807YQE, train), donor ENCDO147MBH. Likely also neurosphere H3K27me3 (test_b) vs neural stem cell H3K27me3 x2 (train), donor ENCDO030VWZ. Within one arm: 7 pairs in test_a, 3 in test_b, 17 in val_groups, 32 in train (double counting). | Link these pairs as one component (same donor + same ontology id or name synonym + same assay, ENCODE Roadmap vs EpiATLAS NIH_Roadmap), then rerun the split. |
| 7 | medium | A | Donor rule keys on the raw donor string, so pooled-donor strings ("ENCDO477HWZ;ENCDO535TMW") escape it (`split.py` lines 310-311 and 514-517). | 136 live measurements have multi-donor strings. After splitting on ";": ENCDO477HWZ and ENCDO535TMW span test_a (mesenchymal stem cell, 7 and 6) and val_groups (adipocyte, adipose tissue, 14 and 12); ENCDO300THQ spans train (brain, 1) and val_groups (spinal cord, 1). No train-test_a leak. | Split donor strings on ";" in `donor_rule` and `split-check`. |
| 8 | medium | both | Small strata. Assays with <10 test tracks cannot carry a per-assay claim. | test_a: H2AFZ 9, H3K79me2 9, H4K20me1 8 (H3K4me2 10). test_b: H4K20me1 1, H3K4me2 2, H2AFZ 3, H3K79me2 3, H3K9ac 4, POLR2A 8. val_groups: ATAC-seq 5, POLR2A 6. val_tracks: POLR2A 1, H3K79me2 2, H3K4me2 3, H2AFZ 4, H4K20me1 5, H3K9ac 6. Distinct test_a cell types: ATAC-seq 7, POLR2A 6. | Pool these 6 assays into one "minor marks" stratum for reporting, or report them without per-assay claims. |
| 9 | low | A | Set-aside thins the mesenchymal stratum. | Set-aside rate: mesenchymal 10.4%, trophoblast 7.6%, cancer lines 0.2%. Groups lost: myotube 100%, multi fate stem cell 49%, cardiocyte 43%, connective tissue 41%. 11 cell types lost entirely (chondrocyte, osteocyte, myotube, cardiac myoblast, endothelial cell, neural crest cell, and 5 others). By source: ENCODE 5.9%, EpiATLAS 2.1%. | Accept, and note it in SPLIT.md. |
| 10 | low | A | Lineage composition differs. | test_a vs train: stem and progenitor 4.9% vs 11.3%, trophoblast 3.8% vs 1.0%; chi-square p = 2e-18. val_groups has 0 stem and progenitor, trophoblast 12.6%; p = 2e-73. | Add lineage share to the draw objective. |
| 11 | low | both | Metadata gaps hide covariates from the balance check. | run_type "unknown" for 484 live ENCODE Roadmap measurements (all of them ENCODE, none EpiATLAS); depth unknown for 590 measurements (test_a 35, test_b 30). | Fill from the build (bam2ta counts) and rerun the balance check before the freeze is final. |
| 12 | low | A | Class labels in SPLIT.md are wrong for CL-mapped lines. WTC11 (an iPSC line) sits in the fibroblast group. | KMS-11 is labeled primary; BLaER1 (a B-ALL line) and parathyroid adenoma are labeled tissue. | Add an explicit class column to `cell_types.tsv`. |

High findings, second method:
- Finding 1: recounted from `cell_types.tsv` `ontology_source` alone (SPLIT.md rule): 41.7% vs 2.9%. It agrees with SPLIT.md's own Test A class line (42% cancer).
- Finding 2: (a) recomputed from per-file `run_type` and `read_length` in `inputs.tsv`. POLR2A: test_a 93% SE-only and 93% min read length <=36; train 19% and 16%. CTCF: test_a 72% <=36; train 25%. (b) Cluster permutation null: I drew whole cell types at random from the train plus arm pool of each assay, 200 draws. Test A exceeded the 95th percentile in 29 assay x covariate cells, and val_groups in 13. Test B and val_tracks exceeded it in 0 cells. The hash-random track draw is therefore at the noise floor, and Test A is not.
- Finding 3: (a) The pairs are ancestor/descendant in CL/Uberon (colon part_of large intestine; B cell is_a lymphocyte of B lineage is_a mononuclear leukocyte; extravillous trophoblast is_a trophoblast cell). I used my knowledge of the ontologies, because the pinned .obo files are on Nibi and not on this laptop. (b) The group table itself confirms the inconsistency: KMS-11 is mapped to CL:0000988 (hematopoietic cell), while MM.1S, also a myeloma line, is its own EFO group. Severity stays high, but the exact share (30%) depends on my map.

## Covariate balance, pooled (max SMD over levels; levels with >=20 train measurements)

| covariate | test_a | val_groups | test_b | val_tracks |
|---|---|---|---|---|
| run_type | 0.20 | 0.17 | 0.07 | 0.11 |
| rl_bin | 0.42 | 0.31 | 0.08 | 0.11 |
| log10 depth | 0.15 | 0.16 | 0.04 | 0.03 |
| lab | 0.33 | 0.41 | 0.14 | 0.15 |
| source | 0.31 | 0.13 | 0.05 | 0.12 |
| project | 0.38 | 0.41 | 0.09 | 0.15 |
| platform | 0.39 | 0.30 | 0.07 | 0.12 |
| pipeline + version | 0.38 | 0.32 | 0.08 | 0.12 |
| base_source | 0.31 | 0.17 | 0.05 | 0.12 |
| assay_class | 0.09 | 0.09 | 0.06 | 0.19 |
| assay | 0.09 | 0.16 | 0.14 | 0.19 |
| biosample class (cancer line) | 1.05 | 0.73 | 0.04 | 0.03 |

The class SMD row uses SPLIT.md's class rule; it is my computation, and `balance.tsv` does not contain it.

## Covariate balance, within assay (max SMD, arm cells with >=10 measurements)

| covariate | test_a | val_groups | test_b | val_tracks |
|---|---|---|---|---|
| run_type | 2.25 (POLR2A) | 0.71 (H2AFZ, H3K79me2) | 0.39 (H3K27ac) | 0.49 (H3K4me3) |
| rl_bin | 2.45 (POLR2A) | 1.13 (H3K4me2) | 0.45 (H3K9me3) | 0.49 (H3K4me3, CTCF) |
| log10 depth | 1.10 (POLR2A) | 0.67 (H3K4me2) | 0.44 (CTCF) | 0.45 (ATAC-seq) |
| base_source | 0.56 (H3K27ac) | 0.71 (H2AFZ, H3K79me2) | 0.49 (ATAC-seq) | 0.48 (CTCF) |
| source | 0.56 (H3K27ac) | 0.25 | 0.25 | 0.26 |
| lab | 1.19 (ATAC-seq) | 0.89 (CTCF) | 0.41 | 0.51 |
| platform | 1.59 (POLR2A) | 0.78 (CTCF) | 0.46 | 0.78 (CTCF) |
| pipeline + version | 1.01 (ATAC-seq) | 0.74 | 0.53 | 0.49 |
| cells over cluster-null 95th pct | 29 | 13 | 0 | 0 |

Test A, worst within-assay cases:

| assay | level | test_a | train | SMD |
|---|---|---|---|---|
| POLR2A | SE | 13/14 | 13/70 | 2.25 |
| POLR2A | <=36 bp | 13/14 | 11/70 | 2.45 |
| ATAC-seq | 76-100 bp | 7/14 | 108/110 | 1.32 |
| CTCF | 76-100 bp | 4/25 | 109/167 | 1.16 |
| DNase-seq | SE | 19/30 | 74/234 | 0.67 |
| H3K27ac | EpiATLAS (noseq_filter) | 35/56 | 116/326 | 0.56 |

Across every histone mark, test_a's EpiATLAS share is 0.49 to 0.63, against 0.34 to 0.36 in train.

Test B, held-out cells against both references (check 2). I counted a test_b track whose run type or read-length bin is rare in same-assay train (<10%) and absent from its own cell type's train tracks. Result: test_b 7/375, val_tracks 5/363. Most are DNase-seq "mixed" run type (6% of train DNase-seq). Two are >150 bp PE DNase-seq. One is POLR2A at 37-50 bp. A run type absent from the cell type's train tracks alone: test_b 14, val_tracks 10.

## Check 3: average-baseline support

Every test assay has >=21 train tracks. The 4 minor marks (H2AFZ, H3K4me2, H3K79me2, H4K20me1) have 21 to 26 tracks from 21 to 25 cell types and 5 to 6 lineages. Their train tracks are 62 to 85% at <=36 bp and 4 to 14% PE. The average baseline for these marks is therefore an old-SE average. POLR2A's train average is 81% PE, and test_a POLR2A is 93% SE.

## What I did not check

- Any signal. This audit is metadata only, so I cannot say how large the effect of a covariate shift is on a score.
- The ontology relations against the pinned .obo files (on Nibi; no cluster work). Finding 3 relies on my map, which is in `a5_neardup.py`.
- Lab biosample accessions and ENCODE biosample summaries. These columns are absent from the configs, so I could not test "same biosample across arms" directly. Accession and component overlap across arms is 0.
- The AlphaGenome 2 outside-count. I did not recheck it.
- Dedup method. The configs have no dedup column. Here, run_type stands in for the EIC dedup difference.
- Whether `split-check` passes; I did not run the repo tool.
- The measurement-level null (`null95_meas` in `within_assay_null.tsv`) ignores clustering. I used the cluster null for every claim.

Files: `pooled_balance.tsv`, `within_assay_balance.tsv`, `within_assay_flags.tsv`, `within_assay_null.tsv`, `splitb_cells.tsv`, `splitb_siblings.tsv`, `neardup_groups.tsv`, all in this folder.
