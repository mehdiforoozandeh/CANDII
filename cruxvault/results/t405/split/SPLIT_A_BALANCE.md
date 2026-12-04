# Split A (zero-shot): how balance is handled, and what the audit found

Written 2026-12-04. Split drawn at build branch 35303408 (decisions A47, row 24). Numbers come from `audit/summary.json` (made by `audit/summarize.py`) and the audit tables in `audit/`. Full audit: `audit/audit.md`.

## 1. What Split A tests

Split A tests zero-shot imputation (i.e. prediction for a cell type with no training data). Whole cell types are held out. Test A and the group-validation arm (val_groups) each hold whole similarity groups. Train holds the rest.

| arm | measurements | cell types | cancer-line share |
|---|---|---|---|
| train | 3,337 | 246 | 2.9% |
| Test A | 551 | 34 | 41.7% |
| val_groups | 533 | 39 | 27.8% |
| set aside | 262 | 49 | 0.4% |

The set-asides are 29 from the catalogue (A40) and 233 from the donor rule.

## 2. How balance is handled now

The draw has five controls:
1. **Groups.** Cell types are grouped by the CL and Uberon ontologies (106 groups). A whole group goes to one arm.
2. **Leakage rules.** Read-set components keep groups together. A donor shared between train and a held-out arm loses its tracks on the smaller side (track-level set-aside, row 24).
3. **Diversity constraints.** Test A needs at least 10 units, at least 4 lineages, no unit above 15% and no lineage above 50%. Its size is within 10% of the target (10% of the measurements).
4. **Eligibility.** A unit can be held out only if it keeps at most 81 measurements and at least half its size after the donor rule. 42 units (3,675 measurements) are not eligible. They stay in train.
5. **Covariate balance.** The draw tries 20 salts (i.e. hash seeds). It keeps the valid draw with the fewest donor set-asides, then the smallest maximum standardized mean difference (SMD, i.e. a difference in means divided by the pooled standard deviation). The SMD is pooled over assays. It covers run type, read length, lab, source, assay class, platform, pipeline and depth.

## 3. What the audit found

The audit found three high-severity problems. Each could change the zero-shot headline.

**(a) Cancer lines are concentrated in Test A.** Cancer lines are 41.7% of Test A and 2.9% of train. Each cancer line is a singleton group of 10 to 40 measurements, so it passes the size rule. The large primary-cell and tissue groups do not pass it. A Test A score would therefore mostly measure transfer from primary cells and tissues to cancer lines.

**(b) The pooled covariate check hides within-assay imbalance.** This is the EIC failure pattern. Pooled over assays, the worst Test A SMD for run type is 0.20. Within one assay it is 2.25.

| covariate | Test A pooled | Test A worst within an assay | val_groups worst within an assay |
|---|---|---|---|
| run type | 0.20 | 2.25 | 0.71 |
| read-length bin | 0.42 | 2.45 | 1.13 |
| log10 depth | 0.15 | 1.10 | 0.67 |
| base source | 0.31 | 0.56 | 0.71 |
| lab | 0.33 | 1.19 | 0.89 |
| platform | 0.39 | 1.59 | 0.78 |

Example: 13 of 14 POLR2A tracks in Test A are single-end, against 13 of 70 in train. A permutation null (i.e. a distribution from random draws of whole cell types) gives a reference. Test A exceeds the null's 95th percentile in 29 of 78 assay × covariate cells, and val_groups in 13 of 78. Most short single-end tracks in Test A are ENCODE2-era cancer lines, so (a) and (b) are confounded.

**(c) Test A is not clean zero-shot.** The grouping cuts the ontology at a fixed depth. An ancestor term can therefore sit in a different group from its descendants. 167 of 551 Test A measurements (30%) belong to 12 cell types with a strict relative in train. Examples: large intestine and rectal mucosa against colon; PBMC against B cell and T cell; KMS-11 against MM.1S. The list is in `audit/strict_neardup.tsv`. It is the auditor's judgment, and the auditor did not check it against the pinned ontology files.

Medium and low findings:
- Pooled donor strings (e.g. "A;B") escape the donor rule. Two donors span Test A and val_groups. There is no leak between train and Test A.
- Three assays have fewer than 10 Test A tracks: H2AFZ (9), H3K79me2 (9) and H4K20me1 (8).
- The donor set-asides remove the whole myotube group.
- Lineage composition differs from train (p = 2e-18).
- Some biosample-class labels are wrong, e.g. KMS-11 labelled primary and BLaER1 labelled tissue.

## 4. How comparable work handles this

The record is in `literature_splits.md`.
- Corgi holds out whole expression clusters of samples. It removes keyword near-duplicates and reports a separate "easy test" set.
- AlphaGenome 2 imputes only conditions that have at least one training track. It gives single-end and paired-end separate output channels.
- No surveyed method holds out cell types while it balances processing covariates within an assay.
- The EIC's blind set differed from training in run type. The per-assay average then beat 21 of 23 entrants.

## 5. Proposed fixes, for the PI

1. Build units from ontology ancestry: a group joins one unit with every group under it. Map each cancer line to its tissue or tumour term before grouping.
2. Stratify the draw by biosample class (primary cell, tissue, cancer line) to match train, or report Test A per class.
3. Make the draw objective the worst within-assay SMD for run type, read-length bin, depth and base source. Keep the pooled SMD as a second check.
4. Split pooled donor strings on ";" in the donor rule and in split-check.
5. Add two baselines on Test A: the per-assay average of train tracks, and the same average restricted to train tracks with the matching run type and read length.
6. Pool H2AFZ, H3K79me2 and H4K20me1 into one "minor marks" stratum for reporting.
