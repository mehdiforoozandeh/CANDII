# Split B (EIC-format): how balance is handled, and what the audit found

Written 2026-12-04. Split drawn at build branch 35303408 (decisions A47, row 24). Numbers come from `audit/summary.json` and the audit tables in `audit/`. Full audit: `audit/audit.md`.

## 1. What Split B tests

Split B tests imputation of a missing assay in a cell type that has other training assays. This is the format of the ENCODE Imputation Challenge (EIC). Test B and the track-validation arm (val_tracks) hold single cell type × assay cells. Every held-out cell sits inside a training cell type.

| arm | measurements | cell types | held-out cells |
|---|---|---|---|
| Test B | 375 | 137 | 197 |
| val_tracks | 363 | 121 | |

## 2. How balance is handled now

The draw has four controls:
1. **Whole cells.** All measurements of one cell type × assay cell go to the same arm.
2. **Coverage.** Each held-out cell type keeps at least 2 training assays.
3. **Leakage rules.** The leakage rules are the same as in Split A (groups, read-set components, donor set-aside).
4. **Covariate balance.** The same 20-salt search applies, with the pooled SMD objective.

## 3. What the audit found

**Covariate balance is at the noise floor.** The worst within-assay SMDs are 0.39 to 0.49 (run type 0.39, read-length bin 0.45, depth 0.44, base source 0.49). These come from small cells. Test B and val_tracks exceed the permutation null's 95th percentile in 0 of 54 assay × covariate cells. Only 7 of 375 Test B tracks have a run type or read-length bin that is rare in the same assay's train tracks and absent from the cell type's own train tracks. Most of these 7 are DNase-seq tracks with "mixed" run type. The EIC-style processing shift is therefore not present in Split B.

**Test B is easy, in two ways:**
- **Near siblings.** 165 of 197 Test B cells (84%) have another training cell type in the same group with the same assay. 59 of 197 also share the donor (e.g. activated T cell against T cell, sigmoid colon against transverse colon). A baseline that copies the nearest sibling will score high.
- **Well-characterized cell types.** The median Test B cell type keeps 6 training assays (minimum 2). Only 18 of 137 keep 3 or fewer. In the EIC, 9 of 12 test cell types had 2 or fewer training experiments. Test B therefore matches the EIC's format, but not its difficulty.

**A probable duplicate crosses arms.** ENCODE "Roadmap" records lack read length, run type and depth. EpiATLAS NIH Roadmap records are probably the same data. 59 pairs share donor, ontology id and assay. One pair crosses arms: mammary epithelial H3K4me3 (donor ENCDO147MBH) has its EpiATLAS copy in Test B and its ENCODE copy (ENCSR807YQE) in train.

**Small assays.** Test B has fewer than 10 tracks for H4K20me1 (1), H3K4me2 (2), H2AFZ (3), H3K79me2 (3), H3K9ac (4) and POLR2A (8). val_tracks has 1 POLR2A track.

## 4. How comparable work handles this

The record is in `literature_splits.md`.
- AlphaGenome 2's imputation split is of this kind. It holds out 184 tracks in 30 conditions, and each condition keeps at least one training track.
- eDICE, Avocado and PREDICTD draw random tracks from the Roadmap matrix. The EIC paper says random within-matrix splits over-weight well-characterized cell types. It says there is "no simple fix", other than to include both regimes on purpose.

## 5. Proposed fixes, for the PI

1. Link ENCODE Roadmap and EpiATLAS NIH Roadmap records that share donor, ontology id and assay as one read-set component. Then redraw.
2. Report Test B by the number of kept assays (3 or fewer, 4 to 7, 8 or more), or reserve part of Test B for poorly characterized cell types.
3. Add a "copy the nearest same-group training track" baseline beside the per-assay average. Report Test B with and without a sibling present.
4. Call Split B "EIC-format", not "EIC-like".
5. Pool the minor marks for reporting, as in Split A.
