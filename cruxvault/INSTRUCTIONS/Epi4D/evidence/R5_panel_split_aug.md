# R5 findings: panel, split, augmentation, RNA, newer sprints
Branch read: origin/data-acquisition/t405-epi4d-build (B). Metadata tables read from B:cruxvault/INSTRUCTIONS/BigDataSet-Dec01/metadata/ (README.md lines 5-19). Counts below marked [calc] were computed by me from tables 1-3 (scripts /private/tmp/claude-501/s/873877945596/scratchpad/m/a.py, b.py).

## 1. Assay panel (measurements / cell types)
Columns: (a) released BAM, ENCODE+EpiATLAS, whole survey [calc, file 1, status=bam]; (b) ChIP-Atlas hg38, whole survey, reads only [calc, file 1]; (c) capped set, file 3 [calc] (also: pre-cap scope, file 2, 12,140 rows / 330 cell types).
| assay | (a) BAM | (b) ChIP-Atlas | scope pre-cap | (c) capped |
|---|---|---|---|---|
| DNase-seq | 1460 / 369 | 4604 / 378 | 940 / 199 | 399 / 199 |
| ATAC-seq | 463 / 206 | 48776 / 1132 | 328 / 86 | 158 / 86 |
| H3K4me1 | 1524 / 291 | 3438 / 537 | 1360 / 289 | 572 / 289 |
| H3K4me3 | 1506 / 336 | 7145 / 808 | 1311 / 321 | 645 / 322 |
| H3K27ac | 2188 / 299 | 12100 / 1241 | 1771 / 278 | 554 / 278 |
| H3K27me3 | 1262 / 292 | 6934 / 609 | 1108 / 287 | 569 / 287 |
| H3K36me3 | 1253 / 301 | 1693 / 316 | 1085 / 296 | 594 / 296 |
| H3K9me3 | 1181 / 283 | 2515 / 403 | 1039 / 279 | 553 / 279 |
| H3K4me2 | 74 / 49 | 1768 / 156 | 74 / 49 | 54 / 49 |
| H3K9ac | 115 / 82 | 686 / 140 | 115 / 82 | 103 / 82 |
| H3K79me2 | 49 / 46 | 374 / 89 | 49 / 46 | 49 / 46 |
| H2AFZ | 51 / 48 | 202 / 73 | 51 / 48 | 51 / 48 |
| H4K20me1 | 54 / 42 | 138 / 50 | 54 / 42 | 45 / 42 |
| CTCF | 457 / 168 | 2275 / 349 | 438 / 151 | 261 / 151 |
| POLR2A | 165 / 57 | 4352 / 326 | 150 / 46 | 99 / 46 |
| control | 2666 / 378 | 18504 / 1448 | 2267 / 329 | 715 / 329 |
Capped total 5421 rows, 330 cell types (metadata/README.md:9,19). 5392 in build, 29 set aside by rule A40 (README.md:21).
Source-level numbers (AVAILABILITY.md, B:cruxvault/results/t399/): ENCODE-only BAM counts line 48-52 (DNase 1460, ATAC 463, CTCF 457, POLR2A 165); core-mark dedup table lines 60-67 (H3K27ac 13,093 total, 2,047 BAM; H3K36me3 1,962 total). Cell types with >=3 assays and BAM: 330 (line 147). Panel ruling (6 core + 5 second-tier marks, other marks excluded as ChIP-Atlas-only in 7-70 cell types): SPEC.md:35. Other TFs excluded since most exist in 2-3 cell types: SPEC.md:32; BACKGROUND.md:24.
H4K20me1 has 54 BAM measurements; panel has 15 assays + control.
Candidates for a wider version (not in survey as TFs; survey has only histone/accessibility/CTCF/POLR2A/RNA, file 1 assay_group). Outside panel, histone, ChIP-Atlas [calc]: H3K9me2 325/66 cell types, H3 (unmodified) 313/65, H2AK119ub 196/47, H4K20me3 189/71, H3K36me2 172/43, H2A.XS139ph 170/19, H3F3A 169/48, H3ac 141/26, H3K9K14ac 139/49, H4K16ac 86/19. BAM-released outside panel: only H3K9me2 17, H3F3A 16 (rest <10). AVAILABILITY.md:69: 26 of 110 candidate marks have >=50 dedup experiments; 33 have a released BAM. TF counts beyond CTCF/POLR2A: NOT FOUND (no TF table in t399 or metadata; looked in B results/t399, BigDataSet-Dec01 metadata, SPEC, BACKGROUND). ChIP-Atlas has no p-values/counts field in these tables (it serves bigwig/peaks only, AVAILABILITY.md:11).
Layout caveat for the ChIP-Atlas format question: ChIP-Atlas "BAM released" = never; reads only (AVAILABILITY.md:11). Histone ChIP-Atlas is 58% SE (line 112); ATAC ChIP-Atlas includes single-cell libraries, >=4,601 titles (line 113).
Year cutoff: no date column is in files 1-3 (columns checked). NOT FOUND in metadata; would need ENCODE date_released / SRA dates.

## 2. Split (frozen, epi4d_v1; SPLIT.md, B:cruxvault/results/t405/split/SPLIT.md lines 5-16)
| arm | measurements | cell types | split units/groups | non-control cells |
|---|---|---|---|---|
| train | 3337 | 246 | 55 | 1482 (+531 controls) |
| test_a | 551 | 34 | 22 | 270 (+71) |
| val_groups | 533 | 39 | 28 | 287 (+70) |
| test_b | 375 | 137 | 44 | 197 |
| val_tracks | 363 | 121 | 41 | 176 |
| set_aside | 262 | | | 29 by A40, 233 by donor rule |
Assays per arm [calc]: train 16, test_a 16, val_groups 16, test_b 15, val_tracks 15 (no controls in B arms). Test A and val_groups each target 10% of 5392 (SPLIT.md:16,111).
Audit (audit/audit.md lines 13-24), one line each:
1 high A: Test A 44% cancer lines, train 5% (242/551 vs 168/3337); K562, HepG2, A549, SK-N-SH, MCF-7 all held out.
2 high A: within-assay processing shift; POLR2A test_a SE 13/14 vs train 13/70 (SMD 2.25); pooled SMD hides it; 29 cells exceed cluster null (Test B 0).
3 high A: Test A not clean zero-shot; 167 of 551 have a strict relative in train (ancestor/descendant, e.g. large intestine vs colon).
4 med B: 165/197 test_b cells (84%) have a same-group, same-assay train sibling; copy baseline is easy.
5 med B: Test B median cell type keeps 6 training assays (min 2); 18/137 keep <=3; call it "EIC-format", not "EIC-like".
6 med: 59 ENCODE x EpiATLAS-NIH_Roadmap probable duplicate pairs (same donor/ontology/assay); component rule cannot link them.
7 med A: donor rule misses pooled donor strings ("A;B"); 136 measurements.
8 med both: small strata; test_a H2AFZ 9, H3K79me2 9, H4K20me1 8; test_b H4K20me1 1, H3K4me2 2; val_tracks POLR2A 1.
9 low A: set-aside thins mesenchymal (10.4% vs cancer 0.2%); 11 cell types lost.
10 low A: lineage mix differs (stem/progenitor 4.9% vs 11.3%; val_groups 0 stem).
11 low both: run_type unknown for 484 Roadmap measurements; depth unknown for 590.
12 low A: class labels wrong for CL-mapped lines (WTC11, KMS-11, BLaER1).
Deck options (B:cruxvault/presentations/epi4d-splits/deck_src.html lines 485-487; DECK.md:18): A fix 2 bugs, keep split, report by class and kept-assay count (hours, no compute). B redraw: ontology closure units, map cancer lines to tissue terms, stratify by class, minimise worst within-assay SMD (~1 day). C = B + reserve poorly characterised cell types in Test B + Corgi-style easy set (1-2 days, changes sizes). No recommendation given. NOTE: the frozen split is cell-type/track based, not time based; there is no date column, so a time split needs a redraw.

## 3. Augmentation ("views")
Build views (file 3 [calc], rows with in_build=1, n=5392): base 5392, depth50 5392, depth25 5392, depth10 5392, ctlmix25/50 4097 each, crop36 3713, crop50 2947, pe2se 1787, nodedup 1041, mapq0 539. Spec: SPEC.md:38-48 (counterfactual arms of the same reads).
Knob ranking (cruxvault/results/t133/ranking.tsv; exists only in local working tree branch data-acquisition/t399-epi4d-spec, NOT on origin/main or B; DIGEST.md). 7 tracks, chr19+21, 192 comparisons, exploratory (DIGEST.md:3-5). Rank 1 per metric, counts space: peak height |log2FC| top-1%: DNase depth 3.75M 3.73 (line 2), then dedup off 2.57, PE 1.87; narrow marks depth 3.01 (line 11), abproxy f0.9 1.86, crop36 1.34, mapq0 0.45, pe 0.35, dedup 0.34; broad marks depth 2.99 (line 29), crop36 1.97, abproxy 1.64, mapq0 1.03, dedup 0.89, pe 0.87. Shape (1-Spearman, 1kb): narrow abproxy 0.53 (line 17), depth 0.49; broad abproxy 0.58, depth 0.49; DNase depth 0.21. FRiP: DNase dedup off +0.53 (flagged unchecked, DIGEST.md:26). Caveat: FASTQ re-run arms share a resampling floor (DIGEST.md:18-23).
Does weight matter or only nonzero presence? No direct test found. Related evidence (origin/main):
- Depth thinning views steady per-assay scores on thinning pairs (seed range 0.20 vs 2.09 base only); same-view-only pairs gives gap closed <0; no gain on 16-region screen, f82 (cruxvault/f82_*.md, confidence weak).
- Alignment-level views (nodedup, mapq0) hurt gap closed on mapq+nodedup pairs 0.377 -> 0.018 (INSTRUCTIONS/t370_recipe/analysis/views_nodedup_mapq0.md, section 1); the model becomes a copier. f85: gap-closed metric partly at fault.
- Hiding depth on the input side costs composite 0.444 -> 0.382 (f83, moderate).
- f90: most of 16 ablations within seed range; training views and true covariates needed for correction-only term.
- Synthetic data share sweep (INSTRUCTIONS/synthetic_data/HISTORY.md lines 15-29): hold-out r_mu_obs gain +0.032 (share 0.386), +0.035 (0.25), +0.034 (0.105) vs +0.022 original only: flat across share 0.1 to 0.39 (closest evidence that presence, not weight, matters; synthetic not views; one hold-out of 14 tracks). Share 0.1 bar +0.032 [+0.019,+0.043], 6 seeds (run_state/DECISIONS.md D6). Label-only relabel arm: read-length response r +0.751 vs +0.752 baseline (AUGMENTATIONS.md, relabel_response).
- Literature (rebalancing_condition_space.md): importance weighting fades in deep nets (Byrd and Lipton 2019); targeted nonzero coverage beats reweighting.
- h26 (covariate swap probe, idea, no verdict) untested.
Untested: marginal weight of each view (e.g. pe2se share) on a large model; single-end vs paired-end balance as a training weight; cost per view. Not found: a CAC-testbed result file on origin/main by name; grep on origin/main cruxvault for "CAC testbed" hit only SPEC-level text. Looked in: origin/main and B cruxvault md files, tasks, results md.
Cost: pilot cost summary at B:cruxvault/results/t399/pilot/closeout/cost_summary.txt (not read by me; exists).

## 4. RNA-seq as input
Whole-survey table (AVAILABILITY.md:148): of 330 cell types with >=3 assays, BAM-released only: 175 have RNA-seq by same cell-type name; 242 if EpiATLAS quantification is counted. Name match only; exact biosample matching not done (line 152). RNA-seq released: ENCODE 2185, EpiATLAS 1555 quantification (line 54). No matched count recorded in metadata tables 3/4 (no RNA column).

## 5. Sprints newer than 28
Only one: 29_2026-12-09_recipe_prereg (Max, 2026-12-09/10; repo latest commit 2026-12-11). No sprint 30 or higher exists.
Summary (report.md lines 5-18): (1) Sprint-27 recipe not ready to pre-register; the library's height (strength) is the missing input; type B request carrying it lifts miniCANDI ensemble raw R2 0.145 -> 0.249 on 51 blind tracks. (2) For type A no fitted number transfers; keep rho; primary metric should be the floored mean (needs ~500 test tracks for a 0.02 difference). (3) Telling the model library strength in training: not adopted.
Flags: Epi4D: the recipe is for the official test run on Epi4D (line 5). Time split: point 6, line 18, and line 227: with a time-based test, type A rules have median raw R2 <0.1; strength rule only one ahead (0.32 vs 0.22, line 132); fitted on libraries released up to 2014, scored on 41 later (line 61). Epi4D has 16 measurements per cell type on average vs 4 on blind tracks (line 309). ChIP-Atlas and sequence encoder: not mentioned (grep: chip-atlas, flashzoi, borzoi, sequence encoder: 0 hits).
