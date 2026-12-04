# Epi4D availability survey: ENCODE, ChIP-Atlas and EpiATLAS

Task t399. Metadata only: no reads, BAMs or bigwigs were downloaded. Metadata fetched 2026-12-02 (00:24 to 00:50 MST). Every number below is in a TSV in this folder. The scripts are in `scripts/`, and `inputs_manifest.tsv` gives the size and sha256 of every metadata file read.

## 1. Sources and the unit of count

| source | metadata read | one experiment is | "BAM released" means |
|---|---|---|---|
| ENCODE | REST API, `type=Experiment`, human, `status=released`; `type=File` for fastq and bam | one ENCSR accession | a GRCh38 bam with status released or archived, not restricted, output type alignments, unfiltered alignments or a redacted form |
| ChIP-Atlas | `experimentList.tab`, hg38 rows; ENA `read_run` records for layout and read length | one SRX/ERX/DRX | never (ChIP-Atlas serves bigwig and peaks only); reads are public SRA |
| EpiATLAS | `EpiATLAS_experiment_metadata.csv`, `IHEC_sample_metadata_harmonization.v2.0_extended.csv`, HTML directory listings of `base_data/` | one (EpiRR, mark) uuid; one control per distinct control read set | the public `noseq.bam` (alignments with sequences removed) |

- The ChIP-Atlas file is the same file that t157 read: sha256 `d9cc0988...21ee`, Last-Modified 2026-10-14.
- The EpiATLAS `noseq.bam` check passed. A HEAD request to 200 random ChIP `noseq.bam` URLs (seed 0) returned HTTP 200 for 200 (`epiatlas_bam_check.json`). All 2,279 epigenome directories were listed. A control set counts as BAM-released when an epigenome that uses it has an `Input/` directory, which holds `ctl_noseq.bam`. This held for 869 of 870 control sets.
- EpiATLAS releases no BAM for RNA-seq. It releases gene and transcript quantification (RSEM, i.e. an expression estimator) and strand bigwigs. RNA-seq is an input only (spec section 2), so this report counts it as "quantification released".
- Candidate histone marks are post-translational modifications plus H2AFZ and H3F3A. ChIP-Atlas lists 35 more histone-class antigens (unmodified H3, H4, H1 variants, CENPA, the H3K27M mutant, pan-acetyl antibodies). These are 615 experiments, and they are excluded from every table below except `per_assay_experiments.tsv`.
- POLR2A includes ENCODE's phospho-S2 and phospho-S5 targets and ChIP-Atlas "RNA polymerase II".
- ENCODE RNA-seq is total RNA-seq, polyA plus and polyA minus RNA-seq. Controls include Control Mint-ChIP-seq.

## 2. Deduplication

Records that share reads were linked, and each connected set of linked records (call this a **read set**) counts once. Links were made only between records of the same assay. Four linking methods were used:

1. Run accession. ENCODE fastq files carry `SRA:SRR` cross-references. ENA maps each run to its experiment (SRX). 11,869 links.
2. ENCODE accession in the ChIP-Atlas metadata (ENCLB library or ENCSR). 9,980 links.
3. GEO sample (GSM) in the ChIP-Atlas title against the ENCODE experiment's `GEO:GSM` cross-reference. 921 links.
4. EpiATLAS `inputs` field: ENCFF file accessions (759 links) and SRR runs through ENA.

No link joined two different assays (`cross_assay_link_conflicts.tsv` is empty). Arithmetic: 139,020 source records became 125,936 read sets, so linking removed 13,084 records.

**What could not be mapped** (`dedup_summary.tsv`):
- ChIP-Atlas: 58 of 118,955 experiments (0.05%) have no ENA run record.
- ENCODE: 3,324 of 12,301 experiments have no SRA run cross-reference. These are mostly Roadmap experiments hosted on the ENCODE portal (BAM, no fastq) and the 566 DNase-seq experiments with restricted fastqs. I sampled 8 unlinked Roadmap histone experiments that carry a GSM. None of the 8 GSMs occurs anywhere in the ChIP-Atlas list, because those reads are controlled (dbGaP). So these experiments are absent from ChIP-Atlas, and the dedup did not miss them.
- EpiATLAS: 6,136 of 7,764 records have only EGA or JGA runs. Those reads are controlled, so ChIP-Atlas cannot hold them. Of the 1,628 records with public runs, 1,392 (85.5%) were linked; 342 run tokens did not map.
- 132 read sets hold 2 or more ENCODE experiments. These are ENCODE experiments that share runs (for example a re-released experiment).
- 51 ChIP-Atlas experiments match ENCODE experiments with status archived (`encode_archived.py`). Archived experiments are outside the released set, so they stay counted as ChIP-Atlas-only. They are excluded from the AlphaGenome estimate (section 8).

**Second-method check** (`spot_check_chipatlas_vs_encode.tsv`). For 20 ChIP-Atlas experiments (seed 0; 10 that the dedup linked to ENCODE, 10 unlinked ones from cell types that ENCODE also profiles), I queried the ENCODE portal directly by each SRA run, by the GSM and by the SRX text. 19 of 20 agreed. All 10 links were confirmed with the same ENCSR. The one disagreement is SRX190011 (K562 H3K27me3). It traces to ENCSR000DWC, whose status is archived, so it is outside the released set by design. It is one of the 51 archived matches above.

**ChIP-Atlas re-uploads** (`chipatlas_suspected_reuploads.tsv`). Two ChIP-Atlas experiments were flagged as one library when one of their runs has the same read count and the same base count (runs with at least 100,000 reads). This found 1,455 groups with 3,602 experiments. 1,145 groups span 2 or more SRA studies, which is the GEO SuperSeries and re-deposit pattern. 92 groups span 2 assays, for example one library labelled both input and ChIP. Collapsing the same-assay groups would remove at most 1,658 more experiments. The tables below do not collapse them.

## 3. (a) Unique experiments per assay

ENCODE / ChIP-Atlas / EpiATLAS columns are records per source. The deduplicated columns are read sets. In the deduplicated columns, a read set is "BAM released" if any member has a released BAM; else it is "reads only" if any member has public reads. Source: `per_group_experiments.tsv`, `per_assay_experiments.tsv`.

| assay | ENCODE (BAM / reads only / no public reads) | ChIP-Atlas (reads only) | EpiATLAS (BAM) | deduplicated total | dedup BAM released | dedup reads only, needs alignment |
|---|---|---|---|---|---|---|
| DNase-seq | 3,144 (1,460 / 1,118 / 566) | 4,604 | 0 | 6,023 | 1,459 | 3,998 |
| ATAC-seq | 463 (463 / 0 / 0) | 48,776 | 0 | 48,401 | 463 | 47,926 |
| histone, 110 candidate marks | 4,077 (4,059 / 16 / 2) | 39,829 | 5,339 | 42,237 | 8,452 | 33,743 |
| CTCF | 457 (457 / 0 / 0) | 2,275 | 0 | 1,987 | 457 | 1,530 |
| POLR2A | 165 (165 / 0 / 0) | 4,352 | 0 | 4,346 | 165 | 4,181 |
| ChIP input control | 1,810 (1,797 / 13 / 0) | 18,504 | 870 | 18,637 | 2,359 | 16,275 |
| bulk RNA-seq | 2,185 (1,171 / 1,010 / 3, 1 hg19-only) | none | 1,555 quantification | 3,690 | 1,157 | 1,135, plus 1,395 quantification only |

Arithmetic, DNase-seq: 1,459 + 3,998 + 566 (restricted, no public reads) = 6,023. ENCODE DNase-seq "reads only" is real. For example, ENCSR767KPT and ENCSR488KHZ have released fastqs, peaks and a bigwig, and no bam.

Six core marks (`per_assay_experiments.tsv`):

| mark | ENCODE | ChIP-Atlas | EpiATLAS | dedup total | dedup BAM | dedup reads only |
|---|---|---|---|---|---|---|
| H3K27ac | 631 | 12,100 | 1,565 | 13,093 | 2,047 | 11,046 |
| H3K4me3 | 712 | 7,145 | 799 | 7,360 | 1,327 | 6,033 |
| H3K27me3 | 588 | 6,934 | 675 | 7,137 | 1,108 | 5,988 |
| H3K4me1 | 562 | 3,438 | 963 | 3,919 | 1,360 | 2,559 |
| H3K9me3 | 540 | 2,515 | 642 | 2,710 | 1,040 | 1,670 |
| H3K36me3 | 559 | 1,693 | 695 | 1,962 | 1,086 | 875 |

Of the 110 candidate marks, 26 have 50 or more deduplicated experiments, and 33 have at least one released BAM. Every mark outside the ENCODE and EpiATLAS sets (for example H2AK119ub 196, H4K20me3 189, H3K36me2 172) is reads only.

## 4. (b) Cell types and donors

Cell types are counted as distinct names after lower-casing and removing punctuation. ChIP-Atlas "Unclassified" and "NA" (5,090 experiments) count as no cell type. Source: `per_group_celltypes.tsv`, `per_assay_celltypes.tsv`.

| assay | ENCODE cell types (donors) | ChIP-Atlas cell types (donor labels) | EpiATLAS cell types (donors) | dedup cell types | dedup cell types with a BAM |
|---|---|---|---|---|---|
| DNase-seq | 447 (716) | 378 (426) | 0 | 596 | 369 |
| ATAC-seq | 206 (178) | 1,132 (727) | 0 | 1,280 | 206 |
| histone, candidate | 269 (369) | 1,473 (769) | 244 (878) | 1,678 | see `per_assay_celltypes.tsv` |
| CTCF | 168 (200) | 349 (129) | 0 | 393 | 168 |
| POLR2A | 57 (36) | 326 (16) | 0 | 333 | 57 |
| control | 299 (386) | 1,448 (548) | 236 (469) | 1,672 | 373 |
| RNA-seq | 916 (1,076) | 0 | 196 (682) | 1,003 | 281 |

- ENCODE donors are donor accessions. EpiATLAS donors are `harmonized_donor_id`. ChIP-Atlas donors are free-text submitter labels (keys donor, individual, patient and similar), so they are not harmonized and not comparable.
- The names do not join well across sources. Only 338 of 3,261 name keys occur in 2 or more sources. The ChIP-Atlas vocabulary differs from ENCODE terms (for example "hESC H1" and "H1", "HeLa" and "HeLa-S3"). So the deduplicated cell-type counts are upper bounds. A read set linked to ENCODE takes the ENCODE term.

## 5. (c) Single-end vs paired-end and read length

ENCODE layout and read length come from fastq `run_type` and `read_length` (median over the experiment's fastqs). ChIP-Atlas values come from ENA: layout from `library_layout`, and read length = base_count / read_count, divided by 2 for paired runs. EpiATLAS values come from `paired_end` and `original_read_length`. Source: `layout_readlength_by_group.tsv`, `layout_readlength_by_assay.tsv`.

| assay, source | n | SE | PE | mixed | unknown | read length p10 / median / p90 |
|---|---|---|---|---|---|---|
| DNase-seq, ENCODE | 3,144 | 491 | 2,002 | 85 | 566 | 20 to 151 (min, max); median 76 |
| DNase-seq, ChIP-Atlas | 4,604 | 1,460 | 3,144 | 0 | 0 | min 20, median 50, max 151 |
| ATAC-seq, ENCODE | 463 | 8 | 455 | 0 | 0 | min 33, median 100, max 151 |
| ATAC-seq, ChIP-Atlas | 48,776 | 6,053 | 42,711 | 0 | 12 | min 8, median 71, max 302 |
| histone, ENCODE | 4,077 | 2,254 | 1,117 | 107 | 599 | 36 / 67 / 76 |
| histone, ChIP-Atlas | 39,829 | 23,212 | 16,577 | 0 | 40 | 36 / 52 / 124 |
| histone, EpiATLAS | 5,339 | 3,752 | 1,587 | 0 | 0 | 36 / 45 / 100 |
| CTCF, ENCODE | 457 | 350 | 103 | 2 | 2 | 36 / 76 / 100 |
| CTCF, ChIP-Atlas | 2,275 | 1,481 | 794 | 0 | 0 | 36 / 66 / 101 |
| POLR2A, ENCODE | 165 | 72 | 93 | 0 | 0 | 30 / 76 / 100 |
| POLR2A, ChIP-Atlas | 4,352 | 2,846 | 1,506 | 0 | 0 | 36 / 51 / 150 |
| control, ENCODE | 1,810 | 903 | 780 | 16 | 111 | 36 / 76 / 100 |
| control, ChIP-Atlas | 18,504 | 11,590 | 6,912 | 0 | 2 | 38 / 72 / 150 |
| control, EpiATLAS | 870 | 595 | 275 | 0 | 0 | 36 / 51 / 100 |
| RNA-seq, ENCODE | 2,185 | 527 | 1,610 | 3 | 45 | 75 / 76 / 101 |
| RNA-seq, EpiATLAS | 1,555 | 449 | 1,106 | 0 | 0 | 75 / 100 / 101 |

- ENCODE "unknown" layout is mostly Roadmap experiments on the ENCODE portal that have a BAM and no fastq (582 histone, 109 control), plus the 566 restricted DNase-seq experiments.
- The PE share differs by source and assay. ChIP-Atlas histone is 58% SE (23,212 of 39,829); ENCODE histone is 55% SE of all 4,077 (67% of the 3,371 with a pure layout); ATAC-seq is PE in 98% of ENCODE and 88% of ChIP-Atlas. Read-length bins per group are in `layout_readlength_by_group.tsv`.
- ChIP-Atlas ATAC-seq read lengths down to 8 bp, and 4,601 ATAC-seq titles that name single-cell methods (10x, scATAC, snATAC, multiome), show that ChIP-Atlas ATAC-seq includes single-cell libraries. This survey did not remove them; the count of 4,601 is a lower bound.

## 6. (d) Replicate ladder

A group is one (cell type, assay). Counts are groups with 2 or more experiments, and groups with 2 or more labs. Labs are the ENCODE lab, the EpiATLAS data-generating centre, and, for ChIP-Atlas, the SRA study accession as a proxy. The proxy over-counts labs, because one lab can deposit several studies. Within-experiment ENCODE replicates are not counted here. Source: `replicate_ladder_by_assay.tsv`, `replicate_ladder_by_group.tsv`.

| assay | ENCODE >=2 exp / >=2 labs | ChIP-Atlas >=2 exp / >=2 studies | EpiATLAS >=2 exp / >=2 centres | dedup, all: >=2 exp / >=2 labs | dedup, BAM released: >=2 exp / >=2 labs |
|---|---|---|---|---|---|
| DNase-seq | 241 / 23 | 296 / 68 | none | 367 / 94 | 163 / 22 |
| ATAC-seq | 52 / 3 | 970 / 423 | none | 990 / 424 | 52 / 3 |
| H3K27ac | 101 / 27 | 917 / 459 | 108 / 28 | 1,018 / 497 | 172 / 65 |
| H3K4me3 | 127 / 45 | 580 / 302 | 112 / 38 | 681 / 351 | 190 / 88 |
| H3K27me3 | 110 / 39 | 466 / 210 | 99 / 33 | 556 / 257 | 168 / 80 |
| H3K4me1 | 108 / 32 | 392 / 168 | 105 / 33 | 477 / 218 | 168 / 76 |
| H3K9me3 | 102 / 32 | 310 / 94 | 98 / 33 | 375 / 148 | 162 / 77 |
| H3K36me3 | 120 / 40 | 239 / 77 | 109 / 33 | 312 / 133 | 179 / 83 |
| all candidate histone marks | 703 / 223 | 3,868 / 1,490 | 631 / 198 | 4,287 / 1,799 | 1,074 / 477 |
| CTCF | 66 / 46 | 286 / 96 | none | 261 / 145 | 66 / 46 |
| POLR2A | 33 / 21 | 239 / 105 | none | 239 / 116 | 33 / 21 |
| control | 182 / 89 | 1,037 / 652 | 120 / 39 | 1,166 / 739 | 236 / 133 |
| RNA-seq | 174 / 80 | none | 118 / 25 | 248 / 135 | 147 / 68 |

The cross-lab rung with a released BAM is thin for ATAC-seq (3 groups) and DNase-seq (22 groups). ChIP-Atlas holds most cross-lab candidates for every assay, and those need alignment.

## 7. Cross-assay view per cell type

For each cell type, the candidate assays are DNase-seq, ATAC-seq, CTCF, POLR2A and each candidate histone mark (each mark counts as one assay). Control and RNA-seq are counted separately. Source: `celltype_coverage_k.tsv`; the deduplicated per-cell-type list is `celltype_coverage_dedup.tsv`.

| scope | cell types with >=3 assays (with RNA / with control / with both) | >=5 assays | >=8 assays |
|---|---|---|---|
| ENCODE only | 259 (179 / 259 / 179) | 221 (169 / 221 / 169) | 140 (119 / 140 / 119) |
| ChIP-Atlas only | 879 (0 / 800 / 0) | 519 (0 / 493 / 0) | 260 (0 / 260 / 0) |
| EpiATLAS only | 228 (168 / 228 / 168) | 202 (156 / 202 / 156) | 0 |
| all sources, deduplicated | 1,075 (274 / 1,002 / 267) | 697 (256 / 680 / 255) | 315 (146 / 314 / 146) |
| BAM released only, deduplicated | 330 (175 / 330 / 175) | 290 (166 / 290 / 166) | 139 (117 / 139 / 117) |
| BAM released, plus EpiATLAS RNA quantification | 330 (242 / 330 / 242) | 290 (230 / 290 / 230) | 139 (121 / 139 / 121) |

- EpiATLAS has 6 marks and no accessibility, so no EpiATLAS cell type reaches 8 assays by itself.
- ChIP-Atlas holds no RNA-seq, so its "with RNA" column is 0. A ChIP-Atlas cell type can still get RNA-seq from ENCODE or EpiATLAS when the names join. They join poorly (section 4), so the "all sources" RNA counts are lower bounds and the cell-type counts are upper bounds.
- RNA-seq matching to the exact biosample (spec section 2) was not done here. "With RNA" means the same cell-type name only.

## 8. Tracks plausibly outside AlphaGenome's training set (estimate)

**This is an estimate.** A deduplicated read set counts as outside when it has no ENCODE released member and no sign of ENCODE origin. Read sets were dropped when (1) the ChIP-Atlas or ENA title names ENCODE or carries an ENCODE accession, (2) they match an archived ENCODE experiment, or (3) the EpiATLAS centre is ENCODE or NIH Roadmap (Roadmap data is hosted on the ENCODE portal). AlphaGenome 2's exact training list was not read, so this is an upper bound on what is truly unseen. RNA-seq is excluded. Source: `alphagenome_outside_estimate.tsv`, `alphagenome_outside_epiatlas_by_centre.tsv`.

| assay group | deduplicated read sets | outside (estimate) | of which BAM released (EpiATLAS) | of which reads only (ChIP-Atlas) | cell types |
|---|---|---|---|---|---|
| DNase-seq + ATAC-seq | 54,424 | 50,739 | 0 | 50,727 | 1,191 |
| histone, candidate | 42,237 | 37,888 | 4,132 | 33,716 | 1,483 |
| CTCF | 1,987 | 1,518 | 0 | 1,518 | 262 |
| POLR2A | 4,346 | 4,172 | 0 | 4,172 | 298 |
| control | 18,637 | 16,877 | 620 | 16,254 | 1,475 |
| all | 121,631 | 111,194 | 4,752 | 106,387 | 2,191 distinct |

The 4,132 outside histone tracks with a released BAM all come from EpiATLAS centres other than ENCODE and Roadmap: BLUEPRINT 2,317, CEEHRC-CEMT 774, CEEHRC-McGill 380, GIS 282, DEEP 217, AMED-CREST 156, EpiHK 6. They cover the 6 core marks only. Every outside accessibility, CTCF and POLR2A track needs alignment.

## 9. Agreement with the t157 source report

Source: `t157_reconciliation.tsv`. Every t157 number was reproduced, or the difference has a known cause.

| quantity | t157 | t399 | reason |
|---|---|---|---|
| ENCODE ATAC-seq, DNase-seq | 463, 3,144 | 463, 3,144 | same |
| ENCODE H3K27ac (example; all 6 core marks behave the same) | 458 | 631 | t157 counted Histone ChIP-seq only; t399 adds 173 Mint-ChIP-seq. Histone ChIP-seq alone is 458 in both. |
| ENCODE ChIP controls | 1,635 | 1,810 | t399 adds 175 Control Mint-ChIP-seq. Control ChIP-seq alone is 1,635. |
| ChIP-Atlas panel non-control | 91,441 | 91,441 | same file. Arithmetic: 48,776 ATAC-seq + 4,604 DNase-seq + 38,061 panel-mark histone = 91,441. t399 also counts 77 candidate marks outside the panel (1,768 experiments), CTCF and POLR2A. |
| ChIP-Atlas input controls | 18,504 | 18,504 | same |
| EpiATLAS observed histone | 5,339 | 5,339 | same |
| EpiATLAS histone with public reads | 894 | 1,207 | t157 also required each run to be found public at ENA or ENCODE. 1,207 matches t157's own "ENCODE or Roadmap data" count. All 5,339 have a public `noseq.bam`. |
| EpiATLAS input controls | 1,777 | 870 | t157 counted one per (epigenome, control set). t399 counts distinct control read sets, because one control read set is shared by up to 167 epigenomes. |

## 10. What could not be measured

- **ChIP-Atlas lab.** ChIP-Atlas and ENA give no lab name for GEO submissions (center name "GEO"). The SRA study is used as a proxy, and it over-counts labs.
- **Cross-source cell-type identity.** No ontology map exists for ChIP-Atlas names. Merged cell-type counts are upper bounds.
- **RNA-seq outside ENCODE and EpiATLAS.** SRA bulk RNA-seq was not surveyed, per the spec's RNA sources.
- **EpiATLAS RNA-seq BAM.** None is released; only quantification and bigwigs.
- **Single-cell libraries in ChIP-Atlas ATAC-seq.** Flagged by title only (4,601, a lower bound); not removed.
- **Re-uploads.** Flagged by run fingerprint only; not collapsed (at most 1,658 more).
- **Read quality.** No depth, mapping-rate or duplicate-rate filter was applied. ChIP-Atlas processing logs hold these values (`work/chipatlas_hg38.tsv` in the scratch folder).
- **IHEC data portal API.** Not queried. The EpiATLAS release files and directory listings gave every field needed.
- No portal rate-limited the crawl.
