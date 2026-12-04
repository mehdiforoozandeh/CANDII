# ENCSR806XIU: why chr1-chr10 has about 3 times the read density

Task: crux t400 (the store-row check of ENCSR806XIU). Date: 2026-12-02. Evidence: `out/`, rebuilt by `bash runall.sh`.
Note: the id t400 is also used by the ENCODE-counts task, whose evidence is `results/t400/`. This folder has its own name to keep the two apart.

## Result

The cause is a truncated ENCODE source file, which our build cut in a way that removed whole chromosomes.

1. ENCODE file ENCFF033XNT (replicate 1, read 2) is truncated on the ENCODE portal itself. Its released md5 (`0a461c61…`) equals the md5 of our copy. It is 1.04 GB, and its mate ENCFF699YPR (read 1) is 1.66 GB. The portal gives no read count for it. The mate has 27,423,113 reads (`out/portal_fastqs.json`).
2. Our FASTQ repair step (`tools/onion_data/fastq_uniform.py`, `prepare_reads`) found the truncation. It kept the first 16,647,282 complete read pairs of both mates, i.e. 60.7 % of the reads. This is above the 0.5 floor (`MIN_KEPT_FRACTION`), so the build went on. The provenance records this (`out/br1_provenance.json`, `notes.truncated_reads`).
3. The repair assumes that read order in a FASTQ is random. The order in this file follows genome coordinates (chr1, chr2, … in natural order). Thus the cut kept chr1 to chr10 at 84 Mb and dropped the rest.
   - Replicate 1 (`br1`) has normal depth on chr1-chr9 (1.2 to 1.4 times br2). On chr10, depth stops at 84 Mb of 133 Mb (`out/br1_cut.txt`). On chr11-chr22 and chrX, the mean count is 0.00 to 0.01.
   - The genome up to chr10:84 Mb is 57 % of the chr1-chrY length (1,758.9 / 3,088.3 Mb). This agrees with the 60.7 % of reads kept.
4. The pooled row adds br1 and br2. So the pooled row has br1 + br2 on chr1-chr10 and only br2 on chr11 and after. The ratio of mean count chr1-10 to chr11-22 is 2.76 in the pooled row. The control ENCSR720GSE gives 1.22, and br2 alone gives 1.24 (`out/chrom_means.txt`).

The two stores agree. The extension store (eic_v1_3) passed its overlap gate on this row with 0 differing bins. Its pooled means (chr1 6.30, chr15 1.73) are the Fir job 8040084 numbers. Thus the defect is in the reads, upstream of both counting rules and of the count-to-p conversion.

The ENCODE 2019 truth bigWig is even across chromosomes (mean 0.32 to 0.39 on chr1-chr19). Thus ENCODE processed a complete copy of replicate 1 at that time.

Search scope: I read the `truncated_source` flag in every provenance file of the overlap store, on Fir (2,840 rows) and Nibi (3,400 rows). Only the 10 ENCSR806XIU rows carry it. Other causes of chromosome imbalance (that is, causes without this flag) were not scanned.

## Rows that carry the defect

Nine store rows are defective. I measured them in the overlap store (eic_v1_2, `/scratch/mforooz/onion/measurements`) and, for two rows, in the extension store (eic_v1_3, `/scratch/mforooz/onion/measurements_ext`). The extension store is gated bit-exact to the overlap store. The read-start store (`/scratch/mforooz/rs392/store`) holds the same 11 rows, counted from the same tagAligns; I did not measure it. All rows have `in_eic = val`, track C25M21 (H3K4me2, cell C25).

| row | state | chr1-10 / chr11-22 |
|---|---|---|
| ENCSR806XIU.br1.uniform.base | defective: no reads after chr10:84 Mb | 996 |
| ENCSR806XIU.pooled.uniform.base | defective | 2.76 |
| ENCSR806XIU.pooled.uniform.{crop36, crop50} | defective | 2.88, 2.81 |
| ENCSR806XIU.pooled.uniform.{depth0.125, depth0.25, depth0.50} | defective | 2.76 each |
| ENCSR806XIU.pooled.uniform.{mapq0, nodedup} | defective | 2.64, 2.65 |
| ENCSR806XIU.br2.uniform.base | clean (replicate 2 only; flagged by the experiment-level note) | 1.24 |
| ENCSR806XIU.pooled.uniform.se | clean (uses read 1 only, which is complete) | 1.18 |

## What uses these rows

1. Training (mode `train`, default config): not used. The loader (`tools/minicandi/dataset.py`) reads only `in_eic = train` rows. The leave-one-cell-out average excludes validation rows, and a file that sums one raises `RoleError`.
2. The final EIC model with `train_on_validation` (PI ruling 21): it would train on all 11 rows and add the pooled base row to the H3K4me2 average. No committed config on main, the blind-scoring branch or the retrain branch sets this key. The blind model `rcp_combo_w2x_unet/seed0_blindavg` does not set it (its `run.json` on Nibi).
3. EIC validation board: the pooled base row is the imputation target of track C25M21 (leave-one-assay-out, inputs are the nine C25 training rows). Every validation board that scores C25M21 is affected for that one track. These include the t390 validation boards and the t399 floor probe.
4. Correction (denoising) pairs, split `val`: 86 pairs in `pairs.tsv` of eic_v1_2 and eic_v1_3. 76 pairs are within ENCSR806XIU, and 6 of these are never-trained pairs. 10 pairs are `other_cell_type` pairs between the pooled base row and five H3K4me2 rows of other cells. The blind-tv evaluation set (`eval/eic_v1_2_blind_tv/evalset_blind.json`, Nibi) holds the C25M21 target and at least the 72 within-experiment pairs whose target is an ENCSR806XIU row.
5. Blind board: not affected. The blind-tv evaluation set has 89 blind targets. None is H3K4me2 and none is in cell C25. Thus the row is never an input to a blind target.

## Recommended fix (needs the PI's yes; nothing was rebuilt or deleted)

1. Rebuild replicate 1 as single-end from the complete read 1 (ENCFF699YPR, 27.4 M reads). Then rebuild the nine defective rows in the three stores. Replicate 2 is single-end already, and ENCODE flags the experiment as "mixed run types", so a single-end replicate 1 does not add a new kind of row. Cost: one build-list row (alignment and arms), as in the November tail builds.
2. Until then, drop the nine defective rows from scoring: the C25M21 validation target and the 86 correction pairs. Keep the two clean rows.
3. Add a guard to the build: after a truncated-source repair, refuse the row when per-chromosome depth is uneven (for example, the chr1-10 to chr11-22 ratio departs from the control's ratio by more than 1.5 times). The repair kept the reads that pass the fraction floor, but it cannot see read order.
4. A follow-up scan of all store rows for chromosome imbalance would find defects that have no truncation flag. This reads about 2,800 count files and needs a batch job, not the login node.
