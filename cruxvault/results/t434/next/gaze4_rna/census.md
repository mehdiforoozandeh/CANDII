# Census of the fourth data gaze: EIC tracks with RNA-seq expression

Every number is in `numbers.json` under `census`, `windows`, `cache_meta` or `forward.a1`, or in `cell_match.tsv` and `downloads.tsv`.
All statistics here are from the discovery chromosomes (chr1 for fits, chr8 and chr21 for tests).

## Cell types and RNA-seq

- `cell_match.tsv` has 51 EIC cell types. 40 have a matched RNA-seq experiment in the ENCODE portal: 32 on the same donor, 8 on the same biosample term only. 11 have none
  (C06, C08, C12, C14, C16, C19, C22, C25, C31, C38, C51: no released total or polyA plus RNA-seq with GRCh38 gene quantifications).
- 23 matched experiments are total RNA-seq and 17 are polyA plus RNA-seq. 18 have two or more biological replicates. The T47D experiment is a DMSO vehicle treatment.
- The RNA-seq comes from 8 labs. One lab (Gingeras, CSHL) supplies 19 of the 40.
- 60 files were downloaded (655,179,564 bytes, all md5 sums correct, all GENCODE V29 gene quantifications with TPM and expected counts).
- 265 of the 312 non-control tracks are in the 40 cell types: 226 training tracks and 39 validation tracks. The 39 validation tracks are in 22 cell types.

## Genes

- Protein-coding genes with a chosen TSS: chr1 2,061; chr8 702; chr21 220; chr12 1,038; chr17 1,186. The discovery tests use 2,942 genes less the chr1 genes used for fits.
- The TSS of a gene is the annotated TSS with the highest training-average H3K4me3 signal. It is the same for every cell type.
- Each gene has 96 strand-oriented summaries per track: TSS and TES profiles (10 kb, 250 bp steps), 10 body deciles, 4 flanks to 50 kb, 2 unoriented rings (5 to 20 kb and 20 to 100 kb).

## Expression

- Expression is log2(TPM + 1) with TPM renormalized over protein-coding genes. The mean expression of the other cell types explains 70% of the variance of a cell type's expression (median R2 0.697).
- The cell-specific part (expression minus the mean of the other cell types) has a variance of 1.79. The replicate noise variance is 0.020 (18 cell types). The reliability of the cell-specific part is 0.99.
- Two cell types are more similar in expression when their RNA-seq is from the same lab (+0.27 in correlation, permutation p = 0.0005) or the same RNA-seq type (+0.21, p = 0.0005). The match quality does not matter (+0.02, p = 0.12).

## Tracks at genes

- Transform: arcsinh(count / track mean) at 25 bp, then the mean over the valid bins of a gene region. Noise floor: pseudo-replicates of the same experiment.
- Correlation of the cell-specific part of a track with the cell-specific part of expression (median over cell types): DNase-seq at promoters 0.43, H3K27ac at promoters 0.46,
  H3K4me3 at promoters 0.34, H3K79me2 at promoters 0.43 and in bodies 0.37, H3K36me3 in bodies 0.24, H3K27me3 -0.10, H3K9me3 about 0.

## Pilot-model predictions

- The pilot model (trained on chr1) was run on CPU over tiles that cover protein-coding loci: 1,108 tiles on chr8 and 319 on chr21 (20% and 17% of each chromosome), 1,530 on chr12 and 1,430 on chr17.
- Median squared error over the 90 discovery target-by-chromosome sets: pilot model 0.299, linear baseline 0.203, cross-cell average 0.364, noise floor 0.143. The pilot model beat the linear baseline in 2 of 90.

## Limits of the census

- The track index has 52 cell labels and the match table has 51 cell types. The 52nd label was not checked.
- 8 matches are on the biosample term only. A different donor adds biological variation to every comparison with expression.
