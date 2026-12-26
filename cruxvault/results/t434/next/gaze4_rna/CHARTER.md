# Charter of the fourth data gaze (signal tracks with RNA-seq gene expression)

Task t434, 2026-12-25. Written before any look. The coordinator's brief agreed the charter in advance. The PI was not asked again.

## Aim

Method. A lead is important when it changes a design or modelling choice of miniCANDI or CANDI.

## Data in

- **Signal tracks:** the challenge dataset version `eic_v1_7_acc34of34` on Solar (`/project/compbio-lab/mfa76/eic/eic_v1_7_acc34of34/tables_solar`).
  Rows with `in_eic = blind` are dropped at the table read. No blind file is opened.
  Size: 367 pooled measurements (321 training, 46 validation; controls included), 51 cell types, 35 assay types.
- **RNA-seq:** processed gene quantification files of the standard ENCODE RNA-seq pipeline (GRCh38, GENCODE-annotated, TPM and expected counts), downloaded
  from the ENCODE portal straight to Solar. One matched experiment per EIC cell type where one exists. `downloads.tsv` records each match.
  Preference order: (1) total or polyA-plus RNA-seq, (2) the same donor as the EIC tracks, (3) the same biosample term only (flagged as weaker), (4) more replicates.
- **Annotation:** GENCODE V44 basic genes and CpG islands from the third gaze's download folder (`/project/compbio-lab/mfa76/gaze3/annot/dl`). hg38.
- **Cache of the third gaze** (`/project/compbio-lab/mfa76/gaze3`, read only): 25 bp count arrays, linear-baseline predictions, pilot-model predictions.
- **Pilot model:** `/project/compbio-lab/mfa76/t434_iter/runs/c1_base/seed0` (about 1 million parameters, trained on chr1 only).
  New predictions on gene-tiled windows are made on CPU for this gaze.

## Fairness rule carried on every lead

The model trains on EIC data and the reference sequence only. RNA-seq is an external experiment. RNA-seq is NOT usable as a model input or as a training
target for the challenge entry. Each lead carries one of two flags:
- **(i) usable now:** the design choice needs no RNA at run time (an annotation-derived feature, an expression proxy computed from the cell's own marks, a loss or evaluation weight, an architecture prior).
- **(ii) later model only:** the lead informs CANDI trained on Epi4D, where RNA-seq could be an assay.

## Split

- **Discovery chromosomes:** chr1, chr8, chr21 (chr21 from bin 400,000). Gene-level fits use chr1 and are tested on chr8 and chr21. Pilot-model residuals are read on chr8 and chr21 only (the pilot model trained on chr1).
- **Confirmation chromosomes:** chr12 and chr17. Chosen now, 2026-12-25, before any look. No gaze opened them (the first two gazes opened chr1, chr8, chr21; the third gaze also opened chr10 and chr19).
  The cache and the predictions for chr12 and chr17 are built at the start, but no statistic is computed on them before `ATTACK.md` is committed. They are opened once, for all surviving leads together.
- **Independent units:** cell types, and genes grouped by cell type. Never bins. A claim about a new cell type is tested with the cell type held out (leave-one-cell-type-out), in addition to the chromosome split.
- **Expression measurements of the confirmation chromosomes** are loaded into the matrix with the rest, but the analysis code selects genes by chromosome and does not read them before the attack step.

## Known and boring (not to be rediscovered)

Depth dominates. About 30% of a histone track at 25 bp is noise. Cross-assay information lives at 1 kb and above. The cross-cell mean plus 3 directions matches
the best mix of cells. The remaining error sits in the top 20% of bins. The plain model loses to a neighbor-cell ridge on long-domain marks. Sequence mostly
predicts a lab-specific GC response and is redundant once same-cell tracks are known. CpG islands carry about twice the excess error at equal predicted level,
for the model and a linear baseline alike. The best mix of other tracks differs at CpG islands and start sites (7% and 12% lower error there).

## Questions

1. **Expression and tracks, both directions.** How much of expression is readable from the cell's tracks, by assay and by gene region (promoter, gene body, flanks, distal windows), in held-out cell types?
   The reverse: how much of each assay's cell-specific signal at genes does expression explain beyond the cross-cell average and beyond the cell's other assays?
2. **Model error and expression.** Where is the pilot model's error tied to expression: by expression level and by cell-type specificity of the gene; at promoters, along gene bodies, at the 3' end; on the transcribed strand against the other?
3. **Gene-structure priors usable without RNA.** Strand, gene length, position along the gene body, bidirectional promoters, gene density. Do signal profiles along genes follow a shape that an annotation-aware input could supply?
   How well does an expression proxy computed from the cell's own marks stand in for measured expression in these analyses?
4. **Cell identity.** Do the expression-derived and the epigenome-derived similarity structures between cell types agree? Does expression predict the good neighbor cell types for imputation better than the cell's available assays do?
5. **Evaluation.** Would weighting or stratifying validation error by expressed, cell-type-specific genes change which model looks better (pilot model against the linear baseline)?

Lenses opened by a finding may be added. Every look goes in `leads.tsv`, nulls included.

## Transform, baselines, noise floors

- Track transform: `t = arcsinh(count / mean count of the track)` at 25 bp, as in the earlier gazes. A gene-region summary is the mean of `t` over the valid bins of the region.
- Expression: `log2(TPM + 1)`, mean over replicates. The noise floor of expression is the difference between replicates where replicates exist.
- Baselines for a track: the cross-cell average (mean of the same assay in the other training cell types), and the linear baseline of the third gaze (ridge on the other tracks of the same cell, fitted on chr1).
- Baseline for expression: the cross-cell mean expression of the gene (other cell types).
- Noise floor of a validation track: squared difference of its two pseudo-replicates (a random split of the reads), divided by 4.

## Confounds named in advance

Lab and cell type are confounded in the EIC data. RNA-seq subtype (total against polyA-plus) and RNA-seq lab differ between cell types. A term-only biosample match
is a different donor or a different batch of the cells. Tissue samples are mixtures of cell types.

## Budget

About 150 CPU-h, 6 to 8 hours of wall time, at most 16 CPUs and 64 GB at once on Solar, no GPU, under 30 GB of disk in `/project/compbio-lab/mfa76/gaze4_rna`. Stop at 5 conjectures.
