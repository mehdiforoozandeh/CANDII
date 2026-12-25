# Charter of the third data gaze (sequence and annotations)

Task t434, 2026-12-25. Written before any look. The charter was agreed in advance by the
coordinator's brief; the PI was not asked again.

## Aim

Method. A lead is important when it changes a design choice of miniCANDI or CANDI.

## Data in

- **Dataset:** the challenge dataset version `eic_v1_7_acc34of34` on Solar
  (`/project/compbio-lab/mfa76/eic/eic_v1_7_acc34of34/tables_solar`). Rows with `in_eic = blind`
  are dropped at the table read. No blind file is opened.
- **Experiments:** 367 pooled base views: 267 training tracks, 45 validation tracks and 55
  input controls. In the PI's size terms: 51 training cell types, 35 assay types, 312
  non-control measurements.
- **Sequence:** hg38 (`genome/dna.h5`), and the genome mask (`mask.h5`: no N base, not in the
  ENCODE blacklist).
- **Public annotations**, each recorded in `downloads.tsv`: RepeatMasker, CpG islands,
  segmental duplications, GENCODE V44 basic genes (UCSC tables), phastCons 100-way, JASPAR 2024
  core vertebrate motifs, Umap 36-mer mappability, ENCODE candidate cis-regulatory elements.
- **Model:** the plain pilot model (`/project/compbio-lab/mfa76/t434_iter/runs/c1_base`, seeds 0
  and 1, trained on chr1 only, 64,000 windows). It gives predictions for the 45 validation
  targets on random 25.6 kb windows.

## Split

- **Discovery:** chr1, chr8, chr21 (chr21 from 10 Mb). The first two gazes opened only these.
- **Confirmation:** chr10 and chr19. Chosen now. Nobody has opened them. The cache and the model
  predictions are built for them now, but no statistic is computed on them before the attack
  step, where they are opened once for all surviving leads together.
- chr1 is the training chromosome of the pilot model. Model residuals are read on chr8 and
  chr21 in discovery, and on chr10 and chr19 in confirmation.
- **Unit of replication:** experiments and cell types. Never bins.

## Known and boring (not to be rediscovered)

Depth dominates. About 30% of a histone track at 25 bp is noise. Cross-assay information lives
at 1 kb and above. The cross-cell mean plus 3 directions matches the best mix of cells. The
remaining error sits in the top 20% of bins. The plain model loses to a neighbor-cell ridge on
long-domain marks, more at 5 to 25 kb. Five DNA-input variants of the model added no measurable
value. GC, mappability and repeats do not explain read-sampling noise (t138).

## Questions

1. Why does the sequence input not help? How much of the cell-invariant part of a track (the
   cross-cell mean) and of the cell-specific part can sequence features explain, at 25 bp, 1 kb
   and 10 kb, on held-out positions? Is that part already carried by the cross-cell average input?
2. Where does the residual of the model line up with sequence or annotation (repeat family, CpG
   islands, motifs and their orientation, gene structure, TSS distance, conservation)?
3. Does any annotation mark positions where the cell-specific signal is predictable from other
   assays in a different way (an interaction that a uniform trunk would miss)?
4. Which signal classes are mapping or copy-number artifacts tied to sequence, which the loss
   should mask or down-weight?

Lenses opened by a finding may be added. Every look goes in `leads.tsv`, nulls included.

## Fairness rule carried into every lead

The model may use only EIC data and the reference sequence. A lead that needs an external
experimental track as a model input is flagged "not usable as input under the fair-data rule;
usable as analysis or as a sequence-derived proxy". Annotations derived from the sequence (CpG
islands, repeats, motifs) or from the gene catalog are usable. The candidate cis-regulatory
elements are derived from ENCODE experiments, so they are analysis-only.

## Budget

About 150 CPU-h, 6 hours of wall time, at most 20 CPUs and 80 GB at once on Solar, under 60 GB
of disk. Stop at 5 conjectures.

## Transform and baseline

As in the first gaze: `t = arcsinh(count / mean count of the experiment)`. The baseline is the
linear ladder of the first gaze (cross-cell mean, principal directions, the cell's other assays,
smoothed copies), fitted on chr1.
