# How comparable work splits its data (survey, 2026-12-04)

A read-only agent wrote this survey from the vault's raw texts and the web. Paths are under `cruxvault/raw/` (R) and `cruxvault/wiki/` (W). A fact marked "unverified" has no source.

| method | held-out axis | fractions | leakage controls | processing-covariate balance | baseline | source |
|---|---|---|---|---|---|---|
| AlphaGenome 2, imputation | tracks in known conditions | 184 test tracks in 30 conditions; 26 validation tracks in 12 | a condition must keep at least one training track | single-end and paired-end are separate output channels | channel mean, Avocado, nearest 5 tracks | R gayoso-2026-alphagenome2.pdf |
| AlphaGenome, sequence | genomic regions | 8 blocks: 6 train, 1 validation, 1 test | windows overlapping training by 1 Mb are dropped | not applicable | other models | R gayoso-2026-alphagenome2.pdf |
| Borzoi | genomic regions | 8 partitions; about 75% train | orthologous regions in one partition | not mentioned | none | R linder-2025-borzoi.xml |
| Enformer | genomic regions | 34,021 / 2,213 / 1,937 human sequences | syntenic components in one split | not mentioned | Basenji2 | R avsec-2021-enformer.xml |
| Corgi | cell types, regions, both | 488 / 28 / 27 easy / 37 test samples | 40 expression clusters held out whole; keyword near-duplicates removed | not mentioned | not stated | R aksu-2026-corgi.pdf |
| EpiGePT | cell types and chromosomes | test chromosomes 18, 19, X, Y | random partition (Corgi's critique) | not mentioned | Enformer | R gao-2024-epigept.xml |
| eDICE | tracks | 709 / 102 / 203 | none beyond 4 donors | not mentioned | assay average | R hawkins-hooker-2023-edice.xml |
| PREDICTD | tracks | 5 random splits of 1,014 datasets | none | not mentioned | ChromImpute | R durham-2018-predictd.xml |
| ENCODE Imputation Challenge | experiments, blind and prospective | 267 / 45 / 51 | none between cell types | no; single-end training, mostly paired-end blind | average activity, Avocado | R schreiber-2023-encode-imputation-challenge.pdf |

## The EIC split failure

- **Design.** The blind set was mostly poorly characterized cell types: 9 of 12 test cell types had 2 or fewer training experiments.
- **The shift.** Training data were mostly single-end and the blind data mostly paired-end. Picard dedup keeps more paired-end reads in peaks, so in-peak signal was higher in the blind set. The shift was strongest for H3K4me3.
- **The result.** The average-activity baseline beat 21 of 23 entrants. After single-end reprocessing and peak-and-background quantile normalization, more than half beat it.
- **The lesson.** Check the distribution shift between splits, and between pairs of datasets, as a QC step before the split is frozen.

## Lessons for Epi4D

1. Report every score against a per-assay average baseline computed on the same split (EIC, AlphaGenome 2, eDICE).
2. Hold out clusters of related cell types, and remove near-duplicates (Corgi). Consider a separate easy-test set to show the gap.
3. Include poorly characterized cell types on purpose in the track-level test (EIC).
4. Tabulate run type, read length, dedup, lab and depth per split, within each assay, before freezing (EIC).
5. Model processing covariates as inputs or as output channels (AlphaGenome 2, EIC recommendation). CANDI already does this.
6. Do not rely on genome-wide Pearson alone. The mean baseline matched Avocado on it in AlphaGenome 2.

Unverified: the exact split fractions of ChromImpute, Avocado and Basenji2, and AlphaGenome 2's Supplementary Table 4.
