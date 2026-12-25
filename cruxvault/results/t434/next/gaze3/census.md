# Census of the data in the third data gaze

Date: 2026-12-25. Cluster: Solar. Dataset version: `eic_v1_7_acc34of34` (the only version allowed).
Every number here is in `numbers.json` under `meta`, or in `code/cache.py` output `cache/meta.json` on Solar.

## Signal tracks

- 367 measurements: 321 training and 46 validation. Blind-test measurements were excluded at the read.
- 52 cell types and 35 assay types (control excluded).
- By class: 161 narrow histone marks (138 training, 23 validation), 110 long-domain histone marks (91, 19),
  37 DNase-seq (34, 3), 4 ATAC-seq (training), 55 controls (54, 1).
- By production lab (control excluded): Ren 135, Bernstein 86, Stamatoyannopoulos 55, Costello 28, Snyder 5, Farnham 3.
- Read length: 252 measurements at 36 bp, 60 at 76 bp, 21 at 75 bp, 34 at other lengths.
- Resolution: 25 bp bins. Coarse scales: 1 kb (40 bins) and 10 kb (400 bins).
- Transform: arcsinh(count / track mean). The track mean is over valid bins of chr1, chr8 and chr21.

## Chromosomes

| role | chromosome | valid 25 bp bins |
|---|---|---|
| discovery, all fits | chr1 | 8,994,364 |
| discovery, tests | chr8 | 5,645,291 |
| discovery, tests | chr21 | 1,350,893 |
| confirmation | chr10 | 5,231,750 |
| confirmation | chr19 | 2,195,599 |

A bin is valid if (1) it has no N base and is outside the blacklist, (2) at least one training view covers it,
(3) the mean control fold is at most 20, and (4) on chr21 its index is at least 400,000 (the first part of chr21 is all zero).

## Sequence and annotation layers (all at 25 bp, built by `code/annot.py`)

| layer | source | usable as model input under the fair-data rule |
|---|---|---|
| GC content, CpG count, 16 dinucleotides, 4-mer counts at 1 kb | hg38 sequence | yes |
| repeat class, family name, divergence | UCSC RepeatMasker table | yes (derived from sequence) |
| CpG islands and distance to them | UCSC `cpgIslandExt` | yes (derived from sequence) |
| segmental duplications | UCSC `genomicSuperDups` | yes (derived from sequence) |
| 36-mer mappability | Hoffman lab Umap | yes (derived from sequence) |
| exons, TSS distance, gene body and strand | GENCODE V44 basic, from UCSC tables | yes (annotation, no experiment of the benchmark) |
| conservation (phastCons, 100 species) | UCSC | yes (derived from sequences) |
| 16 transcription-factor motifs, CTCF strand | JASPAR 2024 CORE vertebrates | yes (motif scan of the sequence) |
| candidate regulatory elements | ENCODE registry V3 | NO. Built from external experiments. Analysis only. |

Not downloaded: replication timing, A/B compartments, phyloP. Four motif names (NRF1, YY1, SPI1, RUNX1) were not found by exact name.
`downloads.tsv` has each URL, date, byte count and SHA-256. The GENCODE GTF download from EBI failed; the UCSC tables replaced it.

## Baselines and the model

- Cross-cell average: mean of the same assay in the other training cell types.
- Linear baseline: ridge regression on the cross-cell average, the other training tracks of the same cell (control included), and
  their cross-cell averages, each also smoothed over 5 and 40 bins. Fit on every fourth valid bin of chr1.
- Pilot model: about 1 million parameters, trained on chr1 only (64,000 windows), with DNA input. Path on Solar:
  `/project/compbio-lab/mfa76/t434_iter/runs/c1_base/seed0`. Predictions cover 700 random windows of 1,024 bins per chromosome,
  for 45 validation experiments. The pilot model is small and short-trained. Results on it are leads for the full model, not results on it.
- Noise floor for a validation experiment: squared difference of its two pseudo-replicates, divided by 4.
