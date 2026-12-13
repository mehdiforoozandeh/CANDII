# Gap table: training against blind covariate cells (t412, D19)

Metadata only. No count, signal or truth file was opened. Rebuild: `bash runall.sh`. Tool: `tools/t412/gaptable.py`.

Training rows: table `eic_v1_3_2_c3`, in_eic = train, layer = uniform, 15 fold experiments removed: 572 base rows (240 pooled), 1252 knob views. Blind targets: 51 (covshift `.raw` covariates; their depth is the 50 M read cap of the blind prediction run).

A covariate cell is (assay, run type, read length, lab, platform, log2-depth band of width 1). `train base` and `train knob` count rows of the exact cell. `support` = inside the real support of the assay class (plan v6 Terms: >= 3 class rows with the run type; the class read-length range holds it; the class log2-depth range holds the whole band). The `same assay+...` columns count training rows (base and knob) of the assay that share only the named covariates.

## Blind target cells

| assay | run type | read len | lab | platform | log2 depth | blind targets | blind cell types | train base | train knob | same assay+run type+read len | same assay+lab | same assay+platform | same assay+band | support |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | [25, 26) | 3 | 3 | 1 | 3 | 20 | 30 | 22 | 10 | yes |
| DNase-seq | paired-ended | 76 | John Stamatoyannopoulos, UW | OBI:0002049 | [25, 26) | 3 | 3 | 0 | 0 | 0 | 133 | 3 | 30 | no (read_length) |
| H3K27ac | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | [25, 26) | 7 | 7 | 0 | 0 | 0 | 0 | 0 | 30 | no (run_type, read_length) |
| H3K27me3 | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | [25, 26) | 9 | 9 | 0 | 0 | 0 | 0 | 0 | 21 | no (run_type, read_length) |
| H3K36me3 | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | [25, 26) | 8 | 8 | 0 | 0 | 0 | 0 | 0 | 15 | no (run_type, read_length) |
| H3K4me1 | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | [25, 26) | 7 | 7 | 0 | 0 | 0 | 0 | 0 | 31 | no (run_type, read_length) |
| H3K4me3 | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | [25, 26) | 5 | 5 | 0 | 0 | 0 | 0 | 0 | 44 | no (run_type, read_length) |
| H3K9me3 | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | [25, 26) | 9 | 9 | 0 | 0 | 0 | 0 | 0 | 28 | no (run_type, read_length) |

## Axis 1: cell type

Training cell types per blind assay (unique `cell` of pooled base rows).

| assay | training cell types | blind targets | blind cell types | blind cell types that also have a training row of this assay |
|---|---|---|---|---|
| ATAC-seq | 4 | 3 | 3 | 0 |
| DNase-seq | 16 | 3 | 3 | 0 |
| H3K27ac | 17 | 7 | 7 | 0 |
| H3K27me3 | 10 | 9 | 9 | 0 |
| H3K36me3 | 15 | 8 | 8 | 0 |
| H3K4me1 | 13 | 7 | 7 | 0 |
| H3K4me3 | 23 | 5 | 5 | 0 |
| H3K9me3 | 13 | 9 | 9 | 0 |

Training assays per blind cell type (pooled base rows of that cell type).

| cell type | training assays | blind assays |
|---|---|---|
| C05 | 3 | H3K27me3, H3K36me3, H3K4me1, H3K9me3 |
| C06 | 3 | H3K27ac, H3K27me3, H3K36me3 |
| C07 | 5 | H3K4me1, H3K9me3 |
| C12 | 10 | ATAC-seq, DNase-seq |
| C19 | 0 | H3K27ac, H3K27me3, H3K36me3, H3K4me1, H3K4me3, H3K9me3 |
| C22 | 3 | H3K27ac, H3K27me3 |
| C28 | 0 | H3K27me3, H3K36me3, H3K4me3, H3K9me3 |
| C31 | 2 | ATAC-seq, DNase-seq, H3K27ac, H3K9me3 |
| C38 | 1 | ATAC-seq, DNase-seq, H3K27me3, H3K36me3, H3K4me1, H3K4me3, H3K9me3 |
| C39 | 1 | H3K27ac, H3K27me3, H3K36me3, H3K4me1, H3K4me3, H3K9me3 |
| C40 | 0 | H3K27ac, H3K27me3, H3K36me3, H3K4me1, H3K4me3, H3K9me3 |
| C51 | 3 | H3K27ac, H3K27me3, H3K36me3, H3K4me1, H3K9me3 |

Over all 37 training cell types, training assays per cell type: min 1, median 3, max 26.

## Axis 2: assay

Pooled base training rows per assay (the assay mix) against blind targets. Shown: assays with a blind target or with at least 2 % of the mix.

| assay | class | pooled train rows | assay mix | blind targets |
|---|---|---|---|---|
| ATAC-seq | accessibility_atac | 4 | 0.017 | 3 |
| DNase-seq | accessibility_dnase | 16 | 0.067 | 3 |
| H2AFZ | narrow_histone | 6 | 0.025 | 0 |
| H2BK120ac | narrow_histone | 5 | 0.021 | 0 |
| H3K18ac | narrow_histone | 5 | 0.021 | 0 |
| H3K27ac | narrow_histone | 17 | 0.071 | 7 |
| H3K27me3 | broad_histone | 10 | 0.042 | 9 |
| H3K36me3 | broad_histone | 15 | 0.062 | 8 |
| H3K4ac | narrow_histone | 5 | 0.021 | 0 |
| H3K4me1 | broad_histone | 13 | 0.054 | 7 |
| H3K4me2 | narrow_histone | 7 | 0.029 | 0 |
| H3K4me3 | narrow_histone | 23 | 0.096 | 5 |
| H3K79me1 | broad_histone | 5 | 0.021 | 0 |
| H3K79me2 | broad_histone | 5 | 0.021 | 0 |
| H3K9ac | narrow_histone | 7 | 0.029 | 0 |
| H3K9me3 | broad_histone | 13 | 0.054 | 9 |
| H4K8ac | narrow_histone | 5 | 0.021 | 0 |
| chipseq-control | control | 35 | 0.146 | 0 |

The mix covers 35 assays (`allocation.json`, `assay_mix`).

## Axis 3: measurement

Training base rows (all units) per (assay, setup) for the blind assays: the 3 most frequent training setups of each assay, then each blind setup. Full table: `measurements_by_setup.tsv`.

| assay | run type | read len | lab | platform | train base rows | blind targets |
|---|---|---|---|---|---|---|
| ATAC-seq | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | 3 | 3 |
| ATAC-seq | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002001 | 1 | 0 |
| DNase-seq | single-ended | 36 | John Stamatoyannopoulos, UW | OBI:0002000 | 14 | 0 |
| DNase-seq | single-ended | 36 | John Stamatoyannopoulos, UW | OBI:0000703,OBI:0002128 | 6 | 0 |
| DNase-seq | single-ended | 36 | John Stamatoyannopoulos, UW | OBI:0002001 | 4 | 0 |
| DNase-seq | paired-ended | 76 | John Stamatoyannopoulos, UW | OBI:0002049 | 0 | 3 |
| H3K27ac | single-ended | 76 | Bradley Bernstein, Broad | OBI:0002002 | 17 | 0 |
| H3K27ac | single-ended | 36 | Bing Ren, UCSD | OBI:0002001 | 8 | 0 |
| H3K27ac | single-ended | 30 | Bing Ren, UCSD | OBI:0002001 | 6 | 0 |
| H3K27ac | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | 0 | 7 |
| H3K27me3 | single-ended | 36 | Bing Ren, UCSD | OBI:0002000 | 6 | 0 |
| H3K27me3 | single-ended | 36 | Bing Ren, UCSD | OBI:0002001 | 6 | 0 |
| H3K27me3 | single-ended | 36 | Bing Ren, UCSD | OBI:0000703 | 3 | 0 |
| H3K27me3 | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | 0 | 9 |
| H3K36me3 | single-ended | 36 | John Stamatoyannopoulos, UW | NTR:0004974 | 9 | 0 |
| H3K36me3 | single-ended | 36 | Bradley Bernstein, Broad | OBI:0000703 | 6 | 0 |
| H3K36me3 | single-ended | 76 | Bradley Bernstein, Broad | OBI:0002002 | 6 | 0 |
| H3K36me3 | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | 0 | 8 |
| H3K4me1 | single-ended | 76 | Bradley Bernstein, Broad | OBI:0002002 | 7 | 0 |
| H3K4me1 | single-ended | 36 | Bing Ren, UCSD | OBI:0002000 | 6 | 0 |
| H3K4me1 | single-ended | 36 | Bing Ren, UCSD | OBI:0000703 | 3 | 0 |
| H3K4me1 | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | 0 | 7 |
| H3K4me3 | single-ended | 36 | John Stamatoyannopoulos, UW | NTR:0004974 | 19 | 0 |
| H3K4me3 | single-ended | 76 | Bradley Bernstein, Broad | OBI:0002002 | 16 | 0 |
| H3K4me3 | single-ended | 36 | Bing Ren, UCSD | OBI:0002000 | 6 | 0 |
| H3K4me3 | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | 0 | 5 |
| H3K9me3 | single-ended | 36 | Bing Ren, UCSD | OBI:0002000 | 6 | 0 |
| H3K9me3 | single-ended | 36 | Bing Ren, UCSD | OBI:0000703 | 4 | 0 |
| H3K9me3 | single-ended | 36 | Bing Ren, UCSD | OBI:0002001 | 4 | 0 |
| H3K9me3 | paired-ended | 100 | Michael Snyder, Stanford | OBI:0002049 | 0 | 9 |

## Marginals per covariate

Blind targets against the training base rows of the blind assays (all units). At most 12 values per covariate.

**run_type**

| value | blind targets | train base rows |
|---|---|---|
| paired-ended | 51 | 7 |
| single-ended | 0 | 266 |
| mixed | 0 | 1 |

**read_length**

| value | blind targets | train base rows |
|---|---|---|
| 100 | 48 | 4 |
| 76 | 3 | 50 |
| 36 | 0 | 199 |
| 30 | 0 | 9 |
| 32 | 0 | 3 |
| 37 | 0 | 3 |
| 41 | 0 | 3 |
| 27 | 0 | 2 |
| 50 | 0 | 1 |

**lab**

| value | blind targets | train base rows |
|---|---|---|
| Michael Snyder, Stanford | 48 | 4 |
| John Stamatoyannopoulos, UW | 3 | 69 |
| Bradley Bernstein, Broad | 0 | 105 |
| Bing Ren, UCSD | 0 | 93 |
| Peggy Farnham, USC | 0 | 3 |

**platform**

| value | blind targets | train base rows |
|---|---|---|
| OBI:0002049 | 51 | 3 |
| OBI:0002001 | 0 | 61 |
| OBI:0002002 | 0 | 57 |
| OBI:0002000 | 0 | 47 |
| OBI:0000703 | 0 | 35 |
| NTR:0004974 | 0 | 34 |
| OBI:0000703,OBI:0002128 | 0 | 6 |
| OBI:0002000,OBI:0002001 | 0 | 6 |
| OBI:0002001,OBI:0002002 | 0 | 6 |
| OBI:0000703,OBI:0002002,OBI:0002027 | 0 | 4 |
| NTR:0004974,OBI:0002001 | 0 | 3 |
| OBI:0000703,OBI:0002000 | 0 | 3 |

(3 more training values, none blind.)

**log2 depth band**

| value | blind targets | train base rows |
|---|---|---|
| [25, 26) | 51 | 72 |
| [24, 25) | 0 | 104 |
| [23, 24) | 0 | 57 |
| [26, 27) | 0 | 29 |
| [22, 23) | 0 | 9 |
| [27, 28) | 0 | 3 |

**dedup**

| value | blind targets | train base rows |
|---|---|---|
| 1 | 51 | 274 |

**mapq_threshold**

| value | blind targets | train base rows |
|---|---|---|
| 30 | 48 | 242 |
| 10 | 3 | 32 |

**pipeline**

| value | blind targets | train base rows |
|---|---|---|
| chip-seq-pipeline2 | 45 | 238 |
| dnase-seq-pipeline | 3 | 32 |
| atac-seq-pipeline | 3 | 4 |

**antibody**: 6 distinct blind values; 2 of them occur in training rows of the blind assays; 6 blind targets have no value.

**donor**: 12 distinct blind values; 8 of them occur in training rows of the blind assays; 0 blind targets have no value.

## Allocation (D19)

`tools/t412/fits/allocation.json` holds one cell per blind target cell (`source` = `target`). An assay of the mix with no blind target takes the setups of the target cells of its class (`class`), or of every ChIP target cell for a ChIP class with none (`chip`, i.e. the control). The weight is uniform over the cells of an assay. `assay_mix` is the pooled training mix. `randomized` holds the real values of dedup, MAPQ threshold, antibody, donor, pipeline and pipeline version (`randomized_by_class` per class).

Cells: 35 (chip 1, class 26, target 8); 2 inside the real support, 33 extrapolation cells.

Plan per number of synthetic cells (`plan`, seed 0). Assumption: one synthetic cell gives 10 allocation tracks (7 core assays + N_EXTRA 3, 2 views, view 0 training-typical). `plan` spreads the tracks by `assay_mix`, so it sizes the allocation only; the generator picks assays by its own core list. Tracks per assay, summed over its cells (assays with at least one track):

| assay | 6 cells (60 tracks) | 12 cells (120 tracks) | 24 cells (240 tracks) | 36 cells (360 tracks) |
|---|---|---|---|---|
| chipseq-control | 9 | 18 | 35 | 53 |
| H3K4me3 | 6 | 12 | 23 | 35 |
| H3K27ac | 4 | 8 | 17 | 25 |
| DNase-seq | 4 | 8 | 16 | 24 |
| H3K36me3 | 4 | 8 | 15 | 23 |
| H3K4me1 | 3 | 7 | 13 | 20 |
| H3K9me3 | 3 | 6 | 13 | 19 |
| H3K27me3 | 2 | 5 | 10 | 15 |
| H3K4me2 | 2 | 4 | 7 | 11 |
| H3K9ac | 2 | 3 | 7 | 10 |
| H2AFZ | 2 | 3 | 6 | 9 |
| H3K18ac | 1 | 3 | 5 | 8 |
| H3K79me2 | 1 | 3 | 5 | 8 |
| H2BK120ac | 1 | 2 | 5 | 7 |
| H3K4ac | 1 | 2 | 5 | 7 |
| H3K79me1 | 1 | 2 | 5 | 7 |
| H4K8ac | 1 | 2 | 5 | 7 |
| ATAC-seq | 1 | 2 | 4 | 6 |
| H2AK5ac | 1 | 2 | 4 | 6 |
| H2BK12ac | 1 | 2 | 4 | 6 |
| H2BK5ac | 1 | 2 | 4 | 6 |
| H3K14ac | 1 | 2 | 4 | 6 |
| H4K91ac | 1 | 2 | 4 | 6 |
| H3K56ac | 1 | 2 | 3 | 5 |
| H2BK15ac | 1 | 1 | 3 | 4 |
| H3K23ac | 1 | 1 | 3 | 4 |
| H4K5ac | 1 | 1 | 3 | 4 |
| H2BK20ac | 1 | 1 | 2 | 3 |
| H3K23me2 | 1 | 1 | 2 | 3 |
| H3K9me1 | 0 | 1 | 2 | 3 |
| H4K20me1 | 1 | 1 | 2 | 3 |
| H2AK9ac | 0 | 1 | 1 | 2 |
| H3K9me2 | 0 | 1 | 1 | 2 |
| H3T11ph | 0 | 1 | 1 | 2 |
| H4K12ac | 0 | 0 | 1 | 1 |
| of these, in extrapolation cells | 50 | 100 | 201 | 301 |

Blind cells with zero training rows: 7 of 8
