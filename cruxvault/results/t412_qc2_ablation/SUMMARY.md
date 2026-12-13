## Per set (check seed 0; seed 1 in brackets)

| set | gate | high-weight assays passing (of 8) | all assays passing | HW passing marginals layer | HW passing correlation | HW passing count model |
|---|---|---|---|---|---|---|
| v5_no_dedup | incomplete | 3 [4] | 4 of 27 [5] | 3 [4] | 7 [7] | 6 [6] |
| v5_no_depth | incomplete | 0 [0] | 0 of 27 [0] | 1 [0] | 6 [6] | 2 [2] |
| v5_no_enrich | incomplete | 0 [0] | 1 of 27 [1] | 0 [0] | 4 [3] | 2 [2] |
| v5_no_mapq | incomplete | 0 [0] | 0 of 27 [0] | 2 [2] | 3 [3] | 1 [1] |
| v5_no_readlen | incomplete | 1 [1] | 2 of 27 [2] | 1 [2] | 5 [5] | 2 [2] |
| v4_small | incomplete | 3 [3] | 6 of 27 [6] | 3 [3] | 8 [8] | 7 [7] |
| v5_small | incomplete | 0 [0] | 0 of 27 [0] | 1 [0] | 6 [6] | 2 [2] |

## Failing statistics per high-weight assay (check seed 0; low/high = synthetic median against real median)

| set | DNase-seq | H3K27ac | H3K27me3 | H3K36me3 | H3K4me1 | H3K4me3 | H3K9me3 | chipseq-control |
|---|---|---|---|---|---|---|---|---|
| v5_no_dedup (gated 122) | acf_100bp high, acf_100kb high, acf_10kb high, acf_1kb high, acf_25bp high, gc_slope high, pearson_log1p_cpm_1kb low, w1_log1p_cpm_1kb high, w1_log1p_cpm_25bp high | none | acf_25bp high | none | none | acf_25bp high | gc_slope low, w1_log1p_cpm_1kb high | acf_10kb low, acf_1kb low, w1_log1p_cpm_1kb low |
| v5_no_depth (gated 122) | acf_100kb high, acf_25bp high, gc_slope high, w1_log1p_cpm_1kb high | acf_25bp high | acf_100bp high, acf_25bp high, w1_log1p_cpm_1kb high | none | acf_25bp high | acf_100bp high, acf_25bp high, pearson_log1p_cpm_1kb low | gc_slope low, top1_share high, w1_log1p_cpm_1kb high | acf_100bp high, acf_100kb low, acf_10kb low, acf_1kb low, acf_25bp high, pearson_log1p_cpm_1kb low, top1_share high |
| v5_no_enrich (gated 122) | acf_25bp high, gc_slope high, w1_log1p_cpm_1kb high | acf_25bp high, pearson_log1p_cpm_1kb low, w1_log1p_cpm_1kb high | acf_100bp high, acf_25bp high, w1_log1p_cpm_1kb high | pearson_log1p_cpm_1kb low, w1_log1p_cpm_1kb high | map_slope high | acf_25bp high, pearson_log1p_cpm_1kb low | acf_25bp high, gc_slope low, top1_share high, w1_log1p_cpm_1kb high | acf_100bp high, acf_100kb low, acf_10kb low, acf_1kb low, acf_25bp high, pearson_log1p_cpm_1kb low, top1_share high |
| v5_no_mapq (gated 122) | acf_100bp high, acf_100kb high, acf_10kb high, acf_1kb high, acf_25bp high, gc_slope high, pearson_log1p_cpm_1kb low, w1_log1p_cpm_1kb high, w1_log1p_cpm_25bp high | none | acf_25bp high | pearson_log1p_cpm_1kb low | acf_25bp high | acf_25bp high, pearson_log1p_cpm_1kb low | acf_25bp high, gc_slope low, map_slope low, pearson_log1p_cpm_1kb low, top1_share high, w1_log1p_cpm_1kb high | acf_100bp high, acf_100kb low, acf_10kb low, acf_1kb low, acf_25bp high, pearson_log1p_cpm_1kb low, top1_share high |
| v5_no_readlen (gated 122) | acf_25bp high, gc_slope high, pearson_log1p_cpm_1kb low, w1_log1p_cpm_1kb high, w1_log1p_cpm_25bp high | none | acf_100bp high, acf_25bp high, w1_log1p_cpm_1kb high | acf_100bp high, acf_25bp high, w1_log1p_cpm_1kb high | map_slope high | acf_100bp high, acf_25bp high, pearson_log1p_cpm_1kb low, w1_log1p_cpm_1kb high | acf_25bp high, top1_share high, w1_log1p_cpm_1kb high | acf_100bp high, acf_100kb low, acf_10kb low, acf_1kb low, acf_25bp high, pearson_log1p_cpm_1kb low, top1_share high |
| v4_small (gated 122) | acf_100bp high, acf_100kb high, acf_25bp high, gc_slope high, w1_log1p_cpm_1kb high | none | acf_100bp high, acf_25bp high | w1_log1p_cpm_1kb high | none | none | gc_slope low, map_slope low | acf_10kb low, acf_1kb low |
| v5_small (gated 122) | acf_100kb high, acf_25bp high, gc_slope high, w1_log1p_cpm_1kb high | acf_25bp high | acf_100bp high, acf_25bp high, w1_log1p_cpm_1kb high | none | acf_25bp high | acf_100bp high, acf_25bp high, pearson_log1p_cpm_1kb low | gc_slope low, top1_share high, w1_log1p_cpm_1kb high | acf_100bp high, acf_100kb low, acf_10kb low, acf_1kb low, acf_25bp high, pearson_log1p_cpm_1kb low, top1_share high |

## Per component, against v5_small (same check seed)

| removed component | d HW passing marginals, seed 0 [seed 1] | failing (assay, stat) cells removed / added vs v5_small, seed 0 [seed 1] | HW assays with >= 1 failing stat removed, seed 0 [seed 1] |
|---|---|---|---|
| dedup (v5_no_dedup) | +2 [+4] | 12 / 6 [11 / 8] | 6 [6] |
| depth (v5_no_depth) | +0 [+0] | 0 / 0 [0 / 0] | 0 [0] |
| enrich (v5_no_enrich) | -1 [+0] | 3 / 6 [2 / 7] | 3 [2] |
| mapq (v5_no_mapq) | +1 [+2] | 4 / 9 [5 / 10] | 3 [4] |
| readlen (v5_no_readlen) | +0 [+2] | 4 / 8 [2 / 6] | 4 [2] |

## Noise floor: the same set, check seed 0 against check seed 1

| set | d HW passing marginals | failing (assay, stat) cells that change status |
|---|---|---|
| v5_no_dedup | +1 | 5 |
| v5_no_depth | -1 | 2 |
| v5_no_enrich | +0 | 2 |
| v5_no_mapq | +0 | 0 |
| v5_no_readlen | +1 | 2 |
| v4_small | +0 | 1 |
| v5_small | -1 | 2 |

## Statistics removed in 3 or more high-weight assays (both check seeds)

- dedup: seed 0 {'acf_25bp': 3, 'acf_100bp': 3}; seed 1 {'acf_25bp': 4}
- depth: seed 0 none; seed 1 none
- enrich: seed 0 none; seed 1 none
- mapq: seed 0 none; seed 1 none
- readlen: seed 0 none; seed 1 none
