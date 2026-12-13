| set | gate | high-weight assays failing | failing assays | failed components | failing (assay, statistic) pairs |
|---|---|---|---|---|---|
| v6_r6 | fail | 5 | DNase-seq, H3K36me3, H3K4me1, H3K9me3, chipseq-control | depth, dedup, mapq, readlen | 17 |
| v6_r6_s6 | fail | 6 | DNase-seq, H3K36me3, H3K4me1, H3K4me3, H3K9me3, chipseq-control | depth, dedup, mapq, readlen | 18 |
| v6_r6_s11 | fail | 5 | DNase-seq, H3K36me3, H3K4me3, H3K9me3, chipseq-control | depth, dedup, mapq, readlen | 14 |
| v6_r7 | fail | 4 | DNase-seq, H3K36me3, H3K9me3, chipseq-control | depth, dedup, mapq, readlen | 9 |
| v6_r7_s6 | fail | 6 | DNase-seq, H3K36me3, H3K4me1, H3K4me3, H3K9me3, chipseq-control | depth, dedup, mapq, readlen | 13 |
| v6_r7_s11 | fail | 3 | DNase-seq, H3K9me3, chipseq-control | depth, dedup, mapq, readlen | 6 |

Covariate effects: failing statistics of the testable ones, per key and class (n.t. = not testable).

| key | class | v6_r6 | v6_r6_s6 | v6_r6_s11 | v6_r7 | v6_r7_s6 | v6_r7_s11 |
|---|---|---|---|---|---|---|---|
| depth0.50 | accessibility_atac | 9/34 | 5/34 | 8/34 | 11/34 | 13/34 | 13/34 |
| depth0.50 | accessibility_dnase | 0/34 | 0/34 | 0/34 | 0/34 | 0/34 | 0/34 |
| depth0.50 | broad_histone | 10/34 | 11/34 | 9/34 | 0/34 | 0/34 | 0/34 |
| depth0.50 | control | 12/34 | 14/34 | 12/34 | 12/34 | 14/34 | 12/34 |
| depth0.50 | narrow_histone | 10/34 | 9/34 | 10/34 | 0/34 | 0/34 | 0/34 |
| depth0.25 | accessibility_atac | 7/34 | 4/34 | 8/34 | 12/34 | 12/34 | 9/34 |
| depth0.25 | accessibility_dnase | 1/34 | 1/34 | 1/34 | 1/34 | 0/34 | 0/34 |
| depth0.25 | broad_histone | 12/34 | 12/34 | 11/34 | 0/34 | 0/34 | 0/34 |
| depth0.25 | control | 10/34 | 12/34 | 11/34 | 10/34 | 12/34 | 11/34 |
| depth0.25 | narrow_histone | 9/34 | 8/34 | 9/34 | 0/34 | 0/34 | 0/34 |
| depth0.125 | accessibility_atac | 11/34 | 12/34 | 9/34 | 11/34 | 16/34 | 7/34 |
| depth0.125 | accessibility_dnase | 2/34 | 1/34 | 1/34 | 0/34 | 0/34 | 0/34 |
| depth0.125 | broad_histone | 13/34 | 13/34 | 13/34 | 0/34 | 0/34 | 0/34 |
| depth0.125 | control | 11/34 | 11/34 | 9/34 | 10/34 | 12/34 | 9/34 |
| depth0.125 | narrow_histone | 11/34 | 8/34 | 10/34 | 0/34 | 0/34 | 0/34 |
| nodedup | accessibility_atac | 25/34 | 26/34 | 22/34 | 7/34 | 11/34 | 9/34 |
| nodedup | accessibility_dnase | 3/34 | 2/34 | 1/34 | 2/34 | 1/34 | 1/34 |
| nodedup | broad_histone | 5/34 | 5/34 | 5/34 | 0/34 | 0/34 | 0/34 |
| nodedup | control | 6/34 | 6/34 | 6/34 | 6/34 | 6/34 | 6/34 |
| nodedup | narrow_histone | 3/34 | 3/34 | 4/34 | 0/34 | 0/34 | 0/34 |
| mapq0 | accessibility_dnase | 5/34 | 3/34 | 4/34 | 2/34 | 1/34 | 1/34 |
| mapq0 | broad_histone | 1/34 | 1/34 | 1/34 | 0/34 | 0/34 | 0/34 |
| mapq0 | control | 1/34 | 2/34 | 2/34 | 1/34 | 1/34 | 2/34 |
| mapq0 | narrow_histone | 0/34 | 0/34 | 0/34 | 0/34 | 0/34 | 0/34 |
| readlen | broad_histone | 3/34 | 2/34 | 0/34 | 1/34 | 1/34 | 0/34 |
| readlen | narrow_histone | 2/34 | 3/34 | 2/34 | 2/34 | 3/34 | 1/34 |

| key | status | v6_r6 | v6_r6_s6 | v6_r6_s11 | v6_r7 | v6_r7_s6 | v6_r7_s11 |
|---|---|---|---|---|---|---|---|
| depth0.50 | status | fail | fail | fail | fail | fail | fail |
| depth0.25 | status | fail | fail | fail | fail | fail | fail |
| depth0.125 | status | fail | fail | fail | fail | fail | fail |
| nodedup | status | fail | fail | fail | fail | fail | fail |
| mapq0 | status | fail | fail | fail | fail | fail | fail |
| readlen | status | fail | fail | fail | fail | fail | fail |

Target statistics (synthetic median per set; real 5-95 % range of the v1 reference).

| key | class | statistic | real range | v6_r6 | v6_r6_s6 | v6_r6_s11 | v6_r7 | v6_r7_s6 | v6_r7_s11 |
|---|---|---|---|---|---|---|---|---|---|
| nodedup | narrow_histone | lr_sig_11 | [-0.0123, 0.283] | 0.278 | 0.264 | 0.284 | 0.0805 | 0.0763 | 0.0833 |
| nodedup | narrow_histone | d_acf_10kb | [-0.031, -0.00103] | 0.00058 | -4.32e-05 | 0.000221 | -0.00192 | -0.0017 | -0.0019 |
| nodedup | broad_histone | d_acf_1kb | [-0.0428, 0.00262] | 0.00602 | 0.00575 | 0.0052 | -0.00071 | -0.000875 | -0.000693 |
| nodedup | accessibility_atac | lr_sig_11 | [0.0131, 0.0767] | 0.887 | 0.604 | 0.836 | 0.0482 | 0.0518 | 0.0537 |
| nodedup | accessibility_atac | d_top1_share | [0.000838, 0.00818] | 0.0578 | 0.0602 | 0.0618 | 0.00397 | 0.0047 | 0.00488 |
| nodedup | control | d_acf_25bp | [-0.00176, -1.39e-05] | 0.000463 | 0.000348 | 0.000369 | 0.000475 | 0.000349 | 0.000384 |
| mapq0 | accessibility_dnase | d_gc_slope | [0.302, 0.991] | -0.00548 | -0.0122 | -0.0583 | 0.369 | 0.394 | 0.435 |
| mapq0 | broad_histone | d_gc_slope | [0.163, 0.835] | -0.051 | -0.0356 | -0.0833 | 0.282 | 0.236 | 0.206 |
| depth0.50 | narrow_histone | lr_sig_8 | [-0.00773, 0.00934] | -0.0601 | -0.0259 | -0.0437 | -0.000128 | 0.000593 | 0.000178 |
| depth0.50 | control | lr_map_2 | [-0.0127, 0.00521] | -0.042 | -0.0435 | -0.0357 | -0.0417 | -0.0491 | -0.0368 |
