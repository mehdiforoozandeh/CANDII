# Blind reprocessing recipe (t404), written before any capped blind track is scored

Each choice names its public source. Blind truth is used only to measure the result (decision D2).

| step | choice | public source |
|---|---|---|
| alignment, filtering, dedup | unchanged: chip-seq-pipeline2 v2.2.2 / atac-seq-pipeline v2.2.3 / dnase-seq-pipeline v3.0.0, paired-end mode for paired-end experiments (pair removed only if both mates duplicate) | GB 24:79 Methods "Data processing" (PE dedup rule, ENCODE pipelines); our store rows `*.pooled.uniform.base` |
| replicates | merge every biological and technical replicate | GB 24:79: "Reads from the biological and technical replicates were then merged." |
| depth cap | after the merge, subsample the merged dataset to at most 50 M reads | GB 24:79: "subsampling each to a maximum of 50 million reads" (written after the merge sentence) |
| unit of the cap | one read = one tagAlign line; mates kept together (25 M pairs for paired-end ChIP) | chip-seq-pipeline2 v2.2.2 `src/encode_lib_genomic.py:271-298` (`subsample_ta_pe`: N reads = N/2 pairs) |
| chrM | DNase-seq and ATAC-seq: chrM reads do not count toward the cap; ChIP-seq: all reads count | GB 24:79 DNase/ATAC sentence "(after excluding reads mapping to mitochondria)"; ChIP sentence silent |
| control | full control, not capped | paper caps only the merged replicates; chip.wdl `exp_ctl_depth_ratio_limit = 5.0` subsamples a control only when deeper than 5x its treatment (no EIC control is, after the cap) |
| fragment length, blacklist, genome | unchanged (xcor fraglen per experiment; ENCODE blacklist ENCFF356LFX; GRCh38 no-alt) | chip.wdl defaults; GB 24:79 cites the ENCODE blacklist and hg38 |
| random seed | numpy default_rng(0) | none needed: any uniform subsample is the recipe |

Evidence that motivated the cap, gathered before this file (no blind scoring involved in choosing it):
- 2019 validation truth vs our full-depth pipeline track: peak ratio 0.94-1.07 below 50 M reads, 0.29-0.68 above (cruxvault/results/t404/scale_probe/val_depth_chr19_21.tsv).
- Blind store depth: 118-357 M tagAlign lines (cov_blind51_ext.tsv).
