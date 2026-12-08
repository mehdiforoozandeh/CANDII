---
id: f441
type: finding
schema: 3
title: Within-experiment contrasts on 257 MAPQ-0 and 8 to 24 crop pairs, a chr12…
parent: q104
confidence: moderate
why: Within-experiment contrasts on 257 MAPQ-0 and 8 to 24 crop pairs, a chr12 replication (correlation 0.86 to 0.98) and an out-of-sample check on the held-out 100 bp parent (Pearson 0.98 for crop 50) agree, but tail strata carry about 0.3 log units of uncertainty and the lab/platform effect for histone is unmeasurable
evidence: results/t412/covstudy/COVSTUDY.md
created: "2026-12-08T16:30:41"
updated: "2026-12-08T16:30:41"
---

# f441 — Within-experiment contrasts on 257 MAPQ-0 and 8 to 24 crop pairs, a chr12…

Parent:: [[q104_how_do_read_length_run_type_mapping_qual]]

## Answer

Read length matters for single-end data only: cropping single-end reads from 76 to 36 bp lowers relative signal in the least mappable 10% of bins by 0.5 to 1.0 log units, while paired-end crops change little. The summed path from 36 bp single-end to 100 bp paired-end raises about 10% of histone bins 1.8x to 3.6x (log +0.27 to +1.29 by mappability stratum). MAPQ 0 adds up to +7 log units in the least mappable bins; no duplicate removal raises only the top bins (+0.06 histone, +0.50 DNase-seq); depth thinning is binomial (ratio 0.997 to 1.004). Between experiments, depth and lab dominate (between-lab SD 0.24 of log top-1% fraction) and paired-end is not distinguishable from 0. The Snyder and platform OBI:0002049 effect cannot be estimated outside ATAC-seq; the held-out Snyder H3K27ac experiment is a +4 SD outlier in signal concentration, with extsize 402 bp against a class median of 191 bp.
