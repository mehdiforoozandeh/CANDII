---
id: f439
type: finding
schema: 3
title: The MOESM2 blind truth for ChIP-seq was made by MACS2 at exactly 60 M tags…
parent: q97
confidence: strong
evidence: results/t406/blindtruth/REPORT.md
created: "2026-12-10T15:21:55"
updated: "2026-12-10T15:21:55"
---

# f439 — The MOESM2 blind truth for ChIP-seq was made by MACS2 at exactly 60 M tags…

Parent:: [[q97_why_does_minicandi_s_predicted_p_value_t]]

## Answer

The MOESM2 blind truth for ChIP-seq was made by MACS2 at exactly 60 M tags (30 M read pairs, both mates counted, from the 2019 pipeline's pair-based subsampling of '50 M') with each experiment's own fragment length; DNase/ATAC used a 73 bp window at about 100 M tags. Against our fair rendering (50 M, class-median fragment length), the truth's background rate is 1.76x higher for narrow histone marks and 1.28x for broad, so fair ChIP peaks sit about 1.3-1.8x too low, matching the measured height deficit. Two independent methods agree (background ladder; up/down-step fragment length), with positive controls exact on 48/48 reprocessed tracks.
