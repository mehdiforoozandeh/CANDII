# C7 decisions (2026-12-13)

| choice | options | reason |
|---|---|---|
| View rule as the dataset key `nodedup_base_view` (a list of assays) | derived tables with the nodedup row relabelled as base; a dataset key | A relabel turns the knob into `base`, so withheld nodedup <-> mapq0 pairs become trainable. The key keeps every knob. A list of assays limits the key to DNase-seq, because histone units also have nodedup views. |
| The deduplicated pooled base view stays an input | drop it; input only | The rule says only that it is not a target. |
| Track table built from the unchanged `eic_v1_3` | a filtered table | The tables do not change, so the table equals t408's. A `nodedup` target has dedup_on 0, so its removal_reads are never read. |
| Smoke base run: t408 seed 0 `run.json` | a new reference | The same tables `eic_v1_3`. |
| Average jobs: 3 CPUs, 12000M, 3 h | t406's 2 CPUs, 16000M | Rule 4 sets at most 4000 MB per core. |
| Training caps 88 CPU-h each | 192 (the 16 h limit) | The chunk cap is 560. The plan's estimate is 442. |
