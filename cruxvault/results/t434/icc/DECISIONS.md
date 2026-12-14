# t434 C9 decisions (2026-12-14)

| choice | options | reason |
|---|---|---|
| Metrics job on 20 CPUs, 80000M, 16 score workers | t408's 16 CPUs and 125G; 24 CPUs and 96000M | t408's 125G on 16 CPUs is above 4000 MB per core (routes to `cpularge`). t408's metrics MaxRSS was 74.1 GB (Fir job 9165867), so 80000M leaves about 8%. Worker count 16 equals t408's, so memory and scores follow t408 (threads are pinned at 2; scores do not depend on the workers). 24 CPUs would cost 3 x 43 = 128 CPU-h for metrics and push the chunk to 801 CPU-h, above its 780 cap. Risk: an OOM costs one metrics rerun (about 36 CPU-h). |
| Caps per job: shard 28, metrics 36 CPU-h | walltime bounds (48 and 80) | The caps follow measured t408 cost, as C7 did: mean shard 3.48 h x 8 = 28; metrics 1.78 h x 20 = 36. Per seed 260; 3 seeds 780 = the chunk cap. |
| Store path `/scratch/mforooz/onion/pred_store/runs_t434/<run>/same_view/seed<k>`; scores in `<run dir>/p256_sv` | t408's `<store>/seed<k>/p256_sv` | Plan I10 pins the store; the score subdir keeps t408's name. The store basename `seed<k>` passes score.sh's removal guard. |
| Probe = shard 0 of seed 0; the batch (other shards, metrics, seeds 1 and 2) is submitted after a progress check of the probe | chain the batch afterok on the probe | Chaining costs about 3.5 h of wall time. The batch is only submitted once the probe runs at t408's rate. |
| `ge1` metric (predicted_over_replicate_variance) compared as pass/fail only | closeness to 1 | t408 treats it as a lower-bound check (target ">= 1"); the size above 1 has no direction. |
