# Cell-type embedding probe: interim result (2026-12-18)

Status: the smoke run passed. The full run is written and is NOT submitted, because the session's
permission check refused the submission command. No comparison exists yet.

Terms. The **embedding arm** is the baseline configuration plus one learned vector per training
cell type (51 rows) and one **unknown row** (row 0) that training uses for 10% of windows. The
vector sets a scale and a shift of the model's covariate embedding (the encoding of read depth,
run type and the other experimental descriptors), on the input side and on the output side. The
**core** is the model's predicted read density relative to a uniform library. The **pilot
chromosomes** are chr1, chr8 and chr21.

## 1. The answer in three sentences

The cell-type embedding flag runs with the measurement head of the baseline configuration with no
code change, and the default configuration is untouched. The far-end test itself has no result:
the training job and its scoring chain were not submitted. One command, `bash submit_full.sh` in
this folder, submits the whole chain (168.4 of the 175 CPU-h cap with the smoke jobs).

## 2. What was measured (smoke run only)

Source: `smoke_check.json`, the smoke job log on Fir, and the two `log.jsonl` files named below.

| Check | Value |
|---|---|
| Training with the embedding, 300 steps | ran; last training loss 1.4216 |
| Parameters | 1,009,423 (baseline 993,615; +15,808, i.e. +1.6%) |
| Loss of step 1, arm against baseline seed 0 | 1.1745712757110596 in both |
| Loss of step 50, arm against baseline seed 0 | 1.4499 in both |
| Embedding table | 52 rows x 64; every row moved from its initial value |
| Row of the validation target's cell type | 23 (own row); 0 with the unknown-row copy |
| Core with the own row against the unknown row, chr21 | different; log correlation 0.991 |
| Baseline seed 0 core, new kit against the stored core, chr21 | largest difference 0.0 |

Readings.

- The embedding starts as the identity, and the arm sees the same batches as baseline seed 0. So
  the planned difference "arm minus baseline seed 0" is paired in initial weights and data order.
- The stored baseline cores of seeds 0, 1 and 2 are on the same code path as the arm's
  predictions. The baseline and the seed-to-seed noise therefore cost no compute.
- The parameter budget of 1,000,000 in the configuration is checked before the embedding is
  built. The arm is 1.6% above it. This is a caveat of the comparison, not a fault.

## 3. Breakdown by mark group

None yet. `analyze.py` writes it (`v_summary.tsv`, `v_verdict.tsv`) for all 43 experiments, for
the 21 experiments in cell types with more than 12 training assays, and by mark group.

## 4. What this means for the recipe or the model

Nothing yet. No proposal.

## 5. Next steps, with cost

1. Run `bash submit_full.sh` from this folder (162.0 CPU-h reserved): training (12 CPUs, 8 h
   limit), the unknown-row copy, 43 + 43 core predictions on chr8 and chr21, and the scoring.
   Wall-clock: 3 to 8 h of training (the node decides), then about 1.5 h.
2. Run `bash collect.sh` (no compute). It fetches the 43 score files and applies the written rule
   (`DECISIONS.md`, entry 1).
3. Write the final version of this file.

## 6. What I could not determine

- The whole question of the task: whether the embedding gives a gain, whether the gain needs the
  own row, and the zero-shot price of the unknown row.
- The training time on the node that the job will get. The smoke ran 1.36 s a step (7.6 h for
  20,000 steps); the baseline seeds ran 0.36 to 0.95 s a step. If the job hits the 8 h limit, the
  checkpoint can be resumed, but the cap has room for 6.6 CPU-h only.
- Scoring uses chr8 and chr21, not chr1 (`DECISIONS.md`, entry 3). The cap forces this.

Compute: 6.4 CPU-h reserved of 175 (`JOBS.tsv`); about 5.9 used.

**TL;DR:** The smoke run passed: the cell-type embedding trains with the measurement head with
no code change, starts exactly as the baseline, and its predictions run with each experiment's own
row and with the unknown row. The full run did not start, because the session's permission check
refused the submission. Everything is ready: `bash submit_full.sh` submits the chain, and
`bash collect.sh` then builds the comparison and the verdict.
