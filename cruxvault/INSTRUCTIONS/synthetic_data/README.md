# Synthetic training data for CANDI: instructions folder

This folder holds the core ideas of the synthetic-data line. The PI set the direction on
2026-12-10. Read the files in this order.

| file | content |
|---|---|
| `idea.md` | the PI's own statement of the idea (PI-owned; recovered 2026-12-10 from an Obsidian snapshot of 03:00) |
| `AGENT_IDEA.md` | motivation, idea statement, vision, scope, fairness rules |
| `GENERATOR.md` | the average-transform generator: the ground truth, one transform per covariate, sampling |
| `QUALITY.md` | how to check that synthetic tracks look like real tracks |
| `FAST_LOOP.md` | the test loop, its bottlenecks, and how to make it fast and decisive |
| `HISTORY.md` | what was tried before 2026-12-10 and what it showed |

Work record: crux task t412, questions q103 and q104, hypotheses h110, h111 and h112, branch
`exp/t412-synthetic-data`. Code: `tools/t412/`. Decisions: `DECISIONS.md` at the repo root.
