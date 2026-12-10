# Synthetic training data for CANDI: instructions folder

This folder holds everything about the synthetic-data line. It is the run's memory: it must
survive session compaction. Read in this order after any reset.

| path | content |
|---|---|
| `pi/` | the PI's own words, verbatim (protected; agents never edit): `idea.md`, `redirect_2026-12-10.md`, `direction_2026-12-10.md` |
| `run_state/STATE.md` | where the run is now: goal, in-flight jobs, next steps, open asks |
| `run_state/GOALS.md` | requirements ledger: one row per PI requirement, tier, status, evidence |
| `run_state/DECISIONS.md` | decisions in force, with source and provenance |
| `run_state/LOG.md` | timestamped event log |
| `AGENT_IDEA.md` | motivation, idea statement, vision, scope, fairness rules (agent's write-up) |
| `GENERATOR.md` | the Average-transform generator: ground truth, one transform per covariate, sampling |
| `QUALITY.md` | the realism checks |
| `FAST_LOOP.md` | the test loop, its bottlenecks, and how to make it fast and decisive |
| `RESEARCH_synthetic_data_practice.md` | deep research (2026-12-10): published practice for synthetic data QC, mixing, rebalancing, simulator calibration; 11 decisions with options. Notes in `research_notes/` |
| `HISTORY.md` | what was tried before 2026-12-10 and what it showed |

`.longrun` at the repo root is a symlink to `run_state/`. Work record: crux task t412, questions
q103 and q104, hypotheses h110, h111 and h112, branch `exp/t412-synthetic-data`. Code:
`tools/t412/`. Evidence: `cruxvault/results/t412_*`. Repo-wide decisions: `DECISIONS.md`.
