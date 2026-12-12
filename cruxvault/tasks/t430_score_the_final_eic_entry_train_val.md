---
id: t430
type: task
title: score the final EIC entry (train+val, 3-seed mean, truth-matched render) on both blind boards
category: implementation
parent: t406
blocked_by: None
refs: q97
hypothesis_refs: 
status: open
created: 2026-12-12T13:44:38
updated: 2026-12-12T13:44:38
---

# t430 — score the final EIC entry (train+val, 3-seed mean, truth-matched render) on both blind boards

Refs:: [[q97_why_does_minicandi_s_predicted_p_value_t\|q97]]

## Why

the one blind score of the final model; decides the board position for issue 72 and gates the cross-cell intermediate-fusion retrain

## Output

<!-- required before `done`, and the engine checks it resolves. Either form:
     - [Deduped table](results/dedupe/table.tsv)   - [[wiki/candi-datasets]] -->
_(none yet)_

## Evidence

_(experiments only: what this run showed, in prose. The structured fact is
`hypothesis_refs` in the frontmatter; this is the narrative beside it, and the
engine never parses it.)_

## State at close-out (2026-12-12)

- Code and setting: `cruxvault/results/t406/final/` (`BLIND.md` holds the pre-registration; `runall.sh` reruns each step; `JOBS.txt` lists every job).
- Training done on Fir (9917870-72). Blind prediction round 2 on Nibi: 151 of 153 tasks done; tasks 30119859_15 (seed 1) and 30119861_14 (seed 2) hit the 12 h limit (TIMEOUT). The downstream jobs 30119866 (average), 30119868 (spread), 30119869 (render) and 30119880 (collect) are stuck in DependencyNeverSatisfied and must be cancelled.
- Next step (needs the PI's yes): rerun only those 2 tasks with a 24 h limit, then the average, spread, render and collect jobs. About 30-50 CPU-h on Nibi. Never resubmit the completed tasks or any id in `JOBS.txt`.
- Then write the `BLIND.md` Result, record a finding on q97, and mark this task done.
