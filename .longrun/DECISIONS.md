# Decisions in force

One row per decision. Superseded rows stay, with Status `superseded by <id>`. Cap: 10 KB.
Provenance: PI, agent proposal approved, agent (code-level or supplementary only).

| ID | Decision | Source (verbatim or file:line) | Provenance | Supersedes | Status |
|---|---|---|---|---|---|
| L1 | the ledger is built from BUILD_PLAN.md sections 4 and 10 by the agent, with tiers from rulings 35 and 37; no reader agent and no PI tier batch | the PI approved the plan at 2026-12-20 11:25 UTC and is asleep; the plan already fixes scope and order | agent | none | in force |
| L2 | the build runs in the worktree of branch data-acquisition/t405-epi4d-build (merged with the plan branch), not in the main checkout | the main checkout holds others' uncommitted work; the build code lives on this branch | agent | none | in force |
| L3 | ChIP-Atlas input controls are paired with a ChIP experiment inside the exact cell state (same layout, then nearest read length, then nearest SRX); the control takes that experiment's d | ChIP-Atlas records no control for a ChIP experiment (R1 line 45); ruling 30 says a control takes the d of "its ChIP experiment"; catalogue agent, commit e2800add | agent | none | in force; for PI review |
| L4 | route F total is 10,934, not 10,935: SRX9350347 (HepG2 CTCF) leaves because its state falls below the scope rule once the 6 variable-length tracks go | configs/epi4d_build/removed.tsv | agent | none | in force |
| L5 | 9 kept ChIP tracks have ENA runs with 0 reads: they take route C for d, and the converter reads their read length from the coverage knee | configs/epi4d_build/build_list_chipatlas.tsv note column | agent | none | in force |
| L6 | the mirror keeps 6 streams on Fir and 4 on Solar; no throttle raise | measured 157 MB/s total, 0 failures in 601 files; 3.90 TB / 157 MB/s = 6.9 h, done near hour 7.5, before the conversion can start (pilot gate after the PI wakes); a public academic server is spared extra load | agent | none | in force |
