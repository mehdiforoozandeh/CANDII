# Decisions in force

One row per decision. Superseded rows stay, with Status `superseded by <id>`. Cap: 10 KB.
Provenance: PI, agent proposal approved, agent (code-level or supplementary only).

| ID | Decision | Source (verbatim or file:line) | Provenance | Supersedes | Status |
|---|---|---|---|---|---|
| L1 | the ledger is built from BUILD_PLAN.md sections 4 and 10 by the agent, with tiers from rulings 35 and 37; no reader agent and no PI tier batch | the PI approved the plan at 2026-12-20 11:25 UTC and is asleep; the plan already fixes scope and order | agent | none | in force |
| L2 | the build runs in the worktree of branch data-acquisition/t405-epi4d-build (merged with the plan branch), not in the main checkout | the main checkout holds others' uncommitted work; the build code lives on this branch | agent | none | in force |
