# Log

Append-only. Written only by scripts/log.sh. Previous part: log/LOG-20261223T032523Z.md
- 2026-12-23T03:25Z glossary: blocked reply with downsamples

| D | date, decision (rows D1 to D333 are in log/LOG-20261223T032523Z.md) |
|---|---|
| D334 | 2026-12-22, PI RULING ("i) yes", to the ask "Should the recorded-lab change be tested on the validation board in January? It needs no training and under 170 core-hours"): in January, score the final model on the validation board with each experiment fed its own recorded lab (`tools.t434.core predict --lab own`, exp/t434-proto-train 66c8644c) against the class-typical lab; a test only, the recipe changes only by a further PI ruling. ALSO: the latent scratchpad arm is in the Fir queue (87 jobs, 13,265 CPU-h); the iterative family is 678 jobs, 934 tasks, ledger 124,303 CPU-h; every Fir submission is finished; about 389,300 of 391,000 reserved. NOTE: the log rotated at 2026-12-23T03:25Z; the next id is the maximum over this file and the previous part. |
