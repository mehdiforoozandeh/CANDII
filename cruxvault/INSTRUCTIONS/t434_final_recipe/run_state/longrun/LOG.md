# Log

Append-only. Written only by scripts/log.sh. Older entries rotate to log/.
- 2026-12-13T21:19Z longrun initialized (protected=cruxvault/INSTRUCTIONS/final_recipe, job_prefix=t434_)
- 2026-12-13T21:19Z kickoff: ledger G1-G25, decisions D1-D6, umbrella exp/t434-final-recipe at 78b0f215
- 2026-12-13T21:20Z planner spawned (fable) to write .orchestrate/plan.md; PR 88 draft open
- 2026-12-13T21:33Z plan written: 24 chunks, waves 0-8, caps 5,860 CPU-h; plan review spawned (opus)
- 2026-12-13T21:33Z decision D7: blacklist v2 masking allowed as an ablation row only (public annotation); D8: fork-5 blind strength value deferred to wave 5 (default training median); D9: second blind entry budget decided after blind entry 1
- 2026-12-13T21:41Z plan review logged: real cost ~7,500-8,500 vs 6,000 cap; 13 factual errors; planner amending with foreman rulings (budget stop at 6,000 used, base-stage PI milestone, cuts C6 pilot/C8 probe/C18 blacklist/C20 gated, no look cap per PI fork 1, MOESM4 skip rule, fairness column whitelist)
- 2026-12-13T21:48Z plan accepted (amended once); wave 0 C0 launched
- 2026-12-13T21:54Z glossary: blocked reply with t399
- 2026-12-13T22:01Z C0 merged (8658e43c); wave 1 launched: C1 C2 C3 C4a C6 C7
- 2026-12-14T07:50Z PI ruling D15: 2019 pipeline constants inferred from the truth admissible (pipeline-level only)
- 2026-12-14T07:53Z audit: first audit; 21 P0/P1 open, none measured; fixed: D4 superseded by D16, D17-D19 recorded, G6/G20 text completed, D8 listed as due ask; term_counts.json empty (termcheck inert)
- 2026-12-14T08:43Z glossary: blocked reply with float16
- 2026-12-14T08:51Z glossary: blocked reply with h100
- 2026-12-14T10:44Z status: validation cores 3x43 COMPLETED; means 10531021/73 PENDING. GPU probes done: Avocado 0.19 s/step -> 60 epochs ~17 h (train 10546654, predict 10546655); eDICE 0.082 s/step -> 50 epochs ~20 h (train 10546656, predict 10546662). ICC base shards running 2h45; ICC fit probe COMPLETED; Avocado CPU probe COMPLETED (moot under D25).
- 2026-12-14T18:01Z base ICC pulled: count_crps 1.169+-0.022 better than both earlier heads; specific_variance_recovered 0.434 worse (0.504/0.508); rest ties. Average metrics 10617037; eDICE CPU store 10616986; C15, C13 builders spawned.
- 2026-12-14T20:30Z C15 merged (44658ee9): validation default recipe floored_mean_raw_r2 0.197, gwcorr median 0.632, 43 targets; forks 4-7 keep default. C13 merged; probe 10619034. C16, C18 spawned.
- 2026-12-14T21:39Z C16 merged (late fusion keep, 0.2075 vs 0.1967); C18 merged (geometric no-cap keep); C16 retry for blind path; ICC distribution arms submitted; C22 spawned.
- 2026-12-14T22:07Z Average on ICC scored: count_crps 1.456, pit_deviation_pooled 0.0465 (n=41) vs base 1.169/0.030. eDICE CPU metrics 10671047; ChromImpute full 10671208 at cap 90 (D28). Valboard probe 10666468 running; ICC distribution arms running; GPU rivals 11 h in.
- 2026-12-15T08:27Z glossary: blocked reply with d8
- 2026-12-15T08:31Z PI rulings D32-D34: launch blind entry 1 now in parallel; freeze-list addition approved; strength arm scored with assay-median blind strength
- 2026-12-15T08:42Z blind entry 1 launched: both looks registered and pushed, ckpts on Nibi, ridge array Fir 10800186; waiting on the PI's two Globus transfers. C21 builder spawned.
- 2026-12-15T08:55Z Globus transfers started in the PI's browser at his instruction: blind average 9.3 GB and class-average control 12.6 GB, Fir -> Nibi, same paths; both report transfer started
- 2026-12-15T09:03Z C21 slip partial: cap 500->560 (D35); rho-times-strength height rule deferred (D36); 781-line diff to a reviewer
- 2026-12-15T09:11Z C21 review: SEND BACK, 7 defects (worst-case gating, wrong cap constant, under-reserved shards, no memory headroom, dropped failed shard, mislabelled arm column, unhashed kit). Cap 560->700 (D37); retry 1.
- 2026-12-15T09:24Z C21 accepted after retry 1 and merged; gating arithmetic re-derived and correct; 695 of 700 CPU-h reserved
- 2026-12-15T09:32Z Globus files landed on Nibi, sizes match Fir exactly. Blind entry advanced: check job 30418295 on Nibi. GPU rivals advanced: metrics 10805981, store 10805985. ChromImpute advanced: 10805988. Fixed a missing mkdir in blind1/runall.sh (D38). Committed 3150.8 CPU-h.
- 2026-12-15T09:45Z Blind role check stopped the entry on 1 of 338 rows. Verified on Fir: 294 train, 44 val, 0 blind. The mismatch is a within-experiment replicate swap (ENCSR806XIU, C25, H3K4me2, val). Gate narrowed (D39); entry advanced to the run directories, Nibi 30419081/86/91.
