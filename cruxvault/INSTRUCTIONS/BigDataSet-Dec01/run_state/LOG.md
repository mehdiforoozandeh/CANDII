# Epi4D build run log (append only, UTC)

- 2026-12-04T11:10Z foreman session started from HANDOFF_2026-12-04_epi4d-build.md; build go NOT given.
- 2026-12-04T11:10Z hpc status: fir, nibi, solar masters up. Fir refuses new sessions ("Session open refused by peer", 206.12.125.2 and .3). Nibi OK (scratch 4993 GiB used). Solar OK, no jobs queued.
- 2026-12-04T11:11Z spawned close-out and recount subagents; STATE.md written.
- 2026-12-04T11:16Z recount DONE: 13,355 / 13,214 / 12,140 (330 CT, 2,828 pairs) / 5,420 all reproduced. Capped fractions: EpiATLAS 28.1% (1,525), PE 32.3%, accessibility 10.3%. ENCODE download 22.51 TB filtered + 21.58 TB unfiltered (PE+access); EpiATLAS bytes unknown. Outputs in session scratchpad units/.
- 2026-12-04T11:18Z pilot close-out (partial): gate (b) 34/34 units 0 differing bins; gate (a) 14/14 ENCODE assays pass (lowest H4K20me1 0.992/0.993); EpiATLAS misses (H3K27ac 0.957/0.944, H3K4me3 0.978/0.961); filtered counts exact for all 50 ChIP/ATAC replicates over 7 pipeline versions; DNase v3.0.0-alpha.2 0/2 exact. Pilot measured 280.65 job-h (gates 132.32, production 103.62, failures 37.23). Capped-set cost 1.49-1.56 job-h/measurement = 8,080-8,450 job-h; gates ~430 job-h. Solar->Nibi: no non-interactive path (MFA). Job 497150 still running.
- 2026-12-04T11:18Z found results/t399/ is gitignored and untracked on every branch (handoff said the pilot code is on the spec branch; it is not). Commit needs conversion to the runall contract.
- 2026-12-04T11:21Z PI: GO to build (row 18); EpiATLAS keep + diagnose day 1 (row 19); Solar->Nibi via Duo master on node (row 20). t399 results converted to runall contract (runall check 35/35).
- 2026-12-04T11:32Z build task t405 created; branch data-acquisition/t405-epi4d-build in worktree /Users/mforooz/Desktop/research/libbrechteam@sfu/.orchestrate-wt/CANDII/t405-build (from spec f9cd1c70). Run state moves to this branch.
- 2026-12-04T11:43Z survey metadata copied to Nibi /project/def-maxwl/mforooz/epi4d/survey_inputs/ (A11).
- 2026-12-04T11:43Z planner done: 16 chunks, waves 0-4 (.orchestrate/plan.md). Plan review spawned. ENCODE download already 44.09 TB (> PLAN 40 TB bound, < 60 TB stop).
- 2026-12-04T11:46Z plan review returned 20+ findings; planner amending once with foreman rulings (A19-A21).
- 2026-12-04T11:49Z plan amended (waves 0-5, 16 chunks); halves on every view add ~0.3-0.4 job-h/measurement (canary checkpoint item). Wave 0 (merge origin/main) starts.
- 2026-12-04T11:51Z wave 0 merged (origin/main into build branch, a3acc1b3). Wave 1 (scope, groups, core library, cluster setup, EpiATLAS diagnosis) spawned.
- 2026-12-04T11:54Z C1 scope tables: unstable component dedup found; send-back for deterministic tie-break (A22).
- 2026-12-04T11:57Z EpiATLAS diagnosis submitted on Solar (497276-497281, ~8.2 job-h); leading suspect fragment length (IHEC 185/190 vs pilot 140/110). macs2 v1.1.4 arm follows cluster setup (A24).
- 2026-12-04T11:58Z cluster setup submitted: Nibi 29469156/58/60, Solar 497273. One check scheduled in 45 min.
- 2026-12-04T12:19Z wave 2 merged except input files (C6). 208 tests pass. Nibi compute has internet (net probe 29469156 COMPLETED). Nibi env 29469158 RUNNING; EpiATLAS diagnosis 3 running, 3 pending; 497150 running. Emulation references: 21 usable now, 42 wait for Fir (A37).
