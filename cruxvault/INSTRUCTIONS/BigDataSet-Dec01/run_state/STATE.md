# Epi4D build: state page (rewritten at each milestone)

Updated: 2026-12-04. Build task t405; branch data-acquisition/t405-epi4d-build (draft PR 81), worktree /Users/mforooz/Desktop/research/libbrechteam@sfu/.orchestrate-wt/CANDII/t405-build. Run state lives HERE (this branch), not in the main checkout.

## Goal now
Day 1 of PLAN.md (catalogue, groups + split, Nibi/Solar setup, code, EpiATLAS diagnosis, canary definition), then the canary and the PI checkpoint.

## Done
- Pilot close-out committed on spec branch f9cd1c70: gates pass for all ENCODE assays; filtered counts exact for 50/50 ChIP+ATAC replicates; DNase falls back to our filter (A8); cost 1.49-1.56 job-h/measurement on the capped set.
- Recount reproduced 330 / 5,420 exactly.
- PI go (row 18); EpiATLAS keep + diagnose (row 19); transfer via Duo master on node (row 20).

## In flight
- Planner (fable) writing .orchestrate/plan.md in the worktree.
- Laptop -> Nibi rsync of survey metadata to /project/def-maxwl/mforooz/epi4d/survey_inputs/ (A11), background shell.
- Solar job 497150: second-method gate (a) check; result -> results/t399/pilot/closeout/ and PILOT.md section 2 (spec branch).

## Cluster
- Fir: refuses new sessions (2026-12-04); PI asked to reconnect. Build sized on Nibi + Solar until then.
- Nibi OK; Solar OK.

## Next 3 steps
1. Review plan (plan check agent), then wave 1 builders in chunk worktrees.
2. Check job 497150 once; finish PILOT.md section 2.
3. Canary submission after code merges.

## Open asks to the PI
- Reconnect Fir: hpc down fir; hpc up fir.
