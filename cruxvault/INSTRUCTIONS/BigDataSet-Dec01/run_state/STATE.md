# Epi4D build: state page (rewritten at each milestone)

Updated: 2026-12-04 (afternoon UTC). Build task t405; branch data-acquisition/t405-epi4d-build (draft PR 81), worktree /Users/mforooz/Desktop/research/libbrechteam@sfu/.orchestrate-wt/CANDII/t405-build. Plan: .orchestrate/plan.md in that worktree (Log section = retries and verdicts). Common builder brief: session scratchpad brief_common.md.

## Goal now
Day 1 of PLAN.md, then the canary and the PI checkpoint. PI go given (row 18).

## Done (merged on the build branch)
- Wave 0: origin/main merged (count builder). Wave 1: scope tables (5,421 measurements after the deterministic tie-break, A22), core library (views, catalogue, nested depth ladder A25), cluster setup scripts (C4), EpiATLAS diagnosis scripts (C5).

## In flight
- Similarity groups (C2) retry 1: retarget to 5,421; ontology files to Nibi. 106 groups (A29).
- Wave 2 builders: input files (C6), reads (C8), crop emulation (C9), count/store/verify (C10), gates + setup collection (C11), job scripts + collect (C12).
- Jobs: Nibi setup 29469156/58/60; Solar setup 497273; Solar EpiATLAS diagnosis 497276-497281; Solar second-method gate check 497150 (spec branch, PILOT.md section 2 pending). One check scheduled (background shell, ~45 min).

## Next 3 steps
1. Review/merge wave 2 slips; then wave 3 (frozen split C7, parity smoke C14).
2. After C4 setup jobs finish: EpiATLAS macs2 v1.1.4 arm (A24) once its image is on cs-venus-03.
3. PI review of group table and split balance, then wave 4-5 (canary definition, readiness), then canary submission and checkpoint.

## Cluster
- Fir: refuses new sessions; PI asked to reconnect. Not needed before the emulation gates (A20).
- Nibi OK. Solar OK (singularity-ce 4.1.2 only, A28).

## Open asks to the PI
- Reconnect Fir: hpc down fir; hpc up fir.
