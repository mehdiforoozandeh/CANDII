# Epi4D build: state page (rewritten at each milestone)

Updated: 2026-12-04 (afternoon UTC). Build task t405; branch data-acquisition/t405-epi4d-build (draft PR 81), worktree /Users/mforooz/Desktop/research/libbrechteam@sfu/.orchestrate-wt/CANDII/t405-build. Plan: .orchestrate/plan.md in that worktree (Log section = retries and verdicts). Common builder brief: session scratchpad brief_common.md.

## Goal now
Day 1 of PLAN.md, then the canary and the PI checkpoint. PI go given (row 18).

## Done (merged on the build branch, 229 tests pass)
- Waves 0-2: scope (5,421; A22), groups (106; A29), core library, setup scripts, EpiATLAS diagnosis scripts, inputs + build spec (5,392 built, 29 set aside; 30.13 TB download; A39-A40), reads, crop emulation, store/verify, gates, job scripts.

## In flight
- Wave 3 builders: frozen split (C7), parity smoke submission (C14), filtered-count gate (C16).
- Jobs: Nibi env 29469158 / probe 29469160; Solar EpiATLAS diagnosis 497276-497281; Solar 497150 (second-method gate check, spec branch).

## Next 3 steps
1. Merge wave 3; rerun collect_setup.sh when Nibi env ends; submit the Nibi half of the smoke.
2. PI review of groups + split balance (SPLIT.md); waves 4-5 (canary definition C13, readiness C15).
3. Canary submission; PI checkpoint. EpiATLAS macs2 v1.1.4 arm (A24).

## Cluster
- Fir: refuses new sessions; PI asked to reconnect. Not needed before the emulation gates (A20).
- Nibi OK. Solar OK (singularity-ce 4.1.2 only, A28).

## Open asks to the PI
- Reconnect Fir: hpc down fir; hpc up fir.
