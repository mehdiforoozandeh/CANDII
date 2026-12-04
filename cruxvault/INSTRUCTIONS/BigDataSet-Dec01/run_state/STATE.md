# Epi4D build: state page (rewritten at each milestone)

Updated: 2026-12-04 ~18:30 UTC. Build task t405; branch data-acquisition/t405-epi4d-build (draft PR 81), worktree /Users/mforooz/Desktop/research/libbrechteam@sfu/.orchestrate-wt/CANDII/t405-build. Plan: .orchestrate/plan.md in that worktree (Log section = retries and verdicts). Common builder brief: session scratchpad brief_common.md.

## Goal now
Day 1 of PLAN.md, then the canary and the PI checkpoint. PI go given (row 18).

## Done
- Waves 0-2 and C16 merged (scope 5,421; groups 106; build spec 5,392, 29 set aside; 30.13 TB download).
- PI rows 21-23 (2026-12-04): merge donor-linked groups; diverse 10% Test A; Fir reconnected, all 63 emulation references reachable.
- Nibi setup collected (A45): same image digest and tool versions as Solar; runtime differs (apptainer vs singularity-ce).
- Spec branch: second-method gate check (497150) reproduced all 38 r values (commit 27eab220).
- EpiATLAS diagnosis arms: fraglen_ihec raised r to 0.976 / 0.985; sval and no_filter arms gave no gain.
- Split audit and reports: results/t405/split/SPLIT_A_BALANCE.md, SPLIT_B_BALANCE.md, literature_splits.md (commit 7d3d4397). Deck for the PI and Max: presentations/epi4d-splits, artifact https://claude.ai/artifact/PmVZ1soiUksm5bgWY8tgCZ (1f1dc478, 819fbbf4).
- Root cause found: EpiATLAS noseq BAMs hold CIGAR 1M, so our tagAligns had 1 bp reads (A43). Crop views on reads not longer than k were empty (A44).

## In flight (builders)
- None. C7 retry 2 (split A47, row 24 track-level set-aside), C17 (A42) and C18 (A43, A44) are merged.
- Solar jobs 498516, 498517: EpiATLAS gate rerun with the noseq repair. Collect once, then write the verdict.

## Next 3 steps
1. PI and Max choose a split option (A fix and report, B redraw, C redraw and add test sets). Then fix the pooled-donor and Roadmap-duplicate bugs.
2. Collect the noseq_repair arm; EpiATLAS verdict. Rerun the parity smoke on Solar and Nibi at the merged sha (A45).
3. Waves 4-5 (canary definition C13, readiness C15); emulation gates on 63 references; canary; PI checkpoint.

## Cluster
- Fir OK again (2026-12-04, login3). Nibi OK. Solar OK.

## Open asks to the PI
- Split option A/B/C, after the meeting with Max. Nothing downloads before then.
