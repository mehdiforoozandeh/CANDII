# Epi4D build: state page (rewritten at each milestone)

Updated: 2026-12-04. Foreman session; brief = HANDOFF_2026-12-04_epi4d-build.md.

## Goal now
Pilot close-out (handoff section 7), then ask the PI once for the go to build. Build NOT approved.

## In flight
- Subagent: pilot close-out on Solar cs-venus-03 (collect.py, verify_gate.py, filtered-count match per pipeline version, Solar-to-Nibi transfer feasibility, fill PILOT.md). No commit yet.
- Subagent: rebuild unit table (results/t399/scripts/build_units.py) in session scratchpad; recount 13,355 / 13,214 / 12,140 / 5,420; fractions EpiATLAS, paired-end, accessibility.

## Cluster
- Fir: master up but "Session open refused by peer" on new sessions (2026-12-04). Reported to PI.
- Nibi: OK; /scratch 4993 GiB used (PI soft quota 20 TB).
- Solar: OK; no jobs queued.

## Next 3 steps
1. Review both slips; commit PILOT.md + closeout evidence on the spec branch; push.
2. Transfer-rate test Solar to Nibi (needs a non-interactive path; see slip).
3. Ask the PI for the go (alacarte), with updated cost from the pilot and recount.

## Open asks to the PI
- Fir refuses new SSH sessions: hpc down fir; hpc up fir.
