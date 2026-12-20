# State

Rewritten, never appended. Cap: 5 KB.

## Goal now
Build the Epi4D corpus per the approved BUILD_PLAN.md: verified corpus at hour 48 (2026-12-22 11:25 UTC), one week at most. Hour 0 = 2026-12-20 11:25 UTC.

## Horizon
Time horizon: 2026-12-22 11:25 UTC (target), 2026-12-27 11:25 UTC (limit). First measured result: mirror and probe rates by hour 1 to 2. Pilot report to the PI at about hour 14 (2026-12-21 01:25 UTC); conversion at full scale waits for the PI's yes (ruling 35).

## In flight
- M mirror: Fir array 11982968 (148 x 50 files, throttle 6), Solar array 517373 (99 x 50, throttle 4). Ledger: <build dir>/ledger/mirror/*.tsv. Build dirs: Fir /scratch/mforooz/epi4d_build, Solar /project/compbio-lab/mfa76/epi4d_build, Nibi /scratch/mforooz/epi4d_build.
- Builder agents (Opus), each on branch chunk/t405-build-<name>: streams (F2, Nibi+Solar, time box job at hour 24), encode (E, Nibi+Solar), fastq (G and A, Nibi), converter (H0 masks, D1, D3, CP1b, pilot prep; no full-scale conversion), catalogue (C1 build list, split, controls).
- Read-only survey agent: Fir /project file slots of the PI's own files.

## Next
1. Hour 1 to 2: read mirror ledger rates; raise throttles if no throttling (target about 90 MB/s total).
2. Merge each builder branch as it reports; check rates against plan section 6; rebalance units.
3. Hour 10 to 14: pilot runs; write the pilot report for the PI at about hour 14.

## Open asks to the PI
1. Pilot gate at about hour 14 (2026-12-21 01:25 UTC): the PI is asleep until about 2026-12-20 19:00 UTC, so the gate is answered after waking; conversion waits.
