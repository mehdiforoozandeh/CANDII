# Log

Append-only. Written only by scripts/log.sh. Older entries rotate to log/.
- 2026-12-20T11:25Z longrun initialized (protected=cruxvault/INSTRUCTIONS/Epi4D, job_prefix=epi4d_)
- 2026-12-20T11:26Z hour 0: PI approved BUILD_PLAN.md; tunnels up on Fir, Nibi and Solar; ledger G1 to G17 written
- 2026-12-20T11:28Z M started: Fir array 11982968 (148 chunks of 50, %6), Solar array 517373 (99 chunks, %4); build dirs Fir /scratch/mforooz/epi4d_build, Solar /project/compbio-lab/mfa76/epi4d_build
- 2026-12-20T11:29Z five builder agents started: streams, encode, fastq, converter, catalogue
- 2026-12-20T11:39Z C1 merged (e2800add): 11,159 ChIP-Atlas tracks, CP2 passes, control pairing inside cell state
- 2026-12-20T11:45Z M rate at 17 min: Fir 361 files 93.0 GB (about 93 MB/s on 6 streams), Solar 240 files 65.1 GB (about 64 MB/s on 4 streams), 0 failures; 3.90 TB / 157 MB/s = 6.9 h, finish about hour 7.5; throttles kept (not on the critical path; spares a public server)
- 2026-12-20T12:16Z converter merged (c9af1cbd): D1 gate 15/15 bit-identical; CP1b Fir=Solar; QC threshold 0.55142 frozen; QC band 0.8-1.4 fails 30 of 38 exact ENCODE tracks leave-one-out: question for the PI; converter agent computing calibration options
- 2026-12-20T12:21Z QC calibration (7260154c): background vs own exact copy 22/22 in 0.8-1.4; vs other experiments 8/22; exact-track 95% band 0.25-7.83 (useless as a test); source detection fails 36.4% of converted track 3 vs 10.5% of exact; pilot stop rule 2 will fire on source detection alone; PI question. Pilot waiters Fir 11988538, Solar 517476
- 2026-12-20T13:13Z streams merged (e7db4e13): Nibi only; arrays 30820442 and 30823408, controller 30822793, time box 30819590; about 20 min per unit; 9,654 experiments, 53 to route C up front; pilot d values due about 14:30 UTC; d-table copy loop on laptop every 15 min
- 2026-12-20T13:15Z Fir /project survey: mforooz owns 1,929,022 of 4,983K group files; 5 cold trees (EpiDenoise, t81_pred_B, runs, t49_baselines, t128) packed would free about 114K slots; Fir /scratch has about 11 TiB and 256K files free, no purge flags; corpus goes to /scratch (ruling 40); packing waits for the PI
- 2026-12-20T13:34Z fastq merged (e448bd34): 225 + 300 units aligning on Nibi (48 workers), count 60 workers queued; gate (b) 0 of 123,530,780 bins differ on 2 units; ETA about 23:00 UTC; Nibi compute download about 1-1.5 MB/s per connection, 12-15 MB/s with 16 ranges from SRA on AWS
- 2026-12-20T13:51Z encode merged (eb517d39): 4,893 of 5,972 building on Fir, Solar, Nibi; 394 done at hour 2.4; Fir downloads 336-766 MB/s; ETA hour 18 (Fir) to 31 (Solar); 1,079 pending without BAM inputs; store 0.6-0.85 GB per measurement
- 2026-12-20T14:09Z encode second pass (7f4e9a37): 1,049 of 1,079 pending resolved, running on Fir (array 12003541); 30 unbuildable; ETA hour 22-23; phase B submitter loop on laptop every 2 h
- 2026-12-20T21:07Z hour 9.6 status: mirror Solar 4,902/4,902, Fir 1,544/7,353; streams 728/9,654 final (ENA refusals); ENCODE stores Fir 1,855, Solar 408, Nibi 123; FASTQ counted 83/525; pilot 82/90 d final, waiters launch by 21:25 UTC; agents sent: streams source switch, mirror rebalance
- 2026-12-20T21:21Z PI rulings 42-44 logged (3a1dc284): downloads by 2026-12-22 08:00 UTC; downloads first; cutoff moved; time box rescheduled; mirror on Solar, ETA 02:15 UTC
- 2026-12-20T22:24Z PI rulings 45-49 logged (c7021773 and later): QC, pilot gate pre-approved, ENCODE pipelines for ATAC/DNase after the pass, /project packing after build, control rule Pearson-only. Streams: 1,202 final at 21:10 (controller had crashed 19:06-21:17 on a torn log line, fixed), now about 960 downloads/h, downloads end about 06:30 UTC Dec 21. ENCODE: 307 MB/s Fir + 43 MB/s Solar, ends about 03:00 UTC Dec 22. Conversion agent launched.
- 2026-12-20T22:40Z Solar quota full 22:11 UTC; Solar mirror held; ENCODE Solar share moved to Fir (ends about 22:45 UTC Dec 21); Solar data to be rsynced by the PI to Nibi /scratch, then removed from Solar
- 2026-12-20T22:49Z space watcher started; Solar copy script staged in job 518511; Solar lab-folder survey running
- 2026-12-20T23:06Z Solar Globus Connect Personal registered and connected on cs-venus-03 (job 518511); Globus CLI installed on laptop; waiting for PI globus login
- 2026-12-20T23:14Z Globus CLI logged in with consents for Nibi and Fir; Solar->Nibi tasks 34675581 (bw, 5,772 files) and 35a6be02 (encode store, 7,680 files) active at about 51 MB/s combined; rsync copy stopped; Solar lab tree: mfa76 2.17 TB, encode_data 2.13 TB, EIC 0.52 TB, Hi-C 0.12 TB
- 2026-12-20T23:32Z local Solar mirror running in job 518531 (50 files in 2 min, 79 MB/s); encode_data on Solar: 2.1 TB, 1.07M files, all mfa76, 2024-2025, old CANDI ENCODE corpus; not deleted
- 2026-12-20T23:36Z pilot passed, Fir conversion started; Nibi identity 230/230; class-rule ruling asked
- 2026-12-21T01:17Z Globus store task SUCCEEDED; counts and bytes match; Solar encode/store removed (284 GB); held Solar mirror array 517671 cancelled; local mirror 1,247 of 4,940 ok, 4 fail
- 2026-12-21T01:32Z Nibi conversion of Solar bigWigs started (test 30866252, main 30866304, cycle 30866307, nice 1000); first test track OK; projected route B finish about 15:30 UTC Dec 21
- 2026-12-21T01:34Z route C batches scheduled after the cutoff: Fir 12132896, Nibi 30867306 (08:30 UTC Dec 22); dry run 1,028 Fir, 639 Nibi; Fir scratch 16 of 19 TiB
- 2026-12-21T01:39Z Fir scratch 17.14 TiB; ENCODE downloads paused; stores moving to Nibi (4 Globus tasks); deadline at risk
- 2026-12-21T01:48Z Fir: 2.0 TB transient files freed (16.95 TB used); download array 12135603 waits on priority (fair-share 0.17); cut to 8 h, conversion niced; Solar ENCODE pool 518539 starts about 06:15 UTC
