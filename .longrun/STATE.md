# State

Rewritten, never appended. Cap: 5 KB. Updated 2026-12-21 00:20 UTC (AFK started 00:15 UTC).

## Goal now
Build the Epi4D corpus. Downloads must finish by 2026-12-22 08:00 UTC (ruling 42); processing after, as soon as possible. Hour 0 = 2026-12-20 11:25 UTC.

## In flight
- Solar-to-Nibi Globus (laptop CLI, ~/.local/bin/globus): bigWig task (5,772 files) and ENCODE store task (7,680 files); task and collection ids in .longrun/transfers.tsv; about 85 MB/s; ETA about 06:00 UTC. The Solar collection runs in job 518531. Destination: the Nibi build folder, subfolder for Solar data.
- Solar local mirror: job 518531 on cs-venus-03, /localscratch/mfa76/epi4d_build/mirror/bw, 4,940 files, ETA about 03:00 UTC. Hold job 518511 no longer needed.
- Streams (F2): Nibi + Fir split download/alignment pools; downloads ETA about 06:30 UTC; time box 2026-12-22 08:00 UTC (Nibi 30819590, Fir 12087829).
- ENCODE (E): Fir download pools 12093627, 12100728; count pool 12100729; Fir downloads ETA 2026-12-21 22:45 UTC. Phase B loop on laptop.
- FASTQ (G, A): Nibi counting.
- Conversion (F3, F4): Fir first batch 12107938, cycle job 12111496 every 2 h. Nibi conversion of Solar tracks waits for the verified copy.
- Laptop loops: d-table copy, phase B, space watcher (alarms by exiting).

## Next
1. Local mirror done: Globus localscratch -> the Nibi Solar-data folder (sync checksum).
2. Globus tasks SUCCEEDED: check counts and bytes, then remove the Solar /project copy of mirror/bw and encode/store (PI approved).
3. Nibi conversion of the Solar bigWigs: brief an agent (identity passed 230/230).
4. Requeue bowtie2 aborts once the old worker ends.
5. After corpus: rulings 47, 48; X, N, AR; archive of the old ENCODE data folder (asked).

## Open asks to the PI
1. the old ENCODE data folder on Solar (2.1 TB, 1.07M files): archive to Fir /nearline after the build, then remove? (asked 2026-12-20)
