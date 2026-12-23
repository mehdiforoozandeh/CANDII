# Epi4D: what to check on return (2027-01-05/06)

Written 2026-12-23 05:00 UTC, when DRAC access closed. Decisions: `.longrun/DECISIONS.md` L46-L62; PI rulings 53-54.

## Queued at close
| cluster | jobs |
|---|---|
| Fir | ENCODE count workers 12665451-3 (start now, +46 h, +92 h); driver loop 12626921 -> 12626925; space guard loop 12626847 -> 12626853; offline verify 12592880, 12592913, final 12592919 (begins 2027-01-04); wait 12592891 |
| Nibi | ChIP-Atlas conversion (arrays 31030853, 31017454, feeder 31030854; timeout retries 31070371, 6 h); FASTQ counts 30984392 then round 2 31069639; DNase redo leaders 31059289 -> 31059290 -> 31059291; offline verify 31033092-5; space guard loop 31049109 -> 31049110 |

## Check, in order
1. Space guard logs: `/scratch/mforooz/epi4d_build/space_guard.log` on both clusters. Any "OVER LIMIT" line means jobs were held; `squeue -t PENDING -o "%i %j %r" | grep JobHeldUser`.
2. Offline verify reports: `/scratch/mforooz/epi4d_build/offline_verify/reports/<tag>/SUMMARY.md` (trust the Jan 4 run).
3. ENCODE pool on Fir: `encode_pool.py status` (counting 0, count_fail list); driver log `encode/pool/logs/driverloop_*.out`; phase B/R units still waiting.
4. Nibi conversion: converted count vs the 2,409 + build list; `sacct` for TIMEOUT/FAILED full_conv tasks.
5. FASTQ: `bash tools/epi4d_build/status_fastq.sh` (expect counted 450+; 18 low-alignment and the real failures stay out).
6. DNase redo: `/scratch/mforooz/epi4d_build/encode_redo/LEDGER.tsv` (`bash code/redo_ledger.sh`); 2 hotspot2 tasks timed out before close.
7. Quotas: Fir /scratch files (570K at close); Fir /project 4901K of 5000K files (group, nothing of ours writes there); Nibi /scratch near the 20 TB soft quota.

## Then (January work)
1. ATAC-seq redo (214 units): new hg38 genome TSV, pilot, then queue (ruling 54). Inputs in `encode_redo/in/`.
2. Merge on Fir: Globus Nibi -> Fir of stores and npz; combine manifests; `verify --merge`.
3. Approved (PI ruling 55, 2026-12-23): write D5 (Epi4D tracks -> store layout) and the ruling 32 metadata tables; then step S (store build) once on Fir, then CP7.
4. After the corpus: rulings 37, 48, 51; onion stays (live t434 data).
