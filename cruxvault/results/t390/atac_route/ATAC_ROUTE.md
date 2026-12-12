# ATAC-seq route of the EIC entry scorer (2026-12-01, D28)

`tools/eic_entry/score_entry.py` now has a third route, `atac`, for the three blind ATAC-seq targets (C12M01, C31M01, C38M01). The PI approved it on 2026-12-01 (D28).

## The ENCODE rule

The route follows the ENCODE ATAC-seq pipeline, ENCODE-DCC/atac-seq-pipeline tag v2.2.3. The store's ATAC-seq rows were built with that same version (`pipeline_version` in the tables; the sif in `provenance.json`). The source was read from the repository at that tag on 2026-12-01.

| Setting | Value | Source (v2.2.3) |
|---|---|---|
| MACS2 call | `macs2 callpeak -t TA -f BED -g hs -p 0.01 --shift -75 --extsize 150 --nomodel -B --SPMR --keep-dup all --call-summits` | `src/encode_task_macs2_signal_track_atac.py` L58 (shift = -round(smooth_win / 2)), L61-74 |
| Control | none (`-t` only) | same, L61-74 |
| Signal | `macs2 bdgcmp -m ppois -S <TA lines / 1e6>` on the treat pileup and the control lambda | same, L116 (sval), L118-125 |
| Defaults | smooth_win 150, pval_thresh 0.01, cap_num_peak 300000 | `atac.wdl` L192-194 |

sha256 of the files read: `encode_task_macs2_signal_track_atac.py` 0aecba76d0c8ce9dc614eaa5a0711dec35a015ed6149021880d38353a484bce9, `atac.wdl` 15ecbac31d52dfdf66f1cca6278dc76ddf8ac22abc6f3e1b4b5696efb7a33896.

- Without a control, MACS2 sets lambda = max(lambda_bg, the 10 kb local window of the treatment); lambda_bg = 150 x N / gsize. `-p 0.01` and `--call-summits` change the peak calls only, not the bedGraphs.
- This rule was already in `tools/onion_eval/signal_from_counts.py` as the `atac` route (module docstring; `ATAC_SMOOTH_WIN = 150`). The DNase-seq route `macs2_no_control` is the same rule. The scorer change only (1) maps the route `atac` to that class, (2) gives ATAC-seq the pipeline's peak cap of 300000 for the MOESM4 step, and (3) makes `val-cov` emit ATAC-seq rows with frag_len = 150, the route's d, which the MOESM4 step uses as the minimum peak length.
- `depth_reads` of an ATAC-seq row is the TA line count (2 lines per fragment, paired-end), which is the pipeline's `-S` value.
- The ENCODE TA is Tn5-shifted (+4 / -5 bp, `encode_task_bam2ta.py`). The store counts come from the pipeline's own TA, and the shift is below the 25 bp bin.
- The EIC truth for ATAC-seq is ENCODE's `signal p-value` bigWig (portal sweep of 2026-08-29, `DATA.md`): analysis step `kundaje-lab-atac-seq-signals-single-rep-step-v-1`, MACS2 v2.1.0, alignments only, no control (`plan/BENCHMARK_DESIGN.md`, sources table).

## Test on observed counts

No validation experiment is ATAC-seq, so the test used the 4 training ATAC-seq experiments; the truth is the challenge's training bigWig. Each track's observed store counts (pooled uniform base) went through the route as if they were a prediction (`atac_test.py test`; plug-in, eps 1e-6, as `run`). Two training DNase-seq tracks ran beside them. Nibi job 29257037.

| Track | Route | depth_reads | nMSE | nMSE (asinh) | Pearson |
|---|---|---|---|---|---|
| C02M01 | atac | 133722514 | 0.101 | 0.210 | 0.959 |
| C20M01 | atac | 37024952 | 0.311 | 0.367 | 0.832 |
| C35M01 | atac | 106294044 | 0.194 | 0.321 | 0.905 |
| C45M01 | atac | 71899930 | 0.332 | 0.394 | 0.823 |
| C02M02 | dnase | 168011082 | 0.743 | 0.484 | 0.523 |
| C05M02 | dnase | 66283144 | 0.964 | 0.117 | 0.207 |

Source: `check.tsv`, `compare/*.json`. nMSE = mean((route - truth)^2) / var(truth) over 121240998 bins (blacklist removed, chr1-22 and chrX).

- The ATAC-seq nMSE was 0.10 to 0.33. The DNase-seq route's observed-count nMSE on its validation track C03M02 was 0.341 (`../validation_dryrun/test/check_C03M02.tsv`), so the ATAC-seq route is at or below that reference on all 4 tracks.
- The two training DNase-seq tracks did worse (0.74, 0.96). Their training truth bigWigs are probably not a p-value: ENCODE ships DNase-seq as read-depth normalized signal (`DATA.md`). C02M02's store row is single-end (`.se`). They are reported as a contrast only.

## Chip and dnase unchanged

The step-2 conversion with the new code reproduced the blind raw tracks of the previous code byte for byte for C12M02 (dnase) and C05M17 (chip) (`identity.tsv`, Nibi job 29257038). The 46 covariate rows already scored are identical under the new `val-cov` (diff of `cov_blind.tsv` against a fresh build: only the 3 ATAC-seq rows and C19M22, C19M29 were added).

Code deploy: Nibi `/scratch/mforooz/eicx_blind/entry_atac/code`. Test outputs: `/scratch/mforooz/eicx_blind/entry_atac/test`, `identity`.
