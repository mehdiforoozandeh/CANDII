# EpiATLAS p-value scale diagnosis (decision row 19)

Written 2026-12-04, before any diagnosis job ran. No arm result existed when this file was committed.

## Problem

The pilot missed gate (a) on its 2 EpiATLAS experiments. Gate (b) was exact on both. Values are from
`out/<exp>/gate/gate_a.json` of the pilot on cs-venus-03 (`/localscratch/mfa76/epi4d_pilot/`):

| experiment | track | Pearson r | ratio of means (ours / IHEC) |
|---|---|---|---|
| IHECRE00000004.H3K27ac (BLUEPRINT, single-end 42 bp) | signal p-value | 0.9574 | 1.2049 |
| IHECRE00000004.H3K27ac | fold change over control | 0.9444 | 0.9888 |
| IHECRE00001002.H3K4me3 (CEEHRC CEMT, paired-end 75 bp) | signal p-value | 0.9775 | 0.6561 |
| IHECRE00001002.H3K4me3 | fold change over control | 0.9608 | 0.9815 |

The fold-change tracks agree in scale (ratio 0.98 to 0.99). The p-value tracks do not, and the error has
opposite signs on the 2 experiments.

## Facts read before the arms were fixed

Sources: the IHEC `qc.json` of each experiment (on Solar, `dl/files/`), the pilot `meta.json` files,
the v2.2.2 image's `encode_task_macs2_signal_track_chip.py`, ENCODE chip-seq-pipeline2 tag `v1.1.4`
(`src/encode_macs2_chip.py`, `chip.wdl`, `docker_image/Dockerfile`), and
`IHEC/integrative_analysis_chip` (`encode-wrapper/get_encode_resources.sh` checks out `tags/v1.1.4`).

1. The IHEC container v1.1.4 runs ENCODE chip-seq-pipeline2 v1.1.4. That image pins
   MACS2 2.1.1.20160309 (python2). Our pilot ran MACS2 2.2.4 in the chip-seq-pipeline v2.2.2 image.
2. Both pipeline versions set the `bdgcmp -m ppois` scale factor as `sval = lines(ChIP tagAlign) / 1e6`.
   Neither version uses `min(ChIP reads, control reads)`. Both run `macs2 callpeak ... -p 0.01 --nomodel
   --shift 0 --extsize <fraglen> --keep-dup all -B --SPMR`.
3. Read counts. The IHEC `nodup_flagstat_qc` totals against our filtered pooled tagAlign lines:
   H3K27ac ChIP 19,698,166 vs 19,695,990 (ours 0.011% fewer); its control 22,736,054 vs 22,734,433;
   H3K4me3 ChIP 56,600,832 vs 56,597,470; its control 56,390,386 vs 56,389,438. The downloaded IHEC BAMs
   are the deduplicated BAMs, and our ENCODE filter pass on them removes about 0.01% more reads.
4. Fragment length. IHEC `xcor_score.est_frag_len`: H3K27ac 185, H3K4me3 190. Ours (v2.2.2 xcor rule on
   the IHEC BAM): 140 and 110.
5. Control subsampling. The pilot applied none (`ctl_subsample` 0 in both ChIP `meta.json`; the rule is
   `max(5 x ChIP reads, 200 M)` and neither control is that deep). ENCODE v1.1.4 has
   `ctl_subsample_reads = 0` and no depth-ratio subsampling. The two rules give the same control here.
6. Control file. The IHEC index holds one Input BAM per epigenome
   (`IHECRE00001002/Input/` lists one `ctl_noseq.bam`, checked 2026-12-04), and the control counts in
   the IHEC `qc.json` (`ctl_nodup_flagstat_qc`) match the control we used (fact 3).

## Arms

Each arm makes one change against the pilot's p-value track. The measure is Pearson r and the ratio of
means at 25 bp against the released IHEC p-value bigwig, by the pilot's `compare_bw.py` (bin mean,
chr1-22, X, Y). Every arm also reports r and the ratio against the pilot's own track. Each arm writes
`arm.json` (`experiment, arm, pearson_r, ratio_of_means, wall_s`, plus diagnostics).

| arm | the one change | class | job |
|---|---|---|---|
| replay | none: the pilot's inputs, fraglen and sval re-run by `diag.py` | check | sval |
| sval_ihec | sval = IHEC `nodup_flagstat_qc` ChIP total / 1e6 (the v1.1.4 formula on IHEC's count) | our procedure | sval |
| sval_min | sval = min(IHEC ChIP total, IHEC control total) / 1e6 (the formula in the build plan) | informative | sval |
| fraglen_ihec | `--extsize` = IHEC `est_frag_len` (185, 190) | documented IHEC difference | fraglen_ihec |
| no_filter | treatment = the pilot's no-dedup pooled tagAlign, i.e. the IHEC BAM without our filter pass; sval from its lines | our procedure | no_filter |
| macs2_v114 | MACS2 2.1.1.20160309 and the v1.1.4 signal commands, from the ENCODE v1.1.4 image | documented IHEC difference | macs2_v114 |

Two plan arms need no compute. The control subsampling rule gives the same control under both pipelines
(fact 5). The control file is the one IHEC used (fact 6). Each is recorded as "resolved without compute".

The arm `macs2_v114` needs the image `chip-seq-pipeline_v1.1.4.sif` at
`/localscratch/mfa76/epi4d_build/epiatlas_diag/images/`. Cluster environments are set up by builder C4
only, so `submit.sh` does not submit this arm by default. Run `bash submit.sh macs2_v114` once the image
exists. The arm job exits with code 3 and spends no compute when the image is missing.

The `replay` arm validates `diag.py`: it must reach r >= 0.9999 and a ratio of means within 0.999 to
1.001 against the pilot track on both experiments. If it does not, no other arm of that experiment counts.

## Budget

20 job-h at most (decision row 19). The planning unit is the pilot's mean signal-track time,
4,927.81 s = 1.37 job-h per job. Default submission: 3 jobs x 2 experiments = 6 jobs = 8.2 job-h.
With `macs2_v114`: 8 jobs = 11.0 job-h. `submit.sh` refuses a submission that would take the planned total
in `jobs.tsv` past 20 job-h. Each job: cs-venus-03, 4 CPUs, 64 GB, 8 h wall limit.

## Verdict

Call an arm "reaching" when r >= 0.99 on both experiments, with the replay check passed on both. Arm
classes: "our procedure" arms are `sval_ihec` and `no_filter` (both trace to our second filter pass over
an already filtered IHEC BAM, a step the documented ENCODE and IHEC procedures do not take); "documented
IHEC difference" arms are `fraglen_ihec` and `macs2_v114`; `sval_min` and `replay` are informative only.

verdict rule: `drop` only when an "our procedure" arm is reaching and no "documented IHEC difference" arm that ran is reaching; if `macs2_v114` did not run, the drop is written as "drop, provisional until macs2_v114 runs"; else `keep`, naming the reaching arm with the highest minimum r over the 2 experiments as the arm that explains the gap, or "not isolated" when no arm is reaching (with the arm whose ratio of means is closest to 1 on both named as the best partial explanation).

## Outputs on Solar

`/localscratch/mfa76/epi4d_build/epiatlas_diag/arms/<experiment>/<arm>/` holds `arm.json`,
`progress.txt` and the arm's p-value bigwig. Logs: `/localscratch/mfa76/epi4d_build/epiatlas_diag/logs/`.
The pilot root is read only.
