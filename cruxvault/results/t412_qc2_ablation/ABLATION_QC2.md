# QC v2 of the v5 ablation sets (C21)

Check: `tools/t412/realism2.py run` (set-level rule, alpha 0.10, calibration
`v6_work/C13s/calibration/qc2_calibration.json`: "Calibration: calibrated (0.892)") and
`tools/t412/noisefit.py check` (reference `v6_work/C14_r3/countmodel_ref.json`, "calibrated"),
code f346b21a (`code_v6_C21`), chromosome 21. Solar Slurm job 513388 (12 min, 16 CPUs, 3.3 CPU-h).
Each set was scored at check seed 0 and check seed 1. Effects were not run, because the sets have
no arm views; every gate therefore reads "incomplete" (DNase-seq has 10 gated synthetic tracks;
the gate needs 16). This file reads the layers, not the gate.

Sets (8 cells, 176 base tracks each, same cells as `v5_small`): `v5_no_dedup`, `v5_no_depth`,
`v5_no_enrich`, `v5_no_mapq`, `v5_no_readlen` under `$T/covfx_work/ablation/`, and `v4_small`,
`v5_small` under `$T/synth/`. Per-set reports: `seed0/<set>/QC2.md`, `qc2.json`,
`qc2_tracks.tsv`; seed 1: `seed1/<set>/qc2.json`; count model: `countmodel_<set>.json`.
All tables: `SUMMARY.md` (made by `summarize.py`).

## Result

| set | HW assays passing (of 8), seed 0 [1] | all assays (of 27) | HW passing marginals layer | HW passing count model |
|---|---|---|---|---|
| v5_small | 0 [0] | 0 [0] | 1 [0] | 2 |
| v5_no_dedup | 3 [4] | 4 [5] | 3 [4] | 6 |
| v5_no_depth | 0 [0] | 0 [0] | 1 [0] | 2 |
| v5_no_enrich | 0 [0] | 1 [1] | 0 [0] | 2 |
| v5_no_mapq | 0 [0] | 0 [0] | 2 [2] | 1 |
| v5_no_readlen | 1 [1] | 2 [2] | 1 [2] | 2 |
| v4_small | 3 [3] | 6 [6] | 3 [3] | 7 |

HW = high-weight assay (10 or more training cells; 8 assays). v5_no_dedup passes H3K27ac,
H3K36me3, H3K4me1 (seed 0; seed 1 adds one more). The seed-0 scores of v4_small and v5_small
reproduce the C13s scores exactly (every marginal adjusted p is equal).

Change against v5_small (same check seed), with the noise floor:

| removed component | d HW passing marginals, seed 0 [1] | failing statistics removed in >= 3 HW assays |
|---|---|---|
| dedup | +2 [+4] | acf_25bp (3 [4]); acf_100bp (3 [2]) |
| depth | +0 [+0] | none (tracks byte-identical to v5_small) |
| enrich | -1 [+0] | none |
| mapq | +1 [+2] | none |
| readlen | +0 [+2] | none |

- Noise floor: check seed 0 against check seed 1 on the same set moved the HW marginals count by
  at most 1 (7 sets) and changed at most 5 (assay, statistic) cells. This floor covers only the
  check's own draws (thinning and permutations). There is no generator-seed floor: no second
  generator seed of any of these sets exists (`v5_seed1` has no tables, and the plan excludes it).
- Decision rule (mine): a component is named only when the plan's threshold holds at both check
  seeds. dedup meets it at both (+2 and +4, above the floor of 1). mapq and readlen meet the +2
  threshold at seed 1 only, which is within 1 of the floor; they are not named.
- dedup in detail: with the dedup transform on, the synthetic acf_25bp (lag-1 autocorrelation at
  25 bp) is above the real median in 8 of 8 HW assays (gap +0.08 to +0.32; the statistic fails in 6). Removing dedup
  brings it to the real value in H3K27ac, H3K36me3 and chipseq-control (gap within +-0.011) and
  lowers it in H3K4me1 and H3K4me3. The count model also passes in 6 of 8 HW assays instead of 2.
  Removing dedup makes DNase-seq worse (9 failing statistics instead of 4; acf_25bp gap +0.28
  against +0.12). `v5_no_dedup` also changes the duplicate rates (`dup.accessibility_*.rate`) in
  its priors, so the DNase-seq change is not from the dedup step alone.
- depth: `depth.thin_after_dedup = 0` produced byte-identical base tracks (528 of 528 content
  hashes equal). The depth transform acts only on arm views, which these sets lack. It is not
  tested here.
- No repair set exists on Solar, so no set measures whether a repair fixes the defect. The
  `Repair:` line gives the measured defect for the repair to target.

## Limits of the check (from C13s)

- The check does not separate H3K27me3, H3K36me3 and H3K27ac sets from H3K4me1 sets, and it
  separates H3K27me3 from H3K9me3 in only 2 of 3 draws. The passes of H3K27ac, H3K36me3 and
  H3K4me1 in `v5_no_dedup` therefore do not show the mark-specific shape is right.
- At matched depth the count-distribution statistics (Wasserstein-1 of log1p CPM) do not see
  sparsity. The count-model layer is the only layer here that sees it.
- A real set fails at about 0.11 by construction, so one failing assay alone is weak evidence.

Unwire: dedup
Repair: dedup: the v5 dedup transform (dedup.positions_per_bin 40) raises the 25 bp lag-1 autocorrelation above real in all 8 high-weight assays (failing in 6) and fails the count model in 6 of 8, and removing it fixes acf_25bp in 3 to 4 assays and the count model in 4 more assays while making DNase-seq worse.
