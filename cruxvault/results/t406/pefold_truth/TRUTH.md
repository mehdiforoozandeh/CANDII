# PF1b: truths of the PE fold and the p-value Average pool

Chunk PF1b of the plan amendment "PE fold round (2026-12-08)". Tool: `tools/t406/pe_truth.py`.
Job body: `slurm/t406/submit_pefold_truth.sh`. Rebuild: `bash runall.sh` (job ids in `JOBS.txt`).
Cluster root: Fir `/scratch/mforooz/t406/pefold/`. Rules: `../pefold/PASS_RULES.md`, sections
"Fold rule", "Truths of the fold" and "Out-of-fold rule".

## Lists

The tool derives its lists itself, from `../pefold/HOLDOUT_EXPERIMENTS.txt` and Fir
`/project/def-maxwl/mforooz/ONION/tables/eic_v1_3_2/measurements.tsv`. It does not read the files
of chunk PF1a.

- Pool: the pooled base non-control training experiments outside the fold. A pooled base row has
  unit `pooled`, no arm, and an id that ends in `.base`. The tables hold 249 such experiments (218
  uniform, 31 native). 249 - 13 = 236. The tool stops on any other count.
- Fold: 15 experiments. 14 are scored. ENCSR536SZD (H3F3A) is not scored, because the pool holds no
  H3F3A track.
- Single-end view of a fold experiment: its pooled `se` row when present, else its pooled base row
  when that row is single-ended. 13 of the 14 scored tracks use an `se` row. ENCSR539TKY (C25M22)
  uses its pooled base row, which is single-ended in `eic_v1_3_2` (rebuilt by task t403).
- `truth_index.tsv` holds 264 rows: 14 `pefold`, 236 `oof`, 14 `pefold_norm`. Before the jobs
  finish, `n_bins` and `sha256_chr21` are empty; `runall.sh` step 4 replaces the file with the
  filled index.

## Products

| product | content | route |
|---|---|---|
| `truth/pefold/` | 14 scored fold tracks, 23 chromosomes | `eic_score.prepare_truth` over `truth/pefold_links/` (symlinks to the official bigWigs) |
| `truth/oof/` | 236 pool tracks, chr1, chr11, chr21 | `eic_score.bin_bigwig`, `apply_blacklist`, float32; the arithmetic of `eic_score._bin_truth_one` |
| `truth/pefold_norm/` | normalized-truth analog of the 14 tracks (report only) | single-end view, floor conversion, blacklist deleted, quantile-normalized |
| `pavg/<assay>/` | `<chrom>.npy` float64 sum over the assay's pool members; `members.txt`; `qref.npy` (genome-wide assays); `DONE` | same binning as `truth/oof` |

- The p-value Average of an assay is sum / n. The leave-one-out Average of member k is
  (sum - y_k) / (n - 1), with y_k read from `truth/oof`.
- `pavg` covers 34 assays, i.e. every assay with a pool member. 22 assays are genome-wide: the
  assays of the 14 scored fold targets and of the 43 sparse targets. 12 assays have chr1, chr11 and
  chr21 only. The genome-wide assays hold 208 member tracks.
- Floor conversion: `score_ext.convert_ext` (the frozen scorer at `/scratch/mforooz/t399/entry/code`),
  mode `plug_in`, eps 1e-6, extended counting. The covariates are the single-end view's own depth,
  read length and store counts, its observed control (the view's `control_measurement_id`), and the
  `extsize` of both rows from `eic_v1_3_2/ext.tsv`.
- Quantile normalization: the reference of an assay is `pavg/<assay>/qref.npy`, i.e. the mean over
  the assay's pool members of their sorted values at 1,000,000 bins. The bins are a fixed sample
  (numpy `default_rng(0).choice`, without replacement) of the concatenated 23-chromosome
  blacklist-deleted grid. A bin of the target goes to the reference value at its quantile
  q = (r - 1) / (N - 1), where r is the tie-aware average rank of the bin over the target's N bins.
  The reference is interpolated linearly. This tie rule is a builder's decision.

## Checks

- Format (in the smoke job): validation track C25M21, chr21, by the `truth/oof` route, compared
  byte for byte with `/scratch/mforooz/eicx/val/score_cache/truth/C25M21/chr21.npy`. Result:
  `check/format.tsv`. `runall.sh` submits nothing more unless it reads `OK`.
- Floor (final job): the floor track of C25M26 compared with the existing validation floor entry
  `/scratch/mforooz/t399/entry/val_floor/raw/C25M26/C25M26.npy` (the same `se` counts and the same
  covariates). Tolerance 1e-6. Result: `check/floor.tsv`.
- Pool sum (final job): for one 3-chromosome assay, the `pavg` sum equals the sum of the members'
  `truth/oof` files exactly. Result: `check/pavg.tsv`.

## Reading the out-of-fold cache

`common.load_truth(cache, track)` reads all 23 chromosomes, because `eic_score.load_truth` does.
It has no `chroms` argument. Chunk PF1b does not own `common.py`. A reader of `truth/oof` must
load `<cache>/truth/<track>/{chr1,chr11,chr21}.npy` with `np.load`.
