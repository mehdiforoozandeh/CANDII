# Visual inspection of synthetic training tracks (t412, builder C12)

These figures compare synthetic tracks of generator version 4 (`/project/compbio-lab/mfa76/t412/synth/v4_small`) and version 5 (`.../synth/v5_small`) with real training tracks, on chr21.
The figure data came from Solar Slurm job 513243 (job 513242 was an earlier run with one role name changed).
Both jobs ran `tools/t412/realism_figs.py` from `/project/compbio-lab/mfa76/t412/code_c12`, with these inputs:
- real table: `data/tables/eic_v1_3_2_c3`
- excluded fold: `tools/t412/pefold_exclude.txt`, 15 experiments
- features: `data/aux/t412_covstudy_features_xpe.h5`
- Average: `data/aux/eic_v1_3_1_c3_xpe_average.h5` (fold-free)
- maximum real tracks: 12 per assay
- seed: 0. This seed gives the same real sample as `realism.py`.

The Solar output is `/project/compbio-lab/mfa76/t412/figs_c12/figs.json`.
`tools/t412/realism_figs_svg.py` renders it with the standard library only.
`bash runall.sh` pulls the JSON and renders both SVGs again.

Assays: H3K4me3 is the sharp mark (29 training cells) and H3K36me3 is the broad mark (20 training cells).
The rule took the most synthetic tracks first and then the most real cells.
All four candidates had 16 synthetic tracks, so the real-cell count decided.

## Tracks (same rows in both figures)

| role | H3K4me3 | H3K36me3 |
|---|---|---|
| A typical | syn_c000 view 0, SE 36 bp, Ren | syn_c001 view 0, SE 76 bp, Bernstein |
| A other setup | syn_c000 view 1 (blind), PE 100 bp, Snyder | syn_c001 view 1 (blind), PE 100 bp, Snyder |
| C typical | syn_c002 view 0, SE 36 bp, Ren | syn_c000 view 0, SE 75 bp, Costello |
| C other setup | syn_c002 view 1, SE 50 bp, Ren | syn_c000 view 1, SE 76 bp, Costello |
| B typical | syn_c001 view 0, SE 36 bp, Ren | syn_c002 view 0, SE 36 bp, Bernstein |
| D lowest depth | syn_c006 view 0, SE 36 bp, Ren | syn_c007 view 1, PE 50 bp, Stamatoyannopoulos |
| real reference | C07, ENCSR000DQM, SE 36 bp | C07, ENCSR000DQK, SE 36 bp |

Each role has one version-4 track and one version-5 track.
The two tracks share the cell, view and setup, but their depths differ.
For example, H3K36me3 "D lowest depth" has 79.0 M reads in version 4 and 6.5 M reads in version 5.
Each figure label gives the exact depth, lab, dedup, MAPQ and snr (signal-to-noise draw) of its track.
Every track has dedup on and MAPQ 30.

## Figure 1: `fig1_tracks.svg`

Each assay block plots these rows from top to bottom:
1. the Average (eta, i.e. Average / chr21 mean)
2. one real training track
3. the 12 synthetic tracks, sorted by role, with version 4 above version 5

The left column is the 200 kb region in 200 bp means.
The right column is the 20 kb zoom in 25 bp bins.
A yellow band in the left column marks the zoom window.
The y axis is log1p CPM, with one scale for all CPM rows of a column.
The eta row has its own scale.

| assay | region | zoom |
|---|---|---|
| H3K4me3 | chr21:29,000,000-29,200,000 | chr21:29,063,300-29,083,300 |
| H3K36me3 | chr21:33,450,000-33,650,000 | chr21:33,542,700-33,562,700 |

The script picked each region from eta.
It ranked every 200 kb window by peak height and by the share of enriched 1 kb blocks (mean eta > 2), and kept the best sum of the two ranks.

## Figure 2: `fig2_realism.svg`

Each assay row has panels for checks 1 to 3 of `realism.py`.
The colors match figure 1. Version 4 is dashed or hollow, and version 5 is solid.
1. Check 1 (two panels): the CDF of CPM in 25 bp bins and in 1 kb bins, on a log x axis. Real tracks are thin gray lines. A strip under each panel plots each synthetic track's median KS distance against the real tracks. The gray band is the real-vs-real KS range from the 10th to the 90th percentile, and the line in it is the median.
2. Check 2: the autocorrelation of log1p CPM at lags of 25 bp, 100 bp, 1 kb, 10 kb and 100 kb. The real 10-90 % band is shaded, and the dotted line is the real median. Three dot panels follow for top1_share, gc_slope and map_slope. Each dot panel plots the real tracks and the real 10-90 % band.
3. Check 3: the Pearson correlation of log1p CPM at 1 kb. Gray points are real-vs-real pairs of different cells. Colored dots are each synthetic track's median Pearson against the real tracks.

## What the figures show

- H3K4me3: 6 of 12 synthetic tracks have a top1_share above the real 90th percentile, i.e. they are too peaky. 8 of 12 have a gc_slope above the real 90th percentile.
- H3K4me3: at 1 kb, 6 of 12 synthetic tracks have 41-63 % empty blocks, against at most 31 % for the real tracks. These are 3 version-4 and 3 version-5 tracks. Three version-4 tracks have a 1 kb KS distance of 0.76-0.81, above the real 90th percentile (0.71). The background between peaks is too low.
- H3K36me3: in figure 1, most version-5 tracks show less domain contrast than the real track and the Average.
- H3K36me3: at the 10 kb lag, 3 of 6 version-5 tracks (A other setup, C typical, C other setup) have an autocorrelation of 0.03-0.19, below the real 10th percentile of 0.20. One version-4 track (C typical, 0.07) is also below it.
- H3K36me3: the version-5 lowest-depth track (6.5 M reads) has 69 % empty 1 kb blocks. Its 1 kb KS distance is 0.64, against a real 90th percentile of 0.43.

## Deviations from the brief

- The brief asked for depth-arm, dedup-off and MAPQ-0 views. `v4_small` and `v5_small` have none of these views: every row is a base view (no `arm_knob`) with dedup on and MAPQ 30 or 10, because the sets were generated without `--arms`. The "D lowest depth" role stands in for the depth arm.
- No library rows give the latent enrichment k or the shape field z. The libraries differ by cell, so each cell has its own k and z, and the labels give the per-view snr instead.
- matplotlib is not available, so the output is SVG rendered by `realism_figs_svg.py` (foreman amendment), not PNG.
