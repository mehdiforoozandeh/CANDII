#!/usr/bin/env python3
"""Second-method checks of the calibration boards (Nibi).

  python calib_verify.py <code root> <out tsv dir> <scoring dir> [<scoring dir> ...]
1. Leaderboard top 8 of each scoring folder and board (eic_score.global_ranks over the published rows
   plus the entry), so the entry's position is seen next to the leaders' score_mean.
2. For C05M17 and C38M22 of score_calib_avgq: the all23 Pearson and MSE recomputed with plain numpy
   from the mapped .npy and the board's truth cache (no ExpScorer), and the marginal check: the mapped
   track's sorted scored bins against the Average's sorted scored bins (max |diff|).
3. Peak counts (callpeaks json) of the raw and mapped tracks, all experiments.
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np

code, outd, dirs = sys.argv[1], Path(sys.argv[2]), [Path(d) for d in sys.argv[3:]]
sys.path.insert(0, f"{code}/tools/eic_entry")
import score_entry as SE  # noqa: E402
E = SE.E
B = Path("/scratch/mforooz/eicx_blind")
lead = []
for d in dirs:
    for board in ("moesm2", "moesm4"):
        pub = E.read_published(SE.BOARDS[board]["published"])
        mine = []
        for f in sorted((d / "scores").glob(f"{board}_C*M*.tsv")):
            sr = E.read_score_rows(f)
            exp = sr[0]["experiment"]
            mine += [dict(r, team_id=-1, cell=exp[:3], assay=exp[3:], bootstrap_id=int(r["chrom_set"][4:]))
                     for r in sr if r["chrom_set"].startswith("boot")]
        g = E.global_ranks(pub + mine)
        for x in g[:8] + [x for x in g[8:] if x["team_id"] == -1]:
            lead.append([d.name, board, x["position"], x["team"] if x["team_id"] != -1 else "miniCANDI",
                         x["rank_stat"], f"{x['score_mean']:.6f}"])
with open(outd / "verify_leaderboard.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["scoring", "board", "position", "team", "rank_stat", "score_mean"])
    w.writerows(lead)

bl = E.load_blacklist_bins(E.asset_dir())
chk = []
for exp in ("C05M17", "C38M22"):
    p = E.load_prediction(B / "score_calib_avgq" / "raw" / exp / f"{exp}.npy", E.CHROMS, bl)
    t = E.load_truth(SE.BOARDS["moesm2"]["cache"], exp)
    P, T = E.align(p, t, E.CHROMS)
    x = np.concatenate([P[c] for c in E.CHROMS]).astype(np.float64)
    y = np.concatenate([T[c] for c in E.CHROMS]).astype(np.float64)
    a = E.load_prediction(f"/project/def-maxwl/mforooz/EIC_REPRO/inputs/average_test/{exp}.bigwig", E.CHROMS, bl)
    av = np.concatenate([a[c][: len(p[c])] for c in E.CHROMS]).astype(np.float64)
    allx = np.concatenate([p[c] for c in E.CHROMS]).astype(np.float64)
    chk.append([exp, f"{np.corrcoef(x, y)[0, 1]:.10f}", f"{np.mean((x - y) ** 2):.10g}",
                f"{np.max(np.abs(np.sort(allx) - np.sort(av))):.6g}"])
with open(outd / "verify_numpy.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["experiment", "gwcorr_numpy", "mse_numpy", "max_abs_sorted_mapped_minus_sorted_average"])
    w.writerows(chk)

pk = []
for d in [B / "score_raw", B / "score_atac"] + dirs:
    for j in sorted((d / "peaks").glob("*.bed.json")):
        r = json.loads(j.read_text())
        pk.append([d.name, j.name[:6], r["n_peaks"], r["bases"]])
with open(outd / "verify_peaks.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["scoring", "experiment", "n_peaks", "peak_bases"])
    w.writerows(pk)
print(open(outd / "verify_numpy.tsv").read())
