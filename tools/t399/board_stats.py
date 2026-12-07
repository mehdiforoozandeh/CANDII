#!/usr/bin/env python3
"""Board-level numbers of a blind entry folder (t390, blind boards); score_entry.py collect has none.

Per board (moesm2, moesm4), from <out>/scores/<board>_<exp>.tsv and the sha256-pinned published rows:
  position   eic_score.global_ranks over the 25 published entrants plus the entry (team_id -1), the
             organizers' rule, as score_entry.collect_validation does it:
             (a) every published experiment; an experiment the entry lacks counts 0.5 (the worst);
             (b) only the experiments the entry was scored on (published rows filtered to them).
  nmse       mse(all23) / var(truth), truth from the board's binned cache (collect_validation's rule).
  python board_stats.py <code root> <out>  -> <out>/board_stats.tsv, <out>/nmse.tsv
"""
import csv
import sys
from pathlib import Path

import numpy as np

code, out = sys.argv[1], Path(sys.argv[2])
sys.path.insert(0, f"{code}/tools/eic_entry")
import score_entry as SE  # noqa: E402
E = SE.E

stats, nm = [], []
for board in ("moesm2", "moesm4"):
    pub = E.read_published(SE.BOARDS[board]["published"])
    cache = SE.BOARDS[board]["cache"]
    mine, vals = [], []
    for f in sorted((out / "scores").glob(f"{board}_C*M*.tsv")):
        sr = E.read_score_rows(f)
        exp = sr[0]["experiment"]
        a23 = [r for r in sr if r["chrom_set"] == "all23"][0]
        y = np.concatenate(list(E.load_truth(cache, exp).values())).astype(np.float64)
        v = a23["mse"] / float(y.var())
        vals.append(v)
        nm.append([board, exp, repr(v)])
        mine += [dict(r, team_id=-1, cell=exp[:3], assay=exp[3:], bootstrap_id=int(r["chrom_set"][4:]))
                 for r in sr if r["chrom_set"].startswith("boot")]
    done = {r["cell"] + r["assay"] for r in mine}
    allexp = {r["cell"] + r["assay"] for r in pub}
    for scope, rows in (("all_published", pub), ("scored_only", [r for r in pub if r["cell"] + r["assay"] in done])):
        g = E.global_ranks(rows + mine)
        pos = [d for d in g if d["team_id"] == -1][0]
        stats.append([board, scope, pos["position"], len(g), f"{pos['rank_stat']:g}", f"{pos['score_mean']:.6g}",
                      len(done), len(allexp), " ".join(sorted(allexp - done))])
    stats.append([board, "median_nmse", repr(float(np.median(vals))), "", "", "", len(vals), "",
                  f"nmse above 1: {int(np.sum(np.array(vals) > 1))}"])
with open(out / "board_stats.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["board", "scope", "position", "n_teams", "rank_stat", "score_mean", "n_scored",
                "n_published_experiments", "note_or_unscored"])
    w.writerows(stats)
with open(out / "nmse.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["board", "experiment", "nmse"])
    w.writerows(nm)
print((out / "board_stats.tsv").read_text())
