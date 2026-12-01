#!/usr/bin/env python3
"""Place several validation-board entries together among MOESM6's 10 round-1 entries (t390).

`score_entry.py collect --board validation` places one entry alone (field of 11). This adds every
named entry at once (field of 10 + k), with the same measures (VAL_MEASURES), the same per-bootstrap
combined rank and the same leaderboard rule (eic_score.global_ranks). Run where the score folders are:

  python place_joint.py --out <dir> <name>=<board folder> [<name>=<board folder> ...]

Each <board folder> holds scores/validation_C##M##.tsv (score_entry.py run or score-bw).
Writes <dir>/joint_leaderboard.tsv (every team: position, rank_stat, score_mean) and
<dir>/joint_combined.tsv (per experiment and named entry: mean combined rank over bootstraps 0-9).
"""
import argparse
import csv
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import score_entry as S  # noqa: E402
from score_entry import E  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("entries", nargs="+", help="name=board folder")
    a = ap.parse_args()
    pub = S.read_moesm6()
    mine = {}
    for spec in a.entries:
        name, folder = spec.split("=", 1)
        for f in sorted((Path(folder) / "scores").glob("validation_C*M*.tsv")):
            sr = E.read_score_rows(f)
            exp = sr[0]["experiment"]
            mine.setdefault(name, {})[exp] = {int(r["chrom_set"][4:]): r for r in sr
                                              if r["chrom_set"].startswith("boot")}
    names = list(mine)
    allrows = [r for e in pub.values() for t in e.values() for r in t.values()]
    for n in names:
        allrows += [dict(mine[n][e][b], team_id=n, cell=e[:3], assay=e[3:], bootstrap_id=b)
                    for e in mine[n] for b in range(10)]
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    with open(out / "joint_leaderboard.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["position", "team", "rank_stat", "score_mean", "n_field"])
        for d in E.global_ranks(allrows, S.VAL_MEASURES):
            w.writerow([d["position"], d["team_id"], f"{d['rank_stat']:g}", f"{d['score_mean']:.6g}",
                        10 + len(names)])
    with open(out / "joint_combined.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["experiment", "entry", "combined_rank_mean", "n_field"])
        for e in sorted(pub):
            have = [n for n in names if e in mine[n]]
            cr = {n: [] for n in have}
            for b in range(10):
                rows = [t[b] for t in pub[e].values()] + [mine[n][e][b] for n in have]
                rk = E.combined_ranks(rows, S.VAL_MEASURES)[len(pub[e]):]
                for n, r in zip(have, rk):
                    cr[n].append(float(r))
            for n in have:
                w.writerow([e, n, f"{np.mean(cr[n]):.4g}", len(pub[e]) + len(have)])
    S.log(f"wrote {out}/joint_leaderboard.tsv, joint_combined.tsv ({', '.join(names)})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
