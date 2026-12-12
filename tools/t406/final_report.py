"""t406 E6: tables of the final EIC entry against the current entry (laptop, after the pull).

The current entry is the truth-matched render of the train-only seed-0 model (cruxvault/results/t406/
truthmatched). The final entry is the same render of the 3-seed average of the train+val model. The
measures and board statistics are those of tools/t406/truthmatched.py (compare_rows, stats_rows), with
the entries named `current` and `final`. The seed spread is read from the per-target spread jsons of
tools/t406/final_avg.py spread (prediction against prediction; no truth).

    python -m tools.t406.final_report tables --current D0 --final D1 --spread <dir of spread jsons> --out D1
    -> compare_measures.tsv, compare_board.tsv, spread.tsv, spread_summary.tsv
"""
from __future__ import annotations

import argparse
import json
import statistics
import sys
from pathlib import Path

from tools.t406.recipe import read_tsv, write_tsv
from tools.t406.truthmatched import board_rows, compare_rows, stats_rows


def spread_rows(spread_dir: Path) -> list[dict]:
    rows = []
    for p in sorted(Path(spread_dir).glob("*.json")):
        d = json.loads(p.read_text())
        r = {"track": d["track"]}
        r.update({f"r_log1p_{k}": v for k, v in sorted(d["pairs"].items())})
        r["min_pair_r"] = min(d["pairs"].values())
        r["mean_mu_cv"] = d["mean_mu_cv"]
        rows.append(r)
    return rows


def cmd_tables(a):
    dirs = {"current": Path(a.current), "final": Path(a.final)}
    rows = []
    for board in ("moesm2", "moesm4"):
        rows += compare_rows({nm: board_rows(d / f"board_{board}.tsv") for nm, d in dirs.items()}, board)
    od = Path(a.out)
    write_tsv(od / "compare_measures.tsv", tuple(rows[0]), rows)
    st = stats_rows({nm: read_tsv(d / "board_stats.tsv") for nm, d in dirs.items()},
                    {nm: read_tsv(d / "nmse.tsv") for nm, d in dirs.items()})
    write_tsv(od / "compare_board.tsv", ("board", "stat", "current", "final", "n_teams"), st)
    sp = spread_rows(Path(a.spread))
    if sp:
        write_tsv(od / "spread.tsv", tuple(sp[0]), sp)
        mins = [r["min_pair_r"] for r in sp]
        cvs = [r["mean_mu_cv"] for r in sp if r["mean_mu_cv"] is not None]
        write_tsv(od / "spread_summary.tsv", ("stat", "n", "median", "min", "max"), [
            {"stat": "min_pair_r_log1p_mu", "n": len(mins), "median": statistics.median(mins),
             "min": min(mins), "max": max(mins)},
            {"stat": "seed_cv_of_mean_mu", "n": len(cvs), "median": statistics.median(cvs),
             "min": min(cvs), "max": max(cvs)}])
    print(f"wrote compare_measures.tsv ({len(rows)}), compare_board.tsv ({len(st)}), spread.tsv ({len(sp)})")
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("tables")
    for k in ("current", "final", "spread", "out"):
        p.add_argument(f"--{k}", required=True)
    a = ap.parse_args(argv)
    return cmd_tables(a)


if __name__ == "__main__":
    sys.exit(main())
