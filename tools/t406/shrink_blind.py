"""t406 E3: one blind score of "fair protocol + shrink" (re-scoring only; no training, no prediction).

The shrink is recipe.py's fair_shrink arm, materialized on the stored fair-protocol raw tracks:
x' = m + rho (x - m), where x is the raw -log10 p track, m is the mean of x over the bins the scorer
sees (common.scorer_bins: blacklist deleted, cut to the MOESM2 truth's length per chromosome; as
recipe.py's mean_x), and rho is the fitted value of the target's mark group (recipe.mark_group) in
cruxvault/results/t406/recipe/fit_rho_fair.tsv (a group absent from it gets rho 1, as
recipe.fair_shrink_rows). The shrink is affine with rho > 0, so gwcorr is unchanged and the mean over
the scored bins stays m; only the height (and so the squared-error measures) moves.

    plan   (laptop)     python -m tools.t406.shrink_blind plan --tracks cruxvault/results/t406/tracks.tsv \
                          --rho cruxvault/results/t406/recipe/fit_rho_fair.tsv --out rho_blind.tsv
    run    (scorer env) python -m tools.t406.shrink_blind run --plan rho_blind.tsv --task-id I \
                          --src <fair entry> --out <new entry> --scorer <code root> [--no-score]
    tables (laptop)     python -m tools.t406.shrink_blind tables --fair <dir> --shrink <dir> --out <dir>
"""
from __future__ import annotations

import argparse
import json
import statistics
import sys
import time
from pathlib import Path

from tools.t406.recipe import mark_group, read_tsv, write_tsv

PLAN_COLS = ("track", "assay", "assay_class", "group", "rho", "rho_n")
MOESM2_CACHE = "/scratch/mforooz/eicx/moesm2/score_cache/pe"     # score_entry.BOARDS["moesm2"]["cache"]
MOESM4_CACHE = "/scratch/mforooz/onion/eic/score_cache/qnorm"     # score_entry.BOARDS["moesm4"]["cache"]
MEASURES = ("gwcorr", "gwspear", "mse", "mse1obs", "mse1imp", "mseprom", "msegene", "mseenh", "msevar",
            "combined_rank")


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


# ---------------------------------------------------------------------------- pure math
def shrink_track(d: dict, m: float, rho: float) -> dict:
    """{chrom: float32} m + rho (x - m), computed in float64; every chromosome of d, every bin."""
    import numpy as np
    return {c: (m + rho * (np.asarray(v, np.float64) - m)).astype(np.float32) for c, v in d.items()}


def scored_mean(raw: dict, truth_len: dict, bl: dict, chroms) -> tuple[float, int]:
    """(mean, n) of raw over the scorer's bins: blacklist deleted, cut to the truth's length per
    chromosome (common.scorer_bins with a truth of those lengths)."""
    import numpy as np
    from tools.t406 import common as C
    truth = {c: np.zeros(truth_len[c], np.float32) for c in chroms}
    x, _ = C.scorer_bins(raw, truth, bl=bl, chroms=chroms)
    return float(x.mean()), int(x.size)


# ---------------------------------------------------------------------------- plan (laptop)
def plan_rows(tracks: list[dict], rho: dict) -> list[dict]:
    out = []
    for r in sorted(tracks, key=lambda r: r["track"]):
        g = mark_group(r["assay_name"], r["assay_class"])
        f = rho.get(g)
        out.append({"track": r["track"], "assay": r["assay_name"], "assay_class": r["assay_class"],
                    "group": g, "rho": float(f["rho"]) if f else 1.0, "rho_n": f["n"] if f else 0})
    return out


def cmd_plan(a):
    tracks = [r for r in read_tsv(a.tracks) if r["board"] == "blind" and r["scored"] == "1"]
    rho = {r["group"]: r for r in read_tsv(a.rho)}
    rows = plan_rows(tracks, rho)
    write_tsv(a.out, PLAN_COLS, rows)
    log(f"wrote {a.out}: {len(rows)} targets")
    return 0


# ---------------------------------------------------------------------------- run (Nibi, scorer env)
def cmd_run(a):
    import numpy as np
    from tools.t406 import common as C
    plan = read_tsv(a.plan)
    p = plan[a.task_id] if a.track is None else next(r for r in plan if r["track"] == a.track)
    t, rho = p["track"], float(p["rho"])
    src = Path(a.src) / "raw" / t / f"{t}.npy"
    out = Path(a.out)
    dst = out / "raw" / t / f"{t}.npy"
    if out.resolve() == Path(a.src).resolve():
        raise SystemExit("refusing to write into the source entry")
    d = np.load(str(src), allow_pickle=True)[()]
    chroms = [c for c in C.CHROMS23 if c in d]
    bl = C.blacklist()
    tl2 = {c: np.load(Path(MOESM2_CACHE) / "truth" / t / f"{c}.npy", mmap_mode="r").shape[0] for c in chroms}
    tl4 = {c: np.load(Path(MOESM4_CACHE) / "truth" / t / f"{c}.npy", mmap_mode="r").shape[0] for c in chroms}
    m, n = scored_mean(d, tl2, bl, chroms)
    s = shrink_track(d, m, rho)
    m2, _ = scored_mean(s, tl2, bl, chroms)
    m4_fair, n4 = scored_mean(d, tl4, bl, chroms)
    m4, _ = scored_mean(s, tl4, bl, chroms)
    from tools.t406.common import _frozen
    LP, _ = _frozen()
    LP.save_track(dst, s)
    meta = json.loads((src.parent / f"{t}.npy.json").read_text())
    meta.update(shrink=dict(source=str(src), group=p["group"], rho=rho, rho_n=int(p["rho_n"]),
                            rho_file="cruxvault/results/t406/recipe/fit_rho_fair.tsv",
                            m=m, n_bins_moesm2=n, mean_after_moesm2=m2, n_bins_moesm4=n4,
                            mean_fair_moesm4=m4_fair, mean_after_moesm4=m4))
    LP.write_json(str(dst) + ".json", meta)
    log(f"{t} ({p['group']}): m {m:.6g} over {n} bins, rho {rho:.4f}; mean after {m2:.6g} (moesm2), "
        f"moesm4 fair {m4_fair:.6g} after {m4:.6g}")
    if a.no_score:
        return 0
    sys.path.insert(0, str(Path(a.scorer) / "tools" / "t399"))
    import score_ext  # noqa: F401  (the same score_entry the fair entry used)
    SE = score_ext.SE
    SE.score(out, "moesm2", t, dst)
    SE.score(out, "moesm4", t, dst)                         # raw, as the fair entry: no QN
    return 0


# ---------------------------------------------------------------------------- tables (laptop)
def board_rows(path) -> dict:
    return {(r["experiment"], r["measure"]): r for r in read_tsv(path) if r["measure"] in MEASURES}


def compare_rows(fair: dict, shrink: dict, board: str) -> list[dict]:
    """Per measure: median value and median rank among entrants of each entry, and the count of
    targets whose rank got better, worse or stayed (combined_rank: lower value is better)."""
    out = []
    for meas in MEASURES:
        keys = sorted(k for k in fair if k[1] == meas and k in shrink)
        if not keys:
            continue
        if meas == "combined_rank":
            rf = [float(fair[k]["value"]) for k in keys]
            rs = [float(shrink[k]["value"]) for k in keys]
        else:
            rf = [int(fair[k]["rank_among_entrants"]) for k in keys]
            rs = [int(shrink[k]["rank_among_entrants"]) for k in keys]
        vf = [float(fair[k]["value"]) for k in keys]
        vs = [float(shrink[k]["value"]) for k in keys]
        out.append({"board": board, "measure": meas, "n": len(keys),
                    "median_value_fair": statistics.median(vf), "median_value_shrink": statistics.median(vs),
                    "median_rank_fair": statistics.median(rf), "median_rank_shrink": statistics.median(rs),
                    "n_rank_better": sum(b < a for a, b in zip(rf, rs)),
                    "n_rank_worse": sum(b > a for a, b in zip(rf, rs)),
                    "n_rank_same": sum(b == a for a, b in zip(rf, rs))})
    return out


def stats_rows(fair_stats: list[dict], shrink_stats: list[dict], fair_nmse, shrink_nmse) -> list[dict]:
    out = []
    for board in ("moesm2", "moesm4"):
        f = {r["scope"]: r for r in fair_stats if r["board"] == board}
        s = {r["scope"]: r for r in shrink_stats if r["board"] == board}
        for scope in ("all_published", "scored_only"):
            out.append({"board": board, "stat": f"position_{scope}", "fair": f[scope]["position"],
                        "shrink": s[scope]["position"], "n_teams": s[scope]["n_teams"]})
        out.append({"board": board, "stat": "median_nmse", "fair": f["median_nmse"]["position"],
                    "shrink": s["median_nmse"]["position"], "n_teams": ""})
        nf = [float(r["nmse"]) for r in fair_nmse if r["board"] == board]
        ns = [float(r["nmse"]) for r in shrink_nmse if r["board"] == board]
        out.append({"board": board, "stat": "n_nmse_above_1", "fair": sum(x > 1 for x in nf),
                    "shrink": sum(x > 1 for x in ns), "n_teams": ""})
    return out


def cmd_tables(a):
    fd, sd, od = Path(a.fair), Path(a.shrink), Path(a.out)
    rows = []
    for board in ("moesm2", "moesm4"):
        rows += compare_rows(board_rows(fd / f"board_{board}.tsv"), board_rows(sd / f"board_{board}.tsv"),
                             board)
    write_tsv(od / "compare_measures.tsv", tuple(rows[0]), rows)
    st = stats_rows(read_tsv(fd / "board_stats.tsv"), read_tsv(sd / "board_stats.tsv"),
                    read_tsv(fd / "nmse.tsv"), read_tsv(sd / "nmse.tsv"))
    write_tsv(od / "compare_board.tsv", ("board", "stat", "fair", "shrink", "n_teams"), st)
    log(f"wrote {od}/compare_measures.tsv ({len(rows)} rows), compare_board.tsv ({len(st)} rows)")
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("plan")
    p.add_argument("--tracks", required=True)
    p.add_argument("--rho", required=True)
    p.add_argument("--out", required=True)
    p = sub.add_parser("run")
    p.add_argument("--plan", required=True)
    p.add_argument("--task-id", type=int, default=0)
    p.add_argument("--track")
    p.add_argument("--src", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--scorer", required=True)
    p.add_argument("--no-score", action="store_true")
    p = sub.add_parser("tables")
    p.add_argument("--fair", required=True)
    p.add_argument("--shrink", required=True)
    p.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    return {"plan": cmd_plan, "run": cmd_run, "tables": cmd_tables}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
