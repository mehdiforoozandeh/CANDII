"""t406 E5: one blind score of the "truth-matched render" of the fair blind predictions (re-scoring only;
no training, no prediction; PI choice 2026-12-10, DECISIONS.md "one blind score of the truth-matched
render").

The fair entry's own predicted counts (FP_blind pred/counts, class-typical C', 50 M) and predicted
control (pred/control) are converted again with the frozen MACS2-style conversion (pconv.signal, the
call that reproduces score_ext.convert_ext), at the processing round F1 inferred for the blind truth
(cruxvault/results/t406/blindtruth/REPORT.md), with class-level settings only:

  ChIP-seq   T = 60 M tags; d = TM_D[class] (narrow histone 210 bp, broad 180 bp: the class medians
             of truth_depth.tsv d_step_truth, 211.5 and 180.5, rounded; = pconv.TM_D). The
             treatment pileup is the 50 M prediction x (60 / 50) x (d / fair extsize), as pconv's
             tm_D60M_dtm_rescaled (an extended pileup is proportional to depth and extension).
             Control: the mixed control 0.5 x predicted control (x 150 / fair control_extsize) +
             0.5 x the class-average EIC training control (all 54 training controls, no cell left
             out), at extension 150 in 50 M units (pconv mixC), x 60 / 50; control depth 60 M
             (ratio 1), control_extsize 150.
  DNase-seq, ATAC-seq   T = 100 M tags, 73 bp window: pileup x (100 / 50) x (73 / 150), lambda_bg
             = 73 x T / gsize, llocal on the treatment (pconv tm_D100M_w73); no control.

No shrink, no other change. Nothing of a target's own metadata is read: spec() takes the assay class
and the fair covariates row (class-level extsize and control_extsize) only.

    avg-sum (Fir, scorer env)  python -m tools.t406.truthmatched avg-sum --src <F3 avg_control.h5> --out avg_sum.h5
    run     (Nibi, scorer env) python -m tools.t406.truthmatched run --cov <fair covariates.tsv> --pred <FP pred>
                                 --avg avg_sum.h5 --src <fair entry> --out <new entry> --scorer <code root>
                                 --task-id I [--check-only] [--no-score]
    tables  (laptop)           python -m tools.t406.truthmatched tables --fair D --shrink D --tm D --out D
"""
from __future__ import annotations

import argparse
import json
import statistics
import sys
import time
from pathlib import Path

from tools.t406.pconv import AVG_EXT, FAIR_DEPTH, TM_ACCESS, TM_D, TM_DEPTH

CHIP_CLASSES = ("narrow_histone", "broad_histone")
ACCESS_CLASSES = ("accessibility_dnase", "accessibility_atac")
#: fields of a fair covariates row that spec() may read (class-level by construction of the fair cov)
SPEC_FIELDS = ("assay_class", "route", "extsize", "control_extsize")
MEASURES = ("gwcorr", "gwspear", "mse", "mse1obs", "mse1imp", "mseprom", "msegene", "mseenh", "msevar",
            "combined_rank")
EPS = 1e-6


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


# ---------------------------------------------------------------------------- pure rules
def spec(fair_row: dict) -> dict:
    """The truth-matched conversion of one target from its fair covariates row (class-level fields
    only: SPEC_FIELDS). Keys: kT (treatment scale), control (`mix` or None), kC, cov (depth_reads,
    extsize, control_depth_reads, control_extsize)."""
    row = {k: fair_row[k] for k in SPEC_FIELDS if k in fair_row}
    cls = row["assay_class"]
    fx = float(row["extsize"])
    D0 = float(FAIR_DEPTH)
    if cls in CHIP_CLASSES:
        d = float(TM_D[cls])
        k = TM_DEPTH / D0
        return {"kT": k * d / fx, "control": "mix", "kC": k,
                "cov": {"depth_reads": float(TM_DEPTH), "extsize": d,
                        "control_depth_reads": float(TM_DEPTH), "control_extsize": AVG_EXT}}
    if cls in ACCESS_CLASSES:
        D, w = TM_ACCESS
        return {"kT": D / D0 * w / fx, "control": None, "kC": 1.0,
                "cov": {"depth_reads": float(D), "extsize": float(w),
                        "control_depth_reads": None, "control_extsize": None}}
    raise ValueError(f"no truth-matched setting for class {cls!r}")


def fair_spec(fair_row: dict) -> dict:
    """The fair conversion itself (the stored entry), for the reproduction check."""
    chip = fair_row["assay_class"] in CHIP_CLASSES
    return {"kT": 1.0, "control": "pred" if chip else None, "kC": 1.0,
            "cov": {"depth_reads": float(fair_row["depth_reads"]), "extsize": float(fair_row["extsize"]),
                    "control_depth_reads": float(fair_row["control_depth_reads"]) if chip else None,
                    "control_extsize": float(fair_row["control_extsize"]) if chip else None}}


def mixed_control(pred_ctl, avg_ctl, fair_control_extsize: float):
    """pconv mixC: 0.5 x (predicted control x AVG_EXT / fair control_extsize) + 0.5 x class-average
    control; both in 50 M units at extension AVG_EXT."""
    import numpy as np
    p = np.asarray(pred_ctl, np.float64) * (AVG_EXT / float(fair_control_extsize))
    return 0.5 * (p + np.asarray(avg_ctl, np.float64))


def avg_all(f, chrom):
    """The class-average training control over all controls (no cell left out): sum / n."""
    import numpy as np
    return f["sum"][chrom][:].astype(np.float64) / int(f.attrs["n"])


def lambda_source(route: str) -> str:
    """The `lambda_source` field score_entry's collect reads from every raw .npy.json."""
    return "mixed_control" if route == "chip" else "local_background"


def annotate(entry) -> int:
    """Add `lambda_source` to raw/*/*.npy.json of an entry rendered before the field was written
    (collect 30059311 failed on its absence). Metadata only; the tracks are not touched."""
    n = 0
    for p in sorted(Path(entry).glob("raw/*/*.npy.json")):
        d = json.loads(p.read_text())
        if "lambda_source" not in d:
            d["lambda_source"] = lambda_source(d["route"])
            p.write_text(json.dumps(d))
            n += 1
    return n


def convert(sfc, route_class, mu, ctl, sp, route):
    """One conversion: pconv.signal of (mu x kT + eps, ctl x kC) under the spec's covariates."""
    from tools.t406.pconv import signal
    T = mu * sp["kT"] + EPS
    c = None if ctl is None else ctl * sp["kC"]
    return signal(sfc, route_class, T, c, sp["cov"], route)


# ---------------------------------------------------------------------------- avg-sum (Fir)
def cmd_avg_sum(a):
    import h5py
    from tools.t406.common import CHROMS23
    out = Path(a.out)
    tmp = out.with_name(out.name + ".part")
    with h5py.File(a.src, "r") as f, h5py.File(tmp, "w") as g:
        for k in ("n", "ext", "depth"):
            g.attrs[k] = f.attrs[k]
        n = int(f.attrs["n"])
        for c in CHROMS23:
            g.create_dataset(f"sum/{c}", data=f["sum"][c][:])
    tmp.replace(out)
    log(f"wrote {out}: sum of {n} training controls, 23 chromosomes")
    return 0


# ---------------------------------------------------------------------------- run (Nibi)
def read_cov(path) -> list[dict]:
    from tools.t406.recipe import read_tsv
    return sorted(read_tsv(path), key=lambda r: r["track"])


def cmd_run(a):
    import h5py
    import numpy as np
    from tools.t406 import common as C
    from tools.t406.pconv import frozen, on_grid
    SE, sfc = frozen()
    rows = read_cov(a.cov)
    row = rows[a.task_id] if a.track is None else next(r for r in rows if r["track"] == a.track)
    t, route, cls = row["track"], row["route"], row["assay_class"]
    out = Path(a.out)
    if out.resolve() == Path(a.src).resolve():
        raise SystemExit("refusing to write into the source entry")
    fair_raw = C.load_signal(Path(a.src) / "raw" / t / f"{t}.npy", C.CHROMS23)
    chroms = list(C.CHROMS23)
    sp, fsp = spec(row), fair_spec(row)
    chip = route == "chip"
    fa = h5py.File(a.avg, "r") if (chip and not a.check_only) else None
    h5 = Path(a.pred) / "counts" / f"{t}.h5"
    res, fair_maxabs, stats = {}, None, {"mean_mix_over_pred": []}
    for c in chroms:
        mu = C.load_counts(str(h5), chroms=[c])[c]
        pc = C.load_counts(row["control"], chroms=[c])[c] if chip else None
        if a.check_only:                 # second method: the fair conversion must give the stored track
            fsig = on_grid(convert(sfc, SE.ROUTE_CLASS, mu, pc, fsp, route), fair_raw[c].shape[0])
            v = float(np.max(np.abs(fsig.astype(np.float64) - fair_raw[c].astype(np.float64))))
            fair_maxabs = max(fair_maxabs or 0.0, v)
            log(f"{t} {c}: fair re-conversion max abs {v:.3g}")
            continue
        ctl = None
        if chip:
            ctl = mixed_control(pc, avg_all(fa, c), float(row["control_extsize"]))
            stats["mean_mix_over_pred"].append(float(ctl.mean() / (pc.mean() * AVG_EXT
                                                                   / float(row["control_extsize"]))))
        res[c] = on_grid(convert(sfc, SE.ROUTE_CLASS, mu, ctl, sp, route), fair_raw[c].shape[0])
        log(f"{t} {c}: rendered")
    if a.check_only:
        log(f"{t} ({cls}): re-converted fair vs stored fair raw, max abs {fair_maxabs:.6g}")
        chk = out / "checks" / f"{t}.json"
        chk.parent.mkdir(parents=True, exist_ok=True)
        chk.write_text(json.dumps({"track": t, "assay_class": cls,
                                   "fair_reconvert_maxabs": fair_maxabs}) + "\n")
        return 0
    dst = out / "raw" / t / f"{t}.npy"
    from tools.t406.common import _frozen
    LP, _ = _frozen()
    LP.save_track(dst, res)
    LP.write_json(str(dst) + ".json", {
        "track": t, "assay_class": cls, "route": route, "source_counts": str(h5),
        "source_control": row["control"] if chip else "none", "avg_control": a.avg if chip else "",
        "avg_n": int(fa.attrs["n"]) if chip else 0, "lambda_source": lambda_source(route), "spec": sp, "fair_spec": fsp, "eps": EPS,
        "median_mean_mix_over_pred": statistics.median(stats["mean_mix_over_pred"]) if chip else None,
        "protocol": "t406 E5 truth-matched render (class-level), tools/t406/truthmatched.py"})
    log(f"{t}: wrote {dst}; spec {sp}")
    if a.no_score:
        return 0
    sys.path.insert(0, str(Path(a.scorer) / "tools" / "t399"))
    import score_ext  # noqa: F401  (the same score_entry the fair entry used)
    SX = score_ext.SE
    SX.score(out, "moesm2", t, dst)
    SX.score(out, "moesm4", t, dst)                         # raw, as the fair entry: no QN
    return 0


# ---------------------------------------------------------------------------- tables (laptop)
def board_rows(path) -> dict:
    from tools.t406.recipe import read_tsv
    return {(r["experiment"], r["measure"]): r for r in read_tsv(path) if r["measure"] in MEASURES}


def compare_rows(entries: dict, board: str) -> list[dict]:
    """Per measure: n, median value and median rank among entrants of each entry (combined_rank:
    its value), and per non-fair entry the count of targets whose rank got better / worse than fair."""
    out = []
    names = list(entries)
    for meas in MEASURES:
        keys = sorted(set.intersection(*[{k for k in e if k[1] == meas} for e in entries.values()]))
        if not keys:
            continue
        row = {"board": board, "measure": meas, "n": len(keys)}
        ranks = {}
        for nm, e in entries.items():
            v = [float(e[k]["value"]) for k in keys]
            r = v if meas == "combined_rank" else [int(e[k]["rank_among_entrants"]) for k in keys]
            ranks[nm] = r
            row[f"median_value_{nm}"] = statistics.median(v)
            row[f"median_rank_{nm}"] = statistics.median(r)
        for nm in names[1:]:
            row[f"n_rank_better_{nm}"] = sum(b < x for x, b in zip(ranks[names[0]], ranks[nm]))
            row[f"n_rank_worse_{nm}"] = sum(b > x for x, b in zip(ranks[names[0]], ranks[nm]))
        out.append(row)
    return out


def stats_rows(stats: dict, nmse: dict) -> list[dict]:
    out = []
    names = list(stats)
    for board in ("moesm2", "moesm4"):
        by = {nm: {r["scope"]: r for r in s if r["board"] == board} for nm, s in stats.items()}
        for scope in ("all_published", "scored_only"):
            out.append({"board": board, "stat": f"position_{scope}",
                        **{nm: by[nm][scope]["position"] for nm in names},
                        "n_teams": by[names[-1]][scope]["n_teams"]})
        out.append({"board": board, "stat": "median_nmse", **{nm: by[nm]["median_nmse"]["position"]
                                                             for nm in names}, "n_teams": ""})
        out.append({"board": board, "stat": "n_nmse_above_1",
                    **{nm: sum(float(r["nmse"]) > 1 for r in nmse[nm] if r["board"] == board)
                       for nm in names}, "n_teams": ""})
    return out


def verdict(cb: list[dict]) -> str:
    """Pre-registered rule (BLIND.md): helps iff the all_published position improves on at least one
    board and gets worse on none (lower position is better)."""
    pos = {r["board"]: (int(r["fair"]), int(r["tm"])) for r in cb if r["stat"] == "position_all_published"}
    better = sum(t < f for f, t in pos.values())
    worse = sum(t > f for f, t in pos.values())
    return "helps" if better >= 1 and worse == 0 else "does not help"


def cmd_tables(a):
    from tools.t406.recipe import read_tsv, write_tsv
    dirs = {"fair": Path(a.fair), "shrink": Path(a.shrink), "tm": Path(a.tm)}
    rows = []
    for board in ("moesm2", "moesm4"):
        rows += compare_rows({nm: board_rows(d / f"board_{board}.tsv") for nm, d in dirs.items()}, board)
    od = Path(a.out)
    write_tsv(od / "compare_measures.tsv", tuple(rows[0]), rows)
    st = stats_rows({nm: read_tsv(d / "board_stats.tsv") for nm, d in dirs.items()},
                    {nm: read_tsv(d / "nmse.tsv") for nm, d in dirs.items()})
    write_tsv(od / "compare_board.tsv", ("board", "stat", "fair", "shrink", "tm", "n_teams"), st)
    v = verdict(st)
    (od / "verdict.txt").write_text(v + "\n")
    log(f"wrote compare_measures.tsv ({len(rows)}), compare_board.tsv ({len(st)}); verdict: {v}")
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("avg-sum")
    p.add_argument("--src", required=True)
    p.add_argument("--out", required=True)
    p = sub.add_parser("run")
    for k in ("cov", "pred", "src", "out"):
        p.add_argument(f"--{k}", required=True)
    p.add_argument("--avg", default="")
    p.add_argument("--scorer", default="")
    p.add_argument("--task-id", type=int, default=0)
    p.add_argument("--track")
    p.add_argument("--check-only", action="store_true")
    p.add_argument("--no-score", action="store_true")
    p = sub.add_parser("annotate")
    p.add_argument("--entry", required=True)
    p = sub.add_parser("tables")
    for k in ("fair", "shrink", "tm", "out"):
        p.add_argument(f"--{k}", required=True)
    a = ap.parse_args(argv)
    if a.cmd == "annotate":
        log(f"annotated {annotate(a.entry)} raw .npy.json files with lambda_source")
        return 0
    return {"avg-sum": cmd_avg_sum, "run": cmd_run, "tables": cmd_tables}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
