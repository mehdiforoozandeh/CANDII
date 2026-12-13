"""t434 C6 proxy: Max's recipe on one existing Max-head seed, validation targets, pilot chromosomes.

Model: the train-only Max-head run O/runs_t408/rcp_combo_w2x_unet_ext_mm/seed0 (tables eic_v1_3).
Targets: the `leave_one_assay_out` validation targets of O/eval/eic_v1_3/evalset.json (43 of the 45
EIC validation experiments; C34M02 and C50M02 have no target row in eic_v1_3). Chromosomes: chr1,
chr8, chr21 (whole chromosomes, never a prefix).

Per target, one Fir job (`slurm/t434/proxy_job.sh`):
  predict  (kit venv) the count pass and, for ChIP-seq, the control pass, both at the request C' of
           plan interface I2: the class-typical training C' of tools/t406/fair_protocol.py with the
           target's own log2_depth, run_type_pe, read_length and dedup_on. -> O/counts/<track>.h5
           (mu, n), O/control/<track>.h5 (mu), O/done/<track>.json
  score    (scorer env) core v = mu / mean(mu) over the pilot bins; for each ceiling c of
           tools/t406/recipe.CEILS the track min(mu, c mean(mu)) is rendered at the target's own
           recorded processing (own depth_reads; ChIP-seq: own ext.tsv extsize; DNase-seq and
           ATAC-seq: d = 150) with the frozen plug-in conversion (tools/t406/pconv.signal). ChIP-seq
           uses the mixed control: 0.5 x predicted control (rescaled to 50 M reads and extension 150)
           + 0.5 x class-average training control with the target's own cell left out
           (tools/t406/pconv.avg_control). The p-value Average (t406 PF1b pool, no validation
           track is a member) is scored on the same bins. One row per rendering holds the sums of
           x, y, x^2, y^2, xy over the scorer bins and over the truth's top 1 % bins, so any affine
           map of x (the shrink) is measured exactly afterwards. -> grid/<track>.tsv
  collect  (laptop) ceilings (Max's rule, tools/t406/recipe.fit_ceilings) and rho (mean max(r, 0)
           per mark group, recipe.fit_rho) are fitted leaving the target's cell type out; three
           entries per target: requested, requested + ceiling, requested + ceiling + rho shrink;
           per entry floored_mean_raw_r2, gwcorr, mse1obs, s, against the Average.
           -> proxy_per_target.tsv, proxy_summary.tsv, PROXY.md

    python -m tools.t434.proxy targets --tables T --evalset E --out targets.tsv           (stdlib)
    python -m tools.t434.proxy predict --kit K --run R --tables T --evalset E --task-id i --out O
    python -m tools.t434.proxy score --task-id i --pred O --tables T --evalset E --truth-cache C
           --pavg-root P --avg-ctl A --out grid/
    python -m tools.t434.proxy collect --grid G --out D [--probe-cpu-h X --probe-line "..."]
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import sys
import time
from pathlib import Path

CHROMS = ("chr1", "chr8", "chr21")
REQ_COLUMNS = ("log2_depth", "run_type_pe", "read_length", "dedup_on")      # plan I2: own values
FAIR_DEPTH = 50_000_000            # pconv.FAIR_DEPTH: the depth of the class-average control
AVG_EXT = 150.0                    # pconv.AVG_EXT: the extension of the class-average control
ACCESS_D = 150.0                   # fair_protocol.ACCESS_D: DNase-seq and ATAC-seq d
EPS = 1e-6                         # the frozen conversion's plug-in eps
REGIME = "leave_one_assay_out"
SUM_KEYS = ("n", "sx", "sy", "sxx", "syy", "sxy", "nt", "sx_t", "sy_t", "sxx_t", "syy_t", "sxy_t")
GRID_COLS = ("track", "cell", "assay", "assay_class", "rendering", "ceiling", *SUM_KEYS, "r", "s",
             "r2_raw", "mse1obs", "mean_x", "mean_y", "core_mean", "bins_capped_per_million",
             "chroms", "seconds")
TARGET_COLS = ("track", "measurement_id", "cell", "assay", "assay_class", "route", "depth_reads",
               "read_length", "run_type", "dedup", "extsize", "class_control_extsize")
ENTRIES = ("requested", "ceiling", "ceiling_rho")
ENTRY_TEXT = {"requested": "requested render", "ceiling": "requested + ceiling",
              "ceiling_rho": "requested + ceiling + rho", "average": "Average"}
PT_COLS = ("track", "cell", "assay", "assay_class", "group", "entry", "ceiling", "rho", "r2_raw",
           "gwcorr", "mse1obs", "s", "n")
SUMMARY_COLS = ("entry", "n_targets", "floored_mean_raw_r2", "fmr2_delta_vs_average",
                "fmr2_delta_lo", "fmr2_delta_hi", "gwcorr_median", "gwcorr_median_delta_vs_average",
                "gwcorr_delta_lo", "gwcorr_delta_hi", "mse1obs_median", "s_median", "raw_r2_mean")
N_BOOT = 10_000


def log(msg):
    print(f"[proxy {time.strftime('%H:%M:%S')}] {msg}", file=sys.stderr, flush=True)


def _g(v) -> str:
    if v is None:
        return ""
    if isinstance(v, float):
        if math.isnan(v):
            return "NA"
        return "inf" if math.isinf(v) else repr(v)
    return str(v)


def _f(v) -> float:
    return float("nan") if v in (None, "", "NA") else float(v)


def read_tsv(path) -> list[dict]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path, cols, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + f".tmp{os.getpid()}")
    with open(tmp, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: _g(r.get(k)) for k in cols})
    os.replace(tmp, path)


# ---------------------------------------------------------------------------- targets (stdlib)
def track_of(row) -> str:
    return (row.get("eic_track") or "").strip() or row["measurement_id"]


def target_rows(rows: list[dict], ext: dict, evalset: dict) -> list[dict]:
    """The split-val leave-one-assay-out targets, sorted by track (the predictor's job order), with
    the own recorded processing the render uses."""
    from tools.t406 import fair_protocol as FP
    by = {r["measurement_id"]: r for r in rows}
    setups = {}
    out = []
    for t in FP.split_targets(evalset, by, "val"):
        cls = t["assay_class"]
        if cls not in setups:
            setups[cls] = FP.scoring_setup(rows, ext, cls)
        s = setups[cls]
        chip = s["route"] == "chip"
        mid = t["measurement_id"]
        if chip and mid not in ext:
            raise ValueError(f"{mid}: no ext.tsv extsize")
        out.append({"track": track_of(t), "measurement_id": mid, "cell": t["cell"],
                    "assay": t["assay"], "assay_class": cls, "route": s["route"],
                    "depth_reads": float(t["depth_reads"]), "read_length": float(t["read_length"]),
                    "run_type": t.get("run_type", ""), "dedup": t.get("dedup", ""),
                    "extsize": float(ext[mid]["extsize"]) if chip else ACCESS_D,
                    "class_control_extsize": float(s["control_extsize"]) if chip else ""})
    return out


def load_targets(tables, evalset) -> list[dict]:
    from tools.t406 import fair_protocol as FP
    rows = FP.read_tsv(Path(tables) / "measurements.tsv")
    ext = {r["measurement_id"]: r for r in FP.read_tsv(Path(tables) / "ext.tsv")}
    return target_rows(rows, ext, json.loads(Path(evalset).read_text()))


def cmd_targets(a):
    t = load_targets(a.tables, a.evalset)
    write_tsv(a.out, TARGET_COLS, t)
    log(f"wrote {a.out}: {len(t)} targets")
    return 0


# ---------------------------------------------------------------------------- pure pieces
def request_meta(typical, own, columns) -> list[float]:
    """Plan I2: the class-typical C' with the target's own values in REQ_COLUMNS."""
    out = [float(v) for v in typical]
    for c in REQ_COLUMNS:
        i = list(columns).index(c)
        out[i] = float(own[i])
    return out


def mixed_control(pred_ctl, avg_ctl, pred_depth, pred_ext):
    """0.5 x predicted control at (50 M, AVG_EXT) + 0.5 x class-average control (already there).
    The predicted control was asked at the target's own depth, so it is rescaled by 50 M / depth."""
    import numpy as np
    p = np.asarray(pred_ctl, np.float64) * (FAIR_DEPTH / float(pred_depth)) * (AVG_EXT / float(pred_ext))
    a = np.asarray(avg_ctl, np.float64)
    L = min(p.size, a.size)
    return 0.5 * (p[:L] + a[:L])


def top1_threshold(y) -> float:
    """The frozen scorer's top 1 % rule (pefold_score._top1_threshold) on the truth y."""
    import numpy as np
    s = np.sort(np.asarray(y, np.float64))
    n1 = int(s.shape[0] * 0.01)
    return float(s[s.shape[0] - n1] if n1 else s[0])


def new_sums() -> dict:
    return {k: 0 if k in ("n", "nt") else 0.0 for k in SUM_KEYS}


def add_sums(acc: dict, x, y, top):
    import numpy as np
    x = np.asarray(x, np.float64)
    y = np.asarray(y, np.float64)
    acc["n"] += int(x.size)
    acc["sx"] += float(x.sum())
    acc["sy"] += float(y.sum())
    acc["sxx"] += float(np.dot(x, x))
    acc["syy"] += float(np.dot(y, y))
    acc["sxy"] += float(np.dot(x, y))
    xt, yt = x[top], y[top]
    acc["nt"] += int(xt.size)
    acc["sx_t"] += float(xt.sum())
    acc["sy_t"] += float(yt.sum())
    acc["sxx_t"] += float(np.dot(xt, xt))
    acc["syy_t"] += float(np.dot(yt, yt))
    acc["sxy_t"] += float(np.dot(xt, yt))


def measures(acc: dict, slope: float = 1.0, center: float | None = None) -> dict:
    """Measures of x' = m + slope (x - m) against y from the sums (m = mean of x unless given):
    r (gwcorr), s = sd(x') / sd(y), mse, raw R^2 = 1 - mse / var(y), mse1obs on the truth top set,
    mean_x, mean_y."""
    n, nt = float(acc["n"]), float(acc["nt"])
    sx, sy, sxx, syy, sxy = (float(acc[k]) for k in ("sx", "sy", "sxx", "syy", "sxy"))
    m = sx / n if center is None else float(center)
    b = float(slope)
    a = m * (1.0 - b)
    Sx = n * a + b * sx
    Sxx = n * a * a + 2 * a * b * sx + b * b * sxx
    Sxy = a * sy + b * sxy
    mx, my = Sx / n, sy / n
    vx, vy = max(Sxx / n - mx * mx, 0.0), syy / n - my * my
    cxy = Sxy / n - mx * my
    mse = (syy - 2 * Sxy + Sxx) / n
    out = {"n": int(n), "mean_x": mx, "mean_y": my,
           "r": cxy / math.sqrt(vx * vy) if vx > 0 and vy > 0 else float("nan"),
           "s": math.sqrt(vx / vy) if vy > 0 else float("nan"), "mse": mse,
           "r2_raw": 1.0 - mse / vy if vy > 0 else float("nan")}
    if nt > 0:
        sx_t, sy_t, sxx_t, syy_t, sxy_t = (float(acc[k]) for k in ("sx_t", "sy_t", "sxx_t",
                                                                    "syy_t", "sxy_t"))
        Sxx_t = nt * a * a + 2 * a * b * sx_t + b * b * sxx_t
        Sxy_t = a * sy_t + b * sxy_t
        out["mse1obs"] = (syy_t - 2 * Sxy_t + Sxx_t) / nt
    else:
        out["mse1obs"] = float("nan")
    return out


def sums_of(row: dict) -> dict:
    return {k: (int(float(row[k])) if k in ("n", "nt") else float(row[k])) for k in SUM_KEYS}


# ---------------------------------------------------------------------------- fits and entries
def loco_fits(grid: list[dict], cell: str) -> tuple[dict, dict]:
    """(ceilings, rho) of tools/t406/recipe fitted on the requested-rendering rows of every other
    cell type."""
    from tools.t406 import recipe as RC
    rows = [r for r in grid if r["rendering"] == "requested" and r["cell"] != cell]
    return RC.fit_ceilings(rows), RC.fit_rho(rows)


def target_entries(grid: list[dict]) -> list[dict]:
    """Per target: the three recipe entries and the Average, with LOCO ceiling and rho."""
    from tools.t406 import recipe as RC
    by = {}
    for r in grid:
        by.setdefault(r["track"], []).append(r)
    out = []
    fits = {}
    for track in sorted(by):
        rows = by[track]
        r0 = rows[0]
        cell, assay, cls = r0["cell"], r0["assay"], r0["assay_class"]
        if cell not in fits:
            fits[cell] = loco_fits(grid, cell)
        ce, rh = fits[cell]
        c = ce.get(assay, {}).get("ceiling", math.inf)
        group = RC.mark_group(assay, cls)
        rho = rh.get(group, {}).get("rho", float("nan"))
        req = {RC.ceil_of(r["ceiling"]): r for r in rows if r["rendering"] == "requested"}
        avg = next((r for r in rows if r["rendering"] == "average"), None)
        base = {"track": track, "cell": cell, "assay": assay, "assay_class": cls, "group": group}
        if math.inf not in req or c not in req:
            raise ValueError(f"{track}: grid lacks ceiling inf or {c}")
        specs = [("requested", math.inf, 1.0), ("ceiling", c, 1.0),
                 ("ceiling_rho", c, rho if math.isfinite(rho) else 1.0)]
        for name, cc, slope in specs:
            m = measures(sums_of(req[cc]), slope)
            out.append({**base, "entry": name, "ceiling": cc,
                        "rho": slope if name == "ceiling_rho" else "", "r2_raw": m["r2_raw"],
                        "gwcorr": m["r"], "mse1obs": m["mse1obs"], "s": m["s"], "n": m["n"]})
        if avg is not None:
            m = measures(sums_of(avg))
            out.append({**base, "entry": "average", "ceiling": "", "rho": "", "r2_raw": m["r2_raw"],
                        "gwcorr": m["r"], "mse1obs": m["mse1obs"], "s": m["s"], "n": m["n"]})
    return out


def floored_mean(v) -> float:
    return sum(max(x, 0.0) for x in v) / len(v)


def _median(v) -> float:
    import statistics
    return float(statistics.median(v))


def boot_by_cell(cells: list[str], a: list[float], b: list[float], stat, n_boot=N_BOOT, seed=0):
    """95 % interval of stat(a) - stat(b), resampling cell types (all their targets) with
    replacement."""
    import numpy as np
    uc = sorted(set(cells))
    idx = {c: [i for i, x in enumerate(cells) if x == c] for c in uc}
    rng = np.random.default_rng(seed)
    d = []
    for _ in range(n_boot):
        pick = rng.integers(0, len(uc), len(uc))
        ii = [i for k in pick for i in idx[uc[k]]]
        d.append(stat([a[i] for i in ii]) - stat([b[i] for i in ii]))
    lo, hi = np.percentile(d, [2.5, 97.5])
    return float(lo), float(hi)


def summary(pt: list[dict], n_boot=N_BOOT) -> list[dict]:
    """One row per entry on the targets that have an Average row (the same bins)."""
    avg = {r["track"]: r for r in pt if r["entry"] == "average"}
    out = []
    for e in (*ENTRIES, "average"):
        rows = sorted((r for r in pt if r["entry"] == e and r["track"] in avg),
                      key=lambda r: r["track"])
        if not rows:
            continue
        cells = [r["cell"] for r in rows]
        r2 = [float(r["r2_raw"]) for r in rows]
        gw = [float(r["gwcorr"]) for r in rows]
        a2 = [float(avg[r["track"]]["r2_raw"]) for r in rows]
        ag = [float(avg[r["track"]]["gwcorr"]) for r in rows]
        row = {"entry": e, "n_targets": len(rows), "floored_mean_raw_r2": floored_mean(r2),
               "gwcorr_median": _median(gw), "mse1obs_median": _median([float(r["mse1obs"]) for r in rows]),
               "s_median": _median([float(r["s"]) for r in rows]), "raw_r2_mean": sum(r2) / len(r2)}
        if e != "average":
            row["fmr2_delta_vs_average"] = floored_mean(r2) - floored_mean(a2)
            row["fmr2_delta_lo"], row["fmr2_delta_hi"] = boot_by_cell(cells, r2, a2, floored_mean, n_boot)
            row["gwcorr_median_delta_vs_average"] = _median(gw) - _median(ag)
            row["gwcorr_delta_lo"], row["gwcorr_delta_hi"] = boot_by_cell(cells, gw, ag, _median, n_boot)
        out.append(row)
    return out


def _n(v, nd=3) -> str:
    v = _f(v) if not isinstance(v, (int, float)) else float(v)
    return "NA" if math.isnan(v) else f"{v:.{nd}f}"


def proxy_md(summ: list[dict], pt: list[dict], n_expected: int, probe: str, missing: list[str]) -> str:
    by = {s["entry"]: s for s in summ}
    n_t = len({r["track"] for r in pt})
    L = ["# t434 C6 proxy: Max's recipe on the Max-head seed 0, validation, pilot chromosomes", "",
         "Rebuild: `bash runall.sh`. Tool: `tools/t434/proxy.py`. Every number below is copied by "
         "`proxy.py collect` from `proxy_summary.tsv` and `proxy_per_target.tsv` in this folder.", "",
         "## Setup", "",
         "- Model: Fir `/project/def-maxwl/mforooz/ONION/runs_t408/rcp_combo_w2x_unet_ext_mm/seed0` "
         "(Max's head, train-only, 1 seed).",
         f"- Targets: {n_t} of {n_expected} validation targets of `eval/eic_v1_3/evalset.json` "
         "scored; the EIC validation set has 45 experiments, and C34M02 and C50M02 have no target "
         "row in tables `eic_v1_3`.",
         "- Bins: the scorer bins of chr1, chr8 and chr21 (whole chromosomes; blacklist deleted).",
         "- Core: v = mu / mean(mu) over the pilot bins. Request covariates: plan I2.",
         "- Ceiling and rho: fitted on the other cell types' targets (leave the target's cell type "
         "out), with Max's rule as ported in `tools/t406/recipe.py`.",
         "- Average: the p-value mean of the training experiments of the assay (t406 PF1b pool, "
         "236 of 249 pooled training experiments; no validation track is a member).",
         "- Interval: 95 % bootstrap over cell types of (entry minus Average).", "",
         "## Result", "",
         "| entry | targets | floored mean raw R2 | minus Average [95 %] | median gwcorr | minus Average "
         "[95 %] | median mse1obs | median s | mean raw R2 |",
         "|---|---|---|---|---|---|---|---|---|"]
    for e in (*ENTRIES, "average"):
        s = by.get(e)
        if s is None:
            continue
        d1 = (f"{_n(s['fmr2_delta_vs_average'])} [{_n(s['fmr2_delta_lo'])}, {_n(s['fmr2_delta_hi'])}]"
              if e != "average" else "")
        d2 = (f"{_n(s['gwcorr_median_delta_vs_average'])} [{_n(s['gwcorr_delta_lo'])}, "
              f"{_n(s['gwcorr_delta_hi'])}]" if e != "average" else "")
        L.append(f"| {ENTRY_TEXT[e]} | {s['n_targets']} | {_n(s['floored_mean_raw_r2'])} | {d1} | "
                 f"{_n(s['gwcorr_median'])} | {d2} | {_n(s['mse1obs_median'])} | {_n(s['s_median'])} | "
                 f"{_n(s['raw_r2_mean'])} |")
    L += ["", "Seed noise: this chunk has one seed, so no effect here is compared with seed noise. "
          "C8 measures the 3-seed spread.",
          "No leaderboard position is given: the published round-1 rows are genome-wide (C22).", ""]
    if missing:
        L += [f"Targets without a grid row yet: {', '.join(missing)}.", ""]
    L += ["## Cost", "", probe or "Probe: not measured yet.", ""]
    return "\n".join(L)


def cmd_collect(a):
    grid = []
    for p in sorted(Path(a.grid).glob("*.tsv")):
        grid += read_tsv(p)
    if not grid:
        raise SystemExit(f"{a.grid}: no grid rows")
    tracks = sorted({r["track"] for r in grid})
    out = Path(a.out)
    write_tsv(out / "grid.tsv", GRID_COLS, grid)
    pt = target_entries(grid)
    write_tsv(out / "proxy_per_target.tsv", PT_COLS, pt)
    summ = summary(pt, a.n_boot)
    write_tsv(out / "proxy_summary.tsv", SUMMARY_COLS, summ)
    expected = [r["track"] for r in read_tsv(a.targets)] if a.targets else tracks
    missing = [t for t in expected if t not in tracks]
    (out / "PROXY.md").write_text(proxy_md(summ, pt, len(expected), a.probe_line or "", missing))
    log(f"collect: {len(tracks)} targets, {len(pt)} entry rows -> {out}")
    return 0


# ---------------------------------------------------------------------------- predict (kit venv)
def cmd_predict(a):
    import numpy as np
    from tools.t406 import fair_protocol as FP
    out = Path(a.out)
    chroms = a.chroms.split(",")
    p = FP.fair_class(a.kit)(a.run, a.tables, a.evalset, split="val", allow_blind=False,
                             freeze=None, out=out, device="cpu", chroms=chroms,
                             repeat_blind_reason=None, log=log)
    jobs = sorted(p.jobs, key=lambda j: j["track"])
    job = jobs[a.task_id]
    done = out / "done" / f"{job['track']}.json"
    if done.is_file():
        log(f"skip: {done} exists")
        return 0
    from minicandi import contract as K
    row = p.ds.rows[job["target"]]
    cls = row["assay_class"]
    typ, _ = FP.class_typical(a.tables, a.kit)
    own = [float(x) for x in p.ds.encoder.c_out(row)]
    req = request_meta(typ[cls], own, K.META_COLUMNS)
    values = dict(enumerate(req))
    want_ctl = FP.route_of_class(cls) == "chip"
    log(f"{job['track']} ({cls}) own C' {dict(zip(K.META_COLUMNS, own))}")
    log(f"{job['track']} request C' {dict(zip(K.META_COLUMNS, req))}")
    t0 = time.time()
    counts, ctls, fed, per = {"mu": {}, "n": {}}, {}, None, {}
    for c in p.chroms:
        tc = time.time()
        n, mu, ctl, f = p.predict_fair(job, c, values, want_ctl)
        fed = fed or f
        counts["mu"][c], counts["n"][c] = mu, n
        if want_ctl:
            ctls[c] = ctl
        per[c] = time.time() - tc
        log(f"{job['track']} {c}: {p.ds.n_bins[c]} bins, {'2 passes' if want_ctl else '1 pass'} "
            f"in {per[c]:.1f} s; mean mu {float(np.mean(mu)):.4g}")
    if any(abs(x - y) > 1e-4 for x, y in zip(req, fed)):
        raise SystemExit(f"{job['track']}: fed C' {fed} differs from the request {req}")
    for d, groups in (("counts", counts), ("control", {"mu": ctls} if want_ctl else None)):
        if groups is None:
            continue
        dst = out / d / f"{job['track']}.h5"
        tmp = dst.with_name(dst.name + ".part")
        FP._write_h5(tmp, job, groups)
        os.replace(tmp, dst)
    done.parent.mkdir(parents=True, exist_ok=True)
    done.write_text(json.dumps({"track": job["track"], "measurement_id": job["target"],
                                "assay_class": cls, "chroms": p.chroms, "own": own, "request": req,
                                "fed": fed, "control_pass": want_ctl, "chrom_seconds": per,
                                "seconds": time.time() - t0, "run": str(a.run)}) + "\n")
    log(f"{job['track']} predict done in {time.time() - t0:.0f} s")
    return 0


# ---------------------------------------------------------------------------- score (scorer env)
def score_target(t: dict, mu: dict, ctl: dict | None, truth: dict, bl: dict, convert, scorer_bins,
                 pavg: dict | None = None, chroms=CHROMS, ceilings=None) -> list[dict]:
    """Grid rows of one target. `mu`, `ctl` (mixed control or None), `truth` (blacklist-deleted),
    `pavg` (on the scorer grid): {chrom: array}. `convert(mu_eps, ctl, chrom) -> raw track`;
    `scorer_bins(raw_dict, truth_dict, chroms) -> (x, y)`."""
    import numpy as np
    from tools.t406 import recipe as RC
    ceilings = RC.CEILS if ceilings is None else ceilings
    ys = {}
    for c in chroms:
        _, ys[c] = scorer_bins({c: np.zeros(mu[c].size, np.float32)}, {c: truth[c]}, [c])
    thr = top1_threshold(np.concatenate([ys[c] for c in chroms]))
    tot = sum(float(np.asarray(mu[c], np.float64).sum()) for c in chroms)
    nb = sum(int(mu[c].size) for c in chroms)
    core_mean = tot / nb
    meta = {"track": t["track"], "cell": t["cell"], "assay": t["assay"],
            "assay_class": t["assay_class"], "chroms": ",".join(chroms), "core_mean": core_mean}
    rows = []
    for cc in ceilings:
        t0 = time.time()
        acc, ncap = new_sums(), 0
        for c in chroms:
            m = np.asarray(mu[c], np.float64)
            if math.isfinite(cc):
                ncap += int(np.count_nonzero(m > cc * core_mean))
                m = np.minimum(m, cc * core_mean)
            raw = convert(m + EPS, None if ctl is None else ctl[c], c)
            x, y = scorer_bins({c: raw}, {c: truth[c]}, [c])
            add_sums(acc, x, y, y >= thr)
        ms = measures(acc)
        rows.append({**meta, "rendering": "requested", "ceiling": cc, **acc, **ms,
                     "bins_capped_per_million": 1e6 * ncap / nb, "seconds": time.time() - t0})
        log(f"{t['track']} ceiling {cc}: r {ms['r']:.4f} s {ms['s']:.3f} r2 {ms['r2_raw']:.4f} "
            f"mse1obs {ms['mse1obs']:.3f}")
    if pavg is not None:
        acc = new_sums()
        for c in chroms:
            y = ys[c]
            x = np.asarray(pavg[c], np.float64)
            if x.shape[0] + 1 < y.shape[0]:
                raise ValueError(f"{c}: Average {x.shape[0]} bins, truth grid {y.shape[0]}")
            L = min(x.shape[0], y.shape[0])
            add_sums(acc, x[:L], y[:L], y[:L] >= thr)
        ms = measures(acc)
        rows.append({**meta, "rendering": "average", "ceiling": "", **acc, **ms, "seconds": 0.0})
        log(f"{t['track']} Average: r {ms['r']:.4f} s {ms['s']:.3f} r2 {ms['r2_raw']:.4f}")
    return rows


def cmd_score(a):
    import h5py
    import numpy as np
    from tools.t406 import common as C
    from tools.t406 import pconv as PC
    from tools.t406 import pefold_score as PS
    targets = load_targets(a.tables, a.evalset)
    t = targets[a.task_id]
    out = Path(a.out) / f"{t['track']}.tsv"
    if out.is_file() and out.stat().st_size:
        log(f"skip: {out} exists")
        return 0
    chroms = a.chroms.split(",")
    SE, sfc = PC.frozen()
    bl = C.blacklist()
    truth = PS.load_truth(a.truth_cache, t["track"], chroms)
    pred = Path(a.pred)
    mu = C.load_counts(pred / "counts" / f"{t['track']}.h5", chroms=chroms)
    chip = t["route"] == "chip"
    ctl = None
    if chip:
        pc = C.load_counts(pred / "control" / f"{t['track']}.h5", chroms=chroms)
        with h5py.File(a.avg_ctl, "r") as fa:
            ctl = {c: mixed_control(pc[c], PC.avg_control(fa, c, t["cell"]), t["depth_reads"],
                                    t["class_control_extsize"]) for c in chroms}
        cov = {"depth_reads": t["depth_reads"], "extsize": t["extsize"],
               "control_depth_reads": FAIR_DEPTH, "control_extsize": AVG_EXT}
    else:
        cov = {"depth_reads": t["depth_reads"], "extsize": t["extsize"]}

    def convert(m, c_arr, chrom):
        return PC.on_grid(PC.signal(sfc, SE.ROUTE_CLASS, m, c_arr, cov, t["route"]), m.size)

    def sb(raw, tr, cs):
        return C.scorer_bins(raw, tr, bl=bl, chroms=cs)

    pavg = PS.load_pavg(Path(a.pavg_root) / t["assay"], chroms, t["track"], truth, False) \
        if (Path(a.pavg_root) / t["assay"]).is_dir() else None
    t0 = time.time()
    rows = score_target(t, mu, ctl, truth, bl, convert, sb, pavg, chroms)
    write_tsv(out, GRID_COLS, rows)
    log(f"{t['track']} score done in {time.time() - t0:.0f} s -> {out}")
    return 0


# ---------------------------------------------------------------------------- CLI
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("targets")
    for k in ("--tables", "--evalset", "--out"):
        p.add_argument(k, required=True)
    p = sp.add_parser("predict")
    for k in ("--kit", "--run", "--tables", "--evalset", "--out"):
        p.add_argument(k, required=True)
    p.add_argument("--task-id", type=int, required=True)
    p.add_argument("--chroms", default=",".join(CHROMS))
    p = sp.add_parser("score")
    for k in ("--pred", "--tables", "--evalset", "--truth-cache", "--pavg-root", "--avg-ctl", "--out"):
        p.add_argument(k, required=True)
    p.add_argument("--task-id", type=int, required=True)
    p.add_argument("--chroms", default=",".join(CHROMS))
    p = sp.add_parser("collect")
    p.add_argument("--grid", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--targets", default=None)
    p.add_argument("--probe-line", default=None)
    p.add_argument("--n-boot", type=int, default=N_BOOT)
    a = ap.parse_args(argv)
    return {"targets": cmd_targets, "predict": cmd_predict, "score": cmd_score,
            "collect": cmd_collect}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
