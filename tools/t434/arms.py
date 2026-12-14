"""t434 C15 validation arms (plan interface I7): the default recipe fitted on the base, and the arms of
forks 4, 5, 6, 7 that need no new model.

Set (`cruxvault/results/t434/arms/RULES.md`): the validation targets of the train-only twin
`base_mm_nd_trainonly`, the 3-seed arithmetic ensemble core (fork 9), chromosomes chr1, chr8, chr21.
Ceiling and rho are fitted leaving the target's cell type out (`tools.t434.recipe.fit_loco`).

    score    (Fir, scorer env) one target: render the core at every ceiling of recipe.CEILS for each
             rendering family, and keep sums of x, y, x^2, y^2, xy over the scorer bins and over the
             truth's top 1 % bins (tools.t434.proxy.add_sums), so the shrink is measured exactly
             afterwards (tools.t434.proxy.measures).
               recorded_mixed      recorded processing, mixed control (ChIP-seq), official truth
               recorded_predicted  recorded processing, predicted control (ChIP-seq), official truth
               recorded_none       recorded processing, no control (DNase-seq, ATAC-seq)
               corrected_raw       corrected processing (MOESM4), against the normalized truth
               corrected_qn        the same render, quantile-normalized to the assay reference
             Normalized truth (fork 4 on validation): the single-end, deduplicated store counts of the
             experiment (its pooled `se` view, else its target row when that is single-end and
             deduplicated) through the floor conversion (plug-in, extended counting, observed control),
             blacklist deleted, then quantile-normalized (tools.t406.pe_truth.qnorm) to the assay's
             reference (t406 PF1b pavg/<assay>/qref.npy). The ensemble core gets every family; with
             --seeds each seed's core gets the recorded families (seed noise).
    collect  (laptop) LOCO and all-library fits, per-target entries of every arm, ARM.tsv per fork
             (compare), FORK<n>.md, fits.
    compare  I7: python -m tools.t434.arms compare --default D --arm A --out <fork folder>/ARM.tsv

Verdict (I7): an arm replaces the default only when the 95 % interval (bootstrap over cell types) of
(arm - default) on floored_mean_raw_r2 is above 0 and the arm's gwcorr median is not lower.
"""
from __future__ import annotations

import argparse
import csv
import dataclasses
import json
import math
import os
import re
import statistics
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
CHROMS = ("chr1", "chr8", "chr21")
N_BOOT = 10_000
PRIMARY = "floored_mean_raw_r2"
METRICS = ("floored_mean_raw_r2", "gwcorr_median", "mse1obs_median", "s_median", "raw_r2_mean")
ARM_COLS = ("fork", "arm", "set", "n_targets", "metric", "value", "lo", "hi", "delta_vs_default",
            "delta_lo", "delta_hi", "verdict")
VERDICTS = ("replace", "keep")
SUM_KEYS = ("n", "sx", "sy", "sxx", "syy", "sxy", "nt", "sx_t", "sy_t", "sxx_t", "syy_t", "sxy_t")
GRID_COLS = ("track", "cell", "assay", "assay_class", "source", "rendering", "truth", "ceiling",
             *SUM_KEYS, "r", "s", "r2_raw", "mse1obs", "mean_x", "mean_y", "seconds")
PT_COLS = ("track", "cell", "assay", "assay_class", "source", "rendering", "truth", "ceiling",
           "slope", "r2_raw", "gwcorr", "mse1obs", "s", "n")
SET_LABEL = "val43_pilot_chr1_8_21_trainonly_ens3"


def log(msg):
    print(f"[t434.arms {time.strftime('%H:%M:%S')}] {msg}", file=sys.stderr, flush=True)


def _g(v) -> str:
    if v is None:
        return ""
    if isinstance(v, float):
        if math.isnan(v):
            return "NA"
        return "inf" if math.isinf(v) else repr(v)
    return str(v)


def read_tsv(path) -> list[dict]:
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path, cols, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + f".tmp{os.getpid()}")
    with open(tmp, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: _g(r.get(k)) for k in cols})
    os.replace(tmp, path)


def ceil_of(v) -> float:
    return math.inf if str(v) in ("inf", "Infinity", "", "None") else float(v)


# ---------------------------------------------------------------------------- statistics
def floored_mean(v) -> float:
    v = list(v)
    return sum(max(float(x), 0.0) for x in v) / len(v)


def median(v) -> float:
    return float(statistics.median([float(x) for x in v]))


def mean(v) -> float:
    v = [float(x) for x in v]
    return sum(v) / len(v)


STATS = {"floored_mean_raw_r2": ("r2_raw", floored_mean), "gwcorr_median": ("gwcorr", median),
         "mse1obs_median": ("mse1obs", median), "s_median": ("s", median),
         "raw_r2_mean": ("r2_raw", mean)}


def boot_draws(cells, a, b=None, stat=mean, n_boot=N_BOOT, seed=0):
    """Bootstrap draws of stat(a) (or stat(a) - stat(b)), resampling cell types with replacement:
    each draw takes len(unique cells) cell types and all the targets of each."""
    import numpy as np
    uc = sorted(set(cells))
    idx = {c: [i for i, x in enumerate(cells) if x == c] for c in uc}
    rng = np.random.default_rng(seed)
    out = np.empty(n_boot, np.float64)
    for k in range(n_boot):
        pick = rng.integers(0, len(uc), len(uc))
        ii = [i for p in pick for i in idx[uc[p]]]
        va = stat([a[i] for i in ii])
        out[k] = va if b is None else va - stat([b[i] for i in ii])
    return out


def interval(draws) -> tuple[float, float]:
    import numpy as np
    lo, hi = np.percentile(np.asarray(draws, np.float64), [2.5, 97.5])
    return float(lo), float(hi)


GW_TOL = 1e-12                     # "not lower": float noise of a median of identical values


def decide(delta_lo: float, gw_arm: float, gw_default: float) -> str:
    """I7: replace only when the primary's delta interval is above 0 and gwcorr median not lower
    (within GW_TOL)."""
    return "replace" if (delta_lo > 0 and gw_arm >= gw_default - GW_TOL) else "keep"


def compare(default_pt: list[dict], arm_pt: list[dict], fork: str, arm: str, set_: str = SET_LABEL,
            n_boot: int = N_BOOT, seed: int = 0) -> tuple[list[dict], str]:
    """(ARM.tsv rows, verdict) of an arm against the default on the targets both have. Rows: every
    metric for the default (delta 0) and for the arm; value/lo/hi = the metric and its cell-type
    bootstrap interval; delta_* = arm - default with its paired cell-type bootstrap interval."""
    d = {r["track"]: r for r in default_pt}
    a = {r["track"]: r for r in arm_pt}
    tracks = sorted(set(d) & set(a))
    if not tracks:
        raise ValueError(f"fork {fork} arm {arm}: no target in both tables")
    cells = [d[t]["cell"] for t in tracks]
    if [a[t]["cell"] for t in tracks] != cells:
        raise ValueError(f"fork {fork} arm {arm}: cell types differ between the tables")
    res = {}
    for m, (col, fn) in STATS.items():
        xd = [float(d[t][col]) for t in tracks]
        xa = [float(a[t][col]) for t in tracks]
        res[m] = {"default": fn(xd), "arm": fn(xa),
                  "default_ci": interval(boot_draws(cells, xd, None, fn, n_boot, seed)),
                  "arm_ci": interval(boot_draws(cells, xa, None, fn, n_boot, seed)),
                  "delta": fn(xa) - fn(xd),
                  "delta_ci": interval(boot_draws(cells, xa, xd, fn, n_boot, seed))}
    p, g = res[PRIMARY], res["gwcorr_median"]
    verdict = decide(p["delta_ci"][0], g["arm"], g["default"])
    rows = []
    for who in ("default", arm):
        for m in METRICS:
            r = res[m]
            is_d = who == "default"
            lo, hi = r["default_ci"] if is_d else r["arm_ci"]
            dl, dh = (0.0, 0.0) if is_d else r["delta_ci"]
            rows.append({"fork": str(fork), "arm": who, "set": set_, "n_targets": len(tracks),
                         "metric": m, "value": r["default"] if is_d else r["arm"], "lo": lo,
                         "hi": hi, "delta_vs_default": 0.0 if is_d else r["delta"],
                         "delta_lo": dl, "delta_hi": dh, "verdict": "keep" if is_d else verdict})
    return rows, verdict


def decision_text(verdict: str) -> str:
    return "replace default" if verdict == "replace" else "keep default"


# ---------------------------------------------------------------------------- targets and rows
def target_row(tables, measurement_id: str) -> dict:
    """The recipe.processing_for row of one validation target, read by its measurement id (the
    targets.tsv row may be a native-layer or replicate row, which recipe.validation_rows skips)."""
    tables = Path(tables)
    rows = read_tsv(tables / "measurements.tsv")
    ext = {r["measurement_id"]: r["extsize"] for r in read_tsv(tables / "ext.tsv")}
    by = {r["measurement_id"]: r for r in rows}
    r = by[measurement_id]
    if r.get("in_eic") != "val":
        raise ValueError(f"{measurement_id}: in_eic {r.get('in_eic')!r}; a fit reads only val rows")
    c = by.get(r.get("control_measurement_id", ""), {})
    return dict(r, row_kind="validation", extsize=ext.get(measurement_id, "150"),
                removal_reads=r.get("depth_reads", ""), control_depth_reads=c.get("depth_reads", ""))


def se_view(rows: list[dict], target: dict) -> dict | None:
    """The experiment's pooled single-end deduplicated view: its pooled `.se` row, else the target
    row when that is single-end and deduplicated, else None."""
    exp = target["measurement_id"].split(".")[0]
    for r in rows:
        if (r["measurement_id"].split(".")[0] == exp and r.get("unit") == "pooled"
                and r["measurement_id"].endswith(".se") and r.get("in_eic") == "val"):
            return r
    if (str(target.get("run_type", "")).startswith("single") and
            str(target.get("dedup", "")).strip() in ("1", "true", "True")):
        return target
    return None


def family(chip: bool, control: str) -> str:
    return f"recorded_{control}" if chip else "recorded_none"


# ---------------------------------------------------------------------------- score (Fir)
def _h5_of(row) -> str:
    p = row["counts_path"]
    if not p.startswith("h5:"):
        raise ValueError(f"{row['measurement_id']}: counts_path {p} is not h5:")
    return p[3:]


def align(xs: dict, y: dict, bl: dict, chroms) -> tuple:
    """Concatenated (x..., y) on the scorer bins: each raw x blacklist-deleted, y (already deleted)
    as is, all cut to their common length per chromosome (a gap above one bin raises)."""
    import numpy as np
    outs = {k: [] for k in xs}
    ys = []
    for c in chroms:
        t = np.asarray(y[c], np.float64)
        cut = {}
        for k, raw in xs.items():
            x = np.asarray(raw[c])
            ids = bl.get(c)
            if ids is not None and len(ids):
                x = np.delete(x, ids[ids < len(x)])
            if abs(x.shape[0] - t.shape[0]) > 1:
                raise ValueError(f"{c} {k}: {x.shape[0]} vs truth {t.shape[0]} bins")
            cut[k] = x
        L = min([t.shape[0]] + [v.shape[0] for v in cut.values()])
        ys.append(t[:L])
        for k in xs:
            outs[k].append(cut[k][:L].astype(np.float64))
    return {k: np.concatenate(v) for k, v in outs.items()}, np.concatenate(ys)


def floor_signal(sv: dict, rows_by: dict, ext: dict, chroms) -> dict:
    """{chrom: float32} floor signal of a single-end deduplicated view on its raw grid: its store
    counts through the plug-in conversion with extended counting and its observed control
    (ChIP-seq), or MACS2 without control at d = 150 (DNase-seq, ATAC-seq)."""
    import numpy as np
    from tools.t406 import common as C
    from tools.t434 import recipe as R
    S, _ = R.sfc()
    chip = R.route_of(sv["assay_class"]) == "chip"
    mu = C.load_counts(_h5_of(sv), group="mu", chroms=list(chroms))
    depth = float(sv["depth_reads"])
    raw = {}
    if chip:
        cr = rows_by[sv["control_measurement_id"]]
        ctl = C.load_counts(_h5_of(cr), group="mu", chroms=list(chroms))
        cov = {"depth_reads": depth, "read_length": float(sv["read_length"]),
               "extsize": float(ext[sv["measurement_id"]]), "control_depth_reads": float(cr["depth_reads"]),
               "control_extsize": float(ext[cr["measurement_id"]]), "control_is_predicted": False}
        for c in chroms:
            raw[c], _ = S.signal_track(mu[c] + R.EPS, None, "narrow_histone", ctl[c], cov,
                                       mode="plug_in", dnase_route="macs2_no_control",
                                       counting="extended")
    else:
        for c in chroms:
            m = mu[c] + R.EPS
            lam = S.macs2_lambda(lambda_bg=R.ACC_D * depth / S.MACS2_GSIZE_HS, treat_pileup=m)
            raw[c] = S.plug_in_neglog10p(m, 1.0, lam).astype(np.float32)
    return raw


def cmd_score(a):
    import h5py
    import numpy as np
    from tools.t406 import common as C
    from tools.t406 import pefold_score as PS
    from tools.t406.pe_truth import qnorm
    from tools.t434 import proxy as PX
    from tools.t434 import recipe as R
    targets = read_tsv(a.targets)
    t = targets[a.task_id]
    track = t["track"]
    out = Path(a.out) / f"{track}.tsv"
    if out.is_file() and out.stat().st_size:
        log(f"skip: {out} exists")
        return 0
    chroms = a.chroms.split(",")
    rows_all = read_tsv(Path(a.tables) / "measurements.tsv")
    rows_by = {r["measurement_id"]: r for r in rows_all}
    ext = {r["measurement_id"]: r["extsize"] for r in read_tsv(Path(a.tables) / "ext.tsv")}
    row = target_row(a.tables, t["measurement_id"])
    proc_rec = R.processing_for(row, "recorded")
    proc_cor = R.processing_for(row, "corrected")
    chip = proc_rec.control != "none"
    cell, assay, cls = t["cell"], t["assay"], t["assay_class"]
    bl = C.blacklist()
    truth = PS.load_truth(a.truth_cache, track, chroms)
    avg = {}
    if chip:
        with h5py.File(a.avg_ctl, "r") as f:
            avg = {c: R._avg_ctl(f, c, cell) for c in chroms}
    thr_cache = {}          # top 1 % threshold of the truth cut to the render's scorer bins
    # normalized truth of fork 4 (qnorm'd on the bins it shares with the first corrected render)
    floor, qref, sv = None, None, se_view(rows_all, rows_by[t["measurement_id"]])
    if sv is not None:
        qp = Path(a.pavg_root) / assay / "qref.npy"
        if qp.is_file():
            qref = np.load(qp)
            t0 = time.time()
            floor = floor_signal(sv, rows_by, ext, chroms)
            log(f"{track} floor signal of {sv['measurement_id']} in {time.time() - t0:.0f} s")
        else:
            log(f"{track}: no reference {qp}; fork 4 skips it")
    else:
        log(f"{track}: no single-end deduplicated view; fork 4 skips it")
    norm = {}
    meta = {"track": track, "cell": cell, "assay": assay, "assay_class": cls}
    store = Path(a.store) / a.run
    sources = [("ens", store / f"ens_{a.ensemble}" / "val" / f"{track}.h5")]
    if a.seeds:
        sources += [(f"seed{s}", store / f"seed{s}" / "val" / f"{track}.h5") for s in a.seeds.split(",")]
    grid = []
    for src, path in sources:
        _, core = R.load_core(path, chroms)
        fams = [(family(chip, c), dataclasses.replace(proc_rec, control=c) if chip else proc_rec)
                for c in (("mixed", "predicted") if chip else ("none",))]
        if src == "ens" and floor is not None:
            fams.append(("corrected", proc_cor))
        for fam, proc in fams:
            for cap in R.CEILS:
                t0 = time.time()
                raw = {c: R.render(*core[c], proc, cap, avg.get(c)) for c in chroms}
                if fam == "corrected":
                    xs, _ = align({"x": raw, "floor": floor}, truth, bl, chroms)
                    x = xs["x"]
                    if not norm:
                        norm["y"] = qnorm(xs["floor"], qref)
                        norm["thr"] = PX.top1_threshold(norm["y"])
                    if norm["y"].shape != x.shape:
                        raise ValueError(f"{track}: normalized truth {norm['y'].shape} vs {x.shape}")
                    variants = (("corrected_raw", x), ("corrected_qn", qnorm(x, qref)))
                    y, thr, tk = norm["y"], norm["thr"], "normalized"
                else:
                    xs, y = align({"x": raw}, truth, bl, chroms)
                    variants = ((fam, xs["x"]),)
                    if y.shape not in thr_cache:     # pefold_score: truth cut by kept_lengths
                        thr_cache[y.shape] = PX.top1_threshold(y)
                    thr, tk = thr_cache[y.shape], "official"
                dt = (time.time() - t0) / len(variants)
                for name, x in variants:
                    acc = PX.new_sums()
                    PX.add_sums(acc, x, y, y >= thr)
                    ms = PX.measures(acc)
                    grid.append({**meta, "source": src, "rendering": name, "truth": tk,
                                 "ceiling": cap, **acc, **ms, "seconds": dt})
                    log(f"rendered {track} {src} {name} cap {cap}: r {ms['r']:.4f} s {ms['s']:.3f} "
                        f"r2 {ms['r2_raw']:.4f} ({dt:.0f} s)")
    write_tsv(out, GRID_COLS, grid)
    log(f"wrote {out}: {len(grid)} rows")
    return 0


# ---------------------------------------------------------------------------- collect (laptop)
def load_grid(path) -> list[dict]:
    p = Path(path)
    rows = []
    for f in (sorted(p.glob("*.tsv")) if p.is_dir() else [p]):
        rows += read_tsv(f)
    for r in rows:
        r["ceiling"] = ceil_of(r["ceiling"])
    return rows


def _chip(cls: str) -> bool:
    return cls in ("narrow_histone", "broad_histone")


def fit_input(grid: list[dict], source: str, control: str) -> list[dict]:
    """recipe.fit_cap / fit_rho rows (split val, rendering recorded) of one control family:
    ChIP-seq targets take recorded_<control>, DNase-seq and ATAC-seq recorded_none."""
    out = []
    for r in grid:
        if r["source"] != source or r["rendering"] != family(_chip(r["assay_class"]), control):
            continue
        out.append({"split": "val", "rendering": "recorded", "track": r["track"], "cell": r["cell"],
                    "assay": r["assay"], "assay_class": r["assay_class"], "ceiling": r["ceiling"],
                    "r": float(r["r"])})
    return out


def entry(idx: dict, track: str, source: str, rendering: str, cap: float, slope: float) -> dict:
    """Per-target measures of one rendering at ceiling `cap` and shrink slope (center = its mean)."""
    from tools.t434 import proxy as PX
    g = idx[(track, source, rendering, cap)]
    m = PX.measures({k: (int(float(g[k])) if k in ("n", "nt") else float(g[k])) for k in SUM_KEYS},
                    slope)
    return {"track": track, "cell": g["cell"], "assay": g["assay"], "assay_class": g["assay_class"],
            "source": source, "rendering": rendering, "truth": g["truth"], "ceiling": cap,
            "slope": slope, "r2_raw": m["r2_raw"], "gwcorr": m["r"], "mse1obs": m["mse1obs"],
            "s": m["s"], "n": m["n"]}


def arm_tables(grid: list[dict], source: str = "ens") -> tuple[dict, dict]:
    """({table name: per-target rows}, {control: loco fits}) for one core source."""
    from tools.t434 import recipe as R
    idx = {(r["track"], r["source"], r["rendering"], r["ceiling"]): r for r in grid}
    loco = {c: R.fit_loco(fit_input(grid, source, c)) for c in ("mixed", "predicted")}
    tracks = sorted({r["track"] for r in grid if r["source"] == source})
    out = {k: [] for k in ("default", "fork5_no_shrink", "fork6_no_ceiling", "fork7_predicted",
                           "fork4_corrected_raw", "fork4_corrected_qn")}
    for t in tracks:
        g0 = next(r for r in grid if r["track"] == t and r["source"] == source)
        cell, assay, cls = g0["cell"], g0["assay"], g0["assay_class"]
        chip = _chip(cls)
        fm, fp = loco["mixed"][cell], loco["predicted"][cell]
        cap = R.cap_of(fm["cap"], assay)
        rho = R.rho_of(fm["rho"], assay, cls)
        fam = family(chip, "mixed")
        out["default"].append(entry(idx, t, source, fam, cap, rho))
        out["fork5_no_shrink"].append(entry(idx, t, source, fam, cap, 1.0))
        out["fork6_no_ceiling"].append(entry(idx, t, source, fam, math.inf, rho))
        out["fork7_predicted"].append(entry(idx, t, source, family(chip, "predicted"),
                                            R.cap_of(fp["cap"], assay), R.rho_of(fp["rho"], assay, cls)))
        if (t, source, "corrected_raw", cap) in idx:
            out["fork4_corrected_raw"].append(entry(idx, t, source, "corrected_raw", cap, rho))
            out["fork4_corrected_qn"].append(entry(idx, t, source, "corrected_qn", cap, 1.0))
    return out, loco


FORKS = {  # fork: (default table, arm table, arm name, what the default is, what the arm is)
    "5": ("default", "fork5_no_shrink", "no_shrink", "rho shrink x -> m + rho (x - m)",
          "no shrink (rho = 1), same ceiling"),
    "6": ("default", "fork6_no_ceiling", "no_ceiling", "Max's ceiling rule on the core",
          "no ceiling, same rho shrink"),
    "7": ("default", "fork7_predicted", "predicted_control",
          "mixed control (0.5 predicted + 0.5 class-average training control)",
          "predicted control only (ceiling and rho refitted on the predicted-control renderings)"),
    "4": ("fork4_corrected_raw", "fork4_corrected_qn", "corrected_qn",
          "corrected processing, raw (default ceiling and rho)",
          "corrected processing plus quantile normalization to the assay reference"),
}


def fits_tables(grid: list[dict], source="ens") -> tuple[list, list, list]:
    """fit_cap.tsv rows, fit_rho.tsv rows (all validation libraries, mixed control family) and the
    loco rows (cell, control, kind, key, value)."""
    from tools.t406 import recipe as T6
    from tools.t434 import recipe as R
    rows = R._fit_rows(fit_input(grid, source, "mixed"))
    cap = [{"assay": k, **v} for k, v in T6.fit_ceilings(rows).items()]
    rho = [{"group": k, **v} for k, v in T6.fit_rho(rows).items()]
    loco = []
    for ctl in ("mixed", "predicted"):
        for cell, f in R.fit_loco(fit_input(grid, source, ctl)).items():
            for k, v in sorted(f["cap"].items()):
                loco.append({"cell": cell, "control": ctl, "kind": "cap", "key": k, "value": v})
            for k, v in sorted(f["rho"].items()):
                loco.append({"cell": cell, "control": ctl, "kind": "rho", "key": k, "value": v})
    return cap, rho, loco


def seed_noise(grid: list[dict]) -> dict:
    """{fork: [per-seed delta of the primary]} and {"default": [per-seed primary]}: each seed's own
    LOCO fits and arms (forks 5, 6, 7; fork 4 has no per-seed renders)."""
    seeds = sorted({r["source"] for r in grid if r["source"].startswith("seed")})
    out = {"default": [], "5": [], "6": [], "7": []}
    for s in seeds:
        tabs, _ = arm_tables(grid, s)
        d = floored_mean(r["r2_raw"] for r in tabs["default"])
        out["default"].append(d)
        for f in ("5", "6", "7"):
            out[f].append(floored_mean(r["r2_raw"] for r in tabs[FORKS[f][1]]) - d)
    out["seeds"] = seeds
    return out


def sd(v) -> float:
    return float(statistics.stdev(v)) if len(v) >= 2 else float("nan")


def look_line() -> str:
    try:
        n = subprocess.run([sys.executable, "-m", "tools.t434.prereg", "count"], cwd=REPO,
                           capture_output=True, text=True, check=True,
                           env=dict(os.environ, PYTHONPATH=f"{REPO / 'src'}:{REPO}")).stdout.strip()
    except subprocess.CalledProcessError as e:
        raise SystemExit(f"prereg count failed: {e.stderr}")
    return f"Blind looks so far: {n}"


def _n(v, nd=4) -> str:
    v = float(v)
    return "NA" if math.isnan(v) else f"{v:.{nd}f}"


def fork_md(fork: str, rows: list[dict], verdict: str, noise: dict, n_all: int, extra: str = "") -> str:
    d_tab, a_tab, arm, dtext, atext = FORKS[fork]
    by = {(r["arm"], r["metric"]): r for r in rows}
    nt = rows[0]["n_targets"]
    L = [f"# Fork {fork}: {dtext} (default) against {atext}", "",
         f"Written by `tools.t434.arms collect` (C15). Set: {nt} validation targets "
         f"(of {n_all} with a core), chr1, chr8, chr21, train-only twin `base_mm_nd_trainonly`, "
         "3-seed arithmetic ensemble core; ceiling and rho fitted leaving the target's cell type out. "
         "Intervals: 95 % bootstrap over cell types (10,000 draws). Rule: `R/arms/RULES.md` (I7).", "",
         f"**Verdict: {verdict} ({decision_text(verdict)}).**", "",
         "| metric | default | arm | arm - default [95 % CI] |", "|---|---|---|---|"]
    for m in METRICS:
        dr, ar = by[("default", m)], by[(arm, m)]
        L.append(f"| {m} | {_n(dr['value'])} [{_n(dr['lo'])}, {_n(dr['hi'])}] | {_n(ar['value'])} "
                 f"[{_n(ar['lo'])}, {_n(ar['hi'])}] | {_n(ar['delta_vs_default'])} "
                 f"[{_n(ar['delta_lo'])}, {_n(ar['delta_hi'])}] |")
    L.append("")
    if fork in noise and noise.get("seeds"):
        v = noise[fork]
        dp = float(by[(arm, PRIMARY)]["delta_vs_default"])
        s = sd(v)
        beyond = (not math.isnan(s)) and abs(dp) > 2 * s
        L.append(f"Seed noise: the per-seed delta of {PRIMARY} ({', '.join(noise['seeds'])}, each "
                 f"with its own LOCO fits) is {', '.join(_n(x) for x in v)}; SD {_n(s)}. The "
                 f"ensemble delta {_n(dp)} is {'above' if beyond else 'within'} 2 x that SD. "
                 f"The default's per-seed {PRIMARY} is {', '.join(_n(x) for x in noise['default'])} "
                 f"(SD {_n(sd(noise['default']))}).")
    else:
        L.append("Seed noise: not measured for this fork (no per-seed render of its rendering).")
    if extra:
        L += ["", extra]
    L += ["", look_line(), ""]
    return "\n".join(L)


FORK6_NOTE = ("Stated deviation from fork 6's wording (plan C15): the ceiling is fitted on the "
              "validation libraries only. They are held out from the train-only twin; the training "
              "libraries are not, so a ceiling fitted on them would be in-sample, and held-out "
              "training folds (5 fold trainings, about 365 CPU-h) were not run. An assay with fewer "
              "than 2 validation libraries (in the LOCO fit: in the other cell types) gets no "
              "ceiling (MIN_FIT = 2).")
FORK4_NOTE = ("Truth: the normalized-truth analog of MOESM4 on validation. Each experiment's "
              "single-end deduplicated store counts (pooled `se` view, else the single-end "
              "deduplicated target row) through the floor conversion with the observed control, "
              "blacklist deleted, quantile-normalized to the assay reference of t406 PF1b "
              "(`pavg/<assay>/qref.npy`, genome-wide). The quantile normalization (of the truth "
              "and of the arm) runs on the chr1, chr8 and chr21 bins only, while the organizers "
              "normalize the genome-wide track; the rank of a bin within 3 chromosomes is not its "
              "genome-wide rank. The prediction is rendered at the corrected "
              "processing (single-end, deduplicated, 30 M reads; 50 M DNase-seq); the arm applies "
              "the same quantile normalization (`tools.t406.pe_truth.qnorm`, the scorer's qn route) "
              "to the capped render; no shrink after it. The fork 4 skip rule is a blind-board rule "
              "and is not read here.")


def cmd_collect(a):
    grid = load_grid(a.grid)
    root = Path(a.root)
    tabs, _ = arm_tables(grid, "ens")
    n_all = len(tabs["default"])
    d = root / "default"
    cap, rho, loco = fits_tables(grid, "ens")
    write_tsv(d / "fit_cap.tsv", ("assay", "ceiling", "n", "best_ceiling", "best_mean_r2", "mean_r2",
                                  "reason"), cap)
    write_tsv(d / "fit_rho.tsv", ("group", "rho", "n", "min", "max"), rho)
    write_tsv(d / "fit_loco.tsv", ("cell", "control", "kind", "key", "value"), loco)
    for name, rows in tabs.items():
        folder = d if name == "default" else root / f"fork{name[4]}"
        write_tsv(folder / f"pt_{name}.tsv", PT_COLS, rows)
    noise = seed_noise(grid)
    summary = []
    for fork, (dt, at, arm, _, _) in FORKS.items():
        if not tabs[at]:
            log(f"fork {fork}: no target has the arm's rendering; skipped")
            continue
        rows, verdict = compare(tabs[dt], tabs[at], fork, arm, n_boot=a.n_boot)
        folder = root / f"fork{fork}"
        write_tsv(folder / "ARM.tsv", ARM_COLS, rows)
        extra = FORK6_NOTE if fork == "6" else FORK4_NOTE if fork == "4" else ""
        (folder / f"FORK{fork}.md").write_text(fork_md(fork, rows, verdict, noise, n_all, extra))
        summary.append(f"fork {fork}: {decision_text(verdict)}")
        log(f"fork {fork}: {verdict}")
    print("\n".join(summary))
    return 0


def cmd_compare(a):
    m = re.search(r"fork(\d+)", str(Path(a.out).parent.name))
    fork = a.fork or (m.group(1) if m else "")
    if not fork:
        raise SystemExit("--fork is needed when the output folder is not fork<n>")
    rows, verdict = compare(read_tsv(a.default), read_tsv(a.arm), fork, a.arm_name or Path(a.arm).stem,
                            a.set, a.n_boot)
    write_tsv(a.out, ARM_COLS, rows)
    print(f"fork {fork}: {decision_text(verdict)}")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="tools.t434.arms", description=__doc__.split("\n")[0])
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("score")
    p.add_argument("--task-id", type=int, required=True)
    p.add_argument("--targets", required=True)
    p.add_argument("--store", required=True)
    p.add_argument("--run", default="base_mm_nd_trainonly")
    p.add_argument("--ensemble", default="arithmetic")
    p.add_argument("--seeds", default="", help="comma list: also score each seed's core")
    p.add_argument("--tables", required=True)
    p.add_argument("--truth-cache", required=True)
    p.add_argument("--avg-ctl", required=True)
    p.add_argument("--pavg-root", required=True)
    p.add_argument("--chroms", default=",".join(CHROMS))
    p.add_argument("--out", required=True)
    p.set_defaults(fn=cmd_score)
    p = sp.add_parser("collect")
    p.add_argument("--grid", required=True)
    p.add_argument("--root", required=True, help="cruxvault/results/t434/arms")
    p.add_argument("--n-boot", type=int, default=N_BOOT)
    p.set_defaults(fn=cmd_collect)
    p = sp.add_parser("compare")
    p.add_argument("--default", required=True)
    p.add_argument("--arm", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--fork", default="")
    p.add_argument("--arm-name", default="")
    p.add_argument("--set", default=SET_LABEL)
    p.add_argument("--n-boot", type=int, default=N_BOOT)
    p.set_defaults(fn=cmd_compare)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
