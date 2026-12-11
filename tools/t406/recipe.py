"""t406 E2: Max's sprint-27 recipe (cap, requested processing, shrink) ported to miniCANDI.

Max's recipe (cruxvault/presentations/max-sprint27-eic-recipe/source/report.md, section 2; his code
scripts/offline/ceiling_cal.py, fit_val.py, scripts/exact/exact_track.py):
  (1) cap      core value v -> min(v, c); c per assay = the LARGEST ceiling of CEILS whose mean r^2 over
               the assay's held-out libraries is within TOL of the best ceiling's (inf = "no cap")
  (2) render   at the requested processing (the target experiment's own processing record)
  (3) shrink   prediction = m + rho (rendering - m); m = the rendering's mean over the scored bins,
               rho = mean over the mark group's validation libraries of max(r, 0) of the uncapped
               rendering (fit_val.py; not refitted after the cap, recipe_src.py)

Mapping onto our pipeline (RECIPE.md, "Mapping"):
  core value   the NB mean mu of the predicted extension counts as a fold over its own genome-wide mean,
               v = mu / mean(mu); the cap writes min(mu, c * mean(mu)) before the frozen conversion
  requested    the target's own encoded C' row (all 11 columns, as predict.py feeds it) for the count
               pass, and the conversion at the target's own depth_reads, read_length and ext.tsv extsize;
               lambda from the fair protocol's predicted control (class-typical C', 50 M reads; the
               conversion rescales it by depth / control_depth), so only the processing changes
  shrink       on the raw -log10 p track, over the scorer's bins (analytic from r, s and the offset)

Subcommands
  cov      (python3 stdlib) --fair-cov F --tables T --out O : the requested covariates TSV (a copy of
           the fair rows with depth_reads, read_length, extsize and frag_len of the target itself)
  predict  (kit venv) --kit K --run R --tables T --evalset E --split val --out O (--task-id i |
           --track C##M##) [--chroms chr21] : the count pass at the target's own C' (no control pass)
  compare-counts --a A.h5 --b B.h5 --chroms chr21 : max |a - b| of group mu (the smoke's check)
  grid     (scorer env) --set S --track T --fair-raw R --fair-pred P --fair-cov F --req-pred Q
           --req-cov G --truth-cache C --scorer S --tmp D --out row.tsv : one row per rendering and
           ceiling with the moments the recipe needs; checks the fair reconversion and the shrink
  collect  (laptop) --grid-dir D --members M --sparse-tracks T --out O : fits, the PE fold test, the
           leave-one-cell-type-out cross-fit on sparse validation, tables and RECIPE.md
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

CEILS = (5.0, 10.0, 20.0, 40.0, 80.0, 160.0, 320.0, 640.0, 1280.0, math.inf)   # ceiling_cal.py
TOL = 0.005                                                                      # ceiling_cal.py
MIN_FIT = 2                     # an assay with fewer sparse fit targets gets no cap
EPS = 1e-6                      # score_ext convert, plug_in
SHRINK_CHECK_SLOPE = 0.5
GROUPS = {"sharp active": ("H3K4me3", "H3K27ac", "H3K4me2", "H3K9ac"),          # olib.GROUPS
          "broad active": ("H3K4me1", "H3K36me3", "H3K79me2", "H3K79me1", "H4K20me1"),
          "repressive": ("H3K27me3", "H3K9me3"),
          "accessibility": ("DNase-seq", "ATAC-seq", "H3K4me3", "H3K27ac", "H3K4me2", "H3K9ac")}
TARGET_GROUP = {"H3K4me3": "sharp active", "H3K27ac": "sharp active", "H3K4me2": "sharp active",
                "H3K9ac": "sharp active", "H3K4me1": "broad active", "H3K36me3": "broad active",
                "H3K79me2": "broad active", "H3K79me1": "broad active", "H4K20me1": "broad active",
                "H3K27me3": "repressive", "H3K9me3": "repressive", "DNase-seq": "accessibility",
                "ATAC-seq": "accessibility"}
CLASS_GROUP = {"narrow_histone": "sharp active", "broad_histone": "broad active",
               "accessibility_dnase": "accessibility", "accessibility_atac": "accessibility"}
GRID_COLS = ("set", "track", "assay", "assay_class", "rendering", "ceiling", "n", "mean_x", "mean_y",
             "var_x", "var_y", "cov_xy", "r", "s", "offset", "mse", "r2_raw", "core_mean",
             "bins_capped_per_million", "check_reconvert_maxabs", "check_shrink_mse_rel",
             "check_shrink_r_abs")
K_SCALE = 4.0                   # the broad-mark scale arm (added after the first slip)
K_REND = f"requested_k{K_SCALE:g}"
K_ARM = f"recipe_k{K_SCALE:g}"
FS_ARM = "fair_shrink"            # added after the recipe result (review, 2026-12-10)
ARMS = ("fair", FS_ARM, "requested", "requested_shrink", "recipe", K_ARM)
PT_COLS = ("set", "track", "cell", "assay", "assay_class", "group", "arm", "ceiling", "slope", "r",
           "s", "offset", "r2_raw", "attainable", "lost_height", "mse")
EFF_COLS = ("set", "candidate", "reference", "group_kind", "group", "n", "measure", "stat", "value",
            "boot_lo", "boot_hi")
MIN_INTERVAL_N = 5


def log(msg):
    print(f"[recipe] {msg}", file=sys.stderr, flush=True)


def _g(v) -> str:
    if v is None:
        return ""
    if isinstance(v, float):
        if math.isnan(v):
            return ""
        return "inf" if math.isinf(v) else f"{v:.10g}"
    return str(v)


def read_tsv(path) -> list[dict]:
    with open(path) as fh:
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


def ceil_of(s) -> float:
    return math.inf if str(s) in ("inf", "", "None") else float(s)


# ---------------------------------------------------------------------------- pure recipe math
def mark_group(assay: str, assay_class: str) -> str:
    """The mark group a target is shrunk with: Max's assignment, else by our assay class."""
    return TARGET_GROUP.get(assay) or CLASS_GROUP[assay_class]


def group_members(assay: str, assay_class: str) -> set:
    """Every group whose rho a fit track of this assay enters (accessibility borrows sharp marks)."""
    listed = {g for g, a in GROUPS.items() if assay in a}
    return listed or {CLASS_GROUP[assay_class]}


def moments(x, y) -> dict:
    """n, means, population variances and covariance, r, s = sd_x / sd_y, offset = (mx - my)^2 /
    var_y, mse and raw R^2 = 1 - mse / var_y of prediction x against truth y (float64)."""
    import numpy as np
    x = np.asarray(x, np.float64)
    y = np.asarray(y, np.float64)
    mx, my = float(x.mean()), float(y.mean())
    dx, dy = x - mx, y - my
    vx, vy = float(np.dot(dx, dx) / x.size), float(np.dot(dy, dy) / y.size)
    cxy = float(np.dot(dx, dy) / x.size)
    d = y - x
    mse = float(np.dot(d, d) / x.size)
    r = cxy / math.sqrt(vx * vy) if vx > 0 and vy > 0 else float("nan")
    return {"n": int(x.size), "mean_x": mx, "mean_y": my, "var_x": vx, "var_y": vy, "cov_xy": cxy,
            "r": r, "s": math.sqrt(vx / vy), "offset": (mx - my) ** 2 / vy, "mse": mse,
            "r2_raw": 1.0 - mse / vy}


def shrunk(m: dict, slope: float) -> dict:
    """Measures of m_x + slope (x - m_x) from the moments of x (Max: 2 b r s - b^2 s^2 - offset).
    r is unchanged; the height ratio becomes slope * s."""
    r, s, off = m["r"], m["s"], m["offset"]
    r2 = 2 * slope * r * s - slope * slope * s * s - off
    se = slope * s
    return {"r": r, "s": se, "offset": off, "r2_raw": r2, "attainable": r * r,
            "lost_height": (se - r) ** 2, "mse": m["var_y"] * (1.0 - r2)}


def fit_ceilings(rows: list[dict], tol=TOL, min_n=MIN_FIT) -> dict:
    """{assay: {"ceiling", "n", "best_ceiling", "best_mean_r2", "mean_r2", "reason"}} by Max's rule on
    requested-rendering grid rows (one row per track and ceiling)."""
    by = {}
    for r in rows:
        if r["rendering"] != "requested":
            continue
        by.setdefault(r["assay"], {}).setdefault(r["track"], {})[ceil_of(r["ceiling"])] = float(r["r"])
    out = {}
    for assay, tr in sorted(by.items()):
        full = {t: d for t, d in tr.items() if all(c in d for c in CEILS)}
        n = len(full)
        if n < min_n:
            out[assay] = {"ceiling": math.inf, "n": n, "best_ceiling": "", "best_mean_r2": "",
                          "mean_r2": "", "reason": f"fewer than {min_n} fit targets"}
            continue
        m = {c: sum(d[c] ** 2 for d in full.values()) / n for c in CEILS}
        best_c = max(CEILS, key=lambda c: (m[c], c))
        cstar = max(c for c in CEILS if m[c] >= m[best_c] - tol)
        out[assay] = {"ceiling": cstar, "n": n, "best_ceiling": best_c, "best_mean_r2": m[best_c],
                      "mean_r2": m[cstar], "reason": "rule" if math.isfinite(cstar) else "no ceiling helps"}
    return out


def fit_rho(rows: list[dict], rendering="requested") -> dict:
    """{group: {"rho", "n", "min", "max"}}: mean over the group's fit tracks of max(r, 0) of the uncapped
    `rendering` (fit_val.py; the requested rendering, or the scaled one of the k arm)."""
    acc = {}
    for r in rows:
        if r["rendering"] != rendering or not math.isinf(ceil_of(r["ceiling"])):
            continue
        for g in group_members(r["assay"], r["assay_class"]):
            acc.setdefault(g, []).append(max(float(r["r"]), 0.0))
    return {g: {"rho": sum(v) / len(v), "n": len(v), "min": min(v), "max": max(v)}
            for g, v in sorted(acc.items())}


def arm_rows(grid: list[dict], ceilings: dict, rho: dict, set_: str, cells: dict) -> list[dict]:
    """Per target, the four arms (fair; requested; requested + shrink; requested + cap + shrink)."""
    idx = {}
    for r in grid:
        idx[(r["track"], r["rendering"], ceil_of(r["ceiling"]))] = r
    out = []
    for t in sorted({r["track"] for r in grid}):
        base = idx.get((t, "fair", math.inf))
        req = idx.get((t, "requested", math.inf))
        if base is None or req is None:
            continue
        assay, cls = req["assay"], req["assay_class"]
        g = mark_group(assay, cls)
        c = ceilings.get(assay, {}).get("ceiling", math.inf)
        rh = rho[g]["rho"] if g in rho else 1.0
        cap = idx.get((t, "requested", c))
        for arm, src, slope, ceil in (("fair", base, 1.0, math.inf), ("requested", req, 1.0, math.inf),
                                      ("requested_shrink", req, rh, math.inf),
                                      ("recipe", cap, rh, c)):
            if src is None:
                continue
            m = {k: float(src[k]) for k in ("r", "s", "offset", "var_y")}
            out.append({"set": set_, "track": t, "cell": cells.get(t, t[:3]), "assay": assay,
                        "assay_class": cls, "group": g, "arm": arm, "ceiling": ceil, "slope": slope,
                        **shrunk(m, slope)})
    return out


def k_arm_rows(grid: list[dict], ceilings: dict, rho_k: dict, pt: list[dict]) -> list[dict]:
    """The scale arm: broad histone targets take the scaled requested rendering at the recipe's ceiling,
    shrunk by the scaled rendering's own rho; every other target keeps its recipe row."""
    idx = {(r["track"], r["rendering"], ceil_of(r["ceiling"])): r for r in grid}
    out = []
    for r in pt:
        if r["arm"] != "recipe":
            continue
        q = dict(r, arm=K_ARM)
        if r["assay_class"] == "broad_histone":
            c = ceilings.get(r["assay"], {}).get("ceiling", math.inf)
            src = idx.get((r["track"], K_REND, c))
            if src is None:
                continue
            rh = rho_k[r["group"]]["rho"] if r["group"] in rho_k else 1.0
            m = {k: float(src[k]) for k in ("r", "s", "offset", "var_y")}
            q.update(ceiling=c, slope=rh, **shrunk(m, rh))
        out.append(q)
    return out


def fair_shrink_rows(grid: list[dict], rho_f: dict, pt: list[dict]) -> list[dict]:
    """The fair rendering (ceiling inf) shrunk as m + rho (x - m), rho refit on fair sparse rows."""
    idx = {(r["track"], r["rendering"], ceil_of(r["ceiling"])): r for r in grid}
    out = []
    for r in pt:
        if r["arm"] != "fair":
            continue
        src = idx[(r["track"], "fair", math.inf)]
        rh = rho_f[r["group"]]["rho"] if r["group"] in rho_f else 1.0
        m = {k: float(src[k]) for k in ("r", "s", "offset", "var_y")}
        out.append(dict(r, arm=FS_ARM, ceiling=math.inf, slope=rh, **shrunk(m, rh)))
    return out


def boot_mean(delta, n_boot=10_000, seed=0) -> tuple:
    """(mean, 2.5 %, 97.5 %) of the means of resampled tracks: common.paired_bootstrap's draws."""
    import numpy as np
    d = np.asarray(delta, np.float64)
    d = d[~np.isnan(d)]
    rng = np.random.default_rng(seed)
    means = np.mean(d[rng.integers(0, d.shape[0], size=(n_boot, d.shape[0]))], axis=1)
    lo, hi = np.percentile(means, [2.5, 97.5])
    return float(np.mean(d)), float(lo), float(hi)


def effects(pt: list[dict], set_: str, pairs, kinds=("all", "assay_class")) -> list[dict]:
    """Paired effects of candidate - reference arms: mean raw R^2 (mean bootstrap), median gwcorr and
    median mse (common.paired_bootstrap), plus the arms' own means of the decomposition."""
    from tools.t406.common import paired_bootstrap
    key = {(r["track"], r["arm"]): r for r in pt if r["set"] == set_}
    tracks = sorted({r["track"] for r in pt if r["set"] == set_})
    out = []
    for cand, ref in pairs:
        both = [t for t in tracks if (t, cand) in key and (t, ref) in key]
        for kind in kinds:
            groups = {"all": both} if kind == "all" else {}
            if kind != "all":
                for t in both:
                    groups.setdefault(key[(t, cand)][kind], []).append(t)
            for grp, ts in sorted(groups.items()):
                n = len(ts)
                for meas, stat in (("r2_raw", "mean"), ("r", "median"), ("mse", "median")):
                    d = [float(key[(t, cand)][meas]) - float(key[(t, ref)][meas]) for t in ts]
                    if n >= MIN_INTERVAL_N:
                        v, lo, hi = (boot_mean(d) if stat == "mean" else paired_bootstrap(d))
                    else:
                        import statistics
                        v = statistics.fmean(d) if stat == "mean" else statistics.median(d)
                        lo = hi = None
                    out.append({"set": set_, "candidate": cand, "reference": ref, "group_kind": kind,
                                "group": grp, "n": n, "measure": "gwcorr" if meas == "r" else meas,
                                "stat": stat, "value": v, "boot_lo": lo, "boot_hi": hi})
    return out


def arm_means(pt: list[dict], set_: str) -> list[dict]:
    import statistics
    out = []
    for arm in ARMS:
        rs = [r for r in pt if r["set"] == set_ and r["arm"] == arm]
        if not rs:
            continue
        for kind in ("all", "assay_class"):
            grp = {"all": rs} if kind == "all" else {}
            if kind != "all":
                for r in rs:
                    grp.setdefault(r["assay_class"], []).append(r)
            for g, x in sorted(grp.items()):
                out.append({"set": set_, "arm": arm, "group_kind": kind, "group": g, "n": len(x),
                            "mean_r2_raw": statistics.fmean(float(r["r2_raw"]) for r in x),
                            "mean_attainable": statistics.fmean(float(r["attainable"]) for r in x),
                            "mean_lost_height": statistics.fmean(float(r["lost_height"]) for r in x),
                            "mean_offset": statistics.fmean(float(r["offset"]) for r in x),
                            "median_gwcorr": statistics.median(float(r["r"]) for r in x),
                            "median_mse": statistics.median(float(r["mse"]) for r in x)})
    return out


def gate(eff: list[dict], set_="pefold", cand="recipe") -> dict:
    """The fixed gate: mean raw R^2 gain over fair with lo > 0 AND median gwcorr delta lo >= -0.005."""
    def get(meas):
        return next(e for e in eff if e["set"] == set_ and e["candidate"] == cand
                    and e["reference"] == "fair" and e["group_kind"] == "all" and e["measure"] == meas)
    a, b = get("r2_raw"), get("gwcorr")
    pa = a["boot_lo"] is not None and a["boot_lo"] > 0
    pb = b["boot_lo"] is not None and b["boot_lo"] >= -0.005
    return {"r2_gain": a, "gwcorr_delta": b, "pass_r2": pa, "pass_gwcorr": pb,
            "verdict": "pass" if (pa and pb) else "fail"}


# ---------------------------------------------------------------------------- cov (stdlib)
def requested_cov(fair_rows: list[dict], meas: dict, ext: dict) -> list[dict]:
    out = []
    for f in fair_rows:
        m = meas[f["measurement_id"]]
        r = dict(f)
        r["depth_reads"] = m["depth_reads"]
        r["read_length"] = m["read_length"]
        if f["route"] == "chip":
            e = ext[f["measurement_id"]]["extsize"]
            r["extsize"] = r["frag_len"] = e
        r["frag_len_source"] = "requested_own"
        out.append(r)
    return out


def cmd_cov(a):
    fair = read_tsv(a.fair_cov)
    meas = {r["measurement_id"]: r for r in read_tsv(Path(a.tables) / "measurements.tsv")}
    ext = {r["measurement_id"]: r for r in read_tsv(Path(a.tables) / "ext.tsv")}
    rows = requested_cov(fair, meas, ext)
    write_tsv(a.out, list(fair[0].keys()) if "frag_len_source" in fair[0]
              else list(fair[0].keys()) + ["frag_len_source"], rows)
    log(f"wrote {a.out}: {len(rows)} rows")
    return 0


# ---------------------------------------------------------------------------- predict (kit venv)
def cmd_predict(a):
    from tools.t406 import fair_protocol as FP
    out = Path(a.out)
    p = FP.fair_class(a.kit)(a.run, a.tables, a.evalset, split=a.split, allow_blind=False,
                             freeze=None, out=out, device="cpu",
                             chroms=a.chroms.split(",") if a.chroms else None,
                             repeat_blind_reason=None, log=log)
    jobs = sorted(p.jobs, key=lambda j: j["track"])
    job = jobs[a.task_id] if a.track is None else next(j for j in jobs if j["track"] == a.track)
    done = out / "done" / f"{job['track']}.json"
    if done.is_file():
        log(f"skip: {done} exists")
        return 0
    t0 = time.time()
    row = p.ds.rows[job["target"]]
    own = [float(x) for x in p.ds.encoder.c_out(row)]
    log(f"{job['track']} requested C' (own) {own}")
    counts = {"mu": {}, "n": {}}
    fed = None
    for c in p.chroms:
        tc = time.time()
        n, mu, _, f = p.predict_fair(job, c, {}, False)
        fed = fed or f
        counts["mu"][c], counts["n"][c] = FP._f16(mu), FP._f16(n)
        log(f"{job['track']} {c}: {p.ds.n_bins[c]} bins, 1 pass in {time.time() - tc:.1f} s")
    if any(abs(x - y) > 1e-4 for x, y in zip(own, fed)):
        raise SystemExit(f"{job['track']}: fed C' {fed} differs from the own row {own}")
    dst = out / "counts" / f"{job['track']}.h5"
    tmp = dst.with_name(dst.name + ".part")
    FP._write_h5(tmp, job, counts)
    os.replace(tmp, dst)
    done.parent.mkdir(parents=True, exist_ok=True)
    done.write_text(json.dumps({"track": job["track"], "measurement_id": job["target"],
                                "chroms": p.chroms, "own": own, "fed": fed,
                                "seconds": time.time() - t0}) + "\n")
    log(f"{job['track']} done in {time.time() - t0:.0f} s")
    return 0


def cmd_compare_counts(a):
    import h5py
    import numpy as np
    worst = wrel = 0.0
    with h5py.File(a.a, "r") as fa, h5py.File(a.b, "r") as fb:
        for c in a.chroms.split(","):
            x = fa["mu"][c][:].astype(np.float64)
            y = fb["mu"][c][:].astype(np.float64)
            if x.shape != y.shape:
                raise SystemExit(f"{c}: shapes {x.shape} vs {y.shape}")
            d = np.abs(x - y)
            worst = max(worst, float(d.max()))
            wrel = max(wrel, float(np.max(d / np.maximum(np.abs(y), 1.0))))
            print(f"compare {c}: {x.size} bins, max |a - b| {d.max():.6g}, mean a {x.mean():.6g}, "
                  f"mean b {y.mean():.6g}, corr {np.corrcoef(x, y)[0, 1]:.8f}")
    print(f"COMPARE_MAXABS {worst:.6g}")
    print(f"COMPARE_MAXREL {wrel:.6g}")
    return 0


# ---------------------------------------------------------------------------- grid (scorer env)
def _convert(scorer, pred_dir, cov, out):
    sys.path.insert(0, str(Path(scorer) / "tools" / "t399"))
    import score_ext  # noqa: F401  (patches score_entry.convert with the extended route)
    score_ext.SE.convert(str(pred_dir), cov, Path(out), "plug_in", EPS)


def _capped_h5(src_h5, dst_h5, ceiling_abs, chroms):
    """A copy of counts group mu with min(mu, ceiling_abs); returns the capped bin count."""
    import h5py
    import numpy as np
    n = 0
    dst_h5.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(src_h5, "r") as f, h5py.File(dst_h5, "w") as g:
        grp = g.create_group("mu")
        for c in chroms:
            x = f["mu"][c][:]
            n += int(np.count_nonzero(x.astype(np.float64) > ceiling_abs))
            grp.create_dataset(c, data=np.minimum(x.astype(np.float64), ceiling_abs).astype(x.dtype))
    return n


def _scaled_h5(src_h5, dst_h5, ceiling_abs, chroms, k):
    """A float32 copy of group mu holding k (min(mu, ceiling_abs) + EPS) - EPS, so that the frozen
    convert's own + EPS gives k (mu + EPS), corrfix.py arm 1's input; returns the capped bin count."""
    import h5py
    import numpy as np
    n = 0
    dst_h5.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(src_h5, "r") as f, h5py.File(dst_h5, "w") as g:
        grp = g.create_group("mu")
        for c in chroms:
            x = f["mu"][c][:].astype(np.float64)
            n += int(np.count_nonzero(x > ceiling_abs))
            grp.create_dataset(c, data=(k * (np.minimum(x, ceiling_abs) + EPS) - EPS).astype(np.float32))
    return n


def grid_scaled(a, C, meta, score, tmp) -> list[dict]:
    """The extra arm added after the first slip: the conversion of k (mu + EPS) (corrfix.py arm 1),
    on the fair counts (a check against corrfix's table) and on the requested counts at every
    ceiling (renderings fair_k<k> and requested_k<k>)."""
    import h5py
    import numpy as np
    k = float(a.scale)
    tag = f"k{k:g}"
    rows = []
    for rend, pred0, cov in (("fair", a.fair_pred, a.fair_cov), ("requested", a.req_pred, a.req_cov)):
        covr = next(r for r in read_tsv(cov) if r["track"] == a.track)
        src = Path(pred0) / "counts" / f"{a.track}.h5"
        with h5py.File(src, "r") as f:
            chroms = [c for c in C.CHROMS23 if c in f["mu"]]
            tot = sum(float(f["mu"][c][:].astype(np.float64).sum()) for c in chroms)
            nb = sum(int(f["mu"][c].shape[0]) for c in chroms)
        core_mean = tot / nb
        for c in (CEILS if rend == "requested" else (math.inf,)):
            pred = tmp / f"{rend}_{tag}_{_g(c)}"
            ncap = _scaled_h5(src, pred / "counts" / f"{a.track}.h5", c * core_mean, chroms, k)
            out = tmp / f"{rend}_{tag}_{_g(c)}.npy"
            _convert(a.scorer, pred, covr, out)
            x, y = score(out)
            m = moments(x, y)
            m.update(core_mean=core_mean, bins_capped_per_million=1e6 * ncap / nb)
            rows.append({**meta, "rendering": f"{rend}_{tag}", "ceiling": c, **m})
            log(f"{rend}_{tag} ceiling {_g(c)}: r {m['r']:.4f} s {m['s']:.3f} r2 {m['r2_raw']:.4f}")
            for p in (out, Path(str(out) + ".json"), pred / "counts" / f"{a.track}.h5"):
                p.unlink(missing_ok=True)
    return rows


def cmd_grid(a):
    import numpy as np
    from tools.t406 import common as C
    if float(a.scale) != 1.0:
        meta = {"set": a.set, "track": a.track, "assay": a.assay, "assay_class": a.assay_class}
        bl = C.blacklist()
        truth = C.load_truth(a.truth_cache, a.track)
        tmp = Path(a.tmp)
        tmp.mkdir(parents=True, exist_ok=True)
        rows = grid_scaled(a, C, meta, lambda pth: C.scorer_bins(C.load_signal(pth), truth, bl=bl), tmp)
        write_tsv(a.out, GRID_COLS, rows)
        log(f"wrote {a.out}: {len(rows)} rows")
        return 0
    cov_f = next(r for r in read_tsv(a.fair_cov) if r["track"] == a.track)
    cov_q = next(r for r in read_tsv(a.req_cov) if r["track"] == a.track)
    meta = {"set": a.set, "track": a.track, "assay": a.assay, "assay_class": a.assay_class}
    bl = C.blacklist()
    truth = C.load_truth(a.truth_cache, a.track)
    rows = []
    tmp = Path(a.tmp)
    tmp.mkdir(parents=True, exist_ok=True)

    def score(raw_path):
        x, y = C.scorer_bins(C.load_signal(raw_path), truth, bl=bl)
        return x, y

    # fair: the stored raw track, and a reconversion of its counts as a check of the route
    x, y = score(a.fair_raw)
    m = moments(x, y)
    rec = tmp / "fair_reconv.npy"
    _convert(a.scorer, a.fair_pred, cov_f, rec)
    xr, _ = score(rec)
    m["check_reconvert_maxabs"] = float(np.max(np.abs(xr - x)))
    rows.append({**meta, "rendering": "fair", "ceiling": math.inf, **m})
    log(f"fair r {m['r']:.4f} r2 {m['r2_raw']:.4f}; reconversion max |diff| "
        f"{m['check_reconvert_maxabs']:.3g}")
    del xr
    # requested: the grid of ceilings on the core value mu / mean(mu)
    src = Path(a.req_pred) / "counts" / f"{a.track}.h5"
    import h5py
    with h5py.File(src, "r") as f:
        chroms = [c for c in C.CHROMS23 if c in f["mu"]]
        tot = sum(float(f["mu"][c][:].astype(np.float64).sum()) for c in chroms)
        nb = sum(int(f["mu"][c].shape[0]) for c in chroms)
    core_mean = tot / nb
    for c in CEILS:
        if math.isinf(c):
            pred, ncap = Path(a.req_pred), 0
        else:
            pred = tmp / f"cap{int(c)}"
            ncap = _capped_h5(src, pred / "counts" / f"{a.track}.h5", c * core_mean, chroms)
        out = tmp / f"req_{_g(c)}.npy"
        _convert(a.scorer, pred, cov_q, out)
        x, y = score(out)
        m = moments(x, y)
        m.update(core_mean=core_mean, bins_capped_per_million=1e6 * ncap / nb)
        if math.isinf(c):           # second method for the shrink: materialize one slope
            xs = m["mean_x"] + SHRINK_CHECK_SLOPE * (x - m["mean_x"])
            d = moments(xs, y)
            an = shrunk(m, SHRINK_CHECK_SLOPE)
            m["check_shrink_mse_rel"] = abs(d["mse"] - an["mse"]) / an["mse"]
            m["check_shrink_r_abs"] = abs(d["r"] - m["r"])
        rows.append({**meta, "rendering": "requested", "ceiling": c, **m})
        log(f"requested ceiling {_g(c)}: r {m['r']:.4f} s {m['s']:.3f} r2 {m['r2_raw']:.4f} "
            f"capped/M {m['bins_capped_per_million']:.1f}")
        for p in (out, Path(str(out) + ".json")):
            p.unlink(missing_ok=True)
        if not math.isinf(c):
            (pred / "counts" / f"{a.track}.h5").unlink(missing_ok=True)
    write_tsv(a.out, GRID_COLS, rows)
    log(f"wrote {a.out}: {len(rows)} rows")
    return 0


# ---------------------------------------------------------------------------- collect (laptop)
def _ci(e, nd=3):
    if e is None:
        return "n/a"
    if e["boot_lo"] in (None, ""):
        return f"{float(e['value']):+.{nd}f} (n {e['n']}, no interval)"
    return f"{float(e['value']):+.{nd}f} [{float(e['boot_lo']):+.{nd}f}, {float(e['boot_hi']):+.{nd}f}] (n {e['n']})"


def loco(grid_sparse: list[dict], cells: dict) -> tuple:
    """Leave-one-cell-type-out: for each cell, fit on the other cells' sparse targets, apply to its own."""
    pt, fits = [], []
    for cell in sorted({cells[r["track"]] for r in grid_sparse}):
        fit = [r for r in grid_sparse if cells[r["track"]] != cell]
        test = [r for r in grid_sparse if cells[r["track"]] == cell]
        ce, rh = fit_ceilings(fit), fit_rho(fit)
        a_ = arm_rows(test, ce, rh, "sparse_loco", cells)
        pt += (a_ + k_arm_rows(test, ce, fit_rho(fit, K_REND), a_)
               + fair_shrink_rows(test, fit_rho(fit, "fair"), a_))
        for t in sorted({r["track"] for r in test}):
            a = next(r for r in test if r["track"] == t)
            g = mark_group(a["assay"], a["assay_class"])
            fits.append({"cell": cell, "track": t, "assay": a["assay"],
                         "ceiling": ce.get(a["assay"], {}).get("ceiling", math.inf),
                         "group": g, "rho": rh.get(g, {}).get("rho", 1.0)})
    return pt, fits


PAIRS = (("requested", "fair"), ("requested_shrink", "fair"), ("recipe", "fair"),
         ("requested_shrink", "requested"), ("recipe", "requested_shrink"),
         (K_ARM, "fair"), (K_ARM, "recipe"), (FS_ARM, "fair"), ("recipe", FS_ARM))


def cmd_collect(a):
    gd = Path(a.grid_dir)
    grid = [r for p in sorted(gd.glob("*.tsv")) for r in read_tsv(p)]
    gs = [r for r in grid if r["set"] == "sparse"]
    gp = [r for r in grid if r["set"] == "pefold"]
    cells = {r["track"]: r["cell"] for r in read_tsv(a.members)}
    cells.update({r["track"]: r["cell"] for r in read_tsv(a.sparse_tracks)})
    out = Path(a.out)
    write_tsv(out / "grid_sparse.tsv", GRID_COLS, gs)
    write_tsv(out / "grid_pefold.tsv", GRID_COLS, gp)
    fold = {r["track"] for r in gp}
    gs_fit = [r for r in gs if r["track"] not in fold]       # no PE fold track in the fold-gated fits
    overlap = sorted({r["track"] for r in gs} & fold)
    ce, rh = fit_ceilings(gs_fit), fit_rho(gs_fit)
    write_tsv(out / "fit_ceilings.tsv", ("assay", "n", "ceiling", "best_ceiling", "best_mean_r2",
                                         "mean_r2", "reason"),
              [{"assay": k, **v} for k, v in ce.items()])
    write_tsv(out / "fit_rho.tsv", ("group", "n", "rho", "min", "max"),
              [{"group": k, **v} for k, v in rh.items()])
    rk = fit_rho(gs_fit, K_REND)
    rf = fit_rho(gs_fit, "fair")
    write_tsv(out / "fit_rho_fair.tsv", ("group", "n", "rho", "min", "max"),
              [{"group": k, **v} for k, v in rf.items()])
    write_tsv(out / "fit_rho_k4.tsv", ("group", "n", "rho", "min", "max"),
              [{"group": k, **v} for k, v in rk.items()])
    pt = arm_rows(gp, ce, rh, "pefold", cells)
    pt += k_arm_rows(gp, ce, rk, pt) + fair_shrink_rows(gp, rf, pt)
    lpt, lfits = loco(gs, cells)
    pt += lpt
    write_tsv(out / "loco_fits.tsv", ("cell", "track", "assay", "ceiling", "group", "rho"), lfits)
    write_tsv(out / "recipe_per_target.tsv", PT_COLS, pt)
    eff = []
    for s in ("pefold", "sparse_loco"):
        eff += effects(pt, s, PAIRS)
    write_tsv(out / "recipe_effects.tsv", EFF_COLS, eff)
    means = arm_means(pt, "pefold") + arm_means(pt, "sparse_loco")
    write_tsv(out / "recipe_arms.tsv", ("set", "arm", "group_kind", "group", "n", "mean_r2_raw",
                                        "mean_attainable", "mean_lost_height", "mean_offset",
                                        "median_gwcorr", "median_mse"), means)
    n_p = len({r["track"] for r in pt if r["set"] == "pefold"})
    summ = []
    if n_p == a.expected_pefold:
        g = gate(eff, "pefold")
        gl = gate(eff, "sparse_loco")
        summ += [{"key": "gate_pefold", "value": g["verdict"]},
                 {"key": "gate_pefold_r2_gain_lo_gt_0", "value": "yes" if g["pass_r2"] else "no"},
                 {"key": "gate_pefold_gwcorr_lo_ge_-0.005", "value": "yes" if g["pass_gwcorr"] else "no"},
                 {"key": "same_rule_sparse_loco", "value": gl["verdict"]}]
        gf, gfl = gate(eff, "pefold", FS_ARM), gate(eff, "sparse_loco", FS_ARM)
        summ += [{"key": "gate_pefold_fair_shrink", "value": gf["verdict"]},
                 {"key": "gate_pefold_fair_shrink_r2_gain_lo_gt_0", "value": "yes" if gf["pass_r2"] else "no"},
                 {"key": "gate_pefold_fair_shrink_gwcorr_lo_ge_-0.005",
                  "value": "yes" if gf["pass_gwcorr"] else "no"},
                 {"key": "same_rule_sparse_loco_fair_shrink", "value": gfl["verdict"]}]
        if any(r["arm"] == K_ARM for r in pt if r["set"] == "pefold"):
            gk, gkl = gate(eff, "pefold", K_ARM), gate(eff, "sparse_loco", K_ARM)
            summ += [{"key": "gate_pefold_k4_arm", "value": gk["verdict"]},
                     {"key": "gate_pefold_k4_arm_r2_gain_lo_gt_0", "value": "yes" if gk["pass_r2"] else "no"},
                     {"key": "gate_pefold_k4_arm_gwcorr_lo_ge_-0.005",
                      "value": "yes" if gk["pass_gwcorr"] else "no"},
                     {"key": "same_rule_sparse_loco_k4_arm_in_sample_k", "value": gkl["verdict"]}]
    else:
        summ.append({"key": "gate_pefold", "value": f"incomplete ({n_p} of {a.expected_pefold})"})
    checks = check_rows(grid, a.sparse_tracks, a.sparse_fair_ref, a.pefold_ref, a.req_cov_sparse)
    summ.append({"key": "fit_targets_sparse", "value": f"{len({r['track'] for r in gs_fit})} "
                 f"(dropped PE fold tracks: {','.join(overlap) or 'none'})"})
    summ += checks
    write_tsv(out / "recipe_summary.tsv", ("key", "value"), summ)
    (out / "RECIPE.md").write_text(recipe_md(ce, rh, eff, means, summ, pt, lfits, rk, rf, overlap))
    log(f"collect: {len(gs)} sparse and {len(gp)} PE fold grid rows; {n_p} PE fold targets")
    return 0


def check_rows(grid, sparse_tracks, sparse_fair_ref, pefold_ref, req_cov_sparse) -> list[dict]:
    """Second-method checks: reconversion, shrink, our fair scoring against committed tables, and the
    requested covariates against the own-covariate sparse entry's conversion record."""
    out = []
    rc = [float(r["check_reconvert_maxabs"]) for r in grid if r["check_reconvert_maxabs"]]
    sm = [float(r["check_shrink_mse_rel"]) for r in grid if r["check_shrink_mse_rel"]]
    sr = [float(r["check_shrink_r_abs"]) for r in grid if r["check_shrink_r_abs"]]
    out.append({"key": "check_fair_reconvert_maxabs", "value": _g(max(rc)) if rc else "none"})
    out.append({"key": "check_shrink_mse_rel_max", "value": _g(max(sm)) if sm else "none"})
    out.append({"key": "check_shrink_gwcorr_abs_max", "value": _g(max(sr)) if sr else "none"})
    for key, ref, set_, col, filt in (
            ("check_sparse_fair_gwcorr_vs_fair_board_maxabs", sparse_fair_ref, "sparse", "gwcorr_fair", None),
            ("check_pefold_fair_gwcorr_vs_proxy_maxabs", pefold_ref, "pefold", "gwcorr", "official")):
        rr = {r["track"]: float(r[col]) for r in read_tsv(ref)
              if filt is None or r.get("truth_kind") == filt}
        ours = {r["track"]: float(r["r"]) for r in grid if r["set"] == set_ and r["rendering"] == "fair"}
        d = [abs(ours[t] - rr[t]) for t in ours if t in rr]
        out.append({"key": key, "value": f"{_g(max(d))} over {len(d)} tracks" if d else "none"})
    s1 = {r["track"]: r for r in read_tsv(sparse_tracks)}
    bad = [q["track"] for q in read_tsv(req_cov_sparse) if q["track"] in s1 and (
        float(q["depth_reads"]) != float(s1[q["track"]]["depth_reads"]) or
        float(q["extsize"]) != float(s1[q["track"]]["extsize"]))]
    out.append({"key": "check_sparse_requested_cov_vs_s1_entry",
                "value": "all equal" if not bad else "differ: " + ",".join(bad)})
    return out


def recipe_md(ce, rh, eff, means, summ, pt, lfits, rk=None, rf=None, overlap=()) -> str:
    S = {r["key"]: r["value"] for r in summ}

    def e(set_, cand, ref, meas, kind="all", grp="all"):
        for x in eff:
            if (x["set"], x["candidate"], x["reference"], x["measure"], x["group_kind"],
                    x["group"]) == (set_, cand, ref, meas, kind, grp):
                return x
        return None

    def am(set_, arm, kind="all", grp="all"):
        return next((m for m in means if (m["set"], m["arm"], m["group_kind"], m["group"]) ==
                     (set_, arm, kind, grp)), None)

    L = ["# Max's sprint-27 recipe on miniCANDI (validation data only)", "",
         "Rebuild: `bash runall.sh`. Tool: `tools/t406/recipe.py`. Jobs: `JOBS.txt`. Every number "
         "below is copied by `recipe.py collect` from a table in this folder.", "",
         "## Fairness note", "",
         "Max chose the recipe's design (the three steps, the cap rule, the shrink) with blind scores "
         "in sight (his report, section 2, \"Registration\"). Here no blind track was predicted, "
         "scored or read. Every fitted number used on the paired-end fold comes from the sparse "
         "validation targets with the fold's tracks removed, and the test is on the 14 targets of the "
         "paired-end hold-out fold. No model was trained.", "",
         "## Fit and test overlap", "",
         f"The 43 sparse targets and the 14 fold targets share {len(overlap)} tracks "
         f"({', '.join(overlap) or 'none'}). The first collect fitted on all 43, so those tracks were "
         "in both the fit and the test. The fix: every fold track is dropped from the fit set before the "
         f"ceilings and rho are fitted, so the fold-gated fits use {S.get('fit_targets_sparse')} sparse "
         "targets. The leave-one-cell-type-out cross-fit still uses all 43 sparse targets, because it "
         "tests on the sparse set only.", "",
         "## Deviations", "",
         "- Requested processing feeds the target's whole own covariate row: depth, read length, run "
         "type and deduplication, and also its lab, platform, donor and antibody ids. Max's request "
         "changes only the processing record.",
         "- The lambda stays the fair protocol's predicted control (class-typical covariates, 50 M "
         "reads), rescaled by the depth ratio in the conversion.",
         "- The ceiling rule uses mean r^2, as Max's code does.", "",
         "## Mapping of Max's steps onto our pipeline", "",
         "1. Cap. Max caps his core value (fold enrichment before deduplication) per assay. Our core "
         "value is the predicted Negative Binomial mean mu of the extension counts, taken as a fold "
         "over its own genome-wide mean, v = mu / mean(mu). The cap writes min(mu, c x mean(mu)) "
         "before the frozen count-to-p conversion. Grid and rule as in Max's `ceiling_cal.py`: "
         "c in 5, 10, ..., 1280 or none; per assay, the largest c whose mean r^2 over the fit targets "
         "is within 0.005 of the best; none if no ceiling helps. Max's code uses mean r^2; his report "
         f"says correlation. An assay with fewer than {MIN_FIT} fit targets gets no cap.",
         "2. Requested processing. The count pass uses the target's own encoded covariate row "
         "(all 11 columns, as `predict.py` feeds it), and the conversion uses the target's own "
         "`depth_reads`, `read_length` and `ext.tsv` extsize. The lambda is the fair protocol's "
         "predicted control (class-typical covariates, 50 M reads); the conversion rescales it by "
         "the depth ratio. So the step changes the processing and the target covariates, and keeps "
         "the control route of the baseline. The sparse set reuses the stored own-covariate counts "
         "of the sparse entry; the PE fold needed a new count pass with the fold-0 model.",
         "3. Shrink. prediction = m + rho (rendering - m) on the raw -log10 p track, m the "
         "rendering's mean over the scorer's bins. rho per mark group = the mean over the group's fit "
         "targets of max(r, 0) of the uncapped requested rendering (Max's `fit_val.py`), not refitted "
         "after the cap. Groups follow Max's `olib.GROUPS`; an assay not in them takes the group of its "
         "class (narrow histone: sharp active; broad histone: broad active). The shrink leaves gwcorr "
         "unchanged.", "",
         "## Fitted numbers (source: sparse validation targets without the fold tracks)", "",
         "| assay | fit targets | ceiling | best ceiling | reason |", "|---|---|---|---|---|"]
    for k, v in ce.items():
        L.append(f"| {k} | {v['n']} | {_g(v['ceiling']) if math.isfinite(v['ceiling']) else 'none'} | "
                 f"{_g(v['best_ceiling']) if v['best_ceiling'] != '' else ''} | {v['reason']} |")
    L += ["", "Source: `fit_ceilings.tsv` (curves in `grid_sparse.tsv`).", "",
          "| mark group | fit targets | rho | min | max |", "|---|---|---|---|---|"]
    for k, v in rh.items():
        L.append(f"| {k} | {v['n']} | {v['rho']:.3f} | {v['min']:.3f} | {v['max']:.3f} |")
    L += ["", "Source: `fit_rho.tsv`.", "", "## Gate (paired-end fold, 14 targets)", "",
          "Fixed before the result: the recipe passes when the mean raw R^2 gain over the fair "
          "protocol has a 95 % interval above 0 and the median gwcorr difference has its lower bound "
          "at or above -0.005.", ""]
    g1, g2 = e("pefold", "recipe", "fair", "r2_raw"), e("pefold", "recipe", "fair", "gwcorr")
    if g1 and g2:
        L += [f"- Verdict: **{S.get('gate_pefold')}**.",
              f"- Mean raw R^2 gain: {_ci(g1)}.", f"- Median gwcorr difference: {_ci(g2, 4)}.",
              f"- The same rule on the leave-one-cell-type-out cross-fit of sparse validation: "
              f"{S.get('same_rule_sparse_loco')} (gain {_ci(e('sparse_loco', 'recipe', 'fair', 'r2_raw'))}; "
              f"gwcorr {_ci(e('sparse_loco', 'recipe', 'fair', 'gwcorr'), 4)}).", ""]
    else:
        L += [f"- {S.get('gate_pefold')}", ""]
    f1, f2 = e("pefold", FS_ARM, "fair", "r2_raw"), e("pefold", FS_ARM, "fair", "gwcorr")
    if f1 and f2 and rf is not None:
        L += ["## Fair-protocol shrink arm (added after the recipe result)", "",
              "Added on 2026-12-10 at review, after the recipe's result was known. The fair-protocol "
              "rendering, with no requested processing and no cap, shrunk as m + rho (x - m). rho per "
              "mark group is the mean of max(r, 0) of the fair rendering over the group's sparse fit "
              "targets, fold tracks excluded. The gate is the recipe's. The shrink leaves gwcorr "
              "unchanged.", "",
              "| mark group | fit targets | rho (fair) | min | max |", "|---|---|---|---|---|"]
        for k, v in rf.items():
            L.append(f"| {k} | {v['n']} | {v['rho']:.3f} | {v['min']:.3f} | {v['max']:.3f} |")
        L += ["", "Source: `fit_rho_fair.tsv`.", "",
              f"- Verdict on the paired-end fold: **{S.get('gate_pefold_fair_shrink')}**.",
              f"- Mean raw R^2 gain over fair: {_ci(f1)}; median gwcorr difference: {_ci(f2, 4)}.",
              f"- Recipe against this arm: mean raw R^2 {_ci(e('pefold', 'recipe', FS_ARM, 'r2_raw'))}; "
              f"median gwcorr {_ci(e('pefold', 'recipe', FS_ARM, 'gwcorr'), 4)}.",
              f"- Sparse leave-one-cell-type-out: {S.get('same_rule_sparse_loco_fair_shrink')} (gain "
              f"{_ci(e('sparse_loco', FS_ARM, 'fair', 'r2_raw'))}; gwcorr "
              f"{_ci(e('sparse_loco', FS_ARM, 'fair', 'gwcorr'), 4)}).", ""]
    k1, k2 = e("pefold", K_ARM, "fair", "r2_raw"), e("pefold", K_ARM, "fair", "gwcorr")
    if k1 and k2 and rk is not None:
        L += ["## Broad-mark scale arm (added after the first result)", "",
              "Added on 2026-12-10, after the first slip, by the decision \"Broad-mark conversion scale "
              "joins the recipe round as a combined arm\" (`DECISIONS.md` on the working branch). On "
              "broad histone marks only, the requested counts are capped at the recipe's ceiling and "
              f"converted as k x (mu + 1e-6) with k = {K_SCALE:g} (the correlation round's scale arm, "
              "plug-in -log10 p), then shrunk with a rho refitted on the sparse targets' scaled, uncapped "
              "renderings. Narrow marks keep the recipe unchanged. It is re-scoring only. k = 4 was chosen "
              "on sparse validation (the correlation round's choice), so the sparse cross-fit below is "
              "in-sample for k, and only the paired-end fold is evidence for this arm. The gate is the "
              "recipe's.", "",
              "| mark group | fit targets | rho (scaled) | min | max |", "|---|---|---|---|---|"]
        for k, v in rk.items():
            L.append(f"| {k} | {v['n']} | {v['rho']:.3f} | {v['min']:.3f} | {v['max']:.3f} |")
        L += ["", "Source: `fit_rho_k4.tsv`.", "",
              f"- Verdict on the paired-end fold: **{S.get('gate_pefold_k4_arm')}**.",
              f"- Mean raw R^2 gain over fair: {_ci(k1)}; median gwcorr difference: {_ci(k2, 4)}.",
              f"- Against the recipe: mean raw R^2 {_ci(e('pefold', K_ARM, 'recipe', 'r2_raw'))}; "
              f"median gwcorr {_ci(e('pefold', K_ARM, 'recipe', 'gwcorr'), 4)}.",
              f"- Broad histone targets only, against fair: mean raw R^2 "
              f"{_ci(e('pefold', K_ARM, 'fair', 'r2_raw', 'assay_class', 'broad_histone'))}; median gwcorr "
              f"{_ci(e('pefold', K_ARM, 'fair', 'gwcorr', 'assay_class', 'broad_histone'), 4)}.",
              f"- Sparse cross-fit (in-sample for k): {S.get('same_rule_sparse_loco_k4_arm_in_sample_k')} "
              f"(gain {_ci(e('sparse_loco', K_ARM, 'fair', 'r2_raw'))}; gwcorr "
              f"{_ci(e('sparse_loco', K_ARM, 'fair', 'gwcorr'), 4)}).",
              "- The shrink pulls the track toward its own mean, so it does not undo the mean shift "
              "that the scale adds; the offset column of the arms table below carries that error.", ""]
    for set_, title in (("pefold", "paired-end fold"), ("sparse_loco", "sparse validation, leave one cell type out")):
        L += [f"## Arms on the {title}", "",
              "| arm | n | mean raw R^2 | attainable r^2 | lost to height | offset | median gwcorr | median MSE |",
              "|---|---|---|---|---|---|---|---|"]
        for arm in ARMS:
            m = am(set_, arm)
            if m:
                L.append(f"| {arm} | {m['n']} | {m['mean_r2_raw']:.3f} | {m['mean_attainable']:.3f} | "
                         f"{m['mean_lost_height']:.3f} | {m['mean_offset']:.3f} | "
                         f"{m['median_gwcorr']:.3f} | {m['median_mse']:.3f} |")
        L += ["", "raw R^2 = attainable - lost to height - offset (offset: the squared mean "
              "difference over the truth variance). Source: `recipe_arms.tsv`.", "",
              "| step | vs | mean raw R^2 gain | median gwcorr diff | median MSE diff |",
              "|---|---|---|---|---|"]
        for cand, ref in PAIRS:
            x = [e(set_, cand, ref, k) for k in ("r2_raw", "gwcorr", "mse")]
            if all(x):
                L.append(f"| {cand} | {ref} | {_ci(x[0])} | {_ci(x[1], 4)} | {_ci(x[2])} |")
        L += ["", "Source: `recipe_effects.tsv` (mean: bootstrap of the mean; medians: "
              "`common.paired_bootstrap`; 10,000 resamples, seed 0).", "",
              "Per assay class, each arm against fair:", "",
              "| arm | class | n | mean raw R^2 gain | median gwcorr diff |", "|---|---|---|---|---|"]
        for arm in ("recipe", FS_ARM, K_ARM):
            for cls in sorted({x["group"] for x in eff if x["set"] == set_ and x["group_kind"] == "assay_class"}):
                a1 = e(set_, arm, "fair", "r2_raw", "assay_class", cls)
                a2 = e(set_, arm, "fair", "gwcorr", "assay_class", cls)
                if a1 and a2:
                    L.append(f"| {arm} | {cls} | {a1['n']} | {_ci(a1)} | {_ci(a2, 4)} |")
        L += [""]
    L += ["## Checks", "", "| check | value |", "|---|---|"]
    for r in summ:
        if r["key"].startswith("check_"):
            L.append(f"| {r['key']} | {r['value']} |")
    L += ["", "`check_fair_reconvert_maxabs`: our call of the frozen conversion on the fair counts "
          "against the stored fair raw track. `check_shrink_*`: a shrink at slope 0.5 materialized and "
          "scored, against the analytic form. `check_pefold_fair_gwcorr_vs_proxy_maxabs`: our fair "
          "gwcorr against `pefold_run/proxy_per_target.tsv`; the sparse one against "
          "`fair/fair_val_per_target.tsv` (board scorer). `check_sparse_requested_cov_vs_s1_entry`: our "
          "requested depth and extsize against the own-covariate sparse entry (`sparse/tracks_sparse.tsv`). "
          "That entry converted C25M26 with the `pooled.uniform.se` row, while its count pass (and ours) "
          "used the eval set's target row `br1.uniform.base`; we convert with the row the counts were "
          "predicted for.", "",
          "A cross-check of the scaled fair rendering against the correlation round's committed table "
          "was dropped: that table lives on a commit that is not an ancestor of this branch.", "",
          "## Differences from Max's recipe", "",
          "- Max fixed the ceilings with the Average as the imputer and applied them to miniCANDI; here "
          "the ceilings and rho are fitted on miniCANDI's own renderings of the sparse targets.",
          "- Max's core value is a 2 %-quantized block mean of the fold enrichment; ours is the per-bin "
          "NB mean over its genome-wide mean.",
          "- Max's requested processing changes only the processing record; ours also feeds the "
          "target's own lab, platform, antibody and donor ids, because the stored sparse counts were "
          "predicted that way and a processing-only re-prediction of 43 targets did not fit the budget.",
          "- Max's rho comes from validation libraries; ours from the sparse validation targets "
          "(thinned inputs), the set the fair protocol is tuned on.", ""]
    return "\n".join(L) + "\n"


# ---------------------------------------------------------------------------- main
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("cov")
    p.add_argument("--fair-cov", required=True)
    p.add_argument("--tables", required=True)
    p.add_argument("--out", required=True)
    p = sp.add_parser("predict")
    for k in ("--kit", "--run", "--tables", "--evalset", "--out"):
        p.add_argument(k, required=True)
    p.add_argument("--split", default="val")
    p.add_argument("--task-id", type=int, default=None)
    p.add_argument("--track", default=None)
    p.add_argument("--chroms", default=None)
    p = sp.add_parser("compare-counts")
    p.add_argument("--a", required=True)
    p.add_argument("--b", required=True)
    p.add_argument("--chroms", default="chr21")
    p = sp.add_parser("grid")
    for k in ("--set", "--track", "--assay", "--assay-class", "--fair-raw", "--fair-pred", "--fair-cov",
              "--req-pred", "--req-cov", "--truth-cache", "--scorer", "--tmp", "--out"):
        p.add_argument(k, required=True)
    p.add_argument("--scale", default="1")
    p = sp.add_parser("collect")
    for k in ("--grid-dir", "--members", "--sparse-tracks", "--sparse-fair-ref", "--pefold-ref",
              "--req-cov-sparse", "--out"):
        p.add_argument(k, required=True)
    p.add_argument("--expected-pefold", type=int, default=14)
    a = ap.parse_args(argv)
    if a.cmd == "predict" and (a.task_id is None) == (a.track is None):
        ap.error("predict needs exactly one of --task-id, --track")
    return {"cov": cmd_cov, "predict": cmd_predict, "compare-counts": cmd_compare_counts,
            "grid": cmd_grid, "collect": cmd_collect}[a.cmd](a)


if __name__ == "__main__":
    if __package__ in (None, ""):                 # run as a script: make `tools.t406` importable
        sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    sys.exit(main())
