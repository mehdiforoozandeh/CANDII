"""QC v2, covariate-effect reproduction (plan v6, chunk C15). CPU only.

    python tools/t412/qc2_effects.py reference --real <tables dir> --features <h5> \
        --exclude tools/t412/pefold_exclude.txt --out <dir> [--chroms chr21] [--workers N]
    python tools/t412/qc2_effects.py score --reference effects_ref.json --synthetic <tables dir> \
        --features <h5> --exclude tools/t412/pefold_exclude.txt --out <dir> [--chroms chr21]

A pair is (parent, view) of one library that differs in one covariate. Its effects key is
`depth0.50`, `depth0.25`, `depth0.125`, `nodedup`, `mapq0`, `readlen` or `runtype` (the plan's
table "Covariate names"). The per-pair values are the change from parent to view of
  (1) every scalar statistic of `realism.track_stats` (`d_<stat>` = view - parent; the zero
      fraction is one of them), and
  (2) the mean per-bin log ratio log((view CPM + 0.1) / (parent CPM + 0.1)) per mappability
      stratum (`lr_map_<s>`, 9 strata) and per signal stratum of the parent (`lr_sig_<s>`, 12
      strata), minus the same log ratio of the depth-matched null: the parent thinned to the
      view's count total (Binomial(c, q), or c + Poisson((q - 1) c) when q > 1; one seeded draw
      per pair). A pseudocount log ratio moves with depth alone; the null removes that part
      (`cruxvault/results/t412_covfx/SUMMARY.md`, "Systemic finding"). `readlen` `lr_map_<s>`
      values are scaled to a 76 -> 36 bp step, as `realism.contrast_key` does.

`reference`: real pairs = knob views of the uniform layer with their parent (fold removed).
Training pairs (`in_eic = train`) give, per key and assay class, the 5th to 95th percentile of
the per-pair values (`real_lo`, `real_hi`) and a 95 % bootstrap interval of the median. The
calibration scores the val pairs as if they were a synthetic set, with the rule of `score`;
the held-out pass rate is the share of testable (key, class) cells that pass, against the band
[0.80, 0.97] (plan decision A1). Writes `effects_ref.json`, `effects_heldout.json` (the val
pairs scored, `effects.json` schema), `pair_values.tsv` and `EFFECTS.md`.

`score`: synthetic pairs come from `realism.syn_pairs` (arm views and setup pairs). Every pair
(real and synthetic) also carries its run-type stratum: the parent's `run_type` (plan v6 D35).
Real ranges are built per (key, class, run type) stratum, and a synthetic pair is compared only
with real pairs of its own stratum. A stratum passes when the synthetic median lies inside
[real_lo, real_hi] for every gate statistic (all statistics above). A stratum with fewer than
`min_real_pairs` real training pairs (MIN_REAL, chosen from the calibration curve in
`cruxvault/results/t412_qc2_testable/`) or fewer than 3 synthetic pairs is `not testable`;
its pairs never pass or fail. A class (a key) passes when every testable stratum in it passes,
fails when one fails, and is `not testable` when none is testable. Each key reports its
coverage: testable synthetic pairs / all synthetic pairs, and the real count per stratum.
Writes `effects.json`.
"""
from __future__ import annotations

import argparse
import csv
import json
import multiprocessing as mp
import os
import sys
import time
import zlib
from collections import defaultdict
from pathlib import Path

import numpy as np

_TOOLS = Path(__file__).resolve().parents[1]
if str(_TOOLS) not in sys.path:
    sys.path.insert(0, str(_TOOLS))

from t412 import realism as RZ  # noqa: E402
from t412.covfx import common as CM  # noqa: E402

SCHEMA_REF = "t412.effects_ref.v2"
SCHEMA_SCORE = "t412.effects.v2"
KEYS = ("depth0.50", "depth0.25", "depth0.125", "nodedup", "mapq0", "readlen", "runtype")
SCALAR = (("zero_frac", "top1_share", "gc_slope", "map_slope") + tuple(RZ.QUANTS)
          + tuple(f"acf_{k}" for k in RZ.ACF_LAGS))
LR_MAP = tuple(f"lr_map_{s}" for s in range(CM.N_MAP))
LR_SIG = tuple(f"lr_sig_{s}" for s in range(CM.N_SIGNAL))
STATS = tuple(f"d_{k}" for k in SCALAR) + LR_MAP + LR_SIG
GATE_STATS = STATS
MIN_PAIRS = 3          # synthetic pairs per stratum
MIN_REAL = 15          # real training pairs per stratum (D35; t412_qc2_testable/min_real_curve.json)
LO_Q, HI_Q = 5.0, 95.0
BAND = (0.80, 0.97)
N_BOOT = 1000
N_EXCLUDED = 15
_F: dict = {}


# ----------------------------------------------------------------------------- pairs

def effects_key(frm: dict, to: dict) -> tuple:
    """(effects key, factor) of the pair frm -> to, or (None, 0.0). Spellings follow the plan:
    depth arm values 0.5 / 0.50 -> depth0.50; mapq 0 -> mapq0; any nodedup view -> nodedup."""
    knob = (to.get("arm_knob") or "").strip()
    val = (to.get("arm_value") or "").strip()
    if knob == "depth":
        try:
            v = float(val)
        except ValueError:
            return None, 0.0
        key = {0.5: "depth0.50", 0.25: "depth0.25", 0.125: "depth0.125"}.get(v)
        return (key, 1.0) if key else (None, 0.0)
    if knob == "nodedup":
        return "nodedup", 1.0
    if knob == "mapq":
        try:
            return f"mapq{int(float(val))}", 1.0
        except ValueError:
            return None, 0.0
    key, f = RZ.contrast_key(frm, to)
    return (key, f) if key in ("readlen", "runtype") else (None, 0.0)


def real_pairs(rows: list, split: str) -> list:
    """(class, key, factor, parent, view) for uniform-layer knob views of `split` experiments
    whose uniform-layer parent is in `rows` (rows are already fold-free)."""
    by = {r["measurement_id"]: r for r in rows if r.get("layer") == "uniform"}
    out = []
    for r in by.values():
        if not (r.get("arm_knob") or "").strip() or r.get("in_eic") != split:
            continue
        p = by.get(r.get("parent_measurement_id"))
        if p is None:
            continue
        key, f = effects_key(p, r)
        if key:
            out.append((r.get("assay_class", ""), key, f, p, r))
    return sorted(out, key=lambda t: (t[1], t[0], t[4]["measurement_id"]))


def synthetic_pairs(rows: list) -> list:
    """`realism.syn_pairs` re-keyed with `effects_key` spellings (setup pairs keep theirs)."""
    out = []
    for cls, key, f, a, b in RZ.syn_pairs(rows):
        if (b.get("arm_knob") or "").strip():
            key, f = effects_key(a, b)
        if key in KEYS:
            out.append((cls, key, f, a, b))
    return out


# ----------------------------------------------------------------------------- per pair

def depth_null(parent: np.ndarray, view: np.ndarray, valid: np.ndarray, rng) -> np.ndarray:
    """The parent thinned (or topped up) to the view's count total over valid bins."""
    sp, sv = float(parent[valid].sum()), float(view[valid].sum())
    q = sv / sp if sp > 0 else 0.0
    x = np.maximum(np.asarray(parent, np.float64), 0.0)
    xi = np.rint(x)
    if not np.array_equal(xi, x):
        return rng.poisson(q * x).astype(np.float64)
    xi = xi.astype(np.int64)
    if q <= 1.0:
        return rng.binomial(xi, q).astype(np.float64)
    return (xi + rng.poisson((q - 1.0) * x)).astype(np.float64)


def _lr_means(a_cpm, b_cpm, cls, n) -> np.ndarray:
    lr = np.log((b_cpm + CM.PSEUDO) / (a_cpm + CM.PSEUDO))
    cnt = np.bincount(cls, minlength=n)[:n]
    sm = np.bincount(cls, weights=lr, minlength=n)[:n]
    return np.where(cnt > 0, sm / np.maximum(cnt, 1), np.nan)


def pair_values(parent, view, F: dict, seed: int, factor: float = 1.0,
                sp: dict | None = None) -> dict:
    """The per-pair statistics (module docstring). `sp`: precomputed track_stats of parent."""
    parent = np.asarray(parent, np.float64)
    view = np.asarray(view, np.float64)
    v = F["valid"]
    sp = RZ.track_stats(parent, F) if sp is None else sp
    sv = RZ.track_stats(view, F)
    out = {f"d_{k}": float(sv[k] - sp[k]) for k in SCALAR}
    null = depth_null(parent, view, v, np.random.default_rng(seed))
    pc, vc, nc = CM._cpm(parent, v), CM._cpm(view, v), CM._cpm(null, v)
    mcls = F["mapcls"][v].astype(np.int64)
    scls = CM._signal_strata(pc)
    dm = (_lr_means(pc, vc, mcls, CM.N_MAP) - _lr_means(pc, nc, mcls, CM.N_MAP)) * factor
    ds = _lr_means(pc, vc, scls, CM.N_SIGNAL) - _lr_means(pc, nc, scls, CM.N_SIGNAL)
    out.update({k: float(x) for k, x in zip(LR_MAP, dm)})
    out.update({k: float(x) for k, x in zip(LR_SIG, ds)})
    return out


def _seed(view_id: str) -> int:
    return zlib.crc32(view_id.encode("utf-8"))


def _work(task):
    """task = (parent path, [(view id, view path, factor), ...]) -> [(view id, values)]."""
    ppath, views = task
    parent = RZ.load_counts(ppath, _F)
    sp = RZ.track_stats(parent, _F)
    out = []
    for vid, vpath, f in views:
        out.append((vid, pair_values(parent, RZ.load_counts(vpath, _F), _F, _seed(vid), f, sp)))
    return out


def compute_values(pairs: list, root: Path, features, chroms, workers: int) -> list:
    """[(class, key, values)] in the order of `pairs`; one task per parent."""
    global _F
    _F = RZ.load_features(features, chroms)
    groups: dict = defaultdict(list)
    for cls, key, f, p, r in pairs:
        groups[RZ.counts_path(p, root)].append((r["measurement_id"], RZ.counts_path(r, root), f))
    tasks = sorted(groups.items())
    if workers > 1:
        with mp.get_context("fork").Pool(workers) as pool:
            res = pool.map(_work, tasks, chunksize=1)
    else:
        res = list(map(_work, tasks))
    vals = {vid: d for lst in res for vid, d in lst}
    return [(cls, key, vals[r["measurement_id"]]) for cls, key, f, p, r in pairs]


# ----------------------------------------------------------------------------- reference / score

def run_stratum(frm: dict, to: dict | None = None) -> str:
    """Run-type stratum of a pair: the parent's run type (D35)."""
    return (frm.get("run_type") or "").strip() or "unknown"


def with_strata(pairs: list, values: list) -> list:
    """[(class, key, run type, values)] from `pairs` and `compute_values` output."""
    return [(cls, key, run_stratum(p, r), d)
            for (cls, key, f, p, r), (_, _, d) in zip(pairs, values)]


def _group(values: list) -> dict:
    g: dict = defaultdict(list)
    for cls, key, rt, d in values:
        g[(key, cls, rt)].append(d)
    return g


def _finite(xs) -> np.ndarray:
    a = np.asarray([x for x in xs if x is not None], float)
    return a[np.isfinite(a)]


def _isfin(x) -> bool:
    return x is not None and bool(np.isfinite(x))


def stratum_stats(ds: list, rng, n_boot: int = N_BOOT) -> dict:
    """{stat: {"real_lo", "real_hi", "median", "median_lo", "median_hi"}} of per-pair values."""
    stats = {}
    for s in STATS:
        a = _finite(d[s] for d in ds)
        if a.size == 0:
            stats[s] = {k: float("nan") for k in
                        ("real_lo", "real_hi", "median", "median_lo", "median_hi")}
            continue
        boot = np.median(a[rng.integers(0, a.size, (n_boot, a.size))], axis=1)
        lo, hi = np.percentile(a, [LO_Q, HI_Q])
        blo, bhi = np.percentile(boot, [2.5, 97.5])
        stats[s] = {"real_lo": float(lo), "real_hi": float(hi), "median": float(np.median(a)),
                    "median_lo": float(blo), "median_hi": float(bhi)}
    return stats


def build_reference(values: list, n_boot: int = N_BOOT, seed: int = 0,
                    min_real: int = MIN_REAL) -> dict:
    """{"min_real_pairs", "covariates": {key: {"classes": {cls: {"n_real_pairs", "run_types":
    {rt: {"n_real_pairs", "stats": {stat: {...}}}}}}}}} from per-pair real values
    (class, key, run type, values)."""
    rng = np.random.default_rng(seed)
    cov: dict = {}
    for (key, cls, rt), ds in sorted(_group(values).items()):
        c = cov.setdefault(key, {"classes": {}})["classes"].setdefault(
            cls, {"n_real_pairs": 0, "run_types": {}})
        c["n_real_pairs"] += len(ds)
        c["run_types"][rt] = {"n_real_pairs": len(ds), "stats": stratum_stats(ds, rng, n_boot)}
    return {"min_real_pairs": int(min_real), "covariates": cov}


def _check_ref(ref: dict) -> None:
    if "min_real_pairs" not in ref:
        raise ValueError("effects reference has no run-type strata (schema "
                         f"{ref.get('schema', '?')}); rebuild it with `qc2_effects.py reference`")


def score_stratum(r: dict, ds: list) -> dict:
    """Score synthetic per-pair values `ds` against one real stratum `r` (stats dict). A
    statistic undefined in both the real range and the synthetic median is skipped."""
    e, ok = {}, True
    for s in GATE_STATS:
        rs = r["stats"][s]
        a = _finite(d[s] for d in ds)
        m = float(np.median(a)) if a.size else float("nan")
        lo, hi = rs["real_lo"], rs["real_hi"]
        if not (_isfin(lo) and _isfin(hi)) and not _isfin(m):
            continue
        good = _isfin(m) and _isfin(lo) and _isfin(hi) and lo <= m <= hi
        e[s] = {"syn_median": m, "real_lo": lo, "real_hi": hi,
                "status": "pass" if good else "fail"}
        ok &= good
    return {"status": "pass" if ok else "fail", "stats": e}


def _roll(statuses: list) -> str:
    st = [s for s in statuses if s != "not testable"]
    return "not testable" if not st else ("pass" if all(s == "pass" for s in st) else "fail")


def score_values(ref: dict, values: list, min_real: int | None = None) -> dict:
    """{"covariates": {key: {"status", "n_real_pairs", "n_syn_pairs", "n_syn_testable",
    "coverage", "real_by_stratum", "classes": {cls: {"status", "n_real_pairs", "n_syn_pairs",
    "run_types": {rt: {"status", "n_real_pairs", "n_syn_pairs", "stats": {...}}}}}}}} for every
    key of KEYS. `values` = [(class, key, run type, values)]."""
    _check_ref(ref)
    mr = int(ref["min_real_pairs"] if min_real is None else min_real)
    syn = _group(values)
    out = {}
    for key in KEYS:
        rc = ref["covariates"].get(key, {"classes": {}})["classes"]
        classes = {}
        for cls in sorted(set(rc) | {c for k, c, _ in syn if k == key}):
            rrt = rc.get(cls, {}).get("run_types", {})
            strata = {}
            for rt in sorted(set(rrt) | {t for k, c, t in syn if k == key and c == cls}):
                nr = rrt.get(rt, {}).get("n_real_pairs", 0)
                ds = syn.get((key, cls, rt), [])
                e = {"n_real_pairs": nr, "n_syn_pairs": len(ds)}
                if nr < mr or len(ds) < MIN_PAIRS:
                    e.update(status="not testable", stats={})
                else:
                    e.update(score_stratum(rrt[rt], ds))
                strata[rt] = e
            classes[cls] = {"status": _roll([e["status"] for e in strata.values()]),
                            "n_real_pairs": sum(e["n_real_pairs"] for e in strata.values()),
                            "n_syn_pairs": sum(e["n_syn_pairs"] for e in strata.values()),
                            "run_types": strata}
        n_syn = sum(c["n_syn_pairs"] for c in classes.values())
        n_test = sum(e["n_syn_pairs"] for c in classes.values() for e in c["run_types"].values()
                     if e["status"] != "not testable")
        out[key] = {"status": _roll([c["status"] for c in classes.values()]),
                    "n_real_pairs": sum(c["n_real_pairs"] for c in classes.values()),
                    "n_syn_pairs": n_syn, "n_syn_testable": n_test,
                    "coverage": f"{n_test}/{n_syn}",
                    "real_by_stratum": {f"{cls}/{rt}": e["n_real_pairs"]
                                        for cls, c in classes.items()
                                        for rt, e in c["run_types"].items()},
                    "classes": classes}
    return {"min_real_pairs": mr, "covariates": out}


def _cells(scored: dict):
    """(key, class, run type, entry) of every stratum."""
    for key, k in scored["covariates"].items():
        for cls, c in k["classes"].items():
            for rt, e in c["run_types"].items():
                yield key, cls, rt, e


def calibration(scored: dict, n_pairs: int) -> dict:
    """Pass rate over testable (key, class, run type) strata, and its status against BAND."""
    cells = [e["status"] for *_, e in _cells(scored) if e["status"] != "not testable"]
    rate = sum(s == "pass" for s in cells) / len(cells) if cells else float("nan")
    if not np.isfinite(rate) or rate < BAND[0]:
        status = "too strict"
    elif rate > BAND[1]:
        status = "too lax"
    else:
        status = "calibrated"
    return {"n_heldout_pairs": n_pairs, "n_heldout_cells": len(cells),
            "heldout_real_pass_rate": rate, "band": list(BAND), "status": status,
            "min_real_pairs": scored["min_real_pairs"],
            "unit": "testable (key, assay class, run type) strata of the val pairs scored as "
                    "synthetic"}


def per_pair_coverage(ref: dict, values: list) -> dict:
    """Diagnostic: share of single held-out pair values inside [real_lo, real_hi] of their
    stratum, per stat (nominal 0.90 for a 5-95 range). Strata below min_real_pairs skipped."""
    hit: dict = defaultdict(lambda: [0, 0])
    for cls, key, rt, d in values:
        c = ref["covariates"].get(key, {"classes": {}})["classes"].get(cls, {})
        c = c.get("run_types", {}).get(rt)
        if not c or c["n_real_pairs"] < ref["min_real_pairs"]:
            continue
        for s in STATS:
            r, x = c["stats"][s], d[s]
            if _isfin(x) and _isfin(r["real_lo"]) and _isfin(r["real_hi"]):
                hit[s][1] += 1
                hit[s][0] += int(r["real_lo"] <= x <= r["real_hi"])
    per = {s: h[0] / h[1] for s, h in hit.items() if h[1]}
    tot = [sum(h[0] for h in hit.values()), sum(h[1] for h in hit.values())]
    return {"overall": tot[0] / tot[1] if tot[1] else float("nan"), "per_stat": per}


# ----------------------------------------------------------------------------- io

def _header(table: str, chroms, nx: int) -> dict:
    jid = os.environ.get("SLURM_JOB_ID", "")
    return {"git_sha": CM._git_sha(), "slurm_job_ids": [jid] if jid else [],
            "table": table, "layer": "uniform", "n_excluded_experiments": nx,
            "chroms": list(chroms)}


def _load_rows(tables: Path, xids: set) -> list:
    return [r for r in RZ.read_tsv(tables / "measurements.tsv") if not RZ.excluded(r, xids)]


def _xids(exclude) -> set:
    x = CM._exclude_ids(str(exclude))
    if len(x) != N_EXCLUDED:
        raise ValueError(f"{exclude}: {len(x)} fold experiments, expected {N_EXCLUDED}")
    return x


def _dump(path: Path, doc: dict) -> None:
    path.write_text(json.dumps(CM._jsonable(doc), indent=1) + "\n", encoding="utf-8")


def _write_values(path: Path, rows: list) -> None:
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(("split", "key", "assay_class", "run_type", "parent", "view") + STATS)
        for split, (cls, key, f, p, r), d in rows:
            w.writerow((split, key, cls, run_stratum(p, r), p["measurement_id"],
                        r["measurement_id"])
                       + tuple(f"{d[s]:.5g}" if _isfin(d[s]) else "nan" for s in STATS))


def reference(real, features, exclude, out, chroms=("chr21",), workers=1, seed=0,
              n_boot=N_BOOT, min_real=MIN_REAL) -> dict:
    t0 = time.time()
    real, out = Path(real), Path(out)
    out.mkdir(parents=True, exist_ok=True)
    xids = _xids(exclude)
    rows = _load_rows(real, xids)
    tr, va = real_pairs(rows, "train"), real_pairs(rows, "val")
    print(f"pairs: train {len(tr)}, val {len(va)}", flush=True)
    vals = compute_values(tr + va, real, features, chroms, workers)
    vtr, vva = with_strata(tr, vals[: len(tr)]), with_strata(va, vals[len(tr):])
    ref = {"schema": SCHEMA_REF, **_header(real.name, chroms, len(xids)), "seed": seed,
           "n_boot": n_boot, "range_percentiles": [LO_Q, HI_Q], "gate_stats": list(GATE_STATS),
           "stratum": "parent run_type", **build_reference(vtr, n_boot, seed, min_real)}
    held = score_values(ref, vva)
    cov = per_pair_coverage(ref, vva)
    ref["calibration"] = calibration(held, len(va))
    ref["calibration"]["per_pair_coverage"] = cov["overall"]
    ref["seconds"] = round(time.time() - t0, 1)
    _dump(out / "effects_ref.json", ref)
    _dump(out / "effects_heldout.json",
          {"schema": SCHEMA_SCORE, **_header(real.name, chroms, len(xids)),
           "synthetic": "val real pairs", **held, "calibration": ref["calibration"],
           "per_pair_coverage": cov})
    _write_values(out / "pair_values.tsv", [("train", p, d[3]) for p, d in zip(tr, vtr)]
                  + [("val", p, d[3]) for p, d in zip(va, vva)])
    (out / "EFFECTS.md").write_text(markdown(ref, held), encoding="utf-8")
    return ref


def score(reference_json, synthetic, features, exclude, out, chroms=("chr21",), workers=1) -> dict:
    ref = json.loads(Path(reference_json).read_text(encoding="utf-8"))
    _check_ref(ref)
    syn, out = Path(synthetic), Path(out)
    out.mkdir(parents=True, exist_ok=True)
    xids = _xids(exclude)
    pairs = synthetic_pairs(_load_rows(syn, xids))
    vals = with_strata(pairs, compute_values(pairs, syn, features, chroms, workers))
    doc = {"schema": SCHEMA_SCORE, **_header(ref.get("table", ""), chroms, len(xids)),
           "synthetic": str(syn), "reference": str(reference_json),
           **score_values(ref, vals), "calibration": ref.get("calibration", {})}
    _dump(out / "effects.json", doc)
    return doc


# ----------------------------------------------------------------------------- report

def _f(x) -> str:
    return f"{x:.3g}" if _isfin(x) else "nan"


def markdown(ref: dict, held: dict) -> str:
    cal = ref["calibration"]
    L = ["# QC v2: covariate-effect reproduction, real reference", "",
         f"Real table `{ref['table']}`, layer {ref['layer']}, fold of "
         f"{ref['n_excluded_experiments']} experiments excluded, chromosomes "
         f"{', '.join(ref['chroms'])}; git {ref['git_sha'][:10]}; Slurm jobs "
         f"{', '.join(ref['slurm_job_ids']) or 'none'}.", "",
         "Each value is the change from parent to view of one real knob pair. `d_<stat>` = view "
         "minus parent of a `realism.track_stats` statistic. `lr_map_<s>` / `lr_sig_<s>` = mean "
         "log((view CPM + 0.1) / (parent CPM + 0.1)) per mappability stratum / parent signal "
         "stratum, minus that of the depth-matched null (parent thinned to the view's count "
         "total). Ranges are per (key, class, run type) stratum, run type = the parent's. Real "
         "range = 5th to 95th percentile of training pairs; median interval = 95 % bootstrap. "
         f"A stratum with fewer than {ref['min_real_pairs']} training pairs or fewer than "
         f"{MIN_PAIRS} held-out pairs is not testable. Held-out = median of the val pairs, "
         "scored as if synthetic.", "",
         "Calibration: the val pairs scored as a synthetic set pass "
         f"{_f(cal['heldout_real_pass_rate'])} of {cal['n_heldout_cells']} testable "
         f"(key, class, run type) strata ({cal['n_heldout_pairs']} val pairs); band "
         f"[{BAND[0]}, {BAND[1]}]. Single held-out pair values fall inside the real range at "
         f"rate {_f(cal.get('per_pair_coverage'))} (nominal 0.90).", "",
         "| key | class | run type | train pairs | val pairs | held-out status | failing stats |",
         "|---|---|---|---|---|---|---|"]
    for key, cls, rt, e in _cells(held):
        fails = [s for s, x in e["stats"].items() if x["status"] == "fail"]
        L.append(f"| {key} | {cls} | {rt} | {e['n_real_pairs']} | {e['n_syn_pairs']} | "
                 f"{e['status']} | {', '.join(fails) or '-'} |")
    for key in KEYS:
        L += ["", f"## {key}", ""]
        rc = ref["covariates"].get(key, {"classes": {}})["classes"]
        if not rc:
            L.append("No real training pairs.")
            continue
        L += ["| class | run type | stat | real range | median [95 % CI] | held-out median | "
              "held-out |", "|---|---|---|---|---|---|---|"]
        for cls, c in rc.items():
            for rt, r_ in c["run_types"].items():
                hc = held["covariates"][key]["classes"].get(cls, {"run_types": {}})
                he = hc["run_types"].get(rt, {"stats": {}, "status": "-"})
                for s in STATS:
                    r = r_["stats"][s]
                    h = he["stats"].get(s)
                    L.append(f"| {cls} | {rt} (n {r_['n_real_pairs']}) | {s} | "
                             f"[{_f(r['real_lo'])}, {_f(r['real_hi'])}] | {_f(r['median'])} "
                             f"[{_f(r['median_lo'])}, {_f(r['median_hi'])}] | "
                             f"{_f(h['syn_median']) if h else '-'} | "
                             f"{h['status'] if h else he['status']} |")
    rate = cal["heldout_real_pass_rate"]
    L += ["", f"Effects calibration: {cal['status']} ({rate:.3f})" if _isfin(rate)
          else f"Effects calibration: {cal['status']} (nan)"]
    return "\n".join(L) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("reference", "score"):
        p = sub.add_parser(name)
        if name == "reference":
            p.add_argument("--real", required=True, help="real tables dir")
        else:
            p.add_argument("--reference", required=True, help="effects_ref.json")
            p.add_argument("--synthetic", required=True, help="synthetic tables dir")
        p.add_argument("--features", required=True)
        p.add_argument("--exclude", required=True)
        p.add_argument("--out", required=True)
        p.add_argument("--chroms", default="chr21")
        p.add_argument("--workers", type=int,
                       default=int(os.environ.get("SLURM_CPUS_PER_TASK", "1")))
        p.add_argument("--seed", type=int, default=0)
    a = ap.parse_args(argv)
    chroms = tuple(c for c in a.chroms.split(",") if c)
    if a.cmd == "reference":
        ref = reference(a.real, a.features, a.exclude, a.out, chroms, a.workers, a.seed)
        print(json.dumps(CM._jsonable(ref["calibration"])))
    else:
        doc = score(a.reference, a.synthetic, a.features, a.exclude, a.out, chroms, a.workers)
        print(json.dumps({k: v["status"] for k, v in doc["covariates"].items()}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
