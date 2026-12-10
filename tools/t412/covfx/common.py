"""Shared harness of the t412 covariate transforms (`.orchestrate/plan.md`, "Pinned for every
chunk"): data paths, row and pair loading, per-chromosome context, metrics, the scorer, the
result.json writer and the done check.

    python -m t412.covfx.common check <name> [--dir DIR]

Conventions
- A row is a dict of measurements.tsv columns (string values) plus `path` (counts_path without
  the `h5:` prefix) and the float `ext_extsize` (counts.h5 attribute; NaN if absent).
- A pair is `(row_from, row_to)`. Its experiment is `row_to["experiment"]` and its split is
  `row_to["in_eic"]`, so `(average_row(a), base_row)` pairs split by the base row.
- Metric functions take one chromosome's arrays or several chromosomes concatenated (`score`
  concatenates `score_chroms` and their ctx) and look only at `ctx["valid"]` bins.
- The fold (`tools/t412/pefold_exclude.txt`) is removed by `load_rows` and never opened.
"""
import csv
import json
import math
import os
import subprocess
import sys
import time
from functools import lru_cache
from pathlib import Path

import h5py
import numpy as np

RES = 25
PSEUDO = 0.1
N_MAP = 9
N_SIGNAL = 12
N_GC = 10
CONTROL = "chipseq-control"
NO_CONTROL_ASSAYS = ("DNase-seq", "ATAC-seq")
AVERAGE_PREFIX = "AVERAGE:"

_HERE = Path(__file__).resolve()
REPO = _HERE.parents[3]
RESULTS = REPO / "cruxvault" / "results" / "t412_covfx"
SOLAR_DATA = "/project/compbio-lab/mfa76/t412/data"


def _make_paths(root) -> dict:
    root = Path(root)
    return {
        "data": root,
        "table": root / "tables" / "eic_v1_3_2_c3" / "measurements.tsv",
        "features": root / "aux" / "t412_covstudy_features_xpe.h5",
        "average": root / "aux" / "eic_v1_3_1_c3_xpe_average.h5",
        "genome": root / "genome",
        "exclude": _HERE.parents[1] / "pefold_exclude.txt",
        "work": Path("/project/compbio-lab/mfa76/t412/covfx_work"),
    }


PATHS: dict = _make_paths(os.environ.get("T412_DATA", SOLAR_DATA))

# The table "Pinned per chunk" of the plan, verbatim. `held` maps each pinned part to its exact
# held-out experiment count; `parts` gives each pinned part's metric function and scorer mode
# (the `metric` and `mode` keys of a `score` output), which `check` asserts.
PINNED: dict = {
    "depth": {"primary_metric": "m_ks25_raw", "identity": "parent counts unchanged",
              "random": "params (random fraction)",
              "held": {"depth0.50": 42, "depth0.25": 42, "depth0.125": 42}, "mode": "val",
              "parts": {k: {"metric": "m_ks25_raw", "mode": "val"}
                        for k in ("depth0.50", "depth0.25", "depth0.125")}},
    "dedup": {"primary_metric": "m_lr_signal", "identity": "parent unchanged",
              "random": "params", "held": {"nodedup": 42}, "mode": "val",
              "parts": {"nodedup": {"metric": "m_lr_signal", "mode": "val"}}},
    "mapq": {"primary_metric": "m_lr_rmse", "identity": "parent unchanged",
             "random": "params", "held": {"mapq0": 42}, "mode": "val",
             "parts": {"mapq0": {"metric": "m_lr_rmse", "mode": "val"}}},
    "readlen": {"primary_metric": "m_lr_rmse", "identity": "parent unchanged",
                "random": "params", "held": {"crop36": 6, "crop50": 5}, "mode": "val",
                "parts": {k: {"metric": "m_lr_rmse", "mode": "val"} for k in ("crop36", "crop50")}},
    "runtype": {"primary_metric": "m_lr_rmse (part se); m_one_minus_r25 (part ext)",
                "identity": "`row_from` unchanged", "random": "params",
                "held": {"se": 7}, "mode": "loo (se); val (ext)",
                "parts": {"se": {"metric": "m_lr_rmse", "mode": "loo"}},
                "note": "part ext: reported, not pinned"},
    "labplat": {"primary_metric": "m_gc_curve", "identity": "the assay Average unchanged",
                "random": "swap (`lab`, `platform`)", "held": {"signal": 39}, "mode": "val",
                "parts": {"signal": {"metric": "m_gc_curve", "mode": "val"}}},
    "library": {"primary_metric": "m_lr_signal", "identity": "replicate A unchanged",
                "random": "params", "held": {"replicates": 26}, "mode": "val, per-pair fit",
                "parts": {"replicates": {"metric": "m_lr_signal", "mode": "val"}}},
}

# The C0 smoke run (not a chunk of the table): a stand-in module whose apply returns x, scored
# on the held-out nodedup pairs.
SMOKE: dict = {"primary_metric": "m_lr_signal", "identity": "stand-in apply returns x",
               "random": "params", "held": {"nodedup": 42}, "mode": "val",
               "parts": {"nodedup": {"metric": "m_lr_signal", "mode": "val"}}}


def _spec(name: str) -> dict:
    return SMOKE if name == "smoke" else PINNED[name]


# ----------------------------------------------------------------------------- rows and pairs

_CLASS_OF: dict = {}


def _exclude_ids(exclude) -> set:
    if exclude is None:
        exclude = PATHS["exclude"]
    if isinstance(exclude, (str, Path)):
        ids = {ln.split("#", 1)[0].strip() for ln in open(exclude, encoding="utf-8")} - {""}
        if not ids:
            raise ValueError(f"{exclude}: no experiment ids")
        return ids
    return set(exclude)


def _strip(p: str) -> str:
    return p[3:] if p.startswith("h5:") else p


def load_rows(table=None, exclude=None) -> list:
    """Rows of measurements.tsv with every fold experiment removed (a row is removed when its
    experiment, measurement id, parent or reads_subset_of belongs to the fold). Adds `path` and
    the float `ext_extsize` read from the counts.h5 attribute (NaN when absent)."""
    table = PATHS["table"] if table is None else table
    xids = _exclude_ids(exclude)
    with open(table, encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    out = []
    for r in rows:
        keys = (r.get("experiment"), r.get("measurement_id"), r.get("parent_measurement_id"),
                r.get("reads_subset_of"))
        if any((v or "").split(".", 1)[0] in xids for v in keys):
            continue
        r["path"] = _strip(r.get("counts_path", ""))
        ext = float("nan")
        if r["path"]:
            if not os.path.exists(r["path"]):
                raise FileNotFoundError(f"{r['measurement_id']}: counts file {r['path']} absent")
            with h5py.File(r["path"], "r") as f:
                if "ext_extsize" in f.attrs:
                    ext = float(f.attrs["ext_extsize"])
        r["ext_extsize"] = ext
        if r.get("assay") and r.get("assay_class"):
            _CLASS_OF.setdefault(r["assay"], r["assay_class"])
        out.append(r)
    return out


def knob_pairs(rows, knob, value=None) -> list:
    """(parent_row, view_row) for every view with `arm_knob == knob` (and `arm_value == value`
    when given) whose parent row is present in `rows`."""
    by = {r["measurement_id"]: r for r in rows}
    out = []
    for r in rows:
        if r.get("arm_knob") != knob or (value is not None and r.get("arm_value") != value):
            continue
        p = by.get(r.get("parent_measurement_id"))
        if p is not None:
            out.append((p, r))
    return out


def replicate_pairs(rows) -> list:
    """(br_i row, br_j row), i < j, for the base rows (no arm_knob) with a `br*` unit of one
    experiment and one layer."""
    groups: dict = {}
    for r in rows:
        if r.get("arm_knob") or not (r.get("unit") or "").startswith("br"):
            continue
        groups.setdefault((r["experiment"], r.get("layer", "")), []).append(r)
    out = []
    for key in sorted(groups):
        g = sorted(groups[key], key=lambda r: r["unit"])
        out += [(g[i], g[j]) for i in range(len(g)) for j in range(i + 1, len(g))]
    return out


def average_row(assay) -> dict:
    """Pseudo-row of the training Average of `assay`; `load_track` returns its eta (mean 1)."""
    mid = AVERAGE_PREFIX + assay
    return {"measurement_id": mid, "experiment": mid, "assay": assay,
            "assay_class": _CLASS_OF.get(assay, ""), "in_eic": "train", "unit": "average",
            "arm_knob": "", "arm_value": "", "parent_measurement_id": "", "counts_path": "",
            "path": "", "ext_extsize": float("nan")}


def _exp(pair) -> str:
    return pair[1]["experiment"]


def split_pairs(pairs, min_held=5) -> tuple:
    """(fit, held, mode): fit = pairs of in_eic train experiments, held = in_eic val, mode "val".
    When held has fewer than `min_held` experiments: (fit, pairs, "loo"): every experiment is
    held out in turn, and its refit uses the train pairs of the other experiments only."""
    fit = [p for p in pairs if p[1]["in_eic"] == "train"]
    held = [p for p in pairs if p[1]["in_eic"] == "val"]
    if len({_exp(p) for p in held}) < min_held:
        return fit, list(pairs), "loo"
    return fit, held, "val"


# ----------------------------------------------------------------------------- loading

def load_track(row, chrom) -> np.ndarray:
    """float32 coverage of `row` on `chrom` (counts.h5 scale); an `average_row` gives its eta."""
    mid = row.get("measurement_id", "")
    if mid.startswith(AVERAGE_PREFIX):
        return _eta(str(PATHS["average"]), str(PATHS["features"]), row["assay"], chrom).copy()
    with h5py.File(_strip(row.get("path") or row["counts_path"]), "r") as f:
        return f[chrom][:].astype(np.float32)


@lru_cache(maxsize=8)
def _feat(features: str, chrom: str) -> tuple:
    with h5py.File(features, "r") as f:
        valid = f["valid"][chrom][:].astype(bool)
        gc = f["gc225"][chrom][:].astype(np.float32)
        cuts = np.asarray(f["mapproxy"].attrs["cuts"], float)
        if cuts.shape[0] != N_MAP - 1:
            raise ValueError(f"{features}: {cuts.shape[0]} map cuts, expected {N_MAP - 1}")
        mapcls = np.searchsorted(cuts, f["mapproxy"][chrom][:], side="right").astype(np.int8)
    return valid, gc, mapcls


@lru_cache(maxsize=64)
def _eta_mean(average: str, features: str, assay: str) -> float:
    """Mean per-cell rate of the Average of `assay` over valid bins of every chromosome in it."""
    with h5py.File(average, "r") as f:
        g = f[assay]
        k = max(int(g.attrs.get("n_cells", 1)), 1)
        tot, nv = 0.0, 0
        for c in g:
            valid = _feat(features, c)[0]
            v = g[c][:]
            n = min(v.shape[0], valid.shape[0])
            tot += float(v[:n][valid[:n]].astype(np.float64).sum()) / k
            nv += int(valid.sum())
    return tot / max(nv, 1)


@lru_cache(maxsize=16)
def _eta(average: str, features: str, assay: str, chrom: str) -> np.ndarray:
    valid = _feat(features, chrom)[0]
    m = _eta_mean(average, features, assay)
    with h5py.File(average, "r") as f:
        g = f[assay]
        k = max(int(g.attrs.get("n_cells", 1)), 1)
        a = np.zeros(valid.shape[0], np.float32)
        v = g[chrom][: valid.shape[0]]
        a[: v.shape[0]] = v / k
    a = a * valid
    return (a / m).astype(np.float32) if m > 0 else a


def _has_track(average: str, assay: str) -> bool:
    with h5py.File(average, "r") as f:
        return assay in f


def load_ctx(chrom, assay=None) -> dict:
    """Context of one chromosome: chrom, res, valid, gc (gc225), mapcls (0..8), eta (the assay
    Average, mean 1, or None), bg (the control Average, mean 1; None without an assay and for
    DNase-seq / ATAC-seq)."""
    feats, avg = str(PATHS["features"]), str(PATHS["average"])
    valid, gc, mapcls = _feat(feats, chrom)
    eta = bg = None
    if assay is not None:
        if _has_track(avg, assay):
            eta = _eta(avg, feats, assay, chrom)
        if assay not in NO_CONTROL_ASSAYS and _has_track(avg, CONTROL):
            bg = _eta(avg, feats, CONTROL, chrom)
    return {"chrom": chrom, "res": RES, "valid": valid, "gc": gc, "mapcls": mapcls,
            "eta": eta, "bg": bg}


def _ctx_of(row, chrom) -> dict:
    return load_ctx(chrom, row["assay"])


def _cat_ctx(ctxs) -> dict:
    out = {"chrom": "+".join(c["chrom"] for c in ctxs), "res": RES}
    for k in ("valid", "gc", "mapcls", "eta", "bg"):
        vals = [c[k] for c in ctxs]
        out[k] = None if any(v is None for v in vals) else np.concatenate(vals)
    return out


# ----------------------------------------------------------------------------- metrics

def _cpm(x, valid) -> np.ndarray:
    """CPM over valid bins: x * 1e6 / sum over valid bins, valid bins only, float64."""
    v = np.asarray(x, np.float64)[valid]
    s = v.sum()
    return v * (1e6 / s) if s > 0 else np.zeros_like(v)


def _ks(a, b) -> float:
    sa, sb = np.sort(a), np.sort(b)
    u = np.unique(np.concatenate([sa, sb]))
    fa = np.searchsorted(sa, u, side="right") / max(sa.size, 1)
    fb = np.searchsorted(sb, u, side="right") / max(sb.size, 1)
    return float(np.max(np.abs(fa - fb))) if u.size else 0.0


def _pearson(a, b) -> float:
    a = a - a.mean()
    b = b - b.mean()
    d = math.sqrt(float((a * a).sum()) * float((b * b).sum()))
    return float((a * b).sum()) / d if d > 0 else float("nan")


def _blocks(x, valid, w=40) -> np.ndarray:
    """Sums over w-bin blocks (w=40: 1 kb) that are entirely valid; x is full length."""
    n = (x.shape[0] // w) * w
    xb = np.asarray(x[:n], np.float64).reshape(-1, w).sum(1)
    vb = valid[:n].reshape(-1, w).all(1)
    return xb[vb]


def _strata_rmse(lr, cls, n) -> tuple:
    cnt = np.bincount(cls, minlength=n)[:n]
    sm = np.bincount(cls, weights=lr, minlength=n)[:n]
    means = np.where(cnt > 0, sm / np.maximum(cnt, 1), np.nan)
    ok = cnt > 0
    rmse = float(np.sqrt(np.mean(means[ok] ** 2))) if ok.any() else float("nan")
    return rmse, means


def _signal_strata(parent_cpm) -> np.ndarray:
    """12 classes by ordinal rank of the parent CPM (stable sort): deciles 0..9, then the top 1%
    (class 10) and the top 0.1% (class 11)."""
    n = parent_cpm.shape[0]
    order = np.argsort(parent_cpm, kind="stable")
    q = np.empty(n, np.float64)
    q[order] = np.arange(n) / max(n, 1)
    cls = np.minimum((q * 10).astype(np.int64), 9)
    cls[q >= 0.99] = 10
    cls[q >= 0.999] = 11
    return cls


def _top1_share(x) -> float:
    k = max(1, int(math.ceil(0.01 * x.shape[0])))
    s = x.sum()
    return float(np.partition(x, x.shape[0] - k)[-k:].sum() / s) if s > 0 else float("nan")


def metrics(pred, obs, ctx) -> dict:
    """All on CPM over valid bins: lr_rmse (RMSE over the 9 map strata of the mean per-bin
    log((pred+0.1)/(obs+0.1))), lr_by_stratum (those 9 means), ks25 / ks1k (KS distance of the
    CPM distributions at 25 bp / of 1 kb block sums), r25 / r1k (Pearson of log1p CPM),
    zero_frac_err (|zero fraction pred - obs|), top1_err (|log top-1% share ratio|)."""
    v = ctx["valid"]
    pc, oc = _cpm(pred, v), _cpm(obs, v)
    lr = np.log((pc + PSEUDO) / (oc + PSEUDO))
    rmse, means = _strata_rmse(lr, ctx["mapcls"][v].astype(np.int64), N_MAP)
    full_p = np.zeros(v.shape[0]); full_p[v] = pc
    full_o = np.zeros(v.shape[0]); full_o[v] = oc
    pb, ob = _blocks(full_p, v), _blocks(full_o, v)
    sp, so = _top1_share(pc), _top1_share(oc)
    pv, ov = np.asarray(pred)[v], np.asarray(obs)[v]
    return {"lr_rmse": rmse,
            "lr_by_stratum": [None if np.isnan(m) else float(m) for m in means],
            "ks25": _ks(pc, oc), "ks1k": _ks(pb, ob),
            "r25": _pearson(np.log1p(pc), np.log1p(oc)),
            "r1k": _pearson(np.log1p(pb), np.log1p(ob)),
            "zero_frac_err": float(abs(np.mean(pv == 0) - np.mean(ov == 0))),
            "top1_err": float(abs(math.log(sp / so))) if sp > 0 and so > 0 else float("nan")}


def m_lr_rmse(pred, obs, ctx, parent) -> float:
    """RMSE over the 9 map strata of the mean per-bin log((pred_cpm+0.1)/(obs_cpm+0.1))."""
    v = ctx["valid"]
    lr = np.log((_cpm(pred, v) + PSEUDO) / (_cpm(obs, v) + PSEUDO))
    return _strata_rmse(lr, ctx["mapcls"][v].astype(np.int64), N_MAP)[0]


def m_lr_signal(pred, obs, ctx, parent) -> float:
    """The same RMSE over the 12 signal strata of the parent's CPM."""
    v = ctx["valid"]
    lr = np.log((_cpm(pred, v) + PSEUDO) / (_cpm(obs, v) + PSEUDO))
    return _strata_rmse(lr, _signal_strata(_cpm(parent, v)), N_SIGNAL)[0]


def m_ks25_raw(pred, obs, ctx, parent) -> float:
    """KS distance of the raw count distributions at 25 bp (no normalization)."""
    v = ctx["valid"]
    return _ks(np.asarray(pred, np.float64)[v], np.asarray(obs, np.float64)[v])


def m_one_minus_r25(pred, obs, ctx, parent) -> float:
    """1 - Pearson of log1p CPM at 25 bp."""
    v = ctx["valid"]
    return 1.0 - _pearson(np.log1p(_cpm(pred, v)), np.log1p(_cpm(obs, v)))


def m_gc_curve(pred, obs, ctx, parent) -> float:
    """RMSE over 10 GC bins (deciles of gc225 over valid bins) of log(mean pred_cpm / mean
    obs_cpm); bins where either mean is 0 are skipped."""
    v = ctx["valid"]
    pc, oc = _cpm(pred, v), _cpm(obs, v)
    gc = ctx["gc"][v]
    cuts = np.quantile(gc, np.arange(1, N_GC) / N_GC)
    cls = np.searchsorted(cuts, gc, side="right")
    cnt = np.bincount(cls, minlength=N_GC)
    mp = np.bincount(cls, weights=pc, minlength=N_GC) / np.maximum(cnt, 1)
    mo = np.bincount(cls, weights=oc, minlength=N_GC) / np.maximum(cnt, 1)
    ok = (cnt > 0) & (mp > 0) & (mo > 0)
    return float(np.sqrt(np.mean(np.log(mp[ok] / mo[ok]) ** 2))) if ok.any() else float("nan")


# ----------------------------------------------------------------------------- scorer

def _select_fit(fit, max_fit, rng) -> list:
    """At most `max_fit` fit experiments, stratified by assay class (largest remainder)."""
    by_exp: dict = {}
    for p in fit:
        by_exp.setdefault(_exp(p), []).append(p)
    exps = sorted(by_exp)
    if len(exps) <= max_fit:
        return [p for e in exps for p in by_exp[e]]
    by_cls: dict = {}
    for e in exps:
        by_cls.setdefault(by_exp[e][0][1].get("assay_class", ""), []).append(e)
    n = len(exps)
    quota = {c: max_fit * len(es) / n for c, es in by_cls.items()}
    take = {c: int(q) for c, q in quota.items()}
    for c in sorted(quota, key=lambda c: (-(quota[c] - take[c]), c))[: max_fit - sum(take.values())]:
        take[c] += 1
    sel = []
    for c in sorted(by_cls):
        es = by_cls[c]
        idx = rng.permutation(len(es))[: take[c]]
        sel += [es[i] for i in sorted(idx)]
    return [p for e in sorted(sel) for p in by_exp[e]]


def _boot(d, n_boot, seed) -> list:
    d = np.asarray(d, np.float64)
    if d.size == 0:
        return [float("nan")] * 3
    rng = np.random.default_rng(seed)
    means = d[rng.integers(0, d.size, (n_boot, d.size))].mean(1)
    lo, hi = np.percentile(means, [2.5, 97.5])
    return [float(d.mean()), float(lo), float(hi)]


def _mean_metrics(ms) -> dict:
    out = {}
    for k in ms[0]:
        if k == "lr_by_stratum":
            a = np.array([[np.nan if x is None else x for x in m[k]] for m in ms], float)
            col = [float(np.nanmean(a[:, j])) if np.isfinite(a[:, j]).any() else None
                   for j in range(a.shape[1])]
            out[k] = col
        else:
            out[k] = float(np.mean([m[k] for m in ms]))
    return out


def _verdict_part(gi, gr) -> str:
    """Pass rule: the 95% intervals of identity - transform and random - transform both lie
    above 0. A missing or non-finite triple fails."""
    ok = _finite3(gi) and _finite3(gr) and gi[1] > 0 and gr[1] > 0
    return "pass" if ok else "fail"


def score(module, pairs, metric_fn, fit_chroms=("chr1",), score_chroms=("chr8", "chr21"),
          per_pair_fit=False, random="params", swap_keys=(), n_random=20, n_boot=2000,
          max_fit=60, seed=0) -> dict:
    """Score `module` on the held-out experiments of `pairs` (see the plan, "Shared harness").
    Returns one part: mode, n_fit, n_held, transform, identity, random (means over held-out
    experiments of `metric_fn`), gain_vs_identity / gain_vs_random ([mean, lo, hi], 95%
    bootstrap over experiments of identity - transform / random - transform), metrics
    (`common.metrics` per arm; the random arm's from its first draw), verdict, per_experiment,
    seconds_fit, seconds_per_pair (wall time per held-out pair, fit excluded)."""
    fit, held, mode = split_pairs(pairs)
    rng = np.random.default_rng(seed)
    t0 = time.time()
    exps = sorted({_exp(p) for p in held})
    params_of: dict = {}
    if per_pair_fit:
        n_fit = 1
    elif mode == "val":
        sel = _select_fit(fit, max_fit, rng)
        n_fit = len({_exp(p) for p in sel})
        params = module.fit(sel, load_track, _ctx_of, tuple(fit_chroms))
        params_of = {e: params for e in exps}
    else:
        n_fit = 0
        for e in exps:
            others = [p for p in fit if _exp(p) != e]      # fit holds in_eic = train pairs only
            n_fit = max(n_fit, len({_exp(p) for p in others}))
            params_of[e] = module.fit(others, load_track, _ctx_of, tuple(fit_chroms))
    seconds_fit = time.time() - t0

    donors = []
    if random == "swap":
        seen = set()
        for p in pairs:
            key = tuple(p[1].get(k, "") for k in swap_keys)
            if key not in seen:
                seen.add(key)
                donors.append(p[1])

    t1 = time.time()
    per: dict = {e: {"transform": [], "identity": [], "random": [], "m": []} for e in exps}
    for i, (row_from, row_to) in enumerate(held):
        e = _exp((row_from, row_to))
        prm = (module.fit([(row_from, row_to)], load_track, _ctx_of, tuple(fit_chroms))
               if per_pair_fit else params_of[e])
        prng = np.random.default_rng([seed, i])
        ctxs, xs, obs = [], [], []
        for c in score_chroms:
            ctxs.append(_ctx_of(row_to, c))
            xs.append(load_track(row_from, c))
            obs.append(load_track(row_to, c))
        cx = _cat_ctx(ctxs)
        x, o = np.concatenate(xs), np.concatenate(obs)

        def pred(cov_to, p):
            return np.concatenate([np.asarray(module.apply(xc.copy(), row_from, cov_to, ctx,
                                                           rng=None, params=p), np.float64)
                                   for xc, ctx in zip(xs, ctxs)])

        pt = pred(row_to, prm)
        rvals, rfirst = [], None
        for _ in range(n_random):
            if random == "params":
                pr = pred(row_to, module.random_params(prng))
            elif random == "swap":
                mine = tuple(row_to.get(k, "") for k in swap_keys)
                pool = [d for d in donors if d["experiment"] != row_to["experiment"]
                        and tuple(d.get(k, "") for k in swap_keys) != mine]
                if not pool:
                    break
                d = pool[int(prng.integers(len(pool)))]
                cov = dict(row_to)
                cov.update({k: d.get(k, "") for k in swap_keys})
                pr = pred(cov, prm)
            else:
                raise ValueError(f"random={random!r}")
            rvals.append(metric_fn(pr, o, cx, x))
            if rfirst is None:
                rfirst = pr
        per[e]["transform"].append(metric_fn(pt, o, cx, x))
        per[e]["identity"].append(metric_fn(x, o, cx, x))
        per[e]["random"].append(float(np.mean(rvals)) if rvals else float("nan"))
        per[e]["m"].append({"transform": metrics(pt, o, cx), "identity": metrics(x, o, cx),
                            "random": metrics(rfirst, o, cx) if rfirst is not None else None})
    seconds_per_pair = (time.time() - t1) / max(len(held), 1)

    rows = []
    for e in exps:
        d = per[e]
        rows.append({"experiment": e, "n_pairs": len(d["transform"]),
                     **{a: float(np.mean(d[a])) for a in ("transform", "identity", "random")}})
    t = np.array([r["transform"] for r in rows])
    ident = np.array([r["identity"] for r in rows])
    rnd = np.array([r["random"] for r in rows])
    gi = _boot(ident - t, n_boot, seed)
    gr = _boot(rnd - t, n_boot, seed + 1)
    mets = {}
    for arm in ("transform", "identity", "random"):
        ms = [m[arm] for e in exps for m in per[e]["m"] if m[arm] is not None]
        mets[arm] = _mean_metrics(ms) if ms else None
    return {"mode": "loo" if mode == "loo" else "val",
            "per_pair_fit": bool(per_pair_fit), "n_fit": n_fit, "n_held": len(exps),
            "transform": float(t.mean()) if t.size else float("nan"),
            "identity": float(ident.mean()) if ident.size else float("nan"),
            "random": float(rnd.mean()) if rnd.size else float("nan"),
            "gain_vs_identity": gi, "gain_vs_random": gr, "metrics": mets,
            "verdict": _verdict_part(gi, gr), "per_experiment": rows,
            "n_random": n_random, "random_kind": random, "metric": metric_fn.__name__,
            "seconds_fit": seconds_fit, "seconds_per_pair": seconds_per_pair}


def score_between(module, rows, metric_fn, swap_keys, **kw) -> dict:
    """`score` on (average_row(assay), base_row) for the given pooled base rows, random = swap."""
    pairs = [(average_row(r["assay"]), r) for r in rows]
    return score(module, pairs, metric_fn, random="swap", swap_keys=tuple(swap_keys), **kw)


def verdict(result) -> str:
    """"pass" | "fail" by the pass rule: both gain intervals lie above 0. For a written result
    (with `parts` and `name`), the chunk verdict recomputed from its gains."""
    if "parts" in result:
        return chunk_verdict(result["parts"], result["name"])
    return _verdict_part(result.get("gain_vs_identity"), result.get("gain_vs_random"))


def _fmt(x) -> str:
    return "-" if x is None or (isinstance(x, float) and not math.isfinite(x)) else f"{x:.4g}"


def _fmt3(g) -> str:
    if not g:
        return "-"
    return f"{_fmt(g[0])} [{_fmt(g[1])}, {_fmt(g[2])}]"


def report_table(result) -> str:
    """Markdown validation table, one line per part; lower metric is better."""
    parts = result["parts"] if "parts" in result else {"main": result}
    lines = ["| part | mode | n_fit | n_held | transform | identity | random | "
             "gain vs identity [95% CI] | gain vs random [95% CI] | verdict |",
             "|---|---|---|---|---|---|---|---|---|---|"]
    for name, p in parts.items():
        lines.append(
            f"| {name} | {p.get('mode', '-')} | {p.get('n_fit', '-')} | {p.get('n_held', 0)} | "
            f"{_fmt(p.get('transform'))} | {_fmt(p.get('identity'))} | {_fmt(p.get('random'))} | "
            f"{_fmt3(p.get('gain_vs_identity'))} | {_fmt3(p.get('gain_vs_random'))} | "
            f"{p.get('verdict', '-')} |")
    return "\n".join(lines)


def _git_sha() -> str:
    if os.environ.get("T412_GIT_SHA"):
        return os.environ["T412_GIT_SHA"]
    try:
        return subprocess.run(["git", "-C", str(REPO), "rev-parse", "HEAD"], capture_output=True,
                              text=True, check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def _jsonable(o):
    if isinstance(o, dict):
        return {str(k): _jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_jsonable(v) for v in o]
    if isinstance(o, np.generic):
        o = o.item()
    if isinstance(o, float) and not math.isfinite(o):
        return None
    return o


def _part_verdict(p) -> str:
    """A part's verdict recomputed from its gain triples; a stub stays "not testable"."""
    if p.get("verdict") == "not testable":
        return "not testable"
    return _verdict_part(p.get("gain_vs_identity"), p.get("gain_vs_random"))


def chunk_verdict(parts, name) -> str:
    """Judged on the pinned parts only, each recomputed from its gains: "pass" if every pinned
    part is present, testable and passes; "not testable" if every pinned part is present and
    not testable; else "fail". Unpinned parts are reported but do not change the verdict."""
    pinned = list(_spec(name)["held"])
    vs = [_part_verdict(parts[k]) if k in parts else "missing" for k in pinned]
    if vs and all(v == "pass" for v in vs):
        return "pass"
    if vs and all(v == "not testable" for v in vs):
        return "not testable"
    return "fail"


def write_result(result, name, out_dir, job_ids) -> None:
    """Write `out_dir/result.json` in the pinned schema. `result` maps part name -> a `score`
    output, or a stub {"verdict": "not testable", "mode": ...} for a part with no pair."""
    parts = {}
    for k, p in result.items():
        q = dict(p)
        q.setdefault("n_held", 0)
        for f in ("mode", "n_fit", "transform", "identity", "random", "gain_vs_identity",
                  "gain_vs_random", "metrics", "verdict"):
            q.setdefault(f, None)
        q["verdict"] = _part_verdict(q)
        parts[k] = q
    sp = [p["seconds_per_pair"] for p in parts.values() if p.get("seconds_per_pair")]
    spec = _spec(name)
    doc = {"name": name, "git_sha": _git_sha(), "slurm_job_ids": [str(j) for j in job_ids],
           "primary_metric": spec["primary_metric"], "identity": spec["identity"],
           "parts": parts, "verdict": chunk_verdict(parts, name),
           "seconds_per_pair": float(np.mean(sp)) if sp else None}
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    (out / "result.json").write_text(json.dumps(_jsonable(doc), indent=1) + "\n")


# ----------------------------------------------------------------------------- done check

def _finite3(g) -> bool:
    return (isinstance(g, list) and len(g) == 3
            and all(isinstance(x, (int, float)) and math.isfinite(x) for x in g))


def check(name, root=None) -> list:
    """Problems with the result of chunk `name` (empty list = done)."""
    d = Path(root) if root else RESULTS / ("_smoke" if name == "smoke" else name)
    f = d / "result.json"
    if not f.exists():
        return [f"{f}: missing"]
    r = json.loads(f.read_text())
    bad = []
    if not r.get("slurm_job_ids"):
        bad.append("slurm_job_ids is empty")
    parts = r.get("parts") or {}
    if name == "smoke":
        for k, n in SMOKE["held"].items():
            p = parts.get(k)
            if p is None:
                bad.append(f"part {k}: missing")
                continue
            if p.get("n_held") != n:
                bad.append(f"part {k}: n_held {p.get('n_held')} != {n}")
            for f in ("metric", "mode"):
                if p.get(f) != SMOKE["parts"][k][f]:
                    bad.append(f"part {k}: {f} {p.get(f)!r} != {SMOKE['parts'][k][f]!r}")
            if p.get("gain_vs_identity") != [0, 0, 0]:
                bad.append(f"part {k}: gain_vs_identity {p.get('gain_vs_identity')} != [0, 0, 0]")
        s = r.get("seconds_per_pair")
        if not (isinstance(s, (int, float)) and math.isfinite(s) and s > 0):
            bad.append(f"seconds_per_pair {s!r} is not a positive number")
        return bad
    if name not in PINNED:
        return [f"{name}: not in PINNED"]
    spec = PINNED[name]
    for k in ("primary_metric", "identity"):
        if r.get(k) != spec[k]:
            bad.append(f"{k} {r.get(k)!r} != pinned {spec[k]!r}")
    for k, n in spec["held"].items():
        p = parts.get(k)
        if p is None:
            bad.append(f"part {k}: missing")
            continue
        elif p.get("n_held") != n:
            bad.append(f"part {k}: n_held {p.get('n_held')} != pinned {n}")
        for f in ("metric", "mode"):
            if p.get(f) != spec["parts"][k][f]:
                bad.append(f"part {k}: {f} {p.get(f)!r} != pinned {spec['parts'][k][f]!r}")
    for k, p in parts.items():
        if p.get("verdict") != _part_verdict(p):
            bad.append(f"part {k}: stored verdict {p.get('verdict')!r} != recomputed "
                       f"{_part_verdict(p)!r}")
    cv = chunk_verdict(parts, name)
    if r.get("verdict") != cv:
        bad.append(f"verdict {r.get('verdict')!r} != recomputed {cv!r}")
    rep = d / "REPORT.md"
    if not rep.exists():
        bad.append(f"{rep}: missing")
    else:
        vs = [ln.strip()[len("Verdict:"):].strip() for ln in rep.read_text().splitlines()
              if ln.strip().startswith("Verdict:")]
        if not vs:
            bad.append("REPORT.md has no Verdict: line")
        elif vs[-1] != r.get("verdict"):
            bad.append(f"verdict {r.get('verdict')!r} != REPORT.md {vs[-1]!r}")
    for k, p in parts.items():
        if p.get("verdict") == "not testable":
            continue
        for g in ("gain_vs_identity", "gain_vs_random"):
            if not _finite3(p.get(g)):
                bad.append(f"part {k}: {g} {p.get(g)} is not a finite triple")
    return bad


def main(argv=None) -> int:
    import argparse
    ap = argparse.ArgumentParser(prog="python -m t412.covfx.common")
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("check", help="done check of one chunk's result.json")
    c.add_argument("name")
    c.add_argument("--dir", default=None, help="result folder (default: cruxvault/results/...)")
    a = ap.parse_args(argv)
    bad = check(a.name, a.dir)
    for b in bad:
        print(f"check {a.name}: {b}")
    print(f"check {a.name}: {'OK' if not bad else 'FAILED'}")
    return 0 if not bad else 1


if __name__ == "__main__":
    sys.exit(main())
