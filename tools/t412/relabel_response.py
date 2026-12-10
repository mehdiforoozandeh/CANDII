"""t412 covariate-response test (D23, D25; plan_v6 chunk C19): does a trained run change its
prediction the way real data change when only the covariate labels of the target change?

    # one checkpoint (Solar, Slurm; GPU or CPU)
    python tools/t412/relabel_response.py predict --run <run dir> --arm <name> --seed <k> \
        --eval-tables <real c3 tables> --eval-dir <fastloop eval dir> --evalset <evalset json> \
        --features <covstudy features h5> --exclude tools/t412/pefold_exclude.txt --out <json> \
        [--chrom chr21] [--device cuda] [--workers 8] [--stride-bins 512] [--max-targets N]
    # every checkpoint -> result.json, pairs.tsv, RESULT.md (laptop; numpy only)
    python tools/t412/relabel_response.py report --inputs <dir of predict jsons> --out-dir <dir> \
        [--arm-test <name>] [--arm-base <name>]

Pairs. Real (parent, view) pairs of one library: the view is a knob view (`crop`, `depth`,
`nodedup`, `mapq`) of a validation experiment (`in_eic = val`, uniform layer) and its parent is a
leave-one-assay-out target of the sparse evalset (split val). Every row that touches a fold
experiment is dropped (rule of `realism.excluded`). Keys: `readlen` (crop 36, crop 50; the test),
and the positive controls `depth0.50`, `depth0.25`, `depth0.125`, `nodedup`, `mapq0`.

Prediction. For each parent target the run predicts the target track from the same inputs (the
evalset job's inputs; the target's own assay in that cell is hidden, as in
`fastloop/fast_score.py`) once per label set: the parent's covariate labels and each view's labels
(all 11 output covariates of the row, `fast_score.apply_override` on `c_out[:, t]`). The
chromosome (`--chrom`, default chr21) is tiled in blocks of 16,384 bins with the run's window and
`--stride-bins` centre crops (`fast_score.Blocks`).

Strata. Valid bins of the covstudy features, minus the ENCODE blacklist. 21 strata: the 9
mappability strata (`mapproxy` classes) and the 12 signal strata of the parent's observed CPM
(`covfx.common._signal_strata`: deciles, top 1 %, top 0.1 %). A stratum enters a pair's score
when the parent's observed sum in it is at least MIN_COUNT reads and every sum is > 0.

Responses, per stratum s (natural log of stratum sums, so no per-bin pseudocount):
  predicted  log(sum mu_view_s / sum mu_parent_s)
  raw        log(sum view_s / sum parent_s)
  null       log(sum T_s / sum parent_s), T = the parent at the view's read count: binomial
             thinning when the view has fewer reads, the parent plus Poisson(parent x (p - 1))
             when it has more (p = view total / parent total). This is the depth-matched null:
             the response a pure depth change of the parent shows, including the sampling
             artifact of strata defined by the parent's own signal.
  real       raw - (null - log p): the real response against the depth-matched null, with the
             global depth shift log p kept.
Pair scores:
  r           Pearson(predicted, real) over strata (shape agreement; 0 when the predicted
              response is constant, i.e. a model with no response); r_raw uses raw instead
  gain_none   RMSE(0 - real) - RMSE(predicted - real): error reduction against a model with no
              response (> 0: the run responds in the right direction and size)
  gain_null   RMSE(log p - real) - RMSE(predicted - real): the same against a depth-only
              response (the global read-count ratio in every stratum)
  real_excess RMS(real - log p): size of the real response beyond depth; null_noise = SD of the
              null over strata, the sampling floor of the raw response
Aggregation. Per pair, the mean over the seeds of an arm; per experiment, the mean over its pairs
of a key; then the mean over experiments with a 95 % bootstrap interval (10,000 resamples over
experiments, seed 0). The arm difference (test - base) is formed per experiment before the
bootstrap. Noise floor of a 3-seed mean: seeds 0-2 minus seeds 3-5 of one arm, same bootstrap.

Verdict (key `readlen`, test arm against base arm): `responds` when the intervals of both the r
difference and the gain_none difference lie above 0; `does not respond` when neither does;
`mixed` when exactly one does.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import sys
import time
import zlib
from pathlib import Path

import numpy as np

KEYS = ("readlen", "depth0.50", "depth0.25", "depth0.125", "nodedup", "mapq0")
N_MAP, N_SIGNAL = 9, 12
N_STRATA = N_MAP + N_SIGNAL
MIN_COUNT = 100.0
N_BOOT = 10_000
BLOCK_BINS = 16384
NULL_SEED = 7
SCHEMA = "t412.relabel_response.v1"
ARM_TEST = "v3_anchored_labelonly__real_aug_syn_f0.1"
ARM_BASE = "original_aug"
ARM_TEXT = {
    ARM_TEST: (
        "label-only control arm (v3, share 0.1): real training rows and their augmented views "
        "plus version-3 anchored planted-biology synthetic tracks generated with label-only "
        "priors, at a synthetic window share of 0.1. The views of one synthetic track differ "
        "only in their covariate labels and the read-length / run-type mappability those labels "
        "imply (tools/t412/SYNTHGEN.md, \"Shape variation and the label-only control\"). It is "
        "not real tracks with synthetic labels. D25: registered as \"planted-biology synthetic "
        "(v3, label variation only)\", the bar the v6 generator must beat"),
    ARM_BASE: ("baseline: real training rows and their augmented views (knob views), no "
               "synthetic tracks"),
}


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


# ----------------------------------------------------------------------------- pairs

def read_rows(path) -> list:
    with open(path, newline="", encoding="utf-8") as fh:
        return [dict(r) for r in csv.DictReader(fh, delimiter="\t")]


def exclude_ids(path) -> set:
    ids = {ln.split("#", 1)[0].strip() for ln in open(path, encoding="utf-8")} - {""}
    if not ids:
        raise ValueError(f"{path}: no experiment ids")
    return ids


def excluded(r: dict, xids: set) -> bool:
    """The rule of realism.excluded / covfx.common.load_rows."""
    keys = (r.get("experiment"), r.get("measurement_id"), r.get("parent_measurement_id"),
            r.get("reads_subset_of"))
    return any((v or "").split(".", 1)[0] in xids for v in keys)


def pair_key(view: dict) -> tuple:
    """(key, sub) of a knob view: crop -> ("readlen", "crop36"); depth -> ("depth0.50", ...)."""
    k, v = view.get("arm_knob", ""), view.get("arm_value", "")
    if k == "crop":
        return "readlen", f"crop{v}"
    if k == "depth":
        return f"depth{v}", f"depth{v}"
    if k == "nodedup":
        return "nodedup", "nodedup"
    if k == "mapq":
        return "mapq0", "mapq0"
    return None, None


def build_pairs(rows: list, xids: set, targets=None) -> list:
    """Pair dicts {"key", "sub", "experiment", "parent", "view"} (parent, view: rows) of uniform
    validation knob views whose parent is present (and in `targets` when given); every row that
    touches a fold experiment is dropped."""
    by = {r["measurement_id"]: r for r in rows if not excluded(r, xids)}
    out = []
    for r in rows:
        if excluded(r, xids) or r.get("layer") != "uniform" or r.get("in_eic") != "val":
            continue
        key, sub = pair_key(r)
        if key is None:
            continue
        p = by.get(r.get("parent_measurement_id", ""))
        if p is None or (targets is not None and p["measurement_id"] not in targets):
            continue
        out.append({"key": key, "sub": sub, "experiment": r["experiment"], "parent": p,
                    "view": r})
    return sorted(out, key=lambda d: d["view"]["measurement_id"])


# ----------------------------------------------------------------------------- strata, sums

def signal_strata(parent_cpm: np.ndarray) -> np.ndarray:
    """covfx.common._signal_strata: 12 classes by stable rank (deciles, top 1 %, top 0.1 %)."""
    n = parent_cpm.shape[0]
    order = np.argsort(parent_cpm, kind="stable")
    q = np.empty(n, np.float64)
    q[order] = np.arange(n) / max(n, 1)
    cls = np.minimum((q * 10).astype(np.int64), 9)
    cls[q >= 0.99] = 10
    cls[q >= 0.999] = 11
    return cls


def strata(parent: np.ndarray, mapcls: np.ndarray, valid: np.ndarray) -> tuple:
    """(map class, signal class) per bin, full length, -1 outside `valid`."""
    m = np.full(parent.shape[0], -1, np.int64)
    s = np.full(parent.shape[0], -1, np.int64)
    m[valid] = np.asarray(mapcls, np.int64)[valid]
    x = np.asarray(parent, np.float64)[valid]
    tot = x.sum()
    s[valid] = signal_strata(x * (1e6 / tot) if tot > 0 else x)
    return m, s


def stratum_sums(x: np.ndarray, mcls: np.ndarray, scls: np.ndarray) -> np.ndarray:
    """float64[21]: sums of x over the 9 map strata, then the 12 signal strata (class -1 out)."""
    x = np.asarray(x, np.float64)
    a = np.bincount(mcls[mcls >= 0], weights=x[mcls >= 0], minlength=N_MAP)[:N_MAP]
    b = np.bincount(scls[scls >= 0], weights=x[scls >= 0], minlength=N_SIGNAL)[:N_SIGNAL]
    return np.concatenate([a, b])


def depth_null(parent: np.ndarray, p: float, rng) -> np.ndarray:
    """The parent at a fraction p of its reads: binomial thinning (p <= 1) or the parent plus
    Poisson(parent x (p - 1)) (p > 1)."""
    x = np.rint(np.maximum(np.asarray(parent, np.float64), 0)).astype(np.int64)
    if p <= 1.0:
        return rng.binomial(x, max(p, 0.0)).astype(np.float64)
    return (x + rng.poisson(x * (p - 1.0))).astype(np.float64)


# ----------------------------------------------------------------------------- scores

def pearson0(a, b) -> float:
    """Pearson r; 0 when `a` is constant (no response), NaN when `b` is constant."""
    a = np.asarray(a, np.float64)
    b = np.asarray(b, np.float64)
    a, b = a - a.mean(), b - b.mean()
    sa, sb = float(np.dot(a, a)), float(np.dot(b, b))
    if sa <= 1e-24:
        return 0.0
    if sb <= 1e-24:
        return float("nan")
    return float(np.dot(a, b) / math.sqrt(sa * sb))


def responses(s: dict) -> dict:
    """s: 21-vectors "parent", "view", "null", "pred_parent", "pred_view" -> per-stratum log
    responses on the usable strata (parent sum >= MIN_COUNT, every sum > 0). `real` is the raw
    real response minus the null's per-stratum deviation from the global depth ratio:
    real = log(view_s / parent_s) - (log(null_s / parent_s) - log p), p = view / parent total
    (the 9 map strata cover every valid bin). This removes the sampling artifact a pure depth
    change shows in strata defined by the parent's own signal, and keeps the global depth shift."""
    v = {k: np.asarray(s[k], np.float64) for k in ("parent", "view", "null", "pred_parent",
                                                    "pred_view")}
    ok = v["parent"] >= MIN_COUNT
    for k in v:
        ok &= v[k] > 0
    tp, tv = v["parent"][:N_MAP].sum(), v["view"][:N_MAP].sum()
    logp = float(np.log(tv / tp)) if tp > 0 and tv > 0 else float("nan")
    raw = np.log(v["view"][ok] / v["parent"][ok])
    null = np.log(v["null"][ok] / v["parent"][ok])
    return {"ok": ok, "logp": logp, "raw": raw, "null": null, "real": raw - (null - logp),
            "pred": np.log(v["pred_view"][ok] / v["pred_parent"][ok])}


def rmse(d) -> float:
    d = np.asarray(d, np.float64)
    return float(np.sqrt(np.mean(d * d))) if d.size else float("nan")


def pair_score(s: dict) -> dict:
    R = responses(s)
    real, null, pred, logp = R["real"], R["null"], R["pred"], R["logp"]
    n = int(real.size)
    if n < 3 or not np.isfinite(logp):
        nan = float("nan")
        return {"n_strata": n, "r": nan, "gain_none": nan, "gain_null": nan, "rmse_model": nan,
                "rmse_none": nan, "rmse_null": nan, "real_excess": nan, "null_noise": nan,
                "r_raw": nan, "log_depth_ratio": nan}
    e_model, e_none, e_null = rmse(pred - real), rmse(real), rmse(logp - real)
    return {"n_strata": n, "r": pearson0(pred, real), "gain_none": e_none - e_model,
            "gain_null": e_null - e_model, "rmse_model": e_model, "rmse_none": e_none,
            "rmse_null": e_null, "real_excess": rmse(real - logp),
            "null_noise": float(np.std(null)), "r_raw": pearson0(pred, R["raw"]),
            "log_depth_ratio": logp}


def boot_mean(d, seed=0) -> list:
    """[mean, 2.5 %, 97.5 %] over N_BOOT resamples (with replacement) of the finite values."""
    d = np.asarray(d, np.float64)
    d = d[np.isfinite(d)]
    if d.size == 0:
        return [float("nan")] * 3
    rng = np.random.default_rng(seed)
    means = d[rng.integers(0, d.size, (N_BOOT, d.size))].mean(1)
    lo, hi = np.percentile(means, [2.5, 97.5])
    return [float(d.mean()), float(lo), float(hi)]


def verdict(diff_r: list, diff_gain: list) -> str:
    up = [bool(np.isfinite(g[1]) and g[1] > 0) for g in (diff_r, diff_gain)]
    return "responds" if all(up) else ("mixed" if any(up) else "does not respond")


# ----------------------------------------------------------------------------- model side

def _fast_score():
    here = Path(__file__).resolve().parent / "fastloop"
    if str(here) not in sys.path:
        sys.path.insert(0, str(here))
    import fast_score
    return fast_score


def forward_variants(model, batch: dict, t: int, variants: list, infer_batch: int,
                     device="cpu") -> list:
    """Predicted means of track t, float64 [B, L], one array per label set in `variants`
    ({c_out column: value}); the inputs never change (`fast_score.apply_override`)."""
    import torch
    FS = _fast_score()
    out = []
    for values in variants:
        b = FS.apply_override(batch, t, values)
        B = b["c_out"].shape[0]
        parts = []
        for b0 in range(0, B, infer_batch):
            sub = {k: (v[b0:b0 + infer_batch].to(device) if torch.is_tensor(v) else v)
                   for k, v in b.items()}
            with torch.no_grad():
                o = model(sub)
            parts.append(o["mu"][:, :, t].double().cpu().numpy())
        out.append(np.concatenate(parts, 0))
    return out


def stitch(mu_tiles: np.ndarray, tl: list, s0: int, n: int) -> np.ndarray:
    """Centre crops of the tile predictions -> float64 [n] of the block starting at s0."""
    mu = np.empty(n)
    for q, (w, lo, hi) in enumerate(tl):
        mu[lo - s0:hi - s0] = mu_tiles[q, lo - w:hi - w]
    return mu


def blocks_of(n: int, L: int, rb: int = BLOCK_BINS) -> list:
    """(start, length) blocks covering [0, n); a last block shorter than L joins its neighbour."""
    out = [(s, min(rb, n - s)) for s in range(0, n, rb)]
    if len(out) > 1 and out[-1][1] < L:
        s, m = out.pop()
        out[-1] = (out[-1][0], out[-1][1] + m)
    return out


def _read_chrom(row: dict, chrom: str, n: int) -> np.ndarray:
    import h5py
    p = row.get("counts_path", "")
    p = p[3:] if p.startswith("h5:") else p
    with h5py.File(p, "r") as f:
        x = f[chrom][:n].astype(np.float64)
    if x.shape[0] < n:
        x = np.concatenate([x, np.zeros(n - x.shape[0])])
    return x


def _r(v) -> list:
    return [float(f"{x:.7g}") for x in np.asarray(v, np.float64)]


def predict(run, arm, seed, eval_tables, eval_dir, evalset, features, exclude, out,
            chrom="chr21", device="cuda", workers=8, stride=512, infer_batch=32,
            max_targets=None) -> dict:
    import torch
    from minicandi import contract as K
    from minicandi.covariates import CovariateEncoder, load_covariates_json
    from minicandi.dataset import OnionDataset
    from minicandi.registry import load_run
    from t412.covfx import common as CF
    FS = _fast_score()
    t0 = time.time()
    run, eval_dir, eval_tables = Path(run), Path(eval_dir), Path(eval_tables)
    rj = json.loads((run / "run.json").read_text(encoding="utf-8"))
    train_tables = Path(rj["tables"])
    model, config = load_run(run, map_location=device)
    model.eval()
    cfg = dict(config)
    cfg.update({"chroms": [chrom], "allow_blind": False, "evalset": str(evalset),
                "average_h5": str(eval_dir / "core_average.h5"),
                "genome_dir": str(eval_tables.parent.parent / "genome")})
    enc = CovariateEncoder(load_covariates_json(train_tables / "covariates.json"))
    ev = json.loads(Path(evalset).read_text(encoding="utf-8"))
    ds = OnionDataset(eval_tables, "val", cfg, seed=0)
    ds.encoder = enc                                  # the run's own vocabulary
    jobs = {j["target"]: j for j in FS.evalset_jobs(ds, ev, "val")}
    xids = exclude_ids(exclude)
    pairs = build_pairs(read_rows(eval_tables / "measurements.tsv"), xids, set(jobs))
    targets = sorted({p["parent"]["measurement_id"] for p in pairs})[: max_targets or None]
    pairs = [p for p in pairs if p["parent"]["measurement_id"] in targets]
    valid_f, _, mapcls_f = CF._feat(str(features), chrom)
    n = min(ds.n_bins[chrom], valid_f.shape[0])
    valid = valid_f[:n].copy()
    bl = FS.blacklist_bins().get(chrom)
    if bl is not None and len(bl):
        valid[bl[bl < n]] = False
    L = ds.L
    log(f"{run}: {len(targets)} targets, {len(pairs)} pairs, {chrom} {n} bins "
        f"({int(valid.sum())} valid), L {L}, stride {stride}")

    def labels(row):
        return {i: float(v) for i, v in enumerate(enc.c_out(row))}

    T = {}
    for tid in targets:
        prow = ds.rows[tid]
        par = _read_chrom(prow, chrom, n)
        mcls, scls = strata(par, mapcls_f[:n], valid)
        views = [p for p in pairs if p["parent"]["measurement_id"] == tid]
        tot_p = float(par[valid].sum())
        recs = []
        for p in views:
            vw = _read_chrom(p["view"], chrom, n)
            ratio = float(vw[valid].sum()) / tot_p if tot_p > 0 else 1.0
            rng = np.random.default_rng([NULL_SEED, zlib.crc32(
                p["view"]["measurement_id"].encode())])
            nul = depth_null(par, ratio, rng)
            recs.append({"view": p["view"]["measurement_id"], "key": p["key"], "sub": p["sub"],
                         "experiment": p["experiment"], "depth_ratio": ratio,
                         "labels": dict(zip(K.META_COLUMNS, labels(p["view"]).values())),
                         "view_sum": stratum_sums(vw * valid, mcls, scls),
                         "null_sum": stratum_sums(nul * valid, mcls, scls)})
        T[tid] = {"row": prow, "mcls": mcls, "scls": scls, "views": recs,
                  "variants": [labels(prow)] + [labels(p["view"]) for p in views],
                  "parent_sum": stratum_sums(par * valid, mcls, scls),
                  "pred": [np.zeros(N_STRATA) for _ in range(len(views) + 1)]}
    log(f"real tracks read in {time.time() - t0:.0f} s")

    items = [(jobs[tid], chrom, s0, m) for tid in targets for s0, m in blocks_of(n, L)]
    loader = torch.utils.data.DataLoader(FS.Blocks(ds, items, L, stride), batch_size=None,
                                         num_workers=workers, shuffle=False,
                                         prefetch_factor=4 if workers else None)
    t1 = time.time()
    for i, it in enumerate(loader):
        job, _, s0, m = items[it["k"]]
        d = T[job["target"]]
        t = K.TRACK_INDEX[d["row"]["assay"]]
        mus = forward_variants(model, it["batch"], t, d["variants"], infer_batch, device)
        keep = valid[s0:s0 + m]
        mc, sc = d["mcls"][s0:s0 + m], d["scls"][s0:s0 + m]
        for k, mt in enumerate(mus):
            d["pred"][k] += stratum_sums(stitch(mt, it["tiles"], s0, m) * keep, mc, sc)
        if (i + 1) % 50 == 0 or i + 1 == len(items):
            el = time.time() - t1
            log(f"{i + 1}/{len(items)} blocks in {el:.0f} s, "
                f"ETA {el / (i + 1) * (len(items) - i - 1):.0f} s")

    res = {"schema": SCHEMA, "run": str(run.resolve()), "arm": arm, "seed": int(seed),
           "chrom": chrom, "n_bins": int(n), "n_valid": int(valid.sum()), "stride_bins": stride,
           "min_count": MIN_COUNT, "n_excluded_experiments": len(xids),
           "train_tables": str(train_tables), "eval_tables": str(eval_tables),
           "evalset": str(evalset), "strata": [f"map{i}" for i in range(N_MAP)]
           + [f"signal{i}" for i in range(N_SIGNAL)], "targets": []}
    for tid in targets:
        d = T[tid]
        res["targets"].append({
            "target": tid, "assay": d["row"]["assay"], "cell": d["row"]["cell"],
            "parent_sum": _r(d["parent_sum"]), "pred_parent_sum": _r(d["pred"][0]),
            "views": [{**{k: v for k, v in rec.items() if not k.endswith("_sum")},
                       "view_sum": _r(rec["view_sum"]), "null_sum": _r(rec["null_sum"]),
                       "pred_view_sum": _r(d["pred"][k + 1])}
                      for k, rec in enumerate(d["views"])]})
    res["wall_seconds"] = time.time() - t0
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, separators=(",", ":")), encoding="utf-8")
    log(f"wrote {out} in {res['wall_seconds']:.0f} s")
    return res


# ----------------------------------------------------------------------------- report

def pair_rows(preds: list) -> list:
    """Per (arm, seed, view) score rows from predict outputs."""
    out = []
    for P in preds:
        for t in P["targets"]:
            for v in t["views"]:
                s = {"parent": t["parent_sum"], "view": v["view_sum"], "null": v["null_sum"],
                     "pred_parent": t["pred_parent_sum"], "pred_view": v["pred_view_sum"]}
                out.append({"arm": P["arm"], "seed": int(P["seed"]), "view": v["view"],
                            "key": v["key"], "sub": v["sub"], "experiment": v["experiment"],
                            "assay": t["assay"], **pair_score(s)})
    return out


def _exp_means(rows: list, arm: str, key: str, metric: str, seeds=None) -> dict:
    """experiment -> mean over its pairs of the seed-mean of `metric`."""
    per_view: dict = {}
    for r in rows:
        if r["arm"] == arm and r["key"] == key and (seeds is None or r["seed"] in seeds):
            per_view.setdefault((r["experiment"], r["view"]), []).append(r[metric])
    per_exp: dict = {}
    for (e, _), vals in per_view.items():
        a = np.asarray(vals, np.float64)
        if np.isfinite(a).any():
            per_exp.setdefault(e, []).append(float(np.nanmean(a)))
    return {e: float(np.mean(v)) for e, v in per_exp.items()}


def _diff(a: dict, b: dict) -> list:
    return [a[e] - b[e] for e in sorted(set(a) & set(b))]


def aggregate(rows: list, arm_test: str = ARM_TEST, arm_base: str = ARM_BASE) -> dict:
    res = {"arm_test": arm_test, "arm_base": arm_base,
           "seeds_per_arm": {a: sorted({r["seed"] for r in rows if r["arm"] == a})
                             for a in (arm_test, arm_base)}, "keys": {}}
    halves = {}
    for a, s in res["seeds_per_arm"].items():
        halves[a] = (set(s[: len(s) // 2]), set(s[len(s) // 2:]))
    for key in KEYS:
        kr = [r for r in rows if r["key"] == key]
        if not kr:
            continue
        K = {"n_experiments": len({r["experiment"] for r in kr}),
             "n_pairs": len({r["view"] for r in kr}),
             "median_n_strata": float(np.median([r["n_strata"] for r in kr]))}
        for metric in ("r", "gain_none", "gain_null"):
            t = _exp_means(rows, arm_test, key, metric)
            b = _exp_means(rows, arm_base, key, metric)
            K[metric] = {"test": boot_mean(list(t.values())), "base": boot_mean(list(b.values())),
                         "diff": boot_mean(_diff(t, b))}
            for a, tag in ((arm_test, "floor_test"), (arm_base, "floor_base")):
                h0, h1 = halves[a]
                K[metric][tag] = boot_mean(_diff(_exp_means(rows, a, key, metric, h0),
                                                 _exp_means(rows, a, key, metric, h1)))
        for metric in ("real_excess", "null_noise"):
            K[metric] = boot_mean(list(_exp_means(rows, arm_base, key, metric).values()))
        K["verdict"] = verdict(K["r"]["diff"], K["gain_none"]["diff"])
        res["keys"][key] = K
    rl = res["keys"].get("readlen")
    res["verdict"] = rl["verdict"] if rl else "does not respond"
    return res


def _f(x, p=3) -> str:
    return "-" if x is None or not np.isfinite(x) else f"{x:+.{p}f}"


def _g(g) -> str:
    return f"{_f(g[0])} [{_f(g[1])}, {_f(g[2])}]"


def markdown(res: dict, meta: dict) -> str:
    at, ab = res["arm_test"], res["arm_base"]
    seeds = "; ".join(f"`{a}` seeds {s}" for a, s in res["seeds_per_arm"].items())
    L = ["# Covariate-response test of the label-only control arm (t412, D23, D25)", "",
         "What each arm contains:", "",
         f"- test arm `{at}`: {ARM_TEXT.get(at, at)}.",
         f"- base arm `{ab}`: {ARM_TEXT.get(ab, ab)}.", "",
         f"Checkpoints: {seeds}. Existing checkpoints only; no training.", "",
         "Method (`tools/t412/relabel_response.py`, docstring). Each run predicts the parent "
         "target twice from the same inputs: once with the parent's covariate labels, once "
         "with the view's labels. The predicted response is the log ratio of the predicted "
         "stratum sums. The real response is the log ratio of the real view and parent stratum "
         f"sums. Strata are 9 mappability and 12 parent-signal strata on {meta['chrom']} (valid "
         "bins minus the blacklist; a stratum needs >= 100 parent reads). r = Pearson over "
         "strata. gain_none = RMSE of a no-response model minus RMSE of the run (> 0 is "
         "better). gain_null = the same against a depth-only response (the read-count ratio "
         "in every stratum). The real response is taken against the depth-matched null (the "
         "parent at the view's read count), which removes the sampling artifact of "
         "parent-signal strata. A value is the mean over experiments of seed-mean pair scores, "
         "with a 95 % bootstrap interval over experiments. diff = test - base, per experiment. "
         "floor = the first half of an arm's seeds minus the second half (noise floor of a "
         "3-seed mean; a 6-seed arm mean has about 1/sqrt(2) of it). Fold experiments "
         f"excluded: {meta['n_excluded_experiments']}.", "",
         "| key | exps | pairs | metric | test | base | diff (test - base) | floor test | "
         "floor base |", "|---|---|---|---|---|---|---|---|---|"]
    for key, K in res["keys"].items():
        for metric in ("r", "gain_none", "gain_null"):
            m = K[metric]
            L.append(f"| {key} | {K['n_experiments']} | {K['n_pairs']} | {metric} | "
                     f"{_g(m['test'])} | {_g(m['base'])} | {_g(m['diff'])} | "
                     f"{_g(m['floor_test'])} | {_g(m['floor_base'])} |")
    L += ["", "Size of the real response beyond depth (RMS of real - log p, natural log), and "
          "its sampling floor (SD of the null over strata):", "",
          "| key | real_excess | null_noise | key verdict (test vs base) |", "|---|---|---|---|"]
    for key, K in res["keys"].items():
        L.append(f"| {key} | {_g(K['real_excess'])} | {_g(K['null_noise'])} | {K['verdict']} |")
    L += ["", "Verdict rule (key `readlen`, test arm against base arm): `responds` when the 95 % "
          "intervals of both the r difference and the gain_none difference lie above 0; `does "
          "not respond` when neither does; `mixed` when exactly one does.", "",
          f"Verdict: {res['verdict']}"]
    return "\n".join(L) + "\n"


def report(inputs, out_dir, arm_test=ARM_TEST, arm_base=ARM_BASE) -> dict:
    files = sorted(Path(inputs).glob("*.json"))
    preds = [json.loads(f.read_text(encoding="utf-8")) for f in files]
    keep = [(f, p) for f, p in zip(files, preds) if p.get("schema") == SCHEMA]
    if not keep:
        raise SystemExit(f"{inputs}: no {SCHEMA} files")
    preds = [p for _, p in keep]
    rows = pair_rows(preds)
    res = aggregate(rows, arm_test, arm_base)
    meta = {"chrom": preds[0]["chrom"],
            "n_excluded_experiments": preds[0]["n_excluded_experiments"]}
    res.update({"schema": SCHEMA + ".result", "inputs": [f.name for f, _ in keep], **meta,
                "min_count": MIN_COUNT, "n_boot": N_BOOT})
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "result.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
    cols = ["arm", "seed", "key", "sub", "experiment", "assay", "view", "n_strata", "r",
            "gain_none", "gain_null", "rmse_model", "rmse_none", "rmse_null", "real_excess",
            "null_noise", "r_raw", "log_depth_ratio"]
    with open(out_dir / "pairs.tsv", "w", encoding="utf-8") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in sorted(rows, key=lambda r: (r["arm"], r["seed"], r["view"])):
            fh.write("\t".join(f"{r[c]:.6g}" if isinstance(r[c], float) else str(r[c])
                               for c in cols) + "\n")
    (out_dir / "RESULT.md").write_text(markdown(res, meta), encoding="utf-8")
    return res


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("predict")
    for k in ("--run", "--arm", "--eval-tables", "--eval-dir", "--evalset", "--features",
              "--exclude", "--out"):
        p.add_argument(k, required=True)
    p.add_argument("--seed", type=int, required=True)
    p.add_argument("--chrom", default="chr21")
    p.add_argument("--device", default="cuda")
    p.add_argument("--workers", type=int, default=8)
    p.add_argument("--stride-bins", type=int, default=512)
    p.add_argument("--infer-batch", type=int, default=32)
    p.add_argument("--max-targets", type=int, default=None)
    r = sp.add_parser("report")
    r.add_argument("--inputs", required=True)
    r.add_argument("--out-dir", required=True)
    r.add_argument("--arm-test", default=ARM_TEST)
    r.add_argument("--arm-base", default=ARM_BASE)
    a = ap.parse_args(argv)
    if a.cmd == "predict":
        predict(a.run, a.arm, a.seed, a.eval_tables, a.eval_dir, a.evalset, a.features,
                a.exclude, a.out, a.chrom, a.device, a.workers, a.stride_bins, a.infer_batch,
                a.max_targets)
    else:
        res = report(a.inputs, a.out_dir, a.arm_test, a.arm_base)
        print(f"Verdict: {res['verdict']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
