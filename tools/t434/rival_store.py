"""t434 C10: a rival's point predictions -> an NB prediction store the ICC scorer reads (plan I9).

A rival (the Average, eDICE, ChromImpute, Avocado) predicts one mean track per target and no count
distribution. This module turns those means into the prediction store of
`tools/onion_eval/predict_store.py`, so the metric phase (`score.py --phase metrics`, job script
slurm/onion_eval/score.sh) scores the rival as it scores a model, and the row enters the ICC board.

    python -m tools.t434.rival_store average --run RUN --evalset E --out PRED
        The Average: the scorer's own position average (`score.Scorer` with main
        "position_average": the leave-one-cell-out mean rate of the training base views, scaled to
        the target's own C' depth) of every imputation-item target, on the eval set's regions and
        on its fit_regions. Skips a target whose file exists.
    python -m tools.t434.rival_store fit-dispersion --pred PRED --run RUN --evalset E --out fit.json
        One NB size n per assay (ML with the mean held fixed, `onion_eval.baselines._fit_size`),
        fitted on the observed counts of the eval set's validation targets (every scored item
        target and control target; an assay carried only by a defective row is fitted on that
        row, recorded) at the eval set's fit_regions, against the rival's `mu_fit` there. Never
        reads a scored region.
    python -m tools.t434.rival_store build --pred PRED --run RUN --evalset E --dispersion fit.json
        --out STORE [--pairs-from STORE0] [--workers N]
        The store. Item requests: mu = max(rival mu, PRED_FLOOR), n = the assay's fitted size;
        `ctl_mu` (a request that needs the predicted control) = the scorer's training-average
        control at the target's C' depth (`Scorer._average_control_rate`, as the scorer gives the
        position average, F4). Pair requests (correction, replicate, same-view): the scorer's
        `depth_only_scaling` reference (n, mu), i.e. "no correction": a rival cannot change its
        output with the covariates, so its correction gap closed is 0 by construction.
        `--pairs-from` copies the pair files of an earlier rival store of the same scoring
        (identity and request hash checked); the pair arrays do not depend on the rival.
        `--workers N` forks N processes over the pair requests. A rerun into an unfinished store of
        the same build resumes (stored requests are skipped only on the pair path; items are cheap).
    python -m tools.t434.rival_store prepare [--average] --pred PRED --run RUN --evalset E
        --dispersion fit.json --out STORE [--pairs-from STORE0] [--workers N]
        The store job of slurm/t434/rival_score.sh: average (with --average), fit-dispersion
        (when fit.json is absent), build.

Prediction files (`PRED/<target>.npz`, one per target, any rival): `mu` float32 [n regions x
region_bins] on the eval set's `regions`, `mu_fit` float32 [n fit_regions x region_bins] on its
`fit_regions` (the position panel of the glossary), `assay` (str). Bin order: region order, then
position. `--run` gives the store its identity (the metric phase is called with the same `--run`):
the run's tables hash and config decide the request list; its checkpoint is never read.

STORE.json: the identity keys of predict_store (`run`, `run_tables_sha256`, `evalset_sha256`,
`tables_sha256`), settings `device` "rival", `infer_batch` null, `tf32` and `amp` false, no
`ckpt_sha256` (the metric phase warns and records null), and a `rival` block (pred dir, dispersion
file and its sha256, correction "no correction: depth_only_scaling").
"""
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import sys
import time
from collections import defaultdict
from contextlib import contextmanager
from pathlib import Path

import numpy as np

_TOOLS = Path(__file__).resolve().parents[1]
if str(_TOOLS) not in sys.path:
    sys.path.insert(0, str(_TOOLS))

ITEM_REGIME_FIT = "leave_one_assay_out"     # the headline regime: its item job is kept per target
NO_CORRECTION = "no correction: the scorer's depth_only_scaling reference on every pair request"
GUARDRAIL_NA = {"hidden_input_max_abs_change": None, "unavailable_input_max_abs_change": None,
                "same_view_copy_gain": None, "same_view_copy_gain_flag": None,
                "copy_leak_pass": None, "same_view_copy_gain_spread_ok": None,
                "part1_wiring_pass": None,
                "reason": "not applicable: a rival store holds point predictions made outside this "
                          "scorer; no hidden input is read through it"}
RIVAL_SETTINGS = {"device": "rival", "infer_batch": None, "tf32": False, "amp": False}


def _log(*m):
    print(time.strftime("%H:%M:%S"), *m, flush=True)


def _sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


# ------------------------------------------------------------------------------------ pure parts

def fit_dispersion(targets: dict, split_of: dict, fit_regions: list, pred_fit, read_obs,
                   want_split: str = "val") -> dict:
    """One NB size per assay. `targets` {target: assay}; `split_of` {target: in_eic};
    `pred_fit(target)` -> float [n fit_regions x bins]; `read_obs(target, chrom, start)` -> counts
    [bins] of one fit region. Refuses a target that is not a `want_split` library. Returns
    {assay: {"n", "targets", "bins"}}."""
    from onion_eval.baselines import PRED_FLOOR, _fit_size
    bad = sorted(t for t in targets if split_of.get(t) != want_split)
    if bad:
        raise ValueError(f"fit-dispersion reads only {want_split} libraries; not {want_split}: "
                         f"{bad[:5]}")
    if not fit_regions:
        raise ValueError("the eval set has no fit_regions: nothing to fit on")
    ms, ys, who = defaultdict(list), defaultdict(list), defaultdict(list)
    for t in sorted(targets):
        m = np.asarray(pred_fit(t), np.float64)
        if m.shape[0] != len(fit_regions):
            raise ValueError(f"{t}: mu_fit has {m.shape[0]} regions, the eval set {len(fit_regions)}")
        y = np.stack([np.asarray(read_obs(t, c, s), np.float64) for c, s in fit_regions])
        if y.shape != m.shape:
            raise ValueError(f"{t}: mu_fit shape {m.shape} != observed {y.shape}")
        ok = np.isfinite(m)
        ms[targets[t]].append(np.maximum(m[ok], PRED_FLOOR))
        ys[targets[t]].append(y[ok])
        who[targets[t]].append(t)
    out = {}
    for a in sorted(ms):
        m, y = np.concatenate(ms[a]), np.concatenate(ys[a])
        out[a] = {"n": float(_fit_size(m, y)), "targets": who[a], "bins": int(m.size)}
    return out


def _write_npz(path: Path, **arrs) -> None:
    from onion_eval import predict_store as P
    P._atomic_write(path, lambda fh: np.savez(fh, **arrs))


# ------------------------------------------------------------------------------------ scorer side

def _scorers(run, evalset, log, mains=("model",)):
    """Scorers of the metric phase's shape for `run` (config and tables hash from the run; the
    same-view pass on). main "model" is built with a store path, so its requests are the metric
    phase's; any other main is a training-free reference on the same tables."""
    from onion_eval import score as S
    cfg, sha = S.run_config(run), S.run_tables_sha256(run)
    out = {}
    for m in mains:
        kw = {"pred_store": "/nonexistent/rival_store", "store_run": run} if m == "model" else {}
        out[m] = S.Scorer(evalset, main=m, config=cfg, run_tables_sha256=sha, same_view=True,
                          log=log, **kw)
    return out


@contextmanager
def _on_regions(sc, regions):
    """Point `sc` at other regions (the fit regions) for `_job_arrays`; caches dropped both ways."""
    old = sc.regions

    def clear():
        sc._pa_cache.clear()
        sc._pa_ctl_rate.clear()
        sc._region, sc._rc = None, {}
    sc.regions = list(regions)
    clear()
    try:
        yield sc
    finally:
        sc.regions = old
        clear()


def _item_targets(reqs) -> dict:
    """{target: first item job of it}, the leave-one-assay-out job preferred."""
    out = {}
    for r in reqs:
        j = r["job"]
        if r["key"].startswith("item/") and (j["target"] not in out
                                             or j.get("regime") == ITEM_REGIME_FIT):
            out[j["target"]] = j
    return out


def _main_mu(sc, job) -> np.ndarray:
    """main.mu of `sc` for an item job over `sc.regions`, [n regions x rb]. The job's inputs are
    dropped: a training-free main reads only the target's covariates and counts."""
    res = sc._job_arrays(dict(job, inputs=[]), ())
    return np.asarray(res["main.mu"], np.float64).reshape(len(sc.regions), sc.rb)


def average(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="rival_store average")
    ap.add_argument("--run", required=True)
    ap.add_argument("--evalset", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    from onion_eval import predict_store as P
    sc = _scorers(a.run, a.evalset, _log, ("model", "position_average"))
    reqs = P.requests(sc["model"])
    pa = sc["position_average"]
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    jobs = _item_targets(reqs)
    by_assay = defaultdict(list)
    for t in sorted(jobs):
        if not (out / f"{t}.npz").is_file():
            by_assay[pa._row(t)["assay"]].append(t)
    t0, done = time.time(), 0
    for assay in sorted(by_assay):       # one position-average fit per (assay, region)
        ts = by_assay[assay]
        pa._pa_keep_cells = {pa._row(t)["cell"] for t in ts}   # the scorer's SM memory bound
        mu = {t: _main_mu(pa, jobs[t]) for t in ts}
        with _on_regions(pa, pa.fit_regions):
            fit = {t: _main_mu(pa, jobs[t]) for t in ts}
        pa._pa_cache.clear()
        for t in ts:
            _write_npz(out / f"{t}.npz", mu=mu[t].astype(np.float32),
                       mu_fit=fit[t].astype(np.float32), assay=np.array(assay))
        done += len(ts)
        _log(f"average: {assay}: {len(ts)} targets written ({done} new, {time.time() - t0:.0f} s)")
    _log(f"average: {len(jobs)} targets in {out}")
    return 0


def _load_pred(pred: Path, target: str) -> dict:
    with np.load(pred / f"{target}.npz") as z:
        return {k: z[k] for k in z.files}


def fit_dispersion_cli(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="rival_store fit-dispersion")
    ap.add_argument("--pred", required=True)
    ap.add_argument("--run", required=True)
    ap.add_argument("--evalset", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    from onion_eval import score as S
    sc = _scorers(a.run, a.evalset, _log)["model"]
    # the scored item targets of every regime and the control targets (defective rows dropped);
    # an assay that only a defective row carries (no scored item, but a request) is fitted on it
    imp, _, _, ctl = sc.jobs()
    targets = {j["target"]: sc._row(j["target"])["assay"] for j in imp + ctl}
    have = set(targets.values())
    from onion_eval import predict_store as P
    on_defective = defaultdict(list)
    for t in _item_targets(P.requests(sc)):
        assay = sc._row(t)["assay"]
        if assay not in have:
            on_defective[assay].append(t)
            targets[t] = assay
    pred = Path(a.pred)
    fit = fit_dispersion(targets, {t: sc._row(t).get("in_eic") for t in targets},
                         sc.fit_regions, lambda t: _load_pred(pred, t)["mu_fit"],
                         lambda t, c, s: sc.ds.read(t, c, int(s), sc.rb, "counts"),
                         want_split=sc.split)
    doc = {"method": "one NB size per assay, ML with the rival's mean held fixed "
                     "(onion_eval.baselines._fit_size), on the eval set's fit_regions",
           "targets": "every scored item target (all regimes) and control target",
           "fit_on_defective_rows": on_defective, "split": sc.split, "pred": str(pred.resolve()),
           "evalset_sha256": S.sha256_file(sc.evalset_path), "tables_sha256": sc.tables_sha256,
           "fit_regions": [[c, int(s)] for c, s in sc.fit_regions], "per_assay": fit,
           "utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps(doc, indent=1) + "\n", encoding="utf-8")
    _log(f"fit-dispersion: {len(fit)} assays from {len(targets)} targets -> {a.out}")
    return 0


def _ctl_mu(sc, job, region_indices) -> np.ndarray:
    """The training-average control at the target's C' depth, [regions x rb] (score.py F4)."""
    from onion_eval.baselines import PRED_FLOOR
    row = sc._row(job["target"])
    depth = 2.0 ** float(np.asarray(sc._encoder_depth(row))[0])
    return np.stack([np.maximum(sc._average_control_rate(ri, row["cell"]) * depth, PRED_FLOOR)
                     for ri in region_indices])


def _pair_part(dsc, reqs, out: Path, i: int, N: int, log) -> int:
    """Write the depth-only (n, mu) of pair requests i, i+N, ... ; skips a stored request."""
    from onion_eval import predict_store as P
    t0, n = time.time(), 0
    for r in reqs[i::N]:
        f = out / P.key_file(r["key"])
        if f.is_file():
            continue
        shape = (len(r["region_indices"]), dsc.rb)
        res = dsc._job_arrays(r["job"], ())
        _write_npz(f, key=np.array(r["key"]), n=np.asarray(res["main.n"], np.float32).reshape(shape),
                   mu=np.asarray(res["main.mu"], np.float32).reshape(shape))
        n += 1
        if n % 50 == 0:
            log(f"build: pairs worker {i}/{N}: {n} written ({time.time() - t0:.0f} s)")
    return n


def _pairs(dsc, reqs, out: Path, workers: int, log) -> None:
    """Pair requests over `workers` forked processes (the scorer's own fork pattern: call it from
    a process that has run no multi-threaded torch work)."""
    N = max(1, min(int(workers), len(reqs)))
    if N == 1:
        _pair_part(dsc, reqs, out, 0, 1, log)
        return
    import multiprocessing as mp
    ctx = mp.get_context("fork")
    procs = [ctx.Process(target=_pair_part, args=(dsc, reqs, out, i, N, log)) for i in range(N)]
    for p in procs:
        p.start()
    for p in procs:
        p.join()
    bad = [i for i, p in enumerate(procs) if p.exitcode != 0]
    if bad:
        raise RuntimeError(f"pair workers {bad} failed (exit codes "
                           f"{[procs[i].exitcode for i in bad]})")


def build(pred, run, evalset, dispersion, out, pairs_from=None, log=_log, workers=1) -> dict:
    from onion_eval import predict_store as P
    from onion_eval import score as S
    from onion_eval.baselines import PRED_FLOOR
    pred, out = Path(pred), Path(out)
    done = out / "PREDICTED_0of1.json"
    if done.is_file():
        log(f"build: skip, {done} exists")
        return json.loads((out / P.STORE_FILE).read_text(encoding="utf-8"))
    if out.exists() and any(out.iterdir()) and not (out / P.STORE_FILE).is_file():
        raise ValueError(f"{out}: exists and is not a rival store; give a new dir")
    sc = _scorers(run, evalset, log, ("model", "depth_only_scaling"))
    msc, dsc = sc["model"], sc["depth_only_scaling"]
    reqs = P.requests(msc)
    fit = json.loads(Path(dispersion).read_text(encoding="utf-8"))
    if fit["evalset_sha256"] != S.sha256_file(msc.evalset_path):
        raise ValueError(f"{dispersion}: fitted on another eval set")
    size = {a: v["n"] for a, v in fit["per_assay"].items()}
    head = {"format": P.STORE_FORMAT, **P.identity(msc, run), **RIVAL_SETTINGS, "n_shards": 1,
            "region_bins": msc.rb, "n_requests_total": len(reqs),
            "requests_sha256": P.requests_sha256(reqs),
            "rival": {"pred": str(pred.resolve()), "dispersion": str(Path(dispersion).resolve()),
                      "dispersion_sha256": _sha256(Path(dispersion)), "per_assay_n": size,
                      "correction": NO_CORRECTION,
                      "pairs_from": str(Path(pairs_from).resolve()) if pairs_from else None}}
    src = None
    if pairs_from:
        src = json.loads((Path(pairs_from) / P.STORE_FILE).read_text(encoding="utf-8"))
        diff = [k for k in P.IDENTITY_KEYS + ("requests_sha256", "region_bins")
                if src.get(k) != head.get(k)]
        if diff or not (Path(pairs_from) / "PREDICTED_0of1.json").is_file():
            raise ValueError(f"--pairs-from {pairs_from}: not a finished store of this scoring "
                             f"({', '.join(diff) or 'unfinished'})")
    out.mkdir(parents=True, exist_ok=True)
    body = json.dumps(head, indent=1, sort_keys=True) + "\n"
    old = out / P.STORE_FILE
    if old.is_file() and old.read_text(encoding="utf-8") != body:
        raise ValueError(f"{out}: an unfinished store of another build; give a new dir")
    old.write_text(body, encoding="utf-8")       # a rerun of the same build resumes
    n_item = n_pair = n_ctl = 0
    pair_reqs = []
    t0 = time.time()
    for k, r in enumerate(reqs):
        f = out / P.key_file(r["key"])
        job, shape = r["job"], (len(r["region_indices"]), msc.rb)
        if r["key"].startswith("item/"):
            assay = msc._row(job["target"])["assay"]
            if assay not in size:
                raise ValueError(f"{r['key']}: no fitted NB size for assay {assay!r}")
            mu = np.asarray(_load_pred(pred, job["target"])["mu"], np.float64)
            if r["region_indices"] != list(range(len(msc.regions))) or mu.shape != shape:
                raise ValueError(f"{r['key']}: prediction shape {mu.shape} != {shape}")
            arrs = {"n": np.full(shape, size[assay], np.float32),
                    "mu": np.maximum(np.nan_to_num(mu, nan=PRED_FLOOR), PRED_FLOOR).astype(np.float32)}
            if r["needs_ctl"]:
                arrs["ctl_mu"] = _ctl_mu(msc, job, r["region_indices"]).astype(np.float32)
                n_ctl += 1
            n_item += 1
        else:
            if src is not None:
                shutil.copyfile(Path(pairs_from) / P.key_file(r["key"]), f)
            else:
                pair_reqs.append(r)
            n_pair += 1
            continue
        _write_npz(f, key=np.array(r["key"]), **arrs)
        if (k + 1) % 100 == 0:
            log(f"build: {k + 1}/{len(reqs)} requests ({time.time() - t0:.0f} s)")
    if pair_reqs:
        _pairs(dsc, pair_reqs, out, workers, log)
    P._write_json(out / P.GUARDRAIL_FILE, GUARDRAIL_NA)
    ident = {k: head.get(k) for k in P.IDENTITY_KEYS + P.SETTING_KEYS}
    P._write_json(done, {**ident, "n_requests": len(reqs), "n_items": n_item, "n_pairs": n_pair,
                         "n_items_with_ctl": n_ctl, "seconds": round(time.time() - t0, 1)})
    log(f"build: {n_item} items ({n_ctl} with ctl_mu), {n_pair} pairs -> {out}")
    return head


def build_cli(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="rival_store build")
    ap.add_argument("--pred", required=True)
    ap.add_argument("--run", required=True)
    ap.add_argument("--evalset", required=True)
    ap.add_argument("--dispersion", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--pairs-from", default=None)
    ap.add_argument("--workers", type=int, default=1)
    a = ap.parse_args(argv)
    build(a.pred, a.run, a.evalset, a.dispersion, a.out, a.pairs_from, workers=a.workers)
    return 0


def prepare(argv=None) -> int:
    """The store job: `average` (only with --average), `fit-dispersion` (skipped when its output
    exists), then `build`, in one process."""
    ap = argparse.ArgumentParser(prog="rival_store prepare")
    ap.add_argument("--average", action="store_true", help="make the Average's predictions first")
    ap.add_argument("--pred", required=True)
    ap.add_argument("--run", required=True)
    ap.add_argument("--evalset", required=True)
    ap.add_argument("--dispersion", required=True, help="fit.json: written when absent")
    ap.add_argument("--out", required=True)
    ap.add_argument("--pairs-from", default=None)
    ap.add_argument("--workers", type=int, default=1)
    a = ap.parse_args(argv)
    common = ["--pred", a.pred, "--run", a.run, "--evalset", a.evalset]
    if a.average:
        average(["--run", a.run, "--evalset", a.evalset, "--out", a.pred])
    if not Path(a.dispersion).is_file():
        fit_dispersion_cli(common + ["--out", a.dispersion])
    build(a.pred, a.run, a.evalset, a.dispersion, a.out, a.pairs_from, workers=a.workers)
    return 0


def main(argv=None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    cmds = {"average": average, "fit-dispersion": fit_dispersion_cli, "build": build_cli,
            "prepare": prepare}
    if not argv or argv[0] not in cmds:
        print(f"usage: python -m tools.t434.rival_store {{{','.join(cmds)}}} ...", file=sys.stderr)
        return 2
    return cmds[argv[0]](argv[1:])


if __name__ == "__main__":
    sys.exit(main())
