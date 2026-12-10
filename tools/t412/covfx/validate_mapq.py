"""Validate the MAPQ transform (t412 covfx C3) on real base -> mapq-0 view pairs. Runs on Solar.

    validate_mapq.py --out DIR [--job ID]   held-out score (pinned: m_lr_rmse, mode val), writes
                                            DIR/result.json and prints the validation table
    validate_mapq.py --dev --out DIR        form choice on train pairs only: half of the train
                                            experiments play the held-out role (no val row read)
    validate_mapq.py --fit-all --out DIR    the fit `common.score` makes (at most 60 train experiments,
                                            seed 0, chr1); writes DIR/params.json
"""
import argparse
import json
import os
import sys
import types
from pathlib import Path

import numpy as np

from t412.covfx import common as C
from t412.covfx import mapq as M


def _pairs(rows):
    return C.knob_pairs(rows, "mapq", "0")


def _mult_only():
    """Form "rate": the generator's version-4 form, x0 = x / kept_s (c_s = 0, b_s = ratio of
    stratum means)."""
    def fit(pairs, load, ctx_of, chroms):
        p = M.fit(pairs, load, ctx_of, chroms)
        q = {}
        stats = {}
        for a, b in pairs:
            if M._thr(a) == 0:
                a, b = b, a
            for ch in chroms:
                ctx = ctx_of(b, ch)
                v = ctx["valid"]
                x, o = load(a, ch)[v].astype(np.float64), load(b, ch)[v].astype(np.float64)
                s = ctx["mapcls"][v].astype(np.int64)
                for k in (a.get("assay_class", ""), "all"):
                    st = stats.setdefault(k, np.zeros((M.N_MAP, 2)))
                    st[:, 0] += np.bincount(s, x, M.N_MAP)[:M.N_MAP]
                    st[:, 1] += np.bincount(s, o, M.N_MAP)[:M.N_MAP]
        for k in M.CLASSES:
            st = stats.get(k, stats["all"])
            for s in range(M.N_MAP):
                q[f"{k}.b.{s}"] = float(max(st[s, 1] / max(st[s, 0], 1e-12), 1.0))
                q[f"{k}.c.{s}"] = 0.0
                q[f"{k}.r.{s}"] = p[f"{k}.r.{s}"]
        return q
    return types.SimpleNamespace(fit=fit, apply=M.apply, random_params=M.random_params)


def _ols_only():
    """Form "local + uniform", least squares only (no calibration step)."""
    def fit(pairs, load, ctx_of, chroms):
        keep = M.CAL_PASSES
        M.CAL_PASSES = 0
        try:
            return M.fit(pairs, load, ctx_of, chroms)
        finally:
            M.CAL_PASSES = keep
    return types.SimpleNamespace(fit=fit, apply=M.apply, random_params=M.random_params)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--job", default=os.environ.get("SLURM_JOB_ID", ""))
    ap.add_argument("--dev", action="store_true")
    ap.add_argument("--fit-all", action="store_true")
    a = ap.parse_args(argv)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    rows = C.load_rows()
    pairs = _pairs(rows)
    train = [p for p in pairs if p[1]["in_eic"] == "train"]
    print(f"mapq0 pairs: {len(pairs)}; train {len(train)}; "
          f"val experiments {len({p[1]['experiment'] for p in pairs if p[1]['in_eic'] == 'val'})}",
          flush=True)

    if a.fit_all:
        sel = C._select_fit(train, 60, np.random.default_rng(0))
        prm = M.fit(sel, C.load_track, C._ctx_of, ("chr1",))
        (out / "params.json").write_text(json.dumps(prm, indent=1, sort_keys=True) + "\n")
        print(json.dumps(M.to_priors(prm), sort_keys=True), flush=True)
        if not a.dev:
            return 0

    if a.dev:
        exps = sorted({p[1]["experiment"] for p in train})
        rng = np.random.default_rng(7)
        dev = set(rng.permutation(exps)[:20].tolist())
        dpairs = []
        for f, t in train:
            if t["experiment"] in dev:
                t = dict(t, in_eic="val")
            dpairs.append((f, t))
        res = {}
        for name, mod in (("rate", _mult_only()), ("local_uniform_ols", _ols_only()),
                          ("local_uniform_calibrated", M)):
            r = C.score(mod, dpairs, C.m_lr_rmse, n_random=2, n_boot=1000, max_fit=30)
            res[name] = r
            print(f"[dev] {name}: transform {r['transform']:.4f} identity {r['identity']:.4f} "
                  f"random {r['random']:.4f} gain_id {r['gain_vs_identity']} "
                  f"strata {[None if v is None else round(v, 3) for v in r['metrics']['transform']['lr_by_stratum']]}",
                  flush=True)
        (out / "dev.json").write_text(json.dumps(C._jsonable(
            {k: {f: v[f] for f in ("transform", "identity", "random", "gain_vs_identity",
                                   "n_held", "n_fit", "metrics")} for k, v in res.items()}),
            indent=1) + "\n")
        return 0

    part = C.score(M, pairs, C.m_lr_rmse)
    result = {"mapq0": part,
              "pipeline": {"verdict": "not testable", "mode": "none", "n_held": 0,
                           "note": "no pair isolates pipeline_id; label only"},
              "pipeline_version": {"verdict": "not testable", "mode": "none", "n_held": 0,
                                   "note": "no pair isolates pipeline_version_id; label only"}}
    jobs = [j for j in a.job.split(",") if j]
    C.write_result(result, "mapq", out, jobs)
    print(C.report_table({"parts": result}))
    print(f"seconds_fit {part['seconds_fit']:.1f} seconds_per_pair {part['seconds_per_pair']:.1f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
