"""Validate the depth transform on the real depth pairs (base -> depth0.50 / 0.25 / 0.125).

Pinned (common.PINNED["depth"]): metric m_ks25_raw, identity = parent counts unchanged, random =
a random depth fraction, mode val. The scored transform prediction is one seeded integer draw
(`Drawn` below), because the target is the raw count distribution; the random arm is drawn the
same way. Secondary: zero_frac_err (common.metrics) and the seed-noise floor of the metric, i.e.
m_ks25_raw between two independent draws of the transform.

    python validate_depth.py --part depth0.50 --out DIR    # one part -> DIR/part_depth0.50.json
    python validate_depth.py --merge --out DIR --job-ids 1,2,3   # parts -> DIR/result.json
"""
import argparse
import json
import sys
import zlib
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from t412.covfx import common, depth  # noqa: E402

PARTS = {"depth0.50": "0.50", "depth0.25": "0.25", "depth0.125": "0.125"}


def _seed(row_to, ctx, params) -> int:
    key = f"{row_to.get('measurement_id')}|{ctx.get('chrom')}|{sorted((params or {}).items())}"
    return zlib.crc32(key.encode())


class Drawn:
    """The depth module with `apply` always drawing integers, seeded by (view, chrom, params)."""
    NAME, COVARIATES, STAGE, PARAM_RANGES = (depth.NAME, depth.COVARIATES, depth.STAGE,
                                             depth.PARAM_RANGES)
    default_params = staticmethod(depth.default_params)
    fit = staticmethod(depth.fit)
    random_params = staticmethod(depth.random_params)
    to_priors = staticmethod(depth.to_priors)

    @staticmethod
    def apply(x, cov_from, cov_to, ctx, rng=None, params=None):
        p = depth.default_params() if params is None else params
        return depth.apply(x, cov_from, cov_to, ctx,
                           rng=np.random.default_rng(_seed(cov_to, ctx, p)), params=p)


def seed_floor(held, params, chroms) -> dict:
    """m_ks25_raw between two independent draws of the transform, per held pair."""
    vals = []
    for i, (a, b) in enumerate(held):
        xs, cs = [], []
        for c in chroms:
            cs.append(common.load_ctx(c, b["assay"]))
            xs.append(common.load_track(a, c))
        cx = common._cat_ctx(cs)
        d = [np.concatenate([depth.apply(x, a, b, ctx, rng=np.random.default_rng([k, i, j]),
                                         params=params) for j, (x, ctx) in enumerate(zip(xs, cs))])
             for k in (1, 2)]
        vals.append(common.m_ks25_raw(d[0], d[1], cx, None))
    v = np.asarray(vals)
    return {"mean": float(v.mean()), "max": float(v.max()), "n": int(v.size)}


def run_part(part, out):
    rows = common.load_rows()
    pairs = common.knob_pairs(rows, "depth", PARTS[part])
    res = common.score(Drawn, pairs, common.m_ks25_raw)
    fit, held, mode = common.split_pairs(pairs)
    sel = common._select_fit(fit, 60, np.random.default_rng(0))
    res["fitted_params"] = depth.fit(sel, common.load_track, common._ctx_of, ("chr1",))
    res["seed_floor_ks25_raw"] = seed_floor(held, res["fitted_params"], ("chr8", "chr21"))
    res["n_pairs_total"] = len(pairs)
    out.mkdir(parents=True, exist_ok=True)
    (out / f"part_{part}.json").write_text(json.dumps(common._jsonable(res), indent=1) + "\n")
    print(common.report_table(res).replace("| main |", f"| {part} |"))


def merge(out, job_ids):
    parts = {k: json.loads((out / f"part_{k}.json").read_text()) for k in PARTS}
    common.write_result(parts, "depth", out, job_ids)
    print(common.report_table(json.loads((out / "result.json").read_text())))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--part", choices=sorted(PARTS))
    ap.add_argument("--merge", action="store_true")
    ap.add_argument("--job-ids", default="")
    a = ap.parse_args(argv)
    if a.merge:
        merge(a.out, [j for j in a.job_ids.split(",") if j])
    else:
        run_part(a.part, a.out)


if __name__ == "__main__":
    main()
