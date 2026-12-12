"""Validate the dedup transform on real held-out nodedup -> base pairs (t412 covfx C2). Runs on
Solar under Slurm:

    python tools/t412/covfx/validate_dedup.py --out DIR [--secondary]

Part `nodedup` (pinned): pairs (nodedup view, base parent), primary metric m_lr_signal,
identity = the nodedup track unchanged, random = random_params, mode val. Secondary (unpinned,
reported only): `nodedup_classrate`, the same with depth_reads blanked on both rows, so the
global kept fraction comes from the fitted class rate instead of the pair.
"""
import argparse
import json
import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np  # noqa: E402

from t412.covfx import common as C  # noqa: E402
from t412.covfx import dedup as D  # noqa: E402


def pairs_off_on(rows) -> list:
    """(nodedup view, base parent): dedup off -> on."""
    return [(v, b) for b, v in C.knob_pairs(rows, "nodedup")]


def _by_group(part, info) -> dict:
    out = {}
    for r in part["per_experiment"]:
        k = info.get(r["experiment"], "?")
        out.setdefault(k, []).append(r)
    return {k: {"n": len(v),
                **{a: float(np.mean([x[a] for x in v])) for a in ("transform", "identity",
                                                                    "random")}}
            for k, v in sorted(out.items())}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--secondary", action="store_true")
    ap.add_argument("--n-random", type=int, default=20)
    a = ap.parse_args(argv)
    rows = C.load_rows()
    pairs = pairs_off_on(rows)
    cls = {p[1]["experiment"]: p[1]["assay_class"] for p in pairs}
    rt = {p[1]["experiment"]: p[1]["run_type"] for p in pairs}
    fit_p, held_p, mode = C.split_pairs(pairs)
    print(f"pairs {len(pairs)}; fit {len(fit_p)}; held {len(held_p)}; mode {mode}", flush=True)

    res = {}
    part = C.score(D, pairs, C.m_lr_signal, n_random=a.n_random)
    rng = np.random.default_rng(0)
    sel = C._select_fit(fit_p, 60, rng)        # the same selection score made (seed 0)
    part["params"] = D.fit(sel, C.load_track, C._ctx_of, ("chr1",))
    part["by_class"] = _by_group(part, cls)
    part["by_run_type"] = _by_group(part, rt)
    res["nodedup"] = part
    print(C.report_table({"parts": {"nodedup": part}}), flush=True)
    print("params", json.dumps(part["params"]), flush=True)
    print("by_class", json.dumps(part["by_class"]), flush=True)

    if a.secondary:
        blank = [(dict(x, depth_reads=""), dict(y, depth_reads="")) for x, y in pairs]
        p2 = C.score(D, blank, C.m_lr_signal, n_random=a.n_random)
        p2["by_class"] = _by_group(p2, cls)
        res["nodedup_classrate"] = p2
        print(C.report_table({"parts": {"nodedup_classrate": p2}}), flush=True)

    jobs = [j for j in (os.environ.get("SLURM_JOB_ID"),) if j]
    C.write_result(res, "dedup", a.out, jobs)
    print(C.report_table(json.loads((Path(a.out) / "result.json").read_text())))
    return 0


if __name__ == "__main__":
    sys.exit(main())
