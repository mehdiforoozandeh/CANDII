"""t406 E6: the seed average of the final EIC model's fair blind predictions (Nibi, scorer env).

Each seed's fair predict (tools/t406/fair_protocol.py predict) writes <pred_s>/counts/<track>.h5 (groups
mu, n) and, for ChIP-seq, <pred_s>/control/<track>.h5 (group mu). The truth-matched render
(tools/t406/truthmatched.py run) reads only `mu` of both. The seed average is the arithmetic mean of
`mu` over the seeds, per bin, in float64, stored as predict.py stores counts (float16, clipped to
[0, 65504]). `n` is not written: a mean of negative binomials is not a negative binomial, and no
step after this one reads it.

    python -m tools.t406.final_avg run --pred P0 P1 P2 --out O --task-id I   (track = I-th of P0/done, sorted)
    python -m tools.t406.final_avg spread --pred P0 P1 P2 --track C##M## --out spread.json
        (no truth: per-chromosome Pearson r of log1p(mu) between seed pairs, and seed CV of the mean)
"""
from __future__ import annotations

import argparse
import itertools
import json
import sys
import time
from pathlib import Path

F16_MAX = 65504.0


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def tracks(pred0) -> list[str]:
    return sorted(p.stem for p in (Path(pred0) / "done").glob("*.json"))


def mean_mu(arrays):
    """Per-bin arithmetic mean of the seeds' mu (float64), then predict.py's float16 storage."""
    import numpy as np
    shapes = {a.shape for a in arrays}
    if len(shapes) != 1:
        raise ValueError(f"seed arrays differ in shape: {sorted(shapes)}")
    m = np.mean(np.stack([np.asarray(a, np.float64) for a in arrays]), axis=0)
    return np.clip(m, 0.0, F16_MAX).astype(np.float16)


def average_file(srcs, dst: Path, track: str, kind: str, seeds: list[str]) -> int:
    import h5py
    fs = [h5py.File(s, "r") for s in srcs]
    try:
        chroms = sorted(fs[0]["mu"].keys())
        for f, s in zip(fs[1:], srcs[1:]):
            if sorted(f["mu"].keys()) != chroms:
                raise ValueError(f"{s}: chromosomes differ from {srcs[0]}")
        tmp = dst.with_name(dst.name + ".part")
        tmp.parent.mkdir(parents=True, exist_ok=True)
        with h5py.File(tmp, "w") as g:
            g.attrs.update({k: fs[0].attrs[k] for k in ("measurement_id", "eic_track") if k in fs[0].attrs})
            g.attrs["protocol"] = f"t406 E6 seed average ({kind} mu) of the fair protocol"
            g.attrs["seeds"] = json.dumps(seeds)
            g.attrs["dtype_note"] = "float16, clipped to 65504"
            grp = g.create_group("mu")
            for c in chroms:
                grp.create_dataset(c, data=mean_mu([f["mu"][c][:] for f in fs]))
        tmp.replace(dst)
        return len(chroms)
    finally:
        for f in fs:
            f.close()


def cmd_run(a):
    preds = [Path(p) for p in a.pred]
    ts = tracks(preds[0])
    for p in preds[1:]:
        if tracks(p) != ts:
            raise SystemExit(f"{p}/done lists other tracks than {preds[0]}/done")
    t = ts[a.task_id] if a.track is None else a.track
    out = Path(a.out)
    for kind in ("counts", "control"):
        srcs = [p / kind / f"{t}.h5" for p in preds]
        have = [s.is_file() for s in srcs]
        if not any(have):
            continue
        if not all(have):
            raise SystemExit(f"{t}: {kind} missing for some seeds: {srcs}")
        n = average_file(srcs, out / kind / f"{t}.h5", t, kind, [str(p) for p in preds])
        log(f"{t}: {kind} mean of {len(preds)} seeds, {n} chromosomes")
    done = out / "done" / f"{t}.json"
    done.parent.mkdir(parents=True, exist_ok=True)
    done.write_text(json.dumps({"track": t, "seeds": [str(p) for p in preds],
                                "rule": "arithmetic mean of mu per bin"}) + "\n")
    return 0


def cmd_spread(a):
    import h5py
    import numpy as np
    res = {"track": a.track, "pairs": {}}
    fs = [h5py.File(Path(p) / "counts" / f"{a.track}.h5", "r") for p in a.pred]
    chroms = sorted(fs[0]["mu"].keys())
    x = [np.concatenate([np.log1p(f["mu"][c][:].astype(np.float64)) for c in chroms]) for f in fs]
    for i, j in itertools.combinations(range(len(x)), 2):
        res["pairs"][f"{i}-{j}"] = float(np.corrcoef(x[i], x[j])[0, 1])
    raw = [np.concatenate([f["mu"][c][:].astype(np.float64) for c in chroms]) for f in fs]
    means = [float(r.mean()) for r in raw]
    res["mean_mu"] = means
    res["mean_mu_cv"] = float(np.std(means) / np.mean(means)) if np.mean(means) > 0 else None
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps(res) + "\n")
    log(json.dumps(res))
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("run")
    p.add_argument("--pred", nargs="+", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--task-id", type=int, default=0)
    p.add_argument("--track")
    p = sub.add_parser("spread")
    p.add_argument("--pred", nargs="+", required=True)
    p.add_argument("--track", required=True)
    p.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    return {"run": cmd_run, "spread": cmd_spread}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
