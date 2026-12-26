"""t434 evalkit: the resolution of the ruler, from the seeds of the plain model.

    python resolution.py --plain S0.json S1.json [...] [--effect NAME=A0.json,A1.json:B0.json,B1.json] [--out FILE.md]

The six mse measures are read as ln(value) per target ("ln mse"): the raw values span three
orders of magnitude over targets, so a mean of raw values is set by a few targets. A difference
of 0.01 in ln is 1%.
Per condition and measure:
  mean          mean over seeds of the mean over targets
  seed sd       standard deviation over seeds of the mean over targets
  paired se     for each pair of seeds, the standard error over targets of the per-target
                difference; the mean over pairs (and the range)
  resolution    twice the paired se: the smallest difference one checkpoint against one
                checkpoint can show
  seeds for X   the seeds per side so that 2 * paired se / sqrt(seeds) is under X
--effect gives a known effect as a yardstick: the mean over targets of A minus B (seed-averaged
per target), and the seeds per side that resolve it.
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ek_lib as K  # noqa: E402

METRICS = K.SIGNAL_METRICS + K.COUNT_METRICS
LOG = {"mse", "mseprom", "msegene", "mseenh", "mse1obs", "mse1imp"}    # read as ln(value) per target


def per_target(path, cond, m) -> dict:
    d = json.loads(Path(path).read_text())
    log = m.startswith("ln ")
    m = m[3:] if log else m
    return {r["track"]: (math.log(r[m]) if log else r[m]) for r in d["rows"] if r["cond"] == cond
            and r.get(m) is not None and np.isfinite(r[m]) and (not log or r[m] > 0)}


def stats(files, cond, m):
    seeds = [per_target(f, cond, m) for f in files]
    tracks = sorted(set.intersection(*[set(s) for s in seeds]))
    if not tracks:
        return None
    X = np.array([[s[t] for t in tracks] for s in seeds])          # [seeds, targets]
    ses, diffs = [], []
    for i, j in itertools.combinations(range(len(seeds)), 2):
        d = X[i] - X[j]
        ses.append(d.std(ddof=1) / math.sqrt(len(d)))
        diffs.append(abs(d.mean()))
    return {"targets": len(tracks), "mean": float(X.mean()),
            "seed_sd": float(X.mean(1).std(ddof=1)) if len(seeds) > 1 else float("nan"),
            "se": float(np.mean(ses)) if ses else float("nan"),
            "se_lo": float(np.min(ses)) if ses else float("nan"),
            "se_hi": float(np.max(ses)) if ses else float("nan"),
            "X": X, "tracks": tracks}


def seeds_for(se, target) -> str:
    if not (se > 0 and target > 0):
        return "-"
    return str(max(1, math.ceil((2 * se / target) ** 2)))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--plain", nargs="+", required=True)
    ap.add_argument("--effect", action="append", default=[])
    ap.add_argument("--out", default="")
    ap.add_argument("--field", nargs="*", default=[], help="reference score files: rank each seed alone among them")
    a = ap.parse_args(argv)
    lines = [f"Plain seeds: {len(a.plain)} ({', '.join(Path(f).stem for f in a.plain)})."]
    for cond in K.CONDS:
        lines += ["", f"### Inputs: {cond}", "",
                  "| measure | targets | mean | seed sd | paired se (range) | resolution, 1 vs 1 | "
                  "seeds per side to resolve 1% |" +
                  "".join(f" {e.split('=')[0]}: effect; seeds per side to resolve it |" for e in a.effect),
                  "|---|---|---|---|---|---|---|" + "---|" * len(a.effect)]
        for m in [("ln " + m if m in LOG else m) for m in METRICS]:
            s = stats(a.plain, cond, m)
            if s is None:
                continue
            cells = []
            for e in a.effect:
                A, B = e.split("=", 1)[1].split(":")
                sa, sb = stats(A.split(","), cond, m), stats(B.split(","), cond, m)
                if sa is None or sb is None:
                    cells.append("-")
                    continue
                common = sorted(set(sa["tracks"]) & set(sb["tracks"]))
                da = sa["X"][:, [sa["tracks"].index(t) for t in common]].mean(0)
                db = sb["X"][:, [sb["tracks"].index(t) for t in common]].mean(0)
                eff = float((da - db).mean())
                cells.append(f"{eff:+.4f}; {seeds_for(s['se'], abs(eff))}")
            lines.append(f"| {m} | {s['targets']} | {s['mean']:.4f} | {s['seed_sd']:.4f} | "
                         f"{s['se']:.4f} ({s['se_lo']:.4f} to {s['se_hi']:.4f}) | {2 * s['se']:.4f} | "
                         f"{seeds_for(s['se'], 0.01 if m.startswith('ln ') else 0.01 * abs(s['mean']))} |" + "".join(f" {c} |" for c in cells))
    if a.field:
        import rank as R
        refs = [R.load(f) for f in a.field]
        for cond in K.CONDS:
            vals = []
            for f in a.plain:
                tab, tracks = R.table([R.load(f)] + refs, cond)
                me = [r for r in tab if r["name"] == R.load(f)["name"]][0]
                vals.append((me["combined"], me["first"], len(tracks)))
            v = np.array([x[0] for x in vals])
            lines += ["", f"Inputs {cond}: each plain seed alone in the field of {len(refs)} reference(s) "
                      f"({', '.join(r['name'] for r in refs)}), {vals[0][2]} targets. Mean combined rank per seed: "
                      + ", ".join(f"{x:.3f}" for x in v) + f". Mean {v.mean():.3f}, seed sd {v.std(ddof=1):.3f}. "
                      "Targets ranked first per seed: " + ", ".join(str(x[1]) for x in vals) + "."]
    text = "\n".join(lines) + "\n"
    print(text)
    if a.out:
        Path(a.out).write_text(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
