"""t434 gaze3 arms: read the scores of the arms against the plain arm (ARMS.md section 1.4 and 1.5).

    python tools/t434/gaze3_arms_read.py <dir with <arm>_s<k>.json> [--out arms_numbers.json] [--ref plain]
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

CONDS = ("full", "thin3", "none")
ARMS = ("plain", "nodna", "seqtracks", "droplab", "droplabgroup", "gcscalar")
REN, BER = "Bing Ren, UCSD", "Bradley Bernstein, Broad"


def load(d: Path) -> dict:
    out = {}
    for p in sorted(d.glob("*_s*.json")):
        arm, s = p.stem.rsplit("_s", 1)
        rows = json.loads(p.read_text())["rows"]
        got = {c: {r["track"]: r for r in rows if r["cond"] == c} for c in CONDS}
        if all(len(got[c]) == 45 for c in CONDS):
            out[(arm, int(s))] = got
    lab = {t: r["lab"] for (arm, k), g in out.items() if arm == "plain" for t, r in g["full"].items()}
    for g in out.values():                 # the gcscalar tables hold a level in the lab column
        for c in CONDS:
            for t, r in g[c].items():
                r["lab"] = lab.get(t, r["lab"])
    return out


def tilt(r) -> float:
    g = r["gc"]
    return float(np.log(g[2][1] / g[2][2]) - np.log(g[0][1] / g[0][2]))


def compare(S: dict, arm: str, ref: str) -> dict:
    seeds = sorted(k for (a, k) in S if a == arm and (ref, k) in S)
    res = {"seeds": seeds}
    for c in CONDS:
        if not seeds:
            continue
        tracks = sorted(S[(arm, seeds[0])][c])
        D = np.array([[S[(arm, k)][c][t]["nll"] - S[(ref, k)][c][t]["nll"] for t in tracks] for k in seeds])
        per_seed = D.mean(1); per_target = D.mean(0)
        se_s = float(per_seed.std(ddof=1) / np.sqrt(len(seeds))) if len(seeds) > 1 else float("nan")
        se_t = float(per_target.std(ddof=1) / np.sqrt(len(tracks)))
        se = float(np.nanmax([se_s, se_t]))
        res[c] = {"mean_diff": float(D.mean()), "se_seeds": se_s, "se_targets": se_t, "z": float(D.mean() / se),
                  "per_seed": [round(float(x), 4) for x in per_seed],
                  "level_arm": float(np.mean([[S[(arm, k)][c][t]["nll"] for t in tracks] for k in seeds])),
                  "targets_better": int((per_target < 0).sum())}
    return res


def mechanism(S: dict, arm: str) -> dict:
    seeds = sorted(k for (a, k) in S if a == arm)
    res = {"seeds": seeds}
    for c in CONDS:
        if not seeds:
            continue
        rows = S[(arm, seeds[0])][c]
        t_ = {t: float(np.mean([tilt(S[(arm, k)][c][t]) for k in seeds])) for t in rows}
        a = np.array([v for t, v in t_.items() if rows[t]["lab"] == REN]); b = np.array([v for t, v in t_.items() if rows[t]["lab"] == BER])
        per_seed = [float(np.mean([tilt(S[(arm, k)][c][t]) for t in rows if rows[t]["lab"] == REN])
                          - np.mean([tilt(S[(arm, k)][c][t]) for t in rows if rows[t]["lab"] == BER])) for k in seeds]
        if ("plain", seeds[0]) in S:           # paired with plain, seed by seed
            ps = [float(np.mean([tilt(S[("plain", k)][c][t]) for t in rows if rows[t]["lab"] == REN])
                        - np.mean([tilt(S[("plain", k)][c][t]) for t in rows if rows[t]["lab"] == BER])) for k in seeds if ("plain", k) in S]
            dd = np.array(per_seed[:len(ps)]) - np.array(ps)
            paired = {"diff_minus_plain": float(dd.mean()), "se_seeds_paired": float(dd.std(ddof=1) / np.sqrt(len(dd)))}
        else:
            paired = {}
        res[c] = {**paired, "ren": float(a.mean()), "bernstein": float(b.mean()), "diff": float(a.mean() - b.mean()),
                  "se_targets": float(np.sqrt(a.var(ddof=1) / len(a) + b.var(ddof=1) / len(b))),
                  "se_seeds": float(np.std(per_seed, ddof=1) / np.sqrt(len(seeds))) if len(seeds) > 1 else float("nan"),
                  "n": [len(a), len(b)]}
    return res


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("dir"); ap.add_argument("--out", default="")
    a = ap.parse_args(argv)
    S = load(Path(a.dir))
    out = {"files": sorted(f"{arm}_s{k}" for arm, k in S), "vs_plain": {}, "mechanism": {}, "levels": {}}
    r0 = next(iter(S.values()))
    out["inputs"] = {c: sorted(r["n_inputs"] for r in r0[c].values()) for c in CONDS}
    for arm in ARMS:
        ks = sorted(k for (x, k) in S if x == arm)
        out["levels"][arm] = {c: [round(float(np.mean([r["nll"] for r in S[(arm, k)][c].values()])), 4) for k in ks] for c in CONDS}
        out["mechanism"][arm] = mechanism(S, arm)
        if arm != "plain":
            out["vs_plain"][arm] = compare(S, arm, "plain")
    out["seqtracks_vs_nodna"] = compare(S, "seqtracks", "nodna")
    out["gcscalar_vs_droplab"] = compare(S, "gcscalar", "droplab")
    for name, blk in list(out["vs_plain"].items()) + [("seqtracks_vs_nodna", out["seqtracks_vs_nodna"]), ("gcscalar_vs_droplab", out["gcscalar_vs_droplab"])]:
        for c in CONDS:
            if c in blk:
                v = blk[c]
                print(f"{name:20s} {c:6s} seeds {len(blk['seeds'])}  diff {v['mean_diff']:+.4f}  se seeds {v['se_seeds']:.4f}  se targets {v['se_targets']:.4f}  z {v['z']:+.2f}  per seed {v['per_seed']}")
    for arm, blk in out["mechanism"].items():
        for c in CONDS:
            if c in blk:
                v = blk[c]
                print(f"tilt {arm:14s} {c:6s} Ren {v['ren']:+.3f}  Bernstein {v['bernstein']:+.3f}  diff {v['diff']:+.3f}  se targets {v['se_targets']:.3f}  se seeds {v['se_seeds']:.3f}  minus plain {v.get('diff_minus_plain', float('nan')):+.3f} (se {v.get('se_seeds_paired', float('nan')):.3f})")
    print("levels", json.dumps(out["levels"]))
    if a.out:
        Path(a.out).write_text(json.dumps(out, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
