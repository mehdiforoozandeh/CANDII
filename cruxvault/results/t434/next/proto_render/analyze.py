"""t434 next/proto_render: every table of RESULT.md from the row files (laptop; numpy).

    python cruxvault/results/t434/next/proto_render/analyze.py [--dir DIR]

Reads DIR/rows_val.tsv (45 validation experiments x source x blend x ceiling), DIR/rows_fold.tsv
(the 47 training libraries the fold model never used), DIR/rows_expo.tsv (ATAC-seq and paired-end
training libraries under the final models) and DIR/refs.tsv; writes DIR/tables.md and
DIR/numbers.json. Row columns: tools/t434/proto_render.py. Scores: ../single/RESULT.md section 2.

Every fitted number comes from rows_fold.tsv or refs.tsv (training experiments only):
  rho       shrink factor per mark group = mean of max(r, 0) over the fold libraries of the group
            (the recipe's rule, tools/t406/recipe.py fit_rho), per blend
  strength  the anchor strength with the lowest mean log squared error over the fold libraries
  map       a + b x + c A: least squares per fold library, coefficients averaged per assay when
            the assay has at least MIN_ASSAY libraries, else per mark group
The validation rows are then read once, with those numbers fixed.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import statistics
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from tools.t406 import recipe as T6  # noqa: E402
from tools.t434 import proxy as PX  # noqa: E402

SEEDS = ("seed0", "seed1", "seed2")
SRC = (*SEEDS, "ens")
STRENGTHS = (0.0, 0.25, 0.5, 0.75, 1.0)
CLASSES = ("all", "narrow histone", "broad histone", "accessibility")
MIN_ASSAY = 2
SUMS = ("n", "sx", "sy", "sxx", "syy", "sxy", "nt", "sx_t", "sy_t", "sxx_t", "syy_t", "sxy_t")


def read_tsv(path) -> list[dict]:
    """Rows of a tab-separated file; `<path>.gz` is read when the plain file is absent."""
    import gzip
    path = Path(path)
    if not path.is_file():
        with gzip.open(str(path) + ".gz", "rt", encoding="utf-8", newline="") as fh:
            return list(csv.DictReader(fh, delimiter="\t"))
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def klass(r: dict) -> str:
    c = r["assay_class"]
    return "accessibility" if c.startswith("accessibility") else c.replace("_", " ")


def group(r: dict) -> str:
    return T6.TARGET_GROUP.get(r["assay"]) or T6.CLASS_GROUP[r["assay_class"]]


def index(rows: list[dict]) -> dict:
    return {(r["track"], r["source"], r["blend"], r["ceiling"]): r for r in rows}


def acc(r: dict) -> dict:
    return {k: float(r[k]) for k in SUMS}


def meas(r: dict, slope: float = 1.0) -> dict:
    """mse, r, r2_raw of m + slope (x - m) against the truth, from the row's sums."""
    return PX.measures(acc(r), slope)


def anchor_slope(r: dict, strength: float) -> float:
    """b^strength, b = (training height contrast of the assay) / (the track's own contrast)."""
    cx = float(r["x_top"]) - float(r["sx"]) / float(r["n"])
    cr = float(r["ref_contrast"]) if r.get("ref_contrast") else float("nan")
    if not (cx > 0 and cr > 0):
        return 1.0
    return (cr / cx) ** strength


def fit_rho(fold: dict, blend: str) -> dict:
    """{mark group: mean of max(r, 0)} over the fold libraries (accessibility borrows the sharp
    marks, as tools/t406/recipe.py group_members)."""
    per: dict = {}
    for (t, s, b, c), r in fold.items():
        if s != "fold" or b != blend or c:
            continue
        for g in T6.group_members(r["assay"], r["assay_class"]):
            per.setdefault(g, []).append(max(meas(r)["r"], 0.0))
    return {g: {"rho": statistics.mean(v), "n": len(v)} for g, v in sorted(per.items())}


# ---------------------------------------------------------------------------- map a + b x + c A
def ols_map(r: dict) -> tuple | None:
    """(a, b, c) of the least-squares fit of the truth on [1, x, A], from the row's sums."""
    if not r.get("saa"):
        return None
    n, sx, sy, sxx, sxy = (float(r[k]) for k in ("n", "sx", "sy", "sxx", "sxy"))
    sa, saa, sxa, sya = (float(r[k]) for k in ("sa", "saa", "sxa", "sya"))
    G = np.array([[n, sx, sa], [sx, sxx, sxa], [sa, sxa, saa]])
    try:
        return tuple(np.linalg.solve(G, np.array([sy, sxy, sya])))
    except np.linalg.LinAlgError:
        return None


def map_meas(r: dict, a: float, b: float, c: float) -> dict:
    """mse and r of a + b x + c A against the truth, from the row's sums."""
    n, sx, sy, sxx, syy, sxy = (float(r[k]) for k in ("n", "sx", "sy", "sxx", "syy", "sxy"))
    sa, saa, sxa, sya = (float(r[k]) for k in ("sa", "saa", "sxa", "sya"))
    sse = (syy - 2 * (a * sy + b * sxy + c * sya) + a * a * n + b * b * sxx + c * c * saa
           + 2 * a * b * sx + 2 * a * c * sa + 2 * b * c * sxa)
    sp = b * sx + c * sa
    spp = b * b * sxx + c * c * saa + 2 * b * c * sxa
    spy = b * sxy + c * sya
    vp, vy = spp / n - (sp / n) ** 2, syy / n - (sy / n) ** 2
    cov = spy / n - sp * sy / n / n
    return {"mse": sse / n, "r": cov / math.sqrt(vp * vy) if vp > 0 and vy > 0 else float("nan"),
            "r2_raw": 1 - sse / n / vy}


def fit_maps(fold: dict, blend: str) -> dict:
    """{"assay": {assay: (a, b, c, n)}, "group": {group: (a, b, c, n)}} from the fold libraries."""
    per_a, per_g = {}, {}
    for (t, s, b, c), r in fold.items():
        if s != "fold" or b != blend or c:
            continue
        co = ols_map(r)
        if co is None:
            continue
        per_a.setdefault(r["assay"], []).append(co)
        per_g.setdefault(group(r), []).append(co)
    mean = lambda v: (*np.mean(np.array(v), axis=0).tolist(), len(v))  # noqa: E731
    return {"assay": {k: mean(v) for k, v in sorted(per_a.items())},
            "group": {k: mean(v) for k, v in sorted(per_g.items())}}


def map_for(maps: dict, r: dict, per_assay: bool) -> tuple:
    m = maps["assay"].get(r["assay"])
    if per_assay and m is not None and m[3] >= MIN_ASSAY:
        return m[:3]
    return maps["group"][group(r)][:3]


# ---------------------------------------------------------------------------- comparisons
def compare(entry: dict, ref: dict) -> dict:
    """entry, ref: {track: measures}. The paired scores over the tracks both hold."""
    tr = sorted(set(entry) & set(ref))
    lm = [math.log(entry[t]["mse"] / ref[t]["mse"]) for t in tr]
    out = {"n": len(tr), "primary": statistics.mean(lm) if tr else float("nan"),
           "se": statistics.stdev(lm) / math.sqrt(len(lm)) if len(lm) > 1 else float("nan"),
           "d_r": statistics.mean(entry[t]["r"] - ref[t]["r"] for t in tr) if tr else float("nan"),
           "matched": (statistics.mean(math.log((1 - entry[t]["r"] ** 2) / (1 - ref[t]["r"] ** 2))
                                       for t in tr) if tr else float("nan")),
           "better": sum(1 for x in lm if x < 0)}
    return out


def spread(entries: list[dict]) -> float:
    """Root mean square over tracks of the SD over the entries of log(mse)."""
    tr = sorted(set.intersection(*(set(e) for e in entries)))
    v = [statistics.stdev(math.log(e[t]["mse"]) for e in entries) ** 2 for t in tr]
    return math.sqrt(statistics.mean(v)) if v else float("nan")


def worst(entries: list[dict], ref: dict) -> float:
    tr = sorted(set.intersection(set(ref), *(set(e) for e in entries)))
    if not tr:
        return float("nan")
    return statistics.mean(math.log(max(e[t]["mse"] for e in entries) / ref[t]["mse"]) for t in tr)


def floor2(vals: list[float]) -> float:
    vals = [v for v in vals if not math.isnan(v)]
    return 2.0 * statistics.stdev(vals) if len(vals) > 1 else float("nan")


def fmax(a: float, b: float) -> float:
    """The larger of two noise floors (a missing one is ignored)."""
    v = [x for x in (a, b) if not math.isnan(x)]
    return max(v) if v else float("nan")


def verdict(delta: float, floor: float) -> str:
    if math.isnan(delta) or math.isnan(floor):
        return "n/a"
    if abs(delta) <= floor:
        return "tie"
    return "better" if delta < 0 else "worse"


def f(x, nd=3, sign=True) -> str:
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return "n/a"
    return f"{x:+.{nd}f}" if sign else f"{x:.{nd}f}"


def table(head: list[str], rows: list[list]) -> str:
    L = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    L += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(L) + "\n"


class Val:
    """The validation rows with the entries the questions need."""

    def __init__(self, rows: list[dict]):
        self.ix = index(rows)
        self.tracks = sorted({r["track"] for r in rows})
        self.info = {r["track"]: r for r in rows}
        self.blends = sorted({r["blend"] for r in rows})

    def of(self, cls: str) -> list[str]:
        return [t for t in self.tracks if cls == "all" or klass(self.info[t]) == cls]

    def row(self, t, s, b, c=""):
        return self.ix.get((t, s, b, c))

    def entry(self, s: str, b: str, c: str = "", fn=None, cls: str = "all") -> dict:
        """{track: measures} of source s, blend b, ceiling c; fn(row) -> measures (default plain)."""
        out = {}
        for t in self.of(cls):
            r = self.row(t, s, b, c)
            if r is not None:
                out[t] = (fn or meas)(r)
        return out


def per_source(V: Val, make, ref_make, cls="all") -> dict:
    """{source: compare(make(source), ref_make(source))} plus the seeds' spread and worst."""
    out = {s: compare(make(s, cls), ref_make(s, cls)) for s in SRC}
    seeds = [make(s, cls) for s in SEEDS]
    out["spread"] = spread(seeds)
    out["worst"] = worst(seeds, ref_make("ens", cls))
    out["floor"] = floor2([out[s]["primary"] for s in SEEDS])   # 2 x SD over seeds of this score
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default=str(HERE))
    a = ap.parse_args(argv)
    D = Path(a.dir)
    V = Val(read_tsv(D / "rows_val.tsv"))
    fold = index(read_tsv(D / "rows_fold.tsv"))
    expo = read_tsv(D / "rows_expo.tsv") if (D / "rows_expo.tsv").is_file() else []
    N: dict = {"n_val": len(V.tracks), "blends": V.blends,
               "n_by_class": {c: len(V.of(c)) for c in CLASSES}}
    md: list[str] = []
    has = lambda b: b in V.blends  # noqa: E731
    REC = "ridge5"                                            # recipe v2's blend

    # ---- noise floors: 2 x SD over the seeds of (seed against the 3-seed mean), per base and class
    floors = {}
    for b in ("none", REC):
        for cls in CLASSES:
            v = [compare(V.entry(s, b, cls=cls), V.entry("ens", b, cls=cls)) for s in SEEDS]
            floors[(b, cls)] = {"primary": floor2([x["primary"] for x in v]),
                                "d_r": floor2([x["d_r"] for x in v]),
                                "matched": floor2([x["matched"] for x in v])}
    N["floors"] = {f"{b}|{c}": v for (b, c), v in floors.items()}
    md.append("## Noise floors (2 x SD over the three seeds of seed against 3-seed mean)\n")
    md.append("Every verdict below uses the larger of this floor and 2 x SD over the three seeds "
              "of the compared score itself.\n")
    md.append(table(["base", "class", "n", "primary", "d_r", "matched"],
                    [[b, c, len(V.of(c)), f(floors[(b, c)]["primary"], 3, False),
                      f(floors[(b, c)]["d_r"], 4, False), f(floors[(b, c)]["matched"], 3, False)]
                     for b in ("none", REC) for c in CLASSES]))

    # ---- Q1 towers
    md.append("## Q1. Extreme predictions\n")
    rows = []
    for s, b in (("ens", REC), ("ens", "none"), ("seed0", "none"), ("seed1", "none"), ("seed2", "none")):
        for cls in CLASSES:
            rr = [V.row(t, s, b) for t in V.of(cls)]
            rr = [r for r in rr if r is not None and r.get("ref_q")]
            if not rr:
                continue
            g = lambda k: [int(r[k]) for r in rr]  # noqa: E731
            r2 = [meas(r)["r2_raw"] for r in rr]
            rows.append([s, b, cls, len(rr), sum(1 for x in g("n_gt_3q") if x), sum(g("n_gt_3q")),
                         sum(1 for x in g("n_gt_10q") if x), sum(g("n_gt_10q")),
                         sum(1 for x in g("n_gt_max") if x), sum(g("n_gt_max")),
                         f(max(float(r["x_max"]) / float(r["ref_max"]) for r in rr), 2, False),
                         f(statistics.mean(r2), 3), f(min(r2), 3)])
    md.append("Bins of the rendered track above the training reference of the assay (q = median over "
              "training tracks of their 99.99th percentile; max = the largest value of any training "
              "track), on the scored bins of chr1, chr8, chr21.\n")
    md.append(table(["source", "blend", "class", "experiments", "with a bin > 3q", "bins > 3q",
                     "with a bin > 10q", "bins > 10q", "with a bin > max", "bins > max",
                     "largest x_max / max", "mean raw R2", "lowest raw R2"], rows))
    N["q1_counts"] = rows
    wrows = []
    cand = [r for (t, s, b, c), r in V.ix.items() if not c and b in ("none", REC) and r.get("ref_q")]
    cand.sort(key=lambda r: -float(r["x_max"]) / float(r["ref_max"]))
    seen = set()
    for r in cand:
        if r["track"] in seen:
            continue
        seen.add(r["track"])
        wrows.append([r["track"], r["assay"], r["run_type"], r["source"], r["blend"],
                      f(float(r["x_max"]), 0, False), f(float(r["y_max"]), 0, False),
                      f(float(r["ref_q"]), 0, False), f(float(r["ref_max"]), 0, False),
                      r["n_gt_3q"], r["n_gt_max"], f(float(r["v_max"]), 0, False), r["v_n640"],
                      f(meas(r)["r2_raw"], 3)])
        if len(wrows) == 10:
            break
    md.append("Worst experiments by (largest rendered value) / (training max), the worst source of "
              "each:\n")
    md.append(table(["track", "assay", "run type", "source", "blend", "largest rendered value",
                     "largest truth value", "q", "training max", "bins > 3q", "bins > max",
                     "largest core value", "core bins > 640", "raw R2"], wrows))
    N["q1_worst"] = wrows
    crow = []
    for b in ("none", REC):
        for ceil in ("max", "3q"):
            for cls in CLASSES:
                res = per_source(V, lambda s, c, b=b, ceil=ceil: V.entry(s, b, ceil, cls=c),
                                 lambda s, c, b=b: V.entry(s, b, cls=c), cls)
                fl = fmax(floors[(b, cls)]["primary"], res["floor"])
                crow.append([b, ceil, cls, res["ens"]["n"]]
                            + [f(res[s]["primary"], 4) for s in SRC]
                            + [f(fl, 3, False), verdict(res["ens"]["primary"], fl),
                               sum(1 for t in V.of(cls) if V.row(t, "ens", b, ceil) is not None
                                   and meas(V.row(t, "ens", b, ceil))["mse"]
                                   != meas(V.row(t, "ens", b))["mse"])])
    md.append("Score with a ceiling on the rendered value against no ceiling (same source and "
              "blend; primary score, below 0 = the ceiling is better):\n")
    md.append(table(["blend", "ceiling", "class", "n", "seed 0", "seed 1", "seed 2", "3-seed mean",
                     "noise floor", "verdict (3-seed mean)", "experiments changed"], crow))
    N["q1_ceiling"] = crow
    if expo:
        erow = []
        for r in expo:
            if r["ceiling"] or r["blend"] != "none":
                continue
            m = meas(r)
            E = index(expo)
            mc = meas(E[(r["track"], r["source"], "none", "max")]) if (r["track"], r["source"], "none", "max") in E else None
            erow.append([r["track"], r["assay"], r["run_type"], r["source"], r["chroms"],
                         f(float(r["v_max"]), 0, False), r["v_n100"], r["v_n640"],
                         f(float(r["x_max"]), 0, False), f(float(r["y_max"]), 0, False),
                         f(float(r["ref_max"]), 0, False) if r.get("ref_max") else "n/a",
                         r.get("n_gt_3q", ""), r.get("n_gt_max", ""), f(m["r"], 3, False),
                         f(m["r2_raw"], 3), f(mc["r2_raw"], 3) if mc else "n/a"])
        md.append("ATAC-seq and paired-end TRAINING libraries under the final models (the library "
                  "is hidden from the inputs, but the models were fitted on it; the reference "
                  "leaves the library out):\n")
        md.append(table(["track", "assay", "run type", "source", "chromosomes", "largest core value",
                         "core bins > 100", "core bins > 640", "largest rendered value",
                         "largest truth value", "training max (others)", "bins > 3q", "bins > max",
                         "r", "raw R2", "raw R2 with ceiling max"], erow))
        N["q1_expo"] = erow

    # ---- Q2 blends
    md.append("## Q2. With and without the neighbor-cell blend\n")
    names = {"none": "model alone", "ridge5": "current blend (5-neighbor ridge, genome-wide fit)",
             "avg": "blend with the plain cross-cell mean", "nf": "blend with the neighbor-free ridge",
             "full3": "blend with the 5-neighbor ridge, 3-chromosome fit",
             "pc3": "blend with the cross-cell mean plus 3 principal directions"}
    q2 = []
    for b in ("none", "avg", "pc3", "nf", "full3"):
        if not has(b):
            continue
        for cls in CLASSES:
            res = per_source(V, lambda s, c, b=b: V.entry(s, b, cls=c),
                             lambda s, c: V.entry(s, REC, cls=c), cls)
            fl = dict(floors[(REC, cls)])
            fl["primary"] = fmax(fl["primary"], res["floor"])
            q2.append([names[b], cls, res["ens"]["n"]] + [f(res[s]["primary"]) for s in SRC]
                      + [f(res["ens"]["se"], 3, False), f(fl["primary"], 3, False),
                         verdict(res["ens"]["primary"], fl["primary"]), f(res["ens"]["d_r"], 4),
                         f(fl["d_r"], 4, False), f(res["ens"]["matched"]),
                         f"{res['ens']['better']} of {res['ens']['n']}",
                         f(res["spread"], 3, False), f(res["worst"])])
    md.append("Reference: the current blend on the same source. Primary score below 0 = better "
              "than the current blend.\n")
    md.append(table(["entry", "class", "n", "seed 0", "seed 1", "seed 2", "3-seed mean",
                     "SE over experiments", "noise floor", "verdict (3-seed mean)", "d_r (3-seed mean)",
                     "d_r floor", "matched", "experiments better", "seed spread", "worst seed"], q2))
    N["q2"] = q2
    if has("nf") and has("full3"):
        q2b = []
        for cls in CLASSES:
            res = per_source(V, lambda s, c: V.entry(s, "nf", cls=c),
                             lambda s, c: V.entry(s, "full3", cls=c), cls)
            q2b.append([cls, res["ens"]["n"]] + [f(res[s]["primary"]) for s in SRC]
                       + [f(res["ens"]["d_r"], 4), f(res["ens"]["matched"])])
        md.append("Neighbor-free ridge against the 5-neighbor ridge, both fitted on the same three "
                  "chromosomes (the clean test of the neighbor list):\n")
        md.append(table(["class", "n", "seed 0", "seed 1", "seed 2", "3-seed mean", "d_r", "matched"], q2b))
        N["q2_nf_vs_full3"] = q2b
    only = []
    for b in [x for x in V.blends if x.endswith("_only")]:
        for cls in CLASSES:
            c = compare(V.entry("ens", b, cls=cls), V.entry("ens", REC, cls=cls))
            only.append([b, cls, c["n"], f(c["primary"]), f(c["d_r"], 4), f(c["matched"])])
    if only:
        md.append("The cross-cell term alone (model share 0, mean-matched to the 3-seed mean), "
                  "against the current blend:\n")
        md.append(table(["entry", "class", "n", "primary", "d_r", "matched"], only))
        N["q2_only"] = only

    # ---- Q3 seeds and the height step
    md.append("## Q3. Single seed against the 3-seed mean, and the height step\n")
    q3a = []
    for b in ("none", REC):
        for cls in CLASSES:
            ens = V.entry("ens", b, cls=cls)
            seeds = [V.entry(s, b, cls=cls) for s in SEEDS]
            c = [compare(e, ens) for e in seeds]
            q3a.append([b, cls, c[0]["n"]] + [f(x["primary"]) for x in c]
                       + [f(statistics.mean(x["primary"] for x in c)),
                          f(floors[(b, cls)]["primary"], 3, False),
                          f(statistics.mean(x["d_r"] for x in c), 4),
                          f(statistics.mean(x["matched"] for x in c)),
                          f(spread(seeds), 3, False), f(worst(seeds, ens))])
    md.append("Each seed against the 3-seed mean of the same blend:\n")
    md.append(table(["blend", "class", "n", "seed 0", "seed 1", "seed 2", "mean of seeds",
                     "noise floor", "d_r", "matched", "seed spread", "worst seed"], q3a))
    N["q3_seeds"] = q3a

    rho = {b: fit_rho(fold, b) for b in ("none", REC)}
    N["rho"] = rho
    md.append("Shrink factor per mark group, fitted on the fold libraries (training only):\n")
    md.append(table(["blend", "mark group", "rho", "libraries"],
                    [[b, g, f(d["rho"], 4, False), d["n"]] for b in rho for g, d in rho[b].items()]))

    def stepped(b, strength, shrink):
        def fn(r):
            sl = anchor_slope(r, strength) * (rho[b][group(r)]["rho"] if shrink else 1.0)
            return meas(r, sl)
        return fn

    grid = [(s, sh) for sh in (False, True) for s in STRENGTHS]
    q3f, pick = [], {}
    for b in ("none", REC):
        lib = sorted(t for (t, s, bb, c) in fold if s == "fold" and bb == b and not c
                     and fold[(t, s, bb, c)].get("ref_contrast"))
        base = {t: meas(fold[(t, "fold", b, "")]) for t in lib}
        best = {}
        for sh in (False, True):
            for s in STRENGTHS:
                c = compare({t: stepped(b, s, sh)(fold[(t, "fold", b, "")]) for t in lib}, base)
                q3f.append([b, f(s, 2, False), "yes" if sh else "no", c["n"], f(c["primary"]),
                            f(c["se"], 3, False), f"{c['better']} of {c['n']}"])
                best[(s, sh)] = c["primary"]
        pick[b] = {"all": min(best, key=best.get),
                   "no_shrink": min((k for k in best if not k[1]), key=best.get),
                   "shrink": min((k for k in best if k[1]), key=best.get)}
    N["q3_pick"] = {b: {k: list(v) for k, v in d.items()} for b, d in pick.items()}
    md.append("Strength chosen on the fold libraries (fold model, one seed; reference = the same "
              "rendering with no height step; primary below 0 = better):\n")
    md.append(table(["blend", "strength", "training shrink", "libraries", "primary", "SE",
                     "libraries better"], q3f))
    N["q3_fold"] = q3f
    md.append("Chosen on training: " + "; ".join(
        f"{b}: strength {pick[b]['all'][0]} {'with' if pick[b]['all'][1] else 'without'} the shrink "
        f"(best without shrink {pick[b]['no_shrink'][0]}, best with shrink {pick[b]['shrink'][0]})"
        for b in pick) + ".\n")
    q3v = []
    for b in ("none", REC):
        for cls in CLASSES:
            for s, sh in grid:
                make = lambda src, c, b=b, s=s, sh=sh: V.entry(src, b, fn=stepped(b, s, sh), cls=c)  # noqa: E731
                res = per_source(V, make, lambda src, c, b=b: V.entry("ens", b, cls=c), cls)
                own = compare(make("ens", cls), V.entry("ens", b, cls=cls))
                mark = [k for k, v in pick[b].items() if v == (s, sh)]
                q3v.append([b, cls, f(s, 2, False), "yes" if sh else "no", ",".join(mark)]
                           + [f(res[x]["primary"]) for x in SEEDS]
                           + [f(statistics.mean(res[x]["primary"] for x in SEEDS)), f(own["primary"]),
                              f(fmax(floors[(b, cls)]["primary"], res["floor"]), 3, False),
                              verdict(own["primary"], fmax(floors[(b, cls)]["primary"], res["floor"])),
                              f(res["spread"], 3, False), f(res["worst"]),
                              f"{own['better']} of {own['n']}"])
    md.append("Validation, read once. Reference of every row: the 3-seed mean of the same blend "
              "with no height step. 'chosen' marks the strength picked on training.\n")
    md.append(table(["blend", "class", "strength", "training shrink", "chosen", "seed 0", "seed 1",
                     "seed 2", "mean of seeds", "3-seed mean with the step", "noise floor",
                     "verdict (3-seed mean)", "seed spread", "worst seed", "experiments better (3-seed mean)"], q3v))
    N["q3_val"] = q3v

    # ---- Q4 the per-assay map
    md.append("## Q4. Per-assay map a + b x model + c x Average\n")
    maps = {b: fit_maps(fold, b) for b in ("none", REC)}
    N["maps"] = maps
    md.append("Coefficients fitted on the fold libraries (mean over libraries of the per-library "
              "least-squares fit; x = the fold model's rendering, A = the leave-one-out training "
              "Average of the official signal tracks):\n")
    md.append(table(["x", "level", "name", "a", "b (model)", "c (Average)", "libraries"],
                    [[b, lv, k, f(v[0], 3), f(v[1], 3), f(v[2], 3), v[3]]
                     for b in maps for lv in ("group", "assay") for k, v in maps[b][lv].items()]))
    q4 = []
    for xb in ("none", REC):
        for per_assay in (True, False):
            mk = lambda src, c, xb=xb, pa=per_assay: V.entry(  # noqa: E731
                src, xb, fn=lambda r: map_meas(r, *map_for(maps[xb], r, pa)) if r.get("saa") else None,
                cls=c)
            for refb in (REC, "none"):
                for cls in CLASSES:
                    def make(src, c):
                        return {t: m for t, m in mk(src, c).items() if m is not None}
                    res = per_source(V, make, lambda src, c, refb=refb: V.entry(src, refb, cls=c), cls)
                    fl = {"primary": fmax(floors[(refb, cls)]["primary"], res["floor"])}
                    q4.append([f"x = {'model alone' if xb == 'none' else 'current blend'}",
                               "per assay, else per group" if per_assay else "per mark group",
                               "recipe v2" if refb == REC else "model alone", cls, res["ens"]["n"]]
                              + [f(res[s]["primary"]) for s in SRC]
                              + [f(fl["primary"], 3, False), verdict(res["ens"]["primary"], fl["primary"]),
                                 f(res["ens"]["d_r"], 4), f(res["ens"]["matched"]),
                                 f"{res['ens']['better']} of {res['ens']['n']}",
                                 f(res["spread"], 3, False), f(res["worst"])])
    md.append("Validation, read once, recorded processing. Primary below 0 = the map is better "
              "than the reference on the same source.\n")
    md.append(table(["map input", "coefficients", "reference", "class", "n", "seed 0", "seed 1",
                     "seed 2", "3-seed mean", "noise floor", "verdict (3-seed mean)", "d_r", "matched",
                     "experiments better", "seed spread", "worst seed"], q4))
    N["q4"] = q4

    # the same map with coefficients from the OTHER validation experiments (leave one experiment
    # out), fitted on the same source's rendering: the test of the idea without the fold model
    def loo_entry(src, xb, per_assay, cls):
        co = {t: ols_map(V.row(t, src, xb)) for t in V.tracks
              if V.row(t, src, xb) is not None and V.row(t, src, xb).get("saa")}
        co = {t: v for t, v in co.items() if v is not None}
        out = {}
        for t in V.of(cls):
            if t not in co:
                continue
            r = V.row(t, src, xb)
            same_a = [co[u] for u in co if u != t and V.info[u]["assay"] == r["assay"]]
            same_g = [co[u] for u in co if u != t and group(V.info[u]) == group(r)]
            pool = same_a if per_assay and len(same_a) >= MIN_ASSAY else same_g
            if pool:
                out[t] = map_meas(r, *np.mean(np.array(pool), axis=0).tolist())
        return out

    q4l = []
    for xb in ("none", REC):
        for per_assay in (True, False):
            for refb in (REC, "none"):
                for cls in CLASSES:
                    res = per_source(V, lambda src, c, xb=xb, pa=per_assay: loo_entry(src, xb, pa, c),
                                     lambda src, c, refb=refb: V.entry(src, refb, cls=c), cls)
                    fl = fmax(floors[(refb, cls)]["primary"], res["floor"])
                    q4l.append([f"x = {'model alone' if xb == 'none' else 'current blend'}",
                                "per assay, else per group" if per_assay else "per mark group",
                                "recipe v2" if refb == REC else "model alone", cls, res["ens"]["n"]]
                               + [f(res[s]["primary"]) for s in SRC]
                               + [f(fl, 3, False), verdict(res["ens"]["primary"], fl),
                                  f(res["ens"]["d_r"], 4), f(res["ens"]["matched"]),
                                  f"{res['ens']['better']} of {res['ens']['n']}",
                                  f(res["spread"], 3, False), f(res["worst"])])
    md.append("Diagnostic, not a recipe step: the same map with coefficients from the OTHER "
              "validation experiments (leave one experiment out), fitted on the same source's "
              "rendering by the final models.\n")
    md.append(table(["map input", "coefficients", "reference", "class", "n", "seed 0", "seed 1",
                     "seed 2", "3-seed mean", "noise floor", "verdict (3-seed mean)", "d_r", "matched",
                     "experiments better", "seed spread", "worst seed"], q4l))
    N["q4_loo"] = q4l
    def pooled(rows, weighted):
        """One least-squares fit of [1, x, A] over all the rows' bins; `weighted`: each experiment
        weighs 1 / (its bins x its truth variance)."""
        G, g = np.zeros((3, 3)), np.zeros(3)
        for r in rows:
            n, sx, sy, sxx, sxy, sa, saa, sxa, sya = (
                float(r[k]) for k in ("n", "sx", "sy", "sxx", "sxy", "sa", "saa", "sxa", "sya"))
            w = 1.0 / (float(r["syy"]) - sy * sy / n) if weighted else 1.0
            G += w * np.array([[n, sx, sa], [sx, sxx, sxa], [sa, sxa, saa]])
            g += w * np.array([sy, sxy, sya])
        return np.linalg.solve(G, g).tolist()

    q4p = []
    for xb in ("none", REC):
        fr = [x for (t, sc, b, c), x in fold.items() if sc == "fold" and b == xb and not c and x.get("saa")]
        for weighted in (False, True):
            for fit in ("fold libraries", "other validation experiments (diagnostic)"):
                e = {}
                for t in V.tracks:
                    r = V.row(t, "ens", xb)
                    if r is None or not r.get("saa"):
                        continue
                    if fit.startswith("fold"):
                        pool = [x for x in fr if group(x) == group(r)]
                    else:
                        pool = [V.row(u, "ens", xb) for u in V.tracks if u != t
                                and group(V.info[u]) == group(r) and V.row(u, "ens", xb) is not None
                                and V.row(u, "ens", xb).get("saa")]
                    if pool:
                        e[t] = map_meas(r, *pooled(pool, weighted))
                for cls in CLASSES:
                    c = compare({t: m for t, m in e.items() if t in V.of(cls)},
                                V.entry("ens", REC, cls=cls))
                    q4p.append([f"x = {'model alone' if xb == 'none' else 'current blend'}",
                                "per experiment 1 / variance" if weighted else "none", fit, cls,
                                c["n"], f(c["primary"]), f(c["d_r"], 4), f(c["matched"]),
                                f"{c['better']} of {c['n']}"])
    md.append("One pooled least-squares fit per mark group in place of the mean of the "
              "per-library fits (3-seed mean, against recipe v2):\n")
    md.append(table(["map input", "weights", "fitted on", "class", "n", "primary", "d_r", "matched",
                     "experiments better"], q4p))
    N["q4_pooled"] = q4p
    oc = []
    for xb in ("none", REC):
        per = {}
        for t in V.tracks:
            r = V.row(t, "ens", xb)
            co = ols_map(r) if r is not None and r.get("saa") else None
            if co is not None:
                per.setdefault(group(r), []).append(co)
        for g, v in sorted(per.items()):
            m = np.mean(np.array(v), axis=0)
            fo = maps[xb]["group"].get(g)
            oc.append([xb, g, len(v), f(m[0], 3), f(m[1], 3), f(m[2], 3)]
                      + ([f(fo[0], 3), f(fo[1], 3), f(fo[2], 3)] if fo else ["n/a"] * 3))
    md.append("Mean least-squares coefficients per mark group on validation (3-seed mean; "
              "diagnostic) beside the coefficients fitted on the fold libraries:\n")
    md.append(table(["x", "mark group", "validation experiments", "a (validation)", "b (validation)",
                     "c (validation)", "a (fold)", "b (fold)", "c (fold)"], oc))
    N["q4_coef_compare"] = oc
    avg = []
    for cls in CLASSES:
        e = {}
        for t in V.of(cls):
            r = V.row(t, "ens", "none")
            if r is not None and r.get("saa"):
                e[t] = map_meas(r, 0.0, 0.0, 1.0)
        for refb in (REC, "none"):
            c = compare(e, V.entry("ens", refb, cls=cls))
            avg.append([cls, "recipe v2" if refb == REC else "model alone", c["n"], f(c["primary"]),
                        f(c["d_r"], 4), f(c["matched"]), f"{c['better']} of {c['n']}"])
    md.append("The training Average of the official signal tracks alone (a = 0, b = 0, c = 1), "
              "against the 3-seed mean:\n")
    md.append(table(["class", "reference", "n", "primary", "d_r", "matched", "experiments better"], avg))
    N["q4_average_alone"] = avg

    (D / "tables.md").write_text("\n".join(md), encoding="utf-8")
    (D / "numbers.json").write_text(json.dumps(N, indent=1, default=str) + "\n", encoding="utf-8")
    print("\n".join(md))
    return 0


if __name__ == "__main__":
    sys.exit(main())
