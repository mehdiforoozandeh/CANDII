"""Gap table of training against blind covariate cells, and the uniform allocation of synthetic
tracks over the blind-relevant cells (t412, D19, G13). Metadata only: no count, signal or truth
file is opened.

    python tools/t412/gaptable.py build --real <tables dir>/measurements.tsv \
        --blind cruxvault/results/t406/covshift/covshift_targets.tsv \
        --blind-cells cruxvault/results/t406/tracks.tsv \
        --exclude tools/t412/pefold_exclude.txt --out <dir> \
        --git-sha <sha> --job-id <slurm id> [--table eic_v1_3_2_c3]

Writes `<out>/GAP.md`, `<out>/gap_cells.tsv`, `<out>/measurements_by_setup.tsv` and
`<out>/allocation.json` (schema `t412.allocation.v1`).

Training rows: `in_eic = train`, `layer = uniform`, every fold experiment removed (the rule of
`realism.excluded`). A base row has `arm_knob` empty (pooled and replicate units); a knob view
has it set. Blind targets: rows `set = blind`, `role = target` of the covshift design, with the
`.raw` covariates; the blind cell type comes from `tracks.tsv` (board `blind`, by measurement id).

A covariate cell is (assay, run type, read length, lab, platform, log2-depth band of width 1;
band = [floor(log2 depth), floor + 1]). A cell is inside the real support when the uniform
training rows (base and knob) of its assay class hold (1) at least 3 rows with its run type,
(2) a read-length range [min, max] that contains its read length, and (3) a log2-depth range
that contains its whole band.

Allocation cells: every blind target cell (`source` = `target`). An assay of the training assay
mix with no blind target gets the setups of the target cells of its assay class (`class`), or,
for a ChIP class with no blind target (the control), the setups of every ChIP target cell
(`chip`; the controls of the 45 blind ChIP targets have 100 bp reads,
`cruxvault/results/t404/scale_probe/cov_blind51_ext.tsv`). `weight` is uniform over the cells
of one assay.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

_TOOLS = Path(__file__).resolve().parents[1]
if str(_TOOLS) not in sys.path:
    sys.path.insert(0, str(_TOOLS))

from t412.realism import excluded, read_tsv  # noqa: E402

SCHEMA = "t412.allocation.v1"
SETUP = ("run_type", "read_length", "lab", "platform")
MIN_RUNTYPE_ROWS = 3
ACCESS = ("accessibility_atac", "accessibility_dnase")
#: covariates randomized over their real EIC range (table column = allocation key)
RANDOMIZED = ("dedup", "mapq_threshold", "antibody", "donor", "pipeline", "pipeline_version")
#: covshift `.raw` column -> table column
BLIND_COLS = {"log2_depth.raw": "depth_reads", "run_type_pe.raw": "run_type",
              "read_length.raw": "read_length", "dedup_on.raw": "dedup",
              "mapq_threshold.raw": "mapq_threshold", "pipeline_id.raw": "pipeline",
              "pipeline_version_id.raw": "pipeline_version", "lab_id.raw": "lab",
              "platform_id.raw": "platform", "antibody_id.raw": "antibody",
              "donor_id.raw": "donor"}


# ------------------------------------------------------------------ inputs

def band(depth_reads) -> tuple:
    """The log2-depth band of width 1 that holds a depth: (floor(log2 d), floor + 1)."""
    lo = math.floor(math.log2(float(depth_reads)))
    return (float(lo), float(lo + 1))


def _rl(r: dict) -> int:
    return int(float(r["read_length"]))


def cell_key(r: dict) -> tuple:
    return (r["assay"], r["run_type"], _rl(r), r["lab"], r["platform"], band(r["depth_reads"]))


def train_rows(rows: list, xids: set) -> list:
    """Uniform-layer `in_eic = train` rows outside the fold, with a usable depth and read length;
    each gets `kind` = `base` (arm_knob empty) or `knob`."""
    out = []
    for r in rows:
        if r.get("in_eic") != "train" or r.get("layer") != "uniform" or excluded(r, xids):
            continue
        try:
            if float(r["depth_reads"]) <= 0:
                continue
            _rl(r)
        except (KeyError, ValueError, TypeError):
            continue
        out.append({**r, "kind": "knob" if r.get("arm_knob") else "base"})
    return out


def load_blind(design_rows: list, cell_rows: list | None = None) -> list:
    """Blind targets (set = blind, role = target) with the table's column names; `cell` from the
    blind rows of tracks.tsv (by measurement id), else empty."""
    cells = {r["measurement_id"]: r["cell"] for r in (cell_rows or [])
             if r.get("board", "blind") == "blind"}
    out = []
    for r in design_rows:
        if r.get("set") != "blind" or r.get("role") != "target":
            continue
        b = {"measurement_id": r["measurement_id"], "assay": r["assay"],
             "assay_class": r["assay_class"], "cell": cells.get(r["measurement_id"], "")}
        b.update({col: r[raw] for raw, col in BLIND_COLS.items()})
        out.append(b)
    return out


# ------------------------------------------------------------------ support

def class_ranges(train: list) -> dict:
    """Per assay class: run-type counts, read-length range and log2-depth range of its uniform
    training rows (base and knob)."""
    acc = defaultdict(lambda: {"rt": Counter(), "rl": [], "d": []})
    for r in train:
        a = acc[r["assay_class"]]
        a["rt"][r["run_type"]] += 1
        a["rl"].append(_rl(r))
        a["d"].append(math.log2(float(r["depth_reads"])))
    return {c: {"run_type": dict(a["rt"]), "read_length": [min(a["rl"]), max(a["rl"])],
                "depth_log2": [min(a["d"]), max(a["d"])]} for c, a in acc.items()}


def in_support(rng_cls: dict | None, run_type: str, read_length: int, depth_log2) -> dict:
    """The three real-support conditions. `depth_log2` is a value or a [lo, hi] band (the band
    must lie inside the class depth range)."""
    if not rng_cls:
        return {"run_type": False, "read_length": False, "depth": False, "in_real_support": False}
    lo, hi = (depth_log2, depth_log2) if np.isscalar(depth_log2) else depth_log2
    c = {"run_type": rng_cls["run_type"].get(run_type, 0) >= MIN_RUNTYPE_ROWS,
         "read_length": rng_cls["read_length"][0] <= read_length <= rng_cls["read_length"][1],
         "depth": rng_cls["depth_log2"][0] <= lo and hi <= rng_cls["depth_log2"][1]}
    c["in_real_support"] = all(c.values())
    return c


# ------------------------------------------------------------------ build

def _match(rows: list, assay: str, **kw) -> int:
    """Rows of `assay` that equal every given covariate (`band` compares the depth band)."""
    n = 0
    for r in rows:
        if r["assay"] != assay:
            continue
        if "band" in kw and band(r["depth_reads"]) != kw["band"]:
            continue
        if "read_length" in kw and _rl(r) != kw["read_length"]:
            continue
        if any(r[k] != v for k, v in kw.items() if k not in ("band", "read_length")):
            continue
        n += 1
    return n


def _setup_of(c: dict) -> tuple:
    return (c["run_type"], c["read_length"], c["lab"], c["platform"], tuple(c["depth_log2"]))


def _cell(assay, cls, setup, source, base, knob, ranges) -> dict:
    rt, rl, lab, plat, bd = setup
    nb = _match(base, assay, run_type=rt, read_length=rl, lab=lab, platform=plat, band=bd)
    nk = _match(knob, assay, run_type=rt, read_length=rl, lab=lab, platform=plat, band=bd)
    sup = in_support(ranges.get(cls), rt, rl, list(bd))
    return {"assay": assay, "assay_class": cls, "run_type": rt, "read_length": rl, "lab": lab,
            "platform": plat, "depth_log2": list(bd), "source": source, "n_blind_targets": 0,
            "n_blind_cells": 0, "n_train_base": nb, "n_train_knob": nk, "n_train_rows": nb + nk,
            "support": {k: v for k, v in sup.items() if k != "in_real_support"},
            "in_real_support": sup["in_real_support"]}


def build(table_rows: list, design_rows: list, xids: set, cell_rows: list | None = None,
          header: dict | None = None) -> dict:
    """Everything GAP.md and allocation.json need, from the real table rows, the blind design
    rows, the fold ids and the blind cell rows."""
    train = train_rows(table_rows, xids)
    blind = load_blind(design_rows, cell_rows)
    base = [r for r in train if r["kind"] == "base"]
    knob = [r for r in train if r["kind"] == "knob"]
    pooled = [r for r in base if r.get("unit") == "pooled"]
    ranges = class_ranges(train)
    cls_of = {r["assay"]: r["assay_class"] for r in train}
    cls_of.update({b["assay"]: b["assay_class"] for b in blind})

    groups = defaultdict(list)
    for b in blind:
        groups[cell_key(b)].append(b)
    target_cells = []
    for key in sorted(groups, key=str):
        bs = groups[key]
        assay, rt, rl, lab, plat, bd = key
        c = _cell(assay, bs[0]["assay_class"], key[1:], "target", base, knob, ranges)
        c.update({"n_blind_targets": len(bs),
                  "n_blind_cells": len({b["cell"] for b in bs if b["cell"]}),
                  "n_train_assay_rt_rl": _match(train, assay, run_type=rt, read_length=rl),
                  "n_train_assay_lab": _match(train, assay, lab=lab),
                  "n_train_assay_platform": _match(train, assay, platform=plat),
                  "n_train_assay_band": _match(train, assay, band=bd)})
        target_cells.append(c)

    n_assay = Counter(r["assay"] for r in pooled)
    tot = sum(n_assay.values())
    mix = {a: n_assay[a] / tot for a in sorted(n_assay)}

    by_class, chip = defaultdict(list), []
    for c in target_cells:
        s = _setup_of(c)
        if s not in by_class[c["assay_class"]]:
            by_class[c["assay_class"]].append(s)
        if c["assay_class"] not in ACCESS and s not in chip:
            chip.append(s)
    cells = [dict(c) for c in target_cells]
    have = {c["assay"] for c in cells}
    for assay in mix:
        if assay in have:
            continue
        cls = cls_of[assay]
        if by_class.get(cls):
            src, pool = "class", by_class[cls]
        elif cls not in ACCESS:
            src, pool = "chip", chip
        else:
            src, pool = "none", []
        cells += [_cell(assay, cls, s, src, base, knob, ranges) for s in pool]
    per_assay = Counter(c["assay"] for c in cells)
    for c in cells:
        c["weight"] = 1.0 / per_assay[c["assay"]]

    randomized = {k: sorted({r[k] for r in base if r.get(k, "") != ""}) for k in RANDOMIZED}
    by_cls_rand = {cls: {k: sorted({r[k] for r in base if r["assay_class"] == cls
                                    and r.get(k, "") != ""}) for k in RANDOMIZED}
                   for cls in sorted({r["assay_class"] for r in base})}

    alloc = dict(header or {})
    alloc.update({"schema": SCHEMA, "n_excluded_experiments": len(xids), "cells": cells,
                  "assay_mix": mix, "assay_class": {a: cls_of[a] for a in sorted(cls_of)},
                  "randomized": randomized, "randomized_by_class": by_cls_rand,
                  "class_ranges": ranges})
    return {"alloc": alloc, "train": train, "base": base, "knob": knob, "pooled": pooled,
            "blind": blind, "target_cells": target_cells, "ranges": ranges}


# ------------------------------------------------------------------ generator interface

def draw_setup(alloc: dict, assay: str, rng) -> dict:
    """One allocation setup for `assay`: a cell drawn by `weight`, depth uniform in its band."""
    cells = [c for c in alloc["cells"] if c["assay"] == assay]
    if not cells:
        raise KeyError(f"no allocation cell for assay {assay!r}")
    w = np.array([c["weight"] for c in cells], float)
    c = cells[int(rng.choice(len(cells), p=w / w.sum()))]
    lo, hi = c["depth_log2"]
    return {"lab": c["lab"], "platform": c["platform"], "read_length": int(c["read_length"]),
            "run_type": c["run_type"], "depth_log2": float(rng.uniform(lo, hi)),
            "kind": "alloc"}


def _round(quota: np.ndarray, n: int, rng) -> np.ndarray:
    """Largest-remainder rounding of `quota` (sums to n) to integers that sum to n; ties broken
    by a seeded permutation."""
    out = np.floor(quota + 1e-9).astype(int)
    left = n - int(out.sum())
    if left > 0:
        perm = rng.permutation(len(quota))
        order = perm[np.argsort(-(quota - out)[perm], kind="stable")]
        out[order[:left]] += 1
    return out


def to_priors(fit: dict) -> dict:
    """No flat priors keys: the generator reads the allocation file itself (`--allocation`)."""
    return {}


def plan(alloc: dict, n_tracks: int, seed: int = 0) -> list:
    """Synthetic tracks per allocation cell (aligned with `alloc["cells"]`) for a total of
    `n_tracks`: assays by `assay_mix` (only assays with a cell), cells uniform by `weight`."""
    rng = np.random.default_rng(seed)
    have = {c["assay"] for c in alloc["cells"]}
    assays = [a for a in sorted(alloc["assay_mix"]) if a in have]
    p = np.array([alloc["assay_mix"][a] for a in assays], float)
    per_assay = _round(n_tracks * p / p.sum(), n_tracks, rng)
    counts = [0] * len(alloc["cells"])
    for a, k in zip(assays, per_assay):
        idx = [i for i, c in enumerate(alloc["cells"]) if c["assay"] == a]
        w = np.array([alloc["cells"][i]["weight"] for i in idx], float)
        for i, m in zip(idx, _round(k * w / w.sum(), int(k), rng)):
            counts[i] = int(m)
    return counts


# ------------------------------------------------------------------ report

def _tsv(path, rows, cols):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: (json.dumps(v) if isinstance(v, (list, dict, bool)) else v)
                        for k, v in r.items()})


def _tab(head, rows) -> list:
    out = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    return out + ["| " + " | ".join(str(x) for x in r) + " |" for r in rows]


def _bandstr(d) -> str:
    return f"[{int(d[0])}, {int(d[1])})"


TRACKS_PER_CELL = 10   # 7 core assays + N_EXTRA 3, 2 views; view 0 is training-typical


def markdown(res: dict) -> str:
    A, tc, base, pooled, blind = (res["alloc"], res["target_cells"], res["base"],
                                  res["pooled"], res["blind"])
    zero = sum(c["n_train_rows"] == 0 for c in tc)
    L = ["# Gap table: training against blind covariate cells (t412, D19)", "",
         "Metadata only. No count, signal or truth file was opened. Rebuild: `bash runall.sh`. "
         "Tool: `tools/t412/gaptable.py`.", "",
         f"Training rows: table `{A.get('table')}`, in_eic = train, layer = uniform, "
         f"{A['n_excluded_experiments']} fold experiments removed: {len(base)} base rows "
         f"({len(pooled)} pooled), {len(res['knob'])} knob views. Blind targets: {len(blind)} "
         "(covshift `.raw` covariates; their depth is the 50 M read cap of the blind prediction "
         "run).", "",
         "A covariate cell is (assay, run type, read length, lab, platform, log2-depth band of "
         "width 1). `train base` and `train knob` count rows of the exact cell. `support` = "
         "inside the real support of the assay class (plan v6 Terms: >= 3 class rows with the "
         "run type; the class read-length range holds it; the class log2-depth range holds the "
         "whole band). The `same assay+...` columns count training rows (base and knob) of the "
         "assay that share only the named covariates.", "", "## Blind target cells", ""]
    rows = [[c["assay"], c["run_type"], c["read_length"], c["lab"], c["platform"],
             _bandstr(c["depth_log2"]), c["n_blind_targets"], c["n_blind_cells"],
             c["n_train_base"], c["n_train_knob"], c["n_train_assay_rt_rl"],
             c["n_train_assay_lab"], c["n_train_assay_platform"], c["n_train_assay_band"],
             "yes" if c["in_real_support"] else
             "no (" + ", ".join(k for k, v in c["support"].items() if not v) + ")"] for c in tc]
    L += _tab(["assay", "run type", "read len", "lab", "platform", "log2 depth",
               "blind targets", "blind cell types", "train base", "train knob",
               "same assay+run type+read len", "same assay+lab", "same assay+platform",
               "same assay+band", "support"], rows)

    cells_of, tr_assays = defaultdict(set), defaultdict(set)
    for r in pooled:
        cells_of[r["assay"]].add(r["cell"])
        tr_assays[r["cell"]].add(r["assay"])
    b_assays = Counter(b["assay"] for b in blind)
    b_cells, bc = defaultdict(set), defaultdict(list)
    for b in blind:
        b_cells[b["assay"]].add(b["cell"])
        bc[b["cell"]].append(b["assay"])
    L += ["", "## Axis 1: cell type", "",
          "Training cell types per blind assay (unique `cell` of pooled base rows).", ""]
    L += _tab(["assay", "training cell types", "blind targets", "blind cell types",
               "blind cell types that also have a training row of this assay"],
              [[a, len(cells_of[a]), b_assays[a], len(b_cells[a]),
                len(b_cells[a] & cells_of[a])] for a in sorted(b_assays)])
    L += ["", "Training assays per blind cell type (pooled base rows of that cell type).", ""]
    L += _tab(["cell type", "training assays", "blind assays"],
              [[c or "?", len(tr_assays.get(c, ())), ", ".join(sorted(bc[c]))]
               for c in sorted(bc)])
    per_cell = sorted(len(v) for v in tr_assays.values())
    if per_cell:
        L += ["", f"Over all {len(per_cell)} training cell types, training assays per cell type: "
              f"min {per_cell[0]}, median {per_cell[len(per_cell) // 2]}, max {per_cell[-1]}."]

    L += ["", "## Axis 2: assay", "",
          "Pooled base training rows per assay (the assay mix) against blind targets. Shown: "
          "assays with a blind target or with at least 2 % of the mix.", ""]
    n_pool = Counter(r["assay"] for r in pooled)
    show = sorted(a for a in A["assay_mix"] if b_assays[a] or A["assay_mix"][a] >= 0.02)
    L += _tab(["assay", "class", "pooled train rows", "assay mix", "blind targets"],
              [[a, A["assay_class"].get(a, ""), n_pool[a], f"{A['assay_mix'][a]:.3f}",
                b_assays[a]] for a in show])
    L += ["", f"The mix covers {len(A['assay_mix'])} assays (`allocation.json`, `assay_mix`).",
          "", "## Axis 3: measurement", "",
          "Training base rows (all units) per (assay, setup) for the blind assays: the 3 most "
          "frequent training setups of each assay, then each blind setup. Full table: "
          "`measurements_by_setup.tsv`.", ""]
    key = lambda r: (r["assay"], r["run_type"], str(_rl(r)), r["lab"], r["platform"])  # noqa
    ms, bs = Counter(key(r) for r in base), Counter(key(b) for b in blind)
    rows = []
    for a in sorted(b_assays):
        top = [k for k, _ in sorted(((k, v) for k, v in ms.items() if k[0] == a),
                                    key=lambda kv: (-kv[1], kv[0]))[:3]]
        for k in top + [k for k in sorted(bs) if k[0] == a and k not in top]:
            rows.append(list(k) + [ms.get(k, 0), bs.get(k, 0)])
    L += _tab(["assay", "run type", "read len", "lab", "platform", "train base rows",
               "blind targets"], rows)

    L += ["", "## Marginals per covariate", "",
          "Blind targets against the training base rows of the blind assays (all units). At "
          "most 12 values per covariate.", ""]
    tb = [r for r in base if r["assay"] in b_assays]
    getters = {"run_type": lambda r: r["run_type"], "read_length": lambda r: str(_rl(r)),
               "lab": lambda r: r["lab"], "platform": lambda r: r["platform"],
               "log2 depth band": lambda r: _bandstr(band(r["depth_reads"])),
               "dedup": lambda r: r["dedup"], "mapq_threshold": lambda r: r["mapq_threshold"],
               "pipeline": lambda r: r["pipeline"]}
    for name, get in getters.items():
        cb, ct = Counter(get(b) for b in blind), Counter(get(r) for r in tb)
        vals = sorted(set(cb) | set(ct), key=lambda v: (-cb[v], -ct[v], v))
        L += [f"**{name}**", ""] + _tab(["value", "blind targets", "train base rows"],
                                        [[v, cb[v], ct[v]] for v in vals[:12]])
        if len(vals) > 12:
            L += ["", f"({len(vals) - 12} more training values, none blind.)"]
        L += [""]
    for col in ("antibody", "donor"):
        bv = {b[col] for b in blind if b[col]}
        tv = {r[col] for r in tb if r.get(col)}
        L += [f"**{col}**: {len(bv)} distinct blind values; {len(bv & tv)} of them occur in "
              f"training rows of the blind assays; {sum(1 for b in blind if not b[col])} blind "
              "targets have no value.", ""]

    src = Counter(c["source"] for c in A["cells"])
    ins = sum(c["in_real_support"] for c in A["cells"])
    L += ["## Allocation (D19)", "",
          "`tools/t412/fits/allocation.json` holds one cell per blind target cell (`source` = "
          "`target`). An assay of the mix with no blind target takes the setups of the target "
          "cells of its class (`class`), or of every ChIP target cell for a ChIP class with "
          "none (`chip`, i.e. the control). The weight is uniform over the cells of an assay. "
          "`assay_mix` is the pooled training mix. `randomized` holds the real values of dedup, "
          "MAPQ threshold, antibody, donor, pipeline and pipeline version (`randomized_by_class`"
          " per class).", "",
          f"Cells: {len(A['cells'])} ({', '.join(f'{k} {v}' for k, v in sorted(src.items()))});"
          f" {ins} inside the real support, {len(A['cells']) - ins} extrapolation cells.", "",
          f"Plan per number of synthetic cells (`plan`, seed 0). Assumption: one synthetic cell "
          f"gives {TRACKS_PER_CELL} allocation tracks (7 core assays + N_EXTRA 3, 2 views, "
          "view 0 training-typical). `plan` spreads the tracks by `assay_mix`, so it sizes the "
          "allocation only; the generator picks assays by its own core list. Tracks per assay, "
          "summed over its cells (assays with at least one track):", ""]
    ks = (6, 12, 24, 36)
    per, ext = {k: Counter() for k in ks}, {k: 0 for k in ks}
    for k in ks:
        for c, m in zip(A["cells"], plan(A, k * TRACKS_PER_CELL, 0)):
            per[k][c["assay"]] += m
            ext[k] += m * (not c["in_real_support"])
    top = sorted({a for k in ks for a in per[k] if per[k][a]}, key=lambda a: (-per[36][a], a))
    L += _tab(["assay"] + [f"{k} cells ({k * TRACKS_PER_CELL} tracks)" for k in ks],
              [[a] + [per[k][a] for k in ks] for a in top]
              + [["of these, in extrapolation cells"] + [ext[k] for k in ks]])
    L += ["", f"Blind cells with zero training rows: {zero} of {len(tc)}", ""]
    return "\n".join(L)


def write(res: dict, out: Path) -> None:
    out.mkdir(parents=True, exist_ok=True)
    A = res["alloc"]
    (out / "allocation.json").write_text(json.dumps(A, indent=1, sort_keys=True) + "\n")
    cols = ["assay", "assay_class", "run_type", "read_length", "lab", "platform", "depth_log2",
            "source", "n_blind_targets", "n_blind_cells", "n_train_base", "n_train_knob",
            "n_train_rows", "in_real_support", "support", "weight"]
    _tsv(out / "gap_cells.tsv", A["cells"], cols)
    key = lambda r: (r["assay"], r["assay_class"], r["run_type"], str(_rl(r)), r["lab"],  # noqa
                     r["platform"])
    ms, kn, bs = (Counter(key(r) for r in res["base"]), Counter(key(r) for r in res["knob"]),
                  Counter(key(b) for b in res["blind"]))
    _tsv(out / "measurements_by_setup.tsv",
         [dict(zip(("assay", "assay_class") + SETUP, k), n_train_base=ms[k], n_train_knob=kn[k],
               n_blind_targets=bs[k]) for k in sorted(set(ms) | set(kn) | set(bs))],
         ["assay", "assay_class", *SETUP, "n_train_base", "n_train_knob", "n_blind_targets"])
    (out / "GAP.md").write_text(markdown(res))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build")
    b.add_argument("--real", required=True, help="measurements.tsv of the real table")
    b.add_argument("--blind", required=True, help="covshift_targets.tsv")
    b.add_argument("--blind-cells", default=None, help="t406 tracks.tsv (blind cell ids)")
    b.add_argument("--exclude", required=True)
    b.add_argument("--out", required=True)
    b.add_argument("--table", default="eic_v1_3_2_c3")
    b.add_argument("--git-sha", default="")
    b.add_argument("--job-id", action="append", default=[])
    a = ap.parse_args(argv)
    xids = {x.strip() for x in Path(a.exclude).read_text().split() if x.strip()}
    rows = read_tsv(a.real)
    print("in_eic", dict(Counter(r.get("in_eic") for r in rows)),
          "layer", dict(Counter(r.get("layer") for r in rows)), file=sys.stderr)
    header = {"git_sha": a.git_sha, "slurm_job_ids": a.job_id, "table": a.table,
              "layer": "uniform", "chroms": [], "real": a.real, "blind_design": a.blind}
    res = build(rows, read_tsv(a.blind), xids,
                read_tsv(a.blind_cells) if a.blind_cells else None, header)
    write(res, Path(a.out))
    print(f"wrote {a.out}: {len(res['alloc']['cells'])} cells", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
