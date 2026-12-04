"""Epi4D frozen split: Test A, Test B and a validation set that mirrors both (SPEC.md section 6).

usage:
  PYTHONPATH=tools python -m epi4d split --dir configs/epi4d_v1 \
      --ag2 cruxvault/results/t399/alphagenome_outside_estimate.tsv \
      [--report-dir cruxvault/results/t405/split]
  PYTHONPATH=tools python -m epi4d split --dir configs/epi4d_v1 --refill <ids file> --reason <text>
  PYTHONPATH=tools python -m epi4d split-check --dir configs/epi4d_v1

Arms. `test_a` and `val_groups` hold whole split units (zero-shot to unseen cell types).
`test_b` and `val_tracks` hold whole cell type x assay cells inside training cell types (EIC-style).
Everything else is `train`. `set_aside` exists only through `split_changes.tsv`.

Split units (PI decision row 24, superseding row 21). A split unit is a connected set of
similarity groups that share a read-set component (union-find); donors do not link groups. The unit
id is its smallest group id. Its lineage is LINEAGE[group] when all its groups share one lineage,
else "mixed"; groups.tsv and cell_types.tsv carry no lineage column.

The draw, for one salt (PI decision rows 22 and 24; plan C7 rules 2 to 6):
  1. Set aside before the draw: measurements with no build_spec.tsv row (decision A40). Unit sizes
     count buildable measurements only; N is their total. n_keep estimates what a unit keeps after
     the donor rule (a measurement whose donor has at least as many measurements inside the unit
     as outside, or no known donor).
  2. Test A, then val_groups, each with target FRAC * N. A unit is eligible when its n_keep is at
     most MAX_UNIT_SHARE of the Test A target and at least MIN_KEEP_FRAC of its size; other units
     stay in train (rule `unit_ineligible`). Eligible units are taken in order of
     ids.seed(f"{salt}:{unit_id}"); a unit is skipped when it would take the arm over
     (1 + SIZE_TOL) * target; the fill stops at the target.
  3. Donor rule. A known donor whose measurements sit on more than one side of {train, test_a,
     val_groups} keeps its largest side; its measurements on the other sides are set aside.
  4. A group arm is valid when, on its live measurements, it has at least MIN_UNITS units, no
     unit over MAX_UNIT_SHARE, no lineage over MAX_LINEAGE_SHARE, at least min(MIN_LINEAGES,
     lineages among eligible units) lineages, and a size within SIZE_TOL of its target.
  5. Track draw over the non-control cells of train-side cell types, in order of
     u = ids.seed(f"{salt}:{cell_key}|{assay}") / 2**32: u < TRACK_FRAC -> test_b;
     u < 2 * TRACK_FRAC -> val_tracks. A cell moves only if its cell type keeps at least
     MIN_TRAIN_ASSAYS training assays (controls do not count) and it has a buildable measurement.
  The search tries N_SALTS salts f"{SALT}:{k}" and, among valid salts, keeps the one with the
  fewest donor set-asides, then the smallest imbalance (max standardized mean difference over
  covariates, levels and arms), then the smaller k.

Determinism. The draw is a deterministic function of the unit table and the salt constant. It is
not a function of one group id alone, because the constraints couple the units. A group added
later that joins an existing unit inherits that unit's split; a new unit goes to train unless an
appended split_changes.tsv row says otherwise.

Refill (foreman ruling 13): a test or validation measurement that fails its gate becomes set_aside.
For test_b / val_tracks, the replacement is the training cell of the same stratum
(assay x source x run_type) with the smallest ids.seed(measurement_id + ":refill") over its
stratum members whose move keeps rules 2 and 3; all its training measurements move. test_a and
val_groups get no replacement. Every change is one appended row of split_changes.tsv; split.tsv
never changes.
"""
from __future__ import annotations

import argparse
import csv
import datetime
import math
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

try:
    from . import catalogue as _cat
    from . import ids as _ids
except ImportError:  # run as a script
    import catalogue as _cat  # type: ignore
    import ids as _ids  # type: ignore

SALT = "epi4d_v1_split"
N_SALTS = 20
TEST_A_FRAC = 0.10      # of buildable measurements (PI row 22)
VAL_GROUP_FRAC = 0.10   # of buildable measurements
MIN_UNITS = 10
MIN_KEEP_FRAC = 0.5     # a unit that would lose over half its measurements to the donor rule stays
MAX_UNIT_SHARE = 0.15
MIN_LINEAGES = 4
MAX_LINEAGE_SHARE = 0.50
SIZE_TOL = 0.10
TRACK_FRAC = 0.10       # of train-side cells, each for test_b and val_tracks
MIN_TRAIN_ASSAYS = 2
MIN_LEVEL_TRAIN = 20    # a categorical level enters the imbalance with >= 20 training measurements
REPORT_THRESHOLD = 0.25
FREEZE_DATE = "2026-12-04"

GROUP_ARMS = ("test_a", "val_groups")
TRACK_ARMS = ("test_b", "val_tracks")
HELD_OUT = GROUP_ARMS + TRACK_ARMS
TRAIN_SIDE = ("train",) + TRACK_ARMS
UNKNOWN_DONORS = ("", "unknown", "NA", "na", "None")
CATEGORICAL = ("run_type", "rl_bin", "lab", "source", "assay_class", "platform", "pipeline")
NUMERIC = ("log10_depth",)
FROZEN_FILES = ("split.tsv", "groups.tsv", "cell_types.tsv")
SPLIT_HEADER = ("measurement_id", "split", "group_id", "rule")
CHANGES_HEADER = ("date", "measurement_id", "old_split", "new_split", "reason")
# Coarse lineage of a similarity group, by the cell of origin (a cell line by its tumour or tissue
# of origin; a tissue by its main compartment). Hand-assigned from groups.tsv and cell_types.tsv
# names, which carry no lineage column; SPLIT.md lists every assignment. A group absent from the
# map is "unmapped"; all 106 groups of epi4d_v1 are mapped.
LINEAGE = {
    **{g: "hematopoietic" for g in (
        "CL:0000451", "UBERON:0000178", "UBERON:0002371", "CL:0000988", "UBERON:0000029",
        "EFO:0002067", "EFO:0001221", "EFO:0005724", "EFO:0005907", "EFO:0006710", "EFO:0006711",
        "EFO:0002793", "EFO:0002798", "CL:0000236", "CL:0000084", "CL:0000576", "CL:0000623",
        "CL:0000624", "CL:0000625", "CL:0000763", "CL:0000842", "UBERON:0002106",
        "UBERON:0002370", "UBERON:0001744", "NTR:0000662")},
    **{g: "epithelial" for g in (
        "EFO:0001086", "EFO:0002824", "EFO:0001187", "EFO:0001203", "EFO:0002791", "EFO:0001099",
        "EFO:0002847", "EFO:0002074", "EFO:0002713", "EFO:0009375", "EFO:0001186", "EFO:0002819",
        "EFO:0005726", "EFO:0007070", "EFO:0005718", "UBERON:0001132", "CL:0009004",
        "CL:0000066", "CL:0000312", "UBERON:0000059", "UBERON:0000310", "UBERON:0000945",
        "UBERON:0001043", "UBERON:0001155", "UBERON:0001255", "UBERON:0001264", "UBERON:0002046",
        "UBERON:0002048", "UBERON:0002097", "UBERON:0002107", "UBERON:0002108", "UBERON:0002113",
        "UBERON:0002367", "UBERON:0002369", "UBERON:0000996")},
    **{g: "neural" for g in (
        "EFO:0003072", "EFO:0002860", "EFO:0005715", "EFO:0005725", "EFO:0005236", "EFO:0002782",
        "CL:0002319", "UBERON:0000955", "UBERON:0002240", "UBERON:0001021", "UBERON:0000483",
        "CL:0000148")},
    **{g: "mesenchymal" for g in (
        "EFO:0002106", "EFO:0005722", "EFO:0002330", "EFO:0002234", "CL:0000057", "CL:0000056",
        "CL:0000192", "CL:0002320", "CL:0002372", "CL:0002494", "CL:0000115", "UBERON:0000383",
        "UBERON:0000948", "UBERON:0001013", "UBERON:0002101", "UBERON:0003509", "UBERON:0000995",
        "UBERON:0000992")},
    **{g: "stem and progenitor" for g in (
        "CL:0000034", "CL:0000048", "CL:0000221", "CL:0000222", "CL:0000223", "CL:0000723",
        "CL:0011026", "UBERON:0000922")},
    **{g: "trophoblast" for g in (
        "CL:0000523", "CL:0008036", "CL:0000525", "CL:0000351", "UBERON:0001987",
        "UBERON:0016887")},
    "EFO:0007598": "other",  # HAP-1, near-haploid line derived from KBM-7
    "UBERON:0000473": "other",  # testis (germ line)
}
# EpiATLAS projects whose data the ENCODE portal hosts (t399 AVAILABILITY.md section 8).
AG2_INSIDE_PROJECTS = ("ENCODE", "Roadmap", "NIH_Roadmap_Epigenomics")


def u01(key: str) -> float:
    return _ids.seed(key) / 2.0 ** 32


def salt_of(k: int) -> str:
    return f"{SALT}:{k}"


def side(split: str) -> str:
    return "train" if split in TRAIN_SIDE else split


def known_donor(d: str) -> bool:
    return d.strip() not in UNKNOWN_DONORS


# ------------------------------------------------------------------------------------- rows

def rows_of(cat) -> list[dict]:
    """One dict per measurement with the fields the split needs."""
    out = []
    for mid in cat.ids():
        m = cat.measurements[mid]
        b = cat.build_spec.get(mid)
        ct = cat.cell_types.get(m["cell_key"], {})
        depth = b["depth_reads"] if b else ""
        try:
            ld = math.log10(float(depth)) if float(depth) > 0 else None
        except ValueError:
            ld = None
        out.append({
            "measurement_id": mid, "cell_key": m["cell_key"], "assay": m["assay"],
            "group_id": ct.get("group_id", ""), "donor": m["donor"], "component": m["component"],
            "source": m["source"], "project": m["project"], "run_type": m["run_type"],
            "rl_bin": m["rl_bin"], "lab": m["lab"], "assay_class": m["assay_class"],
            "platform": b["platform"] if b else "",
            "pipeline": f"{b['pipeline']} {b['pipeline_version']}" if b else "",
            "log10_depth": ld, "buildable": b is not None,
        })
    return out


# ------------------------------------------------------------------------------------- draw

def unit_table(rows: list[dict]) -> dict:
    """unit_id -> {"groups", "cell_types", "n" (buildable measurements), "lineage"}. Groups are
    linked by a shared read-set component (union-find); donors do not link groups (PI row 24)."""
    parent: dict = {}

    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    links = defaultdict(set)
    for r in rows:
        find(r["group_id"])
        links[r["component"]].add(r["group_id"])
    for gs in links.values():
        gs = sorted(gs)
        for g in gs[1:]:
            ra, rb = find(gs[0]), find(g)
            if ra != rb:
                parent[max(ra, rb)] = min(ra, rb)
    members = defaultdict(set)
    for g in parent:
        members[find(g)].add(g)
    out = {}
    for gs in members.values():
        lin = {LINEAGE.get(g, "unmapped") for g in gs}
        out[min(gs)] = {"groups": gs, "cell_types": set(), "n": 0,
                        "lineage": lin.pop() if len(lin) == 1 else "mixed"}
    uid = {g: min(gs) for gs in members.values() for g in gs}
    d_in = Counter()
    d_all = Counter()
    for r in rows:
        u = out[uid[r["group_id"]]]
        u["cell_types"].add(r["cell_key"])
        if r["buildable"]:
            u["n"] += 1
            if known_donor(r["donor"]):
                d_in[(uid[r["group_id"]], r["donor"])] += 1
                d_all[r["donor"]] += 1
    # n_keep estimates what a held-out unit keeps after the donor rule: a measurement whose donor
    # has at least as many measurements inside the unit as outside it, or no known donor
    for u in out.values():
        u["n_keep"] = u["n"]
    for (k, d), n in d_in.items():
        if n < d_all[d] - n:
            out[k]["n_keep"] -= n
    return out


def unit_of(units: dict) -> dict:
    """group_id -> unit_id."""
    return {g: k for k, u in units.items() for g in u["groups"]}


def keep(u: dict) -> int:
    return u.get("n_keep", u["n"])


def eligible(u: dict, target: float) -> bool:
    """A unit may enter a group arm when it keeps at least MIN_KEEP_FRAC of its measurements after
    the donor rule and what it keeps is at most MAX_UNIT_SHARE of the arm's target."""
    return 0 < keep(u) <= MAX_UNIT_SHARE * target and keep(u) >= MIN_KEEP_FRAC * u["n"]


def fill(units: dict, pool: list, target: float, salt: str) -> tuple[list, dict]:
    """Fill one group arm from pool (unit ids) in hash order, counting each unit by n_keep;
    returns (chosen, checks on the n_keep sizes)."""
    elig = sorted((k for k in pool if eligible(units[k], target)),
                  key=lambda k: (_ids.seed(f"{salt}:{k}"), k))
    chosen, n = [], 0
    for k in elig:
        if n >= target:
            break
        if n + keep(units[k]) > (1 + SIZE_TOL) * target:
            continue
        chosen.append(k)
        n += keep(units[k])
    st = _stats(Counter({k: keep(units[k]) for k in chosen}), units)
    st["need_lineages"] = min(MIN_LINEAGES, len({units[k]["lineage"] for k in elig}))
    st["valid"] = _valid(st, target)
    return chosen, st


def group_draw(units: dict, salt: str) -> tuple[dict, dict]:
    """unit_id -> arm for the held-out units, and the per-arm checks."""
    n_total = sum(u["n"] for u in units.values())
    arm, checks = {}, {}
    pool = sorted(units)
    for a, frac in (("test_a", TEST_A_FRAC), ("val_groups", VAL_GROUP_FRAC)):
        chosen, checks[a] = fill(units, pool, frac * n_total, salt)
        for k in chosen:
            arm[k] = a
        pool = [k for k in pool if k not in arm]
    return arm, checks


def draw(rows: list[dict], salt: str, units: dict | None = None) -> tuple[dict, dict, dict]:
    """Returns (split, rule, aside): split and rule per measurement as written to split.tsv, and
    aside = {measurement_id: reason} for the rows that split_changes.tsv sets aside."""
    units = unit_table(rows) if units is None else units
    uid = unit_of(units)
    arm, _ = group_draw(units, salt)
    target_a = TEST_A_FRAC * sum(u["n"] for u in units.values())
    split, rule, aside = {}, {}, {}
    for r in rows:
        k = uid[r["group_id"]]
        a = arm.get(k, "train")
        split[r["measurement_id"]] = a
        rule[r["measurement_id"]] = ("unit_draw" if a != "train" else
                                     "unit_ineligible" if not eligible(units[k], target_a)
                                     else "train")
        if not r["buildable"]:
            aside[r["measurement_id"]] = "A40: no build_spec row (set aside before the build)"
    donor_rule(rows, split, aside)
    track_draw(rows, salt, split, rule, aside)
    return split, rule, aside


def donor_rule(rows, split, aside) -> None:
    """A known donor whose live measurements sit on more than one side of {train side, test_a,
    val_groups} keeps its largest side; its measurements on the other sides are set aside (ties
    keep test_a, then val_groups, then train). Runs before the track draw, so the train side is
    train only here; test_b and val_tracks later share donors with train by design."""
    by_donor = defaultdict(list)
    for r in rows:
        if known_donor(r["donor"]) and r["measurement_id"] not in aside:
            by_donor[r["donor"]].append(r["measurement_id"])
    order = {"test_a": 0, "val_groups": 1, "train": 2}
    for d, mids in sorted(by_donor.items()):
        n = Counter(side(split[m]) for m in mids)
        if len(n) < 2:
            continue
        keep = min(n, key=lambda s_: (-n[s_], order[s_]))
        for m in mids:
            if side(split[m]) != keep:
                aside[m] = (f"donor rule: donor {d} spans "
                            + ", ".join(f"{s_} {n[s_]}" for s_ in sorted(n, key=order.get))
                            + f"; keeps {keep}")


def live_checks(rows, units, split, aside) -> dict:
    """Diversity checks of each group arm on its live (not set-aside) measurements."""
    uid = unit_of(units)
    n_total = sum(u["n"] for u in units.values())
    avail = len({u["lineage"] for u in units.values() if eligible(u, TEST_A_FRAC * n_total)})
    out = {}
    for a, frac in (("test_a", TEST_A_FRAC), ("val_groups", VAL_GROUP_FRAC)):
        n = Counter(uid[r["group_id"]] for r in rows
                    if split[r["measurement_id"]] == a and r["measurement_id"] not in aside)
        st = _stats(n, units)
        target = frac * n_total
        st["need_lineages"] = min(MIN_LINEAGES, avail)
        st["target"] = target
        st["valid"] = _valid(st, target)
        out[a] = st
    return out


def _stats(n: Counter, units: dict) -> dict:
    tot = sum(n.values())
    lin = Counter()
    for k, v in n.items():
        lin[units[k]["lineage"]] += v
    return {"n_units": len(n), "n": tot, "max_share": max(n.values()) / tot if tot else 0.0,
            "lineages": len(lin), "max_lineage_share": max(lin.values()) / tot if tot else 0.0}


def _valid(st: dict, target: float) -> bool:
    return (st["n_units"] >= MIN_UNITS and st["max_share"] <= MAX_UNIT_SHARE
            and st["lineages"] >= st["need_lineages"]
            and st["max_lineage_share"] <= MAX_LINEAGE_SHARE
            and abs(st["n"] - target) <= SIZE_TOL * target)


def train_assays(rows, split, aside) -> dict:
    """cell_key -> set of non-control assays with a training, not set-aside measurement."""
    out = defaultdict(set)
    for r in rows:
        m = r["measurement_id"]
        if split[m] == "train" and m not in aside and r["assay"] != "control":
            out[r["cell_key"]].add(r["assay"])
    return out


def cells_of(rows) -> dict:
    cells = defaultdict(list)
    for r in rows:
        cells[(r["cell_key"], r["assay"])].append(r)
    return cells


def track_draw(rows, salt, split, rule, aside) -> None:
    cells = cells_of(rows)
    kept = train_assays(rows, split, aside)
    cand = []
    for (ck, assay), rs in cells.items():
        if assay == "control" or any(split[r["measurement_id"]] != "train" for r in rs):
            continue
        u = u01(f"{salt}:{ck}|{assay}")
        if u < 2 * TRACK_FRAC:
            cand.append((u, ck, assay))
    for u, ck, assay in sorted(cand):
        rs = cells[(ck, assay)]
        live = [r for r in rs if r["measurement_id"] not in aside]
        if not live:
            continue
        if len(kept[ck] - {assay}) < MIN_TRAIN_ASSAYS:
            for r in rs:
                rule[r["measurement_id"]] = "track_kept_min2"
            continue
        arm = "test_b" if u < TRACK_FRAC else "val_tracks"
        kept[ck].discard(assay)
        for r in rs:
            split[r["measurement_id"]] = arm
            rule[r["measurement_id"]] = "track_draw"


# ------------------------------------------------------------------------------------- balance

def smd_numeric(a: list[float], t: list[float]) -> float | None:
    if len(a) < 2 or len(t) < 2:
        return None
    ma, mt = sum(a) / len(a), sum(t) / len(t)
    va = sum((x - ma) ** 2 for x in a) / (len(a) - 1)
    vt = sum((x - mt) ** 2 for x in t) / (len(t) - 1)
    sd = math.sqrt((va + vt) / 2)
    return abs(ma - mt) / sd if sd > 0 else 0.0


def smd_prop(pa: float, pt: float) -> float:
    den = math.sqrt((pa * (1 - pa) + pt * (1 - pt)) / 2)
    return abs(pa - pt) / den if den > 0 else 0.0


def balance(rows, split, aside) -> list[dict]:
    """One row per covariate x level x arm: covariate, level, arm, n_arm, n_train, value_arm,
    value_train, smd. Set-aside measurements are left out. A track arm holds no controls by
    design, so it is compared with the non-control training measurements."""
    live = [r for r in rows if r["measurement_id"] not in aside]
    by = defaultdict(list)
    for r in live:
        by[split[r["measurement_id"]]].append(r)
    ref = {arm: by["train"] if arm in GROUP_ARMS
           else [r for r in by["train"] if r["assay"] != "control"] for arm in HELD_OUT}
    out = []
    for cov in NUMERIC:
        for arm in HELD_OUT:
            t = [r[cov] for r in ref[arm] if r[cov] is not None]
            a = [r[cov] for r in by[arm] if r[cov] is not None]
            s = smd_numeric(a, t)
            out.append({"covariate": cov, "level": "mean", "arm": arm, "n_arm": len(a),
                        "n_train": len(t),
                        "value_arm": sum(a) / len(a) if a else None,
                        "value_train": sum(t) / len(t) if t else None, "smd": s})
    for cov in CATEGORICAL:
        for arm in HELD_OUT:
            tr = ref[arm]
            ct = Counter(r[cov] for r in tr)
            for level in sorted(lv for lv, n in ct.items() if n >= MIN_LEVEL_TRAIN):
                pt = ct[level] / len(tr)
                a = by[arm]
                if not a:
                    s, pa = None, None
                else:
                    pa = sum(1 for r in a if r[cov] == level) / len(a)
                    s = smd_prop(pa, pt)
                out.append({"covariate": cov, "level": level, "arm": arm, "n_arm": len(a),
                            "n_train": len(tr), "value_arm": pa, "value_train": pt, "smd": s})
    order = {c: i for i, c in enumerate(NUMERIC + CATEGORICAL)}
    out.sort(key=lambda b: (order[b["covariate"]], b["level"], HELD_OUT.index(b["arm"])))
    return out


def imbalance(bal: list[dict]) -> float:
    v = [b["smd"] for b in bal if b["smd"] is not None]
    return max(v) if v else math.inf


def n_donor_asides(aside: dict) -> int:
    return sum(1 for v in aside.values() if v.startswith("donor"))


def search(rows, n_salts: int = N_SALTS):
    """Try n_salts salts; return (k, split, rule, aside, bal, scores). A salt is valid when both
    group arms pass their diversity checks on their live measurements (after the donor rule).
    Among valid salts the search minimizes donor set-asides first, then imbalance (PI row 24).
    scores: [(k, valid, n_donor_asides, imbalance)]."""
    units = unit_table(rows)
    best, scores = None, []
    for k in range(n_salts):
        split, rule, aside = draw(rows, salt_of(k), units)
        valid = all(c["valid"] for c in live_checks(rows, units, split, aside).values())
        bal = balance(rows, split, aside)
        key = (n_donor_asides(aside), imbalance(bal))
        scores.append((k, valid, *key))
        if valid and (best is None or key < best[0]):
            best = (key, k, split, rule, aside, bal)
    if best is None:
        raise RuntimeError(f"no salt in 0..{n_salts - 1} gives valid group arms")
    _, k, split, rule, aside, bal = best
    return k, split, rule, aside, bal, scores


# ------------------------------------------------------------------------------------- checks

def effective(cat) -> dict:
    return {m: r["split"] for m, r in cat.split.items()}


def leaks(cat, eff: dict | None = None) -> dict:
    """Counts of rule violations on the effective split (split.tsv + split_changes.tsv)."""
    eff = effective(cat) if eff is None else eff
    rows = rows_of(cat)
    live = [r for r in rows if eff.get(r["measurement_id"]) not in (None, "set_aside")]
    # rule 1: a group sits in one side, and in one arm when held out
    gsides = defaultdict(set)
    for r in live:
        gsides[r["group_id"]].add(side(eff[r["measurement_id"]]))
    group_leak = sum(1 for s in gsides.values() if len(s) > 1)
    # rule 3: split units (groups linked by a donor or a component) sit in one side
    uid = unit_of(unit_table(rows))
    usides = defaultdict(set)
    for r in live:
        usides[uid[r["group_id"]]].add(side(eff[r["measurement_id"]]))
    unit_leak = sum(1 for s in usides.values() if len(s) > 1)
    # rule 3: donors and components
    dsides, csides = defaultdict(set), defaultdict(set)
    for r in live:
        s = side(eff[r["measurement_id"]])
        if known_donor(r["donor"]):
            dsides[r["donor"]].add(s)
        csides[r["component"]].add("train" if eff[r["measurement_id"]] == "train" else "held")
    donor_leak = sum(1 for s in dsides.values() if len(s) > 1)
    component_leak = sum(1 for s in csides.values() if len(s) > 1)
    # rule 2: held-out cells are whole, inside train-side groups, and their cell type keeps
    # MIN_TRAIN_ASSAYS training assays
    track_fail = 0
    cells = defaultdict(set)
    for r in live:
        cells[(r["cell_key"], r["assay"])].add(eff[r["measurement_id"]])
    tassays = defaultdict(set)
    for (ck, assay), s in cells.items():
        if s == {"train"} and assay != "control":
            tassays[ck].add(assay)
    for (ck, assay), s in cells.items():
        if s & set(TRACK_ARMS):
            if len(s) > 1 or assay == "control" or len(tassays[ck]) < MIN_TRAIN_ASSAYS:
                track_fail += 1
    return {"group_leak": group_leak, "unit_leak": unit_leak, "donor_leak": donor_leak,
            "component_leak": component_leak, "track_rule_fail": track_fail}


def find_salt(cat) -> int | None:
    """The salt index whose unit draw reproduces the held-out units of split.tsv."""
    rows = [r for r in rows_of(cat) if r["measurement_id"] in cat.split_frozen]
    units = unit_table(rows)
    uid = unit_of(units)
    want = {}
    for r in rows:
        a = cat.split_frozen[r["measurement_id"]]["split"]
        if a in GROUP_ARMS:
            want[uid[r["group_id"]]] = a
    for k in range(N_SALTS):
        if group_draw(units, salt_of(k))[0] == want:
            return k
    return None


def diversity(cat, eff: dict | None = None) -> dict:
    """Per group arm on the effective split: n_units, n, max_share, lineages, max_lineage_share."""
    eff = effective(cat) if eff is None else eff
    rows = rows_of(cat)
    units = unit_table(rows)
    uid = unit_of(units)
    out = {}
    for a in GROUP_ARMS:
        n = Counter(uid[r["group_id"]] for r in rows if eff.get(r["measurement_id"]) == a)
        tot = sum(n.values())
        lin = Counter()
        for k, v in n.items():
            lin[units[k]["lineage"]] += v
        out[a] = {"n_units": len(n), "n": tot,
                  "max_share": max(n.values()) / tot if tot else 0.0,
                  "lineages": len(lin),
                  "max_lineage_share": max(lin.values()) / tot if tot else 0.0}
    return out


def frozen_lines(d: Path) -> list[str]:
    return [f"{_ids.sha256_file(d / f)}  {f}" for f in FROZEN_FILES]


# ------------------------------------------------------------------------------------- io

def write_tsv(path: Path, header, rows) -> None:
    with open(path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        for r in rows:
            w.writerow([r[c] for c in header])


def fmt(v, nd=4):
    if v is None:
        return "NA"
    if isinstance(v, float):
        return "inf" if math.isinf(v) else f"{v:.{nd}f}"
    return str(v)


def write_split(d: Path, rows, split, rule, aside) -> None:
    write_tsv(d / "split.tsv", SPLIT_HEADER,
              [{"measurement_id": r["measurement_id"], "split": split[r["measurement_id"]],
                "group_id": r["group_id"], "rule": rule[r["measurement_id"]]}
               for r in sorted(rows, key=lambda r: r["measurement_id"])])
    write_tsv(d / "split_changes.tsv", CHANGES_HEADER,
              [{"date": FREEZE_DATE, "measurement_id": m, "old_split": split[m],
                "new_split": "set_aside", "reason": aside[m]} for m in sorted(aside)])
    (d / "SPLIT_FROZEN.sha256").write_text("\n".join(frozen_lines(d)) + "\n")


BAL_HEADER = ("covariate", "level", "arm", "n_arm", "n_train", "value_arm", "value_train", "smd")


def write_balance(path: Path, bal) -> None:
    with open(path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(BAL_HEADER)
        for b in bal:
            w.writerow([fmt(b[c]) if isinstance(b[c], float) or b[c] is None else b[c]
                        for c in BAL_HEADER])


# ------------------------------------------------------------------------------------- refill

def refill(cat, d: Path, failed: list[str], reason: str, date: str) -> list[dict]:
    """Append the refill changes to split_changes.tsv; return the appended rows."""
    eff = effective(cat)
    rows = rows_of(cat)
    by_id = {r["measurement_id"]: r for r in rows}
    new = []

    def move(m, new_split, why):
        new.append({"date": date, "measurement_id": m, "old_split": eff[m],
                    "new_split": new_split, "reason": why})
        eff[m] = new_split

    for m in failed:
        if m not in eff:
            raise ValueError(f"{m} is not in split.tsv")
        arm = eff[m]
        if arm not in HELD_OUT:
            raise ValueError(f"{m} is in {arm!r}; refill takes a test or validation measurement")
        move(m, "set_aside", f"refill: gate failed ({reason})")
        if arm in GROUP_ARMS:
            continue
        f = by_id[m]
        stratum = (f["assay"], f["source"], f["run_type"])
        cells = defaultdict(list)
        for r in rows:
            cells[(r["cell_key"], r["assay"])].append(r)
        cand = []
        for (ck, assay), rs in cells.items():
            if assay != f["assay"]:
                continue
            live = [r for r in rs if eff[r["measurement_id"]] != "set_aside"]
            if not live or any(eff[r["measurement_id"]] != "train" for r in live):
                continue
            hits = [r for r in live if (r["assay"], r["source"], r["run_type"]) == stratum]
            if not hits:
                continue
            key = min(_ids.seed(r["measurement_id"] + ":refill") for r in hits)
            cand.append((key, ck, assay, live))
        for key, ck, assay, live in sorted(cand):
            trial = dict(eff)
            for r in live:
                trial[r["measurement_id"]] = arm
            if all(v == 0 for v in leaks(cat, trial).values()):
                for r in live:
                    move(r["measurement_id"], arm,
                         f"refill: replaces {m} (stratum {'/'.join(stratum)})")
                break
        else:
            print(f"note: no replacement cell for {m} in stratum {'/'.join(stratum)}")
    with open(d / "split_changes.tsv", "a", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        for r in new:
            w.writerow([r[c] for c in CHANGES_HEADER])
    return new


# ------------------------------------------------------------------------------------- report

def ag2_outside(r) -> bool:
    """Outside AlphaGenome 2's training set (estimate, t399 AVAILABILITY.md section 8): not an
    ENCODE record and not from a project the ENCODE portal hosts."""
    return r["source"] != "ENCODE" and r["project"] not in AG2_INSIDE_PROJECTS


def read_ag2(path) -> dict | None:
    if not path or not Path(path).exists():
        return None
    with open(path, newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["assay_group"] == "all":
                return r
    return None


def git_head(d: Path) -> str:
    try:
        return subprocess.run(["git", "-C", str(d), "rev-parse", "--short", "HEAD"],
                              capture_output=True, text=True, check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def _unit_table(cat, units, live, split, uid, arm) -> str:
    n = Counter(uid[r["group_id"]] for r in live if split[r["measurement_id"]] == arm)
    cts = defaultdict(set)
    for r in live:
        if split[r["measurement_id"]] == arm:
            cts[uid[r["group_id"]]].add(r["cell_key"])
    tot = sum(n.values())
    lin = Counter()
    T = ["| unit | lineage | cell types | measurements | share |", "|---|---|---|---|---|"]
    for k_ in sorted(n, key=lambda x: (-n[x], x)):
        names = ", ".join(sorted(cat.cell_types.get(c, {}).get("name", c) for c in cts[k_]))
        gname = ", ".join(sorted(cat.groups[g]["group_name"] for g in units[k_]["groups"]))
        lin[units[k_]["lineage"]] += n[k_]
        T.append(f"| {k_} ({gname}) | {units[k_]['lineage']} | {names} | {n[k_]} | "
                 f"{n[k_] / tot:.1%} |")
    T.append(f"| total | {len(lin)} lineages | {sum(len(v) for v in cts.values())} | {tot} | |")
    T.append("")
    T.append("By lineage: " + ", ".join(f"{lv} {v} ({v / tot:.0%})"
                                         for lv, v in sorted(lin.items(), key=lambda x: -x[1]))
             + ".\n")
    return "\n".join(T)


def biosample_class(ct: dict) -> str:
    """cancer line (ontology_source cancer_line), tissue (UBERON ontology id), else primary cell or
    non-cancer line; cell_types.tsv cannot tell those two apart."""
    if ct.get("ontology_source", "").startswith("cancer_line"):
        return "cancer line"
    if ct.get("ontology_id", "").startswith("UBERON"):
        return "tissue"
    return "primary cell or non-cancer line"


def report(cat, rows, k, split, rule, aside, bal, scores, ag2) -> str:
    live = [r for r in rows if r["measurement_id"] not in aside]
    arms = ("train",) + HELD_OUT
    units = unit_table(rows)
    uid = unit_of(units)
    n_total = sum(u["n"] for u in units.values())
    target_a = TEST_A_FRAC * n_total
    n_m = Counter(split[r["measurement_id"]] for r in live)
    n_u, n_c, n_cell, n_g = (defaultdict(set) for _ in range(4))
    for r in live:
        a = split[r["measurement_id"]]
        n_u[a].add(uid[r["group_id"]])
        n_g[a].add(r["group_id"])
        n_c[a].add(r["cell_key"])
        if r["assay"] != "control":
            n_cell[a].add((r["cell_key"], r["assay"]))
    n_ctl = Counter(split[r["measurement_id"]] for r in live if r["assay"] == "control")
    n_ag = Counter(split[r["measurement_id"]] for r in live if ag2_outside(r))
    kept_min2 = len({(r["cell_key"], r["assay"]) for r in rows
                     if rule[r["measurement_id"]] == "track_kept_min2"})
    donor_aside = {m: v for m, v in aside.items() if v.startswith("donor")}
    by_rows = {r["measurement_id"]: r for r in rows}
    valid = [(kk, d, im) for kk, ok, d, im in scores if ok]
    chosen = next((d, im) for kk, ok, d, im in scores if kk == k)
    over_cap = [u for u in units.values() if keep(u) > MAX_UNIT_SHARE * target_a]
    lossy = [u for u in units.values() if keep(u) <= MAX_UNIT_SHARE * target_a
             and keep(u) < MIN_KEEP_FRAC * u["n"]]
    L = []
    L.append("# Epi4D frozen split (epi4d_v1)\n")
    L.append(f"Drawn on {FREEZE_DATE} by `python -m epi4d split` (`tools/epi4d/split.py`) from "
             "catalogue metadata only. No signal was read. Every number below is computed from "
             "`configs/epi4d_v1/split.tsv`, `split_changes.tsv`, `groups.tsv`, `cell_types.tsv`, "
             "`measurements.tsv` and `balance.tsv`. The split follows PI decision rows 22 (a "
             "diverse Test A) and 24 (track-level donor set-aside; read-set components keep "
             "groups together).\n")
    L.append("## Split sizes\n")
    L.append("| arm | measurements | cell types | split units | similarity groups | "
             "non-control cells | controls |")
    L.append("|---|---|---|---|---|---|---|")
    for a in arms:
        L.append(f"| {a} | {n_m[a]} | {len(n_c[a])} | {len(n_u[a])} | {len(n_g[a])} | "
                 f"{len(n_cell[a])} | {n_ctl[a]} |")
    L.append(f"| set_aside | {len(aside)} | | | | | |\n")
    L.append(f"Total: {len(rows)} measurements = {len(live)} in an arm + {len(aside)} set aside "
             f"({len(aside) - len(donor_aside)} by decision A40, no build_spec row; "
             f"{len(donor_aside)} by the donor rule). Test A holds {n_m['test_a'] / n_total:.1%} "
             f"and `val_groups` {n_m['val_groups'] / n_total:.1%} of the {n_total} buildable "
             "measurements. A cell type of a training unit can sit in train, test_b and "
             "val_tracks at once, because those arms hold tracks.\n")
    L.append("## Donor set-asides\n")
    L.append("A donor with live measurements on more than one side of {train, test_a, "
             "val_groups} keeps its largest side; its measurements on the other sides are set "
             "aside. The rule runs before the track draw, so test_b and val_tracks share donors "
             "with train by design. `donor_leak` is then 0.\n")
    L.append(f"- The chosen salt sets aside {chosen[0]} measurements (imbalance {chosen[1]:.3f}). "
             f"Over the {len(valid)} valid salts of {len(scores)}, donor set-asides range "
             f"{min(v[1] for v in valid)} to {max(v[1] for v in valid)} and imbalance "
             f"{min(v[2] for v in valid):.3f} to {max(v[2] for v in valid):.3f}. The search "
             "minimizes set-asides first, then imbalance.")
    L.append("- By the arm the measurement was drawn into: "
             + ", ".join(f"{a} {n}" for a, n in sorted(Counter(split[m] for m in donor_aside)
                                                       .items())) + ".\n")
    per = defaultdict(lambda: [Counter(), ""])
    for m, v in donor_aside.items():
        d = by_rows[m]["donor"]
        per[d][0][split[m]] += 1
        per[d][1] = v.split("; keeps ")[1]
    L.append("| donor | kept side | set aside, by drawn arm | set aside |")
    L.append("|---|---|---|---|")
    for d in sorted(per, key=lambda x: (-sum(per[x][0].values()), x)):
        c, kept = per[d]
        L.append(f"| {d} | {kept} | " + ", ".join(f"{a} {n}" for a, n in sorted(c.items()))
                 + f" | {sum(c.values())} |")
    L.append("")
    L.append("## Test A\n")
    cls = Counter()
    for r in live:
        if split[r["measurement_id"]] == "test_a":
            cls[biosample_class(cat.cell_types.get(r["cell_key"], {}))] += 1
    tot_a = sum(cls.values())
    L.append("By biosample class: " + ", ".join(f"{c} {n} ({n / tot_a:.0%})"
                                                for c, n in cls.most_common()) + ". The class "
             "comes from `cell_types.tsv`: a cancer line has ontology_source cancer_line, a "
             "tissue has an UBERON ontology id, and the rest are primary cells or non-cancer "
             "lines, which the table cannot tell apart.\n")
    L.append(_unit_table(cat, units, live, split, uid, "test_a"))
    L.append("## val_groups\n")
    L.append(_unit_table(cat, units, live, split, uid, "val_groups"))
    L.append("## Split units and the draw\n")
    L.append(f"- A split unit is a connected set of similarity groups that share a read-set "
             f"component. {len(cat.groups)} groups form {len(units)} units. Donors do not join "
             "groups (PI row 24); the donor rule above handles them.")
    L.append(f"- Test A and `val_groups` each target {TEST_A_FRAC:.0%} of the {n_total} buildable "
             f"measurements ({target_a:.0f}). A unit is counted by what it is expected to keep "
             "after the donor rule: a measurement counts when its donor has at least as many "
             "measurements inside the unit as outside it, or no known donor.")
    L.append(f"- A unit may enter a group arm when it keeps at most {MAX_UNIT_SHARE:.0%} of the "
             f"target ({MAX_UNIT_SHARE * target_a:.0f} measurements) and at least "
             f"{MIN_KEEP_FRAC:.0%} of its own measurements. {len(over_cap)} units "
             f"({sum(u['n'] for u in over_cap)} measurements) are over the size cap and "
             f"{len(lossy)} units ({sum(u['n'] for u in lossy)} measurements) would lose over "
             "half to the donor rule; these stay in train (rule `unit_ineligible`).")
    L.append(f"- A group arm is valid when, on its live measurements, it has at least {MIN_UNITS} "
             f"units, no unit over {MAX_UNIT_SHARE:.0%}, at least {MIN_LINEAGES} lineages, no "
             f"lineage over {MAX_LINEAGE_SHARE:.0%}, and a size within {SIZE_TOL:.0%} of its "
             "target.")
    L.append(f"- For each of {len(scores)} salts, Test A and then `val_groups` take eligible units "
             "in the order of a hash of salt and unit id until each target is met; then the "
             f"donor rule and the track draw run. The search kept salt {k} (`{salt_of(k)}`). "
             "Per salt (valid, donor set-asides, imbalance): "
             + "; ".join(f"{kk} {'valid' if ok else 'invalid'} {d} {im:.3f}"
                         for kk, ok, d, im in scores) + ".")
    L.append(f"- Test B and `val_tracks`: {TRACK_FRAC:.0%} each of the non-control cells of "
             f"train-side cell types, by a hash of the cell. A cell type keeps at least "
             f"{MIN_TRAIN_ASSAYS} training assays; {kept_min2} drawn cells stayed in train for "
             "that.")
    L.append("- Determinism: the draw is a deterministic function of the unit table and the salt "
             "constant in code. It is not a function of one group id, because the constraints "
             "couple the units. A group added later that joins an existing unit inherits that "
             "unit's split; a new unit goes to train unless an appended `split_changes.tsv` row "
             "says otherwise.\n")
    big = sorted((b for b in bal if b["smd"] is not None and b["smd"] > REPORT_THRESHOLD),
                 key=lambda b: -b["smd"])
    L.append(f"## Balance values above {REPORT_THRESHOLD}\n")
    L.append("Each value compares a held-out arm with train: |difference| over the pooled "
             "standard deviation for log10 depth, and |p_arm - p_train| / "
             "sqrt((p_arm (1 - p_arm) + p_train (1 - p_train)) / 2) for each level of a "
             f"categorical covariate with {MIN_LEVEL_TRAIN} or more training measurements. "
             f"`balance.tsv` has all {len(bal)} rows; {len(big)} are above "
             f"{REPORT_THRESHOLD}.\n")
    L.append("| covariate | level | arm | p or mean in arm | in train | value |")
    L.append("|---|---|---|---|---|---|")
    for b in big:
        L.append(f"| {b['covariate']} | {b['level']} | {b['arm']} | {fmt(b['value_arm'], 3)} | "
                 f"{fmt(b['value_train'], 3)} | {b['smd']:.3f} |")
    L.append("")
    L.append("## Outside AlphaGenome 2\n")
    L.append("| arm | measurements outside AlphaGenome 2 (estimate) |")
    L.append("|---|---|")
    for a in arms:
        L.append(f"| {a} | {n_ag[a]} |")
    L.append("")
    L.append("A measurement counts as outside when it is an EpiATLAS record whose project is not "
             "ENCODE or NIH Roadmap. This is the rule of the t399 estimate (`AVAILABILITY.md` "
             "section 8). It is an upper bound, because AlphaGenome 2's training list was not "
             "read.")
    if ag2:
        L[-1] += (f" Over the whole survey, the t399 estimate counted "
                  f"{int(float(ag2['outside_estimate'])):,} of "
                  f"{int(float(ag2['dedup_total'])):,} deduplicated read sets as outside.")
    L.append("")
    L.append("## Checks\n")
    L.append("`python -m epi4d split-check --dir configs/epi4d_v1` recomputes the group, unit, "
             "donor, component and track rules and the Test A and `val_groups` diversity checks "
             "on the split after `split_changes.tsv`. "
             "`(cd configs/epi4d_v1 && shasum -a 256 -c SPLIT_FROZEN.sha256)` checks the frozen "
             "files.\n")
    L.append("## Lineage map\n")
    L.append("Hand-assigned in `split.py` (`LINEAGE`), because `groups.tsv` and `cell_types.tsv` "
             "carry no lineage column. A cell line takes the lineage of its tumour or tissue of "
             "origin; a tissue takes the lineage of its main compartment. Please check these.\n")
    L.append("| group | name | lineage | cell types | measurements |")
    L.append("|---|---|---|---|---|")
    gm = Counter(r["group_id"] for r in rows if r["buildable"])
    for g in sorted(cat.groups, key=lambda x: (LINEAGE.get(x, "unmapped"), x)):
        gr = cat.groups[g]
        L.append(f"| {g} | {gr['group_name']} | {LINEAGE.get(g, 'unmapped')} | "
                 f"{gr['n_cell_types']} | {gm[g]} |")
    L.append("")
    L.append("## Cell types per arm\n")
    L.append("Live measurements per cell type in each arm (set-asides left out).\n")
    cm = Counter((split[r["measurement_id"]], r["cell_key"]) for r in live)
    for a in arms:
        L.append(f"### {a}\n")
        L.append("| cell type | lineage | class | measurements |")
        L.append("|---|---|---|---|")
        for (aa, ck), n in sorted(cm.items(), key=lambda x: (x[0][0], -x[1], x[0][1])):
            if aa != a:
                continue
            ct = cat.cell_types.get(ck, {})
            L.append(f"| {ct.get('name', ck)} | {LINEAGE.get(ct.get('group_id', ''), 'unmapped')}"
                     f" | {biosample_class(ct)} | {n} |")
        L.append("")
    return "\n".join(L)


# ------------------------------------------------------------------------------------- verbs

def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="epi4d split", description=__doc__.split("\n")[0])
    ap.add_argument("--dir", required=True)
    ap.add_argument("--ag2", default="")
    ap.add_argument("--report-dir", default="cruxvault/results/t405/split")
    ap.add_argument("--refill", default="", help="file with one measurement id per line")
    ap.add_argument("--reason", default="")
    ap.add_argument("--date", default="")
    ap.add_argument("--force", action="store_true", help="overwrite an existing split.tsv")
    a = ap.parse_args(argv)
    d = Path(a.dir)
    if a.refill:
        if not a.reason:
            print("--refill needs --reason", file=sys.stderr)
            return 2
        cat = _cat.load(d)
        failed = [x.strip() for x in Path(a.refill).read_text().splitlines() if x.strip()]
        date = a.date or datetime.date.today().isoformat()
        new = refill(cat, d, failed, a.reason, date)
        for r in new:
            print("\t".join(r[c] for c in CHANGES_HEADER))
        return 0
    if (d / "split.tsv").exists() and not a.force:
        print(f"{d / 'split.tsv'} exists and is frozen; use --refill, or --force to redraw",
              file=sys.stderr)
        return 2
    for f in ("split.tsv", "split_changes.tsv"):
        if (d / f).exists():
            (d / f).unlink()
    cat = _cat.load(d)
    rows = rows_of(cat)
    k, split, rule, aside, bal, scores = search(rows)
    write_split(d, rows, split, rule, aside)
    rep = Path(a.report_dir)
    rep.mkdir(parents=True, exist_ok=True)
    write_balance(rep / "balance.tsv", bal)
    cat = _cat.load(d)
    (rep / "SPLIT.md").write_text(report(cat, rows, k, split, rule, aside, bal, scores,
                                         read_ag2(a.ag2)))
    sc = next(x for x in scores if x[0] == k)
    print(f"salt {k} donor_set_asides {sc[2]} imbalance {sc[3]:.4f}")
    print(" ".join(f"{s} {n}" for s, n in sorted(Counter(split.values()).items())),
          f"set_aside {len(aside)}")
    return 0


def check_main(argv=None) -> int:
    """split-check: rules 1 to 3 on the effective split, coverage and the frozen sha256 file."""
    ap = argparse.ArgumentParser(prog="epi4d split-check")
    ap.add_argument("--dir", required=True)
    a = ap.parse_args(argv)
    d = Path(a.dir)
    cat = _cat.load(d)
    fails = []
    if not cat.present["split"]:
        print("FAIL split.tsv absent")
        return 1
    miss = set(cat.measurements) - set(cat.split_frozen)
    extra = set(cat.split_frozen) - set(cat.measurements)
    if miss or extra:
        fails.append(f"coverage: {len(miss)} measurements without a split row, {len(extra)} "
                     "split rows without a measurement")
    bad = sorted({r["split"] for r in cat.split_frozen.values() if r["split"] not in _cat.SPLITS})
    if bad:
        fails.append(f"bad split values {bad}")
    gbad = [m for m, r in cat.split_frozen.items() if m in cat.measurements
            and r["group_id"] != cat.cell_types.get(cat.measurements[m]["cell_key"], {})
            .get("group_id")]
    if gbad:
        fails.append(f"{len(gbad)} split rows name the wrong group, e.g. {gbad[0]}")
    k = find_salt(cat)
    if k is None:
        fails.append(f"no salt in 0..{N_SALTS - 1} reproduces the held-out units (rule 1)")
    else:
        print(f"salt {k}")
    p = d / "SPLIT_FROZEN.sha256"
    if p.exists():
        if p.read_text().split("\n")[:len(FROZEN_FILES)] != frozen_lines(d):
            fails.append("SPLIT_FROZEN.sha256 does not match split.tsv, groups.tsv, cell_types.tsv")
    else:
        fails.append("SPLIT_FROZEN.sha256 absent")
    n = leaks(cat)
    for key, v in n.items():
        print(f"{key} {v}")
        if v:
            fails.append(f"{key} {v}")
    units = unit_table(rows_of(cat))
    target_a = TEST_A_FRAC * sum(u["n"] for u in units.values())
    need_lin = min(MIN_LINEAGES, len({u["lineage"] for u in units.values()
                                      if eligible(u, target_a)}))
    for a, st in diversity(cat).items():
        print(f"{a} n_units {st['n_units']} max_unit_share {st['max_share']:.3f} "
              f"lineages {st['lineages']} max_lineage_share {st['max_lineage_share']:.3f}")
        if st["n_units"] < MIN_UNITS:
            fails.append(f"{a} has {st['n_units']} units, under {MIN_UNITS}")
        if st["max_share"] > MAX_UNIT_SHARE:
            fails.append(f"{a} has a unit at {st['max_share']:.3f} of its measurements")
        if st["lineages"] < need_lin:
            fails.append(f"{a} spans {st['lineages']} lineages, under {need_lin}")
        if st["max_lineage_share"] > MAX_LINEAGE_SHARE:
            fails.append(f"{a} has a lineage at {st['max_lineage_share']:.3f} of its measurements")
    eff = Counter(effective(cat).values())
    print(" ".join(f"{s} {eff[s]}" for s in _cat.CHANGED_SPLITS))
    for f in fails:
        print(f"FAIL {f}")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
