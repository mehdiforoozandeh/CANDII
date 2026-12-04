"""Epi4D frozen split: Test A, Test B and a validation set that mirrors both (SPEC.md section 6).

usage:
  PYTHONPATH=tools python -m epi4d split --dir configs/epi4d_v1 \
      --ag2 cruxvault/results/t399/alphagenome_outside_estimate.tsv \
      [--report-dir cruxvault/results/t405/split]
  PYTHONPATH=tools python -m epi4d split --dir configs/epi4d_v1 --refill <ids file> --reason <text>
  PYTHONPATH=tools python -m epi4d split-check --dir configs/epi4d_v1

Arms. `test_a` and `val_groups` hold whole similarity groups (zero-shot to unseen cell types).
`test_b` and `val_tracks` hold whole cell type x assay cells inside training cell types (EIC-style).
Everything else is `train`. `set_aside` exists only through `split_changes.tsv`.

The draw, for one salt (decision rows 13, 14, 15, A1; plan C7 rules 1 to 6):
  1. Group draw. u = ids.seed(f"{salt}:{group_id}") / 2**32. u < GROUP_FRAC -> test_a;
     u < 2 * GROUP_FRAC -> val_groups; else train side. A function of group_id and salt only.
  2. Set aside before the draw: measurements with no build_spec.tsv row (decision A40).
  3. Donor rule. A known donor (not `unknown`, not empty) whose measurements sit on more than one
     side of {train side, test_a, val_groups} keeps its largest side; the measurements on its other
     sides are set aside (ties keep test_a, then val_groups, then train). The train side is
     train + test_b + val_tracks: a held-out track shares its donor with the training tracks of its
     cell type by design.
  4. Track draw over the non-control cells of train-side cell types, in order of
     u = ids.seed(f"{salt}:{cell_key}|{assay}") / 2**32: u < TRACK_FRAC -> test_b;
     u < 2 * TRACK_FRAC -> val_tracks. A cell moves only if its cell type keeps at least
     MIN_TRAIN_ASSAYS training assays (controls do not count) and it has a buildable measurement.
  The search tries N_SALTS salts f"{SALT}:{k}" and keeps the one with the smallest imbalance (max
  standardized mean difference over covariates, levels and arms; ties -> smaller k).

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
GROUP_FRAC = 0.10       # of groups, each for test_a and val_groups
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

def group_arm(salt: str, group_id: str) -> str:
    u = u01(f"{salt}:{group_id}")
    if u < GROUP_FRAC:
        return "test_a"
    if u < 2 * GROUP_FRAC:
        return "val_groups"
    return "train"


def draw(rows: list[dict], salt: str) -> tuple[dict, dict, dict]:
    """Returns (split, rule, aside): split and rule per measurement as written to split.tsv, and
    aside = {measurement_id: reason} for the rows that split_changes.tsv sets aside."""
    split, rule, aside = {}, {}, {}
    for r in rows:
        a = group_arm(salt, r["group_id"])
        split[r["measurement_id"]] = a
        rule[r["measurement_id"]] = "group_draw" if a != "train" else "train"
        if not r["buildable"]:
            aside[r["measurement_id"]] = "A40: no build_spec row (set aside before the build)"
    donor_rule(rows, split, aside)
    track_draw(rows, salt, split, rule, aside)
    return split, rule, aside


def donor_rule(rows, split, aside) -> None:
    by_donor = defaultdict(list)
    for r in rows:
        if known_donor(r["donor"]) and r["measurement_id"] not in aside:
            by_donor[r["donor"]].append(r["measurement_id"])
    order = {"test_a": 0, "val_groups": 1, "train": 2}
    for d, mids in sorted(by_donor.items()):
        n = Counter(side(split[m]) for m in mids)
        if len(n) < 2:
            continue
        keep = min(n, key=lambda s: (-n[s], order[s]))
        for m in mids:
            if side(split[m]) != keep:
                aside[m] = (f"donor rule: donor {d} spans "
                            + ", ".join(f"{s} {n[s]}" for s in sorted(n, key=order.get))
                            + f"; keeps {keep}")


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


def search(rows, n_salts: int = N_SALTS):
    """Try n_salts salts; return (k, split, rule, aside, bal, scores)."""
    best, scores = None, []
    for k in range(n_salts):
        split, rule, aside = draw(rows, salt_of(k))
        bal = balance(rows, split, aside)
        score = imbalance(bal)
        scores.append((k, score))
        if best is None or score < best[0]:
            best = (score, k, split, rule, aside, bal)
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
    return {"group_leak": group_leak, "donor_leak": donor_leak,
            "component_leak": component_leak, "track_rule_fail": track_fail}


def find_salt(cat) -> int | None:
    """The salt index whose group draw reproduces the held-out groups of split.tsv."""
    want = {}
    for m, r in cat.split_frozen.items():
        if r["split"] in GROUP_ARMS:
            want[r["group_id"]] = r["split"]
    gids = sorted({r["group_id"] for r in cat.split_frozen.values()})
    for k in range(N_SALTS):
        s = salt_of(k)
        if all((group_arm(s, g) if group_arm(s, g) != "train" else None) == want.get(g)
               for g in gids):
            return k
    return None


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


def report(cat, rows, k, split, rule, aside, bal, scores, ag2) -> str:
    live = [r for r in rows if r["measurement_id"] not in aside]
    arms = ("train",) + HELD_OUT
    n_m = Counter(split[r["measurement_id"]] for r in live)
    n_g = defaultdict(set)
    n_c = defaultdict(set)
    n_cell = defaultdict(set)
    for r in live:
        s = split[r["measurement_id"]]
        n_g[s].add(r["group_id"])
        n_c[s].add(r["cell_key"])
        if r["assay"] != "control":
            n_cell[s].add((r["cell_key"], r["assay"]))
    n_ctl = Counter(split[r["measurement_id"]] for r in live if r["assay"] == "control")
    n_ag = Counter(split[r["measurement_id"]] for r in live if ag2_outside(r))
    asides = Counter(v.split(":")[0] for v in aside.values())
    donor_aside = Counter(split[m] for m, v in aside.items() if v.startswith("donor"))
    donors_hit = len({v.split()[3] for v in aside.values() if v.startswith("donor")})
    kept_min2 = len({(r["cell_key"], r["assay"]) for r in rows
                     if rule[r["measurement_id"]] == "track_kept_min2"})
    gsize = Counter(int(g["n_cell_types"]) for g in cat.groups.values())
    gmeas = Counter(r["group_id"] for r in rows)
    gkept = Counter(r["group_id"] for r in live)
    score = dict(scores)[k]
    L = []
    L.append("# Epi4D frozen split (epi4d_v1)\n")
    L.append(f"Drawn on {FREEZE_DATE} by `python -m epi4d split` (`tools/epi4d/split.py`) from "
             "catalogue metadata only. No signal was read. Every number below comes from "
             "`configs/epi4d_v1/split.tsv`, `split_changes.tsv`, `groups.tsv`, `cell_types.tsv` "
             "and `balance.tsv`.\n")
    L.append("## What the split is\n")
    L.append("- **Test A** holds out whole similarity groups. It measures zero-shot imputation on "
             "cell types the model has never seen. It is the headline test.")
    L.append("- **Test B** holds out cell type x assay tracks inside training cell types, as the "
             "EIC did. Only this test can compare Avocado-type competitors.")
    L.append("- **Validation** mirrors both: `val_groups` holds out whole groups, `val_tracks` "
             "holds out tracks.")
    L.append(f"- Fractions: {GROUP_FRAC:.0%} of groups each for Test A and `val_groups`, by a hash "
             f"of the group id; then {TRACK_FRAC:.0%} of the remaining non-control cells each for "
             "Test B and `val_tracks`, by a hash of the cell. A hash threshold gives about these "
             "fractions, not exactly them. A new group or cell gets its split from the same hash "
             "later, with no redraw.")
    L.append(f"- A cell type keeps at least {MIN_TRAIN_ASSAYS} training assays. Control cells "
             "stay in training inside training cell types, because a control is an input.")
    L.append(f"- The salt search tried {len(scores)} salts and kept salt {k} "
             f"(`{salt_of(k)}`), whose imbalance is {score:.3f}. The imbalance of a draw is the "
             "largest standardized mean difference over covariates, levels and arms.\n")
    L.append("## Arms\n")
    L.append("| arm | groups | cell types | non-control cells | measurements | controls | "
             "outside AlphaGenome 2 (estimate) |")
    L.append("|---|---|---|---|---|---|---|")
    for a in arms:
        L.append(f"| {a} | {len(n_g[a])} | {len(n_c[a])} | {len(n_cell[a])} | {n_m[a]} | "
                 f"{n_ctl[a]} | {n_ag[a]} |")
    L.append(f"| set_aside | | | | {len(aside)} | | |\n")
    L.append(f"Total: {len(rows)} measurements = {len(live)} in an arm + {len(aside)} set aside. "
             "A cell type can sit in two arms (training tracks and Test B tracks).\n")
    L.append("## Set aside at the freeze\n")
    L.append("`split_changes.tsv` carries these rows. `split.tsv` gives their drawn arm; "
             "`catalogue.load` applies the change.\n")
    L.append(f"- {asides.get('A40', 0)} measurements have no build_spec row (decision A40).")
    L.append(f"- {asides.get('donor rule', 0)} measurements fall to the donor rule, from "
             f"{donors_hit} donors. A donor whose measurements sit both in training and in a "
             "held-out group keeps its largest side, and its other measurements are set aside. "
             "By drawn arm: "
             + ", ".join(f"{a} {donor_aside[a]}" for a in arms if donor_aside[a]) + ".")
    L.append(f"- {kept_min2} drawn cells stayed in training to keep a cell type at "
             f"{MIN_TRAIN_ASSAYS} training assays.\n")
    L.append("## AlphaGenome 2\n")
    n_test_out = n_ag["test_a"] + n_ag["test_b"]
    L.append(f"Test A and Test B hold {n_test_out} measurements outside AlphaGenome 2's training "
             f"set (Test A {n_ag['test_a']}, Test B {n_ag['test_b']}). A measurement counts as "
             "outside when it is an EpiATLAS record whose project is not ENCODE or NIH Roadmap; "
             "this is the rule of the t399 estimate (`AVAILABILITY.md` section 8), and it is an "
             "upper bound, because AlphaGenome 2's training list was not read.")
    if ag2:
        L[-1] += (f" Over the whole survey, the t399 estimate counted {int(float(ag2['outside_estimate'])):,} "
                 f"of {int(float(ag2['dedup_total'])):,} deduplicated read sets as outside.")
    L.append("")
    L.append("## Similarity groups\n")
    L.append(f"{len(cat.groups)} groups hold {len(cat.cell_types)} cell types (decision A29).\n")
    L.append("| cell types per group | groups |")
    L.append("|---|---|")
    for s in sorted(gsize):
        L.append(f"| {s} | {gsize[s]} |")
    L.append("")
    L.append("Held-out groups:\n")
    L.append("| arm | group | name | cell types | measurements | kept after the donor rule |")
    L.append("|---|---|---|---|---|---|")
    held = sorted({(split[r["measurement_id"]], r["group_id"]) for r in rows
                   if rule[r["measurement_id"]] == "group_draw"})
    for a, g in held:
        gr = cat.groups[g]
        L.append(f"| {a} | {g} | {gr['group_name']} | {gr['n_cell_types']} | {gmeas[g]} | "
                 f"{gkept[g]} |")
    L.append("")
    for a in GROUP_ARMS:
        top = sorted(((gkept[g], g) for aa, g in held if aa == a), reverse=True)[:2]
        tot = sum(gkept[g] for aa, g in held if aa == a)
        if tot:
            L.append(f"- In {a}, the two largest groups ({', '.join(g for _, g in top)}) hold "
                     f"{sum(n for n, _ in top)} of its {tot} kept measurements "
                     f"({sum(n for n, _ in top) / tot:.0%}).")
    L.append("")
    L.append("## Balance\n")
    L.append("`balance.tsv` has one row per covariate x level x arm. Each row compares a held-out "
             "arm with `train`. For depth (log10 of `depth_reads`, unknown left out) the value is "
             "the absolute difference of means over the pooled standard deviation. For each level "
             f"of a categorical covariate with {MIN_LEVEL_TRAIN} or more training measurements it "
             "is |p_arm - p_train| / sqrt((p_arm (1 - p_arm) + p_train (1 - p_train)) / 2). "
             "Covariates: run type, read length bin, lab, source, assay class, platform, pipeline "
             "with its version, depth. Dedup is the same on every base view, so it is not a "
             "covariate. A common rule of thumb calls a value above 0.1 imbalanced and above "
             f"0.25 large.\n")
    worst = defaultdict(lambda: (None, -1.0))
    for b in bal:
        if b["smd"] is not None and b["smd"] > worst[(b["covariate"], b["arm"])][1]:
            worst[(b["covariate"], b["arm"])] = (b["level"], b["smd"])
    L.append("Largest value per covariate and arm (level in brackets):\n")
    L.append("| covariate | " + " | ".join(HELD_OUT) + " |")
    L.append("|---|" + "---|" * len(HELD_OUT))
    for cov in NUMERIC + CATEGORICAL:
        cells = []
        for a in HELD_OUT:
            lv, v = worst[(cov, a)]
            cells.append("NA" if lv is None else f"{v:.3f} ({lv})")
        L.append(f"| {cov} | " + " | ".join(cells) + " |")
    L.append("")
    big = sorted((b for b in bal if b["smd"] is not None and b["smd"] > REPORT_THRESHOLD),
                 key=lambda b: -b["smd"])
    L.append(f"Every value above {REPORT_THRESHOLD} ({len(big)} rows):\n")
    L.append("| covariate | level | arm | p or mean in arm | in train | value |")
    L.append("|---|---|---|---|---|---|")
    for b in big:
        L.append(f"| {b['covariate']} | {b['level']} | {b['arm']} | {fmt(b['value_arm'], 3)} | "
                 f"{fmt(b['value_train'], 3)} | {b['smd']:.3f} |")
    L.append("")
    L.append("Whole groups carry their labs, platforms and pipelines with them, so the group arms "
             "cannot match training on every level. The salt search picks the least imbalanced of "
             f"{len(scores)} draws; it cannot remove imbalance that a group itself carries.\n")
    L.append("Imbalance of every salt tried: "
             + ", ".join(f"{kk} {s:.3f}" for kk, s in scores) + ".\n")
    L.append("## Checks\n")
    L.append("`python -m epi4d split-check --dir configs/epi4d_v1` recomputes the group, donor, "
             "component and track rules on the split after `split_changes.tsv`.")
    L.append("`(cd configs/epi4d_v1 && shasum -a 256 -c SPLIT_FROZEN.sha256)` checks the frozen "
             "files.")
    return "\n".join(L) + "\n"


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
    print(f"salt {k} imbalance {dict(scores)[k]:.4f}")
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
        fails.append(f"no salt in 0..{N_SALTS - 1} reproduces the held-out groups (rule 1)")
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
    eff = Counter(effective(cat).values())
    print(" ".join(f"{s} {eff[s]}" for s in _cat.CHANGED_SPLITS))
    for f in fails:
        print(f"FAIL {f}")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
