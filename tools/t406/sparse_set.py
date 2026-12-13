"""t406 S1: the sparse-input validation set (plan chunk S1, hypothesis h102).

The 43 leave_one_assay_out validation targets keep the target and lose inputs, so that the joint
distribution of (number of inputs, number of inputs of the target's assay class) follows the blind
profile. The rule is fixed in the plan and copied to cruxvault/results/t406/sparse/THINNING_RULE.md.

    python -m tools.t406.sparse_set profile --blind-evalset <json> --index <tracks.tsv> --out <tsv>
        (Nibi, standard library only) one row per blind target: blind_profile.tsv
    python -m tools.t406.sparse_set build --evalset <dense json> --tables <dir> --index <tracks.tsv>
        (--blind-profile <tsv> | --blind-evalset <json>) --out <dir> [--evalset-out <json>]
        (Fir) assignment.tsv (and blind_profile.tsv when built here), and the thinned eval set
    python -m tools.t406.sparse_set compare --assignment <tsv> --index <tracks.tsv>
        --dense-board <board_validation.tsv> --sparse-board <board_validation.tsv> --out <dir>
        (laptop) sparse_vs_dense_val.tsv, sparse_summary_val.tsv, tracks_sparse.tsv

No prediction and no truth is read by `profile` or `build`; the blind eval set gives input lists only.
"""
from __future__ import annotations

import argparse
import copy
import csv
import hashlib
import json
import os
import sys
from pathlib import Path

REGIME = "leave_one_assay_out"
CONTROL = "chipseq-control"
N_TARGETS = 43
# Plan S1 step 2: the slots of the 9 joint cells, fixed by the planner (largest remainder of 43/51).
SLOTS_FIXED = {(1, 0): 18, (2, 0): 5, (2, 1): 1, (3, 0): 9, (3, 1): 2, (5, 2): 2, (9, 0): 2,
               (9, 4): 2, (12, 0): 2}
SAME_PRIORITY = ("H3K4me3", "H3K27ac", "DNase-seq", "ATAC-seq")
OTHER_PRIORITY = ("DNase-seq", "ATAC-seq", "H3K4me3", "H3K27ac")
PROFILE_COLS = ["track", "assay_name", "assay_class", "n_inputs", "n_same_class_inputs",
                "input_assays"]
ASSIGN_COLS = ["track", "measurement_id", "assay_class", "n_inputs_dense", "n_inputs_sparse",
               "n_same_sparse", "kept_inputs", "kept_assays", "pattern_exact"]
VS_COLS = ["track", "assay_class", "n_inputs_dense", "n_inputs_sparse", "n_same_sparse",
           "pattern_exact", "gwcorr_dense", "gwcorr_sparse", "delta"]
# Plan S1, sparse_summary_val.tsv: the reference medians (R1, DIAGNOSIS.md section 1;
# baselines/average_route_val.tsv).
DENSE_ENTRY = 0.5988
BEST_ROUND1 = 0.5984
AVERAGE_EIC = 0.4818
AVERAGE_COUNTS = 0.438
SPARSE_PRED = "/scratch/mforooz/t406/sparse/val_pred/t401_seed0_sparse"
SPARSE_ENTRY = "/scratch/mforooz/t406/entry/val_t401_seed0_sparse"


# ---------------------------------------------------------------------------- io
def read_tsv(path) -> list[dict]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path, cols, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for r in rows:
            w.writerow([r[c] for c in cols])


def sha256(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def assay_class(measurement_class: str) -> str:
    """tracks.tsv's vocabulary (build_index._class): accessibility_dnase/atac -> accessibility.
    The control keeps the class `control`, which is no target's class."""
    return "accessibility" if measurement_class.startswith("accessibility") else measurement_class


def load_meas(tables) -> dict:
    return {r["measurement_id"]: r for r in read_tsv(os.path.join(tables, "measurements.tsv"))}


def track_of(row) -> str:
    return (row.get("eic_track") or "").strip() or row["measurement_id"]


# ---------------------------------------------------------------------------- step 1: profile
def blind_profile(ev: dict, meas: dict, index_rows: list[dict] | None = None) -> list[dict]:
    """One row per blind leave_one_assay_out target. Reads input lists only."""
    out = []
    for t in ev["imputation_targets"]:
        if t.get("split") != "blind" or t.get("regime", REGIME) != REGIME:
            continue
        row = meas[t["target"]]
        cls = assay_class(row["assay_class"])
        ins = [meas[m] for m in t["inputs"]]
        out.append({"track": track_of(row), "assay_name": row["assay"], "assay_class": cls,
                    "n_inputs": len(ins),
                    "n_same_class_inputs": sum(assay_class(m["assay_class"]) == cls for m in ins),
                    "input_assays": ",".join(sorted(m["assay"] for m in ins))})
    out.sort(key=lambda r: r["track"])
    if index_rows is not None:   # the index's columns 8, 9 must agree (tracks.tsv, blind rows)
        ix = {r["track"]: r for r in index_rows if r["board"] == "blind"}
        bad = [r["track"] for r in out if r["track"] not in ix
               or (int(ix[r["track"]]["n_inputs"]), int(ix[r["track"]]["n_same_class_inputs"]))
               != (r["n_inputs"], r["n_same_class_inputs"])]
        if bad or len(ix) != len(out):
            raise SystemExit(f"blind profile disagrees with the index: {bad[:5]} "
                             f"({len(out)} profile rows, {len(ix)} index rows)")
    return out


# ---------------------------------------------------------------------------- step 2: slots
def largest_remainder(counts: dict, total: int) -> dict:
    """Scale counts to `total` by the largest-remainder method (ties: the smaller key first)."""
    n = sum(counts.values())
    quota = {k: total * c / n for k, c in counts.items()}
    out = {k: int(q) for k, q in quota.items()}
    left = total - sum(out.values())
    for k in sorted(quota, key=lambda k: (-(quota[k] - out[k]), k))[:left]:
        out[k] += 1
    return out


def joint_counts(profile: list[dict]) -> dict:
    c = {}
    for r in profile:
        k = (int(r["n_inputs"]), int(r["n_same_class_inputs"]))
        c[k] = c.get(k, 0) + 1
    return c


def slot_list(slots: dict) -> list[tuple]:
    """Slots from the largest n_inputs to the smallest; ties: larger n_same first."""
    out = []
    for k in sorted(slots, key=lambda k: (-k[0], -k[1])):
        out += [k] * slots[k]
    return out


# ---------------------------------------------------------------------------- steps 3-4
def seeded_order(names) -> list[str]:
    """`numpy.random.default_rng(0).permutation` over the sorted names (a fresh rng each call)."""
    import numpy as np
    s = sorted(names)
    return [s[i] for i in np.random.default_rng(0).permutation(len(s))]


def split_inputs(target: dict) -> tuple[list, list, bool]:
    """(same-class input assays, other non-control input assays, has control)."""
    same = [a for a, c in target["inputs"].items() if c == target["assay_class"]]
    other = [a for a, c in target["inputs"].items()
             if c != target["assay_class"] and a != CONTROL]
    return same, other, CONTROL in target["inputs"]


def feasible(target: dict, slot: tuple) -> bool:
    n, k = slot
    same, other, ctrl = split_inputs(target)
    return len(same) >= k and len(other) + int(ctrl) >= n - k


def assign(targets: list[dict], slots: list[tuple]) -> dict:
    """Plan step 3. `targets`: dicts with `measurement_id`; returns {measurement_id: slot}."""
    import numpy as np
    ids = sorted(t["measurement_id"] for t in targets)
    order = [ids[i] for i in np.random.default_rng(0).permutation(len(ids))]
    by_id = {t["measurement_id"]: t for t in targets}
    out = {}
    for slot in slots:
        pick = next((m for m in order if m not in out and feasible(by_id[m], slot)), None)
        if pick is None:
            raise SystemExit(f"slot {slot}: no feasible unassigned target; the rule is not changed")
        out[pick] = slot
    return out


def prioritised(names, priority) -> list[str]:
    head = [a for a in priority if a in names]
    return head + seeded_order([a for a in names if a not in head])


def kept_assays(target: dict, slot: tuple) -> list[str]:
    """Plan step 4: the kept input assays (in the order they were taken)."""
    n, k = slot
    same, other, ctrl = split_inputs(target)
    kept = []
    if n >= 2 and ctrl:
        kept.append(CONTROL)                                     # (a)
    kept += prioritised(same, SAME_PRIORITY)[:k]                 # (b)
    fill = prioritised(other, OTHER_PRIORITY) + ([CONTROL] if ctrl and CONTROL not in kept else [])
    kept += fill[:n - len(kept)]                                 # (c), control last
    if len(kept) != n or sum(target["inputs"][a] == target["assay_class"] for a in kept) != k:
        raise SystemExit(f"{target['track']}: slot {slot} cannot be filled ({kept})")
    return kept


def dense_targets(ev: dict, meas: dict) -> list[dict]:
    out = []
    for t in ev["imputation_targets"]:
        if t.get("split") != "val" or t.get("regime", REGIME) != REGIME:
            continue
        row = meas[t["target"]]
        ins = {}
        for m in t["inputs"]:
            a = meas[m]["assay"]
            if a in ins:
                raise SystemExit(f"{t['target']}: two inputs of assay {a}")
            ins[a] = assay_class(meas[m]["assay_class"])
        out.append({"measurement_id": t["target"], "track": track_of(row),
                    "assay_class": assay_class(row["assay_class"]), "inputs": ins,
                    "input_ids": {meas[m]["assay"]: m for m in t["inputs"]}})
    return out


def build(ev: dict, meas: dict, profile: list[dict]) -> tuple[list[dict], dict]:
    """(assignment rows, thinned eval set)."""
    slots = largest_remainder(joint_counts(profile), N_TARGETS)
    if slots != SLOTS_FIXED:
        raise SystemExit(f"slots {slots} differ from the plan's {SLOTS_FIXED}")
    targets = dense_targets(ev, meas)
    if len(targets) != N_TARGETS:
        raise SystemExit(f"{len(targets)} validation targets, the plan fixes {N_TARGETS}")
    who = assign(targets, slot_list(slots))
    patterns = {r["input_assays"] for r in profile}
    rows, kept_ids = [], {}
    for t in sorted(targets, key=lambda t: t["track"]):
        slot = who[t["measurement_id"]]
        kept = kept_assays(t, slot)
        ids = [t["input_ids"][a] for a in kept]
        kept_ids[t["measurement_id"]] = ids
        ka = ",".join(sorted(kept))
        rows.append({"track": t["track"], "measurement_id": t["measurement_id"],
                     "assay_class": t["assay_class"], "n_inputs_dense": len(t["inputs"]),
                     "n_inputs_sparse": slot[0], "n_same_sparse": slot[1],
                     "kept_inputs": ",".join(ids), "kept_assays": ka,
                     "pattern_exact": int(ka in patterns)})
    sparse = copy.deepcopy(ev)
    sparse["imputation_targets"] = []
    for t in ev["imputation_targets"]:
        if t["target"] in kept_ids and t.get("split") == "val" and t.get("regime", REGIME) == REGIME:
            u = copy.deepcopy(t)
            u.update(regime=REGIME, split="val", inputs=list(kept_ids[t["target"]]))
            sparse["imputation_targets"].append(u)
    return rows, sparse


# ---------------------------------------------------------------------------- compare
def board_measure(path, measure) -> dict:
    return {r["experiment"]: float(r["value"]) for r in read_tsv(path)
            if r["measure"] == measure and r["experiment"] != "all"}


def board_position(path) -> int:
    for r in read_tsv(path):
        if r["measure"] == "leaderboard_position":
            return int(float(r["value"]))
    raise SystemExit(f"{path}: no leaderboard_position row")


def median(xs) -> float:
    import numpy as np
    return float(np.median(np.asarray(xs, np.float64)))


def verdict(drop, lo, hi, gap_best) -> str:
    """Plan S1, fixed: supports / refutes (interval of median_delta includes 0) / partial."""
    if lo <= 0 <= hi:
        return "refutes"
    if drop >= 0.08 and hi < 0 and gap_best >= 0.055:
        return "supports"
    return "partial"


def compare(assign_rows, dense, sparse, position, n_boot=10_000):
    """(sparse_vs_dense rows, summary rows)."""
    from tools.t406.common import paired_bootstrap
    vs = []
    for a in assign_rows:
        T = a["track"]
        if T not in dense or T not in sparse:
            raise SystemExit(f"{T}: missing from a board (dense {T in dense}, sparse {T in sparse})")
        vs.append({**{c: a[c] for c in ("track", "assay_class", "n_inputs_dense",
                                         "n_inputs_sparse", "n_same_sparse", "pattern_exact")},
                   "gwcorr_dense": dense[T], "gwcorr_sparse": sparse[T],
                   "delta": sparse[T] - dense[T]})
    gs = [r["gwcorr_sparse"] for r in vs]
    msp = median(gs)
    md, lo, hi = paired_bootstrap([r["delta"] for r in vs], n_boot=n_boot, seed=0)
    n = len(vs)
    S = [("median_gwcorr_dense", median([r["gwcorr_dense"] for r in vs]), "", "", n),
         ("median_gwcorr_sparse", msp, "", "", n),
         ("median_delta", md, lo, hi, n),
         ("drop", DENSE_ENTRY - msp, "", "", n),
         ("gap_best_round1", BEST_ROUND1 - msp, "", "", n),
         ("gap_average_eic", AVERAGE_EIC - msp, "", "", n),
         ("gap_average_counts", AVERAGE_COUNTS - msp, "", "", n)]
    groups = [("1", lambda k: k == 1), ("2-3", lambda k: 2 <= k <= 3), ("4+", lambda k: k >= 4)]
    for name, f in groups:
        g = [r["gwcorr_sparse"] for r in vs if f(int(r["n_inputs_sparse"]))]
        S.append((f"median_gwcorr_sparse_inputs_{name}", median(g) if g else "", "", "", len(g)))
    g = [r["gwcorr_sparse"] for r in vs if int(r["n_same_sparse"]) == 0]
    S.append(("median_gwcorr_sparse_same0", median(g) if g else "", "", "", len(g)))
    S.append(("mean_combined", position["mean_combined"], "", "", position["n_combined"]))
    S.append(("position", position["position"], "", "", ""))
    S.append(("verdict_h102", verdict(DENSE_ENTRY - msp, lo, hi, BEST_ROUND1 - msp), "", "", n))
    return vs, [dict(zip(("key", "value", "boot_lo", "boot_hi", "n"), s)) for s in S]


def tracks_sparse(index_rows, assign_rows, sparse_gw) -> list[dict]:
    a = {r["track"]: r for r in assign_rows}
    out = []
    for r in index_rows:
        if r["board"] != "validation" or r["scored"] != "1" or r["track"] not in a:
            continue
        T, x = r["track"], a[r["track"]]
        out.append({**r, "n_inputs": x["n_inputs_sparse"], "n_same_class_inputs": x["n_same_sparse"],
                    "pred_counts": f"{SPARSE_PRED}/counts/{T}.h5",
                    "pred_raw": f"{SPARSE_ENTRY}/raw/{T}/{T}.npy",
                    "pred_signal_exp": f"{SPARSE_PRED}/signal/{T}.npy",
                    "pred_signal_plug": f"{SPARSE_PRED}/signal_plug_in/{T}.npy",
                    "board_gwcorr": sparse_gw[T]})
    return out


def fmt(v):
    return f"{v:.6g}" if isinstance(v, float) else v


# ---------------------------------------------------------------------------- commands
def cmd_profile(a):
    ev = json.loads(Path(a.blind_evalset).read_text())
    tables = a.tables or ev["tables_dir"]
    prof = blind_profile(ev, load_meas(tables), read_tsv(a.index) if a.index else None)
    write_tsv(a.out, PROFILE_COLS, prof)
    print(f"blind_profile: {len(prof)} targets -> {a.out}; joint {sorted(joint_counts(prof).items())}")
    return 0


def cmd_build(a):
    os.makedirs(a.out, exist_ok=True)
    if a.blind_profile:
        prof = read_tsv(a.blind_profile)
    else:
        bev = json.loads(Path(a.blind_evalset).read_text())
        prof = blind_profile(bev, load_meas(bev["tables_dir"]), read_tsv(a.index))
        write_tsv(os.path.join(a.out, "blind_profile.tsv"), PROFILE_COLS, prof)
    ev = json.loads(Path(a.evalset).read_text())
    rows, sparse = build(ev, load_meas(a.tables), prof)
    write_tsv(os.path.join(a.out, "assignment.tsv"), ASSIGN_COLS, rows)
    msg = f"assignment: {len(rows)} targets"
    if a.evalset_out:
        Path(a.evalset_out).write_text(json.dumps(sparse, indent=1) + "\n")
        msg += f"; thinned eval set {a.evalset_out} sha256 {sha256(a.evalset_out)}"
    print(msg)
    return 0


def cmd_compare(a):
    rows = read_tsv(a.assignment)
    dense = board_measure(a.dense_board, "gwcorr")
    sparse = board_measure(a.sparse_board, "gwcorr")
    comb = board_measure(a.sparse_board, "combined_rank")
    pos = {"mean_combined": sum(comb.values()) / len(comb), "n_combined": len(comb),
           "position": board_position(a.sparse_board)}
    vs, summ = compare(rows, dense, sparse, pos)
    os.makedirs(a.out, exist_ok=True)
    write_tsv(os.path.join(a.out, "sparse_vs_dense_val.tsv"), VS_COLS,
              [{k: fmt(v) for k, v in r.items()} for r in vs])
    write_tsv(os.path.join(a.out, "sparse_summary_val.tsv"), ["key", "value", "boot_lo", "boot_hi", "n"],
              [{k: fmt(v) for k, v in r.items()} for r in summ])
    ix = read_tsv(a.index)
    ts = tracks_sparse(ix, rows, {k: repr(v) for k, v in sparse.items()})
    write_tsv(os.path.join(a.out, "tracks_sparse.tsv"), list(ix[0].keys()), ts)
    print(f"compare: {len(vs)} tracks; " + "; ".join(f"{r['key']} {fmt(r['value'])}" for r in summ))
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description="t406 S1 sparse-input validation set")
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("profile")
    p.add_argument("--blind-evalset", required=True)
    p.add_argument("--tables", default=None, help="default: the eval set's tables_dir")
    p.add_argument("--index", default=None, help="tracks.tsv; checks n_inputs and n_same")
    p.add_argument("--out", required=True)
    p.set_defaults(f=cmd_profile)
    p = sp.add_parser("build")
    p.add_argument("--evalset", required=True)
    p.add_argument("--tables", required=True)
    p.add_argument("--index", required=True)
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("--blind-profile")
    g.add_argument("--blind-evalset")
    p.add_argument("--out", required=True)
    p.add_argument("--evalset-out", default=None)
    p.set_defaults(f=cmd_build)
    p = sp.add_parser("compare")
    p.add_argument("--assignment", required=True)
    p.add_argument("--index", required=True)
    p.add_argument("--dense-board", required=True)
    p.add_argument("--sparse-board", required=True)
    p.add_argument("--out", required=True)
    p.set_defaults(f=cmd_compare)
    a = ap.parse_args(argv)
    return a.f(a)


if __name__ == "__main__":
    sys.exit(main())
