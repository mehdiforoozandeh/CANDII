"""t406 PF1a: the PE fold -- fold tables, count-space Averages and eval sets (plan amendment
"PE fold round (2026-12-08)"; rules in cruxvault/results/t406/pefold/PASS_RULES.md).

    python -m tools.t406.pe_fold members --tables <eic_v1_3_2> --holdout <txt> \\
        --dense-evalset <eic_v1_3_2 evalset.json> --out <fold_members.tsv>
    python -m tools.t406.pe_fold kfold --tables <eic_v1_3_2> --holdout <txt> --out <tsv>
    python -m tools.t406.pe_fold tables --base <eic_v1_3_2> --holdout <txt> --kfold <tsv> \\
        --fold <j> --out <dir>
    python -m tools.t406.pe_fold verify --base <eic_v1_3_2> --holdout <txt> --kfold <tsv> \\
        --fold <j> --out <dir>
    python -m tools.t406.pe_fold sparse-pf0 --stored <evalset_sparse.json> --tables <pf0 dir> \\
        --holdout <txt> --changes <tsv> [--dense-pf0 <pf0 evalset.json> --out <json>]
    python -m tools.t406.pe_fold evalsets --tables <pf<j> dir> --strata <masks.h5> --out <json> \\
        [--members <tsv> --pefold-out <json>]
    python -m tools.t406.pe_fold average --reference <eic_v1_3_2_average.h5> --tables <dir> \\
        --out <h5>                                               (kit environment: imports torch)
    python -m tools.t406.pe_fold rolecheck --tables <dir> --average <h5> --holdout <txt> \\
        --kfold <tsv> --fold <j> --config <run.json>             (kit environment)

Fold rule (PASS_RULES.md): fold tables `eic_v1_3_2_pf<j>` are `eic_v1_3_2` with every row of the 13
PE training experiments (and for j = 1..4 of the experiments of k-fold j) set to `in_eic = val`.
No row is deleted. Only the `in_eic` field changes, in `measurements.tsv` and in
`covariates_fill.tsv` (the one other table with an `in_eic` column); every other file is a byte copy
(`pairs.tsv` keeps its `split` column: training does not read it, and the round scores no
correction pair); `build_info.json` is new. `verify` rebuilds into a temporary folder and compares
byte for byte (build_info.json up to `created_utc`).

`members`, `kfold`, `tables`, `verify` and `sparse-pf0` use the standard library only (Fir login
node). `evalsets` runs `tools.onion_eval.evalset build` with the arguments of
`ctables/runall.sh`; with `--members` it also writes the 14-target PE fold eval set from the dense
fold-0 eval set (targets and inputs cross-checked against `fold_members.tsv`). `average` and
`rolecheck` import `minicandi` (the kit's, put first on PYTHONPATH by
slurm/t406/submit_pefold_build.sh).
"""
from __future__ import annotations

import argparse
import copy
import csv
import hashlib
import io
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

MEASUREMENTS = "measurements.tsv"
IN_EIC_FILES = ("measurements.tsv", "covariates_fill.tsv")
BUILD_INFO = "build_info.json"
CONTROL = "chipseq-control"
CONTROL_CLASS = "control"
PE_RUN_TYPES = ("paired-ended", "mixed")
N_FOLDS = 4
# minicandi.dataset.LAYER_PREF and _base_rank (the preferred base view of a (cell, assay))
LAYER_PREF = {"uniform": 0, "native": 1, "testbed": 2}
# Fold rule item 6: kept input assays per (cell, target class); None = any class.
INPUT_RULE = {("C25", "broad_histone"): ("H3K27ac", CONTROL),
              ("C25", "narrow_histone"): ("H3K4me1", CONTROL),
              ("C31", None): ("H3K4me3", CONTROL),
              ("C38", None): (CONTROL,)}
UNSCORED = {"ENCSR536SZD": "H3F3A has no training track after the hold-out (fold rule item 4)"}
EVALSET_ARGS = ("--n-regions", "256", "--n-fit-regions", "16", "--seed", "0")
RULE = ("t406 PE fold (PASS_RULES.md, Fold rule; Out-of-fold rule items 2-3): every row of the "
        "listed experiments is set to in_eic = val; no row is deleted; only in_eic changes.")
MEMBER_COLS = ["experiment", "track", "cell", "assay", "assay_class", "in_eic_v132", "scored",
               "n_inputs", "n_same", "kept_inputs", "kept_assays", "target_measurement_id",
               "has_pe_row_v132", "se_view"]
KFOLD_COLS = ["experiment", "assay", "fold"]
CHANGES_COLS = ["track", "n_inputs_pf0", "n_inputs_stored", "removed_inputs"]


# ---------------------------------------------------------------------------- io
def sha256_file(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read_tsv(path) -> list[dict]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def tsv_text(cols, rows) -> str:
    buf = io.StringIO()
    w = csv.writer(buf, delimiter="\t", lineterminator="\n")
    w.writerow(cols)
    for r in rows:
        w.writerow([r[c] for c in cols])
    return buf.getvalue()


def read_holdout(path) -> list[dict]:
    """HOLDOUT_EXPERIMENTS.txt: `experiment, cell, assay, role` (role `train` or
    `validation(<track>)`), '#' lines skipped."""
    out = []
    for line in Path(path).read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        e, c, a, role = line.split("\t")
        out.append({"experiment": e, "cell": c, "assay": a, "role": role})
    return out


def is_base(r: dict) -> bool:
    return (r.get("arm_knob") or "").strip() in ("", "base")


def base_rank(r: dict) -> tuple:
    return (LAYER_PREF.get(r.get("layer", ""), 9), 0 if r.get("unit") == "pooled" else 1,
            r["measurement_id"])


# ---------------------------------------------------------------------------- pool and k-fold
def pool_experiments(rows: list[dict]) -> dict:
    """{experiment: assay} of the pooled base non-control training experiments."""
    return {r["experiment"]: r["assay"] for r in rows
            if r["in_eic"] == "train" and r["assay_class"] != CONTROL_CLASS
            and r["unit"] == "pooled" and is_base(r)}


def kfold(rows: list[dict], fold_exps: set) -> list[dict]:
    """Out-of-fold rule items 1-2: the pool minus the PE fold, sorted by (assay, experiment);
    fold = 1 + (index within the assay mod 4)."""
    pool = sorted((a, e) for e, a in pool_experiments(rows).items() if e not in fold_exps)
    out, seen = [], {}
    for a, e in pool:
        i = seen.get(a, 0)
        seen[a] = i + 1
        out.append({"experiment": e, "assay": a, "fold": 1 + i % N_FOLDS})
    return out


def val_experiments(holdout: list[dict], kfold_rows: list[dict], j: int) -> set:
    """Experiments set to val in fold tables j (0 = PE fold only)."""
    s = {h["experiment"] for h in holdout}
    if j:
        s |= {r["experiment"] for r in kfold_rows if int(r["fold"]) == j}
    return s


# ---------------------------------------------------------------------------- tables
def set_val_text(text: str, exps: set) -> tuple[str, int]:
    """`text` (a TSV with `experiment` and `in_eic` columns) with in_eic = val on every line of
    `exps`; returns (new text, lines changed). Every other byte is kept."""
    if '"' in text:
        raise SystemExit("a quoted TSV field; the line edit is not byte safe")
    lines = text.split("\n")
    head = lines[0].split("\t")
    ie, ix = head.index("in_eic"), head.index("experiment")
    n = 0
    for k in range(1, len(lines)):
        if not lines[k]:
            continue
        f = lines[k].split("\t")
        if f[ix] in exps:
            if f[ie] not in ("train", "val"):
                raise SystemExit(f"{f[0]}: in_eic {f[ie]!r} is neither train nor val")
            if f[ie] != "val":
                f[ie] = "val"
                lines[k] = "\t".join(f)
                n += 1
    return "\n".join(lines), n


def write_tables(base, out, exps: set, fold: int, created_utc=None) -> dict:
    base, out = Path(base), Path(out)
    if out.exists():
        raise SystemExit(f"{out} exists; a tables version is written once")
    tmp = out.with_name(out.name + ".tmp")
    if tmp.exists():
        shutil.rmtree(tmp)
    tmp.mkdir(parents=True)
    changed = {}
    for f in sorted(base.iterdir()):
        if not f.is_file() or f.name == BUILD_INFO:
            continue
        if f.name in IN_EIC_FILES:
            text, n = set_val_text(f.read_text(), exps)
            (tmp / f.name).write_text(text)
            changed[f.name] = n
        else:
            shutil.copy2(f, tmp / f.name)
    rows = read_tsv(tmp / MEASUREMENTS)
    missing = sorted(exps - {r["experiment"] for r in rows})
    if missing:
        raise SystemExit(f"experiments not in the tables: {missing}")
    bi = {"schema": 1, "tool": "tools/t406/pe_fold.py", "task": "t406", "fold": fold,
          "created_utc": created_utc or time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
          "base_tables": str(base), "rule": RULE,
          "base_files_sha256": {f.name: sha256_file(f) for f in sorted(base.iterdir())
                                if f.is_file()},
          "val_experiments": sorted(exps), "lines_changed": changed,
          "files_sha256": {f.name: sha256_file(f) for f in sorted(tmp.iterdir())}}
    (tmp / BUILD_INFO).write_text(json.dumps(bi, indent=1) + "\n")
    os.replace(tmp, out)
    return bi


def verify_tables(base, out, exps: set, fold: int) -> list:
    out = Path(out)
    bi = json.loads((out / BUILD_INFO).read_text())
    probs = []
    with tempfile.TemporaryDirectory() as td:
        new = Path(td) / out.name
        write_tables(base, new, exps, fold, created_utc=bi["created_utc"])
        names = sorted(f.name for f in new.iterdir())
        if names != sorted(f.name for f in out.iterdir()):
            probs.append(f"file sets differ: {names}")
        for n in names:
            if not (out / n).exists() or (new / n).read_bytes() != (out / n).read_bytes():
                probs.append(f"{n}: differs from a rebuild")
    return probs


# ---------------------------------------------------------------------------- members
def preferred_base(rows: list[dict], cell: str, assay: str, roles=("train",)) -> dict | None:
    c = [r for r in rows if r["cell"] == cell and r["assay"] == assay and r["in_eic"] in roles
         and is_base(r)]
    return min(c, key=base_rank) if c else None


def kept_assays_rule(cell: str, target_class: str) -> tuple:
    k = INPUT_RULE.get((cell, target_class)) or INPUT_RULE.get((cell, None))
    if k is None:
        raise SystemExit(f"fold rule item 6 names no inputs for cell {cell} ({target_class})")
    return k


def members(rows: list[dict], holdout: list[dict], dense_v132: dict) -> list[dict]:
    """One row per fold experiment (MEMBER_COLS). Inputs are the preferred base views of the
    training tracks of the fold tables (the fold experiments are not training tracks there)."""
    fold = {h["experiment"] for h in holdout}
    pf0 = [dict(r, in_eic="val") if r["experiment"] in fold else r for r in rows]
    ev_target = {}
    for t in dense_v132["imputation_targets"]:
        if t.get("regime") == "leave_one_assay_out":
            ev_target[t["target"].split(".")[0]] = t["target"]
    out = []
    for h in holdout:
        e = h["experiment"]
        er = [r for r in rows if r["experiment"] == e]
        if not er:
            raise SystemExit(f"{e}: no row in the tables")
        r0 = er[0]
        if (r0["cell"], r0["assay"]) != (h["cell"], h["assay"]):
            raise SystemExit(f"{e}: tables say {r0['cell']} {r0['assay']}, the list says "
                             f"{h['cell']} {h['assay']}")
        roles = {r["in_eic"] for r in er}
        if len(roles) != 1:
            raise SystemExit(f"{e}: several in_eic values {roles}")
        role = roles.pop()
        if role != ("train" if h["role"] == "train" else "val"):
            raise SystemExit(f"{e}: in_eic {role}, the list says {h['role']}")
        pooled = [r for r in er if r["unit"] == "pooled" and is_base(r)]
        if pooled:
            target = min(pooled, key=base_rank)["measurement_id"]
        elif e in ev_target:
            target = ev_target[e]
        else:
            raise SystemExit(f"{e}: no pooled base row and no eval-set target")
        trow = next(r for r in er if r["measurement_id"] == target)
        cls = trow["assay_class"]
        kept, ids = kept_assays_rule(trow["cell"], cls), []
        for a in kept:
            b = preferred_base(pf0, trow["cell"], a)
            if b is None:
                raise SystemExit(f"{e}: cell {trow['cell']} has no training {a}")
            ids.append(b["measurement_id"])
        cls_of = {r["measurement_id"]: r["assay_class"] for r in rows}
        se = [r for r in er if r["unit"] == "pooled" and (r.get("arm_knob") or "") == "se"]
        if se:
            se_view = se[0]["measurement_id"]
        elif trow["run_type"] == "single-ended":
            se_view = target
        else:
            se_view = ""
        out.append({"experiment": e, "track": trow["eic_track"], "cell": trow["cell"],
                    "assay": trow["assay"], "assay_class": cls, "in_eic_v132": role,
                    "scored": 0 if e in UNSCORED else 1, "n_inputs": len(ids),
                    "n_same": sum(cls_of[m] == cls for m in ids), "kept_inputs": ",".join(ids),
                    "kept_assays": ",".join(kept), "target_measurement_id": target,
                    "has_pe_row_v132": int(any(r["run_type"] in PE_RUN_TYPES for r in er)),
                    "se_view": se_view})
    return out


# ---------------------------------------------------------------------------- eval sets
def pefold_evalset(dense_pf0: dict, member_rows: list[dict]) -> dict:
    """The 14-target PE fold eval set: the dense fold-0 eval set with `imputation_targets` holding
    the scored fold targets, each with the fold rule's inputs (cross-checked: the target and every
    kept input must be the dense eval set's own row for that experiment and assay)."""
    by_target = {t["target"]: t for t in dense_pf0["imputation_targets"]
                 if t.get("regime") == "leave_one_assay_out" and t.get("split") == "val"}
    ev = copy.deepcopy(dense_pf0)
    ev["imputation_targets"] = []
    for m in sorted(member_rows, key=lambda r: r["track"]):
        if int(m["scored"]) != 1:
            continue
        t = by_target.get(m["target_measurement_id"])
        if t is None:
            raise SystemExit(f"{m['target_measurement_id']}: not a target of the dense pf0 set")
        ids = m["kept_inputs"].split(",")
        dense_ins = {i.split(".")[0] for i in t["inputs"]}
        bad = [i for i in ids if i not in t["inputs"]]
        if bad:
            raise SystemExit(f"{m['track']}: kept inputs {bad} are not dense inputs "
                             f"{sorted(t['inputs'])}")
        if any(e == m["experiment"] for e in dense_ins):
            raise SystemExit(f"{m['track']}: the target is its own input")
        u = copy.deepcopy(t)
        u["inputs"] = ids
        ev["imputation_targets"].append(u)
    ev["control_targets"] = []
    return ev


def sparse_pf0(stored: dict, fold_exps: set, tables_fields: dict | None = None) -> tuple:
    """(new eval set, changes rows): the stored sparse set with each input whose experiment is a
    fold experiment removed; `tables_fields` (tables, tables_dir, tables_sha256) replaced."""
    ev = copy.deepcopy(stored)
    if tables_fields is not None:
        ev.update({k: tables_fields[k] for k in ("tables", "tables_dir", "tables_sha256")})
    rows = []
    for t in ev["imputation_targets"]:
        old = list(t["inputs"])
        t["inputs"] = [i for i in old if i.split(".")[0] not in fold_exps]
        if not t["inputs"]:
            raise SystemExit(f"{t['target']}: no input left")
        rows.append({"track": t.get("track") or t["target"], "n_inputs_pf0": len(t["inputs"]),
                     "n_inputs_stored": len(old),
                     "removed_inputs": ",".join(i for i in old if i not in t["inputs"])})
    return ev, rows


def track_names(tables_dir) -> dict:
    return {r["measurement_id"]: (r.get("eic_track") or "").strip() or r["measurement_id"]
            for r in read_tsv(Path(tables_dir) / MEASUREMENTS)}


# ---------------------------------------------------------------------------- average (kit)
def average_sets(tables) -> tuple:
    """({track: summed ids} by `minicandi.dataset.build_average_h5`'s rule, the dataset)."""
    from minicandi.dataset import OnionDataset
    ds = OnionDataset(tables, "train", {"context_bins": 1, "dna": "off"})
    per = {}
    for (c, a), m in sorted(ds.train_base.items()):
        if ds.rows[m]["depth_reads"]:
            per.setdefault(a, []).append(m)
    return per, ds


def _ids(attr) -> list:
    import numpy as np
    return [x.decode() if isinstance(x, bytes) else str(x) for x in np.atleast_1d(attr)]


def _sum(ds, mids, chrom, nb):
    """build_average_h5's loop: float64 sum of the rates in `mids` order, then float32."""
    import numpy as np
    s = np.zeros(nb, np.float64)
    for k in range(0, nb, 1 << 20):
        L = min(1 << 20, nb - k)
        for m in mids:
            s[k:k + L] += ds._rate(m, chrom, k, L)
    return s.astype(np.float32)


def write_average(reference, tables, out, check_chrom="chr21") -> dict:
    """Average of `tables` by the rule of `build_average_h5`: a track whose summed set equals the
    reference's is copied (h5py group copy); any other track is summed again over its new set on
    the reference's chromosome grid (same chunks and compression); a reference track with no
    training track left is omitted (build_average_h5 writes no group for it). Before writing, one
    copied track is summed again on `check_chrom` and must equal the reference bit for bit."""
    import h5py
    import numpy as np
    want, ds = average_sets(tables)
    out = Path(out)
    if out.exists():
        raise SystemExit(f"{out} exists")
    tmp = out.with_name(out.name + ".part")
    report = {"tracks": {}}
    with h5py.File(reference, "r") as fr:
        extra = sorted(set(want) - set(fr.keys()))
        if extra:
            raise SystemExit(f"tracks not in the reference: {extra}")
        same = [t for t in fr.keys() if t in want and set(_ids(fr[t].attrs["measurement_ids"]))
                == set(want[t])]
        if same:
            t = min(same, key=lambda t: len(want[t]))
            ref_ids = _ids(fr[t].attrs["measurement_ids"])
            a = _sum(ds, ref_ids, check_chrom, fr[t][check_chrom].shape[0])
            ok = bool(np.array_equal(a, fr[t][check_chrom][:]))
            report["selfcheck"] = {"track": t, "chrom": check_chrom, "equal": ok}
            if not ok:
                raise SystemExit(f"self-check: {t} {check_chrom} summed again differs from "
                                 f"{reference}")
        with h5py.File(tmp, "w") as fo:
            for k, v in fr.attrs.items():
                fo.attrs[k] = v
            fo.attrs["pefold_tables"] = str(tables)
            fo.attrs["pefold_reference"] = str(reference)
            for t in fr.keys():
                if t not in want:
                    report["tracks"][t] = {"omitted": _ids(fr[t].attrs["measurement_ids"])}
                    continue
                if t in same:
                    fr.copy(fr[t], fo, name=t)
                    report["tracks"][t] = {"copied": len(want[t])}
                    continue
                g = fo.create_group(t)
                for k, v in fr[t].attrs.items():
                    g.attrs[k] = v
                g.attrs["n_cells"] = len(want[t])
                g.attrs["measurement_ids"] = np.asarray(want[t], dtype=h5py.string_dtype())
                for chrom in fr[t].keys():
                    ref = fr[t][chrom]
                    g.create_dataset(chrom, data=_sum(ds, want[t], chrom, ref.shape[0]),
                                     chunks=ref.chunks, compression=ref.compression,
                                     compression_opts=ref.compression_opts, shuffle=ref.shuffle)
                old = set(_ids(fr[t].attrs["measurement_ids"]))
                report["tracks"][t] = {"summed": len(want[t]),
                                       "removed": sorted(old - set(want[t])),
                                       "added": sorted(set(want[t]) - old)}
    tmp.rename(out)
    report["sha256"] = sha256_file(out)
    return report


def rolecheck(tables, average, fold_ids: set, config: dict) -> dict:
    """Fails (SystemExit) when train mode can read a fold row, when the Average sums a fold row,
    or when one batch or the Average of a training cell cannot be drawn."""
    from minicandi.dataset import OnionDataset, RoleError
    cfg = dict(config, average_h5=str(average))
    ds = OnionDataset(tables, "train", cfg, seed=0)
    probs = []
    readable = sorted(fold_ids & ds.allowed)
    if readable:
        probs.append(f"train mode can read {len(readable)} fold rows: {readable[:5]}")
    in_tracks = sorted(fold_ids & {m for v in ds.train_tracks.values() for m in v})
    if in_tracks:
        probs.append(f"fold rows in train_tracks: {in_tracks[:5]}")
    for m in sorted(fold_ids):
        try:
            ds.check_row(m)
            probs.append(f"{m}: check_row did not raise")
            break
        except RoleError:
            pass
    import h5py
    with h5py.File(average, "r") as f:
        summed = {m for t in f.keys() for m in _ids(f[t].attrs["measurement_ids"])}
    if summed & fold_ids:
        probs.append(f"the Average sums fold rows: {sorted(summed & fold_ids)[:5]}")
    batch = next(iter(ds))
    chrom = sorted(ds.n_bins)[0]
    for c in ds.train_cells:
        ds.average(c, chrom, 0, 1024)
    res = {"train_cells": len(ds.train_cells), "fold_rows": len(fold_ids),
           "allowed_rows": len(ds.allowed), "average_tracks": None,
           "batch_keys": sorted(batch) if isinstance(batch, dict) else type(batch).__name__,
           "problems": probs}
    with h5py.File(average, "r") as f:
        res["average_tracks"] = len(f.keys())
    if probs:
        print(json.dumps(res, indent=1))
        raise SystemExit("ROLECHECK FAILED")
    return res


# ---------------------------------------------------------------------------- cli
def _fold_args(p):
    p.add_argument("--holdout", required=True)
    p.add_argument("--kfold", required=True)
    p.add_argument("--fold", type=int, required=True, choices=range(0, N_FOLDS + 1))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("members")
    p.add_argument("--tables", required=True)
    p.add_argument("--holdout", required=True)
    p.add_argument("--dense-evalset", required=True)
    p.add_argument("--out", required=True)
    p = sub.add_parser("kfold")
    p.add_argument("--tables", required=True)
    p.add_argument("--holdout", required=True)
    p.add_argument("--out", required=True)
    for name in ("tables", "verify"):
        p = sub.add_parser(name)
        p.add_argument("--base", required=True)
        p.add_argument("--out", required=True)
        _fold_args(p)
    p = sub.add_parser("sparse-pf0")
    p.add_argument("--stored", required=True)
    p.add_argument("--tables", required=True, help="fold-0 tables (track names)")
    p.add_argument("--holdout", required=True)
    p.add_argument("--changes", required=True)
    p.add_argument("--dense-pf0", help="dense fold-0 eval set: its tables fields are copied")
    p.add_argument("--out")
    p = sub.add_parser("evalsets")
    p.add_argument("--tables", required=True)
    p.add_argument("--strata", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--members")
    p.add_argument("--pefold-out")
    p = sub.add_parser("average")
    p.add_argument("--reference", required=True)
    p.add_argument("--tables", required=True)
    p.add_argument("--out", required=True)
    p = sub.add_parser("rolecheck")
    p.add_argument("--tables", required=True)
    p.add_argument("--average", required=True)
    p.add_argument("--config", required=True, help="run.json; its `config` is used")
    _fold_args(p)
    x = ap.parse_args(argv)

    if x.cmd == "members":
        rows = read_tsv(Path(x.tables) / MEASUREMENTS)
        m = members(rows, read_holdout(x.holdout), json.loads(Path(x.dense_evalset).read_text()))
        Path(x.out).write_text(tsv_text(MEMBER_COLS, m))
        print(f"MEMBERS {len(m)} scored {sum(int(r['scored']) for r in m)}")
        return 0
    if x.cmd == "kfold":
        rows = read_tsv(Path(x.tables) / MEASUREMENTS)
        fold = {h["experiment"] for h in read_holdout(x.holdout)}
        k = kfold(rows, fold)
        Path(x.out).write_text(tsv_text(KFOLD_COLS, k))
        print(f"KFOLD {len(k)} pool {len(pool_experiments(rows))}")
        return 0
    if x.cmd in ("tables", "verify"):
        exps = val_experiments(read_holdout(x.holdout), read_tsv(x.kfold), x.fold)
        if x.cmd == "tables":
            bi = write_tables(x.base, x.out, exps, x.fold)
            print(f"BUILT {Path(x.out).name} lines_changed {bi['lines_changed']}")
            return 0
        probs = verify_tables(x.base, x.out, exps, x.fold)
        for p in probs:
            print(f"[pe_fold verify] {p}")
        print(("VERIFY FAILED " if probs else "VERIFIED ") + Path(x.out).name)
        return 1 if probs else 0
    if x.cmd == "sparse-pf0":
        fold = {h["experiment"] for h in read_holdout(x.holdout)}
        stored = json.loads(Path(x.stored).read_text())
        fields = json.loads(Path(x.dense_pf0).read_text()) if x.dense_pf0 else None
        if fields is not None and Path(fields["tables_dir"]).resolve() != Path(x.tables).resolve():
            raise SystemExit(f"{x.dense_pf0}: tables_dir {fields['tables_dir']} is not {x.tables}")
        ev, rows = sparse_pf0(stored, fold, fields)
        names = track_names(x.tables)
        for r, t in zip(rows, ev["imputation_targets"]):
            r["track"] = names[t["target"]]
        rows.sort(key=lambda r: r["track"])
        Path(x.changes).write_text(tsv_text(CHANGES_COLS, rows))
        if x.out:
            if fields is None:
                raise SystemExit("--out needs --dense-pf0")
            Path(x.out).write_text(json.dumps(ev, indent=1) + "\n")
        print(f"SPARSE_PF0 {len(rows)} changed "
              f"{sum(r['n_inputs_pf0'] != r['n_inputs_stored'] for r in rows)}")
        return 0
    if x.cmd == "evalsets":
        out = Path(x.out)
        if not out.exists():
            out.parent.mkdir(parents=True, exist_ok=True)
            subprocess.run([sys.executable, "-m", "tools.onion_eval.evalset", "build",
                            "--tables", str(x.tables), "--strata", x.strata, *EVALSET_ARGS,
                            "--out", str(out)], check=True)
        print(f"EVALSET {out} sha256 {sha256_file(out)}")
        if x.members:
            ev = pefold_evalset(json.loads(out.read_text()), read_tsv(x.members))
            Path(x.pefold_out).write_text(json.dumps(ev, indent=1) + "\n")
            print(f"PEFOLD_EVALSET {len(ev['imputation_targets'])} targets "
                  f"sha256 {sha256_file(x.pefold_out)}")
        return 0
    if x.cmd == "average":
        print(json.dumps(write_average(x.reference, x.tables, x.out), indent=1))
        return 0
    holdout = read_holdout(x.holdout)
    exps = val_experiments(holdout, read_tsv(x.kfold), x.fold)
    ids = {r["measurement_id"] for r in read_tsv(Path(x.tables) / MEASUREMENTS)
           if r["experiment"] in exps}
    cfg = json.loads(Path(x.config).read_text())
    print(json.dumps(rolecheck(x.tables, x.average, ids, cfg.get("config", cfg)), indent=1))
    print("ROLECHECK OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())
