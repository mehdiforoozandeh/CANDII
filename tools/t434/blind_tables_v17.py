#!/usr/bin/env python3
"""t434: blind tables whose input side is the complete dataset (tables eic_v1_7_acc34of34).

Why: cruxvault/results/t434/final/BLIND_TABLES_CHECK.md. The blind tables in use
(eic_v1_3_blind_t399_cap50M) carry the eic_v1_3 covariate vocabulary and, for 12 of the 44 input
tracks of the blind cells, counts built before the fragment-length ruling. This tool writes a NEW
tables directory and a NEW eval set file. It never writes into an existing directory or file.

    python tools/t434/blind_tables_v17.py build --old <old blind tables> --train <eic_v1_7 tables>
        --out <new tables dir> [--dry-run]
    python tools/t434/blind_tables_v17.py check --old <old blind tables> --new <new tables dir>
        [--train <eic_v1_7 tables>] [--expect-inputs 367 --expect-changed 91]
    python tools/t434/blind_tables_v17.py files --old <old blind tables> --new <new tables dir>
    python tools/t434/blind_tables_v17.py evalset --base <old evalset_blind.json>
        --old <old blind tables> --tables <new tables dir> --out <new evalset json>

`build`. measurements.tsv = every row of `--train` that is not marked blind (the training and
validation rows, verbatim: metadata, counts_path, sha256), then every blind row of `--old`,
verbatim (the 51 capped targets included). covariates.json = `--train`'s, so a categorical id is
the one the final models learned. ext.tsv = the `--train` row of a non-blind id, the `--old` row
of a blind id. Every other file of `--old` (pairs.tsv, withheld.tsv, missing.tsv, ...) is copied
unchanged: they describe the blind side, and the eval set carries its own targets and pairs.
Refused when a kept row names a control that is not in the new tables, or when a row holds a
categorical value that the old vocabulary knew and the new one does not. Also writes needed_counts.tsv: the input rows of the
blind cells (the rows a blind prediction reads), each with its counts path, its sha256 and
whether the file differs from the old tables' (those files must be brought to this cluster).
Standard library only; it reads no counts file.

`check`. Row by row, old against new: the input rows of the blind cells are the same ids
(`--expect-inputs`), their covariate fields are equal, the number whose counts differ is
`--expect-changed`, every blind row is byte-equal, and the vocabulary equals `--train`'s.

`files`. On the cluster that runs the blind pass: every input row whose counts file the old tables
have on this machine (the rows a blind pass has read) must have its new counts file here too.

`evalset`. The old blind eval set copied onto the new tables: `tables`, `tables_dir` and
`tables_sha256` replaced; regions, targets and pairs unchanged. Refused unless every measurement
id the eval set names is in the new tables, and every id that an entry of the blind split names
(target, input, pair member) has the same columns 1-39. The file also holds validation entries,
which no blind pass reads; an id only they name may differ (the complete dataset corrected its
metadata), and each such difference is listed in retarget_diff.tsv beside the new file.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import shutil
import sys
import time
from pathlib import Path

CATEGORICAL = ("pipeline", "pipeline_version", "lab", "platform", "antibody", "donor")
COV_FIELDS = ("depth_reads", "run_type", "read_length", "dedup", "mapq_threshold", "frag_len") + CATEGORICAL
TABLE_FILES = ("measurements.tsv", "pairs.tsv", "withheld.tsv", "covariates.json", "scorable.tsv",
               "missing.tsv")          # = tools/minicandi/dataset.py TABLE_FILES (tables_sha256)
OWN = ("measurements.tsv", "covariates.json", "ext.tsv", "build_info.json", "CHANGES.md",
       "needed_counts.tsv")


def read_tsv(p):
    with open(p, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(p, rows, cols):
    with open(p, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def tables_sha256(d) -> str:
    h = hashlib.sha256()
    for name in TABLE_FILES:
        p = Path(d) / name
        if p.is_file():
            h.update(name.encode() + b"\0" + p.read_bytes() + b"\0")
    return h.hexdigest()


def blind_cells(rows) -> set:
    return {r["cell"] for r in rows if r["in_eic"] == "blind" and r["cell"]}


def inputs(rows, cells) -> dict:
    """The rows a blind prediction can read as input: training and validation rows of a blind cell."""
    return {r["measurement_id"]: r for r in rows if r["in_eic"] in ("train", "val") and r["cell"] in cells}


def merge(old_dir: Path, train_dir: Path):
    old, train = read_tsv(old_dir / "measurements.tsv"), read_tsv(train_dir / "measurements.tsv")
    cols = list(old[0])
    if list(train[0]) != cols:
        raise SystemExit("measurements.tsv columns differ between --old and --train")
    blind = [r for r in old if r["in_eic"] == "blind"]
    kept = [r for r in train if r["in_eic"] != "blind"]
    rows = kept + blind
    ids = [r["measurement_id"] for r in rows]
    if len(set(ids)) != len(ids):
        raise SystemExit("a measurement id is both a blind row of --old and a non-blind row of --train")
    have = set(ids)
    bad = sorted({r["control_measurement_id"] for r in rows
                  if r.get("control_measurement_id") and r["control_measurement_id"] not in have})
    if bad:
        raise SystemExit(f"{len(bad)} control ids named by a kept row are not in the new tables: {bad[:5]}")
    # A value outside a vocabulary is id 0 (unknown). That is allowed where the old tables gave
    # id 0 too (e.g. an antibody only blind rows have); a value the old vocabulary knew and the
    # new one does not would be a silent change, and is refused.
    vocab = json.loads((train_dir / "covariates.json").read_text(encoding="utf-8"))["vocab"]
    vold = json.loads((old_dir / "covariates.json").read_text(encoding="utf-8"))["vocab"]
    out = sorted({(f, r[f]) for r in rows for f in CATEGORICAL
                  if r.get(f) and r[f] not in vocab.get(f, []) and r[f] in vold.get(f, [])})
    if out:
        raise SystemExit(f"{len(out)} categorical values the old vocabulary knew are outside the "
                         f"new vocabulary: {out[:5]}")
    return old, train, rows, cols


def needed(old, rows):
    cells = blind_cells(old)
    o, n = inputs(old, cells), inputs(rows, cells)
    return [{"measurement_id": m, "track": r["eic_track"], "counts_path": r["counts_path"],
             "sha256": r["sha256"],
             "changed": "new" if m not in o else ("1" if o[m]["sha256"] != r["sha256"] else "0")}
            for m, r in n.items()]


def build(a) -> int:
    old_dir, train_dir, out = Path(a.old), Path(a.train), Path(a.out)
    if out.exists() and not a.dry_run:
        raise SystemExit(f"{out} exists; a tables version is written once")
    if out.resolve() in (old_dir.resolve(), train_dir.resolve()):
        raise SystemExit("--out must be a new directory")
    old, train, rows, cols = merge(old_dir, train_dir)
    need = needed(old, rows)
    eo = {r["measurement_id"]: r for r in read_tsv(old_dir / "ext.tsv")}
    et = {r["measurement_id"]: r for r in read_tsv(train_dir / "ext.tsv")}
    ext = [(et if r["in_eic"] != "blind" else eo).get(r["measurement_id"]) for r in rows]
    ext = [e for e in ext if e]
    info = {"schema": 1, "tool": "tools/t434/blind_tables_v17.py", "task": "t434",
            "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "old_blind_tables": str(old_dir), "old_tables_sha256": tables_sha256(old_dir),
            "train_tables": str(train_dir), "train_tables_sha256": tables_sha256(train_dir),
            "rows": len(rows), "rows_from_train": len(rows) - sum(r["in_eic"] == "blind" for r in rows),
            "blind_rows_from_old": sum(r["in_eic"] == "blind" for r in rows),
            "old_non_blind_rows_dropped": len({r["measurement_id"] for r in old if r["in_eic"] != "blind"}
                                              - {r["measurement_id"] for r in rows}),
            "input_rows_of_blind_cells": len(need),
            "input_rows_with_other_counts": sum(x["changed"] == "1" for x in need),
            "input_rows_new": sum(x["changed"] == "new" for x in need),
            "copied_unchanged_from_old": sorted(p.name for p in old_dir.iterdir()
                                                if p.is_file() and p.name not in OWN)}
    print(json.dumps(info, indent=1))
    if a.dry_run:
        print("dry run: nothing written")
        return 0
    out.mkdir(parents=True)
    write_tsv(out / "measurements.tsv", rows, cols)
    shutil.copyfile(train_dir / "covariates.json", out / "covariates.json")
    write_tsv(out / "ext.tsv", ext, list(next(iter(et.values()))))
    for name in info["copied_unchanged_from_old"]:
        shutil.copyfile(old_dir / name, out / name)
    write_tsv(out / "needed_counts.tsv", need, list(need[0]))
    info["tables_sha256"] = tables_sha256(out)
    (out / "build_info.json").write_text(json.dumps(info, indent=1) + "\n", encoding="utf-8")
    (out / "CHANGES.md").write_text(
        f"# Tables {out.name}: the blind rows of `{old_dir.name}` on the training and validation "
        f"rows of `{train_dir.name}`\nBuilt by tools/t434/blind_tables_v17.py (build_info.json). "
        f"Never train on it.\n", encoding="utf-8")
    print(f"wrote {out} (tables_sha256 {info['tables_sha256']})")
    return 0


def check(a) -> int:
    old_dir, new_dir = Path(a.old), Path(a.new)
    old, new = read_tsv(old_dir / "measurements.tsv"), read_tsv(new_dir / "measurements.tsv")
    cells = blind_cells(old)
    o, n = inputs(old, cells), inputs(new, cells)
    common = set(o) & set(n)
    cov = sorted(m for m in common if any(o[m][f] != n[m][f] for f in COV_FIELDS))
    changed = sorted(m for m in common if o[m]["sha256"] != n[m]["sha256"])
    ob = {r["measurement_id"]: r for r in old if r["in_eic"] == "blind"}
    nb = {r["measurement_id"]: r for r in new if r["in_eic"] == "blind"}
    res = {"blind_cells": len(cells), "input_rows_old": len(o), "input_rows_new": len(n),
           "input_rows_common": len(common), "input_rows_covariates_differ": len(cov),
           "input_rows_counts_differ": len(changed),
           "input_tracks_counts_differ": len({n[m]["eic_track"] for m in changed}),
           "blind_rows_old": len(ob), "blind_rows_new": len(nb), "blind_rows_equal": ob == nb}
    ok = (len(o) == len(n) == len(common) and not cov and ob == nb)
    if a.expect_inputs is not None:
        ok = ok and len(n) == a.expect_inputs
    if a.expect_changed is not None:
        ok = ok and len(changed) == a.expect_changed
    if a.train:
        tv = json.loads((Path(a.train) / "covariates.json").read_text(encoding="utf-8"))["vocab"]
        nv = json.loads((new_dir / "covariates.json").read_text(encoding="utf-8"))["vocab"]
        res["vocabulary_equals_train"] = tv == nv
        ok = ok and tv == nv
    res["ok"] = bool(ok)
    print(json.dumps(res, indent=1))
    return 0 if ok else 1


def _path(cp: str) -> Path:
    return Path(cp.split(":", 1)[1] if cp.startswith(("h5:", "store:")) else cp)


def files(a) -> int:
    old, new = read_tsv(Path(a.old) / "measurements.tsv"), read_tsv(Path(a.new) / "measurements.tsv")
    cells = blind_cells(old)
    o, n = inputs(old, cells), inputs(new, cells)
    read = sorted(m for m in o if _path(o[m]["counts_path"]).is_file())
    miss = [m for m in read if m not in n or not _path(n[m]["counts_path"]).is_file()]
    print(json.dumps({"input_rows_with_an_old_file_here": len(read), "new_file_missing": len(miss),
                      "missing": miss, "missing_paths": [str(_path(n[m]["counts_path"])) for m in miss if m in n],
                      "ok": bool(read) and not miss}, indent=1))
    return 0 if read and not miss else 1


def _ids(x, known, found):
    if isinstance(x, dict):
        for k, v in x.items():
            _ids(k, known, found)
            _ids(v, known, found)
    elif isinstance(x, list):
        for v in x:
            _ids(v, known, found)
    elif isinstance(x, str) and x in known:
        found.add(x)


def evalset(a) -> int:
    base, old_dir, tables, out = Path(a.base), Path(a.old), Path(a.tables), Path(a.out)
    if out.exists():
        raise SystemExit(f"{out} exists; an eval set version is written once")
    if out.resolve().parent == base.resolve().parent:
        raise SystemExit("--out must be in a new folder, not beside the old eval set")
    ev = json.loads(base.read_text(encoding="utf-8"))
    if ev.get("tables_sha256") != tables_sha256(old_dir):
        raise SystemExit(f"{base} is not an eval set of {old_dir}")

    def head(d):
        with open(Path(d) / "measurements.tsv", encoding="utf-8") as f:
            return {ln.split("\t", 1)[0]: ln.rstrip("\n").split("\t")[:39] for ln in f}
    ho, hn = head(old_dir), head(tables)
    used = set()
    _ids({k: v for k, v in ev.items() if k not in ("tables", "tables_dir")}, set(ho), used)
    used.discard("measurement_id")
    gone = sorted(m for m in used if m not in hn)
    if gone:
        raise SystemExit(f"{len(gone)} of {len(used)} measurements the eval set names are missing "
                         f"from the new tables: {gone[:5]}")
    blind = set()          # every id an entry of the blind split names: targets, inputs, pairs
    for v in ev.values():
        if isinstance(v, list):
            _ids([x for x in v if isinstance(x, dict) and x.get("split") == "blind"], set(ho), blind)
    if not blind:
        raise SystemExit(f"{base} names no measurement in an entry of the blind split")
    diff = sorted(m for m in used if hn[m] != ho[m])
    bad = [m for m in diff if m in blind]
    if bad:
        raise SystemExit(f"{len(bad)} of {len(blind)} measurements that blind entries name differ "
                         f"in columns 1-39 in the new tables: {bad[:5]}")
    ev["tables"], ev["tables_dir"] = str(tables), str(tables)
    ev["tables_sha256"] = tables_sha256(tables)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(ev, indent=1) + "\n", encoding="utf-8")
    for name in ("scorable.tsv", "non_scorable_assays.tsv"):
        if (base.parent / name).is_file() and not (out.parent / name).exists():
            shutil.copyfile(base.parent / name, out.parent / name)
    with open(out.parent / "retarget_diff.tsv", "w", encoding="utf-8") as f:
        f.write("measurement_id\tcolumn_index\told\tnew\n")       # rows of validation entries only
        for m in diff:
            f.writelines(f"{m}\t{i + 1}\t{a}\t{b}\n" for i, (a, b) in enumerate(zip(ho[m], hn[m])) if a != b)
    print(f"wrote {out}: {len(used)} measurements named, all present; {len(blind)} named by blind "
          f"entries, all equal in columns 1-39; {len(diff)} named by validation entries only differ "
          f"(retarget_diff.tsv); tables_sha256 {ev['tables_sha256']}")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build")
    for k in ("old", "train", "out"):
        b.add_argument(f"--{k}", required=True)
    b.add_argument("--dry-run", action="store_true")
    c = sub.add_parser("check")
    c.add_argument("--old", required=True)
    c.add_argument("--new", required=True)
    c.add_argument("--train")
    c.add_argument("--expect-inputs", type=int)
    c.add_argument("--expect-changed", type=int)
    f = sub.add_parser("files")
    f.add_argument("--old", required=True)
    f.add_argument("--new", required=True)
    e = sub.add_parser("evalset")
    for k in ("base", "old", "tables", "out"):
        e.add_argument(f"--{k}", required=True)
    a = ap.parse_args(argv)
    return {"build": build, "check": check, "files": files, "evalset": evalset}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
