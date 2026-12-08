"""t406 chunk CT: a tables version without the ChIP controls that the PI ruled out of training.

PI ruling (2026-12-08, DECISIONS.md): miniCANDI trains only on ChIP controls that an EIC experiment
cites. A control experiment (rows with `assay_class` = control) is dropped, with every row of it
(all units, views and arms), when
  (1) no row of it has a `cell` (the dataset would group such rows under the empty cell ""), or
  (2) no row of the tables names any of its measurements in `control_measurement_id`.

    python -m tools.t406.filter_controls build --base <tables> --out <new tables> [--dropped-tsv <tsv>]
    python -m tools.t406.filter_controls verify --base <tables> --out <new tables>
    python -m tools.t406.filter_controls average --reference <average.h5> --tables <new tables> \\
        --out <new.h5>
    python -m tools.t406.filter_controls rolecheck --tables <new tables> --average <h5> \\
        --old-average <h5> --config <run.json>

`build` (standard library only) writes `--out` once (it must not exist):
  * measurements.tsv  without the dropped rows. A kept row whose `control_measurement_id` names a
                      dropped row gets it cleared (the control is gone; the scorer then uses the
                      predicted control). A kept row whose `parent_measurement_id` or
                      `reads_subset_of` names a dropped row stops the build.
  * every other .tsv  without each line whose `measurement_id`, `a` or `b` is a dropped id, or
                      whose `experiment` is a dropped experiment (missing.tsv lists unbuilt ids).
  * every other file  a byte copy (covariates.json too: its vocabulary sets model shapes).
  * build_info.json   base, base files' sha256, the rule, dropped experiments and ids, cleared
                      citations, lines removed, and the sha256 of every data file.
  * CHANGES.md        the rule, the dropped experiments with reasons and ids, rows per
                      assay_class before and after, and the sha256 of every other file.
`verify` rebuilds into a temporary folder and asserts every file equals `--out` byte for byte
(build_info.json up to `created_utc`, CHANGES.md up to the build_info.json hash line).

`average` (h5py, numpy, minicandi) writes the Average of the new tables by the rule of
`minicandi.dataset.build_average_h5`: per track the training base views of
`OnionDataset(tables, "train").train_base` in sorted (cell, track) order. A track whose summed set
in `--reference` equals the new set is copied (h5py group copy); a track whose set lost only
dropped ids is summed again over the new set (float64 then float32, `patch_average.track_sums`)
with `n_cells` and `measurement_ids` of the new set; any other difference raises.

`rolecheck` builds `OnionDataset(tables, "train", config)` with `average_h5` = `--average`, draws
one batch, and calls `average` for every training cell; then shows that `--old-average` raises
`RoleError` on the new tables (the failure this version removes).
"""
from __future__ import annotations

import argparse
import collections
import csv
import hashlib
import io
import json
import os
import shutil
import sys
import tempfile
import time
from pathlib import Path

TOOLS = Path(__file__).resolve().parents[1]
if str(TOOLS) not in sys.path:
    sys.path.insert(0, str(TOOLS))

MEASUREMENTS = "measurements.tsv"
BUILD_INFO = "build_info.json"
CHANGES = "CHANGES.md"
CONTROL_CLASS = "control"
ID_COLUMNS = ("measurement_id", "a", "b")
LINK_COLUMNS = ("parent_measurement_id", "reads_subset_of")
RULE = ("PI ruling 2026-12-08 (t406): miniCANDI trains only on ChIP controls that an EIC "
        "experiment cites. A control experiment is dropped, with all its rows (units, views, "
        "arms), when (1) no row of it has a cell, or (2) no row's control_measurement_id names "
        "any of its measurements.")
DROPPED_COLS = ["measurement_id", "experiment", "cell", "in_eic", "reason", "n_citing_rows"]


# ---------------------------------------------------------------------------- io
def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def sha256_file(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read_tsv_text(text: str) -> tuple[list, list]:
    rd = csv.DictReader(io.StringIO(text), delimiter="\t")
    return list(rd.fieldnames or ()), list(rd)


def tsv_text(columns, rows) -> str:
    buf = io.StringIO()
    w = csv.DictWriter(buf, columns, delimiter="\t", lineterminator="\n", extrasaction="raise")
    w.writeheader()
    w.writerows(rows)
    return buf.getvalue()


# ---------------------------------------------------------------------------- rule
def controls_to_drop(rows: list[dict]) -> dict:
    """{control experiment: reason} by the module rule."""
    exps = collections.defaultdict(list)
    for r in rows:
        if r["assay_class"] == CONTROL_CLASS:
            exps[r["experiment"]].append(r)
    exp_of = {r["measurement_id"]: r["experiment"] for r in rows}
    cited = {exp_of.get(c, c.split(".")[0]) for c in
             ((r.get("control_measurement_id") or "").strip() for r in rows) if c}
    out = {}
    for e, rs in sorted(exps.items()):
        why = []
        if not any((r.get("cell") or "").strip() for r in rs):
            why.append("no cell")
        if e not in cited:
            why.append("cited by no row")
        if why:
            out[e] = "; ".join(why)
    return out


def plan(rows: list[dict]) -> dict:
    """The drop plan: experiments, ids, cleared citations, and the per-id table."""
    drop_exp = controls_to_drop(rows)
    dropped = [r for r in rows if r["experiment"] in drop_exp]
    ids = {r["measurement_id"] for r in dropped}
    citing = collections.Counter((r.get("control_measurement_id") or "").strip() for r in rows
                                 if r["measurement_id"] not in ids)
    cleared = sorted(r["measurement_id"] for r in rows if r["measurement_id"] not in ids
                     and (r.get("control_measurement_id") or "").strip() in ids)
    bad = [(r["measurement_id"], c, r[c]) for r in rows if r["measurement_id"] not in ids
           for c in LINK_COLUMNS if (r.get(c) or "").strip() in ids]
    if bad:
        raise SystemExit(f"kept rows link to dropped rows: {bad[:10]}")
    table = [{"measurement_id": r["measurement_id"], "experiment": r["experiment"],
              "cell": r.get("cell", ""), "in_eic": r.get("in_eic", ""),
              "reason": drop_exp[r["experiment"]],
              "n_citing_rows": citing.get(r["measurement_id"], 0)} for r in dropped]
    return {"experiments": drop_exp, "ids": ids, "cleared": cleared, "table": table}


def class_counts(rows) -> dict:
    return dict(sorted(collections.Counter(r["assay_class"] for r in rows).items()))


# ---------------------------------------------------------------------------- build
def filtered_texts(base: Path) -> tuple[dict, dict]:
    """({file name: new text} of every changed file, info) for tables dir `base`."""
    cols, rows = read_tsv_text((base / MEASUREMENTS).read_text())
    p = plan(rows)
    ids, exps = p["ids"], set(p["experiments"])
    kept = []
    for r in rows:
        if r["measurement_id"] in ids:
            continue
        if (r.get("control_measurement_id") or "").strip() in ids:
            r = dict(r, control_measurement_id="")
        kept.append(r)
    texts = {MEASUREMENTS: tsv_text(cols, kept)}
    removed = {MEASUREMENTS: len(rows) - len(kept)}
    for f in sorted(base.iterdir()):
        if not f.is_file() or f.suffix != ".tsv" or f.name == MEASUREMENTS:
            continue
        c, rs = read_tsv_text(f.read_text())
        keep = [r for r in rs if not (any(r.get(k) in ids for k in ID_COLUMNS if k in c)
                                      or ("experiment" in c and r.get("experiment") in exps))]
        if len(keep) != len(rs):
            removed[f.name] = len(rs) - len(keep)
            texts[f.name] = tsv_text(c, keep)
    info = {"plan": p, "removed": removed, "before": class_counts(rows),
            "after": class_counts(kept), "n_rows": len(kept)}
    return texts, info


def write_tables(base, out, created_utc=None) -> dict:
    base, out = Path(base), Path(out)
    if out.exists():
        raise SystemExit(f"{out} exists; a tables version is written once")
    texts, info = filtered_texts(base)
    p = info["plan"]
    tmp = out.with_name(out.name + ".tmp")
    tmp.mkdir(parents=True)
    for f in sorted(base.iterdir()):
        if f.is_file() and f.name not in texts and f.name not in (CHANGES, BUILD_INFO):
            shutil.copy2(f, tmp / f.name)
    for name, text in texts.items():
        (tmp / name).write_text(text)
    files = {f.name: sha256_file(f) for f in sorted(tmp.iterdir())}
    base_files = {f.name: sha256_file(f) for f in sorted(base.iterdir()) if f.is_file()}
    bi = {"schema": 1, "tool": "tools/t406/filter_controls.py", "task": "t406",
          "created_utc": created_utc or time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
          "base_tables": str(base), "base_files_sha256": base_files, "rule": RULE,
          "dropped_experiments": p["experiments"], "dropped": sorted(p["ids"]),
          "cleared_control_measurement_id": p["cleared"], "lines_removed": info["removed"],
          "rows_per_class_before": info["before"], "rows_per_class_after": info["after"],
          "files_sha256": files}
    (tmp / BUILD_INFO).write_text(json.dumps(bi, indent=1) + "\n")
    (tmp / CHANGES).write_text(changes_md(out.name, base, info, tmp))
    os.replace(tmp, out)
    return info


def changes_md(name, base, info, folder: Path) -> str:
    p = info["plan"]
    by_exp = collections.defaultdict(list)
    for r in p["table"]:
        by_exp[r["experiment"]].append(r)
    cited_by = collections.Counter()
    for r in p["table"]:
        cited_by[r["experiment"]] += int(r["n_citing_rows"])
    L = [f"# Tables {name}: {Path(base).name} without {len(p['experiments'])} control "
         f"experiments ({len(p['ids'])} rows) (t406 CT)", "", RULE, "",
         f"Base: `{base}` (frozen, left untouched). Every file not named under 'Lines removed' is "
         "a byte copy, except build_info.json and this file.", "",
         f"Dropped control experiments ({len(p['experiments'])}):", ""]
    for e, why in p["experiments"].items():
        rs = by_exp[e]
        cell = rs[0]["cell"] or "none"
        L.append(f"- `{e}` (cell {cell}; {why}; {len(rs)} rows; cited by {cited_by[e]} kept "
                 f"rows): " + ", ".join(f"`{r['measurement_id']}`" for r in rs))
    L += ["", f"Kept rows whose `control_measurement_id` named a dropped control and is now empty: "
          f"{len(p['cleared'])} (listed in build_info.json `cleared_control_measurement_id`).", "",
          "Rows per assay_class (before -> after):", "",
          "| assay_class | before | after | dropped |", "|---|---|---|---|"]
    for c in sorted(set(info["before"]) | set(info["after"])):
        b, a = info["before"].get(c, 0), info["after"].get(c, 0)
        L.append(f"| {c} | {b} | {a} | {b - a} |")
    tb, ta = sum(info["before"].values()), sum(info["after"].values())
    L += [f"| all | {tb} | {ta} | {tb - ta} |", "",
          "Lines removed: " + ", ".join(f"{k} {v}" for k, v in sorted(info["removed"].items())),
          "", "sha256 of every other file:", ""]
    L += [f"- `{f.name}` {sha256_file(f)}" for f in sorted(folder.iterdir()) if f.name != CHANGES]
    return "\n".join(L) + "\n"


def verify(base, out) -> list:
    """Problems (empty = `out` is exactly what `build` writes from `base` now)."""
    out = Path(out)
    bi = json.loads((out / BUILD_INFO).read_text())
    probs = [f"{f}: sha256 differs from build_info" for f, h in bi["files_sha256"].items()
             if sha256_file(out / f) != h]
    with tempfile.TemporaryDirectory() as td:
        new = Path(td) / out.name
        write_tables(base, new, created_utc=bi["created_utc"])
        names = sorted(f.name for f in new.iterdir())
        if names != sorted(f.name for f in out.iterdir()):
            probs.append(f"file sets differ: {names}")
        for n in names:
            a = (new / n).read_bytes()
            b = (out / n).read_bytes() if (out / n).exists() else b""
            if a != b:
                probs.append(f"{n}: differs from a rebuild")
    return probs


# ---------------------------------------------------------------------------- average
class _Group:
    """A reference h5 group with another summed set (for `patch_average.track_sums`)."""

    def __init__(self, g, mids):
        self._g, self.attrs = g, {"measurement_ids": list(mids)}

    def keys(self):
        return self._g.keys()

    def __getitem__(self, k):
        return self._g[k]


def average_sets(tables) -> dict:
    """{track: summed ids} by `build_average_h5`'s rule."""
    from minicandi.dataset import OnionDataset
    ds = OnionDataset(tables, "train", {"context_bins": 1, "dna": "off"})
    per = {}
    for (c, a), m in sorted(ds.train_base.items()):
        if ds.rows[m]["depth_reads"]:
            per.setdefault(a, []).append(m)
    return per


def write_average(reference, tables, out) -> dict:
    import h5py
    import numpy as np
    from minicandi.dataset import read_tsv
    from onion_data.patch_average import track_sums
    rows = {r["measurement_id"]: r for r in read_tsv(Path(tables) / MEASUREMENTS)}
    want = average_sets(tables)
    out = Path(out)
    if out.exists():
        raise SystemExit(f"{out} exists")
    report = {}
    tmp = out.with_name(out.name + ".part")
    with h5py.File(reference, "r") as fr, h5py.File(tmp, "w") as fo:
        if sorted(fr.keys()) != sorted(want):
            raise SystemExit(f"tracks differ: reference {sorted(fr.keys())}, new {sorted(want)}")
        for k, v in fr.attrs.items():
            fo.attrs[k] = v
        fo.attrs["filtered_from"] = str(reference)
        fo.attrs["filtered_tables"] = str(tables)
        for t in fr.keys():
            old = [x.decode() if isinstance(x, bytes) else str(x)
                   for x in np.atleast_1d(fr[t].attrs["measurement_ids"])]
            new = want[t]
            if set(old) == set(new):
                fr.copy(fr[t], fo, name=t)
                report[t] = {"copied": len(new)}
                continue
            if not set(new) < set(old) or any(m in rows for m in set(old) - set(new)):
                raise SystemExit(f"{t}: summed set changed beyond dropped rows: "
                                 f"old {sorted(old)}, new {sorted(new)}")
            g = fo.create_group(t)
            for k, v in fr[t].attrs.items():
                g.attrs[k] = v
            g.attrs["n_cells"] = len(new)
            g.attrs["measurement_ids"] = np.asarray(new, dtype=h5py.string_dtype())
            n_changed = 0
            for chrom, a in track_sums(_Group(fr[t], new), rows):
                ref = fr[t][chrom]
                n_changed += int(np.count_nonzero(a != ref[:]))
                g.create_dataset(chrom, data=a, chunks=ref.chunks, compression=ref.compression,
                                 compression_opts=ref.compression_opts, shuffle=ref.shuffle)
            report[t] = {"summed": len(new), "removed": sorted(set(old) - set(new)),
                         "bins_changed": n_changed}
        fo.attrs["filtered_tracks"] = np.asarray(
            sorted(t for t, v in report.items() if "summed" in v), dtype=h5py.string_dtype())
    tmp.rename(out)
    return report


def rolecheck(tables, average, old_average, config) -> dict:
    from minicandi.dataset import OnionDataset, RoleError
    cfg = dict(config, average_h5=str(average))
    ds = OnionDataset(tables, "train", cfg, seed=0)
    batch = next(iter(ds))
    chrom = sorted(ds.n_bins)[0]
    for c in ds.train_cells:
        ds.average(c, chrom, 0, 1024)
    res = {"train_cells": len(ds.train_cells), "empty_cell": "" in ds.train_cells,
           "batch_keys": sorted(batch) if isinstance(batch, dict) else type(batch).__name__}
    old = OnionDataset(tables, "train", dict(cfg, average_h5=str(old_average)), seed=0)
    try:
        old.average(old.train_cells[0], chrom, 0, 1024)
        res["old_average"] = "no RoleError"
    except RoleError as e:
        res["old_average"] = f"RoleError: {e}"
    return res


# ---------------------------------------------------------------------------- cli
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build")
    b.add_argument("--base", required=True)
    b.add_argument("--out", required=True)
    b.add_argument("--dropped-tsv")
    v = sub.add_parser("verify")
    v.add_argument("--base", required=True)
    v.add_argument("--out", required=True)
    a = sub.add_parser("average")
    a.add_argument("--reference", required=True)
    a.add_argument("--tables", required=True)
    a.add_argument("--out", required=True)
    r = sub.add_parser("rolecheck")
    r.add_argument("--tables", required=True)
    r.add_argument("--average", required=True)
    r.add_argument("--old-average", required=True)
    r.add_argument("--config", required=True, help="run.json; its `config` is used")
    x = ap.parse_args(argv)
    if x.cmd == "build":
        info = write_tables(x.base, x.out)
        if x.dropped_tsv:
            Path(x.dropped_tsv).write_text(tsv_text(DROPPED_COLS, info["plan"]["table"]))
        print(f"[filter_controls] {x.out}: dropped {len(info['plan']['ids'])} rows of "
              f"{len(info['plan']['experiments'])} control experiments; removed {info['removed']}")
        print(f"BUILT {Path(x.out).name} {info['n_rows']}")
        return 0
    if x.cmd == "verify":
        probs = verify(x.base, x.out)
        for p in probs:
            print(f"[filter_controls] {p}")
        if probs:
            return 1
        n = len(read_tsv_text((Path(x.out) / MEASUREMENTS).read_text())[1])
        print(f"BUILT {Path(x.out).name} {n}")
        return 0
    if x.cmd == "average":
        print(json.dumps(write_average(x.reference, x.tables, x.out), indent=1))
        return 0
    cfg = json.loads(Path(x.config).read_text())
    print(json.dumps(rolecheck(x.tables, x.average, x.old_average, cfg.get("config", cfg)),
                     indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
