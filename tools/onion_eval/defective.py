"""The store rows that scoring leaves out until they are rebuilt (crux t403; stdlib only).

`defective_rows.tsv` beside this file is the one versioned list (columns measurement_id,
eic_track, sha256, reason, since). A row names a defective FILE: the measurement id together with
the counts.h5 sha256 that a tables dir records for it (`measurements.tsv` column `sha256`). One id
may have several rows, one per hash (the overlap and extension stores count the same reads into
different files). A rebuilt row keeps its id and gets a new hash, so it is never dropped.

`score.py` drops every job that reads a listed file in the eval set's tables (an imputation or
control target whose target or an input is listed, a correction or replicate pair with a listed
member) and records what it dropped in scores.json `dropped_defective`. `eic_val_compare.py`
leaves out every EIC track whose pooled base row (`<experiment>.pooled.uniform.base`) is listed:
by hash with `--tables`, by track without it. Delete the lines, or the file, to stop dropping. A
missing file drops nothing.

This module imports no numpy, so `eic_val_compare.py table` stays numpy-free.
"""
from __future__ import annotations

import csv
import hashlib
from pathlib import Path

#: the list; tests point it at a file of their own
PATH = Path(__file__).resolve().with_name("defective_rows.tsv")
COLUMNS = ("measurement_id", "eic_track", "sha256", "reason", "since")
#: the row that defines an EIC track (the imputation target of its validation track)
POOLED_BASE = ".pooled.uniform.base"


def _path(path):
    return Path(path) if path is not None else PATH


def load(path=None) -> list[dict]:
    """The listed rows ({measurement_id, eic_track, sha256, reason, since}, stripped). A missing
    file gives []; a file with other columns, or a row with no sha256, raises."""
    p = _path(path)
    if not p.is_file():
        return []
    with open(p, newline="", encoding="utf-8") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        if tuple(rd.fieldnames or ()) != COLUMNS:
            raise ValueError(f"{p}: columns {rd.fieldnames}, want {list(COLUMNS)}")
        rows = [{k: (r[k] or "").strip() for k in COLUMNS} for r in rd]
    rows = [r for r in rows if r["measurement_id"]]
    bad = [r["measurement_id"] for r in rows if not r["sha256"]]
    if bad:
        raise ValueError(f"{p}: rows with no sha256: {bad[:3]}")
    return rows


def listed_hashes(rows) -> dict[str, set]:
    """{measurement id: {listed sha256}}."""
    out: dict = {}
    for r in rows:
        out.setdefault(r["measurement_id"], set()).add(r["sha256"])
    return out


def defective_ids(rows, sha_of: dict) -> set:
    """The listed ids whose file in a tables dir is a listed one. `sha_of`: {measurement id:
    sha256 recorded by that tables dir's measurements.tsv}."""
    return {m for m, h in listed_hashes(rows).items() if sha_of.get(m) in h}


def table_hashes(tables) -> dict:
    """{measurement id: sha256} of `<tables>/measurements.tsv`."""
    with open(Path(tables) / "measurements.tsv", newline="", encoding="utf-8") as fh:
        return {r["measurement_id"]: (r.get("sha256") or "").strip()
                for r in csv.DictReader(fh, delimiter="\t")}


def dropped_tracks(rows, sha_of=None) -> set:
    """EIC tracks to leave out: those whose pooled base row is listed. With `sha_of` (a tables
    dir's hashes), only when that dir's file of the row is a listed one; without it, by track."""
    pooled = [r for r in rows if r["measurement_id"].endswith(POOLED_BASE) and r["eic_track"]]
    if sha_of is None:
        return {r["eic_track"] for r in pooled}
    return {r["eic_track"] for r in pooled if sha_of.get(r["measurement_id"]) == r["sha256"]}


def sha256(path=None):
    """sha256 of the list file, or None when it is missing."""
    p = _path(path)
    return hashlib.sha256(p.read_bytes()).hexdigest() if p.is_file() else None
