"""t403: patch_tables.py writes a tables version that replaces rebuilt rows and drops the rows
that have no rebuilt counterpart, and copies everything else byte for byte."""
from __future__ import annotations

import csv
import hashlib
import json
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
if str(REPO / "tools") not in sys.path:
    sys.path.insert(0, str(REPO / "tools"))

from minicandi import synth  # noqa: E402
from onion_data import patch_tables as PT  # noqa: E402


def _tsv(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


@pytest.fixture()
def env(tmp_path):
    base = synth.make_synthetic_tables(tmp_path / "onion")
    rows = _tsv(base / "measurements.tsv")
    pairs = _tsv(base / "pairs.tsv")
    # one replaced row and one dropped row, each a member of some pair
    members = [p["a"] for p in pairs] + [p["b"] for p in pairs]
    rep, drop = members[0], next(m for m in members if m != members[0])
    store = tmp_path / "store"
    old = next(r for r in rows if r["measurement_id"] == rep)
    meta = {**old, "depth_reads": "123", "run_type": "single-ended", "lab": "", "counts_path": "x",
            "sha256": "y"}
    (store / rep).mkdir(parents=True)
    (store / rep / "meta.json").write_text(json.dumps(meta))
    (store / rep / "provenance.json").write_text("{}")
    (store / rep / "counts.h5").write_bytes(b"rebuilt")
    (tmp_path / "ids").write_text(rep + "\n")
    (tmp_path / "drop").write_text(drop + "\n")
    return base, store, rep, drop, rows, pairs, tmp_path


def test_replaces_drops_and_copies_the_rest(env):
    base, store, rep, drop, rows, pairs, tmp = env
    out = tmp / "v_1"
    before = {f.name: f.read_bytes() for f in base.iterdir() if f.is_file()}
    assert PT.main(["--base", str(base), "--measurements", str(store), "--work", str(tmp / "w"),
                    "--ids", str(tmp / "ids"), "--drop", str(tmp / "drop"), "--out", str(out),
                    "--note", "test"]) == 0
    assert {f.name: f.read_bytes() for f in base.iterdir() if f.is_file()} == before  # frozen
    new = {r["measurement_id"]: r for r in _tsv(out / "measurements.tsv")}
    assert drop not in new and len(new) == len(rows) - 1
    old = next(r for r in rows if r["measurement_id"] == rep)
    r = new[rep]
    assert r["depth_reads"] == "123" and r["run_type"] == "single-ended"
    assert r["lab"] == old["lab"]                                   # filled from the base row
    assert r["counts_path"] == f"h5:{store / rep / 'counts.h5'}"
    assert r["sha256"] == hashlib.sha256(b"rebuilt").hexdigest()
    assert all(new[m] == x for m, x in ((x["measurement_id"], x) for x in rows)
               if m not in (rep, drop))
    left = _tsv(out / "pairs.tsv")
    assert not any(drop in (p["a"], p["b"]) for p in left)
    assert len(left) == len(pairs) - sum(drop in (p["a"], p["b"]) for p in pairs)
    for f in base.iterdir():
        if f.is_file() and f.name not in ("measurements.tsv", "pairs.tsv", "build_info.json",
                                          "CHANGES.md", "missing.tsv", "scorable.tsv"):
            assert (out / f.name).read_bytes() == f.read_bytes(), f.name
    info = json.loads((out / "build_info.json").read_text())
    assert info["replaced"] == [rep] and info["dropped"] == [drop]
    assert "depth_reads" in (out / "CHANGES.md").read_text()
    with pytest.raises(SystemExit, match="exists"):
        PT.main(["--base", str(base), "--measurements", str(store), "--work", str(tmp / "w"),
                 "--ids", str(tmp / "ids"), "--out", str(out), "--note", "again"])


def test_a_value_outside_the_vocabulary_stops_the_build(env):
    base, store, rep, drop, rows, pairs, tmp = env
    meta = json.loads((store / rep / "meta.json").read_text())
    meta["platform"] = "a platform no row has"
    (store / rep / "meta.json").write_text(json.dumps(meta))
    with pytest.raises(SystemExit, match="vocabulary"):
        PT.main(["--base", str(base), "--measurements", str(store), "--work", str(tmp / "w"),
                 "--ids", str(tmp / "ids"), "--out", str(tmp / "v_2"), "--note", "x"])
    assert not (tmp / "v_2").exists()
