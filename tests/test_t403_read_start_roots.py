"""t403: `read_start_store` as a list of roots. A tables version that rebuilt a row names a counts
file with a new sha256; its read starts sit in a sibling root. Each row reads the root whose
starts.h5 gate was run against the row's own counts sha256, whatever the order of the roots."""
from __future__ import annotations

import csv
import json
import shutil
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[1]
for p in (REPO / "tools", REPO / "tests"):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

from test_t392_dataset import STORE_FILES, _write_starts, env  # noqa: E402,F401


def _prov(d: Path, counts_sha: str, starts_tag: str) -> None:
    d.joinpath("provenance.json").write_text(json.dumps({"outputs": {"starts.h5": {
        "sha256": starts_tag, "gate": {"reference_sha256": counts_sha, "result": "pass"}}}}))


@pytest.fixture()
def two(env, tmp_path):
    """Tables with a sha256 per row; the old root holds every row, the new root one rebuilt row
    (doubled starts) gated against the rebuilt counts sha."""
    tables = tmp_path / "tables"
    shutil.copytree(env["tables"], tables)
    with open(tables / "measurements.tsv", newline="") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        cols, rows = rd.fieldnames, list(rd)
    target = next(r["measurement_id"] for r in rows if r["assay"] == "H3K27ac")
    for r in rows:
        r["sha256"] = "rebuilt" if r["measurement_id"] == target else "old-" + r["measurement_id"]
    with open(tables / "measurements.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    old = tmp_path / "store"
    shutil.copytree(env["store"], old)
    for r in rows:
        m = r["measurement_id"]
        _prov(old / m, "old-" + m, "s-old-" + m)
    new = tmp_path / "store_t403"
    for which, arr in env["starts"][target].items():
        _write_starts(new / target / STORE_FILES[which], {c: 2 * v for c, v in arr.items()},
                      target, 1.0)
    _prov(new / target, "rebuilt", "s-new")
    return tables, old, new, target, rows


def _ds(env, tables, store):
    from minicandi.rs_dataset import ReadStartDataset
    cfg = {**env["cfg"], "read_start_store": store,
           "genome_dir": str(env["tables"].parent.parent / "genome")}
    cfg.pop("read_start_average_h5")
    return ReadStartDataset(tables, "train", cfg, 0)


@pytest.mark.parametrize("order", ["new_first", "old_first"])
def test_each_row_reads_the_root_gated_against_its_own_counts(env, two, order):
    tables, old, new, target, rows = two
    roots = [str(new), str(old)] if order == "new_first" else [str(old), str(new)]
    ds = _ds(env, tables, roots)
    assert ds.rs_dir(target) == new / target
    want = 2 * env["starts"][target]["counts"]["chr1"][:16]
    assert np.array_equal(ds.read_strands(target, "chr1", 0, 16), want)
    other = next(r["measurement_id"] for r in rows if r["measurement_id"] != target)
    assert ds.rs_dir(other) == old / other
    assert np.array_equal(ds.read_strands(other, "chr1", 0, 16),
                          env["starts"][other]["counts"]["chr1"][:16])


def test_one_root_is_read_with_no_check_and_a_row_no_root_matches_raises(env, two):
    tables, old, new, target, rows = two
    ds = _ds(env, tables, str(old))                 # one root: as before, no provenance read
    assert ds.rs_dir(target) == old / target
    ds = _ds(env, tables, [str(old)])
    assert ds.rs_dir(target) == old / target        # a one-item list behaves the same
    ds = _ds(env, tables, [str(old), str(old)])
    with pytest.raises(ValueError, match="no read-start root"):
        ds.rs_dir(target)                            # the rebuilt row is in no root


def test_the_average_builder_and_train_staging_follow_the_resolver(env, two, tmp_path):
    from minicandi.rs_dataset import build_average_h5
    from minicandi.train import stage_read_starts
    tables, old, new, target, rows = two
    merged = tmp_path / "merged"
    shutil.copytree(old, merged)
    shutil.rmtree(merged / target)
    shutil.copytree(new / target, merged / target)
    a = build_average_h5(env["ref_avg"], [str(new), str(old)], tables, tmp_path / "a.h5")
    b = build_average_h5(env["ref_avg"], str(merged), tables, tmp_path / "b.h5")
    with h5py.File(a, "r") as fa, h5py.File(b, "r") as fb:
        assert sorted(fa) == sorted(fb)
        for t in fa:
            for c in fa[t]:
                assert np.array_equal(fa[t][c][:], fb[t][c][:])
    ds = _ds(env, tables, [str(new), str(old)])
    info = stage_read_starts(ds, tmp_path / "stage")
    assert info["skipped"] is None
    staged = tmp_path / "stage" / "read_starts" / target / STORE_FILES["counts"]
    assert staged.read_bytes() == (new / target / STORE_FILES["counts"]).read_bytes()
    assert ds.rs_dir(target) == tmp_path / "stage" / "read_starts" / target
