"""t434: the Average's source set (`train_base`) is the same in every mode, and the role guard in
`OnionDataset.average` still raises on any row the dataset may not average over.

The blind pass reads an Average built in mode train, where a listed defective row is out of
`rows`. If the reading mode kept such a row, it would take it as the track's base view, and the
guard would fire on the row the builder legitimately summed (Nibi 30444134).
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[1]
for p in (REPO / "tools", REPO / "tests"):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

from minicandi.dataset import OnionDataset, RoleError, build_average_h5  # noqa: E402
from minicandi.synth import make_synthetic_tables  # noqa: E402
from onion_eval import defective as DF  # noqa: E402

CFG = {"context_bins": 1, "average_input": True, "dna": "off", "train_on_validation": True, "final_model": True}


def _ds(tables, mode, cfg):
    """The dataset of `mode`; mode blind needs its own config flag (gate G4)."""
    cfg = dict(cfg)
    if mode == "blind":
        cfg["allow_blind"] = True
    return OnionDataset(tables, mode, cfg)


def _rows(tables):
    with open(tables / "measurements.tsv", newline="") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        return rd.fieldnames, list(rd)


def _write(tables, cols, rows):
    with open(tables / "measurements.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


@pytest.fixture
def env(tmp_path, monkeypatch):
    """Synthetic tables, every row with a counts sha256, and the pooled base view of one
    validation track listed defective -- the shape of C25 H3K4me2 (experiment ENCSR806XIU)."""
    root = tmp_path / "t434"
    tables = make_synthetic_tables(root, n_cells=4, val_tracks=((0, "H3K4me3"),),
                                   blind_tracks=((1, "H3K4me3"),),
                                   chrom_bins={"chr1": 512, "chr2": 256})
    cols, rows = _rows(tables)
    for r in rows:
        r["sha256"] = "sha_" + r["measurement_id"]
    _write(tables, cols, rows)
    by_id = {r["measurement_id"]: r for r in rows}
    sick = next(r for r in rows if r["in_eic"] == "val" and not r["arm_knob"])
    listed = tmp_path / "defective_rows.tsv"
    with open(listed, "w", newline="") as fh:
        fh.write("measurement_id\teic_track\tsha256\treason\tsince\n")
        fh.write(f"{sick['measurement_id']}\t{sick['eic_track']}\t{sick['sha256']}\ttruncated\t"
                 f"2026-12-15\n")
    monkeypatch.setattr(DF, "PATH", listed)
    avg = build_average_h5(tables, root / "average.h5", dict(CFG))
    return {"tables": tables, "avg": avg, "sick": sick, "rows": by_id,
            "cfg": {**CFG, "average_h5": str(avg)}}


def _summed(avg, track):
    with h5py.File(avg, "r") as f:
        return [str(x) for x in np.atleast_1d(f[track].attrs["measurement_ids"])]


def test_the_builder_skips_the_defective_base_view(env):
    """The Average sums another view of the same experiment, not the listed row."""
    sick = env["sick"]
    summed = _summed(env["avg"], sick["assay"])
    assert sick["measurement_id"] not in summed
    swap = [m for m in summed if m.startswith(sick["experiment"] + ".")]
    assert len(swap) == 1 and swap[0] != sick["measurement_id"]


@pytest.mark.parametrize("mode", ["train", "val", "blind"])
def test_train_base_is_the_same_in_every_mode(env, mode):
    ds = _ds(env["tables"], mode, env["cfg"])
    sick = env["sick"]
    assert env["sick"]["measurement_id"] not in set(ds.train_base.values())
    assert ds.train_base[(sick["cell"], sick["assay"])] in _summed(env["avg"], sick["assay"])


@pytest.mark.parametrize("mode", ["val", "blind"])
def test_the_average_reads_without_a_role_error(env, mode):
    ds = _ds(env["tables"], mode, env["cfg"])
    out = ds.average(env["sick"]["cell"], "chr1", 0, 8)
    assert out.shape[0] == 8 and np.isfinite(out).all()


def test_a_foreign_row_still_raises(env, tmp_path):
    """A row of an experiment the track never holds is not a base view: the guard must fire."""
    sick = env["sick"]
    base = set(_ds(env["tables"], "blind", env["cfg"]).train_base.values())
    bad = next(m for m, r in env["rows"].items()
               if r["assay"] != sick["assay"] and m not in base)
    avg = tmp_path / "foreign.h5"
    with h5py.File(env["avg"], "r") as fi, h5py.File(avg, "w") as fo:
        for t, g in fi.items():
            go = fo.create_group(t)
            ids = [str(x) for x in np.atleast_1d(g.attrs["measurement_ids"])]
            if t == sick["assay"]:
                ids = ids + [bad]
            go.attrs["n_cells"] = g.attrs["n_cells"]
            go.attrs["measurement_ids"] = np.asarray(ids, dtype=h5py.string_dtype())
            for c in g:
                go.create_dataset(c, data=g[c][:])
    ds = _ds(env["tables"], "blind", {**env["cfg"], "average_h5": str(avg)})
    with pytest.raises(RoleError) as e:
        ds.average(sick["cell"], "chr1", 0, 8)
    assert bad in str(e.value)


def test_a_blind_row_of_a_summed_experiment_still_raises(env, tmp_path):
    """The fairness case. A blind row can share its experiment accession with a row the track
    expects but does not sum. Matching on the accession alone would admit it; the guard must not.
    """
    sick = env["sick"]
    blind = [m for m, r in env["rows"].items()
             if r["in_eic"] == "blind" and r["assay"] == sick["assay"]]
    assert blind, "the fixture must hold a blind row of this track"
    avg = tmp_path / "blind_row.h5"
    with h5py.File(env["avg"], "r") as fi, h5py.File(avg, "w") as fo:
        for t, g in fi.items():
            go = fo.create_group(t)
            ids = [str(x) for x in np.atleast_1d(g.attrs["measurement_ids"])]
            if t == sick["assay"]:
                ids = ids + [blind[0]]
            go.attrs["n_cells"] = g.attrs["n_cells"]
            go.attrs["measurement_ids"] = np.asarray(ids, dtype=h5py.string_dtype())
            for c in g:
                go.create_dataset(c, data=g[c][:])
    ds = _ds(env["tables"], "blind", {**env["cfg"], "average_h5": str(avg)})
    with pytest.raises(RoleError):
        ds.average(sick["cell"], "chr1", 0, 8)


def test_a_defective_row_of_a_summed_experiment_still_raises(env, tmp_path):
    """The case an accession-matching exemption would admit. The listed defective row shares its
    experiment with the view the track expects, so matching on the accession alone would let a
    known-corrupt file into the Average. The guard must fire on it.
    """
    sick = env["sick"]
    good = next(m for m in _summed(env["avg"], sick["assay"])
                if m.startswith(sick["experiment"] + "."))
    avg = tmp_path / "defective_row.h5"
    with h5py.File(env["avg"], "r") as fi, h5py.File(avg, "w") as fo:
        for t, g in fi.items():
            go = fo.create_group(t)
            ids = [str(x) for x in np.atleast_1d(g.attrs["measurement_ids"])]
            if t == sick["assay"]:
                ids = [sick["measurement_id"] if m == good else m for m in ids]
            go.attrs["n_cells"] = g.attrs["n_cells"]
            go.attrs["measurement_ids"] = np.asarray(ids, dtype=h5py.string_dtype())
            for c in g:
                go.create_dataset(c, data=g[c][:])
    ds = _ds(env["tables"], "blind", {**env["cfg"], "average_h5": str(avg)})
    with pytest.raises(RoleError) as e:
        ds.average(sick["cell"], "chr1", 0, 8)
    assert sick["measurement_id"] in str(e.value)
