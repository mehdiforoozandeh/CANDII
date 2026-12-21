"""t434 next: the ridge with no neighbor cell types (tools/t434/nn_ridge.py), on the synthetic
store of tests/test_t406_xcell_regress.py."""
import h5py
import numpy as np
import pytest

from tools.t406 import xcell_regress as XR
from tools.t434 import nn_ridge as NR

from tests.test_t406_xcell_regress import CHROMS, L, world  # noqa: F401  (fixture)

TARGET = {"track": "V1MA", "measurement_id": "V1_A", "cell": "V1", "assay": "A"}


def _fit(world, tmp_path, mode, drop=()):  # noqa: F811
    d, _ = world
    rows = NR.fit_target(mode, TARGET, d / "measurements.tsv", d / "average.h5", CHROMS,
                         tmp_path / mode, drop=drop)
    with h5py.File(tmp_path / mode / "pred/same_cell_average/counts/V1MA.h5", "r") as f:
        mu = {c: f["mu"][c][:] for c in CHROMS}
    return rows, mu


def test_patches_are_restored(world, tmp_path):  # noqa: F811
    before = (XR.rank_cells, XR.fit_cells, dict(XR.MODELS), list(XR.FIT_COLS), XR.N_NEAREST,
              XR.Store.members, XR.Store.average)
    _fit(world, tmp_path, "all", drop=("C10_A",))
    after = (XR.rank_cells, XR.fit_cells, dict(XR.MODELS), list(XR.FIT_COLS), XR.N_NEAREST,
             XR.Store.members, XR.Store.average)
    assert before == after


def test_no_similarity_and_no_nearest_predictor(world, tmp_path, monkeypatch):  # noqa: F811
    def boom(*a, **k):
        raise AssertionError("a similarity was computed")
    monkeypatch.setattr(XR, "similarity", boom)
    for mode in ("top5", "all"):
        rows, mu = _fit(world, tmp_path, mode)
        fit = [r for r in rows if r["role"] == "fit"]
        assert all(r["k_eff"] == 0 and r["nearest_cells"] == "" for r in rows)
        assert all(r["similarity"] is None for r in fit)
        assert all(np.isfinite(mu[c]).all() and (mu[c] >= 0).all() and mu[c].shape == (L,)
                   for c in CHROMS)


def test_fit_cell_rules(world, tmp_path):  # noqa: F811
    """V1 keeps X and Y. Ten other cell types have A: nine with X only, C10 with Y only (one
    shared assay each), so the order is the cell id. top5 takes the first 5, all takes the 10."""
    top, _ = _fit(world, tmp_path, "top5")
    every, _ = _fit(world, tmp_path, "all")
    cells = lambda rows: [r["cell"] for r in rows if r["role"] == "fit"]  # noqa: E731
    assert cells(top) == ["C01", "C02", "C03", "C04", "C05"]
    assert cells(every) == [f"C{i:02d}" for i in range(1, 11)]
    assert "V1" not in cells(every)


def test_target_and_dropped_library_are_never_read(world, tmp_path):  # noqa: F811
    rows, _ = _fit(world, tmp_path, "all", drop=("C10_A",))
    assert "C10" not in [r["cell"] for r in rows if r["role"] == "fit"]
    with NR.patched("all", drop=("C10_A",)) as xr:
        s = xr.Store(world[0] / "measurements.tsv", world[0] / "average.h5", CHROMS)
        assert "C10" not in s.members("A")
        a = s.average("A", "chr1", {"V1"})
        want = np.mean([s.counts(m, "chr1") for c, m in s.members("A").items() if c != "V1"], axis=0)
        assert np.allclose(a, want) and "V1_A" not in s.reads and "C10_A" not in s.reads


def test_shipped_mode_needs_the_ontology(world, tmp_path):  # noqa: F811
    with pytest.raises(SystemExit):
        _fit(world, tmp_path, "shipped")
