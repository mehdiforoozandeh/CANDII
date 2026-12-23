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


def test_low_rank_code_finds_the_planted_partner_without_the_target(world, tmp_path, monkeypatch):  # noqa: F811
    """V1 shares its X pattern with C01, and C01 shares its A pattern with V1. The cell code is
    computed from X and Y alone, so it must weight C01 and beat the plain cross-cell mean on A."""
    import json
    d, data = world

    def boom(*a, **k):
        raise AssertionError("a similarity was computed")
    monkeypatch.setattr(XR, "similarity", boom)
    out = {}
    for mode in ("all", "lowrank"):
        NR.fit_target(mode, TARGET, d / "measurements.tsv", d / "average.h5", CHROMS,
                      tmp_path / f"lr_{mode}", rank=6)
        with h5py.File(tmp_path / f"lr_{mode}" / "pred/average_only/counts/V1MA.h5", "r") as f:
            out[mode] = np.concatenate([f["mu"][c][:] for c in CHROMS])
    truth = np.concatenate([data["V1_A"][0][c] for c in CHROMS]).astype(float)
    r = {m: np.corrcoef(np.log1p(v), np.log1p(truth))[0, 1] for m, v in out.items()}
    assert r["lowrank"] > r["all"] + 0.1, r
    code = json.loads((tmp_path / "lr_lowrank" / "code" / "V1MA.json").read_text())["cells"]["V1"]
    w = code["weights"]
    assert max(w, key=w.get) == "C01" and "V1" not in w and code["assays_used"]
    assert XR.lowrank is None and XR.features.__module__ == "tools.t406.xcell_regress"


def test_low_rank_with_too_few_cells_is_the_mean(world):  # noqa: F811
    d, _ = world
    with NR.patched("lowrank") as xr:
        s = xr.Store(d / "measurements.tsv", d / "average.h5", CHROMS)
        lr = NR.LowRank(s, 3, n_sample=500)
        plan = xr.Plan("V1", "Y", ["X"], {"X": "V1_X"}, {"V1"}, [])      # Y: one other cell type
        assert np.allclose(lr.column(plan, "chr1"), np.log1p(s.average("Y", "chr1", {"V1"})))
        assert "V1_A" not in s.reads
