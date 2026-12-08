"""t406 X1: the cross-cell regression on a small synthetic store (no cluster data).

The planted world: training cells come in pairs that share (a) a private pattern r in the input
assay X (so the pair is mutually most similar) and (b) an independent private pattern q in the
target assay A. The target cell V1 pairs with C01. So X of a cell says nothing about its A, the
Average of A is weak, and only the nearest cell's A carries the target.

Guards: V1 also has a training replicate of A (V1_A2, an Average member: reading it would leak the
target). C10 has A and a second kept assay Y (shared, weakly, with V1) but lacks X, so as a fit cell
its X columns must come from the Average of X with C10 and V1 left out.
"""
import sys
import types

import h5py
import numpy as np
import pytest

from tools.t406 import xcell_regress as XR

CHROMS = ["chr1", "chr2"]
L = 4000
PAIRS = [("V1", "C01"), ("C02", "C03"), ("C04", "C05"), ("C06", "C07"), ("C08", "C09")]
COLS = ["measurement_id", "assay", "cell", "in_eic", "depth_reads", "counts_path"]


def _track(rng, pattern):
    return rng.poisson(np.exp(1.0 + pattern)).astype(np.uint32)


def _add(d, rows, data, rng, mid, assay, cell, pat, noise=0.3, split="train"):
    depth = 1e7 * (1 + 0.1 * len(rows))
    tr = {c: _track(rng, pat[c] + rng.normal(0, noise, L)) for c in CHROMS}
    p = d / f"{mid}.h5"
    with h5py.File(p, "w") as f:
        for c in CHROMS:
            f.create_dataset(c, data=tr[c])
    rows.append(dict(measurement_id=mid, assay=assay, cell=cell, in_eic=split,
                     depth_reads=f"{depth:.0f}", counts_path=f"h5:{p}"))
    data[mid] = (tr, depth)


@pytest.fixture(scope="module")
def world(tmp_path_factory):
    d = tmp_path_factory.mktemp("xcell")
    rng = np.random.default_rng(42)
    rows, data = [], {}
    for i, pair in enumerate(PAIRS):
        r = {c: rng.normal(0, 1, L) for c in CHROMS}
        q = {c: rng.normal(0, 1, L) for c in CHROMS}
        for cell in pair:
            for assay, pat in (("X", r), ("A", q)):
                split = "val" if (cell, assay) == ("V1", "A") else "train"
                _add(d, rows, data, rng, f"{cell}_{assay}", assay, cell, pat, split=split)
        if i == 0:
            _add(d, rows, data, rng, "V1_A2", "A", "V1", q)       # the target's training replicate
    y = {c: rng.normal(0, 1, L) for c in CHROMS}
    _add(d, rows, data, rng, "V1_Y", "Y", "V1", y)
    _add(d, rows, data, rng, "C10_Y", "Y", "C10", {c: 0.4 * y[c] for c in CHROMS}, noise=1.0)
    _add(d, rows, data, rng, "C10_A", "A", "C10", {c: rng.normal(0, 1, L) for c in CHROMS})
    # a blind row of the target assay: never readable
    rows.append(dict(measurement_id="B1_A", assay="A", cell="B1", in_eic="blind",
                     depth_reads="1e7", counts_path=f"h5:{d / 'missing.h5'}"))
    XR.write_tsv(d / "measurements.tsv", COLS, rows)
    avg = d / "average.h5"
    with h5py.File(avg, "w") as f:
        for assay in ("A", "X", "Y"):
            mem = [r["measurement_id"] for r in rows
                   if r["assay"] == assay and r["in_eic"] == "train"]
            g = f.create_group(assay)
            g.attrs["measurement_ids"] = np.array(mem, dtype="S")
            g.attrs["n_cells"] = len(mem)
            for c in CHROMS:
                g.create_dataset(c, data=sum(data[m][0][c] * (1e6 / data[m][1]) for m in mem)
                                 .astype(np.float32))
    XR.write_tsv(d / "assignment.tsv", ["track", "measurement_id", "kept_inputs", "kept_assays"],
                 [dict(track="V1MA", measurement_id="V1_A", kept_inputs="V1_X,V1_Y",
                                kept_assays="X,Y")])
    XR.write_tsv(d / "tracks.tsv", ["board", "track", "cell", "assay_name", "measurement_id",
                                     "depth_reads"],
                 [dict(board="validation", track="V1MA", cell="V1", assay_name="A",
                       measurement_id="V1_A", depth_reads=f"{data['V1_A'][1]:.0f}")])
    return d, data


def _store(world):
    d, _ = world
    return XR.Store(d / "measurements.tsv", d / "average.h5", CHROMS)


def _target(world, depth=None):
    d, data = world
    t = XR.load_target(d / "assignment.tsv", d / "tracks.tsv", 0)
    if depth:
        t["depth_reads"] = depth
    return t


def test_store_refuses_target_validation_and_blind_rows(world):
    s = _store(world)
    for mid in ("V1_A", "B1_A", "nonexistent"):
        with pytest.raises(PermissionError):
            s.counts(mid, "chr1")
    assert s.counts("V1_X", "chr1").shape == (L,)        # a kept input is a training row


def test_nearest_recovers_the_planted_neighbour(world):
    d, data = world
    s = _store(world)
    t = _target(world)
    out, rows = XR.run_target(s, t, "ridge", n_sample=3000, sim_chrom="chr1")
    tplan, fplans, _ = XR.target_plan(_store(world), t, "chr1")
    assert tplan.nearest[0] == "C01"
    truth = np.concatenate([data["V1_A"][0][c] for c in CHROMS]).astype(float)
    r = {m: XR.pearson(np.log1p(np.concatenate([out[m][c] for c in CHROMS])), np.log1p(truth))
         for m in XR.MODELS}
    nb = np.concatenate([data["C01_A"][0][c] for c in CHROMS]).astype(float)
    ceiling = XR.pearson(np.log1p(nb), np.log1p(truth))    # the neighbour itself, Poisson-limited
    assert r["full"] > 0.9 * ceiling
    assert r["full"] > r["same_cell_average"] + 0.3
    assert "V1_A" not in s.reads


def test_leave_target_out_features_never_hold_the_fit_target(world):
    d, data = world
    s = _store(world)
    t = _target(world)
    tplan, fplans, _ = XR.target_plan(s, t, "chr1")
    assert fplans and all(p.cell != "V1" for p in fplans)
    assert "V1" not in tplan.nearest and tplan.exclude == {"V1"}
    mem = s.members("A")
    for p in fplans:
        assert p.cell not in p.nearest and "V1" not in p.nearest
        assert p.exclude == {p.cell, "V1"}
        # the Average a fit cell sees is the mean over the other members, its own cell left out
        others = [m for c, m in mem.items() if c not in p.exclude]
        want = np.mean([data[m][0]["chr1"] * (XR.COMMON_DEPTH / data[m][1]) for m in others], axis=0)
        got = s.average("A", "chr1", p.exclude)
        assert np.allclose(got, want, rtol=1e-5, atol=1e-6)
        X = XR.features(s, p, "chr1")
        own = np.log1p(s.counts(mem[p.cell], "chr1")).astype(np.float32)
        assert not any(np.array_equal(X[:, j], own) for j in range(X.shape[1]))
    with pytest.raises(AssertionError):
        XR.Plan("C02", "A", ["X"], {}, {"C02"}, ["C02"])
    with pytest.raises(AssertionError):
        XR.Plan("C02", "A", ["X"], {}, {"V1"}, ["C03"])


def test_target_cell_replicate_never_enters(world):
    d, data = world
    s = _store(world)
    t = _target(world)
    assert s.members("A")["V1"] == "V1_A2"
    tplan, fplans, _ = XR.target_plan(s, t, "chr1")
    assert all(p.cell != "V1" and "V1" not in p.nearest for p in fplans)
    assert "V1" not in tplan.nearest
    others = [m for c, m in s.members("A").items() if c != "V1"]
    for ch in CHROMS:
        want = np.mean([data[m][0][ch] * (XR.COMMON_DEPTH / data[m][1]) for m in others], axis=0)
        assert np.allclose(s.average("A", ch, {"V1"}), want, rtol=1e-5, atol=1e-6)
        with h5py.File(d / "average.h5", "r") as f:              # rebuild == the stored sum
            stored = f["A"][ch][:].astype(float) / f["A"].attrs["n_cells"] * (XR.COMMON_DEPTH / 1e6)
        assert np.allclose(s.average("A", ch, set()), stored, rtol=1e-5, atol=1e-5)
    s2 = _store(world)
    _, rows = XR.run_target(s2, t, "ridge", 2000, "chr1")
    assert "V1_A2" not in s2.reads and "V1_A" not in s2.reads
    assert {r["k_eff"] for r in rows} == {XR.N_NEAREST}


def test_fit_cell_missing_a_kept_assay_takes_the_leave_out_average(world):
    s = _store(world)
    tplan, fplans, _ = XR.target_plan(s, _target(world), "chr1")
    p = {q.cell: q for q in fplans}.get("C10")
    assert p is not None and "X" not in p.same and p.exclude == {"C10", "V1"}
    cols = XR.column_names(p.kept_assays)
    jx = [cols.index("same:X"), cols.index(f"same:X:mean{XR.WIN}")]
    for ch in CHROMS:
        X = XR.features(s, p, ch)
        avg = s.average("X", ch, {"C10", "V1"})
        assert np.allclose(X[:, jx[0]], np.log1p(avg).astype(np.float32))
        assert np.allclose(X[:, jx[1]], np.log1p(XR.window_mean(avg)).astype(np.float32))


def test_sampled_bins_are_the_same_over_two_runs():
    lengths = {"chr1": 50_000, "chr2": 30_000}
    a, b = XR.sample_bins(lengths, 1000), XR.sample_bins(lengths, 1000)
    assert all(np.array_equal(a[c], b[c]) for c in lengths)
    assert sum(len(v) for v in a.values()) == 1000
    assert all(v.min() >= 0 and v.max() < lengths[c] for c, v in a.items())


def test_prediction_is_deterministic_and_scaled_to_the_target_depth(world):
    t1, t2 = _target(world, 2e7), _target(world, 4e7)
    o1, _ = XR.run_target(_store(world), t1, "ridge", 3000, "chr1")
    o1b, _ = XR.run_target(_store(world), t1, "ridge", 3000, "chr1")
    o2, _ = XR.run_target(_store(world), t2, "ridge", 3000, "chr1")
    for m in XR.MODELS:
        for c in CHROMS:
            assert np.array_equal(o1[m][c], o1b[m][c])
            assert np.allclose(o2[m][c], 2 * o1[m][c], rtol=1e-5)


def test_control_set_and_nested_columns():
    assert XR.MODELS["same_cell_average"] == ("same_cell", "average")
    assert XR.MODELS["full"] == ("same_cell", "average", "nearest")
    cols = XR.columns(["DNase-seq", "chipseq-control"])
    names = XR.column_names(["DNase-seq", "chipseq-control"])
    assert len(names) == max(sum(cols.values(), [])) + 1
    assert [names[j] for j in cols["average"]] == ["average"]
    assert [names[j] for j in cols["nearest"]][-1] == "nearest:mean"


def test_ridge_recovers_a_linear_map():
    rng = np.random.default_rng(0)
    X = rng.normal(size=(5000, 3))
    y = X @ np.array([1.5, -2.0, 0.5]) + 3.0
    m = XR.Ridge(1e-6).fit(X, y)
    assert np.allclose(m.predict(X), y, atol=1e-4)


def test_tree_backend_is_lazy(world, monkeypatch):
    monkeypatch.setitem(sys.modules, "sklearn", None)          # any sklearn import now fails
    monkeypatch.setitem(sys.modules, "sklearn.ensemble", None)
    XR.run_target(_store(world), _target(world), "ridge", 2000, "chr1")
    with pytest.raises(SystemExit):
        XR.make_backend("tree")
    fake = types.ModuleType("sklearn.ensemble")

    class HGBR:
        def __init__(self, random_state=None):
            self.random_state = random_state
    fake.HistGradientBoostingRegressor = HGBR
    monkeypatch.setitem(sys.modules, "sklearn", types.ModuleType("sklearn"))
    monkeypatch.setitem(sys.modules, "sklearn.ensemble", fake)
    assert XR.make_backend("tree").random_state == 0


def test_predict_cli_writes_three_entries(world, tmp_path):
    d, _ = world
    rc = XR.main(["predict", "--task", "0", "--assignment", str(d / "assignment.tsv"),
                  "--index", str(d / "tracks.tsv"), "--tables", str(d / "measurements.tsv"),
                  "--average", str(d / "average.h5"), "--out", str(tmp_path), "--chroms", *CHROMS,
                  "--sim-chrom", "chr1", "--n-sample", "2000"])
    assert rc == 0
    for m in XR.MODELS:
        with h5py.File(tmp_path / "pred" / m / "counts" / "V1MA.h5", "r") as f:
            assert sorted(f["mu"]) == CHROMS and f["mu"]["chr1"].shape == (L,)
    rows = XR.read_tsv(tmp_path / "rows" / "fit_V1MA.tsv")
    assert [r["role"] for r in rows].count("target") == 1
    assert all(r["cell"] != "V1" for r in rows if r["role"] == "fit")


def test_summarize_gate():
    tracks = [f"T{i}" for i in range(20)]
    rng = np.random.default_rng(1)
    base = {t: 0.4 + rng.normal(0, 0.02) for t in tracks}
    sc = {t: base[t] - 0.05 for t in tracks}
    sca = {t: base[t] + 0.01 for t in tracks}
    full = {t: sca[t] + 0.05 + rng.normal(0, 0.005) for t in tracks}
    route = {t: 0.43 for t in tracks}
    S, G, gate = XR.summarize(tracks, {"same_cell": sc, "same_cell_average": sca, "full": full},
                              base, route, {}, n_boot=500)
    g = {r["contrast"]: r for r in G}
    assert gate == "pass" and "gate_x2" not in g
    assert all(isinstance(r["median_delta"], float) for r in G)
    assert g["full_minus_same_cell_average"]["n_better"] == 20
    assert len([r for r in S if r["fix"] == "full" and r["track"] in tracks]) == 20
    _, _, gate = XR.summarize(tracks, {"same_cell": sc, "same_cell_average": sca, "full": sca},
                              base, route, {}, n_boot=500)
    assert gate == "fail"
