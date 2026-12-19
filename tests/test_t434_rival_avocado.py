"""t434 C11: Avocado on the ICC position panel (competitors/avocado/icc/icc.py).

Held here: (1) the panel builder reads training libraries only, so no validation value on a scored
region enters the training matrix; (2) the packing keeps the 5 kbp grid and shares no coarse factor
between regions; (3) a prediction over the compact axis comes back as the store's (mu, mu_fit) at
the target's depth.
"""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("avocado_icc", ROOT / "competitors/avocado/icc/icc.py")
I = importlib.util.module_from_spec(spec)
spec.loader.exec_module(I)

RB = 400
REGIONS = [("chr1", 1030), ("chr1", 9000), ("chr2", 555)]
FIT = [("chr1", 20017)]
VAL_SENTINEL = 7777.0


class _DS:
    """Rows: 4 training libraries over 2 cells x 2 assays, and validation libraries of the same
    cells (the ICC targets) whose counts are a sentinel everywhere."""

    def __init__(self, leak=False):
        self.rows, self.train_base, self.reads = {}, {}, []
        for i, (cell, assay) in enumerate([("C01", "H3K4me3"), ("C01", "H3K27ac"),
                                           ("C02", "H3K4me3"), ("C02", "chipseq-control")]):
            m = f"T{i}"
            self.rows[m] = {"in_eic": "train", "cell": cell, "assay": assay, "depth": 20.0 + i}
            self.train_base[(cell, assay)] = m
        for cell, assay in [("C02", "H3K27ac"), ("C01", "chipseq-control")]:
            m = f"V_{cell}_{assay}"
            self.rows[m] = {"in_eic": "val", "cell": cell, "assay": assay, "depth": 22.5}
        if leak:
            self.train_base[("C02", "H3K27ac")] = "V_C02_H3K27ac"

    def read(self, m, c, s, n, which="counts"):
        self.reads.append(m)
        if self.rows[m]["in_eic"] != "train":
            return np.full(n, VAL_SENTINEL)
        k = int(m[1:])
        return (np.arange(s, s + n) % 7 + k).astype(np.float64)


class _Scorer:
    def __init__(self, evalset, leak=False):
        self.ds = _DS(leak)
        self.regions, self.fit_regions, self.rb = list(REGIONS), list(FIT), RB
        self.fit_on = "fit_regions"
        self.evalset_path = Path(evalset)
        self.tables_sha256 = "t" * 64

    def _encoder_depth(self, row):
        return np.array([row["depth"], 0.0])

    def _row(self, m):
        return self.ds.rows[m]


@pytest.fixture
def ev(tmp_path):
    p = tmp_path / "evalset.json"
    p.write_text(json.dumps({"regions": REGIONS}), encoding="utf-8")
    return p


def _panel(tmp_path, ev, monkeypatch, leak=False):
    sc = _Scorer(ev, leak)
    monkeypatch.setattr(I, "_scorer", lambda run, evalset: sc)
    out = tmp_path / "panel"
    assert I.panel(["--run", str(tmp_path), "--evalset", str(ev), "--out", str(out)]) == 0
    return sc, out


def test_panel_reads_no_validation_library(tmp_path, ev, monkeypatch):
    sc, out = _panel(tmp_path, ev, monkeypatch)
    assert sc.ds.reads and all(sc.ds.rows[m]["in_eic"] == "train" for m in sc.ds.reads)
    Y = np.load(out / "regions.npy")
    doc = json.loads((out / "panel.json").read_text())
    assert doc["split_of_every_column"] == "train" and doc["n_columns"] == 4
    assert {m for _, _, m, _ in doc["columns"]} == {"T0", "T1", "T2", "T3"}
    # no sentinel at any rescaling a column could carry
    for d in (20.0, 21.0, 22.0, 23.0, 22.5):
        f = doc["ref_depth"] / 2.0 ** d
        assert not np.any(np.isclose(Y, VAL_SENTINEL * f))
    assert Y.max() < 20                  # the training values: (pos % 7 + k) x a factor <= 4


def test_panel_refuses_a_validation_column(tmp_path, ev, monkeypatch):
    with pytest.raises(I.FairnessError):
        _panel(tmp_path, ev, monkeypatch, leak=True)


def test_panel_values_and_depth_rescale(tmp_path, ev, monkeypatch):
    sc, out = _panel(tmp_path, ev, monkeypatch)
    Y = np.load(out / "regions.npy")
    spans, n = I.read_layout(out / "regions_layout.csv")
    doc = json.loads((out / "panel.json").read_text())
    assert doc["ref_depth"] == pytest.approx(np.median([2.0 ** d for d in (20, 21, 22, 23)]))
    for j, (_, _, m, d) in enumerate(doc["columns"]):
        for c, a, b, s0 in spans:
            want = sc.ds.read(m, c, a, b - a) * doc["ref_depth"] / d
            np.testing.assert_allclose(Y[s0:s0 + b - a, j], want, rtol=1e-6)
    used = np.zeros(n, bool)
    for _, a, b, s0 in spans:
        used[s0:s0 + b - a] = True
    assert not Y[~used].any()            # alignment slots stay 0 (train.py never draws them)


def test_pack_keeps_the_coarse_grid():
    spans, n = I.pack(REGIONS + FIT, RB)
    cells = []
    for (c, a), (c2, a2, b2, s0) in zip(REGIONS + FIT, spans):
        assert (c, a, a + RB) == (c2, a2, b2)
        assert (s0 - a) % I.G5K_STRIDE == 0
        cells.append(set(range(s0 // I.G5K_STRIDE, (s0 + RB - 1) // I.G5K_STRIDE + 1)))
    for i in range(len(cells)):
        for j in range(i + 1, len(cells)):
            assert not cells[i] & cells[j]
    assert n == max(s0 + RB for *_, s0 in spans)


def test_split_slots_and_target_depth():
    spans, n = I.pack(REGIONS + FIT, RB)
    sig = np.arange(n, dtype=np.float32)
    mu, mu_fit = I.split_slots(sig, spans, len(REGIONS), RB)
    assert mu.shape == (3, RB) and mu_fit.shape == (1, RB)
    assert mu[1, 0] == spans[1][3] and mu_fit[0, -1] == spans[3][3] + RB - 1
    np.testing.assert_allclose(I.to_target_depth(np.ones(3), 2.0 ** 21, 2.0 ** 20), 2.0)


def test_predict_writes_the_rival_store_input(tmp_path, ev, monkeypatch):
    torch = pytest.importorskip("torch")
    sc, pdir = _panel(tmp_path, ev, monkeypatch)
    from avocado import Avocado
    from index import assay_index, cell_index, load_regime
    regime = load_regime(pdir / "regime.json")
    cells, _ = cell_index(regime)
    assays, _ = assay_index(regime)
    _, n = I.read_layout(pdir / "regions_layout.csv")
    torch.manual_seed(0)
    model = Avocado(len(cells), len(assays), n)
    ck = tmp_path / "ck.pt"
    torch.save({"model": model.state_dict(), "cells": cells, "assays": assays, "n_bins": n}, ck)
    from t434 import rival_store as RS
    from onion_eval import predict_store as P
    targets = ["V_C02_H3K27ac", "V_C01_chipseq-control"]
    monkeypatch.setattr(P, "requests", lambda sc_: [
        {"key": f"item/{t}/leave_one_assay_out", "job": {"target": t, "regime": "leave_one_assay_out"}}
        for t in targets])
    pred = tmp_path / "pred"
    assert I.predict(["--run", str(tmp_path), "--evalset", str(ev), "--panel", str(pdir),
                      "--ckpt", str(ck), "--out", str(pred)]) == 0
    doc = json.loads((pdir / "panel.json").read_text())
    for t in targets:
        z = np.load(pred / f"{t}.npz")
        assert z["mu"].shape == (3, RB) and z["mu_fit"].shape == (1, RB)
        assert str(z["assay"]) == sc.ds.rows[t]["assay"]
        assert np.all(z["mu"] >= 0) and np.isfinite(z["mu"]).all()
    # the depth rule: sinh(forward) clipped at 0, x 2**22.5 / ref_depth (C02 H3K27ac, region 0)
    spans, _ = I.read_layout(pdir / "regions_layout.csv")
    _, cix = cell_index(regime)
    _, aix = assay_index(regime)
    s0 = spans[0][3]
    with torch.no_grad():
        f = model(torch.arange(s0, s0 + RB), torch.tensor([cix["C02"]]),
                  torch.tensor([aix["H3K27ac"]]))
    want = torch.sinh(f.float()).clamp(min=0).numpy()[:, 0] * 2.0 ** 22.5 / doc["ref_depth"]
    np.testing.assert_allclose(np.load(pred / "V_C02_H3K27ac.npz")["mu"][0], want, rtol=1e-4,
                               atol=1e-6)
    assert not (pred / "_avocado_root").exists()
    assert json.loads((pred / "PREDICT.json").read_text())["ref_depth"] == doc["ref_depth"]
    assert RS._item_targets(P.requests(None)).keys() == set(targets)
