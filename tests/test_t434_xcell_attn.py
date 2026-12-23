"""tools/t434/xcell_attn.py: the cross-cell attention module on a synthetic cell-by-assay table."""
import numpy as np
import pytest

torch = pytest.importorskip("torch")

from tools.t434 import xcell_attn as XA  # noqa: E402


def synthetic(n_bins=3000, seed=0):
    """6 cells in 2 families x 4 assays; a cell's track = its family's profile of the assay plus
    noise. Cell c5 lacks assay a3; cell c0 lacks a1."""
    rng = np.random.default_rng(seed)
    fam = {f"c{i}": i % 2 for i in range(6)}
    prof = rng.gamma(1.0, 1.0, (2, 4, n_bins))
    cells, assays, rows = [], [], []
    for c in sorted(fam):
        for j in range(4):
            if (c, j) in (("c5", 3), ("c0", 1)):
                continue
            cells.append(c)
            assays.append(f"a{j}")
            rows.append(np.log1p(prof[fam[c], j] * 5 + rng.gamma(1.0, 0.2, n_bins)))
    raw = np.array(rows, np.float32)
    tb = XA.Table(sorted(set(cells)), sorted(set(assays)), cells, assays)
    return raw, raw.copy(), tb


def test_plan_leaves_the_target_out():
    raw, sm, tb = synthetic()
    pl = XA.plan(tb, "c2", "a3")
    assert "c2" not in pl["refs"] and "c5" not in pl["refs"]          # c5 has no a3
    assert sorted(pl["refs"]) == ["c0", "c1", "c3", "c4"]
    t = tb.by[("c2", "a3")]
    assert t not in pl["q_track"] and t not in pl["k_track"] and t not in pl["v_track"]
    assert all(tb.track_assay[k] != "a3" for k in pl["k_track"])
    assert tb.ai["a3"] not in pl["q_assay"]
    # c0 lacks a1: it shares 2 assays with c2, the others 3
    assert pl["n_shared"].tolist() == [2.0, 3.0, 3.0, 3.0]
    assert XA.plan(tb, "c2", "nope") is None


def test_no_parameter_is_indexed_by_a_cell_in_the_default_variants():
    for v, has in (("measured", False), ("onto", False), ("emb", True)):
        m = XA.build_model(4, 6, v)
        assert (m.cemb is not None) == has


def test_training_beats_the_reference_mean_and_serves_an_unseen_cell():
    raw, sm, tb = synthetic()
    model, P, hist, rows = XA.train(raw, sm, tb, {}, "measured", steps=300, per_step=2, batch=512,
                                    eval_every=100, eval_bins=2000, logf=lambda m: None)
    best = min(hist, key=lambda h: h["held_mse"])
    assert best["held_mse"] < 0.7 * best["held_mse_ref_mean"]        # it finds the family
    # an unseen cell type: add its measured assays to the table, never to the parameters
    rng = np.random.default_rng(1)
    new = [raw[tb.by[("c1", f"a{j}")]] + rng.normal(0, 0.02, raw.shape[1]).astype(np.float32)
           for j in range(3)]
    tb2 = XA.Table(tb.cells, tb.assays, tb.track_cell + ["new"] * 3,
                   tb.track_assay + ["a0", "a1", "a2"])
    raw2 = np.concatenate([raw, np.array(new, np.float32)])
    ck = {"variant": "measured", "P": P, "onto": {}}
    out = XA.predict_chrom(model, tb2, ck, raw2, raw2, [{"track": "T", "cell": "new", "assay": "a3"}])
    y = np.expm1(raw[tb.by[("c1", "a3")]])
    assert out["T"].shape == y.shape and np.all(out["T"] >= 0)
    assert XA.pearson(np.log1p(out["T"]), np.log1p(y)) > 0.8
    # the learned-identity variant refuses the unseen cell
    m2 = XA.build_model(len(tb.assays), len(tb.cells), "emb")
    r = XA.predict_chrom(m2, tb2, {"variant": "emb", "P": P, "onto": {}}, raw2, raw2,
                         [{"track": "T", "cell": "new", "assay": "a3"}])
    assert isinstance(r["T"], str)


def test_held_out_tracks_are_never_fitted():
    raw, sm, tb = synthetic()
    fit, held = XA.split_tracks(tb, 0)
    assert not set(fit) & set(held) and held
