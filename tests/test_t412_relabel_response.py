"""Laptop tests of tools/t412/relabel_response.py on small arrays made here (no cluster file)."""
import json

import numpy as np
import torch

from t412 import relabel_response as RR

N = 60000
RL_COL = 2                                     # META_COLUMNS index of read_length
FOLD = "ENCSR999FLD"


def _world(seed=0):
    rng = np.random.default_rng(seed)
    mapcls = rng.integers(0, 9, N)
    valid = np.ones(N, bool)
    valid[:500] = False
    base = rng.gamma(0.6, 8.0, N) + 0.5
    return rng, mapcls, valid, base


def _f(mapcls, rl):
    """Known read-length response: shorter reads lose low-mappability bins."""
    return np.exp(-(8 - mapcls) * 0.08 * (76 - rl) / 40.0)


def _sums(x, m, s, valid):
    return RR.stratum_sums(np.where(valid, x, 0.0), m, s)


def _pair_sums(model_mu_par, model_mu_view, seed=0, rl_view=36):
    rng, mapcls, valid, base = _world(seed)
    parent = rng.poisson(base * _f(mapcls, 76)).astype(float)
    # a crop view keeps a subset of the parent's reads: fewer map in low-mappability bins
    view = rng.binomial(parent.astype(np.int64), _f(mapcls, rl_view) / _f(mapcls, 76)).astype(float)
    m, s = RR.strata(parent, mapcls, valid)
    p = view[valid].sum() / parent[valid].sum()
    null = RR.depth_null(parent, p, np.random.default_rng(1))
    return {"parent": _sums(parent, m, s, valid), "view": _sums(view, m, s, valid),
            "null": _sums(null, m, s, valid),
            "pred_parent": _sums(model_mu_par(base, mapcls), m, s, valid),
            "pred_view": _sums(model_mu_view(base, mapcls), m, s, valid)}


class StubModel:
    """mu of every track follows the read-length label of c_out (or ignores it)."""

    def __init__(self, mapcls, responds=True):
        self.mapcls = torch.as_tensor(mapcls, dtype=torch.float64)
        self.responds = responds

    def __call__(self, batch):
        c = batch["c_out"]                                  # [B, T, K]
        B, T, _ = c.shape
        L = self.mapcls.shape[0]
        rl = c[:, :, RL_COL].double() if self.responds else torch.full((B, T), 76.0)
        mu = torch.exp(-(8 - self.mapcls)[None, :, None] * 0.08 * (76 - rl[:, None, :]) / 40.0)
        return {"mu": mu.expand(B, L, T), "n": torch.ones(B, L, T)}


def test_stub_following_readlen_label_scores_near_one():
    rng, mapcls, valid, base = _world()
    model = StubModel(mapcls[:64])
    c_out = torch.zeros(3, 4, 11)
    c_out[:, :, RL_COL] = 76.0
    batch = {"c_out": c_out, "x": torch.zeros(3, 64)}
    par, view = RR.forward_variants(model, batch, 1, [None, {RL_COL: 36.0}], 2)
    assert par.shape == (3, 64)
    np.testing.assert_allclose(view / par, np.broadcast_to(_f(mapcls[:64], 36) / _f(mapcls[:64], 76), (3, 64)), rtol=1e-9)
    assert torch.all(batch["c_out"][:, :, RL_COL] == 76.0)          # inputs unchanged
    s = _pair_sums(lambda b, m: b * _f(m, 76), lambda b, m: b * _f(m, 36))
    sc = RR.pair_score(s)
    assert sc["r"] > 0.95
    assert sc["gain_none"] > 0
    assert sc["n_strata"] >= 15


def test_stub_ignoring_labels_does_not_respond():
    s = _pair_sums(lambda b, m: b, lambda b, m: b)
    sc = RR.pair_score(s)
    R = RR.responses(s)
    assert np.allclose(R["pred"], 0.0)
    assert sc["r"] == 0.0 and abs(sc["gain_none"]) < 1e-12
    rows = []
    for arm in (RR.ARM_TEST, RR.ARM_BASE):
        for seed in range(6):
            for e in range(5):
                for sub in ("crop36", "crop50"):
                    rows.append({"arm": arm, "seed": seed, "key": "readlen", "sub": sub,
                                 "experiment": f"E{e}", "view": f"E{e}.{sub}", **sc})
    res = RR.aggregate(rows)
    assert res["verdict"] == "does not respond"
    assert res["keys"]["readlen"]["r"]["diff"][0] == 0.0


def test_verdict_responds_and_mixed():
    good = RR.pair_score(_pair_sums(lambda b, m: b * _f(m, 76), lambda b, m: b * _f(m, 36)))
    flat = RR.pair_score(_pair_sums(lambda b, m: b, lambda b, m: b))
    rows = []
    for arm, sc in ((RR.ARM_TEST, good), (RR.ARM_BASE, flat)):
        for seed in range(6):
            for e in range(5):
                rows.append({"arm": arm, "seed": seed, "key": "readlen", "sub": "crop36",
                             "experiment": f"E{e}", "view": f"E{e}.crop36",
                             **{**sc, "r": sc["r"] + 0.01 * e}})
    assert RR.aggregate(rows)["verdict"] == "responds"
    assert RR.verdict([0.1, 0.05, 0.2], [0.0, -0.1, 0.1]) == "mixed"


def test_pair_builder_drops_fold_and_non_val():
    def row(mid, exp, knob="", val="", parent="", in_eic="val", layer="uniform"):
        return {"measurement_id": mid, "experiment": exp, "arm_knob": knob, "arm_value": val,
                "parent_measurement_id": parent, "reads_subset_of": parent, "in_eic": in_eic,
                "layer": layer}
    rows = [row("ENCSR1.base", "ENCSR1"), row("ENCSR1.crop36", "ENCSR1", "crop", "36",
                                               "ENCSR1.base"),
            row("ENCSR1.d50", "ENCSR1", "depth", "0.50", "ENCSR1.base"),
            row(f"{FOLD}.base", FOLD), row(f"{FOLD}.crop36", FOLD, "crop", "36", f"{FOLD}.base"),
            row("ENCSR2.base", "ENCSR2", in_eic="train"),
            row("ENCSR2.mapq", "ENCSR2", "mapq", "0", "ENCSR2.base", in_eic="train"),
            row("ENCSR3.base", "ENCSR3"),
            row("ENCSR3.nd", "ENCSR3", "nodedup", "", "ENCSR3.base", layer="native")]
    P = RR.build_pairs(rows, {FOLD})
    assert [(p["key"], p["sub"]) for p in P] == [("readlen", "crop36"), ("depth0.50", "depth0.50")]
    assert all(FOLD not in p["view"]["measurement_id"] for p in P)
    assert RR.build_pairs(rows, {FOLD}, targets={"ENCSR9.base"}) == []


def test_depth_null_and_blocks():
    rng = np.random.default_rng(0)
    x = rng.poisson(5.0, 10000).astype(float)
    t = RR.depth_null(x, 0.25, np.random.default_rng(1))
    assert np.all(t <= x) and abs(t.sum() / x.sum() - 0.25) < 0.01
    u = RR.depth_null(x, 1.5, np.random.default_rng(1))
    assert np.all(u >= x) and abs(u.sum() / x.sum() - 1.5) < 0.02
    b = RR.blocks_of(40000, 1024, 16384)
    assert b[0] == (0, 16384) and sum(m for _, m in b) == 40000
    assert RR.blocks_of(33000, 1024, 16384)[-1] == (16384, 16616)


def test_report_writes_verdict(tmp_path):
    s = _pair_sums(lambda b, m: b * _f(m, 76), lambda b, m: b * _f(m, 36))
    for arm in (RR.ARM_TEST, RR.ARM_BASE):
        for seed in range(2):
            P = {"schema": RR.SCHEMA, "arm": arm, "seed": seed, "chrom": "chr21",
                 "n_excluded_experiments": 15,
                 "targets": [{"target": "E1.base", "assay": "H3K4me3",
                              "parent_sum": s["parent"].tolist(),
                              "pred_parent_sum": s["pred_parent"].tolist(),
                              "views": [{"view": "E1.crop36", "key": "readlen", "sub": "crop36",
                                         "experiment": "E1", "view_sum": s["view"].tolist(),
                                         "null_sum": s["null"].tolist(),
                                         "pred_view_sum": s["pred_view"].tolist()}]}]}
            (tmp_path / f"{arm}__seed{seed}.json").write_text(json.dumps(P))
    res = RR.report(tmp_path, tmp_path / "out")
    md = (tmp_path / "out" / "RESULT.md").read_text()
    assert md.rstrip().splitlines()[-1] == f"Verdict: {res['verdict']}"
    assert "label-only control arm" in md
