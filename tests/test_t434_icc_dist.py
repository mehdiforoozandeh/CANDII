"""t434 C14 ICC distribution arms (tools/t434/icc_dist.py): moment match, region rule, store."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest

from tools.t434 import icc_dist as D
from tools.t434.mm import calibrate as Cal
from tools.t434.mm._mmlib import M

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))


def _mixture(rng, n_bins=4000, n_strata=5):
    grid = M.RATIO_GRID
    G = rng.dirichlet(np.full(len(grid), 0.3), size=n_strata)
    edges = np.concatenate([[-np.inf], np.log(np.geomspace(0.2, 5, n_strata - 1)), [np.inf]])
    fitres = {"edges": edges, "G": G, "grid": grid, "scale": "bin"}
    u = rng.lognormal(0.0, 1.2, n_bins)
    return fitres, u


def test_moment_match_keeps_mean_and_variance():
    rng = np.random.default_rng(1)
    fitres, u = _mixture(rng)
    T, d = 3.0e7, 200.0
    c = D.counts_per_core(T, d)
    p = D.track_params("X", "H3K4me3", T, d)
    n, mean = D.calibrated_nb(u * c, c, fitres, p)
    # exact mixture moments, bin by bin, from the grid
    k = Cal.strata(fitres, u)
    base = c * np.maximum(u, M.V_FLOOR)
    mj = base[:, None] * fitres["grid"][None, :]                      # Poisson means per grid value
    Gk = fitres["G"][k]
    m_true = (Gk * mj).sum(1)
    v_true = (Gk * (mj + mj ** 2)).sum(1) - m_true ** 2
    assert np.allclose(mean, m_true, rtol=1e-10)
    assert np.allclose(mean, Cal.counts_mean(u, k, fitres["G"], p, dedup=False,
                                             kappa_offset=D.KAPPA), rtol=1e-12)
    finite = n < D.N_MAX
    assert finite.mean() > 0.99
    assert np.allclose(mean[finite] + mean[finite] ** 2 / n[finite], v_true[finite], rtol=1e-8)


def test_moment_match_monte_carlo():
    rng = np.random.default_rng(2)
    grid = M.RATIO_GRID
    Gk = rng.dirichlet(np.full(len(grid), 0.5))[None, :]
    base = np.array([3.0])
    r = rng.choice(grid, size=400000, p=Gk[0])
    y = rng.poisson(base[0] * r)
    m, v = D.mixture_moments(base, Gk, grid)
    assert abs(y.mean() - m[0]) < 4 * np.sqrt(v[0] / y.size)
    assert abs(y.var() / v[0] - 1) < 0.05
    n = D.nb_size(m, v)
    assert np.isclose(m[0] + m[0] ** 2 / n[0], v[0])


def test_no_excess_gives_poisson():
    m, v = D.mixture_moments(np.array([2.0]), np.eye(len(M.RATIO_GRID))[[10]])
    assert D.nb_size(m, v)[0] == D.N_MAX


def test_shrink_keeps_n_and_mean():
    rng = np.random.default_rng(3)
    mu = rng.gamma(2.0, 3.0, 1000)
    n = rng.gamma(2.0, 1.0, 1000)
    n2, mu2 = D.shrink_keep_n(n, mu, 0.4)
    assert np.array_equal(n2, n)
    assert np.isclose(mu2.mean(), mu.mean())
    assert np.allclose(mu2 - mu.mean(), 0.4 * (mu - mu.mean()))
    assert (mu2 > 0).all()


EV = {"regions": [["chr1", 0], ["chr1", 16384]], "fit_regions": [["chr2", 0]],
      "region_bins": 16384}


def test_check_disjoint_refuses_scored_and_fit_regions():
    D.check_disjoint([["chr3", 0]], EV)
    with pytest.raises(ValueError):
        D.check_disjoint([["chr1", 16384]], EV)
    with pytest.raises(ValueError):
        D.check_disjoint([("chr2", 0)], EV)
    with pytest.raises(ValueError):
        D.calibration_evalset(EV, [["chr2", 0]])


def test_calibration_regions_never_scored_or_fit(monkeypatch, tmp_path):
    from onion_eval import evalset as E
    cands = [("chr1", 0), ("chr1", 16384), ("chr2", 0)] + [("chr3", 16384 * i) for i in range(20)]
    monkeypatch.setattr(E, "candidate_blocks", lambda gdir, rb: list(cands))
    monkeypatch.setattr(E, "genome_dir", lambda tables: tmp_path)
    regs = D.calibration_regions(EV, tmp_path, 20, 434)
    assert len(regs) == 20 and all(c == "chr3" for c, _ in regs)
    with pytest.raises(ValueError):
        D.calibration_regions(EV, tmp_path, 21, 434)       # only 20 free blocks
    cal = D.calibration_evalset(EV, regs)
    assert [tuple(r) for r in cal["regions"]] == regs
    used = {tuple(r) for r in EV["regions"] + EV["fit_regions"]}
    assert not used & {tuple(r) for r in cal["regions"]}


def _tracks(rng, assays, n_bins=20000, ratio=2.0):
    out = []
    for i, a in enumerate(assays):
        T, d = 2.0e7 * (1 + i % 3), 180.0 + 10 * i
        c = D.counts_per_core(T, d)
        u = rng.lognormal(0.0, 1.0, n_bins)
        mu = c * u
        y = rng.poisson(ratio * mu * rng.gamma(4.0, 0.25, n_bins))
        out.append({"target": f"T{i}", "assay": a, "T": T, "d": d, "c": c, "y": y,
                    "mu": mu, "n": np.full(n_bins, 3.0)})
    return out


def test_fit_tracks_group_fallback_rho_and_mean():
    rng = np.random.default_rng(4)
    tracks = _tracks(rng, ["H3K27me3"] * 5 + ["H3K9me3", "CTCF"])
    f = D.fit_tracks(tracks)
    assert f["mixture"]["H3K27me3"]["source"] == "assay"
    assert f["mixture"]["H3K9me3"]["source"] == "group:broad"
    assert f["rho"]["H3K9me3"]["source"] == "group:broad"
    assert all(0.0 <= v["rho"] <= 1.0 for v in f["rho"].values())
    t = tracks[0]
    n, mean = D.apply_arm("calibrated_nb", f, t["target"], t["n"], t["mu"])
    assert abs(mean.sum() / t["y"].sum() - 1) < 0.05            # learns the factor 2
    n2, mu2 = D.apply_arm("shrink_mu_keep_n", f, t["target"], t["n"], t["mu"])
    assert np.array_equal(n2, t["n"])
    json.dumps(f)                                                # fits.json is JSON


def test_pit_dev_matches_candi_metric():
    from candi.metrics import PIT_GRID, calibration_pit_curve
    rng = np.random.default_rng(5)
    n, mu = np.full(3000, 2.0), rng.gamma(2, 2, 3000)
    y = rng.negative_binomial(n, n / (n + mu * 1.5))
    g, fbar = calibration_pit_curve(n, n / (n + mu), y, PIT_GRID)
    want = float(np.mean(np.abs(np.asarray(fbar) - np.asarray(g))))
    assert np.isclose(D.pit_dev_from_cdf(*D.nb_cdfs(n, mu, y)), want, rtol=1e-6)


def _store(root: Path, fits_targets):
    from onion_eval import predict_store as P
    root.mkdir()
    keys = [f"item/{t}/leave_one_assay_out" for t in fits_targets] + \
        ["pair/a>b", f"item/{fits_targets[0]}/accessibility_only"]
    rng = np.random.default_rng(6)
    for k in keys:
        np.savez(root / P.key_file(k), key=np.array(k),
                 n=rng.gamma(2, 1, (2, 8)).astype(np.float32),
                 mu=rng.gamma(2, 1, (2, 8)).astype(np.float32))
    head = {"format": 1, "n_shards": 1, "n_requests_total": len(keys), "run": "r",
            "run_tables_sha256": "x", "evalset_sha256": "e", "tables_sha256": "t"}
    (root / "STORE.json").write_text(json.dumps(head))
    (root / "PREDICTED_0of1.json").write_text("{}")
    return keys


def test_write_store_changes_only_items(tmp_path):
    from onion_eval import predict_store as P
    rng = np.random.default_rng(7)
    tracks = _tracks(rng, ["H3K4me3"] * 2, n_bins=5000)
    fits_doc = D.fit_tracks(tracks)
    fits = tmp_path / "fits.json"
    fits.write_text(json.dumps(fits_doc))
    keys = _store(tmp_path / "m", ["T0", "T1"])
    for arm in D.ARMS:
        out = tmp_path / arm
        info = D.write_store(tmp_path / "m", fits, arm, out, log=lambda *a: None)
        assert info["n_requests_changed"] == 2 and info["n_requests_linked"] == 2
        for k in keys:
            a, b = np.load(tmp_path / "m" / P.key_file(k)), np.load(out / P.key_file(k))
            same = np.array_equal(a["mu"], b["mu"]) and np.array_equal(a["n"], b["n"])
            assert same == (D.item_target(k) is None), k
        assert json.loads((out / "STORE.json").read_text())["icc_dist"]["arm"] == arm
        assert (out / "PREDICTED_0of1.json").is_file()
        assert D.write_store(tmp_path / "m", fits, arm, out, log=lambda *a: None) == info
    with pytest.raises(ValueError):
        D.write_store(tmp_path / "m", fits, "other", tmp_path / "x")


def _score(path, vals):
    doc = {"evalset_sha256": "4ece", "n_targets": 43}
    for k in D.METRICS:
        doc[k] = {"macro": vals.get(k, 1.0)}
    path.write_text(json.dumps(doc))
    return str(path)


def test_report_verdict(tmp_path):
    base = [_score(tmp_path / f"base{s}.json", {"pit_deviation_pooled": 0.04 + 0.001 * s})
            for s in range(3)]
    d = _score(tmp_path / f"s0_{D.DEFAULT}.json", {"pit_deviation_pooled": 0.03})
    a = _score(tmp_path / "s0_shrink_mu_keep_n.json", {"pit_deviation_pooled": 0.05})
    r = D.report([d, a], base, tmp_path / "rep")
    assert r["verdict"] == "keep" and r["more_seeds"]
    a2 = _score(tmp_path / "s0b_shrink_mu_keep_n.json", {"pit_deviation_pooled": 0.02})
    assert D.report([d, a2], base, tmp_path / "rep2")["verdict"] == "replace"
    assert (tmp_path / "rep" / "ARM.tsv").read_text().count("\n") == len(D.METRICS) + 1
