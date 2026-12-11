"""Laptop tests of tools/t412/realism2.py (QC v2, set-level rule) on tiny simulated tracks (no real
data)."""
import copy
import csv
import hashlib
import json
import math

import h5py
import numpy as np
import pytest

from t412 import realism as RZ
from t412 import realism2 as R2

N = 12000                                    # chr21 bins of the fixture (300 kb)
COLS = ["measurement_id", "experiment", "assay", "assay_class", "cell", "in_eic", "unit",
        "layer", "arm_knob", "arm_value", "parent_measurement_id", "reads_subset_of",
        "depth_reads", "run_type", "read_length", "platform", "lab", "pipeline", "dedup",
        "mapq_threshold", "counts_path"]
CLASSES = {"narrow_histone": [f"N{i}" for i in range(6)],
           "broad_histone": [f"B{i}" for i in range(6)]}
TARGET = "N0"
FOLD = "ENCSR999FLD"
LAB, PLAT = "Lab A", "PLAT:1"
SCALE = 2000.0                               # reads per count on the fixture chromosome


def _smooth(rng, w):
    z = rng.normal(0, 1, N + w)
    s = np.convolve(z, np.ones(w) / np.sqrt(w), "valid")[:N]
    return s / s.std()


def _write(path, x):
    path.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(path, "w") as f:
        f["chr21"] = x


def _table(d, rows):
    d.mkdir(parents=True, exist_ok=True)
    with open(d / "measurements.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, COLS, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c, "") for c in COLS})


def _row(mid, exp, assay, cls, cell, path, depth, **kw):
    r = {"measurement_id": mid, "experiment": exp, "assay": assay, "assay_class": cls,
         "cell": cell, "in_eic": "train", "unit": "pooled", "layer": "uniform",
         "depth_reads": f"{depth:.0f}", "run_type": "single-ended", "read_length": "36",
         "platform": PLAT, "lab": LAB, "pipeline": "chip-seq-pipeline2", "dedup": "1",
         "mapq_threshold": "30", "counts_path": f"h5:{path}"}
    r.update(kw)
    return r


@pytest.fixture(scope="module")
def fx(tmp_path_factory):
    t = tmp_path_factory.mktemp("rz2")
    rng = np.random.default_rng(11)
    mapproxy = rng.normal(0, 1, N).astype(np.float32)
    gc = rng.uniform(0.3, 0.7, N).astype(np.float32)
    feat = t / "features.h5"
    with h5py.File(feat, "w") as f:
        g = f.create_group("mapproxy")
        g.attrs["cuts"] = np.linspace(-1, 1, 8)
        g["chr21"] = mapproxy
        v = np.ones(N, np.uint8)
        v[:80] = 0
        f["valid/chr21"] = v
        f["gc225/chr21"] = gc
    etas = {}
    for cls, assays in CLASSES.items():
        for a in assays:
            e = np.exp((1.4 if cls == "narrow_histone" else 0.7) * _smooth(rng, 40 if cls ==
                                                                          "narrow_histone"
                                                                          else 200))
            etas[a] = e / e.mean()
    avg = t / "average.h5"
    with h5py.File(avg, "w") as f:
        for a, e in etas.items():
            g = f.create_group(a)
            g.attrs["n_cells"] = 1
            g["chr21"] = e.astype(np.float32)

    def draw(a, depth):
        r = etas[a] * np.exp(0.6 * _smooth(rng, 40))
        return rng.poisson(depth / SCALE * r / r.sum()).astype(np.uint32)

    rows, k = [], 0
    for cls, assays in CLASSES.items():
        for a in assays:
            for i in range(14):
                k += 1
                e, mid = f"ENCSR{k:04d}", f"ENCSR{k:04d}.pooled.uniform.base"
                depth = 2.0 ** rng.uniform(23, 25)
                x = draw(a, depth)
                p = t / "real" / mid / "counts.h5"
                _write(p, x)
                split = "train" if i < 10 else "val"
                rl = str(rng.choice([36, 50, 76]))
                rows.append(_row(mid, e, a, cls, f"C{i}", p, depth, in_eic=split,
                                 read_length=rl))
                if split == "train":
                    for fr in ("0.50", "0.25", "0.125"):
                        vm = f"{e}.pooled.uniform.depth{fr}"
                        vp = t / "real" / vm / "counts.h5"
                        _write(vp, rng.binomial(x, float(fr)).astype(np.uint32))
                        rows.append(_row(vm, e, a, cls, f"C{i}", vp, depth * float(fr),
                                         arm_knob="depth", arm_value=fr,
                                         parent_measurement_id=mid, read_length=rl))
    fp = t / "real" / "fold" / "counts.h5"     # a fold track: never opened (file is broken)
    fp.parent.mkdir(parents=True)
    fp.write_bytes(b"not an h5")
    rows.append(_row(f"{FOLD}.pooled.uniform.base", FOLD, TARGET, "narrow_histone", "CF", fp,
                     2 ** 24))
    real = t / "tables" / "real"
    _table(real, rows)
    (real / "covariates.json").write_text(json.dumps({"vocab": {
        "lab": [LAB], "platform": [PLAT], "pipeline": ["chip-seq-pipeline2"]}}))
    excl = t / "fold.txt"
    excl.write_text(f"{FOLD}\n")

    def synset(name, tracks):
        """tracks: list of (counts array, depth_reads)."""
        srows = []
        for j, (x, d) in enumerate(tracks):
            mid = f"SYN{j:04d}{name}V0.pooled.uniform.base"
            p = t / "syn" / name / "measurements" / mid / "counts.h5"
            _write(p, x)
            srows.append(_row(mid, mid[:-20], TARGET, "narrow_histone", f"syn_c{j}", p, d))
        d = t / "syn" / name / "tables" / "synth"
        _table(d, srows)
        return d

    fresh = [(draw(TARGET, 2.0 ** 23.3), 2.0 ** 23.3) for _ in range(16)]
    low = [(rng.binomial(draw(TARGET, 2.0 ** 24), 0.125).astype(np.uint32), 2.0 ** 21)
           for _ in range(16)]
    shuf = [(rng.permutation(x), d) for x, d in fresh]
    av = [((2.0 ** 24 / SCALE) * etas[TARGET] / etas[TARGET].sum()).astype(np.float32),
          2.0 ** 24]
    sets = {"fresh": synset("fresh", fresh), "low": synset("low", low),
            "shuffle": synset("shuffle", shuf), "avg": synset("avg", [av] * 16)}

    # calibration, with a spy on the loader and on the tuning step
    val_paths = {R2.CM._strip(r["counts_path"]) for r in rows if r["in_eic"] == "val"}
    log, orig_load, orig_tune = [], R2.load_track, R2.tune

    def spy_load(path, F):
        log.append(("load", str(path)))
        return orig_load(path, F)

    def spy_tune(*a, **kw):
        log.append(("tune", "start"))
        out = orig_tune(*a, **kw)
        log.append(("tune", "end"))
        return out

    R2.load_track, R2.tune = spy_load, spy_tune
    try:
        cal = R2.calibrate(real, feat, excl, t / "cal", expect_high_weight=None,
                          rule={"power_draws": 1, "floor_draws": 10, "gate_draws": 10,
                                "wrong_sets": 50})
    finally:
        R2.load_track, R2.tune = orig_load, orig_tune
    return {"t": t, "feat": feat, "excl": excl, "real": real, "sets": sets, "avg": avg,
            "cal": cal, "cal_path": t / "cal" / "qc2_calibration.json", "log": log,
            "val_paths": val_paths}


def _run(fx, name, **kw):
    return R2.run(fx["real"], fx["sets"][name], fx["feat"], fx["excl"], fx["cal_path"],
                  fx["t"] / "out" / name, expect_high_weight=None, average=fx["avg"], **kw)


# ----------------------------------------------------------------------------- pure functions

def test_w1_hand_case():
    e = lambda v: RZ._ecdf(np.asarray(v, float))  # noqa: E731
    assert R2.w1_ecdf(e([0, 1]), e([0, 2])) == pytest.approx(0.5)
    assert R2.w1_ecdf(e([0, 0, 3]), e([1, 1, 1])) == pytest.approx((1 + 1 + 2) / 3)
    rng = np.random.default_rng(0)
    a, b = rng.normal(0, 1, 400), rng.normal(0.7, 1, 300)
    qs = np.linspace(0, 1, 200001)[1:-1]       # integral of |F_a^-1 - F_b^-1|
    direct = np.mean(np.abs(np.quantile(a, qs, method="inverted_cdf")
                            - np.quantile(b, qs, method="inverted_cdf")))
    assert R2.w1_ecdf(e(a), e(b)) == pytest.approx(direct, rel=1e-3)
    # the quantile-grid forms used for scoring agree with the exact ones
    assert R2.w1_q(R2.qfun(e(a)), R2.qfun(e(b))) == pytest.approx(direct, rel=1e-2)
    assert R2.w1_q(R2.qfun(e([0, 1])), R2.qfun(e([0, 2]))) == pytest.approx(0.5)


def _stub():
    q = {"high_weight": ["A"], "cells": [{"assay": "A", "in_real_support": True, "n_syn": 20,
                                          "n_gated": 20, "gated_share": 1.0}],
         "calibration": {"qc2": "calibrated"}, "alpha": 0.10,
         "floor": {"stats": {k: {"floor": 0.5} for k in R2.GATE_STATS}, "status": "calibrated"},
         "assays": {"A": {"n_syn_gated": 20, "pass": False, "layers": {
             "validity": {"status": "pass"}, "marginals": {"status": "pass"},
             "correlation": {"status": "pass"}, "count_model": {"status": "not run"}}}}}
    cm = {"assays": {"A": {"status": "pass"}}, "calibration": {"status": "calibrated"}}
    ef = {"covariates": {k: {"status": "pass"} for k in R2.EFFECT_KEYS},
          "calibration": {"status": "calibrated"}}
    return q, cm, ef


def test_gate_statuses_on_stubs():
    q, cm, ef = _stub()
    assert R2.apply_gate(copy.deepcopy(q), cm, ef)["gate"]["status"] == "pass"
    g = R2.apply_gate(copy.deepcopy(q), cm, None)["gate"]
    assert g["status"] == "incomplete"         # effects not run
    lax = copy.deepcopy(cm)
    lax["calibration"]["status"] = "too lax"
    assert R2.apply_gate(copy.deepcopy(q), lax, ef)["gate"]["status"] == "uncalibrated"
    bad = copy.deepcopy(cm)
    bad["assays"]["A"]["status"] = "fail"
    g = R2.apply_gate(copy.deepcopy(q), bad, ef)["gate"]
    # D36: one failing high-weight assay of one is within the "<= 2 fail" bar
    assert g["status"] == "pass" and g["failing_assays"] == ["A"] and g["n_hw_fail"] == 1
    few = copy.deepcopy(q)
    few["assays"]["A"]["n_syn_gated"] = 15
    g = R2.apply_gate(few, cm, ef)["gate"]
    assert g["status"] == "incomplete" and g["missing_high_weight"] == ["A"]
    short = copy.deepcopy(q)
    short["cells"][0].update(n_gated=15, gated_share=0.75)
    assert R2.apply_gate(short, cm, ef)["gate"]["status"] == "incomplete"


def test_gate_components():
    q, cm, ef = _stub()
    e2 = copy.deepcopy(ef)
    e2["covariates"]["readlen"]["status"] = "not testable"
    g = R2.apply_gate(copy.deepcopy(q), cm, e2)["gate"]
    assert g["status"] == "pass" and g["untested_components"] == ["readlen"]
    e3 = copy.deepcopy(ef)
    e3["covariates"]["depth0.25"]["status"] = "fail"
    g = R2.apply_gate(copy.deepcopy(q), cm, e3)["gate"]
    assert g["status"] == "fail" and g["failed_components"] == ["depth"]
    g = R2.apply_gate(copy.deepcopy(q), cm, e3, unwired=["depth"])["gate"]
    assert g["status"] == "pass" and g["unwired"] == ["depth"]
    e4 = copy.deepcopy(ef)
    e4["covariates"]["runtype"]["status"] = "fail"   # not wired: reported, never gated
    assert R2.apply_gate(copy.deepcopy(q), cm, e4)["gate"]["status"] == "pass"


def test_val_tracks_not_read_during_tuning(fx):
    log = fx["log"]
    end = log.index(("tune", "end"))
    before = {p for kind, p in log[:end] if kind == "load"}
    after = {p for kind, p in log[end:] if kind == "load"}
    assert before and not (before & fx["val_paths"])
    assert fx["val_paths"] <= after
    assert all("/real/fold/" not in p for _, p in log)   # the fold track was never opened


def test_nearest_cov_relaxes_run_type_and_read_length():
    sup = {"narrow_histone": {"run_types": {"single-ended": 10, "paired-ended": 1},
                              "read_length": [36, 76], "log2_depth": [20.0, 26.0]}}
    c = {"log2_depth": 24.0, "read_length": 150.0, "run_type": "paired-ended",
         "run_type_pe": 1.0, "dedup": 1.0, "mapq0": 0.0}
    cr, relaxed, reason = R2.nearest_cov("narrow_histone", c, sup)
    assert reason == "" and relaxed == ["run type", "read length"]
    assert cr["run_type"] == "single-ended" and cr["run_type_pe"] == 0.0
    assert cr["read_length"] == 76.0 and c["read_length"] == 150.0   # input untouched
    assert R2.nearest_cov("narrow_histone", dict(c, log2_depth=27.0), sup)[2] == "depth"
    assert R2.nearest_cov("other", c, sup)[2] == "class"
    ok = dict(c, run_type="single-ended", run_type_pe=0.0, read_length=36.0)
    assert R2.nearest_cov("narrow_histone", ok, sup)[1:] == ([], "")


# ----------------------------------------------------------------------------- set test

def test_set_test_exact_enumeration_and_floor():
    rng = np.random.default_rng(0)
    vs, vr = rng.normal(0, 1, (2, 3)), rng.normal(0, 1, (8, 3))
    t = R2.set_test(np.vstack([vs, vr]), 2, perms=2000)
    assert t["exact"] and t["n_splits"] == math.comb(10, 2)
    assert np.all((t["p"] > 0) & (t["p"] <= 1)) and np.all(t["p_adj"] >= t["p"] - 1e-12)
    # one track against 15, 11 statistics: no split reaches adjusted p <= 0.10 (not testable)
    one = R2.set_test(rng.normal(0, 1, (16, 11)), 1)
    assert one["floor"] > 0.10 and not R2.verdict(one, 0.10)["testable"]
    # Wasserstein-1 between the sets, by hand: {0, 1} vs {0, 2, 4} on one column
    t = R2.set_test([[0.0], [1.0], [0.0], [2.0], [4.0]], 2)
    assert t["d"][0] == pytest.approx(np.mean(np.abs(np.quantile([0, 1], (np.arange(6) + .5) / 6,
                                                                 method="inverted_cdf")
                                                     - np.quantile([0, 2, 4], (np.arange(6) + .5)
                                                                   / 6, method="inverted_cdf"))))


def test_set_test_real_sets_pass_at_nominal_and_shift_fails():
    rng = np.random.default_rng(1)
    K, ok = 11, []
    cov = 0.5 * np.ones((K, K)) + 0.5 * np.eye(K)          # correlated statistics
    Lc = np.linalg.cholesky(cov)
    for i in range(300):
        X = rng.normal(0, 1, (26, K)) @ Lc.T
        t = R2.set_test(X, 16, perms=400, seed=i)
        ok.append(R2.verdict(t, 0.10)["pass"])
    rate = float(np.mean(ok))
    assert 0.84 <= rate <= 0.96, rate                     # exact test: 0.90, SE 0.017
    X = rng.normal(0, 1, (26, K))
    X[:16, 3] += 1.5                                      # one statistic shifted
    t = R2.set_test(X, 16, perms=400)
    v = R2.verdict(t, 0.10)
    assert not v["pass"] and t["p_adj"][3] <= 0.10
    X = rng.normal(0, 1, (26, K))
    X[0, 2] = np.nan                                      # undefined synthetic value fails
    assert R2.set_test(X, 16, perms=100)["p_adj"][2] == 0.0
    X = rng.normal(0, 1, (26, K))
    X[16:, 5] = np.nan                                    # no real values: statistic not run
    assert np.isnan(R2.set_test(X, 16, perms=100)["p_adj"][5])


def test_set_test_relational_column_is_exact():
    # the value of a track is its median distance to the real side; with a fixed real side,
    # real tracks (measured against n - 1 others) look farther apart than fresh draws. The
    # per-split recomputation keeps real sets at the nominal rate
    rng = np.random.default_rng(2)
    ok = []
    for i in range(300):
        z = rng.normal(0, 1, (22, 2))
        Dm = np.sqrt(((z[:, None, :] - z[None, :, :]) ** 2).sum(-1))
        np.fill_diagonal(Dm, np.nan)
        X = np.column_stack([z[:, 0], np.zeros(22)])
        t = R2.set_test(X, 12, {1: Dm}, perms=300, seed=i)
        ok.append(R2.verdict(t, 0.10)["pass"])
    assert 0.84 <= float(np.mean(ok)) <= 0.96, np.mean(ok)
    z = rng.normal(0, 1, (22, 2))
    z[:12] *= 3.0                                        # a too-spread set: far from the real side
    Dm = np.sqrt(((z[:, None, :] - z[None, :, :]) ** 2).sum(-1))
    np.fill_diagonal(Dm, np.nan)
    t = R2.set_test(np.zeros((22, 1)), 12, {0: Dm}, perms=300)
    assert t["p_adj"][0] <= 0.10


def test_levels():
    assert R2.floor_grid(23.99) == 23.75 and R2.floor_grid(24.0) == 24.0
    assert R2.base_level(list(np.linspace(23, 26, 11))) == 23.25   # q10 = 23.3
    assert R2.set_level(23.25, [24.6, 23.1]) == 23.0
    assert R2.set_level(23.25, [24.6]) == 23.25
    assert R2.set_level(None, [24.0]) is None


# ----------------------------------------------------------------------------- calibration

def test_calibration_in_band(fx):
    cal = fx["cal"]
    tr = cal["training"]
    assert tr["n_sets"] == 12 * 25 and tr["n_testable"] >= 0.9 * tr["n_sets"]
    assert all(e["m"] == 5 for e in tr["events"])        # min(16, 10 // 2)
    lo, hi = R2.BAND
    assert lo <= tr["rate"] <= hi, tr["rate"]
    assert cal["rule"]["alpha"] in cal["rule"]["alpha_grid"]
    ca = cal["calibration"]
    assert ca["status"] in ("calibrated", "too strict", "too lax")
    assert cal["val"]["n_tracks"] == 48 and cal["val"]["n_sets"] == 12
    assert all(e["m"] == 4 for e in cal["val"]["events"])
    for k in R2.GATE_STATS:                               # unadjusted per-statistic rates
        assert 0.75 <= ca["per_stat"][k]["rate"] <= 1.0, (k, ca["per_stat"][k])
    # power: real tracks of another assay; across classes they always fail
    pw = cal["power"]
    assert pw["n_testable"] == 12 * 11
    cross = [v for k, v in pw["pairs"].items() if k[0] != k.split(" as ")[1][0]]
    assert cross and min(cross) == 1.0
    md = (fx["t"] / "cal" / "CALIBRATION.md").read_text()
    assert md.splitlines()[-1].startswith("Calibration: ")
    js = json.loads(fx["cal_path"].read_text())
    assert js["schema"] == "t412.qc2cal.v2" and js["n_excluded_experiments"] == 1
    assert fx["cal_path"].stat().st_size < 1 << 20


# ----------------------------------------------------------------------------- run

def _gate_status(st):
    return {k: st[k]["status"] for k in R2.GATE_STATS}


def _stats(a):
    return dict(a["layers"]["marginals"]["stats"], **{R2.CORR: a["layers"]["correlation"]})


def test_fresh_draw_passes(fx):
    q = _run(fx, "fresh")
    a = q["assays"][TARGET]
    assert a["n_syn_gated"] == 16 and a["high_weight"] and a["testable"]
    assert a["n_real"] >= 8 and a["set_log2_depth"] <= 23.25
    assert a["layers"]["validity"]["status"] == "pass"
    assert set(_gate_status(_stats(a)).values()) == {"pass"}, _gate_status(_stats(a))
    assert a["layers"]["count_model"]["status"] == "not run"
    assert q["gate"]["status"] == ("incomplete" if q["calibration"]["qc2"] == "calibrated"
                                   else "uncalibrated")
    assert a["layers"]["diversity"]["syn_logsd_peak"] is not None


def test_thinned_track_passes(fx):
    a = _run(fx, "low")["assays"][TARGET]
    assert a["n_syn_gated"] == 16 and a["set_log2_depth"] == 21.0
    st = _stats(a)
    for k in R2.MARG_GATE:
        assert st[k]["status"] == "pass" and st[k]["ref"] == "set depth", (k, st[k])


def test_shuffled_track_fails_acf(fx):
    a = _run(fx, "shuffle")["assays"][TARGET]
    st = a["layers"]["marginals"]
    assert st["status"] == "fail"
    for k in ("acf_25bp", "acf_100bp"):           # fixture signal decorrelates by 1 kb
        assert st["stats"][k]["status"] == "fail"


def test_average_copy_fails(fx):
    # 16 copies of the Average: too smooth (acf, top1_share) and too close to the real tracks.
    # Correlation is not required to fail: the copies correlate 1 with each other, so splits that
    # put copies on the real side widen its null (the exact test trades this power for validity)
    a = _run(fx, "avg")["assays"][TARGET]
    st = _stats(a)
    assert a["layers"]["marginals"]["status"] == "fail"
    for k in ("acf_25bp", "acf_100bp", "top1_share", "w1_log1p_cpm_1kb"):
        assert st[k]["sig"], (k, st[k])                   # significant (adjusted p <= alpha)
    for k in ("acf_25bp", "acf_100bp"):                   # and far above the D36 floor
        assert st[k]["status"] == "fail", (k, st[k])
    c = a["layers"]["correlation"]
    assert c["syn_median"] > c["real_q95"], c
    assert a["layers"]["validity"]["status"] == "fail"   # float counts
    assert "integer" in a["layers"]["validity"]["invalid"]


def test_outputs_and_gate_cmd(fx, tmp_path):
    q = _run(fx, "fresh")
    out = fx["t"] / "out" / "fresh"
    assert q["schema"] == "t412.qc2.v2" and q["nominal"] == 0.9
    assert len(q["calibration_sha256"]) == 64
    tail = (out / "QC2.md").read_text().splitlines()[-4:]
    assert tail[0].startswith("Ungated share: 0.000 (")
    assert tail[1].startswith("Calibration: ")
    assert tail[2].startswith("Assays passing: ") and " high-weight; " in tail[2]
    cal_ok = q["calibration"]["qc2"] == "calibrated"
    assert tail[3] == ("Gate: incomplete" if cal_ok else "Gate: uncalibrated")
    with open(out / "qc2_tracks.tsv") as fh:
        tr = list(csv.DictReader(fh, delimiter="\t"))
    assert len(tr) == 16 and all(r["acf_25bp"] and r["set_log2_depth"] for r in tr)
    assert (out / "qc2.json").stat().st_size < 1 << 20
    cm = tmp_path / "cm.json"
    cm.write_text(json.dumps({"assays": {TARGET: {"status": "pass"}},
                              "calibration": {"status": "calibrated"}}))
    ef = tmp_path / "ef.json"
    ef.write_text(json.dumps({"covariates": {k: {"status": "pass"} for k in R2.EFFECT_KEYS},
                              "calibration": {"status": "calibrated"}}))
    rc = R2.main(["gate", "--qc2", str(out / "qc2.json"), "--count-model", str(cm),
                  "--effects", str(ef)])
    lines = (out / "QC2.md").read_text().splitlines()
    assert lines[-4] == tail[0] and lines[-1].startswith("Gate: ")
    q2 = json.loads((out / "qc2.json").read_text())
    assert q2["assays"][TARGET]["layers"]["count_model"]["status"] == "pass"
    # 11 other high-weight assays have no synthetic tracks
    assert q2["gate"]["missing_high_weight"] and rc == 1
    assert lines[-1] == ("Gate: incomplete" if cal_ok else "Gate: uncalibrated")


def test_run_cli(fx):
    out = fx["t"] / "out" / "cli"
    rc = R2.main(["run", "--real", str(fx["real"]), "--synthetic", str(fx["sets"]["fresh"]),
                  "--features", str(fx["feat"]), "--exclude", str(fx["excl"]),
                  "--calibration", str(fx["cal_path"]), "--out", str(out),
                  "--expect-high-weight", "12", "--workers", "2"])
    assert rc == 0 and (out / "qc2.json").is_file()
    a = json.loads((out / "qc2.json").read_text())["assays"][TARGET]
    b = json.loads((fx["t"] / "out" / "fresh" / "qc2.json").read_text())["assays"][TARGET]
    for k in R2.MARG_GATE:                     # workers do not change the result
        assert math.isclose(a["layers"]["marginals"]["stats"][k]["p_adj"],
                            b["layers"]["marginals"]["stats"][k]["p_adj"])


def test_nan_rate_is_not_measurable():
    assert R2._status(float("nan")) == "not measurable"
    assert R2._status(None) == "not measurable"
    assert R2._status(0.9) == "calibrated" and R2._status(0.5) == "too strict"
    q, cm, ef = _stub()
    q["calibration"]["qc2"] = "not measurable"
    q = R2.apply_gate(q, cm, ef)
    assert q["gate"]["status"] == "uncalibrated"
    q.update(ungated_share=0.0)
    assert R2.tail_lines(q)[1].startswith("Calibration: not measurable")


def test_gating_relaxes_settings_and_thins_deep_tracks():
    sup = {"narrow_histone": {"run_types": {"single-ended": 10}, "read_length": [36, 36],
                              "log2_depth": [20.0, 25.0]}}
    row = {"assay": "A", "assay_class": "narrow_histone", "cell": "S", "depth_reads": str(2 ** 24),
           "run_type": "single-ended", "read_length": "36"}
    assert R2.gating(row, {}, sup) == {"gated": True, "reason": "", "nearest": []}
    deep = dict(row, depth_reads=str(2 ** 26), read_length="150")
    assert R2.gating(deep, {}, sup) == {"gated": True, "reason": "",
                                        "nearest": ["read length", "depth"]}
    shallow = dict(row, depth_reads=str(2 ** 19))
    assert R2.gating(shallow, {}, sup)["reason"] == "depth"


def test_paired_end_track_gated_by_nearest_settings(fx, tmp_path):
    rng = np.random.default_rng(5)
    srows = []
    for j in range(4):
        x = rng.poisson(2.0 ** 23.3 / SCALE / N, N).astype(np.uint32)
        mid = f"SYNPE{j:04d}V0.pooled.uniform.base"
        p = tmp_path / "pe" / mid / "counts.h5"
        _write(p, x)
        srows.append(_row(mid, mid[:-20], TARGET, "narrow_histone", f"pe{j}", p, 2.0 ** 23.3,
                          run_type="paired-ended", read_length="150"))
    d = tmp_path / "pe" / "tables" / "synth"
    _table(d, srows)
    q = R2.run(fx["real"], d, fx["feat"], fx["excl"], fx["cal_path"], tmp_path / "out",
               expect_high_weight=None)
    a = q["assays"][TARGET]
    assert a["n_syn_gated"] == 4 and a["n_syn_nearest"] == 4
    assert q["ungated_share"] == 0.0 and q["nearest_share"] == 1.0
    assert q["nearest_axes"] == {"run type": 4, "read length": 4}
    assert all(c["nearest_settings"] for c in q["cells"])
    # flat Poisson tracks: no signal, the set fails
    assert a["layers"]["marginals"]["status"] == "fail" or \
        a["layers"]["correlation"]["status"] == "fail"
    md = (tmp_path / "out" / "QC2.md").read_text()
    assert "Nearest settings (D27): 1.000" in md and "| nearest settings |" in md
    with open(tmp_path / "out" / "qc2_tracks.tsv") as fh:
        assert {r["nearest"] for r in csv.DictReader(fh, delimiter="\t")} == {"run type,read length"}


# ----------------------------------------------------------------------------- gate bar D36

def _stat(p_adj, distance, q05=0.0, q95=1.0, status=None):
    return {"n_syn": 20, "n_real": 15, "syn_median": 0.5, "real_median": 0.5, "real_q05": q05,
            "real_q95": q95, "distance": distance, "p": p_adj, "p_adj": p_adj, "ref": "set depth",
            "status": status or ("fail" if p_adj <= 0.10 else "pass")}


def _assay(stats):
    corr = stats.pop(R2.CORR)
    return {"n_syn_gated": 20, "pass": False, "high_weight": True, "layers": {
        "validity": {"status": "pass"},
        "marginals": {"status": "fail" if any(v["status"] == "fail" for v in stats.values())
                      else "pass", "stats": stats},
        "correlation": corr, "count_model": {"status": "pass"}}}


def _q8(n_fail, distance=0.9):
    """A qc2 stub with 8 high-weight assays; the first n_fail have acf_25bp significant with the
    given set distance (real 5-95 % range 1)."""
    hw = [f"A{i}" for i in range(8)]
    q = {"high_weight": hw, "alpha": 0.10, "cells": [],
         "calibration": {"qc2": "calibrated"},
         "floor": {"stats": {k: {"floor": 0.5} for k in R2.GATE_STATS}, "status": "calibrated"},
         "assays": {}}
    for i, a in enumerate(hw):
        st = {k: _stat(0.8, 0.01) for k in R2.GATE_STATS}
        if i < n_fail:
            st["acf_25bp"] = _stat(0.01, distance)
        q["assays"][a] = _assay(st)
    cm = {"assays": {a: {"status": "pass"} for a in hw}, "calibration": {"status": "calibrated"}}
    ef = {"covariates": {k: {"status": "pass"} for k in R2.EFFECT_KEYS},
          "calibration": {"status": "calibrated"}}
    return q, cm, ef


def test_tiny_significant_difference_under_floor_does_not_fail():
    q, cm, ef = _q8(8, distance=0.02)            # significant everywhere, effect 0.02 < 0.5
    g = R2.apply_gate(q, cm, ef)["gate"]
    assert g["status"] == "pass" and g["n_hw_fail"] == 0 and g["gate_rule"] == R2.GATE_RULE
    a = q["assays"]["A0"]
    assert a["pass"] and a["fail_sig_only"] == ["acf_25bp"]
    assert a["effect"]["acf_25bp"] == pytest.approx(0.02) and a["floor"]["acf_25bp"] == 0.5
    s = a["layers"]["marginals"]["stats"]["acf_25bp"]
    assert s["sig"] and s["status"] == "pass"
    # the same distance in units of a narrow real range clears the floor
    q, cm, ef = _q8(1, distance=0.02)
    q["assays"]["A0"]["layers"]["marginals"]["stats"]["acf_25bp"]["real_q95"] = 0.03
    g = R2.apply_gate(q, cm, ef)["gate"]
    assert g["failing_assays"] == ["A0"] and g["status"] == "pass"   # 1 of 8 fails: still pass
    # idempotent: a second gate pass gives the same verdict
    assert R2.apply_gate(q, cm, ef)["gate"]["failing_assays"] == ["A0"]


def test_three_failing_assays_fail_the_gate():
    for n, want in ((0, "pass"), (2, "pass"), (3, "fail"), (8, "fail")):
        q, cm, ef = _q8(n)
        g = R2.apply_gate(q, cm, ef)["gate"]
        assert g["n_hw_fail"] == n and g["status"] == want, (n, g)
        assert g["assay_bar"] == ("pass" if n <= R2.MAX_HW_FAIL else "fail")
    q, cm, ef = _q8(2)
    ef["covariates"]["nodedup"]["status"] = "fail"       # the effects verdict is unchanged
    assert R2.apply_gate(q, cm, ef)["gate"]["status"] == "fail"
    q, cm, ef = _q8(0)
    del q["floor"]                                       # no floor: never a silent pass
    assert R2.apply_gate(q, cm, ef)["gate"]["status"] == "incomplete"


def test_floor_fail_and_effect_size():
    floors = {k: 0.5 for k in R2.GATE_STATS}
    pa = [0.5] * len(R2.GATE_STATS)
    ef = [0.1] * len(R2.GATE_STATS)
    assert not R2.floor_fail(pa, ef, 0.01, 0.10, floors)["fail"]
    pa[0], ef[0] = 0.01, 0.4
    x = R2.floor_fail(pa, ef, 0.01, 0.10, floors)
    assert not x["fail"] and x["fail_sig_only"] == [R2.GATE_STATS[0]]
    ef[0] = 0.6
    assert R2.floor_fail(pa, ef, 0.01, 0.10, floors)["fail_stats"] == [R2.GATE_STATS[0]]
    assert R2.floor_fail(pa, [0.1] * 11, 0.01, 0.10, None)["fail"]      # no floor: p alone
    assert not R2.floor_fail(pa, ef, 0.5, 0.10, floors)["testable"]
    assert R2.effect_size(None, 1.0) == math.inf and R2.effect_size(0.2, 0.0) == math.inf
    assert R2.effect_size(0.0, 0.0) == 0.0 and R2.effect_size(0.3, 0.6) == pytest.approx(0.5)
    assert R2._poisson_binom_pass([0.0] * 8, 2) == 1.0
    assert R2._poisson_binom_pass([1.0] * 3 + [0.0] * 5, 2) == 0.0


def test_floor_is_computed_from_real_sets_only(fx):
    cal = fx["cal"]
    fb = cal["floor"]
    ev = fb["events"]
    assert fb["n_floor_sets"] == len(ev["floor"]) == 12 * 10
    assert all(e["kind"] == "floor" and e["from"] == e["assay"] for e in ev["floor"])
    assert all(e["kind"] == "gate" for e in ev["gate"]) and len(ev["gate"]) == 12 * 10
    # the floor is the 0.95 quantile over the floor batch alone (the gate batch is held out)
    re = R2.compute_floor(ev["floor"], 0.95)
    for k in R2.GATE_STATS:
        assert fb["stats"][k]["floor"] == pytest.approx(re[k]["floor"]), k
        assert fb["stats"][k]["floor"] > 0
    assert R2.compute_floor(ev["gate"], 0.95) != re
    gt = fb["gate_test"]
    assert gt["n_sets"] == 10 and 0.0 <= gt["rate"] <= 1.0
    assert gt["rate"] >= gt["no_floor"]["rate"]
    assert fb["status"] in ("calibrated", "too strict")
    assert fb["power"]["wrong_sets"] == 50
    js = json.loads(fx["cal_path"].read_text())
    assert js["floor"]["stats"] == fb["stats"] and fx["cal_path"].stat().st_size < 1 << 20
    # scoring a synthetic set reads the floor; it never changes it
    q = _run(fx, "fresh")
    assert {k: v["floor"] for k, v in q["floor"]["stats"].items()} == \
        {k: v["floor"] for k, v in fb["stats"].items()}
    assert q["floor"]["sha256"] == q["calibration_sha256"]
    assert "fail_sig_only" in q["assays"][TARGET] and q["gate"]["gate_rule"] == R2.GATE_RULE


# ----------------------------------------------------------------------------- D37 floor quantile

def _ev(assay, draw, p, eff, kind="gate"):
    return {"kind": kind, "assay": assay, "from": assay, "draw": draw, "floor": 0.01,
            "p_adj": [p] + [1.0] * (len(R2.GATE_STATS) - 1),
            "effect": [eff] + [0.0] * (len(R2.GATE_STATS) - 1)}


def test_with_draws_numbers_each_assay_in_order():
    evs = [{"assay": "A"}, {"assay": "B"}, {"assay": "A"}, {"assay": "B", "draw": 7}]
    assert [e["draw"] for e in R2.with_draws(evs)] == [0, 0, 1, 7]
    assert "draw" not in evs[0]                                   # input untouched


def test_tune_floor_q_picks_rate_closest_to_target_ties_low():
    hw = ["A", "B", "C"]
    fl = [_ev(a, d, 1.0, e, "floor") for d, e in enumerate(np.linspace(0, 1, 101))
          for a in hw]                                    # floor q of stat 0 = q itself
    # tuning: 10 draws; in draw d, all 3 assays are significant with effect d / 10, so a draw
    # fails the "<= 2 of 3" bar when its effect exceeds the floor (effect > q)
    tune = [_ev(a, d, 0.01, d / 10) for d in range(10) for a in hw]
    t = R2.tune_floor_q(fl, tune, hw, 0.10, grid=(0.0, 0.25, 0.5, 0.75, 0.95), target=0.5)
    rates = {r["q"]: r["rate"] for r in t["grid"]}
    assert rates[0.0] == pytest.approx(0.1) and rates[0.95] == pytest.approx(1.0)
    assert t["q"] == 0.5 and t["rate"] == pytest.approx(0.6)       # |0.6-0.5| < |0.3-0.5|
    assert t["no_floor_rate"] == pytest.approx(0.0)
    # a target below every reachable rate: ties at the lowest rate go to the lowest q
    flat = [_ev(a, d, 1.0, 0.0) for d in range(10) for a in hw]
    t2 = R2.tune_floor_q(fl, flat, hw, 0.10, grid=(0.0, 0.5, 0.9), target=0.9)
    assert t2["q"] == 0.0 and t2["rate"] == 1.0 and t2["reachable"] == [1.0, 1.0]


def test_refloor_reads_real_events_only_and_keeps_the_old_values(fx, tmp_path):
    src = fx["cal_path"]
    before = src.read_bytes()
    res = R2.refloor(src, tmp_path / "rf", grid=(0.0, 0.5, 0.95))
    assert src.read_bytes() == before                           # the source is never touched
    fb, old = res["floor"], fx["cal"]["floor"]
    q = fb["tuning"]["q"]
    assert q in (0.0, 0.5, 0.95) and fb["quantile"] == q and res["rule"]["floor_q"] == q
    # floor values come from the floor batch alone, at the chosen quantile
    re = R2.compute_floor(old["events"]["floor"], q)
    assert {k: v["floor"] for k, v in fb["stats"].items()} == \
        pytest.approx({k: v["floor"] for k, v in re.items()})
    # the quantile is tuned on the training batch: recompute it from those events
    tr = R2.with_draws(fx["cal"]["training"]["events"])
    assert all(e["kind"] == "train" for e in tr)
    t = R2.tune_floor_q(old["events"]["floor"], tr, fx["cal"]["high_weight"],
                        fx["cal"]["calibration"]["alpha"], (0.0, 0.5, 0.95))
    assert t["q"] == q
    # the replaced quantile is reproduced from the same events, and reported beside the new one
    assert fb["previous"]["quantile"] == old["quantile"]
    assert fb["previous"]["gate_rate"] == old["gate_test"]["rate"]
    assert set(fb["power"]["target_fail"]) <= set(fx["cal"]["high_weight"])
    assert [c["q"] for c in fb["confirm"]] == [0.0, 0.5, 0.95]
    js = json.loads((tmp_path / "rf" / "qc2_calibration.json").read_text())
    assert js["refloor"]["from_sha256"] == hashlib.sha256(before).hexdigest()
    assert (tmp_path / "rf" / "qc2_calibration.json").stat().st_size < 1 << 20
    md = (tmp_path / "rf" / "CALIBRATION.md").read_text()
    assert "## Floor quantile D37" in md and md.rstrip().splitlines()[-1].startswith("Calibration: ")
    # a synthetic set scored with the new floor reads it unchanged
    fr = R2.floor_ref(js, tmp_path / "rf" / "qc2_calibration.json")
    assert fr["quantile"] == q and fr["stats"] == js["floor"]["stats"]
