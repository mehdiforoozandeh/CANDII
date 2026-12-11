"""Laptop tests of tools/t412/realism2.py (QC v2) on tiny simulated tracks (no real data)."""
import copy
import csv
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
        cal = R2.calibrate(real, feat, excl, t / "cal", expect_high_weight=None)
    finally:
        R2.load_track, R2.tune = orig_load, orig_tune
    return {"t": t, "feat": feat, "excl": excl, "real": real, "sets": sets, "avg": avg,
            "cal": cal, "cal_path": t / "cal" / "qc2_calibration.json", "log": log,
            "val_paths": val_paths}


def _run(fx, name, **kw):
    return R2.run(fx["real"], fx["sets"][name], fx["feat"], fx["excl"], fx["cal_path"],
                  fx["t"] / "out" / name, expect_high_weight=None, average=fx["avg"], **kw)


# ----------------------------------------------------------------------------- pure functions

def test_need_hand_values():
    assert R2.need(1, 1) == 1                  # P(>=1) = 0.9 >= 0.9
    assert R2.need(1, 2) == 0                  # 0.9 < 0.95
    assert R2.need(2, 1) == 1                  # P(>=2) = 0.81 < 0.9 <= P(>=1) = 0.99
    assert R2.need(10, 1) == 8                 # P(>=9) = 0.7361, P(>=8) = 0.9298
    assert R2.need(16, 11) == 11               # P(>=12) = 0.9830 < 0.9909 <= P(>=11) = 0.9967
    assert R2.need(0, 11) == 0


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
    ma, mb = ({"e25": e(x), "q25": R2.qfun(e(x))} for x in (a, b))
    assert R2.ks_q(ma, mb, "25") == pytest.approx(RZ.ks_ecdf(e(a), e(b)), abs=1e-3)


def test_depth_levels():
    lv = R2.depth_levels([20.0, 20.1, 20.2, 22.0, 22.1, 25.0], max_levels=2, tol=0.25)
    assert lv == [20.0, 22.0]
    assert len(R2.depth_levels(np.arange(0, 10, 0.5), 6, 0.25)) == 6


def _stub():
    q = {"high_weight": ["A"], "cells": [{"assay": "A", "in_real_support": True, "n_syn": 20,
                                          "n_gated": 20, "gated_share": 1.0}],
         "calibration": {"qc2": "calibrated"},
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
    assert g["status"] == "fail" and g["failing_assays"] == ["A"]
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


# ----------------------------------------------------------------------------- calibration

def test_calibration_in_band(fx):
    tc = fx["cal"]["tuning_cv"]
    assert tc["n_events"] == 2000              # resampled 16-track events (gate unit)
    lo, hi = R2.BAND
    assert lo <= tc["assay_pass_rate"] <= hi, tc
    ca = fx["cal"]["calibration"]
    assert ca["n_heldout_real"] == 48 and ca["status"] in ("calibrated", "too strict", "too lax")
    assert ca["events"]["16"]["n_pool"] == ca["n_gated"] and ca["events"]["16"]["n_events"] > 0
    assert fx["cal"]["interval"]["corr_resid"]["n"] >= 10
    assert all(0.5 <= v <= 1.0 for v in ca["per_stat_coverage"].values()), ca
    md = (fx["t"] / "cal" / "CALIBRATION.md").read_text()
    assert md.splitlines()[-1].startswith("Calibration: ")
    js = json.loads(fx["cal_path"].read_text())
    assert js["schema"] == "t412.qc2cal.v1" and js["n_excluded_experiments"] == 1
    assert set(js["regression"]) == set(R2.STRUCT)


def test_val_tracks_not_read_during_tuning(fx):
    log = fx["log"]
    end = log.index(("tune", "end"))
    before = {p for kind, p in log[:end] if kind == "load"}
    after = {p for kind, p in log[end:] if kind == "load"}
    assert before and not (before & fx["val_paths"])
    assert fx["val_paths"] <= after
    assert all("/real/fold/" not in p for _, p in log)   # the fold track was never opened


# ----------------------------------------------------------------------------- run

def test_fresh_draw_passes(fx):
    q = _run(fx, "fresh")
    a = q["assays"][TARGET]
    assert a["n_syn_gated"] == 16 and a["high_weight"]
    assert a["layers"]["validity"]["status"] == "pass"
    # a real-like set passes all 11 gate statistics with probability near 0.9 by construction
    # (calibrated rule), so allow chance failures, never in W1 or short acf. Since C13r the
    # per-track coverage is tuned so that a 16-track event passes at 0.90 (here 0.86 per
    # track), and the 16 fresh tracks share one depth and one reference set, so their in/out
    # counts are dependent: allow two
    st = dict(a["layers"]["marginals"]["stats"], **{R2.CORR: a["layers"]["correlation"]})
    fails = [k for k in R2.GATE_STATS if st[k]["status"] != "pass"]
    assert len(fails) <= 2, fails
    assert not set(fails) & {"w1_log1p_cpm_25bp", "w1_log1p_cpm_1kb", "acf_25bp", "acf_100bp"}
    assert a["layers"]["count_model"]["status"] == "not run"
    # no count model / effects and 11 high-weight assays missing; "uncalibrated" when the
    # fixture's 9 val assay events land outside the band
    assert q["gate"]["status"] == ("incomplete" if q["calibration"]["qc2"] == "calibrated"
                                   else "uncalibrated")
    assert a["layers"]["diversity"]["syn_logsd_peak"] is not None


def test_thinned_track_passes_w1_and_fails_old_ks(fx):
    a = _run(fx, "low")["assays"][TARGET]
    st = a["layers"]["marginals"]["stats"]
    assert a["n_syn_gated"] == 16
    for k in R2.MARG_GATE:
        assert st[k]["status"] == "pass" and st[k]["ref"] == "thinned", (k, st[k])
    old = RZ.run(fx["real"], fx["sets"]["low"], fx["feat"], fx["excl"],
                 fx["t"] / "out" / "low_old", chroms=("chr21",), max_real=30)
    assert old["assays"][TARGET]["ks_cpm_25bp"]["status"] == "warn"


def test_shuffled_track_fails_acf(fx):
    st = _run(fx, "shuffle")["assays"][TARGET]["layers"]["marginals"]
    assert st["status"] == "fail"
    for k in ("acf_25bp", "acf_100bp"):           # fixture signal decorrelates by 1 kb
        assert st["stats"][k]["status"] == "fail" and st["stats"][k]["ref"] == "adjusted"


def test_average_copy_fails_correlation_above_range(fx):
    a = _run(fx, "avg")["assays"][TARGET]
    c = a["layers"]["correlation"]
    assert c["status"] == "fail" and c["value"] > c["hi"], c
    assert c["note"].startswith("above range")
    assert a["layers"]["validity"]["status"] == "fail"   # float counts
    assert "integer" in a["layers"]["validity"]["invalid"]


def test_outputs_and_gate_cmd(fx, tmp_path):
    q = _run(fx, "fresh")
    out = fx["t"] / "out" / "fresh"
    assert q["schema"] == "t412.qc2.v1" and q["nominal"] == 0.9
    assert len(q["calibration_sha256"]) == 64
    tail = (out / "QC2.md").read_text().splitlines()[-4:]
    assert tail[0].startswith("Ungated share: 0.000 (")
    assert tail[1].startswith("Calibration: ")
    assert tail[2].startswith("Assays passing: ") and " high-weight; " in tail[2]
    cal_ok = q["calibration"]["qc2"] == "calibrated"
    assert tail[3] == ("Gate: incomplete" if cal_ok else "Gate: uncalibrated")
    with open(out / "qc2_tracks.tsv") as fh:
        assert len(list(csv.DictReader(fh, delimiter="\t"))) == 16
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
        assert math.isclose(a["layers"]["marginals"]["stats"][k]["value"],
                            b["layers"]["marginals"]["stats"][k]["value"])


# ----------------------------------------------------------------------------- C13r repair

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


def _entry_c(v, c=0.5, lo=0.4, hi=0.6, n=None):
    e = R2._entry(v, c, lo, hi, "two", "depth_view")
    if n:
        e["n_ref"] = n
    return e


def _sc(v, gated=True):
    st = {k: _entry_c(v) for k in R2.GATE_STATS}
    return {"gated": gated, "stats": st}


def test_resampled_events():
    good = {"A": [_sc(0.5) for _ in range(10)], "B": [_sc(0.5) for _ in range(10)]}
    ev = R2.resampled_events(good, {}, 16, 50)
    assert ev["n_pool"] == 20 and ev["n_events"] == 50 and ev["pass_rate"] == 1.0
    few = R2.resampled_events({"A": [_sc(0.5) for _ in range(5)]}, {}, 16, 50)
    assert few["pass_rate"] is None and few["n_events"] == 0     # never a verdict
    bad = {"A": [_sc(0.9) for _ in range(20)]}                    # every track outside
    assert R2.resampled_events(bad, {}, 16, 20)["pass_rate"] == 0.0
    assert R2.resampled_events(good, {}, 16, 30, seed=1) == R2.resampled_events(good, {}, 16, 30,
                                                                               seed=1)


def test_corr_model_coverage_flat_in_n():
    # held-out deviation from the reference center shrinks like 1 / sqrt(N); the raw range of
    # N reference medians under-covers at small N; the pooled N-scaled model does not
    rng = np.random.default_rng(3)
    ent = []
    for _ in range(3000):
        n = int(rng.choice([3, 4, 6, 10, 20]))
        cz = 0.8
        ent.append(_entry_c(math.tanh(cz + rng.normal(0, 0.4 / math.sqrt(n))), math.tanh(cz),
                            n=n))
    cr = R2.fit_corr_resid(ent[:1500])
    assert cr["scale"][1] < -0.2                      # spread falls with N
    for n in (3, 20):
        sub = [R2.corr_interval(e, cr) for e in ent[1500:] if e["n_ref"] == n]
        cov = np.mean([e["lo"] <= e["value"] <= e["hi"] for e in sub])
        assert 0.84 <= cov <= 0.96, (n, cov)
    assert R2.fit_corr_resid(ent[:5]) is None
    assert R2.corr_interval(_entry_c(0.5), cr)["lo"] == 0.4      # no n_ref: unchanged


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


def test_depth_match_thins_deep_tracks():
    sup = {"narrow_histone": {"run_types": {"single-ended": 10}, "read_length": [36, 36],
                              "log2_depth": [20.0, 25.0]}}
    vers = {"A": {f"C{i}": [24.0, 23.0, 22.0, 21.0] for i in range(4)}}
    P = dict(R2.DEFAULT_INTERVAL)
    row = {"assay": "A", "assay_class": "narrow_histone", "cell": "S", "depth_reads": str(2 ** 24)}
    assert R2.depth_match(row, {}, sup, vers, P) == (1.0, 24.0)
    deep = dict(row, depth_reads=str(2 ** 26))
    rate, d = R2.depth_match(deep, {}, sup, vers, P)
    assert d == 24.5 and math.isclose(rate, 2.0 ** -1.5)   # versions within 0.5 log2, in range
    lone = {"A": {"C0": [24.0]}}
    assert R2.depth_match(deep, {}, sup, lone, P) == (1.0, 26.0)     # no match: unchanged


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
    md = (tmp_path / "out" / "QC2.md").read_text()
    assert "Nearest settings (D27): 1.000" in md and "| nearest settings |" in md
    with open(tmp_path / "out" / "qc2_tracks.tsv") as fh:
        assert {r["nearest"] for r in csv.DictReader(fh, delimiter="\t")} == {"run type,read length"}
