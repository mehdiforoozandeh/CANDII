"""Laptop tests of the t412 covfx harness on a tiny synthetic data root."""
import csv
import json
import types

import h5py
import numpy as np
import pytest

import t412.covfx as covfx
from t412.covfx import common as C

CHROMS = {"chr1": 4000, "chr8": 3000, "chr21": 2000}
COLS = ["measurement_id", "experiment", "assay", "assay_class", "in_eic", "unit", "layer",
        "arm_knob", "arm_value", "parent_measurement_id", "reads_subset_of", "lab", "platform",
        "counts_path"]


def _write_counts(path, rng, scale, ext):
    path.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(path, "w") as f:
        for c, n in CHROMS.items():
            f[c] = rng.poisson(scale * rng.gamma(2.0, 1.0, n)).astype(np.uint32)
        f.attrs["ext_extsize"] = ext


@pytest.fixture
def root(tmp_path, monkeypatch):
    rng = np.random.default_rng(1)
    feat = tmp_path / "aux" / "t412_covstudy_features_xpe.h5"
    feat.parent.mkdir(parents=True)
    with h5py.File(feat, "w") as f:
        g = f.create_group("mapproxy")
        g.attrs["cuts"] = np.linspace(-1, 1, 8)
        for c, n in CHROMS.items():
            v = np.ones(n, np.uint8)
            v[:50] = 0
            f[f"valid/{c}"] = v
            f[f"gc225/{c}"] = rng.uniform(0.3, 0.7, n).astype(np.float32)
            g[c] = rng.normal(0, 1, n).astype(np.float32)
    with h5py.File(tmp_path / "aux" / "eic_v1_3_1_c3_xpe_average.h5", "w") as f:
        for a in ("H3K4me3", C.CONTROL):
            g = f.create_group(a)
            g.attrs["n_cells"] = 3
            for c, n in CHROMS.items():
                g[c] = rng.gamma(2.0, 3.0, n).astype(np.float32)
    rows = []
    for i in range(12):
        e = f"ENCSR{i:03d}"
        split = "val" if i >= 6 else "train"
        cls = "narrow_histone" if i % 2 else "broad_histone"
        base = f"{e}.pooled.uniform.base"
        for mid, knob, parent, unit in ((base, "", "", "pooled"),
                                        (f"{e}.pooled.uniform.nodedup", "nodedup", base, "pooled"),
                                        (f"{e}.br1.uniform.base", "", "", "br1"),
                                        (f"{e}.br2.uniform.base", "", "", "br2")):
            p = tmp_path / "m" / mid / "counts.h5"
            _write_counts(p, rng, 1.0 + i / 10, 150 + i)
            rows.append({"measurement_id": mid, "experiment": e, "assay": "H3K4me3",
                         "assay_class": cls, "in_eic": split, "unit": unit, "layer": "uniform",
                         "arm_knob": knob, "arm_value": "", "parent_measurement_id": parent,
                         "reads_subset_of": "", "lab": f"lab{i % 3}", "platform": f"p{i % 2}",
                         "counts_path": f"h5:{p}"})
    table = tmp_path / "tables" / "eic_v1_3_2_c3" / "measurements.tsv"
    table.parent.mkdir(parents=True)
    with open(table, "w", newline="") as fh:
        w = csv.DictWriter(fh, COLS, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    (tmp_path / "fold.txt").write_text("ENCSR011\n")
    paths = C._make_paths(tmp_path)
    paths["exclude"] = tmp_path / "fold.txt"
    monkeypatch.setattr(C, "PATHS", paths)
    for fn in (C._feat, C._eta, C._eta_mean):
        fn.cache_clear()
    return tmp_path


def _identity_module():
    return types.SimpleNamespace(
        NAME="ident", COVARIATES=("dedup",), STAGE="units", PARAM_RANGES={},
        default_params=lambda: {}, fit=lambda pairs, load, ctx_of, chroms: {},
        random_params=lambda rng: {}, apply=lambda x, a, b, ctx, rng=None, params=None: x,
        to_priors=lambda p: {})


def _scale_module():
    """The fitted transform doubles x (a no-op on CPM); a random draw adds a periodic ramp."""
    def apply(x, a, b, ctx, rng=None, params=None):
        p = params or {"noise": 0.0}
        return x * 2.0 + p["noise"] * np.arange(x.shape[0], dtype=np.float32) % 7
    return types.SimpleNamespace(
        NAME="scale", COVARIATES=("x",), STAGE={"x": "rate", "y": "label"},
        PARAM_RANGES={"noise": (1.0, 5.0)}, default_params=lambda: {"noise": 0.0},
        fit=lambda pairs, load, ctx_of, chroms: {"noise": 0.0},
        random_params=lambda rng: {"noise": float(rng.uniform(1.0, 5.0))}, apply=apply,
        to_priors=lambda p: {})


def test_pinned_table():
    assert sorted(C.PINNED) == ["dedup", "depth", "labplat", "library", "mapq", "readlen",
                                "runtype"]
    assert C.PINNED["depth"]["primary_metric"] == "m_ks25_raw"
    assert C.PINNED["labplat"]["held"] == {"signal": 39}
    assert C.PINNED["readlen"]["held"] == {"crop36": 6, "crop50": 5}
    assert C.PINNED["library"]["identity"] == "replicate A unchanged"
    for spec in C.PINNED.values():
        assert hasattr(C, spec["primary_metric"].split()[0])


def test_registry_and_stage():
    reg = covfx.REGISTRY
    assert isinstance(reg, dict) and set(reg) <= set(covfx.NAMES)
    m = _scale_module()
    assert covfx.stage_of(m, "y") == "label"
    assert covfx.stage_of(_identity_module(), "anything") == "units"
    with pytest.raises(KeyError):
        covfx.get("no_such_module")


def test_load_rows_pairs_split(root):
    rows = C.load_rows()
    assert not any(r["experiment"] == "ENCSR011" for r in rows)
    assert len(rows) == 11 * 4
    r = rows[0]
    assert not r["path"].startswith("h5:") and r["ext_extsize"] == 150.0
    kp = C.knob_pairs(rows, "nodedup")
    assert len(kp) == 11 and all(p[1]["parent_measurement_id"] == p[0]["measurement_id"]
                                 for p in kp)
    assert C.knob_pairs(rows, "nodedup", "x") == []
    rp = C.replicate_pairs(rows)
    assert len(rp) == 11 and all((a["unit"], b["unit"]) == ("br1", "br2") for a, b in rp)
    fit, held, mode = C.split_pairs(kp)
    assert mode == "val" and len(fit) == 6 and len(held) == 5
    fit, held, mode = C.split_pairs(kp, min_held=6)
    assert mode == "loo" and len(held) == 11
    x = C.load_track(r, "chr8")
    assert x.dtype == np.float32 and x.shape == (CHROMS["chr8"],)


def test_ctx_and_average(root):
    C.load_rows()
    ctx = C.load_ctx("chr8", "H3K4me3")
    assert ctx["valid"].dtype == bool and ctx["mapcls"].min() >= 0 and ctx["mapcls"].max() <= 8
    assert ctx["bg"] is not None and ctx["eta"] is not None
    assert C.load_ctx("chr8", "DNase-seq")["bg"] is None
    assert C.load_ctx("chr8")["eta"] is None
    av = C.average_row("H3K4me3")
    assert av["measurement_id"] == "AVERAGE:H3K4me3" and av["assay_class"]
    tot = sum(float(C.load_track(av, c)[C.load_ctx(c)["valid"]].sum()) for c in CHROMS)
    nv = sum(int(C.load_ctx(c)["valid"].sum()) for c in CHROMS)
    assert tot / nv == pytest.approx(1.0, rel=1e-5)


def test_metrics_identities(root):
    rng = np.random.default_rng(0)
    ctx = C.load_ctx("chr8")
    obs = rng.poisson(3.0, ctx["valid"].shape[0]).astype(np.float32)
    par = rng.poisson(3.0, obs.shape[0]).astype(np.float32)
    m = C.metrics(obs, obs, ctx)
    assert m["lr_rmse"] == 0 and m["ks25"] == 0 and m["ks1k"] == 0 and m["top1_err"] == 0
    assert m["r25"] == pytest.approx(1.0) and m["zero_frac_err"] == 0
    assert len(m["lr_by_stratum"]) == 9
    for fn in (C.m_lr_rmse, C.m_lr_signal, C.m_ks25_raw, C.m_gc_curve):
        assert fn(obs, obs, ctx, par) == 0
    assert C.m_one_minus_r25(obs, obs, ctx, par) == pytest.approx(0, abs=1e-12)
    # CPM metrics are scale-free; the raw KS is not
    assert C.m_lr_rmse(obs * 3, obs, ctx, par) == pytest.approx(0, abs=1e-12)
    assert C.m_ks25_raw(obs * 3, obs, ctx, par) > 0.3
    assert C.m_lr_signal(par, obs, ctx, par) > 0
    assert C._signal_strata(np.arange(10000.0)).tolist().count(11) == 10


def test_score_identity_is_exact_zero(root):
    rows = C.load_rows()
    pairs = [(v, p) for p, v in C.knob_pairs(rows, "nodedup")]
    res = C.score(_identity_module(), pairs, C.m_lr_signal, n_random=3, n_boot=200)
    assert res["n_held"] == 5 and res["mode"] == "val" and res["n_fit"] == 6
    assert res["gain_vs_identity"] == [0, 0, 0]
    assert res["gain_vs_random"] == pytest.approx([0, 0, 0], abs=1e-12)   # mean of draws rounds
    assert res["verdict"] == "fail" and res["seconds_per_pair"] > 0
    res2 = C.score(_identity_module(), pairs, C.m_lr_signal, n_random=3, n_boot=200)
    assert res2["identity"] == res["identity"]


def test_score_modes_and_swap(root):
    rows = C.load_rows()
    pairs = C.knob_pairs(rows, "nodedup")
    res = C.score(_scale_module(), pairs, C.m_lr_rmse, n_random=4, n_boot=500, max_fit=3)
    assert res["n_fit"] == 3
    assert res["gain_vs_identity"][0] == pytest.approx(0, abs=1e-9)   # x2 is a no-op on CPM
    assert res["gain_vs_random"][1] > 0                                # noise only hurts
    assert res["verdict"] == "fail"
    loo = C.score(_scale_module(), pairs[:4], C.m_lr_rmse, n_random=2, n_boot=100)
    assert loo["mode"] == "loo" and loo["n_held"] == 4 and loo["n_fit"] == 3
    ppf = C.score(_identity_module(), pairs, C.m_lr_rmse, n_random=1, per_pair_fit=True)
    assert ppf["n_fit"] == 1 and ppf["per_pair_fit"]
    base = [r for r in rows if r["unit"] == "pooled" and not r["arm_knob"]]
    sb = C.score_between(_identity_module(), base, C.m_gc_curve, ("lab", "platform"),
                         n_random=2, n_boot=100)
    assert sb["n_held"] == 5 and sb["random_kind"] == "swap"
    assert np.isfinite(sb["identity"])


def test_write_result_and_check(root, tmp_path):
    rows = C.load_rows()
    pairs = [(v, p) for p, v in C.knob_pairs(rows, "nodedup")]
    res = C.score(_identity_module(), pairs, C.m_lr_signal, n_random=2, n_boot=100)
    out = tmp_path / "smoke_out"
    C.write_result({"nodedup": res}, "smoke", out, ["123"])
    doc = json.loads((out / "result.json").read_text())
    assert doc["name"] == "smoke" and doc["slurm_job_ids"] == ["123"]
    # the fixture has 5 held-out experiments, not 42
    assert any("n_held 5 != 42" in b for b in C.check("smoke", out))
    doc["parts"]["nodedup"]["n_held"] = 42
    (out / "result.json").write_text(json.dumps(doc))
    assert C.check("smoke", out) == []
    assert C.main(["check", "smoke", "--dir", str(out)]) == 0

    d = tmp_path / "dedup"
    part = dict(res, n_held=42)
    C.write_result({"nodedup": part}, "dedup", d, [])
    bad = C.check("dedup", d)
    assert "slurm_job_ids is empty" in bad and any("REPORT.md" in b for b in bad)
    C.write_result({"nodedup": part}, "dedup", d, ["9"])
    (d / "REPORT.md").write_text("Verdict: pass\nmore\nVerdict: fail\n")
    assert C.check("dedup", d) == []
    assert "| nodedup | val |" in C.report_table(json.loads((d / "result.json").read_text()))

    # pinned part passes on its gains; a failing unpinned part does not fail the chunk
    m = tmp_path / "mapq"
    good = dict(part, metric="m_lr_rmse", gain_vs_identity=[0.1, 0.05, 0.2],
                gain_vs_random=[0.3, 0.1, 0.5], verdict="fail")
    C.write_result({"mapq0": good, "extra": dict(part, verdict="pass"),
                    "pipeline": {"verdict": "not testable", "mode": "val"}}, "mapq", m, ["1"])
    doc = json.loads((m / "result.json").read_text())
    assert doc["verdict"] == "pass" and doc["parts"]["pipeline"]["n_held"] == 0
    assert doc["parts"]["mapq0"]["verdict"] == "pass" and doc["parts"]["extra"]["verdict"] == "fail"
    assert C.verdict(doc) == "pass"
    (m / "REPORT.md").write_text("Verdict: pass\n")
    assert C.check("mapq", m) == []
    # a pinned part with the wrong metric fails the check
    doc["parts"]["mapq0"]["metric"] = "m_lr_signal"
    (m / "result.json").write_text(json.dumps(doc))
    assert any("metric" in b for b in C.check("mapq", m))
    # a pinned part that is not testable fails the chunk
    C.write_result({"mapq0": {"verdict": "not testable"}}, "mapq", m, ["1"])
    assert json.loads((m / "result.json").read_text())["verdict"] == "not testable"
    assert C.main(["check", "depth", "--dir", str(tmp_path / "none")]) == 1


def test_stored_pass_with_zero_gains_fails_check(root, tmp_path):
    """A part stored as verdict "pass" whose gains are [0, 0, 0] must fail the check, even when
    the chunk verdict and REPORT.md both say pass."""
    d = tmp_path / "dedup"
    d.mkdir()
    part = {"mode": "val", "metric": "m_lr_signal", "n_fit": 60, "n_held": 42,
            "transform": 1.0, "identity": 1.0, "random": 1.0, "gain_vs_identity": [0, 0, 0],
            "gain_vs_random": [0, 0, 0], "metrics": {}, "verdict": "pass"}
    doc = {"name": "dedup", "git_sha": "x", "slurm_job_ids": ["1"],
           "primary_metric": "m_lr_signal", "identity": "parent unchanged",
           "parts": {"nodedup": part}, "verdict": "pass", "seconds_per_pair": 1.0}
    (d / "result.json").write_text(json.dumps(doc))
    (d / "REPORT.md").write_text("Verdict: pass\n")
    bad = C.check("dedup", d)
    assert any("stored verdict 'pass' != recomputed 'fail'" in b for b in bad)
    assert any("verdict 'pass' != recomputed 'fail'" in b for b in bad)
    assert C.main(["check", "dedup", "--dir", str(d)]) == 1


def test_loo_fits_on_train_only(root):
    rows = C.load_rows()
    pairs = [p for p in C.knob_pairs(rows, "nodedup")
             if p[1]["experiment"] in ("ENCSR004", "ENCSR005", "ENCSR006", "ENCSR007")]
    seen = []
    mod = _identity_module()
    mod.fit = lambda prs, load, ctx_of, chroms: seen.append({p[1]["in_eic"] for p in prs}) or {}
    res = C.score(mod, pairs, C.m_lr_rmse, n_random=1, n_boot=50)
    assert res["mode"] == "loo" and res["n_held"] == 4 and res["n_fit"] == 2
    assert len(seen) == 4 and all(s <= {"train"} for s in seen)


def test_missing_counts_file_raises(root):
    rows = C.load_rows()
    (C.Path(rows[0]["path"])).unlink()
    with pytest.raises(FileNotFoundError):
        C.load_rows()
