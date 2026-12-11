"""Laptop tests of tools/t412/qc2_effects.py on fragment-level fixtures made here (no real data)."""
import csv
import json

import h5py
import numpy as np

from t412 import qc2_effects as QE
from t412.covfx import common as CM

N = 40000                                   # bins of the fixture (1 Mb at 25 bp)
FRAG = 8                                    # fragment length in bins (200 bp)
CLS = "narrow_histone"


def _features() -> dict:
    rng = np.random.default_rng(1)
    valid = np.ones(N, bool)
    valid[1000:1400] = False
    mapcls = np.repeat(rng.integers(0, CM.N_MAP, N // 200), 200).astype(np.int64)
    gc = np.clip(rng.normal(0.45, 0.08, N), 0, 1)
    cuts = np.quantile(gc[valid], np.arange(1, CM.N_GC) / CM.N_GC)
    gcbin = np.searchsorted(cuts, gc, side="right").astype(np.int64)
    cent = np.array([np.median(gc[valid & (gcbin == b)]) for b in range(CM.N_GC)])
    return {"chroms": ("chr21",), "lens": [N], "valid": valid, "gcbin": gcbin,
            "gc_cent": cent, "mapcls": mapcls}


F = _features()


def _fragments(rng, n_frag):
    """Fragment start bins drawn from a peaky random profile."""
    w = np.exp(np.convolve(rng.normal(0, 1, N + 50), np.ones(50) / 7, "valid")[:N])
    peaks = rng.choice(N, 40, replace=False)
    w[peaks] *= rng.uniform(20, 80, 40)
    return rng.choice(N - FRAG, n_frag, p=w[: N - FRAG] / w[: N - FRAG].sum())


def _coverage(starts):
    d = np.zeros(N + 1)
    np.add.at(d, starts, 1)
    np.add.at(d, starts + FRAG, -1)
    return np.cumsum(d)[:N]


def _depth_pair(seed, q=0.5, identity=False):
    rng = np.random.default_rng(seed)
    st = _fragments(rng, int(rng.uniform(15000, 40000)))
    keep = st if identity else st[rng.random(st.size) < q]
    return _coverage(st), _coverage(keep)


def _mapq_pair(seed, random_removal=False):
    """Parent = MAPQ-filtered fragments; real view (MAPQ 0) adds back multi-mappers, which sit
    in low-mappability bins. The bad synthetic view removes parent reads at random."""
    rng = np.random.default_rng(seed)
    st = _fragments(rng, int(rng.uniform(15000, 40000)))
    p_drop = 0.7 * (1 - F["mapcls"][st] / (CM.N_MAP - 1))
    filt = rng.random(st.size) < p_drop
    parent = _coverage(st[~filt])
    if random_removal:
        kept = st[~filt]
        return parent, _coverage(kept[rng.random(kept.size) < 0.8])
    return parent, _coverage(st)


SE, PE = "single-ended", "paired-ended"


def _vals(pairs, key, cls=CLS, rt=SE):
    return [(cls, key, rt, QE.pair_values(p, v, F, seed=i)) for i, (p, v) in enumerate(pairs)]


def _ref(values, min_real=3):
    return QE.build_reference(values, n_boot=200, seed=0, min_real=min_real)


def test_fragment_thinning_passes_depth_and_identity_fails():
    ref = _ref(_vals([_depth_pair(s) for s in range(30)], "depth0.50"))
    good = QE.score_values(ref, _vals([_depth_pair(100 + s) for s in range(6)], "depth0.50"))
    assert good["covariates"]["depth0.50"]["status"] == "pass"
    bad = QE.score_values(ref, _vals([_depth_pair(200 + s, identity=True) for s in range(6)],
                                     "depth0.50"))
    assert bad["covariates"]["depth0.50"]["status"] == "fail"
    st = bad["covariates"]["depth0.50"]["classes"][CLS]["run_types"][SE]["stats"]
    assert st["d_zero_frac"]["status"] == "fail"


def test_random_removal_fails_mapq0_on_map_log_ratio():
    ref = _ref(_vals([_mapq_pair(s) for s in range(30)], "mapq0"))
    good = QE.score_values(ref, _vals([_mapq_pair(100 + s) for s in range(6)], "mapq0"))
    assert good["covariates"]["mapq0"]["status"] == "pass"
    bad = QE.score_values(ref, _vals([_mapq_pair(200 + s, random_removal=True)
                                      for s in range(6)], "mapq0"))
    assert bad["covariates"]["mapq0"]["status"] == "fail"
    st = bad["covariates"]["mapq0"]["classes"][CLS]["run_types"][SE]["stats"]
    assert any(st[k]["status"] == "fail" for k in QE.LR_MAP)
    # the null removes the depth part: a random thinning has a null-adjusted map log ratio near 0
    med = [st[k]["syn_median"] for k in QE.LR_MAP]
    assert max(abs(m) for m in med) < 0.05


def test_null_removes_pure_depth_effect():
    p, v = _depth_pair(7, q=0.25)
    d = QE.pair_values(p, v, F, seed=0)
    v_ = F["valid"]
    raw = QE._lr_means(CM._cpm(p, v_), CM._cpm(v, v_), F["mapcls"][v_], CM.N_MAP)
    adj = np.array([d[k] for k in QE.LR_MAP])
    assert raw.mean() < -0.5                 # the pseudocount log ratio moves with depth alone
    assert abs(adj.mean()) < 0.1 and np.abs(adj).max() < 0.4   # fixture noise: ~4k bins/stratum


def test_two_real_pairs_not_testable():
    ref = _ref(_vals([_depth_pair(s) for s in range(2)], "depth0.50"))
    out = QE.score_values(ref, _vals([_depth_pair(100 + s) for s in range(5)], "depth0.50"))
    c = out["covariates"]["depth0.50"]
    assert c["classes"][CLS]["status"] == "not testable"
    assert c["status"] == "not testable"
    assert out["covariates"]["nodedup"]["status"] == "not testable"


def test_effects_key_spellings():
    p = {"read_length": "76", "run_type": "single-ended"}
    assert QE.effects_key(p, {"arm_knob": "depth", "arm_value": "0.5"})[0] == "depth0.50"
    assert QE.effects_key(p, {"arm_knob": "depth", "arm_value": "0.125"})[0] == "depth0.125"
    assert QE.effects_key(p, {"arm_knob": "mapq", "arm_value": "0"})[0] == "mapq0"
    assert QE.effects_key(p, {"arm_knob": "nodedup", "arm_value": ""})[0] == "nodedup"
    assert QE.effects_key(p, {"arm_knob": "crop", "arm_value": "36"})[0] == "readlen"
    assert QE.effects_key(p, {"arm_knob": "se", "arm_value": ""})[0] == "runtype"


COLS = ["measurement_id", "experiment", "assay", "assay_class", "cell", "in_eic", "unit",
        "layer", "arm_knob", "arm_value", "parent_measurement_id", "read_length", "run_type",
        "counts_path"]


def _write_set(d, pairs, split_of):
    rows = []
    for i, (p, v) in enumerate(pairs):
        for mid, x, knob, par in ((f"P{i}", p, "", ""), (f"V{i}", v, "depth", f"P{i}")):
            path = d / "measurements" / mid / "counts.h5"
            path.parent.mkdir(parents=True, exist_ok=True)
            with h5py.File(path, "w") as f:
                f["chr21"] = x.astype(np.float32)
            rows.append({"measurement_id": mid, "experiment": f"ENCSR{i:06d}", "assay": "H3K4me3",
                         "assay_class": CLS, "cell": f"C{i}", "in_eic": split_of(i),
                         "unit": "pooled", "layer": "uniform", "arm_knob": knob,
                         "arm_value": "0.50" if knob else "", "parent_measurement_id": par,
                         "read_length": "36", "run_type": "single-ended",
                         "counts_path": f"h5:{path}"})
    t = d / "tables" / "x"
    t.mkdir(parents=True)
    with open(t / "measurements.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, COLS, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    return t


def test_reference_and_score_files(tmp_path):
    with h5py.File(tmp_path / "feat.h5", "w") as f:
        f.create_dataset("valid/chr21", data=F["valid"].astype(np.uint8))
        f.create_dataset("gc225/chr21", data=np.linspace(0.3, 0.6, N).astype(np.float32))
        f.create_dataset("mapproxy/chr21", data=F["mapcls"].astype(np.float32))
        f["mapproxy"].attrs["cuts"] = np.arange(CM.N_MAP - 1) + 0.5
    xf = tmp_path / "fold.txt"
    xf.write_text("".join(f"ENCSR99{i:04d}\n" for i in range(15)))
    real = _write_set(tmp_path / "real", [_depth_pair(s) for s in range(max(26, QE.MIN_REAL + 6))],
                      lambda i: "train" if i < max(20, QE.MIN_REAL) else "val")
    ref = QE.reference(real, tmp_path / "feat.h5", xf, tmp_path / "out", n_boot=100)
    assert ref["schema"] == "t412.effects_ref.v2" and ref["n_excluded_experiments"] == 15
    assert ref["covariates"]["depth0.50"]["classes"][CLS]["run_types"][SE]["n_real_pairs"] == max(20, QE.MIN_REAL)
    assert ref["min_real_pairs"] == QE.MIN_REAL
    assert ref["calibration"]["n_heldout_pairs"] == 6
    md = (tmp_path / "out" / "EFFECTS.md").read_text().splitlines()
    assert md[-1].startswith("Effects calibration: ")
    syn = _write_set(tmp_path / "syn", [_depth_pair(300 + s) for s in range(5)], lambda i: "train")
    doc = QE.score(tmp_path / "out" / "effects_ref.json", syn, tmp_path / "feat.h5", xf,
                   tmp_path / "sc")
    assert doc["schema"] == "t412.effects.v2"
    assert json.loads((tmp_path / "sc" / "effects.json").read_text())["covariates"][
        "depth0.50"]["status"] == "pass"


def test_stratum_without_real_pairs_not_testable_and_coverage():
    """D35: synthetic paired-end pairs, real reference single-end only -> those pairs are not
    testable (never pass or fail); the key is scored over the single-end pairs alone."""
    ref = _ref(_vals([_depth_pair(s) for s in range(30)], "depth0.50"))
    good_se = _vals([_depth_pair(100 + s) for s in range(6)], "depth0.50")
    bad_pe = _vals([_depth_pair(200 + s, identity=True) for s in range(6)], "depth0.50", rt=PE)
    out = QE.score_values(ref, good_se + bad_pe)["covariates"]["depth0.50"]
    assert out["status"] == "pass"
    assert out["classes"][CLS]["run_types"][PE]["status"] == "not testable"
    assert out["classes"][CLS]["run_types"][PE]["n_real_pairs"] == 0
    assert out["coverage"] == "6/12" and out["n_syn_testable"] == 6
    assert out["real_by_stratum"] == {f"{CLS}/{SE}": 30, f"{CLS}/{PE}": 0}
    only_pe = QE.score_values(ref, bad_pe)["covariates"]["depth0.50"]
    assert only_pe["status"] == "not testable" and only_pe["coverage"] == "0/6"


def test_min_real_threshold():
    """A stratum with fewer real training pairs than min_real_pairs is not testable."""
    vals = _vals([_depth_pair(s) for s in range(30)], "depth0.50") + \
        _vals([_depth_pair(50 + s) for s in range(5)], "depth0.50", rt=PE)
    ref = _ref(vals, min_real=6)
    syn = _vals([_depth_pair(100 + s) for s in range(6)], "depth0.50", rt=PE)
    c = QE.score_values(ref, syn)["covariates"]["depth0.50"]
    assert c["classes"][CLS]["run_types"][PE]["status"] == "not testable"
    c5 = QE.score_values(ref, syn, min_real=5)["covariates"]["depth0.50"]
    assert c5["classes"][CLS]["run_types"][PE]["status"] in ("pass", "fail")


def test_run_stratum_and_old_reference_rejected():
    assert QE.run_stratum({"run_type": "paired-ended"}, {"run_type": "single-ended"}) == PE
    assert QE.run_stratum({"run_type": ""}) == "unknown"
    import pytest
    with pytest.raises(ValueError):
        QE.score_values({"schema": "t412.effects_ref.v1", "covariates": {}}, [])
