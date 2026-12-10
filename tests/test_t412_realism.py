"""Laptop tests of tools/t412/realism.py on tiny synthetic fixtures (no real data)."""
import csv
import json
import re
import shutil

import h5py
import numpy as np
import pytest

from t412 import realism as RZ

N = 16000                                    # chr21 bins of the fixture (400 kb)
COLS = ["measurement_id", "experiment", "assay", "assay_class", "cell", "in_eic", "unit",
        "layer", "arm_knob", "arm_value", "parent_measurement_id", "reads_subset_of",
        "read_length", "run_type", "counts_path"]
ASSAY, CLS = "H3K4me3", "narrow_histone"
FOLD = "ENCSR999FLD"
FEW = "H3K9me3"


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


def _row(mid, exp, cell, path, **kw):
    r = {"measurement_id": mid, "experiment": exp, "assay": ASSAY, "assay_class": CLS,
         "cell": cell, "in_eic": "train", "unit": "pooled", "layer": "uniform",
         "read_length": "76", "run_type": "single-ended", "counts_path": f"h5:{path}"}
    r.update(kw)
    return r


@pytest.fixture(scope="module")
def fx(tmp_path_factory):
    t = tmp_path_factory.mktemp("rz")
    rng = np.random.default_rng(7)
    mapproxy = rng.normal(0, 1, N).astype(np.float32)
    feat = t / "features.h5"
    with h5py.File(feat, "w") as f:
        g = f.create_group("mapproxy")
        g.attrs["cuts"] = np.linspace(-1, 1, 8)
        g["chr21"] = mapproxy
        v = np.ones(N, np.uint8)
        v[:100] = 0
        f["valid/chr21"] = v
        gc = rng.uniform(0.3, 0.7, N).astype(np.float32)
        f["gc225/chr21"] = gc
    mapcls = np.searchsorted(np.linspace(-1, 1, 8), mapproxy, side="right")
    deplete = np.exp(-0.6 * (mapcls >= 1))   # the read-length contrast of the fixture
    eta = np.exp(1.2 * _smooth(rng, 40))
    eta /= eta.mean()
    rows, real = [], {}
    for i in range(20):
        e, mid = f"ENCSR{i:03d}", f"ENCSR{i:03d}.pooled.uniform.base"
        rate = 2.0 * eta * np.exp(0.8 * _smooth(rng, 40))
        p = t / "real" / mid / "counts.h5"
        _write(p, rng.poisson(rate).astype(np.uint32))
        real[i] = p
        rows.append(_row(mid, e, f"C{i}", p))
        if i < 10:                           # crop views: reads lost in the low-map strata
            vm = f"{e}.pooled.uniform.crop36"
            vp = t / "real" / vm / "counts.h5"
            _write(vp, rng.poisson(rate * deplete).astype(np.uint32))
            rows.append(_row(vm, e, f"C{i}", vp, arm_knob="crop", arm_value="36",
                             parent_measurement_id=mid))
    for i in range(2):                       # an assay with 2 real tracks only
        mid = f"ENCSR1{i:02d}.pooled.uniform.base"
        p = t / "real" / mid / "counts.h5"
        _write(p, rng.poisson(2.0 * eta).astype(np.uint32))
        rows.append(_row(mid, f"ENCSR1{i:02d}", f"C{i}", p, assay=FEW))
    fp = t / "real" / "fold" / "counts.h5"     # a fold track: never opened (file is broken)
    fp.parent.mkdir(parents=True)
    fp.write_bytes(b"not an h5")
    rows.append(_row(f"{FOLD}.pooled.uniform.base", FOLD, "CF", fp))
    _table(t / "tables" / "real", rows)
    excl = t / "fold.txt"
    excl.write_text(f"{FOLD}\n")

    def synset(name, tracks, assay=ASSAY):
        """tracks: list of (counts array or path to copy, view-1 array or None)."""
        srows = []
        for j, (x0, x1) in enumerate(tracks):
            for v, x in ((0, x0), (1, x1)):
                if x is None:
                    continue
                mid = f"SYN{j:04d}{name}V{v}"
                p = t / "syn" / name / "measurements" / mid / "counts.h5"
                if isinstance(x, np.ndarray):
                    _write(p, x)
                else:
                    p.parent.mkdir(parents=True, exist_ok=True)
                    shutil.copy(x, p)
                srows.append(_row(mid, mid, f"syn_c{j}", p, unit="pooled", assay=assay,
                                  read_length="76" if v == 0 else "36"))
        d = t / "syn" / name / "tables" / "synth"
        _table(d, srows)
        return d

    def gen(m):
        r = 2.0 * eta * np.exp(0.8 * _smooth(rng, 40))
        return rng.poisson(r).astype(np.uint32), rng.poisson(r * m).astype(np.uint32)

    with h5py.File(real[4], "r") as f:
        shuf = rng.permutation(f["chr21"][:])
    tilt = lambda: rng.poisson(2.0 * eta * np.exp(0.8 * _smooth(rng, 40))  # noqa: E731
                               * np.exp(12 * (gc - 0.5))).astype(np.uint32)
    sets = {
        "fresh": synset("fresh", [(gen(1)[0], None) for _ in range(9)]),
        "shuffle": synset("shuffle", [(shuf, None)] * 3),
        "tilt": synset("tilt", [(tilt(), None) for _ in range(9)]),
        "few": synset("few", [(gen(1)[0], None) for _ in range(3)], assay=FEW),
        "copy": synset("copy", [(real[3], None), (real[4], None), (real[5], None)]),
        "const": synset("const", [(np.full(N, 5, np.uint32), None)] * 3),
        "avg": synset("avg", [((2.0 * eta).astype(np.float32), None)] * 3),
        "views": synset("views", [gen(deplete) for _ in range(8)]),
        "flip": synset("flip", [gen(1 / deplete) for _ in range(8)]),
    }
    return {"t": t, "feat": feat, "excl": excl, "real": t / "tables" / "real", "sets": sets}


def _run(fx, name, **kw):
    return RZ.run(fx["real"], fx["sets"][name], fx["feat"], fx["excl"],
                  fx["t"] / "out" / name, chroms=("chr21",), **{"max_real": 30, **kw})


def test_new_draw_passes(fx):
    res = _run(fx, "fresh")
    a = res["assays"][ASSAY]
    for k in (RZ.LEAK,) + RZ.CHECK1 + RZ.CHECK2 + RZ.CHECK3:
        assert a[k]["status"] == "pass", (k, a[k])
    assert res["meta"][ASSAY]["pass_1_3"]
    assert res["meta"][ASSAY]["n_real"] == 20          # the fold track was not opened
    assert all(not m.startswith(FOLD) for m in res["meta"][ASSAY]["real_ids"])
    assert res["summary"]["high_weight"] == [ASSAY] and res["summary"]["gate"] == "pass"


def test_real_track_in_synthetic_set_warns(fx):
    res = _run(fx, "copy")
    e = res["assays"][ASSAY][RZ.LEAK]
    assert e["status"] == "warn" and e["value"] == 3
    assert e["note"] == "real track in synthetic set"
    assert not res["meta"][ASSAY]["pass_1_3"] and res["summary"]["gate"] == "warn"


def test_shuffled_track_warns_on_profile_and_correlation(fx):
    a = _run(fx, "shuffle")["assays"][ASSAY]
    assert a["acf_25bp"]["status"] == "warn" and a["acf_25bp"]["note"] == "below range"
    e = a["pearson_log1p_cpm_1kb"]
    assert e["status"] == "warn" and e["note"].startswith("below range")


def test_gc_tilt_warns_on_gc_slope(fx):
    e = _run(fx, "tilt")["assays"][ASSAY]["gc_slope"]
    assert e["status"] == "warn" and e["note"] == "above range", e


def test_few_real_tracks_is_na_and_missing_high_weight_warns(fx):
    res = _run(fx, "few")
    a = res["assays"][FEW]
    assert a["ks_cpm_25bp"]["status"] == "n/a" and a["acf_1kb"]["status"] == "n/a"
    assert not res["meta"][FEW]["pass_1_3"]
    assert res["summary"]["high_weight_missing"] == [ASSAY]
    assert res["summary"]["gate"] == "warn"


def test_short_track_raises(fx, tmp_path):
    p = tmp_path / "short.h5"
    _write(p, np.ones(N - 1, np.uint32))
    with pytest.raises(ValueError):
        RZ.load_counts(str(p), RZ.load_features(fx["feat"], ("chr21",)))


def test_constant_track_fails_cdf_and_correlation(fx):
    a = _run(fx, "const")["assays"][ASSAY]
    assert a["ks_cpm_25bp"]["status"] == "warn"
    assert a["ks_cpm_1kb"]["status"] == "warn"
    assert a["pearson_log1p_cpm_1kb"]["status"] == "warn"


def test_average_copy_is_above_range(fx):
    e = _run(fx, "avg")["assays"][ASSAY]["pearson_log1p_cpm_1kb"]
    assert e["status"] == "warn"
    assert e["value"] > e["hi"]
    assert e["note"].startswith("above range")


def test_readlen_contrast(fx):
    good = _run(fx, "views")["contrasts"][CLS]["contrast_readlen_map"]
    bad = _run(fx, "flip")["contrasts"][CLS]["contrast_readlen_map"]
    assert good["n_ref"] == 10 and good["n_syn"] == 8
    assert good["status"] == "pass", good
    assert bad["status"] == "warn" and bad["value"] > bad["hi"], bad


def test_outputs_and_determinism(fx):
    r1 = _run(fx, "views", max_real=6, seed=3)
    r2 = _run(fx, "views", max_real=6, seed=3, workers=2)
    assert r1["meta"][ASSAY]["real_ids"] == r2["meta"][ASSAY]["real_ids"]
    assert len(r1["meta"][ASSAY]["real_ids"]) == 6
    for k, e in r1["assays"][ASSAY].items():
        assert set(e) >= {"value", "lo", "hi", "status"}
        assert e["status"] in ("pass", "warn", "report", "n/a")
        v2 = r2["assays"][ASSAY][k]["value"]
        assert (e["value"] == v2) or (np.isnan(e["value"]) and np.isnan(v2))
    out = fx["t"] / "out" / "views"
    js = json.loads((out / "realism.json").read_text())
    assert js["summary"]["gate"] in ("pass", "warn")
    md = (out / "REALISM.md").read_text()
    assert len(re.findall(r"^\| .* \| (pass|warn) ", md, re.M)) >= 1
    assert "| assay | check | status | value | real range |" in md


def test_cli(fx):
    out = fx["t"] / "out" / "cli"
    rc = RZ.main(["--real", str(fx["real"]), "--synthetic", str(fx["sets"]["copy"]),
                  "--features", str(fx["feat"]), "--exclude", str(fx["excl"]),
                  "--out", str(out), "--chroms", "chr21", "--max-real", "12"])
    assert rc == 0 and (out / "realism.json").is_file()


def test_ks_ecdf_matches_direct():
    rng = np.random.default_rng(0)
    a, b = rng.poisson(2, 500).astype(float), rng.poisson(3, 700).astype(float)
    from t412.covfx import common as CM
    assert RZ.ks_ecdf(RZ._ecdf(a), RZ._ecdf(b)) == pytest.approx(CM._ks(a, b))
