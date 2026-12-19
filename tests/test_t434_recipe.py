"""t434 C3: the recipe library (plan interface I3, recipe file I4)."""
import csv
import json
import math

import numpy as np
import pytest

from tools.t406 import recipe as T6
from tools.t434 import recipe as R


def _proc(**kw):
    base = dict(run_type="paired", tags=60e6, frag_len=210.0, dedup=True, read_length=100.0,
                removal_reads=None, control="predicted", control_tags=80e6)
    base.update(kw)
    return R.Processing(**base)


def _core(n=4000, seed=0):
    rng = np.random.default_rng(seed)
    v = rng.gamma(0.4, 2.5, n)
    v[::97] *= 40.0                                  # towers
    return v, rng.uniform(0.5, 20.0, n), rng.gamma(4.0, 0.25, n)


# ---------------------------------------------------------------------------- render
def test_paired_end_chip_render_equals_signal_track():
    S, _ = R.sfc()
    v, n, ctl_v = _core()
    p = _proc()
    got = R.render(v, n, ctl_v, p)
    mu = v * p.tags * p.frag_len / R.G_BP
    ctl = ctl_v * p.control_tags * R.AVG_EXT / R.G_BP
    cov = {"depth_reads": p.tags, "read_length": p.read_length, "extsize": p.frag_len,
           "control_depth_reads": p.control_tags, "control_extsize": R.AVG_EXT,
           "control_is_predicted": True}
    want, src = S.signal_track(mu + R.EPS, None, "narrow_histone", ctl, cov, mode="plug_in",
                               dnase_route="macs2_no_control", counting="extended")
    assert src == "predicted_control"
    np.testing.assert_array_equal(got, want)


def test_paired_end_dnase_render_equals_signal_track():
    S, _ = R.sfc()
    v, n, _ = _core(seed=1)
    p = _proc(frag_len=R.ACC_D, tags=100e6, control="none", control_tags=None)
    got = R.render(v, n, None, p)
    want, src = S.signal_track(v * p.tags * p.frag_len / R.G_BP + R.EPS, None, "accessibility_dnase",
                               None, {"depth_reads": p.tags, "read_length": 76.0}, mode="plug_in",
                               dnase_route="macs2_no_control", counting="extended")
    assert src == "local_background"
    np.testing.assert_array_equal(got, want)


def test_mixed_control_is_half_predicted_half_average():
    S, _ = R.sfc()
    v, n, ctl_v = _core(seed=2)
    avg = np.random.default_rng(3).gamma(4.0, 0.5, v.size)
    p = _proc(control="mixed", control_tags=50e6)
    got = R.render(v, n, ctl_v, p, avg_ctl=avg)
    mix = 0.5 * (ctl_v * 50e6 * R.AVG_EXT / R.G_BP + avg)      # avg already in 50 M, 150 bp units
    want = R.render(v, n, mix * R.G_BP / (50e6 * R.AVG_EXT), _proc(control="predicted", control_tags=50e6))
    np.testing.assert_allclose(got, want, rtol=1e-6, atol=1e-6)
    with pytest.raises(ValueError, match="avg_ctl"):
        R.render(v, n, ctl_v, p)


def test_cap_clips_the_core():
    v, n, ctl_v = _core(seed=4)
    p = _proc()
    capped = R.render(v, n, ctl_v, p, cap=5.0)
    np.testing.assert_array_equal(capped, R.render(np.minimum(v, 5.0), n, ctl_v, p))
    assert capped.max() < R.render(v, n, ctl_v, p).max()


def test_single_end_dedup_is_mm_head_kept_share():
    torch = pytest.importorskip("torch")
    from tools.minicandi import mm_head
    v, n, _ = _core(seed=5)
    p = _proc(run_type="single", tags=30e6, removal_reads=45e6)
    mu0 = v * p.tags * p.frag_len / R.G_BP
    lam = mu0 * (p.removal_reads / p.tags) / (2 * p.frag_len)
    ks = mm_head.kept_share(torch.tensor(lam, dtype=torch.float64),
                            torch.tensor(n, dtype=torch.float64)).numpy()
    np.testing.assert_allclose(R.kept_share(lam, n), ks, rtol=1e-12)
    np.testing.assert_allclose(R.counts(v, n, p), mu0 * ks, rtol=1e-12)
    # the head's render_nb mean (one unit, gamma) on the same inputs
    t = lambda a: torch.tensor(a, dtype=torch.float64)[None, :, None]      # noqa: E731
    mu, _ = mm_head.render_nb(t(mu0), t(n), torch.tensor([[True]]),
                              torch.tensor([[p.removal_reads / p.tags]], dtype=torch.float64),
                              torch.tensor([[p.frag_len]], dtype=torch.float64))
    np.testing.assert_allclose(np.clip(R.counts(v, n, p), 1e-4, 1e6), mu[0, :, 0].numpy(), rtol=1e-9)
    # paired-end, or no removal depth: no deduplication
    np.testing.assert_array_equal(R.counts(v, n, _proc(tags=30e6, removal_reads=45e6)), mu0)
    np.testing.assert_array_equal(R.counts(v, n, _proc(tags=30e6, run_type="single")), mu0)


# ------------------------------------------------------- the run-type cap on the depth covariate
# Specification, PI 2026-12-19: cap the depth covariate at 30 million reads for single-end and
# mixed ChIP-seq, 60 million tags for paired-end ChIP-seq, and 50 million for accessibility. It is
# a cap on the covariate the rendering is asked for, not a ceiling on the rendered value.
PI_TAG_CAP = {("narrow_histone", "single"): 30e6, ("narrow_histone", "paired"): 60e6,
              ("broad_histone", "single"): 30e6, ("broad_histone", "paired"): 60e6,
              ("accessibility_dnase", "single"): 50e6, ("accessibility_dnase", "paired"): 50e6,
              ("accessibility_atac", "single"): 50e6, ("accessibility_atac", "paired"): 50e6}


@pytest.mark.parametrize("key,want", sorted(PI_TAG_CAP.items()))
def test_the_tag_cap_dispatches_on_the_route_and_the_run_type(key, want):
    cls, run_type = key
    assert R.cap_tags_for(cls, run_type) == want


def test_the_tag_cap_holds_a_deep_library_at_the_cap_and_leaves_a_shallow_one_alone():
    """It caps the covariate and nothing else: a library below its cap is untouched, one above it
    renders as if it had been sequenced to the cap, and no other field of the processing moves."""
    for cls, run_type in PI_TAG_CAP:
        cap = PI_TAG_CAP[(cls, run_type)]
        shallow = _proc(run_type=run_type, tags=cap - 1e6,
                        control="predicted" if cls in R.CHIP_CLASSES else "none",
                        control_tags=80e6 if cls in R.CHIP_CLASSES else None)
        assert R.apply_tag_cap(shallow, cls) == shallow
        deep = dataclasses_replace(shallow, tags=cap * 3)
        got = R.apply_tag_cap(deep, cls)
        assert got.tags == cap
        assert dataclasses_replace(got, tags=deep.tags) == deep      # only `tags` moved


def test_the_tag_cap_is_not_a_ceiling_on_the_rendered_value():
    """A capped render still goes above the cap's own scale and above the ceiling rule's values;
    the two settings are different things."""
    v, n, ctl_v = _core()
    p = R.apply_tag_cap(_proc(run_type="paired", tags=300e6), "narrow_histone")
    assert p.tags == 60e6
    uncapped = R.render(v, n, ctl_v, _proc(run_type="paired", tags=300e6))
    capped = R.render(v, n, ctl_v, p)
    assert capped.max() > 10.0 and not np.allclose(capped, uncapped)
    at_cap = R.render(v, n, ctl_v, _proc(run_type="paired", tags=60e6))
    np.testing.assert_array_equal(capped, at_cap)                    # same as sequencing to 60 M
    assert R.render(v, n, ctl_v, p, cap=1.0).max() <= capped.max()   # the ceiling does bound it


def dataclasses_replace(p, **kw):
    import dataclasses
    return dataclasses.replace(p, **kw)


# ---------------------------------------------------------------------------- shrink
def test_shrink_keeps_gwcorr_and_gives_max_r2():
    rng = np.random.default_rng(7)
    y = rng.gamma(0.5, 2.0, 30000)
    x = 0.6 * y + rng.gamma(0.5, 1.5, 30000) + 0.3
    m0 = R.moments(x, y)
    for rho in (1.0, 0.7, 0.3):
        xs = R.shrink(x, m0["mean_x"], rho)
        d = R.moments(xs, y)
        assert d["r"] == pytest.approx(m0["r"], abs=1e-12)
        want = 2 * rho * m0["r"] * m0["s"] - rho ** 2 * m0["s"] ** 2 - m0["offset"]
        assert d["r2_raw"] == pytest.approx(want, rel=1e-9, abs=1e-12)


# ---------------------------------------------------------------------------- fits
def _grid(track, assay, cls, r_by_ceiling, split="val", cell="C01"):
    return [{"split": split, "cell": cell, "track": track, "assay": assay, "assay_class": cls,
             "rendering": "recorded", "ceiling": T6._g(c), "r": r, "s": 1.0, "offset": 0.0,
             "var_y": 1.0} for c, r in r_by_ceiling.items()]


def _t406_fixture():
    """tests/test_t406_recipe.py test_fit_ceilings_rule and test_fit_rho_groups_and_clip, with a split."""
    flat = {c: 0.5 for c in T6.CEILS}
    curve = dict(flat)
    curve.update({40.0: 0.70, 80.0: 0.698, 160.0: 0.69})
    rows = (_grid("T1", "A", "narrow_histone", curve, cell="C01")
            + _grid("T2", "A", "narrow_histone", curve, cell="C02")
            + _grid("T3", "B", "broad_histone", flat, cell="C01")
            + _grid("T4", "B", "broad_histone", flat, cell="C03")
            + _grid("T5", "C", "broad_histone", curve, cell="C02")
            + _grid("T6", "H3K4me3", "narrow_histone", {math.inf: 0.8}, cell="C01")
            + _grid("T7", "DNase-seq", "accessibility_dnase", {math.inf: 0.6}, cell="C02")
            + _grid("T8", "H3K27me3", "broad_histone", {math.inf: -0.2}, cell="C03")
            + _grid("T9", "H2AFZ", "narrow_histone", {math.inf: 0.4}, cell="C03"))
    return rows


def test_fit_cap_and_rho_reproduce_t406():
    rows = _t406_fixture()
    t6rows = [dict(r, rendering="requested") for r in rows]
    cap = R.fit_cap(rows)
    want = T6.fit_ceilings(t6rows)
    assert cap == {a: d["ceiling"] for a, d in want.items()}
    assert cap["A"] == 80.0 and math.isinf(cap["B"]) and math.isinf(cap["C"])
    rho = R.fit_rho(rows)
    assert rho == {g: d["rho"] for g, d in T6.fit_rho(t6rows).items()}
    assert rho["repressive"] == 0.0


def test_fit_with_a_blind_row_raises():
    rows = _t406_fixture()
    for bad in (dict(rows[0], split="blind"), dict(rows[0], row_kind="blind"),
                {k: v for k, v in rows[0].items() if k != "split"}):
        with pytest.raises(ValueError, match="blind"):
            R.fit_cap(rows + [bad])
        with pytest.raises(ValueError, match="blind"):
            R.fit_rho(rows + [bad])


def test_fit_loco_never_reads_the_target_cell(monkeypatch, tmp_path):
    rows = _t406_fixture()
    seen = []
    real_c, real_r = T6.fit_ceilings, T6.fit_rho
    monkeypatch.setattr(T6, "fit_ceilings", lambda rs, **k: (seen.append(("c", list(rs))), real_c(rs, **k))[1])
    monkeypatch.setattr(T6, "fit_rho", lambda rs, *a, **k: (seen.append(("r", list(rs))), real_r(rs, *a, **k))[1])
    out = R.fit_loco(rows)
    cells = sorted({r["cell"] for r in rows})
    assert sorted(out) == cells and len(seen) == 2 * len(cells)
    for i, cell in enumerate(cells):
        for _, rs in seen[2 * i: 2 * i + 2]:
            assert rs and all(r["cell"] != cell for r in rs)
    monkeypatch.undo()
    for cell in cells:
        assert out[cell] == R.fit_all([r for r in rows if r["cell"] != cell])
    # the CLI path: a grid file whose target-cell rows are poisoned leaves that cell's fit unchanged
    g = tmp_path / "grid.tsv"
    T6.write_tsv(g, R.GRID_COLS + ("var_y",), rows)
    assert R.main(["fit", "--grid", str(g), "--loco", "cell", "--out", str(tmp_path / "a.json")]) == 0
    poisoned = [dict(r, r=-0.9 if r["cell"] == "C01" else r["r"]) for r in rows]
    T6.write_tsv(g, R.GRID_COLS + ("var_y",), poisoned)
    assert R.main(["fit", "--grid", str(g), "--loco", "cell", "--out", str(tmp_path / "b.json")]) == 0
    a = json.loads((tmp_path / "a.json").read_text())["by_cell"]
    b = json.loads((tmp_path / "b.json").read_text())["by_cell"]
    assert a["C01"] == b["C01"] and a["C02"] != b["C02"]


# ---------------------------------------------------------------------------- recipe file
def _recipe(tmp_path, **kw):
    fit = tmp_path / "fits.json"
    fit.write_text('{"cap": {}}\n')
    arm = tmp_path / "ARM.tsv"
    with open(arm, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(R.ARM_COLS)
        w.writerow(["fork6", "none", "pilot", 45, "floored_mean_raw_r2", 0.3, 0.2, 0.4, 0.01, -0.01,
                    0.02, "default"])
    r = {"version": 1, "model_run": "runs/base_trainonly", "trainval_run": "runs/base_trainval",
         "seeds": [0, 1, 2], "ensemble": "arithmetic",
         "processing": {"validation": "recorded", "moesm2": "recorded", "moesm4": "corrected"},
         "moesm4_qn": False, "height": {"rule": "rho", "rho": {"sharp active": 0.6}},
         "cap": {"rule": "ceiling", "values": {"H3K4me3": 40.0, "H3K27me3": None}},
         "control": "mixed", "cross_cell": {"mode": "none", "weight": 0.625},
         "icc_distribution": "calibrated_nb", "arms": {"fork6": str(arm)},
         "fits": {str(fit): R.sha256_file(fit)}}
    r.update(kw)
    p = tmp_path / "recipe_v1.json"
    p.write_text(json.dumps(r))
    return p, r


def test_validate_accepts_a_full_recipe_and_fails_on_a_missing_key(tmp_path):
    p, r = _recipe(tmp_path)
    assert R.validate(r) == []
    assert R.main(["validate", str(p)]) == 0
    for k in R.RECIPE_KEYS:
        bad = {kk: v for kk, v in r.items() if kk != k}
        assert f"missing key {k!r}" in R.validate(bad)
        p.write_text(json.dumps(bad))
        assert R.main(["validate", str(p)]) == 1


def test_validate_checks_fit_hashes_and_arm_files(tmp_path):
    _, r = _recipe(tmp_path)
    f = next(iter(r["fits"]))
    assert any("sha256 differs" in e for e in R.validate(dict(r, fits={f: "0" * 64})))
    assert any("missing" in e for e in R.validate(dict(r, arms={"fork6": str(tmp_path / "no.tsv")})))
    assert any("fork" in e for e in R.validate(dict(r, arms={"fork7": r["arms"]["fork6"]})))


def test_materialize_late_refuses_a_missing_fused_store(tmp_path):
    p, _ = _recipe(tmp_path, cross_cell={"mode": "late", "weight": 0.625,
                                         "store": str(tmp_path / "no_fused_store")})
    tg = tmp_path / "targets.tsv"
    tg.write_text("track\tmeasurement_id\nC02M22\tE1.pooled.uniform.base\n")
    with pytest.raises(SystemExit, match="fused store"):
        R.main(["materialize", "--recipe", str(p), "--store", str(tmp_path), "--targets", str(tg),
                "--task-id", "0", "--truth", "validation", "--out", str(tmp_path / "entry")])


def _tables(tmp_path):
    t = tmp_path / "tables"
    t.mkdir()
    cols = ("measurement_id", "experiment", "assay", "assay_class", "cell", "eic_track", "in_eic",
            "unit", "layer", "arm_knob", "depth_reads", "depth_fragments", "run_type", "read_length",
            "dedup", "control_measurement_id")
    rows = [("E1.pooled.uniform.base", "E1", "H3K4me3", "narrow_histone", "C02", "C02M22", "val",
             "pooled", "uniform", "", "22000000", "", "paired-ended", "76", "1", "CT.pooled.uniform.base"),
            ("E1.pooled.uniform.nodedup", "E1", "H3K4me3", "narrow_histone", "C02", "C02M22", "val",
             "pooled", "uniform", "nodedup", "25000000", "", "paired-ended", "76", "0", ""),
            ("CT.pooled.uniform.base", "CT", "control", "control", "C02", "", "val", "pooled",
             "uniform", "", "40000000", "", "single-ended", "36", "1", "")]
    with open(t / "measurements.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n" + "".join("\t".join(r) + "\n" for r in rows))
    with open(t / "ext.tsv", "w") as fh:
        fh.write("measurement_id\textsize\nE1.pooled.uniform.base\t190\n"
                 "E1.pooled.uniform.nodedup\t190\nCT.pooled.uniform.base\t150\n")
    return t


def test_materialize_writes_the_rendered_track_with_no_shrinkage(tmp_path):
    """PI 2026-12-19: the recipe shrinks nothing. The track written is the render itself, so a
    shrinkage with any rho other than 1 would change it."""
    h5py = pytest.importorskip("h5py")
    p, r = _recipe(tmp_path, control="predicted", height={"rule": "none", "rho": {}})
    v, n, ctl_v = _core(n=3000, seed=9)
    d = tmp_path / "store" / "base_trainonly" / "ens_arithmetic" / "val"
    d.mkdir(parents=True)
    with h5py.File(d / "C02M22.h5", "w") as f:
        for g, a in (("v", v), ("n", n), ("ctl_v", ctl_v)):
            f.create_group(g).create_dataset("chr21", data=a.astype(np.float32))
        f.attrs.update(track="C02M22", assay="H3K4me3", assay_class="narrow_histone", cell="C02")
    (d / "C02M22.h5.done").write_text("")
    tg = tmp_path / "targets.tsv"
    tg.write_text("track\tmeasurement_id\nC02M22\tE1.pooled.uniform.base\n")
    out = tmp_path / "entry"
    assert R.main(["materialize", "--recipe", str(p), "--store", str(tmp_path / "store"), "--targets",
                   str(tg), "--task-id", "0", "--truth", "validation", "--tables",
                   str(_tables(tmp_path)), "--chroms", "chr21", "--out", str(out)]) == 0
    got = np.load(out / "raw" / "C02M22" / "C02M22.npy", allow_pickle=True)[()]["chr21"]
    proc = R.Processing(run_type="paired", tags=22e6, frag_len=190.0, dedup=True, read_length=76.0,
                        removal_reads=None, control="predicted", control_tags=40e6)
    raw = R.render(v.astype(np.float32), n.astype(np.float32), ctl_v.astype(np.float32), proc, cap=40.0)
    np.testing.assert_array_equal(got, raw.astype(np.float32))
    shrunk = R.shrink(raw, float(raw.astype(np.float64).mean()), 0.6).astype(np.float32)
    assert not np.allclose(got, shrunk), "the fixture must be able to tell a shrinkage apart"
    info = json.loads((out / "raw" / "C02M22" / "C02M22.npy.json").read_text())
    assert info["cap"] == 40.0 and info["shrink"] is None and "rho" not in info
    assert info["processing"]["control"] == "predicted"


def test_materialize_refuses_a_recipe_that_still_asks_for_a_shrinkage(tmp_path):
    """Version 1 asked for `height.rule` "rho". Rather than render it silently without the step,
    materialize must refuse it, so no old board is rebuilt with numbers it never had."""
    h5py = pytest.importorskip("h5py")
    p, _ = _recipe(tmp_path, control="predicted", height={"rule": "rho", "rho": {"sharp active": 0.6}})
    v, n, ctl_v = _core(n=3000, seed=9)
    d = tmp_path / "store" / "base_trainonly" / "ens_arithmetic" / "val"
    d.mkdir(parents=True)
    with h5py.File(d / "C02M22.h5", "w") as f:
        for g, a in (("v", v), ("n", n), ("ctl_v", ctl_v)):
            f.create_group(g).create_dataset("chr21", data=a.astype(np.float32))
        f.attrs.update(track="C02M22", assay="H3K4me3", assay_class="narrow_histone", cell="C02")
    (d / "C02M22.h5.done").write_text("")
    tg = tmp_path / "targets.tsv"
    tg.write_text("track\tmeasurement_id\nC02M22\tE1.pooled.uniform.base\n")
    with pytest.raises(SystemExit, match="shrinkage step was dropped"):
        R.main(["materialize", "--recipe", str(p), "--store", str(tmp_path / "store"), "--targets",
                str(tg), "--task-id", "0", "--truth", "validation", "--tables",
                str(_tables(tmp_path)), "--chroms", "chr21", "--out", str(tmp_path / "e2")])


def test_materialize_caps_the_depth_covariate_when_the_recipe_asks_for_the_run_type_cap(tmp_path):
    """A 300 M tag single-end ChIP-seq library renders at 30 M tags with the cap, and at its own
    depth without it. The json records both depths."""
    h5py = pytest.importorskip("h5py")
    v, n, ctl_v = _core(n=3000, seed=11)
    tables = _deep_tables(tmp_path)
    tg = tmp_path / "targets.tsv"
    tg.write_text("track\tmeasurement_id\nC02M22\tE1.pooled.uniform.base\n")
    d = tmp_path / "store" / "base_trainonly" / "ens_arithmetic" / "val"
    d.mkdir(parents=True)
    with h5py.File(d / "C02M22.h5", "w") as f:
        for g, a in (("v", v), ("n", n), ("ctl_v", ctl_v)):
            f.create_group(g).create_dataset("chr21", data=a.astype(np.float32))
        f.attrs.update(track="C02M22", assay="H3K4me3", assay_class="narrow_histone", cell="C02")
    (d / "C02M22.h5.done").write_text("")
    got = {}
    for name, tag_cap in (("on", {"rule": "run_type", "values": R.RUN_TYPE_CAP_TAGS,
                                  "chip_paired": R.CHIP_PAIRED_CAP_TAGS}),
                          ("off", {"rule": "none"})):
        p, _ = _recipe(tmp_path, control="predicted", height={"rule": "none", "rho": {}},
                       cap={"rule": "none", "values": {}}, tag_cap=tag_cap)
        out = tmp_path / f"entry_{name}"
        assert R.main(["materialize", "--recipe", str(p), "--store", str(tmp_path / "store"),
                       "--targets", str(tg), "--task-id", "0", "--truth", "validation", "--tables",
                       str(tables), "--chroms", "chr21", "--out", str(out)]) == 0
        got[name] = (np.load(out / "raw/C02M22/C02M22.npy", allow_pickle=True)[()]["chr21"],
                     json.loads((out / "raw/C02M22/C02M22.npy.json").read_text()))
    assert got["on"][1]["recorded_tags"] == 300e6 and got["on"][1]["processing"]["tags"] == 30e6
    assert got["off"][1]["processing"]["tags"] == 300e6 and got["off"][1]["tag_cap"] is None
    proc = R.Processing(run_type="single", tags=30e6, frag_len=190.0, dedup=True, read_length=76.0,
                        removal_reads=300e6, control="predicted", control_tags=40e6)
    want = R.render(v.astype(np.float32), n.astype(np.float32), ctl_v.astype(np.float32), proc)
    np.testing.assert_array_equal(got["on"][0], want.astype(np.float32))
    assert not np.allclose(got["on"][0], got["off"][0])


def _deep_tables(tmp_path):
    """One validation track, single-end ChIP-seq, 300 M reads: far above the 30 M run-type cap."""
    t = tmp_path / "deep_tables"
    t.mkdir()
    cols = ("measurement_id", "experiment", "assay", "assay_class", "cell", "eic_track", "in_eic",
            "unit", "layer", "arm_knob", "depth_reads", "depth_fragments", "run_type",
            "read_length", "dedup", "removal_reads", "control_measurement_id")
    rows = [("E1.pooled.uniform.base", "E1", "H3K4me3", "narrow_histone", "C02", "C02M22", "val",
             "pooled", "uniform", "", "300000000", "", "single-ended", "76", "1", "300000000",
             "CT.pooled.uniform.base"),
            ("CT.pooled.uniform.base", "CT", "control", "control", "C02", "", "val", "pooled",
             "uniform", "", "40000000", "", "single-ended", "36", "1", "", "")]
    with open(t / "measurements.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n" + "".join("\t".join(r) + "\n" for r in rows))
    with open(t / "ext.tsv", "w") as fh:
        fh.write("measurement_id\textsize\nE1.pooled.uniform.base\t190\n"
                 "CT.pooled.uniform.base\t150\n")
    return t


def _layer_tables(tmp_path):
    """A tables folder whose two validation tracks differ in layer: one uniform, one native."""
    d = tmp_path / "tables"
    d.mkdir()
    cols = ["measurement_id", "eic_track", "in_eic", "unit", "layer", "arm_knob", "assay",
            "assay_class", "cell", "depth_reads", "control_measurement_id"]
    rows = [
        dict(measurement_id="E1.pooled.uniform.base", eic_track="C02M22", in_eic="val",
             unit="pooled", layer="uniform", arm_knob="", assay="H3K4me3",
             assay_class="narrow_histone", cell="C02", depth_reads="100", control_measurement_id=""),
        dict(measurement_id="E2.pooled.native.base", eic_track="C04M16", in_eic="val",
             unit="pooled", layer="native", arm_knob="", assay="H3K27me3",
             assay_class="broad_histone", cell="C04", depth_reads="200", control_measurement_id=""),
    ]
    with open(d / "measurements.tsv", "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow(r)
    with open(d / "ext.tsv", "w", encoding="utf-8", newline="") as fh:
        fh.write("measurement_id\textsize\n")
        for r in rows:
            fh.write(f"{r['measurement_id']}\t190\n")
    return d


def test_a_native_layer_target_has_no_validation_rows_entry(tmp_path):
    """The seven validation board targets that never scored: validation_rows keeps only pooled
    uniform rows, so a board target whose measurement is native-layer is simply absent."""
    d = _layer_tables(tmp_path)
    assert set(R.validation_rows(d)) == {"C02M22"}, "only the uniform track is derived"
    with pytest.raises(KeyError):
        R.validation_rows(d, {"C04M16"})["C04M16"]


def test_target_row_by_id_reads_the_measurement_the_board_names(tmp_path):
    """The fix: read the row the board's target list names, whatever its layer."""
    d = _layer_tables(tmp_path)
    r = R.target_row_by_id(d, "E2.pooled.native.base")
    assert r["eic_track"] == "C04M16"
    assert r["layer"] == "native", "a native-layer row is accepted"
    assert r["row_kind"] == "validation"
    assert r["extsize"] == "190"
    assert r["removal_reads"] == "200"
    uni = R.target_row_by_id(d, "E1.pooled.uniform.base")
    assert uni == R.validation_rows(d)["C02M22"], \
        "where validation_rows does derive a row, the two agree exactly"


def test_target_row_by_id_refuses_a_blind_row_and_an_unknown_id(tmp_path):
    d = _layer_tables(tmp_path)
    with pytest.raises(KeyError):
        R.target_row_by_id(d, "E9.pooled.uniform.base")
    txt = (d / "measurements.tsv").read_text().replace("\tval\t", "\tblind\t", 1)
    (d / "measurements.tsv").write_text(txt)
    with pytest.raises(ValueError):
        R.target_row_by_id(d, "E1.pooled.uniform.base")


def test_render_reports_the_lambda_source_the_scorer_collects():
    """The frozen scorer's collect step reads lambda_source out of every raw json. The recipe wrote
    none, so collect raised KeyError even when every target had scored."""
    from onion_eval import signal_from_counts as S
    v, n, ctl_v = _core(n=2000, seed=3)
    no_ctl = _proc(control="none")
    sig, src = R.render(v, n, ctl_v, no_ctl, with_source=True)
    assert src == "local_background", "no control: the background is the local lambda"
    np.testing.assert_array_equal(sig, R.render(v, n, ctl_v, no_ctl),
                                  "with_source must not change the signal")
    pred = _proc(control="predicted", control_tags=40e6)
    sig2, src2 = R.render(v, n, ctl_v, pred, with_source=True)
    assert src2 == "predicted_control", "a predicted control core is labelled as predicted"
    np.testing.assert_array_equal(sig2, R.render(v, n, ctl_v, pred))
    assert {src, src2} <= set(S.LAMBDA_SOURCES), "both labels are ones the scorer knows"


def test_materialize_records_the_lambda_source(tmp_path):
    h5py = pytest.importorskip("h5py")
    p, _ = _recipe(tmp_path, control="predicted", height={"rule": "none", "rho": {}})
    v, n, ctl_v = _core(n=3000, seed=9)
    d = tmp_path / "store" / "base_trainonly" / "ens_arithmetic" / "val"
    d.mkdir(parents=True)
    with h5py.File(d / "C02M22.h5", "w") as f:
        for g, a in (("v", v), ("n", n), ("ctl_v", ctl_v)):
            f.create_group(g).create_dataset("chr21", data=a.astype(np.float32))
        f.attrs.update(track="C02M22", assay="H3K4me3", assay_class="narrow_histone", cell="C02")
    (d / "C02M22.h5.done").write_text("")
    tg = tmp_path / "targets.tsv"
    tg.write_text("track\tmeasurement_id\nC02M22\tE1.pooled.uniform.base\n")
    out = tmp_path / "entry"
    assert R.main(["materialize", "--recipe", str(p), "--store", str(tmp_path / "store"), "--targets",
                   str(tg), "--task-id", "0", "--truth", "validation", "--tables",
                   str(_tables(tmp_path)), "--chroms", "chr21", "--out", str(out)]) == 0
    info = json.loads((out / "raw" / "C02M22" / "C02M22.npy.json").read_text())
    assert info["lambda_source"] == "predicted_control"


# ------------------------------------------------- the recipe file the PI settled on 2026-12-19
def test_recipe_v2_on_disk_is_the_final_recipe_the_pi_chose():
    """Each of the PI's four choices, read off the committed file: a three-seed arithmetic mean of
    the cores, the run-type tag cap, the mean-matched blend at model share 0.25, and no shrinkage
    anywhere. Version 1 must keep the values it was frozen and registered with."""
    from pathlib import Path
    from tools.t434 import fusion as FU
    root = Path(R.REPO) / "cruxvault/results/t434/recipe"
    v2 = json.loads((root / "recipe_v2.json").read_text())
    assert R.validate(v2, root) == []
    assert v2["seeds"] == [0, 1, 2] and v2["ensemble"] == "arithmetic"
    assert v2["tag_cap"] == {"rule": "run_type", "chip_paired": 60e6,
                             "values": {"chip": 30e6, "dnase": 50e6, "atac": 50e6}}
    assert v2["cross_cell"]["mode"] == "late"
    assert v2["cross_cell"]["weight"] == 0.25 == FU.WEIGHT
    assert v2["cross_cell"]["mean_match"] is True
    assert v2["height"]["rule"] == "none" and v2["height"]["rho"] == {}
    assert v2["icc_distribution"] != "calibrated_nb"       # PI ruling 2026-12-18
    v1 = json.loads((root / "recipe_v1.json").read_text())
    assert v1["cross_cell"]["weight"] == 0.625 and v1["height"]["rule"] == "rho"
