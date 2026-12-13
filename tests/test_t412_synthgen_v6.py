"""t412 generator version 6 (tools/t412/synthgen.py, tools/t412/priors_v6.py) on tiny chromosomes.

Checks: with the version-6 keys absent the version-5 output is unchanged bit for bit; the
fitted NB dispersion trend reaches the coverage counts; the fitted library field has the
requested spread and mean 1, and the Average-alone arm ("off") shares every other draw; the
lab and platform draws stay inside the measured bounds; `--allocation`, `--chroms`, and
`priors_v6.py build --unwire`.
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest

_ROOT = Path(__file__).resolve().parents[1]
for p in (_ROOT / "tools", _ROOT / "tools" / "t412", _ROOT / "src", _ROOT / "tests"):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

from minicandi import contract as C  # noqa: E402
import synthgen as G  # noqa: E402
import test_t412_synthgen as T  # noqa: E402  (tiny genome, Average and features helpers)
from t412 import noisefit as NF  # noqa: E402
from t412 import priors_v6 as PV  # noqa: E402

FITS = _ROOT / "tools" / "t412" / "fits"
V5 = T.V5_PRIORS


def _v5_configs() -> dict:
    v5 = json.loads(V5.read_text())
    return {"v5file": {**v5, **T.SMALL},
            "v5file_ls": {**v5, **T.SMALL, "map.mapq_param_set": "least_squares"}}


#: `T._avg_digest` under the version-5 priors, computed with the synthgen.py of commit ada4b13e
#: (before the version-6 wiring); a change here is a defect of the version-6 code
V5_DIGESTS = {
    "v5file": "c057cdd7fd11d0cc5e31dd56187277f1a1ca4b886c90fd28ca962adef65309af",
    "v5file_ls": "99647795018a2bd5f2f4fd316a51dd9d15bc0efe84530ac15b2bf0d57c807218",
}


@pytest.mark.skipif(sys.platform != "darwin", reason="digests were recorded on macOS (candii env); "
                    "Fir's numpy build gives other float sums, so the digests differ there")
def test_v5_priors_output_is_bit_exact(tmp_path):
    for name, pri in _v5_configs().items():
        assert T._avg_digest(tmp_path, name, pri) == V5_DIGESTS[name], name


@pytest.fixture(scope="module")
def v6priors(tmp_path_factory):
    out = tmp_path_factory.mktemp("p6") / "p6.json"
    PV.main(["build", "--base", str(V5), "--noise", str(FITS / "noise_params.json"),
             "--libvar", str(FITS / "libvar_params.json"),
             "--nuisance", str(FITS / "nuisance_bounds.json"), "--out", str(out)])
    return out


# ------------------------------------------------------------------ noise trend

@pytest.mark.parametrize("cls,paired", [("narrow_histone", False),
                                        ("accessibility_dnase", False)])
def test_trend_noise_gives_the_target_coverage_dispersion(cls, paired):
    a0, a1 = 0.10, 0.05
    n, lam = 400_000, 0.6
    rng = np.random.default_rng(3)

    def size_fn(mu):
        return NF.phi_trend(mu, a0, a1)
    sim = G.ViewSim(cls, np.full(n, lam, np.float32), np.zeros(n, np.float32), 5.0, paired,
                    180.0, 50.0, 150.0, rng, size_fn=size_fn)
    y, _, _, _ = sim.files(None)
    y = y[2000:-2000].astype(np.float64)
    m = y.mean()
    phi = (y.var() - m) / m ** 2
    target = float(NF.phi_trend(m, a0, a1))
    assert abs(phi / target - 1) < 0.25, (phi, target, m)


def _pe_sim(lam, frag_sd, ext, n=1_000_000, a0=0.10, a1=0.05, seed=5):
    rng = np.random.default_rng(seed)
    return G.ViewSim("narrow_histone", np.full(n, lam, np.float32), np.zeros(n, np.float32), 5.0,
                     True, 175.0, frag_sd, ext, rng,
                     size_fn=lambda mu: NF.phi_trend(mu, a0, a1))


def _disp(y):
    y = y[2000:-2000].astype(np.float64)
    m = y.mean()
    return m, (y.var() - m) / m ** 2


@pytest.mark.parametrize("lam", [0.02, 0.05])
def test_pe_fragments_carry_the_fitted_dispersion_and_the_mates_double_them(lam):
    """Real PE tracks count both mates, each extended by the fragment length (EXT_RULE in
    tools/onion_data/extended_counts.py), so a fragment adds 2 where both mates cover a bin.
    With the extension equal to the fragment span (175 bp fragments, 225 bp extension: both
    mates cover the same 9 bins) every count is even and counts / 2 is the fragment coverage,
    which must have the fitted dispersion phi at its mean (here 0.18 and 0.45 fragments per bin,
    count mean 0.36 and 0.9)."""
    sim = _pe_sim(lam, 0.0, 225.0)
    y, _, _, _ = sim.files(None)
    assert (y % 2 == 0).all()
    m, phi = _disp(y // 2)
    target = float(NF.phi_trend(m, 0.10, 0.05))
    assert abs(phi / target - 1) < 0.25, (phi, target, m)


@pytest.mark.parametrize("lam", [0.03, 0.08])
def test_pe_count_dispersion_follows_the_single_end_library(lam):
    """General PE kernel (4 length classes): the count dispersion is the fragment dispersion of
    the same library read single-end, carried through the PE weights, plus the mate-overlap
    Poisson term: (var - M) / M^2 = (S2 - S1) / (S1 M) + phi_u S2 / S1^2, with
    phi_u = phi(M_SE) S1_SE^2 / S2_SE (count mean M = 0.3 to 1)."""
    sim = _pe_sim(lam, 50.0, 150.0)
    y, _, _, _ = sim.files(None)
    m, phi = _disp(y)
    s1, s2 = sim._kernel_moments()
    t1, t2 = sim._kernel_moments(False)
    phi_u = float(NF.phi_trend(t1 * lam, 0.10, 0.05)) * t1 * t1 / t2
    pred = (s2 - s1) / (s1 * m) + phi_u * s2 / s1 ** 2
    assert 0.3 <= m <= 1.2
    assert abs(phi / pred - 1) < 0.25, (phi, pred, m)


def test_trend_size_matches_units_size_for_cuts():
    """A DNase cut adds 1 to 6 bins, so the size equals noisefit.units_size(lam, 6, a0, a1)."""
    lam = np.linspace(0.01, 5, 50)
    sim = G.ViewSim("accessibility_dnase", lam, np.zeros(50), 5.0, False, 150.0, 0.0, 150.0,
                    np.random.default_rng(0))
    got = sim._trend_size(lam, lambda mu: NF.phi_trend(mu, 0.1, 0.05))
    assert np.allclose(got, NF.units_size(lam, 6, 0.1, 0.05))


def test_trend_classes_sum_to_one_nb():
    """The K fragment-length classes share one p per bin, so their sum is NB(lam, size)."""
    rng = np.random.default_rng(0)
    lam = np.full(300_000, 2.0)
    size = np.full(lam.shape, 0.8)
    tot = sum(G.nb_draw_bins(rng, lam / 4, size / 4) for _ in range(4)).astype(float)
    assert abs(tot.mean() / 2.0 - 1) < 0.02
    assert abs(tot.var() / (2.0 + 4.0 / 0.8) - 1) < 0.05


# ------------------------------------------------------------------ library variation

def test_fitted_library_field_spread_and_mean():
    n = 2_000_000
    valid = np.ones(n, bool)
    eta = np.ones(n, np.float32)
    P = {"library.var_model": "fitted", "library.peak_logsd.H3K4me3": 0.0,
         "library.peak_scale_bp.H3K4me3": 5000.0, "library.field_logsd.H3K4me3": 0.4,
         "library.field_scale_bp.H3K4me3": 1.0e5}
    cells = [G.Cell(i, f"c{i}", 0, "d", ["H3K4me3"], 100 + i) for i in range(2)]
    f = [G._libvar_field(c, "H3K4me3", 0, eta, valid, P) for c in cells]
    for x in f:
        assert abs(float(x.mean()) - 1) < 1e-4
    # two independent libraries: their 10 kb log ratio has SD sqrt(2) x 0.4
    b = [np.log(x[: n // 400 * 400].reshape(-1, 400).mean(1)) for x in f]
    sd = float(np.std(b[0] - b[1]))
    assert abs(sd / (np.sqrt(2) * 0.4) - 1) < 0.15, sd
    assert G._libvar_field(cells[0], "H3K4me3", 0, eta, valid,
                           {**P, "library.var_model": "off"}) == 1.0


def _v6_generate(tmp: Path, name: str, priors: Path, extra: dict | None = None, **kw):
    if not (tmp / "genome_src").exists():
        T._genome(tmp / "genome_src")
    feats = G.genome_features(tmp / "genome_src", tmp / "gf.h5", 24)
    fh = T._features(tmp / "genome_src", tmp / "features.h5", feats)
    avg = T._avg_h5(tmp / "avg.h5")
    pri = tmp / f"{name}.json"
    pri.write_text(json.dumps({**json.loads(Path(priors).read_text()),
                               "genome.bins_total": 1.0e6, **(extra or {})}))
    td = G.generate(tmp / name, tmp / "genome_src", T.COV, priors=pri, n_cells=2, n_views=2,
                    assays=T.AVG_ASSAYS, seed=4, biology="average", anchor_average=avg,
                    features=fh, **kw)
    return td


def _rows(td: Path) -> list:
    return list(csv.DictReader(open(td / "measurements.tsv", encoding="utf-8"), delimiter="\t"))


def test_v6_set_is_valid_and_average_alone_shares_the_draws(tmp_path, v6priors):
    arms = ("depth0.50", "mapq0", "nodedup")
    td = {v: _v6_generate(tmp_path, v, v6priors, arms=arms, library_var=v)
          for v in ("fitted", "off")}
    for v, d in td.items():
        used = json.loads((d.parents[1] / "synthgen" / "priors_used.json").read_text())
        assert used["priors"]["library.var_model"] == v
        assert used["priors"]["noise.model"] == "trend"
        assert used["unknown_keys_in_file"] == []
        for r in _rows(d):
            with h5py.File(r["counts_path"].split(":", 1)[1]) as f:
                for c in T.CHROMS:
                    x = f[c][:]
                    assert x.shape == (T.CHROMS[c],) and np.isfinite(x).all()
    # same cells, setups and view effects; different signal
    s = {v: (d.parents[1] / "synthgen" / "setups.tsv").read_text() for v, d in td.items()}
    assert s["fitted"] == s["off"]
    ids = {v: [r["measurement_id"] for r in _rows(d)] for v, d in td.items()}
    assert ids["fitted"] == ids["off"]
    r0 = _rows(td["fitted"])[1]["counts_path"].split(":", 1)[1]
    r1 = _rows(td["off"])[1]["counts_path"].split(":", 1)[1]
    with h5py.File(r0) as a, h5py.File(r1) as b:
        assert not np.array_equal(a["chr21"][:], b["chr21"][:])


def test_v6_keys_are_required_when_a_model_is_on(tmp_path):
    with pytest.raises(ValueError, match="version-6 keys"):
        _v6_generate(tmp_path, "bad", V5, {"noise.model": "trend"})
    with pytest.raises(ValueError, match="version-6 keys"):
        _v6_generate(tmp_path, "bad2", V5, library_var="fitted")


# ------------------------------------------------------------------ plan_cells

def test_plan_cells_draws_only_assays_with_an_average(v6priors):
    """Seed 0 drew H3F3A (no fold-free Average) as an extra assay and generate stopped with
    KeyError 'H3F3A' (round 1, jobs 513390, 513391). With `have`, a drawn assay without an
    Average is replaced; a plan that drew none is unchanged."""
    P, _ = G.load_priors(v6priors)
    vocab = json.loads(T.COV.read_text())["vocab"]
    alloc = json.loads((FITS / "allocation.json").read_text())
    have = set(C.TRACKS) - {"H3F3A"}

    def plan(seed, h):
        cells = G.plan_cells(18, 2, 3, list(G.CORE), P, vocab, seed, None, "average", alloc, h)
        return [(c.assays, c.seed, [[s["fx"] for s in c.views[a]] for a in c.assays])
                for c in cells]
    old0, new0 = plan(0, None), plan(0, have)
    assert any("H3F3A" in a for a, _, _ in old0)               # the round-1 crash case
    assert not any("H3F3A" in a for a, _, _ in new0)
    for a, _, _ in new0:                                       # still n_extra = 3 extras
        assert len([x for x in a if x not in G.CORE + ["DNase-seq", "ATAC-seq"]]) == 3
    for seed in (1, 6):                                        # round-1 seeds: no H3F3A drawn
        old = plan(seed, None)
        assert not any("H3F3A" in a for a, _, _ in old)
        assert plan(seed, have) == old


# ------------------------------------------------------------------ bounded nuisance

def test_bounded_draws_stay_in_the_measured_range(v6priors):
    P, unknown = G.load_priors(v6priors)
    assert unknown == []
    P = {**P, "lab.snr_sd": 2.0, "lab.gc_lin_sd": 10.0, "lab.frag_sd_bp": 200.0,
         "platform.gc_lin_sd": 10.0}
    rng = np.random.default_rng(1)
    st = {"lab": "no such lab", "platform": "no such platform", "kind": "random",
          "class": "narrow_histone", "read_length": 36, "run_type": "single-ended"}
    fx = [G.view_effects(st, P, rng) for _ in range(500)]
    for k, param in G.NUISANCE_OF.items():
        lo, hi = P[f"nuisance.{param}.lo"], P[f"nuisance.{param}.hi"]
        v = np.array([f[k] for f in fx])
        assert v.min() >= lo and v.max() <= hi, k
        assert (v == lo).any() and (v == hi).any(), k          # the wide draws were clipped
    assert "nuisance.platform.nb_size_mult.lo" not in P      # not wired: below its null


# ------------------------------------------------------------------ allocation and chroms

def test_allocation_views_and_depth(tmp_path):
    cells = [{"assay": "H3K4me3", "lab": G.SNYDER, "platform": "OBI:0002049",
              "read_length": 100, "run_type": "paired-ended", "depth_log2": [22.0, 23.0],
              "weight": 1.0},
             {"assay": "H3K4me3", "lab": G.REN, "platform": "OBI:0002001", "read_length": 50,
              "run_type": "single-ended", "depth_log2": [20.0, 21.0], "weight": 1.0}]
    alloc = tmp_path / "alloc.json"
    alloc.write_text(json.dumps({"cells": cells}))
    if not (tmp_path / "genome_src").exists():
        T._genome(tmp_path / "genome_src")
    feats = G.genome_features(tmp_path / "genome_src", tmp_path / "gf.h5", 24)
    fh = T._features(tmp_path / "genome_src", tmp_path / "features.h5", feats)
    pri = tmp_path / "p.json"
    pri.write_text(json.dumps({**json.loads(V5.read_text()), **T.SMALL,
                               "dedup.positions_per_bin": 0.0}))   # depth_reads = drawn depth
    td = G.generate(tmp_path / "al", tmp_path / "genome_src", T.COV, priors=pri, n_cells=3,
                    n_views=3, assays=T.AVG_ASSAYS, seed=2, biology="average",
                    anchor_average=T._avg_h5(tmp_path / "avg.h5"), features=fh,
                    allocation=alloc)
    setups = list(csv.DictReader(open(td.parents[1] / "synthgen" / "setups.tsv"),
                                 delimiter="\t"))
    keys = {(c["lab"], c["platform"], str(c["read_length"]), c["run_type"]): c for c in cells}
    rows = {r["measurement_id"]: r for r in _rows(td)}
    k4 = [s for s in setups if s["assay"] == "H3K4me3"]
    assert k4 and all(s["kind"] == "typical" for s in k4 if s["view"] == "0")
    later = [s for s in k4 if s["view"] != "0"]
    assert len(later) == 6                                 # 3 cells x 2 distinct cells
    for s in later:
        key = (s["lab"], s["platform"], s["read_length"], s["run_type"])
        assert s["kind"] == "alloc" and key in keys
        ci = int(s["cell"][-3:])
        mid = f"SYN{ci:04d}{C.TRACK_INDEX['H3K4me3']:02d}V{s['view']}.pooled.uniform.base"
        lo, hi = keys[key]["depth_log2"]
        assert lo <= np.log2(float(rows[mid]["depth_reads"])) <= hi + 1e-6
    # an assay without an allocation cell keeps the version-5 rule
    assert all(s["kind"] != "alloc" for s in setups if s["assay"] != "H3K4me3")


def test_real_allocation_values_are_in_the_vocabulary():
    alloc = json.loads((FITS / "allocation.json").read_text())
    vocab = json.loads(T.COV.read_text())["vocab"]
    for c in alloc["cells"]:
        assert c["lab"] in vocab["lab"] and c["platform"] in vocab["platform"], c


def test_chroms_writes_only_the_listed_chromosomes(tmp_path):
    td = _v6_generate(tmp_path, "c21", V5, arms=("depth0.50",), chroms=["chr21"])
    for r in _rows(td):
        with h5py.File(r["counts_path"].split(":", 1)[1]) as f:
            assert list(f) == ["chr21"]
    with pytest.raises(ValueError, match="chroms"):
        _v6_generate(tmp_path, "cX", V5, chroms=["chrX"])


# ------------------------------------------------------------------ priors_v6.py

def test_priors_v6_build_and_unwire_mapq(tmp_path, v6priors):
    full = json.loads(Path(v6priors).read_text())
    v4 = json.loads(PV.V4_PRIORS.read_text())
    v5 = json.loads(V5.read_text())
    out = tmp_path / "um.json"
    PV.main(["build", "--base", str(V5), "--noise", str(FITS / "noise_params.json"),
             "--libvar", str(FITS / "libvar_params.json"),
             "--nuisance", str(FITS / "nuisance_bounds.json"), "--unwire", "mapq",
             "--out", str(out)])
    um = json.loads(out.read_text())
    mk = set(PV.keys_of("mapq", full)) | set(PV.keys_of("mapq", v4))
    assert len(mk) > 100
    D = G.default_priors()
    for k in mk:
        assert um.get(k, None) == v4.get(k, D.get(k)), k
    assert um["map.mapq_param_set"] == ""
    assert any(v5[k] != v4.get(k, D.get(k)) for k in mk if k in v5)   # it did restore
    for k, v in full.items():
        if k not in mk and not k.startswith("_"):
            assert um[k] == v, k
    assert um["_v6"]["unwired"] == ["mapq"]
    # every contract track has noise and library keys (ATAC-seq noise from DNase class)
    for a in C.TRACKS:
        assert f"noise.a0.{a}" in full and f"library.field_logsd.{a}" in full, a
    assert full["_v6"]["filled_from_class"]["noise"]["ATAC-seq"] == "accessibility_dnase"
    assert "platform.nb_size_mult" in full["_v6"]["not_wired"]
    with pytest.raises(ValueError):
        PV.build(V5, unwire_list=["labplat"])


# ------------------------------------------------------------------ GC residual (round 3)

def test_gc_assay_term_switch():
    P = {"gc_lin.H3K27ac": 3.0, "gc_resid.H3K27ac": -0.5}
    assert G.gc_assay_term(P, "H3K27ac", True) == 3.0
    P["gc.average_residual"] = 1.0
    assert G.gc_assay_term(P, "H3K27ac", True) == -0.5
    assert G.gc_assay_term(P, "H3K27ac", False) == 3.0        # planted biology: calibrated term
    assert G.gc_assay_term(P, "H3K4me3", True) == 0.0         # no residual measured: none


def _count_digest(td: Path) -> str:
    import hashlib
    h = hashlib.sha256()
    for r in sorted(_rows(td), key=lambda r: r["measurement_id"]):
        with h5py.File(r["counts_path"].split(":", 1)[1]) as f:
            for c in sorted(f):
                h.update(np.ascontiguousarray(f[c][:]).tobytes())
    return h.hexdigest()


def test_gc_residual_key_changes_only_the_assay_gc_term(tmp_path, v6priors):
    """`gc.average_residual` = 1 with gc_resid.<a> = gc_lin.<a> gives the same counts as the
    key absent (no other draw moves); residuals of 0 change the counts; the keys load as known."""
    P, _ = G.load_priors(v6priors)
    same = {"gc.average_residual": 1.0,
            **{f"gc_resid.{a}": P.get(f"gc_lin.{a}", 0.0) for a in C.TRACKS}}
    zero = {"gc.average_residual": 1.0, **{f"gc_resid.{a}": 0.0 for a in C.TRACKS}}
    td = {n: _v6_generate(tmp_path, n, v6priors, x, library_var="off")
          for n, x in (("base", None), ("same", same), ("zero", zero))}
    d = {n: _count_digest(t) for n, t in td.items()}
    assert d["same"] == d["base"]
    assert d["zero"] != d["base"]
    used = json.loads((td["zero"].parents[1] / "synthgen" / "priors_used.json").read_text())
    assert used["unknown_keys_in_file"] == []


def test_libvar_on_switch():
    assert G.libvar_on({}, "H3K27ac")                                  # no key: every assay
    P = {"library.var_only.chipseq-control": 1.0}
    assert G.libvar_on(P, C.CONTROL) and not G.libvar_on(P, "H3K27ac")
    assert G.libvar_on({"library.var_only.chipseq-control": 0.0}, "H3K27ac")


def test_libvar_only_key_restricts_the_field(tmp_path, v6priors):
    """Round 4: `library.var_only.<assay>` limits the fitted field to the listed assays. Listing
    no generated assay gives the Average alone ("off") bit for bit; listing the control changes
    the counts; the key loads as known."""
    none = {"library.var_only.H3K9me2": 1.0}
    ctrl = {"library.var_only.chipseq-control": 1.0}
    td = {"off": _v6_generate(tmp_path, "off", v6priors, library_var="off"),
          "none": _v6_generate(tmp_path, "none", v6priors, none, library_var="fitted"),
          "ctrl": _v6_generate(tmp_path, "ctrl", v6priors, ctrl, library_var="fitted"),
          "all": _v6_generate(tmp_path, "all", v6priors, library_var="fitted")}
    assert "H3K9me2" not in T.AVG_ASSAYS and C.CONTROL in T.AVG_ASSAYS
    d = {n: _count_digest(t) for n, t in td.items()}
    assert d["none"] == d["off"]
    assert d["ctrl"] != d["off"] and d["ctrl"] != d["all"]
    used = json.loads((td["ctrl"].parents[1] / "synthgen" / "priors_used.json").read_text())
    assert used["unknown_keys_in_file"] == []


def test_crop_arms_are_single_end_subsets_of_the_base(tmp_path, v6priors):
    """Round 4: a crop arm exists only for a single-end view longer than the crop length; it is a
    subset of the deduplicated base units (every bin <= the base) and loses the most reads where
    the shorter read maps worst; QC v2 keys it as `readlen`."""
    from t412 import realism as RZ
    arms = ("depth0.50", "crop36", "crop50")
    td = _v6_generate(tmp_path, "crop", v6priors, arms=arms, library_var="off")
    rows = _rows(td)
    by = {r["measurement_id"]: r for r in rows}
    crops = [r for r in rows if r["arm_knob"] == "crop"]
    assert crops
    for r in rows:
        if r["arm_knob"]:
            continue
        for arm in ("crop36", "crop50"):
            has = f"{r['experiment']}.pooled.uniform.{arm}" in by
            want = (r["run_type"] != "paired-ended"
                    and int(r["read_length"]) > int(G.ARMS[arm][1]))
            assert has == want
    for r in crops:
        p = by[r["parent_measurement_id"]]
        assert r["read_length"] == r["arm_value"]
        assert RZ.contrast_key(p, r)[0] == "readlen"
        with h5py.File(r["counts_path"].split(":", 1)[1]) as a, \
                h5py.File(p["counts_path"].split(":", 1)[1]) as b:
            for c in T.CHROMS:
                assert (a[c][:] <= b[c][:]).all()


# ------------------------------------------------------------------ round 5: ATAC fragments

PAIRS = [(1, 0.125), (2, 0.25), (3, 0.125), (5, 0.125), (8, 0.125), (12, 0.125), (25, 0.125)]


def _pair_keys(cls="accessibility_atac", pairs=PAIRS) -> dict:
    k = {f"access.pair.{cls}.n": float(len(pairs))}
    for j, (d, w) in enumerate(pairs):
        k[f"access.pair.{cls}.d.{j}"] = float(d)
        k[f"access.pair.{cls}.w.{j}"] = float(w)
    return k


def test_access_pairs_keys():
    assert G.access_pairs({}, "accessibility_atac") is None
    assert G.access_pairs({"access.pair.accessibility_atac.n": 0.0}, "accessibility_atac") is None
    assert G.access_pairs(_pair_keys(), "accessibility_atac") == PAIRS
    assert G.access_pairs(_pair_keys(), "accessibility_dnase") is None


@pytest.mark.parametrize("pairs", [None, PAIRS])
def test_atac_fragments_split_whole_and_keep_the_fitted_dispersion(pairs):
    """With mate pairs the halves split whole fragments, so the lag-0 statistic of the halves,
    sum (pr1 - pr2)^2 / sum counts, is 1 + sum_D w_D max(0, 6 - D) / 6 (the share of covered
    bin-units whose mate covers the same bin; atac_pairs.py measures it on real halves); without
    pairs it is 1. The coverage mean stays 6 lam per bin and a fragment is two read lines. The
    coverage dispersion is the fitted phi(M) plus the mate-overlap Poisson term
    (S2 - S1) / (S1 M), as for paired-end ChIP (zero without pairs): the ATAC noise fit holds no
    paired-end pair (it is the DNase-like class fit), and the real halves show the overlap."""
    n, lam, a0, a1 = 400_000, 0.15, 0.10, 0.05
    sim = G.ViewSim("accessibility_atac", np.full(n, lam, np.float32), np.zeros(n, np.float32),
                    5.0, True, 150.0, 0.0, 150.0, np.random.default_rng(7),
                    size_fn=lambda mu: NF.phi_trend(mu, a0, a1), pairs=pairs)
    y, p1, p2, reads = sim.files(None)
    y, p1, p2 = (v[2000:-2000].astype(np.float64) for v in (y, p1, p2))
    g0 = float(((p1 - p2) ** 2).sum() / y.sum())
    want = 1.0 + (sum(w * max(0, 6 - d) for d, w in pairs) / 6 if pairs else 0.0)
    assert abs(g0 - want) < 0.02, (g0, want)
    assert abs(y.mean() / (6 * lam) - 1) < 0.02
    assert abs(reads / (lam * n) - 1) < 0.02
    if pairs:
        assert reads % 2 == 0
    m = y.mean()
    phi = (y.var() - m) / m ** 2
    s1, s2 = sim._kernel_moments()
    target = float(NF.phi_trend(m, a0, a1)) + (s2 - s1) / (s1 * m)
    assert (s2 > s1) == bool(pairs)
    assert abs(phi / target - 1) < 0.25, (phi, target, m)


def test_atac_thinning_drops_both_cuts_of_a_fragment():
    """A depth arm thins fragments, as the real arms do (align_views.thin_nested). Cut by cut,
    each bin of the arm is a binomial thinning of the base bin, so its non-zero share equals the
    bin-level null's; with pairs a dropped fragment takes 2 from the bins both cuts cover, so the
    arm has fewer non-zero bins than the null (real ATAC: lr_map_0 < 0, QC2.md of round 4)."""
    n = 400_000
    lr = {}
    for name, pairs in (("cuts", None), ("pairs", PAIRS)):
        sim = G.ViewSim("accessibility_atac", np.full(n, 0.05, np.float32),
                        np.zeros(n, np.float32), 50.0, True, 150.0, 0.0, 150.0,
                        np.random.default_rng(11), thin_after_dedup=True, pairs=pairs)
        b, _, _, _ = sim.files(None)
        d, _, _, _ = sim.files("depth0.50")
        assert (d <= b).all()
        null = np.random.default_rng(1).binomial(b, 0.5)
        lr[name] = float(np.log((d > 0).mean() / (null > 0).mean()))
    assert abs(lr["cuts"]) < 0.02 and lr["pairs"] < -0.05, lr


def test_atac_pair_keys_change_only_paired_atac(tmp_path, v6priors):
    """`access.pair.accessibility_atac.n` = 0 is the cut model bit for bit; the fitted classes
    change the paired-end ATAC tracks; the keys load as known."""
    td = {"base": _v6_generate(tmp_path, "pbase", v6priors, library_var="off"),
          "zero": _v6_generate(tmp_path, "pzero", v6priors,
                               {"access.pair.accessibility_atac.n": 0.0}, library_var="off"),
          "pairs": _v6_generate(tmp_path, "ppairs", v6priors, _pair_keys(), library_var="off")}
    d = {n: _count_digest(t) for n, t in td.items()}
    assert d["zero"] == d["base"]
    rows = {n: {r["measurement_id"]: r for r in _rows(t)} for n, t in td.items()}
    atac_pe = [m for m, r in rows["pairs"].items()
               if r["assay"] == "ATAC-seq" and r["run_type"] == "paired-ended"]
    assert atac_pe
    for m in atac_pe:
        with h5py.File(rows["pairs"][m]["counts_path"].split(":", 1)[1]) as a, \
                h5py.File(rows["base"][m]["counts_path"].split(":", 1)[1]) as b:
            assert any((a[c][:] != b[c][:]).any() for c in T.CHROMS)
    used = json.loads((td["pairs"].parents[1] / "synthgen" / "priors_used.json").read_text())
    assert used["unknown_keys_in_file"] == []


# ------------------------------------------------------------------ round 7: covariate effects

R7_ARMS = ("depth0.50", "mapq0", "nodedup")


def _file_digests(td: Path) -> dict:
    import hashlib
    out = {}
    for r in _rows(td):
        h = hashlib.sha256()
        with h5py.File(r["counts_path"].split(":", 1)[1]) as f:
            for c in sorted(f):
                h.update(np.ascontiguousarray(f[c][:]).tobytes())
        out[r["measurement_id"]] = h.hexdigest()
    return out


def _r7_keys(dup=True, gc=True) -> dict:
    k = {}
    for cls in G.CLASSES:
        if dup:
            k[f"dup.mix.{cls}"] = 0.3
            k[f"dup.cluster_size.{cls}"] = 0.5
        if gc:
            for b in range(10):
                k[f"map.q0_gc.{cls}.{b}"] = 0.5 + 0.1 * b
    return k


def test_round7_neutral_keys_are_bit_exact(tmp_path, v6priors):
    """dup.mix = 1, dup.cluster_size = 0, flat map.q0_gc weights and arms.depth_pe = 1 give the
    round-6 counts bit for bit; the keys load as known."""
    neutral = {}
    for cls in G.CLASSES:
        neutral.update({f"dup.mix.{cls}": 1.0, f"dup.cluster_size.{cls}": 0.0,
                        f"arms.depth_pe.{cls}": 1.0})
    td = {"base": _v6_generate(tmp_path, "r7base", v6priors, arms=R7_ARMS, library_var="off"),
          "neutral": _v6_generate(tmp_path, "r7neutral", v6priors, neutral, arms=R7_ARMS,
                                  library_var="off")}
    assert _count_digest(td["neutral"]) == _count_digest(td["base"])
    used = json.loads((td["neutral"].parents[1] / "synthgen" / "priors_used.json").read_text())
    assert used["unknown_keys_in_file"] == []


def test_round7_dup_keys_change_only_the_nodedup_arm():
    """With one seed, the duplicate mix and cluster keys leave the base and the depth and mapq0
    arms of a view unchanged and change its nodedup arm (in a whole set the later draws of the
    cell's stream then differ, so only this view-level check is exact)."""
    rng0 = np.random.default_rng(2)
    lam = rng0.gamma(0.5, 0.4, 100_000).astype(np.float32)
    lost = (0.1 * lam).astype(np.float32)
    out = {}
    for name, kw in (("old", {}), ("new", {"dup_mix": 0.3, "dup_k": 0.5})):
        sim = G.ViewSim("narrow_histone", lam, lost, 5.0, False, 200.0, 50.0, 200.0,
                        np.random.default_rng(9), 0.13, 0.8, thin_after_dedup=True, **kw)
        out[name] = {arm: sim.files(arm)[0] for arm in (None, "depth0.50", "mapq0", "nodedup")}
    for arm in (None, "depth0.50", "mapq0"):
        assert np.array_equal(out["old"][arm], out["new"][arm]), arm
    assert not np.array_equal(out["old"]["nodedup"], out["new"]["nodedup"])
    assert (out["new"]["nodedup"] >= out["new"][None]).all()


def test_round7_gc_keys_change_the_mapq0_arm(tmp_path, v6priors):
    """The GC weights of the lost reads change the mapq0 arms; the set has the same rows."""
    base = _file_digests(_v6_generate(tmp_path, "r7g0", v6priors, arms=R7_ARMS,
                                      library_var="off"))
    gc = _file_digests(_v6_generate(tmp_path, "r7g1", v6priors, _r7_keys(dup=False),
                                    arms=R7_ARMS, library_var="off"))
    assert base.keys() == gc.keys()
    mq = [m for m in base if m.endswith(".mapq0")]
    assert mq and any(base[m] != gc[m] for m in mq)


def test_dup_copies_is_nb_per_bin_and_zero_without_units():
    """Copies of u units with mean r w per unit and cluster size k: NB(r w u, k u), so the mean is
    r w u and the variance r w u + (r w)^2 u / k; a bin with no unit gets no copy."""
    rng = np.random.default_rng(3)
    u = np.full(400_000, 4, np.int64)
    u[::2] = 0
    r, k = 0.2, 0.5
    a = G.dup_copies(rng, r * u, k * u)
    assert (a[u == 0] == 0).all()
    x = a[u > 0].astype(np.float64)
    m, want_v = r * 4, r * 4 + (r * r) * 4 / k
    assert abs(x.mean() / m - 1) < 0.02
    assert abs(x.var() / want_v - 1) < 0.05


def test_dup_mix_keeps_the_rate_weighted_mean():
    """dup.mix a: w = (1 - a) + a w_signal; the rate-weighted mean of w stays 1, and the spread
    shrinks toward the reads (a = 0: every weight 1)."""
    lam = np.random.default_rng(0).gamma(0.5, 2.0, 50_000).astype(np.float32)
    ws = {}
    for a in (1.0, 0.3, 0.0):
        sim = G.ViewSim("narrow_histone", lam, np.zeros_like(lam), 5.0, False, 200.0, 50.0,
                        200.0, np.random.default_rng(1), 0.1, 1.0, dup_mix=a)
        w = sim.dup_w.astype(np.float64)
        assert abs((w * lam).sum() / lam.sum() - 1) < 1e-4
        ws[a] = w
    assert ws[1.0].std() > ws[0.3].std() > 0
    assert np.allclose(ws[0.0], 1.0, atol=1e-5)


def test_q0_gc_weights_reshape_the_lost_reads_and_keep_the_total():
    rng = np.random.default_rng(5)
    n = 20_000
    ft = G.Feat(gc=rng.random(n).astype(np.float32), cpg=np.zeros(n, np.float32),
                uniq=np.ones(n, np.float32), valid=np.ones(n, bool),
                mapcls=rng.integers(0, G.N_MAP, n).astype(np.int8))
    cls = "narrow_histone"
    P = {"map.mapq_param_set": "calibrated"}
    for i in range(G.N_MAP):
        P[f"map.q0_local_cal.{cls}.{i}"] = 0.1
        P[f"map.q0_uniform_cal.{cls}.{i}"] = 0.05
    lam = rng.gamma(1.0, 1.0, n).astype(np.float32)
    old = G.mapq0_lost(P, cls, lam, lam, None, ft)
    g = {f"map.q0_gc.{cls}.{b}": 1.0 + b for b in range(10)}
    new = G.mapq0_lost({**P, **g}, cls, lam, lam, None, ft)
    assert abs(new.sum() / old.sum() - 1) < 1e-5
    dec = G.gc_deciles(ft)
    r = [new[dec == b].sum() / old[dec == b].sum() for b in (0, 9)]
    assert abs(r[1] / r[0] - 10.0) < 1e-3
    assert G.q0_gc_weights(P, cls) is None


def test_depth_pe_key_drops_only_paired_end_depth_arms(tmp_path, v6priors):
    keys = {f"arms.depth_pe.{cls}": 0.0 for cls in ("narrow_histone", "broad_histone")}
    td = _v6_generate(tmp_path, "r7dpe", v6priors, keys, arms=R7_ARMS, library_var="off")
    rows = _rows(td)
    by = {r["measurement_id"]: r for r in rows}
    seen = set()
    for r in rows:
        if r["arm_knob"]:
            continue
        has = f"{r['experiment']}.pooled.uniform.depth0.50" in by
        chip = r["assay_class"] in ("narrow_histone", "broad_histone")
        want = not (chip and r["run_type"] == "paired-ended")
        assert has == want, (r["measurement_id"], r["run_type"])
        assert f"{r['experiment']}.pooled.uniform.mapq0" in by
        seen.add((chip, r["run_type"]))
    assert (True, "paired-ended") in seen and (True, "single-ended") in seen


# ----------------------------------------------------------------------------- round 8

def _se_sim(**kw):
    rng0 = np.random.default_rng(2)
    lam = rng0.gamma(0.3, 0.3, 100_000).astype(np.float32)
    return G.ViewSim("control", lam, (0.1 * lam).astype(np.float32), 5.0, False, 200.0, 50.0,
                     200.0, np.random.default_rng(9), 0.3, 0.0, thin_after_dedup=True, **kw)


def test_round8_same_strand_copies_add_no_read_where_the_parent_has_none():
    """A single-end PCR copy keeps its strand: the nodedup coverage is the base coverage plus
    copies, never above zero where the base is zero (real control and ATAC nodedup pairs have a
    zero-fraction change of exactly 0). The old strand redraw breaks this; the base, depth and
    mapq0 arms are unchanged by the key."""
    out = {}
    for name, kw in (("old", {}), ("new", {"dup_same_strand": True}),
                     ("new_nb", {"dup_same_strand": True, "dup_k": 0.5})):
        sim = _se_sim(**kw)
        out[name] = {arm: sim.files(arm)[0] for arm in (None, "depth0.50", "mapq0", "nodedup")}
    for arm in (None, "depth0.50", "mapq0"):
        assert np.array_equal(out["old"][arm], out["new"][arm]), arm
    for name in ("new", "new_nb"):
        base, nd = out[name][None], out[name]["nodedup"]
        assert (nd >= base).all() and (nd[base == 0] == 0).all() and nd.sum() > base.sum()
    assert (out["old"]["nodedup"][out["old"][None] == 0] > 0).any()


def test_round8_dup_map_weights_keep_the_rate_weighted_mean():
    """dup.map weights per mappability stratum multiply the duplicate weight; the rate-weighted
    mean stays 1 (same duplicate total), and the stratum ratio is the weight ratio."""
    rng = np.random.default_rng(4)
    lam = rng.gamma(0.5, 2.0, 60_000).astype(np.float32)
    mc = rng.integers(0, G.N_MAP, lam.shape[0])
    wm = np.linspace(2.0, 0.5, G.N_MAP)
    for exp_, mix in ((0.0, 1.0), (0.8, 0.3)):
        base = G.ViewSim("accessibility_atac", lam, np.zeros_like(lam), 5.0, False, 150.0,
                         50.0, 150.0, np.random.default_rng(1), 0.1, exp_, dup_mix=mix)
        sim = G.ViewSim("accessibility_atac", lam, np.zeros_like(lam), 5.0, False, 150.0,
                        50.0, 150.0, np.random.default_rng(1), 0.1, exp_, dup_mix=mix,
                        dup_map=wm[mc])
        w = sim.dup_w.astype(np.float64)
        assert abs((w * lam).sum() / lam.sum() - 1) < 1e-4
        w0 = np.ones_like(w) if base.dup_w is None else base.dup_w.astype(np.float64)
        r = w / w0
        assert abs(r[mc == 0].mean() / r[mc == G.N_MAP - 1].mean() - 4.0) < 1e-3


def test_round8_q0_map_weights_reshape_the_lost_reads_and_keep_the_total():
    rng = np.random.default_rng(6)
    n = 20_000
    ft = G.Feat(gc=rng.random(n).astype(np.float32), cpg=np.zeros(n, np.float32),
                uniq=np.ones(n, np.float32), valid=np.ones(n, bool),
                mapcls=rng.integers(0, G.N_MAP, n).astype(np.int8))
    cls = "control"
    P = {"map.mapq_param_set": "calibrated"}
    for i in range(G.N_MAP):
        P[f"map.q0_local_cal.{cls}.{i}"] = 0.1
        P[f"map.q0_uniform_cal.{cls}.{i}"] = 0.05
    P.update({f"map.q0_gc.{cls}.{b}": 1.0 + 0.1 * b for b in range(10)})
    lam = rng.gamma(1.0, 1.0, n).astype(np.float32)
    old = G.mapq0_lost(P, cls, lam, lam, None, ft)
    m = {f"map.q0_map.{cls}.{s}": (3.0 if s == 0 else 1.0) for s in range(G.N_MAP)}
    new = G.mapq0_lost({**P, **m}, cls, lam, lam, None, ft)
    assert abs(new.sum() / old.sum() - 1) < 1e-5
    r0 = new[ft.mapcls == 0].sum() / old[ft.mapcls == 0].sum()
    r8 = new[ft.mapcls == 8].sum() / old[ft.mapcls == 8].sum()
    assert abs(r0 / r8 - 3.0) < 1e-3
    assert G.stratum_weights(P, f"map.q0_map.{cls}") is None


def test_round8_sharpen_is_a_power_of_eta_and_neutral_at_one():
    eta = np.random.default_rng(7).gamma(0.5, 2.0, 1000).astype(np.float32)
    assert G.sharpen(eta, {}, "DNase-seq") is eta
    assert G.sharpen(eta, {"average.sharpen.DNase-seq": 1.0}, "DNase-seq") is eta
    s = G.sharpen(eta, {"average.sharpen.DNase-seq": 1.5}, "DNase-seq")
    assert np.allclose(s, eta.astype(np.float64) ** 1.5)
    top = np.sort(s)[-10:].sum() / s.sum()
    assert top > np.sort(eta)[-10:].sum() / eta.sum()


def test_round8_keys_load_and_sharpen_changes_only_its_assay(tmp_path, v6priors):
    """The round-8 keys load as known. average.sharpen.<assay> changes the base tracks of that
    assay only (its own signal; every draw is shared)."""
    keys = {"average.sharpen.H3K4me3": 1.4}
    base = _file_digests(_v6_generate(tmp_path, "r8s0", v6priors, arms=R7_ARMS,
                                      library_var="off"))
    td = _v6_generate(tmp_path, "r8s1", v6priors, {**keys, "dup.same_strand": 1.0,
                                                   **{f"dup.map.control.{s}": 1.0
                                                      for s in range(G.N_MAP)},
                                                   **{f"map.q0_map.control.{s}": 1.0
                                                      for s in range(G.N_MAP)}},
                      arms=R7_ARMS, library_var="off")
    used = json.loads((td.parents[1] / "synthgen" / "priors_used.json").read_text())
    assert used["unknown_keys_in_file"] == []
    sh = _file_digests(_v6_generate(tmp_path, "r8s2", v6priors, keys, arms=R7_ARMS,
                                    library_var="off"))
    rows = {r["measurement_id"]: r for r in _rows(td)}
    assert base.keys() == sh.keys()
    changed = {rows[m]["assay"] for m in base if base[m] != sh[m]}
    assert changed == {"H3K4me3"}, changed
