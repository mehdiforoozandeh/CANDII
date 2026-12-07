"""t406 D4: the conversion variants (tools/t406/conversion.py) on small synthetic arrays.

The frozen signal_from_counts (with `counting="extended"`) lives only on the clusters. Here a shim
gives the repo's signal_from_counts the frozen `_signal_extended` branch, restated; the reference
values are computed by hand with scipy's Poisson survival function, independently of both.
"""
from __future__ import annotations

import sys
import types
from pathlib import Path

import numpy as np
import pytest
from scipy.stats import poisson

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "src"))
from tools.t406 import conversion as V  # noqa: E402

SFC0 = pytest.importorskip("tools.onion_eval.signal_from_counts")


def _signal_track(mu, n, assay_class, ctl, cov, *, mode="plug_in", dnase_route="macs2_no_control",
                  counting="extended", gsize=SFC0.MACS2_GSIZE_HS):
    """The frozen signal_track's extended branch (plug-in), restated for the laptop."""
    assert counting == "extended" and mode == "plug_in" and dnase_route == "macs2_no_control"
    mu = np.asarray(mu, np.float64)
    if SFC0.route_of(assay_class) in ("atac", "dnase"):
        assert ctl is None
        lam = SFC0.macs2_lambda(lambda_bg=150.0 * float(cov["depth_reads"]) / gsize, treat_pileup=mu)
        return SFC0.plug_in_neglog10p(mu, 1.0, lam).astype(np.float32), "local_background"
    d, cext = float(cov["extsize"]), float(cov["control_extsize"])
    dep, cdep = float(cov["depth_reads"]), float(cov["control_depth_reads"])
    lam = SFC0.macs2_lambda(lambda_bg=d * dep / gsize,
                            control_pileup=np.asarray(ctl, np.float64) * (d / cext),
                            ratio_treat2control=dep / cdep)
    return SFC0.plug_in_neglog10p(mu, 1.0, lam).astype(np.float32), "observed_control"


SFC = types.SimpleNamespace(signal_track=_signal_track, macs2_lambda=SFC0.macs2_lambda,
                            plug_in_neglog10p=SFC0.plug_in_neglog10p,
                            MACS2_GSIZE_HS=SFC0.MACS2_GSIZE_HS, ATAC_SMOOTH_WIN=150)

CHIP = {"route": "chip", "depth_reads": "2.0e7", "read_length": "36", "extsize": "200",
        "control_depth_reads": "4.0e7", "control_extsize": "180"}   # SE.read_cov gives strings
RC = {"chip": "narrow_histone", "dnase": "DNase-seq", "atac": "ATAC-seq"}   # SE.ROUTE_CLASS


def _mu(n=4000, seed=0):
    rng = np.random.default_rng(seed)
    mu = rng.gamma(0.6, 4.0, n)
    mu[1000:1010] += 60.0                       # a peak
    return mu


def _ref(mu, lam):
    """-log10 P(Poisson(lam) > floor(mu)) by hand."""
    return -np.log10(poisson.sf(np.floor(mu), lam))


def test_entry_matches_hand_reference_chip():
    mu = _mu()
    cov = V.covariates(CHIP, "observed_control")
    assert cov["control_is_predicted"] is False and cov["read_length"] == "36"
    assert V.covariates(CHIP, "predicted_control")["control_is_predicted"] is True
    ctl = np.full(mu.shape, 30.0)               # constant: every MACS2 window equals it
    r = 2.0e7 / 4.0e7
    lam = max(200 * 2.0e7 / SFC.MACS2_GSIZE_HS, 30.0 * (200 / 180) * r)
    out, lam_diff = V.chrom_variants(mu, ctl, cov, "chip", SFC, RC)
    np.testing.assert_allclose(out["entry_recomputed"], _ref(mu + V.EPS, lam), rtol=1e-5, atol=1e-6)
    np.testing.assert_allclose(out["fold"], (mu + V.EPS) / lam, rtol=1e-6)
    assert lam_diff == 0.0
    lam_bg = 200 * 2.0e7 / SFC.MACS2_GSIZE_HS
    np.testing.assert_allclose(out["lambda_genome"], _ref(mu + V.EPS, lam_bg), rtol=1e-5, atol=1e-6)
    np.testing.assert_allclose(out["mu_linear"], mu, rtol=1e-6)
    np.testing.assert_allclose(out["mu_log1p"], np.log1p(mu), rtol=1e-6)


def test_lambda_genome_equals_signal_track_with_zero_control():
    mu = _mu(seed=3)
    cov = V.covariates(CHIP)
    out, _ = V.chrom_variants(mu, np.full(mu.shape, 5.0), cov, "chip", SFC, RC)
    zero = V.convert(mu + V.EPS, np.zeros(mu.shape), cov, "chip", SFC, RC)
    np.testing.assert_array_equal(out["lambda_genome"], zero)


def test_dnase_route_lambda_bg_dominates():
    mu = _mu(seed=1)
    row = {"route": "dnase", "depth_reads": "1.0e11", "read_length": "36", "extsize": "150"}     # lambda_bg >> every mu
    cov = V.covariates(row)
    lam = 150 * 1.0e11 / SFC.MACS2_GSIZE_HS
    assert lam > 5 * mu.max()
    out, lam_diff = V.chrom_variants(mu, None, cov, "dnase", SFC, RC)
    np.testing.assert_allclose(out["entry_recomputed"], _ref(mu + V.EPS, lam), rtol=1e-5, atol=1e-6)
    assert lam_diff == 0.0


def test_scale_changes_heights_not_positions():
    mu = _mu(seed=2)
    cov = V.covariates(CHIP)
    out, _ = V.chrom_variants(mu, np.full(mu.shape, 2.0), cov, "chip", SFC, RC)
    e = out["entry_recomputed"].astype(np.float64)
    order = np.argsort(mu, kind="stable")
    for k in ("0.5", "2", "4"):
        s = out[f"scale_{k}"].astype(np.float64)
        assert np.argmax(s) == np.argmax(e) == np.argmax(mu)
        assert np.all(np.diff(s[order]) >= -1e-5)        # still monotone in mu: same order
    assert out["scale_2"].sum() > e.sum() > out["scale_0.5"].sum()
    assert out["scale_4"].max() > out["scale_2"].max() > e.max()


def test_on_grid_pads_and_truncates():
    a = np.arange(5, dtype=np.float32)
    np.testing.assert_array_equal(V.on_grid(a, 7), [0, 1, 2, 3, 4, 0, 0])
    np.testing.assert_array_equal(V.on_grid(a, 3), [0, 1, 2])


def test_measures_top1_ratio():
    rng = np.random.default_rng(4)
    y = rng.gamma(0.5, 2.0, 100_000)
    top = V.top_bins(y)
    assert top.shape[0] == 1000 and y[top].min() >= np.quantile(y, 0.99) - 1e-9
    m = V.measures(0.5 * y, y, top)
    assert m["r_truth"] == pytest.approx(1.0) and m["top1_ratio"] == pytest.approx(0.5)
    assert np.isnan(V.measures(y - 5.0, y, top)["rlog_truth"])


def test_summarize_paired_bootstrap():
    rows, assay = [], {}
    for i in range(30):
        t = f"C{i:02d}M22"
        assay[t] = "M22" if i < 20 else "M02"
        rows.append({"board": "validation", "track": t, "variant": "entry", "r_truth": 0.5})
        rows.append({"board": "validation", "track": t, "variant": "fold", "r_truth": 0.6})
        rows.append({"board": "validation", "track": t, "variant": "mu_linear",
                     "r_truth": 0.5 + (0.01 if i % 2 else -0.01)})
    cols, out = V.summarize(rows, assay)
    s = {r["variant"]: r for r in out}
    assert [r["variant"] for r in out] == ["entry", "mu_linear", "fold"]
    assert s["fold"]["median_delta_vs_entry"] == pytest.approx(0.1)
    assert s["fold"]["boot_lo"] == pytest.approx(0.1) and s["fold"]["n_better"] == 30
    assert s["mu_linear"]["boot_lo"] < 0 < s["mu_linear"]["boot_hi"]
    assert s["fold"]["n_M02"] == 10 and s["fold"]["median_delta_M22"] == pytest.approx(0.1)
    assert cols[:8] == ["board", "variant", "median_r_truth", "median_delta_vs_entry", "boot_lo",
                        "boot_hi", "n_better", "n"]
    rows.append({"board": "validation", "track": "C99M22", "variant": "entry", "r_truth": 0.9})
    rows.append({"board": "validation", "track": "C99M22", "variant": "fold", "r_truth": 0.1})
    assay["C99M22"] = "M22"
    _, out2 = V.summarize(rows, assay, exclude={"C99M22"})
    s2 = {r["variant"]: r for r in out2}
    assert s2["fold"]["n"] == 30 and s2["fold"]["n_flagged"] == 1
    assert s2["fold"]["boot_lo"] == pytest.approx(0.1)


def test_blind_reads_two_existing_entries_only(tmp_path):
    hdr = "board\texperiment\ttrack\tmeasure\tvalue\n"
    idx_rows = []
    for name, base in (("cap", 0.3), ("unc", 0.31)):
        for t in ("C05M17", "C06M16"):
            (tmp_path / name / "raw" / t).mkdir(parents=True, exist_ok=True)
        for moesm, label in (("moesm2", "raw"), ("moesm4", "qn")):
            (tmp_path / name / f"board_{moesm}.tsv").write_text(
                hdr + "".join(f"{moesm}\t{t}\t{label}\tgwcorr\t{base + i / 10}\n"
                              f"{moesm}\t{t}\t{label}\tmse\t9\n"
                              for i, t in enumerate(("C05M17", "C06M16"))))
    from tools.t406.build_index import COLUMNS
    for t, a in (("C05M17", "M17"), ("C06M16", "M16")):
        r = {c: "" for c in COLUMNS}
        r.update(board="blind", track=t, assay_code=a, scored="1",
                 pred_raw=str(tmp_path / "cap" / "raw" / t / f"{t}.npy"),
                 uncapped_raw=str(tmp_path / "unc" / "raw" / t / f"{t}.npy"))
        idx_rows.append(r)
    idx = tmp_path / "tracks.tsv"
    idx.write_text("\t".join(COLUMNS) + "\n"
                   + "".join("\t".join(r[c] for c in COLUMNS) + "\n" for r in idx_rows))
    assert V.main(["blind", "--index", str(idx), "--out", str(tmp_path / "o")]) == 0
    got = V.read_tsv(tmp_path / "o" / "variants_blind.tsv")
    assert sorted({r["variant"] for r in got}) == ["entry", "uncapped"] and len(got) == 8
    s = {(r["board"], r["variant"]): r for r in V.read_tsv(tmp_path / "o" / "variants_summary_blind.tsv")}
    assert float(s[("moesm2", "uncapped")]["median_delta_vs_entry"]) == pytest.approx(0.01)
