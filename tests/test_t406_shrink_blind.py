"""t406 E3: the shrink applied to the fair blind tracks (tools/t406/shrink_blind.py)."""
from pathlib import Path

import numpy as np
import pytest

from tools.t406 import recipe as R
from tools.t406 import shrink_blind as S
from tools.t406.common import scorer_bins

RES = Path(__file__).resolve().parents[1] / "cruxvault" / "results" / "t406"
CH = ["chr1", "chr2"]


def _track(seed=0):
    rng = np.random.default_rng(seed)
    raw = {"chr1": rng.gamma(0.4, 3.0, 5003).astype(np.float32),
           "chr2": rng.gamma(0.4, 3.0, 4001).astype(np.float32)}
    truth_len = {"chr1": 4998, "chr2": 3998}          # after blacklist deletion, one bin short
    bl = {"chr1": np.array([3, 4, 5, 100, 6000]), "chr2": np.array([7, 4000, 4001])}
    y = {c: (0.5 * np.delete(raw[c], bl[c][bl[c] < len(raw[c])])[:truth_len[c]]
             + rng.gamma(0.5, 1.0, truth_len[c])).astype(np.float32) for c in CH}
    return raw, truth_len, bl, y


def test_mean_unchanged_on_scored_bins():
    raw, tl, bl, _ = _track()
    m, n = S.scored_mean(raw, tl, bl, CH)
    assert n == sum(tl.values())
    x, _ = scorer_bins(raw, {c: np.zeros(tl[c]) for c in CH}, bl=bl, chroms=CH)
    assert m == pytest.approx(float(x.mean()), rel=1e-12)
    s = S.shrink_track(raw, m, 0.2859)
    m2, _ = S.scored_mean(s, tl, bl, CH)
    assert m2 == pytest.approx(m, rel=1e-6)


def test_gwcorr_unchanged():
    raw, tl, bl, y = _track(1)
    m, _ = S.scored_mean(raw, tl, bl, CH)
    for rho in (0.7230, 0.5282, 0.2859):
        s = S.shrink_track(raw, m, rho)
        x0, y0 = scorer_bins(raw, y, bl=bl, chroms=CH)
        x1, _ = scorer_bins(s, y, bl=bl, chroms=CH)
        r0, r1 = np.corrcoef(x0, y0)[0, 1], np.corrcoef(x1, y0)[0, 1]
        assert r1 == pytest.approx(r0, abs=1e-6)
        assert np.std(x1) == pytest.approx(rho * np.std(x0), rel=1e-5)   # only the height moves


def test_rho_one_is_identity():
    raw, tl, bl, _ = _track(2)
    m, _ = S.scored_mean(raw, tl, bl, CH)
    s = S.shrink_track(raw, m, 1.0)
    for c in CH:
        assert s[c].dtype == np.float32
        np.testing.assert_allclose(s[c], raw[c], rtol=0, atol=2e-6 * max(1.0, float(raw[c].max())))


def test_plan_uses_fit_rho_fair_and_mark_group():
    tracks = [r for r in R.read_tsv(RES / "tracks.tsv") if r["board"] == "blind" and r["scored"] == "1"]
    rho = {r["group"]: r for r in R.read_tsv(RES / "recipe" / "fit_rho_fair.tsv")}
    rows = S.plan_rows(tracks, rho)
    assert len(rows) == 51 and [r["track"] for r in rows] == sorted(r["track"] for r in rows)
    by = {r["track"]: r for r in rows}
    want = {"H3K27me3": ("repressive", 0.285938009), "H3K9me3": ("repressive", 0.285938009),
            "H3K36me3": ("broad active", 0.5282169345), "H3K4me1": ("broad active", 0.5282169345),
            "H3K4me3": ("sharp active", 0.6213939568), "H3K27ac": ("sharp active", 0.6213939568),
            "DNase-seq": ("accessibility", 0.7229701155), "ATAC-seq": ("accessibility", 0.7229701155)}
    for t in tracks:
        g, r = want[t["assay_name"]]
        assert by[t["track"]]["group"] == g == R.mark_group(t["assay_name"], t["assay_class"])
        assert by[t["track"]]["rho"] == pytest.approx(r, abs=1e-9)


def test_plan_fallback_rho_one():
    rows = S.plan_rows([{"track": "C01M99", "assay_name": "H2AFZ", "assay_class": "narrow_histone"}], {})
    assert rows[0]["group"] == "sharp active" and rows[0]["rho"] == 1.0


def test_compare_rows_counts_rank_moves():
    def rows(ranks):
        return {(f"C0{i}M01", "mse"): {"value": str(v), "rank_among_entrants": str(k)}
                for i, (v, k) in enumerate(ranks)}
    f = rows([(1.0, 10), (2.0, 5), (3.0, 7)])
    s = rows([(0.5, 4), (2.5, 9), (3.0, 7)])
    c = [r for r in S.compare_rows(f, s, "moesm2") if r["measure"] == "mse"][0]
    assert (c["n"], c["n_rank_better"], c["n_rank_worse"], c["n_rank_same"]) == (3, 1, 1, 1)
    assert c["median_rank_fair"] == 7 and c["median_rank_shrink"] == 7
