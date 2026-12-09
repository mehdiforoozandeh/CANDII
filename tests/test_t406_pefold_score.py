"""t406 PF2: pefold_score on synthetic tracks (laptop: the numpy fallback of the frozen measures),
the p-value Average and its leave-one-out mean, the effects table of the reading rule, the proxy
verdict and the collect step."""
import csv
import math
from pathlib import Path

import numpy as np
import pytest

from tools.t406 import common as C
from tools.t406 import pefold_score as S

CHR = ["chr1", "chr2"]


def _write_cache(root, track, d):
    for c, a in d.items():
        p = Path(root) / "truth" / track / f"{c}.npy"
        p.parent.mkdir(parents=True, exist_ok=True)
        np.save(p, np.asarray(a, np.float32))


def _rng_tracks(seed=0, n=(400, 300)):
    rng = np.random.default_rng(seed)
    truth = {c: rng.gamma(0.5, 2.0, size=k).astype(np.float32) for c, k in zip(CHR, n)}
    return rng, truth


def test_score_arrays_blacklist_and_measures():
    rng, truth = _rng_tracks()
    bl = {"chr1": np.array([5, 7, 9]), "chr2": np.array([0])}
    # raw grid = truth + blacklisted bins (+ one extra trailing bin on chr2: cut by align)
    raw = {}
    for c in CHR:
        n_raw = truth[c].shape[0] + len(bl[c]) + (1 if c == "chr2" else 0)
        keep = np.setdiff1d(np.arange(n_raw), bl[c])[: truth[c].shape[0]]
        x = rng.gamma(0.5, 2.0, size=n_raw).astype(np.float32)
        x[keep] = 0.6 * truth[c] + 0.4 * x[keep]
        raw[c] = x
    m = S.score_arrays(raw, truth, CHR, bl)
    x, y = C.scorer_bins(raw, truth, bl=bl, chroms=CHR)
    assert m["n_bins"] == 700 == x.shape[0]
    assert m["gwcorr"] == pytest.approx(np.corrcoef(x, y)[0, 1], abs=1e-12)
    assert m["mse"] == pytest.approx(np.mean((x - y) ** 2), rel=1e-12)
    spearmanr = pytest.importorskip("scipy.stats").spearmanr
    assert m["gwspear"] == pytest.approx(spearmanr(x, y)[0], abs=1e-12)
    srt = np.sort(y)
    sel = y >= srt[len(y) - int(len(y) * 0.01)]
    assert m["mse1obs"] == pytest.approx(np.mean((y[sel] - x[sel]) ** 2), rel=1e-12)
    k = int(round(0.01 * len(y)))
    top = np.argsort(y)[-k:]
    assert m["top1_ratio"] == pytest.approx(x[top].mean() / y[top].mean(), rel=1e-12)
    assert math.isnan(m["gwcorr_pavg"])


def test_pavg_mean_and_loo(tmp_path):
    rng, truth = _rng_tracks(1)
    others = [{c: rng.gamma(0.5, 2.0, size=truth[c].shape[0]) for c in CHR} for _ in range(2)]
    avg = tmp_path / "pavg" / "H3K4me3"
    avg.mkdir(parents=True)
    for c in CHR:
        np.save(avg / f"{c}.npy", truth[c].astype(np.float64) + others[0][c] + others[1][c])
    (avg / "members.txt").write_text("C01M22\tE1\nC02M22\tE2\nC03M22\tE3\n")
    mean = S.load_pavg(avg, CHR)
    loo = S.load_pavg(avg, CHR, "C01M22", truth, loo=True)
    for c in CHR:
        np.testing.assert_allclose(mean[c], (truth[c] + others[0][c] + others[1][c]) / 3)
        np.testing.assert_allclose(loo[c], (others[0][c] + others[1][c]) / 2, atol=1e-6)
    with pytest.raises(ValueError):
        S.load_pavg(avg, CHR, "C09M22", truth, loo=True)


def test_score_row_cli(tmp_path):
    rng, truth = _rng_tracks(2)
    _write_cache(tmp_path / "cache", "C01M22", truth)
    raw = {c: (truth[c] + rng.normal(0, 0.1, truth[c].shape[0])).astype(np.float32) for c in CHR}
    np.save(tmp_path / "raw.npy", raw, allow_pickle=True)
    avg = tmp_path / "pavg" / "H3K4me3"
    avg.mkdir(parents=True)
    for c in CHR:
        np.save(avg / f"{c}.npy", 2.0 * np.ones(truth[c].shape[0]))
    (avg / "members.txt").write_text("C05M22\tE5\nC06M22\tE6\n")
    C._BL = {c: np.zeros(0, np.int64) for c in CHR}
    try:
        rc = S.main(["track", "--raw", str(tmp_path / "raw.npy"), "--truth-cache",
                     str(tmp_path / "cache"), "--track", "C01M22", "--truth-kind", "official",
                     "--chroms", "chr1,chr2", "--average", str(avg), "--set", "pefold",
                     "--entry", "e", "--assay-class", "narrow_histone",
                     "--out", str(tmp_path / "row.tsv")])
    finally:
        C._BL = None
    assert rc == 0
    rows = list(csv.DictReader(open(tmp_path / "row.tsv"), delimiter="\t"))
    assert len(rows) == 1 and tuple(rows[0]) == S.ROW_COLS
    r = rows[0]
    assert r["assay"] == "H3K4me3" and r["chroms"] == "chr1,chr2"
    y = np.concatenate([truth[c] for c in CHR]).astype(np.float64)
    assert float(r["mse_pavg"]) == pytest.approx(np.mean((y - 1.0) ** 2), rel=1e-9)
    assert r["gwcorr_pavg"] == ""                       # a constant Average: nan, written empty
    assert float(r["gwcorr"]) > 0.9


def _per(rows):
    return [{"set": "pefold", "track": t, "truth_kind": "official", "assay": a,
             "assay_class": k, "gwcorr": g, "mse": 1.0, "top1_ratio": 0.2}
            for t, a, k, g in rows]


def test_effects_groups_intervals_and_words():
    tracks = [(f"C{i:02d}M22", "H3K4me3" if i < 6 else "H3K27me3",
               "narrow_histone" if i < 6 else "broad_histone") for i in range(1, 9)]
    cand = _per([(t, a, k, 0.5 + 0.01 * i) for i, (t, a, k) in enumerate(tracks)])
    ref = _per([(t, a, k, 0.4) for t, a, k in tracks])
    eff = S.effects(cand, ref, {})
    allg = [e for e in eff if e["group_kind"] == "all" and e["measure"] == "gwcorr"]
    assert len(allg) == 1 and allg[0]["n"] == 8 and allg[0]["reads_as"] == "gain"
    assert allg[0]["boot_lo"] > 0
    small = [e for e in eff if e["group_kind"] == "assay" and e["group"] == "H3K27me3"
             and e["measure"] == "gwcorr"]
    assert small[0]["n"] == 3 and small[0]["boot_lo"] == "" and small[0]["reads_as"] == ""
    cells = {e["group"] for e in eff if e["group_kind"] == "cell"}
    assert cells == {t[:3] for t, _, _ in tracks}
    assert {e["group_kind"] for e in eff} == set(S.GROUP_KINDS)
    # mse delta 0 everywhere: reported, never worded
    assert all(e["reads_as"] == "" for e in eff if e["measure"] != "gwcorr")
    harm = S.effects(ref, cand, {})
    assert next(e for e in harm if e["group_kind"] == "all"
                and e["measure"] == "gwcorr")["reads_as"] == "harm"


def test_effects_members_override_and_nan_measures():
    cand = _per([("C25M17", "H3K27me3", "broad_histone", 0.5)])
    ref = S.pavg_as_reference([{**cand[0], "gwcorr_pavg": "0.6", "mse_pavg": "2"}])
    eff = S.effects(cand, ref, {"C25M17": {"cell": "CXX", "assay": "A", "assay_class": "K"}})
    assert {e["measure"] for e in eff} == {"gwcorr", "mse"}
    assert {(e["group_kind"], e["group"]) for e in eff} == {("all", "all"), ("assay", "A"),
                                                            ("assay_class", "K"), ("cell", "CXX")}
    g = next(e for e in eff if e["measure"] == "gwcorr" and e["group_kind"] == "all")
    assert g["median_delta"] == pytest.approx(-0.1)


def _rows(n, t1, d, kind="official"):
    return [{"set": "pefold", "entry": "e", "track": f"C{i:02d}M22", "assay": "H3K4me3",
             "assay_class": "narrow_histone", "truth_kind": kind, "chroms": "all23",
             "gwcorr": 0.5 + d + 0.001 * i, "gwspear": 0.1, "mse": 1, "mse1obs": 1, "mse1imp": 1,
             "top1_ratio": t1, "gwcorr_pavg": 0.5, "mse_pavg": 1} for i in range(n)]


@pytest.mark.parametrize("t1,d,verdict", [(0.2, -0.01, "accepted"), (0.2, 0.2, "partial"),
                                          (0.3, -0.01, "partial"), (0.3, 0.2, "rejected")])
def test_proxy_verdict(t1, d, verdict):
    rows = _rows(14, t1, d) + _rows(14, 0.3, 0.2, "normalized")
    summ = {r["key"]: r for r in S.proxy_summary(rows, 14)}
    assert summ["verdict_proxy"]["value"] == verdict
    assert summ["S3_dnase_pe_truth"]["value"] == "not_testable"
    assert summ["norm_S1_top1_ratio"]["holds"] == "no"
    keys = [r["key"] for r in S.proxy_summary(rows, 14)]
    assert keys == ["S1_top1_ratio", "S2_model_minus_average", "S3_dnase_pe_truth",
                    "verdict_proxy", "norm_S1_top1_ratio", "norm_S2_model_minus_average"]


def test_proxy_incomplete():
    summ = {r["key"]: r for r in S.proxy_summary(_rows(13, 0.2, 0.0), 14)}
    assert summ["verdict_proxy"]["value"] == "incomplete"


def test_collect_writes_the_four_files(tmp_path):
    rd = tmp_path / "rows"
    for r in _rows(14, 0.2, -0.01) + _rows(14, 0.25, 0.0, "normalized"):
        S.write_tsv(rd / f"{r['track']}_{r['truth_kind']}.tsv", S.ROW_COLS, [r])
    mem = tmp_path / "members.tsv"
    S.write_tsv(mem, ("track", "cell", "assay", "assay_class"),
                [{"track": f"C{i:02d}M22", "cell": "C25" if i < 7 else "C31", "assay": "H3K4me3",
                  "assay_class": "narrow_histone"} for i in range(14)])
    out = tmp_path / "out"
    out.mkdir()
    assert S.main(["collect", "--rows", str(rd), "--members", str(mem), "--out", str(out)]) == 0
    per = list(csv.DictReader(open(out / "proxy_per_target.tsv"), delimiter="\t"))
    assert len(per) == 28
    summ = {r["key"]: r["value"] for r in csv.DictReader(open(out / "proxy_summary.tsv"),
                                                          delimiter="\t")}
    assert summ["verdict_proxy"] == "accepted" and summ["S3_dnase_pe_truth"] == "not_testable"
    eff = list(csv.DictReader(open(out / "proxy_effects.tsv"), delimiter="\t"))
    assert tuple(eff[0]) == S.EFFECT_COLS
    assert {e["group"] for e in eff if e["group_kind"] == "cell"} == {"C25", "C31"}
    md = (out / "PROXY.md").read_text()
    assert md.count("\n## What this tells us\n") == 1
    tail = md.split("## What this tells us\n", 1)[1].strip()
    assert "`accepted`" in tail
