"""t406 FP: training-typical covariates, conversion setup and control / fraglen routes (synthetic)."""
from __future__ import annotations

import csv
import json
import math
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
for p in (ROOT, ROOT / "tools"):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

from tools.t406 import fair_protocol as FP  # noqa: E402

COLS = ("log2_depth", "run_type_pe", "read_length", "lab_id")
NUM = {"log2_depth", "run_type_pe", "read_length"}


def mrow(mid, cls="broad_histone", in_eic="train", rl="36", ctl="", track="", assay="H3K27me3",
         depth="20000000", lab="Bing Ren, UCSD"):
    return {"measurement_id": mid, "assay_class": cls, "assay": assay, "in_eic": in_eic,
            "read_length": rl, "control_measurement_id": ctl, "eic_track": track,
            "depth_reads": depth, "run_type": "single-ended", "lab": lab, "layer": "uniform",
            "dedup": "1", "mapq_threshold": "30"}


def test_typical_meta_median_mode_and_depth_cap():
    v = [[20.0, 0.0, 36.0, 3.0], [22.0, 1.0, 76.0, 2.0], [24.0, 0.0, 36.0, 2.0],
         [21.0, 0.0, 100.0, 3.0]]
    t = FP.typical_meta(v, COLS, NUM)
    assert t[0] == pytest.approx(math.log2(50_000_000))       # depth: the EIC cap, not the median
    assert t[1] == 0.0                                          # median of 0, 1, 0, 0
    assert t[2] == 56.0                                         # median of 36, 76, 36, 100
    assert t[3] == 2.0                                          # mode tie 2 vs 3 -> smallest


def test_mode_smallest_prefers_count_then_smallest():
    assert FP.mode_smallest([5, 5, 1, 2, 2]) == 2.0
    assert FP.mode_smallest([7, 7, 7, 1]) == 7.0


def test_changed_counts_columns():
    assert FP.changed([25.0, 0, 36, 2], [25.575, 0, 36, 3], COLS) == ["log2_depth", "lab_id"]
    assert FP.changed([1, 2, 3, 4], [1, 2, 3, 4], COLS) == []


def _rows_ext():
    rows = [mrow("a", ctl="c1"), mrow("b", ctl="c1", rl="76"), mrow("c", ctl="c2", rl="100"),
            mrow("v", in_eic="val", rl="200", ctl="c9"),               # never counted
            mrow("n", cls="narrow_histone", ctl="c2"),
            mrow("d1", cls="accessibility_dnase"), mrow("d2", cls="accessibility_dnase", rl="27"),
            mrow("c1", cls="control"), mrow("c2", cls="control"), mrow("c9", cls="control")]
    ext = {"a": 180, "b": 200, "c": 160, "v": 999, "n": 150, "d1": 150, "d2": 150,
           "c1": 170, "c2": 190, "c9": 999}
    return rows, {k: {"extsize": str(v)} for k, v in ext.items()}


def test_scoring_setup_chip_uses_training_medians_only():
    rows, ext = _rows_ext()
    s = FP.scoring_setup(rows, ext, "broad_histone")
    assert s["route"] == "chip" and s["lambda_route"] == "predicted_control"
    assert s["extsize"] == 180.0                    # median of 180, 200, 160 (val row 999 left out)
    assert s["control_extsize"] == 170.0            # median of controls c1, c1, c2 = 170, 170, 190
    assert s["read_length"] == 76.0
    assert s["depth_reads"] == 50_000_000 and s["control_depth_reads"] == 50_000_000


def test_scoring_setup_accessibility_local_background_fixed_d():
    rows, ext = _rows_ext()
    s = FP.scoring_setup(rows, ext, "accessibility_dnase")
    assert s["route"] == "dnase" and s["lambda_route"] == "local_background"
    assert s["extsize"] == 150.0 and s["control_extsize"] == ""
    assert s["read_length"] == pytest.approx(31.5)


def test_unknown_class_and_empty_class_refused():
    rows, ext = _rows_ext()
    with pytest.raises(ValueError):
        FP.route_of_class("control")
    with pytest.raises(ValueError):
        FP.scoring_setup(rows, ext, "accessibility_atac")         # no training row of the class


def test_cov_row_never_reads_target_metadata_or_observed_control():
    rows, ext = _rows_ext()
    s = FP.scoring_setup(rows, ext, "broad_histone")
    tgt = mrow("tgt", in_eic="blind", rl="100", ctl="c9", track="C05M17", depth="96000000")
    r = FP.cov_row(tgt, s, "/scratch/x/pred")
    assert r["track"] == "C05M17"
    assert r["control"] == "/scratch/x/pred/control/C05M17.h5"   # the predicted control file
    assert r["depth_reads"] == 50_000_000 and r["read_length"] == "76"
    assert r["extsize"] == "180" and r["frag_len"] == "180" and r["control_extsize"] == "170"
    assert "c9" not in json.dumps(r) and "96000000" not in json.dumps(r)
    d = FP.cov_row(mrow("dn", cls="accessibility_dnase", track="C03M02"),
                   FP.scoring_setup(rows, ext, "accessibility_dnase"), "/p")
    assert d["route"] == "dnase" and d["control"] == "none" and d["control_extsize"] == ""


def test_split_targets_sorted_by_track(tmp_path):
    rows = {m: mrow(m, track=t, in_eic="val") for m, t in (("x", "C09M20"), ("y", "C02M22"))}
    ev = {"imputation_targets": [
        {"target": "x", "split": "val", "regime": "leave_one_assay_out", "inputs": []},
        {"target": "y", "split": "val", "regime": "leave_one_assay_out", "inputs": []},
        {"target": "x", "split": "val", "regime": "correction", "inputs": []},
        {"target": "y", "split": "blind", "regime": "leave_one_assay_out", "inputs": []}]}
    assert [r["eic_track"] for r in FP.split_targets(ev, rows, "val")] == ["C02M22", "C09M20"]


def test_cmd_cov_writes_sorted_rows(tmp_path):
    rows, ext = _rows_ext()
    rows += [mrow("t2", in_eic="val", track="C09M20"), mrow("t1", in_eic="val", track="C02M22",
                                                             cls="accessibility_dnase")]
    keys = list(rows[0])
    for name, data, cols in (("measurements.tsv", rows, keys),
                             ("ext.tsv", [{"measurement_id": k, **v} for k, v in ext.items()],
                              ["measurement_id", "extsize"])):
        with open(tmp_path / name, "w", newline="") as fh:
            w = csv.DictWriter(fh, cols, delimiter="\t")
            w.writeheader()
            w.writerows(data)
    ev = {"imputation_targets": [{"target": m, "split": "val", "inputs": []} for m in ("t2", "t1")]}
    (tmp_path / "ev.json").write_text(json.dumps(ev))
    FP.main(["cov", "--tables", str(tmp_path), "--stats-tables", str(tmp_path), "--evalset",
             str(tmp_path / "ev.json"), "--split", "val", "--pred", "/p", "--out",
             str(tmp_path / "cov.tsv")])
    out = FP.read_tsv(tmp_path / "cov.tsv")
    assert [r["track"] for r in out] == ["C02M22", "C09M20"]
    assert [r["route"] for r in out] == ["dnase", "chip"]
    assert out[1]["control"] == "/p/control/C09M20.h5"


def test_class_typical_with_the_run_encoder(tmp_path):
    pytest.importorskip("torch")
    rows = [mrow("a", lab="L1"), mrow("b", lab="L2", rl="76"), mrow("c", lab="L2"),
            mrow("d", cls="narrow_histone", lab="L1", in_eic="val")]
    with open(tmp_path / "measurements.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    (tmp_path / "covariates.json").write_text(json.dumps({"vocab": {"lab": ["L1", "L2"]}}))
    typ, n = FP.class_typical(tmp_path, None)
    from minicandi import contract as K
    t = dict(zip(K.META_COLUMNS, typ["broad_histone"]))
    assert n == {"broad_histone": 3}                       # the val narrow row is not training
    assert t["log2_depth"] == pytest.approx(math.log2(50e6))
    assert t["read_length"] == 36.0 and t["lab_id"] == 2.0 and t["run_type_pe"] == 0.0


def test_summarize_paired_bootstrap():
    import numpy as np
    from tools.t406.common import paired_bootstrap
    per = [{"track": f"C0{i}M01", "assay_class": "broad_histone", "gwcorr_s1": 0.5,
            "gwcorr_fair": 0.5 + d, "delta": d, "n_changed_excl_depth": int(i % 2),
            "changed_excl_depth": ["lab_id"] if i % 2 else [], "depth_changed": True}
           for i, d in enumerate(np.linspace(-0.1, 0.0, 9))]
    S = {r[0]: r for r in FP.summarize(per, paired_bootstrap)}
    assert S["median_delta_fair_minus_s1"][1] == pytest.approx(-0.05)
    assert S["median_delta_fair_minus_s1"][2] <= -0.05 <= S["median_delta_fair_minus_s1"][3]
    assert S["n_targets_covariates_changed_excl_depth"][1] == 4
    assert S["n_targets_changed_lab_id"][1] == 4 and S["n_targets_depth_changed"][1] == 9


# ---------------------------------------------------------------------------- path tests
def test_score_raw_never_calls_qn(tmp_path, monkeypatch):
    """Blind scoring: convert, then MOESM2 and MOESM4 on the raw track; SE.qn must not run."""
    import types
    calls = []

    def qn(*a, **k):
        raise AssertionError("score-raw called SE.qn")

    SE = types.SimpleNamespace(
        read_cov=lambda path, track: {"track": track, "route": "chip"},
        convert=lambda pred, cov, out, mode, eps: calls.append(("convert", str(out), mode, eps)),
        score=lambda out, board, track, path: calls.append(("score", board, str(path))),
        qn=qn)
    d = tmp_path / "scorer" / "tools" / "t399"
    d.mkdir(parents=True)
    (d / "score_ext.py").write_text("SE = None\n")
    monkeypatch.delitem(sys.modules, "score_ext", raising=False)
    import importlib
    monkeypatch.syspath_prepend(str(d))
    se_mod = importlib.import_module("score_ext")
    monkeypatch.setattr(se_mod, "SE", SE)
    FP.main(["score-raw", "--scorer", str(tmp_path / "scorer"), "--pred", "/p", "--cov", "c.tsv",
             "--track", "C05M17", "--out", str(tmp_path / "e")])
    raw = str(tmp_path / "e" / "raw" / "C05M17" / "C05M17.npy")
    assert calls == [("convert", raw, "plug_in", 1e-6), ("score", "moesm2", raw),
                     ("score", "moesm4", raw)]


def test_predict_fair_overrides_only_target_row_and_control_uses_it():
    torch = pytest.importorskip("torch")
    import contextlib
    import numpy as np
    from minicandi import contract as K
    P = FP.fair_class(None)
    p = object.__new__(P)
    assay = "H3K27me3"
    t, ci = K.TRACK_INDEX[assay], K.TRACK_INDEX[K.CONTROL]
    L, nb, KM = 8, 16, K.K_META
    inp = K.TRACK_INDEX["H3K4me1"]

    def window(chrom, w, inputs, targets):
        c = np.zeros((K.A, KM), np.float32)
        c[t] = 7.0                                   # the target's own C'
        av = np.zeros(K.A, bool)
        av[t] = True
        kind = np.zeros(K.A, np.uint8)
        kind[t] = K.KIND_IMPUTE
        c_in = np.zeros((K.A, KM), np.float32)
        c_in[inp] = 3.0
        return {"c_out": c, "y_avail": av, "y_kind": kind, "c_in": c_in,
                "x_cross": np.full((L, 2), 5.0, np.float32)}   # an extra key must pass through

    seen = []

    def forward(batch):
        seen.append({k: v.clone() for k, v in batch.items()})
        B = batch["c_out"].shape[0]
        mu = batch["c_out"][:, None, :, 1].expand(B, L, K.A).double().numpy().copy()
        return {"n": np.ones_like(mu), "mu": mu}

    p.ds = type("DS", (), {})()
    p.ds.rows = {"m": {"assay": assay}}
    p.ds.n_bins = {"chr21": nb}
    p.ds.window = window
    p.L, p.stride, p.bs, p.predict_control = L, L, 1, True
    p._hidden_target = lambda job: contextlib.nullcontext()
    p._forward = forward
    fair = {i: float(10 + i) for i in range(KM)}
    n, mu, ctl, fed = p.predict_fair({"target": "m", "inputs": []}, "chr21", fair, True)
    assert fed == [10.0 + i for i in range(KM)]
    assert np.all(mu == 11.0) and np.all(ctl == 11.0)            # column 1 of the fair row
    first, second = seen[0], seen[1]
    others = [a for a in range(K.A) if a != t]
    assert torch.all(first["c_out"][:, t] == torch.tensor(fed))
    assert torch.all(first["c_out"][:, others] == 0)              # only row t overridden
    assert torch.all(first["c_in"][:, inp] == 3.0)                 # inputs' C untouched
    assert torch.all(second["c_out"][:, ci] == torch.tensor(fed))  # control asked at the fair row
    assert bool(second["y_avail"][:, ci].all()) and int(second["y_kind"][0, ci]) == K.KIND_IMPUTE
    assert not bool(first["y_avail"][:, ci].any())                 # target pass leaves control off
    assert torch.all(first["x_cross"] == 5.0) and torch.all(second["x_cross"] == 5.0)


def test_relabel_moesm4_raw(tmp_path):
    (tmp_path / "board_moesm4.tsv").write_text(
        "board\texperiment\ttrack\tmeasure\tvalue\nmoesm4\tC05M17\tqn\tgwcorr\t0.4\n"
        "moesm4\tC05M17\tqn\tcombined_rank\t3\n")
    (tmp_path / "SUMMARY.md").write_text(f"## {FP.MOESM4_QN_TITLE}\n")
    assert FP.relabel_moesm4_raw(tmp_path) == 2
    assert {r["track"] for r in FP.read_tsv(tmp_path / "board_moesm4.tsv")} == {"raw"}
    assert FP.MOESM4_RAW_TITLE in (tmp_path / "SUMMARY.md").read_text()
