"""t406 CF: clamp rule, blind-setup encoding, override plumbing and verdict rule (synthetic data)."""
from __future__ import annotations

import contextlib
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
for p in (ROOT, ROOT / "tools"):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

torch = pytest.importorskip("torch")
from minicandi import contract as K  # noqa: E402
from minicandi.covariates import CovariateEncoder  # noqa: E402
from tools.t406 import cf_predict as CF  # noqa: E402

VOCAB = {"lab": ["Bing Ren, UCSD", "Bradley Bernstein, Broad", "John Stamatoyannopoulos, UW",
                 "Joseph Costello, UCSF", "Michael Snyder, Stanford"],
         "platform": ["OBI:0000703", "OBI:0002001", "OBI:0002049"]}
COL = {c: K.META_COLUMNS.index(c) for c in CF.FIELDS}


def enc():
    return CovariateEncoder({"vocab": VOCAB})


def row(assay="H3K27me3", rl="36", rt="single-ended", lab="Bing Ren, UCSD",
        platform="OBI:0002001", in_eic="train", cls=""):
    return {"assay": assay, "assay_class": cls, "read_length": rl, "run_type": rt, "lab": lab,
            "platform": platform, "depth_reads": "1000000", "dedup": "1", "mapq_threshold": "30",
            "in_eic": in_eic}


def test_blind_values_use_encoder_vocab():
    v = CF.blind_values(row(), enc())
    assert v == {COL["run_type_pe"]: 1.0, COL["read_length"]: 100.0, COL["lab_id"]: 5.0,
                 COL["platform_id"]: 3.0}
    d = CF.blind_values(row(assay="DNase-seq"), enc())           # class blind setup: 76 bp, UW lab
    assert d[COL["read_length"]] == 76.0 and d[COL["lab_id"]] == 3.0


def test_unknown_value_encodes_as_zero():
    e = CovariateEncoder({"vocab": {"lab": ["x"], "platform": ["y"]}})
    v = CF.blind_values(row(), e)
    assert v[COL["lab_id"]] == 0.0 and v[COL["platform_id"]] == 0.0


def test_class_stats_and_clamp():
    rows = [row(rl="36"), row(rl="83", lab="Bradley Bernstein, Broad"),
            row(rl="50", lab="Bradley Bernstein, Broad", platform="OBI:0000703"),
            row(rl="200", lab="Michael Snyder, Stanford", in_eic="val"),       # not training
            row(assay="H3K4me3", rl="100", lab="Michael Snyder, Stanford")]    # other class
    st = CF.class_train_stats(rows, enc())
    b = st["broad_histone"]
    assert b["read_length"] == (36.0, 83.0) and b["run_type_pe"] == (0.0, 0.0)
    assert b["lab_id"] == {1: 1, 2: 2} and b["platform_id"] == {2: 2, 1: 1}
    c = CF.clamp(CF.blind_values(row(), enc()), b)
    assert c[COL["read_length"]] == 83.0           # 100 clipped to the class max
    assert c[COL["run_type_pe"]] == 0.0            # paired-end clipped to the class range
    assert c[COL["lab_id"]] == 2.0                 # Snyder unseen in class -> mode (Broad)
    assert c[COL["platform_id"]] == 2.0            # OBI:0002049 unseen -> mode OBI:0002001
    n = CF.clamp(CF.blind_values(row(assay="H3K4me3"), enc()), st["narrow_histone"])
    assert n[COL["lab_id"]] == 5.0 and n[COL["read_length"]] == 100.0   # seen / in range: kept


def test_clamp_mode_tie_takes_smallest_id():
    st = {"run_type_pe": (0.0, 1.0), "read_length": (30.0, 100.0), "lab_id": {4: 2, 2: 2},
          "platform_id": {9: 1}}
    c = CF.clamp({COL["lab_id"]: 5.0, COL["platform_id"]: 9.0}, st)
    assert c == {COL["lab_id"]: 2.0, COL["platform_id"]: 9.0}


def test_apply_override_changes_only_target_columns():
    c_out = torch.arange(2 * K.A * K.K_META, dtype=torch.float32).reshape(2, K.A, K.K_META)
    batch = {"c_out": c_out, "c_in": c_out.clone()}
    keep = c_out.clone()
    b = CF.apply_override(batch, 3, {2: 100.0, 7: 5.0})
    assert torch.equal(batch["c_out"], keep)                        # input batch untouched
    assert torch.all(b["c_out"][:, 3, 2] == 100.0) and torch.all(b["c_out"][:, 3, 7] == 5.0)
    diff = (b["c_out"] != keep).nonzero().tolist()
    assert {(t, i) for _, t, i in diff} == {(3, 2), (3, 7)}
    assert b["c_in"] is batch["c_in"]
    assert CF.apply_override(batch, 3, None) is batch


class _DS:
    def __init__(self, L, n):
        self.L, self.n_bins, self.train_base = L, {"chr21": n}, {}
        self.rows = {"T": {"cell": "C1", "assay": "H3K27me3", "assay_class": "broad_histone",
                           "control_measurement_id": "ctl"}}

    def check_row(self, m):
        return self.rows.get(m, {})

    def read(self, *a, **k):
        raise AssertionError("not used")

    def window(self, chrom, w, inputs, targets):
        c = torch.zeros(K.A, K.K_META)
        c[K.TRACK_INDEX["H3K27me3"], 2] = 36.0
        return {"c_out": c, "w": torch.tensor(w)}


class _Model:
    """mu = read length column of the target's c_out, so the override is visible in the output."""
    def __init__(self):
        self.seen = []

    def __call__(self, b):
        t = K.TRACK_INDEX["H3K27me3"]
        self.seen.append(b["c_out"][:, t, 2].clone())
        B, L = b["c_out"].shape[0], 8
        mu = b["c_out"][:, t, 2][:, None, None].expand(B, L, K.A).clone()
        return {"mu": mu, "n": torch.ones(B, L, K.A)}


def test_predict_arms_feeds_each_arm_its_override(monkeypatch):
    cls = CF.cf_class()
    p = object.__new__(cls)
    p.ds, p.L, p.stride, p.bs, p.device = _DS(8, 20), 8, 4, 2, "cpu"
    p.model = _Model()
    monkeypatch.setattr(K, "collate", lambda ws: {k: torch.stack([w[k] for w in ws]) for k in ws[0]})
    monkeypatch.setattr(cls, "_hidden_target", lambda self, job: contextlib.nullcontext())
    monkeypatch.setattr(cls, "_needs_predicted_control", lambda self, row: False)
    res, echo = p.predict_arms({"target": "T", "inputs": []}, "chr21",
                               {"A": None, "B": {COL["read_length"]: 100.0},
                                "C": {COL["read_length"]: 83.0}})
    assert np.all(res["A"][1] == 36.0) and np.all(res["B"][1] == 100.0)
    assert np.all(res["C"][1] == 83.0) and res["B"][1].shape == (20,)
    assert [echo[a][2] for a in "ABC"] == [36.0, 100.0, 83.0]


def _s(br, bg, cg):
    return {("r_mu_obs", "B-A"): br, ("gwcorr_sub", "B-A"): bg, ("gwcorr_sub", "C-A"): cg}


def test_verdict_rule():
    assert CF.verdict(_s((-0.12, -0.2, -0.05), (-0.09, -0.15, -0.02), (0.0, -0.01, 0.01))) == "supports"
    assert CF.verdict(_s((-0.12, -0.2, -0.05), (-0.09, -0.15, -0.02), (-0.05, -0.08, -0.01))) == "partial"
    assert CF.verdict(_s((-0.05, -0.2, -0.01), (-0.09, -0.15, -0.02), (0.0, -0.01, 0.01))) == "partial"
    assert CF.verdict(_s((-0.12, -0.2, -0.05), (-0.01, -0.03, 0.01), (0.0, -0.01, 0.01))) == "refutes"
    assert CF.verdict(_s((-0.12, -0.2, -0.05), (-0.09, -0.15, 0.0), (0.0, -0.01, 0.01))) == "refutes"


def test_summarize_pairs_by_track():
    rows = []
    for i in range(10):
        for arm, d in (("A", 0.0), ("B", -0.2), ("C", 0.0)):
            rows.append({"track": f"T{i}", "arm": arm, "r_mu_obs": 0.7 + d + 0.01 * i,
                         "gwcorr_sub": 0.6 + d})
    rows.append({"track": "X", "arm": "A", "r_mu_obs": 0.0, "gwcorr_sub": 0.0})   # unpaired
    out, s = CF.summarize(rows)
    assert s[("r_mu_obs", "B-A")] == pytest.approx((-0.2, -0.2, -0.2))
    assert s[("gwcorr_sub", "C-A")] == pytest.approx((0.0, 0.0, 0.0))
    assert all(r["n"] == 10 for r in out)
    assert CF.verdict(s) == "supports"


def test_arm_metrics_on_shared_bins():
    rng = np.random.default_rng(0)
    ch = ["chr21"]
    truth = {"chr21": rng.random(98)}                         # blacklist-deleted truth
    mu = {"chr21": rng.random(99)}                            # floor grid
    obs = {"chr21": mu["chr21"] * 2 + 1}
    sig = {"chr21": np.r_[truth["chr21"][:50], 0.0, truth["chr21"][50:], 0.0]}   # ceil grid
    bl = {"chr21": np.array([50])}
    m = CF.arm_metrics(mu, obs, sig, truth, bl, ch)
    assert m["r_mu_obs"] == pytest.approx(1.0) and m["gwcorr_sub"] == pytest.approx(1.0)
    assert m["n_bins"] == 98
