"""t434 C19: enrichment strength (log nsc) as an output-side request input (tools/minicandi/strength_input.py)."""
from __future__ import annotations

import csv
import json
import math
import statistics
import sys
from pathlib import Path

import numpy as np
import pytest
import torch

_ROOT = Path(__file__).resolve().parents[1]
if str(_ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(_ROOT / "tools"))

from minicandi import contract as C  # noqa: E402
from minicandi import registry as R  # noqa: E402
from minicandi import strength_input as S  # noqa: E402
from minicandi import synth  # noqa: E402
from minicandi import train as T  # noqa: E402
from minicandi.dataset import OnionDataset  # noqa: E402

L = 64
CFG = _ROOT / "tools/minicandi/configs/t434"


def _rows(td):
    with open(Path(td) / "measurements.tsv", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


@pytest.fixture(scope="module")
def setup(tmp_path_factory):
    root = tmp_path_factory.mktemp("onion_strength")
    td = synth.make_synthetic_tables(root)
    synth.make_evalset(td, n_regions=2, region_bins=4 * L)
    # blank the nsc of some base rows, of one assay entirely, and give a derived view its own nsc
    rows = _rows(td)
    base = [r for r in rows if not r["parent_measurement_id"]]
    gone = base[0]["assay"]
    for i, r in enumerate(base):
        if r["assay"] == gone or i % 3 == 0:
            r["nsc"] = ""
    for r in rows:
        if r["parent_measurement_id"]:
            r["nsc"] = "9.9"
    with open(Path(td) / "measurements.tsv", "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    cfg = json.loads((_ROOT / "tools/minicandi/configs/rung4/base.json").read_text())
    cfg.update(context_bins=L, param_budget=1.5e5, batch_size=4)
    batch = OnionDataset(td, "train", cfg, 0).batch(4, np.random.default_rng(0))
    mids = sorted({m for mt in batch["meta"] for m in mt["measurements_out"] if m})
    mm = td / "mm_tracks.tsv"
    mm.write_text("measurement_id\textsize\tremoval_reads\n"
                  + "".join(f"{m}\t{150 + 10 * (i % 4)}\t{1e7 * (1 + i % 3)}\n"
                            for i, m in enumerate(mids)))
    st = td / "strength.tsv"
    srows, stats = S.build_table(td)
    S.write_table(srows, stats, st)
    cfg.update(model_file="tools/minicandi/mm_head.py", mm_track_table=str(mm))
    return td, cfg, batch, st, gone


def _build(cfg, **over):
    c = dict(cfg, **over)
    torch.manual_seed(0)
    return R.build_model(c), c


def test_table_standardizes_on_train_base_rows_and_imputes_the_assay_median(setup):
    td, _, _, st, gone = setup
    rows = _rows(td)
    rows_by = {r["measurement_id"]: r for r in rows}
    srows, stats = S.build_table(td)
    base = [r for r in rows if not r["parent_measurement_id"]]
    train = [r for r in base if r["in_eic"] == "train" and r["nsc"]]
    logs = [math.log(float(r["nsc"])) for r in train]
    mu, sd = statistics.fmean(logs), statistics.stdev(logs)
    assert stats["log_nsc_mean"] == pytest.approx(mu) and stats["log_nsc_sd"] == pytest.approx(sd)
    assert gone in stats["assays_without_train_nsc"]
    for o in srows:
        r = rows_by[o["measurement_id"]]
        root = rows_by[o["root_id"]]
        assert not root["parent_measurement_id"]
        if r["parent_measurement_id"]:          # a derived view never uses its own nsc
            assert o["own_z"] == next(x["own_z"] for x in srows
                                      if x["measurement_id"] == o["root_id"])
        a_logs = [math.log(float(x["nsc"])) for x in train if x["assay"] == r["assay"]]
        want_med = (statistics.median(a_logs) - mu) / sd if a_logs else 0.0
        assert float(o["median_z"]) == pytest.approx(want_med)
        if root["nsc"]:
            assert float(o["own_z"]) == pytest.approx((math.log(float(root["nsc"])) - mu) / sd)
            assert o["imputed"] == 0
        else:
            assert float(o["own_z"]) == pytest.approx(want_med) and o["imputed"] == 1
    for s, c in stats["counts"].items():
        b = [r for r in base if r["in_eic"] == s]
        assert c == {"base_rows": len(b), "imputed": sum(not r["nsc"] for r in b)}
    assert "imputed: " in S.counts_line(stats)
    # the written table round-trips under both modes
    own, med = S.load_strength(st, "own"), S.load_strength(st, "assay_median")
    assert set(own) == set(rows_by) == set(med)
    with pytest.raises(ValueError):
        S.load_strength(st, "frip")


def test_val_rows_never_move_the_training_statistics(setup, tmp_path):
    td, *_ = setup
    _, s0 = S.build_table(td)
    rows = _rows(td)
    for r in rows:
        if r["in_eic"] != "train" and not r["parent_measurement_id"]:
            r["nsc"] = "50.0"
    (tmp_path / "t").mkdir()
    with open(tmp_path / "t/measurements.tsv", "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    _, s1 = S.build_table(tmp_path / "t")
    assert (s0["log_nsc_mean"], s0["log_nsc_sd"], s0["assay_median_log_nsc"]) == \
        (s1["log_nsc_mean"], s1["log_nsc_sd"], s1["assay_median_log_nsc"])


def test_without_the_key_the_model_is_mm_head_bit_for_bit(setup):
    _, cfg, batch, _, _ = setup
    base, _ = _build(cfg)
    m, c = _build(cfg, model_file="tools/minicandi/strength_input.py")
    T.check_config_keys(c)
    sb, sm = base.state_dict(), m.state_dict()
    assert sb.keys() == sm.keys() and all(torch.equal(sb[k], sm[k]) for k in sb)
    assert not m.out_inj.embed._forward_hooks
    base.eval(); m.eval()
    with torch.no_grad():
        ob, om = base(batch), m(batch)
    assert all(torch.equal(ob[k], om[k]) for k in ("mu", "n", "core", "n_core"))


def test_strength_model_adds_one_zero_vector_and_then_learns(setup):
    _, cfg, batch, st, _ = setup
    base, _ = _build(cfg)
    m, c = _build(cfg, model_file="tools/minicandi/strength_input.py", strength_table=str(st),
                  strength_mode="own")
    T.check_config_keys(c)
    sb, sm = base.state_dict(), m.state_dict()
    assert set(sm) - set(sb) == {"strength_w"} and all(torch.equal(sb[k], sm[k]) for k in sb)
    assert torch.count_nonzero(m.strength_w) == 0
    base.eval(); m.eval()
    with torch.no_grad():
        ob, o0 = base(batch), m(batch)
    assert all(torch.equal(ob[k], o0[k]) for k in ("mu", "n", "core"))
    s = m.strength_values(batch, torch.device("cpu"))
    own = S.load_strength(st, "own")
    for b, mt in enumerate(batch["meta"]):
        for a, mid in enumerate(mt["measurements_out"]):
            assert float(s[b, a]) == pytest.approx(own[mid] if mid else 0.0)
    assert s.abs().sum() > 0
    # the NB head and the FiLM generators start at zero, so no gradient reaches the trunk at
    # initialisation (as in the base); after a perturbation of the other weights it reaches w
    with torch.no_grad():
        g = torch.Generator().manual_seed(1)
        for k, p in m.named_parameters():
            if k != "strength_w":
                p.add_(0.05 * torch.randn(p.shape, generator=g))
    m.eval()
    with torch.no_grad():
        o0 = m(batch)
    m.train()
    out = m(batch)
    loss = C.nb_nll(out["n"], out["mu"], batch["y_counts"], C.loss_mask(batch))
    loss.backward()
    assert m.strength_w.grad is not None and float(m.strength_w.grad.norm()) > 0
    with torch.no_grad():
        m.strength_w.fill_(0.5)
    m.eval()
    with torch.no_grad():
        o1 = m(batch)
    assert not torch.equal(o1["mu"], o0["mu"])
    assert m._s is None                                     # cleared after every forward


def test_input_side_is_untouched(setup):
    """Output side only: the input injector never sees the strength."""
    _, cfg, batch, st, _ = setup
    m, _ = _build(cfg, model_file="tools/minicandi/strength_input.py", strength_table=str(st))
    assert not m.in_inj.embed._forward_hooks and len(m.out_inj.embed._forward_hooks) == 1


def test_prediction_mode_assay_median_and_env_override(setup, monkeypatch):
    _, cfg, batch, st, _ = setup
    kw = dict(model_file="tools/minicandi/strength_input.py", strength_table=str(st))
    m_own, _ = _build(cfg, **kw)
    m_med, _ = _build(cfg, **kw, strength_mode="assay_median")
    monkeypatch.setenv(S.ENV, "assay_median")
    m_env, _ = _build(cfg, **kw, strength_mode="own")
    monkeypatch.delenv(S.ENV)
    assert m_env.strength_mode == "assay_median" and m_own.strength_mode == "own"
    dev = torch.device("cpu")
    s_own, s_med = m_own.strength_values(batch, dev), m_med.strength_values(batch, dev)
    assert torch.equal(s_med, m_env.strength_values(batch, dev))
    med = S.load_strength(st, "assay_median")
    for b, mt in enumerate(batch["meta"]):
        for a, mid in enumerate(mt["measurements_out"]):
            if mid:
                assert float(s_med[b, a]) == pytest.approx(med[mid])
    assert not torch.equal(s_own, s_med)
    with pytest.raises(ValueError):
        _build(cfg, **kw, strength_mode="frip")


def test_predict_wrapper_refuses_a_store_of_the_other_mode(tmp_path):
    (tmp_path / "strength_mode.json").write_text(json.dumps({"strength": "own"}))
    with pytest.raises(SystemExit):
        S.main(["predict", "--strength", "assay_median", "--out", str(tmp_path)])
    with pytest.raises(SystemExit):
        S.main(["predict", "--strength", "median", "--out", str(tmp_path)])
    with pytest.raises(SystemExit):
        S.main(["predict", "--out", str(tmp_path)])


def test_config_differs_from_the_base_only_in_the_strength_keys():
    base = json.loads((CFG / "base_mm_nd_trainonly.json").read_text())
    cfg = json.loads((CFG / "strength_trainonly.json").read_text())
    diff = sorted(k for k in set(base) | set(cfg) if base.get(k) != cfg.get(k))
    assert diff == ["model_file", "strength_mode", "strength_table"]
    assert cfg["model_file"] == "tools/minicandi/strength_input.py"
    assert cfg["strength_mode"] == "own" and not cfg.get("train_on_validation")
    T.check_config_keys(cfg)


def test_a_derived_view_whose_parent_row_is_absent_takes_the_assay_median(setup, tmp_path):
    td, *_ = setup
    rows = _rows(td)
    parent = next(r["parent_measurement_id"] for r in rows if r["parent_measurement_id"])
    kept = [r for r in rows if r["measurement_id"] != parent]
    (tmp_path / "t").mkdir()
    with open(tmp_path / "t/measurements.tsv", "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(kept)
    srows, stats = S.build_table(tmp_path / "t")
    orph = [o for o in srows if not o["root_id"]]
    assert orph and stats["derived_without_parent_row"] == sorted(o["measurement_id"] for o in orph)
    assert all(o["imputed"] == 1 and o["own_z"] == o["median_z"] for o in orph)
