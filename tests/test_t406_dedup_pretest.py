"""t406 C1: dedup-off pre-test -- unit matching, the off override, metrics and the verdict rule
(synthetic data)."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
for p in (ROOT, ROOT / "tools"):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

from tools.t406 import dedup_pretest as DP  # noqa: E402


def idx_row(track, mid, cell="C01", assay="H3K4me3", cls="narrow_histone", scored="1",
            board="validation"):
    return {"board": board, "track": track, "cell": cell, "assay_name": assay,
            "assay_class": cls, "measurement_id": mid, "scored": scored,
            "obs_counts": f"/store/{mid}/counts.h5"}


def tab_row(mid, knob="", in_eic="val", rep="pooled"):
    exp, _, layer = mid.split(".")[:3]
    return {"measurement_id": mid, "experiment": exp, "layer": layer, "arm_knob": knob,
            "in_eic": in_eic, "bio_rep": rep, "counts_path": f"h5:/store/{mid}/counts.h5"}


def test_match_units_by_experiment_and_layer():
    index = [idx_row("C02M01", "E2.pooled.uniform.base"),
             idx_row("C01M01", "E1.pooled.native.base"),
             idx_row("C03M01", "E3.pooled.uniform.se"),          # no nodedup view: skipped
             idx_row("C04M01", "E4.pooled.uniform.base", scored="0"),
             idx_row("C05M01", "E5.pooled.uniform.base", board="blind")]
    table = [tab_row("E1.pooled.native.base"), tab_row("E1.pooled.native.nodedup", "nodedup"),
             tab_row("E1.pooled.uniform.nodedup", "nodedup"),
             tab_row("E2.pooled.uniform.base"), tab_row("E2.pooled.uniform.nodedup", "nodedup"),
             tab_row("E2.br1.uniform.nodedup", "nodedup", rep="br1"),
             tab_row("E3.pooled.uniform.se"), tab_row("E3.pooled.uniform.nodedup", "nodedup",
                                                      in_eic="train"),
             tab_row("E4.pooled.uniform.nodedup", "nodedup"),
             tab_row("E5.pooled.uniform.nodedup", "nodedup")]
    units, skipped = DP.match_units(index, table)
    assert [u["track"] for u in units] == ["C01M01", "C02M01"]
    assert [u["task"] for u in units] == [0, 1]
    assert units[0]["nodedup_measurement_id"] == "E1.pooled.native.nodedup"
    assert units[1]["nodedup_counts"] == "/store/E2.pooled.uniform.nodedup/counts.h5"
    assert units[1]["base_counts"] == "/store/E2.pooled.uniform.base/counts.h5"
    assert skipped == ["C03M01"]


def test_off_changes_only_dedup_column():
    pytest.importorskip("torch")
    from minicandi import contract as K
    from minicandi.covariates import CovariateEncoder
    from tools.t406 import cf_predict as CF
    import torch
    enc = CovariateEncoder({"vocab": {}})
    typ = [27.0, 0.0, 36.0, 1.0, 30.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0]
    v = DP.arm_values(typ, enc)
    i = K.META_COLUMNS.index("dedup_on")
    assert v["on"][i] == 1.0
    assert v["off"][i] == float(enc.meta({"dedup": "0"})[i]) == 0.0
    assert [k for k in v["on"] if v["on"][k] != v["off"][k]] == [i]
    batch = {"c_out": torch.zeros(2, 3, K.K_META)}
    b = CF.apply_override(batch, 1, v["off"])
    assert b["c_out"][0, 1].tolist() == [v["off"][k] for k in range(K.K_META)]
    assert float(batch["c_out"].abs().sum()) == 0.0          # the input batch is not touched


def test_top_ratio_uses_reference_top_bins():
    ref = np.arange(200, dtype=float)                        # top 1 %: bins 198, 199
    on = np.ones(200)
    off = np.ones(200)
    off[198:] = 3.0
    assert DP.top_ratio(off, on, ref) == pytest.approx(3.0)
    off2 = np.full(200, 2.0)
    assert DP.top_ratio(off2, on, ref) == pytest.approx(2.0)


def test_shared_bins_blacklist_and_cut():
    bl = {"chr1": np.array([0, 5])}
    a = {"chr1": np.arange(10.0)}
    b = {"chr1": np.arange(9.0)}
    v = DP.shared_bins({"a": a, "b": b}, bl, ["chr1"])
    assert v["a"].tolist() == [1, 2, 3, 4, 6, 7, 8]
    assert v["b"].tolist() == [1, 2, 3, 4, 6, 7, 8]
    with pytest.raises(ValueError):
        DP.shared_bins({"a": a, "c": {"chr1": np.arange(5.0)}}, bl, ["chr1"])


def _rows(n, d1, ratio, base_d=0.0):
    rng = np.random.default_rng(1)
    out = []
    for k in range(n):
        on = 0.5 + 0.01 * rng.standard_normal()
        out.append({"track": f"C{k:02d}M01", "cell": f"C{k % 3:02d}",
                    "assay": "H3K4me3" if k % 2 else "H3K27me3",
                    "assay_class": "narrow_histone" if k % 2 else "broad_histone",
                    "nodedup_measurement_id": f"E{k}.pooled.uniform.nodedup",
                    "rlog_on_nodedup": on, "rlog_off_nodedup": on + d1 + 0.001 * k,
                    "rlog_on_base": on, "rlog_off_base": on + base_d,
                    "top1_mu_ratio_off_on": ratio + 0.001 * k, "fed_dedup_on": 1.0,
                    "fed_dedup_off": 0.0})
    return out


def test_verdict_rule_both_ways():
    s = {r["key"]: r for r in DP.summarize(_rows(12, 0.02, 1.2))}
    assert s["verdict_dedup"]["median"] == "responsive"
    assert s["D1"]["lo95"] > 0 and s["D2"]["median"] >= 1.10
    s = {r["key"]: r for r in DP.summarize(_rows(12, 0.02, 1.05))}      # D2 too small
    assert s["verdict_dedup"]["median"] == "not_responsive"
    s = {r["key"]: r for r in DP.summarize(_rows(12, -0.02, 1.5))}      # D1 below 0
    assert s["verdict_dedup"]["median"] == "not_responsive"


def test_groups_small_get_no_interval():
    s = {r["key"]: r for r in DP.summarize(_rows(12, 0.02, 1.2))}
    assert s["D1:cell:C00"]["n"] == 4 and s["D1:cell:C00"]["lo95"] is None
    assert s["D1:assay:H3K4me3"]["n"] == 6 and s["D1:assay:H3K4me3"]["lo95"] is not None
    for kind in DP.GROUP_KINDS:
        assert any(k.startswith(f"D2:{kind}:") for k in s)


def test_collect_writes_tables(tmp_path):
    parts = tmp_path / "parts"
    parts.mkdir()
    for r in _rows(6, 0.03, 1.3):
        (parts / f"{r['track']}.json").write_text(json.dumps(r))
    assert DP.main(["collect", "--parts", str(parts), "--out", str(tmp_path),
                    "--expected", "6"]) == 0
    hdr = (tmp_path / "dedup_per_target.tsv").read_text().splitlines()[0].split("\t")
    assert tuple(hdr) == DP.PER_TARGET_COLS
    keys = [ln.split("\t")[0] for ln in (tmp_path / "dedup_summary.tsv").read_text().splitlines()]
    assert keys[1:6] == ["n_targets", "D1", "D2", "D1_base", "verdict_dedup"]
    assert DP.main(["collect", "--parts", str(parts), "--out", str(tmp_path),
                    "--expected", "7"]) == 1
