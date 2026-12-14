"""t434 C7: the base-model configs and the DNase-seq view rule counts (tools/t434/nd_views.py).

The fixture copies the header of Fir tables/eic_v1_3/measurements.tsv (read 2026-12-13) and the
shape of its DNase-seq rows: 16 train pooled units with a `nodedup` view (8 of them with br1 and
br2 units; ENCSR000FJH br1 is paired-end), 1 val pooled unit with one (ENCSR080PZL, C03), 18
train experiments whose only views are `se` and depth views, and 1 blind unit.
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_ROOT))
sys.path.insert(0, str(_ROOT / "tools"))

from tools.t434 import nd_views as N  # noqa: E402

CFG = _ROOT / "tools/minicandi/configs"
REAL_HEADER = (
    "measurement_id\texperiment\tassay\tassay_class\tcell\teic_track\tin_eic\tunit\tbio_rep\t"
    "tech_rep\tlibrary\tlayer\tarm_knob\tarm_value\tparent_measurement_id\treads_subset_of\t"
    "depth_reads\tdepth_fragments\trun_type\tread_length\tplatform\tlab\tpipeline\t"
    "pipeline_version\timage_digest\tdedup\tmapq_threshold\tantibody\tdonor\t"
    "control_measurement_id\thas_pseudoreps\thas_signal\tnsc\trsc\tnrf\tpbc1\tpbc2\tfrip\t"
    "frag_len\tcounts_path\tsha256").split("\t")
REP = ("ENCSR000EMD", "ENCSR000EMI", "ENCSR000EMQ", "ENCSR000ENE", "ENCSR000ENU", "ENCSR000EOA",
       "ENCSR000EQL", "ENCSR000FJH")
POOLED_ONLY = ("ENCSR092OFK", "ENCSR179CDH", "ENCSR278FVO", "ENCSR328UMC", "ENCSR477RTP",
               "ENCSR700ILE", "ENCSR794OFW", "ENCSR813CKU")
NO_ND = ("ENCSR000ENI", "ENCSR000EQB", "ENCSR000FEK", "ENCSR070CMW", "ENCSR083STA",
         "ENCSR184LMY", "ENCSR191FOV", "ENCSR237WJY", "ENCSR244ZEJ", "ENCSR269SIA",
         "ENCSR275ICP", "ENCSR490JVQ", "ENCSR620QNS", "ENCSR620WAR", "ENCSR731QLJ",
         "ENCSR859CZM", "ENCSR921NMD", "ENCSR978QUT")


def _row(exp, cell, role, unit, knob, value="", run="single-ended", layer="uniform"):
    r = {k: "" for k in REAL_HEADER}
    arm = {"": "base"}.get(knob, f"{knob}{value}")
    r.update({"measurement_id": f"{exp}.{unit}.{layer}.{arm}", "experiment": exp,
              "assay": "DNase-seq", "assay_class": "accessibility_dnase", "cell": cell,
              "in_eic": role, "unit": unit, "layer": layer, "arm_knob": knob, "arm_value": value,
              "run_type": run, "dedup": "0" if knob == "nodedup" else "1",
              "depth_reads": "1000"})
    return r


def fixture_rows() -> list[dict]:
    rows, ci = [], 0
    for exp in REP + POOLED_ONLY:
        ci += 1
        cell = f"C{ci:02d}"
        rows += [_row(exp, cell, "train", "pooled", ""),
                 _row(exp, cell, "train", "pooled", "nodedup"),
                 _row(exp, cell, "train", "pooled", "depth", "0.5"),
                 _row(exp, cell, "train", "pooled", "mapq", "0")]
        if exp in REP:
            rows += [_row(exp, cell, "train", "br1", "",
                          run="paired-ended" if exp == "ENCSR000FJH" else "single-ended"),
                     _row(exp, cell, "train", "br2", "")]
    rows += [_row("ENCSR080PZL", "C03", "val", "pooled", ""),
             _row("ENCSR080PZL", "C03", "val", "pooled", "nodedup")]
    for exp in NO_ND:
        ci += 1
        rows += [_row(exp, f"C{ci:02d}", "train", "pooled", "se", "1"),
                 _row(exp, f"C{ci:02d}", "train", "pooled", "depth", "0.5")]
    rows += [_row("ENCSR903SKE", "C12", "blind", "pooled", "", layer="testbed"),
             _row("ENCSR903SKE", "C12", "blind", "pooled", "nodedup", layer="testbed")]
    return rows


def write_tables(tmp_path) -> Path:
    with open(tmp_path / "measurements.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=REAL_HEADER, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(fixture_rows())
    return tmp_path


def test_header_is_the_dataset_contract():
    from minicandi.dataset import MEASUREMENT_COLUMNS
    assert tuple(REAL_HEADER) == tuple(MEASUREMENT_COLUMNS)


def test_view_rule_gives_16_nodedup_targets(tmp_path):
    rows = N.read_rows(write_tables(tmp_path))
    c = N.count(rows, ("train",))
    assert c["n_converted"] == 16
    assert all(u["nodedup"].endswith(".pooled.uniform.nodedup") for u in c["converted_units"])
    assert c["n_replicate_base_rows"] == 16 and c["n_replicate_se_dedup"] == 15
    assert c["n_experiments_without_nodedup"] == 18 and c["experiments"] == 34
    tv = N.count(rows, ("train", "val"))
    assert tv["n_converted"] == 17
    assert "ENCSR080PZL.pooled.uniform.nodedup" in {u["nodedup"] for u in tv["converted_units"]}


def test_count_cli(tmp_path):
    t = write_tables(tmp_path)
    assert N.main(["count", "--tables", str(t), "--out", str(tmp_path / "c.json")]) == 0
    assert json.loads((tmp_path / "c.json").read_text())["n_converted"] == 16


def test_configs_differ_from_the_max_head_config_only_in_listed_keys():
    base = json.loads((CFG / "t408/combo_w2x_ext_mm.json").read_text())
    listed = {"nodedup_base_view", "average_h5", "mm_track_table"}
    for name, extra in (("trainonly", set()),
                        ("trainval", {"train_on_validation", "final_model"})):
        cfg = json.loads((CFG / f"t434/base_mm_nd_{name}.json").read_text())
        diff = {k for k in set(base) | set(cfg) if base.get(k) != cfg.get(k)}
        assert diff == listed | extra, name
        assert cfg["nodedup_base_view"] == ["DNase-seq"]
        assert cfg["mm_track_table"].endswith("/runs_t434/mm_tracks_eic_v1_3_nd.tsv")
        if extra:
            assert cfg["train_on_validation"] is True and cfg["final_model"] is True
    to = json.loads((CFG / "t434/base_mm_nd_trainonly.json").read_text())
    tv = json.loads((CFG / "t434/base_mm_nd_trainval.json").read_text())
    assert to["average_h5"] == "/scratch/mforooz/t434/aux/eic_v1_3_nd_average.h5"
    assert tv["average_h5"] == "/scratch/mforooz/t434/aux/eic_v1_3_nd_trainval_average.h5"
    # final_smoke.py's own key check: the two configs differ only in these three keys
    assert {k for k in set(to) | set(tv) if to.get(k) != tv.get(k)} == {
        "average_h5", "train_on_validation", "final_model"}


def test_config_keys_are_read_by_code():
    from minicandi import train
    for name in ("trainonly", "trainval"):
        cfg = json.loads((CFG / f"t434/base_mm_nd_{name}.json").read_text())
        cfg["model_file"] = str(_ROOT / cfg["model_file"])
        train.check_config_keys(cfg)
