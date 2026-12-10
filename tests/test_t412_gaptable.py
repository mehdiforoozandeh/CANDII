"""Laptop tests of tools/t412/gaptable.py on a toy table and a toy blind design (no real data)."""
import json
import math

import numpy as np
import pytest

from t412 import gaptable as G

FOLD = "ENCSR999FLD"
SNY, REN = "Michael Snyder, Stanford", "Bing Ren, UCSD"


def _row(mid, assay, cls, cell, rt="single-ended", rl=36, lab=REN, plat="P1", depth=2**24 + 1,
         in_eic="train", layer="uniform", unit="pooled", knob="", parent=""):
    return {"measurement_id": mid, "experiment": mid.split(".")[0], "assay": assay,
            "assay_class": cls, "cell": cell, "in_eic": in_eic, "layer": layer, "unit": unit,
            "arm_knob": knob, "arm_value": "", "parent_measurement_id": parent,
            "reads_subset_of": "", "run_type": rt, "read_length": str(rl), "lab": lab,
            "platform": plat, "depth_reads": str(depth), "dedup": "1", "mapq_threshold": "30",
            "antibody": "AB1", "donor": "D1", "pipeline": "chip-seq-pipeline2",
            "pipeline_version": "v2.2.2"}


def _blind(mid, assay, cls, rt="paired-ended", rl=100, lab=SNY, plat="P9", depth=50_000_000):
    return {"set": "blind", "role": "target", "measurement_id": mid, "assay": assay,
            "assay_class": cls, "log2_depth.raw": str(depth), "run_type_pe.raw": rt,
            "read_length.raw": str(rl), "dedup_on.raw": "1", "mapq_threshold.raw": "30",
            "pipeline_id.raw": "chip-seq-pipeline2", "pipeline_version_id.raw": "v2.2.2",
            "lab_id.raw": lab, "platform_id.raw": plat, "antibody_id.raw": "",
            "donor_id.raw": "D9"}


@pytest.fixture
def toy():
    t = []
    for i in range(6):                                  # narrow histone, 2 assays
        t.append(_row(f"ENCSR00{i}A.pooled", "H3K4me3", "narrow_histone", f"C0{i}"))
        t.append(_row(f"ENCSR00{i}B.pooled", "H3K27ac", "narrow_histone", f"C0{i}",
                      rt="paired-ended", rl=100, lab=SNY, plat="P2"))
    t.append(_row("ENCSR00{0}A.depth".format(0), "H3K4me3", "narrow_histone", "C00",
                  knob="depth", depth=2**23 + 5))
    t.append(_row("ENCSR100C.pooled", "H3K27me3", "broad_histone", "C01"))
    t.append(_row("ENCSR101C.pooled", "H3K27me3", "broad_histone", "C02", rl=50))
    t.append(_row("ENCSR102D.pooled", "chipseq-control", "control", "C01"))
    # dropped rows: fold experiment, a knob view of it, native layer, validation
    t.append(_row(f"{FOLD}.pooled", "H3K27ac", "narrow_histone", "C07", rt="paired-ended",
                  rl=100, lab=SNY, plat="P9"))
    t.append(_row("ENCSR555X.depth", "H3K27ac", "narrow_histone", "C07", knob="depth",
                  parent=f"{FOLD}.pooled", rt="paired-ended", rl=100, lab=SNY, plat="P9"))
    t.append(_row("ENCSR556X.pooled", "H3K27ac", "narrow_histone", "C08", layer="native",
                  rt="paired-ended", rl=100, lab=SNY, plat="P9"))
    t.append(_row("ENCSR557X.pooled", "H3K27ac", "narrow_histone", "C09", in_eic="val",
                  rt="paired-ended", rl=100, lab=SNY, plat="P9"))
    d = [_blind("B1", "H3K27ac", "narrow_histone"), _blind("B2", "H3K27ac", "narrow_histone"),
         _blind("B3", "H3K27ac", "narrow_histone", plat="P2"),
         _blind("B4", "H3K27me3", "broad_histone"),
         {**_blind("I1", "H3K4me3", "narrow_histone"), "role": "input"},
         {**_blind("V1", "H3K4me3", "narrow_histone"), "set": "val"}]
    cells = [{"board": "blind", "measurement_id": m, "cell": c}
             for m, c in (("B1", "C10"), ("B2", "C11"), ("B3", "C10"), ("B4", "C10"))]
    return t, d, cells


def _res(toy):
    t, d, cells = toy
    return G.build(t, d, {FOLD}, cells, {"git_sha": "x", "slurm_job_ids": ["1"]})


def test_fold_and_non_uniform_rows_are_dropped(toy):
    r = _res(toy)
    ids = {x["measurement_id"] for x in r["train"]}
    assert not any(i.startswith(("ENCSR999", "ENCSR555", "ENCSR556", "ENCSR557")) for i in ids)
    assert len(r["train"]) == 6 * 2 + 1 + 3
    assert r["alloc"]["n_excluded_experiments"] == 1
    # the fold row had exactly the P9 blind setup: it must not count
    c = [c for c in r["target_cells"] if c["platform"] == "P9" and c["assay"] == "H3K27ac"][0]
    assert c["n_train_rows"] == 0


def test_blind_cells_and_zero_training_rows_counted(toy):
    r = _res(toy)
    tc = r["target_cells"]
    assert len(tc) == 3                                  # inputs and val rows are not targets
    by = {(c["assay"], c["platform"]): c for c in tc}
    assert by[("H3K27ac", "P9")]["n_blind_targets"] == 2
    assert by[("H3K27ac", "P9")]["n_blind_cells"] == 2
    assert by[("H3K27ac", "P2")]["n_train_base"] == 0    # depth band differs: 2^24 vs 50 M
    assert by[("H3K27ac", "P2")]["n_train_assay_rt_rl"] == 6
    md = G.markdown(r)
    assert "Blind cells with zero training rows: 3 of 3" in md.splitlines()


def test_matching_cell_counts_training_rows(toy):
    t, d, cells = toy
    d = d + [_blind("B5", "H3K27ac", "narrow_histone", plat="P2", depth=2**24 + 1)]
    r = G.build(t, d, {FOLD}, cells)
    c = [c for c in r["target_cells"] if c["platform"] == "P2"
         and c["depth_log2"] == [24.0, 25.0]][0]
    assert c["n_train_base"] == 6 and c["n_train_rows"] == 6
    assert "Blind cells with zero training rows: 3 of 4" in G.markdown(r)


def test_in_real_support_three_conditions():
    rng = {"run_type": {"single-ended": 10, "paired-ended": 2}, "read_length": [36, 100],
           "depth_log2": [22.0, 26.5]}
    assert G.in_support(rng, "single-ended", 50, [24.0, 25.0])["in_real_support"]
    assert not G.in_support(rng, "paired-ended", 50, [24.0, 25.0])["in_real_support"]  # (1)
    assert not G.in_support(rng, "single-ended", 101, [24.0, 25.0])["in_real_support"]  # (2)
    assert not G.in_support(rng, "single-ended", 50, [26.0, 27.0])["in_real_support"]  # (3)
    assert G.in_support(rng, "single-ended", 50, 26.2)["in_real_support"]
    assert not G.in_support(None, "single-ended", 50, 24.0)["in_real_support"]


def test_support_flag_uses_class_ranges(toy):
    r = _res(toy)
    by = {(c["assay"], c["platform"]): c for c in r["target_cells"]}
    # narrow class: 6 PE rows, read length 36..100, depth up to 2^24 + 1 -> band [25, 26) out
    assert by[("H3K27ac", "P9")]["support"] == {"run_type": True, "read_length": True,
                                                "depth": False}
    # broad class: no PE row, max read length 50
    assert by[("H3K27me3", "P9")]["support"]["run_type"] is False
    assert by[("H3K27me3", "P9")]["support"]["read_length"] is False


def test_weights_sum_to_one_per_assay_and_fallback_cells(toy):
    A = _res(toy)["alloc"]
    tot = {}
    for c in A["cells"]:
        tot[c["assay"]] = tot.get(c["assay"], 0) + c["weight"]
    assert set(tot) == set(A["assay_mix"])
    for v in tot.values():
        assert math.isclose(v, 1.0)
    src = {c["assay"]: c["source"] for c in A["cells"]}
    assert src["H3K27ac"] == "target" and src["H3K4me3"] == "class"
    assert src["chipseq-control"] == "chip"
    assert math.isclose(sum(A["assay_mix"].values()), 1.0)
    assert math.isclose(A["assay_mix"]["H3K4me3"], 6 / 15)     # pooled base rows only
    json.dumps(A)                                              # serializable


def test_plan_totals_and_follows_assay_mix(toy):
    A = _res(toy)["alloc"]
    for n in (1, 7, 60, 150):
        counts = G.plan(A, n, seed=3)
        assert len(counts) == len(A["cells"]) and sum(counts) == n
        per = {}
        for c, m in zip(A["cells"], counts):
            per[c["assay"]] = per.get(c["assay"], 0) + m
        for a, f in A["assay_mix"].items():
            assert abs(per.get(a, 0) - n * f) < 1.0
    assert G.plan(A, 60, 0) == G.plan(A, 60, 0)


def test_draw_setup_returns_allocation_values(toy):
    A = _res(toy)["alloc"]
    rng = np.random.default_rng(0)
    for assay in A["assay_mix"]:
        cells = [c for c in A["cells"] if c["assay"] == assay]
        for _ in range(20):
            s = G.draw_setup(A, assay, rng)
            assert s["kind"] == "alloc"
            assert any(s["lab"] == c["lab"] and s["platform"] == c["platform"]
                       and s["read_length"] == c["read_length"]
                       and s["run_type"] == c["run_type"]
                       and c["depth_log2"][0] <= s["depth_log2"] <= c["depth_log2"][1]
                       for c in cells)
    with pytest.raises(KeyError):
        G.draw_setup(A, "NOPE", rng)


def test_cli_writes_outputs(toy, tmp_path):
    import csv
    t, d, cells = toy

    def w(p, rows):
        with open(p, "w", newline="") as fh:
            dw = csv.DictWriter(fh, list(rows[0]), delimiter="\t", extrasaction="ignore")
            dw.writeheader()
            dw.writerows(rows)
    w(tmp_path / "m.tsv", t)
    w(tmp_path / "d.tsv", [r for r in d if r["role"] == "target"])
    w(tmp_path / "c.tsv", cells)
    (tmp_path / "x.txt").write_text(FOLD + "\n")
    assert G.main(["build", "--real", str(tmp_path / "m.tsv"), "--blind",
                   str(tmp_path / "d.tsv"), "--blind-cells", str(tmp_path / "c.tsv"),
                   "--exclude", str(tmp_path / "x.txt"), "--out", str(tmp_path / "o"),
                   "--job-id", "42"]) == 0
    A = json.load(open(tmp_path / "o" / "allocation.json"))
    assert A["schema"] == "t412.allocation.v1" and A["slurm_job_ids"] == ["42"]
    for k in ("git_sha", "table", "layer", "n_excluded_experiments", "chroms", "cells",
              "assay_mix", "randomized"):
        assert k in A
    for k in ("assay", "assay_class", "run_type", "read_length", "lab", "platform",
              "depth_log2", "n_blind_targets", "n_train_rows", "weight", "in_real_support"):
        assert k in A["cells"][0]
    assert A["randomized"]["dedup"] == ["1"]
    for f in ("GAP.md", "gap_cells.tsv", "measurements_by_setup.tsv"):
        assert (tmp_path / "o" / f).stat().st_size > 0
