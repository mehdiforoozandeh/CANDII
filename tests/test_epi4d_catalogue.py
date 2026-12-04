"""Tests for the Epi4D catalogue loader, the view registry and catalogue-check (t405, chunk C3).

The fixture catalogue (tests/fixtures/epi4d/catalogue) has 6 measurements: ENCODE ChIP-seq
single-end and paired-end, their control, ATAC-seq, DNase-seq, and EpiATLAS paired-end ChIP-seq.
"""
from __future__ import annotations

import shutil
import subprocess
import sys
from pathlib import Path

import pytest

_ROOT = Path(__file__).resolve().parents[1]
for _p in (_ROOT / "tools",):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from epi4d import __main__ as E  # noqa: E402
from epi4d import catalogue, ids, registry  # noqa: E402

FIX = _ROOT / "tests" / "fixtures" / "epi4d" / "catalogue"
CHS = "ENCODE.ENCSR900CHS.pooled"
CHP = "ENCODE.ENCSR900CHP.pooled"
CTL = "ENCODE.ENCSR900CTL.pooled"
ATC = "ENCODE.ENCSR900ATC.pooled"
DNS = "ENCODE.ENCSR900DNS.pooled"
TFS = "ENCODE.ENCSR900TFS.pooled"
BRD = "ENCODE.ENCSR900BRD.pooled"
EPI = "EpiATLAS.IHECRE00009001.1_0a1b2c3d-0000-4000-8000-000000000001.pooled"
EPI_IN = "EpiATLAS.IHECRE00009001.1_0a1b2c3d-0000-4000-8000-0000000000c0.pooled"
ALL11 = ("base depth50 depth25 depth10 ctlmix25 ctlmix50 nodedup mapq0 crop36 crop50 pe2se").split()


@pytest.fixture()
def cat():
    return catalogue.load(FIX)


@pytest.fixture()
def tmpcat(tmp_path):
    d = tmp_path / "cat"
    shutil.copytree(FIX, d)
    return d


# --------------------------------------------------------------------------------- registry

def test_registry_has_11_views_with_halves_on_every_view():
    rows = registry.recipes()
    assert sorted(r["view"] for r in rows) == sorted(ALL11)
    assert all(r["version"] == "1" for r in rows)
    for r in rows:
        assert "halves=pr1,pr2" in r["parameters"], r["view"]
        assert "ids.seed(view_id)" in r["parameters"], r["view"]
        assert "halves_sum" in r["gate"].split(","), r["view"]
        for need in r["needs"].replace("|", ",").split(","):
            assert need in ("base", "unfiltered", "noseq", "control", "umap"), (r["view"], need)
        assert r["established_operation"]
    gates = {r["view"]: r["gate"] for r in rows}
    for v in ("crop36", "crop50", "pe2se"):
        assert "emulation" in gates[v]


def test_tracked_views_tsv_equals_registry():
    want = registry.to_tsv(registry.recipes())
    assert (_ROOT / "configs" / "epi4d_v1" / "views.tsv").read_text() == want
    assert (FIX / "views.tsv").read_text() == want


def test_registry_cli_writes_views_tsv(tmp_path):
    out = tmp_path / "v" / "views.tsv"
    assert E.main(["registry", "--out", str(out)]) == 0
    assert out.read_text() == registry.to_tsv(registry.recipes())


BASE6 = ["base", "depth50", "depth25", "depth10", "crop36", "crop50"]


@pytest.mark.parametrize("m,s10,want", [
    # ChIP-seq SE
    ({"assay": "H3K4me3", "assay_class": "narrow_histone", "run_type": "SE"}, False,
     BASE6[:4] + ["ctlmix25", "ctlmix50"] + BASE6[4:]),
    # ChIP-seq PE in the 10% sample
    ({"assay": "H3K27ac", "assay_class": "narrow_histone", "run_type": "PE"}, True,
     BASE6[:4] + ["ctlmix25", "ctlmix50", "nodedup", "mapq0"] + BASE6[4:] + ["pe2se"]),
    # control: no control mixing
    ({"assay": "control", "assay_class": "control", "run_type": "SE"}, False, BASE6),
    ({"assay": "control", "assay_class": "control", "run_type": "PE"}, True,
     BASE6[:4] + ["nodedup", "mapq0"] + BASE6[4:] + ["pe2se"]),
    # accessibility: nodedup always, no control mixing
    ({"assay": "ATAC-seq", "assay_class": "accessibility", "run_type": "PE"}, False,
     BASE6[:4] + ["nodedup"] + BASE6[4:] + ["pe2se"]),
    ({"assay": "DNase-seq", "assay_class": "accessibility", "run_type": "SE"}, True,
     BASE6[:4] + ["nodedup", "mapq0"] + BASE6[4:]),
    # mixed and unknown run types get no pe2se
    ({"assay": "H3K27me3", "assay_class": "broad_histone", "run_type": "mixed"}, False,
     BASE6[:4] + ["ctlmix25", "ctlmix50"] + BASE6[4:]),
    ({"assay": "CTCF", "assay_class": "TF", "run_type": "unknown"}, False,
     BASE6[:4] + ["ctlmix25", "ctlmix50"] + BASE6[4:]),
])
def test_views_for_rules(m, s10, want):
    assert registry.views_for(m, s10) == want


@pytest.mark.parametrize("cls", ["histone", "", None, "TFs"])
def test_views_for_unknown_class_raises(cls):
    with pytest.raises(ValueError):
        registry.views_for({"assay": "H3K27ac", "assay_class": cls, "run_type": "SE"}, False)


def _params(row):
    return dict(x.split("=", 1) for x in row["parameters"].split("; ") if "=" in x)


def test_depth_ladder_is_nested():
    reg = {r["view"]: r for r in registry.recipes()}
    chain = [("depth50", "base", 0.5, 0.5), ("depth25", "depth50", 0.5, 0.25),
             ("depth10", "depth25", 0.4, 0.1)]
    for view, parent, frac, of_base in chain:
        p = _params(reg[view])
        assert p["parent"] == parent and float(p["fraction_of_parent"]) == frac, view
        assert float(p["fraction_of_base"]) == of_base, view
        assert p["seed"] == "ids.seed(view_id)", view
        assert "nesting" in reg[view]["gate"].split(","), view
    # the product of the fractions along the chain gives each rung's fraction of base
    f = 1.0
    for view, _, frac, of_base in chain:
        f *= frac
        assert abs(f - of_base) < 1e-12, view


# --------------------------------------------------------------------------------- loader

def test_fixture_has_the_8_measurements(cat):
    assert cat.ids() == sorted([CHS, CHP, CTL, ATC, DNS, EPI, TFS, BRD])
    classes = {cat.measurements[m]["assay_class"] for m in cat.ids()}
    assert classes == set(registry.ASSAY_CLASSES)
    for mid in cat.ids():
        assert mid == ids.measurement_id(cat.measurements[mid]["uid"])


def test_measurement_dict_has_pinned_keys(cat):
    m = cat.measurement(CHP)
    for k in catalogue.TABLES["measurements"] + catalogue.TABLES["build_spec"]:
        assert k in m, k
    for k in ("inputs", "control_inputs", "views", "split", "assay_row"):
        assert k in m, k
    assert {r["role"] for r in m["inputs"]} == {"filtered", "unfiltered"}
    assert m["control_unit"] == CTL
    assert [r["file"] for r in m["control_inputs"]] == ["ENCFF900DD1.bam"]
    assert m["split"] == "test_b"
    assert m["assay_row"]["assay"] == "H3K27ac" and m["assay_row"]["ext_extsize"] == "fraglen"
    assert m["views"] == registry.views_for(m, True)


def test_views_in_build_spec_follow_views_for(cat):
    for mid in cat.ids():
        m = cat.measurement(mid)
        assert m["views"] == registry.views_for(m, catalogue.truthy(m["sample10"])), mid


def test_out_of_scope_control_is_reachable(cat):
    m = cat.measurement(EPI)
    assert m["control_unit"] == EPI_IN
    assert [r["in_scope"] for r in m["control_inputs"]] == ["0"]
    assert m["pe2se_source"] == "filtered" and "pe2se" in m["views"]


def test_users_of_a_control(cat):
    assert cat.users(CTL) == sorted([BRD, CHP, CHS, TFS])
    assert cat.users(EPI_IN) == [EPI]
    assert cat.users("nobody") == []


def test_registry_from_catalogue(cat):
    reg = cat.registry()
    assert sorted(reg) == sorted(ALL11)
    assert reg["pe2se"]["applies_to"] == "PE"


def test_registry_takes_highest_version(tmpcat):
    p = tmpcat / "views.tsv"
    lines = p.read_text().splitlines()
    base = next(x for x in lines if x.startswith("base\t"))
    new = base.replace("base\t1\t", "base\t2\t", 1)
    i = lines.index(base)
    p.write_text("\n".join(lines[:i + 1] + [new] + lines[i + 1:]) + "\n")
    c = catalogue.load(tmpcat)
    assert c.registry()["base"]["version"] == "2"
    assert c.check()[0] == []


def test_missing_tables_load_as_empty(tmp_path):
    d = tmp_path / "partial"
    d.mkdir()
    shutil.copy(FIX / "measurements.tsv", d)
    shutil.copy(FIX / "assays.tsv", d)
    c = catalogue.load(d)
    m = c.measurement(CHS)
    assert m["inputs"] == [] and m["split"] is None and m["control_unit"] == ""
    assert m["views"] == registry.views_for(m, False)
    assert sorted(c.registry()) == sorted(ALL11)


def test_missing_column_fails(tmpcat):
    p = tmpcat / "split.tsv"
    p.write_text(p.read_text().replace("\trule", "\trule_x", 1))
    with pytest.raises(ValueError, match="rule"):
        catalogue.load(tmpcat)


# --------------------------------------------------------------------------------- split changes

def _change(d, *rows):
    p = d / "split_changes.tsv"
    p.write_text(p.read_text() + "".join("\t".join(r) + "\n" for r in rows))


def test_split_changes_applied_after_split(tmpcat):
    _change(tmpcat, ("2026-12-05", DNS, "val_groups", "set_aside", "files did not resolve"),
            ("2026-12-06", CHS, "train", "val_tracks", "refill"),
            ("2026-12-07", CHS, "val_tracks", "train", "undo"))
    c = catalogue.load(tmpcat)
    assert c.measurement(DNS)["split"] == "set_aside"
    assert c.measurement(CHS)["split"] == "train"
    assert c.split_frozen[DNS]["split"] == "val_groups"
    assert c.check()[0] == []


@pytest.mark.parametrize("row", [
    ("2026-12-05", DNS, "train", "set_aside", "wrong old split"),
    ("2026-12-05", "ENCODE.NOPE.pooled", "train", "set_aside", "unknown id"),
    ("2026-12-05", DNS, "val_groups", "holdout", "bad new split"),
])
def test_bad_split_change_fails(tmpcat, row):
    _change(tmpcat, row)
    with pytest.raises(ValueError):
        catalogue.load(tmpcat)


# --------------------------------------------------------------------------------- catalogue-check

def test_catalogue_check_fixture_passes(capsys):
    assert E.main(["catalogue-check", "--dir", str(FIX)]) == 0
    lines = capsys.readouterr().out.strip().splitlines()
    assert lines[-1] == "cell_types 3 assays 7 measurements 8"


def test_catalogue_check_cli_subprocess():
    r = subprocess.run([sys.executable, "-m", "epi4d", "catalogue-check", "--dir", str(FIX)],
                       cwd=_ROOT, env={"PYTHONPATH": str(_ROOT / "tools"), "PATH": "/usr/bin:/bin"},
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert r.stdout.strip().splitlines()[-1] == "cell_types 3 assays 7 measurements 8"


def test_catalogue_check_skips_absent_tables(tmp_path, capsys):
    d = tmp_path / "partial"
    d.mkdir()
    for t in ("measurements", "assays", "views"):
        shutil.copy(FIX / f"{t}.tsv", d)
    assert E.main(["catalogue-check", "--dir", str(d)]) == 0
    out = capsys.readouterr().out.strip().splitlines()
    assert "note: build_spec.tsv absent, skipped" in out
    assert out[-1] == "cell_types 3 assays 7 measurements 8"


def _edit(p, old, new):
    t = p.read_text()
    assert old in t, old
    p.write_text(t.replace(old, new, 1))


@pytest.mark.parametrize("table,old,new,msg", [
    ("measurements", "\tH3K4me3\t", "\tH3K4me9\t", "measurements.assay"),
    ("measurements", "\tgm12878\tATAC-seq", "\tgm99999\tATAC-seq", "measurements.cell_key"),
    ("measurements", "\tSE\t76\t76-100\tENCODE|ENCSR900CHS", "\tXE\t76\t76-100\tENCODE|ENCSR900CHS", "run_type"),
    ("assays", "\nH3K27me3\tbroad_histone\t", "\nH3K27me3\tbroad_mark\t", "assay_class: bad values"),
    ("measurements", "\tH3K27me3\tbroad_histone\t", "\tH3K27me3\tnarrow_histone\t", "measurements.assay_class"),
    ("measurements", "ENCODE.ENCSR900CHS.pooled\tENCODE|", "ENCODE.ENCSR900CHT.pooled\tENCODE|",
     "ids.measurement_id"),
    ("cell_types", "\tEFO:0002067\t5", "\tEFO:9999999\t5", "cell_types.group_id"),
    ("build_spec", "\tENCODE.ENCSR900CTL.pooled\tbwa", "\tENCODE.NOCTL.pooled\tbwa",
     "build_spec.control_unit"),
    ("build_spec", "crop50,pe2se", "crop50,pe3se", "unknown views"),
    ("build_spec", "\tour_filter\t", "\tmy_filter\t", "base_source"),
    ("split", "\ttest_b\t", "\ttest_c\t", "split.split"),
    ("inputs", "ENCFF900AA2.bam\tunfiltered\t", "ENCFF900AA2.bam\tunfilt\t", "inputs.role"),
])
def test_catalogue_check_catches_planted_errors(tmpcat, capsys, table, old, new, msg):
    _edit(tmpcat / f"{table}.tsv", old, new)
    assert E.main(["catalogue-check", "--dir", str(tmpcat)]) == 1
    out = capsys.readouterr().out
    assert msg in out, out
    assert out.strip().splitlines()[-1].startswith("cell_types ")


def test_catalogue_check_catches_duplicate_and_unsorted(tmpcat, capsys):
    p = tmpcat / "assays.tsv"
    lines = p.read_text().splitlines()
    p.write_text("\n".join([lines[0], lines[2], lines[1]] + lines[3:] + [lines[3]]) + "\n")
    assert E.main(["catalogue-check", "--dir", str(tmpcat)]) == 1
    out = capsys.readouterr().out
    assert "assays: 1 duplicate keys" in out and "assays: rows not sorted" in out
