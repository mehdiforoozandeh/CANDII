"""Epi4D similarity groups (t405 C2): OBO parser, anchor rule and the tracked tables."""
import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))

from epi4d import groups as G  # noqa: E402

CFG = ROOT / "configs" / "epi4d_v1"

OBO = """format-version: 1.2
data-version: cl/releases/2026-01-01/cl-basic.owl

[Term]
id: CL:0000000
name: cell

[Term]
id: CL:0000001
name: blood cell
is_a: CL:0000000 ! cell

[Term]
id: CL:0000002
name: T cell
synonym: "T lymphocyte" EXACT []
synonym: "thymocyte-ish" RELATED []
is_a: CL:0000001 ! blood cell

[Term]
id: CL:0000003
name: CD4 T cell
is_a: CL:0000002 ! T cell

[Term]
id: CL:0000004
name: CD8 T cell
is_a: CL:0000002 {source="x"} ! T cell

[Term]
id: CL:0000005
name: memory CD4 T cell
is_a: CL:0000003

[Term]
id: CL:0000006
name: old T cell
is_obsolete: true
replaced_by: CL:0000002

[Term]
id: CL:0000007
name: B cell
is_a: CL:0000001
relationship: part_of UBERON:0000001

[Typedef]
id: part_of
name: part of
"""


def onto(tmp_path):
    p = tmp_path / "t.obo"
    p.write_text(OBO)
    version, terms = G.parse_obo(p)
    return version, terms, G.Ontology([terms])


def test_parse_obo(tmp_path):
    version, terms, _ = onto(tmp_path)
    assert version == "cl/releases/2026-01-01/cl-basic.owl"
    assert set(terms) == {f"CL:000000{i}" for i in range(8)}
    assert terms["CL:0000002"]["synonyms"] == ["T lymphocyte"]
    assert terms["CL:0000004"]["is_a"] == ["CL:0000002"]
    assert terms["CL:0000007"]["part_of"] == ["UBERON:0000001"]
    assert terms["CL:0000006"]["obsolete"] and terms["CL:0000006"]["replaced_by"] == ["CL:0000002"]


def test_depth_names_and_resolve(tmp_path):
    _, _, o = onto(tmp_path)
    assert o.depth["CL:0000000"] == 0 and o.depth["CL:0000002"] == 2 and o.depth["CL:0000005"] == 4
    assert o.parents["CL:0000007"] == ["CL:0000001"]  # CL ignores part_of, and cross-ontology edges
    assert o.by_name["t lymphocyte"] == "CL:0000002"
    assert "thymocyte-ish" not in o.by_name
    assert o.resolve("CL:0000006") == "CL:0000002"
    assert o.ancestors("CL:0000005") == {"CL:0000005", "CL:0000003", "CL:0000002", "CL:0000001",
                                         "CL:0000000"}


def test_groups_anchor_and_split(tmp_path):
    _, _, o = onto(tmp_path)
    cells = {"cd4": "CL:0000003", "cd4mem": "CL:0000005", "cd8": "CL:0000004",
             "t": "CL:0000002", "b": "CL:0000007"}
    anchors = {"CL:0000001", "CL:0000002"}
    a = G.form_groups(o, cells, anchors, max_group=10)
    assert a == {"cd4": "CL:0000002", "cd4mem": "CL:0000002", "cd8": "CL:0000002",
                 "t": "CL:0000002", "b": "CL:0000001"}
    # cap 2: the T cell group (4) splits to its children; "t" stays at its own term
    a = G.form_groups(o, cells, anchors, max_group=2)
    assert a == {"cd4": "CL:0000003", "cd4mem": "CL:0000003", "cd8": "CL:0000004",
                 "t": "CL:0000002", "b": "CL:0000001"}
    # a cell type with no anchor ancestor is its own group
    assert G.form_groups(o, {"x": "CL:0000000"}, anchors) == {"x": "CL:0000000"}


def test_most_specific(tmp_path):
    _, _, o = onto(tmp_path)
    assert G.most_specific(o, ["CL:0000001", "CL:0000002", "CL:0000000"], {}) == "CL:0000002"


def test_place_rules(tmp_path):
    _, _, o = onto(tmp_path)
    slims = {"EFO:1": {"classification": "cell line", "cell_slims": ["cancer cell", "T cell"]},
             "EFO:2": {"classification": "cell line", "cell_slims": ["blood cell", "T cell"]},
             "NTR:3": {"classification": "primary cell", "cell_slims": []}}
    assert G.place(o, "CL:0000003", "", slims)[:2] == ("CL:0000003", "direct")
    assert G.place(o, "CL:0000006", "", slims)[:2] == ("CL:0000002", "direct")
    assert G.place(o, "NTR:9", "T lymphocyte", slims)[:2] == ("CL:0000002", "name_match")
    assert G.place(o, "EFO:1", "X", slims)[:2] == ("EFO:1", "cancer_line")
    assert G.place(o, "EFO:2", "Y", slims)[:2] == ("CL:0000002", "encode_slim")
    assert G.place(o, "NTR:3", "Z", slims)[1] == "unmapped"
    assert G.place(o, "", "", slims)[1] == "unmapped"


def test_pick_id_prefers_cl_uberon():
    from collections import Counter
    assert G.pick_id(Counter({"NTR:0000505": 7, "CL:0000451": 3})) == "CL:0000451"
    assert G.pick_id(Counter({"EFO:1": 2})) == "EFO:1"
    assert G.pick_id(Counter()) == ""


def read(name):
    with open(CFG / name, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def test_tracked_tables():
    ct, gr = read("cell_types.tsv"), read("groups.tsv")
    assert list(ct[0]) == ["cell_key", "name", "ontology_id", "ontology_source", "group_id",
                           "n_assays", "n_measurements"]
    assert list(gr[0]) == ["group_id", "group_name", "n_cell_types", "members"]
    keys = [r["cell_key"] for r in ct]
    assert len(keys) == 330 and len(set(keys)) == 330
    assert sum(int(r["n_measurements"]) for r in ct) == 5421
    gid = {r["group_id"]: r for r in gr}
    assert len(gid) == len(gr)
    assert all(r["group_id"] in gid for r in ct)
    members = {}
    for r in gr:
        ks = r["members"].split(",")
        assert int(r["n_cell_types"]) == len(ks)
        for k in ks:
            assert k not in members
            members[k] = r["group_id"]
    assert members == {r["cell_key"]: r["group_id"] for r in ct}
    assert max(int(r["n_cell_types"]) for r in gr) <= G.MAX_GROUP


def test_ontology_pin():
    pin = read("ontology_pin.tsv")
    assert [r["file"] for r in pin] == list(G.ONTOLOGY_FILES)
    for r in pin:
        assert len(r["sha256"]) == 64 and int(r["bytes"]) > 0 and r["version"]
        assert r["authority"] == G.AUTHORITY + r["file"]


def test_catalogue_check_on_real_configs():
    from epi4d import catalogue
    err, _ = catalogue.load(CFG).check()
    assert not any(e.startswith(("groups", "cell_types")) for e in err), err
    assert err == [], err
