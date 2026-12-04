"""Epi4D frozen split (t405 C7): draw purity, imbalance metric, planted leaks, refill, tracked split."""
import csv
import math
import random
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))

from epi4d import catalogue as C  # noqa: E402
from epi4d import ids  # noqa: E402
from epi4d import split as S  # noqa: E402

CFG = ROOT / "configs" / "epi4d_v1"
ASSAYS = ("H3K4me3", "H3K27ac", "H3K36me3", "H3K27me3", "CTCF", "control")
CLASS = {"H3K4me3": "narrow_histone", "H3K27ac": "narrow_histone", "H3K36me3": "broad_histone",
         "H3K27me3": "broad_histone", "CTCF": "TF", "control": "control"}


def write(path, header, rows):
    with open(path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        for r in rows:
            w.writerow([r[c] for c in header])


LINEAGES = ("hematopoietic", "epithelial", "neural", "mesenchymal", "trophoblast")
BIG = range(1, 9)  # groups 1-8 share a donor and are large: each is over the Test A cap


@pytest.fixture(autouse=True)
def synthetic_lineages(monkeypatch):
    """Give the synthetic groups lineages; the real groups keep theirs."""
    lin = dict(S.LINEAGE)
    lin.update({f"CL:{g:07d}": LINEAGES[g % len(LINEAGES)] for g in range(200)})
    monkeypatch.setattr(S, "LINEAGE", lin)


def synth(d: Path, n_groups=90, shared_donor=True, unbuildable=()):
    """A synthetic catalogue: n_groups groups of 1-3 cell types, 6 assays per cell type; groups
    1-8 have 60 cell types each, so the unit they form holds most measurements."""
    rng = random.Random(7)
    meas, cts, grps, spec = [], [], [], []
    for g in range(n_groups):
        gid = f"CL:{g:07d}"
        members = ([f"c{g:03d}x{i:02d}" for i in range(60)] if g in BIG
                   else [f"c{g:03d}{x}" for x in "abc"[:1 + g % 3]])
        grps.append({"group_id": gid, "group_name": f"group {g}", "n_cell_types": len(members),
                     "members": ",".join(members)})
        for ck in members:
            n = 0
            for a in ASSAYS:
                for rep in range(1 + (g + len(a)) % 2):
                    uid = f"ENCODE|X{ck}{a}{rep}"
                    mid = ids.measurement_id(uid)
                    donor = f"D{ck}"
                    if shared_donor and g in BIG and a == "H3K4me3":
                        donor = "Dshared"  # one donor across 8 groups
                    meas.append({"measurement_id": mid, "uid": uid, "source": "ENCODE",
                                 "accession": f"X{ck}{a}{rep}", "cell_key": ck, "assay": a,
                                 "assay_class": CLASS[a], "lab": f"lab{g % 4}",
                                 "project": "ENCODE", "donor": donor,
                                 "run_type": "SE" if rep == 0 else "PE", "read_length": "50",
                                 "rl_bin": "37-50", "component": uid})
                    if mid not in unbuildable:
                        spec.append({"measurement_id": mid, "pipeline": "chip-seq-pipeline2",
                                     "pipeline_version": f"v1.{g % 3}", "base_source":
                                     "released_filtered", "control_unit": "", "aligner": "bwa",
                                     "centre": f"lab{g % 4}", "platform": "Illumina",
                                     "depth_reads": str(rng.randint(10_000_000, 60_000_000)),
                                     "sample10": "0", "pe2se_source": "", "views": "base"})
                    n += 1
            cts.append({"cell_key": ck, "name": ck, "ontology_id": gid, "ontology_source": "x",
                        "group_id": gid, "n_assays": len(ASSAYS), "n_measurements": n})
    d.mkdir(parents=True, exist_ok=True)
    write(d / "measurements.tsv", C.TABLES["measurements"],
          sorted(meas, key=lambda r: r["measurement_id"]))
    write(d / "cell_types.tsv", C.TABLES["cell_types"], sorted(cts, key=lambda r: r["cell_key"]))
    write(d / "groups.tsv", C.TABLES["groups"], sorted(grps, key=lambda r: r["group_id"]))
    write(d / "build_spec.tsv", C.TABLES["build_spec"],
          sorted(spec, key=lambda r: r["measurement_id"]))
    return d


def drawn(tmp_path, **kw):
    d = synth(tmp_path / "cat", **kw)
    assert S.main(["--dir", str(d), "--report-dir", str(tmp_path / "rep")]) == 0
    return d


def set_split(d, mapping):
    """Rewrite split.tsv with some splits replaced (planting a leak)."""
    hdr, rows = C.read_tsv(d / "split.tsv")
    for r in rows:
        if r["measurement_id"] in mapping:
            r["split"] = mapping[r["measurement_id"]]
    write(d / "split.tsv", hdr, rows)
    (d / "split_changes.tsv").write_text("\t".join(S.CHANGES_HEADER) + "\n")


# ------------------------------------------------------------------------------ metric

def test_imbalance_metric_hand_computed():
    # numeric: means 2 and 3, sample variances 1 and 1 -> pooled sd 1 -> 1.0
    assert math.isclose(S.smd_numeric([1, 2, 3], [2, 3, 4]), 1.0)
    # proportion: |0.5 - 0.1| / sqrt((0.25 + 0.09) / 2) = 0.4 / sqrt(0.17)
    assert math.isclose(S.smd_prop(0.5, 0.1), 0.4 / math.sqrt(0.17))
    assert S.smd_prop(0.3, 0.3) == 0.0
    bal = [{"smd": 0.2}, {"smd": None}, {"smd": 0.7}, {"smd": 0.1}]
    assert S.imbalance(bal) == 0.7


def test_balance_levels_need_20_training_measurements():
    rows = []
    for i in range(30):
        rows.append({"measurement_id": f"t{i}", "assay": "H3K4me3", "log10_depth": 7.0,
                     **{c: ("big" if i < 25 else "small") for c in S.CATEGORICAL}})
    rows.append({"measurement_id": "a0", "assay": "H3K4me3", "log10_depth": 7.0,
                 **{c: "small" for c in S.CATEGORICAL}})
    split = {r["measurement_id"]: "train" for r in rows}
    split["a0"] = "test_a"
    bal = S.balance(rows, split, {})
    levels = {b["level"] for b in bal if b["covariate"] == "lab"}
    assert levels == {"big"}  # "small" has 5 training measurements, under 20
    b = next(b for b in bal if b["covariate"] == "lab" and b["arm"] == "test_a")
    assert math.isclose(b["smd"], S.smd_prop(0.0, 25 / 30))


# ------------------------------------------------------------------------------ draw

def test_units_join_groups_by_component_only(tmp_path):
    rows = S.rows_of(C.load(synth(tmp_path / "cat")))
    units = S.unit_table(rows)
    uid = S.unit_of(units)
    # a shared donor does not join groups (PI row 24)
    assert len({uid[f"CL:{g:07d}"] for g in BIG}) == len(BIG)
    assert len(units) == 90
    # a shared component does
    rows[0] = dict(rows[0], component="shared")
    other = next(i for i, r in enumerate(rows) if r["group_id"] != rows[0]["group_id"])
    rows[other] = dict(rows[other], component="shared")
    uid2 = S.unit_of(S.unit_table(rows))
    assert uid2[rows[0]["group_id"]] == uid2[rows[other]["group_id"]]


def test_donor_rule_sets_aside_the_smaller_side():
    rows = [{"measurement_id": f"m{i}", "donor": "D", "group_id": "g"} for i in range(5)]
    split = {"m0": "test_a", "m1": "test_a", "m2": "train", "m3": "train", "m4": "train"}
    aside = {}
    S.donor_rule(rows, split, aside)
    assert set(aside) == {"m0", "m1"} and all("keeps train" in v for v in aside.values())


def test_draw_is_deterministic_and_free_of_row_order(tmp_path):
    d = synth(tmp_path / "cat")
    rows = S.rows_of(C.load(d))
    a = S.draw(rows, S.salt_of(0))
    shuffled = rows[:]
    random.Random(1).shuffle(shuffled)
    assert S.draw(shuffled, S.salt_of(0)) == a
    assert S.draw(rows, S.salt_of(0)) == a


def test_fill_keeps_the_diversity_rules():
    units = {f"u{i:02d}": {"groups": {f"u{i:02d}"}, "cell_types": set(), "n": 5 + i % 7,
                           "lineage": LINEAGES[i % 5]} for i in range(80)}
    units["big"] = {"groups": {"big"}, "cell_types": set(), "n": 4000, "lineage": "mixed"}
    chosen, st = S.fill(units, sorted(units), 0.10 * 4320, "x")
    assert "big" not in chosen  # over 15% of the target
    assert st["valid"] and st["n_units"] >= S.MIN_UNITS
    assert st["max_share"] <= S.MAX_UNIT_SHARE and st["lineages"] >= S.MIN_LINEAGES
    # one lineage over half of the arm fails the check
    one = {k: dict(u, lineage="epithelial") for k, u in units.items()}
    assert not S.fill(one, sorted(one), 0.10 * 4320, "x")[1]["valid"]


def test_generated_split_keeps_rules(tmp_path):
    d = drawn(tmp_path, unbuildable=())
    cat = C.load(d)
    assert set(cat.split_frozen) == set(cat.measurements)
    eff = S.effective(cat)
    assert set(eff.values()) >= {"train", "test_a", "test_b"}
    assert S.leaks(cat) == {"group_leak": 0, "unit_leak": 0, "donor_leak": 0,
                            "component_leak": 0, "track_rule_fail": 0}
    # groups 1-8 are each over the cap: they stay on the train side
    assert {S.side(eff[m]) for m, r in cat.split_frozen.items()
            if r["group_id"] in {f"CL:{g:07d}" for g in BIG}} == {"train"}
    for st in S.diversity(cat).values():
        assert st["n_units"] >= S.MIN_UNITS and st["max_share"] <= S.MAX_UNIT_SHARE
    assert S.check_main(["--dir", str(d)]) == 0
    err, _ = cat.check()
    assert err == []


def test_unbuildable_are_set_aside(tmp_path):
    d0 = synth(tmp_path / "probe")
    mid = sorted(C.load(d0).measurements)[5]
    d = drawn(tmp_path, unbuildable=(mid,))
    cat = C.load(d)
    assert cat.split[mid]["split"] == "set_aside"
    assert cat.split_frozen[mid]["split"] in C.SPLITS


# ------------------------------------------------------------------------------ planted leaks

def test_planted_group_leak(tmp_path):
    d = drawn(tmp_path)
    cat = C.load(d)
    m = next(m for m, r in cat.split.items() if r["split"] == "test_a")
    set_split(d, {m: "train"})
    out = S.leaks(C.load(d))
    assert out["group_leak"] == 1
    assert S.check_main(["--dir", str(d)]) == 1


def test_planted_donor_leak(tmp_path):
    d = drawn(tmp_path)
    cat = C.load(d)
    # move one whole training group into test_a: its own donors stay on one side, so only a
    # donor shared with a training group leaks; plant that by relabelling a donor
    eff = S.effective(cat)
    a = next(m for m, s in eff.items() if s == "test_a")
    t = next(m for m, s in eff.items() if s == "train")
    hdr, rows = C.read_tsv(d / "measurements.tsv")
    donor_a = next(r["donor"] for r in rows if r["measurement_id"] == a)
    for r in rows:
        if r["measurement_id"] == t:
            r["donor"] = donor_a
    write(d / "measurements.tsv", hdr, rows)
    out = S.leaks(C.load(d))
    assert out["donor_leak"] == 1 and out["group_leak"] == 0
    assert out["unit_leak"] == 0  # donors do not join groups into units (PI row 24)


def test_planted_component_leak(tmp_path):
    d = drawn(tmp_path)
    cat = C.load(d)
    eff = S.effective(cat)
    a = next(m for m, s in eff.items() if s == "test_b")
    t = next(m for m, s in eff.items() if s == "train")
    hdr, rows = C.read_tsv(d / "measurements.tsv")
    comp = next(r["component"] for r in rows if r["measurement_id"] == a)
    for r in rows:
        if r["measurement_id"] == t:
            r["component"] = comp
    write(d / "measurements.tsv", hdr, rows)
    assert S.leaks(C.load(d))["component_leak"] == 1


def test_planted_track_rule_failure(tmp_path):
    d = drawn(tmp_path)
    cat = C.load(d)
    eff = S.effective(cat)
    # put every non-control cell of one training cell type into test_b: it keeps 0 training assays
    ck = next(cat.measurements[m]["cell_key"] for m, s in eff.items() if s == "test_b")
    mv = {m: "test_b" for m in cat.measurements if cat.measurements[m]["cell_key"] == ck
          and cat.measurements[m]["assay"] != "control" and eff[m] == "train"}
    set_split(d, mv)
    assert S.leaks(C.load(d))["track_rule_fail"] > 0


# ------------------------------------------------------------------------------ refill

def test_refill_test_a_appends_one_row(tmp_path):
    d = drawn(tmp_path)
    cat = C.load(d)
    before = (d / "split.tsv").read_bytes()
    n0 = len(cat.split_changes)
    m = next(m for m, r in cat.split.items() if r["split"] == "test_a")
    f = tmp_path / "failed.txt"
    f.write_text(m + "\n")
    assert S.main(["--dir", str(d), "--refill", str(f), "--reason", "gate x",
                   "--date", "2026-12-05"]) == 0
    cat2 = C.load(d)
    assert len(cat2.split_changes) == n0 + 1
    assert cat2.split_changes[-1]["new_split"] == "set_aside"
    assert cat2.split[m]["split"] == "set_aside"
    assert (d / "split.tsv").read_bytes() == before


def test_refill_test_b_replaces_from_the_same_stratum(tmp_path):
    d = drawn(tmp_path)
    cat = C.load(d)
    n0 = len(cat.split_changes)
    m = next(m for m, r in sorted(cat.split.items()) if r["split"] == "test_b")
    f = tmp_path / "failed.txt"
    f.write_text(m + "\n")
    assert S.main(["--dir", str(d), "--refill", str(f), "--reason", "gate x",
                   "--date", "2026-12-05"]) == 0
    cat2 = C.load(d)
    new = cat2.split_changes[n0:]
    assert new[0]["measurement_id"] == m and new[0]["new_split"] == "set_aside"
    moved = [r["measurement_id"] for r in new[1:]]
    assert moved and all(r["old_split"] == "train" and r["new_split"] == "test_b"
                         for r in new[1:])
    fm = cat.measurements[m]
    assert any((cat.measurements[x]["assay"], cat.measurements[x]["source"],
                cat.measurements[x]["run_type"]) == (fm["assay"], fm["source"], fm["run_type"])
               for x in moved)
    assert len({(cat.measurements[x]["cell_key"], cat.measurements[x]["assay"])
                for x in moved}) == 1
    assert S.leaks(cat2) == {"group_leak": 0, "unit_leak": 0, "donor_leak": 0,
                             "component_leak": 0, "track_rule_fail": 0}


def test_refill_refuses_a_training_measurement(tmp_path):
    d = drawn(tmp_path)
    cat = C.load(d)
    m = next(m for m, r in cat.split.items() if r["split"] == "train")
    f = tmp_path / "failed.txt"
    f.write_text(m + "\n")
    try:
        S.main(["--dir", str(d), "--refill", str(f), "--reason", "x"])
    except ValueError:
        return
    raise AssertionError("refill moved a training measurement")


def test_redraw_refuses_a_frozen_split(tmp_path):
    d = drawn(tmp_path)
    assert S.main(["--dir", str(d), "--report-dir", str(tmp_path / "rep")]) == 2


# ------------------------------------------------------------------------------ tracked split

def test_tracked_split_covers_every_measurement():
    cat = C.load(CFG)
    assert len(cat.measurements) == 5421
    assert set(cat.split_frozen) == set(cat.measurements)
    assert all(r["split"] in C.SPLITS for r in cat.split_frozen.values())
    aside = {m for m, r in cat.split.items() if r["split"] == "set_aside"}
    assert set(cat.measurements) - set(cat.build_spec) <= aside


def test_tracked_split_passes_split_check():
    r = subprocess.run([sys.executable, "-m", "epi4d", "split-check", "--dir", str(CFG)],
                       cwd=ROOT, env={"PYTHONPATH": str(ROOT / "tools"), "PATH": "/usr/bin:/bin"},
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr
    for k in ("group_leak 0", "unit_leak 0", "donor_leak 0", "component_leak 0"):
        assert k in r.stdout.splitlines()
    assert any(ln.startswith("test_a n_units ") for ln in r.stdout.splitlines())


def test_tracked_test_a_is_diverse():
    cat = C.load(CFG)
    st = S.diversity(cat)["test_a"]
    n = sum(1 for r in cat.split.values() if r["split"] != "set_aside")
    assert abs(st["n"] - S.TEST_A_FRAC * n) <= S.SIZE_TOL * S.TEST_A_FRAC * n
    assert st["n_units"] >= S.MIN_UNITS and st["max_share"] <= S.MAX_UNIT_SHARE
    assert st["lineages"] >= S.MIN_LINEAGES and st["max_lineage_share"] <= S.MAX_LINEAGE_SHARE
    assert all(r["reason"].startswith(("A40", "donor rule", "refill")) for r in cat.split_changes)
    # Test A holds tissues and primary cells, not only cancer lines (PI row 24)
    cls = {S.biosample_class(cat.cell_types[cat.measurements[m]["cell_key"]])
           for m, r in cat.split.items() if r["split"] == "test_a"}
    assert {"tissue", "primary cell or non-cancer line"} <= cls


def test_split_frozen_sha256_matches():
    lines = (CFG / "SPLIT_FROZEN.sha256").read_text().splitlines()
    assert lines == S.frozen_lines(CFG)
    assert [ln.split("  ")[1] for ln in lines] == list(S.FROZEN_FILES)


def test_tracked_split_is_reproduced_by_the_code():
    cat = C.load(CFG)
    rows = S.rows_of(cat)
    k = S.find_salt(cat)
    split, rule, aside = S.draw(rows, S.salt_of(k))
    assert {m: r["split"] for m, r in cat.split_frozen.items()} == split
    frozen_changes = [r for r in cat.split_changes if not r["reason"].startswith("refill")]
    assert {r["measurement_id"] for r in frozen_changes} == set(aside)
