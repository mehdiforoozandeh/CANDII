"""OnionDataset `nodedup_base_view` (t434 chunk C7): the undeduplicated DNase-seq base view.

Fixture: `synth.py` tables (real `MEASUREMENT_COLUMNS` header) with 20 cells and DNase-seq,
H3K4me3 and the control. A pooled `nodedup` view is added to the DNase-seq unit of cells s0..s16
(s2 DNase-seq is a validation track, so 16 train units and 1 val unit), replicate units br1 and
br2 to cells s0..s3, and the withheld pairs of eic_v1_3 (nodedup <-> mapq0 per class) to
`withheld.tsv`. Cells s17..s19 have no `nodedup` view.

Bit identity with the key absent: `BASE_DIGEST` is the digest of 300 `plan()` draws, `train_base`
and every `_base_view`, recorded on the tree BEFORE this chunk's edit (base commit 8658e43c,
`python tests/test_t434_dataset_ndview.py --print` with tools/minicandi of that commit).
"""
from __future__ import annotations

import csv
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pytest

_ROOT = Path(__file__).resolve().parents[1]
if str(_ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(_ROOT / "tools"))

DNASE = "DNase-seq"
N_CELLS = 20
ND_CELLS = [i for i in range(17)]          # s0..s16; s2 is the val track
REP_CELLS = (0, 1, 2, 3)
L = 64
N_PLANS = 300
BASE_DIGEST = "2714ed196729e7c1d1a57903de3857b2a838603899b9ed30c9d2f76fd4db7ac2"
ND_WITHHELD = [("nodedup", "", "mapq", "0", c) for c in
               ("broad_histone", "narrow_histone", "accessibility_dnase")] + \
              [("mapq", "0", "nodedup", "", c) for c in
               ("broad_histone", "narrow_histone", "accessibility_dnase")]


def build(root: Path) -> Path:
    from minicandi import contract as C
    from minicandi import synth
    from minicandi.dataset import MEASUREMENT_COLUMNS, WITHHELD_COLUMNS
    tdir = synth.make_synthetic_tables(
        root, n_cells=N_CELLS, val_tracks=((2, DNASE), (0, "H3K4me3")),
        blind_tracks=((3, "H3K4me3"),), assays=(DNASE, "H3K4me3", C.CONTROL),
        chrom_bins={"chr1": 512, "chr2": 256})
    mp = tdir / "measurements.tsv"
    with open(mp, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    extra = []
    for r in rows:
        if r["assay"] != DNASE or r["arm_knob"]:
            continue
        ci = int(r["cell"][1:])
        if ci in ND_CELLS:
            x = dict(r)
            x.update({"measurement_id": r["measurement_id"].replace(".base", ".nodedup"),
                      "arm_knob": "nodedup", "arm_value": "", "dedup": "0",
                      "parent_measurement_id": r["measurement_id"],
                      "depth_reads": str(int(1.2 * float(r["depth_reads"])))})
            extra.append(x)
        if ci in REP_CELLS:
            for u in ("br1", "br2"):
                x = dict(r)
                x.update({"measurement_id": r["measurement_id"].replace(".pooled.", f".{u}."),
                          "unit": u, "parent_measurement_id": r["measurement_id"],
                          "depth_reads": str(int(0.5 * float(r["depth_reads"])))})
                extra.append(x)
    rows += extra
    with open(mp, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(MEASUREMENT_COLUMNS), delimiter="\t",
                           lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    wp = tdir / "withheld.tsv"
    with open(wp, "a", encoding="utf-8") as fh:
        for t in ND_WITHHELD:
            fh.write("\t".join(t) + "\n")
    assert tuple(rows[0]) == tuple(MEASUREMENT_COLUMNS)
    assert len(WITHHELD_COLUMNS) == 5
    return tdir


def dataset(tdir, cfg=None, mode="train"):
    from minicandi.dataset import OnionDataset
    c = {"context_bins": L}
    c.update(cfg or {})
    return OnionDataset(tdir, mode, c, 0)


def digest(tdir) -> str:
    ds = dataset(tdir)
    rng = np.random.default_rng([3, 1])
    plans = [ds.plan(rng) for _ in range(N_PLANS)]
    bv = {m: ds._base_view(r) for m, r in sorted(ds.rows.items()) if m in ds.allowed}
    blob = json.dumps({"plans": plans, "train_base": sorted(map(list, ds.train_base.items())),
                       "base_view": bv}, sort_keys=True, default=str)
    return hashlib.sha256(blob.encode()).hexdigest()


@pytest.fixture(scope="module")
def tdir(tmp_path_factory):
    return build(tmp_path_factory.mktemp("ndview"))


def test_key_absent_is_bit_identical(tdir):
    assert digest(tdir) == BASE_DIGEST


def test_sixteen_nodedup_targets_train(tdir):
    ds = dataset(tdir, {"nodedup_base_view": [DNASE]})
    assert len(ds.nd_base) == 16
    for b, nd in ds.nd_base.items():
        r = ds.rows[nd]
        assert r["arm_knob"] == "nodedup" and r["in_eic"] == "train" and r["unit"] == "pooled"
        assert ds.rows[b]["arm_knob"] == "" and ds.rows[b]["dedup"] == "1"
        assert ds.train_base[(r["cell"], DNASE)] == nd
    # replicate units keep their deduplicated row; their base leg is the pooled nodedup view
    for ci in (0, 1, 3):
        br = next(m for m, r in ds.rows.items() if r["cell"] == f"s{ci}" and r["unit"] == "br1")
        assert ds.rows[br]["dedup"] == "1" and br not in ds.nd_not_target
        assert ds.rows[ds._base_view(ds.rows[br])]["arm_knob"] == "nodedup"
    # cells without a nodedup view and the other assays are unchanged
    plain = dataset(tdir)
    for (c, a), m in plain.train_base.items():
        if not (a == DNASE and (c, a) in ds.nd_track_base):
            assert ds.train_base[(c, a)] == m


def test_dedup_base_never_a_target_and_withheld_still_refused(tdir):
    ds = dataset(tdir, {"nodedup_base_view": [DNASE]})
    rng = np.random.default_rng([5, 2])
    targets, inputs = set(), set()
    for _ in range(1500):
        for a, v_in, v_out, kind in ds.plan(rng)["entries"]:
            targets.add(v_out)
            inputs.add(v_in)
            if v_in is not None:
                assert not ds.withheld.blocks(ds.rows[v_in], ds.rows[v_out])
    assert not targets & ds.nd_not_target
    assert inputs & ds.nd_not_target                     # still an input
    assert targets & set(ds.nd_base.values())            # nodedup views are targets
    nd = next(iter(ds.nd_base.values()))
    mq = nd.replace(".nodedup", ".mapq0")
    assert ds.withheld.blocks(ds.rows[nd], ds.rows[mq])
    assert ds.withheld.blocks(ds.rows[mq], ds.rows[nd])


def test_trainval_converts_the_val_unit(tdir):
    cfg = {"nodedup_base_view": [DNASE], "train_on_validation": True, "final_model": True}
    tv = dataset(tdir, cfg)
    assert len(tv.nd_base) == 17
    assert tv.train_base[("s2", DNASE)].endswith(".nodedup")
    to = dataset(tdir, {"nodedup_base_view": [DNASE]}, mode="val")
    val = next(r for r in to.rows.values()
               if r["cell"] == "s2" and r["assay"] == DNASE and not r["arm_knob"])
    assert to._base_view(val) == val["measurement_id"]   # train-only: val unit unchanged


def test_average_sums_nodedup_and_reads(tdir, tmp_path):
    from minicandi.dataset import build_average_h5
    cfg = {"nodedup_base_view": [DNASE]}
    avg = build_average_h5(tdir, tmp_path / "avg.h5", dict(cfg, context_bins=1))
    import h5py
    with h5py.File(avg, "r") as f:
        ids = [str(x) for x in f[DNASE].attrs["measurement_ids"]]
    assert sum(m.endswith(".nodedup") for m in ids) == 16
    ds = dataset(tdir, dict(cfg, average_h5=str(avg)))
    assert ds.average("s0", "chr1", 0, L).shape[0] == L
    with pytest.raises(Exception):                         # the plain dataset refuses it
        dataset(tdir, {"average_h5": str(avg)}).average("s0", "chr1", 0, L)


def test_bad_values_and_config_key_accepted():
    from minicandi import train
    train.check_config_keys({"nodedup_base_view": [DNASE]})


@pytest.mark.parametrize("bad", ["DNase-seq", [], ["NotAnAssay"]])
def test_bad_values_raise(tdir, bad):
    with pytest.raises(ValueError):
        dataset(tdir, {"nodedup_base_view": bad})


if __name__ == "__main__" and "--print" in sys.argv:
    import tempfile
    with tempfile.TemporaryDirectory() as d:
        print(digest(build(Path(d))))
