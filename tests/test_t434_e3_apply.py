"""e3_apply.py: the extsize guard must read the counts, not only provenance.json.

Requirement (coordinator, 2026-12-21): a row may be linked from the ENCODE3 store only when the
counts it points to were counted at the extension table's extsize; the finished tables must
have ext.tsv agree with the counts.h5 each row points to.
"""
import hashlib
import importlib.util
import json
from pathlib import Path

import h5py
import numpy as np
import pytest

SRC = Path(__file__).resolve().parents[1] / "slurm/t434/eic_rebuild/e3_apply.py"
spec = importlib.util.spec_from_file_location("e3_apply", SRC)
e3 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(e3)

COLS = ["measurement_id", "experiment", "assay", "assay_class", "unit", "arm", "shift",
        "extsize", "source", "detail"]
MID = "ENCSRX.pooled.uniform.base"


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def h5(path, extsize, shift=0, val=1):
    path.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(path, "w") as h:
        h["chr21"] = np.full(10, val, dtype=np.int32)
        h.attrs["ext_extsize"] = extsize
        h.attrs["ext_shift"] = shift


def ext_tsv(path, extsize):
    path.write_text("\t".join(COLS) + "\n" + "\t".join(
        [MID, "ENCSRX", "chipseq-control", "control", "pooled", "base", "0", str(extsize),
         "side_table", "d"]) + "\n")


def setup(tmp, table_ext, counted_ext, declared_ext, swap=False):
    meas = tmp / "meas"
    h5(meas / MID / "counts.h5", 0, val=7)
    src = tmp / "e3" / MID
    h5(src / "counts.h5", counted_ext, val=counted_ext)
    prov = {"gate_passed": True, "ext": {"extsize": str(declared_ext)},
            "outputs": {"counts.h5": {"sha256": sha(src / "counts.h5"),
                                      "overlap_gate": {"reference_sha256":
                                                       sha(meas / MID / "counts.h5")}}}}
    if swap:  # counts.h5 replaced after its provenance was written
        h5(src / "counts.h5", declared_ext, val=999)
    (src / "provenance.json").write_text(json.dumps(prov))
    ext_tsv(tmp / "ext.tsv", table_ext)
    (tmp / "recount.txt").write_text(MID + "\n")
    (tmp / "need.txt").write_text("")
    (tmp / "chain").mkdir()
    e3.link(str(tmp / "ext.tsv"), str(tmp / "recount.txt"), str(tmp / "e3"), str(meas),
            str(tmp / "chain"), str(tmp / "need.txt"))
    return (tmp / "chain" / MID).is_symlink(), (tmp / "need.txt").read_text().split()


def test_link_accepts_counts_made_at_table_extsize(tmp_path):
    linked, need = setup(tmp_path, 209, 209, 209)
    assert linked
    assert need == []


def test_link_refuses_counts_made_at_other_extsize_even_if_provenance_agrees(tmp_path):
    # provenance claims 209, the counts carry 208: the old check passed this
    linked, need = setup(tmp_path, 209, 208, 209)
    assert not linked
    assert need == [MID]


def test_link_refuses_counts_that_do_not_hash_to_their_provenance(tmp_path):
    linked, need = setup(tmp_path, 209, 209, 209, swap=True)
    assert not linked
    assert need == [MID]


def test_link_refuses_provenance_at_other_extsize(tmp_path):
    linked, need = setup(tmp_path, 209, 208, 208)
    assert not linked


def tables(tmp, table_ext, counted_ext):
    h5(tmp / "store" / MID / "counts.h5", counted_ext)
    ext_tsv(tmp / "ext.tsv", table_ext)
    (tmp / "measurements.tsv").write_text(
        f"measurement_id\tcounts_path\n{MID}\th5:{tmp / 'store' / MID / 'counts.h5'}\n")
    e3.verify(str(tmp))


def test_verify_passes_when_ext_tsv_matches_counts(tmp_path):
    tables(tmp_path, 209, 209)


def test_verify_fails_when_ext_tsv_and_counts_disagree(tmp_path):
    with pytest.raises(SystemExit):
        tables(tmp_path, 209, 208)
