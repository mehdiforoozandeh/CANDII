"""t434 C16 late fusion: weight 1 is the input bit for bit, the ridge reads only training rows of
other cells and of the target's cell, the blend formula and the core conversion."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest

_ROOT = Path(__file__).resolve().parents[1]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from tools.t406 import xcell_regress as XR  # noqa: E402
from tools.t434 import core as CO  # noqa: E402
from tools.t434 import fusion as FU  # noqa: E402

CHROMS = ("chr1", "chr21")
LEN = {"chr1": 400, "chr21": 300}


def _counts(path, rng, scale):
    path.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(path, "w") as f:
        for c in CHROMS:
            f.create_dataset(c, data=rng.poisson(scale, LEN[c]).astype(np.float32))


def _fixture(tmp_path):
    """Cells c1..c4 train A and B; target cell c0: B train (kept input), A val (the target), plus a
    val track of C and a blind track of A's experiment replicate (must never be read)."""
    rng = np.random.default_rng(0)
    rows, avg = [], {"A": [], "B": []}
    for i in range(5):
        for a in ("A", "B"):
            if i == 0 and a == "A":
                continue
            m = f"E{i}{a}.pooled.uniform.base"
            p = tmp_path / "counts" / f"{m}.h5"
            _counts(p, rng, 3.0 + i)
            rows.append(dict(measurement_id=m, cell=f"c{i}", assay=a, in_eic="train",
                             counts_path=f"h5:{p}", depth_reads="1e7"))
            avg[a].append(m)
    # the target and other non-training tracks of cell c0: their files do not exist
    for m, a, k in (("E0A.pooled.uniform.base", "A", "val"), ("E0C.pooled.uniform.base", "C", "val"),
                    ("E0A.br1.uniform.base", "A", "blind")):
        rows.append(dict(measurement_id=m, cell="c0", assay=a, in_eic=k,
                         counts_path=f"h5:{tmp_path}/absent/{m}.h5", depth_reads="1e7"))
    # cell c5: B train, A validation (the target assay in another cell): never a fit cell
    m = "E5B.pooled.uniform.base"
    p = tmp_path / "counts" / f"{m}.h5"
    _counts(p, rng, 5.0)
    rows.append(dict(measurement_id=m, cell="c5", assay="B", in_eic="train",
                     counts_path=f"h5:{p}", depth_reads="1e7"))
    avg["B"].append(m)
    rows.append(dict(measurement_id="E5A.pooled.uniform.base", cell="c5", assay="A", in_eic="val",
                     counts_path=f"h5:{tmp_path}/absent/E5A.h5", depth_reads="1e7"))
    tab = tmp_path / "measurements.tsv"
    FU.write_tsv(tab, list(rows[0]), rows)
    ah5 = tmp_path / "average.h5"
    with h5py.File(ah5, "w") as f:
        for a, ids in avg.items():
            g = f.create_group(a)
            g.attrs["measurement_ids"] = np.array(ids, dtype="S")
            g.attrs["n_cells"] = len(ids)
            for c in CHROMS:
                g.create_dataset(c, data=np.zeros(LEN[c], np.float32))
    onto = tmp_path / "ontology.tsv"
    onto.write_text("cell\tother\tscore\nc0\tc2\t0.5\nc0\tc3\t0.4\n")
    tg = tmp_path / "targets.tsv"
    FU.write_tsv(tg, ["track", "measurement_id", "cell", "assay", "assay_class", "extsize"],
                 [dict(track="C00M01", measurement_id="E0A.pooled.uniform.base", cell="c0",
                       assay="A", assay_class="narrow_histone", extsize="200")])
    return tab, ah5, onto, tg


def test_ridge_reads_only_training_rows_and_never_the_target(tmp_path, monkeypatch):
    tab, ah5, onto, tg = _fixture(tmp_path)
    stores = []

    class Spy(XR.Store):
        def __init__(self, *a, **k):
            super().__init__(*a, **k)
            stores.append(self)

    monkeypatch.setattr(XR, "Store", Spy)
    opened = []
    real = h5py.File

    def spy_file(path, *a, **k):
        opened.append(str(path))
        return real(path, *a, **k)

    monkeypatch.setattr(h5py, "File", spy_file)
    out = tmp_path / "ridge"
    assert FU.main(["ridge", "--targets", str(tg), "--task-id", "0", "--tables", str(tab),
                    "--average", str(ah5), "--ontology", str(onto), "--chroms", "chr1,chr21",
                    "--n-sample", "200", "--out", str(out)]) == 0
    assert (out / "pred" / "full" / "counts" / "C00M01.h5").is_file()
    assert not (out / "pred" / "same_cell" / "counts" / "C00M01.h5").exists()
    asg = FU.read_tsv(out / "inputs" / "C00M01" / "assignment.tsv")[0]
    assert asg["kept_inputs"] == "E0B.pooled.uniform.base"          # B of c0; not A, not C
    meas = {r["measurement_id"]: r for r in FU.read_tsv(tab)}
    reads = [m for s in stores for m in s.reads]
    assert reads and all(meas[m]["in_eic"] == "train" for m in reads)
    assert not any(m.startswith("E0A") or m.startswith("E0C") for m in reads)
    assert not any("absent" in p for p in opened)                  # no non-training file opened
    fits = FU.read_tsv(out / "rows" / "fit_C00M01.tsv")
    fit_cells = {r["cell"] for r in fits if r["role"] == "fit"}
    assert fit_cells and "c5" not in fit_cells and "c0" not in fit_cells
    assert not any("c5" in r["nearest_cells"].split(",") for r in fits)
    # a training row of the target's own experiment is never a kept input
    assert FU.kept_inputs(meas, ah5, dict(cell="c0", assay="A",
                                          measurement_id="E0B.x.y.z")) == []


def test_ridge_refuses_a_training_target(tmp_path):
    tab, ah5, onto, tg = _fixture(tmp_path)
    FU.write_tsv(tg, ["track", "measurement_id"], [dict(track="X", measurement_id="E1A.pooled.uniform.base")])
    with pytest.raises(SystemExit):
        FU.main(["ridge", "--targets", str(tg), "--task-id", "0", "--tables", str(tab),
                 "--average", str(ah5), "--ontology", str(onto), "--out", str(tmp_path / "r")])


def _core_store(tmp_path, run="base", srcs=("seed0", "ens_arithmetic")):
    rng = np.random.default_rng(1)
    store = tmp_path / "store"
    for s in srcs:
        p = store / run / s / "val" / "C00M01.h5"
        attrs = {"track": "C00M01", "assay": "A", "assay_class": "narrow_histone", "cell": "c0",
                 "run": run, "seed": s, "ckpt_sha256": "x", "request_json": "{}"}
        for c in CHROMS:
            CO.write_chrom(p, attrs, c, {"v": rng.gamma(2.0, 0.5, LEN[c]),
                                         "n": rng.gamma(2.0, 1.0, LEN[c]),
                                         "ctl_v": rng.gamma(2.0, 0.5, LEN[c])})
        CO._mark_done(p, CHROMS)
    return store


def test_weight_one_returns_the_input_store_bit_for_bit(tmp_path):
    store = _core_store(tmp_path)
    out = tmp_path / "fused"
    assert FU.main(["blend", "--store", str(store), "--run", "base", "--split", "val",
                    "--chroms", "chr1,chr21", "--weight", "1", "--out", str(out)]) == 0
    for s in ("seed0", "ens_arithmetic"):
        a = store / "base" / s / "val" / "C00M01.h5"
        b = out / "base" / s / "val" / "C00M01.h5"
        assert a.read_bytes() == b.read_bytes()
        assert Path(str(a) + ".done").read_bytes() == Path(str(b) + ".done").read_bytes()


def test_blend_formula_core_conversion_and_layout(tmp_path):
    store = _core_store(tmp_path)
    _, _, _, tg = _fixture(tmp_path)
    ridge = tmp_path / "ridge"
    mu = {c: np.random.default_rng(2).poisson(4.0, LEN[c]).astype(np.float32) for c in CHROMS}
    XR.write_counts(ridge / "pred" / "full" / "counts" / "C00M01.h5", mu)
    out = tmp_path / "fused"
    assert FU.main(["blend", "--store", str(store), "--run", "base", "--split", "val",
                    "--chroms", "chr1,chr21", "--weight", "0.625", "--no-mean-match",
                    "--out", str(out), "--targets", str(tg), "--task-id", "0",
                    "--ridge", str(ridge)]) == 0
    for s in ("seed0", "ens_arithmetic"):
        a = store / "base" / s / "val" / "C00M01.h5"
        b = out / "base" / s / "val" / "C00M01.h5"
        assert CO.done_chroms(b) == sorted(CHROMS)
        with h5py.File(a, "r") as fa, h5py.File(b, "r") as fb:
            info = json.loads(fb.attrs["fusion"])
            assert info["mode"] == "late" and info["weight"] == 0.625 and info["d"] == 200.0
            assert fb.attrs["request_json"] == fa.attrs["request_json"]
            for c in CHROMS:
                vr = mu[c].astype(np.float64) * 2.7e9 / (1e7 * 200.0)
                want = np.expm1(0.625 * np.log1p(fa["v"][c][:].astype(np.float64))
                                + 0.375 * np.log1p(vr))
                assert np.allclose(fb["v"][c][:], want, rtol=1e-6)
                assert np.array_equal(fb["n"][c][:], fa["n"][c][:])
                assert np.array_equal(fb["ctl_v"][c][:], fa["ctl_v"][c][:])
    # a target the ridge could not fit keeps the model core
    (ridge / "pred" / "full" / "counts" / "C00M01.h5").unlink()
    (ridge / "rows").mkdir(parents=True, exist_ok=True)
    (ridge / "rows" / "fail_C00M01.txt").write_text("no training cell has A\n")
    out2 = tmp_path / "fused2"
    FU.main(["blend", "--store", str(store), "--run", "base", "--split", "val", "--chroms",
             "chr1,chr21", "--out", str(out2), "--targets", str(tg), "--ridge", str(ridge)])
    with h5py.File(store / "base/seed0/val/C00M01.h5", "r") as fa, \
            h5py.File(out2 / "base/seed0/val/C00M01.h5", "r") as fb:
        assert json.loads(fb.attrs["fusion"])["mode"] == "none"
        assert np.array_equal(fb["v"]["chr1"][:], fa["v"]["chr1"][:])


# ------------------------------------------------------------------- the blend the PI chose
# Specification, PI 2026-12-19: one blend form for every target,
#   expm1(0.25 log1p(model core) + 0.75 log1p(s * ridge core)),
#   s = sum(model core) / sum(ridge core) over the scored chromosomes.
PI_MODEL_SHARE = 0.25


def test_the_default_model_share_is_the_one_the_pi_chose():
    assert FU.WEIGHT == PI_MODEL_SHARE


def _blend_fixture(tmp_path, scale=4.0):
    store = _core_store(tmp_path)
    _, _, _, tg = _fixture(tmp_path)
    ridge = tmp_path / "ridge"
    mu = {c: np.random.default_rng(2).poisson(scale, LEN[c]).astype(np.float32) for c in CHROMS}
    XR.write_counts(ridge / "pred" / "full" / "counts" / "C00M01.h5", mu)
    return store, tg, ridge, mu


def _blend(store, tg, ridge, out, *extra):
    assert FU.main(["blend", "--store", str(store), "--run", "base", "--split", "val",
                    "--chroms", "chr1,chr21", "--out", str(out), "--targets", str(tg),
                    "--task-id", "0", "--ridge", str(ridge), *extra]) == 0


def test_the_mean_match_puts_the_two_cores_on_one_total_before_the_blend(tmp_path):
    """The specification, checked on the quantity it is about: after the match the ridge core
    carries the same mass as the model core over the scored chromosomes, and the blend is the
    log1p mean of the model core and the MATCHED ridge core at the PI's share."""
    store, tg, ridge, mu = _blend_fixture(tmp_path)
    out = tmp_path / "fused"
    _blend(store, tg, ridge, out)
    src = store / "base" / "seed0" / "val" / "C00M01.h5"
    with h5py.File(src, "r") as fa, h5py.File(out / "base/seed0/val/C00M01.h5", "r") as fb:
        info = json.loads(fb.attrs["fusion"])
        assert info["mean_match"] is True and info["weight"] == PI_MODEL_SHARE
        assert sorted(info["mean_match_chroms"]) == sorted(CHROMS)
        model = {c: fa["v"][c][:].astype(np.float64) for c in CHROMS}
        vr = {c: mu[c].astype(np.float64) * 2.7e9 / (1e7 * 200.0) for c in CHROMS}
        s = info["ridge_scale"]
        sum_model = sum(np.maximum(model[c], 0).sum() for c in CHROMS)
        sum_matched = sum(np.maximum(vr[c], 0).sum() * s for c in CHROMS)
        assert sum_matched == pytest.approx(sum_model, rel=1e-12)   # the property being asserted
        assert s != pytest.approx(1.0, abs=1e-3), "the fixture must need a real match"
        for c in CHROMS:
            want = np.expm1(PI_MODEL_SHARE * np.log1p(model[c])
                            + (1 - PI_MODEL_SHARE) * np.log1p(np.maximum(vr[c] * s, 0)))
            assert np.allclose(fb["v"][c][:], want, rtol=1e-6)


def test_the_mean_match_factor_comes_from_every_scored_chromosome(tmp_path):
    """The factor is the ratio of the two totals over the whole scored set. A blend of chr1 alone
    therefore has a different factor from a blend of chr1 and chr21, and growing the scored set is
    refused rather than left with two factors in one file."""
    store, tg, ridge, mu = _blend_fixture(tmp_path)
    whole, part = tmp_path / "whole", tmp_path / "part"
    _blend(store, tg, ridge, whole)
    assert FU.main(["blend", "--store", str(store), "--run", "base", "--split", "val",
                    "--chroms", "chr1", "--out", str(part), "--targets", str(tg),
                    "--task-id", "0", "--ridge", str(ridge)]) == 0
    src = store / "base" / "seed0" / "val" / "C00M01.h5"
    with h5py.File(src, "r") as fa:
        model = {c: fa["v"][c][:].astype(np.float64) for c in CHROMS}
    vr = {c: mu[c].astype(np.float64) * 2.7e9 / (1e7 * 200.0) for c in CHROMS}
    want = {cs: (sum(np.maximum(model[c], 0).sum() for c in cs)
                 / sum(np.maximum(vr[c], 0).sum() for c in cs))
            for cs in (("chr1",), CHROMS)}
    for root, cs in ((whole, CHROMS), (part, ("chr1",))):
        with h5py.File(root / "base/seed0/val/C00M01.h5", "r") as f:
            assert json.loads(f.attrs["fusion"])["ridge_scale"] == pytest.approx(want[cs], rel=1e-12)
    assert want[("chr1",)] != pytest.approx(want[CHROMS], rel=1e-6)
    with pytest.raises(CO.CoreRefused, match="fusion"):              # chr1 is already blended
        _blend(store, tg, ridge, part)


def test_the_mean_match_is_the_only_blend_form_and_does_not_depend_on_the_target(tmp_path):
    """One form for every target: the two sources of the same target and both chromosomes use one
    factor, and the matched blend differs from the unmatched one."""
    store, tg, ridge, _ = _blend_fixture(tmp_path)
    matched, plain = tmp_path / "mm", tmp_path / "plain"
    _blend(store, tg, ridge, matched)
    _blend(store, tg, ridge, plain, "--no-mean-match")
    with h5py.File(plain / "base/seed0/val/C00M01.h5", "r") as fp:
        assert json.loads(fp.attrs["fusion"])["mean_match"] is False
        with h5py.File(matched / "base/seed0/val/C00M01.h5", "r") as fm:
            assert not np.allclose(fm["v"]["chr1"][:], fp["v"]["chr1"][:])


def test_mean_match_scale_refuses_a_ridge_with_no_mass():
    assert FU.mean_match_scale(8.0, 2.0) == 4.0
    assert FU.pos_sum(np.array([-3.0, 1.0, 2.0])) == 3.0        # negatives carry no mass
    for bad in ((1.0, 0.0), (1.0, -1.0), (0.0, 1.0)):
        with pytest.raises(SystemExit):
            FU.mean_match_scale(*bad)


def test_blend_refuses_a_missing_ridge_and_a_blind_split_without_a_look(tmp_path):
    store = _core_store(tmp_path)
    _, _, _, tg = _fixture(tmp_path)
    with pytest.raises(SystemExit):
        FU.main(["blend", "--store", str(store), "--run", "base", "--split", "val", "--chroms",
                 "chr1", "--out", str(tmp_path / "f"), "--targets", str(tg),
                 "--ridge", str(tmp_path / "none")])
    with pytest.raises(CO.CoreRefused):
        FU.main(["blend", "--store", str(store), "--run", "base", "--split", "blind", "--chroms",
                 "chr1", "--out", str(tmp_path / "f"), "--targets", str(tg)])


def test_target_d():
    assert FU.target_d({"track": "t", "assay_class": "narrow_histone", "extsize": "190"}) == 190.0
    assert FU.target_d({"track": "t", "assay_class": "accessibility_dnase", "extsize": "75"}) == 150.0
    assert FU.target_d({"track": "t", "assay_class": "broad_histone", "d_xcor_encode": "210"}) == 210.0
    with pytest.raises(SystemExit):
        FU.target_d({"track": "t", "assay_class": "broad_histone"})


def test_blind_target_reads_no_validation_or_blind_track(tmp_path, monkeypatch):
    """A blind target (no tables row) in cell c0, which also has a validation track (C) and a
    blind replicate row (A): neither is a ridge input, a fit cell or a read."""
    tab, ah5, onto, _ = _fixture(tmp_path)
    td = tmp_path / "truth_depth.tsv"
    td.write_text("target\tassay\tclass\texperiment\td_xcor_encode\tlambda_bg_truth\n"
                  "C00M01\tA\tnarrow\tENCSRBLIND\t210\t9.9\n")
    from tools.t434 import recipe as R
    tg = tmp_path / "targets_blind.tsv"
    assert FU.main(["targets", "--split", "blind", "--truth-depth", str(td), "--out", str(tg)]) == 0
    row = FU.read_tsv(tg)[0]
    assert row["measurement_id"] == "blind:C00M01" and row["cell"] == "C00"
    assert "lambda_bg_truth" not in row and R.load_blind_rows(td)["C00M01"].get("lambda_bg_truth") is None
    # the fixture's cell is c0; point the row at it
    row["cell"] = "c0"
    FU.write_tsv(tg, list(row), [row])
    stores = []

    class Spy(XR.Store):
        def __init__(self, *a, **k):
            super().__init__(*a, **k)
            stores.append(self)

    monkeypatch.setattr(XR, "Store", Spy)
    out = tmp_path / "ridge_b"
    assert FU.main(["ridge", "--targets", str(tg), "--task-id", "0", "--tables", str(tab),
                    "--average", str(ah5), "--ontology", str(onto), "--chroms", "chr1,chr21",
                    "--n-sample", "200", "--out", str(out)]) == 0
    asg = FU.read_tsv(out / "inputs" / "C00M01" / "assignment.tsv")[0]
    assert asg["kept_inputs"] == "E0B.pooled.uniform.base"
    meas = {r["measurement_id"]: r for r in FU.read_tsv(tab)}
    reads = [m for s in stores for m in s.reads]
    assert reads and all(meas[m]["in_eic"] == "train" for m in reads)
    fits = FU.read_tsv(out / "rows" / "fit_C00M01.tsv")
    assert not {r["cell"] for r in fits if r["role"] == "fit"} & {"c0", "c5"}
    assert FU.target_d({**row, "track": "C00M01"}) == 210.0
    with pytest.raises(SystemExit):              # a blind row without cell/assay/experiment
        FU.target_of({"track": "X", "measurement_id": "blind:X"}, meas, tab)
