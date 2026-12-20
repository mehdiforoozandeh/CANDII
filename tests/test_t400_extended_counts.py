"""t400: the extended (ENCODE/MACS2) counts, against an independent base-pair pileup.

The reference is written here from the MACS2 rule (FWTrack position start(+)/end(-), fragment
[pos+shift, pos+shift+extsize) on + and [pos-shift-extsize, pos-shift) on -, start clipped at 0),
evaluated base by base and sampled at each bin's centre base 25 i + 12.
"""
from __future__ import annotations

import gzip
import json
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[1]
# not REPO / "tools" / "onion_eval": its ladder.py shadows the tools/t118 `ladder` package
for _p in (REPO / "tools", REPO / "tools" / "t112"):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

RES = 25
SIZES = {"chr1": 2010, "chr2": 700}


def _write_tagalign(path: Path, reads) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as fh:
        for chrom, s, e, strand in reads:
            fh.write(f"{chrom}\t{s}\t{e}\tN\t1000\t{strand}\n")
    return path


def _pileup_bp(reads, sizes, shift, size):
    """{chrom: int per base} of the MACS2 rule, base by base (no difference arrays)."""
    out = {c: np.zeros(sizes[c] + 400, np.int64) for c in sizes}
    for chrom, s, e, strand in reads:
        if chrom not in sizes:
            continue
        if strand == "+":
            a, b = s + shift, s + shift + size
        else:
            a, b = e - shift - size, e - shift
        a = max(a, 0)
        for x in range(a, b):
            if x < out[chrom].size:
                out[chrom][x] += 1
    return out


def _expected(reads, sizes, shift, size):
    bp = _pileup_bp(reads, sizes, shift, size)
    return {c: bp[c][np.arange(sizes[c] // RES) * RES + RES // 2] for c in sizes}


def _random_reads(rng, n, sizes, lo=20, hi=101):
    reads = []
    chroms = list(sizes) + ["chrM"]
    for _ in range(n):
        c = chroms[rng.integers(len(chroms))]
        L = sizes.get(c, 500)
        rl = int(rng.integers(lo, hi))
        s = int(rng.integers(0, max(1, L - 5)))
        reads.append((c, s, min(s + rl, L), "+" if rng.random() < 0.5 else "-"))
    return reads


@pytest.mark.parametrize("shift,size", [(0, 180), (0, 37), (-75, 150), (0, 25), (0, 1)])
def test_extended_equals_base_pair_pileup_at_bin_centres(tmp_path, shift, size):
    from onion_data import read_starts as RS
    rng = np.random.default_rng(size + 1000 * abs(shift))
    reads = _random_reads(rng, 600, SIZES)
    # edge cases: reads at 0, at the chromosome end, minus reads whose fragment starts below 0
    reads += [("chr1", 0, 36, "+"), ("chr1", 0, 36, "-"), ("chr1", 1974, 2010, "-"),
              ("chr1", 1974, 2010, "+"), ("chr2", 10, 46, "-"), ("chr2", 690, 700, "+")]
    ta = _write_tagalign(tmp_path / "a.tagAlign.gz", reads)
    got = RS.scan([ta], SIZES, reach=8, ext=(shift, size))["extended"]
    exp = _expected(reads, SIZES, shift, size)
    for c in SIZES:
        assert got[c].dtype == np.uint32
        np.testing.assert_array_equal(got[c].astype(np.int64), exp[c])


def test_scan_without_ext_is_unchanged(tmp_path):
    from onion_data import read_starts as RS
    reads = _random_reads(np.random.default_rng(3), 300, SIZES)
    ta = _write_tagalign(tmp_path / "a.tagAlign.gz", reads)
    a = RS.scan([ta], SIZES)
    b = RS.scan([ta], SIZES, ext=(0, 200))
    assert "extended" not in a
    for c in SIZES:
        np.testing.assert_array_equal(a["overlap"][c], b["overlap"][c])
        np.testing.assert_array_equal(a["starts"][c], b["starts"][c])


def test_extended_total_is_reads_times_bins_covered(tmp_path):
    """A read far from both ends with extsize 200 covers exactly 8 bin centres."""
    from onion_data import read_starts as RS
    reads = [("chr1", 500 + i, 536 + i, "+" if i % 2 else "-") for i in range(50)]
    ta = _write_tagalign(tmp_path / "a.tagAlign.gz", reads)
    got = RS.scan([ta], SIZES, ext=(0, 200))["extended"]
    assert int(got["chr1"].sum()) == 50 * 8


def _measurement(tmp_path, reads1, reads2, sizes=SIZES, mid="E1.pooled.uniform.base"):
    """An eic_v1_2 measurement dir (overlap counts) and its two half tagAligns."""
    from onion_data import read_starts as RS
    from onion_data import align_views as AV
    mdir = tmp_path / "meas" / mid
    mdir.mkdir(parents=True)
    t1 = _write_tagalign(tmp_path / "work" / "pr1.tagAlign.gz", reads1)
    t2 = _write_tagalign(tmp_path / "work" / "pr2.tagAlign.gz", reads2)
    o1 = RS.scan([t1], sizes)["overlap"]
    o2 = RS.scan([t2], sizes)["overlap"]
    for name, arr in (("pr1.h5", o1), ("pr2.h5", o2),
                      ("counts.h5", {c: o1[c] + o2[c] for c in sizes})):
        AV.write_h5(mdir / name, arr, {"schema": 1, "measurement_id": mid, "resolution": 25,
                                        "counting_rule": "overlap", "depth_reads": 1}, np.uint32)
    (mdir / "provenance.json").write_text(json.dumps(
        {"halves": {"pr1": {"tagalign": [str(t1)]}, "pr2": {"tagalign": [str(t2)]}},
         "lines_per_fragment": 1}))
    return mdir


def _ext_table(path, mid, cls="narrow_histone", shift=0, size=180):
    path.write_text("measurement_id\texperiment\tassay\tassay_class\tunit\tarm\tshift\textsize\t"
                    "source\tdetail\n"
                    f"{mid}\tE1\tH3K4me3\t{cls}\tpooled\tbase\t{shift}\t{size}\txcor\tx\n")
    return path


def test_run_writes_the_store_gates_and_verifies(tmp_path):
    from onion_data import extended_counts as EC
    rng = np.random.default_rng(7)
    r1, r2 = _random_reads(rng, 400, SIZES), _random_reads(rng, 400, SIZES)
    mid = "E1.pooled.uniform.base"
    mdir = _measurement(tmp_path, r1, r2)
    ext = _ext_table(tmp_path / "ext.tsv", mid)
    out = tmp_path / "store"
    assert EC.run(mid, mdir.parent, ext, None, out) == 0
    with h5py.File(out / mid / "pr1.h5", "r") as f:
        assert f.attrs["counting_rule"] == EC.EXT_RULE
        assert int(f.attrs["ext_extsize"]) == 180
        exp = _expected(r1, SIZES, 0, 180)
        for c in SIZES:
            np.testing.assert_array_equal(np.asarray(f[c], np.int64), exp[c])
    prov = json.loads((out / mid / "provenance.json").read_text())
    assert prov["gate_passed"] is True
    assert EC.verify(out / mid) == 0


def test_run_fails_the_overlap_gate_on_another_read_set(tmp_path):
    from onion_data import extended_counts as EC
    rng = np.random.default_rng(8)
    r1, r2 = _random_reads(rng, 200, SIZES), _random_reads(rng, 200, SIZES)
    mid = "E1.pooled.uniform.base"
    mdir = _measurement(tmp_path, r1, r2)
    # the half tagAligns change after the reference was written
    _write_tagalign(tmp_path / "work" / "pr2.tagAlign.gz", r2[:-5])
    ext = _ext_table(tmp_path / "ext.tsv", mid)
    assert EC.run(mid, mdir.parent, ext, None, tmp_path / "store") == 1


def _bdg_from(reads, sizes, shift, size, path):
    bp = _pileup_bp(reads, sizes, shift, size)
    with open(path, "w") as f:
        f.write('track type=bedGraph name="x"\n')
        for c in sizes:
            v = bp[c][: sizes[c]]
            i = 0
            while i < v.size:
                j = i
                while j < v.size and v[j] == v[i]:
                    j += 1
                if v[i]:
                    f.write(f"{c}\t{i}\t{j}\t{v[i]:.5f}\n")
                i = j
    return bp


def test_macs2gate_passes_on_the_matching_pileup_and_fails_on_another(tmp_path):
    from onion_data import extended_counts as EC
    rng = np.random.default_rng(9)
    r1, r2 = _random_reads(rng, 300, SIZES), _random_reads(rng, 300, SIZES)
    mid = "E1.pooled.uniform.base"
    mdir = _measurement(tmp_path, r1, r2)
    ext = _ext_table(tmp_path / "ext.tsv", mid, cls="accessibility_dnase", shift=-75, size=150)
    out = tmp_path / "store"
    assert EC.run(mid, mdir.parent, ext, None, out) == 0
    bp = _bdg_from(r1 + r2, SIZES, -75, 150, tmp_path / "x_treat_pileup.bdg")
    assert EC.macs2gate(out / mid / "counts.h5", tmp_path / "x_treat_pileup.bdg",
                        tmp_path / "g.json") == 0
    g = json.loads((tmp_path / "g.json").read_text())
    n = sum(s // RES for s in SIZES.values())
    assert g["n_bins"] == n and g["n_differing_centre"] == 0
    exp_mean = sum(float(bp[c][: (SIZES[c] // RES) * RES].sum()) / RES for c in SIZES)
    assert g["sum_bin_mean"] == pytest.approx(exp_mean)
    _bdg_from(r1, SIZES, -75, 150, tmp_path / "y.bdg")
    assert EC.macs2gate(out / mid / "counts.h5", tmp_path / "y.bdg") == 1


def test_fraglen_rules(tmp_path):
    from onion_data import extended_counts as EC
    cols = ["measurement_id", "experiment", "assay", "assay_class", "unit", "layer",
            "control_measurement_id", "frag_len"]
    rows = [
        ["A.pooled.uniform.base", "A", "H3K4me3", "narrow_histone", "pooled", "uniform", "C.pooled.uniform.base", ""],
        ["A.br2.uniform.base", "A", "H3K4me3", "narrow_histone", "br2", "uniform", "C.pooled.uniform.base", "201"],
        ["A.pooled.uniform.depth0.125", "A", "H3K4me3", "narrow_histone", "pooled", "uniform", "C.pooled.uniform.base", ""],
        ["A.pooled.uniform.crop36", "A", "H3K4me3", "narrow_histone", "pooled", "uniform", "C.pooled.uniform.base", ""],
        ["B.pooled.uniform.base", "B", "H3K4me3", "narrow_histone", "pooled", "uniform", "C.pooled.uniform.base", ""],
        ["T.pooled.testbed.base", "T", "H3K27me3", "broad_histone", "pooled", "testbed", "", "215"],
        ["N.pooled.uniform.base", "N", "H3K4me3", "narrow_histone", "pooled", "uniform", "", ""],
        ["C.pooled.uniform.base", "C", "chipseq-control", "control", "pooled", "uniform", "", ""],
        ["C.pooled.uniform.mapq0", "C", "chipseq-control", "control", "pooled", "uniform", "", ""],
        ["D.pooled.uniform.base", "D", "chipseq-control", "control", "pooled", "uniform", "", ""],
        ["S.pooled.uniform.base", "S", "DNase-seq", "accessibility_dnase", "pooled", "uniform", "", ""],
    ]
    tab = tmp_path / "tables"
    tab.mkdir()
    (tab / "measurements.tsv").write_text("\t".join(cols) + "\n"
                                          + "".join("\t".join(r) + "\n" for r in rows))
    x = tmp_path / "x" / "onion" / "work"
    for exp, arm, reps in (("A", "base", (190, 211)), ("A", "crop36", (150,))):
        d = x / exp / arm
        d.mkdir(parents=True)
        for i, v in enumerate(reps, 1):
            (d / f"rep{i}.xcor.qc").write_text(f"f.ta\t1\t{v},300\t0.2\t1\t0.1\t1\t0.1\t1.1\t1.2\t1\n")
    side = tmp_path / "side.tsv"
    side.write_text("measurement_id\tfrag_len_estimated\testimate_kind\tquality_tag\n"
                    "B.pooled.uniform.base\t240\treplicate_mean\t1\n")
    got = {r["measurement_id"]: r for r in EC.fraglen_rows(tab, tmp_path / "x", side)}
    assert (got["A.pooled.uniform.base"]["extsize"], got["A.pooled.uniform.base"]["source"]) == (200, "xcor")
    assert got["A.br2.uniform.base"]["extsize"] == 211
    assert got["A.pooled.uniform.depth0.125"]["extsize"] == 200
    assert got["A.pooled.uniform.crop36"]["extsize"] == 150
    assert (got["B.pooled.uniform.base"]["extsize"], got["B.pooled.uniform.base"]["source"]) == (240, "side_table")
    assert (got["T.pooled.testbed.base"]["extsize"], got["T.pooled.testbed.base"]["source"]) == (215, "table")
    assert (got["N.pooled.uniform.base"]["extsize"], got["N.pooled.uniform.base"]["source"]) == (220, "assay_median")
    assert (got["C.pooled.uniform.base"]["extsize"], got["C.pooled.uniform.base"]["source"]) == (220, "control_mean")
    assert got["C.pooled.uniform.mapq0"]["extsize"] == 220
    assert got["D.pooled.uniform.base"]["source"] == "assay_median"
    s = got["S.pooled.uniform.base"]
    assert (s["shift"], s["extsize"]) == (-75, 150)


def test_fraglen_of_a_replicate_follows_its_pipeline_replicate(tmp_path):
    """ENCSR442DGE has biological replicates 1 and 3; its run numbers them rep1 and rep2. br3 must
    take rep2's fragment length (220, ENCODE's published value), not fall through to the side
    table (115) as eic_v1_3 did. With arm.json the run's own record decides."""
    from onion_data import extended_counts as EC
    cols = ["measurement_id", "experiment", "assay", "assay_class", "unit", "layer",
            "control_measurement_id", "frag_len"]
    rows = [[f"G.{u}.uniform.base", "G", "H3K79me1", "broad_histone", u, "uniform", "", ""]
            for u in ("br1", "br3", "pooled")]
    rows += [[f"H.{u}.uniform.base", "H", "H3K79me1", "broad_histone", u, "uniform", "", ""]
             for u in ("br2", "br3")]
    tab = tmp_path / "tables"
    tab.mkdir()
    (tab / "measurements.tsv").write_text("\t".join(cols) + "\n"
                                          + "".join("\t".join(r) + "\n" for r in rows))
    x = tmp_path / "x" / "onion" / "work"
    for exp, reps in (("G", (115, 220)), ("H", (130, 170))):
        d = x / exp / "base"
        d.mkdir(parents=True)
        for i, v in enumerate(reps, 1):
            (d / f"rep{i}.xcor.qc").write_text(f"f.ta\t1\t{v},300\t0.2\t1\t0.1\t1\t0.1\t1.1\t1.2\t1\n")
    # H: arm.json says rep1 is replicate 3 and rep2 is replicate 2 (the record beats the rank)
    (x / "H" / "base" / "arm.json").write_text(json.dumps(
        {"reps": [{"rep": 1, "bio_rep": 3}, {"rep": 2, "bio_rep": 2}]}))
    got = {r["measurement_id"]: r for r in EC.fraglen_rows(tab, tmp_path / "x")}
    assert (got["G.br1.uniform.base"]["extsize"], got["G.br3.uniform.base"]["extsize"]) == (115, 220)
    assert got["G.br3.uniform.base"]["detail"] == "base/rep2"
    assert got["G.pooled.uniform.base"]["extsize"] == 168
    assert (got["H.br2.uniform.base"]["extsize"], got["H.br3.uniform.base"]["extsize"]) == (170, 130)


def test_fraglen_of_a_fetched_alignment_is_the_published_value(tmp_path):
    """PI ruling 2026-12-20: a run staged from ENCODE's alignment (ENCSR539TKY: published xcor
    210 and 260) uses ENCODE's published fragment length, even when our own xcor file exists."""
    from onion_data import extended_counts as EC
    cols = ["measurement_id", "experiment", "assay", "assay_class", "unit", "layer",
            "control_measurement_id", "frag_len"]
    rows = [[f"P.{u}.uniform.{a}", "P", "H3K4me3", "narrow_histone", u, "uniform", "", ""]
            for u, a in (("br1", "base"), ("br2", "base"), ("pooled", "base"),
                         ("pooled", "depth0.50"))]
    tab = tmp_path / "tables"
    tab.mkdir()
    (tab / "measurements.tsv").write_text("\t".join(cols) + "\n"
                                          + "".join("\t".join(r) + "\n" for r in rows))
    d = tmp_path / "x" / "onion" / "work" / "P" / "base"
    d.mkdir(parents=True)
    (d / "rep1.xcor.qc").write_text("f.ta\t1\t999,300\t0.2\t1\t0.1\t1\t0.1\t1.1\t1.2\t1\n")
    (d / "arm.json").write_text(json.dumps({"reps": [
        {"rep": 1, "bio_rep": 1, "published_qc": {"frag_len": "210"}},
        {"rep": 2, "bio_rep": 2, "published_qc": {"frag_len": "260"}}]}))
    got = {r["measurement_id"]: r for r in EC.fraglen_rows(tab, tmp_path / "x")}
    assert got["P.br1.uniform.base"]["extsize"] == 210
    assert got["P.br2.uniform.base"]["extsize"] == 260
    assert got["P.pooled.uniform.base"]["extsize"] == 235
    assert got["P.pooled.uniform.depth0.50"]["extsize"] == 235
    assert got["P.pooled.uniform.base"]["source"] == "published"
