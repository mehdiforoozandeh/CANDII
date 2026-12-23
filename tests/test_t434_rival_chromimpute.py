"""t434 C13: ChromImpute on the ICC position panel (competitors/chromimpute/icc/icc.py).

Held here: (1) the compendium reads training libraries only, so no validation value on a scored
region enters the jar's input; (2) every region is its own declared chromosome of region_bins x 25
bp, scored regions first; (3) Apply's one-file output comes back as the store's (mu, mu_fit) at
the target's depth; (4) the jar is called with its defaults only; (5) the probe projection.
"""
from __future__ import annotations

import gzip
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("chromimpute_icc",
                                              ROOT / "competitors/chromimpute/icc/icc.py")
I = importlib.util.module_from_spec(spec)
sys.modules["chromimpute_icc"] = I          # the forked bedgraph writers unpickle by module name
spec.loader.exec_module(I)

RB = 40
REGIONS = [("chr1", 1030), ("chr1", 9000), ("chr2", 555)]
FIT = [("chr1", 20017)]
VAL_SENTINEL = 7777.0
TARGETS = ["V_C02_H3K27ac", "V_C01_chipseq-control"]


class _DS:
    """4 training libraries over 2 cells, and validation libraries (the targets) whose counts are
    a sentinel everywhere."""

    def __init__(self, leak=False):
        self.rows, self.train_base, self.reads = {}, {}, []
        for i, (cell, assay) in enumerate([("C01", "H3K27ac"), ("C01", "H3K4me3"),
                                           ("C02", "H3K4me3"), ("", "chipseq-control")]):
            m = f"T{i}"
            self.rows[m] = {"in_eic": "train", "cell": cell, "assay": assay, "depth": 20.0 + i}
            self.train_base[(cell, assay)] = m
        for cell, assay in [("C02", "H3K27ac"), ("C01", "chipseq-control")]:
            m = f"V_{cell}_{assay}"
            self.rows[m] = {"in_eic": "val", "cell": cell, "assay": assay, "depth": 22.5}
        if leak:
            self.train_base[("C02", "H3K27ac")] = "V_C02_H3K27ac"

    def read(self, m, c, s, n, which="counts"):
        self.reads.append(m)
        if self.rows[m]["in_eic"] != "train":
            return np.full(n, VAL_SENTINEL)
        k = int(m[1:])
        return (np.arange(s, s + n) % 7 + k).astype(np.float64)


class _Scorer:
    def __init__(self, evalset, leak=False):
        self.ds = _DS(leak)
        self.regions, self.fit_regions, self.rb = list(REGIONS), list(FIT), RB
        self.fit_on = "fit_regions"
        self.evalset_path = Path(evalset)
        self.tables_sha256 = "t" * 64

    def _encoder_depth(self, row):
        return np.array([row["depth"], 0.0])

    def _row(self, m):
        return self.ds.rows[m]


@pytest.fixture
def ev(tmp_path):
    p = tmp_path / "evalset.json"
    p.write_text(json.dumps({"regions": REGIONS}), encoding="utf-8")
    return p


def _prepare(tmp_path, ev, monkeypatch, leak=False, workers=1):
    sc = _Scorer(ev, leak)
    monkeypatch.setattr(I, "_scorer", lambda run, evalset: sc)
    monkeypatch.setattr(I, "_item_targets", lambda sc_: sorted(TARGETS))
    W = tmp_path / "work"
    assert I.prepare(["--run", str(tmp_path), "--evalset", str(ev), "--work", str(W),
                      "--workers", str(workers)]) == 0
    return sc, W


def _bedgraph(path):
    out = {}
    with gzip.open(path, "rt") as fh:
        for ln in fh:
            c, a, b, v = ln.split("\t")
            out.setdefault(c, []).append((int(a), int(b), float(v)))
    return out


def _expand(ivals, rb):
    x = np.full(rb, np.nan)
    for a, b, v in ivals:
        x[a // 25:b // 25] = v
    return x


def test_prepare_reads_no_validation_library(tmp_path, ev, monkeypatch):
    sc, W = _prepare(tmp_path, ev, monkeypatch)
    assert sc.ds.reads and all(sc.ds.rows[m]["in_eic"] == "train" for m in sc.ds.reads)
    doc = json.loads((W / "panel.json").read_text())
    assert doc["split_of_every_column"] == "train" and doc["n_columns"] == 4
    ii = (W / "input" / "inputinfofile.txt").read_text().splitlines()
    assert sorted(ln.split("\t")[0] + "/" + ln.split("\t")[1] for ln in ii) == sorted(
        ["C01/H3K27ac", "C01/H3K4me3", "C02/H3K4me3", "NOCELL/chipseq-control"])
    for f in (W / "input" / "signal").iterdir():
        for iv in _bedgraph(f).values():
            assert max(v for *_, v in iv) < 50          # no sentinel at any rescaling


def test_prepare_refuses_a_validation_column(tmp_path, ev, monkeypatch):
    with pytest.raises(I.FairnessError):
        _prepare(tmp_path, ev, monkeypatch, leak=True)


def test_compendium_refuses_an_item_target_column():
    ds = _DS()
    ds.rows["T0"]["in_eic"] = "train"
    with pytest.raises(I.FairnessError):
        I.compendium(ds.train_base, ds.rows, ["T0"])


@pytest.mark.parametrize("workers", [1, 2])
def test_grid_values_and_depth_rescale(tmp_path, ev, monkeypatch, workers):
    sc, W = _prepare(tmp_path, ev, monkeypatch, workers=workers)
    doc = json.loads((W / "panel.json").read_text())
    regs = REGIONS + FIT
    ci = (W / "input" / "chrominfo.txt").read_text().splitlines()
    L = RB + 2 * I.PAD
    assert ci == [f"r{i:03d}\t{L * 25}" for i in range(len(regs))]
    assert doc["pad_bins"] == I.PAD
    assert doc["ref_depth"] == pytest.approx(np.median([2.0 ** d for d in (20, 21, 22, 23)]))
    for c, x, m, d in doc["columns"]:
        bg = _bedgraph(W / "input" / "signal" / I.signal_file(I.sample_name(c), x))
        assert sorted(bg) == [f"r{i:03d}" for i in range(len(regs))]
        for r, (chrom, s) in enumerate(regs):
            want = np.round(sc.ds.read(m, chrom, s - I.PAD, L) * doc["ref_depth"] / d, 4)
            np.testing.assert_allclose(_expand(bg[f"r{r:03d}"], L), want, atol=1e-4)
    tg = I.read_targets(W)
    assert [(t, s, m) for t, s, m, _ in tg] == [("V_C01_chipseq-control", "C01", "chipseq-control"),
                                                ("V_C02_H3K27ac", "C02", "H3K27ac")]
    assert tg[1][3] == pytest.approx(2.0 ** 22.5)


def test_read_padded_zero_fills_left_of_the_chromosome_start():
    calls = []

    def read(m, c, s, n):
        calls.append((s, n))
        return np.arange(s, s + n, dtype=float) + 1
    x = I.read_padded(read, "T0", "chr1", 100, 50, pad=400)
    assert x.shape == (850,) and calls == [(0, 550)]
    assert not x[:300].any() and x[300] == 1 and x[-1] == 550
    y = I.read_padded(read, "T0", "chr1", 1000, 50, pad=400)
    np.testing.assert_array_equal(y, np.arange(600, 1450) + 1)


def test_prepare_refuses_a_target_without_a_compendium_mark(tmp_path, ev, monkeypatch):
    sc = _Scorer(ev)
    sc.ds.rows["V_C02_H9"] = {"in_eic": "val", "cell": "C02", "assay": "H9", "depth": 21.0}
    monkeypatch.setattr(I, "_scorer", lambda run, evalset: sc)
    monkeypatch.setattr(I, "_item_targets", lambda sc_: ["V_C02_H9"])
    with pytest.raises(ValueError, match="no compendium track"):
        I.prepare(["--run", str(tmp_path), "--evalset", str(ev), "--work", str(tmp_path / "w")])


def _onefile(path, values):
    with gzip.open(path, "wt") as fh:
        fh.write("track type=wiggle_0 name=x_imputed\n")
        for r, v in enumerate(values):
            fh.write(f"fixedStep chrom=r{r:03d} start=1 step=25 span=25\n")
            fh.write("".join(f"{x:.2f}\n" for x in v))


def test_collect_writes_the_rival_store_input(tmp_path, ev, monkeypatch):
    _, W = _prepare(tmp_path, ev, monkeypatch)
    doc = json.loads((W / "panel.json").read_text())
    (W / "OUTPUTIMPUTEDIR").mkdir()
    rng = np.random.default_rng(0)
    vals = {}
    for t, *_ in I.read_targets(W):
        vals[t] = np.round(rng.uniform(-1, 5, (len(REGIONS) + len(FIT), RB + 2 * I.PAD)), 2)
        _onefile(W / "OUTPUTIMPUTEDIR" / f"{t}.wig.gz", vals[t])
    pred = tmp_path / "pred"
    assert I.collect(["--work", str(W), "--out", str(pred)]) == 0
    for t, s, m, d in I.read_targets(W):
        z = np.load(pred / f"{t}.npz")
        assert z["mu"].shape == (3, RB) and z["mu_fit"].shape == (1, RB) and str(z["assay"]) == m
        want = np.maximum(vals[t][:, I.PAD:I.PAD + RB], 0) * d / doc["ref_depth"]
        np.testing.assert_allclose(z["mu"], want[:3], rtol=1e-5)
        np.testing.assert_allclose(z["mu_fit"], want[3:], rtol=1e-5)
    assert json.loads((pred / "PREDICT.json").read_text())["n_targets"] == 2


def test_parse_onefile_refuses_a_short_block():
    lines = ["fixedStep chrom=r000 start=1 step=25 span=25"] + ["1.0"] * (RB - 1) + \
            ["fixedStep chrom=r001 start=1 step=25 span=25"] + ["1.0"] * RB
    with pytest.raises(ValueError, match="expected"):
        I.parse_onefile(lines, 2, RB)
    with pytest.raises(ValueError, match="no prediction"):
        I.parse_onefile(lines[RB:], 2, RB)


def test_the_jar_gets_its_defaults_only(tmp_path):
    W = tmp_path
    t = ("V_C02_H3K27ac", "C02", "H3K27ac", 1.0)
    allowed = {"-m", "-printonefile", "-o"}       # what to process, and the output's name
    for st, it in [("convert", "H3K27ac"), ("dist", "H3K27ac"), ("gtd", "H3K27ac"),
                   ("train", t), ("apply", t)]:
        a = I.java_args(st, it, W)
        assert {x for x in a if x.startswith("-")} <= allowed
        # one grid for every stage: the position panel, chrominfo.txt
        assert not any("train.txt" in x for x in a)
    ap = I.java_args("apply", t, W)
    assert ap[:4] == ["Apply", "-printonefile", "-o", "V_C02_H3K27ac.wig"] and ap[-2:] == ["C02",
                                                                                         "H3K27ac"]
    assert I.stage_items("gtd", ["a", "b", "c"], [t, ("x", "C01", "H3K27ac", 1.0)]) == ["H3K27ac"]


def test_probe_target_and_projection(tmp_path, ev, monkeypatch):
    _, W = _prepare(tmp_path, ev, monkeypatch)
    t = I.probe_target(W)
    # both targets' assays have one compendium track (chipseq-control: NOCELL; H3K27ac: C01), so
    # the tie goes to the smaller target id
    assert t == ("V_C01_chipseq-control", "C01", "chipseq-control", pytest.approx(2.0 ** 22.5))
    timing = [("convert", "H3K27ac", 10.0, 0), ("gtd", "H3K27ac", 100.0, 0),
              ("train", "V_C02_H3K27ac", 50.0, 0), ("apply", "V_C02_H3K27ac", 200.0, 0),
              ("apply", "V_C02_H3K27ac", 999.0, 1)]
    p = I.projection(timing, n_gtd_marks=21, n_targets=45, probe_target="V_C02_H3K27ac",
                     probe_mark="H3K27ac", cpus=16)
    # gtd 20 items: 2 rounds x 100 s; train 44: 3 x 50 s; apply 44: 3 x 200 s -> 950 s wall;
    # 16 x 950 x 1.3 = 19,760 CPU-s = 5.49 CPU-h
    assert p["rest_cpu_h"] == pytest.approx(5.49) and p["apply_s"] == 200.0
    # items < cpus: G = 5 (4 gtd items), N = 3 (2 train, 2 apply) on 16 CPUs: one round each,
    # 100 + 50 + 200 = 350 s wall; 16 x 350 x 1.3 = 7,280 CPU-s = 2.02 CPU-h (not 0.48 summed)
    assert I.rest_cpu_h(100.0, 50.0, 200.0, 5, 3, 16) == pytest.approx(2.02)
    pj = tmp_path / "probe.json"
    pj.write_text(json.dumps({"gtd_s": 100.0, "train_s": 50.0, "apply_s": 200.0,
                              "n_gtd_marks": 5, "n_targets": 3}))
    assert I.project(["--probe-json", str(pj), "--cpus", "16"]) == 0
    with pytest.raises(ValueError):
        I.projection(timing[:2], 21, 45, "V_C02_H3K27ac", "H3K27ac")
