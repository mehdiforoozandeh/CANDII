"""Tests for the read-length crop emulation (t405, chunk C9; DESIGN.md section 4, crop row).

No network, no cluster. Small synthetic tagAligns and a small Umap-style BED; the pinned rule is
written out as literals here.
"""
from __future__ import annotations

import gzip
import sys
from pathlib import Path

import pytest

_ROOT = Path(__file__).resolve().parents[1]
for _p in (_ROOT / "tools",):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from epi4d import emulate  # noqa: E402

# chr1: unique on [100, 200) and [200, 260) (adjacent, merges to [100, 260)), and [400, 450).
# chr2: unique on [0, 1000).
UMAP = "chr1\t400\t450\nchr1\t100\t200\nchr1\t200\t260\nchr2\t0\t1000\n"


def _line(c, s, e, strand, name="N"):
    return f"{c}\t{s}\t{e}\t{name}\t1000\t{strand}\n"


def _write(path, lines, gz):
    data = "".join(lines).encode()
    if gz:
        with gzip.open(path, "wb") as f:
            f.write(data)
    else:
        Path(path).write_bytes(data)


def _read(path):
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as f:
        return f.read().splitlines(keepends=True)


@pytest.fixture
def umap(tmp_path):
    p = tmp_path / "k36.umap.bed.gz"
    _write(p, [UMAP], gz=True)
    return p


def test_load_umap_merges_adjacent_and_overlapping(tmp_path):
    p = tmp_path / "u.bed"
    p.write_text("chr1\t10\t20\nchr1\t15\t30\nchr1\t30\t40\nchr1\t50\t60\n")
    t = emulate.load_umap(p)
    assert t["chr1"][0].tolist() == [10, 50]
    assert t["chr1"][1].tolist() == [40, 60]


@pytest.mark.parametrize("gz", [True, False])
def test_single_end_rule(tmp_path, umap, gz):
    k = 36
    reads = [
        _line("chr1", 100, 176, "+", "a"),   # [100,136) inside -> kept, cropped to [100,136)
        _line("chr1", 230, 300, "+", "b"),   # [230,266) crosses 260 -> dropped
        _line("chr1", 150, 260, "-", "c"),   # minus: [224,260) inside (merged) -> kept
        _line("chr1", 300, 450, "-", "d"),   # minus: [414,450) inside -> kept, cropped
        _line("chr1", 380, 450, "+", "e"),   # [380,416) starts outside -> dropped
        _line("chr1", 100, 130, "+", "f"),   # shorter than k -> dropped
        _line("chrM", 0, 76, "+", "g"),      # chromosome not in the track -> dropped
        _line("chr2", 0, 36, "-", "h"),      # exactly k, minus [0,36) inside -> kept
        _line("chr1", 90, 166, "+", "i"),    # [90,126) starts before 100 -> dropped
    ]
    src = tmp_path / ("in.tagAlign" + (".gz" if gz else ""))
    out = tmp_path / ("out.tagAlign" + (".gz" if gz else ""))
    _write(src, reads, gz)
    r = emulate.crop(src, out, k, umap, paired_end=False)
    assert r == {"n_in": 9, "n_kept": 4}
    assert _read(out) == [
        _line("chr1", 100, 136, "+", "a"),
        _line("chr1", 224, 260, "-", "c"),
        _line("chr1", 414, 450, "-", "d"),
        _line("chr2", 0, 36, "-", "h"),
    ]


def test_five_prime_end_unchanged(tmp_path, umap):
    reads = [_line("chr2", 10, 110, "+"), _line("chr2", 500, 600, "-")]
    src, out = tmp_path / "in.tagAlign", tmp_path / "out.tagAlign"
    _write(src, reads, False)
    emulate.crop(src, out, 50, umap, paired_end=False)
    got = [l.split("\t") for l in _read(out)]
    assert (int(got[0][1]), int(got[0][2])) == (10, 60)    # plus: 5' = start
    assert (int(got[1][1]), int(got[1][2])) == (550, 600)  # minus: 5' = end - 1


def test_paired_end_keeps_fragment_only_when_both_mates_kept(tmp_path, umap):
    reads = [
        _line("chr1", 100, 150, "+", "f1"), _line("chr1", 200, 250, "-", "f1"),  # both kept
        _line("chr1", 100, 150, "+", "f2"), _line("chr1", 300, 350, "-", "f2"),  # mate 2 dropped
        _line("chr1", 500, 550, "+", "f3"), _line("chr1", 220, 260, "-", "f3"),  # mate 1 dropped
        _line("chr2", 0, 40, "-", "f4"), _line("chr2", 10, 60, "+", "f4"),       # both kept
    ]
    src, out = tmp_path / "in.tagAlign.gz", tmp_path / "out.tagAlign.gz"
    _write(src, reads, True)
    r = emulate.crop(src, out, 36, umap, paired_end=True)
    assert r == {"n_in": 8, "n_kept": 4}
    names = [l.split("\t")[3] for l in _read(out)]
    assert names == ["f1", "f1", "f4", "f4"]


def test_paired_end_odd_lines_fails(tmp_path, umap):
    src, out = tmp_path / "in.tagAlign", tmp_path / "out.tagAlign"
    _write(src, [_line("chr2", 0, 40, "+")] * 3, False)
    with pytest.raises(ValueError, match="odd"):
        emulate.crop(src, out, 36, umap, paired_end=True)


def test_chunk_boundaries_do_not_change_result(tmp_path, umap, monkeypatch):
    import random
    rng = random.Random(0)
    reads = []
    for i in range(400):
        c = rng.choice(["chr1", "chr2", "chrX"])
        s = rng.randrange(0, 900)
        reads.append(_line(c, s, s + rng.randrange(20, 120), rng.choice("+-"), f"r{i // 2}"))
    src = tmp_path / "in.tagAlign.gz"
    _write(src, reads, True)
    outs = {}
    for cs in (2, 10, 1_000_000):
        monkeypatch.setattr(emulate, "CHUNKSIZE", cs)
        for pe in (False, True):
            o = tmp_path / f"out_{cs}_{pe}.tagAlign.gz"
            r = emulate.crop(src, o, 36, umap, paired_end=pe)
            outs.setdefault(pe, set()).add((r["n_in"], r["n_kept"], o.read_bytes()))
    assert len(outs[False]) == 1 and len(outs[True]) == 1
    (n_se,) = {x[1] for x in outs[False]}
    (n_pe,) = {x[1] for x in outs[True]}
    assert 0 < n_pe <= n_se < 400


def test_output_bytes_are_deterministic(tmp_path, umap):
    src = tmp_path / "in.tagAlign.gz"
    _write(src, [_line("chr2", 0, 40, "+")], True)
    a, b = tmp_path / "a.tagAlign.gz", tmp_path / "b.tagAlign.gz"
    emulate.crop(src, a, 36, umap, paired_end=False)
    emulate.crop(src, b, 36, umap, paired_end=False)
    assert a.read_bytes() == b.read_bytes()


def test_empty_input(tmp_path, umap):
    src, out = tmp_path / "in.tagAlign.gz", tmp_path / "out.tagAlign.gz"
    _write(src, [], True)
    assert emulate.crop(src, out, 36, umap, paired_end=False) == {"n_in": 0, "n_kept": 0}
    assert _read(out) == []


def test_bad_strand_fails(tmp_path, umap):
    src, out = tmp_path / "in.tagAlign", tmp_path / "out.tagAlign"
    _write(src, [_line("chr2", 0, 40, ".")], False)
    with pytest.raises(ValueError, match="strand"):
        emulate.crop(src, out, 36, umap, paired_end=False)


def test_main_prints_counts(tmp_path, umap, capsys):
    src, out = tmp_path / "in.tagAlign", tmp_path / "out.tagAlign"
    _write(src, [_line("chr2", 0, 60, "+"), _line("chr1", 0, 60, "+")], False)
    rc = emulate.main(["--k", "50", "--umap", str(umap), "--in", str(src), "--out", str(out)])
    assert rc == 0
    assert '"n_in": 2' in capsys.readouterr().out
    assert len(_read(out)) == 1
