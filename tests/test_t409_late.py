"""t409 late fusion: the ontology reorder of xcell_regress's nearest lists, and the blend."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

_ROOT = Path(__file__).resolve().parents[1]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from tools.t409 import late as LT  # noqa: E402


class _Store:
    def cell(self, m):
        return m.split(".")[0]


def test_ontology_ranker_puts_close_cells_first():
    base = lambda store, q, cands, chrom=None: [("c1", 0.9), ("c2", 0.5), ("c3", 0.1), ("c4", None)]  # noqa: E731
    rank = LT.ontology_ranker({"c0": {"c3": 0.5, "c4": 0.8}}, base)
    got = [c for c, _ in rank(_Store(), {"H3K4me3": "c0.H3K4me3"}, ["c1", "c2", "c3", "c4"])]
    assert got == ["c4", "c3", "c1", "c2"]
    rank = LT.ontology_ranker({"c0": {"c3": 0.5, "c2": 0.5}}, base)
    got = [c for c, _ in rank(_Store(), {"a": "c0.a"}, [])]
    assert got == ["c2", "c3", "c1", "c4"]                 # ties keep the similarity order
    assert rank(_Store(), {}, []) == base(None, {}, [])    # no query: unchanged


def test_blend_is_the_geometric_type_mean():
    a = {"chr1": np.array([0.0, 3.0, 8.0], np.float32)}
    b = {"chr1": np.array([0.0, 15.0, 8.0], np.float32)}
    got = LT.blend(a, b, 0.5)["chr1"]
    assert np.allclose(got, [0.0, 7.0, 8.0])
    assert np.allclose(LT.blend(a, b, 1.0)["chr1"], a["chr1"])
    with pytest.raises(SystemExit):
        LT.blend(a, {"chr2": b["chr1"]}, 0.5)
    with pytest.raises(SystemExit):
        LT.blend(a, {"chr1": b["chr1"][:2]}, 0.5)


def test_depth_scales_read_the_validation_depth(tmp_path):
    ix = tmp_path / "tracks.tsv"
    ix.write_text("board\ttrack\tdepth_reads\nvalidation\tC1M1\t2e7\nblind\tC1M1\t1e7\n")
    assert LT.depth_scales(ix, 5e7) == {"C1M1": 2.5}


def test_predict_n_nearest_sets_the_regression_constant(monkeypatch):
    seen = {}
    monkeypatch.setattr(LT.XR, "N_NEAREST", 5)
    monkeypatch.setattr(LT.XR, "main", lambda argv: seen.update(k=LT.XR.N_NEAREST, argv=argv) or 0)
    assert LT.cmd_predict(["--n-nearest", "10", "--task", "3"]) == 0
    assert seen == {"k": 10, "argv": ["predict", "--task", "3"]}


def test_random_ranker_is_a_fixed_permutation():
    base = lambda store, q, cands, chrom=None: sorted((c, 1.0 - int(c[1:]) / 10) for c in cands)  # noqa: E731
    rank = LT.random_ranker(0, base)
    cands = [f"c{i}" for i in range(8)]
    a = rank(_Store(), {"x": "c9.x"}, cands)
    assert sorted(a) == sorted(base(None, {}, cands))           # same cells, same similarities
    assert a == rank(_Store(), {"x": "c9.x"}, cands[::-1])      # input order does not matter
    assert [c for c, _ in a] != cands                           # not the similarity order
    assert a != rank(_Store(), {"x": "c8.x"}, cands)            # another query, another order
