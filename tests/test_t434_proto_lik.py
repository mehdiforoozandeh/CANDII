"""t434 next/proto_lik: the proxy tool equals the board scorer on the same eval set."""
from __future__ import annotations

import json
import math
import sys
import types
from pathlib import Path

import h5py
import numpy as np
import pytest
import torch

REPO = Path(__file__).resolve().parents[1]
for p in (REPO, REPO / "tools"):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

from minicandi.contract import MiniCandi  # noqa: E402
from minicandi.dataset import tables_sha256  # noqa: E402
from minicandi.synth import make_synthetic_tables  # noqa: E402
from onion_eval import evalset as E  # noqa: E402
from onion_eval import score as S  # noqa: E402
from tools.t434 import proto_lik as PL  # noqa: E402

VAL = ((0, "H3K4me3"), (1, "H3K4me3"), (2, "H3K4me3"), (3, "H3K27ac"), (4, "H3K27ac"),
       (5, "H3K27ac"), (6, "H3K27me3"), (7, "chipseq-control"))
CFG = {"context_bins": 128, "batch_size": 4}


class Smooth(MiniCandi):
    """mu follows the summed input counts of the window (so it varies along the genome)."""

    def __init__(self):
        super().__init__()
        self.rate = torch.nn.Parameter(torch.full((36,), 3.0), requires_grad=False)

    def forward(self, b):
        x = b["x_counts"].float().sum(-1, keepdim=True)
        mu = (2.0 ** b["c_out"][..., 0] / 2 ** 24 * self.rate)[:, None, :] * (0.5 + x / (1 + x.mean()))
        mu = mu.clamp_min(1e-3).contiguous()
        return {"n": torch.full_like(mu, 5.0), "mu": mu}


def test_sharing_factor_limits():
    assert PL.sharing_factor(1, 6.0) == 1.0
    assert PL.sharing_factor(8, 1.0) == 1.0
    assert abs(PL.sharing_factor(4000, 6.0) - 6.0) < 0.02
    assert PL.sharing_factor(8, 6.0) < PL.sharing_factor(32, 6.0) < 6.0
    lo, hi = PL.sharing_factor(32, 6.0), PL.sharing_factor(32, 7.0)
    assert lo < PL.sharing_factor(32, 6.5) < hi
    # brute force: Poisson read starts, each read covers 6 bins; the variance of an 8-bin block sum
    rng = np.random.default_rng(0)
    starts = rng.poisson(0.5, size=(40000, 8 + 5))
    cover = np.array([min(s + 6, 8 + 5) - max(s, 5) for s in range(8 + 5)]).clip(0)
    tot = starts @ cover
    assert abs(tot.var() / tot.mean() / PL.sharing_factor(8, 6.0) - 1) < 0.03


def test_widen_bin_gives_the_stated_variance():
    mu, n = np.array([0.5, 3.0, 40.0]), np.array([2.0, 5.0, 9.0])
    n2 = PL.widen_bin(n, mu, 6.0)
    assert np.allclose(mu + mu * mu / n2, 6.0 * mu + mu * mu / n)


@pytest.fixture(scope="module")
def scored(tmp_path_factory):
    root = tmp_path_factory.mktemp("pl")
    t = make_synthetic_tables(root, n_cells=9, val_tracks=VAL, blind_tracks=())
    sp = root / "eval" / "strata" / "masks.h5"
    sp.parent.mkdir(parents=True)
    sizes = json.loads((root / "genome" / "chrom_sizes.json").read_text())
    with h5py.File(sp, "w") as f:
        rng = np.random.default_rng(1)
        hi, lo = f.create_group("high"), f.create_group("low")
        for c, bp in sizes.items():
            m = rng.random(bp // 25) < 0.3
            hi.create_dataset(c, data=m)
            lo.create_dataset(c, data=~m)
    base = root / "eval" / "synth" / "evalset.json"
    E.build(t, base, strata=sp, n_regions=3, n_fit_regions=1, region_bins=256, seed=0)
    proxy = base.with_name("proxy.json")
    assert PL.main(["evalset", "--base", str(base), "--chroms", "all", "--out", str(proxy)]) == 0
    for f in ("scorable.tsv", "non_scorable_assays.tsv"):
        assert (base.parent / f).is_file()
    ref = S.score(proxy, root / "ref", model=Smooth(), config=dict(CFG), n_boot=10,
                  guardrail_windows=8, log=lambda *a: None, run_tables_sha256=tables_sha256(t))
    run = root / "run" / "seed0"
    run.mkdir(parents=True)
    torch.save({"tables_sha256": tables_sha256(t)}, run / "ckpt.pt")
    fake = types.ModuleType("minicandi.registry")
    fake.load_run = lambda d: (Smooth(), dict(CFG))
    old = sys.modules.get("minicandi.registry")
    sys.modules["minicandi.registry"] = fake
    try:
        assert PL.main(["dump", "--run", str(run), "--evalset", str(proxy),
                        "--out", str(root / "dump.npz")]) == 0
    finally:
        if old is None:
            sys.modules.pop("minicandi.registry", None)
        else:
            sys.modules["minicandi.registry"] = old
    assert PL.main(["eval", "--dump", str(root / "dump.npz"), "--out", str(root / "eval.json"),
                    "--blocks", "8"]) == 0
    return {"root": root, "ref": ref, "ev": json.loads(proxy.read_text()),
            "got": json.loads((root / "eval.json").read_text())}


def test_proxy_evalset_has_no_pairs(scored):
    ev = scored["ev"]
    assert not ev["correction_pairs"] and not ev["replicate_pairs"] and not ev["control_targets"]
    assert {t["regime"] for t in ev["imputation_targets"]} == {PL.REGIME}


def test_eval_equals_the_scorer(scored):
    ref, got = scored["ref"], scored["got"]
    n_cmp = 0
    for k in PL.MACRO_KEYS:
        blk = ref[k]
        blk = blk.get("counts_log1p", blk)
        for assay, want in blk["per_assay"].items():
            have = got["per_assay"][assay][k]
            if want is None:
                continue
            assert have is not None and math.isclose(have, want, rel_tol=1e-9, abs_tol=1e-12), (k, assay)
            n_cmp += 1
        if blk["macro"] is not None:
            assert math.isclose(got["macro"][k]["value"], blk["macro"], rel_tol=1e-9, abs_tol=1e-12), k
    assert n_cmp >= 10
    h1 = ref["specific_variance_recovered_above_noise"]["counts_log1p"]["per_target"]
    for tid, r in h1.items():
        for f in ("E_sp", "V_sp", "N"):
            if r[f] is None:                       # an assay with one cell has no shared part
                assert got["per_target"][tid][f] is None or f == "N"
                continue
            assert math.isclose(got["per_target"][tid][f], r[f], rel_tol=1e-9, abs_tol=1e-12)
            n_cmp += 1
    assert n_cmp >= 25


def test_widen_needs_a_fragment_length(scored):
    root = scored["root"]
    with pytest.raises(SystemExit):
        PL.main(["eval", "--dump", str(root / "dump.npz"), "--out", str(root / "eval_c.json"),
                 "--blocks", "8", "--widen", "bin"])


def test_blocks_are_reported(scored):
    b = scored["got"]["blocks"]
    assert set(b) == {"8/indep", "8/sharing", "8/sharing_comono"}
    assert all(0 <= v["pit_deviation"] <= 0.5 for v in b.values())
    # no fragment length in a model without the track table: the sharing factor is 1
    assert b["8/indep"]["pred_var_over_sq_err"] == b["8/sharing"]["pred_var_over_sq_err"]


def test_floor_is_two_sd():
    assert math.isclose(PL.floor_of([1.0, 3.0]), 2.0 * math.sqrt(2.0))
    with pytest.raises(ValueError):
        PL.floor_of([1.0])


def test_combine_of_identical_dumps_keeps_the_prediction(scored):
    root = scored["root"]
    d = str(root / "dump.npz")
    assert PL.main(["combine", "--dumps", f"{d},{d}", "--out", str(root / "ens.npz")]) == 0
    a, b = np.load(d), np.load(root / "ens.npz")
    assert set(a.files) == set(b.files)
    assert np.allclose(a["mu/0"], b["mu/0"]) and np.allclose(a["n/0"], b["n/0"], rtol=1e-5)
    assert np.array_equal(a["y/0"], b["y/0"])
