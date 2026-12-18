"""Task t434, strength-targets lead: the dataset key `target_strength_draw`
(tools/minicandi/dataset.py) and its stats table (tools/t434/strength_stats.py), on synthetic
tables.

Requirements checked: (1) with the key absent or null the training and validation batches are
bit-identical to dataset.py at BASE_SHA, and val mode ignores the key; (2) only imputation
targets that are not the control are changed, every input and every correction or same-view
target is untouched, and the identity covariates of C' stay those of the real library; (3) a
downward draw keeps the expected total and lowers the contrast, an upward draw is a thinning of
the pr2 half (never above it) and C' states half the depth times the kept share; (4) draws are
clipped to the limit and reproducible; (5) bad values and a missing stats row raise;
(6) train.check_config_keys accepts the key."""
from __future__ import annotations

import hashlib
import importlib.util
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

_ROOT = Path(__file__).resolve().parents[1]
if str(_ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(_ROOT / "tools"))

from minicandi import contract as C  # noqa: E402
from minicandi import dataset as D  # noqa: E402
from minicandi import synth  # noqa: E402
from minicandi import train as T  # noqa: E402
from t434 import strength_stats as SS  # noqa: E402

L = 64
BASE_SHA = "f3b1efa0"             # the tree before the key
REF_CONFIGS = {"plain": {"context_bins": L, "batch_size": 4},
               "halves_average": {"context_bins": L, "batch_size": 4, "train_halves": "pairs",
                                  "average_input": True},
               "two_step": {"context_bins": L, "batch_size": 4, "two_step": True,
                            "base_depth": "fixed", "qc_on_input": True}}
SD = {"accessibility": 0.6, "broad_active": 0.6, "repressive": 0.6, "sharp_active": 0.6}


@pytest.fixture(scope="module")
def tables(tmp_path_factory) -> Path:
    td = synth.make_synthetic_tables(tmp_path_factory.mktemp("onion_strength"))
    synth.make_evalset(td, n_regions=2, region_bins=4 * L)
    return td


@pytest.fixture(scope="module")
def stats(tables, tmp_path_factory) -> Path:
    d = tmp_path_factory.mktemp("strength_stats")
    mask = tables.parent.parent / "genome" / "mask.h5"
    for i in range(2):
        SS.main(["rows", "--tables", str(tables), "--mask", str(mask), "--out", str(d),
                 "--task", str(i), "--n-tasks", "2", "--chroms", "chr1,chr2"])
    out = d / "stats.tsv"
    lines = ["# roles_read=train", "# control_rate_mean=1.0", "\t".join(D.STRENGTH_STATS_COLUMNS)]
    for p in sorted(d.glob("part_*.tsv")):
        lines += p.read_text().splitlines()[1:]
    out.write_text("\n".join(lines) + "\n")
    return out


def _cfg(stats, **kw):
    return {"context_bins": L, "batch_size": 4, "train_halves": "pairs", "average_input": True,
            "target_strength_draw": {"sd_log2": SD, "stats": str(stats), **kw}}


@pytest.fixture(scope="module")
def before(tmp_path_factory):
    src = subprocess.run(["git", "-C", str(_ROOT), "show", f"{BASE_SHA}:tools/minicandi/dataset.py"],
                         capture_output=True, text=True)
    if src.returncode != 0:
        pytest.skip(f"git show {BASE_SHA} failed: {src.stderr.strip()}")
    p = tmp_path_factory.mktemp("before") / "dataset_before_strength.py"
    p.write_text(src.stdout)
    spec = importlib.util.spec_from_file_location("dataset_before_strength", p)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _digest(batches) -> str:
    h = hashlib.sha256()
    for b in batches:
        for k in sorted(b):
            h.update(k.encode())
            if k == "meta":
                h.update(json.dumps(b[k], sort_keys=True).encode())
            else:
                t = b[k].contiguous()
                h.update(str(t.dtype).encode() + str(tuple(t.shape)).encode())
                h.update(t.numpy().tobytes())
    return h.hexdigest()


def _train_digest(mod, tables, cfg, n=40) -> str:
    it = iter(mod.OnionDataset(tables, "train", cfg, seed=3))
    return _digest(next(it) for _ in range(n))


def _eval_digest(mod, tables, cfg) -> str:
    return _digest(mod.OnionDataset(tables, "val", dict(cfg, region_bins=4 * L), seed=3))


def _windows(tables, cfg, n=150, seed=0):
    ds = D.OnionDataset(tables, "train", cfg, seed)
    rng = np.random.default_rng([seed, 1])
    out = []
    for _ in range(n):
        plan = ds.plan(rng)
        out.append((plan, ds.materialize(plan, rng)))
    return ds, out


@pytest.mark.parametrize("name", sorted(REF_CONFIGS))
def test_default_is_bit_identical_to_the_tree_before(tables, before, name):
    cfg = REF_CONFIGS[name]
    old = _train_digest(before, tables, cfg)
    assert _train_digest(D, tables, cfg) == old
    assert _train_digest(D, tables, dict(cfg, target_strength_draw=None)) == old
    assert _eval_digest(D, tables, cfg) == _eval_digest(before, tables, cfg)


def test_validation_batches_ignore_the_key(tables, before):
    cfg = REF_CONFIGS["halves_average"]
    on = dict(cfg, target_strength_draw={"sd_log2": SD, "stats": "/no/such/file.tsv"})
    assert _eval_digest(D, tables, on) == _eval_digest(before, tables, cfg)


def test_only_imputation_targets_change_and_identity_stays(tables, stats):
    cfg = _cfg(stats)
    ds, wins = _windows(tables, cfg)
    off = dict(cfg)
    del off["target_strength_draw"]
    ds0, wins0 = _windows(tables, off)
    cat = [i for i, c in enumerate(C.META_COLUMNS) if c.endswith("_id")]
    n_down = n_up = 0
    for (plan, w), (plan0, w0) in zip(wins, wins0):
        # the sampler's stream differs after the first draw, so compare against direct reads
        meta = w["meta"]
        chrom, s0 = meta["chrom"], meta["start_bin"]
        y, kind = w["y_counts"].numpy(), w["y_kind"].numpy()
        draws = meta["strength_draw"]
        assert set(draws) == {a for a, _i, _o, k in plan["entries"]
                              if k == C.KIND_IMPUTE and a != C.CONTROL}
        for a, v_in, v_out, k in plan["entries"]:
            t = C.TRACK_INDEX[a]
            r = ds.rows[v_out]
            assert kind[t] == k
            if a not in draws:
                f = "counts" if k == C.KIND_IMPUTE else "pr2"
                assert np.array_equal(y[:, t], ds.read(v_out, chrom, s0, L, f))
                assert np.allclose(w["c_out"][t].numpy(),
                                   ds.encoder.c_out(r, 1.0 if k == C.KIND_IMPUTE else 0.5))
                continue
            u = draws[a]
            assert abs(u) <= 1.0
            c_real = ds.encoder.c_out(r)
            assert np.array_equal(w["c_out"][t].numpy()[cat], c_real[cat])
            assert np.array_equal(w["c_out"][t].numpy()[1:], c_real[1:])
            if u < 0:
                n_down += 1
                assert np.allclose(w["c_out"][t].numpy(), c_real)
            elif u > 0:
                n_up += 1
                pr2 = ds.read(v_out, chrom, s0, L, "pr2")
                assert (y[:, t] <= pr2).all()
                e = 0.3 * u
                want = np.log2(float(r["depth_reads"]) * 0.5
                               * D.strength_kept_share(ds.strength["rows"][v_out], e))
                assert abs(float(w["c_out"][t, C.LOG2_DEPTH_COL]) - want) < 1e-4
            if v_in is not None:
                raise AssertionError("a drawn target has an input")
        for a, v_in, _o, k in plan["entries"]:           # inputs are never changed
            if v_in is not None:
                t = C.TRACK_INDEX[a]
                src = ds.read(v_in, chrom, s0, L, "pr1")
                assert np.array_equal(w["x_counts"][:, t].numpy(),
                                      np.where(w["x_bin_mask"][:, t].numpy(), 0, src))
    assert n_down > 20 and n_up > 20


def test_transforms_move_the_contrast_and_keep_the_total():
    rng = np.random.default_rng(0)
    n = 40000
    rate = np.full(n, 0.5)
    rate[::200] = 0.0
    for s in range(0, n, 2000):
        rate[s:s + 80] = 10.0
    peak = rate == 10.0
    pr1, pr2 = rng.poisson(rate / 2), rng.poisson(rate / 2)
    y = pr1 + pr2

    def contrast(x):
        return np.log2(x[peak].mean() / x[~peak].mean())
    weak = D.strength_weaker(y, 0.5, np.full(n, y.mean()), rng)
    assert abs(weak.sum() / y.sum() - 1.0) < 0.02
    assert contrast(weak) < contrast(y) - 0.5
    m1 = float(pr1.mean())
    q99 = float(np.quantile(D.boxcar_mean(pr1, 40)[::40], 0.99))
    keep = D.strength_keep_prob(pr1, q99, m1, 0.3, 40)
    assert keep.max() <= 1.0 and keep.min() > 0.0
    strong = D.strength_stronger(pr2, keep, rng)
    assert (strong <= pr2).all()
    assert contrast(strong) > contrast(pr2) + 0.5
    assert np.array_equal(D.strength_stronger(pr2, np.ones(n), rng), pr2)
    assert np.allclose(D.boxcar_mean(np.arange(10.0), 1), np.arange(10.0))
    assert np.allclose(D.boxcar_mean(np.ones(100), 40), 1.0)


def test_kept_share_matches_the_stats_table(tables, stats):
    _, rows = D.read_strength_stats(stats)
    row = next(iter(rows.values()))
    assert D.strength_kept_share(row, 0.0) == 1.0
    for e in D.STRENGTH_E_GRID:
        assert abs(D.strength_kept_share(row, e) - row[f"kept_e{e:g}"]) < 1e-9
    assert 0.0 < row["kept_e0.3"] <= row["kept_e0.2"] <= row["kept_e0.1"] <= 1.0
    assert D.strength_kept_share(row, 0.05) == pytest.approx((1.0 + row["kept_e0.1"]) / 2)


def test_draws_are_reproducible_and_zero_sd_changes_no_count(tables, stats):
    cfg = _cfg(stats)
    assert _train_digest(D, tables, cfg, 10) == _train_digest(D, tables, cfg, 10)
    zero = _cfg(stats)
    zero["target_strength_draw"]["sd_log2"] = {k: 0.0 for k in SD}
    ds, wins = _windows(tables, zero, 40)
    for plan, w in wins:
        for a, _i, v_out, k in plan["entries"]:
            if k == C.KIND_IMPUTE:
                t = C.TRACK_INDEX[a]
                assert np.array_equal(w["y_counts"][:, t].numpy(),
                                      ds.read(v_out, w["meta"]["chrom"], w["meta"]["start_bin"], L))


def test_limit_clips_the_draw(tables, stats):
    cfg = _cfg(stats, limit_log2=0.25)
    cfg["target_strength_draw"]["sd_log2"] = {k: 3.0 for k in SD}
    _, wins = _windows(tables, cfg, 40)
    us = [u for _, w in wins for u in w["meta"]["strength_draw"].values()]
    assert us and max(abs(u) for u in us) == pytest.approx(0.25)


def test_bad_values_raise(tables, stats, tmp_path):
    base = {"context_bins": L, "batch_size": 4}
    for bad in ("on", {"sd_log2": SD}, {"sd_log2": {"sharp_active": 0.5}, "stats": str(stats)},
                {"sd_log2": SD, "stats": str(stats), "spread": 1.0},
                {"sd_log2": SD, "stats": str(stats), "limit_log2": 0.0}):
        with pytest.raises(ValueError):
            D.OnionDataset(tables, "train", dict(base, target_strength_draw=bad))
    short = tmp_path / "short.tsv"
    short.write_text("\n".join(stats.read_text().splitlines()[:5]) + "\n")
    with pytest.raises(ValueError, match="lacks"):
        D.OnionDataset(tables, "train", dict(base, target_strength_draw={"sd_log2": SD,
                                                                         "stats": str(short)}))


def test_config_key_is_known():
    T.check_config_keys({"target_strength_draw": {"sd_log2": SD, "stats": "x"}})
