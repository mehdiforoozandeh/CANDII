"""t434 C2: the head's core output (tools/minicandi/mm_head.py, plan I1) and the core store
(tools/t434/core.py, plan I2) on synthetic tables with a tiny random Max-head model."""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest
import torch

ROOT = Path(__file__).resolve().parents[1]
for p in (ROOT, ROOT / "tools"):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

from minicandi import contract as C  # noqa: E402
from minicandi import mm_head as MM  # noqa: E402
from minicandi import registry as R  # noqa: E402
from minicandi.dataset import OnionDataset, tables_sha256  # noqa: E402
from minicandi.rungs import unet as U  # noqa: E402
from minicandi.synth import make_synthetic_tables  # noqa: E402
from onion_eval import evalset as E  # noqa: E402
from tools.t434 import core as CORE  # noqa: E402

L = 64
VAL_TRACKS = ("C01M22", "C02M16", "C03M02")      # H3K4me3, H3K27ac (ChIP-seq), DNase-seq


@pytest.fixture(scope="module")
def env(tmp_path_factory):
    root = tmp_path_factory.mktemp("t434core")
    t = make_synthetic_tables(root)
    val = root / "eval" / "synth" / "evalset.json"
    E.build(t, val, n_regions=1, n_fit_regions=1, region_bins=256)
    rows = list(csv.DictReader(open(t / "measurements.tsv", encoding="utf-8"), delimiter="\t"))
    table = root / "mm_tracks.tsv"
    table.write_text("measurement_id\textsize\tremoval_reads\n" + "".join(
        f"{r['measurement_id']}\t{150 + 10 * (i % 4)}\t{1e7 * (1 + i % 3)}\n"
        for i, r in enumerate(rows)))
    cfg = json.loads((ROOT / "tools/minicandi/configs/rung4/base.json").read_text())
    cfg.update(context_bins=L, param_budget=1.5e5, batch_size=4,
               model_file="tools/minicandi/mm_head.py", mm_track_table=str(table))
    runs = {}
    for seed in (0, 1):
        torch.manual_seed(seed)
        m = R.build_model(cfg)
        run = root / "runs" / "tiny_mm" / f"seed{seed}"
        run.mkdir(parents=True)
        torch.save({"state_dict": m.state_dict(), "config": cfg, "param_count": m.param_count(),
                    "windows_seen": 0, "tables_sha256": tables_sha256(t), "git_sha": "test"},
                   run / "ckpt.pt")
        runs[seed] = run
    targets = root / "targets.tsv"
    targets.write_text("track\n" + "".join(f"{x}\n" for x in VAL_TRACKS))
    batch = OnionDataset(t, "train", cfg, 0).batch(4, np.random.default_rng(0))
    return {"root": root, "tables": t, "val": val, "cfg": cfg, "runs": runs,
            "targets": targets, "batch": batch, "store": root / "store"}


def _predict(env, seed, chroms, **kw):
    argv = ["predict", "--kit", str(ROOT), "--run", str(env["runs"][seed]),
            "--tables", str(env["tables"]), "--evalset", str(env["val"]), "--split",
            kw.pop("split", "val"), "--targets", str(env["targets"]), "--chroms", chroms,
            "--out", str(env["store"]), "--stride-bins", "32"]
    for k, v in kw.items():
        argv += [f"--{k.replace('_', '-')}"] + ([] if v is True else [str(v)])
    return CORE.main(argv)


# ---------------------------------------------------------------------------- head (I1)
def test_mu_n_and_state_dict_unchanged_and_core_identity(env):
    cfg, batch = env["cfg"], env["batch"]
    torch.manual_seed(0)
    mm = R.build_model(cfg)
    plain_cfg = {k: v for k, v in cfg.items() if not k.startswith("mm_") and k != "model_file"}
    torch.manual_seed(0)
    plain = R.build_model(plain_cfg)
    assert list(mm.state_dict()) == list(plain.state_dict())
    mm.eval()
    with torch.no_grad():
        out = mm(batch)
        base = U.Model.forward(mm, batch)                      # the head before t434, by hand
        d, active, nd = mm.track_params(batch, base["mu"].device)
        mu0 = base["mu"].double() * (d / mm.mm_ref_extsize)[:, None, :]
        mu_ref, n_ref = MM.render_nb(mu0, base["n"], active, nd, d, mm.mm_dist, mm.mm_size_rule)
    assert torch.equal(out["mu"], mu_ref.to(base["mu"].dtype))
    assert torch.equal(out["n"], n_ref.to(base["n"].dtype))
    assert torch.equal(out["n_core"], base["n"].clamp(MM.N_MIN, MM.N_MAX))
    tags = torch.exp2(batch["c_out"][..., 0].double())
    assert C.META_COLUMNS[0] == "log2_depth"
    want = out["core"].double() * (tags * d)[:, None, :] / MM.G_BP
    sel = (~active)[:, None, :].expand_as(want) & (mu0 > MM.MU_MIN) & (mu0 < MM.MU_MAX)
    assert sel.sum() > 100 and (~active).any() and active.any()
    rel = ((out["mu"].double() - want).abs() / out["mu"].double())[sel]
    assert float(rel.max()) < 1e-6


# ---------------------------------------------------------------------------- store (I2)
def test_predict_mean_round_trip_and_more_chroms(env, capsys):
    for seed in (0, 1):
        assert _predict(env, seed, "chr1") == 0
    d0 = CORE.store_dir(env["store"], "tiny_mm", 0, "val")
    f = d0 / "C02M16.h5"
    assert CORE.done_chroms(f) == ["chr1"]
    with h5py.File(f, "r") as h:
        assert set(h) == {"v", "n", "ctl_v"} and list(h["v"]) == ["chr1"]
        v1 = h["v/chr1"][:]
        assert h["v/chr1"].dtype == np.float32 and np.isfinite(v1).all() and (v1 > 0).all()
        assert h.attrs["run"] == "tiny_mm" and int(h.attrs["seed"]) == 0
        assert len(h.attrs["ckpt_sha256"]) == 64
        req = json.loads(h.attrs["request_json"])
        assert set(req["own"]) == {"log2_depth", "run_type_pe", "read_length", "dedup_on"}
    with h5py.File(d0 / "C03M02.h5", "r") as h:
        assert "ctl_v" not in h                              # DNase-seq: no control core
    capsys.readouterr()
    assert _predict(env, 0, "chr1,chr2") == 0                 # more chromosomes
    logs = capsys.readouterr().out
    assert " chr2:" in logs and " chr1:" not in logs
    assert CORE.done_chroms(f) == ["chr1", "chr2"]
    with h5py.File(f, "r") as h:
        assert np.array_equal(h["v/chr1"][:], v1) and "chr2" in h["n"]
    capsys.readouterr()
    assert _predict(env, 0, "chr1,chr2") == 0
    assert "skip: C02M16" in capsys.readouterr().out

    for rule in ("arithmetic", "geometric"):
        assert CORE.main(["mean", "--store", str(env["store"]), "--run", "tiny_mm",
                          "--seeds", "0,1", "--split", "val", "--rule", rule]) == 0
        e = CORE.store_dir(env["store"], "tiny_mm", f"ens_{rule}", "val") / "C02M16.h5"
        assert CORE.done_chroms(e) == ["chr1"]                # seed 1 holds chr1 only
        with h5py.File(e, "r") as h, \
                h5py.File(CORE.store_dir(env["store"], "tiny_mm", 1, "val") / "C02M16.h5") as h1:
            a, b = v1.astype(np.float64), h1["v/chr1"][:].astype(np.float64)
            want = (a + b) / 2 if rule == "arithmetic" else np.sqrt(a * b)
            assert np.allclose(h["v/chr1"][:], want, rtol=1e-6)
            assert [m["seed"] for m in json.loads(h.attrs["members"])] == [0, 1]
            assert "ctl_v" in h and h.attrs["seed"] == f"ens_{rule}"
    assert _predict(env, 1, "chr1,chr2") == 0
    assert CORE.main(["mean", "--store", str(env["store"]), "--run", "tiny_mm", "--seeds", "0,1",
                      "--split", "val", "--rule", "arithmetic"]) == 0
    e = CORE.store_dir(env["store"], "tiny_mm", "ens_arithmetic", "val") / "C02M16.h5"
    assert CORE.done_chroms(e) == ["chr1", "chr2"]


def test_store_core_matches_a_direct_forward(env):
    """The first window's stored core equals the model's own core at the request C'."""
    if not (CORE.store_dir(env["store"], "tiny_mm", 0, "val") / "C03M02.h5.done").is_file():
        assert _predict(env, 0, "chr1") == 0
    P = CORE.core_predictor(None)(env["runs"][0], env["tables"], env["val"], out=env["root"] / "x",
                                  stride_bins=32, log=lambda *a: None)
    job = next(j for j in P.jobs if j["track"] == "C03M02")
    values, fed = CORE.request_values(P, P.ds.rows[job["target"]], env["tables"], None)
    v, n, ctl = P.predict_core(job, "chr1", values, False)
    with h5py.File(CORE.store_dir(env["store"], "tiny_mm", 0, "val") / "C03M02.h5", "r") as h:
        assert np.array_equal(h["v/chr1"][:], v.astype(np.float32)) and ctl is None
        assert json.loads(h.attrs["request_json"])["c_out"]["log2_depth"] == fed[0]


def test_blind_refused_without_flags_freeze_and_look(env, tmp_path, monkeypatch, capsys):
    def boom(*a, **k):
        raise AssertionError("a refused blind job built the predictor")
    monkeypatch.setattr(CORE, "core_predictor", boom)
    assert _predict(env, 0, "chr1", split="blind") == 2
    assert _predict(env, 0, "chr1", split="blind", allow_blind=True) == 2
    fz = tmp_path / "FREEZE.md"
    fz.write_text(f"- {env['runs'][0]}\n")
    assert _predict(env, 0, "chr1", split="blind", allow_blind=True, freeze=fz) == 2
    assert _predict(env, 0, "chr1", split="blind", allow_blind=True, freeze=fz,
                    look="nope") == 2
    err = capsys.readouterr().err
    assert err.count("refused:") == 4 and "--allow-blind" in err and "--look" in err
    repo = tmp_path / "repo"
    lt = repo / CORE.LOOKS_REL
    lt.parent.mkdir(parents=True)
    cols = ["look_id", "date_utc", "board", "entry", "recipe_sha256", "prereg_commit", "job_ids",
            "result_path", "status", "gate_open_utc"]
    rows = [["L1", "d", "b", "e", "s", "c", "", "", "registered", ""],
            ["L2", "d", "b", "e", "s", "c", "", "", "registered", "2026-12-13T00:00:00Z"]]
    lt.write_text("\n".join("\t".join(r) for r in [cols] + rows) + "\n")
    with pytest.raises(CORE.CoreRefused, match="gate has not opened"):
        CORE.check_look("L1", repo)
    assert CORE.check_look("L2", repo)["look_id"] == "L2"
