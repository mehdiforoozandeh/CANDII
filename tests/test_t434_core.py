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
        h0n, c0 = h["n/chr1"][:].astype(np.float64), h["ctl_v/chr1"][:]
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
            mem = json.loads(h.attrs["members"])
            assert [m["seed"] for m in mem["members"]] == [0, 1]
            assert mem["v_rule"] == rule and "spread" in mem["n_rule"]
            assert h.attrs["seed"] == f"ens_{rule}"
            na, nb = h0n, h1["n/chr1"][:].astype(np.float64)      # n: arithmetic, both rules
            assert np.allclose(h["n/chr1"][:], (na + nb) / 2, rtol=1e-6)
            ca, cb = c0.astype(np.float64), h1["ctl_v/chr1"][:].astype(np.float64)
            cw = (ca + cb) / 2 if rule == "arithmetic" else np.sqrt(ca * cb)
            assert np.allclose(h["ctl_v/chr1"][:], cw, rtol=1e-6)
    assert _predict(env, 1, "chr1,chr2") == 0
    assert CORE.main(["mean", "--store", str(env["store"]), "--run", "tiny_mm", "--seeds", "0,1",
                      "--split", "val", "--rule", "arithmetic"]) == 0
    e = CORE.store_dir(env["store"], "tiny_mm", "ens_arithmetic", "val") / "C02M16.h5"
    assert CORE.done_chroms(e) == ["chr1", "chr2"]


def test_request_is_own_four_columns_and_class_typical_rest(env):
    """Independent of core.request_values: the stored request C' equals the encoder's c_out of
    the target row on the four own columns and fair_protocol's class-typical value elsewhere."""
    from tools.t406 import fair_protocol as FP
    if not (CORE.store_dir(env["store"], "tiny_mm", 0, "val") / "C03M02.h5.done").is_file():
        assert _predict(env, 0, "chr1") == 0
    ds = OnionDataset(env["tables"], "val", env["cfg"], 0)
    typ, _ = FP.class_typical(env["tables"], None)
    by_track = {r["eic_track"]: r for r in ds.rows.values() if r["measurement_id"].endswith(".base")}
    n_other = 0
    for track in VAL_TRACKS:
        path = CORE.store_dir(env["store"], "tiny_mm", 0, "val") / f"{track}.h5"
        with h5py.File(path, "r") as h:
            req = json.loads(h.attrs["request_json"])
        row = ds.rows[req["measurement_id"]]
        assert row is by_track[track] or row["eic_track"] == track
        own = [float(x) for x in ds.encoder.c_out(row)]
        cls = typ[row["assay_class"]]
        for i, col in enumerate(C.META_COLUMNS):
            want = own[i] if col in CORE.OWN else float(cls[i])
            assert req["c_out"][col] == pytest.approx(want, abs=1e-12), (track, col)
            n_other += col not in CORE.OWN and abs(own[i] - float(cls[i])) > 1e-9
    assert n_other > 0                         # the override changed at least one column


def _git(repo, *a):
    import subprocess
    subprocess.run(["git", "-C", str(repo), *a], check=True, capture_output=True)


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
    from tools.t434 import prereg as PR
    origin, repo = tmp_path / "origin.git", tmp_path / "repo"
    _git(tmp_path, "init", "-q", "--bare", str(origin))
    _git(tmp_path, "init", "-q", "-b", PR.BRANCH, str(repo))
    _git(repo, "config", "user.email", "t@t"); _git(repo, "config", "user.name", "t")
    _git(repo, "remote", "add", "origin", str(origin))
    (repo / PR.PREREG_REL).parent.mkdir(parents=True)
    (repo / PR.PREREG_REL).write_text("".join(f"## {x}\n{PR.marker(x)}\n" for x in
                                              ("L1", "L2", "L3")))
    sha = "a" * 64
    rows = [{**dict.fromkeys(PR.COLS, ""), "look_id": x, "date_utc": "d", "board": "b",
             "entry": "e", "recipe_sha256": sha, "prereg_commit": "auto", "status": st}
            for x, st in (("L1", "registered"), ("L2", "registered"), ("L3", "submitted"))]
    PR.write_looks(repo, rows)
    _git(repo, "add", "-A"); _git(repo, "commit", "-q", "-m", "register")
    _git(repo, "push", "-q", "origin", PR.BRANCH)
    with pytest.raises(CORE.CoreRefused, match="gate has not opened"):
        CORE.check_look("L1", repo)
    rows[1]["gate_open_utc"] = rows[2]["gate_open_utc"] = "2026-12-13T00:00:00Z"
    PR.write_looks(repo, rows)
    with pytest.raises(CORE.CoreRefused, match="not on origin"):   # gate row not pushed yet
        CORE.check_look("L2", repo)
    _git(repo, "commit", "-q", "-am", "gate"); _git(repo, "push", "-q", "origin", PR.BRANCH)
    assert CORE.check_look("L2", repo)["look_id"] == "L2"
    with pytest.raises(CORE.CoreRefused, match="status submitted"):
        CORE.check_look("L3", repo)
    with pytest.raises(CORE.CoreRefused, match="not registered"):
        CORE.check_look("L9", repo)
