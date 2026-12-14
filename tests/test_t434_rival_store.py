"""t434 C10 (plan I9): the rival store adapter, on synthetic tables.

Pins: a store built from a known NB (rival means + one size per assay) reads back through
`PredictionStore` exactly and is scored by the metric phase, with the rival's correction equal to
depth-only scaling (gap closed 0); the dispersion fit reads only the fit_regions of validation
libraries and recovers a planted NB size; the Average is the scorer's position average."""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np
import pytest
import torch

REPO = Path(__file__).resolve().parents[1]
for _p in (REPO, REPO / "tools"):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from minicandi import registry as R  # noqa: E402
from minicandi.dataset import OnionDataset, tables_sha256  # noqa: E402
from minicandi.synth import make_synthetic_tables  # noqa: E402
from onion_eval import evalset as E  # noqa: E402
from onion_eval import predict_store as P  # noqa: E402
from onion_eval import score as S  # noqa: E402
from tools.t434 import rival_store as RS  # noqa: E402

VAL = ((0, "H3K4me3"), (1, "H3K4me3"), (3, "H3K27ac"), (6, "H3K27me3"), (7, "chipseq-control"))
L, RB = 64, 256
KW = dict(n_boot=10, guardrail_windows=8, log=lambda *a: None)
MKW = {k: v for k, v in KW.items() if k != "guardrail_windows"}


@pytest.fixture(scope="module")
def env(tmp_path_factory):
    root = tmp_path_factory.mktemp("rival")
    t = make_synthetic_tables(root, n_cells=8, val_tracks=VAL, blind_tracks=())
    out = root / "eval" / "synth" / "evalset.json"
    ev = E.build(t, out, n_regions=2, n_fit_regions=1, region_bins=RB, seed=0)
    ev["correction_pairs"] = ev["correction_pairs"][:3]
    out.write_text(json.dumps(ev))
    refs = root / "refs"
    for name in S.REFS_FROM_DIRS:
        S.score(out, refs / S.REFS_FROM_DIRS[name], baseline=name, **KW)
    cfg = {**json.loads((REPO / "tools/minicandi/configs/rung1/base.json").read_text()),
           "context_bins": L, "batch_size": 4}
    torch.manual_seed(1)
    m = R.build_model(cfg)
    run = root / "runs" / "rung1" / "seed0"
    run.mkdir(parents=True)
    torch.save({"state_dict": m.state_dict(), "config": cfg, "param_count": m.param_count(),
                "windows_seen": 0, "tables_sha256": tables_sha256(t), "git_sha": "test"},
               run / R.CKPT_NAME)
    return {"root": root, "tables": t, "evalset": out, "refs": refs, "run": run, "ev": ev}


def _model_scorer(env):
    return RS._scorers(env["run"], env["evalset"], lambda *a: None)["model"]


def _known_pred(env, d):
    """Rival means: a smooth known track per item target; returns {target: assay}."""
    sc = _model_scorer(env)
    jobs = RS._item_targets(P.requests(sc))
    d.mkdir(parents=True)
    g = np.random.default_rng(7)
    out = {}
    for t in jobs:
        a = sc._row(t)["assay"]
        mu = g.gamma(2.0, 1.5, size=(len(sc.regions), RB)).astype(np.float32)
        fit = g.gamma(2.0, 1.5, size=(len(sc.fit_regions), RB)).astype(np.float32)
        np.savez(d / f"{t}.npz", mu=mu, mu_fit=fit, assay=np.array(a))
        out[t] = a
    return out


def test_store_from_a_known_nb_reads_back_and_scores(env, tmp_path):
    pred = tmp_path / "pred"
    assays = _known_pred(env, pred)
    sizes = {a: 1.5 + i for i, a in enumerate(sorted(set(assays.values())))}
    ev_sha = S.sha256_file(env["evalset"])
    disp = tmp_path / "fit.json"
    disp.write_text(json.dumps({"evalset_sha256": ev_sha,
                                "per_assay": {a: {"n": n} for a, n in sizes.items()}}))
    store = tmp_path / "store"
    RS.build(pred, env["run"], env["evalset"], disp, store, log=lambda *a: None)
    sc = _model_scorer(env)
    reqs = P.requests(sc)
    st = P.PredictionStore.for_scorer(store, sc, run=env["run"])
    assert st.complete(reqs)
    dsc = RS._scorers(env["run"], env["evalset"], lambda *a: None,
                      ("depth_only_scaling",))["depth_only_scaling"]
    n_items = n_pairs = 0
    for r in reqs:
        got = st.read(r["key"])
        t = r["job"]["target"]
        if r["key"].startswith("item/"):
            with np.load(pred / f"{t}.npz") as z:
                np.testing.assert_array_equal(got["mu"], np.maximum(z["mu"], 1e-3))
            assert np.all(got["n"] == np.float32(sizes[assays[t]]))
            n_items += 1
        else:
            ref = dsc._job_arrays(r["job"], ())
            np.testing.assert_array_equal(got["mu"].reshape(-1), ref["main.mu"].astype(np.float32))
            np.testing.assert_array_equal(got["n"].reshape(-1), ref["main.n"].astype(np.float32))
            n_pairs += 1
    assert n_items > 0 and n_pairs > 0
    s = S.score(env["evalset"], tmp_path / "scored", run=env["run"], phase="metrics",
                pred_store=store, refs_from=env["refs"], same_view=True, workers=1, **MKW)
    assert s["evalset_sha256"] == ev_sha
    with np.load(tmp_path / "scored" / "suffstats.npz") as z:      # per pair: crps_model, depth-only
        pk = [k for k in z.files if k.startswith("pair/")]
        assert pk
        for k in pk:
            assert np.isfinite(z[k][0]) and z[k][0] == pytest.approx(z[k][1], rel=1e-6)
    # a second rival reuses the pair files: equal bytes on every pair request
    s2 = tmp_path / "store2"
    RS.build(pred, env["run"], env["evalset"], disp, s2, pairs_from=store, log=lambda *a: None)
    # and forked pair workers write the same arrays as one process
    s3 = tmp_path / "store3"
    RS.build(pred, env["run"], env["evalset"], disp, s3, workers=2, log=lambda *a: None)
    for r in reqs:
        if r["key"].startswith("pair/"):
            a = (store / P.key_file(r["key"])).read_bytes()
            assert (s2 / P.key_file(r["key"])).read_bytes() == a
            assert (s3 / P.key_file(r["key"])).read_bytes() == a


def test_build_refuses_a_dispersion_of_another_evalset(env, tmp_path):
    pred = tmp_path / "pred"
    _known_pred(env, pred)
    disp = tmp_path / "fit.json"
    disp.write_text(json.dumps({"evalset_sha256": "0" * 64, "per_assay": {}}))
    with pytest.raises(ValueError, match="another eval set"):
        RS.build(pred, env["run"], env["evalset"], disp, tmp_path / "s", log=lambda *a: None)


def test_fit_recovers_a_planted_size_and_reads_only_fit_regions():
    g = np.random.default_rng(3)
    fit_regions = [("chr1", 0), ("chr2", 512)]
    mu = {t: g.gamma(3.0, 2.0, size=(2, 4096)) for t in ("a", "b", "c")}
    n0 = 2.5
    y = {t: g.negative_binomial(n0, n0 / (n0 + mu[t])) for t in mu}
    seen = []

    def read_obs(t, c, s):
        seen.append((t, c, s))
        return y[t][fit_regions.index((c, s))]
    fit = RS.fit_dispersion({"a": "X", "b": "X", "c": "Y"}, {"a": "val", "b": "val", "c": "val"},
                            fit_regions, lambda t: mu[t], read_obs)
    assert set(fit) == {"X", "Y"}
    assert abs(fit["X"]["n"] - n0) / n0 < 0.1
    assert {(c, s) for _, c, s in seen} == set(fit_regions)
    with pytest.raises(ValueError, match="only val libraries"):
        RS.fit_dispersion({"a": "X"}, {"a": "train"}, fit_regions, lambda t: mu[t], read_obs)


def test_fit_dispersion_command_reads_only_fit_regions_of_validation_libraries(env, tmp_path,
                                                                                monkeypatch):
    pred = tmp_path / "pred"
    _known_pred(env, pred)
    reads = []
    orig = OnionDataset.read

    def spy(self, mid, chrom, start, L=None, which="counts"):
        reads.append((mid, chrom, int(start), which))
        return orig(self, mid, chrom, start, L, which)
    monkeypatch.setattr(OnionDataset, "read", spy)
    out = tmp_path / "fit.json"
    assert RS.fit_dispersion_cli(["--pred", str(pred), "--run", str(env["run"]),
                                  "--evalset", str(env["evalset"]), "--out", str(out)]) == 0
    fr = {(c, int(s)) for c, s in env["ev"]["fit_regions"]}
    scored = {(c, int(s)) for c, s in env["ev"]["regions"]}
    assert reads and {(c, s) for _, c, s, _ in reads} <= fr
    assert not ({(c, s) for _, c, s, _ in reads} & scored)
    rows = {r["measurement_id"]: r for r in csv.DictReader(
        open(env["tables"] / "measurements.tsv", encoding="utf-8"), delimiter="\t")}
    assert {rows[m]["in_eic"] for m, *_ in reads} == {"val"}
    doc = json.loads(out.read_text())
    assert doc["evalset_sha256"] == S.sha256_file(env["evalset"])
    assert all(v["n"] > 0 for v in doc["per_assay"].values())


def test_average_is_the_scorers_position_average(env, tmp_path):
    out = tmp_path / "avg"
    assert RS.average(["--run", str(env["run"]), "--evalset", str(env["evalset"]),
                       "--out", str(out)]) == 0
    pa = RS._scorers(env["run"], env["evalset"], lambda *a: None,
                     ("model", "position_average"))
    jobs = RS._item_targets(P.requests(pa["model"]))
    assert sorted(p.stem for p in out.glob("*.npz")) == sorted(jobs)
    t = sorted(jobs)[0]
    ref = pa["position_average"]._job_arrays(jobs[t], ())["main.mu"]   # with the job's inputs
    with np.load(out / f"{t}.npz") as z:
        np.testing.assert_array_equal(z["mu"].reshape(-1), ref.astype(np.float32))
        assert z["mu_fit"].shape == (len(env["ev"]["fit_regions"]), RB)


def test_prepare_runs_average_fit_and_build(env, tmp_path):
    a = ["--run", str(env["run"]), "--evalset", str(env["evalset"])]
    assert RS.prepare(["--average", "--pred", str(tmp_path / "pred"), "--dispersion",
                       str(tmp_path / "fit.json"), "--out", str(tmp_path / "store")] + a) == 0
    sc = _model_scorer(env)
    assert P.PredictionStore.for_scorer(tmp_path / "store", sc, run=env["run"]).complete(
        P.requests(sc))
    head = json.loads((tmp_path / "store" / "STORE.json").read_text())
    assert head["rival"]["correction"].startswith("no correction")
    assert head["device"] == "rival" and "ckpt_sha256" not in head
