"""crux t403: the defective-rows list (`tools/onion_eval/defective_rows.tsv`) and its readers.

A listed row is an id AND the counts.h5 sha256 a tables dir records for it, so a rebuilt row (same
id, new hash) is scored. score.py drops the jobs that read a listed file and records them in
scores.json; the prediction store keeps every request; a finished score made under another list
is never skipped silently; eic_val_compare's `score` and `table` leave out an EIC track whose
pooled base row is listed (by hash with --tables, by track without)."""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[1]
if str(REPO / "tools") not in sys.path:
    sys.path.insert(0, str(REPO / "tools"))

from minicandi.synth import make_synthetic_tables  # noqa: E402
from onion_eval import defective as DF  # noqa: E402
from onion_eval import eic_score as ES  # noqa: E402
from onion_eval import eic_val_compare as V  # noqa: E402
from onion_eval import evalset as E  # noqa: E402
from onion_eval import predict_store as P  # noqa: E402
from onion_eval import score as S  # noqa: E402

VAL = ((0, "H3K4me3"), (1, "H3K4me3"), (2, "H3K4me3"), (3, "H3K27ac"), (4, "H3K27ac"),
       (5, "H3K27ac"), (6, "H3K27me3"), (7, "chipseq-control"))
CFG = {"context_bins": 128, "batch_size": 4}
QUIET = dict(log=lambda *a: None)

#: the counts.h5 sha256 of the pooled base row in eic_v1_2 (overlap) and eic_v1_3 (extension), Fir
OLD_POOLED_BASE = {"635640fd12b17e7a5fb6da2665fe89387b46d360b96c4721dd0aad9a1758c8d6",
                   "cb553fa56924deae88c84e617797f722e8dd4842b07acfdbe2455469254cd34a"}
DEFECTIVE = ["ENCSR806XIU.br1.uniform.base", "ENCSR806XIU.pooled.uniform.base",
             "ENCSR806XIU.pooled.uniform.crop36", "ENCSR806XIU.pooled.uniform.crop50",
             "ENCSR806XIU.pooled.uniform.depth0.125", "ENCSR806XIU.pooled.uniform.depth0.25",
             "ENCSR806XIU.pooled.uniform.depth0.50", "ENCSR806XIU.pooled.uniform.mapq0",
             "ENCSR806XIU.pooled.uniform.nodedup"]


def _write_list(path, rows):
    """rows: (measurement id, eic track, sha256)."""
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(DF.COLUMNS)
        for mid, track, sha in rows:
            w.writerow([mid, track, sha, "test", "2026-12-02"])
    return path


def _write_tables(d, rows):
    """A tables dir whose measurements.tsv holds rows (measurement id, sha256)."""
    d.mkdir(parents=True, exist_ok=True)
    with open(d / "measurements.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["measurement_id", "eic_track", "sha256"])
        for mid, sha in rows:
            w.writerow([mid, "C25M21", sha])
    return d


# ---- the list and its loader -----------------------------------------------------------------

def test_committed_list_holds_the_two_cut_experiments():
    assert DF.PATH == REPO / "tools" / "onion_eval" / "defective_rows.tsv"
    rows = DF.load()
    xiu = [r for r in rows if r["measurement_id"].startswith("ENCSR806XIU")]
    tky = [r for r in rows if r["measurement_id"].startswith("ENCSR539TKY")]
    assert len(rows) == 36 and len(xiu) == 18 and len(tky) == 18
    assert sorted({r["measurement_id"] for r in xiu}) == sorted(DEFECTIVE)
    h = DF.listed_hashes(rows)
    assert all(len(v) == 2 for v in h.values())          # one hash per old store, 18 ids
    assert len({x for v in h.values() for x in v}) == 36
    assert h["ENCSR806XIU.pooled.uniform.base"] == OLD_POOLED_BASE
    assert {r["eic_track"] for r in xiu} == {"C25M21"} and {r["eic_track"] for r in tky} == {"C25M22"}
    assert {r["since"] for r in xiu} == {"2026-12-02"} and {r["since"] for r in tky} == {"2026-12-03"}
    assert all("ENCFF033XNT" in r["reason"] and "t403" in r["reason"] for r in xiu)
    assert all("ENCFF867DKI" in r["reason"] and "t403" in r["reason"] for r in tky)
    assert DF.dropped_tracks(rows) == {"C25M21", "C25M22"}
    # the two clean rows stay
    assert not {"ENCSR806XIU.br2.uniform.base", "ENCSR806XIU.pooled.uniform.se"} & set(h)


def test_loader_track_needs_the_pooled_base_row_and_a_missing_file_drops_nothing(tmp_path):
    p = _write_list(tmp_path / "l.tsv", [("X.br1.uniform.base", "C01M01", "hx"),
                                         ("Y.pooled.uniform.mapq0", "C02M02", "hy"),
                                         ("Z.pooled.uniform.base", "C03M03", "hz1"),
                                         ("Z.pooled.uniform.base", "C03M03", "hz2")])
    rows = DF.load(p)
    assert DF.listed_hashes(rows) == {"X.br1.uniform.base": {"hx"}, "Y.pooled.uniform.mapq0": {"hy"},
                                      "Z.pooled.uniform.base": {"hz1", "hz2"}}
    assert DF.dropped_tracks(rows) == {"C03M03"}
    # by hash: a listed id whose file in these tables is another one (rebuilt) is not dropped
    sha_of = {"X.br1.uniform.base": "hx", "Y.pooled.uniform.mapq0": "new", "Z.pooled.uniform.base": "hz2"}
    assert DF.defective_ids(rows, sha_of) == {"X.br1.uniform.base", "Z.pooled.uniform.base"}
    assert DF.dropped_tracks(rows, sha_of) == {"C03M03"}
    assert DF.dropped_tracks(rows, dict(sha_of, **{"Z.pooled.uniform.base": "new"})) == set()
    assert DF.load(tmp_path / "none.tsv") == []
    assert DF.sha256(tmp_path / "none.tsv") is None and len(DF.sha256(p)) == 64
    (tmp_path / "bad.tsv").write_text("measurement_id\treason\nX\ty\n")
    with pytest.raises(ValueError):
        DF.load(tmp_path / "bad.tsv")
    _write_list(tmp_path / "nosha.tsv", [("X.br1.uniform.base", "C01M01", "")])
    with pytest.raises(ValueError):
        DF.load(tmp_path / "nosha.tsv")


# ---- score.py ----------------------------------------------------------------------------------

@pytest.fixture(scope="module")
def env(tmp_path_factory):
    root = tmp_path_factory.mktemp("defective")
    t = make_synthetic_tables(root, n_cells=9, val_tracks=VAL)
    # synthetic rows record no counts sha256; give each one, before the eval set pins the tables
    mrows = E.read_tsv(t / "measurements.tsv")
    for r in mrows:
        r["sha256"] = "sha_" + r["measurement_id"]
    E.write_tsv(t / "measurements.tsv", list(mrows[0]), mrows)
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
    out = root / "eval" / "synth" / "evalset.json"
    ev = E.build(t, out, strata=sp, n_regions=2, n_fit_regions=1, region_bins=256, seed=0)
    # a small scored set: H3K4me3 targets (three cells) and their never-trained pairs
    ev["imputation_targets"] = [x for x in ev["imputation_targets"]
                                if x["regime"] == "leave_one_assay_out"]
    ev["correction_pairs"] = [p for p in ev["correction_pairs"] if p["never_trained"]
                              and not p["subset_pair"]][:12]
    out.write_text(json.dumps(ev))
    meas = {r["measurement_id"]: r for r in E.read_tsv(t / "measurements.tsv")}
    tgt = next(x["target"] for x in ev["imputation_targets"]
               if meas[x["target"]]["assay"] == "H3K4me3")
    return {"root": root, "tables": t, "evalset": out, "ev": ev, "meas": meas, "target": tgt}


@pytest.fixture
def listed(env, tmp_path, monkeypatch):
    """A list that names the H3K4me3 target of one cell and its mapq0 view (as the real list
    names the pooled base row and its arms)."""
    tgt, m = env["target"], env["meas"]
    mq = tgt.replace(".base", ".mapq0")
    path = _write_list(tmp_path / "defective_rows.tsv",
                       [(tgt, m[tgt]["eic_track"], m[tgt]["sha256"]),
                        (tgt, m[tgt]["eic_track"], "sha_of_the_other_store"),
                        (mq, m[tgt]["eic_track"], m[mq]["sha256"])])
    monkeypatch.setattr(DF, "PATH", path)
    return path


def _reads(j, ids):
    return bool(ids & set(S._job_rows(j)))


def test_jobs_drop_every_job_that_reads_a_listed_row(env, listed):
    sc = S.Scorer(env["evalset"], main="marginal_nb", config=CFG, **QUIET)
    full = sc.jobs(drop_defective=False)
    assert sc.dropped_defective == {}                 # only the dropping call sets it
    kept = sc.jobs()
    ids = {r["measurement_id"] for r in DF.load()}
    assert any(_reads(j, ids) for js in full for j in js)          # the list touches the set
    assert not any(_reads(j, ids) for js in kept for j in js)
    blk = sc.dropped_defective
    assert blk["path"] == str(listed) and blk["sha256"] == DF.sha256(listed)
    assert set(blk["defective_ids"]) <= ids and env["target"] in blk["defective_ids"]
    n = blk["n_dropped"]
    for kind, a, b in zip(("imputation", "correction", "replicate", "control"), full, kept):
        assert n[kind] == len(a) - len(b)
        assert [j for j in a if not _reads(j, ids)] == b                # order kept
    assert n["imputation"] == 1 and n["correction"] >= 1


def test_jobs_unchanged_without_a_list(env, tmp_path, monkeypatch):
    monkeypatch.setattr(DF, "PATH", tmp_path / "absent.tsv")
    sc = S.Scorer(env["evalset"], main="marginal_nb", config=CFG, **QUIET)
    assert sc.jobs() == sc.jobs(drop_defective=False) and sc.dropped_defective == {}


def test_store_requests_keep_every_job(env, listed, monkeypatch, tmp_path):
    """A prediction store made before a list change stays valid: its request list (and hash)
    does not depend on the list."""
    sc = S.Scorer(env["evalset"], main="marginal_nb", config=CFG, **QUIET)
    with_list = P.requests(sc)
    monkeypatch.setattr(DF, "PATH", tmp_path / "absent.tsv")
    assert P.requests_sha256(with_list) == P.requests_sha256(P.requests(sc))
    assert any(r["key"] == f"item/{env['target']}/leave_one_assay_out" for r in with_list)


def test_scores_json_records_the_drop_and_a_list_change_is_never_skipped(env, listed, tmp_path,
                                                                        monkeypatch, capsys):
    out = tmp_path / "marginal_nb" / "seed0"
    argv = ["--baseline", "marginal_nb", "--evalset", str(env["evalset"]), "--out", str(out),
            "--n-boot", "0"]
    assert S.main(argv) == 0
    s = json.loads((out / "scores.json").read_text())
    blk = s[S.DEFECTIVE_KEY]
    assert blk["sha256"] == DF.sha256(listed) and blk["n_dropped"]["imputation"] == 1
    n_full = sum(1 for x in env["ev"]["imputation_targets"] if x["split"] == "val")
    assert s["n_targets"] == n_full - 1
    assert env["target"] not in json.dumps(s["specific_variance_recovered_above_noise"])
    # the same list: the finished score is skipped
    assert S.main(argv) == 0 and "skip:" in capsys.readouterr().out
    # the list emptied (rows rebuilt): the old score is refused, never skipped silently
    _write_list(listed, [])
    assert S.main(argv) == 2
    assert "defective-rows list" in capsys.readouterr().err
    # --force rescores, with every target and no drop key
    assert S.main(argv + ["--force"]) == 0
    s = json.loads((out / "scores.json").read_text())
    assert S.DEFECTIVE_KEY not in s and s["n_targets"] == n_full
    assert S.main(argv) == 0 and "skip:" in capsys.readouterr().out


def test_same_id_new_sha256_is_not_dropped(env, tmp_path, monkeypatch):
    """The rebuilt row keeps its id; tables that record a new hash for it score it."""
    tgt = env["target"]
    monkeypatch.setattr(DF, "PATH", _write_list(tmp_path / "l.tsv", [
        (tgt, env["meas"][tgt]["eic_track"], "sha_of_the_defective_file")]))
    sc = S.Scorer(env["evalset"], main="marginal_nb", config=CFG, **QUIET)
    assert sc.jobs() == sc.jobs(drop_defective=False) and sc.dropped_defective == {}
    assert S.defective_drop_mismatch(tmp_path, env["evalset"], "val", False) == ""
    # a finished score that dropped under the old file is refused, never skipped
    (tmp_path / "scores.json").write_text(json.dumps({S.DEFECTIVE_KEY: {"sha256": "old"}}))
    assert "rescore with --force" in S.defective_drop_mismatch(tmp_path, env["evalset"], "val", False)


def test_a_list_that_misses_the_evalset_changes_nothing(env, tmp_path, monkeypatch):
    monkeypatch.setattr(DF, "PATH", _write_list(tmp_path / "l.tsv", [("NOPE.pooled.uniform.base",
                                                                        "C99M99", "x")]))
    sc = S.Scorer(env["evalset"], main="marginal_nb", config=CFG, **QUIET)
    assert sc.jobs() == sc.jobs(drop_defective=False) and sc.dropped_defective == {}
    assert S.defective_drop_mismatch(tmp_path, env["evalset"], "val", False) == ""


# ---- eic_val_compare ---------------------------------------------------------------------------

def _score_file(path, entry, exps):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(ES.ROW_KEYS)
        for exp, mse in exps.items():
            w.writerow([entry, "", exp, exp[:3], exp[3:], "all23"]
                       + [repr(mse)] + ["1.0"] * (len(ES.MEASURES9) - 1))
    return path


def test_table_leaves_out_the_dropped_track_and_says_so(tmp_path):
    a = _score_file(tmp_path / "a.tsv", "mini", {"C01M02": 1.0, "C25M21": 100.0})
    b = _score_file(tmp_path / "b.tsv", "Average", {"C01M02": 2.0, "C25M21": 0.0})
    logs = []
    rows = V.write_table([a, b], tmp_path / "t.tsv", log=logs.append)
    m = next(r for r in rows if r["entry"] == "mini" and r["measure"] == "mse")
    assert m["n_tracks"] == 1 and m["n_tracks_entry"] == 1 and m["mean"] == 1.0
    assert m["beats:Average"] == 1
    assert any("left out 1 track" in x and "C25M21" in x for x in logs)
    assert any("by EIC track (no --tables" in x for x in logs)


def test_table_with_tables_drops_by_hash(tmp_path):
    a = _score_file(tmp_path / "a.tsv", "mini", {"C01M02": 1.0, "C25M21": 3.0})
    old = _write_tables(tmp_path / "eic_v1_3", [("ENCSR806XIU.pooled.uniform.base",
                                                 sorted(OLD_POOLED_BASE)[1])])
    new = _write_tables(tmp_path / "eic_v1_3_1", [("ENCSR806XIU.pooled.uniform.base", "rebuilt")])
    logs = []
    rows = V.write_table([a], tmp_path / "t.tsv", log=logs.append, tables=old)
    assert rows[0]["n_tracks"] == 1 and rows[0]["mean"] == 1.0
    assert any("sha256 that" in x and "C25M21" in x for x in logs)
    logs = []
    rows = V.write_table([a], tmp_path / "t.tsv", log=logs.append, tables=new)
    assert rows[0]["n_tracks"] == 2 and rows[0]["mean"] == 2.0          # rebuilt: kept
    assert not any("left out" in x for x in logs) and any(": none" in x for x in logs)
    assert V.main(["table", "--scores", str(a), "--out", str(tmp_path / "t2.tsv"),
                   "--tables", str(new)]) == 0
    r = next(r for r in csv.DictReader(open(tmp_path / "t2.tsv"), delimiter="\t")
             if r["measure"] == "mse")
    assert r["n_tracks"] == "2"


def test_table_unchanged_without_a_list(tmp_path, monkeypatch):
    monkeypatch.setattr(DF, "PATH", tmp_path / "absent.tsv")
    a = _score_file(tmp_path / "a.tsv", "mini", {"C01M02": 1.0, "C25M21": 3.0})
    logs = []
    rows = V.write_table([a], tmp_path / "t.tsv", log=logs.append)
    assert rows[0]["n_tracks"] == 2 and rows[0]["mean"] == 2.0
    assert not any("left out" in x for x in logs)


def test_score_excludes_the_dropped_track(tmp_path, monkeypatch, capsys):
    pred, truth = tmp_path / "signal", tmp_path / "truth"
    pred.mkdir(); truth.mkdir()
    for e in ("C01M02", "C25M21"):
        (truth / f"{e}.bigwig").write_bytes(b"")
        (pred / f"{e}.npy").write_bytes(b"")
    seen = {}
    monkeypatch.setattr(ES, "main", lambda argv: seen.setdefault("argv", argv) and 0)
    assert V.main(["score", "--pred", str(pred), "--name", "x", "--truth", str(truth),
                   "--cache", str(tmp_path / "c"), "--out", str(tmp_path / "s.tsv")]) == 0
    a = seen["argv"]
    assert a[a.index("--exclude") + 1] == "C25M21"
    out = capsys.readouterr().out
    assert "left out 1 track(s) with defective store rows" in out and "by EIC track" in out
    # with --tables of rebuilt rows: nothing is left out
    seen.clear()
    new = _write_tables(tmp_path / "eic_v1_2_1", [("ENCSR806XIU.pooled.uniform.base", "rebuilt")])
    assert V.main(["score", "--pred", str(pred), "--name", "x", "--truth", str(truth),
                   "--cache", str(tmp_path / "c"), "--out", str(tmp_path / "s.tsv"),
                   "--tables", str(new)]) == 0
    assert "--exclude" not in seen["argv"]
    # with --tables of the old rows: left out
    seen.clear()
    old = _write_tables(tmp_path / "eic_v1_2", [("ENCSR806XIU.pooled.uniform.base",
                                                 sorted(OLD_POOLED_BASE)[0])])
    assert V.main(["score", "--pred", str(pred), "--name", "x", "--truth", str(truth),
                   "--cache", str(tmp_path / "c"), "--out", str(tmp_path / "s.tsv"),
                   "--tables", str(old)]) == 0
    assert seen["argv"][seen["argv"].index("--exclude") + 1] == "C25M21"


def test_eic_score_exclude_skips_the_track(tmp_path, monkeypatch):
    pred = tmp_path / "p"
    pred.mkdir()
    for e in ("C01M02", "C25M21"):
        (pred / f"{e}.npy").write_bytes(b"")
    seen = {}
    monkeypatch.setattr(ES, "prepare_truth", lambda truth, cache, w: ["C01M02", "C25M21"])
    monkeypatch.setattr(ES, "_run_scoring", lambda t, c, by_exp, w, sh: seen.setdefault("e", by_exp))
    monkeypatch.setattr(ES, "read_score_rows", lambda p: [])
    assert ES.main(["score", "--pred", str(pred), "--truth", str(tmp_path), "--cache",
                    str(tmp_path / "c"), "--out", str(tmp_path / "s.tsv"),
                    "--exclude", "C25M21"]) == 0
    assert sorted(seen["e"]) == ["C01M02"]


def test_training_never_reads_a_listed_file_and_reads_a_rebuilt_one(tmp_path, monkeypatch):
    from minicandi import dataset as MD
    from minicandi import synth
    td = synth.make_synthetic_tables(tmp_path / "onion")
    with open(td / "measurements.tsv", newline="", encoding="utf-8") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        cols, table = rd.fieldnames, list(rd)
    mid = next(r["measurement_id"] for r in table if r["in_eic"] == "train")
    for r in table:                                  # synthetic tables carry no counts sha256
        if r["measurement_id"] == mid:
            r["sha256"] = "a" * 64
    with open(td / "measurements.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(table)
    rows = {r["measurement_id"]: r for r in table}
    cfg = {"context_bins": 64}
    monkeypatch.setattr(DF, "PATH", _write_list(tmp_path / "l.tsv", [(mid, "x", rows[mid]["sha256"])]))
    ds = MD.OnionDataset(td, "train", cfg, seed=0)
    assert ds.dropped_defective == [mid] and mid not in ds.rows and mid not in ds.allowed
    assert all(mid not in v for v in ds.train_tracks.values())
    monkeypatch.setattr(DF, "PATH", _write_list(tmp_path / "l2.tsv", [(mid, "x", "0" * 64)]))
    ds = MD.OnionDataset(td, "train", cfg, seed=0)
    assert ds.dropped_defective == [] and mid in ds.rows
