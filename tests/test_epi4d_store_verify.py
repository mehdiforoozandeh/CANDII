"""Tests for the Epi4D count stage, store layout, manifest and verify (t405, chunk C10).

Small synthetic tagAligns on a 2-chromosome genome (chr1 1,000 bp, chr2 500 bp; one chrM line is
off the main set). The prep stage is replaced by a synthetic `work/<measurement_id>/meta.json`.
"""
from __future__ import annotations

import gzip
import json
import shutil
import sys
import types
from pathlib import Path

import h5py
import numpy as np
import pytest

_ROOT = Path(__file__).resolve().parents[1]
for _p in (_ROOT / "tools",):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from epi4d import __main__ as E  # noqa: E402
from epi4d import build, ids, store, verify  # noqa: E402

FIX = _ROOT / "tests" / "fixtures" / "epi4d"
CHS = "ENCODE.ENCSR900CHS.pooled"   # SE ChIP-seq, released_filtered, 2 filtered BAMs
CHP = "ENCODE.ENCSR900CHP.pooled"   # PE ChIP-seq, filtered + unfiltered BAM
CTL = "ENCODE.ENCSR900CTL.pooled"
SIZES = {"chr1": 1000, "chr2": 500}
VIEWS = ["base", "depth50", "depth25", "depth10", "ctlmix25", "ctlmix50", "crop36", "crop50"]
FRAGLEN = 90


# --------------------------------------------------------------------------- synthetic data

def _reads(rng, n):
    out = []
    for _ in range(n):
        c = "chr1" if rng.random() < 0.65 else "chr2"
        s = int(rng.integers(0, SIZES[c] - 60))
        out.append((c, s, s + 36, "+" if rng.random() < 0.5 else "-"))
    return out


def _write_ta(path, reads):
    with gzip.open(path, "wt") as f:
        for c, s, e, st in reads:
            f.write(f"{c}\t{s}\t{e}\tN\t1000\t{st}\n")


def make_env(tmp, mid=CHS, n=400, seed=1, fraglen=FRAGLEN):
    """Config, catalogue copy and a prep meta.json with every view of `mid` and its halves."""
    root = tmp / "cluster"
    cfg = json.loads((FIX / "cluster.json").read_text())
    for k in ("root", "store", "work", "dl", "reads", "logs", "code"):
        cfg[k] = str(root / k)
    cfg["chrsz"] = str(root / "chrom.sizes")
    cfg["sif_sha256"] = "a" * 64
    (root / "work").mkdir(parents=True, exist_ok=True)
    Path(cfg["chrsz"]).write_text("chr1\t1000\nchr2\t500\nchrM\t300\nchrEBV\t200\n")
    cp = tmp / "cluster.json"
    cp.write_text(json.dumps(cfg))
    cat = tmp / "catalogue"
    if not cat.exists():
        shutil.copytree(FIX / "catalogue", cat)
    write_meta(cfg, mid, n=n, seed=seed, fraglen=fraglen)
    return cfg, cp, cat


def write_meta(cfg, mid, views=VIEWS, n=400, seed=1, fraglen=FRAGLEN, extra=()):
    rng = np.random.default_rng(seed)
    w = Path(cfg["work"]) / mid
    (w / "ta").mkdir(parents=True, exist_ok=True)
    base = _reads(rng, n) + [("chrM", 10, 46, "+")] + list(extra)
    u = rng.random(len(base))
    tas = {"base": base,
           "depth50": [r for r, x in zip(base, u) if x < 0.5],
           "depth25": [r for r, x in zip(base, u) if x < 0.25],
           "depth10": [r for r, x in zip(base, u) if x < 0.1]}
    for v in views:
        if v not in tas:
            tas[v] = [r for r in base if rng.random() < 0.7]
    meta = {"measurement_id": mid, "paired_end": False, "fraglen": fraglen,
            "lines": {"base": len(base)}, "views": {}, "halves": {}, "seeds": {},
            "inputs_md5": {"ENCFF900CC1.bam": "0" * 32}}
    for v in views:
        p = w / "ta" / f"{v}.tagAlign.gz"
        _write_ta(p, tas[v])
        h = rng.random(len(tas[v])) < 0.5
        halves = []
        for k, sel in (("pr1", h), ("pr2", ~h)):
            hp = w / "ta" / f"{v}.{k}.tagAlign.gz"
            _write_ta(hp, [r for r, s in zip(tas[v], sel) if s])
            halves.append(str(hp))
        meta["views"][v] = str(p)
        meta["halves"][v] = halves
        meta["seeds"][v] = ids.seed(ids.view_id(mid, v, 1))
    (w / "meta.json").write_text(json.dumps(meta))
    return meta, tas


def run_build(cp, cat, mid=CHS, extra=()):
    return E.main(["build", mid, "--config", str(cp), "--catalogue", str(cat), "--stage", "count",
                   *extra])


def snapshot(root):
    return {p: (p.stat().st_mtime_ns, p.stat().st_ino) for p in Path(root).rglob("*") if p.is_file()}


@pytest.fixture(autouse=True)
def _provenance(monkeypatch):
    """Every test sets the code commit explicitly (store.write refuses `unknown`)."""
    monkeypatch.setenv("EPI4D_CODE_COMMIT", "c" * 40)


@pytest.fixture
def built(tmp_path, monkeypatch):
    monkeypatch.setenv("EPI4D_CODE_COMMIT", "c" * 40)
    cfg, cp, cat = make_env(tmp_path)
    assert run_build(cp, cat) == 0
    return cfg, cp, cat


def _rewrite_row(cfg, mid, rel):
    """Refresh the manifest row of `rel` after a planted edit, so only the planted check fails."""
    mp = store.manifest_path(cfg["store"], mid)
    rows = store.read_manifest(mp)
    for r in rows:
        if r["path"] == rel:
            p = Path(cfg["store"]) / rel
            r["bytes"], r["sha256"] = str(p.stat().st_size), ids.sha256_file(p)
    store.write_manifest(cfg["store"], mid, rows)


def _edit(path, group, chrom, fn):
    with h5py.File(path, "r+") as f:
        d = f[group][chrom]
        d[...] = fn(np.asarray(d))


# --------------------------------------------------------------------------- layout and attrs

def test_layout_and_attrs(built):
    cfg, _, _ = built
    st = Path(cfg["store"])
    rows = store.read_manifest(store.manifest_path(st, CHS))
    assert len(rows) == 3 * len(VIEWS)
    for v in VIEWS:
        vid = ids.view_id(CHS, v, 1)
        for half in (None, "pr1", "pr2"):
            p = ids.view_path(st, vid, half)
            assert p.exists(), p
            with h5py.File(p, "r") as f:
                assert sorted(f) == ["extended", "starts"]
                assert sorted(f["starts"]) == ["chr1", "chr2"]
                assert f["starts"]["chr1"].shape == (40, 2) and f["extended"]["chr2"].shape == (20,)
                assert f["starts"]["chr1"].dtype == np.uint16
                a = dict(f.attrs)
                assert a["view_id"] == vid and int(a["seed"]) == ids.seed(vid)
                assert int(a["recipe_version"]) == 1 and a["half"] == (half or "")
                assert a["image_sha256"] == "a" * 64 and a["code_commit"] == "c" * 40
                assert json.loads(a["input_md5"]) == {"ENCFF900CC1.bam": "0" * 32}
                assert (int(a["ext_shift"]), int(a["ext_extsize"])) == (0, FRAGLEN)
                assert "/" not in a["tagalign"]
                for k, x in a.items():  # no absolute path or tmp dir in any attr
                    assert str(st.parent) not in str(x), k
    assert sorted(r["path"] for r in rows) == [r["path"] for r in rows]
    assert {r["path"].split("/")[0] for r in rows} == {CHS}
    sm = json.loads((st / CHS / "meta.json").read_text())
    base = sm["views"][ids.view_id(CHS, "base", 1)]
    assert base["view"]["lines"] == 401 and base["view"]["main_chrom_lines"] == 400
    assert (st / CHS / "steps_count.tsv").exists()


def test_counts_match_brute_force(built):
    cfg, _, _ = built
    meta = json.loads((Path(cfg["work"]) / CHS / "meta.json").read_text())
    reads = [ln.split("\t") for ln in gzip.open(meta["views"]["base"], "rt").read().splitlines()]
    want_s = {c: np.zeros((n // 25, 2), np.int64) for c, n in SIZES.items()}
    want_e = {c: np.zeros(n // 25, np.int64) for c, n in SIZES.items()}
    for c, s, e, _, _, strand in reads:
        if c not in SIZES:
            continue
        s, e = int(s), int(e)
        pos = s if strand == "+" else e - 1
        want_s[c][pos // 25, 0 if strand == "+" else 1] += 1
        a, b = (s, s + FRAGLEN) if strand == "+" else (max(e - FRAGLEN, 0), e)
        for i in range(SIZES[c] // 25):
            if a <= 25 * i + 12 < b:
                want_e[c][i] += 1
    with h5py.File(ids.view_path(cfg["store"], ids.view_id(CHS, "base", 1)), "r") as f:
        for c in SIZES:
            assert np.array_equal(np.asarray(f["starts"][c], np.int64), want_s[c])
            assert np.array_equal(np.asarray(f["extended"][c], np.int64), want_e[c])


# --------------------------------------------------------------------------- verify

def test_verify_clean_and_merge(built, capsys):
    cfg, cp, _ = built
    r = verify.check_measurement(cfg["store"], CHS)
    assert r["ok"], r["failures"]
    for k in ("manifest", "path", "sha256", "attrs", "halves_sum", "nesting", "totals", "base_lines"):
        assert r["checks"][k] is True, k
    assert E.main(["verify", "--config", str(cp), "--merge"]) == 0
    out = capsys.readouterr().out
    assert out.strip().splitlines()[-1] == "verified 1 failed 0"
    m = (Path(cfg["store"]) / "MANIFEST.tsv").read_text().splitlines()
    assert m[0] == "path\tbytes\tsha256\tview_id" and len(m) == 1 + 3 * len(VIEWS)


def test_verify_catches_bad_half(built, capsys):
    cfg, cp, _ = built
    vid = ids.view_id(CHS, "depth50", 1)
    p = ids.view_path(cfg["store"], vid, "pr1")
    _edit(p, "starts", "chr2", lambda x: x + 1)
    _rewrite_row(cfg, CHS, p.relative_to(cfg["store"]).as_posix())
    r = verify.check_measurement(cfg["store"], CHS)
    assert not r["ok"] and r["checks"]["halves_sum"] is False
    assert r["checks"]["sha256"] is True
    assert E.main(["verify", "--config", str(cp)]) == 1
    out = capsys.readouterr().out
    assert f"FAIL {CHS} halves_sum" in out and "verified 1 failed 1" in out


def test_verify_catches_changed_byte(built):
    cfg, _, _ = built
    p = ids.view_path(cfg["store"], ids.view_id(CHS, "base", 1))
    b = bytearray(p.read_bytes())
    b[-20] ^= 0xFF
    p.write_bytes(bytes(b))
    r = verify.check_measurement(cfg["store"], CHS)
    assert not r["ok"] and r["checks"]["sha256"] is False
    assert any(p.name in f for f in r["failures"])


def test_verify_catches_wrong_path(built):
    cfg, _, _ = built
    st = Path(cfg["store"])
    vid = ids.view_id(CHS, "crop36", 1)
    p = ids.view_path(st, vid)
    q = p.with_name("crop36.h5")
    p.rename(q)
    mp = store.manifest_path(st, CHS)
    rows = store.read_manifest(mp)
    for r in rows:
        if r["path"] == p.relative_to(st).as_posix():
            r["path"] = q.relative_to(st).as_posix()
    store.write_manifest(st, CHS, rows)
    r = verify.check_measurement(st, CHS)
    assert not r["ok"] and r["checks"]["path"] is False


def test_verify_catches_broken_nesting(built):
    cfg, _, _ = built
    st = Path(cfg["store"])
    vid = ids.view_id(CHS, "depth25", 1)
    # raise depth25 and its pr1 by the same amount, so the halves still sum
    for half in (None, "pr1"):
        p = ids.view_path(st, vid, half)
        _edit(p, "starts", "chr1", lambda x: x + 50)
        _rewrite_row(cfg, CHS, p.relative_to(st).as_posix())
    r = verify.check_measurement(st, CHS)
    assert r["checks"]["halves_sum"] is True
    assert r["checks"]["nesting"] is False
    assert any("depth50 < depth25" in f for f in r["failures"])


def test_verify_catches_stray_and_missing_manifest(built):
    cfg, _, _ = built
    st = Path(cfg["store"])
    shutil.copy(ids.view_path(st, ids.view_id(CHS, "base", 1)), st / CHS / "stray.h5")
    r = verify.check_measurement(st, CHS)
    assert r["checks"]["manifest"] is False
    assert verify.check_measurement(st, "ENCODE.NOPE.pooled")["ok"] is False


# --------------------------------------------------------------------------- rebuild and parity

def test_second_build_writes_nothing(built, capsys):
    cfg, cp, cat = built
    before = snapshot(Path(cfg["store"]))
    capsys.readouterr()
    assert run_build(cp, cat) == 0
    out = capsys.readouterr().out
    assert "(unchanged)" in out and "skip" in out
    assert snapshot(Path(cfg["store"])) == before


def test_changed_view_is_rebuilt_only(built):
    cfg, cp, cat = built
    st = Path(cfg["store"])
    p = ids.view_path(st, ids.view_id(CHS, "crop50", 1), "pr2")
    good = p.read_bytes()
    p.write_bytes(good[:-1] + bytes([good[-1] ^ 1]))
    before = snapshot(st)
    assert run_build(cp, cat) == 0
    after = snapshot(st)
    changed = {q.name for q in after if after[q] != before.get(q)}
    assert changed == {"crop50.v1.h5", "crop50.v1.pr1.h5", "crop50.v1.pr2.h5", "steps_count.tsv"}
    assert p.read_bytes() == good
    assert verify.check_measurement(st, CHS)["ok"]


def test_same_bytes_in_two_stores(tmp_path, monkeypatch):
    monkeypatch.setenv("EPI4D_CODE_COMMIT", "c" * 40)
    rows = []
    for name in ("nibi", "solar"):
        cfg, cp, cat = make_env(tmp_path / name)
        assert run_build(cp, cat, extra=("--views", "base,depth50")) == 0
        rows.append(store.read_manifest(store.manifest_path(cfg["store"], CHS)))
    assert rows[0] == rows[1] and len(rows[0]) == 6


# --------------------------------------------------------------------------- extension rule

def _m(mid, cls, assay="X", users=(), ext=("0", "fraglen")):
    return {"measurement_id": mid, "assay_class": cls, "assay": assay, "users": list(users),
            "assay_row": {"ext_shift": ext[0], "ext_extsize": ext[1]}}


def test_extension_rule(tmp_path):
    cfg = {"work": str(tmp_path)}
    acc = _m("A", "accessibility", ext=("-75", "150"))
    assert store.ext_for(acc, cfg, {})[:2] == (-75, 150)
    with pytest.raises(ValueError):
        store.ext_for(_m("A", "accessibility", ext=("0", "200")), cfg, {})
    chip = _m("C", "narrow_histone")
    assert store.ext_for(chip, cfg, {"fraglen": 180})[:2] == (0, 180)
    assert store.ext_for(chip, cfg, {"fraglen": 180, "view_fraglen": {"pe2se": 150}}, "pe2se")[:2] \
        == (0, 150)
    with pytest.raises(ValueError):
        store.ext_for(chip, cfg, {})
    for u, fl in (("U1", 100), ("U2", 115), ("U3", 300)):
        (tmp_path / u).mkdir()
        (tmp_path / u / "meta.json").write_text(json.dumps({"fraglen": fl}))
    ctl = _m("K", "control", users=["U1", "U2"])
    sh, ex, src = store.ext_for(ctl, cfg, {})
    assert (sh, ex) == (0, 108) and src.startswith("control_mean")   # round(107.5) = 108
    with pytest.raises(FileNotFoundError):
        store.ext_for(_m("K", "control", users=["U1", "U9"]), cfg, {})
    assert store.ext_for(_m("K", "control"), cfg, {}) == (0, 160, "fallback_constant")
    assert store.CONTROL_FALLBACK_FRAGLEN == 160


def test_control_fallback_ignores_other_preps(tmp_path, monkeypatch):
    """A control with no in-scope user gets the same bytes whatever else is under <work>."""
    monkeypatch.setenv("EPI4D_CODE_COMMIT", "c" * 40)
    cfg, cp, cat = make_env(tmp_path, mid=CTL, seed=3, fraglen=None)
    bs = cat / "build_spec.tsv"   # drop every user of the control from the catalogue
    lines = bs.read_text().splitlines()
    bs.write_text("\n".join(ln.replace(CTL, "") if not ln.startswith(CTL) else ln
                            for ln in lines) + "\n")
    write_meta(cfg, CTL, views=["base"], seed=3, fraglen=None)
    p = ids.view_path(cfg["store"], ids.view_id(CTL, "base", 1))
    assert run_build(cp, cat, mid=CTL, extra=("--views", "base")) == 0
    first = p.read_bytes()
    with h5py.File(p, "r") as f:
        assert int(f.attrs["ext_extsize"]) == 160 and f.attrs["fraglen_source"] == "fallback_constant"
    for i, u in enumerate((CHP, CHS, "ENCODE.ENCSR900TFS.pooled")):
        (Path(cfg["work"]) / u).mkdir(parents=True, exist_ok=True)
        (Path(cfg["work"]) / u / "meta.json").write_text(json.dumps({"fraglen": 300 + i}))
    p.unlink()
    assert run_build(cp, cat, mid=CTL, extra=("--views", "base")) == 0
    assert p.read_bytes() == first


def test_control_count_uses_user_fraglen(tmp_path, monkeypatch):
    monkeypatch.setenv("EPI4D_CODE_COMMIT", "c" * 40)
    cfg, cp, cat = make_env(tmp_path, mid=CTL, seed=3, fraglen=None)
    users = ("ENCODE.ENCSR900BRD.pooled", CHP, CHS, "ENCODE.ENCSR900TFS.pooled")
    for i, u in enumerate(users):
        (Path(cfg["work"]) / u).mkdir(parents=True, exist_ok=True)
        (Path(cfg["work"]) / u / "meta.json").write_text(json.dumps({"fraglen": 100 + 10 * i}))
    write_meta(cfg, CTL, views=["base", "depth50", "depth25", "depth10"], seed=3, fraglen=None)
    assert run_build(cp, cat, mid=CTL, extra=("--views", "base,depth50,depth25,depth10")) == 0
    with h5py.File(ids.view_path(cfg["store"], ids.view_id(CTL, "base", 1)), "r") as f:
        assert int(f.attrs["ext_extsize"]) == 115 and f.attrs["kind"] == "control"
    assert verify.check_measurement(cfg["store"], CTL)["ok"]


# --------------------------------------------------------------------------- gates and errors

def test_gates_called(tmp_path, monkeypatch):
    monkeypatch.setenv("EPI4D_CODE_COMMIT", "c" * 40)
    calls = []
    fake = types.ModuleType("epi4d.gates")
    fake.reproduction = lambda m, cfg, meta: calls.append(("rep", m["measurement_id"])) or {"pass": True}
    fake.filtered_count = lambda m, cfg, meta: calls.append(("fc", m["measurement_id"])) or {"pass": False}
    monkeypatch.setitem(sys.modules, "epi4d.gates", fake)
    import epi4d
    monkeypatch.setattr(epi4d, "gates", fake, raising=False)
    cfg, cp, cat = make_env(tmp_path, mid=CHS)
    write_meta(cfg, CHP, views=["base"])
    assert run_build(cp, cat, mid=CHS, extra=("--views", "base", "--gates")) == 0
    assert calls == [("rep", CHS)]       # 2 filtered BAMs, no unfiltered: no filtered-count check
    assert run_build(cp, cat, mid=CHP, extra=("--views", "base", "--gates")) == 1
    assert calls[1:] == [("rep", CHP), ("fc", CHP)]
    g = json.loads((Path(cfg["work"]) / CHP / "gates.json").read_text())
    assert g["filtered_count"] == {"pass": False}


def test_count_without_prep_and_unknown_view(tmp_path, monkeypatch):
    cfg, cp, cat = make_env(tmp_path)
    assert run_build(cp, cat, mid=CHP) == 1
    assert run_build(cp, cat, extra=("--views", "base,nosuch")) == 2
    meta = json.loads((Path(cfg["work"]) / CHS / "meta.json").read_text())
    meta["seeds"]["base"] = 1
    (Path(cfg["work"]) / CHS / "meta.json").write_text(json.dumps(meta))
    with pytest.raises(ValueError, match="seed"):
        run_build(cp, cat, extra=("--views", "base"))


# --------------------------------------------------------------------------- review fixes

def test_partial_last_bin_read(tmp_path):
    """Starts in chr2's last partial bin (510 bp: bins 0..19; bases 500..509 are off the grid):
    a plus read at 500 and a minus read whose 5' base is 505."""
    cfg, cp, cat = make_env(tmp_path)
    Path(cfg["chrsz"]).write_text("chr1\t1000\nchr2\t510\nchrM\t300\n")
    write_meta(cfg, CHS, views=["base"], extra=[("chr2", 500, 510, "+"), ("chr2", 470, 506, "-")])
    assert run_build(cp, cat, extra=("--views", "base")) == 0
    with h5py.File(ids.view_path(cfg["store"], ids.view_id(CHS, "base", 1)), "r") as f:
        assert int(f.attrs["n_off_grid"]) == 2 and f["starts"]["chr2"].shape == (20, 2)
        assert int(f.attrs["n_main"]) == 402
    r = verify.check_measurement(cfg["store"], CHS)
    assert r["ok"], r["failures"]


def test_provenance_required(tmp_path, monkeypatch):
    cfg, cp, cat = make_env(tmp_path)
    monkeypatch.setattr(store, "code_commit", lambda: "unknown")
    with pytest.raises(ValueError, match="code commit"):
        run_build(cp, cat, extra=("--views", "base"))
    monkeypatch.setattr(store, "code_commit", lambda: "c" * 40)
    c = json.loads(cp.read_text())
    c["sif_sha256"] = ""
    cp.write_text(json.dumps(c))
    with pytest.raises(ValueError, match="sif_sha256"):
        run_build(cp, cat, extra=("--views", "base"))


def test_redone_prep_forces_recount(built, capsys):
    cfg, cp, cat = built
    st = Path(cfg["store"])
    mp = Path(cfg["work"]) / CHS / "meta.json"
    meta = json.loads(mp.read_text())
    meta["fraglen"] = 120
    mp.write_text(json.dumps(meta))
    capsys.readouterr()
    assert run_build(cp, cat) == 0
    out = capsys.readouterr().out
    assert "skip" not in out and "(written)" in out
    with h5py.File(ids.view_path(st, ids.view_id(CHS, "base", 1), "pr2"), "r") as f:
        assert int(f.attrs["ext_extsize"]) == 120
    assert verify.check_measurement(st, CHS)["ok"]
    meta["inputs_md5"] = {"ENCFF900CC1.bam": "1" * 32}   # new inputs, same fraglen
    mp.write_text(json.dumps(meta))
    capsys.readouterr()
    assert run_build(cp, cat, extra=("--views", "base")) == 0
    assert "skip" not in capsys.readouterr().out


def test_verify_catches_absent_view(built, capsys):
    cfg, cp, cat = built
    st = Path(cfg["store"])
    vid = ids.view_id(CHS, "ctlmix50", 1)
    rows = [r for r in store.read_manifest(store.manifest_path(st, CHS)) if r["view_id"] != vid]
    for half in (None, "pr1", "pr2"):
        ids.view_path(st, vid, half).unlink()
    store.write_manifest(st, CHS, rows)
    r = verify.check_measurement(st, CHS)
    assert r["checks"]["expected_views"] is False and vid in " ".join(r["failures"])
    # a measurement built with fewer views than its catalogue list fails with --catalogue only
    cfg2, cp2, cat2 = make_env(st.parent.parent / "second")
    assert run_build(cp2, cat2, extra=("--views", "base,depth50")) == 0
    assert E.main(["verify", "--config", str(cp2)]) == 0
    capsys.readouterr()
    assert E.main(["verify", "--config", str(cp2), "--catalogue", str(cat2)]) == 1
    assert f"FAIL {CHS} expected_views" in capsys.readouterr().out
