"""Tests for the Epi4D identifiers, the cluster config and the command dispatcher (t405, chunk C3).

No network, no cluster. The pinned rules are written out as literals here.
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import pytest

_ROOT = Path(__file__).resolve().parents[1]
for _p in (_ROOT / "tools",):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from epi4d import __main__ as E  # noqa: E402
from epi4d import config, ids  # noqa: E402

FIX = _ROOT / "tests" / "fixtures" / "epi4d"


# --------------------------------------------------------------------------------- ids

def test_measurement_id_pinned_example():
    assert ids.measurement_id("ENCODE|ENCSR141UTI") == "ENCODE.ENCSR141UTI.pooled"


def test_measurement_id_replaces_other_characters():
    uid = "EpiATLAS|IHECRE00003396.1:f283c7ad-e125-498d-831d-e15ed9c8164f"
    mid = ids.measurement_id(uid)
    assert mid == "EpiATLAS.IHECRE00003396.1_f283c7ad-e125-498d-831d-e15ed9c8164f.pooled"
    assert ids.ID_RE.match(mid)
    assert ids.measurement_id("a b/c|d") == "a_b_c.d.pooled"
    with pytest.raises(ValueError):
        ids.measurement_id("")


def test_view_id_and_parse_roundtrip():
    mid = "EpiATLAS.IHECRE00003396.1_f283c7ad.pooled"
    vid = ids.view_id(mid, "depth50", 1)
    assert vid == mid + ".depth50.v1"
    assert ids.parse_view_id(vid) == (mid, "depth50", 1)
    assert ids.view_id(mid, "base", "2") == mid + ".base.v2"
    for bad in ("x.base", "x.base.1", "x.base.vX", "x..v1"):
        with pytest.raises(ValueError):
            ids.parse_view_id(bad)
    with pytest.raises(ValueError):
        ids.view_id(mid, "de.pth", 1)
    with pytest.raises(ValueError):
        ids.view_id(mid, "base", 0)


def test_seed_is_pinned_hash_and_stable():
    vid = "ENCODE.ENCSR141UTI.pooled.base.v1"
    want = int.from_bytes(hashlib.sha256(vid.encode()).digest()[:4], "big")
    assert ids.seed(vid) == want
    assert 0 <= want < 2 ** 32
    assert ids.seed(vid) != ids.seed("ENCODE.ENCSR141UTI.pooled.depth50.v1")


def test_view_path_and_halves(tmp_path):
    vid = "ENCODE.ENCSR141UTI.pooled.crop36.v1"
    assert ids.view_path(tmp_path, vid) == tmp_path / "ENCODE.ENCSR141UTI.pooled" / "crop36.v1.h5"
    assert ids.view_path(tmp_path, vid, "pr1").name == "crop36.v1.pr1.h5"
    assert ids.view_path(str(tmp_path), vid, "pr2").name == "crop36.v1.pr2.h5"
    with pytest.raises(ValueError):
        ids.view_path(tmp_path, vid, "pr3")


def test_sha256_file(tmp_path):
    p = tmp_path / "x.bin"
    data = bytes(range(256)) * 9000
    p.write_bytes(data)
    assert ids.sha256_file(p) == hashlib.sha256(data).hexdigest()


# --------------------------------------------------------------------------------- config

def _cfg():
    return json.loads((FIX / "cluster.json").read_text())


def test_config_fixture_loads_with_every_pinned_key():
    cfg = config.load(FIX / "cluster.json")
    pinned = ("cluster root store work dl reads logs code runtime runtime_version sif sif_sha256 "
              "image_ref chrsz umap_k36 umap_k50 conda_sh env_counts env_macs sbatch_flags threads "
              "download_streams").split()
    assert set(pinned) == set(config.KEYS)
    assert all(k in cfg for k in pinned)
    assert isinstance(cfg["sbatch_flags"], list)


@pytest.mark.parametrize("key", ["runtime", "runtime_version", "sbatch_flags", "root"])
def test_config_missing_key_fails(tmp_path, key):
    c = _cfg()
    del c[key]
    p = tmp_path / "c.json"
    p.write_text(json.dumps(c))
    with pytest.raises(KeyError, match=key):
        config.load(p)


@pytest.mark.parametrize("key,val", [("sbatch_flags", "-A x"), ("threads", "4"),
                                     ("threads", 0), ("runtime", "docker"), ("root", 3)])
def test_config_bad_type_fails(tmp_path, key, val):
    c = _cfg()
    c[key] = val
    p = tmp_path / "c.json"
    p.write_text(json.dumps(c))
    with pytest.raises(ValueError):
        config.load(p)


def test_config_check_cli(tmp_path, capsys):
    good = FIX / "cluster.json"
    c = _cfg()
    c["runtime"], c["runtime_version"] = "singularity", "3.8.7"
    other = tmp_path / "other.json"
    other.write_text(json.dumps(c))
    assert E.main(["config-check", str(good), str(other)]) == 0
    out = capsys.readouterr().out
    assert "pending sif_sha256" in out and "runtime differs" in out
    del c["sif"]
    other.write_text(json.dumps(c))
    assert E.main(["config-check", str(good), str(other)]) == 1


# --------------------------------------------------------------------------------- dispatcher

def test_dispatcher_lists_every_pinned_verb():
    pinned = ("scope groups inputs split split-check canary canary-check catalogue-check "
              "config-check build verify gate collect registry").split()
    assert set(pinned) <= set(E.VERBS)


def test_dispatcher_missing_module_fails_only_when_called(capsys, monkeypatch):
    monkeypatch.setitem(E.VERBS, "not-built", ("not_built_module", "main"))
    assert E.main(["not-built", "--config", "x"]) == 2
    assert "not written yet" in capsys.readouterr().err
    assert E.main(["no-such-verb"]) == 2
    assert E.main([]) == 2
