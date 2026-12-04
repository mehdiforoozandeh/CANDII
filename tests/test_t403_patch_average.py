"""t403: patch_average.py recomputes the tracks that sum a rebuilt row and copies the others; it
reproduces both builders bit for bit."""
from __future__ import annotations

import csv
import shutil
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[1]
for p in (REPO / "tools", REPO / "tests"):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

from onion_data import patch_average as PA  # noqa: E402
from test_t392_dataset import env  # noqa: E402,F401
from test_t403_read_start_roots import two  # noqa: E402,F401


def _same(a, b, tracks=None):
    with h5py.File(a, "r") as fa, h5py.File(b, "r") as fb:
        assert sorted(fa) == sorted(fb)
        for t in tracks or fa:
            assert list(fa[t].attrs["measurement_ids"]) == list(fb[t].attrs["measurement_ids"])
            for c in fa[t]:
                assert np.array_equal(fa[t][c][:], fb[t][c][:]), (t, c)


def test_check_reproduces_both_builders(env):
    with h5py.File(env["ref_avg"], "r") as f:
        tracks = list(f)
    assert PA.main(["--reference", str(env["ref_avg"]), "--tables", str(env["tables"]),
                    "--tracks", ",".join(tracks), "--check"]) == 0
    assert PA.main(["--reference", str(env["rs_avg"]), "--tables", str(env["tables"]),
                    "--tracks", ",".join(tracks), "--check",
                    "--read-start-store", str(env["store"])]) == 0


def test_patch_equals_a_full_rebuild_on_the_new_tables(env, two, tmp_path):
    from minicandi.dataset import build_average_h5 as onion_avg
    from minicandi.rs_dataset import build_average_h5 as rs_avg
    tables, old, new, target, rows = two
    # the rebuilt row also gets new counts and depth in the tables (read-count average)
    with open(tables / "measurements.tsv", newline="") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        cols, rows = rd.fieldnames, list(rd)
    r = next(x for x in rows if x["measurement_id"] == target)
    src = Path(r["counts_path"][3:])
    dst = tmp_path / "rebuilt" / target / "counts.h5"
    dst.parent.mkdir(parents=True)
    with h5py.File(src, "r") as fs, h5py.File(dst, "w") as fd:
        for c in fs:
            fd[c] = fs[c][:] * 3
    r["counts_path"], r["depth_reads"] = f"h5:{dst}", str(int(float(r["depth_reads"])) * 2)
    with open(tables / "measurements.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    track = r["assay"]
    full = onion_avg(tables, tmp_path / "full.h5", {"genome_dir": str(env["tables"].parent.parent /
                                                                      "genome")})
    out = tmp_path / "patched.h5"
    rep = PA.run(env["ref_avg"], tables, [track], out)
    assert rep[track] > 0
    _same(out, full)
    _same(out, env["ref_avg"], [t for t in h5py.File(out, "r") if t != track])
    merged = tmp_path / "merged"
    shutil.copytree(old, merged)
    shutil.rmtree(merged / target)
    shutil.copytree(new / target, merged / target)
    rs_full = rs_avg(env["ref_avg"], str(merged), tables, tmp_path / "rs_full.h5")
    rs_out = tmp_path / "rs_patched.h5"
    PA.run(env["rs_avg"], tables, [track], rs_out, [str(new), str(old)])
    _same(rs_out, rs_full)
    with pytest.raises(SystemExit, match="exists"):
        PA.run(env["ref_avg"], tables, [track], out)
