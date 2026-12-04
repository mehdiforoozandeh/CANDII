"""Store checks of Epi4D, read back from the written files (DESIGN.md section 3; pilot
`pilot_run.py::view_checks`).

    verify.check_measurement(store_root, measurement_id, expected=None) -> dict
                                                    # {"ok", "failures", "checks"}
    verify.merge(store_root) -> Path                                # MANIFEST.tsv from MANIFEST.d
    python -m epi4d verify --config <json> [--ids <file>] [--merge] [--catalogue <dir>]

Checks per measurement (each failure is one printed line `FAIL <measurement_id> <check>: ...`):
  manifest       `MANIFEST.d/<measurement_id>.tsv` exists, every h5 under `<measurement_id>/` is
                 in it, and every view has its 2 halves in it;
  expected_views every view id of `<measurement_id>/meta.json`, and of `expected` (with
                 `--catalogue`: the catalogue's view list at the registry's versions), has rows
                 in the manifest;
  path           every row's path equals `ids.view_path(view_id[, half])`;
  sha256         every row's file exists with its bytes and sha256;
  attrs          the h5 attrs `view_id` and `seed` equal the row's view_id and `ids.seed`;
  halves_sum     pr1 + pr2 == the view on every bin, starts and extended, for every view;
  nesting        base >= depth50 >= depth25 >= depth10 on every bin, starts and extended
                 (the nested ladder of decision A25), for the rungs present;
  totals         the start total of each file equals its main-chromosome line count minus its
                 off-grid starts (a start in a chromosome's last partial bin), in the h5 attrs
                 (`n_main - n_off_grid`) and in `<measurement_id>/meta.json`;
  base_lines     the base view's line count equals the prep stage's base line count (meta.json).
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import h5py
import numpy as np

try:
    from . import config as _config
    from . import ids as _ids
    from . import store as _store
except ImportError:  # run as a script
    import config as _config  # type: ignore
    import ids as _ids  # type: ignore
    import store as _store  # type: ignore

LADDER = ("base", "depth50", "depth25", "depth10")
GROUPS = ("starts", "extended")


def _half_of(name: str) -> str | None:
    for h in _ids.HALVES:
        if name.endswith(f".{h}.h5"):
            return h
    return None


def check_measurement(store_root, measurement_id, expected=None) -> dict:
    """`expected`: view ids that must be in the manifest, besides those of meta.json."""
    store = Path(store_root)
    mid = measurement_id
    fails: list[str] = []
    checks: dict[str, bool] = {}

    def fail(check, msg):
        fails.append(f"FAIL {mid} {check}: {msg}")
        checks[check] = False

    def ok(check):
        checks.setdefault(check, True)

    rows = _store.read_manifest(_store.manifest_path(store, mid))
    if not rows:
        fail("manifest", f"{_store.manifest_path(store, mid)} is missing or empty")
        return {"measurement_id": mid, "ok": False, "failures": fails, "checks": checks}
    ok("manifest")
    listed = {r["path"] for r in rows}
    for p in sorted((store / mid).glob("*.h5")):
        rel = p.relative_to(store).as_posix()
        if rel not in listed:
            fail("manifest", f"{rel} is not in the manifest")
    by_view: dict[str, dict] = {}
    for r in rows:
        vid, rel = r["view_id"], r["path"]
        try:
            m2, view, _ver = _ids.parse_view_id(vid)
            half = _half_of(Path(rel).name)
            want = _ids.view_path(store, vid, half).relative_to(store).as_posix()
        except ValueError as e:
            fail("path", f"{rel}: {e}")
            continue
        if m2 != mid or rel != want:
            fail("path", f"{rel} is not ids.view_path ({want})")
            continue
        ok("path")
        p = store / rel
        if not p.exists():
            fail("sha256", f"{rel} is missing")
            continue
        if str(p.stat().st_size) != r["bytes"] or _ids.sha256_file(p) != r["sha256"]:
            fail("sha256", f"{rel}: bytes or sha256 differ from the manifest")
            continue
        ok("sha256")
        with h5py.File(p, "r") as f:
            va, sa = f.attrs.get("view_id"), f.attrs.get("seed")
            va = va.decode() if isinstance(va, bytes) else va
            if va != vid or sa is None or int(sa) != _ids.seed(vid):
                fail("attrs", f"{rel}: view_id {va!r} seed {sa!r}")
            else:
                ok("attrs")
        by_view.setdefault(vid, {})[half or "view"] = p
    smeta = {}
    mpath = store / mid / "meta.json"
    if mpath.exists():
        smeta = json.loads(mpath.read_text())
    else:
        fail("totals", f"{mid}/meta.json is missing")
    views_meta = smeta.get("views", {})
    have = {r["view_id"] for r in rows}
    absent = sorted((set(views_meta) | set(expected or ())) - have)
    if absent:
        fail("expected_views", f"not in the manifest: {', '.join(absent)}")
    else:
        ok("expected_views")
    ladder = {}
    for vid, parts in sorted(by_view.items()):
        _m, view, _v = _ids.parse_view_id(vid)
        if set(parts) != {"view", "pr1", "pr2"}:
            fail("manifest", f"{vid}: files {sorted(parts)}, expected view, pr1, pr2")
            continue
        fs = {k: h5py.File(p, "r") for k, p in parts.items()}
        try:
            keys = {k: {g: sorted(f[g]) for g in GROUPS} for k, f in fs.items()}
            totals = {k: 0 for k in fs}
            if not keys["view"] == keys["pr1"] == keys["pr2"]:
                fail("halves_sum", f"{vid}: chromosome sets differ between the view and its halves")
            else:
                bad = []
                for g in GROUPS:
                    for c in keys["view"][g]:
                        x = {k: np.asarray(f[g][c], np.int64) for k, f in fs.items()}
                        if g == "starts":
                            for k in fs:
                                totals[k] += int(x[k].sum())
                        if not np.array_equal(x["pr1"] + x["pr2"], x["view"]):
                            bad.append(f"{g}/{c}")
                        del x
                if bad:
                    fail("halves_sum", f"{vid}: pr1 + pr2 != view on {', '.join(bad[:5])}")
                else:
                    ok("halves_sum")
                vm = views_meta.get(vid, {})
                for k, f in fs.items():
                    on_grid = int(f.attrs.get("n_main", -1)) - int(f.attrs.get("n_off_grid", 0))
                    km = vm.get(k, {})
                    meta_on = (None if km.get("main_chrom_lines") is None
                               else int(km["main_chrom_lines"]) - int(km.get("n_off_grid", 0)))
                    if totals[k] != on_grid or meta_on is None or totals[k] != meta_on:
                        fail("totals", f"{parts[k].name}: starts total {totals[k]}, attrs "
                                       f"n_main - n_off_grid {on_grid}, meta.json {meta_on}")
                    else:
                        ok("totals")
                if view == "base":
                    prep = (smeta.get("prep_lines") or {}).get("base")
                    if prep is not None:
                        got = vm.get("view", {}).get("lines")
                        if got is None or int(got) != int(prep):
                            fail("base_lines", f"{vid}: {got} lines, prep base lines {prep}")
                        else:
                            ok("base_lines")
        finally:
            for f in fs.values():
                f.close()
        if view in LADDER:
            ladder[view] = parts["view"]
    rungs = [v for v in LADDER if v in ladder]
    if len(rungs) > 1:
        fs = {v: h5py.File(ladder[v], "r") for v in rungs}
        try:
            for a, b in zip(rungs, rungs[1:]):
                bad = []
                for g in GROUPS:
                    for c in fs[b][g]:
                        if c not in fs[a][g] or not np.all(
                                np.asarray(fs[a][g][c], np.int64) >= np.asarray(fs[b][g][c], np.int64)):
                            bad.append(f"{g}/{c}")
                if bad:
                    fail("nesting", f"{a} < {b} on {', '.join(bad[:5])}")
                else:
                    ok("nesting")
        finally:
            for f in fs.values():
                f.close()
    return {"measurement_id": mid, "ok": not fails, "failures": fails, "checks": checks}


def merge(store_root) -> Path:
    """`MANIFEST.tsv` = every `MANIFEST.d/*.tsv` row, sorted by path (written only when changed)."""
    store = Path(store_root)
    rows = []
    for p in sorted((store / "MANIFEST.d").glob("*.tsv")):
        rows.extend(_store.read_manifest(p))
    out = store / "MANIFEST.tsv"
    _store.write_if_changed(out, _store.manifest_text(rows))
    return out


def _read_ids(path) -> list[str]:
    out = []
    for line in Path(path).read_text().splitlines():
        v = line.split("\t")[0].strip()
        if v and not v.startswith("#") and v != "measurement_id":
            out.append(v)
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="epi4d verify", description=__doc__.split("\n\n")[0])
    ap.add_argument("--config", required=True)
    ap.add_argument("--ids", help="file of measurement ids (first column; default: every "
                                  "MANIFEST.d entry)")
    ap.add_argument("--merge", action="store_true", help="also write store/MANIFEST.tsv")
    ap.add_argument("--catalogue", help="catalogue dir: also require each measurement's views")
    a = ap.parse_args(argv)
    cfg = _config.load(a.config)
    store = Path(cfg["store"])
    mids = (_read_ids(a.ids) if a.ids
            else sorted(p.stem for p in (store / "MANIFEST.d").glob("*.tsv")))
    cat = reg = None
    if a.catalogue:
        from . import catalogue as _catalogue
        cat = _catalogue.load(a.catalogue)
        reg = cat.registry()
    n_bad = 0
    for mid in mids:
        exp = None
        if cat is not None and mid in cat.measurements:
            exp = [_ids.view_id(mid, v, reg[v]["version"]) for v in cat.views(mid)]
        r = check_measurement(store, mid, exp)
        for line in r["failures"]:
            print(line)
        n_bad += not r["ok"]
    if a.merge:
        print(f"merged {merge(store)}")
    print(f"verified {len(mids)} failed {n_bad}")
    return 1 if n_bad else 0


if __name__ == "__main__":
    sys.exit(main())
