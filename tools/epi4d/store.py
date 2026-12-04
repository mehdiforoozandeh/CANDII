"""Count stage of Epi4D: scan every view tagAlign (and its 2 halves) into the store (DESIGN.md
sections 1 and 3; SPEC.md section 4).

    rows = store.write(m, cfg, meta)     # m = Catalogue.measurement(...) (+ "users" for a control)
    store.write_manifest(store_root, measurement_id, rows)

Generalizes `cruxvault/results/t399/pilot/pilot_run.py::build` (count part), `write_view` and
`scan_view`. The scan is `tools/onion_data/read_starts.py::scan(..., ext=(shift, extsize))`, the
builder whose extended counts the pilot's gate (b) matched against MACS2 treat_pileup with 0
differing bins.

Layout under `cfg["store"]` (pinned): `<measurement_id>/<view>.v<version>.h5` and
`.pr1.h5` / `.pr2.h5` (`ids.view_path`), `<measurement_id>/meta.json`,
`<measurement_id>/steps_count.tsv`, and `MANIFEST.d/<measurement_id>.tsv` (`path, bytes, sha256,
view_id`; `path` is relative to the store root). Each h5 has `starts/<chrom>` [n_bins, 2]
(plus, minus) and `extended/<chrom>` [n_bins], uint16 when every value of the group fits, else
uint32. Attrs hold no absolute path and no time, so 2 clusters write the same bytes.

Extension rule (pilot `build`; `extended_counts.py` FRAGLEN rules):
  accessibility: the assay's `ext_shift`, `ext_extsize` (-75, 150);
  ChIP-seq (histone, TF): (0, fraglen), with fraglen = `meta["view_fraglen"][view]` when the
    reads stage re-estimated it for that view (crop, pe2se), else `meta["fraglen"]`;
  control: rule 4, the rounded mean (chip.wdl) of the pooled fraglen of every ChIP-seq user
    (`m["users"]`, read from `<work>/<user>/meta.json`); when no user is in scope (decision
    A32), the one constant CONTROL_FALLBACK_FRAGLEN, which does not depend on what else is
    built; the h5 attr `fraglen_source` is then `fallback_constant`.

Provenance is required: `write` raises when the code commit resolves to `unknown` or the
config's `sif_sha256` is empty. A view is skipped only when its 3 files match their manifest
rows AND their attrs `tagalign`, `input_md5`, `ext_shift` and `ext_extsize` equal what the
current prep meta.json gives; a redone prep (a new fraglen, new inputs) forces a recount.

CONTROL_FALLBACK_FRAGLEN = 160: the rounded median of the 16 pooled ChIP-seq fraglens of the
pilot (`cruxvault/results/t399/pilot/closeout/collect/experiments.tsv`, rows with kind `chip`):
sorted 105, 110, 120, 125, 135, 140, 140, 145, 175, 180, 185, 208, 218, 230, 255, 262; the
median of an even count is the mean of the 8th and 9th values, (145 + 175) / 2 = 160.
"""
from __future__ import annotations

import csv
import io
import json
import os
import re
import resource
import subprocess
import sys
import time
from pathlib import Path

import h5py
import numpy as np

_TOOLS = Path(__file__).resolve().parents[1]
if str(_TOOLS) not in sys.path:
    sys.path.insert(0, str(_TOOLS))

from onion_data import read_starts as RS  # noqa: E402

try:
    from . import ids as _ids
    from . import registry as _registry
except ImportError:  # run as a script
    import ids as _ids  # type: ignore
    import registry as _registry  # type: ignore

MAIN = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
RESOLUTION = RS.RES
MANIFEST_COLUMNS = ("path", "bytes", "sha256", "view_id")
STEP_COLUMNS = ("experiment", "stage", "step", "view", "wall_s", "rss_kb")
CHIP_CLASSES = ("narrow_histone", "broad_histone", "TF")
ACCESS_EXT = (-75, 150)
COUNT_RULE = ("starts: 5' base // 25 per strand; extended: MACS2 treat_pileup without --SPMR at "
              "base 25 i + 12 (t400 EXT_RULE)")
CONTROL_FALLBACK_FRAGLEN = 160  # module doc: median of the pilot ChIP-seq fraglens
PARTS = (None,) + _ids.HALVES  # the view itself, then its 2 halves


# --------------------------------------------------------------------------- small helpers

def sizes_main(chrsz) -> dict:
    """{chrom: length} of chr1..chr22, chrX, chrY found in the chrom sizes file, in that order."""
    s = {}
    with open(chrsz) as f:
        for line in f:
            p = line.split()
            if len(p) >= 2:
                s[p[0]] = int(p[1])
    return {c: s[c] for c in MAIN if c in s}


def chip_mean(vals) -> int:
    """chip.wdl's pooled fragment length: the rounded mean (`extended_counts.chip_mean`)."""
    return int(round(sum(vals) / len(vals)))


def read_manifest(path) -> list[dict]:
    path = Path(path)
    if not path.exists():
        return []
    with open(path, newline="") as f:
        return [dict(r) for r in csv.DictReader(f, delimiter="\t")]


def manifest_text(rows) -> str:
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=MANIFEST_COLUMNS, delimiter="\t", lineterminator="\n",
                       extrasaction="ignore")
    w.writeheader()
    w.writerows(sorted(rows, key=lambda r: r["path"]))
    return buf.getvalue()


def write_if_changed(path, text: str) -> bool:
    """Write `text` atomically unless the file already holds it. Returns True when written."""
    path = Path(path)
    if path.exists() and path.read_text() == text:
        return False
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = Path(str(path) + ".tmp")
    tmp.write_text(text)
    os.replace(tmp, path)
    return True


def manifest_path(store_root, measurement_id) -> Path:
    return Path(store_root) / "MANIFEST.d" / f"{measurement_id}.tsv"


def write_manifest(store_root, measurement_id, rows) -> bool:
    """`MANIFEST.d/<measurement_id>.tsv`, rows sorted by path; untouched when unchanged."""
    return write_if_changed(manifest_path(store_root, measurement_id), manifest_text(rows))


def code_commit() -> str:
    """The commit of the code: $EPI4D_CODE_COMMIT, else the `<code>/<sha>/tools/epi4d` directory
    name that `push_kit.sh` makes, else `git rev-parse HEAD`, else `unknown`."""
    env = os.environ.get("EPI4D_CODE_COMMIT", "").strip()
    if env:
        return env
    for p in Path(__file__).resolve().parents:
        if re.fullmatch(r"[0-9a-f]{40}", p.name):
            return p.name
    try:
        r = subprocess.run(["git", "-C", str(_TOOLS), "rev-parse", "HEAD"], capture_output=True,
                           text=True, timeout=10)
        if r.returncode == 0 and r.stdout.strip():
            return r.stdout.strip()
    except (OSError, subprocess.SubprocessError):
        pass
    return "unknown"


def view_versions(m: dict) -> dict:
    """{view: version}: `m["view_versions"]` when the caller set it (build.py, from the catalogue's
    views.tsv), else the highest version of each recipe in `registry.recipes()`."""
    if m.get("view_versions"):
        return {k: int(v) for k, v in m["view_versions"].items()}
    out: dict[str, int] = {}
    for r in _registry.recipes():
        out[r["view"]] = max(out.get(r["view"], 0), int(r["version"]))
    return out


# --------------------------------------------------------------------------- extension rule

def _read_json(path):
    with open(path) as f:
        return json.load(f)


def control_user_fraglens(m: dict, cfg: dict) -> dict[str, int]:
    """{user: pooled fraglen} from `<work>/<user>/meta.json` of every ChIP-seq user of a control
    (`m["users"]`, set by `build.measurement`; submit.py makes the control's count wait on every
    user's prep, decision A42). Raises, naming every user at fault, when `m` has no `users` list,
    or a user has no prep meta.json or no fraglen in it. {} when the control has no user (the
    caller then uses CONTROL_FALLBACK_FRAGLEN)."""
    mid = m["measurement_id"]
    if "users" not in m:
        raise KeyError(f"{mid}: the control has no users list; build.measurement sets it from "
                       "Catalogue.users")
    work = Path(cfg["work"])
    users = list(m["users"])
    missing = [u for u in users if not (work / u / "meta.json").exists()]
    if missing:
        raise FileNotFoundError(f"{mid}: {len(missing)} of {len(users)} control users have no prep "
                                f"meta.json under {work}: {', '.join(missing)}")
    out, nofl = {}, []
    for u in users:
        fl = _read_json(work / u / "meta.json").get("fraglen")
        if fl is None:
            nofl.append(u)
        else:
            out[u] = int(fl)
    if nofl:
        raise ValueError(f"{mid}: control users with no fraglen in their prep meta.json: "
                         f"{', '.join(nofl)}")
    return out


def ext_for(m: dict, cfg: dict, meta: dict, view: str = "base") -> tuple[int, int, str]:
    """(shift, extsize, fraglen_source) of a view (module doc, extension rule)."""
    cls = m.get("assay_class")
    a = m.get("assay_row") or {}
    if cls == "accessibility":
        try:
            ext = (int(a["ext_shift"]), int(a["ext_extsize"]))
        except (KeyError, TypeError, ValueError):
            ext = ACCESS_EXT
        if ext != ACCESS_EXT:
            raise ValueError(f"{m['measurement_id']}: accessibility ext {ext} is not {ACCESS_EXT}")
        return ext[0], ext[1], "access_fixed"
    if cls in CHIP_CLASSES:
        vf = (meta.get("view_fraglen") or {}).get(view)
        if vf is not None:
            return 0, int(vf), f"xcor_{view}"
        if meta.get("fraglen") is None:
            raise ValueError(f"{m['measurement_id']}: no fraglen in meta.json")
        return 0, int(meta["fraglen"]), "xcor"
    if cls == "control":
        fl = control_user_fraglens(m, cfg)
        if fl:
            return 0, chip_mean(list(fl.values())), "control_mean:" + ",".join(
                f"{u}={f}" for u, f in fl.items())
        return 0, CONTROL_FALLBACK_FRAGLEN, "fallback_constant"
    raise ValueError(f"{m.get('measurement_id')}: unknown assay_class {cls!r}")


# --------------------------------------------------------------------------- h5

def write_view(path, res, attrs) -> None:
    """starts/<chrom> [n, 2] (plus, minus) and extended/<chrom> [n]; uint16 when the whole group
    fits, else uint32; chunked, gzip 4 + shuffle (pilot `write_view`). Atomic."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = Path(str(path) + ".tmp")
    with h5py.File(tmp, "w") as f:
        for grp in ("starts", "extended"):
            g = f.create_group(grp)
            big = any(v.size and int(v.max()) > 65535 for v in res[grp].values())
            for c, v in res[grp].items():
                g.create_dataset(c, data=v.astype(np.uint32 if big else np.uint16),
                                 chunks=(max(1, min(4096, len(v))),) + v.shape[1:],
                                 compression="gzip", compression_opts=4, shuffle=True)
        for k in sorted(attrs):
            f.attrs[k] = attrs[k]
    os.replace(tmp, path)


def scan_view(ta, sizes, ext, out, attrs) -> dict:
    """Scan one tagAlign and write its h5 (pilot `scan_view`; `tagalign` attr is the file name)."""
    res = RS.scan([str(ta)], sizes, ext=ext)
    a = dict(attrs)
    a.update({"tagalign": Path(ta).name, "ext_shift": int(ext[0]), "ext_extsize": int(ext[1]),
              "n_lines": int(res["n_lines"]), "n_main": int(res["n_main"]),
              "n_off_grid": int(res["n_off_grid"]),
              "n_reads_strand": np.asarray(res["n_reads_strand"], np.int64),
              "resolution": RESOLUTION, "count_rule": COUNT_RULE})
    write_view(out, res, a)
    return res


class Steps:
    """`steps_count.tsv` (pilot columns); written only when a step ran."""

    def __init__(self, path, mid, stage="count"):
        self.path, self.mid, self.stage = Path(path), mid, stage
        self.rows = read_manifest(self.path) if self.path.exists() else []

    def add(self, step, view, wall, rss_kb=""):
        self.rows.append({"experiment": self.mid, "stage": self.stage, "step": step, "view": view,
                          "wall_s": round(wall, 1), "rss_kb": rss_kb})
        buf = io.StringIO()
        w = csv.DictWriter(buf, fieldnames=STEP_COLUMNS, delimiter="\t", lineterminator="\n",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(self.rows)
        write_if_changed(self.path, buf.getvalue())
        print(f"[{time.strftime('%H:%M:%S')}] {self.mid} {step} {view} {wall:.1f}s", flush=True)


# --------------------------------------------------------------------------- write

def _parts_of(meta, view):
    """[(half or None, tagAlign path)] of a view: the view, then pr1, pr2."""
    ta = meta["views"][view]
    halves = (meta.get("halves") or {}).get(view)
    if not halves or len(halves) != 2:
        raise ValueError(f"{meta.get('measurement_id')}: view {view} has no 2 halves in meta.json")
    return [(None, ta), ("pr1", halves[0]), ("pr2", halves[1])]


def _row(store_root, path, vid) -> dict:
    p = Path(path)
    return {"path": p.relative_to(store_root).as_posix(), "bytes": str(p.stat().st_size),
            "sha256": _ids.sha256_file(p), "view_id": vid}


def _attr(v):
    return v.decode() if isinstance(v, bytes) else (int(v) if isinstance(v, np.integer) else v)


def _intact(store_root, vid, old: dict, want: dict) -> bool:
    """The view and both halves exist, match their manifest rows (size and sha256), and carry the
    attrs `want` gives per part ({half or "view": {attr: value}})."""
    for half in PARTS:
        p = _ids.view_path(store_root, vid, half)
        r = old.get(p.relative_to(store_root).as_posix())
        if r is None or not p.exists() or str(p.stat().st_size) != r["bytes"]:
            return False
        if _ids.sha256_file(p) != r["sha256"]:
            return False
        with h5py.File(p, "r") as f:
            if any(_attr(f.attrs.get(k)) != v for k, v in want[half or "view"].items()):
                return False
    return True


def write(m: dict, cfg: dict, meta: dict, views=None) -> list[dict]:
    """Scan every requested view and its 2 halves into the store; return the manifest rows of the
    measurement (old rows of views not rebuilt are kept). A view whose 3 files exist and match
    their `MANIFEST.d` rows is skipped. `views` defaults to `m["views"]`; each must be in
    `meta["views"]`. Writes `<mid>/meta.json` and `steps_count.tsv`; the caller writes the
    manifest (`write_manifest`)."""
    mid = m["measurement_id"]
    if meta.get("measurement_id", mid) != mid:
        raise ValueError(f"meta.json is for {meta['measurement_id']}, not {mid}")
    store = Path(cfg["store"])
    views = list(views if views is not None else m["views"])
    missing = [v for v in views if v not in (meta.get("views") or {})]
    if missing:
        raise ValueError(f"{mid}: views without a tagAlign in meta.json: {', '.join(missing)}")
    versions = view_versions(m)
    sizes = sizes_main(cfg["chrsz"])
    old = {r["path"]: r for r in read_manifest(manifest_path(store, mid))}
    rows = dict(old)
    steps = Steps(store / mid / "steps_count.tsv", mid)
    mpath = store / mid / "meta.json"
    smeta = _read_json(mpath) if mpath.exists() else {}
    smeta.update({"measurement_id": mid, "assay": m.get("assay"),
                  "assay_class": m.get("assay_class"), "paired_end": meta.get("paired_end"),
                  "fraglen": meta.get("fraglen"), "prep_lines": meta.get("lines", {}),
                  "inputs_md5": meta.get("inputs_md5", {})})
    smeta.setdefault("views", {})
    commit = code_commit()
    if commit == "unknown":
        raise ValueError(f"{mid}: the code commit is unknown; set EPI4D_CODE_COMMIT or run from "
                         f"the push_kit code tree")
    if not str(cfg.get("sif_sha256") or "").strip():
        raise ValueError(f"{mid}: the config's sif_sha256 is empty")
    input_md5 = json.dumps(meta.get("inputs_md5", {}), sort_keys=True)
    for view in views:
        vid = _ids.view_id(mid, view, versions[view])
        shift, size, src = ext_for(m, cfg, meta, view)
        want = {(h or "view"): {"tagalign": Path(ta).name, "input_md5": input_md5,
                                "ext_shift": int(shift), "ext_extsize": int(size)}
                for h, ta in _parts_of(meta, view)}
        if _intact(store, vid, old, want):
            print(f"skip {vid}: 3 files match the manifest and the prep meta.json", flush=True)
            continue
        seed = int((meta.get("seeds") or {}).get(view, _ids.seed(vid)))
        if seed != _ids.seed(vid):
            raise ValueError(f"{vid}: meta seed {seed} is not ids.seed(view_id) {_ids.seed(vid)}")
        base_attrs = {
            "view_id": vid, "view": view, "recipe_version": int(versions[view]), "seed": seed,
            "measurement_id": mid, "assay": m.get("assay", ""), "kind": m.get("assay_class", ""),
            "image_sha256": cfg.get("sif_sha256", ""), "code_commit": commit,
            "input_md5": input_md5,
            "fraglen_source": src,
        }
        if view == "pe2se":
            base_attrs["pe2se_source"] = str(meta.get("pe2se_source") or m.get("pe2se_source") or "")
        vstats = {}
        for half, ta in _parts_of(meta, view):
            out = _ids.view_path(store, vid, half)
            a = dict(base_attrs, half=half or "")
            t0 = time.time()
            res = scan_view(ta, sizes, (shift, size), out, a)
            rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
            steps.add("scan", view + (f".{half}" if half else ""), time.time() - t0, rss)
            vstats[half or "view"] = {
                "lines": int(res["n_lines"]), "main_chrom_lines": int(res["n_main"]),
                "n_off_grid": int(res["n_off_grid"]),
                "starts_total": int(sum(int(x.sum()) for x in res["starts"].values())),
                "file": out.name, "tagalign": Path(ta).name}
            del res
            r = _row(store, out, vid)
            rows[r["path"]] = r
        smeta["views"][vid] = dict(vstats, ext=[shift, size], fraglen_source=src, view_name=view)
    write_if_changed(mpath, json.dumps(smeta, indent=1, sort_keys=True) + "\n")
    return [rows[k] for k in sorted(rows)]
