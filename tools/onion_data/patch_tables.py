"""t403 -- a new tables version that replaces a few rebuilt rows of a frozen one.

    python patch_tables.py --base <tables> --measurements <store root> --work <work dir> \\
        --ids <ids file> [--drop <ids file>] [--ext-store <store root> --ext-rows <ext rows tsv>] \\
        [--ext-only <ids file>] --out <new tables dir> --note <text>

The base stays frozen; `--out` is written once (it must not exist).

REPLACED ROWS (`--ids`, one measurement id per line, each already a row of the base). The new row
is the rebuilt directory's `meta.json` (the measurements.tsv row that `align_views.py` writes), in
the base's column order, with
  * `lab`, `antibody`, `donor` empty in `meta.json` taken from the base row (the same experiment;
    eic_v1_2 filled them later with `fill_covariates.py`, which `meta.json` never sees);
  * the QC cells (`nsc rsc nrf pbc1 pbc2 frag_len`) empty in `meta.json` read from the rebuilt run
    directory under `--work` by `build_tables.qc_values` (the same rule as the base build);
  * `counts_path` = `h5:<store>/<id>/counts.h5` and `sha256` = the sha256 of that file, where the
    store is `--measurements`, or `--ext-store` when given (an extension-store version: the file's
    sha256 must equal the one its provenance.json records, and its overlap gate must have passed).
A replaced row's covariate value (`build_tables.VOCAB_FIELDS`) that is not in the base's
covariates.json vocabulary stops the build: covariates.json is copied as is.

DROPPED ROWS (`--drop`): rows that the rebuild cannot make (e.g. a crop arm longer than the new
reads). They leave measurements.tsv, and every line of another table file that names them in a
`measurement_id`, `a` or `b` column leaves that file too (pairs, scorable, missing, ...).

`--ext-rows` (extension versions): rows of `ext.tsv` that replace the base's rows with the same
`measurement_id`; dropped ids leave ext.tsv.

EXTENSION-ONLY ROWS (`--ext-only`, extension versions only): rows whose overlap counts did not
change, but whose extension counts were recounted because their `ext.tsv` extsize changed (e.g. a
control whose extsize is the mean over its treatments' fragment lengths, one of which was
rebuilt). The new row is the base row with only `counts_path` and `sha256` taken from
`--ext-store` (same gate and sha256 checks); `--ext-rows` must hold their new ext rows.

Every other file is copied byte for byte. `build_info.json` records the base, its files' sha256,
the replaced and dropped ids and the new files' sha256; `CHANGES.md` says what changed and why
(`--note`).
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import os
import shutil
import sys
import time
from pathlib import Path

TOOLS = Path(__file__).resolve().parents[1]
if str(TOOLS) not in sys.path:
    sys.path.insert(0, str(TOOLS))

from onion_data import build_tables as BT  # noqa: E402

FILLED_FROM_BASE = ("lab", "antibody", "donor")
QC_COLUMNS = tuple(BT.QC_FROM_JSON.values())
ID_COLUMNS = ("measurement_id", "a", "b")


def sha256_file(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read_ids(path) -> list:
    if not path:
        return []
    return [ln.strip() for ln in Path(path).read_text().splitlines() if ln.strip()]


def read_tsv_text(text: str) -> tuple:
    rd = csv.DictReader(io.StringIO(text), delimiter="\t")
    return list(rd.fieldnames or ()), list(rd)


def tsv_text(columns, rows) -> str:
    buf = io.StringIO()
    w = csv.DictWriter(buf, columns, delimiter="\t", lineterminator="\n", extrasaction="raise")
    w.writeheader()
    w.writerows(rows)
    return buf.getvalue()


def replaced_row(base_row: dict, columns: list, mdir: Path, work, store: Path,
                 ext: bool) -> dict:
    """The new measurements row of one rebuilt id (module doc, REPLACED ROWS)."""
    meta = json.loads((mdir / "meta.json").read_text())
    prov = json.loads((mdir / "provenance.json").read_text())
    row = {c: "" if meta.get(c) is None else str(meta.get(c)) for c in columns}
    for c in FILLED_FROM_BASE:
        if not row[c]:
            row[c] = base_row[c]
    mid = base_row["measurement_id"]
    if not all(row[c] for c in QC_COLUMNS):
        qc = BT.qc_values(work, row["experiment"], BT.unit_of(mid), BT.arm_of(mid), prov)
        for c in QC_COLUMNS:
            if not row[c] and c in qc:
                row[c] = qc[c]
    return point_at_store(row, store, ext)


def point_at_store(row: dict, store: Path, ext: bool) -> dict:
    """`row` with `counts_path` and `sha256` of `<store>/<id>/counts.h5`; in an extension store
    the file must be the one its provenance records, with a passed overlap gate."""
    mid = row["measurement_id"]
    counts = store / mid / "counts.h5"
    row["counts_path"] = f"h5:{counts}"
    row["sha256"] = sha256_file(counts)
    if ext:
        ep = json.loads((store / mid / "provenance.json").read_text())
        if not ep.get("gate_passed"):
            raise SystemExit(f"{mid}: the extension store's overlap gate did not pass")
        if ep["outputs"]["counts.h5"]["sha256"] != row["sha256"]:
            raise SystemExit(f"{mid}: {counts} is not the file its provenance records")
    return row


def check_vocab(rows, covariates: dict) -> list:
    """Replaced rows' covariate values missing from the base vocabulary (`covariates.json`
    `vocab`, written by `build_tables.covariates_spec`)."""
    vocab = covariates.get("vocab") or {}
    return [f"{r['measurement_id']}: {f} {r[f]!r} not in the vocabulary"
            for r in rows for f in BT.VOCAB_FIELDS if r.get(f) and r[f] not in vocab.get(f, [])]


def build(base, measurements, work, ids, drop, out, note, ext_store=None, ext_rows=None,
          ext_only=()) -> int:
    base, out = Path(base), Path(out)
    if out.exists():
        raise SystemExit(f"{out} exists; a tables version is written once")
    ext = ext_store is not None
    store = Path(ext_store if ext else measurements)
    cols, rows = read_tsv_text((base / BT.MEASUREMENTS).read_text())
    by_id = {r["measurement_id"]: r for r in rows}
    ext_only = list(ext_only)
    if ext_only and not ext:
        raise SystemExit("--ext-only needs --ext-store")
    unknown = [m for m in ids + drop + ext_only if m not in by_id]
    if unknown:
        raise SystemExit(f"not rows of {base}: {unknown}")
    both = (set(ids) & set(drop)) | (set(ext_only) & (set(ids) | set(drop)))
    if both:
        raise SystemExit(f"listed twice among replaced, dropped and ext-only: {sorted(both)}")
    new = {m: replaced_row(by_id[m], cols, Path(measurements) / m, work, store, ext) for m in ids}
    new.update({m: point_at_store(dict(by_id[m]), store, ext) for m in ext_only})
    cov = json.loads((base / BT.COVARIATES).read_text())
    probs = check_vocab(new.values(), cov)
    if probs:
        raise SystemExit("\n".join(probs))
    dropped = set(drop)
    texts = {BT.MEASUREMENTS: tsv_text(cols, [new.get(r["measurement_id"], r) for r in rows
                                              if r["measurement_id"] not in dropped])}
    removed = {}
    for f in sorted(base.iterdir()):
        if not f.is_file() or f.name in (BT.MEASUREMENTS, "CHANGES.md", BT.BUILD_INFO):
            continue
        if f.suffix == ".tsv" and dropped:
            c, rs = read_tsv_text(f.read_text())
            keep = [r for r in rs if not any(r.get(k) in dropped for k in ID_COLUMNS if k in c)]
            if len(keep) != len(rs):
                removed[f.name] = len(rs) - len(keep)
                texts[f.name] = tsv_text(c, keep)
    if ext:
        c, er = read_tsv_text((base / "ext.tsv").read_text())
        rep = {r["measurement_id"]: r for r in read_tsv_text(Path(ext_rows).read_text())[1]}
        miss = [m for m in ids + ext_only if m not in rep]
        if miss:
            raise SystemExit(f"--ext-rows lacks {miss}")
        texts["ext.tsv"] = tsv_text(c, [{k: rep.get(r["measurement_id"], r)[k] for k in c}
                                        for r in er if r["measurement_id"] not in dropped])
    tmp = out.with_name(out.name + ".tmp")
    tmp.mkdir(parents=True)
    for f in sorted(base.iterdir()):
        if f.is_file() and f.name not in texts and f.name not in ("CHANGES.md", BT.BUILD_INFO):
            shutil.copy2(f, tmp / f.name)
    for name, text in texts.items():
        (tmp / name).write_text(text)
    files = {f.name: sha256_file(f) for f in sorted(tmp.iterdir())}
    base_files = {f.name: sha256_file(f) for f in sorted(base.iterdir()) if f.is_file()}
    (tmp / BT.BUILD_INFO).write_text(json.dumps(
        {"schema": 1, "tool": "tools/onion_data/patch_tables.py", "task": "t403",
         "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
         "base_tables": str(base), "base_files_sha256": base_files, "store": str(store),
         "replaced": sorted(ids), "dropped": sorted(drop), "ext_only": sorted(ext_only),
         "lines_removed": removed,
         "note": note, "files_sha256": files}, indent=1) + "\n")
    changed = {m: [c for c in cols if new[m][c] != by_id[m][c]] for m in new}
    lines = [f"# Tables {out.name}: {base.name} with {len(ids)} rebuilt rows (t403)", "",
             note, "",
             f"Base: `{base}` (frozen, left untouched). Every file not named below is a byte copy.",
             "", f"Replaced rows ({len(ids)}), counts under `{store}`; columns that changed:"]
    lines += [f"- `{m}`: {', '.join(changed[m])}" for m in sorted(ids)]
    if ext_only:
        lines += ["", f"Extension-only rows ({len(ext_only)}): overlap unchanged, extension "
                  "counts recounted with a new extsize; columns that changed:"]
        lines += [f"- `{m}`: {', '.join(changed[m])}" for m in sorted(ext_only)]
    if drop:
        lines += ["", f"Dropped rows ({len(drop)}), no rebuilt counterpart:"]
        lines += [f"- `{m}`" for m in sorted(drop)]
        lines += ["", "Lines removed with them: " + (", ".join(f"{k} {v}" for k, v in
                                                                  sorted(removed.items())) or "none")]
    (tmp / "CHANGES.md").write_text("\n".join(lines) + "\n")
    os.replace(tmp, out)
    print(f"[patch_tables] wrote {out}: {len(ids)} replaced, {len(drop)} dropped, removed {removed}")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--base", required=True)
    ap.add_argument("--measurements", required=True)
    ap.add_argument("--work", required=True)
    ap.add_argument("--ids", required=True)
    ap.add_argument("--drop")
    ap.add_argument("--ext-store")
    ap.add_argument("--ext-rows")
    ap.add_argument("--ext-only")
    ap.add_argument("--out", required=True)
    ap.add_argument("--note", required=True)
    a = ap.parse_args(argv)
    if (a.ext_store is None) != (a.ext_rows is None):
        ap.error("--ext-store and --ext-rows go together")
    return build(a.base, a.measurements, a.work, read_ids(a.ids), read_ids(a.drop), a.out, a.note,
                 a.ext_store, a.ext_rows, read_ids(a.ext_only))


if __name__ == "__main__":
    sys.exit(main())
