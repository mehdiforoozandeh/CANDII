#!/usr/bin/env python3
"""t399: the blind tables on extension counts, for the rows the blind pass reads (Nibi).

    python tools/t399/blind_tables.py tables --base <eic_v1_2_blind> --v13 <eic_v1_3 measurements.tsv>
        --ext-v13 <eic_v1_3 ext.tsv> --ext-nibi <ext of the blind tables, built on Nibi>
        --built <built ids.txt> --store <Nibi blind ext store> --landing <root of the eic_v1_3 copies>
        --out <tables dir>
    python tools/t399/blind_tables.py evalset --base <evalset.json> --tables <tables dir> --out <json>

`tables`: every row of `--base` (eic_v1_2_blind), with columns 1-39 unchanged. `counts_path`:
  - a row of eic_v1_3 (i.e. of eic_v1_2): `<landing>/<id>/counts.h5`, the copy of the eic_v1_3
    store file (Fir /scratch/mforooz/onion/measurements_ext), sha256 from eic_v1_3;
  - a row built on Nibi for this pass (`--built`, `extended_counts.py run` into `--store`, overlap
    gate passed): `<store>/<id>/counts.h5`, sha256 from its provenance.json;
  - any other row: `NOT_BUILT/<id>/counts.h5` beside the tables, which does not exist, so a read of
    it fails loudly. The blind pass reads no such row.
`ext.tsv`: the eic_v1_3 row where there is one, else the Nibi row (`extended_counts.py fraglen` on
the blind tables). The version is partial by construction; its name says so.

`evalset`: the blind eval set copied onto the new tables (regions, targets and pairs unchanged;
`tables`, `tables_dir`, `tables_sha256` replaced), after checking columns 1-39 match.
"""
from __future__ import annotations

import argparse
import csv
import json
import shutil
import sys
import time
from pathlib import Path

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))


def read_tsv(p):
    with open(p, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(p, rows, cols):
    with open(p, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def tables(a) -> int:
    from onion_data.read_starts import sha256_file
    base, out = Path(a.base), Path(a.out)
    if out.exists():
        raise SystemExit(f"{out} exists; a tables version is written once")
    rows = read_tsv(base / "measurements.tsv")
    cols = list(rows[0])
    v13 = {r["measurement_id"]: r for r in read_tsv(a.v13)}
    ext13 = {r["measurement_id"]: r for r in read_tsv(a.ext_v13)}
    extn = {r["measurement_id"]: r for r in read_tsv(a.ext_nibi)}
    built = [x.strip() for x in Path(a.built).read_text().split() if x.strip()]
    store, landing = Path(a.store), Path(a.landing)
    tmp = out.with_name(out.name + ".tmp")
    tmp.mkdir(parents=True)
    ext_rows, kinds, probs = [], {"eic_v1_3": 0, "built": 0, "not_built": 0}, []
    for r in rows:
        mid = r["measurement_id"]
        if mid in v13:
            r["counts_path"] = f"h5:{landing / mid / 'counts.h5'}"
            r["sha256"] = v13[mid]["sha256"]
            ext_rows.append(ext13[mid])
            kinds["eic_v1_3"] += 1
            continue
        ext_rows.append(extn[mid])
        if mid in built:
            prov = json.loads((store / mid / "provenance.json").read_text())
            if not prov.get("gate_passed"):
                probs.append(f"{mid}: overlap gate failed")
            r["counts_path"] = f"h5:{store / mid / 'counts.h5'}"
            r["sha256"] = prov["outputs"]["counts.h5"]["sha256"]
            kinds["built"] += 1
        else:
            r["counts_path"] = f"h5:{out / 'NOT_BUILT' / mid / 'counts.h5'}"
            r["sha256"] = ""
            kinds["not_built"] += 1
    missing = [m for m in built if m not in {r["measurement_id"] for r in rows}]
    if probs or missing:
        shutil.rmtree(tmp)
        raise SystemExit("\n".join(probs + [f"{m}: not in the base tables" for m in missing]))
    for f in base.iterdir():
        if f.is_file() and f.name not in ("measurements.tsv", "CHANGES.md", "build_info.json"):
            shutil.copy2(f, tmp / f.name)
    write_tsv(tmp / "measurements.tsv", rows, cols)
    write_tsv(tmp / "ext.tsv", ext_rows, list(ext_rows[0]))
    files = {f.name: sha256_file(f) for f in sorted(tmp.iterdir()) if f.is_file()}
    (tmp / "build_info.json").write_text(json.dumps(
        {"schema": 1, "tool": "tools/t399/blind_tables.py", "task": "t399",
         "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
         "base_tables": str(base), "v13_measurements": str(a.v13), "store": str(store),
         "landing": str(landing), "rows": kinds, "files_sha256": files}, indent=1) + "\n")
    (tmp / "CHANGES.md").write_text(
        f"# Tables {out.name}: the eic_v1_2_blind rows the t399 blind pass reads, on extension "
        f"counts\n\nBase `{base}`; columns 1-39 unchanged. Rows: {kinds['eic_v1_3']} from eic_v1_3 "
        f"(copies under `{landing}`), {kinds['built']} built on Nibi into `{store}`, "
        f"{kinds['not_built']} not built (counts_path under NOT_BUILT/, which does not exist). "
        f"Per-row extension: `ext.tsv`. Partial by construction; never train on it.\n")
    tmp.rename(out)
    print(f"[blind_tables] wrote {out}: {kinds}")
    return 0


def evalset(a) -> int:
    from minicandi.dataset import tables_sha256
    ev = json.loads(Path(a.base).read_text())
    tables_dir = Path(a.tables)

    def head(p):
        return [ln.split("\t")[:39] for ln in Path(p).read_text().splitlines()]

    old = Path(ev["tables_dir"]) / "measurements.tsv"
    if head(old) != head(tables_dir / "measurements.tsv"):
        raise SystemExit(f"columns 1-39 differ between {old} and {tables_dir}")
    ev.update(tables=tables_dir.name, tables_dir=str(tables_dir),
              tables_sha256=tables_sha256(tables_dir))
    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(ev, indent=1) + "\n")
    for name in ("scorable.tsv", "non_scorable_assays.tsv"):
        if (Path(a.base).parent / name).is_file():
            shutil.copy2(Path(a.base).parent / name, out.parent / name)
    print(f"[blind_tables] wrote {out} tables_sha256={ev['tables_sha256']}")
    return 0


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = p.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("tables")
    for k in ("base", "v13", "ext-v13", "ext-nibi", "built", "store", "landing", "out"):
        t.add_argument(f"--{k}", required=True)
    e = sub.add_parser("evalset")
    for k in ("base", "tables", "out"):
        e.add_argument(f"--{k}", required=True)
    a = p.parse_args(argv)
    return tables(a) if a.cmd == "tables" else evalset(a)


if __name__ == "__main__":
    sys.exit(main())
