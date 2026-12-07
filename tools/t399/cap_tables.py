#!/usr/bin/env python3
"""t399: the blind tables and eval set with the 51 blind targets at the t404 50 M read cap (Nibi).

    python tools/t399/cap_tables.py --base <eic_v1_3_blind_t399 dir> --cov <t404 cov_cap51.tsv>
        --cap-store <t404 store> --evalset <evalset_blind.json> --out <tables dir> --out-evalset <json>

Tables: a copy of `--base`. For each row of `--cov` (one per blind track), the target measurement
row gets the capped state, read from the t404 cap provenance (`<cap-store>/<id>.cap50000000/`):
  depth_reads     = the cov's depth_reads (50000000, as the t404 floor used); must equal the
                    provenance's lines_kept_total
  depth_fragments = round(old depth_fragments x new depth_reads / old depth_reads) (the row's own
                    reads-per-fragment ratio: 2 for paired-end ChIP and ATAC, 1 for DNase)
  counts_path     = h5:<cap counts.h5>, sha256 from the provenance
No other cell changes; the script checks that. The target's counts are never read by predict.py
(it hides the target); the depth enters through C' (covariates.meta reads depth_reads).
Eval set: `--evalset` with tables, tables_dir and tables_sha256 replaced; targets unchanged.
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


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    for k in ("base", "cov", "cap-store", "evalset", "out", "out-evalset"):
        p.add_argument(f"--{k}", required=True)
    a = p.parse_args(argv)
    from minicandi.dataset import tables_sha256
    from onion_data.read_starts import sha256_file
    base, out, store = Path(a.base), Path(a.out), Path(a.cap_store)
    if out.exists():
        raise SystemExit(f"{out} exists; a tables version is written once")
    rows = read_tsv(base / "measurements.tsv")
    cols = list(rows[0])
    by_id = {r["measurement_id"]: r for r in rows}
    orig = {m: dict(r) for m, r in by_id.items()}
    changed = {}
    for c in read_tsv(a.cov):
        mid = c["measurement_id"]
        r = by_id[mid]
        if (r.get("eic_track") or "").strip() not in ("", c["track"]):
            raise SystemExit(f"{mid}: eic_track {r['eic_track']} != {c['track']}")
        prov = json.loads((store / f"{mid}.cap50000000" / "provenance.json").read_text())
        new_d = int(c["depth_reads"])
        if prov["lines_kept_total"] != new_d or not prov["capped"]:
            raise SystemExit(f"{mid}: cov depth {new_d} vs lines_kept_total "
                             f"{prov['lines_kept_total']} (capped={prov['capped']})")
        old_d, old_f = float(r["depth_reads"]), float(r["depth_fragments"])
        r["depth_reads"] = str(new_d)
        r["depth_fragments"] = str(int(round(old_f * new_d / old_d)))
        r["counts_path"] = f"h5:{store / f'{mid}.cap50000000' / 'counts.h5'}"
        r["sha256"] = prov["outputs"]["counts.h5"]["sha256"]
        changed[mid] = {"track": c["track"], "depth_reads": [int(old_d), new_d],
                        "depth_fragments": [int(old_f), int(r["depth_fragments"])]}
    for m, r in by_id.items():
        diff = [k for k in cols if r[k] != orig[m][k]]
        allowed = {"depth_reads", "depth_fragments", "counts_path", "sha256"} if m in changed else set()
        if set(diff) - allowed:
            raise SystemExit(f"{m}: unexpected change in {sorted(set(diff) - allowed)}")
    tmp = out.with_name(out.name + ".tmp")
    tmp.mkdir(parents=True)
    for f in base.iterdir():
        if f.is_file() and f.name not in ("measurements.tsv", "CHANGES.md", "build_info.json"):
            shutil.copy2(f, tmp / f.name)
    with open(tmp / "measurements.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    files = {f.name: sha256_file(f) for f in sorted(tmp.iterdir()) if f.is_file()}
    (tmp / "build_info.json").write_text(json.dumps(
        {"schema": 1, "tool": "tools/t399/cap_tables.py", "task": "t399",
         "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
         "base_tables": str(base), "cov": str(a.cov), "cap_store": str(store),
         "changed_rows": changed, "files_sha256": files}, indent=1) + "\n")
    (tmp / "CHANGES.md").write_text(
        f"# Tables {out.name}: `{base.name}` with the {len(changed)} blind targets at the t404 "
        f"50 M read cap\n\nOnly depth_reads, depth_fragments, counts_path and sha256 of those rows "
        f"differ (build_info.json lists them). Never train on it.\n")
    tmp.rename(out)
    ev = json.loads(Path(a.evalset).read_text())
    ev.update(tables=out.name, tables_dir=str(out), tables_sha256=tables_sha256(out))
    oe = Path(a.out_evalset)
    oe.parent.mkdir(parents=True, exist_ok=True)
    oe.write_text(json.dumps(ev, indent=1) + "\n")
    for name in ("scorable.tsv", "non_scorable_assays.tsv"):
        if (Path(a.evalset).parent / name).is_file():
            shutil.copy2(Path(a.evalset).parent / name, oe.parent / name)
    print(f"[cap_tables] {len(changed)} rows capped; wrote {out} and {oe} "
          f"tables_sha256={ev['tables_sha256']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
