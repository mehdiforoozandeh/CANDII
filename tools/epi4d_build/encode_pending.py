"""Step E, second pass: resolve the BAM inputs of the build-list rows that the t405 tables do not
cover (`configs/epi4d_build/encode/pending.tsv`), with the t405 inputs code and its rules.

    python tools/epi4d_build/encode_pending.py table            # laptop: writes pending_resolve/
    python tools/epi4d_build/encode_pending.py resolve --cache <dir> --units <survey units.tsv> \
        --dir <pending_resolve dir>                             # cluster login node (network)
    python tools/epi4d_build/encode_pending.py merge            # laptop: inputs_pending.tsv etc.

`table` writes `pending_resolve/measurements.tsv`: the 4,893 measurements of the build catalogue
plus the 1,079 pending rows, the latter in the t405 measurements format (measurement_id from
`epi4d.ids.measurement_id`, assay_class from assays.tsv, run_type from the R6 layout, read_length
from R6, component = uid). The whole build list goes in, so that a control that is already in
scope is seen as in scope (the t405 rule for control units).

`resolve` runs `epi4d.inputs.build` on that table with the cached ENCODE and IHEC answers of the
t405 run (a cache miss is fetched with the t405 User-Agent) and the t405 survey unit table, with
an empty 10% sample (`sample10` is 0 in the build catalogue). Writes `inputs_all.tsv`,
`build_spec_all.tsv` and `unresolved_all.tsv` into `--dir`.

`merge` keeps the rows of the pending measurements: `inputs_pending.tsv` (their inputs, and the
inputs of any control outside the build list that they use and that the catalogue lacks) and
`unbuildable.tsv` (a pending row the t405 rules cannot resolve, with the t405 reason).
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
OUT = REPO / "configs" / "epi4d_build" / "encode"
PR = OUT / "pending_resolve"
MCOLS = ("measurement_id", "uid", "source", "accession", "cell_key", "assay", "assay_class", "lab",
         "project", "donor", "run_type", "read_length", "rl_bin", "component")


def read(path):
    with open(path, newline="") as f:
        r = csv.DictReader(f, delimiter="\t")
        return list(r.fieldnames), [dict(x) for x in r]


def write(path, cols, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, list(cols), delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def table() -> int:
    sys.path.insert(0, str(REPO / "tools"))
    from epi4d import ids
    _, built = read(OUT / "catalogue" / "measurements.tsv")
    _, pend = read(OUT / "pending.tsv")
    _, old = read(REPO / "configs" / "epi4d_v1" / "measurements.tsv")
    _, assays = read(OUT / "catalogue" / "assays.tsv")
    cls = {a["assay"]: a["assay_class"] for a in assays}
    old_by_uid = {m["uid"]: m for m in old}
    rows = list(built)
    for p in pend:
        uid = p["id"]
        if uid in old_by_uid:  # the 25 rows t405 set aside: its own row
            rows.append(old_by_uid[uid])
            continue
        src, acc = uid.split("|", 1)
        rl = p["read_length"]
        rl = str(int(float(rl))) if rl not in ("", "nan") else ""
        rows.append({"measurement_id": ids.measurement_id(uid), "uid": uid, "source": src,
                     "accession": acc, "cell_key": p["cell_key"], "assay": p["assay"],
                     "assay_class": cls[p["assay"]], "lab": p["lab"],
                     "project": "ENCODE" if src == "ENCODE" else p["lab"], "donor": p["donor"],
                     "run_type": p["layout"], "read_length": rl, "rl_bin": p["rl_bin"],
                     "component": uid})
    mids = [r["measurement_id"] for r in rows]
    assert len(set(mids)) == len(mids), "duplicate measurement_id"
    write(PR / "measurements.tsv", MCOLS, sorted(rows, key=lambda r: r["measurement_id"]))
    write(PR / "assays.tsv", list(assays[0].keys()), assays)
    (PR / "pending_ids.txt").write_text(
        "".join(ids.measurement_id(p["id"]) + "\n" for p in pend))
    print(f"measurements {len(rows)} (built {len(built)}, pending {len(pend)})")
    return 0


def resolve(a) -> int:
    from epi4d import inputs as I
    d = Path(a.dir)
    _, ms = I.read_tsv(d / "measurements.tsv")
    _, ar = I.read_tsv(d / "assays.tsv")
    cache = I.Cache(a.cache, offline=a.offline)
    enc = I.EncodeIndex.fetch(cache)
    epi = I.EpiIndex.fetch(cache, ms)
    inputs, spec, unresolved, notes = I.build(ms, {r["assay"]: r for r in ar}, enc, epi,
                                              I._component_map(a.units), sample=set())
    I.write_tsv(d / "inputs_all.tsv", I.INPUT_COLUMNS, inputs)
    I.write_tsv(d / "build_spec_all.tsv", I.TABLES["build_spec"], spec)
    I.write_tsv(d / "unresolved_all.tsv", I.UNRESOLVED_COLUMNS, unresolved)
    for k, v in sorted(notes.items()):
        print(f"note {k}: {v}")
    print(f"measurements {len(ms)} build_spec {len(spec)} unresolved {len(unresolved)} "
          f"inputs {len(inputs)}")
    return 0


def merge() -> int:
    pend = {x.strip() for x in open(PR / "pending_ids.txt") if x.strip()}
    _, ins = read(PR / "inputs_all.tsv")
    _, spec = read(PR / "build_spec_all.tsv")
    _, unr = read(PR / "unresolved_all.tsv")
    _, cat_in = read(OUT / "catalogue" / "inputs.tsv")
    _, ms = read(PR / "measurements.tsv")
    have = {r["unit_id"] for r in cat_in}
    built = {m["measurement_id"] for m in ms} - pend
    sp = {r["measurement_id"]: r for r in spec if r["measurement_id"] in pend}
    used = {r["control_unit"] for r in sp.values() if r["control_unit"]}
    # the pending measurements' inputs, and the outside controls they use that the catalogue lacks
    keep = [r for r in ins if r["unit_id"] in sp
            or (r["in_scope"] == "0" and r["unit_id"] in used and r["unit_id"] not in have)]
    write(OUT / "inputs_pending.tsv", list(ins[0].keys()) if ins else [], keep)
    write(PR / "build_spec_pending.tsv", list(spec[0].keys()), list(sp.values()))
    m_by = {m["measurement_id"]: m for m in ms}
    bad = []
    for r in unr:
        if r["measurement_id"] in pend and r["in_build_spec"] == "0":
            m = m_by[r["measurement_id"]]
            bad.append({"measurement_id": r["measurement_id"], "uid": m["uid"],
                        "source": r["source"], "assay": r["assay"], "reason": r["reason"]})
    write(OUT / "unbuildable.tsv", ["measurement_id", "uid", "source", "assay", "reason"], bad)
    partial = [r for r in unr if r["measurement_id"] in pend and r["in_build_spec"] == "1"]
    write(PR / "partial_pending.tsv", list(unr[0].keys()), partial)
    ctl_built = sum(c in built for c in used)
    print(f"pending {len(pend)}: resolved {len(sp)}, unbuildable {len(bad)}, partial "
          f"{len(partial)}; controls used {len(used)} (in the built set {ctl_built}, pending "
          f"{sum(c in pend for c in used)}, outside {len(used - built - pend)}, new outside "
          f"{len(used - built - pend - have)}); inputs rows {len(keep)}, "
          f"{sum(int(r['bytes']) for r in keep) / 1e12:.2f} TB")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("table")
    r = sub.add_parser("resolve")
    r.add_argument("--dir", required=True)
    r.add_argument("--cache", required=True)
    r.add_argument("--units", required=True)
    r.add_argument("--offline", action="store_true")
    sub.add_parser("merge")
    a = ap.parse_args(argv)
    return {"table": lambda: table(), "resolve": lambda: resolve(a), "merge": lambda: merge()}[a.cmd]()


if __name__ == "__main__":
    sys.exit(main())
