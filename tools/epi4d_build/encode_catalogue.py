"""Step E of BUILD_PLAN.md: the catalogue and the work units of the ENCODE and EpiATLAS route.

    python tools/epi4d_build/encode_catalogue.py            # writes configs/epi4d_build/encode/

Input: `configs/epi4d_build/encode/r6_kept.tsv` (the 5,972 kept rows of the R6 three-source split,
`encode_epiatlas_dated_pool.tsv` with kept == True; the build list of BUILD_PLAN.md section 2) and
the t405 tables of `configs/epi4d_v1/` (the BAM inputs, build specs and assay rows).

Output, in `configs/epi4d_build/encode/`:
  catalogue/      a t405 catalogue restricted to the build list (`epi4d build --catalogue`):
                  measurements, build_spec (views of ruling 10), inputs, assays, views, cell_types,
                  groups. A control unit used by a built ChIP-seq measurement but not itself in the
                  build list keeps its inputs rows with in_scope 0 (base prep only, `ctlprep`).
  units.tsv       one row per work unit (a family: one control and the ChIP-seq measurements that use
                  it, or one measurement with no control link), with its bytes and members.
  pending.tsv     build-list rows that the t405 tables cannot build yet (no inputs or no build_spec).

Views (ruling 10): base, depth50, depth25, depth10 for all; ctlmix25 and ctlmix50 for ChIP-seq with a
control. Every view gets its pseudoreplicate halves. Not built: crop36, crop50, nodedup, mapq0, pe2se.
"""
from __future__ import annotations

import csv
import sys
from collections import defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
SRC = REPO / "configs" / "epi4d_v1"
OUT = REPO / "configs" / "epi4d_build" / "encode"
CHIP = ("narrow_histone", "broad_histone", "TF")
VIEWS_ALL = ["base", "depth50", "depth25", "depth10"]
VIEWS_CTL = ["ctlmix25", "ctlmix50"]
VIEW_ORDER = ["base", "depth50", "depth25", "depth10", "ctlmix25", "ctlmix50"]


def read(path):
    with open(path, newline="") as f:
        r = csv.DictReader(f, delimiter="\t")
        return list(r.fieldnames), [dict(x) for x in r]


def write(path, cols, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def main() -> int:
    _, kept = read(OUT / "r6_kept.tsv")
    mcols, ms = read(SRC / "measurements.tsv")
    bcols, bs = read(SRC / "build_spec.tsv")
    icols, ins = read(SRC / "inputs.tsv")
    by_uid = {r["uid"]: r for r in ms}
    spec = {r["measurement_id"]: r for r in bs}
    inputs = defaultdict(list)
    for r in ins:
        inputs[r["unit_id"]].append(r)

    build, pending = [], []
    for k in kept:
        m = by_uid.get(k["id"])
        if m is None:
            pending.append(dict(k, reason="not in the t405 measurements table; inputs not resolved"))
        elif m["measurement_id"] not in spec:
            pending.append(dict(k, reason="t405 set it aside (A40, no build_spec row)"))
        elif not inputs.get(m["measurement_id"]):
            pending.append(dict(k, reason="no inputs rows"))
        else:
            build.append(m)
    ids = {m["measurement_id"] for m in build}
    cls = {m["measurement_id"]: m["assay_class"] for m in ms}

    # build_spec with the views of ruling 10
    bout, users = [], defaultdict(list)
    for m in build:
        b = dict(spec[m["measurement_id"]])
        v = list(VIEWS_ALL)
        if m["assay_class"] in CHIP and b["control_unit"]:
            v += VIEWS_CTL
            users[b["control_unit"]].append(m["measurement_id"])
        elif m["assay_class"] in CHIP:
            pass  # no control: no control mixing
        b["views"] = ",".join(x for x in VIEW_ORDER if x in v)
        b["sample10"] = "0"
        b["pe2se_source"] = ""
        bout.append(b)
    for c in users:
        if c in ids:
            continue
        if not inputs.get(c):
            print(f"FAIL control {c} has no inputs rows", file=sys.stderr)
            return 1

    # inputs: the build list (in_scope 1) and the outside controls (in_scope 0). An outside control
    # row with no read_length (96 EpiATLAS noseq controls) takes the shortest read_length of the
    # built ChIP-seq measurements that use it; the noseq repair needs one (read_length_source).
    by_mid = {m["measurement_id"]: m for m in build}
    iout = []
    for mid in sorted(ids | set(users)):
        for r in inputs[mid]:
            r = dict(r)
            r["in_scope"] = "1" if mid in ids else "0"
            r["read_length_source"] = "inputs" if r.get("read_length") else ""
            if mid not in ids and not r.get("read_length"):
                rl = [int(by_mid[u]["read_length"]) for u in users[mid]
                      if str(by_mid[u]["read_length"]).isdigit()]
                if rl:
                    r["read_length"], r["read_length_source"] = str(min(rl)), "users_min"
            iout.append(r)
    icols = icols + ["read_length_source"]
    iout.sort(key=lambda r: (r["unit_id"], r["file"]))
    cat = OUT / "catalogue"
    write(cat / "measurements.tsv", mcols, sorted(build, key=lambda r: r["measurement_id"]))
    write(cat / "build_spec.tsv", bcols, sorted(bout, key=lambda r: r["measurement_id"]))
    write(cat / "inputs.tsv", icols, iout)
    for t in ("assays", "views", "cell_types", "groups"):
        c, rows = read(SRC / f"{t}.tsv")
        write(cat / f"{t}.tsv", c, rows)

    # work units: one family per control unit, plus every measurement outside a family
    def nbytes(mid):
        return sum(int(r["bytes"]) for r in inputs[mid] if r["bytes"].isdigit())

    units = []
    in_family = set()
    for c, us in users.items():
        us = sorted(us)
        in_family |= set(us) | {c}
        kind = "control_built" if c in ids else "control_prep_only"
        units.append({"control": c, "control_kind": kind, "members": ",".join(us),
                      "n_members": len(us), "bytes": nbytes(c) + sum(nbytes(u) for u in us)})
    for mid in sorted(ids - in_family):
        kind = "control_built" if cls[mid] == "control" else "none"
        units.append({"control": mid if kind == "control_built" else "", "control_kind": kind,
                      "members": "" if kind == "control_built" else mid,
                      "n_members": 0 if kind == "control_built" else 1, "bytes": nbytes(mid)})
    # largest units first, so the longest units start first
    units.sort(key=lambda u: (-u["n_members"], -u["bytes"], u["control"] or u["members"]))
    for i, u in enumerate(units):
        u["unit_id"] = f"E{i:04d}"
    write(OUT / "units.tsv", ["unit_id", "control", "control_kind", "n_members", "bytes", "members"],
          units)
    write(OUT / "pending.tsv", list(kept[0].keys()) + ["reason"], pending)
    nb = sum(u["bytes"] for u in units)
    built = sum(u["n_members"] + (u["control_kind"] == "control_built") for u in units)
    print(f"build list {len(kept)}; buildable {len(build)}; pending {len(pending)}; units "
          f"{len(units)} covering {built} measurements; inputs {nb / 1e12:.2f} TB")
    assert built == len(build), (built, len(build))
    return 0


if __name__ == "__main__":
    sys.exit(main())
