"""Step E, second pass: resolve the BAM inputs of the build-list rows that the t405 tables do not
cover (`configs/epi4d_build/encode/pending.tsv`), with the t405 inputs code and its rules.

    python tools/epi4d_build/encode_pending.py table            # laptop: writes pending_resolve/
    python tools/epi4d_build/encode_pending.py resolve --cache <dir> --units <survey units.tsv> \
        --dir <pending_resolve dir>                             # cluster login node (network)
    python tools/epi4d_build/encode_pending.py merge            # inputs_pending.tsv etc.
    python tools/epi4d_build/encode_pending.py units            # laptop: catalogue_p2, units_p2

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

`units` writes `catalogue_p2/` (the build catalogue plus the resolved pending measurements: their
build_spec rows with the views of ruling 10, their inputs replacing any first-pass rows of the same
unit) and `units_p2.tsv`. The first-pass build_spec rows are kept as they are. Units: a pending
ChIP-seq measurement joins the unit of its control. The control kind is `control_built` when the
control is pending and every user is pending (prep, members, count); `control_reprep` when the
control is counted elsewhere (a first-pass control, or a pending control with first-pass users),
which preps it for the ctlmix views only; `control_prep_only` for a control outside the build list.
A pending control with first-pass users gets a `control_count` unit (`phase` B): it runs after
every user is done, with the users' fraglen from the stores (`collect_fraglens` in
`phaseb_encode.sh`). An outside-control inputs row with no read length takes the shortest read
length of its users (the first-pass rule, `read_length_source` users_min).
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


VIEWS_ALL = ["base", "depth50", "depth25", "depth10"]
VIEWS_CTL = ["ctlmix25", "ctlmix50"]
CHIP = ("narrow_histone", "broad_histone", "TF")


def units() -> int:
    cat = OUT / "catalogue"
    p2 = OUT / "catalogue_p2"
    mcols, old_m = read(cat / "measurements.tsv")
    bcols, old_b = read(cat / "build_spec.tsv")
    icols, old_i = read(cat / "inputs.tsv")
    _, all_m = read(PR / "measurements.tsv")
    _, pspec = read(PR / "build_spec_pending.tsv")
    _, pins = read(OUT / "inputs_pending.tsv")
    built = {m["measurement_id"] for m in old_m}
    pend = {r["measurement_id"] for r in pspec}
    m_by = {m["measurement_id"]: m for m in all_m}
    new_m = old_m + [m_by[x] for x in sorted(pend)]
    cls = {m["measurement_id"]: m["assay_class"] for m in new_m}
    new_b = list(old_b)
    for r in pspec:
        r = dict(r)
        v = list(VIEWS_ALL) + (VIEWS_CTL if cls[r["measurement_id"]] in CHIP and r["control_unit"] else [])
        r.update(views=",".join(v), sample10="0", pe2se_source="")
        new_b.append(r)
    users = {}
    for r in new_b:
        if r["control_unit"]:
            users.setdefault(r["control_unit"], []).append(r["measurement_id"])
    cols = list(dict.fromkeys(icols + list(pins[0].keys())))
    new_i = [r for r in old_i if r["unit_id"] not in pend]
    for r in pins:
        r = dict(r)
        r["read_length_source"] = "inputs" if r.get("read_length") else ""
        if r["in_scope"] == "0" and not r.get("read_length"):
            rl = [int(m_by[u]["read_length"]) for u in users.get(r["unit_id"], [])
                  if str(m_by[u]["read_length"]).isdigit()]
            if rl:
                r["read_length"], r["read_length_source"] = str(min(rl)), "users_min"
        new_i.append(r)
    new_i.sort(key=lambda r: (r["unit_id"], r["file"]))
    write(p2 / "measurements.tsv", mcols, sorted(new_m, key=lambda r: r["measurement_id"]))
    write(p2 / "build_spec.tsv", bcols, sorted(new_b, key=lambda r: r["measurement_id"]))
    write(p2 / "inputs.tsv", cols, new_i)
    for t in ("assays", "views", "cell_types", "groups"):
        c, rows = read(cat / f"{t}.tsv")
        write(p2 / f"{t}.tsv", c, rows)

    nb = {}
    for r in new_i:
        nb[r["unit_id"]] = nb.get(r["unit_id"], 0) + (int(r["bytes"]) if r["bytes"].isdigit() else 0)
    fam = {}
    lone = []
    for r in pspec:
        mid, c = r["measurement_id"], r["control_unit"]
        if cls[mid] == "control":
            continue
        if c:
            fam.setdefault(c, []).append(mid)
        else:
            lone.append(mid)
    out = []
    for c, us in fam.items():
        old_users = [u for u in users.get(c, []) if u in built]
        if c in pend and not old_users:
            kind = "control_built"
        elif c in pend or c in built:
            kind = "control_reprep"
        else:
            kind = "control_prep_only"
        out.append({"control": c, "control_kind": kind, "phase": "A", "members": ",".join(sorted(us)),
                    "n_members": len(us), "bytes": nb.get(c, 0) + sum(nb.get(u, 0) for u in us)})
    for mid in sorted(pend):
        if cls[mid] != "control":
            continue
        old_users = [u for u in users.get(mid, []) if u in built]
        if old_users:
            out.append({"control": mid, "control_kind": "control_count", "phase": "B", "members": "",
                        "n_members": 0, "bytes": nb.get(mid, 0)})
        elif mid not in fam:
            out.append({"control": mid, "control_kind": "control_built", "phase": "A",
                        "members": "", "n_members": 0, "bytes": nb.get(mid, 0)})
    for mid in sorted(lone):
        out.append({"control": "", "control_kind": "none", "phase": "A", "members": mid,
                    "n_members": 1, "bytes": nb.get(mid, 0)})
    out.sort(key=lambda u: (u["phase"], -u["n_members"], -u["bytes"], u["control"] or u["members"]))
    for i, u in enumerate(out):
        u["unit_id"] = f"P{i:04d}"
    write(OUT / "units_p2.tsv", ["unit_id", "phase", "control", "control_kind", "n_members", "bytes",
                                 "members"], out)
    for ph in ("A", "B"):
        (OUT / f"units_fir_p2{ph.lower()}.txt").write_text(
            "".join(u["unit_id"] + "\n" for u in out if u["phase"] == ph))
    covered = set()
    for u in out:
        covered |= set(filter(None, u["members"].split(",")))
        if u["control_kind"] in ("control_built", "control_count"):
            covered.add(u["control"])
    assert covered == pend, (len(covered), len(pend), sorted(pend - covered)[:5])
    from collections import Counter
    k = Counter((u["phase"], u["control_kind"]) for u in out)
    print(f"units {len(out)} cover {len(covered)} pending measurements; "
          f"{sum(u['bytes'] for u in out) / 1e12:.2f} TB; kinds {dict(sorted(k.items()))}")
    return 0


def units3(all_dir: str) -> int:
    """Foreman ruling of 2026-12-20: one rule for the whole corpus. `catalogue_p3` is catalogue_p2
    with the control of every first-pass ChIP-seq measurement set by the t405 rule over the whole
    build list (`build_spec_all.tsv` of `resolve`), and the inputs of any control that brings in.
    `units_p3.tsv`: phase C rebuilds the ctlmix views of each measurement whose control changed
    (store_p3); phase R recounts each control whose user set under catalogue_p3 differs from the one
    it was counted with (first pass: catalogue; second pass phase A: catalogue_p2) (store_p3); phase
    B is the pending-control counts of units_p2, now with the users of catalogue_p3 (main store).
    `superseded.tsv` lists the outputs that phases C and R replace; the old files stay."""
    from collections import Counter
    A = Path(all_dir)
    _, cat_b = read(OUT / "catalogue" / "build_spec.tsv")
    bcols, p2_b = read(OUT / "catalogue_p2" / "build_spec.tsv")
    icols, p2_i = read(OUT / "catalogue_p2" / "inputs.tsv")
    _, all_b = read(A / "build_spec_all.tsv")
    _, all_i = read(A / "inputs_all.tsv")
    _, ms = read(OUT / "catalogue_p2" / "measurements.tsv")
    _, u1 = read(OUT / "units.tsv")
    _, u2 = read(OUT / "units_p2.tsv")
    _, led = read(OUT / "ledger.tsv")
    cls = {m["measurement_id"]: m["assay_class"] for m in ms}
    m_by = {m["measurement_id"]: m for m in ms}
    full = {r["measurement_id"]: r["control_unit"] for r in all_b}
    old = {r["measurement_id"]: r["control_unit"] for r in cat_b}
    changed = sorted(m for m in old if full.get(m, "") != old[m])
    assert all(full[m] for m in changed), "a changed measurement lost its control"
    p3_b = []
    for r in p2_b:
        r = dict(r)
        if r["measurement_id"] in changed:
            r["control_unit"] = full[r["measurement_id"]]
        p3_b.append(r)

    def users(rows):
        u = {}
        for r in rows:
            if r["control_unit"]:
                u.setdefault(r["control_unit"], set()).add(r["measurement_id"])
        return u
    U1, U2, U3 = users(cat_b), users(p2_b), users(p3_b)
    have = {r["unit_id"] for r in p2_i}
    p3_i = list(p2_i)
    for r in all_i:
        c = r["unit_id"]
        if c in U3 and c not in have and r["in_scope"] == "0":
            r = dict(r)
            r["read_length_source"] = "inputs" if r.get("read_length") else ""
            if not r.get("read_length"):
                rl = [int(m_by[u]["read_length"]) for u in U3[c]
                      if str(m_by[u]["read_length"]).isdigit()]
                if rl:
                    r["read_length"], r["read_length_source"] = str(min(rl)), "users_min"
            p3_i.append(r)
    p3_i.sort(key=lambda r: (r["unit_id"], r["file"]))
    p3 = OUT / "catalogue_p3"
    write(p3 / "build_spec.tsv", bcols, p3_b)
    write(p3 / "inputs.tsv", icols, p3_i)
    for t in ("measurements", "assays", "views", "cell_types", "groups"):
        c, rows = read(OUT / "catalogue_p2" / f"{t}.tsv")
        write(p3 / f"{t}.tsv", c, rows)

    nb = Counter()
    for r in p3_i:
        nb[r["unit_id"]] += int(r["bytes"]) if r["bytes"].isdigit() else 0
    where = {}
    lc = {r["unit_id"]: r["cluster"] for r in led}
    for u in u1:
        for m in [x for x in u["members"].split(",") if x] + ([u["control"]] if u["control"] else []):
            where[m] = lc.get(u["unit_id"], "")
    p2a = {u["control"] for u in u2 if u["phase"] == "A" and u["control_kind"] == "control_built"}
    out, sup = [], []
    fam = {}
    for m in changed:
        fam.setdefault(full[m], []).append(m)
        sup.append({"measurement_id": m, "views": "ctlmix25,ctlmix50", "old_cluster": where.get(m, ""),
                    "old_store": "store", "new": "fir store_p3", "state": "rebuild submitted",
                    "reason": f"control {old[m]} -> {full[m]} (t405 rule over the whole build list)"})
    for c, us in sorted(fam.items()):
        kind = "control_reprep" if c in cls else "control_prep_only"
        out.append({"phase": "C", "control": c, "control_kind": kind, "members": ",".join(sorted(us)),
                    "n_members": len(us), "views": "ctlmix25,ctlmix50",
                    "bytes": nb[c] + sum(nb[u] for u in us)})
    _, cat_m = read(OUT / "catalogue" / "measurements.tsv")
    first = {m["measurement_id"] for m in cat_m if m["assay_class"] == "control"}
    rec = sorted([c for c in first if U1.get(c, set()) != U3.get(c, set())]
                 + [c for c in p2a if U2.get(c, set()) != U3.get(c, set())])
    for c in rec:
        out.append({"phase": "R", "control": c, "control_kind": "control_count", "members": "",
                    "n_members": 0, "views": "", "bytes": nb[c]})
        sup.append({"measurement_id": c, "views": "all", "old_cluster": where.get(c, "fir (p2 phase A)"),
                    "old_store": "store", "new": "fir store_p3", "state": "recount waits for its users",
                    "reason": f"users {len((U2 if c in p2a else U1).get(c, set()))} -> "
                              f"{len(U3.get(c, set()))} (full build list)"})
    for u in u2:
        if u["phase"] == "B":
            out.append({"phase": "B", "control": u["control"], "control_kind": "control_count",
                        "members": "", "n_members": 0, "views": "", "bytes": nb[u["control"]]})
    for i, u in enumerate(out):
        u["unit_id"] = f"Q{i:04d}"
    write(OUT / "units_p3.tsv", ["unit_id", "phase", "control", "control_kind", "n_members", "views",
                                 "bytes", "members"], out)
    (OUT / "units_fir_p3c.txt").write_text("".join(u["unit_id"] + "\n" for u in out if u["phase"] == "C"))
    write(OUT / "superseded.tsv", ["measurement_id", "views", "old_cluster", "old_store", "new", "state",
                                   "reason"], sup)
    k = Counter(u["phase"] for u in out)
    print(f"changed controls {len(changed)} in {len(fam)} families; recounts {len(rec)} "
          f"(first pass {len(rec) - len([c for c in rec if c in p2a])}, p2 phase A "
          f"{len([c for c in rec if c in p2a])}); units {dict(k)}; added outside-control inputs "
          f"{len(p3_i) - len(p2_i)}")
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
    sub.add_parser("units")
    u3 = sub.add_parser("units3")
    u3.add_argument("--all-dir", required=True, help="dir with build_spec_all.tsv, inputs_all.tsv")
    a = ap.parse_args(argv)
    return {"table": lambda: table(), "resolve": lambda: resolve(a), "merge": lambda: merge(),
            "units": lambda: units(), "units3": lambda: units3(a.all_dir)}[a.cmd]()


if __name__ == "__main__":
    sys.exit(main())
