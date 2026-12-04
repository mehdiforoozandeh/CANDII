"""The Epi4D catalogue: the tab-separated tables of `configs/epi4d_v1/` (DESIGN.md section 1).

    cat = catalogue.load("configs/epi4d_v1")
    cat.measurement(mid)   # measurements.tsv + build_spec.tsv row, plus inputs, control_inputs,
                           # views, split, assay_row
    cat.registry()         # {view: views.tsv row} (the highest version of each view)
    cat.users(control_unit)  # ChIP-seq measurement ids whose control_unit is this unit
    python -m epi4d catalogue-check --dir configs/epi4d_v1

Every value is read as a string. A table that does not exist yet is an empty table (the catalogue
is built over several steps). `split_changes.tsv` is applied after `split.tsv`, in file order: each
row must name the measurement's current split as `old_split`.
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

try:
    from . import ids as _ids
    from . import registry as _registry
except ImportError:  # run as a script
    import ids as _ids  # type: ignore
    import registry as _registry  # type: ignore

TABLES = {
    "measurements": ("measurement_id", "uid", "source", "accession", "cell_key", "assay",
                     "assay_class", "lab", "project", "donor", "run_type", "read_length", "rl_bin",
                     "component"),
    "assays": ("assay", "assay_class", "pipeline", "mapq", "multimapping", "filter_chrs",
               "tn5_shift", "ext_shift", "ext_extsize"),
    "cell_types": ("cell_key", "name", "ontology_id", "ontology_source", "group_id", "n_assays",
                   "n_measurements"),
    "groups": ("group_id", "group_name", "n_cell_types", "members"),
    "views": _registry.COLUMNS,
    "inputs": ("unit_id", "in_scope", "file", "role", "url", "md5", "bytes", "replicate",
               "run_type", "read_length", "pipeline_version"),
    "build_spec": ("measurement_id", "pipeline", "pipeline_version", "base_source", "control_unit",
                   "aligner", "centre", "platform", "depth_reads", "sample10", "pe2se_source",
                   "views"),
    "split": ("measurement_id", "split", "group_id", "rule"),
    "split_changes": ("date", "measurement_id", "old_split", "new_split", "reason"),
}
KEYS = {
    "measurements": ("measurement_id",),
    "assays": ("assay",),
    "cell_types": ("cell_key",),
    "groups": ("group_id",),
    "views": ("view", "version"),
    "inputs": ("unit_id", "file"),
    "build_spec": ("measurement_id",),
    "split": ("measurement_id",),
}
SPLITS = ("train", "val_groups", "val_tracks", "test_a", "test_b")
CHANGED_SPLITS = SPLITS + ("set_aside",)
ROLES = ("filtered", "unfiltered", "noseq")
RUN_TYPES = ("SE", "PE", "mixed", "unknown")
BASE_SOURCES = ("released_filtered", "our_filter", "noseq_filter")
PE2SE_SOURCES = ("unfiltered", "filtered", "")
TRUE = ("1", "true", "True", "yes")


def read_tsv(path) -> tuple[list[str], list[dict]]:
    with open(path, newline="") as f:
        r = csv.DictReader(f, delimiter="\t")
        rows = [dict(x) for x in r]
        return list(r.fieldnames or []), rows


def _key(table, row):
    k = tuple(row[c] for c in KEYS[table])
    return (k[0], int(k[1])) if table == "views" else k


def truthy(v) -> bool:
    return str(v).strip() in TRUE


def apply_split_changes(split: dict, changes: list[dict]) -> dict:
    """split: {measurement_id: split row}. Returns a new dict with every change applied in order."""
    out = {k: dict(v) for k, v in split.items()}
    for i, c in enumerate(changes, start=2):
        mid = c["measurement_id"]
        if mid not in out:
            raise ValueError(f"split_changes.tsv line {i}: {mid} is not in split.tsv")
        if out[mid]["split"] != c["old_split"]:
            raise ValueError(f"split_changes.tsv line {i}: {mid} is in {out[mid]['split']!r}, "
                             f"not old_split {c['old_split']!r}")
        if c["new_split"] not in CHANGED_SPLITS:
            raise ValueError(f"split_changes.tsv line {i}: bad new_split {c['new_split']!r}")
        out[mid]["split"] = c["new_split"]
    return out


class Catalogue:
    def __init__(self, directory):
        self.dir = Path(directory)
        if not self.dir.is_dir():
            raise FileNotFoundError(f"catalogue directory {self.dir} does not exist")
        self.present: dict[str, bool] = {}
        self.headers: dict[str, list[str]] = {}
        self.tables: dict[str, list[dict]] = {}
        for t, cols in TABLES.items():
            p = self.dir / f"{t}.tsv"
            self.present[t] = p.exists()
            if p.exists():
                hdr, rows = read_tsv(p)
                missing = [c for c in cols if c not in hdr]
                if missing:
                    raise ValueError(f"{p}: missing columns {', '.join(missing)}")
            else:
                hdr, rows = list(cols), []
            self.headers[t], self.tables[t] = hdr, rows
        self.measurements = {r["measurement_id"]: r for r in self.tables["measurements"]}
        self.assays = {r["assay"]: r for r in self.tables["assays"]}
        self.cell_types = {r["cell_key"]: r for r in self.tables["cell_types"]}
        self.groups = {r["group_id"]: r for r in self.tables["groups"]}
        self.build_spec = {r["measurement_id"]: r for r in self.tables["build_spec"]}
        self.inputs_by_unit: dict[str, list[dict]] = {}
        for r in self.tables["inputs"]:
            self.inputs_by_unit.setdefault(r["unit_id"], []).append(r)
        self.split_frozen = {r["measurement_id"]: r for r in self.tables["split"]}
        self.split_changes = self.tables["split_changes"]
        self.split = apply_split_changes(self.split_frozen, self.split_changes)

    # ---------------------------------------------------------------------------- queries

    def ids(self) -> list[str]:
        return sorted(self.measurements)

    def registry(self) -> dict[str, dict]:
        rows = self.tables["views"] if self.present["views"] else _registry.recipes()
        out: dict[str, dict] = {}
        for r in rows:
            if r["view"] not in out or int(r["version"]) > int(out[r["view"]]["version"]):
                out[r["view"]] = dict(r)
        return out

    def views(self, measurement_id: str) -> list[str]:
        b = self.build_spec.get(measurement_id)
        if b is not None:
            return [v for v in b["views"].split(",") if v]
        return _registry.views_for(self.measurements[measurement_id], False)

    def measurement(self, measurement_id: str) -> dict:
        if measurement_id not in self.measurements:
            raise KeyError(f"{measurement_id} is not in measurements.tsv")
        m = dict(self.measurements[measurement_id])
        b = self.build_spec.get(measurement_id)
        for c in TABLES["build_spec"]:
            if c != "measurement_id":
                m[c] = b[c] if b is not None else ""
        m["inputs"] = [dict(r) for r in self.inputs_by_unit.get(measurement_id, [])]
        cu = m.get("control_unit", "")
        m["control_inputs"] = [dict(r) for r in self.inputs_by_unit.get(cu, [])] if cu else []
        m["views"] = self.views(measurement_id)
        s = self.split.get(measurement_id)
        m["split"] = s["split"] if s is not None else None
        a = self.assays.get(m["assay"])
        m["assay_row"] = dict(a) if a is not None else None
        return m

    def users(self, control_unit: str) -> list[str]:
        return sorted(k for k, b in self.build_spec.items() if b["control_unit"] == control_unit)

    # ---------------------------------------------------------------------------- check

    def check(self) -> tuple[list[str], list[str]]:
        """(errors, notes). Key uniqueness, sort order, foreign keys and value vocabularies over
        the tables that exist."""
        err, notes = [], []
        for t in TABLES:
            if not self.present[t]:
                notes.append(f"note: {t}.tsv absent, skipped")
        for t, kc in KEYS.items():
            if not self.present[t]:
                continue
            try:
                keys = [_key(t, r) for r in self.tables[t]]
            except (ValueError, TypeError) as e:
                err.append(f"{t}: bad key value ({e})")
                continue
            seen, dup = set(), set()
            for k in keys:
                (dup if k in seen else seen).add(k)
            if dup:
                err.append(f"{t}: {len(dup)} duplicate keys, e.g. {sorted(dup)[0]}")
            if keys != sorted(keys):
                err.append(f"{t}: rows not sorted by {','.join(kc)}")
        M, A, C, G = self.measurements, self.assays, self.cell_types, self.groups
        reg = self.registry()

        def fk(table, col, rows, target, tname, allow_empty=False):
            if not self.present[tname]:
                return
            bad = sorted({r[col] for r in rows if r[col] not in target
                          and not (allow_empty and r[col] == "")})
            if bad:
                err.append(f"{table}.{col}: {len(bad)} values not in {tname}, e.g. {bad[0]}")

        ms = self.tables["measurements"]
        for r in ms:
            if r["measurement_id"] != _ids.measurement_id(r["uid"]):
                err.append(f"measurements: {r['measurement_id']} != ids.measurement_id({r['uid']})")
                break
        bad_rt = sorted({r["run_type"] for r in ms if r["run_type"] not in RUN_TYPES})
        if bad_rt:
            err.append(f"measurements.run_type: bad values {bad_rt}")
        fk("measurements", "assay", ms, A, "assays")
        bad_cls = sorted({r["assay_class"] for r in ms + self.tables["assays"]
                          if r["assay_class"] not in _registry.ASSAY_CLASSES})
        if bad_cls:
            err.append(f"assay_class: bad values {bad_cls}")
        if self.present["assays"]:
            off = sorted(r["measurement_id"] for r in ms
                         if r["assay"] in A and r["assay_class"] != A[r["assay"]]["assay_class"])
            if off:
                err.append(f"measurements.assay_class: {len(off)} rows differ from assays.tsv, "
                           f"e.g. {off[0]}")
        fk("measurements", "cell_key", ms, C, "cell_types")
        fk("cell_types", "group_id", self.tables["cell_types"], G, "groups")
        if self.present["measurements"]:
            fk("build_spec", "measurement_id", self.tables["build_spec"], M, "measurements")
            fk("split", "measurement_id", self.tables["split"], M, "measurements")
        fk("split", "group_id", self.tables["split"], G, "groups")
        units = set(self.inputs_by_unit)
        fk("build_spec", "control_unit", self.tables["build_spec"], units, "inputs",
           allow_empty=True)
        for r in self.tables["inputs"]:
            if r["in_scope"] not in ("0", "1"):
                err.append(f"inputs: bad in_scope {r['in_scope']!r} for {r['unit_id']}")
                break
        if self.present["measurements"]:
            fk("inputs", "unit_id", [r for r in self.tables["inputs"] if r["in_scope"] == "1"],
               M, "measurements")
        bad_role = sorted({r["role"] for r in self.tables["inputs"] if r["role"] not in ROLES})
        if bad_role:
            err.append(f"inputs.role: bad values {bad_role}")
        for r in self.tables["build_spec"]:
            if r["base_source"] not in BASE_SOURCES:
                err.append(f"build_spec: bad base_source {r['base_source']!r} for {r['measurement_id']}")
                break
            if r["pe2se_source"] not in PE2SE_SOURCES:
                err.append(f"build_spec: bad pe2se_source {r['pe2se_source']!r} for {r['measurement_id']}")
                break
            unknown = [v for v in r["views"].split(",") if v and v not in reg]
            if unknown:
                err.append(f"build_spec.views: {r['measurement_id']} names unknown views {unknown}")
                break
        bad_split = sorted({r["split"] for r in self.tables["split"] if r["split"] not in SPLITS})
        if bad_split:
            err.append(f"split.split: bad values {bad_split}")
        if self.present["split"] and self.present["measurements"]:
            miss = set(M) - set(self.split_frozen)
            if miss:
                notes.append(f"note: {len(miss)} measurements have no split row")
        return err, notes

    def counts(self) -> tuple[int, int, int]:
        n_c = (len(self.cell_types) if self.present["cell_types"]
               else len({r["cell_key"] for r in self.tables["measurements"]}))
        n_a = (len(self.assays) if self.present["assays"]
               else len({r["assay"] for r in self.tables["measurements"]}))
        return n_c, n_a, len(self.measurements)


def load(directory) -> Catalogue:
    """Load the catalogue; split_changes.tsv is applied after split.tsv."""
    return Catalogue(directory)


def check_main(argv=None) -> int:
    """catalogue-check: print each error and note, then `cell_types <n> assays <n> measurements <n>`
    as the last line. Exit 1 on any error."""
    ap = argparse.ArgumentParser(prog="epi4d catalogue-check")
    ap.add_argument("--dir", required=True)
    a = ap.parse_args(argv)
    try:
        cat = load(a.dir)
    except (OSError, ValueError, KeyError) as e:
        print(f"FAIL load: {e}")
        print("cell_types 0 assays 0 measurements 0")
        return 1
    err, notes = cat.check()
    for line in notes:
        print(line)
    for line in err:
        print(f"FAIL {line}")
    n_c, n_a, n_m = cat.counts()
    print(f"cell_types {n_c} assays {n_a} measurements {n_m}")
    return 1 if err else 0


def main(argv=None) -> int:
    return check_main(argv)


if __name__ == "__main__":
    sys.exit(main())
