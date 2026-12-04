"""Epi4D similarity groups: map the in-scope cell types to CL / Uberon and group them.

usage: PYTHONPATH=tools python -m epi4d.groups --survey-root <SURVEY> --ontology-dir <dir> \
           --out configs/epi4d_v1 [--measurements configs/epi4d_v1/measurements.tsv] \
           [--report-dir cruxvault/results/t405/groups]

Inputs (all public metadata):
  configs/epi4d_v1/measurements.tsv             the 5,421 in-scope measurements (decision A22;
                                                sha256 pinned below)
  <SURVEY>/work/encode_experiments.tsv          ENCODE biosample_ontology.term_id / term_name
  <SURVEY>/dl/epiatlas/IHEC_sample_metadata_harmonization.v2.0_extended.csv
  <ontology-dir>/cl-basic.obo, uberon-basic.obo, encode_biosample_types.json (see ONTOLOGY_FILES)

Rules (DESIGN.md section 6, decision row 13):
  1. Cell-type id. Each measurement row gets the id of its source: ENCODE term_id by experiment
     accession, EpiATLAS harmonized_sample_ontology_curie by EpiRR (version dropped). The cell
     key takes the most frequent CL / UBERON id of its rows; rows with no id (controls) inherit.
  2. A cell key with no CL / UBERON id (EFO and CLO cell lines, ENCODE NTR terms) is placed by
     (a) an exact, case-insensitive match of its ENCODE term name to a CL / Uberon name or exact
     synonym, else (b) the ENCODE slims: a cell line whose cell_slims include "cancer cell" stays
     a group of one under its own id; otherwise the most specific CL term named by its cell_slims,
     else the most specific Uberon term named by its organ_slims (SLIM_ALIASES covers three slim
     names with no exact ontology name). A key that none of these places goes to
     unmapped.tsv and becomes a group of one under its source id (else `unmapped:<cell_key>`).
  3. Graph. CL uses is_a only. Uberon uses is_a and part_of. The two ontologies are not joined.
     depth(term) = shortest-path distance to a root of its own ontology.
  4. Anchor level. The anchor terms are every ENCODE cell slim that names a CL term and every
     ENCODE organ slim that names an Uberon term (from encode_biosample_types.json). A fixed
     ontology depth was tried first and rejected: depths are uneven (Uberon liver 4, pancreas 7,
     colon 7; CL stem cell 2, B cell 6), so one depth mixed organs and split organ parts.
  5. Group. A cell type starts at its most specific anchor ancestor (itself if it has none):
     candidates that are ancestors of another candidate drop out, then the smaller in-scope
     cover, the greater depth and the smaller id win. A group with more than MAX_GROUP cell types is
     split: each member below the anchor moves to the anchor's child on its path (larger cover,
     then smaller id); groups on the same id merge; repeat until no group can split.
     group_id is the defining term's ontology id.
"""
from __future__ import annotations

import argparse
import collections
import csv
import hashlib
import json
import sys
from pathlib import Path

MAX_GROUP = 20  # see GROUPS.md: larger groups are split after the canary, merges need the PI
MEASUREMENTS_SHA256 = "547d48bdb9bb63d410dce904b1c857b56a3d2061423f7be8dabd640f4fa1c066"
AUTHORITY = "nibi:/project/def-maxwl/mforooz/epi4d/survey_inputs/ontology/"  # copies of the pinned files
ONTOLOGY_FILES = {
    "cl-basic.obo": "http://purl.obolibrary.org/obo/cl/releases/{v}/cl-basic.obo",
    "uberon-basic.obo": "http://purl.obolibrary.org/obo/uberon/releases/{v}/uberon-basic.obo",
    "encode_biosample_types.json": (
        "https://www.encodeproject.org/search/?type=BiosampleType&format=json&limit=all"
        "&field=term_id&field=term_name&field=classification&field=cell_slims&field=organ_slims"
        "&field=developmental_slims&field=system_slims"),
}
ENCODE_SLIMS_VERSION = "retrieved 2026-12-04 (unversioned search result)"
MAPPED = ("CL", "UBERON")
# ENCODE slim names with no exact CL / Uberon name: the ENCODE CD4+ / CD8+ T cell slims and a
# typo. "embryonic cell", "induced pluripotent stem cell" and the cancer slims stay unmapped on
# purpose, so ES and iPS lines meet at "stem cell" (one pluripotent group).
SLIM_ALIASES = {"cd4+ t cell": "CL:0000624", "cd8+ t cell": "CL:0000625",
                "paraythroid gland": "UBERON:0001132"}


# ---------------------------------------------------------------- OBO parsing (stdlib only)

def parse_obo(path):
    """Return (data_version, terms). terms[id] = {name, synonyms, is_a, part_of, obsolete, replaced_by}."""
    version, terms, cur, in_term = "", {}, None, False
    with open(path, encoding="utf-8") as fh:
        for raw in fh:
            line = raw.rstrip("\n")
            if line.startswith("["):
                in_term = line == "[Term]"
                cur = None
                continue
            if not line or ": " not in line:
                continue
            tag, val = line.split(": ", 1)
            if cur is None and not in_term:
                if tag == "data-version" and not version:
                    version = val.strip()
                continue
            if tag == "id":
                cur = terms.setdefault(val.strip(), {"name": "", "synonyms": [], "is_a": [],
                                                     "part_of": [], "obsolete": False,
                                                     "replaced_by": []})
                continue
            if cur is None:
                continue
            val = val.split(" ! ")[0].split(" {")[0].strip()
            if tag == "name":
                cur["name"] = val
            elif tag == "synonym" and val.startswith('"'):
                text, rest = val[1:].split('"', 1)
                if rest.strip().startswith("EXACT"):
                    cur["synonyms"].append(text)
            elif tag == "is_a":
                cur["is_a"].append(val.split()[0])
            elif tag == "relationship":
                parts = val.split()
                if len(parts) >= 2 and parts[0] == "part_of":
                    cur["part_of"].append(parts[1])
            elif tag == "is_obsolete" and val == "true":
                cur["obsolete"] = True
            elif tag == "replaced_by":
                cur["replaced_by"].append(val)
    return version, terms


def prefix(tid):
    return tid.split(":", 1)[0]


class Ontology:
    """CL (is_a) and Uberon (is_a + part_of) as separate DAGs with shortest-path depths."""

    def __init__(self, term_tables):
        self.terms, self.parents = {}, {}
        for terms in term_tables:
            for tid, t in terms.items():
                p = prefix(tid)
                if p not in MAPPED or tid in self.terms and not t["name"]:
                    continue
                self.terms[tid] = t
                rels = list(t["is_a"]) + (list(t["part_of"]) if p == "UBERON" else [])
                self.parents[tid] = sorted({r for r in rels if prefix(r) == p})
        for tid in self.parents:
            self.parents[tid] = [r for r in self.parents[tid] if r in self.terms]
        self.children = collections.defaultdict(list)
        for tid, ps in self.parents.items():
            for q in ps:
                self.children[q].append(tid)
        self.depth = {}
        frontier = sorted(t for t, ps in self.parents.items()
                          if not ps and not self.terms[t]["obsolete"])
        for t in frontier:
            self.depth[t] = 0
        while frontier:
            nxt = []
            for t in frontier:
                for c in sorted(self.children[t]):
                    if c not in self.depth:
                        self.depth[c] = self.depth[t] + 1
                        nxt.append(c)
            frontier = nxt
        self._anc = {}
        self.by_name = {}  # names win over exact synonyms; first id (sorted) wins a tie
        live = [t for t in sorted(self.terms) if not self.terms[t]["obsolete"]]
        for field in ("name", "synonyms"):
            for tid in live:
                vals = self.terms[tid][field]
                for n in ([vals] if field == "name" else vals):
                    if n:
                        self.by_name.setdefault(n.lower(), tid)

    def resolve(self, tid):
        """Follow replaced_by for obsolete terms; None if unknown."""
        seen = set()
        while tid in self.terms and self.terms[tid]["obsolete"] and tid not in seen:
            seen.add(tid)
            rb = self.terms[tid]["replaced_by"]
            if not rb:
                return None
            tid = rb[0]
        return tid if tid in self.terms and tid in self.depth else None

    def ancestors(self, tid):
        """All ancestors including tid itself."""
        if tid not in self._anc:
            out, stack = {tid}, [tid]
            while stack:
                for p in self.parents.get(stack.pop(), []):
                    if p not in out:
                        out.add(p)
                        stack.append(p)
            self._anc[tid] = frozenset(out)
        return self._anc[tid]


def slim_terms(onto, slims):
    """The anchor level: every ENCODE cell slim that names a CL term and organ slim that names an
    Uberon term, over all ENCODE biosample types."""
    out = set()
    for s in slims.values():
        for key, p in (("cell_slims", "CL"), ("organ_slims", "UBERON")):
            for n in s.get(key) or []:
                t = slim_term(onto, n)
                if t and prefix(t) == p:
                    out.add(t)
    return out


def slim_term(onto, name):
    t = SLIM_ALIASES.get(name.lower()) or onto.by_name.get(name.lower())
    return onto.resolve(t) if t else None


def most_specific(onto, cands, cover):
    """Drop candidates that are ancestors of another; then smallest in-scope cover, deepest, id."""
    cands = set(cands)
    keep = [a for a in cands if not any(a != b and a in onto.ancestors(b) for b in cands)]
    return min(keep, key=lambda a: (cover.get(a, 0), -onto.depth[a], a))


def form_groups(onto, cell_terms, anchors, max_group=MAX_GROUP):
    """cell_terms: {cell_key: CL/UBERON id}; anchors: the anchor-level term ids.

    Each cell type starts at its most specific anchor ancestor (itself if none). A group above max_group moves each member whose term lies below the
    anchor to the anchor's child that leads to it (largest in-scope cover, then smallest id);
    groups on the same id merge; repeat until no group above max_group can split.
    Returns {cell_key: group_id}.
    """
    cover = collections.Counter()
    for t in cell_terms.values():
        for a in onto.ancestors(t):
            cover[a] += 1

    def start(t):
        cands = [a for a in onto.ancestors(t) if a in anchors]
        if not cands:
            return t
        return most_specific(onto, cands, cover)

    assign = {k: start(t) for k, t in cell_terms.items()}
    while True:
        members = collections.defaultdict(list)
        for k, g in assign.items():
            members[g].append(k)
        changed = False
        for g, ks in sorted(members.items()):
            if len(ks) <= max_group:
                continue
            for k in ks:
                t = cell_terms[k]
                if t == g:
                    continue
                kids = [c for c in onto.children[g] if c in onto.ancestors(t)]
                assign[k] = min(kids, key=lambda c: (-cover[c], c))
                changed = True
        if not changed:
            return assign


# ---------------------------------------------------------------- inputs

def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read_tsv(path, delim="\t"):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter=delim))


def cell_table(survey, measurements):
    """Per cell key: names, row ids, assays, measurement count, ENCODE term names.

    The name is the most frequent ENCODE term_name, else the EpiATLAS ontology term name."""
    scope = Path(measurements)
    got = sha256(scope)
    if got != MEASUREMENTS_SHA256:
        sys.exit(f"{scope} sha256 {got} != pinned {MEASUREMENTS_SHA256}")
    enc = {r["accession"]: r for r in read_tsv(Path(survey) / "work/encode_experiments.tsv")}
    ihec = {}
    for r in read_tsv(Path(survey) / "dl/epiatlas/IHEC_sample_metadata_harmonization.v2.0_extended.csv", ","):
        ihec[r["EpiRR"].split(".")[0]] = (r["harmonized_sample_ontology_curie"].strip(),
                                          r["automated_harmonized_sample_ontology_term"].strip())
    cells = collections.OrderedDict()
    for r in read_tsv(scope):
        c = cells.setdefault(r["cell_key"], {"names": collections.Counter(), "ids": collections.Counter(),
                                             "enc_names": collections.Counter(), "assays": set(),
                                             "n": 0, "sources": set()})
        c["n"] += 1
        c["sources"].add(r["source"])
        if r["assay"] != "control":
            c["assays"].add(r["assay"])
        tid = ""
        if r["source"] == "ENCODE" and r["accession"] in enc:
            e = enc[r["accession"]]
            tid = e["biosample_ontology.term_id"].strip()
            c["enc_names"][(tid, e["biosample_ontology.term_name"].strip())] += 1
            c["names"][(0, e["biosample_ontology.term_name"].strip())] += 1
        elif r["source"] == "EpiATLAS":
            tid, name = ihec.get(r["accession"].split(":")[0].split(".")[0], ("", ""))
            if name:
                c["names"][(1, name)] += 1
        if tid:
            c["ids"][tid] += 1
    return cells


def pick_id(ids):
    """Most frequent CL/UBERON id; else most frequent other id; ties by id."""
    ranked = sorted(ids.items(), key=lambda kv: (prefix(kv[0]) not in MAPPED, -kv[1], kv[0]))
    return ranked[0][0] if ranked else ""


def place(onto, native, enc_name, slims):
    """Place one cell key. Returns (term or '', method, reason)."""
    if prefix(native) in MAPPED:
        t = onto.resolve(native)
        if t:
            return t, "direct", ""
        return "", "unmapped", f"{native} not in pinned ontology"
    if not native:
        return "", "unmapped", "no ontology id in source metadata"
    t = onto.by_name.get(enc_name.lower()) if enc_name else None
    if t:
        return onto.resolve(t) or "", "name_match", ""
    s = slims.get(native)
    if s is None:
        return "", "unmapped", f"{native} not in ENCODE biosample types"
    if s.get("classification") == "cell line" and "cancer cell" in (s.get("cell_slims") or []):
        return native, "cancer_line", ""
    for key, p in (("cell_slims", "CL"), ("organ_slims", "UBERON")):
        hits = [slim_term(onto, n) for n in (s.get(key) or [])]
        hits = [h for h in hits if h and prefix(h) == p]
        if hits:
            return most_specific(onto, hits, {}), "encode_slim", ""
    return "", "unmapped", f"{native} has no ENCODE slim that names a CL / Uberon term"


# ---------------------------------------------------------------- outputs

def write_tsv(path, header, rows):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def run(survey, ontology_dir, out, report_dir, measurements):
    od = Path(ontology_dir)
    cl_v, cl = parse_obo(od / "cl-basic.obo")
    ub_v, ub = parse_obo(od / "uberon-basic.obo")
    onto = Ontology([cl, ub])
    slims = {x["term_id"]: x for x in json.load(open(od / "encode_biosample_types.json"))["@graph"]}
    versions = {"cl-basic.obo": cl_v.split("/")[2] if cl_v.count("/") >= 2 else cl_v,
                "uberon-basic.obo": ub_v.split("/")[2] if ub_v.count("/") >= 2 else ub_v,
                "encode_biosample_types.json": ENCODE_SLIMS_VERSION}
    pin = []
    for f, url in ONTOLOGY_FILES.items():
        p = od / f
        pin.append([f, url.format(v=versions[f]), versions[f], p.stat().st_size, sha256(p),
                    AUTHORITY + f])

    cells = cell_table(survey, measurements)
    for c in cells.values():  # ENCODE names first, then by count, then alphabetically
        ranked = sorted(c["names"].items(), key=lambda kv: (kv[0][0], -kv[1], kv[0][1]))
        c["name"] = ranked[0][0][1] if ranked else ""
    placed, unmapped = {}, []
    for k, c in cells.items():
        native = pick_id(c["ids"])
        enc_name = next((n for (i, n), _ in c["enc_names"].most_common() if i == native), "")
        term, method, reason = place(onto, native, enc_name, slims)
        placed[k] = (native, term, method)
        if method == "unmapped":
            unmapped.append([k, c["name"], native, reason])

    onto_cells = {k: t for k, (_, t, m) in placed.items() if m in ("direct", "name_match", "encode_slim")}
    assign = form_groups(onto, onto_cells, slim_terms(onto, slims))
    for k, (native, term, m) in placed.items():
        if k not in assign:
            assign[k] = term if m == "cancer_line" else (native or f"unmapped:{k}")

    gname = {}
    for g in set(assign.values()):
        if g in onto.terms:
            gname[g] = onto.terms[g]["name"]
        elif g in slims:
            gname[g] = slims[g]["term_name"]
        else:
            gname[g] = g.split(":", 1)[1]
    ct_rows = []
    for k, c in cells.items():
        native, term, m = placed[k]
        src = f"{m}:" + ("+".join(sorted(c["sources"])) if m == "direct" else native or "none")
        oid = term if m in ("direct", "name_match", "encode_slim", "cancer_line") else native
        ct_rows.append([k, c["name"], oid, src, assign[k],
                        len(c["assays"]), c["n"]])
    ct_rows.sort(key=lambda r: r[0])
    members = collections.defaultdict(list)
    for k, g in assign.items():
        members[g].append(k)
    g_rows = sorted([[g, gname[g], len(ks), ",".join(sorted(ks))] for g, ks in members.items()],
                    key=lambda r: r[0])  # catalogue tables are sorted by their key

    out = Path(out)
    write_tsv(out / "cell_types.tsv", ["cell_key", "name", "ontology_id", "ontology_source",
                                       "group_id", "n_assays", "n_measurements"], ct_rows)
    write_tsv(out / "groups.tsv", ["group_id", "group_name", "n_cell_types", "members"], g_rows)
    write_tsv(out / "ontology_pin.tsv", ["file", "url", "version", "bytes", "sha256", "authority"], pin)
    if report_dir:
        rd = Path(report_dir)
        write_tsv(rd / "unmapped.tsv", ["cell_key", "name", "native_id", "reason"], sorted(unmapped))
        write_report(rd / "GROUPS.md", ct_rows, g_rows, pin, placed)
    print(f"cell_types {len(ct_rows)} groups {len(g_rows)} unmapped {len(unmapped)} "
          f"max_group {max(r[2] for r in g_rows)}")
    return ct_rows, g_rows


def write_report(path, ct_rows, g_rows, pin, placed):
    sizes = collections.Counter(r[2] for r in g_rows)
    methods = collections.Counter(m for _, _, m in placed.values())
    over = [r for r in g_rows if r[2] > MAX_GROUP]
    n = len(ct_rows)
    lines = [
        "# Epi4D similarity groups (t405 C2)", "",
        "Generated by `PYTHONPATH=tools python -m epi4d.groups --survey-root <SURVEY> "
        "--ontology-dir <dir> --out configs/epi4d_v1 --report-dir cruxvault/results/t405/groups`.",
        "The rules are in the docstring of `tools/epi4d/groups.py`.", "",
        "## Parameters", "",
        "- Anchor level: the ENCODE cell slims (CL) and organ slims (Uberon) that name an ontology "
        "term. CL uses is_a; Uberon uses is_a and part_of.",
        "- Rejected alternative: one fixed ontology depth (5 in both ontologies, max group 12) gave 216 "
        "groups, 188 of them singletons, and mixed groups such as `subdivision of organism along main body axis` (pancreas, spleen, coronary artery, right lobe of liver, ...), while `liver` "
        "(depth 4) stayed apart from `right lobe of liver` (depth 6). Shortest-path depths are uneven "
        "across branches (Uberon liver 4, colon 7, pancreas 7; CL stem cell 2, B cell 6).",
        f"- Maximum group size: {MAX_GROUP} cell types. A larger group is split one level deeper. "
        "The value 20 was chosen over 12 and 16: the 17 CD4-positive alpha-beta T cell types fell into "
        "6 groups at both 12 and 16 (memory, helper, activated, naive, regulatory), and the 20 "
        "fibroblasts into 8, so near-duplicate cell types could land in different splits. DESIGN.md section 6 splits a "
        "poorly correlated group after the canary, while a merge goes to the PI, so the cap errs large. "
        "Cap 12 gave 142 groups, cap 16 gave 125, cap 20 gives the table below.",
        f"- Groups still above {MAX_GROUP} (no deeper split exists): {len(over)}.", "",
        "## Ontology pin", "", "| file | version | bytes | sha256 |", "|---|---|---|---|",
    ]
    lines += [f"| {f} | {v} | {b} | `{s}` |" for f, _, v, b, s, _ in pin]
    lines += ["", f"The authority copy of each file is `{AUTHORITY}<file>` (column `authority`).",
              f"Input scope: `configs/epi4d_v1/measurements.tsv`, sha256 `{MEASUREMENTS_SHA256}` "
              "(decision A22), checked at run time."]
    lines += ["", "## Mapping", "",
              f"- Cell types: {n}. Groups: {len(g_rows)}.",
              "- Placement method (cell types): " + ", ".join(
                  f"{m} {c}" for m, c in sorted(methods.items())) + ".",
              "- `direct`: the source metadata gives a CL or Uberon id. `name_match`: the ENCODE term "
              "name equals a CL or Uberon name or exact synonym. `encode_slim`: the most specific CL term "
              "of the ENCODE cell_slims, else the most specific Uberon term of the organ_slims. `cancer_line`: a "
              "cell line with the ENCODE cell slim `cancer cell`, kept as a group of one under its own "
              "EFO id. `unmapped`: listed in `unmapped.tsv`, a group of one under its source id.",
              "- `ontology_source` in `cell_types.tsv` is `<method>:<detail>`: the sources for `direct`, "
              "else the source id. `n_assays` counts the panel assays without control.", "",
              "## Group size distribution", "", "| group size | groups | cell types |", "|---|---|---|"]
    lines += [f"| {s} | {c} | {s * c} |" for s, c in sorted(sizes.items())]
    lines += ["", f"## Groups with 2 or more cell types", "",
              "| group_id | group_name | n | members |", "|---|---|---|---|"]
    lines += [f"| {g} | {nm} | {k} | {m.replace(',', ', ')} |" for g, nm, k, m in sorted(g_rows, key=lambda r: (-r[2], r[0])) if k >= 2]
    lines.append("")
    Path(path).write_text("\n".join(lines), encoding="utf-8")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--survey-root", required=True)
    ap.add_argument("--ontology-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--report-dir", default="cruxvault/results/t405/groups")
    ap.add_argument("--measurements", default="configs/epi4d_v1/measurements.tsv")
    a = ap.parse_args(argv)
    run(a.survey_root, a.ontology_dir, a.out, a.report_dir, a.measurements)


if __name__ == "__main__":
    main()
