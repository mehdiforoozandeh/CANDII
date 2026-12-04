"""Fetch ENCODE portal metadata for the Epi4D availability survey (t399).

Experiments (human, status released) for the candidate assays, then their fastq and bam File
objects. Raw JSON is cached under <dl>/encode/ (skip-if-exists). Writes
<work>/encode_experiments.tsv and <work>/encode_files.tsv.

usage: python -I encode_fetch.py <dl_dir> <work_dir>
"""
import csv
import json
import os
import sys
import time
import urllib.parse
import urllib.request

PORTAL = "https://www.encodeproject.org/search/?"
UA = {"User-Agent": "metadata-survey/1.0", "Accept": "application/json"}
HUMAN = ("replicates.library.biosample.donor.organism.scientific_name", "Homo sapiens")

EXP_FIELDS = ["accession", "assay_title", "assay_term_name", "target.label",
              "biosample_ontology.term_name", "biosample_ontology.term_id",
              "biosample_ontology.classification", "lab.title", "award.project", "dbxrefs",
              "replicates.library.biosample.donor.accession", "replicates.library.accession",
              "replicates.biological_replicate_number", "status", "possible_controls",
              "date_released", "replication_type"]
FILE_FIELDS = ["accession", "dataset", "file_format", "output_type", "assembly", "run_type",
               "read_length", "status", "dbxrefs", "lab.title", "paired_end",
               "platform.term_name", "read_count", "replicate.biological_replicate_number",
               "replicate.library.accession", "restricted", "no_file_available"]

# (cache name, experiment query terms). TF ChIP-seq is restricted to CTCF and POLR2A targets
# (including phospho forms, labelled by the portal as POLR2AphosphoS2 / S5).
EXP_QUERIES = [
    ("dnase", [("assay_title", "DNase-seq")]),
    ("atac", [("assay_title", "ATAC-seq")]),
    ("histone", [("assay_title", "Histone ChIP-seq")]),
    ("mint", [("assay_title", "Mint-ChIP-seq")]),
    ("tf_ctcf", [("assay_title", "TF ChIP-seq"), ("target.label", "CTCF")]),
    ("tf_polr2a", [("assay_title", "TF ChIP-seq"), ("target.label", "POLR2A"),
                   ("target.label", "POLR2AphosphoS2"), ("target.label", "POLR2AphosphoS5")]),
    ("control", [("assay_title", "Control ChIP-seq")]),
    ("control_mint", [("assay_title", "Control Mint-ChIP-seq")]),
    ("rna_total", [("assay_title", "total RNA-seq")]),
    ("rna_polya", [("assay_title", "polyA plus RNA-seq")]),
    ("rna_polyaminus", [("assay_title", "polyA minus RNA-seq")]),
]
# File queries by assay_term_name (File search has no organism facet; filter by dataset later).
FILE_TERMS = ["DNase-seq", "ATAC-seq", "ChIP-seq", "Mint-ChIP-seq", "RNA-seq",
              "polyA plus RNA-seq", "polyA minus RNA-seq"]


def get(url, cache):
    if os.path.exists(cache):
        with open(cache) as fh:
            return json.load(fh)
    for k in range(6):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=900) as r:
                body = r.read()
            js = json.loads(body)
            with open(cache, "w") as fh:
                fh.write(body.decode())
            time.sleep(0.5)
            return js
        except Exception as e:  # noqa: BLE001
            if getattr(e, "code", None) == 404:
                js = {"@graph": []}
                with open(cache, "w") as fh:
                    json.dump(js, fh)
                return js
            wait = 2 ** (k + 2)
            print(f"retry {k} in {wait}s: {e}", file=sys.stderr)
            time.sleep(wait)
    raise RuntimeError(url)


def g(d, path):
    """Values at a dotted path, flattening lists."""
    cur = [d]
    for p in path.split("."):
        nxt = []
        for c in cur:
            if isinstance(c, dict) and p in c:
                v = c[p]
                nxt.extend(v if isinstance(v, list) else [v])
        cur = nxt
    out = []
    for c in cur:
        if isinstance(c, dict):
            c = c.get("accession") or c.get("@id") or ""
        if isinstance(c, str) and c.startswith("/"):
            c = [x for x in c.split("/") if x][-1]
        out.append(str(c))
    seen = []
    for c in out:
        if c not in seen:
            seen.append(c)
    return ";".join(seen)


def main(dl, work):
    os.makedirs(os.path.join(dl, "encode"), exist_ok=True)
    exps = {}
    for name, terms in EXP_QUERIES:
        q = [("type", "Experiment"), ("status", "released"), HUMAN] + terms
        q += [("field", f) for f in EXP_FIELDS] + [("limit", "all"), ("format", "json")]
        js = get(PORTAL + urllib.parse.urlencode(q), os.path.join(dl, "encode", f"exp_{name}.json"))
        print(name, len(js["@graph"]), file=sys.stderr)
        for e in js["@graph"]:
            row = {f: g(e, f) for f in EXP_FIELDS}
            row["query"] = name
            exps[row["accession"]] = row
    cols = ["query"] + EXP_FIELDS
    with open(os.path.join(work, "encode_experiments.tsv"), "w") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in exps.values():
            w.writerow(r)
    n = 0
    with open(os.path.join(work, "encode_files.tsv"), "w") as fh:
        w = csv.DictWriter(fh, FILE_FIELDS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for term in FILE_TERMS:
            for fmt in ("fastq", "bam"):
                q = [("type", "File"), ("assay_term_name", term), ("file_format", fmt)]
                q += [("field", f) for f in FILE_FIELDS] + [("limit", "all"), ("format", "json")]
                cache = os.path.join(dl, "encode", f"files_{term}_{fmt}.json")
                js = get(PORTAL + urllib.parse.urlencode(q), cache)
                k = 0
                for f in js["@graph"]:
                    row = {c: g(f, c) for c in FILE_FIELDS}
                    if row["dataset"] in exps:
                        w.writerow(row)
                        k += 1
                print(term, fmt, len(js["@graph"]), "kept", k, file=sys.stderr)
                n += k
    print("experiments", len(exps), "files", n, file=sys.stderr)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
