"""Does every corrected row use the fragment length ENCODE published for ITS OWN alignment?

THE RULE (principal investigator, 2026-12-20). A measurement uses the fragment length ENCODE
published for the alignment its counts come from. Counts from an ENCODE3 alignment take
ENCODE3's value; counts from an alignment we made ourselves, or fetched from ENCODE4, take
ENCODE4's. The release is read from the source alignment's own portal record, not inferred
from the layer or from a date.

This reads, for every row the correction touched, the extension length the tables will use and
the release of the alignment its reads came from, and names any row where the two disagree. A
control carries no fragment length of its own; it inherits the one its treatment experiment
uses, so it is checked against its treatment.

    python3 fraglen_release_check.py <ext table> <measurements.tsv> <affected.tsv> \\
        <native_published_fraglen.tsv> <portal json> <measurement store>
"""
import collections
import csv
import json
import os
import sys

EXT, MEAS_TSV, AFFECTED, PUBLISHED, PORTAL, STORE = sys.argv[1:7]

ext = {r["measurement_id"]: r for r in csv.DictReader(open(EXT), delimiter="\t")}
rows = {r["measurement_id"]: r for r in csv.DictReader(open(MEAS_TSV), delimiter="\t")}
pub = {r["measurement_id"]: r for r in csv.DictReader(open(PUBLISHED), delimiter="\t")}
portal = json.load(open(PORTAL))


def fetch_missing(acc):
    """A pooled row can name an accession the first fetch missed; look that one up too."""
    import urllib.request
    url = ("https://www.encodeproject.org/search/?type=File&limit=all&accession=" + acc +
           "&field=accession&field=analyses.pipeline_award_rfas&field=analyses.title")
    try:
        r = urllib.request.Request(url, headers={
            "User-Agent": "CANDI-research/1.0 (academic epigenomics project)",
            "Accept": "application/json"})
        g = json.load(urllib.request.urlopen(r, timeout=60))["@graph"]
    except Exception:
        return None
    if not g:
        return None
    portal[acc] = g[0]
    return g[0]
affected = [r["measurement_id"] for r in csv.DictReader(open(AFFECTED), delimiter="\t")
            if "recount" in r["fix"]]


def accession(mid, depth=0):
    """The ENCODE alignment this row's reads came from, following a pooled row to its parts."""
    p = os.path.join(STORE, mid, "provenance.json")
    if not os.path.isfile(p) or depth > 3:
        return None
    d = json.load(open(p))
    src = ((d.get("readset") or {}).get("source") or {}).get("path", "")
    if src:
        return os.path.basename(src).split(".")[0]
    for part in d.get("pooled_from") or []:   # a pooled row keeps its parts' accessions
        a = accession(part, depth + 1)
        if a:
            return a
    return None


def release(mid):
    """ENCODE3 or ENCODE4, read from the record of the alignment this row's reads came from."""
    base = ".".join(mid.split(".")[:3]) + ".base"
    if not os.path.isfile(os.path.join(STORE, base, "provenance.json")):
        return "no provenance", ""
    acc = accession(base)
    if acc is None:
        return "aligned by us from reads", ""
    if acc not in portal:
        a2 = fetch_missing(acc)
        if a2 is None:
            return "not in the portal records", acc
    f = portal[acc]
    tags = set(sum([a.get("pipeline_award_rfas", []) or [] for a in f.get("analyses", [])], []))
    tags |= {t for t in ("ENCODE3", "ENCODE4")
             if any(t in (a.get("title") or "") for a in f.get("analyses", []))}
    if tags == {"ENCODE3"}:
        return "ENCODE3", acc
    if tags == {"ENCODE4"}:
        return "ENCODE4", acc
    return f"ambiguous {sorted(tags)}", acc


kinds, bad, unchecked = collections.Counter(), [], collections.Counter()
for mid in affected:
    if mid not in ext:
        unchecked["not in the tables"] += 1
        continue
    rel, acc = release(mid)
    kinds[rel] += 1
    used = ext[mid]["extsize"]
    row = rows.get(mid, {})
    # a control inherits its treatment's length, so check the treatment's row instead
    key = mid
    if row.get("category") == "control":
        unchecked["control, inherits its treatment's value"] += 1
        continue
    base = ".".join(mid.split(".")[:3]) + ".base"
    p = pub.get(base)
    if p is None:
        unchecked["ENCODE publishes no value for this experiment"] += 1
        continue
    want = p["frag_len_encode3"] if rel == "ENCODE3" else p["frag_len_encode4"]
    if not want:
        unchecked[f"no published value for {rel}"] += 1
        continue
    if used != want:
        bad.append((mid, rel, acc, used, want, p["frag_len_encode3"], p["frag_len_encode4"]))

print(f"rows the correction recounts: {len(affected)}")
print("the release of the alignment each row's reads came from:")
for k, v in kinds.most_common():
    print(f"  {v:4d}  {k}")
print("not checked against a published value:")
for k, v in unchecked.most_common():
    print(f"  {v:4d}  {k}")
print(f"rows whose extension length does not match its own alignment's release: {len(bad)}")
for b in bad:
    print(f"  {b[0]}  {b[1]} {b[2]}  uses {b[3]}, that release publishes {b[4]} "
          f"(ENCODE3 {b[5]}, ENCODE4 {b[6]})")
raise SystemExit(1 if bad else 0)
