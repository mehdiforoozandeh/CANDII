"""Flag ChIP-Atlas experiments that are ENCODE experiments with status archived (outside the
released set the survey counts), by GEO sample (GSM) or ENCODE library accession.

usage: python -I encode_archived.py <scratch>
writes <scratch>/work/chipatlas_encode_archived.tsv
"""
import json
import os
import re
import sys
import urllib.error
import urllib.parse
import urllib.request

import pandas as pd

S = sys.argv[1]
UA = {"User-Agent": "metadata-survey/1.0", "Accept": "application/json"}
TITLES = ["DNase-seq", "ATAC-seq", "Histone ChIP-seq", "TF ChIP-seq", "Control ChIP-seq",
          "Mint-ChIP-seq"]
gsm, lib = {}, {}
for t in TITLES:
    cache = os.path.join(S, "dl/encode", f"archived_{t.replace(' ', '_')}.json")
    if not os.path.exists(cache):
        q = [("type", "Experiment"), ("status", "archived"), ("assay_title", t),
             ("replicates.library.biosample.donor.organism.scientific_name", "Homo sapiens"),
             ("field", "accession"), ("field", "dbxrefs"), ("field", "replicates.library.accession"),
             ("limit", "all"), ("format", "json")]
        url = "https://www.encodeproject.org/search/?" + urllib.parse.urlencode(q)
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=600) as r:
                open(cache, "wb").write(r.read())
        except urllib.error.HTTPError as e:  # the portal answers 404 for an empty search
            if e.code != 404:
                raise
            open(cache, "w").write('{"@graph": []}')
    for e in json.load(open(cache))["@graph"]:
        for x in e.get("dbxrefs", []):
            if x.startswith("GEO:GSM"):
                gsm[x[4:]] = e["accession"]
        for rep in e.get("replicates", []):
            a = (rep.get("library") or {}).get("accession")
            if a:
                lib[a] = e["accession"]
    print(t, len(gsm), len(lib), file=sys.stderr)
U = pd.read_csv(os.path.join(S, "work/units.tsv"), sep="\t", dtype=str, keep_default_na=False)
ca = U[U.source == "ChIP-Atlas"]
rows = []
for _, r in ca.iterrows():
    hits = {gsm[g] for g in r.gsm.split(";") if g in gsm}
    hits |= {lib[a] for a in r.enc_refs.split(";") if a in lib}
    if hits:
        rows.append(dict(experiment=r.exp_id, assay=r.assay, encode_archived=";".join(sorted(hits))))
pd.DataFrame(rows, columns=["experiment", "assay", "encode_archived"]).to_csv(
    os.path.join(S, "work/chipatlas_encode_archived.tsv"), sep="\t", index=False)
print("flagged", len(rows))
