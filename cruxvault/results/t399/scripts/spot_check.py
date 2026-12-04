"""Second-method check of the ChIP-Atlas -> ENCODE dedup (t399).

Draws 20 ChIP-Atlas experiments (seed 0): 10 that the dedup linked to ENCODE and 10 that it did
not, the latter drawn from cell types that ENCODE also profiles (the hardest case). For each, it
asks the ENCODE portal directly, by three independent routes: (1) File search on each SRA run
accession (dbxrefs=SRA:<SRR>), (2) Experiment search on the GEO sample (dbxrefs=GEO:<GSM>),
(3) free-text search for the SRX accession. Then it compares with the dedup's own link.

usage: python -I spot_check.py <scratch> <out_tsv>
"""
import json
import os
import sys
import time
import urllib.parse
import urllib.request

import pandas as pd

S = sys.argv[1]
UA = {"User-Agent": "metadata-survey/1.0", "Accept": "application/json"}


def q(params):
    url = "https://www.encodeproject.org/search/?" + urllib.parse.urlencode(params)
    for k in range(5):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=120) as r:
                time.sleep(0.3)
                return json.load(r).get("@graph", [])
        except Exception as e:  # noqa: BLE001
            if getattr(e, "code", None) == 404:
                return []
            time.sleep(2 ** (k + 1))
    return None


U = pd.read_csv(os.path.join(S, "work/units.tsv"), sep="\t", dtype=str, keep_default_na=False)
ca = U[(U.source == "ChIP-Atlas") & (U.runs != "")]
comp_enc = U[U.source == "ENCODE"].groupby("component").exp_id.apply(lambda s: ";".join(sorted(s)))
ca = ca.assign(linked=ca.component.map(comp_enc).fillna(""))
enc_cells = set(U[U.source == "ENCODE"].cell_key)
a = ca[ca.linked != ""].sample(10, random_state=0)
b = ca[(ca.linked == "") & ca.cell_key.isin(enc_cells)].sample(10, random_state=0)
rows = []
for _, r in pd.concat([a, b]).iterrows():
    found = set()
    for srr in r.runs.split(";")[:5]:
        g = q([("type", "File"), ("dbxrefs", f"SRA:{srr}"), ("field", "dataset"), ("limit", "all")])
        for f in g or []:
            found.add(f["dataset"].strip("/").split("/")[-1])
    for gsm in filter(None, r.gsm.split(";")):
        g = q([("type", "Experiment"), ("dbxrefs", f"GEO:{gsm}"), ("field", "accession"), ("limit", "all")])
        for e in g or []:
            found.add(e["accession"])
    g = q([("searchTerm", r.exp_id), ("type", "Experiment"), ("field", "accession"), ("limit", "all")])
    for e in g or []:
        found.add(e["accession"])
    linked = set(filter(None, r.linked.split(";")))
    rows.append(dict(experiment=r.exp_id, assay=r.assay, cell_type=r.cell_type, gsm=r.gsm,
                     runs_checked=";".join(r.runs.split(";")[:5]),
                     dedup_link=";".join(sorted(linked)), portal_trace=";".join(sorted(found)),
                     agree=int(linked == found or (bool(linked) and linked <= found))))
out = pd.DataFrame(rows)
out.to_csv(sys.argv[2], sep="\t", index=False)
print(out.to_string())
print("agree", out.agree.sum(), "of", len(out))
