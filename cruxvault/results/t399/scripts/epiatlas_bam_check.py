"""HEAD-check a seeded sample of EpiATLAS noseq.bam URLs, and list the Input/ directory of a
seeded sample of epigenomes for ctl_noseq.bam. Metadata only: HEAD requests and HTML listings.

usage: python -I epiatlas_bam_check.py <EpiATLAS_experiment_metadata.csv> <out_json>
"""
import csv
import json
import random
import sys
import urllib.request

B = "https://ihec-epigenomes.org/epiatlas/index/base_data"
UA = {"User-Agent": "metadata-survey/1.0"}


def head(url):
    try:
        req = urllib.request.Request(url, method="HEAD", headers=UA)
        with urllib.request.urlopen(req, timeout=60) as r:
            return r.status, int(r.headers.get("Content-Length") or 0)
    except Exception as e:  # noqa: BLE001
        return getattr(e, "code", -1), 0


def listing(url):
    try:
        with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=60) as r:
            return r.read().decode()
    except Exception:  # noqa: BLE001
        return ""


rows = [r for r in csv.DictReader(open(sys.argv[1])) if r["assay_type"] == "ChIP-Seq"]
rng = random.Random(0)
s = rng.sample(rows, 200)
res = {"chip_noseq_sampled": 200, "chip_noseq_200": 0, "failed": []}
for r in s:
    epi = r["epirr_id"].split(".")[0]
    u = (f"{B}/{epi}/{r['experiment_type']}/ihec.chipseq.{r['software_version']}."
         f"{r['epirr_id']}.{r['uuid']}.noseq.bam")
    code, size = head(u)
    if code == 200:
        res["chip_noseq_200"] += 1
    else:
        res["failed"].append([u, code])
epis = sorted({r["epirr_id"].split(".")[0] for r in rows})
se = rng.sample(epis, 50)
res["input_dirs_sampled"] = 50
res["input_dirs_with_ctl_noseq_bam"] = sum("ctl_noseq.bam" in listing(f"{B}/{e}/Input/") for e in se)
json.dump(res, open(sys.argv[2], "w"), indent=1)
print(res["chip_noseq_200"], res["input_dirs_with_ctl_noseq_bam"])
