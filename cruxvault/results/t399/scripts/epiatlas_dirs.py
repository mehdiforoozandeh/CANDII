"""List the top directory of every EpiATLAS epigenome (HTML index only) and record which assay
subdirectories exist (Input/ means a ctl_noseq.bam is served there).

usage: python -I epiatlas_dirs.py <EpiATLAS_experiment_metadata.csv> <out_tsv>
"""
import csv
import re
import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor

B = "https://ihec-epigenomes.org/epiatlas/index/base_data"
UA = {"User-Agent": "metadata-survey/1.0"}


def ls(e):
    for k in range(4):
        try:
            req = urllib.request.Request(f"{B}/{e}/", headers=UA)
            with urllib.request.urlopen(req, timeout=60) as r:
                t = r.read().decode()
            return e, ";".join(re.findall(r'href="([A-Za-z0-9_.-]+)/"', t))
        except Exception as x:  # noqa: BLE001
            if getattr(x, "code", None) == 404:
                return e, "HTTP404"
            time.sleep(2 ** (k + 1))
    return e, "ERROR"


epis = sorted({r["epirr_id"].split(".")[0] for r in csv.DictReader(open(sys.argv[1]))})
with ThreadPoolExecutor(4) as ex, open(sys.argv[2], "w") as fh:
    fh.write("epirr\tsubdirs\n")
    for e, d in ex.map(ls, epis):
        fh.write(f"{e}\t{d}\n")
