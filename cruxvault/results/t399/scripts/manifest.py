"""Write inputs_manifest.tsv: every downloaded metadata file with its size and sha256.

usage: python -I manifest.py <dl_dir> <out_tsv>
"""
import hashlib
import os
import sys

URL = {"chipatlas": "https://chip-atlas.dbcls.jp/data/metadata/experimentList.tab (Last-Modified 2026-10-14)",
       "epiatlas": "https://ihec-epigenomes.org/epiatlas/index/readme/",
       "ena": "https://www.ebi.ac.uk/ena/portal/api/search (result=read_run)",
       "encode": "https://www.encodeproject.org/search/ (format=json, limit=all)"}
dl, out = sys.argv[1], sys.argv[2]
with open(out, "w") as fh:
    fh.write("file\tbytes\tsha256\tsource\n")
    for sub in sorted(URL):
        for f in sorted(os.listdir(os.path.join(dl, sub))):
            p = os.path.join(dl, sub, f)
            if f.endswith((".html", ".txt")) and sub != "epiatlas":
                continue
            h = hashlib.sha256(open(p, "rb").read()).hexdigest()
            fh.write(f"{sub}/{f}\t{os.path.getsize(p)}\t{h}\t{URL[sub]}\n")
