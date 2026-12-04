"""ENCODE portal metadata of the ENCSR806XIU FASTQs (public, metadata only; no read data)."""
import json, sys, urllib.request
H = {"Accept": "application/json"}
def get(u):
    return json.load(urllib.request.urlopen(urllib.request.Request(u, headers=H), timeout=60))
q = ("https://www.encodeproject.org/search/?type=File&dataset=/experiments/ENCSR806XIU/"
     "&file_format=fastq&format=json&limit=all")
keep = ("accession", "biological_replicates", "technical_replicates", "run_type", "paired_end",
        "paired_with", "file_size", "md5sum", "read_count", "read_length", "status",
        "submitted_file_name")
rows = sorted(({k: f.get(k) for k in keep} for f in get(q)["@graph"]), key=lambda r: r["accession"])
json.dump(rows, sys.stdout, indent=1, sort_keys=True)
print()
