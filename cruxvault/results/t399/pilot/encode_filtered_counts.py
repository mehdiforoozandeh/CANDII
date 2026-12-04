"""ENCODE's filtered read count per pilot replicate: the samtools flagstat quality metric of the
filtered BAM that the released signal derives from. Metadata only (ENCODE REST API).

usage: python -I encode_filtered_counts.py <files.tsv> <out.tsv>
"""
import csv
import json
import sys
import urllib.request

H = "https://www.encodeproject.org"


def get(p):
    r = urllib.request.Request(H + p, headers={"User-Agent": "generic-client", "Accept": "application/json"})
    return json.load(urllib.request.urlopen(r, timeout=120))


rows = [r for r in csv.DictReader(open(sys.argv[1]), delimiter="\t")
        if r["filtered_counterpart"] and r["kind"] == "unfiltered alignments"]
seen, out = set(), []
for r in rows:
    f = r["filtered_counterpart"]
    if f in seen:
        continue
    seen.add(f)
    fo = get(f"/files/{f}/?format=json")
    qm = [m for m in fo.get("quality_metrics", []) if isinstance(m, dict)]
    q = [m for m in qm if m["@type"][0] in ("SamtoolsFlagstatsQualityMetric",
                                            "ChipAlignmentQualityMetric", "AtacAlignmentQualityMetric")]
    fl = [m.get("estimated_fragment_len") for m in qm if m.get("estimated_fragment_len") is not None]
    tot = [x.get("total", x.get("total_reads")) for x in q]
    out.append({"unfiltered": r["file"], "filtered": f, "dataset": r["dataset"],
                "run_type": r["run_type"], "encode_filtered_total": tot[0] if tot else "",
                "encode_filtered_mapped": q[0].get("mapped", q[0].get("mapped_reads")) if q else "",
                "encode_metric_type": q[0]["@type"][0] if q else "",
                "encode_fraglen": fl[0] if fl else "",
                "n_flagstat_objects": len(q), "filtered_file_size": fo.get("file_size", "")})
    print(out[-1], flush=True)
with open(sys.argv[2], "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(out)
