"""t399: an extension-count covariates TSV from a t390 overlap one.
python make_cov_ext.py <cov.tsv> <ext.tsv> <ext store root> <out.tsv> [<id map tsv>]
observed_counts and control -> <store>/<id>/counts.h5; adds extsize and control_extsize."""
import csv, sys
from pathlib import Path
cov, ext, store, out = sys.argv[1:5]
ext = {r["measurement_id"]: r for r in csv.DictReader(open(ext), delimiter="\t")}
rows = list(csv.DictReader(open(cov), delimiter="\t"))
miss = []
for r in rows:
    mid = r["measurement_id"]
    if mid not in ext:
        miss.append(mid); continue
    r["observed_counts"] = f"{store}/{mid}/counts.h5"
    r["extsize"] = ext[mid]["extsize"]
    r["control_extsize"] = ""
    if r["control"] not in ("", "none"):
        cid = Path(r["control"]).parent.name
        if cid not in ext:
            miss.append(cid); continue
        r["control"] = f"{store}/{cid}/counts.h5"
        r["control_extsize"] = ext[cid]["extsize"]
    r["observed_signal"] = r.get("observed_signal", "")
if miss:
    sys.exit(f"not in ext table: {miss}")
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader(); w.writerows(rows)
print(f"wrote {out}: {len(rows)} rows")
