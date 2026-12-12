#!/usr/bin/env python3
"""Covariates TSV of the finished EIC blind targets (t390, blind boards).

Runs score_entry.py's own `val-cov` rule unchanged (pooled uniform base row; frag_len from the row,
else the fragment-length table; control = the control measurement's store counts.h5), pointed at
the blind tables, the blind fragment-length table and the given target list.
  python blind_cov.py <code root> <pred folder> <out cov.tsv>
Targets = every counts/<track>.h5 of <pred> of the finished size (485110096 bytes) whose
signal/<track>.npy exists (predict.py's finished-target rule).
DNase-seq rows: val-cov leaves frag_len empty (the validation board skips QN). Step 4 (QN peaks,
min length = d) needs it, so it is set to 150, the DNase-seq route's fixed d (signal_from_counts:
`--extsize 150`), the value the 3-track blind entry used for C12M02 (run_probe.sh conf).
"""
import csv
import sys
import tempfile
from pathlib import Path

code, pred, out = sys.argv[1:4]
sys.path.insert(0, f"{code}/tools/eic_entry")
import score_entry as SE  # noqa: E402

SE.TABLES = "/project/def-maxwl/mforooz/ONION/tables/eic_v1_2_blind/measurements.tsv"
SE.FRAGLEN = "/project/def-maxwl/mforooz/ONION/eicx_blind/fraglen_blind_eic_v1_2_blind.tsv"
p = Path(pred)
tracks = sorted(h.stem for h in (p / "counts").glob("C*M*.h5")
                if h.stat().st_size == 485110096 and (p / "signal" / f"{h.stem}.npy").exists())
d = tempfile.mkdtemp()
with open(f"{d}/metadata_validation_data.tsv", "w") as fh:     # val-cov reads its track list here
    fh.write("cell_type_id\tmark_id\n" + "".join(f"{t[:3]}\t{t[3:]}\n" for t in tracks))
SE.VAL_TRUTH = d
print(f"{len(tracks)} finished targets")
SE.cmd_val_cov(type("A", (), {"cov": out})())
with open(out) as fh:
    rows = list(csv.DictReader(fh, delimiter="\t"))
for r in rows:
    if r["route"] == "dnase" and not r["frag_len"]:
        r.update(frag_len="150", frag_len_source="dnase route d = 150 (--extsize 150)")
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
