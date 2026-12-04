"""Predicted and observed counts per read on chr21, from EXISTING prediction runs (no new prediction).
python cpr.py <counts dir> <measurements.tsv> <out.tsv>
Per <track>.h5: pred = sum of mu on chr21; obs = sum of the target row's store counts on chr21."""
import csv, sys
from pathlib import Path
import h5py, numpy as np
cdir, meas, out = sys.argv[1:4]
rows = {r["measurement_id"]: r for r in csv.DictReader(open(meas), delimiter="\t")}
with open(out, "w") as fo:
    fo.write("track\tmeasurement_id\tassay\tcell\tin_eic\trun_type\tread_length\tdepth_reads\tpred_chr21\tobs_chr21\n")
    for p in sorted(Path(cdir).glob("*.h5")):
        with h5py.File(p, "r") as f:
            mid = f.attrs["measurement_id"]
            if "chr21" not in f["mu"]:
                continue
            mu = f["mu"]["chr21"][()].astype(np.float64)
        r = rows[mid]
        with h5py.File(r["counts_path"].split("h5:", 1)[1], "r") as g:
            ob = g["chr21"][()].astype(np.float64)
        n = min(len(mu), len(ob))
        fo.write("\t".join(map(str, [p.stem, mid, r["assay"], r["cell"], r["in_eic"], r["run_type"], r["read_length"],
                                     r["depth_reads"], mu[:n].sum(), ob[:n].sum()])) + "\n")
        print(p.stem, flush=True)
