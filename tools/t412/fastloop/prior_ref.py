"""t412 fast loop reference: r_mu_obs of the full baseline model on the fast loop's bins (Fir).

    python tools/t412/fastloop/prior_ref.py --index /scratch/mforooz/t406/CF/tracks_sparse.tsv
        --evalset /scratch/mforooz/t406/sparse_v131/evalset_sparse.json --out <tsv>

The baseline is t401 rcp_combo_w2x_unet_ext seed 0 (trained genome-wide on the eic_v1_3 tables,
160,000 windows); its sparse-set prediction (index column pred_counts, group mu) is the t406 S1
prediction, arm A (own covariates). Observed counts: index column obs_counts. Bins: the sparse
evalset's regions on chr1, chr8, chr21 minus the blacklist, exactly as fast_score.py. Last line:
the median over targets.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import h5py
import numpy as np

_HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(_HERE))
from fast_score import CHROMS, blacklist_bins, boot_median, pearson  # noqa: E402


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--index", required=True)
    ap.add_argument("--evalset", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    ev = json.loads(Path(a.evalset).read_text())
    rb = int(ev.get("region_bins", 16384))
    regions = [(c, int(s)) for c, s in ev["regions"] if c in CHROMS]
    bl = blacklist_bins()
    rows = [r for r in csv.DictReader(open(a.index), delimiter="\t")
            if r["board"] == "validation" and r["scored"] == "1"]
    out = []
    for r in rows:
        mus, ys = [], []
        with h5py.File(r["pred_counts"], "r") as fp, h5py.File(r["obs_counts"], "r") as fo:
            for c, s in regions:
                n = min(rb, fo[c].shape[0] - s, fp["mu"][c].shape[0] - s)
                m = np.ones(n, bool)
                ids = bl.get(c)
                if ids is not None:
                    m[ids[(ids >= s) & (ids < s + n)] - s] = False
                mus.append(fp["mu"][c][s:s + n].astype(np.float64)[m])
                ys.append(fo[c][s:s + n].astype(np.float64)[m])
        out.append({"track": r["track"], "measurement_id": r["measurement_id"],
                    "assay": r["assay_name"],
                    "r_mu_obs_prior": pearson(np.concatenate(mus), np.concatenate(ys))})
    with open(a.out, "w") as fh:
        fh.write("track\tmeasurement_id\tassay\tr_mu_obs_prior\n")
        for o in out:
            fh.write(f"{o['track']}\t{o['measurement_id']}\t{o['assay']}\t{o['r_mu_obs_prior']:.6f}\n")
        med = boot_median([o["r_mu_obs_prior"] for o in out])
        fh.write(f"# median over {len(out)} targets {med[0]:.4f} [{med[1]:.4f}, {med[2]:.4f}]\n")
    print(open(a.out).read().splitlines()[-1])
    return 0


if __name__ == "__main__":
    sys.exit(main())
