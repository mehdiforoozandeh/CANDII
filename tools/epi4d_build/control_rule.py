"""The frozen rule for input-control pairs (ruling 34; BUILD_PLAN.md section 8, requirement (d)).

usage: control_rule.py PAIR.npz PAIR.json --ref-dir REF/qc --out OUT.json [--track t3_localp1_assay]

PAIR.npz is a build_pair.py output (keys ref, h1, h2 and the converted track, per chromosome). A pair passes when
(1) its background ratio against the ENCODE copy is within 0.8 to 1.4: metrics.py's bg_varmean_ratio of the track
depth-matched by mappable mass (t3@mm) against the reference, background bins from the reference p-score; and
(2) its genome-wide Pearson correlation with the ENCODE copy at 25 bp, outside excluded and low-mappability bins, is
at least 0.9 times the Pearson correlation of the two reference halves on the same bins."""
import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "frozen"))
import metrics as M  # noqa: E402

RES = 25
ap = argparse.ArgumentParser()
ap.add_argument("npz"); ap.add_argument("json"); ap.add_argument("--ref-dir", required=True)
ap.add_argument("--out", required=True); ap.add_argument("--track", default="t3_localp1_assay")
a = ap.parse_args()
z = np.load(a.npz); meta = json.load(open(a.json))
chroms = sorted({k.split("|")[1] for k in z.files}, key=lambda c: (len(c), c))
L = int(meta["L_ca_fit"]); k = max([x for x in (24, 36, 50, 100) if x <= L] or [24])
if not os.path.exists(f"{a.ref_dir}/k{k}.umap.bed.gz"):
    k = 36
excl = f"{a.ref_dir}/exclusion_ENCFF356LFX.bed.gz"; umap = f"{a.ref_dir}/k{k}.umap.bed.gz"
X = {t: [] for t in ("ref", "h1", "h2", "trk")}; keep, low = [], []
for c in chroms:
    nb = z[f"ref|{c}"].size; G = nb * RES
    keep.append(M.bin_frac(M.bed_mask(excl, c, G), nb) == 0); low.append(M.bin_frac(M.bed_mask(umap, c, G), nb) < 0.5)
    for t, key in (("ref", "ref"), ("h1", "h1"), ("h2", "h2"), ("trk", a.track)):
        X[t].append(z[f"{key}|{c}"].astype(np.float64))
keep = np.concatenate(keep); low = np.concatenate(low)[keep]
X = {t: np.concatenate(v)[keep] for t, v in X.items()}
ref, trk = X["ref"], X["trk"]
trk_mm = trk * (ref[~low].sum() / max(trk[~low].sum(), 1e-9))
P = M.pscore(ref, ref.mean())
peak = (P >= M.PEAK_P) & ~low
near = np.convolve(peak.astype(np.int32), np.ones(81, np.int32), mode="same") > 0
bg = ~near & ~low
vm = lambda x: x.var() / max(x.mean(), 1e-9)  # noqa: E731
bg_ratio = float(vm(trk_mm[bg]) / max(vm(ref[bg]), 1e-9))
mp = ~low
r_trk = float(np.corrcoef(trk[mp], ref[mp])[0, 1]); r_half = float(np.corrcoef(X["h1"][mp], X["h2"][mp])[0, 1])
o = dict(srx=meta["srx"], layout=meta["layout"], L=L, umap_k=k, track=a.track, bg_ratio=bg_ratio,
         bg_ok=bool(0.8 <= bg_ratio <= 1.4), pearson_track_ref=r_trk, pearson_half_half=r_half,
         pearson_ok=bool(r_trk >= 0.9 * r_half), n_peak_bins=int(peak.sum()))
o["pass"] = bool(o["bg_ok"] and o["pearson_ok"])
json.dump(o, open(a.out, "w"), indent=1)
print(json.dumps(o))
