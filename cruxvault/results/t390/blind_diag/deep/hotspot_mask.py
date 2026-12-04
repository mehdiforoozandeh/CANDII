"""Pass 3 of the false-high-loci diagnosis: board mse / Pearson with truth-free masks.

python hotspot_mask.py --out DIR --loci LOCI.tsv --v2 V2.bed --scan SCANDIR TRACK [...]
Masks (bins deleted from both prediction and truth, on the board's blacklist-deleted grid):
  rec   recurrent loci (LOCI.tsv: chrom, bin_lo, bin_hi), padded by 40 bins (1 kb)
  v2    ENCODE blacklist v2 (Amemiya 2019) intervals
  own   this target's own 300 count-space false-high bins (SCANDIR/<t>.cand.tsv), padded by 4 bins
  all   rec | v2 | own
Writes DIR/<track>.mask.json.
"""
import argparse, csv, json, sys
import numpy as np

CHROMS = sorted(["chr" + str(i) for i in range(1, 23)] + ["chrX"])
SCORED = "/scratch/mforooz/eicx_blind/score_raw/raw"
TRUTH = "/scratch/mforooz/eicx/moesm2/score_cache/pe/truth"
sys.path.insert(0, "/scratch/mforooz/eicx_blind/entry/code/tools")
sys.path.insert(0, "/scratch/mforooz/eicx_blind/entry/code/src")
from onion_eval import eic_score as EIC  # noqa: E402


def raw_mask(intervals, n):
    m = {c: np.zeros(n[c], bool) for c in CHROMS}
    for c, lo, hi in intervals:
        if c in m:
            m[c][max(lo, 0):min(hi + 1, n[c])] = True
    return m


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--loci", required=True)
    ap.add_argument("--v2", required=True)
    ap.add_argument("--scan", required=True)
    ap.add_argument("tracks", nargs="+")
    a = ap.parse_args()
    bl = EIC.load_blacklist_bins(EIC.asset_dir())
    rec = [(r["chrom"], int(r["bin_lo"]) - 40, int(r["bin_hi"]) + 40)
           for r in csv.DictReader(open(a.loci), delimiter="\t")]
    v2 = []
    for line in open(a.v2):
        f = line.split()
        if len(f) >= 3 and not line.startswith("#"):
            v2.append((f[0], int(f[1]) // 25, int(f[2]) // 25))
    for t in a.tracks:
        pred = EIC.load_prediction(f"{SCORED}/{t}/{t}.npy", CHROMS, bl)
        truth = {c: np.load(f"{TRUTH}/{t}/{c}.npy") for c in CHROMS}
        P, T = EIC.align(pred, truth, CHROMS)
        nraw = {c: P[c].shape[0] + len(bl.get(c, [])) + 2 for c in CHROMS}
        own = [(r["chrom"], int(r["bin"]) - 4, int(r["bin"]) + 4)
               for r in csv.DictReader(open(f"{a.scan}/{t}.cand.tsv"), delimiter="\t")]
        masks = {"rec": raw_mask(rec, nraw), "v2": raw_mask(v2, nraw), "own": raw_mask(own, nraw)}
        masks["all"] = {c: masks["rec"][c] | masks["v2"][c] | masks["own"][c] for c in CHROMS}
        p = np.concatenate([P[c] for c in CHROMS]).astype(np.float64)
        y = np.concatenate([T[c] for c in CHROMS]).astype(np.float64)
        res = {"track": t, "n": int(len(y)), "mse": float(((p - y) ** 2).mean()),
               "r": float(np.corrcoef(p, y)[0, 1])}
        for k, m in masks.items():
            md = np.concatenate([EIC.apply_blacklist(m[c], bl.get(c))[:P[c].shape[0]]
                                 for c in CHROMS])
            keep = ~md
            e2 = (p - y) ** 2
            res[k] = {"n_masked": int(md.sum()), "frac_masked": float(md.mean()),
                      "sse_share": float(e2[md].sum() / e2.sum()),
                      "pred_gt_truth_share_of_masked_sse":
                          float(e2[md & (p > y)].sum() / max(e2[md].sum(), 1e-300)),
                      "mse": float(e2[keep].mean()),
                      "r": float(np.corrcoef(p[keep], y[keep])[0, 1])}
        json.dump(res, open(f"{a.out}/{t}.mask.json", "w"), indent=1)
        print(t, json.dumps({k: (v if not isinstance(v, dict) else
                                 {kk: round(vv, 4) for kk, vv in v.items()})
                             for k, v in res.items()}), flush=True)


if __name__ == "__main__":
    main()
