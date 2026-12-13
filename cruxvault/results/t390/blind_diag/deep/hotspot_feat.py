"""Pass 2 of the false-high-loci diagnosis (hotspot_loci.md): what sits under each locus.

python hotspot_feat.py --cov COV --pred PREDDIR --loci LOCI.tsv --out OUT.tsv
    [--avg AVG.h5] [--evalset EVAL.json --tables MEAS.tsv] [--tracks T1,T2]
LOCI.tsv: locus, chrom, bin_lo, bin_hi (inclusive).
For every target track of COV (or --tracks) and every locus, one row with, over the locus bins:
  mu_max, mu_pct (percentile of mu_max in the target's own chromosome), obs_max,
  ratio = mu_max / (s * obs at that bin), s = sum(mu) / sum(obs) on the chromosome;
  ctl_fold = control counts at the locus (max) / control chromosome mean per bin;
  in_<k>_fold for each model input (evalset, leave_one_assay_out), max over locus / chrom mean;
  avg_<assay>_fold for each Average group (max over locus / chrom mean).
"""
import argparse, csv, json
import numpy as np, h5py


def fold(ds, chrom, lo, hi, cache):
    key = (ds.file.filename, ds.name)
    if key not in cache:
        cache[key] = float(np.asarray(ds[:], np.float64).mean())
    v = np.asarray(ds[lo:hi + 1], np.float64)
    m = cache[key]
    return float(v.max() / m) if m > 0 else float("nan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cov", required=True)
    ap.add_argument("--pred", required=True)
    ap.add_argument("--loci", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--avg")
    ap.add_argument("--evalset")
    ap.add_argument("--tables")
    ap.add_argument("--tracks")
    a = ap.parse_args()
    cov = [r for r in csv.DictReader(open(a.cov), delimiter="\t")]
    if a.tracks:
        want = set(a.tracks.split(","))
        cov = [r for r in cov if r["track"] in want]
    loci = [r for r in csv.DictReader(open(a.loci), delimiter="\t")]
    inputs = {}
    if a.evalset:
        rows = {r["measurement_id"]: r for r in csv.DictReader(open(a.tables), delimiter="\t")}
        ev = json.load(open(a.evalset))
        for t in ev["imputation_targets"]:
            if t.get("regime", "leave_one_assay_out") != "leave_one_assay_out":
                continue
            tr = rows[t["target"]]["eic_track"]
            if tr and t["split"] in ("blind", "val"):
                inputs[tr] = [(rows[m]["assay"], rows[m]["counts_path"].replace("h5:", ""))
                              for m in t["inputs"]]
    avg = h5py.File(a.avg, "r") if a.avg else None
    cache = {}
    out = []
    for r in cov:
        t = r["track"]
        try:
            h = h5py.File(f"{a.pred}/{t}.h5", "r")
        except OSError:
            print(t, "no prediction", flush=True)
            continue
        g = h5py.File(r["observed_counts"], "r")
        ctl = h5py.File(r["control"], "r") if r.get("control", "").endswith(".h5") else None
        ins = [(x, h5py.File(p, "r")) for x, p in inputs.get(t, [])]
        bych = {}
        for L in loci:
            bych.setdefault(L["chrom"], []).append(L)
        for c, Ls in bych.items():
            mu = h["mu"][c][:].astype(np.float32)
            ob = g[c][:].astype(np.float32)
            n = min(len(mu), len(ob))
            mu, ob = mu[:n], ob[:n]
            s = float(mu.sum() / max(ob.sum(), 1.0))
            srt = np.sort(mu)
            for L in Ls:
                lo, hi = int(L["bin_lo"]), int(L["bin_hi"])
                k = lo + int(np.argmax(mu[lo:hi + 1]))
                row = {"track": t, "locus": L["locus"], "chrom": c, "bin_lo": lo, "bin_hi": hi,
                       "argmax_bin": k, "mu_max": round(float(mu[k]), 2),
                       "mu_pct": round(100.0 * np.searchsorted(srt, mu[k]) / len(srt), 4),
                       "obs_at_argmax": float(ob[k]), "obs_max": float(ob[lo:hi + 1].max()),
                       "s": round(s, 4),
                       "ratio": round(float(mu[k] / max(s * ob[k], 1.0)), 3)}
                if ctl is not None:
                    row["ctl_fold"] = round(fold(ctl[c], c, lo, hi, cache), 2)
                for x, f in ins:
                    row[f"in_{x}_fold"] = round(fold(f[c], c, lo, hi, cache), 2)
                if avg is not None:
                    for grp in avg:
                        if c in avg[grp]:
                            row[f"avg_{grp}_fold"] = round(fold(avg[grp][c], c, lo, hi, cache), 2)
                out.append(row)
        print(t, "done", flush=True)
    keys = []
    for row in out:
        for k in row:
            if k not in keys:
                keys.append(k)
    with open(a.out, "w") as fh:
        w = csv.DictWriter(fh, keys, delimiter="\t", restval="")
        w.writeheader()
        w.writerows(out)


if __name__ == "__main__":
    main()
