"""t434 dna-encoder part 3: the wider paired read (arm minus reference) for the augmentation test.

    python dna_read2.py --arm "ekF/A_s{s}.json" --ref "ekF/B_s{s}.json" --seeds 0,1,2 \
        [--cov-arm "covF/A_s{s}.json" --cov-ref "covF/B_s{s}.json"] [--out X.json]

Kit rows (full and thin3): gwcorr, gwspear, ln mse, ln mseprom, ln mse1obs, ln mse1imp, nll, crps,
crps_oracle_scaled, scale_error, c_star (the log2 factor on the predicted mean that minimises CRPS;
above 0 means the prediction is too low). Pilot-scorer rows: cov90, cov50, pit_mean, and
ln_mean_ratio = ln(sum of predicted mean / sum of observed count) per target. Each line: mean of the
paired difference, twice the larger standard error (over seeds, over targets), a star when the
absolute mean exceeds it, then the level of the reference and of the arm. Groups for ln mse, gwcorr.
"""
import argparse
import json

import numpy as np

BROAD = {"H3K27me3", "H3K36me3", "H3K9me3", "H3K79me2", "H4K20me1", "H3K9me2"}
KIT = [("gwcorr", 0), ("gwspear", 0), ("mse", 1), ("mseprom", 1), ("mse1obs", 1), ("mse1imp", 1), ("nll", 0),
       ("crps", 0), ("crps_oracle_scaled", 0), ("scale_error", 0), ("c_star", 0)]
COV = ["cov90", "cov50", "pit_mean", "ln_mean_ratio"]


def grp(a):
    return "accessibility" if a in ("ATAC-seq", "DNase-seq") else ("broad" if a in BROAD else "sharp")


def table(A, B, tracks, seeds, m, ln):
    f = (lambda v: np.log(v)) if ln else (lambda v: v)
    a = np.array([[f(A[(t, s)][m]) for s in seeds] for t in tracks])
    b = np.array([[f(B[(t, s)][m]) for s in seeds] for t in tracks])
    return a, b


def line(name, a, b):
    d = a - b
    se = max(d.mean(1).std(ddof=1) / np.sqrt(d.shape[0]), d.mean(0).std(ddof=1) / np.sqrt(d.shape[1]) if d.shape[1] > 1 else 0)
    star = "*" if abs(d.mean()) > 2 * se else ""
    print(f"  {name:22s} {d.mean():+.4f} ({2 * se:.4f}){star:1s}  ref {b.mean():.4f}  arm {a.mean():.4f}")
    return [float(d.mean()), float(se), float(b.mean()), float(a.mean())]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--arm", required=True); ap.add_argument("--ref", required=True)
    ap.add_argument("--seeds", required=True); ap.add_argument("--cov-arm"); ap.add_argument("--cov-ref")
    ap.add_argument("--out")
    a = ap.parse_args(); seeds = a.seeds.split(","); res = {}
    for cond in ("full", "thin3"):
        def load(pat):
            o = {}
            for s in seeds:
                for r in json.load(open(pat.format(s=s)))["rows"]:
                    if r["cond"] == cond:
                        o[(r["track"], s)] = r
            return o
        A, B = load(a.arm), load(a.ref); tracks = sorted({k[0] for k in A}); print(f"## kit, inputs {cond}, {len(tracks)} targets, {len(seeds)} seeds")
        for m, ln in KIT:
            if m not in A[(tracks[0], seeds[0])] or A[(tracks[0], seeds[0])][m] is None:
                continue
            x, y = table(A, B, tracks, seeds, m, ln); res[f"{cond}/{m}"] = line(("ln " if ln else "") + m, x, y)
        g = np.array([grp(A[(t, seeds[0])]["assay"]) for t in tracks])
        for m, ln in (("mse", 1), ("gwcorr", 0)):
            x, y = table(A, B, tracks, seeds, m, ln)
            for G in ("accessibility", "sharp", "broad"):
                d = (x - y)[g == G].mean(1); res[f"{cond}/{m}/{G}"] = [float(d.mean()), float(d.std(ddof=1) / np.sqrt(len(d)))]
                print(f"  {'ln ' if ln else ''}{m} {G} (n={len(d)}) {d.mean():+.4f} (se {d.std(ddof=1) / np.sqrt(len(d)):.4f})")
    if a.cov_arm:
        def loadc(pat):
            o = {}
            for s in seeds:
                for r in json.load(open(pat.format(s=s)))["rows"]:
                    r = dict(r); r["ln_mean_ratio"] = float(np.log(r["mu_sum"] / max(r["y_sum"], 1e-9))); o[(r["track"], s)] = r
            return o
        A, B = loadc(a.cov_arm), loadc(a.cov_ref); tracks = sorted({k[0] for k in A}); print(f"## pilot scorer, inputs full, {len(tracks)} targets")
        for m in COV:
            x, y = table(A, B, tracks, seeds, m, 0); res[f"cov/{m}"] = line(m, x, y)
        tot = lambda T: np.array([sum(T[(t, s)]["mu_sum"] for t in tracks) / sum(T[(t, s)]["y_sum"] for t in tracks) for s in seeds])  # noqa: E731
        ra, rb = tot(A), tot(B); res["cov/pooled_mean_ratio"] = [float(ra.mean()), float(ra.std(ddof=1)), float(rb.mean()), float(rb.std(ddof=1))]
        print(f"  pooled predicted mean / count: ref {rb.mean():.4f} (sd over seeds {rb.std(ddof=1):.4f})  arm {ra.mean():.4f} (sd {ra.std(ddof=1):.4f})")
    if a.out:
        json.dump(res, open(a.out, "w"), indent=1)


main()
