"""Per-measure mean rank of Max's old-CANDI arms among the 25 published EIC entrants.
Reads Max's sprint-04 per-experiment score csvs (Nibi /scratch/maxwl/epi_imputation/s04/scores/<truth>/<entry>/<exp>.csv),
row chrom_set == all23. For each experiment and measure, rank each CANDI arm against the 25 published entries
(rank 1 = best; mse* lower is better, gwcorr/gwspear higher is better). Stdlib only.
Usage: python3 permeasure_ranks.py <scores_root> <truth> [<truth> ...]"""
import csv, os, sys, statistics as st
root = sys.argv[1]
MEAS = ["mse","gwcorr","gwspear","mseprom","msegene","mseenh","msevar","mse1obs","mse1imp"]
HIGH = {"gwcorr","gwspear"}
for truth in sys.argv[2:]:
    d = os.path.join(root, truth)
    entries = sorted(os.listdir(d))
    pub = [e for e in entries if not e.startswith("candi.")]
    arms = [e for e in entries if e.startswith("candi.")]
    def load(e):
        out = {}
        for f in os.listdir(os.path.join(d, e)):
            with open(os.path.join(d, e, f)) as fh:
                for r in csv.DictReader(fh):
                    if r["chrom_set"] == "all23":
                        out[r["experiment"]] = r
        return out
    P = {e: load(e) for e in pub}
    exps = sorted(set.intersection(*[set(v) for v in P.values()]))
    print(f"## truth={truth} published={len(pub)} experiments={len(exps)}")
    for a in arms:
        A = load(a)
        ex = [x for x in exps if x in A]
        line = [f"{a:22s} n={len(ex)}"]
        for m in MEAS:
            ranks = []
            for x in ex:
                v = float(A[x][m]); others = [float(P[e][x][m]) for e in pub]
                better = sum((o > v) if m in HIGH else (o < v) for o in others)
                ranks.append(1 + better)
            line.append(f"{m}={st.mean(ranks):.1f}")
        print("  ".join(line))
    # also the per-measure medians of CANDI vs median published entry for gwcorr/gwspear
    for a in arms:
        A = load(a)
        ex = [x for x in exps if x in A]
        for m in ["gwcorr","gwspear","mse"]:
            cand = st.median(float(A[x][m]) for x in ex)
            medpub = st.median(st.median(float(P[e][x][m]) for e in pub) for x in ex)
            best = st.median(max(float(P[e][x][m]) for e in pub) if m in HIGH else min(float(P[e][x][m]) for e in pub) for x in ex)
            print(f"   {a:22s} {m}: candi median {cand:.4f}; median-of-field median {medpub:.4f}; best-entrant median {best:.4f}")
