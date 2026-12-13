"""Dynamic range per target: fold of the top 0.01 % (and 0.1 %) bins over the track mean, observed
(ranked by observed) vs predicted (ranked by predicted). python dynrange.py <dir>"""
import glob, json, sys, statistics as st
D = sys.argv[1]
MAIN = ["H3K4me3", "H3K27ac", "DNase-seq", "ATAC-seq", "H3K4me1", "H3K36me3", "H3K27me3", "H3K9me3"]
print("| set | assay | n | obs fold top0.1 | pred fold top0.1 | obs fold top0.01 | pred fold top0.01 | pred/obs fold top0.01 |")
print("|---|---|---|---|---|---|---|---|")
rows = []
for sub in ("val", "blind"):
    by = {}
    for p in sorted(glob.glob(f"{D}/{sub}/*.json")):
        r = json.load(open(p))
        g = r["groups"]
        my = sum(r["A_mean_obs"][:10]) / 10
        mm = sum(r["A_mean_mu"][:10]) / 10
        fo1, fo2 = r["A_mean_obs"][g.index("top0.1")] / my, r["A_mean_obs"][g.index("top0.01")] / my
        fp1, fp2 = r["B_mean_mu"][g.index("top0.1")] / mm, r["B_mean_mu"][g.index("top0.01")] / mm
        by.setdefault(r["assay"], []).append((fo1, fp1, fo2, fp2, fp2 / fo2))
        rows.append((sub, r["track"], r["assay"], fo1, fp1, fo2, fp2))
    for a in [x for x in MAIN if x in by]:
        v = by[a]
        m = [st.median(x[i] for x in v) for i in range(5)]
        print(f"| {sub} | {a} | {len(v)} | " + " | ".join(f"{x:.0f}" for x in m[:4]) + f" | {m[4]:.2f} |")
    allv = [x for a in by for x in by[a]]
    m = [st.median(x[i] for x in allv) for i in range(5)]
    print(f"| {sub} | all | {len(allv)} | " + " | ".join(f"{x:.0f}" for x in m[:4]) + f" | {m[4]:.2f} |")
with open(f"{D}/dynrange.tsv", "w") as f:
    f.write("set\ttrack\tassay\tobs_fold_top0.1\tpred_fold_top0.1\tobs_fold_top0.01\tpred_fold_top0.01\n")
    for r in rows:
        f.write("\t".join(map(str, r[:3])) + "\t" + "\t".join(f"{x:.2f}" for x in r[3:]) + "\n")
