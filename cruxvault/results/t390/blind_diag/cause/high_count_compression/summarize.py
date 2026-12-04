"""Tables from the calib_curve.py / train_fit_probe.py JSONs.
python summarize.py <dir with val/ blind/ probe/>  -> prints markdown tables, writes summary.tsv"""
import glob, json, sys, statistics as st
from collections import defaultdict

D = sys.argv[1]
SHOW = ["d8", "d9", "top1", "top0.1", "top0.01"]   # lower deciles are mostly zero counts
MAIN = ["H3K4me3", "H3K27ac", "DNase-seq", "ATAC-seq", "H3K4me1", "H3K36me3", "H3K27me3", "H3K9me3"]


def load(sub, pat="*.json"):
    return [json.load(open(p)) for p in sorted(glob.glob(f"{D}/{sub}/{pat}"))]


def med(xs):
    return st.median(xs) if xs else float("nan")


out = open(f"{D}/summary.tsv", "w")
out.write("set\ttrack\tassay\tmetric\t" + "\t".join(SHOW) + "\tsum_mu_over_sum_y\n")
for sub, pat in (("val", "*.json"), ("blind", "*.json"), ("probe", "*.base.json"), ("probe", "*.noclip.json")):
    R = load(sub, pat)
    if not R:
        continue
    name = sub if sub != "probe" else ("train_" + pat.split(".")[1])
    idx = [R[0]["groups"].index(g) for g in SHOW]
    by = defaultdict(list)
    for r in R:
        a = r["assay"]
        by[a].append(r)
        for m in ("A_by_obs", "Ap_model", "Ap_ceiling", "B_by_pred"):
            out.write(f"{name}\t{r.get('track', r.get('target'))}\t{a}\t{m}\t" +
                      "\t".join(f"{r[m][i]:.4f}" for i in idx) + f"\t{r['sum_mu_over_sum_y']:.4f}\n")
    print(f"\n### {name} (n = {len(R)}), medians per assay\n")
    print("| assay | n | metric | " + " | ".join(SHOW) + " |")
    print("|---|---|---|" + "---|" * len(SHOW))
    keys = [a for a in MAIN if a in by] + sorted(a for a in by if a not in MAIN)
    for a in keys:
        rs = by[a]
        for m, lab in (("A_by_obs", "A model/obs (by obs)"), ("Ap_model", "A' model/pr1 (by pr1)"),
                       ("Ap_ceiling", "A' pr2/pr1 ceiling"), ("B_by_pred", "B obs/model (by model)")):
            print(f"| {a} | {len(rs)} | {lab} | " +
                  " | ".join(f"{med([r[m][i] for r in rs]):.2f}" for i in idx) + " |")
    for m in ("A_by_obs", "B_by_pred"):
        for g in ("top1", "top0.1", "top0.01"):
            i = R[0]["groups"].index(g)
            allv = [r[m][i] for r in R]
            mainv = [r[m][i] for r in R if r["assay"] in MAIN]
            print(f"- {name} {m} {g}: median all {med(allv):.2f} (n {len(allv)}), "
                  f"8 main assays {med(mainv):.2f} (n {len(mainv)}); "
                  f"<1 on {sum(v < 1 for v in allv)} of {len(allv)}")
    # model-to-ceiling ratio at the top, all targets
    for g in ("top1", "top0.1", "top0.01"):
        i = R[0]["groups"].index(g)
        rel = [r["Ap_model"][i] / r["Ap_ceiling"][i] for r in R if r["Ap_ceiling"][i] > 0]
        below = sum(1 for x in rel if x < 1)
        print(f"- {name} {g}: model / ceiling (A'), median {med(rel):.2f}; below 1 on {below} of {len(rel)}")
out.close()
