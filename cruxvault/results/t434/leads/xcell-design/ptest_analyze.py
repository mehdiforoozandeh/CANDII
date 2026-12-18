"""Collect ptest/*.json (copied as ptest_long.tsv by ptest_summ on Fir) -> ptest_summary.tsv and stdout.
Run: python ptest_analyze.py  (in this folder). Rules fixed in DESIGN.md section 3.1 before scoring:
safe for processing when the paired-end minus single-end difference of the correlation is within
2 SE of zero and the mean log best-slope difference is below log 1.25 in size."""
import csv, math
import numpy as np
HERE = __file__.rsplit("/", 1)[0] if "/" in __file__ else "."
rows = list(csv.DictReader(open(f"{HERE}/ptest_long.tsv"), delimiter="\t"))


def f(r, k):
    return float(r[k]) if r.get(k) not in (None, "", "nan") else float("nan")


def stat(d):
    d = np.asarray([x for x in d if not math.isnan(x)], float)
    if d.size == 0:
        return float("nan"), float("nan"), 0
    return d.mean(), (d.std(ddof=1) / math.sqrt(d.size) if d.size > 1 else float("nan")), d.size


sets = {"all scored": lambda r: True,
        "paired-ended": lambda r: r["run_type"] == "paired-ended",
        "mixed": lambda r: r["run_type"] == "mixed",
        "histone": lambda r: "histone" in r["assay_class"],
        "accessibility": lambda r: "accessibility" in r["assay_class"],
        "KMS-11 and NCI-H929": lambda r: r["cell"] in ("C25", "C31")}
out = [["set", "arm", "n", "r_pe", "r_se", "d_r_pe_minus_se", "se", "log_slope_pe", "log_slope_se",
        "d_log_slope_pe_minus_se", "se_slope", "truth_log_slope_pe_over_se"]]
for name, sel in sets.items():
    for arm in ("base", "seinputs"):
        rr = [r for r in rows if sel(r) and r[f"{arm}_r_pe"] not in ("", "nan")]
        if not rr:
            continue
        dr = [f(r, f"{arm}_r_pe") - f(r, f"{arm}_r_se") for r in rr]
        ds = [math.log(f(r, f"{arm}_slope_pe")) - math.log(f(r, f"{arm}_slope_se")) for r in rr]
        m1, s1, n = stat(dr)
        m2, s2, _ = stat(ds)
        out.append([name, arm, n, np.mean([f(r, f"{arm}_r_pe") for r in rr]), np.mean([f(r, f"{arm}_r_se") for r in rr]),
                    m1, s1, np.mean([math.log(f(r, f"{arm}_slope_pe")) for r in rr]),
                    np.mean([math.log(f(r, f"{arm}_slope_se")) for r in rr]), m2, s2,
                    np.mean([math.log(f(r, "truth_slope_pe_on_se")) for r in rr])])
# input arm contrast on the libraries that have both arms
both = [r for r in rows if r["seinputs_r_pe"] not in ("", "nan") and r["base_r_pe"] not in ("", "nan")]
out.append([])
out.append(["contrast seinputs minus base", "view", "n", "mean_d_r", "se", "n_better", "mean_d_log_slope", "se_slope"])
for v in ("pe", "se"):
    d = [f(r, f"seinputs_r_{v}") - f(r, f"base_r_{v}") for r in both]
    s = [math.log(f(r, f"seinputs_slope_{v}")) - math.log(f(r, f"base_slope_{v}")) for r in both]
    m1, s1, n = stat(d); m2, s2, _ = stat(s)
    out.append(["seinputs minus base", v, n, m1, s1, int(sum(x > 0 for x in d)), m2, s2])
fmt = lambda x: f"{x:.4f}" if isinstance(x, float) else str(x)
txt = "\n".join("\t".join(fmt(x) for x in r) for r in out) + "\n"
open(f"{HERE}/ptest_summary.tsv", "w").write(txt)
print(txt)
for r in rows:
    print("\t".join(r[k] for k in ("experiment", "assay", "cell", "run_type", "status", "base_r_pe", "base_r_se",
                                   "base_slope_pe", "base_slope_se", "seinputs_r_pe", "seinputs_r_se",
                                   "seinputs_slope_pe", "seinputs_slope_se", "truth_r_pe_se", "truth_slope_pe_on_se")))
