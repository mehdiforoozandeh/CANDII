"""Numbers for QC2.md of round 7 (t412 plan v6, C24r7): round 7 (3 seeds) against round 6
(3 seeds, rescored under D40 by C13g: ../t412_qc2_floor2/rescore.json), from the committed
outputs only. Prints markdown tables; QC2.md is written by hand around them.

  python3 summarize.py > tables.md
"""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
RES = HERE.parent
R7 = ("v6_r7", "v6_r7_s6", "v6_r7_s11")
R6 = ("v6_r6", "v6_r6_s6", "v6_r6_s11")
KEYS = ("depth0.50", "depth0.25", "depth0.125", "nodedup", "mapq0", "readlen")
CLASSES = ("accessibility_atac", "accessibility_dnase", "broad_histone", "control",
           "narrow_histone")


def eff(s):
    d = RES / ("t412_v6_r7" if s in R7 else "t412_v6_r6") / s / "effects.json"
    return json.loads(d.read_text())["covariates"]


def gate(s):
    if s in R7:
        q = json.loads((HERE / s / "qc2.json").read_text())
        g = q["gate"]
        fs = sum(len(v) for v in fail_stats(q).values())
        return g["status"], g["n_hw_fail"], g["failing_assays"], g["failed_components"], fs
    r = json.loads((RES / "t412_qc2_floor2/rescore.json").read_text())["sets"][s]
    return (r["status"], r["n_hw_fail"], r["failing"], r["failed_components"],
            sum(len(v) for v in r["fail_stats"].values()))


def fail_stats(q):
    out = {}
    for a in q["high_weight"]:
        e = q["assays"].get(a)
        if not e:
            continue
        L = e["layers"]
        st = [k for k, v in L["marginals"].get("stats", {}).items() if v.get("status") == "fail"]
        if L["correlation"].get("status") == "fail":
            st.append("pearson_log1p_cpm_1kb")
        out[a] = st
    return out


def cell(cv):
    if cv["status"] == "not testable":
        return "n.t."
    st = cv["stats"]
    return f"{sum(1 for e in st.values() if e['status'] == 'fail')}/{len(st)}"


def stat(cv, name):
    if cv["status"] == "not testable":
        return "n.t."
    e = cv["stats"][name]
    return f"{e['syn_median']:.3g}"


def main():
    L = ["| set | gate | high-weight assays failing | failing assays | failed components | "
         "failing (assay, statistic) pairs |", "|---|---|---|---|---|---|"]
    for s in R6 + R7:
        st, n, fa, fc, fs = gate(s)
        L.append(f"| {s} | {st} | {n} | {', '.join(fa) or 'none'} | {', '.join(fc) or 'none'} "
                 f"| {fs} |")
    L += ["", "Covariate effects: failing statistics of the testable ones, per key and class "
          "(n.t. = not testable).", "",
          "| key | class | " + " | ".join(R6 + R7) + " |", "|---|---|" + "---|" * 6]
    E = {s: eff(s) for s in R6 + R7}
    for k in KEYS:
        for c in CLASSES:
            row = [cell(E[s][k]["classes"][c]) if c in E[s][k]["classes"] else "-"
                   for s in R6 + R7]
            if set(row) <= {"-", "n.t."}:
                continue
            L.append(f"| {k} | {c} | " + " | ".join(row) + " |")
    L += ["", "| key | status | " + " | ".join(R6 + R7) + " |", "|---|---|" + "---|" * 6]
    for k in KEYS:
        L.append(f"| {k} | status | " + " | ".join(E[s][k]["status"] for s in R6 + R7) + " |")
    L += ["", "Target statistics (synthetic median per set; real 5-95 % range of the v1 "
          "reference).", "", "| key | class | statistic | real range | " + " | ".join(R6 + R7)
          + " |", "|---|---|---|---|" + "---|" * 6]
    ref = json.loads((RES.parents[1] / "tools/t412/fits/effects_ref.json").read_text())
    for k, c, name in (("nodedup", "narrow_histone", "lr_sig_11"),
                       ("nodedup", "narrow_histone", "d_acf_10kb"),
                       ("nodedup", "broad_histone", "d_acf_1kb"),
                       ("nodedup", "accessibility_atac", "lr_sig_11"),
                       ("nodedup", "accessibility_atac", "d_top1_share"),
                       ("nodedup", "control", "d_acf_25bp"),
                       ("mapq0", "accessibility_dnase", "d_gc_slope"),
                       ("mapq0", "broad_histone", "d_gc_slope"),
                       ("depth0.50", "narrow_histone", "lr_sig_8"),
                       ("depth0.50", "control", "lr_map_2")):
        r = ref["covariates"][k]["classes"][c]["stats"][name]
        L.append(f"| {k} | {c} | {name} | [{r['real_lo']:.3g}, {r['real_hi']:.3g}] | "
                 + " | ".join(stat(E[s][k]["classes"][c], name) for s in R6 + R7) + " |")
    print("\n".join(L))


if __name__ == "__main__":
    main()
