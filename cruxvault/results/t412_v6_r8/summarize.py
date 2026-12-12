"""Numbers for QC2.md of round 8 (t412 plan v6, C24r8): the seed-1 variants and round 8
(3 seeds) against round 7 (3 seeds), from the committed outputs only. Prints markdown tables;
QC2.md is written by hand around them.

  python3 summarize.py > tables.md
"""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
RES = HERE.parent
R7 = ("v6_r7", "v6_r7_s6", "v6_r7_s11")
X8 = tuple(p.name for p in sorted(HERE.glob("v6_r8x_*")) if (p / "qc2.json").exists())
R8 = tuple(s for s in ("v6_r8", "v6_r8_s6", "v6_r8_s11") if (HERE / s / "qc2.json").exists())
SETS = R7 + X8 + R8
KEYS = ("depth0.50", "depth0.25", "depth0.125", "nodedup", "mapq0", "readlen")
CLASSES = ("accessibility_atac", "accessibility_dnase", "broad_histone", "control",
           "narrow_histone")
CORR = "pearson_log1p_cpm_1kb"


def d(s):
    return RES / "t412_v6_r7" / s if s in R7 else HERE / s


def fail_stats(q):
    out = {}
    for a in q["high_weight"]:
        e = q["assays"].get(a)
        if not e:
            continue
        L = e["layers"]
        st = [k for k, v in L["marginals"].get("stats", {}).items() if v.get("status") == "fail"]
        if L["correlation"].get("status") == "fail":
            st.append(CORR)
        out[a] = st
    return out


def value(q, a, name):
    L = q["assays"][a]["layers"]
    e = L["correlation"] if name == CORR else L["marginals"]["stats"][name]
    return e.get("syn_median"), e.get("real_median"), e.get("status")


def cell(cv):
    if cv["status"] == "not testable":
        return "n.t."
    st = cv["stats"]
    return f"{sum(1 for e in st.values() if e['status'] == 'fail')}/{len(st)}"


def main():
    Q = {s: json.loads((d(s) / "qc2.json").read_text()) for s in SETS}
    E = {s: json.loads((d(s) / "effects.json").read_text())["covariates"] for s in SETS}
    L = ["| set | gate | high-weight assays failing | failing assays | failed components | "
         "failing (assay, statistic) pairs |", "|---|---|---|---|---|---|"]
    for s in SETS:
        g = Q[s]["gate"]
        fs = sum(len(v) for v in fail_stats(Q[s]).values())
        L.append(f"| {s} | {g['status']} | {g['n_hw_fail']} | "
                 f"{', '.join(g['failing_assays']) or 'none'} | "
                 f"{', '.join(g['failed_components']) or 'none'} | {fs} |")
    L += ["", "Failing high-weight (assay, statistic) pairs.", "", "| set | pairs |", "|---|---|"]
    for s in SETS:
        L.append(f"| {s} | " + "; ".join(f"{a}: {', '.join(v)}"
                                         for a, v in fail_stats(Q[s]).items() if v) + " |")
    L += ["", "Covariate effects: failing statistics of the testable ones, per key and class "
          "(n.t. = not testable).", "", "| key | class | " + " | ".join(SETS) + " |",
          "|---|---|" + "---|" * len(SETS)]
    for k in KEYS:
        for c in CLASSES:
            row = [cell(E[s][k]["classes"][c]) if c in E[s][k]["classes"] else "-" for s in SETS]
            if set(row) <= {"-", "n.t."}:
                continue
            L.append(f"| {k} | {c} | " + " | ".join(row) + " |")
    L += ["", "| key | status | " + " | ".join(SETS) + " |", "|---|---|" + "---|" * len(SETS)]
    for k in KEYS:
        L.append(f"| {k} | status | " + " | ".join(E[s][k]["status"] for s in SETS) + " |")
    L += ["", "DNase-seq and chipseq-control set-level statistics (synthetic median / real "
          "median, status).", "", "| assay | statistic | " + " | ".join(SETS) + " |",
          "|---|---|" + "---|" * len(SETS)]
    for a in ("DNase-seq", "chipseq-control"):
        for n in ("top1_share", "acf_1kb", "acf_10kb", "acf_100kb", "w1_log1p_cpm_1kb", CORR):
            row = []
            for s in SETS:
                sm, rm, st = value(Q[s], a, n)
                row.append("n/a" if sm is None else f"{sm:.3f}/{rm:.3f} {st}")
            L.append(f"| {a} | {n} | " + " | ".join(row) + " |")
    print("\n".join(L))


if __name__ == "__main__":
    main()
