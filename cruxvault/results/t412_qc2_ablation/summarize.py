"""C21: summarize QC v2 (set-level rule) of the v5 ablation sets against v5_small.

Reads seed0/<set>/qc2.json and seed1/<set>/qc2.json in this folder; prints ABLATION_QC2.md body
tables to stdout (stdlib only). Usage: python3 summarize.py > summary.txt
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ABL = {"v5_no_dedup": "dedup", "v5_no_depth": "depth", "v5_no_enrich": "enrich",
       "v5_no_mapq": "mapq", "v5_no_readlen": "readlen"}
SETS = list(ABL) + ["v4_small", "v5_small"]


def load(seed, s):
    return json.load(open(HERE / f"seed{seed}" / s / "qc2.json"))


def stats(a):
    """{stat: (status, direction)} over the marginals stats and the correlation."""
    out = {}
    L = a["layers"]
    items = dict(L.get("marginals", {}).get("stats", {}))
    if isinstance(L.get("correlation"), dict) and "status" in L["correlation"]:
        items["pearson_log1p_cpm_1kb"] = L["correlation"]
    for k, v in items.items():
        if not isinstance(v, dict) or "status" not in v:
            continue
        d = ""
        if v.get("syn_median") is not None and v.get("real_median") is not None:
            d = "high" if v["syn_median"] > v["real_median"] else "low"
        out[k] = (v["status"], d)
    return out


def summary(q):
    hw = q["high_weight"]
    A = q["assays"]
    r = {"gate": q["gate"]["status"], "hw": hw}
    r["hw_pass"] = [x for x in hw if A[x].get("pass")]
    r["all_pass"] = [x for x in A if A[x].get("pass")]
    r["hw_marg"] = [x for x in hw if A[x]["layers"].get("marginals", {}).get("status") == "pass"]
    r["hw_corr"] = [x for x in hw if A[x]["layers"].get("correlation", {}).get("status") == "pass"]
    r["hw_cm"] = [x for x in hw if A[x]["layers"].get("count_model", {}).get("status") == "pass"]
    r["fails"] = {x: {k: d for k, (st, d) in stats(A[x]).items() if st == "fail"} for x in hw}
    r["n_gated"] = {x: A[x].get("n_syn_gated") for x in hw}
    r["n_assays"] = len(A)
    return r


def flips(a, b):
    """Per-assay fail set differences: (fail in a, pass in b), (pass in a, fail in b)."""
    fixed = sum(len(set(a["fails"][x]) - set(b["fails"][x])) for x in a["hw"])
    broke = sum(len(set(b["fails"][x]) - set(a["fails"][x])) for x in a["hw"])
    return fixed, broke


def main():
    S = {seed: {s: summary(load(seed, s)) for s in SETS} for seed in (0, 1)}
    w = sys.stdout.write
    w("## Per set (check seed 0; seed 1 in brackets)\n\n")
    w("| set | gate | high-weight assays passing (of 8) | all assays passing | HW passing marginals layer | HW passing correlation | HW passing count model |\n|---|---|---|---|---|---|---|\n")
    for s in SETS:
        a, b = S[0][s], S[1][s]
        w(f"| {s} | {a['gate']} | {len(a['hw_pass'])} [{len(b['hw_pass'])}] | "
          f"{len(a['all_pass'])} of {a['n_assays']} [{len(b['all_pass'])}] | "
          f"{len(a['hw_marg'])} [{len(b['hw_marg'])}] | {len(a['hw_corr'])} [{len(b['hw_corr'])}] | "
          f"{len(a['hw_cm'])} [{len(b['hw_cm'])}] |\n")
    w("\n## Failing statistics per high-weight assay (check seed 0; low/high = synthetic median against real median)\n\n")
    hw = S[0]["v5_small"]["hw"]
    w("| set | " + " | ".join(hw) + " |\n|---|" + "---|" * len(hw) + "\n")
    for s in SETS:
        a = S[0][s]
        cells = []
        for x in hw:
            f = a["fails"][x]
            cells.append(", ".join(f"{k} {d}" for k, d in sorted(f.items())) or "none")
        w(f"| {s} (gated {sum(a['n_gated'].values())}) | " + " | ".join(cells) + " |\n")
    w("\n## Per component, against v5_small (same check seed)\n\n")
    w("| removed component | d HW passing marginals, seed 0 [seed 1] | failing (assay, stat) cells removed / added vs v5_small, seed 0 [seed 1] | HW assays with >= 1 failing stat removed, seed 0 [seed 1] |\n|---|---|---|---|\n")
    for s, comp in ABL.items():
        row = []
        for seed in (0, 1):
            a, v = S[seed][s], S[seed]["v5_small"]
            dm = len(a["hw_marg"]) - len(v["hw_marg"])
            fx, br = flips(v, a)
            na = sum(1 for x in hw if set(v["fails"][x]) - set(a["fails"][x]))
            row.append((dm, fx, br, na))
        (d0, f0, b0, n0), (d1, f1, b1, n1) = row
        w(f"| {comp} ({s}) | {d0:+d} [{d1:+d}] | {f0} / {b0} [{f1} / {b1}] | {n0} [{n1}] |\n")
    w("\n## Noise floor: the same set, check seed 0 against check seed 1\n\n")
    w("| set | d HW passing marginals | failing (assay, stat) cells that change status |\n|---|---|---|\n")
    for s in SETS:
        a, b = S[0][s], S[1][s]
        fx, br = flips(a, b)
        w(f"| {s} | {len(b['hw_marg']) - len(a['hw_marg']):+d} | {fx + br} |\n")
    # per-stat count of HW assays where a removal fixes the stat (both seeds)
    w("\n## Statistics removed in 3 or more high-weight assays (both check seeds)\n\n")
    for s, comp in ABL.items():
        res = []
        for seed in (0, 1):
            a, v = S[seed][s], S[seed]["v5_small"]
            cnt = {}
            for x in hw:
                for k in set(v["fails"][x]) - set(a["fails"][x]):
                    cnt[k] = cnt.get(k, 0) + 1
            res.append({k: n for k, n in cnt.items() if n >= 3})
        w(f"- {comp}: seed 0 {res[0] or 'none'}; seed 1 {res[1] or 'none'}\n")


if __name__ == "__main__":
    main()
