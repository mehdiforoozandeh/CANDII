"""Tables of RESULT.md from the eval files in `evals/` (stdlib; run from any directory).

    python analyze.py            # prints the tables as markdown; `python analyze.py > tables.md`

Inputs: `evals/*.json` (written on Fir by `python -m tools.t434.proto_lik eval`, pulled with rsync),
the board score files `../../icc/scores/base_mm_nd_trainonly_seed{0,1,2}.json`, and `single/`
(the shared harness's `summary.tsv` and `noise_floor.tsv`, when present).
"""
from __future__ import annotations

import csv
import json
import statistics as st
from pathlib import Path

HERE = Path(__file__).resolve().parent
EV = HERE / "evals"
KEYS = ("count_crps", "count_crps_oracle_scaled", "count_crps_scale_error", "pit_deviation_pooled",
        "pit_deviation_worst_stratum", "specific_variance_recovered_above_noise",
        "predicted_over_replicate_variance")
SHORT = ("CRPS", "oracle-scaled", "scale error", "PIT pooled", "PIT worst", "variance recovered",
         "pred/rep variance")
BASE = ("base_s0", "base_s1", "base_s2", "base_s3")
GROUPS = (("50 to 200 bp", range(0, 3)), ("400 bp to 3.2 kb", range(3, 7)),
          ("6.4 to 102 kb", range(7, 12)), ("205 to 410 kb", range(12, 14)),
          ("between regions", range(14, 15)))


def load(name):
    p = EV / f"{name}.json"
    return json.loads(p.read_text()) if p.is_file() else None


def macro(d):
    return [d["macro"][k]["value"] for k in KEYS]


def fmt(x, nd=4):
    return "n/a" if x is None else f"{x:.{nd}f}"


def table(head, rows):
    print("| " + " | ".join(head) + " |")
    print("|" + "---|" * len(head))
    for r in rows:
        print("| " + " | ".join(str(x) for x in r) + " |")
    print()


def proxy_table():
    base = [macro(load(b)) for b in BASE if load(b)]
    mean = [st.mean(c) for c in zip(*base)]
    floor = [2 * st.stdev(c) for c in zip(*base)]
    print(f"## Proxy rows ({len(base)} baseline seeds)\n")
    rows = [["baseline mean", *map(fmt, mean)], ["noise floor (2 x seed SD)", *map(fmt, floor)]]
    names = sorted(p.stem for p in EV.glob("*.json") if not p.stem.startswith("old_"))
    for n in names:
        m = macro(load(n))
        rows.append([n, *[f"{fmt(v)} ({v - b:+.4f}{'' if abs(v - b) <= f else ' *'})"
                          for v, b, f in zip(m, mean, floor)]])
    table(["row", *SHORT], rows)
    print("A star marks a difference from the baseline mean that is larger than the noise floor.\n")
    return mean, floor


def paired(mean, floor):
    """Each arm seed against the baseline of the same seed."""
    rows = []
    for p in sorted(EV.glob("pl_*_s?.json")):
        seed = p.stem[-1]
        b = load(f"base_s{seed}")
        if b is None:
            continue
        m, bm = macro(load(p.stem)), macro(b)
        rows.append([p.stem, *[f"{v - x:+.4f}" for v, x in zip(m, bm)]])
    if rows:
        print("## Arms: difference from the baseline of the same seed\n")
        table(["arm", *SHORT], rows)


def board_check():
    rows, worst = [], 0.0
    for s in (0, 1, 2):
        full, cut = load(f"old_s{s}_full"), load(f"old_s{s}_proxy")
        bp = HERE / f"../../icc/scores/base_mm_nd_trainonly_seed{s}.json"
        if full is None or not bp.is_file():
            continue
        board = json.loads(bp.read_text())
        bm = []
        for k in KEYS:
            blk = board[k]
            blk = blk.get("counts_log1p", blk)
            bm.append(blk["macro"])
            for a, v in blk["per_assay"].items():
                if v is not None and full["per_assay"].get(a, {}).get(k) is not None:
                    worst = max(worst, abs(full["per_assay"][a][k] - v) / max(abs(v), 1e-12))
        rows.append([f"seed {s}: board file", *map(fmt, bm)])
        rows.append([f"seed {s}: this tool, 256 regions", *map(fmt, macro(full))])
        if cut:
            rows.append([f"seed {s}: this tool, proxy regions", *map(fmt, macro(cut))])
    if rows:
        print("## Check against the board (earlier model `base_mm_nd_trainonly`, tables eic_v1_3)\n")
        table(["row", *SHORT], rows)
        print(f"Largest relative difference between this tool on 256 regions and the board file, "
              f"over every assay and measure: {worst:.2e}.\n")
        fulls = [macro(load(f"old_s{s}_full")) for s in (0, 1, 2) if load(f"old_s{s}_full")]
        cuts = [macro(load(f"old_s{s}_proxy")) for s in (0, 1, 2) if load(f"old_s{s}_proxy")]
        if len(fulls) == 3 and len(cuts) == 3:
            r = []
            for i, k in enumerate(SHORT):
                f, c = [x[i] for x in fulls], [x[i] for x in cuts]
                same = sorted(range(3), key=f.__getitem__) == sorted(range(3), key=c.__getitem__)
                r.append([k, fmt(st.mean(f)), fmt(st.mean(c)), fmt(2 * st.stdev(f)), fmt(2 * st.stdev(c)),
                          "yes" if same else "no"])
            table(["measure", "256 regions, seed mean", "proxy regions, seed mean",
                   "floor, 256 regions", "floor, proxy regions", "same seed order"], r)


def idea_c():
    rows, blk = [], {}
    for b in BASE:
        d, c = load(b), load(b + "_cbin")
        if d is None or c is None:
            continue
        rows.append([b, *[f"{x:.4f} -> {y:.4f}" for x, y in zip(macro(d), macro(c))]])
        for k, v in d["blocks"].items():
            for m, x in v.items():
                blk.setdefault((k, m), []).append(x)
    if rows:
        print("## Idea C per bin: variance times the read-sharing factor d / 25 (no fit)\n")
        table(["seed", *SHORT], rows)
    if blk:
        print("## Idea C on block sums (baseline seeds, mean and range)\n")
        r = []
        for k in ("8", "32"):
            for name, label in (("indep", "independent bins (the model as is)"),
                                ("sharing", "read-sharing formula on the Poisson part"),
                                ("sharing_comono", "read sharing + model error shared in the block")):
                pd, vr = blk[(f"{k}/{name}", "pit_deviation")], blk[(f"{k}/{name}", "pred_var_over_sq_err")]
                r.append([f"{int(k) * 25} bp", label, f"{st.mean(pd):.3f} ({min(pd):.3f} to {max(pd):.3f})",
                          f"{st.mean(vr):.2f} ({min(vr):.2f} to {max(vr):.2f})"])
        table(["block", "predicted variance of the block sum", "PIT deviation",
               "predicted variance / squared error"], r)


def diagnosis(names=BASE, title="baseline seeds"):
    ds = [load(n) for n in names if load(n)]
    if not ds:
        return
    assays = [a for a in ds[0]["scorable"] if a in ds[0]["diag"]]
    print(f"## Diagnosis D: specific variance by scale ({title}; mean over {len(assays)} assays "
          f"and {len(ds)} seeds; units: share of each track's variance)\n")

    def agg(key, idx, sub=None):
        v = []
        for d in ds:
            for a in assays:
                x = d["diag"][a] if sub is None else d["diag"][a][sub]
                v.append(sum(x[key][i] for i in idx))
        return st.mean(v)
    rows = []
    for label, idx in (*GROUPS, ("all scales", range(0, 15))):
        V, N, P, C, E = (agg(k, idx) for k in ("V", "N", "P", "C", "E"))
        S = V - N
        rows.append([label, fmt(V), fmt(N), fmt(S), fmt(P), fmt(C), fmt(E - N),
                     fmt(1 - (E - N) / S if S > 0 else None, 3), fmt(P / S if S > 0 else None, 2),
                     fmt(C / P if P > 0 else None, 2),
                     fmt(C * C / (P * S) if P > 0 and S > 0 else None, 2)])
    table(["scale", "truth V", "noise N", "signal S = V - N", "prediction P", "cross term C",
           "error above noise", "recovered", "P / S", "gain C / P", "C^2 / (P S)"], rows)
    rows = []
    for a in assays:
        V, N, P, C, E = (st.mean(sum(d["diag"][a][k]) for d in ds) for k in ("V", "N", "P", "C", "E"))
        Eu = st.mean(sum(d["diag"][a]["E_uncalibrated"]) for d in ds)
        rec = [d["per_assay"][a]["specific_variance_recovered_above_noise"] for d in ds]
        S = V - N
        rows.append([a, fmt(S, 3), fmt(N, 3), fmt(P, 3), fmt(C, 3), fmt(st.mean(rec), 3),
                     fmt(max(rec) - min(rec), 3), fmt(C / P, 2), fmt(1 - (S - C * C / P) / S, 3),
                     fmt(1 - (Eu - N) / S, 3)])
    table(["assay", "signal S", "noise N", "prediction P", "cross C", "recovered", "seed range",
           "gain C / P", "recovered at the best gain", "recovered without the monotone map"], rows)


def harness():
    p = HERE / "single" / "summary.tsv"
    if not p.is_file():
        return
    print("## Shared harness (challenge-style score, chromosome 21, 15 validation experiments)\n")
    rows = list(csv.DictReader(open(p), delimiter="\t"))
    fl = {r["measure"]: float(r["floor"]) for r in csv.DictReader(open(HERE / "single" / "noise_floor.tsv"),
                                                                 delimiter="\t")}
    table(["source", "experiments", "primary score", "d_r", "matched", "log height ratio"],
          [[r["source"], r["n_targets"], f"{float(r['log_mse_ratio']):+.4f}", f"{float(r['d_r']):+.4f}",
            f"{float(r['log_matched_ratio']):+.4f}", f"{float(r['log_height_ratio']):+.3f}"]
           for r in sorted(rows, key=lambda r: r["source"])])
    print(f"Noise floor (2 x SD over the baseline seeds): primary score {fl['log_mse_ratio']:.4f}, "
          f"d_r {fl['d_r']:.4f}.\n")


if __name__ == "__main__":
    mean, floor = proxy_table()
    paired(mean, floor)
    harness()
    board_check()
    idea_c()
    diagnosis()
    diagnosis(("final_s0", "final_s1", "final_s2"), "final recipe seeds, 160,000 windows")
