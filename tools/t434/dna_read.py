"""t434 dna-encoder investigation: paired read of evalkit score files, arm against a reference arm ("plain" in the
options; any arm), by seed. Exploration only (pilot numbers). Copied from tools/t434/level_read.py of
origin/exp/t434-level-covariate; added: the per-group table (--groups) and the top-1% measures in the printed table.

    python tools/t434/dna_read.py --plain 'P/plain_s{s}.json' --arm name='A/arm_s{s}.json' [--arm ...] --seeds 0,1 \
        --ref <kit>/refs/<average of training>.json --plain-all p0.json p1.json ... --out numbers.json

Per arm and input condition: for each seed, the per-target difference (arm minus plain) of each measure; the mean over targets;
then the mean over seeds. se_seeds = SD of the seed means / sqrt(seeds); se_targets = standard error over targets of the
seed-averaged difference. The six mse measures are read as ln. Combined rank: the challenge's rule (sum over the 8 signal
measures of log(rank / (entries + 1)), ranked again) in the field {plain, arm, reference}; the statistic is arm minus plain
(negative = the arm is better). Resolution: the kit's one-against-one figure (twice the paired standard error over targets
between two plain seeds, averaged over the pairs of --plain-all) divided by sqrt(seeds).
"""
import argparse, itertools, json
from pathlib import Path
import numpy as np
from scipy.stats import rankdata

SIG = ["mse", "gwcorr", "gwspear", "mseprom", "msegene", "mseenh", "mse1obs", "mse1imp"]
LN = {"mse", "mseprom", "msegene", "mseenh", "mse1obs", "mse1imp"}
HIGH = {"gwcorr", "gwspear"}
MEAS = SIG + ["nll", "scale_error"]
CONDS = ("full", "thin3")


def load(path):
    d = json.loads(Path(path).read_text())
    if not d.get("complete", True):
        raise SystemExit(f"{path}: not complete")
    return {(r["cond"], r["track"]): r for r in d["rows"]}


def val(r, m):
    v = r.get(m)
    if v is None:
        return np.nan
    return float(np.log(v)) if m in LN else float(v)


def crank(rows):
    n = len(rows); tot = np.zeros(n)
    for m in SIG:
        v = np.array([r[m] for r in rows], float)
        tot += np.log((rankdata(-v) if m in HIGH else rankdata(v)) / (n + 1))
    return rankdata(tot)


def pair(a, p, ref, cond):
    """per-target differences a - p for every measure and the combined rank; dict measure -> array over sorted tracks"""
    tr = sorted(t for (c, t) in p if c == cond and (c, t) in a)
    out = {m: np.array([val(a[cond, t], m) - val(p[cond, t], m) for t in tr]) for m in MEAS}
    if ref is not None:
        rk = []
        for t in tr:
            f = [p[cond, t], a[cond, t]] + ([ref[cond, t]] if (cond, t) in ref else ([ref["full", t]] if ("full", t) in ref else []))
            r = crank(f); rk.append(r[1] - r[0])
        out["combined_rank"] = np.array(rk)
    return out, tr


BROAD = {"H3K27me3", "H3K36me3", "H3K9me3", "H3K79me2", "H4K20me1", "H3K9me2"}


def group_of(assay):
    return "accessibility" if assay in ("ATAC-seq", "DNase-seq") else ("broad" if assay in BROAD else "sharp")


def summarize(pairs):
    """pairs: list over seeds of dict measure -> per-target array"""
    S = {}
    for m in pairs[0]:
        M = np.array([d[m] for d in pairs])                  # seeds x targets
        sm = np.nanmean(M, 1); tm = np.nanmean(M, 0); k = len(sm)
        S[m] = {"mean": float(sm.mean()), "se_seeds": float(sm.std(ddof=1) / np.sqrt(k)) if k > 1 else None,
                "se_targets": float(np.nanstd(tm, ddof=1) / np.sqrt(np.isfinite(tm).sum())), "per_seed": [float(x) for x in sm], "n_targets": int(np.isfinite(tm).sum())}
    return S


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--plain", required=True); ap.add_argument("--arm", action="append", default=[]); ap.add_argument("--seeds", default="0,1")
    ap.add_argument("--plain-override", action="append", default=[], help="seed=path for a plain seed stored elsewhere")
    ap.add_argument("--groups", action="store_true", help="also print gwcorr and ln mse by assay group");
    ap.add_argument("--ref", default=""); ap.add_argument("--plain-all", nargs="*", default=[]); ap.add_argument("--out", default="")
    a = ap.parse_args(); seeds = [int(s) for s in a.seeds.split(",")]
    ov = dict(x.split("=", 1) for x in a.plain_override)
    plain = {s: load(ov.get(str(s), a.plain.format(s=s))) for s in seeds}
    ref = load(a.ref) if a.ref else None
    N = {"seeds": seeds, "arms": {}, "resolution_one_vs_one": {}}
    P = [load(p) for p in a.plain_all]
    for cond in CONDS:
        acc = {}
        for x, y in itertools.combinations(P, 2):
            d, _ = pair(x, y, ref, cond)
            for m, v in d.items():
                acc.setdefault(m, []).append(2 * np.nanstd(v, ddof=1) / np.sqrt(np.isfinite(v).sum()))
        N["resolution_one_vs_one"][cond] = {m: float(np.mean(v)) for m, v in acc.items()}
    arms = dict(x.split("=", 1) for x in a.arm)
    for name, pat in arms.items():
        A = {s: load(pat.format(s=s)) for s in seeds}
        N["arms"][name] = {cond: summarize([pair(A[s], plain[s], ref, cond)[0] for s in seeds]) for cond in CONDS}
    # arm against arm, where asked as name1-name2 through --arm pairs with the same seeds
    show = ["gwcorr", "mse", "mseprom", "mse1obs", "mse1imp", "combined_rank", "gwspear", "nll"]
    k = len(seeds)
    for cond in CONDS:
        res = N["resolution_one_vs_one"][cond]
        print(f"\n## inputs {cond}: arm minus plain, mean over {k} seeds (2 x larger se) | resolution at {k} seeds: " +
              ", ".join(f"{m} {res[m] / np.sqrt(k):.4f}" for m in show if m in res))
        print("| arm | " + " | ".join(("ln " + m) if m in LN else m for m in show) + " |"); print("|---|" + "---|" * len(show))
        for name in arms:
            S = N["arms"][name][cond]; cells = []
            for m in show:
                if m not in S:
                    cells.append("-"); continue
                se = max(x for x in (S[m]["se_seeds"], S[m]["se_targets"]) if x is not None)
                flag = "*" if (m in res and abs(S[m]["mean"]) > res[m] / np.sqrt(k)) else ""
                cells.append(f"{S[m]['mean']:+.4f} ({2 * se:.4f}){flag}")
            print(f"| {name} | " + " | ".join(cells) + " |")
    if a.groups:
        N["groups"] = {}
        for name, pat in arms.items():
            A = {s: load(pat.format(s=s)) for s in seeds}
            for cond in CONDS:
                per = [pair(A[s], plain[s], None, cond) for s in seeds]
                tr = per[0][1]; g = np.array([group_of(plain[seeds[0]][cond, t]["assay"]) for t in tr])
                line = []
                for m in ("gwcorr", "mse", "mse1obs"):
                    tm = np.nanmean(np.array([d[m] for d, _ in per]), 0)
                    for grp in ("accessibility", "sharp", "broad"):
                        v = tm[g == grp]
                        N["groups"].setdefault(name, {}).setdefault(cond, {})[f"{m}_{grp}"] = [float(v.mean()), float(v.std(ddof=1) / np.sqrt(len(v))), int(len(v))]
                        line.append(f"{m} {grp} n={len(v)} {v.mean():+.4f} ({v.std(ddof=1) / np.sqrt(len(v)):.4f})")
                print(f"groups {name} {cond}: " + "; ".join(line))
    if a.out:
        Path(a.out).write_text(json.dumps(N, indent=1))


if __name__ == "__main__":
    main()
