"""Shrinkage factor fitted on training libraries: tables. Run from the repo root:

    python cruxvault/results/t434/leads/shrink-train/analyze.py factors   # after the grids are pulled
    python cruxvault/results/t434/leads/shrink-train/analyze.py board     # after pilot_scores.tsv is pulled

factors: reads grids/fold (the 47 left-out training libraries under the fold model), grids/insample
(a subset of the same libraries under the training-only model, same inputs) and the validation
grids of ../../arms (default = model alone, fork8 = blended at share 0.625). Fits each with the
recipe's rule (tools.t434.shrink_train.fit_grid = tools.t406.recipe.fit_rho) and writes
factors.tsv, per_library.tsv, fit_*.json and fits/train_honest.json, fits/train_insample.json.

board: reads pilot_scores.tsv (the frozen scorer's measures of each arm on chr1, chr8, chr21) and
projects each arm on the genome-wide validation board exactly as ../../xcell_attn/analyze.py does
(the genome-wide per-bootstrap values of the validation-fitted arm of the same model share are
multiplied by the pilot ratio of the error measures; correlations do not change under shrinkage).
Writes board.tsv, board_by_group.tsv, board_per_experiment.tsv.
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

H = Path("cruxvault/results/t434/leads/shrink-train")
R = Path("cruxvault/results/t434")
GROUPS = ("sharp active", "broad active", "repressive", "accessibility")
NOISE = 0.005        # chromosome-resampling SD of the genome-wide board mean (../../room_diag/ROOM.md)


def factors():
    from tools.t434 import arms as A
    from tools.t434 import recipe as RC
    from tools.t434 import shrink_train as ST
    from tools.t406 import recipe as T6
    fits = {}
    for name, d in (("train_honest", H / "grids/fold"), ("train_insample", H / "grids/insample")):
        if d.is_dir() and list(d.glob("*.tsv")):
            fits[name] = ST.fit_grid(RC.read_grid(d))
    for name, g, src in (("val_model_seed0", "arms/default/grid", "seed0"),
                         ("val_model_3seeds", "arms/default/grid", "ens"),
                         ("val_blend_seed0", "arms/fork8/grid", "seed0"),
                         ("val_blend_3seeds_recipe", "arms/fork8/grid", "ens")):
        fits[name] = ST.fit_grid(A.fit_input(A.load_grid(R / g), src, "mixed"))
    # the paired subset: the in-sample libraries under the fold model
    if "train_insample" in fits and "train_honest" in fits:
        sub = {l[0] for d in fits["train_insample"]["rho"].values() for l in d["libraries"]}
        rows = [r for r in RC.read_grid(H / "grids/fold") if r["track"] in sub]
        fits["train_honest_same_libraries"] = ST.fit_grid(rows)
    for k, f in fits.items():
        (H / f"fit_{k}.json").write_text(json.dumps(f, indent=1) + "\n")
    with open(H / "factors.tsv", "w") as fh:
        fh.write("fit\tgroup\trho\tn_libraries\tse\tboot_lo\tboot_hi\tmin\tmax\tn_assays\n")
        for k, f in fits.items():
            for g in GROUPS:
                d = f["rho"].get(g)
                if d:
                    fh.write(f"{k}\t{g}\t{d['rho']:.4f}\t{d['n']}\t{d['se']:.4f}\t{d['boot_lo']:.4f}\t"
                             f"{d['boot_hi']:.4f}\t{d['min']:.4f}\t{d['max']:.4f}\t{len(d['assays'])}\n")
    print((H / "factors.tsv").read_text())
    # per library, uncapped r under each model
    per = {}
    for name, d in (("honest", H / "grids/fold"), ("insample", H / "grids/insample")):
        if not d.is_dir():
            continue
        for r in RC.read_grid(d):
            if math.isinf(T6.ceil_of(r["ceiling"])):
                per.setdefault(r["track"], {"assay": r["assay"], "cell": r["cell"],
                                            "group": T6.mark_group(r["assay"], r["assay_class"])})[name] = float(r["r"])
    with open(H / "per_library.tsv", "w") as fh:
        fh.write("track\tassay\tcell\tmark_group\tr_fold_model_never_fitted\tr_trainonly_model_fitted\tdifference\n")
        for t, d in sorted(per.items(), key=lambda kv: (kv[1]["group"], kv[1]["assay"], kv[0])):
            a, b = d.get("honest"), d.get("insample")
            fh.write(f"{t}\t{d['assay']}\t{d['cell']}\t{d['group']}\t{'' if a is None else f'{a:.4f}'}\t"
                     f"{'' if b is None else f'{b:.4f}'}\t{'' if None in (a, b) else f'{b - a:.4f}'}\n")
    both = [(d["group"], d["insample"] - d["honest"]) for d in per.values() if "honest" in d and "insample" in d]
    if both:
        print("paired difference (fitted minus never fitted), same library and inputs:")
        for g in GROUPS + ("all",):
            v = np.array([x for gg, x in both if g in ("all", gg)])
            if len(v):
                se = v.std(ddof=1) / math.sqrt(len(v)) if len(v) > 1 else float("nan")
                print(f"  {g:14s} n {len(v):2d}  mean {v.mean():+.4f}  se {se:.4f}  positive {int((v > 0).sum())}")
    cells = R / "valboard/fits/loco_late.json"
    (H / "fits").mkdir(exist_ok=True)
    for k in ("train_honest", "train_insample"):
        if k in fits:
            ST.main(["fits-json", "--rho", str(H / f"fit_{k}.json"), "--cells", str(cells),
                     "--out", str(H / f"fits/{k}.json")])


def board():
    import pandas as pd
    from scipy.stats import spearmanr
    sys.path.insert(0, str(R / "room_diag"))
    import board_analysis as BA
    M8, HIB = BA.M8, BA.HIB
    S = pd.read_csv(H / "pilot_scores.tsv", sep="\t")
    S = S[S.track != "track"]
    for m in M8:
        S[m] = S[m].astype(float)
    P = S[S.chrom_set == "pooled"].set_index(["arm", "track"])
    arms = sorted(P.index.get_level_values(0).unique())
    GW = {"1": "miniCANDI:w1.0_model_only", "0.25": "miniCANDI:w0.25"}
    tracks = sorted(P.loc[arms[0]].index)
    print(f"pilot: {len(tracks)} experiments, arms {arms}")
    # second route for the code path: the validation-fitted arm against the earlier pilot board
    X = pd.read_csv(R / "xcell_attn/pilot_scores.tsv", sep="\t")
    X = X[(X.track != "track") & (X.chrom_set == "pooled")].set_index(["arm", "track"])
    for mine, theirs in (("val_loco_w1", "model"), ("val_loco_w0.25", "ridge_0.25")):
        if mine in arms:
            d = max(abs(float(P.loc[(mine, t), m]) / float(X.loc[(theirs, t), m]) - 1) for t in tracks for m in M8)
            print(f"path check: {mine} against the earlier pilot arm {theirs}: largest relative difference {d:.2e}")

    def field_score(key):
        F = BA.field(key)
        return F[F.entry == key].set_index("experiment").squashed

    def project(arm, w):
        key = f"proj:{arm}"
        anchor = f"val_loco_w{w}"
        for e in BA.exps:
            for m in M8:
                base = BA.arr[(e, GW[w], m)]
                if e not in tracks:
                    BA.arr[(e, key, m)] = base
                    continue
                x, y = P.loc[(arm, e), m], P.loc[(anchor, e), m]
                BA.arr[(e, key, m)] = base + (x - y) if m in HIB else base * (x / y)
        return field_score(key)

    rng = np.random.default_rng(0)
    rows, per = [], {}
    for w in ("1", "0.25"):
        true = field_score(GW[w])
        per[f"val_loco_w{w}"] = true
        for a in arms:
            if not a.endswith(f"_w{w}"):
                continue
            sc = true if a == f"val_loco_w{w}" else project(a, w)
            per[a] = sc
            d = (sc - true).to_numpy()
            bs = [rng.choice(d, len(d)).mean() for _ in range(4000)]
            r = dict(arm=a[: -len(f"_w{w}")], model_share=w, board_mean=sc.mean(),
                     kind="genome-wide" if a == f"val_loco_w{w}" else "projected from the pilot chromosomes",
                     difference_to_validation_fitted=d.mean(), noise=NOISE,
                     boot_lo=np.percentile(bs, 2.5), boot_hi=np.percentile(bs, 97.5),
                     experiments_better=int((d < -1e-9).sum()), experiments_worse=int((d > 1e-9).sum()))
            for m in M8:
                if m not in HIB:
                    r["pilot_log_ratio_" + m] = float(np.mean(np.log(
                        P.loc[a].loc[tracks, m].to_numpy() / P.loc[f"val_loco_w{w}"].loc[tracks, m].to_numpy())))
            rows.append(r)
    B = pd.DataFrame(rows)
    B.round(5).to_csv(H / "board.tsv", sep="\t", index=False)
    print(B[["arm", "model_share", "board_mean", "difference_to_validation_fitted", "boot_lo", "boot_hi",
             "experiments_better", "experiments_worse"]].round(4).to_string(index=False))
    E = pd.DataFrame(per)
    E.insert(0, "group", [BA.group(e) for e in E.index])
    E.insert(0, "assay", [BA.assay(e) for e in E.index])
    E.round(4).to_csv(H / "board_per_experiment.tsv", sep="\t")
    G = E.drop(columns=["assay"]).groupby("group").agg(["mean"]).round(4)
    G.columns = [c[0] for c in G.columns]
    G.insert(0, "n", E.groupby("group").size())
    G.to_csv(H / "board_by_group.tsv", sep="\t")
    print(G.T.to_string())


if __name__ == "__main__":
    {"factors": factors, "board": board}[sys.argv[1]]()
