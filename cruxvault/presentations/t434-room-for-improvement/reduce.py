"""Reduce the result tables of the three diagnosis reports into the numbers the deck shows.

Every file opened here goes through `load_*`, which records its path, so build_deck.py can
write the deck-sources manifest. No number is typed here except panel geometry and the
grouping rules, which are copied from the reports' own scripts (named where used).

Inputs (vault-relative):
  results/t434/room_diag/         long.tsv.gz, availability_*.tsv, cell_names.csv, curve.tsv,
                                  combined_rank_by_weight_named.tsv, board_analysis.py (rules)
  results/t434/capsweep/          SWEEP.tsv (ceiling), rho/SWEEP.tsv (shrinkage), boards_w (listing only)
  results/t434/valboard/          targets.tsv
  results/t434/calibration_diag/  tables/*.tsv
  presentations/t434-room-for-improvement/report_values.json   numbers the reports state in prose
"""
import json, pathlib
import numpy as np, pandas as pd
from scipy.stats import rankdata, binom, spearmanr
from scipy import integrate

HERE = pathlib.Path(__file__).resolve().parent
VAULT = HERE.parent.parent
READ = []


def P(rel):
    p = VAULT / rel
    READ.append(p)
    return p


def tsv(rel, **kw):
    return pd.read_csv(P(rel), sep="\t", **kw)


R = "results/t434/"
M8 = ["gwcorr", "gwspear", "mse", "mseprom", "msegene", "mseenh", "mse1obs", "mse1imp"]
HIB = {"gwcorr", "gwspear"}          # higher is better
MEASURE_NAME = {
    "gwcorr": "linear correlation, genome-wide",
    "gwspear": "rank correlation, genome-wide",
    "mse": "squared error, all bins",
    "mseprom": "squared error, promoters",
    "msegene": "squared error, gene bodies",
    "mseenh": "squared error, enhancers",
    "mse1obs": "squared error, top 1% of bins by truth",
    "mse1imp": "squared error, top 1% of bins by own prediction",
}
# the mark groups of the board report (board_analysis.py GROUP; the fifth group is its default)
GROUP = {"H3K4me3": "sharp active", "H3K27ac": "sharp active", "H3K4me2": "sharp active", "H3K9ac": "sharp active",
         "H3K4me1": "broad active", "H3K36me3": "broad active", "H3K79me2": "broad active", "H3K79me1": "broad active",
         "H4K20me1": "broad active", "H3K27me3": "repressive", "H3K9me3": "repressive", "DNase-seq": "accessibility"}
OTHER = "other acetylation, H2A.Z"
GROUP_ORDER = ["sharp active", OTHER, "broad active", "repressive", "accessibility"]
ENTRY_NAME = {"Avocado_p0": "Avocado", "Hongyang_Li_and_Yuanfang_Guan": "Hongyang Li and Yuanfang Guan",
              "BrokenNodes": "BrokenNodes", "KKT-ENCODE-Impute-model_1": "KKT model 1",
              "KKT-ENCODE-Impute-model_2": "KKT model 2", "Average": "Average of training cell types (baseline)",
              "ENCODE_DCC_Imputes": "ENCODE DCC Imputes", "noml": "noml", "LiPingChun": "LiPingChun",
              "MLeipzig": "MLeipzig"}
VARIANTS = {1.0: "w1.0_model_only", 0.8: "w0.8", 0.625: "noceil_w0.625", 0.45: "w0.45", 0.25: "w0.25",
            0.1: "w0.1", 0.0: "w0.0"}
AVO = "Avocado_p0"


def r4(x):
    return None if x is None or (isinstance(x, float) and np.isnan(x)) else round(float(x), 4)


def board():
    """The organizers' score, recomputed as board_analysis.py does it, kept per bootstrap."""
    read_rules = P(R + "room_diag/board_analysis.py")          # the rule this function copies
    L = pd.read_csv(P(R + "room_diag/long.tsv.gz"), sep="\t")
    L = L[L.entry != "entry"]
    T = tsv(R + "valboard/targets.tsv").set_index("track")
    names = dict(pd.read_csv(P(R + "room_diag/cell_names.csv"), header=None).values)
    B = [f"b{i}" for i in range(10)]
    arr = {(a, b, c): v for a, b, c, v in zip(L.experiment, L.entry, L.measure, L[B].to_numpy(float))}
    exps = sorted(L.experiment.unique())
    pub = sorted(e for e in L.entry.unique() if not e.startswith("miniCANDI"))
    assay = {e: (T.assay[e] if e in T.index else "DNase-seq") for e in exps}
    group = {e: GROUP.get(assay[e], OTHER) for e in exps}
    cell = {e: names.get(e[:3], e[:3]) for e in exps}

    def field(ours, sub=None):
        """{exp: dict(ent, cr[n,10], sq[n,10], mr{measure: [n]})}; sub=(measures, ref) is the what-if."""
        out = {}
        for e in exps:
            ent = pub + ([ours] if (e, ours, "mse") in arr else [])
            n = len(ent)
            tot = np.zeros((n, 10)); mr = {}
            for m in M8:
                v = np.stack([arr[(e, t, m)] for t in ent]).copy()
                if sub and m in sub[0] and ours in ent:
                    i, j = ent.index(ours), ent.index(sub[1])
                    v[i] = np.maximum(v[i], v[j]) if m in HIB else np.minimum(v[i], v[j])
                rk = np.stack([rankdata(-v[:, b] if m in HIB else v[:, b]) for b in range(10)], 1)
                tot += np.log(rk / (n + 1)); mr[m] = rk.mean(1)
            cr = np.stack([rankdata(tot[:, b]) for b in range(10)], 1)
            out[e] = dict(ent=ent, cr=cr, sq=np.minimum(0.5, cr / (n + 1)), mr=mr)
        return out
    return dict(arr=arr, exps=exps, pub=pub, assay=assay, group=group, cell=cell, field=field, T=T)


def get(F, entry, key="sq", exps=None):
    """[n_exp, 10] array of one entry over the experiments that carry it."""
    es = [e for e in (exps or sorted(F)) if entry in F[e]["ent"]]
    return es, np.stack([F[e][key][F[e]["ent"].index(entry)] for e in es])


def mrank(F, entry, m, exps=None):
    es = [e for e in (exps or sorted(F)) if entry in F[e]["ent"]]
    return float(np.mean([F[e]["mr"][m][F[e]["ent"].index(entry)] for e in es]))


def reduce_board():
    b = board(); D = {}
    mini = lambda w: "miniCANDI:" + VARIANTS[w]
    F = {w: b["field"](mini(w)) for w in VARIANTS}
    Fb, Fm = F[0.625], F[1.0]
    exps = b["exps"]

    # --- standing of the 11 entries (blend at share 0.625, no ceiling) -------------------
    rows = []
    for ent in b["pub"] + [mini(0.625)]:
        es, sq = get(Fb, ent)
        rows.append(dict(name=ENTRY_NAME.get(ent, "miniCANDI, blended recipe"), ours=ent.startswith("mini"),
                         avo=ent == AVO, n=len(es), mean=r4(sq.mean()), sd=r4(sq.mean(0).std(ddof=1)),
                         gwcorr=r4(mrank(Fb, ent, "gwcorr")), mse1imp=r4(mrank(Fb, ent, "mse1imp"))))
    D["standing"] = sorted(rows, key=lambda r: r["mean"])
    _, a = get(Fb, mini(0.625)); _, v = get(Fb, AVO)
    d = (a - v).mean(0)
    D["tie"] = dict(mini=r4(a.mean()), avo=r4(v.mean()), diff=r4(d.mean()), sd=r4(d.std(ddof=1)),
                    mini_sd=r4(a.mean(0).std(ddof=1)), avo_sd=r4(v.mean(0).std(ddof=1)))
    _, am = get(Fm, mini(1.0)); _, vm = get(Fm, AVO)
    D["alone"] = dict(mini=r4(am.mean()), sd=r4(am.mean(0).std(ddof=1)), avo=r4(vm.mean()))
    dd = (am - a)                                   # model alone minus blend, per experiment and bootstrap
    per = dd.mean(1)
    D["blend_gain45"] = dict(diff=r4(dd.mean()), sd=r4(dd.mean(0).std(ddof=1)), improve=int((per > 1e-9).sum()),
                             worse=int((per < -1e-9).sum()), same=int((np.abs(per) <= 1e-9).sum()))

    # --- per measure -----------------------------------------------------------------------
    rows = []
    for m in M8:
        x = np.stack([b["arr"][(e, mini(0.625), m)] for e in exps]); y = np.stack([b["arr"][(e, AVO, m)] for e in exps])
        frac = ((x > y) if m in HIB else (x < y)).mean(1)
        rows.append(dict(key=m, name=MEASURE_NAME[m], blend=r4(mrank(Fb, mini(0.625), m)), alone=r4(mrank(Fm, mini(1.0), m)),
                         avo=r4(mrank(Fb, AVO, m)), win=int((frac == 1).sum()), lose=int((frac == 0).sum()),
                         mixed=int(((frac > 0) & (frac < 1)).sum())))
    D["measures"] = rows
    D["combined"] = dict(blend=r4(get(Fb, mini(0.625), "cr")[1].mean()), alone=r4(get(Fm, mini(1.0), "cr")[1].mean()),
                         avo=r4(get(Fb, AVO, "cr")[1].mean()))

    # --- by mark group (board value = mean capped rank; SD over the 10 bootstraps) ----------
    rows = []
    for g in GROUP_ORDER:
        es = [e for e in exps if b["group"][e] == g]
        r = dict(group=g, n=len(es))
        for k, (FF, ent) in dict(blend=(Fb, mini(0.625)), alone=(Fm, mini(1.0)), avo=(Fb, AVO)).items():
            _, sq = get(FF, ent, "sq", es); _, cr = get(FF, ent, "cr", es)
            r[k] = r4(sq.mean()); r[k + "_sd"] = r4(sq.mean(0).std(ddof=1)); r[k + "_rank"] = r4(cr.mean())
        _, sq = get(Fb, mini(0.625), "sq", es); _, sqa = get(Fb, AVO, "sq", es)
        gd = (sq - sqa).mean(0)
        r["diff"] = r4(gd.mean()); r["diff_sd"] = r4(gd.std(ddof=1))
        r["room"] = r4((sq.mean(1) - 1 / 12).sum() / len(exps))      # if first on every experiment of the group
        rows.append(r)
    D["groups"] = rows
    D["room_total"] = r4(sum(r["room"] for r in rows))
    _, crb = get(Fb, mini(0.625), "cr")
    D["n_at_cap"] = int((crb.mean(1) >= 6).sum())

    # --- availability (the report's table; bins as in availability.py) ----------------------
    A = tsv(R + "room_diag/availability_noceil_w0.625.tsv").set_index("experiment")
    alone_cr = dict(zip(*[get(Fm, mini(1.0), "cr")[0], get(Fm, mini(1.0), "cr")[1].mean(1)]))
    A["alone"] = [alone_cr[e] for e in A.index]
    av = {}
    for col, order in (("assays_bin", ["<=4", "5-8", "9-12", ">12"]), ("cells_bin", ["1-3", "4-10", "11-25", ">25"])):
        av[col] = [dict(bin=o, n=int((A[col] == o).sum()), alone=r4(A.alone[A[col] == o].mean()),
                        blend=r4(A.mini[A[col] == o].mean()), avo=r4(A.avo[A[col] == o].mean()),
                        alone_se=r4(A.alone[A[col] == o].sem()), blend_se=r4(A.mini[A[col] == o].sem()),
                        avo_se=r4(A.avo[A[col] == o].sem())) for o in order]
    D["avail"] = av
    gap = A.alone - A.avo
    s1 = spearmanr(A.n_train_assays_in_cell, gap); s2 = spearmanr(A.n_train_cells_with_assay, gap)
    D["avail_n"] = int(len(A))
    D["spearman"] = dict(assays=r4(s1[0]), assays_p=float(s1[1]), cells=r4(s2[0]), cells_p=float(s2[1]))
    D["assay_counts"] = [int(x) for x in A.n_train_assays_in_cell]

    # --- what-if: match Avocado on one measure where Avocado is better ----------------------
    base = get(Fb, mini(0.625))[1].mean()
    wi = []
    for name, ms in (("rank correlation", ["gwspear"]), ("squared error, all bins", ["mse"]),
                     ("both top-1% errors", ["mse1obs", "mse1imp"]),
                     ("the three region errors\n(promoters, gene bodies, enhancers)", ["mseprom", "msegene", "mseenh"]),
                     ("all six error measures", [m for m in M8 if m.startswith("mse")])):
        v = get(b["field"](mini(0.625), (ms, AVO)), mini(0.625))[1].mean()
        wi.append(dict(name=name, board=r4(v), change=r4(v - base)))
    D["whatif"] = wi

    # --- the blend sweep ---------------------------------------------------------------------
    have = {w: set(get(F[w], mini(w))[0]) for w in VARIANTS}
    common = sorted(set.intersection(*have.values()))
    D["sweep_n"] = {str(w): len(have[w]) for w in VARIANTS}
    D["sweep_common"] = len(common)
    sw = []
    for w in sorted(VARIANTS, reverse=True):
        _, sq = get(F[w], mini(w), "sq", common); _, sqa = get(F[w], AVO, "sq", common)
        r = dict(share=w, n=len(common), mean=r4(sq.mean()), sd=r4(sq.mean(0).std(ddof=1)), avo=r4(sqa.mean()),
                 gwspear=r4(mrank(F[w], mini(w), "gwspear", common)), mse1imp=r4(mrank(F[w], mini(w), "mse1imp", common)))
        if len(have[w]) == len(exps):
            _, s45 = get(F[w], mini(w)); _, a45 = get(F[w], AVO)
            r.update(mean45=r4(s45.mean()), sd45=r4(s45.mean(0).std(ddof=1)), avo45=r4(a45.mean()))
        for g in GROUP_ORDER:
            es = [e for e in common if b["group"][e] == g]
            r[g] = r4(get(F[w], mini(w), "sq", es)[1].mean()); r[g + "_n"] = len(es)
        sw.append(r)
    D["sweep"] = sw
    best = min(sw, key=lambda r: r["mean"])
    D["sweep_best"] = dict(share=best["share"], mean=best["mean"])
    # per experiment: model alone -> share 0.25, all 45
    e45, s1_ = get(F[1.0], mini(1.0)); _, s025 = get(F[0.25], mini(0.25))
    _, c1 = get(F[1.0], mini(1.0), "cr"); _, c025 = get(F[0.25], mini(0.25), "cr")
    pe = [dict(label=f"{b['assay'][e]}, {b['cell'][e]}", group=b["group"][e], d=r4(s025[i].mean() - s1_[i].mean()),
               r_from=round(float(c1[i].mean()), 1), r_to=round(float(c025[i].mean()), 1)) for i, e in enumerate(e45)]
    D["per_exp"] = sorted(pe, key=lambda r: r["d"])
    dv = np.array([r["d"] for r in pe])
    D["per_exp_count"] = dict(improve=int((dv < -1e-9).sum()), worse=int((dv > 1e-9).sum()), same=int((np.abs(dv) <= 1e-9).sum()),
                              n=len(pe), top8_share=r4(np.sort(dv)[:8].sum() / dv[dv < 0].sum()))
    # the two accessibility experiments the entry fills with the plain average
    fill = [e for e in exps if e not in A.index]
    D["dnase_fill"] = [dict(label=f"{b['assay'][e]}, {b['cell'][e]}", sq=r4(get(Fb, mini(0.625), "sq", [e])[1].mean()),
                            rank=round(float(get(Fb, mini(0.625), "cr", [e])[1].mean()), 1)) for e in fill]
    pred = [e for e in A.index if b["assay"][e] == "DNase-seq"]
    D["dnase_pred"] = [dict(label=f"{b['assay'][e]}, {b['cell'][e]}", sq=r4(get(Fb, mini(0.625), "sq", [e])[1].mean()),
                            rank=round(float(get(Fb, mini(0.625), "cr", [e])[1].mean()), 1)) for e in pred]
    D["n_exp"] = len(exps); D["n_entries"] = len(b["pub"]) + 1

    # --- masking arithmetic (whatif.py): P(at most one of n assays hidden), p ~ U(0.2, 0.8) --
    D["mask"] = [dict(n=n, p=float(integrate.quad(lambda p: binom.cdf(1, n, p), 0.2, 0.8)[0] / 0.6)) for n in range(2, 31)]
    P(R + "room_diag/whatif.py")

    # --- flat levers ---------------------------------------------------------------------------
    c = tsv(R + "capsweep/SWEEP.tsv"); rho = tsv(R + "capsweep/rho/SWEEP.tsv")
    D["ceiling"] = [dict(x=str(a), rank=float(v), n=int(n)) for a, v, n in zip(c.ceiling, c.combined_rank, c.n)]
    D["shrink"] = [dict(x=float(a), rank=float(v), n=int(n)) for a, v, n in zip(rho.ceiling, rho.combined_rank, rho.n)]
    cv = tsv(R + "room_diag/curve.tsv")
    curve = {}
    for s, hp in zip(cv.seed, cv.heldout_points):
        for kv in hp.split(","):
            k, v = kv.split(":"); curve.setdefault(int(s), []).append((int(k), float(v)))
    D["curve"] = {str(s): sorted(v) for s, v in curve.items()}
    return D


def reduce_calibration():
    D = {}; T = R + "calibration_diag/tables/"
    S = ["seed0", "seed1", "seed2", "ens3"]
    B = tsv(T + "by_stratum.tsv")
    allb = B[(B.group == "ALL_BINS") & (B.stratum == "all")].set_index("store")
    D["cov"] = {s: {k: r4(allb.loc[s, k]) for k in ("cov50_obs", "cov50_calibrated", "cov90_obs", "cov90_calibrated",
                                                    "cov98_obs", "cov98_calibrated", "above_p99_obs", "above_p99_calibrated",
                                                    "above_p999_obs", "above_p999_calibrated", "pred_var_over_sq_err",
                                                    "zero_obs", "zero_exp")} for s in S}
    D["n_targets"] = int(allb.loc["seed0", "n_targets"])
    H = tsv(T + "summary_headline.tsv").set_index("store")
    D["headline"] = {s: dict(pit=r4(H.loc[s, "pit_dev"]), rescaled=r4(H.loc[s, "pit_dev_mean_rescaled"]),
                             cov90=r4(H.loc[s, "cov90_obs"])) for s in H.index}
    M = tsv(T + "summary_by_mean.tsv")
    strata = [s for s in M.stratum.unique() if s.startswith("mu[")]
    D["strata"] = strata
    D["by_mean"] = {s: [dict(stratum=x, share=r4(r.bin_share), ratio=r4(r.y_over_mu), pit=r4(r.pit_dev), cov90=r4(r.cov90_obs),
                             cov90c=r4(r.cov90_calibrated), sq_share=r4(r.obs_sq_err_share), nll_share=r4(r.nll_share),
                             p99=r4(r.above_p99_obs), vhp=r4(r.pred_over_half_pair_var))
                        for x in strata for r in [M[(M.store == s) & (M.stratum == x)].iloc[0]]] for s in S}
    # per library, high and low band of the predicted mean
    E = tsv(T + "per_target_extremes.tsv")
    keep = E[(E.bin_share_high >= 0.005) & (E.bin_share_low >= 0.005)].copy()      # the report's filter
    keep["l2"] = np.log2(keep.y_over_mu_high); keep["l2low"] = np.log2(keep.y_over_mu_low)
    piv = keep[keep.store.isin(S[:3])].pivot(index="target", columns="store", values="l2").dropna()
    meta = E.drop_duplicates("target").set_index("target")
    order = piv.mean(axis=1).sort_values().index
    D["libs"] = [dict(assay=meta.assay[t], seeds=[r4(x) for x in piv.loc[t]]) for t in order]
    D["libs_sd"] = dict(across=r4(piv.mean(axis=1).std()), within=r4(piv.std(axis=1).mean()), n=int(len(piv)),
                        across_by_store={s: r4(keep.l2[keep.store == s].std()) for s in S},
                        n_by_store={s: int((keep.store == s).sum()) for s in S},
                        median={s: r4(keep.y_over_mu_high[keep.store == s].median()) for s in S})
    D["libs_low"] = dict(sd={s: r4(keep.l2low[keep.store == s].std()) for s in S},
                         share_more={s: r4((keep.y_over_mu_low[keep.store == s] > 1).mean()) for s in S})
    # scan of one common factor on the size n
    N = tsv(T + "n_factor_scan.tsv")
    cols = [c for c in N.columns if c.startswith("pit_dev@")]
    D["scan_x"] = [float(c.split("^")[1]) for c in cols]
    D["scan"] = {s: {x: [r4(v) for v in N[(N.store == s) & (N.group == "ALL_BINS") & (N.stratum == x)][cols].iloc[0]]
                     for x in strata} for s in ("seed0", "ens3")}
    # depth thirds and mark groups
    dep = tsv(T + "summary_by_depth.tsv")
    D["depth"] = {s: [dict(third=i, n=int(r.n_targets), gap=r4(r.cov90_obs - r.cov90_calibrated), cov=r4(r.cov90_obs),
                           covc=r4(r.cov90_calibrated), p99=r4(r.above_p99_obs))
                      for i in (1, 2, 3) for r in [dep[(dep.store == s) & (dep.group == f"depth:depth_tertile_{i}")].iloc[0]]] for s in S}
    mg = tsv(T + "summary_by_mark_group.tsv")
    D["mark"] = {s: [dict(group=g, n=int(r.n_targets), gap=r4(r.cov90_obs - r.cov90_calibrated), pit=r4(r.pit_dev),
                          scale=r4(r.abs_log2_oracle_mean_scale), vhp=r4(r.pred_over_half_pair_var))
                     for g in ("sharp_active", "broad_active", "repressive", "accessibility")
                     for r in [mg[(mg.store == s) & (mg.mark_group == g)].iloc[0]]] for s in S}
    sc = tsv(T + "summary_scale.tsv").set_index("store")
    D["scale"] = {s: dict(abs_log2=r4(sc.loc[s, "mean_abs_log2_scale"]), seed_share=r4(sc.loc[s, "seed_share_of_single_seed_var"]),
                          smaller=r4(sc.loc[s, "share_targets_want_smaller_n"]), larger=r4(sc.loc[s, "share_targets_want_larger_n"]))
                  for s in S}
    ps = tsv(T + "pit_shape_by_group.tsv")
    pr = ps[(ps.group == "MACRO_HEADLINE_ASSAYS")]
    D["region"] = {s: {x: r4(pr[(pr.store == s) & (pr.region_stratum == x)].pit_dev.iloc[0]) for x in ("__pooled__", "promoters")}
                   for s in S}
    return D


def report_values():
    """Numbers the reports give in prose. Each entry names its file and an exact quote; the
    build fails when the quote is no longer in the file."""
    V = json.loads(P("presentations/t434-room-for-improvement/report_values.json").read_text())
    text = {}
    for k, e in V.items():
        if k.startswith("_"):
            continue
        f = e["file"]
        if f not in text:
            text[f] = P(f).read_text()
        for q in ([e["quote"]] if isinstance(e["quote"], str) else e["quote"]):
            assert q in text[f], f"report_values.json: quote for {k!r} not found in {f}: {q!r}"
    return {k: e["value"] for k, e in V.items() if not k.startswith("_")}


if __name__ == "__main__":
    import pprint
    d = reduce_board(); c = reduce_calibration()
    pprint.pprint({k: v for k, v in d.items() if k not in ("per_exp", "mask", "curve", "assay_counts")}, width=200, compact=True)
    pprint.pprint({k: v for k, v in c.items() if k not in ("libs", "scan", "by_mean")}, width=200, compact=True)
    pprint.pprint(c["by_mean"]["seed0"], width=220, compact=True)
