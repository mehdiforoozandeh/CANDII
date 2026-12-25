"""gaze3 questions 1 and 2 at 25 bp: can sequence and annotation features predict what the
baselines leave, for the 45 validation targets?

    python seqres.py [fitchrom=chr1 testchroms=chr8,chr21 tag=disc]

Columns of the target matrix, per validation target, all at the same bins:
  track        t = arcsinh(count / mean)
  specific     t - cross-cell mean of the assay
  ladder_res   t - linear baseline
  model_res    t - pilot model (on the model's windows; fit on chr8, test on chr21 in discovery)
Fit ridge and a 2-layer MLP per feature group ("seq", "seq+ann") on every 8th valid bin of the
fit chromosome, score on every 8th valid bin of the test chromosomes. Noise-corrected
r_nf^2 = r(f, half1) r(f, half2) / r(half1, half2), halves scaled to the pooled track.
Output out/seqres_<tag>.json.
"""
import json, sys, time
import numpy as np
import g3, feat, ladder

FIT = sys.argv[1] if len(sys.argv) > 1 else "chr1"
TEST = (sys.argv[2] if len(sys.argv) > 2 else "chr8,chr21").split(",")
TAG = sys.argv[3] if len(sys.argv) > 3 else "disc"
MFIT, MTEST = (sys.argv[4], sys.argv[5]) if len(sys.argv) > 5 else ("chr8", "chr21")
IDX = g3.index(); META = g3.meta(); MEANS = META["means"]
VAL = [i for i in META["val_rows"] if IDX[i]["assay_class"] != "control" and i in ladder.targets()]
t0 = time.time()


def ymat(c, sel, with_model=False):
    """dict of [len(sel) x n_val] matrices"""
    B = g3.mat("base", c); P1 = g3.mat("valpr1", c)
    out = {k: [] for k in ("track", "specific", "ladder_res", "h1", "h2", "xmean", "ladder")}
    for i in VAL:
        cnt = np.asarray(B[i][sel], np.float32); p1 = np.asarray(P1[META["val_rows"].index(i)][sel], np.float32)
        t = g3.tr(cnt, MEANS[i])
        xm = (np.load(g3.CACHE / c / f"xsum_{IDX[i]['assay']}.npy", mmap_mode="r")[sel]) / ladder.NA[IDX[i]["assay"]]
        lad = np.load(g3.CACHE / c / "lad" / f"{i}.npy", mmap_mode="r")[sel].astype(np.float32)
        out["track"].append(t); out["specific"].append(t - xm); out["ladder_res"].append(t - lad)
        out["h1"].append(g3.tr(2 * p1, MEANS[i])); out["h2"].append(g3.tr(2 * np.maximum(cnt - p1, 0), MEANS[i]))
        out["xmean"].append(xm); out["ladder"].append(lad)
    out = {k: np.stack(v, 1) for k, v in out.items()}
    if with_model:
        mu = []
        for i in VAL:
            m = [np.load(g3.PRED / s / f"{IDX[i]['eic_track']}.{c}.npz")["mu"].ravel() for s in ("seed0", "seed1")
                 if (g3.PRED / s / f"{IDX[i]['eic_track']}.{c}.npz").exists()]
            mu.append(np.arcsinh(np.mean(m, 0) / np.float32(MEANS[i])))
        out["model"] = np.stack(mu, 1)
    return out


def score(f, X, Y, base, h1, h2):
    P = f(X); r2 = feat.r2(Y, P)
    c1 = feat.corr_cols(P, h1 - base); c2 = feat.corr_cols(P, h2 - base); c12 = feat.corr_cols(h1 - base, h2 - base)
    return r2, np.sign(c1) * c1 * c2 / np.maximum(c12, 1e-3), c12


res = {"targets": [{"row": i, "track": IDX[i]["eic_track"], "assay": IDX[i]["assay"], "cell": IDX[i]["cell"]} for i in VAL], "fits": {}}
sel = {c: np.flatnonzero(np.load(g3.CACHE / c / "valid.npy"))[::8] for c in [FIT] + TEST}
F = {c: feat.fine(c, sel[c]) for c in sel}
names, grp = F[FIT][0], F[FIT][1]
Y = {c: ymat(c, sel[c]) for c in sel}
print("loaded", F[FIT][2].shape, time.time() - t0, flush=True)
sets = {"seq": np.flatnonzero(grp == "seq"), "seq+ann": np.arange(len(grp))}
Xte = np.concatenate([F[c][2] for c in TEST]); Yte = {k: np.concatenate([Y[c][k] for c in TEST]) for k in Y[FIT]}
for fs, cols in sets.items():
    for mname, fit in (("ridge", feat.ridge_fit), ("mlp", lambda X, Y: feat.mlp_fit(X, Y, epochs=6))):
        for tgt, base in (("track", None), ("specific", "xmean"), ("ladder_res", "ladder")):
            f = fit(F[FIT][2][:, cols], Y[FIT][tgt])
            b = Yte[base] if base else 0.0
            r2, rnf, c12 = score(f, Xte[:, cols], Yte[tgt], b, Yte["h1"], Yte["h2"])
            res["fits"][f"{tgt}|{fs}|{mname}"] = {"r2": r2.tolist(), "r2nf": rnf.tolist(), "half_corr": c12.tolist()}
            print(tgt, fs, mname, "R2 median %.4f mean %.4f  nf median %.4f  halfcorr %.3f" % (np.median(r2), r2.mean(), np.median(rnf), np.median(c12)),
                  int(time.time() - t0), flush=True)
        g3.dump(f"seqres_{TAG}.json", res)
# the pilot model's residual, on its windows
w = json.loads((g3.PRED / "seed0" / "windows.json").read_text()); L = w["L"]
if all((g3.PRED / "seed0" / f"{IDX[i]['eic_track']}.{MTEST}.npz").exists() for i in VAL):
    S = {}
    for c in (MFIT, MTEST):
        pos = (np.array(w["wins"][c])[:, None] + np.arange(L)[None]).ravel()
        ok = np.load(g3.CACHE / c / "valid.npy")[pos]; S[c] = (pos, ok)
    Fm = {c: feat.fine(c, S[c][0][S[c][1]]) for c in S}
    Ym = {c: {k: v[S[c][1]] if k == "model" else v for k, v in ymat(c, S[c][0][S[c][1]], False).items()} for c in S}
    for c in S:
        mu = []
        for i in VAL:
            m = [np.load(g3.PRED / s / f"{IDX[i]['eic_track']}.{c}.npz")["mu"].ravel()[S[c][1]] for s in ("seed0", "seed1")
                 if (g3.PRED / s / f"{IDX[i]['eic_track']}.{c}.npz").exists()]
            mu.append(np.arcsinh(np.mean(m, 0) / np.float32(MEANS[i])))
        Ym[c]["model"] = np.stack(mu, 1)
    for fs, cols in sets.items():
        for mname, fit in (("ridge", feat.ridge_fit), ("mlp", lambda X, Y: feat.mlp_fit(X, Y, epochs=10))):
            for tgt, base in (("model_res", "model"), ("ladder_res_w", "ladder")):
                yf = Ym[MFIT]["track"] - Ym[MFIT][base]; yt = Ym[MTEST]["track"] - Ym[MTEST][base]
                f = fit(Fm[MFIT][2][:, cols], yf)
                r2, rnf, c12 = score(f, Fm[MTEST][2][:, cols], yt, Ym[MTEST][base], Ym[MTEST]["h1"], Ym[MTEST]["h2"])
                res["fits"][f"{tgt}|{fs}|{mname}"] = {"r2": r2.tolist(), "r2nf": rnf.tolist(), "half_corr": c12.tolist()}
                print(tgt, fs, mname, "R2 median %.4f mean %.4f  nf median %.4f" % (np.median(r2), r2.mean(), np.median(rnf)), int(time.time() - t0), flush=True)
    res["model_mse"] = {"model": ((Ym[MTEST]["track"] - Ym[MTEST]["model"]) ** 2).mean(0).tolist(),
                        "ladder": ((Ym[MTEST]["track"] - Ym[MTEST]["ladder"]) ** 2).mean(0).tolist(),
                        "xmean": ((Ym[MTEST]["track"] - Ym[MTEST]["xmean"]) ** 2).mean(0).tolist(),
                        "noise": (((Ym[MTEST]["h1"] - Ym[MTEST]["h2"]) ** 2).mean(0) / 4).tolist(),
                        "var": Ym[MTEST]["track"].var(0).tolist()}
    g3.dump(f"seqres_{TAG}.json", res)
print("DONE", time.time() - t0)
