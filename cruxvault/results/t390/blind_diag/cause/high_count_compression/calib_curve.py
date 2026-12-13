"""Shape calibration of predicted mu against observed counts, by quantile (issue 72, cause study).

python calib_curve.py <targets.tsv> <pred_dir> <out_dir> [track ...]
targets.tsv: the inventory of `deep/inputs_shift/` (columns target_track, t_assay, t_counts_path).
pred_dir/<track>.h5 holds mu[chrom]. The observed counts.h5 and its pr1.h5 / pr2.h5 halves sit in
the same folder. Uses chr1-22 and chrX, 25 bp bins, every bin (no blacklist).

Total-normalized: mu_n = mu * sum(y) / sum(mu), so only the SHAPE is compared.
Groups: deciles 0-10 % ... 90-100 %, then top 1 %, 0.1 %, 0.01 % (ties broken at random, seed 0).
  A  by observed y:      ratio = mean(mu_n) / mean(y)                (model, selected on y)
  A' by pr1 half:        model = mean(mu_n1) / mean(pr1), ceiling = mean(pr2_n) / mean(pr1)
                         mu_n1, pr2_n normalized to sum(pr1). The ceiling is what an oracle mean
                         would score under the same selection noise (pr2 is independent of pr1).
  B  by predicted mu:    ratio = mean(y) / mean(mu_n)                (selected on the prediction)
"""
import json, os, sys, csv
import numpy as np, h5py

CH = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
G = [(i / 10, (i + 1) / 10) for i in range(10)] + [(0.99, 1.0), (0.999, 1.0), (0.9999, 1.0)]
NAMES = [f"d{i}" for i in range(10)] + ["top1", "top0.1", "top0.01"]


def load(path, key=None):
    out = []
    with h5py.File(path, "r") as f:
        g = f[key] if key else f
        for c in CH:
            out.append(g[c][()].astype(np.float32))
    return out


def concat_trim(*lists):
    res = [[] for _ in lists]
    for parts in zip(*lists):
        n = min(len(p) for p in parts)
        for r, p in zip(res, parts):
            r.append(p[:n])
    return [np.concatenate(r).astype(np.float64) for r in res]


def groups(sel, rng):
    o = np.argsort(sel + rng.uniform(0, 1e-3, sel.size), kind="stable")
    N = sel.size
    return [o[int(lo * N):int(hi * N)] for lo, hi in G]


def main():
    tsv, pred_dir, out_dir = sys.argv[1:4]
    only = set(sys.argv[4:])
    os.makedirs(out_dir, exist_ok=True)
    for r in csv.DictReader(open(tsv), delimiter="\t"):
        t = r["target_track"]
        if only and t not in only:
            continue
        pf = f"{pred_dir}/{t}.h5"
        of = r["t_counts_path"].split("h5:", 1)[1]
        dst = f"{out_dir}/{t}.json"
        if not os.path.exists(pf) or os.path.exists(dst):
            continue
        d = os.path.dirname(of)
        mu, y, p1, p2 = concat_trim(load(pf, "mu"), load(of), load(f"{d}/pr1.h5"),
                                    load(f"{d}/pr2.h5"))
        rng = np.random.default_rng(0)
        k = y.sum() / mu.sum()
        mun = mu * k
        res = {"track": t, "assay": r["t_assay"], "n_bins": int(y.size), "groups": NAMES,
               "sum_mu_over_sum_y": float(1 / k), "y_max": float(y.max()), "mu_max": float(mu.max()),
               "y_q9999": float(np.quantile(y, .9999)), "mu_q9999": float(np.quantile(mu, .9999)),
               "depth_reads": r["t_depth_reads"], "read_length": r["t_read_length"],
               "run_type": r["t_run_type"], "pearson": float(np.corrcoef(mu, y)[0, 1])}
        gy = groups(y, rng)
        res["A_by_obs"] = [float(mun[g].mean() / max(y[g].mean(), 1e-12)) for g in gy]
        res["A_mean_obs"] = [float(y[g].mean()) for g in gy]
        res["A_mean_mu"] = [float(mu[g].mean()) for g in gy]
        mu1 = mu * p1.sum() / mu.sum()
        p2n = p2 * p1.sum() / p2.sum()
        g1 = groups(p1, rng)
        res["Ap_model"] = [float(mu1[g].mean() / max(p1[g].mean(), 1e-12)) for g in g1]
        res["Ap_ceiling"] = [float(p2n[g].mean() / max(p1[g].mean(), 1e-12)) for g in g1]
        gm = groups(mu, rng)
        res["B_by_pred"] = [float(y[g].mean() / max(mun[g].mean(), 1e-12)) for g in gm]
        res["B_mean_mu"] = [float(mu[g].mean()) for g in gm]
        json.dump(res, open(dst, "w"), indent=1)
        print(t, r["t_assay"], "k", round(1 / k, 3), "A", [round(v, 3) for v in res["A_by_obs"][-4:]],
              "ceil", [round(v, 3) for v in res["Ap_ceiling"][-4:]],
              "B", [round(v, 3) for v in res["B_by_pred"][-4:]], flush=True)


if __name__ == "__main__":
    main()
