"""t434 lead xcell-blendfix: forms of the cross-cell step (the blend of the model's core with the
neighbor-cell ridge regression) and their behavior on paired-end against single-end targets.
Runs on Fir against the frozen kit (read-only); writes only under its --out. No blind data.

    blendfix.py ridge --set train|val --variant base|core|matched --task i --chroms C --out X
        Refit the ridge of one target with tools.t434.fusion ridge, unchanged (base) or patched:
        core     every training count track is first moved to the processing-free core scale:
                 single-end deduplicated tracks get the Poisson inverse of the recipe's kept share
                 (mu0 = -2d ln(1 - mu / 2d)), every track is scaled to COMMON_DEPTH reads and to the
                 reference extension D_REF (x D_REF / d). The prediction converts with d = D_REF.
        matched  the fit cells are only training cells whose track of the target's assay has the
                 target's run-type class (single-ended, or paired-ended/mixed).
    blendfix.py score --set train|val --task i --chroms C --out X [--forms a,b]
        One library: every form's core, rendered at the library's recorded processing (recipe.render,
        mixed control, no ceiling), scored with the frozen scorer's measures at three shrinkage
        factors, plus plain moments and a diagnosis of the two cores.
"""
import argparse, csv, json, math, sys, time
from pathlib import Path
import numpy as np

KIT = "/project/def-maxwl/mforooz/onion_kit/T434C30"
for p in (KIT + "/src", KIT):
    if p not in sys.path:
        sys.path.insert(0, p)
T4 = "/scratch/mforooz/t434"
RUN = "base_mm_nd_trainonly"
TABLES = "/project/def-maxwl/mforooz/ONION/tables/eic_v1_3"
CAL = f"{T4}/leads/calibration/fold"
ST = f"{T4}/leads/shrink-train"
AVGCTL = "/scratch/mforooz/t406/F3/avg_control.h5"
SETS = {"train": dict(targets=f"{ST}/share/targets.tsv", tables=f"{CAL}/tables_fold0/measurements.tsv",
                      average=f"{CAL}/average_fold0.h5", ridge=f"{ST}/share/ridge"),
        "val": dict(targets=f"{T4}/valboard/targets.tsv", tables=f"{TABLES}/measurements.tsv",
                    average="/scratch/mforooz/onion/aux/eic_v1_3_average.h5",
                    ridge=f"{T4}/valboard/cores_late/_ridge/{RUN}/val")}
D_REF = 200.0
DEFECT = "ENCSR539TKY.pooled.uniform.base"
TAG_CAP = {"chip": 30e6, "dnase": 50e6, "atac": 50e6}
M8 = ("mse", "gwcorr", "gwspear", "mseprom", "msegene", "mseenh", "mse1obs", "mse1imp")
RHOS = (1.0, 0.6, 0.3)
QS = (0.5, 0.9, 0.99, 0.999, 0.9999)
BANDS = (0.0, 0.5, 0.9, 0.99, 0.999, 1.0)


def log(m):
    print(f"[blendfix {time.strftime('%H:%M:%S')}] {m}", flush=True)


def read_tsv(p):
    with open(p, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def run_class(rt):
    return "S" if str(rt).strip().lower().startswith("single") else "P"


# ------------------------------------------------------------------ ridge
def cmd_ridge(a):
    from tools.t406 import xcell_regress as XR
    from tools.t434 import fusion as F
    S = SETS[a.set]
    tg = read_tsv(S["targets"])
    if a.task >= len(tg):
        return 0
    t = tg[a.task]
    out = Path(a.out) / f"ridge_{a.variant}{'nd' if a.drop else ''}" / f"{a.set}_{a.tag}"
    if a.drop:                       # the defective library (reads on 4 chromosomes only) is never read
        m0, k0 = XR.Store.members, F.kept_inputs

        def members(self, assay):
            return {c: x for c, x in m0(self, assay).items() if x != DEFECT}

        def average(self, assay, chrom, exclude_cells):
            keep = [m for c, m in sorted(self.members(assay).items()) if c not in exclude_cells]
            s_ = np.zeros(self.length(chrom), np.float64)
            for m in keep:
                s_ += self.counts(m, chrom)
            return s_ / len(keep) if keep else s_
        XR.Store.members, XR.Store.average = members, average
        F.kept_inputs = lambda meas, avg, tgt: [m for m in k0(meas, avg, tgt) if m != DEFECT]
    if a.variant == "core":
        ext = {r["measurement_id"]: r["extsize"] for r in read_tsv(f"{TABLES}/ext.tsv")}
        stat = {}

        def counts(self, mid, chrom):
            if not self.is_train(mid):
                raise PermissionError(f"{mid}: not a training row; refused")
            key = (mid, chrom)
            if key not in self._cache:
                import h5py
                r = self.meas[mid]
                with h5py.File(r["counts_path"][3:], "r") as f:
                    x = f[chrom][:].astype(np.float64)
                self.reads.append(mid)
                x = XR.fit_len(x, self.length(chrom))
                d = float(ext.get(mid) or 150.0)
                if run_class(r["run_type"]) == "S" and str(r.get("dedup", "1")).strip() in ("1", "true", "True"):
                    u = np.minimum(x / (2.0 * d), 0.9)       # pooled replicates pass 2d; cap the inverse at x2.56
                    stat[mid] = max(stat.get(mid, 0.0), float(u.max()))
                    x = -2.0 * d * np.log1p(-u)
                self._cache[key] = x * (XR.COMMON_DEPTH / float(r["depth_reads"])) * (D_REF / d)
            return self._cache[key]
        XR.Store.counts = counts
    elif a.variant == "matched":
        meas = {r["measurement_id"]: r for r in read_tsv(S["tables"])}
        cls = run_class(meas[t["measurement_id"]]["run_type"])
        log(f"{t['track']}: target run-type class {cls}")

        def fit_cells(store, target_cell, assay, kept_assays, sim, n=XR.N_FIT):
            elig = []
            for c, m in store.members(assay).items():
                if c == target_cell or run_class(store.meas[m]["run_type"]) != cls:
                    continue
                k = len(XR.cell_tracks(store, c, kept_assays))
                if k:
                    s = sim.get(c)
                    elig.append((-k, -(s if s is not None else -np.inf), c))
            got = [c for _, _, c in sorted(elig)[:n]]
            log(f"matched fit cells ({cls}): {got}")
            return got
        XR.fit_cells = fit_cells
    rc = F.main(["ridge", "--targets", S["targets"], "--task-id", str(a.task), "--tables", S["tables"],
                 "--average", S["average"], "--ontology", f"{KIT}/cruxvault/results/t409/ontology.tsv",
                 "--chroms", a.chroms, "--out", str(out)])
    if a.variant == "core":
        (out / "rows").mkdir(parents=True, exist_ok=True)
        (out / "rows" / f"sat_{t['track']}.json").write_text(json.dumps(
            {"max_u_over_tracks": max(stat.values(), default=0.0),
             "n_tracks_u_at_0.9": sum(v >= 0.9 for v in stat.values()), "n_tracks": len(stat)}))
    return rc


# ------------------------------------------------------------------ score
def qmap(src, ref):
    """Values of `ref` given to the bins of `src` by rank (the largest src bin gets the largest ref)."""
    o = np.argsort(src, kind="stable")
    out = np.empty_like(ref)
    out[o] = np.sort(ref)
    return out


def top_mean(x, q=0.99):
    return float(x[x >= np.quantile(x, q)].mean())


def moments(x, y):
    x = np.asarray(x, np.float64); y = np.asarray(y, np.float64)
    n = x.size
    mx, my = x.mean(), y.mean()
    vx, vy, cxy = x.var(), y.var(), float(np.dot(x - mx, y - my) / n)
    return dict(n=n, mean_x=mx, mean_y=my, var_x=vx, var_y=vy, cov_xy=cxy)


def cmd_score(a):
    import h5py
    from tools.t406 import common as C
    from tools.t406 import conversion as CV
    from tools.t434 import fusion as F
    from tools.t434 import recipe as R
    _, E = C._frozen()
    S = SETS[a.set]
    tg = read_tsv(S["targets"])
    if a.task >= len(tg):
        return 0
    trow = tg[a.task]
    track = trow["track"]
    chroms = sorted(F.chrom_list(a.chroms))
    odir = Path(a.out) / "scores" / f"{a.set}_{a.tag}{'nd' if a.nd else ''}{a.suffix}"
    odir.mkdir(parents=True, exist_ok=True)
    if (odir / f"{track}.tsv").is_file():
        log(f"skip {track}")
        return 0
    if a.set == "train":
        cp = Path(f"{ST}/cores/run_fold0/seed0/train/{track}.h5")
        truth = {c: np.load(f"{ST}/truth_cache/truth/{track}/{c}.npy") for c in chroms}
    else:
        cp = R.core_path(f"{T4}/cores", RUN, "arithmetic", "val", track)
        cache = CV.frozen()[0].BOARDS["validation"]["cache"]
        assert "blind" not in str(cache), cache
        truth = {c: np.load(Path(cache) / "truth" / track / f"{c}.npy") for c in chroms}
    attrs, core = R.load_core(cp, chroms)
    row = R.target_row_by_id(TABLES, trow["measurement_id"])
    assert row["in_eic"] in ("train", "val"), row["in_eic"]
    proc = R.processing_for(row, "recorded")
    cell = attrs.get("cell", row["cell"])
    avg = h5py.File(AVGCTL, "r") if proc.control == "mixed" else None
    d = F.target_d(dict(row, track=track))
    adir = E.asset_dir()
    ann = E.load_annotations(adir)
    bl = E.load_blacklist_bins(adir)
    sizes = [core[c][0].shape[0] for c in chroms]
    cuts = np.cumsum(sizes)[:-1]
    cat = lambda dct: np.concatenate([np.asarray(dct[c], np.float64) for c in chroms])
    vm = np.maximum(cat({c: core[c][0] for c in chroms}), 0.0)

    def ridge_of(base, dd):
        h = Path(base) / "pred" / "full" / "counts" / f"{track}.h5"
        if not h.is_file():
            return None
        return np.concatenate([F.ridge_core(h, c, dd, core[c][0].shape[0]) for c in chroms])

    X = Path(a.out)
    src = {}
    if a.nd:                         # ridges that never read the defective library, where one was refitted
        vr = ridge_of(X / "ridge_basend" / f"{a.set}_{a.tag}", d)
        src["ridge"] = "refit without the defective library" if vr is not None else "stored"
        if vr is None:
            vr = ridge_of(S["ridge"], d)
        vc = ridge_of(X / "ridge_corend" / f"{a.set}_{a.tag}", D_REF)
        src["coreridge"] = "refit without the defective library" if vc is not None else "first refit"
        if vc is None:
            vc = ridge_of(X / "ridge_core" / f"{a.set}_{a.tag}", D_REF)
        var = {"core": vc}
    else:
        vr = ridge_of(S["ridge"], d)
        var = {"base": ridge_of(X / "ridge_base" / f"{a.set}_{a.tag}", d),
               "core": ridge_of(X / "ridge_core" / f"{a.set}_{a.tag}", D_REF),
               "matched": ridge_of(X / "ridge_matched" / f"{a.set}_{a.tag}", d)}
    bv = lambda x, y, w: F.blend_v(x, y, w).astype(np.float64)
    forms = {"model": vm}
    if vr is not None:
        b25, b625 = bv(vm, vr, 0.25), bv(vm, vr, 0.625)
        forms.update({
            "ridge": vr, "blend_0.625": b625, "blend_0.25": b25,
            "qmap_blend_0.25": qmap(b25, vm), "qmap_blend_0.625": qmap(b625, vm), "qmap_ridge": qmap(vr, vm),
            "top1scale_blend_0.25": b25 * (top_mean(vm) / max(top_mean(b25), 1e-12)),
            "lowonly_blend_0.25": np.where(vm >= np.quantile(vm, 0.95), vm, b25),
            "meanfix_blend_0.25": bv(vm, vr * (vm.mean() / max(vr.mean(), 1e-12)), 0.25),
            "qmapridge_blend_0.25": bv(vm, qmap(vr, vm), 0.25),
        })
        for w in (0.375, 0.625):
            forms[f"meanfix_blend_{w}"] = bv(vm, vr * (vm.mean() / max(vr.mean(), 1e-12)), w)
    for k, x in var.items():
        if x is not None:
            forms[f"{k}ridge"] = x
            forms[f"{k}ridge_blend_0.25"] = bv(vm, x, 0.25)
            if k == "core":
                forms["coreridge_blend_0.625"] = bv(vm, x, 0.625)
                forms["meanfix_coreridge_blend_0.25"] = bv(vm, x * (vm.mean() / max(x.mean(), 1e-12)), 0.25)
    if a.forms:
        forms = {k: v for k, v in forms.items() if k in a.forms.split(",")}
    rows, rendered = [], {}
    import dataclasses
    cap = TAG_CAP[R.route_of(row["assay_class"])]
    capped = ("capped", dataclasses.replace(proc, tags=min(proc.tags, cap)))
    depths = {"recorded": [("recorded", proc)], "both": [("recorded", proc), capped], "capped": [capped]}[a.depth]
    for name, v in forms.items():
        parts = np.split(v, cuts)
        prev = None
        for dname, pr in depths:
            t0 = time.time()
            if dname == "capped" and pr.tags == proc.tags and prev is not None:          # below the cap: the same rendering
                rows += [dict(x, depth="capped") for x in prev]
                continue
            raw = {c: R.render(parts[i], core[c][1], core[c][2], pr, math.inf, R._avg_ctl(avg, c, cell))
                   for i, c in enumerate(chroms)}
            sc = np.concatenate([R._scored(raw[c].astype(np.float64), bl, c) for c in chroms])
            m = float(sc.mean())
            prev = []
            for rho in RHOS:
                pred = {c: E.apply_blacklist(R.shrink(raw[c], m, rho).astype(np.float32), bl.get(c)) for c in chroms}
                P, T = E.align(pred, truth, chroms)
                r = E.score_reference(T, P, chroms, *ann, None)
                rw = {"track": track, "set": a.set, "chroms": a.tag, "assay": row["assay"], "assay_class": row["assay_class"],
                      "cell": cell, "run_type": row["run_type"], "form": name, "depth": dname, "tags": repr(pr.tags),
                      "rho": repr(rho), "shrink_mean": repr(m), **{k: repr(float(r[k])) for k in M8}}
                x = np.concatenate([P[c] for c in chroms]).astype(np.float64)
                y = np.concatenate([T[c] for c in chroms]).astype(np.float64)
                rw.update({k: repr(float(z)) for k, z in moments(x, y).items()})
                if rho == 1.0 and dname == depths[0][0] and name in ("model", "ridge", "blend_0.25", "qmap_blend_0.25"):
                    rendered[name] = x
                    rendered["_truth"] = y
                prev.append(rw)
            rows += prev
            log(f"{track} {name} {dname}: {time.time() - t0:.0f} s r {prev[0]['gwcorr']}")
    cols = ["track", "set", "chroms", "assay", "assay_class", "cell", "run_type", "form", "depth", "tags", "rho", "shrink_mean",
            *M8, "n", "mean_x", "mean_y", "var_x", "var_y", "cov_xy"]
    # diagnosis of the cores
    diag = {"track": track, "set": a.set, "chroms": chroms, "assay": row["assay"], "cell": cell, "d": d,
            "processing": {k: x for k, x in vars(proc).items()}, "n_bins": int(vm.size), "ridge_source": src}

    def desc(x):
        return {"mean": float(x.mean()), "top1_mean": top_mean(x), **{f"q{q}": float(np.quantile(x, q)) for q in QS},
                "max": float(x.max())}
    diag["core_model"] = desc(vm)
    srcs = {"ridge": vr, **{f"{k}ridge": x for k, x in var.items()}}
    edges = np.quantile(vm, BANDS)
    for k, x in srcs.items():
        if x is None:
            continue
        dd = desc(x)
        dd["r_log1p_with_model"] = float(np.corrcoef(np.log1p(vm), np.log1p(x))[0, 1])
        dd["bands_of_model_core"] = []
        for i in range(len(BANDS) - 1):
            mk = (vm >= edges[i]) & ((vm < edges[i + 1]) if i < len(BANDS) - 2 else (vm <= edges[i + 1]))
            dd["bands_of_model_core"].append({"band": f"{BANDS[i]}-{BANDS[i + 1]}", "mean_model": float(vm[mk].mean()),
                                              "mean_ridge": float(x[mk].mean())})
        diag[f"core_{k}"] = dd
    if "_truth" in rendered:
        y = rendered["_truth"]
        pk = y >= np.quantile(y, 0.98)
        diag["rendered"] = {}
        for k, x in rendered.items():
            if k == "_truth":
                continue
            diag["rendered"][k] = {
                "r_all": float(np.corrcoef(x, y)[0, 1]), "r_in_truth_top2pct": float(np.corrcoef(x[pk], y[pk])[0, 1]),
                "r_in_rest": float(np.corrcoef(x[~pk], y[~pk])[0, 1]),
                "mean_ratio_in_truth_top2pct": float(x[pk].mean() / y[pk].mean()),
                "mean_ratio_in_rest": float(x[~pk].mean() / y[~pk].mean()),
                "truth_mean_top2pct": float(y[pk].mean()), "truth_mean_rest": float(y[~pk].mean())}
    (odir / f"{track}.diag.json").write_text(json.dumps(diag, indent=1, default=str) + "\n")
    tmp = odir / f"{track}.tsv.tmp"
    with open(tmp, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", restval="")
        w.writeheader()
        w.writerows(rows)
    tmp.rename(odir / f"{track}.tsv")
    log(f"DONE {track}: {len(forms)} forms")
    return 0


def main():
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest="cmd", required=True)
    for name, fn in (("ridge", cmd_ridge), ("score", cmd_score)):
        p = sp.add_parser(name)
        p.add_argument("--set", choices=["train", "val"], required=True)
        p.add_argument("--task", type=int, required=True)
        p.add_argument("--chroms", default="chr1,chr8,chr21")
        p.add_argument("--tag", default="pilot")
        p.add_argument("--out", required=True)
        p.add_argument("--variant", choices=["base", "core", "matched"], default="base")
        p.add_argument("--forms", default="")
        p.add_argument("--drop", action="store_true")
        p.add_argument("--suffix", default="")
        p.add_argument("--nd", action="store_true")
        p.add_argument("--depth", choices=["recorded", "both", "capped"], default="recorded")
        p.set_defaults(fn=fn)
    a = ap.parse_args()
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
