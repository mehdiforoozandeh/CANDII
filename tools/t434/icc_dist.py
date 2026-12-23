"""ICC distribution arms of t434 (fork 13, chunk C14): two predictive distributions per bin, each
written as a new prediction store that the unchanged metric phase (`score.py --phase metrics`,
slurm/onion_eval/score.sh) scores. Plan interfaces I6, I7.

Arms (the store changes only the `item/<target>/leave_one_assay_out` requests, the requests the
headline imputation and calibration metrics read; pairs, control items and the other regime are
copied unchanged, as `tools/onion_eval/ensemble_store.py` treats its dispersion factors):

  calibrated_nb      (default; an adaptation) Max's calibrated mixture (`tools.t434.mm.calibrate`:
                     `fit`, `strata`, `counts_mean`): y ~ Poisson(c r u), r ~ G_k on RATIO_GRID,
                     k the stratum of u, u = mu / c the core-equivalent of the stored mean and
                     c = T d / G_BP the counts per unit core (plan I1b: TrackParams(T, read_length =
                     d - 25), kappa_offset 25). The scorer reads NB (n, mu) stores, so the mixture is
                     moment-matched to one NB per bin: mean m = c u' E_k[r], variance
                     V = m + (c u')^2 Var_k(r), u' = max(u, V_FLOOR); n = m^2 / (V - m).
                     The mixture's own PIT deviation and 90% coverage are reported beside it
                     (`write --diag`), outside the board.
  shrink_mu_keep_n   mu' = m + rho (mu - m), m the request's mean of mu over its bins, n kept; rho
                     per assay = the mean over calibration tracks of max(r, 0), r = Pearson(mu, y)
                     (the glossary's rho rule in count space).

Both are fitted on the calibration tracks: the eval set's `leave_one_assay_out` imputation targets
(validation libraries, held out from the train-only twin) on calibration regions, i.e. candidate
blocks in no `regions` and no `fit_regions` (`calibration_regions`, refused otherwise). An assay
with fewer than MIN_LIBRARIES tracks takes its group's fit (`calibrate.ASSAY_GROUP`).

    python -m tools.t434.icc_dist fit --run RUN --evalset EV --out DIR [--n-regions 32]
        [--region-seed 434] [--infer-batch 8]                       -> DIR/fits.json
    python -m tools.t434.icc_dist write --member STORE --fits fits.json --arm ARM --out NEW
        [--diag DIAG.json --run RUN --evalset EV]                   -> NEW (a store), ICC_DIST.json
    python -m tools.t434.icc_dist report --scores S.json [...] --base B.json [...] --out DIR
                                                                    -> DIR/ICC_DIST.md, ARM.tsv
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import sys
import time
from pathlib import Path

import numpy as np

_TOOLS = Path(__file__).resolve().parents[1]
if str(_TOOLS) not in sys.path:
    sys.path.insert(0, str(_TOOLS))

from tools.t434.mm import calibrate as Cal  # noqa: E402
from tools.t434.mm._mmlib import M  # noqa: E402
from tools.t434.mm.params import TrackParams  # noqa: E402

ARMS = ("calibrated_nb", "shrink_mu_keep_n")
DEFAULT = "calibrated_nb"
FIT_REGIME = "leave_one_assay_out"
G_BP = 2.7e9                 # plan I1: the core's genome length
KAPPA = 25.0                 # plan I1b: L + kappa_offset = d
N_MAX = 1e30                 # n of a bin with no excess variance (ensemble_store.N_MAX)
PIT_GRID = np.linspace(0.0, 1.0, 21)
DONE = "ICC_DIST.json"
#: the 15 board metrics (cruxvault/results/t408/summarize.py) and their direction
METRICS = {
    "specific_variance_recovered_above_noise": "up", "r_spec": "up", "count_crps": "down",
    "count_crps_oracle_scaled": "down", "count_crps_scale_error": "down",
    "count_crps_skill_vs_position_average": "up",
    "correction_gap_closed_vs_depth_only_never_trained": "up", "correction_crps_model": "down",
    "correction_crps_model_oracle_scaled": "down", "correction_crps_model_scale_error": "down",
    "subset_pairs_gap_closed": "up", "depth_law_abs_log2_error_never_trained": "down",
    "pit_deviation_pooled": "down", "pit_deviation_worst_stratum": "down",
    "predicted_over_replicate_variance": "ge1"}
PRIMARY, GUARD = "pit_deviation_pooled", "count_crps"


# ------------------------------------------------------------------------------------ formulas

def counts_per_core(T: float, d: float) -> float:
    """c = T d / G_BP, the mean count of one unit of core (plan I1, I1b)."""
    return float(T) * float(d) / G_BP


def track_params(target: str, assay: str, T: float, d: float) -> TrackParams:
    """Max's TrackParams of one of our tracks (plan I1b): read_length = d - 25, kappa_offset 25."""
    return TrackParams(track_id=target, assay=assay, T=float(T), read_length=float(d) - KAPPA,
                       dedup_rule="none", sval_rule="chip")   # sval_rule: unused in counts


def mixture_moments(base, Gk, grid=M.RATIO_GRID):
    """(mean, variance) of y ~ Poisson(base r), r ~ Gk on grid; base [N], Gk [N, J]."""
    base = np.asarray(base, np.float64)
    Gk = np.asarray(Gk, np.float64)
    g = np.asarray(grid, np.float64)
    er, er2 = Gk @ g, Gk @ (g * g)
    mean = base * er
    return mean, mean + base * base * np.maximum(er2 - er * er, 0.0)


def nb_size(mean, var):
    """NB size with the given mean and variance; N_MAX when var <= mean (no excess)."""
    mean = np.asarray(mean, np.float64)
    ex = np.asarray(var, np.float64) - mean
    with np.errstate(divide="ignore", invalid="ignore"):
        n = np.where(ex > 0, mean * mean / np.where(ex > 0, ex, 1.0), N_MAX)
    return np.minimum(n, N_MAX)


def calibrated_nb(mu, c: float, fitres: dict, p: TrackParams):
    """(n, mu) of the NB moment-matched to the calibrated mixture of the stored mean mu."""
    u = np.asarray(mu, np.float64) / c
    k = Cal.strata(fitres, u)
    G = np.asarray(fitres["G"])
    grid = np.asarray(fitres["grid"])
    mean = Cal.counts_mean(u, k, G, p, grid=grid, dedup=False, kappa_offset=KAPPA)
    _, var = mixture_moments(c * np.maximum(u, M.V_FLOOR), G[k], grid)
    var = np.maximum(var, mean)        # the two means are one formula; guard rounding
    return nb_size(mean, var), mean


def shrink_keep_n(n, mu, rho: float):
    """(n, m + rho (mu - m)), m the mean of mu over the finite bins."""
    mu = np.asarray(mu, np.float64)
    m = float(np.nanmean(mu))
    return np.asarray(n, np.float64), m + float(rho) * (mu - m)


def pit_dev_from_cdf(F_lo, F_hi, grid=PIT_GRID) -> float:
    """Mean |F_bar(u) - u| of the non-randomized PIT curve (candi.metrics.calibration_pit_curve),
    from F(y - 1) and F(y) per bin."""
    F_lo = np.asarray(F_lo, np.float64)
    den = np.maximum(np.asarray(F_hi, np.float64) - F_lo, 1e-12)
    fbar = np.array([np.mean(np.clip((u - F_lo) / den, 0.0, 1.0)) for u in grid])
    return float(np.mean(np.abs(fbar - grid)))


def nb_cdfs(n, mu, y):
    from scipy.stats import nbinom
    n = np.asarray(n, np.float64)
    mu = np.asarray(mu, np.float64)
    y = np.asarray(y, np.float64)
    p = np.clip(n / (n + mu), 1e-9, 1 - 1e-9)
    hi = nbinom.cdf(y, n, p)
    lo = np.where(y > 0, nbinom.cdf(y - 1.0, n, p), 0.0)
    return lo, hi


def mixture_cdfs(y, u, k, G, c, grid=M.RATIO_GRID):
    y = np.asarray(y, np.float64)
    base = c * np.maximum(np.asarray(u, np.float64), M.V_FLOOR)
    Gk = np.asarray(G)[k]
    return M._mix_cdf(y - 1, base, Gk, np.asarray(grid)), M._mix_cdf(y, base, Gk, np.asarray(grid))


def pearson(x, y) -> float:
    x = np.asarray(x, np.float64)
    y = np.asarray(y, np.float64)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok] - x[ok].mean(), y[ok] - y[ok].mean()
    d = np.sqrt((x * x).sum() * (y * y).sum())
    return float((x * y).sum() / d) if d > 0 else 0.0


# ------------------------------------------------------------------------------------ regions

def check_disjoint(cal_regions, ev: dict) -> None:
    """Refuse a calibration region that is a scored region or a fit region of the eval set."""
    used = {(c, int(s)) for c, s in list(ev["regions"]) + list(ev.get("fit_regions", []))}
    bad = [(c, int(s)) for c, s in cal_regions if (c, int(s)) in used]
    if bad:
        raise ValueError(f"{len(bad)} calibration regions are scored or fit regions: {bad[:3]}")


def calibration_regions(ev: dict, tables: Path, n: int, seed: int) -> list:
    """`n` candidate blocks in no `regions` / `fit_regions` of `ev` (ensemble_store's rule)."""
    from onion_eval import ensemble_store as ES
    regs = ES.calibration_regions(ev, Path(tables), [], n, seed)
    check_disjoint(regs, ev)
    return regs


def calibration_evalset(ev: dict, regions, evalset_path=None) -> dict:
    """The eval set with its regions replaced by the calibration regions (no pairs, no strata), as
    ensemble_store.fit builds it. The fit reads only these regions' windows."""
    check_disjoint(regions, ev)
    cal = dict(ev)
    cal.update({"regions": [list(x) for x in regions], "pair_regions": [0], "strata": [],
                "calibration_of": {
                    "evalset": str(evalset_path) if evalset_path else None,
                    "evalset_sha256": _sha(evalset_path) if evalset_path else None}})
    cal.pop("pair_regions_p", None)
    return cal


# ------------------------------------------------------------------------------------ fit

def _jsonable_fit(f: dict, source: str) -> dict:
    return {"edges": [float(x) for x in f["edges"]], "G": np.asarray(f["G"]).tolist(),
            "grid": [float(x) for x in f["grid"]], "scale": f["scale"],
            "n_libraries": int(f["n_libraries"]), "enough": bool(f["enough"]), "source": source}


def load_fit(d: dict) -> dict:
    return {"edges": np.asarray(d["edges"], np.float64), "G": np.asarray(d["G"], np.float64),
            "grid": np.asarray(d["grid"], np.float64), "scale": d["scale"]}


def fit_tracks(tracks: list, min_libraries: int = Cal.MIN_LIBRARIES) -> dict:
    """Mixture and rho per assay from calibration tracks: dicts with target, assay, y, mu, c, T,
    d (arrays of calibration bins). An assay with fewer than `min_libraries` tracks takes its
    group's fit (calibrate.choose; rho by the same rule)."""
    by_assay, by_group = {}, {}
    for t in tracks:
        by_assay.setdefault(t["assay"], []).append(t)
        by_group.setdefault(Cal.group_of(t["assay"]), []).append(t)

    def cal_in(ts):
        return [{"y": np.asarray(t["y"]), "vhat": np.asarray(t["mu"], np.float64) / t["c"],
                 "T": t["T"], "L": t["d"] - KAPPA, "library": t["target"]} for t in ts]
    fa = {a: Cal.fit(cal_in(ts), min_libraries=min_libraries, kappa_offset=KAPPA)
          for a, ts in by_assay.items()}
    fg = {g: Cal.fit(cal_in(ts), min_libraries=min_libraries, kappa_offset=KAPPA)
          for g, ts in by_group.items()}
    r = {t["target"]: pearson(t["mu"], t["y"]) for t in tracks}
    mixture, rho = {}, {}
    for a, ts in by_assay.items():
        own = len({t["target"] for t in ts}) >= min_libraries
        f = Cal.choose(a, fa, fg)
        mixture[a] = _jsonable_fit(f, "assay" if f is fa.get(a) else "group:" + Cal.group_of(a))
        src = ts if own else by_group[Cal.group_of(a)]
        rho[a] = {"rho": float(np.mean([max(r[t["target"]], 0.0) for t in src])),
                  "n_tracks": len(src), "source": "assay" if own else "group:" + Cal.group_of(a)}
    return {"mixture": mixture, "rho": rho, "r_per_target": r,
            "targets": {t["target"]: {"assay": t["assay"], "c": float(t["c"]), "T": float(t["T"]),
                                      "d": float(t["d"]), "active_dedup": bool(t.get("active"))}
                        for t in tracks}}


def apply_arm(arm: str, fits: dict, target: str, n, mu):
    """(n, mu) of one item under an arm."""
    tg = fits["targets"][target]
    if arm == "calibrated_nb":
        return calibrated_nb(mu, tg["c"], load_fit(fits["mixture"][tg["assay"]]),
                             track_params(target, tg["assay"], tg["T"], tg["d"]))
    if arm == "shrink_mu_keep_n":
        return shrink_keep_n(n, mu, fits["rho"][tg["assay"]]["rho"])
    raise ValueError(f"unknown arm {arm!r}")


def in_sample(tracks: list, fits: dict, max_bins: int = 300000) -> dict:
    """Pooled PIT deviation per assay on the calibration bins (in sample): the model's NB, both arms."""
    out = {}
    by = {}
    for t in tracks:
        by.setdefault(t["assay"], []).append(t)
    for a, ts in sorted(by.items()):
        rows = {"model": [], **{arm: [] for arm in ARMS}}
        for t in ts:
            y = np.asarray(t["y"], np.float64)
            for name, (n, mu) in [("model", (t["n"], t["mu"]))] + [
                    (arm, apply_arm(arm, fits, t["target"], t["n"], t["mu"])) for arm in ARMS]:
                rows[name].append((np.asarray(n, np.float64), np.asarray(mu, np.float64), y))
        res = {}
        for name, parts in rows.items():
            n, mu, y = (np.concatenate([p[i] for p in parts]) for i in range(3))
            ok = np.flatnonzero(np.isfinite(n) & np.isfinite(mu) & np.isfinite(y))
            if ok.size > max_bins:
                ok = np.sort(np.random.default_rng(0).choice(ok, max_bins, replace=False))
            res[name] = pit_dev_from_cdf(*nb_cdfs(n[ok], mu[ok], y[ok]))
        out[a] = res
    return out


def _sha(p) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def fit_cli(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="icc_dist fit")
    ap.add_argument("--run", required=True)
    ap.add_argument("--evalset", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--n-regions", type=int, default=32)
    ap.add_argument("--region-seed", type=int, default=434)
    ap.add_argument("--infer-batch", type=int, default=8)
    a = ap.parse_args(argv)
    import torch
    from minicandi.contract import META_COLUMNS
    from minicandi.registry import load_run
    from onion_eval import score as S
    S.set_threads()
    S.tf32_off()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    if (out / "fits.json").is_file():
        print(f"fit: skip, {out / 'fits.json'} exists")
        return 0
    t0 = time.time()
    ev = json.loads(Path(a.evalset).read_text())
    regions = calibration_regions(ev, Path(ev["tables_dir"]), a.n_regions, a.region_seed)
    cal_path = out / "calibration_evalset.json"
    cal_path.write_text(json.dumps(calibration_evalset(ev, regions, a.evalset), indent=1) + "\n")
    model, cfg = load_run(a.run)
    model.eval()
    if not hasattr(model, "track_params"):
        raise SystemExit("refused: the run is not a measurement-model head (no track_params)")
    sc = S.Scorer(str(cal_path), main="model", model=model, config=cfg, device="cpu",
                  run_tables_sha256=S.run_tables_sha256(a.run), log=print, n_boot=0)
    imp, _, _, _ = sc.jobs(drop_defective=False)
    items = [j for j in imp if j["regime"] == FIT_REGIME]
    col = META_COLUMNS.index("log2_depth")
    print(f"fit: {len(items)} items, {len(regions)} calibration regions", flush=True)
    tracks = []
    for ji, job in enumerate(items):
        t = sc.C.TRACK_INDEX[sc._row(job["target"])["assay"]]
        ys, ns, mus, par = [], [], [], None
        for ri, tiles in sc._tiles(sc.regions):
            sc._set_region(*sc.regions[ri])
            for b0 in range(0, len(tiles), a.infer_batch):
                batch = sc.C.collate([sc.ds.window(c, s, job["inputs"], [job["target"]])
                                      for c, s in tiles[b0:b0 + a.infer_batch]])
                with torch.no_grad():
                    o = model(batch)
                    if par is None:
                        d, act, _ = model.track_params(batch, "cpu")
                        T = float(2.0 ** batch["c_out"][0, t, col].double())
                        par = (T, float(d[0, t]), bool(act[0, t]))
                ys.append(batch["y_counts"][:, :, t].numpy().reshape(-1).astype(np.float64))
                ns.append(o["n"][:, :, t].double().numpy().reshape(-1))
                mus.append(o["mu"][:, :, t].double().numpy().reshape(-1))
        T, d, act = par
        tracks.append({"target": job["target"], "assay": job["assay"], "T": T, "d": d,
                       "active": act, "c": counts_per_core(T, d), "y": np.concatenate(ys),
                       "n": np.concatenate(ns), "mu": np.concatenate(mus)})
        print(f"fit: item {ji + 1}/{len(items)} {job['target']} ({time.time() - t0:.0f} s)",
              flush=True)
    t_fwd = time.time() - t0
    fits = fit_tracks(tracks)
    fits["in_sample_pit_deviation"] = in_sample(tracks, fits)
    fits.update({"run": str(Path(a.run).resolve()), "evalset": str(Path(a.evalset).resolve()),
                 "evalset_sha256": _sha(a.evalset), "regime": FIT_REGIME,
                 "calibration_regions": [list(x) for x in regions], "region_seed": a.region_seed,
                 "n_bins_per_track": int(len(tracks[0]["y"])) if tracks else 0,
                 "seconds": {"forward": round(t_fwd, 1), "total": round(time.time() - t0, 1)}})
    tmp = out / ".fits.json.part"
    tmp.write_text(json.dumps(fits, indent=1) + "\n")
    os.replace(tmp, out / "fits.json")
    print(f"fit: wrote {out / 'fits.json'} ({time.time() - t0:.0f} s)")
    return 0


# ------------------------------------------------------------------------------------ write

def item_target(key: str):
    """The target of an `item/<target>/leave_one_assay_out` key, else None."""
    p = key.split("/")
    return p[1] if p[0] == "item" and len(p) == 3 and p[2] == FIT_REGIME else None


def write_store(member, fits_path, arm: str, out, log=print) -> dict:
    """A new store: the member's requests, the FIT_REGIME items under `arm`, every other request
    hard-linked (else copied) unchanged. Skips when ICC_DIST.json exists; refuses a non-empty out."""
    from onion_eval import ensemble_store as ES
    from onion_eval import predict_store as P
    if arm not in ARMS:
        raise ValueError(f"arm must be one of {ARMS}")
    member, out = Path(member), Path(out)
    if (out / DONE).is_file():
        log(f"write: skip, {out / DONE} exists")
        return json.loads((out / DONE).read_text())
    if out.exists() and any(out.iterdir()):
        raise ValueError(f"{out}: exists and is not a finished store")
    fits = json.loads(Path(fits_path).read_text())
    head = ES._member_head(member)
    files = sorted(p.name for p in member.glob("*.npz"))
    if len(files) != int(head["n_requests_total"]):
        raise ValueError(f"{member}: {len(files)} request files, STORE.json lists "
                         f"{head['n_requests_total']}")
    out.mkdir(parents=True, exist_ok=True)
    head = dict(head)
    head["n_shards"] = 1
    head["icc_dist"] = {"arm": arm, "member": str(member.resolve()),
                        "fits": str(Path(fits_path).resolve()), "fits_sha256": _sha(fits_path),
                        "applies_to": f"item/<target>/{FIT_REGIME}"}
    (out / "STORE.json").write_text(json.dumps(head, indent=1, sort_keys=True) + "\n")
    n_arm = n_link = 0
    t0 = time.time()
    for f in files:
        with np.load(member / f) as z:
            key = str(z["key"])
            tgt = item_target(key)
            if tgt is None:
                arrs = None
            else:
                if tgt not in fits["targets"]:
                    raise ValueError(f"{key}: no calibration track for {tgt} in {fits_path}")
                arrs = {x: z[x] for x in z.files}
        if arrs is None:
            try:
                os.link(member / f, out / f)
            except OSError:
                shutil.copyfile(member / f, out / f)
            n_link += 1
            continue
        n, mu = apply_arm(arm, fits, tgt, arrs["n"].astype(np.float64),
                          arrs["mu"].astype(np.float64))
        res = {"n": np.minimum(n, np.finfo(np.float32).max).astype(np.float32),
               "mu": mu.astype(np.float32)}
        if "ctl_mu" in arrs:
            res["ctl_mu"] = arrs["ctl_mu"]
        P._atomic_write(out / f, lambda fh: np.savez(fh, key=np.array(key), **res))
        n_arm += 1
    if n_arm == 0:
        raise ValueError("no request is a FIT_REGIME item")
    g = member / P.GUARDRAIL_FILE
    if g.is_file():
        shutil.copyfile(g, out / P.GUARDRAIL_FILE)
    ident = {k: head.get(k) for k in P.IDENTITY_KEYS + P.SETTING_KEYS}
    P._write_json(out / "PREDICTED_0of1.json",
                  {**ident, "n_requests": len(files),
                   **({P.CKPT_KEY: head[P.CKPT_KEY]} if head.get(P.CKPT_KEY) else {})})
    info = {"store": str(out.resolve()), **head["icc_dist"], "n_requests": len(files),
            "n_requests_changed": n_arm, "n_requests_linked": n_link,
            "seconds": round(time.time() - t0, 1),
            "utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    P._write_json(out / DONE, info)
    log(f"write: {arm}: {n_arm} items changed, {n_link} requests linked -> {out}")
    return info


def diag(member, fits_path, run, evalset, out_json, infer_batch: int = 8, n_regions: int = 32,
         log=print) -> dict:
    """Beside the board (plan C14): on the scored regions of the FIT_REGIME items, the calibrated
    mixture's own PIT deviation (non-randomized curve) and 90% coverage (randomized PIT,
    calibrate.coverage), with the same numbers for its moment-matched NB and the model's NB.
    Pooled per assay, then the macro over assays, on `n_regions` scored regions drawn with
    default_rng(434) (the mixture CDF costs one Poisson CDF per grid value and bin). Reads truth
    to score, never to fit."""
    from minicandi.registry import load_run
    from onion_eval import predict_store as P
    from onion_eval import score as S
    fits = json.loads(Path(fits_path).read_text())
    model, cfg = load_run(run)
    sc = S.Scorer(str(evalset), main="model", model=model, config=cfg, device="cpu",
                  run_tables_sha256=S.run_tables_sha256(run), log=log, n_boot=0)
    store = Path(member)
    imp, _, _, _ = sc.jobs()
    items = [j for j in imp if j["regime"] == FIT_REGIME]
    rng = np.random.default_rng(434)
    nr = len(sc.regions)
    allr = sorted(rng.choice(nr, size=min(n_regions, nr), replace=False).tolist())
    rb = int(sc.rb)
    acc = {}
    for job in items:
        tgt = job["target"]
        t = sc.C.TRACK_INDEX[sc._row(tgt)["assay"]]
        with np.load(store / P.key_file(f"item/{tgt}/{FIT_REGIME}")) as z:
            n0 = z["n"].astype(np.float64)[allr].reshape(-1)
            mu0 = z["mu"].astype(np.float64)[allr].reshape(-1)
        ys = []
        for tl in P._batches(sc, allr, infer_batch):
            wins = []
            for ri, c, s in tl:
                sc._set_region(*sc.regions[ri])
                wins.append(sc.ds.window(c, s, job["inputs"], [tgt]))
            ys.append(sc.C.collate(wins)["y_counts"][:, :, t].numpy().reshape(-1))
        y = np.concatenate(ys).astype(np.float64)
        tg = fits["targets"][tgt]
        fr = load_fit(fits["mixture"][tg["assay"]])
        u = mu0 / tg["c"]
        k = Cal.strata(fr, u)
        ok = np.isfinite(y) & np.isfinite(mu0) & np.isfinite(n0)
        p = track_params(tgt, tg["assay"], tg["T"], tg["d"])
        pit = Cal.counts_pit(y[ok], u[ok], k[ok], fr["G"], p, rng, grid=fr["grid"], dedup=False,
                             kappa_offset=KAPPA)
        mlo, mhi = mixture_cdfs(y[ok], u[ok], k[ok], fr["G"], tg["c"], fr["grid"])
        nm, mm = calibrated_nb(mu0[ok], tg["c"], fr, p)
        a = acc.setdefault(tg["assay"], {x: [] for x in ("mlo", "mhi", "pit", "n", "mu", "n0",
                                                          "mu0", "y")})
        for x, v in (("mlo", mlo), ("mhi", mhi), ("pit", pit), ("n", nm), ("mu", mm),
                     ("n0", n0[ok]), ("mu0", mu0[ok]), ("y", y[ok])):
            a[x].append(v)
        log(f"diag: {tgt} {ok.sum()} bins")
    per = {}
    for assay, a in sorted(acc.items()):
        c = {x: np.concatenate(v) for x, v in a.items()}
        nb_lo, nb_hi = nb_cdfs(c["n"], c["mu"], c["y"])
        m_lo, m_hi = nb_cdfs(c["n0"], c["mu0"], c["y"])
        per[assay] = {
            "mixture_pit_deviation": pit_dev_from_cdf(c["mlo"], c["mhi"]),
            "mixture_coverage90": Cal.coverage(c["pit"], 0.9),
            "calibrated_nb_pit_deviation": pit_dev_from_cdf(nb_lo, nb_hi),
            "calibrated_nb_coverage90": Cal.coverage(nb_lo + rng.random(len(nb_lo)) * (nb_hi - nb_lo)),
            "model_nb_pit_deviation": pit_dev_from_cdf(m_lo, m_hi),
            "model_nb_coverage90": Cal.coverage(m_lo + rng.random(len(m_lo)) * (m_hi - m_lo)),
            "n_bins": int(len(c["y"]))}
    keys = [k for k in next(iter(per.values())) if k != "n_bins"] if per else []
    doc = {"macro_over_assays": {k: float(np.mean([v[k] for v in per.values()])) for k in keys},
           "per_assay": per, "n_items": len(items), "store": str(store.resolve()),
           "scored_regions_used": allr, "region_bins": rb,
           "fits": str(Path(fits_path).resolve()),
           "note": "all finite bins of the scored regions; the scorer's own masks are not applied"}
    Path(out_json).parent.mkdir(parents=True, exist_ok=True)
    Path(out_json).write_text(json.dumps(doc, indent=1) + "\n")
    return doc


def write_cli(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="icc_dist write")
    ap.add_argument("--member", required=True)
    ap.add_argument("--fits", required=True)
    ap.add_argument("--arm", required=True, choices=ARMS)
    ap.add_argument("--out", required=True)
    ap.add_argument("--diag", default=None, help="also write the mixture diagnostics here")
    ap.add_argument("--run", default=None)
    ap.add_argument("--evalset", default=None)
    a = ap.parse_args(argv)
    try:
        write_store(a.member, a.fits, a.arm, a.out)
    except ValueError as e:
        print(f"refused: {e}", file=sys.stderr)
        return 2
    if a.diag and not Path(a.diag).is_file():
        if not (a.run and a.evalset):
            print("refused: --diag needs --run and --evalset", file=sys.stderr)
            return 2
        from onion_eval import score as S
        S.set_threads()
        diag(a.member, a.fits, a.run, a.evalset, a.diag)
    return 0


# ------------------------------------------------------------------------------------ report

def macro(d: dict, k: str) -> float:
    """The scorer's macro of metric k (summarize.py's rule)."""
    if k == "correction_crps_model_scale_error":
        return macro(d, "correction_crps_model") - macro(d, "correction_crps_model_oracle_scaled")
    v = d[k]
    if isinstance(v, dict) and "counts_log1p" in v:
        v = v["counts_log1p"]
    return float(v["macro"])


def _sd(x) -> float:
    return float(np.std(x, ddof=1)) if len(x) > 1 else float("nan")


def verdict(arm_vals, def_vals, base_vals, direction: str) -> tuple:
    """(gap of seed means, noise SD, counts) under I7: a gap counts when |gap| > 2 x the larger
    seed SD; a one-seed side takes the base's seed SD. gap > 0 means the arm is better."""
    sds = [s for s in (_sd(arm_vals), _sd(def_vals)) if np.isfinite(s)]
    sd = max(sds) if sds else _sd(base_vals)
    gap = float(np.mean(arm_vals) - np.mean(def_vals))
    if direction == "down":
        gap = -gap
    return gap, sd, bool(np.isfinite(sd) and abs(gap) > 2 * sd)


def report(scores: list, base: list, out) -> dict:
    """ARM.tsv (plan I7 columns) and ICC_DIST.md from score files named <...>_<arm>.json."""
    out = Path(out)
    by = {arm: [] for arm in ARMS}
    for p in scores:
        arm = next((x for x in ARMS if Path(p).stem.endswith(x)), None)
        if arm is None:
            raise ValueError(f"{p}: name ends in no arm of {ARMS}")
        by[arm].append(json.loads(Path(p).read_text()))
    bs = [json.loads(Path(p).read_text()) for p in base]
    hashes = {d.get("evalset_sha256") for d in bs + by[ARMS[0]] + by[ARMS[1]]}
    if len(hashes) > 1:
        raise ValueError(f"mixed eval sets: {hashes}")
    rows, lines = [], []
    arm = ARMS[1]
    for k, direction in METRICS.items():
        dv = [macro(d, k) for d in by[DEFAULT]]
        av = [macro(d, k) for d in by[arm]]
        bv = [macro(d, k) for d in bs]
        if not dv or not av:
            continue
        gap, sd, counts = verdict(av, dv, bv, "down" if direction == "down" else "up")
        rows.append({"metric": k, "default": float(np.mean(dv)), "arm": float(np.mean(av)),
                     "base": float(np.mean(bv)) if bv else float("nan"), "gap": gap, "sd": sd,
                     "counts": counts, "n_seeds": f"{len(dv)}/{len(av)}"})
    prim = next((r for r in rows if r["metric"] == PRIMARY), None)
    guard = next((r for r in rows if r["metric"] == GUARD), None)
    v = "keep"
    if prim and guard and prim["counts"] and prim["gap"] > 0 and not (guard["counts"]
                                                                      and guard["gap"] < 0):
        v = "replace"
    more = bool(prim and np.isfinite(prim["sd"]) and abs(prim["gap"]) > prim["sd"])
    n_t = by[DEFAULT][0].get("n_targets") if by[DEFAULT] else ""
    cols = ["fork", "arm", "set", "n_targets", "metric", "value", "lo", "hi", "delta_vs_default",
            "delta_lo", "delta_hi", "verdict"]
    out.mkdir(parents=True, exist_ok=True)
    with open(out / "ARM.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            lo, hi = r["gap"] - 2 * r["sd"], r["gap"] + 2 * r["sd"]
            fh.write("\t".join(map(str, ["13", arm, "icc.p256_same_view", n_t, r["metric"],
                                         f"{r['arm']:.6g}", "", "", f"{r['gap']:.6g}",
                                         f"{lo:.6g}", f"{hi:.6g}",
                                         v if r["metric"] == PRIMARY else ""])) + "\n")
    lines = ["# t434 fork 13: ICC distribution arms", "",
             f"Default `{DEFAULT}`, arm `{arm}`; seeds default/arm per row. Gap: arm minus "
             "default, signed so that > 0 is better; SD: the larger seed SD, or the base's seed "
             "SD for a one-seed side (I7). Base: the untransformed model (C9).", "",
             "| metric | base | default | arm | gap | SD | counts | seeds |", "|---|---|---|---|---|---|---|---|"]
    for r in rows:
        lines.append(f"| {r['metric']} | {r['base']:.4g} | {r['default']:.4g} | {r['arm']:.4g} | "
                     f"{r['gap']:.3g} | {r['sd']:.3g} | {'yes' if r['counts'] else 'no'} | "
                     f"{r['n_seeds']} |")
    lines += ["", f"Verdict on `{PRIMARY}` with guard `{GUARD}`: **{v}**. Seeds 1 and 2 "
              f"warranted (seed-0 gap above the base's seed SD): {'yes' if more else 'no'}."]
    (out / "ICC_DIST.md").write_text("\n".join(lines) + "\n")
    return {"verdict": v, "more_seeds": more, "rows": rows}


def report_cli(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="icc_dist report")
    ap.add_argument("--scores", nargs="+", required=True)
    ap.add_argument("--base", nargs="*", default=[])
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    r = report(a.scores, a.base, a.out)
    print(f"report: verdict {r['verdict']}; more seeds {r['more_seeds']}")
    return 0


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    fn = {"fit": fit_cli, "write": write_cli, "report": report_cli}.get(cmd)
    if fn is None:
        print(__doc__)
        sys.exit(2)
    sys.exit(fn(sys.argv[2:]))
