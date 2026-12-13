"""t406 CF: target-covariate counterfactual on the sparse validation set (hypothesis h103).

Inputs are unchanged in every arm; only four columns of the target's C' (`c_out[:, t]`) change:
  A  original      the existing S1 prediction (counts/<track>.h5); `--arms A` re-predicts it (smoke)
  B  blind setup   run_type_pe, read_length, lab_id, platform_id set to the blind setup of the
                   target's assay class (BLIND_SETUP: the values every blind target of that class
                   had in Nibi array 29501961, covshift_targets.tsv), encoded by the run's own
                   CovariateEncoder (vocabulary ids, never typed by hand)
  C  clamped       B's four values through `clamp`: a numeric value clipped to the class training
                   [min, max]; a categorical id that no training row of the class has replaced by
                   the class's most frequent training id (ties: the smallest id)
Class training rows: in_eic == train of the tables, class = assay_class or contract.assay_class
(the covshift.py rule). Other covariates (depth, dedup, MAPQ, pipeline, antibody, donor) stay.

    predict  (kit venv; torch) python cf_predict.py predict --kit <kit> --run R --tables T
             --evalset E --index tracks_sparse.tsv --task-id i --out O [--arms B,C] [--chroms ..]
             -> O/<arm>/counts/<track>.h5 (mu, n; float16 as predict.py), O/echo/<track>.tsv
                (the c_out row each arm fed the model, first window), O/done/<track>.<arms>.json
    metrics  (D4 env; frozen scorer) python -m tools.t406.cf_predict metrics --index ...
             --task-id i --pred O [--arms A,B,C] [--chroms ..] --out M -> M/parts/<track>.json
    collect  (laptop) python tools/t406/cf_predict.py collect --parts M/parts --index ... --out D
             -> D/cf_per_target.tsv, D/cf_summary.tsv; last line the verdict

Metrics per target and arm, on the bins of chr1, chr8, chr21 that the scorer sees (blacklist
deleted, each chromosome cut to the shortest of truth, entry grid, mu and obs: decomposition.bins):
r_mu_obs = Pearson(mu, observed counts); gwcorr_sub = Pearson(entry conversion of mu, truth), the
conversion being conversion.convert (plug-in, entry covariates, observed control, mu + 1e-6).
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from pathlib import Path

import numpy as np

ARMS = ("A", "B", "C")
CHROMS = ("chr1", "chr8", "chr21")
#: c_out column -> measurements.tsv field (the four covariates the blind setup changes)
FIELDS = {"run_type_pe": "run_type", "read_length": "read_length", "lab_id": "lab",
          "platform_id": "platform"}
NUMERIC = ("run_type_pe", "read_length")
_SNYDER = {"run_type": "paired-ended", "read_length": "100", "lab": "Michael Snyder, Stanford",
           "platform": "OBI:0002049"}
#: blind target setup per class (covshift_targets.tsv, set blind, role target: one setup per class)
BLIND_SETUP = {"broad_histone": _SNYDER, "narrow_histone": _SNYDER, "accessibility_atac": _SNYDER,
               "accessibility_dnase": {"run_type": "paired-ended", "read_length": "76",
                                       "lab": "John Stamatoyannopoulos, UW",
                                       "platform": "OBI:0002049"}}
SUPPORT_R, SUPPORT_GW = 0.10, 0.08
TSV_COLS = ("track", "assay_class", "arm", "r_mu_obs", "gwcorr_sub", "n_bins",
            "entry_recomputed_vs_raw_max_abs")


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def _tools(kit=None):
    t = Path(kit) / "tools" if kit else Path(__file__).resolve().parents[1]
    if str(t) not in sys.path:
        sys.path.insert(0, str(t))


# ---------------------------------------------------------------------------- covariates (pure)
def row_class(row) -> str:
    from minicandi import contract as K
    return row.get("assay_class") or K.assay_class(row["assay"])


def class_train_stats(rows, encoder) -> dict:
    """class -> {numeric col: (min, max), categorical col: {id: n}} over in_eic == train rows."""
    from minicandi import contract as K
    out = {}
    for r in rows:
        if r.get("in_eic") != "train":
            continue
        v = dict(zip(K.META_COLUMNS, (float(x) for x in encoder.meta(r))))
        s = out.setdefault(row_class(r), {})
        for c in FIELDS:
            if c in NUMERIC:
                lo, hi = s.get(c, (v[c], v[c]))
                s[c] = (min(lo, v[c]), max(hi, v[c]))
            else:
                s.setdefault(c, {})
                s[c][int(v[c])] = s[c].get(int(v[c]), 0) + 1
    return out


def blind_values(row, encoder) -> dict:
    """{c_out column index: value} of arm B for one target row (the encoder's own encoding)."""
    from minicandi import contract as K
    setup = BLIND_SETUP[row_class(row)]
    v = encoder.c_out({**row, **setup})
    return {K.META_COLUMNS.index(c): float(v[K.META_COLUMNS.index(c)]) for c in FIELDS}


def clamp(values: dict, stats: dict) -> dict:
    """Arm C: numeric clipped to the class [min, max]; an unseen categorical id -> class mode."""
    from minicandi import contract as K
    out = {}
    for i, v in values.items():
        c = K.META_COLUMNS[i]
        if c in NUMERIC:
            lo, hi = stats[c]
            out[i] = float(min(max(v, lo), hi))
        else:
            seen = stats[c]
            out[i] = v if int(v) in seen else float(min(seen, key=lambda k: (-seen[k], k)))
    return out


def apply_override(batch: dict, t: int, values: dict | None) -> dict:
    """A shallow copy of `batch` whose c_out[:, t, i] = values[i]; nothing else changes."""
    if not values:
        return batch
    b = dict(batch)
    c = batch["c_out"].clone()
    for i, v in values.items():
        c[:, t, i] = v
    b["c_out"] = c
    return b


# ---------------------------------------------------------------------------- predict (kit venv)
def cf_class(kit=None):
    """Predictor subclass with `predict_arms` (the kit's predict.py, imported from `kit`)."""
    _tools(kit)
    from minicandi import contract as K
    from minicandi.predict import Predictor, PredictRefused, tiles

    class CFPredictor(Predictor):
        def predict_arms(self, job, chrom, arms: dict) -> tuple:
            """({arm: (n, mu)}, {arm: c_out row of the first window}) for one chromosome."""
            row = self.ds.rows[job["target"]]
            t = K.TRACK_INDEX[row["assay"]]
            if self._needs_predicted_control(row):
                raise PredictRefused(f"{job['target']}: needs a predicted control (not in CF)")
            nb = self.ds.n_bins[chrom]
            res = {a: (np.empty(nb), np.empty(nb)) for a in arms}
            echo = {}
            tl = tiles(nb, self.L, self.stride)
            for b0 in range(0, len(tl), self.bs):
                part = tl[b0:b0 + self.bs]
                with self._hidden_target(job):
                    batch = K.collate([self.ds.window(chrom, w, job["inputs"], [job["target"]])
                                       for w, _, _ in part])
                for a, vals in arms.items():
                    b = apply_override(batch, t, vals)
                    if a not in echo:
                        echo[a] = b["c_out"][0, t].tolist()
                    p = self._forward(b)
                    n, mu = res[a]
                    for i, (w, lo, hi) in enumerate(part):
                        n[lo:hi] = p["n"][i, lo - w:hi - w, t]
                        mu[lo:hi] = p["mu"][i, lo - w:hi - w, t]
            return res, echo

    return CFPredictor


def make_predictor(kit, run, tables, evalset, out, chroms):
    return cf_class(kit)(run, tables, evalset, split="val", out=out, device="cpu", chroms=chroms,
                         log=log)


def write_counts(path: Path, job, chrom, n, mu):
    """predict.py's _write_counts layout and precision (float16, clipped to 65504)."""
    import h5py
    path.parent.mkdir(parents=True, exist_ok=True)
    f16 = float(np.finfo(np.float16).max)
    with h5py.File(path, "a") as f:
        f.attrs.update({"measurement_id": job["target"], "eic_track": job["track"]})
        for name, arr in (("mu", mu), ("n", n)):
            g = f.require_group(name)
            if chrom in g:
                del g[chrom]
            g.create_dataset(chrom, data=np.clip(arr, 0.0, f16).astype(np.float16))


def index_row(index, task_id=None, track=None) -> dict:
    with open(index) as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t")
                if r["board"] == "validation" and r["scored"] == "1"]
    return rows[int(task_id)] if track is None else next(r for r in rows if r["track"] == track)


def cmd_predict(a):
    r = index_row(a.index, a.task_id)
    out, chroms, arms = Path(a.out), a.chroms.split(","), a.arms.split(",")
    done = out / "done" / f"{r['track']}.{''.join(arms)}.{'_'.join(chroms)}.json"
    if done.is_file():
        log(f"skip: {done} exists")
        return 0
    t0 = time.time()
    p = make_predictor(a.kit, a.run, a.tables, a.evalset, out, chroms)
    job = next(j for j in p.jobs if j["target"] == r["measurement_id"])
    row = p.ds.rows[job["target"]]
    stats = class_train_stats(p.ds.rows.values(), p.ds.encoder)[row_class(row)]
    bv = blind_values(row, p.ds.encoder)
    vals = {"A": None, "B": bv, "C": clamp(bv, stats)}
    arms_v = {x: vals[x] for x in arms}
    from minicandi import contract as K
    orig = [float(x) for x in p.ds.encoder.c_out(row)]
    log(f"{r['track']} ({row_class(row)}) original {dict(zip(K.META_COLUMNS, orig))}")
    for x in arms:
        log(f"{r['track']} arm {x} override {({K.META_COLUMNS[i]: v for i, v in (arms_v[x] or {}).items()})}")
    echo = {}
    for c in chroms:
        tc = time.time()
        res, e = p.predict_arms(job, c, arms_v)
        echo = echo or e
        for x, (n, mu) in res.items():
            write_counts(out / x / "counts" / f"{job['track']}.h5", job, c, n, mu)
        log(f"{r['track']} {c}: {p.ds.n_bins[c]} bins, {len(arms)} arms in {time.time() - tc:.1f} s")
    ed = out / "echo"
    ed.mkdir(parents=True, exist_ok=True)
    with open(ed / f"{job['track']}.tsv", "w") as fh:
        fh.write("track\tassay_class\tcovariate\toriginal\t" + "\t".join(f"fed_{x}" for x in arms) + "\n")
        for i, col in enumerate(K.META_COLUMNS):
            fh.write(f"{job['track']}\t{row_class(row)}\t{col}\t{orig[i]:g}\t"
                     + "\t".join(f"{echo[x][i]:g}" for x in arms) + "\n")
    done.parent.mkdir(parents=True, exist_ok=True)
    done.write_text(json.dumps({"track": job["track"], "seconds": time.time() - t0,
                                "chroms": chroms, "arms": arms}) + "\n")
    log(f"{r['track']} done in {time.time() - t0:.0f} s")
    return 0


# ---------------------------------------------------------------------------- metrics (D4 env)
def arm_metrics(mu, obs, sig, truth, bl, chroms) -> dict:
    """r_mu_obs and gwcorr_sub of one arm on the shared bins (decomposition.common_lengths/bins).
    mu, obs: {chrom: counts on the dataset grid}; sig: {chrom: signal on the raw grid}."""
    from tools.t406 import common as CM
    from tools.t406 import decomposition as D
    lens = D.common_lengths({"mu": mu, "obs": obs, "sig": sig}, truth, bl, chroms)
    y = D.bins(truth, {}, lens, chroms)
    return {"r_mu_obs": CM.pearson(D.bins(mu, bl, lens, chroms), D.bins(obs, bl, lens, chroms)),
            "gwcorr_sub": CM.pearson(D.bins(sig, bl, lens, chroms), y), "n_bins": int(y.shape[0])}


def cmd_metrics(a):
    from tools.t406 import common as CM
    from tools.t406 import conversion as CV
    r = index_row(a.index, a.task_id)
    tr, chroms, arms = r["track"], a.chroms.split(","), a.arms.split(",")
    SE, sfc = CV.frozen()
    cov_row = SE.read_cov(str(Path(r["pred_raw"]).parents[2] / "covariates.tsv"), tr)
    route = cov_row["route"]
    label = SE._control(cov_row["control"], "chr21")[1] if route == "chip" else None
    cov = CV.covariates(cov_row, label)
    raw = CM.load_signal(r["pred_raw"], chroms)
    truth = CM.load_truth(r["truth_cache"], tr)
    obs = CM.load_counts(r["obs_counts"], "mu", chroms)
    ctl = {c: SE._control(cov_row["control"], c)[0] for c in chroms} if route == "chip" else {}
    bl = CM.blacklist()
    parts = []
    for x in arms:
        src = r["pred_counts"] if x == "A" and not a.repredicted_a else \
            str(Path(a.pred) / x / "counts" / f"{tr}.h5")
        mu = CM.load_counts(src, "mu", chroms)
        sig = {c: CV.on_grid(CV.convert(mu[c] + CV.EPS, ctl.get(c), cov, route, sfc,
                                        SE.ROUTE_CLASS), raw[c].shape[0]) for c in chroms}
        diff = (max(float(np.max(np.abs(sig[c].astype(np.float64) - raw[c]))) for c in chroms)
                if x == "A" else None)
        m = arm_metrics(mu, obs, sig, truth, bl, chroms)
        rep = Path(a.pred) / "A" / "counts" / f"{tr}.h5"
        if x == "A" and src != str(rep) and rep.is_file():     # smoke: re-predicted A vs S1 file
            mu2 = CM.load_counts(str(rep), "mu", chroms)
            m["a_repro_max_abs"] = max(float(np.max(np.abs(mu[c] - mu2[c]))) for c in chroms)
            m["a_repro_r"] = CM.pearson(CM.flat(mu, chroms), CM.flat(mu2, chroms))
            log(f"{tr} A re-predicted vs S1: max abs {m['a_repro_max_abs']:.3g}, "
                f"r {m['a_repro_r']:.6f}")
        parts.append(dict(track=tr, assay_class=r["assay_class"], arm=x, source=src,
                          entry_recomputed_vs_raw_max_abs=diff, **m))
        log(f"{tr} arm {x}: r_mu_obs {m['r_mu_obs']:.4f} gwcorr_sub {m['gwcorr_sub']:.4f} "
            f"({m['n_bins']} bins)" + (f"; recomputed vs raw {diff:.2e}" if diff is not None else ""))
    out = Path(a.out) / "parts"
    out.mkdir(parents=True, exist_ok=True)
    tmp = out / f"{tr}.json.tmp"
    tmp.write_text(json.dumps(parts, indent=1))
    tmp.replace(out / f"{tr}.json")
    return 0


# ---------------------------------------------------------------------------- collect (laptop)
def verdict(s: dict) -> str:
    """The h103 rule. s[(metric, contrast)] = (median, lo, hi)."""
    br, bg, cg = s[("r_mu_obs", "B-A")], s[("gwcorr_sub", "B-A")], s[("gwcorr_sub", "C-A")]
    if br[0] <= -SUPPORT_R and bg[0] <= -SUPPORT_GW and bg[2] < 0 and cg[2] >= 0:
        return "supports"
    if bg[1] <= 0 <= bg[2]:
        return "refutes"
    return "partial"


def summarize(rows) -> tuple:
    """(summary rows, {(metric, contrast): (median, lo, hi)}) from per-target rows of all arms."""
    from tools.t406 import common as CM
    by = {}
    for r in rows:
        by.setdefault(r["track"], {})[r["arm"]] = r
    tracks = sorted(t for t, d in by.items() if all(x in d for x in ARMS))
    out, s = [], {}
    for m in ("r_mu_obs", "gwcorr_sub"):
        for x in ARMS:
            v = [float(by[t][x][m]) for t in tracks]
            out.append({"metric": m, "contrast": f"{x} median", "n": len(v),
                        "median": float(np.median(v)) if v else float("nan")})
        for x in ("B", "C"):
            d = np.array([float(by[t][x][m]) - float(by[t]["A"][m]) for t in tracks])
            med, lo, hi = CM.paired_bootstrap(d) if len(d) else (float("nan"),) * 3
            s[(m, f"{x}-A")] = (med, lo, hi)
            out.append({"metric": m, "contrast": f"{x}-A", "n": len(d), "median": med,
                        "lo95": lo, "hi95": hi, "n_negative": int(np.sum(d < 0))})
    return out, s


def _fmt(v):
    if v is None:
        return "NA"
    return f"{v:.6g}" if isinstance(v, float) else str(v)


def cmd_collect(a):
    rows = []
    for f in sorted(Path(a.parts).glob("*.json")):
        rows += json.loads(f.read_text())
    out = Path(a.out)
    with open(out / "cf_per_target.tsv", "w") as fh:
        fh.write("\t".join(TSV_COLS) + "\n")
        for r in sorted(rows, key=lambda r: (r["track"], r["arm"])):
            fh.write("\t".join(_fmt(r.get(c)) for c in TSV_COLS) + "\n")
    summ, s = summarize(rows)
    cols = ("metric", "contrast", "n", "median", "lo95", "hi95", "n_negative")
    with open(out / "cf_summary.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in summ:
            fh.write("\t".join(_fmt(r[c]) if c in r else "" for c in cols) + "\n")
    n = len({r["track"] for r in rows})
    if n < a.expected:
        print(f"INCOMPLETE {n} of {a.expected} targets")
        return 1
    bg = s[("gwcorr_sub", "B-A")]
    print(f"VERDICT {verdict(s)}: B-A gwcorr_sub {bg[0]:+.4f} [{bg[1]:+.4f}, {bg[2]:+.4f}], "
          f"B-A r_mu_obs {s[('r_mu_obs', 'B-A')][0]:+.4f}, C-A gwcorr_sub "
          f"{s[('gwcorr_sub', 'C-A')][0]:+.4f} [{s[('gwcorr_sub', 'C-A')][1]:+.4f}, "
          f"{s[('gwcorr_sub', 'C-A')][2]:+.4f}] (n {n})")
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("predict")
    for k in ("kit", "run", "tables", "evalset", "index", "out"):
        p.add_argument(f"--{k}", required=True)
    p.add_argument("--task-id", type=int, required=True)
    p.add_argument("--arms", default="B,C")
    p.add_argument("--chroms", default=",".join(CHROMS))
    p.set_defaults(fn=cmd_predict)
    p = sp.add_parser("metrics")
    for k in ("index", "pred", "out"):
        p.add_argument(f"--{k}", required=True)
    p.add_argument("--task-id", type=int, required=True)
    p.add_argument("--arms", default="A,B,C")
    p.add_argument("--chroms", default=",".join(CHROMS))
    p.add_argument("--repredicted-a", action="store_true",
                   help="read arm A from <pred>/A (the smoke) instead of the S1 prediction")
    p.set_defaults(fn=cmd_metrics)
    p = sp.add_parser("collect")
    p.add_argument("--parts", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--expected", type=int, default=43)
    p.set_defaults(fn=cmd_collect)
    a = ap.parse_args(argv)
    if a.cmd != "metrics":
        _tools(getattr(a, "kit", None))
    return a.fn(a)


if __name__ == "__main__":
    if __package__ in (None, ""):                 # run as a script: make `tools.t406` importable
        sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    sys.exit(main())
