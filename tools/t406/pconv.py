"""t406 F3: the count -> -log10 p conversion of the fair protocol, taken apart (validation only).

Every variant is one call of the frozen conversion (`onion_eval.signal_from_counts.signal_track`,
plug-in, extended counting, read through `conversion.frozen`) on a (treatment, control, covariates)
triple, scored on the scorer's bins against the validation truth. Sources per target:

  obsT   the target's observed counts (store counts.h5; the floor's treatment)
  obsC   the observed control of the target experiment (store counts.h5)
  predT  the fair-protocol predicted NB mean (FP pred/counts, class-typical C', 50 M)
  predC  the fair-protocol predicted control (FP pred/control, the control channel at the target's C')
  avgC   the class-average observed control: the mean over the EIC training ChIP-seq controls of the
         per-control counts x (50 M / depth) x (AVG_EXT / extsize), the target's own cell left out
         (`avgctl` builds it)
  mixC   (predC x AVG_EXT / fair control_extsize + avgC) / 2, at extension AVG_EXT

Variants (`ladder`): the four rungs obsT|predT x obsC|predC, each with the covariates of its own
pieces (observed: the experiment's own depth and extsize; predicted: 50 M and the class extsize);
predT with no control (MACS2 without control: lambda = max(lambda_bg, llocal mean of the treatment));
obsT scaled to 50 M with obsC (the floor at the fair depth); predT with avgC and with mixC; and a
depth grid: predT and predC both scaled by D / 50 M and converted at depth D, for D in DEPTHS and the
experiment's own depth, at the class extsize and at the experiment's own extsize. The scaled grid
assumes the model's mean is proportional to the depth it is asked at; `pconv_infer` measures that on
chr21 by re-inference.

Measures per variant, streamed over chromosomes on the scorer's bins (blacklist deleted, cut to the
truth): gwcorr (Pearson), mse, nmse = mse / var(truth), mse1obs (mse on the truth's top 1 % bins, the
frozen scorer's threshold rule), top1_ratio (mean prediction / mean truth on those bins), s = sd(x) /
sd(y), mean_x, mean_y. Checks per target: the fair rung against the stored fair raw track (max abs)
and the full-array frozen measures of that track (second method for the streamed measures); the
observed rung against the floor raw track.

Control quality (`ladder`, ChIP-seq only): predC, avgC and mixC against obsC, all in units of
50 M reads and extension AVG_EXT, on blacklist-deleted bins: Pearson at 25 bp and of the 1 kb and
10 kb running means, mean ratio; and the MACS2 lambda each control gives (fair treatment depth and
extsize) against the lambda of obsC: Pearson, mean ratio, mean log2 ratio.

    python -m tools.t406.pconv avgctl --tables T --cells C02,C04 --out avg.h5
    python -m tools.t406.pconv ladder --track T --s1-cov S --fair-cov F --fair-pred P --fair-raw R
           --floor-raw R0 --truth-cache C --avg avg.h5 --out <dir>
    python -m tools.t406.pconv collect --rows <dir of per-target tsvs> --out <results dir>
"""
from __future__ import annotations

import argparse
import csv
import math
import sys
import time
from pathlib import Path

import numpy as np

EPS = 1e-6                     # score_entry --eps (entry .npy.json "eps")
FAIR_DEPTH = 50_000_000
AVG_EXT = 150.0                # extension of the stored class-average control
DEPTHS = (20_000_000, 30_000_000, 50_000_000, 100_000_000, 150_000_000, 250_000_000)
CHIP_CLASSES = ("broad_histone", "narrow_histone")
ROW_COLS = ("track", "assay_class", "route", "own_depth", "variant", "kind", "chroms", "n", "gwcorr", "mse",
            "nmse", "mse1obs", "top1_ratio", "s", "mean_x", "mean_y")
CQ_COLS = ("track", "assay_class", "control", "chroms", "n", "r25", "r1k", "r10k", "mean_ratio",
           "lambda_r", "lambda_mean_ratio", "lambda_mean_log2_ratio")
CHECK_COLS = ("track", "check", "value")


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def _g(v):
    if isinstance(v, float):
        return "NA" if math.isnan(v) else f"{v:.6g}"
    return "NA" if v is None else str(v)


def write_tsv(path, cols, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    with open(tmp, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(_g(r.get(c)) for c in cols) + "\n")
    tmp.replace(path)


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def num(v):
    return float("nan") if v in (None, "", "NA", "none") else float(v)


# ---------------------------------------------------------------------------- pure pieces
class Acc:
    """Streamed moments of (x, y) and of d = y - x on a fixed truth-top mask."""

    def __init__(self):
        self.n = 0
        self.sx = self.sy = self.sxx = self.syy = self.sxy = self.sdd = 0.0
        self.nt = 0
        self.sdd_t = self.sx_t = self.sy_t = 0.0

    def add(self, x, y, top):
        x = np.asarray(x, np.float64)
        y = np.asarray(y, np.float64)
        d = y - x
        self.n += x.size
        self.sx += float(x.sum())
        self.sy += float(y.sum())
        self.sxx += float(np.dot(x, x))
        self.syy += float(np.dot(y, y))
        self.sxy += float(np.dot(x, y))
        self.sdd += float(np.dot(d, d))
        self.nt += int(top.sum())
        self.sdd_t += float(np.dot(d[top], d[top]))
        self.sx_t += float(x[top].sum())
        self.sy_t += float(y[top].sum())

    def result(self) -> dict:
        n = self.n
        mx, my = self.sx / n, self.sy / n
        vx, vy = self.sxx / n - mx * mx, self.syy / n - my * my
        cxy = self.sxy / n - mx * my
        mse = self.sdd / n
        return {"n": n, "gwcorr": cxy / math.sqrt(vx * vy) if vx > 0 and vy > 0 else float("nan"),
                "mse": mse, "nmse": mse / vy if vy > 0 else float("nan"),
                "mse1obs": self.sdd_t / self.nt if self.nt else float("nan"),
                "top1_ratio": self.sx_t / self.sy_t if self.sy_t else float("nan"),
                "s": math.sqrt(vx / vy) if vy > 0 and vx >= 0 else float("nan"),
                "mean_x": mx, "mean_y": my}


class PairAcc:
    """Streamed Pearson and mean ratio of two non-negative tracks (a against reference b)."""

    def __init__(self):
        self.n = 0
        self.sa = self.sb = self.saa = self.sbb = self.sab = 0.0

    def add(self, a, b):
        a = np.asarray(a, np.float64)
        b = np.asarray(b, np.float64)
        self.n += a.size
        self.sa += float(a.sum())
        self.sb += float(b.sum())
        self.saa += float(np.dot(a, a))
        self.sbb += float(np.dot(b, b))
        self.sab += float(np.dot(a, b))

    def r(self) -> float:
        n = self.n
        ma, mb = self.sa / n, self.sb / n
        va, vb = self.saa / n - ma * ma, self.sbb / n - mb * mb
        c = self.sab / n - ma * mb
        return c / math.sqrt(va * vb) if va > 0 and vb > 0 else float("nan")

    def mean_ratio(self) -> float:
        return self.sa / self.sb if self.sb else float("nan")


def top1_threshold(sorted_vals) -> float:
    """pefold_score._top1_threshold (the frozen scorer's numpy rule), restated."""
    n = sorted_vals.shape[0]
    n1 = int(n * 0.01)
    return float(sorted_vals[n - n1] if n1 else sorted_vals[0])


def running_mean(x, w: int) -> np.ndarray:
    """Centred mean over w bins with the full window as divisor (pval_from_counts.local_lambda)."""
    x = np.asarray(x, np.float64)
    c = np.concatenate([[0.0], np.cumsum(x)])
    half = w // 2
    i = np.arange(x.size)
    lo = np.clip(i - half, 0, x.size)
    hi = np.clip(i - half + w, 0, x.size)
    return (c[hi] - c[lo]) / w


def norm_control(counts, depth, ext, to_depth=FAIR_DEPTH, to_ext=AVG_EXT) -> np.ndarray:
    """A control's extended counts in units of `to_depth` reads and extension `to_ext` bp: the
    pileup height of an extended track is proportional to depth x extension."""
    return np.asarray(counts, np.float64) * (float(to_depth) / float(depth)) * (float(to_ext) / float(ext))


def control_sources(cls: str) -> bool:
    return cls in CHIP_CLASSES


def variant_specs(own: dict, fair: dict, chip: bool) -> list[dict]:
    """The ladder's variants. Each spec: name, kind (oracle | fair), T (obsT|predT), kT (scale of
    the treatment), C (obsC|predC|avgC|mixC|None = no control), kC, cov (conversion covariates).
    `own` / `fair`: depth_reads, extsize, control_depth_reads, control_extsize (floats)."""
    D0 = float(FAIR_DEPTH)
    specs = []

    def add(name, kind, T, kT, C, kC, depth, ext, cdepth=None, cext=None):
        specs.append({"variant": name, "kind": kind, "T": T, "kT": kT, "C": C, "kC": kC,
                      "cov": {"depth_reads": depth, "extsize": ext, "control_depth_reads": cdepth,
                              "control_extsize": cext}})

    if chip:
        add("obsT_obsC", "oracle", "obsT", 1.0, "obsC", 1.0, own["depth_reads"], own["extsize"],
            own["control_depth_reads"], own["control_extsize"])
        add("predT_obsC", "oracle", "predT", 1.0, "obsC", 1.0, D0, fair["extsize"],
            own["control_depth_reads"], own["control_extsize"])
        add("obsT_predC", "oracle", "obsT", 1.0, "predC", 1.0, own["depth_reads"], own["extsize"],
            D0, fair["control_extsize"])
        add("predT_predC", "fair", "predT", 1.0, "predC", 1.0, D0, fair["extsize"], D0,
            fair["control_extsize"])
        add("obsT50_obsC", "oracle", "obsT", D0 / own["depth_reads"], "obsC", 1.0, D0,
            own["extsize"], own["control_depth_reads"], own["control_extsize"])
        add("predT_noC", "fair", "predT", 1.0, None, 1.0, D0, fair["extsize"])
        add("predT_avgC", "fair", "predT", 1.0, "avgC", 1.0, D0, fair["extsize"], D0, AVG_EXT)
        add("obsT_avgC", "oracle", "obsT", 1.0, "avgC", 1.0, own["depth_reads"], own["extsize"],
            D0, AVG_EXT)
        add("predT_mixC", "fair", "predT", 1.0, "mixC", 1.0, D0, fair["extsize"], D0, AVG_EXT)
    else:
        add("obsT_noC", "oracle", "obsT", 1.0, None, 1.0, own["depth_reads"], own["extsize"])
        add("predT_noC", "fair", "predT", 1.0, None, 1.0, D0, fair["extsize"])
    grid = [(f"{int(D / 1e6)}M", float(D), "fair") for D in DEPTHS]
    grid.append(("own", float(own["depth_reads"]), "oracle"))
    for tag, D, kind in grid:
        for etag, ext in (("classext", fair["extsize"]), ("ownext", own["extsize"])):
            k2 = kind if etag == "classext" else "oracle"
            if chip:
                add(f"pp_D{tag}_{etag}", k2, "predT", D / D0, "predC", D / D0, D, ext, D,
                    fair["control_extsize"])
                if etag == "classext":
                    add(f"pa_D{tag}_{etag}", k2, "predT", D / D0, "avgC", D / D0, D, ext, D, AVG_EXT)
            else:
                add(f"pp_D{tag}_{etag}", k2, "predT", D / D0, None, 1.0, D, ext)
    return specs


#: round F1 (cruxvault/results/t406/blindtruth/REPORT.md): the MOESM2 ChIP-seq truth is MACS2 at
#: 60 M tags with the experiment's own d (narrow marks median about 211 bp, broad about 180 bp);
#: DNase-seq / ATAC-seq at about 100 M tags with a 73 bp window; the single-end MOESM4 base at 30 M.
TM_D = {"narrow_histone": 210.0, "broad_histone": 180.0}
TM_DEPTH = 60_000_000
TM_ACCESS = (100_000_000, 73.0)


def truth_matched_specs(fair: dict, cls: str, chip: bool) -> list[dict]:
    """The `truth-matched` settings (foreman note after F1). ChIP-seq: treatment and predicted
    control scaled to 60 M (and 30 M, the MOESM4 base) and converted with d = TM_D[cls]; `_rescaled`
    also multiplies the treatment pileup by d / class extsize (an extended pileup's height is
    proportional to the extension; the model predicts at the class extsize), plain keeps the
    pileup and changes only lambda_bg and the control's d / control_extsize. DNase-seq: 100 M with
    a 73 bp window (pileup x 73 / 150, lambda_bg = 73 x depth / gsize)."""
    D0 = float(FAIR_DEPTH)
    sp = []

    def add(name, T, kT, C, kC, depth, ext, cdepth=None, cext=None):
        sp.append({"variant": name, "kind": "fair", "T": T, "kT": kT, "C": C, "kC": kC,
                   "cov": {"depth_reads": depth, "extsize": ext, "control_depth_reads": cdepth,
                           "control_extsize": cext}})
    if chip:
        d = TM_D[cls]
        for D in (TM_DEPTH, 30_000_000):
            tag = f"{int(D / 1e6)}M"
            k = D / D0
            add(f"tm_D{tag}_dtm", "predT", k, "predC", k, D, d, D, fair["control_extsize"])
            add(f"tm_D{tag}_dtm_rescaled", "predT", k * d / fair["extsize"], "predC", k, D, d,
                D, fair["control_extsize"])
    else:
        D, w = TM_ACCESS
        add(f"tm_D{int(D / 1e6)}M_w{int(w)}", "predT", D / D0 * w / fair["extsize"], None, 1.0, D, w)
    return sp


# ---------------------------------------------------------------------------- frozen calls
def frozen():
    from tools.t406 import conversion as CV
    return CV.frozen()


def signal(sfc, route_class, mu, ctl, cov, route):
    """One plug-in conversion (score_ext.convert_ext's call) of treatment `mu` (EPS already added)
    and control `ctl` (None: MACS2 without control at the spec's extsize)."""
    if ctl is None:
        d = float(cov["extsize"])
        lam = sfc.macs2_lambda(lambda_bg=d * float(cov["depth_reads"]) / sfc.MACS2_GSIZE_HS,
                               treat_pileup=mu)
        return sfc.plug_in_neglog10p(mu, 1.0, lam).astype(np.float32)
    c = {"depth_reads": cov["depth_reads"], "read_length": 36.0, "extsize": cov["extsize"],
         "control_depth_reads": cov["control_depth_reads"],
         "control_extsize": cov["control_extsize"], "control_is_predicted": True}
    sig, _ = sfc.signal_track(mu, None, route_class["chip"], ctl, c, mode="plug_in",
                              dnase_route="macs2_no_control", counting="extended")
    return sig


def chip_lambda(sfc, ctl, cov):
    d, cext = float(cov["extsize"]), float(cov["control_extsize"])
    return sfc.macs2_lambda(lambda_bg=d * float(cov["depth_reads"]) / sfc.MACS2_GSIZE_HS,
                            control_pileup=np.asarray(ctl, np.float64) * (d / cext),
                            ratio_treat2control=float(cov["depth_reads"])
                            / float(cov["control_depth_reads"]))


def on_grid(sig, n) -> np.ndarray:
    y = np.zeros(n, np.float32)
    m = min(n, sig.shape[0])
    y[:m] = sig[:m]
    return y


# ---------------------------------------------------------------------------- avgctl
def training_controls(rows: list[dict], ext: dict) -> list[dict]:
    """The distinct controls named by in_eic == train ChIP-seq rows, with depth, extsize, cell."""
    byid = {r["measurement_id"]: r for r in rows}
    ids = sorted({r["control_measurement_id"] for r in rows
                  if r.get("in_eic") == "train" and r.get("assay_class") in CHIP_CLASSES
                  and r.get("control_measurement_id")})
    out = []
    for i in ids:
        r = byid.get(i)
        if r is None or i not in ext or not r.get("counts_path"):
            continue
        out.append({"measurement_id": i, "cell": r.get("cell", ""), "depth": float(r["depth_reads"]),
                    "extsize": float(ext[i]["extsize"]),
                    "path": r["counts_path"].split("h5:", 1)[-1]})
    return out


def cmd_avgctl(a):
    import h5py
    from tools.t406 import common as C
    rows = read_tsv(Path(a.tables) / "measurements.tsv")
    ext = {r["measurement_id"]: r for r in read_tsv(Path(a.tables) / "ext.tsv")}
    ctls = training_controls(rows, ext)
    cells = [c for c in a.cells.split(",") if c]
    log(f"{len(ctls)} training controls; per-cell sums for {len(cells)} cells")
    out = Path(a.out)
    tmp = out.with_name(out.name + ".part")
    with h5py.File(tmp, "w") as g:
        g.attrs["n"] = len(ctls)
        g.attrs["ext"] = AVG_EXT
        g.attrs["depth"] = FAIR_DEPTH
        for c in cells:
            g.attrs[f"n_{c}"] = sum(1 for x in ctls if x["cell"] == c)
        for chrom in C.CHROMS23:
            tot = None
            per = {c: None for c in cells}
            for x in ctls:
                with h5py.File(x["path"], "r") as f:
                    v = norm_control(f[chrom][:], x["depth"], x["extsize"])
                tot = v if tot is None else tot + v
                if x["cell"] in per:
                    per[x["cell"]] = v if per[x["cell"]] is None else per[x["cell"]] + v
            g.create_dataset(f"sum/{chrom}", data=tot.astype(np.float32))
            for c, v in per.items():
                if v is not None:
                    g.create_dataset(f"cell/{c}/{chrom}", data=v.astype(np.float32))
            log(f"{chrom}: {tot.size} bins, mean {tot.mean() / len(ctls):.4g}")
    tmp.replace(out)
    write_tsv(out.with_suffix(".controls.tsv"), ("measurement_id", "cell", "depth", "extsize", "path"),
              ctls)
    return 0


def avg_control(f, chrom, cell) -> np.ndarray:
    """The class-average control with `cell`'s own controls left out (h5 from avgctl)."""
    n = int(f.attrs["n"])
    s = f["sum"][chrom][:].astype(np.float64)
    k = int(f.attrs.get(f"n_{cell}", 0))
    if k:
        s = s - f["cell"][cell][chrom][:].astype(np.float64)
    return s / (n - k)


# ---------------------------------------------------------------------------- ladder
def cov_rows(s1_cov, fair_cov, track):
    own = next(r for r in read_tsv(s1_cov) if r["track"] == track)
    fair = next(r for r in read_tsv(fair_cov) if r["track"] == track)
    return own, fair


def numeric(r) -> dict:
    return {k: num(r.get(k)) for k in ("depth_reads", "extsize", "control_depth_reads",
                                        "control_extsize")}


def run_ladder(track, cls, route, own_row, fair_row, sources, chroms, grid, truth, bl, specs,
               sfc, route_class, raw_checks=None, cq_specs=None):
    """Streamed measures of every spec and control quality. `sources(name, chrom)` -> float64
    array (or None). `cq_specs`: {control source: (depth, extsize)} compared with obsC (ChIP-seq).
    Returns (rows, cq_rows, checks)."""
    from tools.t406 import common as C
    chip = route == "chip"
    own, fair = numeric(own_row), numeric(fair_row)
    # truth top 1 % over the scorer bins of all chroms
    ys = {}
    for c in chroms:
        _, y = C.scorer_bins({c: np.zeros(grid[c], np.float32)}, {c: truth[c]}, bl=bl, chroms=[c])
        ys[c] = y
    thr = top1_threshold(np.sort(np.concatenate([ys[c] for c in chroms])))
    acc = {s["variant"]: Acc() for s in specs}
    cq_specs = cq_specs or {}
    cq = {k: {"r25": PairAcc(), "r1k": PairAcc(), "r10k": PairAcc(), "lam": PairAcc(),
              "llr": [0.0, 0]} for k in cq_specs} if chip else {}
    checks = {}
    for c in chroms:
        y = ys[c]
        top = y >= thr
        cache = {}

        def get(name):
            if name not in cache:
                cache[name] = sources(name, c)
            return cache[name]

        for s in specs:
            T = get(s["T"]) * s["kT"] + EPS
            ctl = None if s["C"] is None else get(s["C"]) * s["kC"]
            sig = on_grid(signal(sfc, route_class, T, ctl, s["cov"], route), grid[c])
            x, _ = C.scorer_bins({c: sig}, {c: truth[c]}, bl=bl, chroms=[c])
            acc[s["variant"]].add(x, y, top)
            if raw_checks and s["variant"] in raw_checks:
                ref = raw_checks[s["variant"]][c]
                v = float(np.max(np.abs(sig.astype(np.float64) - ref[:sig.size]))) if sig.size else 0.0
                key = f"{s['variant']}_vs_stored_maxabs"
                checks[key] = max(checks.get(key, 0.0), v)
        if chip and cq:
            ref_n = norm_control(get("obsC"), own["control_depth_reads"], own["control_extsize"])
            lam_cov = {"depth_reads": FAIR_DEPTH, "extsize": fair["extsize"],
                       "control_depth_reads": FAIR_DEPTH, "control_extsize": AVG_EXT}
            lam_ref = chip_lambda(sfc, ref_n, lam_cov)
            for k in cq:
                a = norm_control(get(k), *cq_specs[k])
                keep = _keep(c, a.size, bl)
                q = cq[k]
                q["r25"].add(a[keep], ref_n[keep])
                q["r1k"].add(running_mean(a, 40)[keep], running_mean(ref_n, 40)[keep])
                q["r10k"].add(running_mean(a, 400)[keep], running_mean(ref_n, 400)[keep])
                la = chip_lambda(sfc, a, lam_cov)
                q["lam"].add(la[keep], lam_ref[keep])
                q["llr"][0] += float(np.log2(la[keep] / lam_ref[keep]).sum())
                q["llr"][1] += int(keep.sum())
        log(f"{track} {c} done")
    tag = ",".join(chroms) if len(chroms) < 23 else "all23"
    rows = [{"track": track, "assay_class": cls, "route": route, "own_depth": own["depth_reads"],
             "variant": s["variant"],
             "kind": s["kind"], "chroms": tag, **acc[s["variant"]].result()} for s in specs]
    cq_rows = [{"track": track, "assay_class": cls, "control": k, "chroms": tag, "n": q["r25"].n,
                "r25": q["r25"].r(), "r1k": q["r1k"].r(), "r10k": q["r10k"].r(),
                "mean_ratio": q["r25"].mean_ratio(), "lambda_r": q["lam"].r(),
                "lambda_mean_ratio": q["lam"].mean_ratio(),
                "lambda_mean_log2_ratio": q["llr"][0] / q["llr"][1] if q["llr"][1] else float("nan")}
               for k, q in cq.items()]
    return rows, cq_rows, checks


def _keep(chrom, n, bl) -> np.ndarray:
    keep = np.ones(n, bool)
    ids = bl.get(chrom)
    if ids is not None and len(ids):
        keep[ids[ids < n]] = False
    return keep


def make_sources(own_row, fair_row, fair_pred, track, avg_h5, cell, chip, mix_ext):
    from tools.t406 import common as C
    import h5py
    fa = h5py.File(avg_h5, "r") if (chip and avg_h5) else None

    def src(name, c):
        if name == "obsT":
            return C.load_counts(own_row["observed_counts"], chroms=[c])[c]
        if name == "predT":
            return C.load_counts(str(Path(fair_pred) / "counts" / f"{track}.h5"), chroms=[c])[c]
        if name == "obsC":
            return C.load_counts(own_row["control"], chroms=[c])[c]
        if name == "predC":
            return C.load_counts(fair_row["control"], chroms=[c])[c]
        if name == "avgC":
            return avg_control(fa, c, cell)
        if name == "mixC":
            p = C.load_counts(fair_row["control"], chroms=[c])[c] * (AVG_EXT / mix_ext)
            return 0.5 * (p + avg_control(fa, c, cell))
        raise KeyError(name)
    return src


def cmd_ladder(a):
    from tools.t406 import common as C
    from tools.t406.pefold_score import frozen_measures
    SE, sfc = frozen()
    own_row, fair_row = cov_rows(a.s1_cov, a.fair_cov, a.track)
    route = own_row["route"]
    cls = own_row["assay_class"]
    chip = route == "chip"
    chroms = a.chroms.split(",") if a.chroms else list(C.CHROMS23)
    out = Path(a.out)
    rows_f = out / "rows" / f"{a.track}.tsv"
    if rows_f.exists():
        log(f"skip: {rows_f} exists")
        return 0
    bl = C.blacklist()
    truth = C.load_truth(a.truth_cache, a.track)
    fair_raw = C.load_signal(a.fair_raw, chroms)
    if a.set == "tm":
        a.floor_raw = ""
    floor_raw = C.load_signal(a.floor_raw, chroms) if a.floor_raw else None
    grid = {c: fair_raw[c].shape[0] for c in chroms}
    own, fair = numeric(own_row), numeric(fair_row)
    specs = variant_specs(own, fair, chip)
    if a.set == "tm":
        specs = truth_matched_specs(fair, cls, chip) + [
            s_ for s_ in specs if s_["variant"] in ("predT_predC", "pp_D50M_classext")]
    if not chip:
        specs = [s for s in specs if s["C"] is None]
    log(f"{a.track} {cls} {route}: {len(specs)} variants; own {own}; fair {fair}")
    cell = a.track[:3]
    src = make_sources(own_row, fair_row, a.fair_pred, a.track, a.avg, cell, chip,
                       fair["control_extsize"])
    checks_raw = {("predT_predC" if chip else "pp_D50M_classext"): fair_raw}
    if floor_raw is not None:
        checks_raw["obsT_obsC" if chip else "obsT_noC"] = floor_raw
    t0 = time.time()
    cqs = {"predC": (FAIR_DEPTH, fair["control_extsize"]), "avgC": (FAIR_DEPTH, AVG_EXT),
           "mixC": (FAIR_DEPTH, AVG_EXT)} if (chip and a.avg and a.set == "all") else {}
    rows, cq, checks = run_ladder(a.track, cls, route, own_row, fair_row, src, chroms, grid, truth,
                                  bl, specs, sfc, SE.ROUTE_CLASS, checks_raw, cqs)
    # second method: the frozen full-array measures of the stored fair raw track
    x, y = C.scorer_bins(fair_raw, {c: truth[c] for c in chroms}, bl=bl, chroms=chroms)
    fm = frozen_measures(x, y)
    ref = next(r for r in rows if r["variant"] == ("predT_predC" if chip else "pp_D50M_classext"))
    checks["fair_gwcorr_stream_minus_direct"] = ref["gwcorr"] - C.pearson(x, y)
    checks["fair_mse_stream_rel"] = ref["mse"] / fm["mse"] - 1.0
    checks["fair_mse1obs_stream_rel"] = ref["mse1obs"] / fm["mse1obs"] - 1.0
    checks["seconds"] = time.time() - t0
    write_tsv(out / "cq" / f"{a.track}.tsv", CQ_COLS, cq)
    write_tsv(out / "checks" / f"{a.track}.tsv", CHECK_COLS,
              [{"track": a.track, "check": k, "value": float(v)} for k, v in checks.items()])
    write_tsv(rows_f, ROW_COLS, rows)
    log(f"{a.track} done in {checks['seconds']:.0f} s; checks {checks}")
    return 0


# ---------------------------------------------------------------------------- collect (laptop)
MEASURES = ("gwcorr", "mse", "nmse", "mse1obs")
HIGHER_BETTER = {"gwcorr": True, "mse": False, "nmse": False, "mse1obs": False}
REF_VARIANT = "predT_predC"


def paired_bootstrap(delta, n_boot=10_000, seed=0):
    d = np.asarray(delta, np.float64)
    d = d[~np.isnan(d)]
    if not d.size:
        return float("nan"), float("nan"), float("nan")
    rng = np.random.default_rng(seed)
    meds = np.median(d[rng.integers(0, d.shape[0], size=(n_boot, d.shape[0]))], axis=1)
    lo, hi = np.percentile(meds, [2.5, 97.5])
    return float(np.median(d)), float(lo), float(hi)


def summarize(rows, ref=REF_VARIANT, subset=None):
    """Per variant: n, median of each measure, paired-bootstrap median difference to `ref` with
    95 % CI, and the mean over targets of the variant's rank among the variants of the table
    (rank per target per measure, averaged over the 4 measures; 1 = best)."""
    by = {}
    for r in rows:
        if subset and r["track"] not in subset:
            continue
        by.setdefault(r["variant"], {})[r["track"]] = r
    tracks = sorted(set.intersection(*[set(d) for d in by.values()])) if by else []
    names = sorted(by)
    ranks = {v: [] for v in names}
    for t in tracks:
        per = []
        for m in MEASURES:
            vals = np.array([num(by[v][t][m]) for v in names])
            key = -vals if HIGHER_BETTER[m] else vals
            order = np.argsort(np.argsort(key, kind="stable"), kind="stable") + 1
            per.append(order)
        mr = np.mean(per, axis=0)
        for v, x in zip(names, mr):
            ranks[v].append(float(x))
    out = []
    for v in names:
        row = {"variant": v, "kind": next(iter(by[v].values()))["kind"], "n": len(tracks),
               "mean_rank": float(np.mean(ranks[v])) if tracks else float("nan")}
        for m in MEASURES:
            vals = [num(by[v][t][m]) for t in tracks]
            row[f"median_{m}"] = float(np.median(vals)) if vals else float("nan")
            if ref in by:
                d = [num(by[v][t][m]) - num(by[ref][t][m]) for t in tracks]
                row[f"d_{m}"], row[f"d_{m}_lo"], row[f"d_{m}_hi"] = paired_bootstrap(d)
        row["median_top1_ratio"] = float(np.median([num(by[v][t]["top1_ratio"]) for t in tracks]))
        row["median_s"] = float(np.median([num(by[v][t]["s"]) for t in tracks]))
        out.append(row)
    out.sort(key=lambda r: r["mean_rank"])
    cols = ["variant", "kind", "n", "mean_rank"] + [f"median_{m}" for m in MEASURES] + \
        ["median_top1_ratio", "median_s"] + [f"{p}{m}{s}" for m in MEASURES
                                             for p, s in (("d_", ""), ("d_", "_lo"), ("d_", "_hi"))]
    return cols, out


def decomposition(rows):
    """Per target and measure: total = pp - oo, treatment = po - oo, control = op - oo,
    interaction = total - treatment - control (ChIP-seq only); medians with CIs."""
    by = {}
    for r in rows:
        by.setdefault(r["track"], {})[r["variant"]] = r
    out = []
    need = ("obsT_obsC", "predT_obsC", "obsT_predC", "predT_predC")
    tracks = sorted(t for t, d in by.items() if all(k in d for k in need))
    for m in MEASURES:
        parts = {"total": [], "treatment": [], "control": [], "interaction": []}
        for t in tracks:
            oo, po, op, pp = (num(by[t][k][m]) for k in need)
            parts["total"].append(pp - oo)
            parts["treatment"].append(po - oo)
            parts["control"].append(op - oo)
            parts["interaction"].append(pp - po - op + oo)
        for k, v in parts.items():
            med, lo, hi = paired_bootstrap(v)
            out.append({"measure": m, "part": k, "n": len(tracks), "median": med, "lo": lo, "hi": hi})
    return ("measure", "part", "n", "median", "lo", "hi"), out


def cmd_collect(a):
    import re
    rows, cq, checks = [], [], []
    d = Path(a.rows)
    for f in sorted((d / "rows").glob("*.tsv")):
        rows += read_tsv(f)
    for r in rows:      # job 9803160 named the class d (180 / 210); the code now names it dtm
        r["variant"] = re.sub(r"^(tm_D\d+M)_d(180|210)", r"\1_dtm", r["variant"])
    for f in sorted((d / "cq").glob("*.tsv")):
        cq += read_tsv(f)
    for f in sorted((d / "checks").glob("*.tsv")):
        checks += read_tsv(f)
    out = Path(a.out)
    write_tsv(out / "ladder_per_target.tsv", ROW_COLS, rows)
    write_tsv(out / "control_quality_per_target.tsv", CQ_COLS, cq)
    write_tsv(out / "checks_per_target.tsv", CHECK_COLS, checks)
    chip = {r["track"] for r in rows if r["route"] == "chip"}
    cols, s_chip = summarize(rows, subset=chip)
    write_tsv(out / "ladder_summary_chip.tsv", cols, s_chip)
    grid_all = [r for r in rows if r["variant"].startswith("pp_D")]
    cols2, s_all = summarize(grid_all, ref="pp_D50M_classext")
    write_tsv(out / "depth_grid_summary_all.tsv", cols2, s_all)
    depth = {r["track"]: num(r["own_depth"]) for r in rows}
    cut = float(np.percentile(list(depth.values()), 75)) if depth else float("nan")
    deep = {t for t, d in depth.items() if d >= cut}
    cols3, s_deep = summarize(grid_all, ref="pp_D50M_classext", subset=deep)
    write_tsv(out / "depth_grid_summary_deep.tsv", cols3, s_deep)
    print(f"deep subset: own depth >= {cut:.0f} ({len(deep)} targets)")
    dc, dec = decomposition(rows)
    write_tsv(out / "decomposition.tsv", dc, dec)
    cqs = []
    names = sorted({r["control"] for r in cq}, key=lambda k: (k != "predC", k))
    for k in names:
        sub = [r for r in cq if r["control"] == k]
        row = {"control": k, "n": len(sub)}
        for m in ("r25", "r1k", "r10k", "mean_ratio", "lambda_r", "lambda_mean_ratio",
                  "lambda_mean_log2_ratio"):
            v = [num(r[m]) for r in sub]
            row[m] = float(np.median(v)) if v else float("nan")
        cqs.append(row)
    p_ = {r["track"]: r for r in cq if r["control"] == "predC"}
    for k in names:
        if k == "predC":
            continue
        a_ = {r["track"]: r for r in cq if r["control"] == k}
        tr = sorted(set(a_) & set(p_))
        row = {"control": f"{k}_minus_predC", "n": len(tr)}
        for m in ("r1k", "r10k", "lambda_r"):
            row[m], row[f"{m}_lo"], row[f"{m}_hi"] = paired_bootstrap(
                [num(a_[t][m]) - num(p_[t][m]) for t in tr])
        cqs.append(row)
    write_tsv(out / "control_quality_summary.tsv",
              ("control", "n", "r25", "r1k", "r1k_lo", "r1k_hi", "r10k", "r10k_lo", "r10k_hi",
               "mean_ratio", "lambda_r", "lambda_r_lo", "lambda_r_hi", "lambda_mean_ratio",
               "lambda_mean_log2_ratio"), cqs)
    print(f"collect: {len(rows)} rows, {len({r['track'] for r in rows})} targets, {len(cq)} cq rows")
    return 0


# ---------------------------------------------------------------------------- infer-score (chr21)
def infer_specs(own: dict, fair: dict) -> list[dict]:
    """Variants of the re-inference arms (sources from pconv_infer: T_<arm>, C_<arm>)."""
    D0 = float(FAIR_DEPTH)
    fx, fc = fair["extsize"], fair["control_extsize"]
    sp = []

    def add(name, kind, T, kT, C, kC, depth, ext, cdepth, cext):
        sp.append({"variant": name, "kind": kind, "T": T, "kT": kT, "C": C, "kC": kC,
                   "cov": {"depth_reads": depth, "extsize": ext, "control_depth_reads": cdepth,
                           "control_extsize": cext}})
    add("obsT_obsC", "oracle", "obsT", 1.0, "obsC", 1.0, own["depth_reads"], own["extsize"],
        own["control_depth_reads"], own["control_extsize"])
    add("predT_predC", "fair", "predT", 1.0, "predC", 1.0, D0, fx, D0, fc)
    add("inf_base", "fair", "T_base", 1.0, "C_base", 1.0, D0, fx, D0, fc)
    for tag, D in (("d20", 20e6), ("d100", 100e6), ("d250", 250e6), ("pe250", 250e6)):
        add(f"inf_{tag}", "fair", f"T_{tag}", 1.0, f"C_{tag}", 1.0, D, fx, D, fc)
        if tag != "pe250":
            add(f"scaled_{tag}", "fair", "T_base", D / D0, "C_base", D / D0, D, fx, D, fc)
    add("inf_ctltyp", "fair", "T_base", 1.0, "C_ctltyp", 1.0, D0, fx, D0, fc)
    add("inf_ctlown", "oracle", "T_base", 1.0, "C_ctlown", 1.0, D0, fx, own["control_depth_reads"], fc)
    add("predT_obsC", "oracle", "T_base", 1.0, "obsC", 1.0, D0, fx, own["control_depth_reads"],
        own["control_extsize"])
    return sp


def cmd_infer_score(a):
    import h5py
    from tools.t406 import common as C
    SE, sfc = frozen()
    own_row, fair_row = cov_rows(a.s1_cov, a.fair_cov, a.track)
    own, fair = numeric(own_row), numeric(fair_row)
    chroms = a.chroms.split(",")
    out = Path(a.out)
    rows_f = out / "rows" / f"{a.track}.tsv"
    if rows_f.exists():
        log(f"skip: {rows_f} exists")
        return 0
    bl = C.blacklist()
    truth = C.load_truth(a.truth_cache, a.track)
    fair_raw = C.load_signal(a.fair_raw, chroms)
    grid = {c: fair_raw[c].shape[0] for c in chroms}
    base = make_sources(own_row, fair_row, a.fair_pred, a.track, "", a.track[:3], False, 1.0)
    fi = h5py.File(Path(a.infer) / f"{a.track}.h5", "r")

    def src(name, c):
        if "_" in name and name.split("_")[0] in ("T", "C") and name not in ("obsT", "obsC"):
            side, arm = name.split("_", 1)
            return fi[side][arm][c][:].astype(np.float64)
        return base(name, c)
    specs = infer_specs(own, fair)
    D0 = float(FAIR_DEPTH)
    fc = fair["control_extsize"]
    cqs = {"predC": (D0, fc), "C_base": (D0, fc), "C_d20": (20e6, fc), "C_d100": (100e6, fc),
           "C_d250": (250e6, fc), "C_pe250": (250e6, fc),
           "C_ctltyp": (D0, fc), "C_ctlown": (own["control_depth_reads"], fc)}
    rows, cq, checks = run_ladder(a.track, own_row["assay_class"], "chip", own_row, fair_row, src,
                                  chroms, grid, truth, bl, specs, sfc, SE.ROUTE_CLASS, None, cqs)
    for c in chroms:     # depth linearity of the treatment and the control, and base vs FP pred
        tb = src("T_base", c)
        for side in ("T", "C"):
            b = src(f"{side}_base", c)
            for tag, D in (("d20", 20e6), ("d100", 100e6), ("d250", 250e6), ("pe250", 250e6)):
                v = src(f"{side}_{tag}", c)
                checks[f"{side}_{tag}_mean_ratio_over_depth_ratio"] = float(v.sum() / b.sum()) / (D / D0)
                checks[f"{side}_{tag}_r_vs_base"] = C.pearson(v, b)
        p = src("predT", c)
        checks["T_base_vs_FP_max_rel"] = float(np.max(np.abs(tb - p) / np.maximum(p, 1e-3)))
        checks["T_base_vs_FP_r"] = C.pearson(tb, p)
        q = src("predC", c)
        checks["C_base_vs_FP_r"] = C.pearson(src("C_base", c), q)
    write_tsv(out / "cq" / f"{a.track}.tsv", CQ_COLS, cq)
    write_tsv(out / "checks" / f"{a.track}.tsv", CHECK_COLS,
              [{"track": a.track, "check": k, "value": float(v)} for k, v in checks.items()])
    write_tsv(rows_f, ROW_COLS, rows)
    log(f"{a.track} infer-score done; checks {checks}")
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description="t406 F3 conversion ladder")
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("avgctl")
    p.add_argument("--tables", required=True)
    p.add_argument("--cells", required=True)
    p.add_argument("--out", required=True)
    p.set_defaults(fn=cmd_avgctl)
    p = sp.add_parser("ladder")
    for k in ("track", "s1-cov", "fair-cov", "fair-pred", "fair-raw", "truth-cache", "out"):
        p.add_argument(f"--{k}", required=True)
    p.add_argument("--floor-raw", default="")
    p.add_argument("--avg", default="")
    p.add_argument("--chroms", default="")
    p.add_argument("--set", default="all", choices=("all", "tm"))
    p.set_defaults(fn=cmd_ladder)
    p = sp.add_parser("infer-score")
    for k in ("track", "s1-cov", "fair-cov", "fair-pred", "fair-raw", "truth-cache", "infer", "out"):
        p.add_argument(f"--{k}", required=True)
    p.add_argument("--chroms", default="chr21")
    p.set_defaults(fn=cmd_infer_score)
    p = sp.add_parser("collect")
    p.add_argument("--rows", required=True)
    p.add_argument("--out", required=True)
    p.set_defaults(fn=cmd_collect)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
