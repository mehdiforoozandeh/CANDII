"""t406 D3: reference baselines, the tcfloor reproduction and the Average leak check.

Subcommands (cluster ones run from /scratch/mforooz/t406/code as `python -m tools.t406.baselines`):

  entrants-nibi  --index I --out D   published blind entrant gwcorr (MOESM2: Max's s04/scores/pe
                                     all23 rows; MOESM4: the qnorm score cache) plus the existing
                                     capped entry, uncapped entry and floor score rows, long form.
                                     Opens no track.                       -> entrants_long_nibi.tsv
  entrants-fir   --index I --out D   MOESM6 (mean over bootstraps 0-9), the validation entry, the
                                     validation floor and our Avocado train-only validation entry,
                                     long form; NOTES.txt says why Avocado is not rebinned.
                                                                            -> entrants_long_fir.tsv
  tcfloor        --out D             step 1: candi.true.none -> candi.true.tcfloor medians from the
                                     score tables; step 2: the recipe and the per-assay coefficients
                                     recomputed from Max's train_oracle.csv against his betas.csv.
                                                                  -> tcfloor.tsv, TCFLOOR_NOTES.txt
  leak           --index I --board B --average H5 --tables M --out D [--positive 5]
                                     metadata: which Average members share the target's cell; on
                                     validation also the chr21 positive control on training
                                     targets (stored / model-view / rebuilt leave-target-out).
                                                                       -> leak_part_<cluster>.tsv
  route-track    --index I --task K --out D      (Fir, validation) the Average through the entry's
                                     own conversion, against the prediction and the truth.
                                                                            -> rows/route_<T>.tsv
  pred-avg-track --index I --task K --out D      (Nibi, blind) mu against the blind Average, no
                                     truth opened.                     -> rows/predavg_<T>.tsv
  collect        --kind route|predavg --out D    the per-track rows -> average_route_val.tsv and
                                     average_route_summary_val.tsv, or pred_vs_average_blind.tsv
  merge          --index I --dir D --repo R      (laptop) the long parts -> entrants_gwcorr.tsv;
                                     the leak parts -> average_leak.tsv with the answer row.

Blind rule (plan, FAIRNESS): nothing here scores an own-built baseline or blend against blind truth.
On blind only published scores, the existing score rows of the three existing tracks, and mu
against the Average (no truth) are read.
"""
from __future__ import annotations

import argparse
import csv
import glob
import os
import re
import statistics
import sys
from pathlib import Path

import numpy as np

try:
    from tools.t406 import common as C
except ImportError:                                    # run as a file
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    from tools.t406 import common as C

PE = "/project/def-maxwl/maxwl/epi_imputation/s04/scores/pe"
QNORM_SCORES = C.QNORM_CACHE + "/scores"
MOESM6 = "/project/def-maxwl/mforooz/ONION/eic/published/13059_2023_2915_MOESM6_ESM.csv"
AVOCADO_DIR = "/scratch/mforooz/eicx/avocado"
AVOCADO_VAL = AVOCADO_DIR + "/avocado_train_only/scores"
ENTRY_BLIND = {"miniCANDI": "/scratch/mforooz/t399/entry/blind_t401_seed0_cap50M",
               "miniCANDI_uncapped": "/scratch/mforooz/t399/entry/blind_t401_seed0",
               "floor": "/scratch/mforooz/t404/entry/blind_cap"}
ENTRY_VAL = {"miniCANDI": "/scratch/mforooz/t399/entry/val_t401_seed0",
             "floor": "/scratch/mforooz/t399/entry/val_floor"}
MAX = "/scratch/maxwl/epi_imputation"
TRAIN_ORACLE = MAX + "/017_ws/inputs/train_oracle.csv"
BETAS = MAX + "/018/betas.csv"
TABLES = {"validation": "/project/def-maxwl/mforooz/ONION/tables/eic_v1_3/measurements.tsv",
          "blind": "/scratch/mforooz/t399/blind/tables/eic_v1_3_blind_t399_cap50M/measurements.tsv"}
LONG_COLS = ["entrant", "board", "experiment", "assay", "gwcorr", "source"]


def slug(name: str) -> str:
    """score_entry.SLUG: the entrant name as Max's s04 folder spells it."""
    return re.sub(r"[^A-Za-z0-9_.-]", "_", name)


def _write(path, cols, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    with open(tmp, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for r in rows:
            w.writerow([_fmt(r.get(c, "")) for c in cols])
    os.replace(tmp, path)


def _fmt(v):
    if isinstance(v, float):
        return "nan" if v != v else f"{v:.6g}"
    return "" if v is None else str(v)


def _all23(path, sep):
    """gwcorr of the chrom_set == all23 row of one score file, or None."""
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter=sep):
            if r.get("chrom_set") == "all23":
                return float(r["gwcorr"])
    return None


# ---------------------------------------------------------------------------- statistics
def partial_r(p, t, a) -> float:
    """Pearson of p and t after the least-squares line on a (with intercept) is removed from
    both. An oracle fit: the line is fitted on the scored track itself."""
    p, t, a = (np.asarray(v, np.float64) for v in (p, t, a))
    da = a - a.mean()
    saa = np.dot(da, da)
    if saa <= 0:
        return C.pearson(p, t)
    rp = (p - p.mean()) - da * (np.dot(da, p - p.mean()) / saa)
    rt = (t - t.mean()) - da * (np.dot(da, t - t.mean()) / saa)
    return C.pearson(rp, rt)


def zscore(x) -> np.ndarray:
    x = np.asarray(x, np.float64)
    sd = x.std()
    return (x - x.mean()) / sd if sd > 0 else x - x.mean()


def mean_blend_r(p, a, t) -> float:
    """gwcorr of the plain mean of the z-scored prediction and Average signals (no parameter)."""
    return C.pearson(0.5 * (zscore(p) + zscore(a)), t)


def loo_average(total, own_rate, n):
    """The model's leave-one-cell-out view (minicandi.dataset.OnionDataset.average): the stored
    sum minus the own cell's rate, clipped at 0, over n - 1; the stored sum over n when the
    target's cell is not a member."""
    s = np.asarray(total, np.float64)
    if own_rate is not None:
        s = s - np.asarray(own_rate, np.float64)
        n = n - 1
    return np.maximum(s, 0.0) / n if n > 0 else np.zeros_like(s)


def paired_bl(a: dict, b: dict, bl=None, chroms=C.CHROMS23):
    """Two tracks on (possibly one-bin different) grids: cut each chromosome to the shorter,
    delete the blacklisted bins, concatenate (float64). No truth is opened."""
    bl = C.blacklist() if bl is None else bl
    xs, ys = [], []
    for c in chroms:
        L = min(len(a[c]), len(b[c]))
        x, y = np.asarray(a[c][:L], np.float64), np.asarray(b[c][:L], np.float64)
        ids = bl.get(c)
        if ids is not None and len(ids):
            ids = ids[ids < L]
            x, y = np.delete(x, ids), np.delete(y, ids)
        xs.append(x)
        ys.append(y)
    return np.concatenate(xs), np.concatenate(ys)


# ---------------------------------------------------------------------------- tables
def read_measurements(path) -> dict:
    with open(path) as fh:
        return {r["measurement_id"]: r for r in csv.DictReader(fh, delimiter="\t")}


def counts_file(row) -> str:
    p = row["counts_path"]
    if not p.startswith("h5:"):
        raise SystemExit(f"{row['measurement_id']}: counts_path {p!r} is not an h5: path")
    return p[3:]


def member_rate(row, chroms) -> dict:
    """counts x 1e6 / depth_reads of one Average member (OnionDataset._rate)."""
    depth = float(row["depth_reads"])
    d = C.load_counts(counts_file(row), group="__root__", chroms=chroms)
    return {c: v * (1e6 / depth) for c, v in d.items()}


def avg_group(h5, assay):
    """(n_cells, member ids) of one Average group."""
    import h5py
    with h5py.File(h5, "r") as f:
        if assay not in f:
            raise SystemExit(f"{h5}: no group {assay!r} (groups {sorted(f)})")
        g = f[assay]
        return int(g.attrs["n_cells"]), [str(x) for x in np.atleast_1d(g.attrs["measurement_ids"])]


def avg_sum(h5, assay, chroms) -> dict:
    import h5py
    with h5py.File(h5, "r") as f:
        g = f[assay]
        return {c: g[c][:].astype(np.float64) for c in chroms}


def model_average(h5, assay, cell, rows, chroms=C.CHROMS23):
    """The Average rate the model reads for a window of `cell` (OnionDataset.average with
    average_h5): the own-cell member, if any, is subtracted. Returns (dict, own id or None, n)."""
    n, ids = avg_group(h5, assay)
    mine = [m for m in ids if m in rows and rows[m]["cell"] == cell]
    own = mine[0] if mine else None
    tot = avg_sum(h5, assay, chroms)
    rate = member_rate(rows[own], chroms) if own else None
    out = {c: loo_average(tot[c], None if rate is None else
                          _pad(rate[c], len(tot[c])), n) for c in chroms}
    return out, own, n


def _pad(x, L):
    y = np.zeros(L, np.float64)
    m = min(L, len(x))
    y[:m] = x[:m]
    return y


# ---------------------------------------------------------------------------- entrants
def cmd_entrants_nibi(a):
    idx = {r["track"]: r for r in C.read_index(a.index, board="blind", scored_only=False)}
    rows = []
    for d in sorted(os.listdir(PE)):
        for f in sorted(glob.glob(f"{PE}/{d}/*.csv")):
            exp = Path(f).stem
            g = _all23(f, ",")
            if g is not None:
                rows.append(dict(entrant=slug(d), board="moesm2", experiment=exp,
                                 assay=exp[3:], gwcorr=g, source="s04/scores/pe"))
    for d in sorted(os.listdir(QNORM_SCORES)):
        for f in sorted(glob.glob(f"{QNORM_SCORES}/{d}/*.tsv")):
            with open(f) as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    if r["chrom_set"] == "all23":
                        rows.append(dict(entrant=slug(r["entry"]), board="moesm4",
                                         experiment=r["experiment"], assay=r["assay"],
                                         gwcorr=float(r["gwcorr"]), source=f"qnorm/{d}"))
    for name, e in ENTRY_BLIND.items():
        for board in ("moesm2", "moesm4"):
            for t in sorted(idx):
                p = f"{e}/scores/{board}_{t}.tsv"
                if os.path.exists(p):
                    rows.append(dict(entrant=name, board=board, experiment=t, assay=t[3:],
                                     gwcorr=_all23(p, "\t"), source=p))
    _write(Path(a.out) / "entrants_long_nibi.tsv", LONG_COLS, rows)
    print(f"entrants-nibi: {len(rows)} rows")
    return 0


def cmd_entrants_fir(a):
    idx = {r["track"]: r for r in C.read_index(a.index, board="validation", scored_only=False)}
    acc = {}
    with open(MOESM6) as fh:
        for r in csv.DictReader(fh):
            acc.setdefault((r["team"], r["cell_id"] + r["assay_id"]), []).append(float(r["gwcorr"]))
    rows = [dict(entrant=slug(t), board="validation", experiment=e, assay=e[3:],
                 gwcorr=float(np.mean(v)), source=f"MOESM6 mean of {len(v)} bootstraps")
            for (t, e), v in sorted(acc.items())]
    srcs = dict(ENTRY_VAL, Avocado_train_only_ours=AVOCADO_VAL.rsplit("/scores", 1)[0])
    for name, e in srcs.items():
        for t in sorted(idx):
            p = f"{e}/scores/validation_{t}.tsv"
            if os.path.exists(p):
                rows.append(dict(entrant=name, board="validation", experiment=t, assay=t[3:],
                                 gwcorr=_all23(p, "\t"), source=p))
    _write(Path(a.out) / "entrants_long_fir.tsv", LONG_COLS, rows)
    nbw = len(glob.glob(f"{AVOCADO_DIR}/**/*.bigwig", recursive=True)
              + glob.glob(f"{AVOCADO_DIR}/**/*.bw", recursive=True))
    Path(a.out, "NOTES.txt").write_text(
        f"Avocado validation bigWigs under {AVOCADO_DIR}: {nbw} found (.bigwig or .bw).\n"
        + ("None, so no track was rebinned with eic_score.bin_bigwig. " if nbw == 0 else "")
        + "The validation rows use MOESM6's own Avocado entry (Avocado_p0) and our existing "
        f"Avocado train-only validation entry ({AVOCADO_VAL}, all23 rows), "
        "named Avocado_train_only_ours.\n")
    print(f"entrants-fir: {len(rows)} rows; Avocado bigWigs {nbw}")
    return 0


# ---------------------------------------------------------------------------- tcfloor
TCFLOOR_RECIPE = """tcfloor recipe (read from Max's code, read-only; t406 D3)

Source files (Nibi):
  fit code       {max}/017_ws/scripts/fir_coeffs.py (per-target oracle coefficients, run on Fir)
                 {max}/017_ws/scripts/hpc_fit_trainside.py (per-assay map; rung 'tcfloor' =
                 design ('per_assay', 'floor'), bank 'rawpair')
                 {max}/017_ws/scripts/banks.py (build_features 'rawpair', solve)
                 {max}/017_ws/scripts/hpc_fit017.py (ridge_fit, LAM = 1e-3)
  inputs         {max}/017_ws/inputs/train_oracle.csv (133 training targets),
                 targets_trainonly.tsv, avgpool_train.tsv
  coefficients   {max}/018/betas.csv (rung tcfloor, b0 / b1_candi / b2_average per experiment)

Form: Z_hat = c + a * CANDI + b * Average, per track, three coefficients per assay
(b0 = c, b1_candi = a, b2_average = b).

Step A, per training target (fir_coeffs.py): ordinary least squares, ridge 1e-6 x trace/k on the
slopes only (banks.solve, intercept unpenalised), of the target's own truth Z on
X = [1, CANDI, Average], in RAW -log10 p space (the scored space; no log, no transform).
  - targets: 133 EIC training-split experiments (targets_trainonly.tsv); the blind and
    validation experiments are not used.
  - chromosomes: chr1, chr11, chr21 (fir_common.sh FIT_CHROMS: 'one large, one mid, one small',
    about 15 % of the genome); the challenge blacklist bins are deleted before the fit.
  - CANDI: the mean over 3 seeds (eic8_on_s0..s2) of max(exp(var/2) * sinh(mu), 0) per seed.
  - Average: the per-assay sum S of the training truth tracks (avgpool_train.tsv), leave-one-out:
    (S - Z) / (n - 1) when the target is in the pool (it is for all 133: loo = 1), else S / n.
Step B, per assay (hpc_fit_trainside.py, per_assay, tag 'floor'): ridge_fit of the 133 x 3
coefficient matrix on an intercept-only design ([1]; the intercept is not penalised), i.e. the
UNWEIGHTED MEAN of the per-target coefficients over the assay's training targets (every
experiment one vote). The R6 thin-assay fallback (fewer than 8 targets) does not apply to the
'floor' tag, so ATAC-seq (4 targets) keeps its own mean.
Step C: the per-assay coefficients are applied frozen to every blind experiment of that assay.
Contrast (same file): 'tcmse' pools the normal equations per assay instead of averaging the
per-target solutions; it weights loud tracks more and is NOT tcfloor.

The per-assay table below recomputes Step B from train_oracle.csv (mean of rawpair_b0..b2) and
puts it beside the betas.csv values; max_abs_diff is over the three coefficients.
"""


def cmd_tcfloor(a):
    out = Path(a.out)
    med = {}
    for e in ("candi.true.none", "candi.true.tcfloor", "candi.repro.none", "candi.repro.tcfloor"):
        for f in sorted(glob.glob(f"{PE}/{e}/*.csv")):
            g = _all23(f, ",")
            if g is not None:
                med.setdefault(e, {}).setdefault("all", []).append(g)
                med[e].setdefault(Path(f).stem[3:], []).append(g)
    keys = sorted({k for v in med.values() for k in v if k != "all"})
    rows = []
    for e, v in med.items():
        r = dict(entrant=e, board="moesm2", n=len(v["all"]), median_gwcorr=statistics.median(v["all"]))
        r.update({k: statistics.median(v[k]) for k in keys if k in v})
        rows.append(r)
    _write(out / "tcfloor.tsv", ["entrant", "board", "n", "median_gwcorr"] + keys, rows)

    by = {}
    with open(TRAIN_ORACLE) as fh:
        for r in csv.DictReader(fh):
            by.setdefault(r["assay_name"], []).append(
                [float(r[f"rawpair_b{i}"]) for i in range(3)] + [int(r["loo"])])
    betas = {}
    with open(BETAS) as fh:
        for r in csv.DictReader(fh):
            if r["rung"] == "tcfloor":
                betas[r["assay"]] = [float(r["b0"]), float(r["b1_candi"]), float(r["b2_average"])]
    lines = [TCFLOOR_RECIPE.format(max=MAX), "Step 1 (score tables, MOESM2 truth, all23, median "
             "over experiments):"]
    for r in rows:
        lines.append(f"  {r['entrant']:<22} n={r['n']:>2}  median gwcorr {r['median_gwcorr']:.4f}")
    lines += ["", "Step 2 (per-assay coefficients):",
              "assay\tn_train\tn_loo\tb0_mean\tb1_candi_mean\tb2_average_mean\t"
              "betas_b0\tbetas_b1_candi\tbetas_b2_average\tmax_abs_diff"]
    for asy in sorted(by):
        v = np.asarray(by[asy], np.float64)
        m = v[:, :3].mean(axis=0)
        b = betas.get(asy)
        diff = float(np.max(np.abs(m - np.asarray(b)))) if b else float("nan")
        lines.append("\t".join([asy, str(len(v)), str(int(v[:, 3].sum()))]
                               + [f"{x:.6f}" for x in m]
                               + ([f"{x:.6f}" for x in b] if b else ["", "", ""])
                               + [f"{diff:.2e}"]))
    (out / "TCFLOOR_NOTES.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines[-10:]))
    return 0


# ---------------------------------------------------------------------------- leak
LEAK_COLS = ["board", "track", "cell", "assay_name", "average_h5", "n_members",
             "same_cell_same_assay", "same_cell_any_member", "unknown_members",
             "dup_cells_in_group", "model_subtracts_own", "target_in_model_average",
             "rlog_stored_obs", "rlog_model_obs", "rlog_rebuilt_obs", "max_abs_model_minus_rebuilt",
             "note"]


def _leak_row(board, r, h5, rows):
    n, ids = avg_group(h5, r["assay_name"])
    cells = [rows[m]["cell"] if m in rows else None for m in ids]
    same = [m for m, c in zip(ids, cells) if c == r["cell"]]
    dup = len(cells) - len(set(cells))
    own_in_sum = r["measurement_id"] in ids
    # model view: the first same-cell member is subtracted (dataset.py, `mine[0]`); any second
    # same-cell member would stay in.
    leaks = len(same) > 1 or (own_in_sum and not same)
    return dict(board=board, track=r["track"], cell=r["cell"], assay_name=r["assay_name"],
                average_h5=h5, n_members=n, same_cell_same_assay=len(same),
                same_cell_any_member=int(bool(same)), unknown_members=sum(c is None for c in cells),
                dup_cells_in_group=dup, model_subtracts_own=int(bool(same)),
                target_in_model_average="yes" if leaks else "no",
                note=("target measurement is a member" if own_in_sum else ""))


def cmd_leak(a):
    rows = read_measurements(a.tables)
    out = []
    for r in C.read_index(a.index, board=a.board, scored_only=False):
        out.append(_leak_row(a.board, r, a.average, rows))
    if a.positive:
        out += positive_control(a.average, rows, a.positive)
    _write(Path(a.out) / f"leak_part_{C.cluster()}.tsv", LEAK_COLS, out)
    print(f"leak {a.board}: {sum(o['target_in_model_average'] == 'yes' for o in out)} of "
          f"{len(out)} rows with the target in the model's Average")
    return 0


POSITIVE_ASSAYS = ["H3K4me3", "H3K27ac", "H3K36me3", "H3K27me3", "DNase-seq"]


def positive_control(h5, rows, k, chrom="chr21"):
    """chr21, k training targets (first member of each of k assays): rlog of the target's own
    rate against the stored Average (target included), the model's view (target cell subtracted)
    and a leave-target-out Average rebuilt from the other members' counts."""
    out = []
    for assay in POSITIVE_ASSAYS[:k]:
        n, ids = avg_group(h5, assay)
        t = ids[0]
        tr = rows[t]
        tot = avg_sum(h5, assay, [chrom])[chrom]
        L = len(tot)
        obs = _pad(member_rate(tr, [chrom])[chrom], L)
        stored = tot / n
        model = loo_average(tot, obs, n)
        reb = np.zeros(L, np.float64)
        for m in ids:
            if rows[m]["cell"] != tr["cell"]:
                reb += _pad(member_rate(rows[m], [chrom])[chrom], L)
        reb /= (n - 1)
        out.append(dict(board="training", track=tr.get("eic_track") or t, cell=tr["cell"],
                        assay_name=assay, average_h5=h5, n_members=n, same_cell_same_assay=1,
                        same_cell_any_member=1, unknown_members=0,
                        dup_cells_in_group=len(ids) - len({rows[m]["cell"] for m in ids}),
                        model_subtracts_own=1, target_in_model_average="no",
                        rlog_stored_obs=C.pearson_log1p(stored, obs),
                        rlog_model_obs=C.pearson_log1p(model, obs),
                        rlog_rebuilt_obs=C.pearson_log1p(reb, obs),
                        max_abs_model_minus_rebuilt=float(np.max(np.abs(model - reb))),
                        note=f"positive control on {chrom}; measurement {t}"))
    return out


# ---------------------------------------------------------------------------- per-track jobs
def _task_row(index, board, k):
    rows = C.read_index(index, board=board, scored_only=True)
    if k >= len(rows):
        raise SystemExit(f"task {k}: only {len(rows)} scored {board} tracks")
    return rows[k]


ROUTE_COLS = ["track", "assay_code", "assay_name", "route", "n_bins", "r_avg_truth", "r_pred_truth",
              "r_pred_avg", "r_partial", "r_mean_blend", "board_gwcorr", "abs_diff_board",
              "avg_own_member", "avg_n"]


def cmd_route_track(a):
    """Validation only. The count-space Average of the target assay as the model reads it, scaled
    to the target's depth (rate x depth_reads / 1e6), through the entry's own conversion
    (t399 score_ext.convert_ext: signal_track(..., mode='plug_in', counting='extended'), the
    entry's covariates row and control), then scored against the validation truth."""
    r = _task_row(a.index, "validation", a.task)
    import h5py
    os.environ.setdefault("EIC_CLUSTER", C.cluster())   # run_score.sh's switch (score_entry.FIR)
    from t399 import score_ext as SX                   # frozen scorer: sets SE.convert
    SE = SX.SE
    t = r["track"]
    entry = Path(r["pred_raw"]).parents[2]
    cov = SE.read_cov(str(entry / "covariates.tsv"), t)
    if float(cov["depth_reads"]) != float(r["depth_reads"]):
        raise SystemExit(f"{t}: covariates depth {cov['depth_reads']} != index {r['depth_reads']}")
    rows = read_measurements(TABLES["validation"])
    avg, own, n = model_average(r["average_h5"], r["assay_name"], r["cell"], rows)
    out = Path(a.out)
    tmp = Path(os.environ.get("SLURM_TMPDIR", out / "tmp")) / f"avgpred_{t}"
    (tmp / "counts").mkdir(parents=True, exist_ok=True)
    with h5py.File(tmp / "counts" / f"{t}.h5", "w") as f:
        g = f.create_group("mu")
        for c in C.CHROMS23:
            g.create_dataset(c, data=(avg[c] * (float(r["depth_reads"]) / 1e6)).astype(np.float32))
    raw = out / "avg_raw" / t / f"{t}.npy"
    raw.parent.mkdir(parents=True, exist_ok=True)
    SX.convert_ext(str(tmp), cov, raw, "plug_in", 1e-6)
    truth = C.load_truth(r["truth_cache"], t)
    xp, y = C.scorer_bins(C.load_signal(r["pred_raw"]), truth)
    xa, y2 = C.scorer_bins(C.load_signal(str(raw)), truth)
    if xp.shape != xa.shape:
        raise SystemExit(f"{t}: prediction {xp.shape} vs Average {xa.shape} scorer bins")
    rpt = C.pearson(xp, y)
    row = dict(track=t, assay_code=r["assay_code"], assay_name=r["assay_name"], route=r["route"],
               n_bins=int(xp.shape[0]), r_avg_truth=C.pearson(xa, y), r_pred_truth=rpt,
               r_pred_avg=C.pearson(xp, xa), r_partial=partial_r(xp, y, xa),
               r_mean_blend=mean_blend_r(xp, xa, y), board_gwcorr=r["board_gwcorr"],
               abs_diff_board=abs(rpt - r["board_gwcorr"]) if r["board_gwcorr"] is not None else None,
               avg_own_member=own or "", avg_n=n)
    _write(out / "rows" / f"route_{t}.tsv", ROUTE_COLS, [row])
    print(row)
    return 0


PREDAVG_COLS = ["track", "assay_code", "assay_name", "n_bins", "r_pred_avg", "rlog_pred_avg",
                "avg_own_member", "avg_n"]


def cmd_pred_avg_track(a):
    """Blind. The capped entry's predicted mean mu against the blind Average as the model reads
    it; blacklist deleted; no truth is opened."""
    r = _task_row(a.index, "blind", a.task)
    rows = read_measurements(TABLES["blind"])
    avg, own, n = model_average(r["average_h5"], r["assay_name"], r["cell"], rows)
    mu = C.load_counts(r["pred_counts"], "mu")
    x, y = paired_bl(mu, avg)
    row = dict(track=r["track"], assay_code=r["assay_code"], assay_name=r["assay_name"],
               n_bins=int(x.shape[0]), r_pred_avg=C.pearson(x, y),
               rlog_pred_avg=C.pearson_log1p(x, y), avg_own_member=own or "", avg_n=n)
    _write(Path(a.out) / "rows" / f"predavg_{r['track']}.tsv", PREDAVG_COLS, [row])
    print(row)
    return 0


def _read_rows(pattern):
    out = []
    for f in sorted(glob.glob(pattern)):
        with open(f) as fh:
            out += list(csv.DictReader(fh, delimiter="\t"))
    return out


def route_summary(rows):
    """Paired bootstrap (common.paired_bootstrap) of the per-track differences."""
    out = []
    for name, col in (("r_avg_truth - r_pred_truth", "r_avg_truth"),
                      ("r_mean_blend - r_pred_truth", "r_mean_blend"),
                      ("r_partial - r_pred_truth (oracle)", "r_partial")):
        d = np.array([float(r[col]) - float(r["r_pred_truth"]) for r in rows], np.float64)
        med, lo, hi = C.paired_bootstrap(d)
        out.append(dict(contrast=name, n_tracks=int(np.sum(~np.isnan(d))), median_delta=med,
                        ci_lo=lo, ci_hi=hi, effect="yes" if (lo > 0 or hi < 0) else "no",
                        n_positive=int(np.sum(d > 0))))
    for col in ("r_pred_truth", "r_avg_truth", "r_mean_blend", "r_partial", "r_pred_avg"):
        v = np.array([float(r[col]) for r in rows])
        out.append(dict(contrast=f"median {col}", n_tracks=len(v), median_delta=float(np.median(v))))
    return out


SUMMARY_COLS = ["contrast", "n_tracks", "median_delta", "ci_lo", "ci_hi", "effect", "n_positive"]


def cmd_collect(a):
    out = Path(a.out)
    if a.kind == "route":
        rows = _read_rows(str(out / "rows" / "route_*.tsv"))
        _write(out / "average_route_val.tsv", ROUTE_COLS, rows)
        _write(out / "average_route_summary_val.tsv", SUMMARY_COLS, route_summary(rows))
    else:
        rows = _read_rows(str(out / "rows" / "predavg_*.tsv"))
        _write(out / "pred_vs_average_blind.tsv", PREDAVG_COLS, rows)
    print(f"collect {a.kind}: {len(rows)} tracks")
    return 0


# ---------------------------------------------------------------------------- merge (laptop)
ASSAYS = ["M01", "M02", "M16", "M17", "M18", "M20", "M22", "M29"]


def entrant_medians(long_rows, scored: dict):
    """{(entrant, board): row} medians over the experiments the board scores for miniCANDI
    (`scored[board]` = set of tracks), per assay too."""
    acc = {}
    for r in long_rows:
        if r["experiment"] not in scored[r["board"]] or r["gwcorr"] in ("", "nan", None):
            continue
        acc.setdefault((r["entrant"], r["board"]), []).append((r["assay"], float(r["gwcorr"])))
    out = []
    for (e, b), v in sorted(acc.items(), key=lambda kv: (kv[0][1], kv[0][0])):
        row = dict(entrant=e, board=b, median_gwcorr=float(np.median([g for _, g in v])), n=len(v))
        for asy in ASSAYS:
            g = [x for s, x in v if s == asy]
            row[asy] = float(np.median(g)) if g else None
        out.append(row)
    return out


def leak_answer(rows, dataset_py):
    """The answer row: a training target's own cell is subtracted from the Average it reads."""
    text = Path(dataset_py).read_text().splitlines()
    hit = [i + 1 for i, s in enumerate(text) if 'mine = [m for m in summed if self.rows[m]["cell"] == cell]' in s]
    sub = [i + 1 for i, s in enumerate(text) if s.strip() == "s -= rate"]
    code = (f"tools/minicandi/dataset.py L{hit[0] if hit else '?'} (own = the summed member of the "
            f"window's cell) and L{sub[0] if sub else '?'} (s -= rate; n -= 1)")
    pos = [r for r in rows if r["board"] == "training"]
    pos_ok = all(float(r["max_abs_model_minus_rebuilt"] or "nan") < 1e-3 for r in pos) and pos
    targets = [r for r in rows if r["board"] in ("validation", "blind")]
    n_leak = sum(r["target_in_model_average"] == "yes" for r in targets)
    yes = n_leak > 0 or (pos and not pos_ok)
    return dict(board="answer", track="target cell in training-time Average",
                target_in_model_average="yes" if yes else "no",
                note=(f"{code}; {n_leak} of {len(targets)} validation and blind targets have a "
                      f"same-cell member left in the model's Average; positive control "
                      f"{'model view == rebuilt leave-target-out' if pos_ok else 'NOT confirmed'} "
                      f"on {len(pos)} training targets"))


def cmd_merge(a):
    d = Path(a.dir)
    scored = {"moesm2": set(), "moesm4": set(), "validation": set()}
    for r in C.read_index(a.index, scored_only=True):
        for b in (("moesm2", "moesm4") if r["board"] == "blind" else ("validation",)):
            scored[b].add(r["track"])
    long_rows = _read_rows(str(d / "entrants_long_*.tsv"))
    med = entrant_medians(long_rows, scored)
    _write(d / "entrants_gwcorr.tsv", ["entrant", "board", "median_gwcorr", "n"] + ASSAYS, med)
    leak = _read_rows(str(d / "leak_part_*.tsv"))
    leak.append(leak_answer(leak, Path(a.repo) / "tools" / "minicandi" / "dataset.py"))
    _write(d / "average_leak.tsv", LEAK_COLS, leak)
    val = [m for m in med if m["board"] == "validation"
           and m["entrant"] not in ("miniCANDI", "floor", "Avocado_train_only_ours")]
    best = max(val, key=lambda m: m["median_gwcorr"]) if val else None
    print(f"merge: {len(med)} entrant rows; best round-1 validation entry "
          f"{best['entrant'] if best else '?'} {best['median_gwcorr'] if best else float('nan'):.4f}; "
          f"leak answer {leak[-1]['target_in_model_average']}")
    return 0


# ---------------------------------------------------------------------------- main
def main(argv=None):
    ap = argparse.ArgumentParser(description="t406 D3 baselines")
    sp = ap.add_subparsers(dest="cmd", required=True)
    for name, fn in (("entrants-nibi", cmd_entrants_nibi), ("entrants-fir", cmd_entrants_fir)):
        p = sp.add_parser(name)
        p.add_argument("--index", required=True)
        p.add_argument("--out", required=True)
        p.set_defaults(fn=fn)
    p = sp.add_parser("tcfloor")
    p.add_argument("--out", required=True)
    p.set_defaults(fn=cmd_tcfloor)
    p = sp.add_parser("leak")
    p.add_argument("--index", required=True)
    p.add_argument("--board", required=True, choices=["blind", "validation"])
    p.add_argument("--average", required=True)
    p.add_argument("--tables", required=True)
    p.add_argument("--positive", type=int, default=0)
    p.add_argument("--out", required=True)
    p.set_defaults(fn=cmd_leak)
    for name, fn in (("route-track", cmd_route_track), ("pred-avg-track", cmd_pred_avg_track)):
        p = sp.add_parser(name)
        p.add_argument("--index", required=True)
        p.add_argument("--task", type=int, required=True)
        p.add_argument("--out", required=True)
        p.set_defaults(fn=fn)
    p = sp.add_parser("collect")
    p.add_argument("--kind", required=True, choices=["route", "predavg"])
    p.add_argument("--out", required=True)
    p.set_defaults(fn=cmd_collect)
    p = sp.add_parser("merge")
    p.add_argument("--index", required=True)
    p.add_argument("--dir", required=True)
    p.add_argument("--repo", required=True)
    p.set_defaults(fn=cmd_merge)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
