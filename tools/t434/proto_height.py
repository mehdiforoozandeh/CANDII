"""t434 next/proto_height: diagnosis of two height faults of the final models. No blind row is read.

Fault 1: accessibility renderings are too low at the top. Fault 2: paired-end histone renderings
are too tall. Every command refuses a row whose in_eic is not train or val.

    python -m tools.t434.proto_height libs --tables T --done D1,D2 --out libs.tsv
        Training libraries for the widened hidden-library check: every accessibility training
        experiment, every paired-end and mixed-run-type histone training experiment, and 3
        single-end training experiments of each assay that has a paired-end one. A library needs
        another training assay in its cell. Tracks with a finished core in a --done dir are left out.
    python -m tools.t434.proto_height tablestat --tables T --mm-table M --out rows.tsv [--procs n]
        One row per pooled base (and DNase-seq nodedup) measurement, train and val: the count
        total over chr1..22 and X against depth x extsize / 25 (`unit_ratio`: 1 when the table
        counts one extended tag per recorded read), and the observed core (count x G / (T d)) on
        chr1, chr8, chr21: mean, top-1 % mean, top-0.1 % mean, maximum, share of empty bins.
    python -m tools.t434.proto_height corestat --tracks tracks.tsv --task-id i --per n
        --sources seed0=DIR,seed1=DIR,... --tables T --truth-roots R1,R2 --avg-ctl H5 --out DIR
        One library (tracks.tsv: a `track` column; its core is DIR/<track>.h5 of each source).
        Count space: mu = tools.t434.recipe.counts(core) at the RECORDED processing (no tag cap)
        against the library's own counts. Signal space: tools.t434.recipe.render with and without
        the run-type tag cap against the official signal track of the first truth root that holds
        it. Blacklist bins deleted, chromosomes concatenated. Writes DIR/<track>.tsv, one row per
        source and one for the mean of the sources' cores (`ens`).
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import sys
import time
from pathlib import Path

CHROMS = ("chr1", "chr8", "chr21")
ALL = tuple(f"chr{i}" for i in range(1, 23)) + ("chrX",)
G_BP = 2.7e9
OK_ROLES = ("train", "val")
PE = ("paired-ended", "paired", "pe")
TS_COLS = ("measurement_id", "eic_track", "in_eic", "cell", "assay", "assay_class", "run_type",
           "read_length", "lab", "view", "depth_reads", "depth_fragments", "extsize", "total",
           "unit_ratio", "unit_ratio_frag", "n_bins", "frac_zero", "core_mean", "core_top1",
           "core_top01", "core_max", "count_top1", "count_max")
CS_COLS = ("track", "measurement_id", "in_eic", "cell", "assay", "assay_class", "run_type", "lab",
           "tags", "tags_cap", "extsize", "source", "n", "mu_mean", "y_mean", "ratio_mean",
           "ratio_at_true_top1", "ratio_top1", "ratio_top01", "ratio_at_true_top01", "r_count",
           "calib_pred_top1", "calib_pred_top01", "calib_pred_top10", "v_top1", "v_max", "yv_top1", "yv_max", "frac_y_zero", "n_size_median",
           "v_q999", "v_q9999", "v_n90", "v_n50", "yv_q999", "yv_q9999", "sig_chroms",
           "sig_n", "sig_x_mean", "sig_y_mean", "sig_ratio_mean", "sig_ratio_top1", "sig_x_max",
           "sig_y_max", "sig_r", "sig_mse", "sig_var_y", "nocap_ratio_mean", "nocap_ratio_top1",
           "nocap_mse", "nocap_r")


def log(msg):
    print(f"[proto_height {time.strftime('%H:%M:%S')}] {msg}", file=sys.stderr, flush=True)


def read_tsv(path) -> list[dict]:
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path, cols, rows) -> None:
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    tmp = Path(str(path) + ".tmp")
    with open(tmp, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    tmp.replace(path)


def view(mid: str) -> str:
    return mid.split(".", 2)[2]


def base_rows(tables) -> list[dict]:
    """Pooled base rows of train and val experiments (never blind), one per (eic_track): the
    uniform layer before the native one."""
    rows = [r for r in read_tsv(Path(tables) / "measurements.tsv")
            if r["in_eic"] in OK_ROLES and r["unit"] == "pooled" and r["arm_knob"] == ""
            and view(r["measurement_id"]).endswith(".base") and r["layer"] in ("uniform", "native")]
    best = {}
    for r in sorted(rows, key=lambda r: (r["layer"] != "uniform", r["measurement_id"])):
        best.setdefault(r["eic_track"] or r["measurement_id"], r)
    return list(best.values())


def top_mean(x, frac: float) -> float:
    import numpy as np
    k = max(1, int(x.size * frac))
    return float(np.partition(x, x.size - k)[x.size - k:].mean())


# ---------------------------------------------------------------------------- libs
def cmd_libs(a) -> int:
    rows = [r for r in base_rows(a.tables) if r["in_eic"] == "train" and r["eic_track"]]
    cells = {}
    for r in rows:
        if r["assay_class"] != "control":
            cells.setdefault(r["cell"], set()).add(r["assay"])
    done = {p.name[:-3] for d in (a.done.split(",") if a.done else []) for p in Path(d).glob("*.h5")
            if Path(str(p) + ".done").exists()}
    hist = [r for r in rows if r["assay_class"] in ("narrow_histone", "broad_histone")]
    pe_assays = sorted({r["assay"] for r in hist if r["run_type"] == "paired-ended"})
    pick = [r for r in rows if r["assay_class"].startswith("accessibility")]
    pick += [r for r in hist if r["run_type"] != "single-ended"]
    for s in pe_assays:
        se = sorted((r for r in hist if r["assay"] == s and r["run_type"] == "single-ended"),
                    key=lambda r: r["cell"])
        pick += se[:: max(1, len(se) // 3)][:3]
    out, seen = [], set()
    for r in pick:
        t = r["eic_track"]
        if t in seen or t in done or len(cells.get(r["cell"], ())) < 2:
            continue
        seen.add(t)
        out.append({"target": r["measurement_id"], "assay": r["assay"], "cell": r["cell"], "track": t,
                    "run_type": r["run_type"], "lab": r["lab"]})
    write_tsv(a.out, ("target", "assay", "cell", "track", "run_type", "lab"), out)
    log(f"wrote {a.out}: {len(out)} libraries ({len(done)} tracks already done)")
    return 0


# ---------------------------------------------------------------------------- tablestat
def _tablestat_one(job) -> dict:
    import h5py
    import numpy as np
    r, d = job
    path = r["counts_path"]
    assert path.startswith("h5:"), path
    T = float(r["depth_reads"])
    total, parts = 0.0, []
    with h5py.File(path[3:], "r") as f:
        for c in ALL:
            if c not in f:
                continue
            x = f[c][:]
            total += float(x.sum(dtype=np.float64))
            if c in CHROMS:
                parts.append(x.astype(np.float64))
    y = np.concatenate(parts)
    core = y * G_BP / (T * d)
    fr = float(r["depth_fragments"]) if r["depth_fragments"] else float("nan")
    return {**{k: r[k] for k in ("measurement_id", "eic_track", "in_eic", "cell", "assay",
                                 "assay_class", "run_type", "read_length", "lab", "depth_reads",
                                 "depth_fragments")},
            "view": view(r["measurement_id"]), "extsize": d, "total": total,
            "unit_ratio": total * 25.0 / (T * d), "unit_ratio_frag": total * 25.0 / (fr * d),
            "n_bins": y.size, "frac_zero": float((y == 0).mean()), "core_mean": float(core.mean()),
            "core_top1": top_mean(core, 0.01), "core_top01": top_mean(core, 0.001),
            "core_max": float(core.max()), "count_top1": top_mean(y, 0.01),
            "count_max": float(y.max())}


def cmd_tablestat(a) -> int:
    from multiprocessing import Pool
    mm = {r["measurement_id"]: float(r["extsize"]) for r in read_tsv(a.mm_table)}
    rows = base_rows(a.tables)
    by = {r["measurement_id"]: r for r in read_tsv(Path(a.tables) / "measurements.tsv")}
    extra = []
    for r in rows:
        if r["assay"] == "DNase-seq":
            nd = by.get(r["measurement_id"][:-len("base")] + "nodedup")
            if nd is not None and nd["in_eic"] in OK_ROLES:
                extra.append(nd)
    jobs = [(r, mm.get(r["measurement_id"], 150.0)) for r in rows + extra]
    assert all(r["in_eic"] in OK_ROLES for r, _ in jobs)
    log(f"{len(jobs)} measurements")
    with Pool(int(a.procs)) as pool:
        out = []
        for i, row in enumerate(pool.imap_unordered(_tablestat_one, jobs)):
            out.append(row)
            if i % 25 == 0:
                log(f"{i + 1} / {len(jobs)}")
    out.sort(key=lambda r: (r["assay_class"], r["assay"], r["eic_track"], r["view"]))
    write_tsv(a.out, TS_COLS, out)
    log(f"wrote {a.out}")
    return 0


# ---------------------------------------------------------------------------- corestat
def _pearson(a, b) -> float:
    import numpy as np
    a = a - a.mean()
    b = b - b.mean()
    d = math.sqrt(float(np.dot(a, a)) * float(np.dot(b, b)))
    return float(np.dot(a, b)) / d if d > 0 else float("nan")


def _del(x, ids):
    import numpy as np
    if ids is None or not len(ids):
        return np.asarray(x)
    return np.delete(np.asarray(x), ids[ids < len(x)])


def cmd_corestat(a) -> int:
    import h5py
    import numpy as np
    from tools.t406 import common as C
    from tools.t434 import recipe as RC
    tracks = read_tsv(a.tracks)[a.task_id * a.per:(a.task_id + 1) * a.per]
    srcs = dict(s.split("=", 1) for s in a.sources.split(","))
    bl = C.blacklist()
    chroms = a.chroms.split(",")
    avg = None
    for t in tracks:
        track = t["track"]
        out = Path(a.out) / f"{track}.tsv"
        if out.is_file():
            log(f"skip: {out} exists")
            continue
        members, attrs = {}, None
        for name, d in srcs.items():
            for one in d.split("|"):             # the first dir that holds a finished core
                try:
                    attrs, members[name] = RC.load_core(Path(one) / f"{track}.h5", chroms)
                    break
                except (FileNotFoundError, KeyError, OSError) as e:
                    log(f"{track}: source {name} not in {one} ({e})")
        if not members:
            continue
        mid = json.loads(attrs["request_json"])["measurement_id"]
        row = RC.target_row_by_id(a.tables, mid)
        full = next(r for r in read_tsv(Path(a.tables) / "measurements.tsv")
                    if r["measurement_id"] == mid)
        if full["in_eic"] not in OK_ROLES:
            raise SystemExit(f"{mid}: role {full['in_eic']} is refused")
        cls = row["assay_class"]
        rec = RC.processing_for(row, "recorded")
        cap = RC.apply_tag_cap(rec, cls)
        with h5py.File(full["counts_path"][3:], "r") as f:
            yc = np.concatenate([_del(f[c][:], bl.get(c)) for c in chroms]).astype(np.float64)
        root = next((r for r in a.truth_roots.split(",")
                     if (Path(r) / "truth" / track).is_dir()), None)
        sc = [] if root is None else [c for c in chroms
                                      if (Path(root) / "truth" / track / f"{c}.npy").is_file()]
        truth = {c: np.load(Path(root) / "truth" / track / f"{c}.npy") for c in sc} if sc else None
        if rec.control == "mixed" and avg is None:
            avg = h5py.File(a.avg_ctl, "r")
        avg_ctl = {c: RC._avg_ctl(avg if rec.control == "mixed" else None, c, row["cell"])
                   for c in chroms}
        sources = dict(members)
        if len(members) > 1:
            ks = list(members)
            sources["ens"] = {c: tuple(
                None if members[ks[0]][c][j] is None else
                np.mean([np.asarray(members[k][c][j], np.float64) for k in ks], 0)
                for j in range(3)) for c in chroms}
        ytop1 = yc >= np.partition(yc, yc.size - max(1, yc.size // 100))[yc.size - max(1, yc.size // 100)]
        k01 = max(1, yc.size // 1000)
        ytop01 = yc >= np.partition(yc, yc.size - k01)[yc.size - k01]
        yv = yc * G_BP / (rec.tags * rec.frag_len)
        rows = []
        for sname, core in sources.items():
            mu = np.concatenate([_del(RC.counts(core[c][0], core[c][1], rec), bl.get(c)) for c in chroms])
            v = np.concatenate([_del(core[c][0], bl.get(c)) for c in chroms]).astype(np.float64)
            nsz = np.concatenate([_del(core[c][1], bl.get(c)) for c in chroms])
            n = min(mu.size, yc.size)
            assert abs(mu.size - yc.size) <= 3, (mu.size, yc.size)
            d = {"track": track, "measurement_id": mid, "in_eic": full["in_eic"], "cell": row["cell"],
                 "assay": row["assay"], "assay_class": cls, "run_type": full["run_type"],
                 "lab": full["lab"], "tags": rec.tags, "tags_cap": cap.tags, "extsize": rec.frag_len,
                 "source": sname, "n": n, "mu_mean": float(mu.mean()), "y_mean": float(yc.mean()),
                 "ratio_mean": float(mu.mean() / yc.mean()),
                 "ratio_at_true_top1": float(mu[:n][ytop1[:n]].mean() / yc[:n][ytop1[:n]].mean()),
                 "ratio_at_true_top01": float(mu[:n][ytop01[:n]].mean() / yc[:n][ytop01[:n]].mean()),
                 "ratio_top1": top_mean(mu, 0.01) / top_mean(yc, 0.01),
                 "ratio_top01": top_mean(mu, 0.001) / top_mean(yc, 0.001),
                 **{f"calib_pred_{nm}": float(mu[:n][sel].mean() / max(yc[:n][sel].mean(), 1e-12))
                    for nm, fr in (("top1", 0.01), ("top01", 0.001), ("top10", 0.1))
                    for sel in [mu[:n] >= np.partition(mu[:n], n - max(1, int(n * fr)))[n - max(1, int(n * fr))]]},
                 "r_count": _pearson(mu[:n], yc[:n]), "v_top1": top_mean(v, 0.01),
                 "v_max": float(v.max()), "yv_top1": top_mean(yv, 0.01), "yv_max": float(yv.max()),
                 "frac_y_zero": float((yc == 0).mean()), "n_size_median": float(np.median(nsz)),
                 "v_q999": float(np.quantile(v, 0.999)), "v_q9999": float(np.quantile(v, 0.9999)),
                 "v_n90": int((v > 0.9 * v.max()).sum()), "v_n50": int((v > 0.5 * v.max()).sum()),
                 "yv_q999": float(np.quantile(yv, 0.999)), "yv_q9999": float(np.quantile(yv, 0.9999)),
                 "sig_chroms": ",".join(sc)}
            if truth is not None:
                for tag, proc in (("sig", cap), ("nocap", rec)):
                    xs, ys = [], []
                    for c in sc:
                        xc = _del(RC.render(*core[c], proc, math.inf, avg_ctl[c]), bl.get(c))
                        tc = np.asarray(truth[c], np.float64)
                        assert abs(xc.size - tc.size) <= 1, (c, xc.size, tc.size)
                        m = min(xc.size, tc.size)
                        xs.append(xc[:m].astype(np.float64))
                        ys.append(tc[:m])
                    x, y = np.concatenate(xs), np.concatenate(ys)
                    m = x.size
                    e = {"ratio_mean": float(x.mean() / y.mean()),
                         "ratio_top1": top_mean(x, 0.01) / top_mean(y, 0.01),
                         "mse": float(np.mean((x - y) ** 2)), "r": _pearson(x, y)}
                    d.update({f"{tag}_{k}": val for k, val in e.items()})
                    if tag == "sig":
                        d.update(sig_n=m, sig_x_mean=float(x.mean()), sig_y_mean=float(y.mean()),
                                 sig_x_max=float(x.max()), sig_y_max=float(y.max()),
                                 sig_var_y=float(y.var()))
            rows.append(d)
            log(f"{track} {sname}: count mean ratio {d['ratio_mean']:.3f} top1 {d['ratio_top1']:.3f} "
                f"signal top1 {d.get('sig_ratio_top1', float('nan')):.3f}")
        write_tsv(out, CS_COLS, rows)
    return 0


def cmd_ckptstat(a) -> int:
    """The Pearson statistics l_a and r_a (per track) and the head's track bias of each run."""
    import torch
    sys.path.insert(0, str(Path(a.kit) / "tools"))
    from minicandi import contract as K
    rows = []
    for run in a.runs.split(","):
        sd = torch.load(Path(run) / "ckpt.pt", map_location="cpu", weights_only=False)
        sd = sd.get("model", sd.get("state_dict", sd))
        lam = next(v for k, v in sd.items() if k.endswith("transform.lam"))
        r = next(v for k, v in sd.items() if k.endswith("transform.r"))
        tb = next(v for k, v in sd.items() if k.endswith("nb.track_bias"))
        for i, t in enumerate(K.TRACKS):
            rows.append({"run": run, "track": t, "lam": float(lam[i]), "r": float(r[i]),
                         "bias_eta": float(tb[i, 0]), "bias_logn": float(tb[i, 1])})
    write_tsv(a.out, ("run", "track", "lam", "r", "bias_eta", "bias_logn"), rows)
    return 0


def cmd_collect(a) -> int:
    """One table of every <track>.tsv under the named dirs, with a leading `set` column."""
    out = []
    for item in a.dirs.split(","):
        name, d = item.split("=", 1)
        for f in sorted(Path(d).glob("*.tsv")):
            out += [{"set": name, **r} for r in read_tsv(f)]
    write_tsv(a.out, ("set",) + CS_COLS, out)
    log(f"wrote {a.out}: {len(out)} rows")
    return 0


def main(argv=None) -> int:
    p = argparse.ArgumentParser(prog="tools.t434.proto_height")
    sub = p.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("libs")
    s.add_argument("--tables", required=True)
    s.add_argument("--done", default="")
    s.add_argument("--out", required=True)
    s.set_defaults(f=cmd_libs)
    s = sub.add_parser("tablestat")
    s.add_argument("--tables", required=True)
    s.add_argument("--mm-table", required=True)
    s.add_argument("--out", required=True)
    s.add_argument("--procs", type=int, default=4)
    s.set_defaults(f=cmd_tablestat)
    s = sub.add_parser("corestat")
    s.add_argument("--tracks", required=True)
    s.add_argument("--task-id", type=int, default=0)
    s.add_argument("--per", type=int, default=1)
    s.add_argument("--sources", required=True)
    s.add_argument("--tables", required=True)
    s.add_argument("--truth-roots", required=True)
    s.add_argument("--avg-ctl", required=True)
    s.add_argument("--chroms", default=",".join(CHROMS))
    s.add_argument("--out", required=True)
    s.set_defaults(f=cmd_corestat)
    s = sub.add_parser("collect")
    s.add_argument("--dirs", required=True)
    s.add_argument("--out", required=True)
    s.set_defaults(f=cmd_collect)
    s = sub.add_parser("ckptstat")
    s.add_argument("--kit", required=True)
    s.add_argument("--runs", required=True)
    s.add_argument("--out", required=True)
    s.set_defaults(f=cmd_ckptstat)
    a = p.parse_args(argv)
    return a.f(a)


if __name__ == "__main__":
    sys.exit(main())
