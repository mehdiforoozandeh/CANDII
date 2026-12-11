"""t406 PF1b: truth caches of the PE fold and of the out-of-fold fit targets, the normalized-truth
analog, and the p-value Average pool (plan amendment "PE fold round", chunk PF1b).

Lists (derived here, not read from PF1a's files; out-of-fold rule items 1-2, fold rule items 1-5):
  fold    the 15 experiments of pefold/HOLDOUT_EXPERIMENTS.txt; 14 are scored (an experiment is
          scored when its assay keeps a pool member; ENCSR536SZD, H3F3A, does not).
  pool    the 236 pooled base non-control training experiments of eic_v1_3_2 outside the fold
          (249 - 13). A pooled base row: unit pooled, no arm, id ending `.base` (uniform layer
          preferred, else native). The fit targets of the stack.
  target  of a fold experiment: its pooled base row, else its pooled `se` row (ENCSR521AIV, the
          eval set's own target row). Its truth is the official EIC bigWig of its eic_track.
  se view of a fold experiment: its pooled `se` row when present, else the pooled base row when its
          run_type is single-ended, else none.

Products under ROOT (/scratch/mforooz/t406/pefold):
  truth/pefold/       score cache of the 14 scored fold tracks, genome-wide (eic_score.prepare_truth
                      over truth/pefold_links/, symlinks to the official bigWigs)
  truth/oof/          score cache of the 236 pool tracks on chr1, chr11, chr21 only (eic_score
                      bin_bigwig + apply_blacklist, float32, as eic_score._bin_truth_one); chr21 is
                      written last and marks completion
  truth/pefold_norm/  normalized-truth analog of the 14 tracks (report only): the se view through the
                      floor conversion (score_ext convert_ext, plug_in, eps 1e-6, observed control,
                      extsize from ext.tsv), blacklist deleted, then quantile-normalized to the
                      assay's reference (pavg/<assay>/qref.npy); raw floor tracks in floor/
  pavg/<assay>/       <chrom>.npy = float64 per-bin sum over the pool members of the assay, on the
                      scorer grid (blacklist deleted); members.txt (track, experiment per line); for
                      a genome-wide assay also qref.npy = mean over members of the sorted values at
                      a fixed sample of 1,000,000 bins (seed 0) of the concatenated 23-chromosome
                      grid; DONE. Mean = sum / n; leave-one-out mean of member k = (sum - y_k) / (n - 1).
                      Genome-wide for the assays of the 14 scored fold targets and of the 43 sparse
                      targets, chr1/chr11/chr21 for every other assay.

    python -m tools.t406.pe_truth index  [--root R] --tables T --holdout H --assignment A --out tsv
    python -m tools.t406.pe_truth truth  --set pefold|oof [--task i --ntasks n] ...
    python -m tools.t406.pe_truth pavg   [--task i | --assay A] ...
    python -m tools.t406.pe_truth norm   [--task i | --track C##M##] ...
    python -m tools.t406.pe_truth check  --what format|floor|pavg ...
`index` is stdlib only (Fir login python3); the other modes need the scorer environment.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import os
import sys
import time
from pathlib import Path

ROOT = "/scratch/mforooz/t406/pefold"
TABLES = "/project/def-maxwl/mforooz/ONION/tables/eic_v1_3_2"
EIC = "/project/6014832/mforooz/DATA_EIC_SYNAPSE"
EICX_VAL_CACHE = "/scratch/mforooz/eicx/val/score_cache"          # format check reference
VAL_FLOOR_RAW = "/scratch/mforooz/t399/entry/val_floor/raw"        # floor check reference
CHROMS3 = ("chr1", "chr11", "chr21")
CHROMS23 = tuple(f"chr{i}" for i in range(1, 23)) + ("chrX",)
SAMPLE_N = 1_000_000
SAMPLE_SEED = 0
EPS = 1e-6
N_POOL = 236
N_FOLD = 15
INDEX_COLS = ("set", "track", "experiment", "assay", "bigwig", "chroms", "n_bins", "sha256_chr21")
FORMAT_TRACK = "C25M21"            # a validation track present in the eicx cache
FLOOR_TRACK = "C25M26"             # its se view is the val_floor entry's own counts


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


# ---------------------------------------------------------------------------- lists (stdlib)
def read_tsv(path) -> list[dict]:
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_holdout(path) -> list[dict]:
    out = []
    for line in Path(path).read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        e, cell, assay, role = line.split("\t")[:4]
        out.append({"experiment": e, "cell": cell, "assay": assay, "role": role})
    return out


def _pooled(r, arm) -> bool:
    return (r["unit"] == "pooled" and (r.get("arm_knob") or "") == ("" if arm == "base" else arm)
            and r["measurement_id"].endswith("." + arm))


def _pick(rows):
    """The uniform-layer row, else the native one, else the first."""
    by = {r["layer"]: r for r in rows}
    return by.get("uniform") or by.get("native") or rows[0]


def pooled_rows(rows, arm) -> dict:
    """{experiment: the pooled `arm` row (base or se)}, uniform layer preferred."""
    g = {}
    for r in rows:
        if _pooled(r, arm):
            g.setdefault(r["experiment"], []).append(r)
    return {e: _pick(v) for e, v in g.items()}


def pool(rows, fold_exps) -> list[dict]:
    """Pooled base non-control training rows outside the fold, sorted by (assay, experiment)."""
    base = pooled_rows(rows, "base")
    out = [r for e, r in base.items() if r["in_eic"] == "train" and r["assay_class"] != "control"
           and e not in fold_exps]
    return sorted(out, key=lambda r: (r["assay"], r["experiment"]))


def track_of(r) -> str:
    return (r.get("eic_track") or "").strip()


def fold_targets(rows, holdout, pool_assays) -> list[dict]:
    """One dict per fold experiment, in hold-out file order."""
    base, se = pooled_rows(rows, "base"), pooled_rows(rows, "se")
    out = []
    for h in holdout:
        e = h["experiment"]
        tgt = base.get(e) or se.get(e)
        if tgt is None:
            raise ValueError(f"{e}: no pooled base or se row")
        if tgt["assay"] != h["assay"] or tgt["cell"] != h["cell"]:
            raise ValueError(f"{e}: tables say {tgt['cell']} {tgt['assay']}, hold-out list says "
                             f"{h['cell']} {h['assay']}")
        if e in se:
            sv = se[e]
        elif e in base and base[e]["run_type"] == "single-ended":
            sv = base[e]
        else:
            sv = None
        split = "training_data" if tgt["in_eic"] == "train" else "validation_data"
        out.append({"experiment": e, "track": track_of(tgt), "cell": tgt["cell"],
                    "assay": tgt["assay"], "assay_class": tgt["assay_class"],
                    "in_eic": tgt["in_eic"], "target_measurement_id": tgt["measurement_id"],
                    "scored": int(tgt["assay"] in pool_assays),
                    "se_view": sv["measurement_id"] if sv else "", "split": split})
    return out


def sparse_assays(assignment, rows) -> set:
    by = {r["measurement_id"]: r for r in rows}
    return {by[a["measurement_id"]]["assay"] for a in read_tsv(assignment)}


def pavg_scope(pool_rows_, fold, sparse) -> dict:
    """{assay: chroms} for every assay with a pool member."""
    gw = {f["assay"] for f in fold if f["scored"]} | set(sparse)
    return {a: (CHROMS23 if a in gw else CHROMS3) for a in sorted({r["assay"] for r in pool_rows_})}


def lists(tables, holdout_path, assignment):
    """(rows, fold targets, pool, pavg scope), with the counts of the rules asserted."""
    rows = read_tsv(Path(tables) / "measurements.tsv")
    hold = read_holdout(holdout_path)
    fexp = {h["experiment"] for h in hold}
    p = pool(rows, fexp)
    if len(hold) != N_FOLD or len(p) != N_POOL:
        raise ValueError(f"{len(hold)} fold experiments (need {N_FOLD}), pool {len(p)} "
                         f"(need {N_POOL})")
    fold = fold_targets(rows, hold, {r["assay"] for r in p})
    return rows, fold, p, pavg_scope(p, fold, sparse_assays(assignment, rows))


def bigwig(split, track) -> str:
    return f"{EIC}/{split}/{track}.bigwig"


# ---------------------------------------------------------------------------- numerics
def _np():
    import numpy as np
    return np


def _E():
    from tools.t406 import common as C
    _, E = C._frozen()
    if E is None:
        raise RuntimeError(f"the frozen scorer {C.FROZEN} is absent")
    return E


def bin_track(E, path, chroms, bl) -> dict:
    """{chrom: float32}, blacklist deleted: eic_score._bin_truth_one's arithmetic."""
    y = E.bin_bigwig(path, list(chroms))
    return {c: E.apply_blacklist(y[c], bl.get(c)).astype(_np().float32) for c in chroms}


def save_cache_track(E, cache, track, d, chroms):
    """<cache>/truth/<track>/<chrom>.npy; the last chromosome of `chroms` marks completion."""
    for c in chroms:
        E._atomic_save_npy(Path(cache) / "truth" / track / f"{c}.npy", d[c])


def sample_index(n_total, n=SAMPLE_N, seed=SAMPLE_SEED):
    np = _np()
    return np.sort(np.random.default_rng(seed).choice(n_total, n, replace=False))


def reference(sorted_samples):
    """Mean over members of their sorted sampled values (float64)."""
    np = _np()
    return np.mean(np.stack([np.asarray(s, np.float64) for s in sorted_samples]), axis=0)


def qnorm(values, ref):
    """Quantile normalization of `values` to the sorted reference `ref`: tie-aware average ranks
    r in [1, N], quantile q = (r - 1) / (N - 1), value = ref interpolated at q x (M - 1)."""
    np = _np()
    from tools.t406 import common as C
    v = np.asarray(values, np.float64)
    n = v.shape[0]
    q = (C._ranks(v) - 1.0) / max(n - 1, 1)
    m = ref.shape[0]
    return np.interp(q * (m - 1), np.arange(m, dtype=np.float64), np.asarray(ref, np.float64))


def _task(a):
    t = a.task if a.task is not None else os.environ.get("SLURM_ARRAY_TASK_ID")
    return None if t is None else int(t)


# ---------------------------------------------------------------------------- truth
def cmd_truth(a):
    E = _E()
    _, fold, p, _ = lists(a.tables, a.holdout, a.assignment)
    root = Path(a.root)
    if a.set == "pefold":
        links = root / "truth" / "pefold_links"
        links.mkdir(parents=True, exist_ok=True)
        for f in fold:
            if not f["scored"]:
                continue
            ln = links / f"{f['track']}.bigwig"
            if not ln.exists():
                ln.symlink_to(bigwig(f["split"], f["track"]))
        E.prepare_truth(links, root / "truth" / "pefold", a.workers)
        (root / "truth" / "pefold" / "DONE").write_text("14 tracks\n")
        return 0
    bl = E.load_blacklist_bins(E.asset_dir())
    members = sorted(p, key=track_of)
    t, n = _task(a), a.ntasks
    if t is not None:
        members = members[t::n]
    cache = root / "truth" / "oof"
    for r in members:
        tr = track_of(r)
        if (cache / "truth" / tr / CHROMS3[-1]).with_suffix(".npy").exists():
            continue
        t0 = time.time()
        save_cache_track(E, cache, tr, bin_track(E, bigwig("training_data", tr), CHROMS3, bl),
                         CHROMS3)
        log(f"oof {tr} ({r['assay']}) binned on {','.join(CHROMS3)} in {time.time() - t0:.0f}s")
    if t is not None:
        (cache / "done").mkdir(parents=True, exist_ok=True)
        (cache / "done" / f"task{t}").write_text(f"{len(members)} tracks\n")
    return 0


# ---------------------------------------------------------------------------- pavg
def cmd_pavg(a):
    np = _np()
    E = _E()
    _, _, p, scope = lists(a.tables, a.holdout, a.assignment)
    assays = sorted(scope)
    if a.assay:
        assays = [a.assay]
    elif _task(a) is not None:
        assays = [assays[_task(a)]]
    bl = E.load_blacklist_bins(E.asset_dir())
    for assay in assays:
        out = Path(a.root) / "pavg" / assay
        if (out / "DONE").exists():
            log(f"pavg {assay}: DONE exists")
            continue
        chroms = scope[assay]
        mem = sorted((r for r in p if r["assay"] == assay), key=track_of)
        gw = chroms == CHROMS23
        sums, samples, idx = None, [], None
        for r in mem:
            t0 = time.time()
            d = bin_track(E, bigwig("training_data", track_of(r)), chroms, bl)
            if sums is None:
                sums = {c: d[c].astype(np.float64) for c in chroms}
            else:
                for c in chroms:
                    if d[c].shape != sums[c].shape:
                        raise ValueError(f"{assay} {track_of(r)} {c}: {d[c].shape[0]} bins vs "
                                         f"{sums[c].shape[0]}")
                    sums[c] += d[c]
            if gw:
                flat = np.concatenate([d[c] for c in chroms])
                if idx is None:
                    idx = sample_index(flat.shape[0])
                samples.append(np.sort(flat[idx].astype(np.float64)))
            log(f"pavg {assay}: {track_of(r)} in {time.time() - t0:.0f}s")
        out.mkdir(parents=True, exist_ok=True)
        for c in chroms:
            E._atomic_save_npy(out / f"{c}.npy", sums[c])
        if gw:
            E._atomic_save_npy(out / "qref.npy", reference(samples))
        (out / "members.txt").write_text("".join(f"{track_of(r)}\t{r['experiment']}\n" for r in mem))
        (out / "DONE").write_text(f"{len(mem)} members, {'genome-wide' if gw else 'chr1,chr11,chr21'}\n")
    return 0


# ---------------------------------------------------------------------------- norm
COV_COLS = ("track", "route", "depth_reads", "read_length", "frag_len", "control",
            "control_depth_reads", "control_read_length", "measurement_id", "layer", "assay_class",
            "frag_len_source", "observed_counts", "observed_signal", "extsize", "control_extsize")


def floor_cov_row(track, se_row, ctl_row, ext) -> dict:
    """The floor covariates of a ChIP-seq se view (the val_cov_ext.tsv form): the view's own depth,
    read length, ext.tsv extsize and store counts, its observed control and the control's extsize.
    frag_len is set to the extsize (extended counting reads only extsize)."""
    def h5(r):
        if not r["counts_path"].startswith("h5:"):
            raise ValueError(f"{r['measurement_id']}: counts_path {r['counts_path']} is not h5:")
        return r["counts_path"][3:]
    d = ext[se_row["measurement_id"]]["extsize"]
    return {"track": track, "route": "chip", "depth_reads": se_row["depth_reads"],
            "read_length": se_row["read_length"], "frag_len": d, "control": h5(ctl_row),
            "control_depth_reads": ctl_row["depth_reads"],
            "control_read_length": ctl_row["read_length"],
            "measurement_id": se_row["measurement_id"], "layer": se_row["layer"],
            "assay_class": se_row["assay_class"], "frag_len_source": "ext.tsv extsize",
            "observed_counts": h5(se_row), "observed_signal": "", "extsize": d,
            "control_extsize": ext[ctl_row["measurement_id"]]["extsize"]}


def cmd_norm(a):
    np = _np()
    E = _E()
    from tools.t406 import conversion as CV
    SE, _ = CV.frozen()
    rows, fold, _, _ = lists(a.tables, a.holdout, a.assignment)
    by = {r["measurement_id"]: r for r in rows}
    ext = {r["measurement_id"]: r for r in read_tsv(Path(a.tables) / "ext.tsv")}
    todo = [f for f in fold if f["scored"]]
    if a.track:
        todo = [f for f in todo if f["track"] == a.track]
    elif _task(a) is not None:
        todo = [sorted(todo, key=lambda f: f["track"])[_task(a)]]
    root = Path(a.root)
    cache = root / "truth" / "pefold_norm"
    bl = E.load_blacklist_bins(E.asset_dir())
    for f in todo:
        tr = f["track"]
        if (cache / "truth" / tr / "chrX.npy").exists():
            continue
        if not f["se_view"]:
            log(f"norm {tr}: no single-end view; skipped")
            continue
        t0 = time.time()
        se_row = by[f["se_view"]]
        work = cache / "work" / tr
        (work / "pred").mkdir(parents=True, exist_ok=True)
        cov_in = work / "cov_in.tsv"
        with open(cov_in, "w", newline="") as fh:
            w = csv.DictWriter(fh, COV_COLS, delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerow(floor_cov_row(tr, se_row, by[se_row["control_measurement_id"]], ext))
        SE.cmd_make_test(argparse.Namespace(track=tr, pred=str(work / "pred"),
                                            cov=str(work / "cov.tsv"), from_cov=str(cov_in)))
        raw = cache / "floor" / f"{tr}.npy"
        raw.parent.mkdir(parents=True, exist_ok=True)
        SE.convert(str(work / "pred"), SE.read_cov(str(work / "cov.tsv"), tr), raw, "plug_in", EPS)
        sig = SE.LP.load_track_raw(str(raw), list(CHROMS23))
        sig = {c: E.apply_blacklist(sig[c], bl.get(c)) for c in CHROMS23}
        lens = [sig[c].shape[0] for c in CHROMS23]
        qref = np.load(root / "pavg" / f["assay"] / "qref.npy")
        y = qnorm(np.concatenate([sig[c] for c in CHROMS23]), qref).astype(np.float32)
        out, o = {}, 0
        for c, L in zip(CHROMS23, lens):
            out[c] = y[o:o + L]
            o += L
        save_cache_track(E, cache, tr, out, CHROMS23)
        for p_ in (work / "pred" / "counts" / f"{tr}.h5",):
            p_.unlink(missing_ok=True)                  # the counts copy is re-derivable
        log(f"norm {tr}: se view {f['se_view']}, floor + qnorm to {f['assay']} in "
            f"{time.time() - t0:.0f}s")
    return 0


# ---------------------------------------------------------------------------- check
def cmd_check(a):
    np = _np()
    root = Path(a.root)
    out = root / "check"
    out.mkdir(parents=True, exist_ok=True)
    if a.what == "format":
        E = _E()
        bl = E.load_blacklist_bins(E.asset_dir())
        d = bin_track(E, bigwig("validation_data", FORMAT_TRACK), CHROMS3, bl)
        save_cache_track(E, out / "format_cache", FORMAT_TRACK, d, CHROMS3)
        mine = (out / "format_cache" / "truth" / FORMAT_TRACK / "chr21.npy").read_bytes()
        ref = (Path(EICX_VAL_CACHE) / "truth" / FORMAT_TRACK / "chr21.npy").read_bytes()
        ok = mine == ref
        line = f"format\t{FORMAT_TRACK}\tchr21\t{'OK' if ok else 'FAIL'}\t{len(mine)}\t{len(ref)}\n"
    elif a.what == "floor":
        from tools.t406 import conversion as CV
        SE, _ = CV.frozen()
        A = SE.LP.load_track_raw(str(root / "truth" / "pefold_norm" / "floor" / f"{FLOOR_TRACK}.npy"),
                                 list(CHROMS23))
        B = SE.LP.load_track_raw(f"{VAL_FLOOR_RAW}/{FLOOR_TRACK}/{FLOOR_TRACK}.npy", list(CHROMS23))
        mx = max(float(np.max(np.abs(A[c].astype(np.float64) - B[c]))) for c in CHROMS23)
        ok = mx <= 1e-6
        line = f"floor\t{FLOOR_TRACK}\tall23\t{'OK' if ok else 'FAIL'}\t{mx:.3e}\t\n"
    else:                                   # pavg: one 3-chromosome assay sum vs its oof truths
        _, _, p, scope = lists(a.tables, a.holdout, a.assignment)
        assay = next(x for x in sorted(scope) if scope[x] == CHROMS3)
        mem = (root / "pavg" / assay / "members.txt").read_text().split()[0::2]
        mx = 0.0
        for c in CHROMS3:
            s = np.zeros_like(np.load(root / "pavg" / assay / f"{c}.npy"))
            for t in mem:
                s += np.load(root / "truth" / "oof" / "truth" / t / f"{c}.npy")
            mx = max(mx, float(np.max(np.abs(s - np.load(root / "pavg" / assay / f"{c}.npy")))))
        ok = mx == 0.0
        line = f"pavg\t{assay}\tchr1,chr11,chr21\t{'OK' if ok else 'FAIL'}\t{mx:.3e}\t{len(mem)}\n"
    (out / f"{a.what}.tsv").write_text("check\ttrack\tchroms\tresult\tvalue\tref\n" + line)
    print(line, end="")
    return 0 if ok else 1


# ---------------------------------------------------------------------------- index (stdlib)
def _cache_stats(cache, track, chroms):
    """(n_bins, sha256 of chr21.npy) from .npy headers, or ('', '') when the track is absent."""
    d = Path(cache) / "truth" / track
    if not (d / "chr21.npy").exists() or not all((d / f"{c}.npy").exists() for c in chroms):
        return "", ""
    n = 0
    for c in chroms:
        n += _npy_len(d / f"{c}.npy")
    return n, hashlib.sha256((d / "chr21.npy").read_bytes()).hexdigest()


def _npy_len(path) -> int:
    """Length of a 1-D .npy from its header (no numpy)."""
    import ast
    with open(path, "rb") as fh:
        magic = fh.read(8)
        hl = int.from_bytes(fh.read(2 if magic[6] == 1 else 4), "little")
        hdr = ast.literal_eval(fh.read(hl).decode("latin1"))
    return int(hdr["shape"][0])


def index_rows(fold, p, root) -> list[dict]:
    out = []
    for f in fold:
        if not f["scored"]:
            continue
        for s in ("pefold", "pefold_norm"):
            n, sha = _cache_stats(Path(root) / "truth" / s, f["track"], CHROMS23)
            out.append({"set": s, "track": f["track"], "experiment": f["experiment"],
                        "assay": f["assay"], "bigwig": bigwig(f["split"], f["track"]),
                        "chroms": "all23", "n_bins": n, "sha256_chr21": sha})
    for r in sorted(p, key=track_of):
        n, sha = _cache_stats(Path(root) / "truth" / "oof", track_of(r), CHROMS3)
        out.append({"set": "oof", "track": track_of(r), "experiment": r["experiment"],
                    "assay": r["assay"], "bigwig": bigwig("training_data", track_of(r)),
                    "chroms": ",".join(CHROMS3), "n_bins": n, "sha256_chr21": sha})
    order = {"pefold": 0, "oof": 1, "pefold_norm": 2}
    return sorted(out, key=lambda r: (order[r["set"]], r["track"]))


def cmd_index(a):
    _, fold, p, scope = lists(a.tables, a.holdout, a.assignment)
    rows = index_rows(fold, p, a.root)
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, INDEX_COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    gw = sum(1 for v in scope.values() if v == CHROMS23)
    log(f"wrote {a.out}: {len(rows)} rows; fold {len(fold)} ({sum(f['scored'] for f in fold)} "
        f"scored), pool {len(p)}, pavg assays {len(scope)} ({gw} genome-wide)")
    if a.plan:
        for f in fold:
            print("fold", f["experiment"], f["track"], f["assay"], f["scored"], f["se_view"] or "-")
        for k, v in scope.items():
            print("pavg", k, "all23" if v == CHROMS23 else "chr1,chr11,chr21",
                  sum(1 for r in p if r["assay"] == k))
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description="t406 PF1b truths and the p-value Average pool")
    sp = ap.add_subparsers(dest="cmd", required=True)
    for name, fn in (("index", cmd_index), ("truth", cmd_truth), ("pavg", cmd_pavg),
                     ("norm", cmd_norm), ("check", cmd_check)):
        p = sp.add_parser(name)
        p.add_argument("--root", default=ROOT)
        p.add_argument("--tables", default=TABLES)
        p.add_argument("--holdout", required=True)
        p.add_argument("--assignment", required=True, help="sparse/assignment.tsv (43 targets)")
        p.add_argument("--task", type=int, default=None, help="default: SLURM_ARRAY_TASK_ID")
        p.set_defaults(fn=fn)
        if name == "index":
            p.add_argument("--out", required=True)
            p.add_argument("--plan", action="store_true", help="also print the lists")
        if name == "truth":
            p.add_argument("--set", required=True, choices=("pefold", "oof"))
            p.add_argument("--ntasks", type=int, default=1)
            p.add_argument("--workers", type=int, default=1)
        if name == "pavg":
            p.add_argument("--assay", default="")
        if name == "norm":
            p.add_argument("--track", default="")
        if name == "check":
            p.add_argument("--what", required=True, choices=("format", "floor", "pavg"))
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
