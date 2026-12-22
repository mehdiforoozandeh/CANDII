"""t434 next/proto_render: rendering-side prototypes on stored cores. No training, no blind row.

One job per target writes SUMS, so that every variant that is an affine map of a rendered track
(height anchor, shrink, the per-assay map a + b x + c Average) is evaluated later on the laptop
with no new job (`cruxvault/results/t434/next/proto_render/analyze.py`).

A **base** is one (source, blend) pair rendered by the recipe's own code (`tools.t434.recipe.render`)
at recipe v2's processing of the target: recorded processing, run-type tag cap, mixed control, no
ceiling, no shrinkage.
  source   seed<k> (one model), ens (arithmetic mean of the members' cores, `tools.t434.single.pool`)
  blend    none        the model alone
           ridge5      the recipe's blend: the stored neighbor-cell ridge (`--ridge`), model share
                       0.25, mean-matched (`tools.t434.fusion` blend_v, mean_match_scale)
           avg         the same blend with the plain cross-cell mean of the assay (the count-space
                       Average of `tools.t406.xcell_regress.Store.average`, the target's cell left
                       out) in place of the ridge
           nf, full3   the same blend with the neighbor-free ridge (same-cell assays plus the
                       cross-cell mean; xcell_regress model `same_cell_average`) and with the full
                       ridge, both fitted on the scored chromosomes only (`--ridge3`)
           pc3         the same blend with the cross-cell mean plus 3 principal directions
                       (`pc3` below, `--pc3`)
           <b>_only    (source ens only) the cross-cell term alone, model share 0
Each base also gets rows with a ceiling on the rendered value (`ceiling` max, 3q), fitted on the
training tracks of the assay only (`refs`): max = the largest value any training track of the assay
reaches; 3q = 3 x the median over those tracks of their 99.99th percentile.

    python -m tools.t434.proto_render refs --pavg-root P --oof CACHE --out refs.tsv
        One row per training track of the t406 p-value Average pool (official signal tracks, binned
        as the scorer bins them): mean, top-1 % mean, 99.99th percentile and maximum on chr1 and
        chr21. Training tracks only.
    python -m tools.t434.proto_render pc3 --targets T --task-id i --tables TB --average H5
        --ridge RIDGE --out DIR [--chroms chr1,chr8,chr21] [--k 3]
        One validation target (cell c, assay a), training tracks only (xcell_regress.Store refuses
        any other row), in log1p of counts at COMMON_DEPTH. The K cell-space principal directions V
        of assay a over its training cells come from chr21. The prediction is
        mean_a + sum_k alpha_k U_k, U_k = sum_j V_jk (L_j - mean_a) over the training cells j.
        The K numbers alpha are fitted by least squares on the target cell's OWN training assays b
        (the ridge's kept inputs, RIDGE/inputs/<track>/assignment.tsv), on chr21: the cell's track
        of b minus the mean of b over the cells that have both a and b, regressed on the same
        direction tracks built from b. No neighbor list, and the target's own track is never read.
        Writes DIR/pred/pc3/counts/<track>.h5 (group mu, counts at COMMON_DEPTH; attrs alpha,
        n_assays, r2_fit).
    python -m tools.t434.proto_render score --targets T --task-id i --stores S1,S2 --run RUN
        --seeds 0,1,2 --tables TB --truth-cache C --avg-ctl H5 --ridge RIDGE [--ridge3 RIDGE3]
        [--pc3 DIR]
        --average H5 --pavg-root P --refs refs.tsv --out DIR [--chroms chr1,chr8,chr21]
        One validation target. A seed's core is read from the first store that holds a finished
        file. Writes DIR/<track>.tsv.
    python -m tools.t434.proto_render modes --targets T --task-id i --stores S1,S2 --run RUN
        --tables TB --truth-cache C --avg-ctl H5 --ridge RIDGE --out DIR
        One validation target, every rendering variant of
        cruxvault/results/t434/next/proto_render/PREREG_MODES.md, for each seed and the 3-seed
        mean, model alone and in the blend with the stored ridge. The `v2` rows also hold the
        count-space ratios against the experiment's own count table. Writes DIR/<track>.tsv.
    python -m tools.t434.proto_render train --libs L --task-id i [--per n] --sources name=DIR,...
        --tables TB --avg-ctl H5 --truth-roots C1,C2 [--ridge RIDGE] --pavg-root P --refs refs.tsv
        --out DIR [--chroms chr1,chr8,chr21]
        One training library (`libs`: a `track` column). Its core is DIR/<track>.h5 of each source
        (written by tools/t434/shrink_train.py core, the library hidden from the inputs). Truth: the
        official signal track from the first cache root that holds it; the chromosomes used are
        those of --chroms that the cache holds. The Average and the height reference leave the
        library itself out. Blends: none, and ridge5 when --ridge holds the library.

Row columns (COLS). The sums n .. sxy_t are those of `tools.t434.proxy.add_sums` (all scorer bins,
and the truth's top 1 % bins). sa, saa, sxa, sya: sums with A, the training Average of the assay's
official signal tracks (t406 pavg; leave-one-out for a training library). x_top = mean of the top
1 % of the rendered track; tower counts n_gt_q, n_gt_3q, n_gt_10q, n_gt_max = bins above 1, 3, 10
times ref_q and above ref_max. ref_contrast = mean over the assay's training tracks of (top-1 %
mean minus mean): the height reference of the anchor. v_* describe the core (v_n640: bins above
Max's ATAC-seq ceiling of 640).
"""
from __future__ import annotations

import argparse
import math
import statistics
import sys
import time
from pathlib import Path

from tools.t434 import single as S

CHROMS = S.CHROMS
SUM_KEYS = S.SUM_KEYS
WEIGHT = 0.25
REF_CHROMS = ("chr1", "chr21")
REF_COLS = ("track", "assay", "n_members", "n_bins", "mean", "top1", "q9999", "max",
            "qref_contrast", "qref_q9999", "qref_max")
COLS = ("track", "cell", "assay", "assay_class", "run_type", "tags", "recorded_tags", "chroms",
        "source", "n_members", "blend", "ceiling", *SUM_KEYS, "sa", "saa", "sxa", "sya", "x_top",
        "x_max", "y_top", "y_max", "n_gt_q", "n_gt_3q", "n_gt_10q", "n_gt_max", "ref_n", "ref_q",
        "ref_max", "ref_contrast", "ref_contrast_qref", "avg_n", "mm_scale", "v_height", "v_max",
        "v_mean", "v_n100", "v_n640", "seconds")
log = S.log
read_tsv = S.read_tsv
write_tsv = S.write_tsv


# ---------------------------------------------------------------------------- references
def track_stats(values) -> dict:
    """mean, top-1 % mean, 99.99th percentile and maximum of one signal track."""
    import numpy as np
    v = np.asarray(values, np.float64)
    return {"n_bins": int(v.size), "mean": float(v.mean()), "top1": S.height(v),
            "q9999": float(np.quantile(v, 0.9999)), "max": float(v.max())}


def assay_ref(refs: list[dict], assay: str, leave_out: str = "") -> dict | None:
    """The training reference of `assay` from the `refs` rows, `leave_out` (a track) excluded:
    n, q (median of the tracks' 99.99th percentiles), max (largest maximum), contrast (mean of
    top-1 % mean minus mean). None when no training track is left."""
    rows = [r for r in refs if r["assay"] == assay and r["track"] != leave_out]
    if not rows:
        return None
    qc = rows[0].get("qref_contrast", "")
    return {"n": len(rows), "q": statistics.median(float(r["q9999"]) for r in rows),
            "max": max(float(r["max"]) for r in rows),
            "contrast": statistics.mean(float(r["top1"]) - float(r["mean"]) for r in rows),
            "contrast_qref": float(qc) if qc not in ("", None) else None}


def cmd_refs(a) -> int:
    import numpy as np
    root = Path(a.pavg_root)
    out = []
    for d in sorted(p for p in root.iterdir() if (p / "members.txt").is_file()):
        mem = [ln.split("\t")[0] for ln in (d / "members.txt").read_text().splitlines() if ln.strip()]
        q = {}
        if (d / "qref.npy").is_file():
            ref = np.load(d / "qref.npy")
            q = {"qref_contrast": S.height(ref) - float(ref.mean()),
                 "qref_q9999": float(ref[int(0.9999 * (ref.shape[0] - 1))]),
                 "qref_max": float(ref[-1])}
        for t in mem:
            files = [Path(a.oof) / "truth" / t / f"{c}.npy" for c in REF_CHROMS]
            if not all(f.is_file() for f in files):
                log(f"{d.name} {t}: no cached official track; left out")
                continue
            v = np.concatenate([np.load(f) for f in files])
            out.append({"track": t, "assay": d.name, "n_members": len(mem), **track_stats(v), **q})
        log(f"{d.name}: {len(mem)} members")
    write_tsv(a.out, REF_COLS, out)
    log(f"wrote {a.out}: {len(out)} training tracks")
    return 0


# ---------------------------------------------------------------------------- one target
def scorer_lengths(core: dict, truth: dict, bl: dict, chroms) -> dict:
    """{chrom: L}: the bins `tools.t406.common.scorer_bins` keeps (blacklist deleted, cut to the
    common length; a gap of more than one bin raises)."""
    import numpy as np
    out = {}
    for c in chroms:
        nb = int(np.asarray(core[c][0]).shape[0])
        ids = bl.get(c)
        nx = nb - (int((np.asarray(ids) < nb).sum()) if ids is not None and len(ids) else 0)
        nt = int(np.asarray(truth[c]).shape[0])
        if abs(nx - nt) > 1:
            raise ValueError(f"{c}: prediction {nx} vs truth {nt} bins: different grids")
        out[c] = min(nx, nt)
    return out


def cut(per_chrom: dict, lens: dict, chroms):
    """The scorer-grid arrays of `per_chrom`, cut to `lens` (one missing last bin is filled with 0)."""
    import numpy as np
    parts = []
    for c in chroms:
        x = np.asarray(per_chrom[c], np.float64)
        if x.shape[0] < lens[c] - 1:
            raise ValueError(f"{c}: {x.shape[0]} bins, want {lens[c]}")
        if x.shape[0] < lens[c]:
            x = np.concatenate([x, np.zeros(lens[c] - x.shape[0])])
        parts.append(x[:lens[c]])
    return np.concatenate(parts)


def render_x(core: dict, proc, avg_ctl: dict, bl: dict, lens: dict, chroms):
    """The rendered track on the scorer bins, float64, concatenated in `chroms` order."""
    from tools.t434 import recipe as RC
    return scored({c: RC.render(*core[c], proc, math.inf, avg_ctl[c]) for c in chroms}, bl, lens,
                  chroms)


def scored(raw: dict, bl: dict, lens: dict, chroms):
    """`raw` (a track on the raw grid) on the scorer bins: blacklist deleted, cut to `lens`; the x
    of `tools.t406.common.scorer_bins`."""
    import numpy as np
    parts = []
    for c in chroms:
        x = np.asarray(raw[c])
        ids = bl.get(c)
        if ids is not None and len(ids):
            x = np.delete(x, ids[ids < len(x)])
        parts.append(x[:lens[c]].astype(np.float64))
    return np.concatenate(parts)


def blended(core: dict, vx: dict, w: float, chroms) -> tuple:
    """(core with v blended at model share `w` with the mean-matched cross-cell core `vx`, scale)."""
    from tools.t434 import fusion as FU
    sm = sum(FU.pos_sum(core[c][0]) for c in chroms)
    sr = sum(FU.pos_sum(vx[c]) for c in chroms)
    s = FU.mean_match_scale(sm, sr)
    return {c: (FU.blend_v(core[c][0], vx[c] * s, w), core[c][1], core[c][2]) for c in chroms}, s


def stat_row(x, y, top, A, ref: dict | None) -> dict:
    import numpy as np
    from tools.t434 import proxy as PX
    acc = dict.fromkeys(SUM_KEYS, 0.0)
    PX.add_sums(acc, x, y, top)
    d = {k: repr(acc[k]) for k in SUM_KEYS}
    if A is not None:
        d.update(sa=repr(float(A.sum())), saa=repr(float(np.dot(A, A))),
                 sxa=repr(float(np.dot(x, A))), sya=repr(float(np.dot(y, A))))
    d.update(x_top=S.height(x), x_max=float(x.max()))
    if ref is not None:
        d.update(n_gt_q=int((x > ref["q"]).sum()), n_gt_3q=int((x > 3 * ref["q"]).sum()),
                 n_gt_10q=int((x > 10 * ref["q"]).sum()), n_gt_max=int((x > ref["max"]).sum()))
    return d


def core_stats(core: dict, chroms) -> dict:
    import numpy as np
    v = np.concatenate([np.asarray(core[c][0], np.float64) for c in chroms])
    return {"v_height": S.height(v), "v_max": float(v.max()), "v_mean": float(v.mean()),
            "v_n100": int((v > 100).sum()), "v_n640": int((v > 640).sum())}


def base_rows(meta: dict, sources: dict, xcell: dict, proc, avg_ctl: dict, truth: dict, bl: dict,
              chroms, A_chrom: dict | None, ref: dict | None, only_from: str = "ens") -> list[dict]:
    """Every row of one target: each source x blend, plain and with the two training ceilings."""
    import numpy as np
    from tools.t434 import proxy as PX
    first = next(iter(sources.values()))[0]
    lens = scorer_lengths(first, truth, bl, chroms)
    y = cut(truth, lens, chroms)
    top = y >= PX.top1_threshold(y)
    A = cut(A_chrom, lens, chroms) if A_chrom is not None else None
    const = {"y_top": S.height(y), "y_max": float(y.max()), "chroms": ",".join(chroms)}
    if ref is not None:
        const.update(ref_n=ref["n"], ref_q=ref["q"], ref_max=ref["max"],
                     ref_contrast=ref["contrast"], ref_contrast_qref=ref["contrast_qref"])
    rows = []
    for sname, (core, n_mem) in sources.items():
        plans = [("none", None, 1.0)] + [(b, vx, WEIGHT) for b, vx in xcell.items()]
        if sname == only_from:
            plans += [(f"{b}_only", vx, 0.0) for b, vx in xcell.items()]
        for bname, vx, w in plans:
            t0 = time.time()
            cb, s = (core, None) if vx is None else blended(core, vx, w, chroms)
            x = render_x(cb, proc, avg_ctl, bl, lens, chroms)
            common = {**meta, **const, "source": sname, "n_members": n_mem, "blend": bname,
                      "mm_scale": s, **core_stats(cb, chroms)}
            rows.append({**common, "ceiling": "", **stat_row(x, y, top, A, ref),
                         "seconds": round(time.time() - t0, 1)})
            if ref is not None and not bname.endswith("_only"):
                for cname, cval in (("max", ref["max"]), ("3q", 3 * ref["q"])):
                    rows.append({**common, "ceiling": cname,
                                 **stat_row(np.minimum(x, cval), y, top, A, ref)})
            m = rows[-3 if ref is not None and not bname.endswith("_only") else -1]
            log(f"{meta['track']}: {sname} {bname} x_max {m['x_max']:.1f} x_top {m['x_top']:.2f} "
                f"({m['seconds']} s)")
    return rows


def pavg_average(pavg_root, assay: str, chroms, own: dict | None = None) -> tuple:
    """({chrom: mean of the assay's training signal tracks}, n) on the scorer grid; with `own`
    (the library's own track, a pool member) the leave-one-out mean. (None, 0) when a chromosome
    is not stored for the assay or no other member is left."""
    import numpy as np
    d = Path(pavg_root) / assay
    mem = d / "members.txt"
    if not mem.is_file() or not all((d / f"{c}.npy").is_file() for c in chroms):
        return None, 0
    n = len([ln for ln in mem.read_text().splitlines() if ln.strip()])
    k = n - (1 if own is not None else 0)
    if k < 1:
        return None, 0
    out = {}
    for c in chroms:
        s = np.load(d / f"{c}.npy").astype(np.float64)
        if own is not None:
            o = np.asarray(own[c], np.float64)
            if o.shape != s.shape:
                raise ValueError(f"{assay} {c}: own track {o.shape[0]} bins vs the sum's {s.shape[0]}")
            s = s - o
        out[c] = s / k
    return out, k


def members_of(pavg_root, assay: str) -> list[str]:
    f = Path(pavg_root) / assay / "members.txt"
    return [ln.split("\t")[0] for ln in f.read_text().splitlines() if ln.strip()] if f.is_file() else []


def xcell_core(h5, core: dict, d: float, chroms) -> dict:
    from tools.t434 import fusion as FU
    return {c: FU.ridge_core(h5, c, d, core[c][0].shape[0]) for c in chroms}


def average_core(tables, average_h5, assay: str, cell: str, core: dict, d: float, chroms) -> dict | None:
    """The plain cross-cell mean of `assay` (the target's cell left out) as a core on the model's
    grid: the count-space Average at COMMON_DEPTH, converted as the ridge is (fusion.ridge_core)."""
    import numpy as np
    from tools.t406 import xcell_regress as XR
    from tools.t434 import fusion as FU
    store = XR.Store(Path(tables) / "measurements.tsv", average_h5, list(chroms))
    if not [c for c in store.members(assay) if c != cell]:
        return None
    out = {}
    for c in chroms:
        mu = store.average(assay, c, {cell})
        nb = core[c][0].shape[0]
        if abs(mu.shape[0] - nb) > 1:
            raise SystemExit(f"Average {assay} {c}: {mu.shape[0]} bins vs the core's {nb}")
        y = np.zeros(nb, np.float64)
        k = min(nb, mu.shape[0])
        y[:k] = mu[:k]
        out[c] = y * FU.G_BP / (XR.COMMON_DEPTH * d)
        store.clear()
    return out


def pc_directions(L, k: int):
    """(V, share): the top-k cell-space principal directions (cells x k, unit columns) of the
    cells x bins matrix L, and the share of the centered variance they hold."""
    import numpy as np
    Z = np.asarray(L, np.float64)
    Z = Z - Z.mean(0)
    w, v = np.linalg.eigh(Z @ Z.T)
    order = np.argsort(w)[::-1][:k]
    tot = float(w.sum())
    return v[:, order], (float(w[order].sum()) / tot if tot > 0 else 0.0)


def pc_alpha(V, cells: list, own: list, ridge: float = 1e-3) -> tuple:
    """(alpha, n assays used, r2 of the fit). `own`: one (y, Lb, cells_b) per own assay b of the
    target cell: y = the cell's log track of b, Lb = the log tracks of b (cells_b x bins) in the
    cells of `cells` that have b. Direction tracks of b: (n / n_b) V_b^T (Lb - mean), so that a
    subset of the cells stands in for all of them."""
    import numpy as np
    k = V.shape[1]
    G, g, syy, n_used = np.zeros((k, k)), np.zeros(k), 0.0, 0
    for y, Lb, cells_b in own:
        if len(cells_b) < k + 1:
            continue
        Lb = np.asarray(Lb, np.float64)
        mb = Lb.mean(0)
        Vb = V[[cells.index(c) for c in cells_b]] * (len(cells) / len(cells_b))
        X = Vb.T @ (Lb - mb)
        r = np.asarray(y, np.float64) - mb
        G += X @ X.T
        g += X @ r
        syy += float(r @ r)
        n_used += 1
    if n_used == 0:
        return np.zeros(k), 0, float("nan")
    lam = ridge * float(np.trace(G)) / k
    alpha = np.linalg.solve(G + lam * np.eye(k), g)
    r2 = float((2 * alpha @ g - alpha @ G @ alpha) / syy) if syy > 0 else float("nan")
    return alpha, n_used, r2


def cmd_pc3(a) -> int:
    import h5py
    import numpy as np
    from tools.t406 import xcell_regress as XR
    from tools.t434 import recipe as RC
    trow = read_tsv(a.targets)[a.task_id]
    tgt = trow["track"]
    out = Path(a.out) / "pred" / "pc3" / "counts" / f"{tgt}.h5"
    if out.is_file():
        log(f"skip: {out} exists")
        return 0
    chroms = a.chroms.split(",")
    row = RC.target_row_by_id(a.tables, trow["measurement_id"])
    cell, assay = row["cell"], row["assay"]
    store = XR.Store(Path(a.tables) / "measurements.tsv", a.average, chroms)
    mem = store.members(assay)
    cells = sorted(c for c in mem if c != cell)
    if len(cells) < a.k + 2:
        log(f"{tgt}: {assay} has {len(cells)} training cells; no pc3 prediction")
        return 0
    lg = lambda m, ch: np.log1p(store.counts(m, ch)).astype(np.float32)  # noqa: E731
    fit = "chr21"
    V, share = pc_directions(np.stack([lg(mem[c], fit) for c in cells]), a.k)
    kept = read_tsv(Path(a.ridge) / "inputs" / tgt / "assignment.tsv")[0]["kept_inputs"].split(",")
    own = []
    for m in [x for x in kept if x]:
        if store.cell(m) != cell:
            raise SystemExit(f"{tgt}: kept input {m} is not of cell {cell}")
        mb = store.members(store.assay(m))
        cb = [c for c in cells if c in mb]
        if len(cb) < a.k + 1:
            continue
        own.append((lg(m, fit), np.stack([lg(mb[c], fit) for c in cb]), cb))
    alpha, n_used, r2 = pc_alpha(V, cells, own)
    del own
    store.clear()
    log(f"{tgt} ({assay} in {cell}): {len(cells)} cells, {n_used} own assays, top-{a.k} share "
        f"{share:.3f}, alpha {np.round(alpha, 3).tolist()}, r2 of the fit {r2:.4f}")
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_name(out.name + ".tmp")
    with h5py.File(tmp, "w") as f:
        g = f.create_group("mu")
        w = V @ alpha                      # one weight per training cell
        for ch in chroms:                  # mean + sum_j w_j (L_j - mean), one cell at a time
            tot = wsum = None
            for j, c in enumerate(cells):
                x = np.log1p(store.counts(mem[c], ch))
                tot = x.copy() if tot is None else tot + x
                wsum = w[j] * x if wsum is None else wsum + w[j] * x
                store.clear()
            mu = tot / len(cells)
            pred = mu * (1.0 - float(w.sum())) + wsum
            g.create_dataset(ch, data=np.maximum(np.expm1(pred), 0.0).astype(np.float32))
        f.attrs.update(alpha=alpha, n_assays=n_used, r2_fit=r2, n_cells=len(cells),
                       share_top_k=share, k=a.k)
    tmp.replace(out)
    if row["measurement_id"] in store.reads:
        raise SystemExit(f"{tgt}: the target track was read")
    log(f"wrote {out}")
    return 0


def cmd_score(a) -> int:
    import h5py
    from tools.t406 import common as C
    from tools.t434 import fusion as FU
    from tools.t434 import recipe as RC
    trow = read_tsv(a.targets)[a.task_id]
    tgt = trow["track"]
    out = Path(a.out) / f"{tgt}.tsv"
    if out.is_file():
        log(f"skip: {out} exists")
        return 0
    chroms = a.chroms.split(",")
    row = RC.target_row_by_id(a.tables, trow["measurement_id"])
    cls = row["assay_class"]
    rec = RC.processing_for(row, "recorded")
    proc = RC.apply_tag_cap(rec, cls)
    cell = row.get("cell", "") or trow.get("cell", "")
    members = {}
    for k in a.seeds.split(","):
        for st in a.stores.split(","):
            p = Path(st) / a.run / f"seed{k}" / "val" / f"{tgt}.h5"
            try:
                members[f"seed{k}"] = RC.load_core(p, chroms)[1]
                log(f"{tgt}: seed{k} from {st}")
                break
            except (FileNotFoundError, KeyError, OSError):
                continue
        else:
            raise SystemExit(f"{tgt}: no finished core of seed{k} with {chroms} in {a.stores}")
    sources = {k: (v, 1) for k, v in members.items()}
    sources["ens"] = (S.pool(list(members.values())), len(members))
    ens = sources["ens"][0]
    d = FU.target_d(dict(row, track=tgt))
    xcell = {}
    rh5 = Path(a.ridge) / "pred" / "full" / "counts" / f"{tgt}.h5"
    if rh5.is_file():
        xcell["ridge5"] = xcell_core(rh5, ens, d, chroms)
    else:
        log(f"{tgt}: no stored ridge {rh5}")
    av = average_core(a.tables, a.average, row["assay"], cell, ens, d, chroms)
    if av is not None:
        xcell["avg"] = av
    if a.ridge3:
        for name, model in (("nf", "same_cell_average"), ("full3", "full")):
            p = Path(a.ridge3) / "pred" / model / "counts" / f"{tgt}.h5"
            if p.is_file():
                xcell[name] = xcell_core(p, ens, d, chroms)
            else:
                log(f"{tgt}: no {model} ridge {p}")
    if a.pc3:
        p = Path(a.pc3) / "pred" / "pc3" / "counts" / f"{tgt}.h5"
        if p.is_file():
            xcell["pc3"] = xcell_core(p, ens, d, chroms)
        else:
            log(f"{tgt}: no pc3 prediction {p}")
    avg = h5py.File(a.avg_ctl, "r") if proc.control == "mixed" else None
    avg_ctl = {c: RC._avg_ctl(avg, c, cell) for c in chroms}
    bl = C.blacklist()
    truth = C.load_truth(a.truth_cache, tgt)
    truth = {c: truth[c] for c in chroms}
    A, n_avg = pavg_average(a.pavg_root, row["assay"], chroms)
    ref = assay_ref(read_tsv(a.refs), row["assay"])
    meta = {"track": tgt, "cell": cell, "assay": row["assay"], "assay_class": cls,
            "run_type": proc.run_type, "tags": proc.tags, "recorded_tags": rec.tags, "avg_n": n_avg}
    rows = base_rows(meta, sources, xcell, proc, avg_ctl, truth, bl, chroms, A, ref)
    write_tsv(out, COLS, rows)
    log(f"wrote {out}: {len(rows)} rows")
    return 0


# ---------------------------------------------------------------------------- rendering modes
MODE_COLS = ("track", "cell", "assay", "assay_class", "run_type", "tags", "recorded_tags", "chroms",
             "source", "blend", "variant", *SUM_KEYS, "x_top", "x_max", "y_top", "y_max",
             "cnt_ratio_mean", "cnt_ratio_top1", "cnt_calib_top1", "cnt_r", "size_median",
             "size_min", "size_max", "n_unique", "exp_err_max", "seconds")
Q_STEPS = (0.005, 0.005, 0.01)         # log steps of mu, lambda, size in `expected_fast`


def lam_and_mu(Sg, v, n, ctl_v, proc, avg_ctl):
    """(mu, lambda) of `tools.t434.recipe.render` at `proc`: its own arithmetic, restated because
    render returns the score only. `cmd_modes` holds the plug-in score of these two equal to
    render's output, bin for bin."""
    import numpy as np
    from tools.t434 import recipe as RC
    mu = RC.counts(v, n, proc) + RC.EPS
    if proc.control == "none":
        return mu, Sg.macs2_lambda(lambda_bg=proc.frag_len * proc.tags / Sg.MACS2_GSIZE_HS,
                                   treat_pileup=mu)
    ct = float(proc.control_tags or RC.FAIR_DEPTH)
    ctl = np.asarray(ctl_v, np.float64) * ct * RC.AVG_EXT / RC.G_BP
    if proc.control == "mixed":
        ctl = 0.5 * (ctl + np.asarray(avg_ctl, np.float64) * (ct / RC.FAIR_DEPTH))
    lam = Sg.macs2_lambda(lambda_bg=proc.frag_len * proc.tags / Sg.MACS2_GSIZE_HS,
                          control_pileup=ctl * (proc.frag_len / RC.AVG_EXT),
                          ratio_treat2control=proc.tags / ct)
    return mu, lam


def expected_fast(Sg, mu, size, lam, steps=Q_STEPS) -> tuple:
    """(E over k ~ NB(size, mu) of -log10 P(Poisson(lam) > k), number of distinct triples): the
    renderer's `nb_expected_neglog10p` on mu, lam and size rounded on the log scale to `steps`,
    computed once per distinct triple."""
    import numpy as np
    codes = []
    for x, st in zip((mu, lam, size), steps):
        codes.append(np.round(np.log(np.asarray(x, np.float64)) / st).astype(np.int64))
    lo = [int(c.min()) for c in codes]
    span = [int(c.max()) - l + 1 for c, l in zip(codes, lo)]
    key = ((codes[0] - lo[0]) * span[1] + (codes[1] - lo[1])) * span[2] + (codes[2] - lo[2])
    uniq, inv = np.unique(key, return_inverse=True)
    c2 = uniq % span[2]
    c1 = (uniq // span[2]) % span[1]
    c0 = uniq // (span[2] * span[1])
    q = [np.exp((c + l) * st) for c, l, st in zip((c0, c1, c2), lo, steps)]
    val = Sg.nb_expected_neglog10p(q[0], q[2], 1.0, q[1])
    return val[inv], int(uniq.size)


def cmd_modes(a) -> int:
    import dataclasses
    import h5py
    import numpy as np
    from tools.t406 import common as C
    from tools.t434 import fusion as FU
    from tools.t434 import proxy as PX
    from tools.t434 import recipe as RC
    trow = read_tsv(a.targets)[a.task_id]
    tgt = trow["track"]
    out = Path(a.out) / f"{tgt}.tsv"
    if out.is_file():
        log(f"skip: {out} exists")
        return 0
    Sg, src_label = RC.sfc()
    chroms = a.chroms.split(",")
    row = RC.target_row_by_id(a.tables, trow["measurement_id"])
    full = next(r for r in read_tsv(Path(a.tables) / "measurements.tsv")
                if r["measurement_id"] == trow["measurement_id"])
    if full["in_eic"] != "val":
        raise SystemExit(f"{tgt}: role {full['in_eic']} is refused")
    cls = row["assay_class"]
    rec = RC.processing_for(row, "recorded")
    proc = RC.apply_tag_cap(rec, cls)
    chip = proc.control != "none"
    procs = {"v2": proc, "nocap": rec, "nodedup": dataclasses.replace(proc, dedup=False)}
    if chip:
        procs["ctl_pred"] = dataclasses.replace(proc, control="predicted")
        procs["ctl_none"] = dataclasses.replace(proc, control="none")
    try:
        procs["corrected"] = RC.apply_tag_cap(RC.processing_for(row, "corrected"), cls)
    except (KeyError, ValueError, TypeError) as e:
        log(f"{tgt}: no corrected processing ({e})")
    cell = row.get("cell", "") or trow.get("cell", "")
    members = {}
    for k in a.seeds.split(","):
        for st in a.stores.split(","):
            try:
                members[f"seed{k}"] = RC.load_core(Path(st) / a.run / f"seed{k}" / "val" / f"{tgt}.h5",
                                                   chroms)[1]
                break
            except (FileNotFoundError, KeyError, OSError):
                continue
        else:
            raise SystemExit(f"{tgt}: no finished core of seed{k}")
    sources = dict(members)
    sources["ens"] = S.pool(list(members.values()))
    d = FU.target_d(dict(row, track=tgt))
    ridge = xcell_core(Path(a.ridge) / "pred" / "full" / "counts" / f"{tgt}.h5", sources["ens"], d,
                       chroms)
    avg = h5py.File(a.avg_ctl, "r") if chip else None
    avg_ctl = {c: RC._avg_ctl(avg, c, cell) for c in chroms}
    bl = C.blacklist()
    truth = C.load_truth(a.truth_cache, tgt)
    truth = {c: truth[c] for c in chroms}
    lens = scorer_lengths(sources["ens"], truth, bl, chroms)
    y = cut(truth, lens, chroms)
    top = y >= PX.top1_threshold(y)
    with h5py.File(full["counts_path"][3:], "r") as f:
        yc = scored({c: f[c][:] for c in chroms}, bl, lens, chroms)
    meta = {"track": tgt, "cell": cell, "assay": row["assay"], "assay_class": cls,
            "run_type": proc.run_type, "tags": proc.tags, "recorded_tags": rec.tags,
            "chroms": ",".join(chroms), "y_top": S.height(y), "y_max": float(y.max())}
    rows, kept = [], {}

    def add(sname, bname, vname, x, t0, **extra):
        acc = dict.fromkeys(SUM_KEYS, 0.0)
        PX.add_sums(acc, x, y, top)
        rows.append({**meta, "source": sname, "blend": bname, "variant": vname,
                     **{k: repr(acc[k]) for k in SUM_KEYS}, "x_top": S.height(x),
                     "x_max": float(x.max()), "seconds": round(time.time() - t0, 1), **extra})
        log(f"{tgt}: {sname} {bname} {vname} x_top {rows[-1]['x_top']:.3f} ({rows[-1]['seconds']} s)")

    def expectation(core, pr, pois=False):
        parts, nu, err = {}, 0, 0.0
        for c in chroms:
            v, n, ctl = core[c]
            mu, lam = lam_and_mu(Sg, v, n, ctl, pr, avg_ctl[c])
            size = (np.full(mu.shape, 1e4) if pois
                    else np.clip(np.asarray(n, np.float64), 1e-3, 1e4))
            parts[c], k = expected_fast(Sg, mu, size, lam)
            nu += k
            if c == chroms[-1]:                    # error of the rounding on a sample
                idx = np.argsort(mu)[np.linspace(0, mu.size - 1, 3000).astype(int)]
                exact = Sg.nb_expected_neglog10p(mu[idx], size[idx], 1.0, lam[idx])
                err = float(np.max(np.abs(exact - parts[c][idx]) / np.maximum(exact, 0.05)))
        return scored(parts, bl, lens, chroms), nu, err

    for sname, core0 in sources.items():
        for bname in ("none", "ridge5"):
            core = core0 if bname == "none" else blended(core0, ridge, WEIGHT, chroms)[0]
            t0 = time.time()
            x = render_x(core, proc, avg_ctl, bl, lens, chroms)
            if sname == "ens" and bname == "none":      # the restated arithmetic equals render's
                c = chroms[-1]
                mu, lam = lam_and_mu(Sg, *core[c], proc, avg_ctl[c])
                mine = Sg.plug_in_neglog10p(mu, 1.0, lam).astype(np.float32)
                if not np.array_equal(mine, RC.render(*core[c], proc, math.inf, avg_ctl[c])):
                    raise SystemExit(f"{tgt}: lam_and_mu does not reproduce render")
            mu_c = scored({c: RC.counts(core[c][0], core[c][1], rec) for c in chroms}, bl, lens,
                          chroms)
            nn = mu_c.size
            k1 = max(1, nn // 100)
            sel = mu_c >= np.partition(mu_c, nn - k1)[nn - k1]
            sz = np.concatenate([np.asarray(core[c][1], np.float64) for c in chroms])
            add(sname, bname, "v2", x, t0, cnt_ratio_mean=float(mu_c.mean() / yc.mean()),
                cnt_ratio_top1=S.height(mu_c) / S.height(yc),
                cnt_calib_top1=float(mu_c[sel].mean() / max(yc[sel].mean(), 1e-12)),
                cnt_r=float(np.corrcoef(mu_c, yc)[0, 1]), size_median=float(np.median(sz)),
                size_min=float(sz.min()), size_max=float(sz.max()))
            if sname != "ens":
                kept[(sname, bname, "v2")] = x.astype(np.float32)
            for vname, pr in procs.items():
                if vname == "v2":
                    continue
                t0 = time.time()
                add(sname, bname, vname, render_x(core, pr, avg_ctl, bl, lens, chroms), t0)
            t0 = time.time()
            xe, nu, err = expectation(core, proc)
            add(sname, bname, "exp", xe, t0, n_unique=nu, exp_err_max=err)
            if sname != "ens":
                kept[(sname, bname, "exp")] = xe.astype(np.float32)
            else:
                t0 = time.time()
                xe, nu, err = expectation(core, proc, pois=True)
                add(sname, bname, "exp_pois", xe, t0, n_unique=nu, exp_err_max=err)
                t0 = time.time()
                xe, nu, err = expectation(core, rec)
                add(sname, bname, "nocap_exp", xe, t0, n_unique=nu, exp_err_max=err)
            del xe
    for bname in ("none", "ridge5"):
        for vname, name in (("v2", "seedmean"), ("exp", "seedmean_exp")):
            t0 = time.time()
            xs = [kept[(k, bname, vname)] for k in members]
            add("ens", bname, name, np.mean(xs, axis=0, dtype=np.float64), t0)
    write_tsv(out, MODE_COLS, rows)
    log(f"wrote {out}: {len(rows)} rows (conversion: {src_label})")
    return 0


def cmd_train(a) -> int:
    import json
    import h5py
    import numpy as np
    from tools.t406 import common as C
    from tools.t434 import fusion as FU
    from tools.t434 import recipe as RC
    libs = read_tsv(a.libs)[a.task_id * a.per:(a.task_id + 1) * a.per]
    srcs = dict(s.split("=", 1) for s in a.sources.split(","))
    refs = read_tsv(a.refs)
    bl = C.blacklist()
    avg = None
    for lib in libs:
        track = lib["track"]
        out = Path(a.out) / f"{track}.tsv"
        if out.is_file():
            log(f"skip: {out} exists")
            continue
        root = next((r for r in a.truth_roots.split(",")
                     if (Path(r) / "truth" / track).is_dir()), None)
        if root is None:
            log(f"{track}: no cached official track in {a.truth_roots}; skipped")
            continue
        chroms = [c for c in a.chroms.split(",") if (Path(root) / "truth" / track / f"{c}.npy").is_file()]
        truth = {c: np.load(Path(root) / "truth" / track / f"{c}.npy") for c in chroms}
        members, attrs = {}, None
        for name, d in srcs.items():
            try:
                attrs, members[name] = RC.load_core(Path(d) / f"{track}.h5", chroms)
            except (FileNotFoundError, KeyError, OSError) as e:
                log(f"{track}: source {name} not ready ({e})")
        if not members:
            continue
        row = RC.target_row_by_id(a.tables, json.loads(attrs["request_json"])["measurement_id"])
        cls = row["assay_class"]
        rec = RC.processing_for(row, "recorded")
        proc = RC.apply_tag_cap(rec, cls)
        sources = {k: (v, 1) for k, v in members.items()}
        if len(members) > 1:
            sources["ens"] = (S.pool(list(members.values())), len(members))
        first = next(iter(sources.values()))[0]
        xcell = {}
        if a.ridge:
            rh5 = Path(a.ridge) / "pred" / "full" / "counts" / f"{track}.h5"
            if rh5.is_file():
                xcell["ridge5"] = xcell_core(rh5, first, FU.target_d(dict(row, track=track)), chroms)
        if proc.control == "mixed" and avg is None:
            avg = h5py.File(a.avg_ctl, "r")
        avg_ctl = {c: RC._avg_ctl(avg if proc.control == "mixed" else None, c, row["cell"])
                   for c in chroms}
        own = truth if track in members_of(a.pavg_root, row["assay"]) else None
        A, n_avg = pavg_average(a.pavg_root, row["assay"], chroms, own)
        ref = assay_ref(refs, row["assay"], leave_out=track)
        meta = {"track": track, "cell": row["cell"], "assay": row["assay"], "assay_class": cls,
                "run_type": proc.run_type, "tags": proc.tags, "recorded_tags": rec.tags,
                "avg_n": n_avg}
        rows = base_rows(meta, sources, xcell, proc, avg_ctl, truth, bl, chroms, A, ref)
        write_tsv(out, COLS, rows)
        log(f"wrote {out}: {len(rows)} rows on {chroms}")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("refs")
    p.add_argument("--pavg-root", required=True)
    p.add_argument("--oof", required=True)
    p.add_argument("--out", required=True)
    p.set_defaults(fn=cmd_refs)
    p = sub.add_parser("pc3")
    for k in ("targets", "tables", "average", "ridge", "out"):
        p.add_argument(f"--{k}", required=True)
    p.add_argument("--task-id", type=int, required=True)
    p.add_argument("--chroms", default=",".join(CHROMS))
    p.add_argument("--k", type=int, default=3)
    p.set_defaults(fn=cmd_pc3)
    p = sub.add_parser("modes")
    for k in ("targets", "stores", "run", "tables", "truth-cache", "avg-ctl", "ridge", "out"):
        p.add_argument(f"--{k}", required=True)
    p.add_argument("--task-id", type=int, required=True)
    p.add_argument("--seeds", default="0,1,2")
    p.add_argument("--chroms", default=",".join(CHROMS))
    p.set_defaults(fn=cmd_modes)
    for name, fn in (("score", cmd_score), ("train", cmd_train)):
        p = sub.add_parser(name)
        p.add_argument("--task-id", type=int, required=True)
        p.add_argument("--tables", required=True)
        p.add_argument("--avg-ctl", required=True)
        p.add_argument("--pavg-root", required=True)
        p.add_argument("--refs", required=True)
        p.add_argument("--chroms", default=",".join(CHROMS))
        p.add_argument("--out", required=True)
        p.add_argument("--ridge", default="")
        p.set_defaults(fn=fn)
        if name == "score":
            p.add_argument("--targets", required=True)
            p.add_argument("--stores", required=True)
            p.add_argument("--run", required=True)
            p.add_argument("--seeds", default="0,1,2")
            p.add_argument("--truth-cache", required=True)
            p.add_argument("--ridge3", default="")
            p.add_argument("--pc3", default="")
            p.add_argument("--average", required=True)
        else:
            p.add_argument("--libs", required=True)
            p.add_argument("--per", type=int, default=1)
            p.add_argument("--sources", required=True)
            p.add_argument("--truth-roots", required=True)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
