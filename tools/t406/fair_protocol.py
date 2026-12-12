"""t406 FP: the EIC-fair prediction protocol (DECISIONS.md 2026-12-08, "EIC-fair blind protocol").

An EIC entrant had the training and validation tracks and the (cell, assay) list of the targets,
nothing else. This protocol uses only that, and is applied the same way to validation and blind:

  (a) target covariates C' = the target's assay class training-typical setup: per META_COLUMNS
      column, the median (numeric columns of covariates.NUMERIC) or the mode (categorical ids; ties:
      the smallest id) of the encoded C' over in_eic == train rows of that class in the RUN'S OWN
      training tables (`--stats-tables`), then log2_depth = log2(50 M reads), the published EIC cap.
      All 11 columns of the target's c_out row are replaced; inputs and their C are unchanged.
  (b) count -> -log10 p: ChIP-seq with the model's predicted control (a second forward pass, the
      control channel asked for at the target's fair C', as predict.py does it), written to
      <out>/control/<track>.h5 (group `mu`, so the scorer labels it `predicted_control`); DNase-seq
      and ATAC-seq with the existing local-background route (no control). Never an observed control.
  (c) fragment length d (the scorer's `extsize`, extended counting): ChIP-seq = the median `extsize`
      of ext.tsv over in_eic == train rows of the class; DNase-seq and ATAC-seq = 150 (the route's
      fixed d, as every store row of those classes). control_extsize = the median ext.tsv `extsize`
      of the control rows that the class's training rows name. Depth 50 M for target and predicted
      control (the control is predicted at the target's C', so its depth is the target's).
      read_length = the class median (only QN would read it, and QN is not run).
  (d) blind: MOESM2 and MOESM4 both on the raw submitted track (`score-raw`; no quantile
      normalization, so no level is read off the blind truth). Validation: the validation board.

Subcommands
    predict   (kit venv; torch)  python fair_protocol.py predict --kit K --run R --tables T
              --stats-tables S --evalset E --split val|blind --out O (--task-id i | --track C##M##)
              [--chroms chr21] [--allow-blind --freeze F --repeat-blind-reason "..."]
              task i = the i-th target of the split, tracks sorted.
              -> O/counts/<track>.h5 (mu, n), O/control/<track>.h5 (mu; ChIP only),
                 O/echo/<track>.tsv (original vs fed C'), O/done/<track>.json
    cov       (python3, stdlib)  python fair_protocol.py cov --tables T --stats-tables S
              --evalset E --split val|blind --pred O --out cov.tsv   (rows sorted by track)
    score-raw (scorer env)       python fair_protocol.py score-raw --scorer <code root> --pred O
              --cov cov.tsv --track C##M## --out D   (blind: convert, MOESM2 raw, MOESM4 raw)
    relabel-moesm4               python fair_protocol.py relabel-moesm4 --out D   (after the blind
              collect: board_moesm4.tsv kind qn -> raw, SUMMARY.md title; the track was not QN'd)
    collect   (laptop)           python fair_protocol.py collect --fair-board B --s1-board B0
              --done <dir of done jsons> --out <results dir>
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import statistics
import sys
import time
from pathlib import Path

EIC_DEPTH = 50_000_000                      # the published EIC read cap
LOG2_EIC_DEPTH = math.log2(EIC_DEPTH)
ACCESS_D = 150.0                            # signal_from_counts.ATAC_SMOOTH_WIN; store `access_fixed`
ROUTES = {"broad_histone": "chip", "narrow_histone": "chip", "accessibility_dnase": "dnase",
          "accessibility_atac": "atac"}
LAMBDA = {"chip": "predicted_control", "dnase": "local_background", "atac": "local_background"}
COV_COLUMNS = ("track", "route", "depth_reads", "read_length", "frag_len", "control",
               "control_depth_reads", "control_read_length", "measurement_id", "layer",
               "assay_class", "frag_len_source", "observed_counts", "observed_signal", "extsize",
               "control_extsize")
REGIME = "leave_one_assay_out"
PER_TARGET_COLS = ("track", "assay_class", "route", "lambda_route", "gwcorr_s1", "gwcorr_fair",
                   "delta", "n_changed_excl_depth", "changed_excl_depth")


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def _g(v) -> str:
    return f"{v:.6g}" if isinstance(v, float) else str(v)


# ---------------------------------------------------------------------------- pure rules
def route_of_class(cls: str) -> str:
    if cls not in ROUTES:
        raise ValueError(f"assay class {cls!r} has no route (known: {sorted(ROUTES)})")
    return ROUTES[cls]


def read_tsv(path) -> list[dict]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def train_rows(rows, cls: str) -> list[dict]:
    """in_eic == train rows of assay class `cls` (each row once)."""
    out = [r for r in rows if r.get("in_eic") == "train" and r.get("assay_class") == cls]
    if not out:
        raise ValueError(f"no in_eic == train row of class {cls!r}")
    return out


def mode_smallest(values) -> float:
    """The most frequent value; ties go to the smallest."""
    n = {}
    for v in values:
        n[v] = n.get(v, 0) + 1
    return float(min(n, key=lambda k: (-n[k], k)))


def typical_meta(vectors, columns, numeric) -> list[float]:
    """Per column: median if the column is in `numeric`, else the mode (ties: smallest), over the
    encoded vectors; then log2_depth = log2(50 M)."""
    if not vectors:
        raise ValueError("no training vector")
    out = []
    for i, c in enumerate(columns):
        col = [float(v[i]) for v in vectors]
        out.append(float(statistics.median(col)) if c in numeric else mode_smallest(col))
    out[list(columns).index("log2_depth")] = LOG2_EIC_DEPTH
    return out


def changed(original, fed, columns, tol=1e-4) -> list[str]:
    return [c for c, a, b in zip(columns, original, fed) if abs(float(a) - float(b)) > tol]


def scoring_setup(rows, ext: dict, cls: str) -> dict:
    """Conversion covariates of class `cls` from the training rows (module docstring (c))."""
    tr = train_rows(rows, cls)
    route = route_of_class(cls)
    rl = [float(r["read_length"]) for r in tr if (r.get("read_length") or "").strip()]
    s = {"route": route, "depth_reads": EIC_DEPTH, "read_length": float(statistics.median(rl)),
         "lambda_route": LAMBDA[route]}
    if route == "chip":
        d = [float(ext[r["measurement_id"]]["extsize"]) for r in tr if r["measurement_id"] in ext]
        ce = [float(ext[r["control_measurement_id"]]["extsize"]) for r in tr
              if (r.get("control_measurement_id") or "") in ext]
        if not d or not ce:
            raise ValueError(f"{cls}: no ext.tsv extsize for the training rows or their controls")
        s.update(extsize=float(statistics.median(d)), control_extsize=float(statistics.median(ce)),
                 control_depth_reads=EIC_DEPTH, n_extsize=len(d), n_control_extsize=len(ce))
    else:
        s.update(extsize=ACCESS_D, control_extsize="", control_depth_reads="", n_extsize=0,
                 n_control_extsize=0)
    return s


def control_spec(route: str, pred: str, track: str) -> str:
    """The `control` cell of the covariates TSV: the predicted control file, or none."""
    if route == "chip":
        return str(Path(pred) / "control" / f"{track}.h5")
    return "none"


def cov_row(target: dict, setup: dict, pred: str) -> dict:
    """One covariates TSV row of a target under the fair protocol; nothing of the target's own
    metadata except its track, id, layer and class enters it."""
    track = (target.get("eic_track") or "").strip() or target["measurement_id"]
    route = setup["route"]
    d = setup["extsize"]
    chip = route == "chip"
    return {"track": track, "route": route, "depth_reads": EIC_DEPTH,
            "read_length": _g(setup["read_length"]), "frag_len": _g(d),
            "control": control_spec(route, pred, track),
            "control_depth_reads": EIC_DEPTH if chip else "",
            "control_read_length": _g(setup["read_length"]) if chip else "",
            "measurement_id": target["measurement_id"], "layer": target.get("layer", ""),
            "assay_class": target["assay_class"], "frag_len_source": "fair_class_median",
            "observed_counts": "", "observed_signal": "", "extsize": _g(d),
            "control_extsize": _g(setup["control_extsize"]) if chip else ""}


def split_targets(evalset: dict, rows_by_id: dict, split: str) -> list[dict]:
    """Target rows of the split's leave-one-assay-out imputation targets, sorted by track."""
    out = []
    for t in evalset["imputation_targets"]:
        if t["split"] != split or t.get("regime", REGIME) != REGIME:
            continue
        out.append(rows_by_id[t["target"]])
    return sorted(out, key=lambda r: (r.get("eic_track") or "").strip() or r["measurement_id"])


# ---------------------------------------------------------------------------- cov (stdlib)
def cmd_cov(a):
    rows = {r["measurement_id"]: r for r in read_tsv(Path(a.tables) / "measurements.tsv")}
    srows = read_tsv(Path(a.stats_tables) / "measurements.tsv")
    ext = {r["measurement_id"]: r for r in read_tsv(Path(a.stats_tables) / "ext.tsv")}
    ev = json.loads(Path(a.evalset).read_text())
    targets = split_targets(ev, rows, a.split)
    setups = {}
    out = []
    for t in targets:
        cls = t["assay_class"]
        if cls not in setups:
            setups[cls] = scoring_setup(srows, ext, cls)
            log(f"class {cls}: {json.dumps(setups[cls])}")
        out.append(cov_row(t, setups[cls], a.pred))
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, COV_COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    log(f"wrote {a.out}: {len(out)} targets of split {a.split}")
    return 0


# ---------------------------------------------------------------------------- predict (kit venv)
def fair_class(kit):
    from tools.t406 import cf_predict as CF
    CF._tools(kit)
    import numpy as np
    from minicandi import contract as K
    from minicandi.predict import Predictor, tiles

    class FairPredictor(Predictor):
        def predict_fair(self, job, chrom, values: dict, want_ctl: bool):
            """(n, mu, control mean or None, c_out row fed) of one chromosome; the target's c_out
            row is `values` (all columns); the control pass asks the control channel at it."""
            row = self.ds.rows[job["target"]]
            t = K.TRACK_INDEX[row["assay"]]
            ci = K.TRACK_INDEX[K.CONTROL]
            if want_ctl and not self.predict_control:
                raise SystemExit(f"{job['target']}: the run has no predict_control")
            nb = self.ds.n_bins[chrom]
            n, mu = np.empty(nb), np.empty(nb)
            ctl = np.empty(nb) if want_ctl else None
            fed = None
            tl = tiles(nb, self.L, self.stride)
            for b0 in range(0, len(tl), self.bs):
                part = tl[b0:b0 + self.bs]
                with self._hidden_target(job):
                    batch = K.collate([self.ds.window(chrom, w, job["inputs"], [job["target"]])
                                       for w, _, _ in part])
                batch = CF.apply_override(batch, t, values)
                fed = fed or batch["c_out"][0, t].tolist()
                p = self._forward(batch)
                if want_ctl:
                    b2 = {k: (v.clone() if hasattr(v, "clone") else v) for k, v in batch.items()}
                    b2["c_out"][:, ci] = b2["c_out"][:, t]
                    b2["y_avail"][:, ci] = True
                    b2["y_kind"][:, ci] = K.KIND_IMPUTE
                    pc = self._forward(b2)["mu"][:, :, ci]
                for i, (w, lo, hi) in enumerate(part):
                    n[lo:hi] = p["n"][i, lo - w:hi - w, t]
                    mu[lo:hi] = p["mu"][i, lo - w:hi - w, t]
                    if want_ctl:
                        ctl[lo:hi] = pc[i, lo - w:hi - w]
            return n, mu, ctl, fed

    return FairPredictor


def class_typical(stats_tables, kit) -> tuple:
    """({class: typical encoded C'}, {class: n rows}) from the run's training tables."""
    from tools.t406 import cf_predict as CF
    CF._tools(kit)
    from minicandi import contract as K
    from minicandi.covariates import NUMERIC, CovariateEncoder, load_covariates_json
    enc = CovariateEncoder(load_covariates_json(Path(stats_tables) / "covariates.json"))
    rows = read_tsv(Path(stats_tables) / "measurements.tsv")
    out, n = {}, {}
    for cls in ROUTES:
        tr = [r for r in rows if r.get("in_eic") == "train" and r.get("assay_class") == cls]
        if tr:
            out[cls] = typical_meta([enc.meta(r) for r in tr], K.META_COLUMNS, set(NUMERIC))
            n[cls] = len(tr)
    return out, n


def _f16(arr):
    """predict.py's counts precision: float16, clipped to [0, 65504]."""
    import numpy as np
    return np.clip(arr, 0.0, float(np.finfo(np.float16).max)).astype(np.float16)


def _write_h5(path: Path, job, groups: dict):
    import h5py
    path.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(path, "w") as f:
        f.attrs.update({"measurement_id": job["target"], "eic_track": job["track"],
                        "dtype_note": "float16, clipped to 65504", "protocol": "t406 FP fair"})
        for name, per_chrom in groups.items():
            g = f.create_group(name)
            for c, arr in per_chrom.items():
                g.create_dataset(c, data=_f16(arr))


def cmd_predict(a):
    import numpy as np
    out = Path(a.out)
    p = fair_class(a.kit)(a.run, a.tables, a.evalset, split=a.split, allow_blind=a.allow_blind,
                          freeze=a.freeze, out=out, device="cpu",
                          chroms=a.chroms.split(",") if a.chroms else None,
                          repeat_blind_reason=a.repeat_blind_reason, log=log)
    jobs = sorted(p.jobs, key=lambda j: j["track"])
    job = jobs[a.task_id] if a.track is None else next(j for j in jobs if j["track"] == a.track)
    done = out / "done" / f"{job['track']}.json"
    if done.is_file():
        log(f"skip: {done} exists")
        return 0
    ledger = entry = None
    if a.split == "blind":
        ledger, entry = p._ledger_start()
    t0 = time.time()
    from minicandi import contract as K
    row = p.ds.rows[job["target"]]
    cls = row["assay_class"]
    typ, ntr = class_typical(a.stats_tables, a.kit)
    values = {i: v for i, v in enumerate(typ[cls])}
    srows = read_tsv(Path(a.stats_tables) / "measurements.tsv")
    ext = {r["measurement_id"]: r for r in read_tsv(Path(a.stats_tables) / "ext.tsv")}
    setup = scoring_setup(srows, ext, cls)
    want_ctl = setup["route"] == "chip"
    orig = [float(x) for x in p.ds.encoder.c_out(row)]
    log(f"{job['track']} ({cls}, {ntr[cls]} training rows) original C' "
        f"{dict(zip(K.META_COLUMNS, orig))}")
    log(f"{job['track']} fair C' {dict(zip(K.META_COLUMNS, typ[cls]))}")
    log(f"{job['track']} route {setup['route']}, lambda {setup['lambda_route']}, d (extsize) "
        f"{setup['extsize']}, control_extsize {setup['control_extsize']}, depth {EIC_DEPTH}, "
        f"read_length {setup['read_length']}")
    counts = {"mu": {}, "n": {}}
    ctls = {}
    fed = None
    ctl_stats = []
    for c in p.chroms:
        tc = time.time()
        n, mu, ctl, f = p.predict_fair(job, c, values, want_ctl)
        fed = fed or f
        counts["mu"][c], counts["n"][c] = _f16(mu), _f16(n)
        if want_ctl:
            ctl_stats.append((float(np.min(ctl)), float(np.mean(ctl)), bool(np.isfinite(ctl).all())))
            ctls[c] = _f16(ctl)
        log(f"{job['track']} {c}: {p.ds.n_bins[c]} bins, {'2 passes' if want_ctl else '1 pass'} "
            f"in {time.time() - tc:.1f} s" + (f"; control min {ctl_stats[-1][0]:.4g} mean "
                                             f"{ctl_stats[-1][1]:.4g}" if want_ctl else ""))
    for d, groups in (("counts", counts), ("control", {"mu": ctls} if want_ctl else None)):
        if groups is None:
            continue
        dst = out / d / f"{job['track']}.h5"
        tmp = dst.with_name(dst.name + ".part")
        _write_h5(tmp, job, groups)
        os.replace(tmp, dst)
    ch = changed(orig, fed, K.META_COLUMNS)
    ed = out / "echo"
    ed.mkdir(parents=True, exist_ok=True)
    with open(ed / f"{job['track']}.tsv", "w") as fh:
        fh.write("track\tassay_class\tcovariate\toriginal\tfed\n")
        for i, col in enumerate(K.META_COLUMNS):
            fh.write(f"{job['track']}\t{cls}\t{col}\t{orig[i]:g}\t{fed[i]:g}\n")
    rec = {"track": job["track"], "measurement_id": job["target"], "assay_class": cls,
           "route": setup["route"], "lambda_route": setup["lambda_route"], "chroms": p.chroms,
           "seconds": time.time() - t0, "original": orig, "fed": fed,
           "changed_excl_depth": [c for c in ch if c != "log2_depth"], "setup": setup,
           "control_min": min((s[0] for s in ctl_stats), default=None),
           "control_finite": all(s[2] for s in ctl_stats)}
    done.parent.mkdir(parents=True, exist_ok=True)
    done.write_text(json.dumps(rec) + "\n")
    log(f"{job['track']} done in {time.time() - t0:.0f} s; changed (excl. depth) "
        f"{rec['changed_excl_depth']}")
    if ledger is not None and all((out / "done" / f"{j['track']}.json").is_file() for j in jobs):
        p._ledger_finish(ledger, entry)
        log("blind pass ledgered as predicted")
    return 0


# ---------------------------------------------------------------------------- score-raw (blind)
def cmd_score_raw(a):
    """Blind: convert (score_ext's extended route), then MOESM2 and MOESM4 on the raw track."""
    sys.path.insert(0, str(Path(a.scorer) / "tools" / "t399"))
    import score_ext  # noqa: F401  (patches score_entry.convert with the extended route)
    SE = score_ext.SE
    cov = SE.read_cov(a.cov, a.track)
    out = Path(a.out)
    raw = out / "raw" / a.track / f"{a.track}.npy"
    SE.convert(a.pred, cov, raw, "plug_in", 1e-6)          # score_entry's run defaults
    SE.score(out, "moesm2", a.track, raw)
    SE.score(out, "moesm4", a.track, raw)                   # raw, as submitted: no QN
    return 0


MOESM4_QN_TITLE = "MOESM4 (QN with own peaks vs the qnorm truth)"
MOESM4_RAW_TITLE = "MOESM4 (raw submitted track vs the qnorm truth; no QN, t406 FP)"


def relabel_moesm4_raw(out) -> int:
    """After score_entry's blind collect: board_moesm4.tsv says kind (column `track`) qn and
    SUMMARY.md says QN, but score-raw scored the raw track. Rewrite both; returns rows relabelled."""
    out = Path(out)
    b = out / "board_moesm4.tsv"
    rows = read_tsv(b)
    n = 0
    for r in rows:
        if r["board"] == "moesm4" and r["track"] == "qn":
            r["track"] = "raw"
            n += 1
    with open(b, "w", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    sm = out / "SUMMARY.md"
    if sm.is_file():
        sm.write_text(sm.read_text().replace(MOESM4_QN_TITLE, MOESM4_RAW_TITLE))
    return n


def cmd_relabel(a):
    log(f"relabelled {relabel_moesm4_raw(a.out)} board_moesm4.tsv rows kind qn -> raw")
    return 0


# ---------------------------------------------------------------------------- collect (laptop)
def board_gwcorr(path) -> dict:
    return {r["experiment"]: float(r["value"]) for r in read_tsv(path)
            if r["measure"] == "gwcorr" and r["experiment"] != "all"}


def summarize(per: list[dict], paired_bootstrap) -> list[tuple]:
    d = [r["delta"] for r in per]
    med, lo, hi = paired_bootstrap(d)
    ch = [r for r in per if r["n_changed_excl_depth"] > 0]
    cols = {}
    for r in per:
        for c in r["changed_excl_depth"]:
            cols[c] = cols.get(c, 0) + 1
    S = [("median_gwcorr_s1", statistics.median(r["gwcorr_s1"] for r in per), "", "", len(per)),
         ("median_gwcorr_fair", statistics.median(r["gwcorr_fair"] for r in per), "", "", len(per)),
         ("median_delta_fair_minus_s1", med, lo, hi, len(per)),
         ("n_delta_negative", sum(x < 0 for x in d), "", "", len(per)),
         ("n_targets_covariates_changed_excl_depth", len(ch), "", "", len(per)),
         ("n_targets_depth_changed", sum(1 for r in per if r["depth_changed"]), "", "", len(per))]
    S += [(f"n_targets_changed_{c}", k, "", "", len(per)) for c, k in sorted(cols.items())]
    for cls in sorted({r["assay_class"] for r in per}):
        x = [r["delta"] for r in per if r["assay_class"] == cls]
        S.append((f"median_delta_{cls}", statistics.median(x), "", "", len(x)))
    return S


def cmd_collect(a):
    from tools.t406.common import paired_bootstrap
    fair, s1 = board_gwcorr(a.fair_board), board_gwcorr(a.s1_board)
    recs = {json.loads(p.read_text())["track"]: json.loads(p.read_text())
            for p in sorted(Path(a.done).glob("*.json"))}
    per = []
    for t in sorted(set(fair) & set(s1)):
        r = recs.get(t, {})
        ch = r.get("changed_excl_depth", [])
        dep = bool(r) and abs(float(r["original"][0]) - float(r["fed"][0])) > 1e-4
        per.append({"track": t, "assay_class": r.get("assay_class", ""),
                    "route": r.get("route", ""), "lambda_route": r.get("lambda_route", ""),
                    "gwcorr_s1": s1[t], "gwcorr_fair": fair[t], "delta": fair[t] - s1[t],
                    "n_changed_excl_depth": len(ch), "changed_excl_depth": ch,
                    "depth_changed": dep})
    out = Path(a.out)
    with open(out / "fair_val_per_target.tsv", "w") as fh:
        fh.write("\t".join(PER_TARGET_COLS) + "\n")
        for r in per:
            fh.write("\t".join(",".join(r[c]) if c == "changed_excl_depth" else _g(r[c])
                               for c in PER_TARGET_COLS) + "\n")
    S = summarize(per, paired_bootstrap) if per else []
    with open(out / "fair_val_summary.tsv", "w") as fh:
        fh.write("key\tvalue\tboot_lo\tboot_hi\tn\n")
        for row in S:
            fh.write("\t".join(_g(x) for x in row) + "\n")
    if len(per) < a.expected or len(recs) < a.expected:
        print(f"INCOMPLETE {len(per)} paired targets, {len(recs)} done records of {a.expected}",
              file=sys.stderr)
        return 1
    m = next(x for x in S if x[0] == "median_delta_fair_minus_s1")
    print(f"fair - S1 median gwcorr delta {m[1]:+.4f} [{m[2]:+.4f}, {m[3]:+.4f}] (n {m[4]})",
          file=sys.stderr)
    return 0


# ---------------------------------------------------------------------------- CLI
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("predict")
    for k in ("kit", "run", "tables", "stats-tables", "evalset", "out"):
        p.add_argument(f"--{k}", required=True)
    p.add_argument("--split", required=True, choices=("val", "blind"))
    p.add_argument("--task-id", type=int, default=0)
    p.add_argument("--track", default=None)
    p.add_argument("--chroms", default=None)
    p.add_argument("--allow-blind", action="store_true")
    p.add_argument("--freeze", default=None)
    p.add_argument("--repeat-blind-reason", default=None)
    p.set_defaults(fn=cmd_predict)
    p = sp.add_parser("cov")
    for k in ("tables", "stats-tables", "evalset", "pred", "out"):
        p.add_argument(f"--{k}", required=True)
    p.add_argument("--split", required=True, choices=("val", "blind"))
    p.set_defaults(fn=cmd_cov)
    p = sp.add_parser("score-raw")
    for k in ("scorer", "pred", "cov", "track", "out"):
        p.add_argument(f"--{k}", required=True)
    p.set_defaults(fn=cmd_score_raw)
    p = sp.add_parser("relabel-moesm4", help="blind collect: board_moesm4 kind qn -> raw")
    p.add_argument("--out", required=True)
    p.set_defaults(fn=cmd_relabel)
    p = sp.add_parser("collect")
    for k in ("fair-board", "s1-board", "done", "out"):
        p.add_argument(f"--{k}", required=True)
    p.add_argument("--expected", type=int, default=43)
    p.set_defaults(fn=cmd_collect)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    if __package__ in (None, ""):                 # run as a script: make `tools.t406` importable
        sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    sys.exit(main())
