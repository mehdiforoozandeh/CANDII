#!/usr/bin/env python3
"""t406: the track index (cruxvault/results/t406/tracks.tsv) and its existence check.

    python tools/t406/build_index.py build --out cruxvault/results/t406/tracks.tsv
    python tools/t406/build_index.py check --index cruxvault/results/t406/tracks.tsv \
        --out cruxvault/results/t406/index_check.txt

`build` runs on the laptop. It pipes this same file to `python3 -` on Nibi (blind board) and on
Fir (validation board), where the `rows` subcommand reads only small text files (covariates
TSVs, the eval set json, measurements.tsv, per-track score TSVs) with the standard library; no
track and no blind truth is opened. `check` sends every path column to the row's cluster and
counts `test -e` hits. Exit 69 or 255 from ssh means the tunnel is down: run `hpc up <cluster>`.
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import os
import subprocess
import sys

COLUMNS = ["board", "track", "cell", "assay_code", "assay_name", "assay_class", "measurement_id",
           "n_inputs", "n_same_class_inputs", "cluster", "scored", "pred_counts", "pred_raw",
           "pred_signal_exp", "pred_signal_plug", "uncapped_raw", "floor_raw", "obs_counts",
           "control", "depth_reads", "extsize", "control_depth_reads", "control_extsize", "route",
           "truth_cache", "average_h5", "board_gwcorr", "floor_board_gwcorr"]
PATH_COLUMNS = ["pred_counts", "pred_raw", "pred_signal_exp", "pred_signal_plug", "uncapped_raw",
                "floor_raw", "obs_counts", "control", "truth_cache", "average_h5"]

SOURCES = {
    "blind": dict(
        cluster="nibi",
        pred="/scratch/mforooz/t399/blind/pred/t401_seed0_cap50M",
        entry="/scratch/mforooz/t399/entry/blind_t401_seed0_cap50M",
        cov="/scratch/mforooz/t399/entry/blind_t401_seed0_cap50M/covariates.tsv",
        uncapped="/scratch/mforooz/t399/entry/blind_t401_seed0",
        floor="/scratch/mforooz/t404/entry/blind_cap",
        truth_cache="/scratch/mforooz/eicx/moesm2/score_cache/pe",   # MOESM2: the board_gwcorr board
        evalset="/scratch/mforooz/t399/blind/eval_tv_cap50M/evalset_blind.json",
        tables="/scratch/mforooz/t399/blind/tables/eic_v1_3_blind_t399_cap50M",
        average="/scratch/mforooz/onion/aux/eic_v1_3_blind_t399_average.h5",
        score_board="moesm2"),
    "validation": dict(
        cluster="fir",
        pred="/scratch/mforooz/t399/val_pred/t401_seed0",
        entry="/scratch/mforooz/t399/entry/val_t401_seed0",
        cov="/scratch/mforooz/t399/entry/val_cov_ext.tsv",
        uncapped="",
        floor="/scratch/mforooz/t399/entry/val_floor",
        truth_cache="/scratch/mforooz/eicx/val/score_cache",
        evalset="/project/def-maxwl/mforooz/ONION/eval/eic_v1_3/evalset.json",
        tables="/project/def-maxwl/mforooz/ONION/tables/eic_v1_3",
        average="/scratch/mforooz/onion/aux/eic_v1_3_average.h5",
        score_board="validation"),
}
# The second blind truth cache (MOESM4, quantile-normalized) is not a column; wave 1 reads it as
# QNORM_CACHE in tools/t406/common.py.


def _class(assay_class):
    return "accessibility" if assay_class.startswith("accessibility") else assay_class


def _all23_gwcorr(path):
    """gwcorr of the all23 row of a score_entry per-track score TSV ('' when absent)."""
    if not os.path.exists(path):
        return ""
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["chrom_set"] == "all23":
                return r["gwcorr"]
    return ""


def cmd_rows(a):
    """On the cluster: the board's rows as TSV on stdout (standard library only)."""
    S = SOURCES[a.board]
    with open(S["cov"]) as fh:
        cov = list(csv.DictReader(fh, delimiter="\t"))
    with open(os.path.join(S["tables"], "measurements.tsv")) as fh:
        meas = {r["measurement_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
    with open(S["evalset"]) as fh:
        targets = json.load(fh)["imputation_targets"]
    lo = {}
    for t in targets:
        if t["regime"] == "leave_one_assay_out":
            if t["target"] in lo:
                raise SystemExit(f"{t['target']}: two leave_one_assay_out targets")
            lo[t["target"]] = t
    w = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    w.writerow(COLUMNS)
    for c in cov:
        T, mid = c["track"], c["measurement_id"]
        m = meas[mid]
        cls = _class(m["assay_class"])
        t = lo.get(mid)
        if t is None:   # C25M26: covariates name the .pooled.uniform.se row, the eval set the .br1 one
            same = [v for k, v in lo.items() if k.split(".")[0] == mid.split(".")[0]]
            t = same[0] if len(same) == 1 else None
        if t is None:   # C34M02, C50M02: no eval-set target, no prediction

            n_in = n_same = ""
        else:
            n_in = len(t["inputs"])
            n_same = sum(_class(meas[i]["assay_class"]) == cls for i in t["inputs"])
        sb = S["score_board"]
        model = os.path.join(S["entry"], "scores", f"{sb}_{T}.tsv")
        floor = os.path.join(S["floor"], "scores", f"{sb}_{T}.tsv")
        scored = int(os.path.exists(model))
        w.writerow([
            a.board, T, T[:3], T[3:], m["assay"], cls, mid, n_in, n_same, S["cluster"], scored,
            f"{S['pred']}/counts/{T}.h5", f"{S['entry']}/raw/{T}/{T}.npy",
            f"{S['pred']}/signal/{T}.npy", f"{S['pred']}/signal_plug_in/{T}.npy",
            f"{S['uncapped']}/raw/{T}/{T}.npy" if S["uncapped"] else "",
            f"{S['floor']}/raw/{T}/{T}.npy", c["observed_counts"], c["control"], c["depth_reads"],
            c["extsize"], c["control_depth_reads"], c["control_extsize"], c["route"],
            S["truth_cache"], S["average"], _all23_gwcorr(model), _all23_gwcorr(floor)])
    return 0


def _ssh(host, cmd, stdin=None):
    p = subprocess.run(["ssh", "-o", "BatchMode=yes", host, cmd], input=stdin,
                       capture_output=True, text=True)
    if p.returncode in (69, 255):
        raise SystemExit(f"ssh {host} exited {p.returncode}: the tunnel is down. "
                         f"Run `hpc up {host}`, then rerun.")
    if p.returncode:
        raise SystemExit(f"ssh {host} {cmd!r} failed ({p.returncode}): {p.stderr[-2000:]}")
    return p.stdout


def cmd_build(a):
    src = open(__file__).read()
    rows = []
    for board in ("blind", "validation"):
        out = _ssh(SOURCES[board]["cluster"], f"python3 - rows --board {board}", stdin=src)
        r = list(csv.DictReader(io.StringIO(out), delimiter="\t"))
        if not r or list(r[0].keys()) != COLUMNS:
            raise SystemExit(f"{board}: bad rows from the cluster")
        rows += r
    tmp = a.out + ".tmp"
    with open(tmp, "w", newline="") as fh:
        w = csv.DictWriter(fh, COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    os.replace(tmp, a.out)
    print(f"build: wrote {a.out}, {len(rows)} rows")
    return 0


def cmd_check(a):
    with open(a.index) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    lines = []
    for cl in ("nibi", "fir"):
        sub = [r for r in rows if r["cluster"] == cl]
        probes = []
        for col in PATH_COLUMNS:
            for r in sub:
                p = "" if r[col] == "none" else r[col]      # a dnase/atac row has no control
                if col == "truth_cache" and p:
                    p = f"{p}/truth/{r['track']}/chrX.npy"     # chrX marks a complete cache
                probes.append((col, p))
        want = "\n".join(p for _, p in probes if p) + "\n"
        got = _ssh(cl, 'while read -r p; do test -e "$p" && echo 1 || echo 0; done',
                   stdin=want).split()
        hits = iter(got)
        for col in PATH_COLUMNS:
            has = [r for r in sub if r[col] not in ("", "none")]
            e = sum(int(next(hits)) for _ in has)
            n = len(has)
            lines.append(f"{cl}\t{col}\t{e} of {n}")
    with open(a.out, "w") as fh:
        fh.write("cluster\tcolumn\texisting\n" + "\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("rows"); p.add_argument("--board", choices=sorted(SOURCES), required=True)
    p.set_defaults(fn=cmd_rows)
    p = sp.add_parser("build"); p.add_argument("--out", required=True); p.set_defaults(fn=cmd_build)
    p = sp.add_parser("check"); p.add_argument("--index", required=True)
    p.add_argument("--out", required=True); p.set_defaults(fn=cmd_check)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
