#!/usr/bin/env python3
"""Test of score_entry.py's ATAC-seq route on observed counts (t390, D28), and the chip/dnase identity check.

  python atac_test.py test <code root> <out> <track> ...
      Training tracks (truth = the challenge's training bigWig, original 2019 processing). Per track:
      score_entry.py's own val-cov rule on the training tables row (pooled uniform base), make-test
      --from-cov (observed store counts as the prediction), the step-2 conversion (`convert`, plug_in,
      eps 1e-6, as `run`), then raw vs truth (ladder_probe compare: nmse, nmse_asinh, Pearson).
      DNase-seq tracks run beside the ATAC-seq ones as the matched reference.
      -> <out>/check.tsv, <out>/cov.tsv, <out>/raw/<track>/<track>.npy
  python atac_test.py identity <code root> <scored out> <out> <track> ...
      The step-2 conversion with this code for tracks already scored by the previous code (<scored
      out>/raw/<track>/<track>.npy, its covariates.tsv and pred), compared byte for byte.
      -> <out>/identity.tsv
"""
import argparse
import csv
import filecmp
import json
import sys
import tempfile
from pathlib import Path

mode, code = sys.argv[1], sys.argv[2]
sys.path.insert(0, f"{code}/tools/eic_entry")
import score_entry as SE  # noqa: E402

TRAIN = SE.VAL_TRAIN       # the challenge's training bigWigs (training_data/C##M##.bigwig)

if mode == "test":
    out, tracks = Path(sys.argv[3]), sys.argv[4:]
    out.mkdir(parents=True, exist_ok=True)
    d = tempfile.mkdtemp()
    with open(f"{d}/metadata_validation_data.tsv", "w") as fh:     # val-cov reads its track list here
        fh.write("cell_type_id\tmark_id\n" + "".join(f"{t[:3]}\t{t[3:]}\n" for t in tracks))
    SE.VAL_TRUTH = d
    cov = out / "cov.tsv"
    SE.cmd_val_cov(argparse.Namespace(cov=str(cov)))
    rows = []
    for t in tracks:
        SE.cmd_make_test(argparse.Namespace(track=t, pred=str(out / "pred"), cov=str(out / f"cov_{t}.tsv"),
                                            from_cov=str(cov)))
        c = SE.read_cov(out / f"cov_{t}.tsv", t)
        raw = out / "raw" / t / f"{t}.npy"
        SE.convert(out / "pred", c, raw, "plug_in", 1e-6)
        j = out / "compare" / f"{t}_raw_vs_truth.json"
        SE.LP.cmd_compare(argparse.Namespace(a=str(raw), b=f"{TRAIN}/{t}.bigwig", name="raw_vs_truth", out=str(j)))
        r = json.loads(j.read_text())
        rows.append([t, c["route"], c["measurement_id"], c["depth_reads"], c["frag_len"], SE._g(r["nmse"]),
                     SE._g(r["nmse_asinh"]), SE._g(r["pearson"]), SE._g(r["max_abs_diff"]), r["n_bins"]])
        (out / "pred" / "counts" / f"{t}.h5").unlink()                # 0.5 GB each; the store has them
    with open(out / "check.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["track", "route", "measurement_id", "depth_reads", "frag_len", "nmse", "nmse_asinh",
                    "pearson", "max_abs_diff", "n_bins"])
        w.writerows(rows)
    print((out / "check.tsv").read_text())
elif mode == "identity":
    scored, out, tracks = Path(sys.argv[3]), Path(sys.argv[4]), sys.argv[5:]
    rows = []
    for t in tracks:
        old = scored / "raw" / t / f"{t}.npy"
        meta = json.loads(Path(str(old) + ".json").read_text())
        c = SE.read_cov(scored / "covariates.tsv", t)
        new = out / "raw" / t / f"{t}.npy"
        SE.convert(Path(meta["pred"]).parent.parent, c, new, meta["mode"], meta["eps"])
        rows.append([t, c["route"], str(old), str(new), filecmp.cmp(old, new, shallow=False)])
    out.mkdir(parents=True, exist_ok=True)
    with open(out / "identity.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["track", "route", "previous_code_npy", "this_code_npy", "byte_identical"])
        w.writerows(rows)
    print((out / "identity.tsv").read_text())
    sys.exit(0 if all(r[-1] for r in rows) else 1)
