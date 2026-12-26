"""t434 gaze3 arms: inputs of the pilot arms, built once on Solar (exploration only).

    python -m tools.t434.gaze3_arms_prep --gaze /project/compbio-lab/mfa76/gaze3 \
        --tables <pt_tr>/tables/eic --out /project/compbio-lab/mfa76/gaze3/arms --config <plain pilot_config.json>

Writes under --out:
  seqemb/<chrom>.h5   "emb" float32 [bins, 4] for chr1 and chr21: GC fraction of the 25 bp bin, CpG
                      observed/expected over the 200 bp around the bin (4 CpG N / GC^2, clipped to 2.5),
                      CpG-island flag, 36-mer mappability; each with a fixed centre and scale
  gc_scalar.tsv       one row per training control experiment: the GC-response scalar = Pearson
                      correlation, over the 10 kb blocks of chr1 (the training chromosome), of GC
                      content with arcsinh(control / mean) minus the mean of the other controls
  pt_gc/tables/eic    a copy of the tables whose `lab` column holds the level of that scalar of the
                      row's control (8 levels of width 0.25; empty = no training control), with the
                      `lab` vocabulary of covariates.json replaced; pt_gc/genome links to the genome
  score/chr21_gcclass.npy  uint8 per 25 bp bin: 0, 1, 2 = 1 kb GC below 0.40, 0.40 to 0.52, above;
                      3 = not a valid bin (gaze3 cache mask)
Prints the width of the plain model (the arms without a DNA encoder keep it).
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import shutil
import sys
from pathlib import Path

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
for _p in (ROOT / "tools", ROOT):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

LEVEL_WIDTH = 0.25


def box(x, k):
    c = np.concatenate([[0.0], np.cumsum(x, dtype=np.float64)])
    lo = np.clip(np.arange(len(x)) - k // 2, 0, len(x)); hi = np.clip(lo + k, 0, len(x))
    return c[hi] - c[lo]


def level(s: float) -> str:
    return f"gc{int(np.clip(np.floor((s + 1.0) / LEVEL_WIDTH), 0, 7))}"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gaze", required=True); ap.add_argument("--tables", required=True)
    ap.add_argument("--out", required=True); ap.add_argument("--config", required=True)
    a = ap.parse_args(argv)
    G, T, O = Path(a.gaze), Path(a.tables), Path(a.out)
    (O / "seqemb").mkdir(parents=True, exist_ok=True); (O / "score").mkdir(exist_ok=True)
    for c in ("chr1", "chr21"):
        gc = np.load(G / "annot" / c / "gc.npy").astype(np.float64)
        cpg = np.load(G / "annot" / c / "cpg.npy").astype(np.float64)
        g8, c8 = box(gc, 8), box(cpg, 8)
        oe = np.where(g8 > 0, 4.0 * c8 * 200.0 / np.maximum(g8, 1.0) ** 2, 0.0).clip(0, 2.5)
        emb = np.stack([(gc / 25.0 - 0.41) / 0.12, (oe - 0.25) / 0.3,
                        (np.load(G / "annot" / c / "cgi.npy") > 0).astype(np.float64),
                        (np.load(G / "annot" / c / "umap36.npy") / 25.0 - 0.9) / 0.3], 1).astype(np.float32)
        with h5py.File(O / "seqemb" / f"{c}.h5", "w") as f:
            f.create_dataset("emb", data=emb, chunks=(4096, 4))
        print(c, "seqemb", emb.shape, emb.mean(0).round(3), emb.std(0).round(3), flush=True)
        if c == "chr21":
            cls = np.digitize(box(gc, 40) / 1000.0, [0.40, 0.52]).astype(np.uint8)
            cls[~np.load(G / "cache" / c / "valid.npy")] = 3
            np.save(O / "score" / "chr21_gcclass.npy", cls)
            print("gcclass", np.bincount(cls, minlength=4), flush=True)
    # GC-response scalar of every training control, chr1 only
    idx = list(csv.DictReader(open(G / "cache" / "base.index.tsv"), delimiter="\t"))
    means = json.loads((G / "cache" / "meta.json").read_text())["means"]
    ctl = [i for i, r in enumerate(idx) if r["assay_class"] == "control" and r["in_eic"] == "train"]
    base = np.load(G / "cache" / "chr1" / "base.npy", mmap_mode="r")
    valid = np.load(G / "cache" / "chr1" / "valid.npy"); K = 400; nb = len(valid) // K
    nv = valid[:nb * K].reshape(nb, K).sum(1); ok = nv >= K // 2
    gcb = (np.load(G / "annot" / "chr1" / "gc.npy")[:nb * K] * valid[:nb * K]).reshape(nb, K).sum(1) / np.maximum(nv, 1) / 25.0
    tm = np.stack([np.arcsinh((np.asarray(base[i][:nb * K], np.float64) * valid[:nb * K]).reshape(nb, K).sum(1)
                              / np.maximum(nv, 1) / means[i]) for i in ctl])[:, ok]
    g = gcb[ok] - gcb[ok].mean(); scal = {}
    for j, i in enumerate(ctl):
        r = tm[j] - np.delete(tm, j, 0).mean(0); r = r - r.mean()
        scal[idx[i]["experiment"]] = (float((r * g).sum() / np.sqrt((r * r).sum() * (g * g).sum())), idx[i]["lab"])
    with open(O / "gc_scalar.tsv", "w") as f:
        f.write("control_experiment\tlab\tgc_response\tlevel\n")
        for e, (s, lab) in sorted(scal.items()):
            f.write(f"{e}\t{lab}\t{s:.4f}\t{level(s)}\n")
    # the tables with the lab column replaced
    D = O / "pt_gc" / "tables" / "eic"; D.mkdir(parents=True, exist_ok=True)
    for p in T.iterdir():
        if p.is_file() and p.name not in ("measurements.tsv", "covariates.json"):
            shutil.copy2(p, D / p.name)
    if not (O / "pt_gc" / "genome").exists():
        os.symlink(os.path.realpath(T.parent.parent / "genome"), O / "pt_gc" / "genome")
    with open(T / "measurements.tsv", newline="") as f:
        rd = csv.DictReader(f, delimiter="\t"); rows = list(rd); cols = rd.fieldnames
    n = {"known": 0, "unknown": 0}; by_lab = {}
    for r in rows:
        e = (r["experiment"] if r["assay"] == "chipseq-control" else r["control_measurement_id"].split(".")[0])
        lab0 = r["lab"]; r["lab"] = level(scal[e][0]) if e in scal else ""
        n["known" if r["lab"] else "unknown"] += 1
        by_lab.setdefault(lab0, {}).setdefault(r["lab"] or "none", 0); by_lab[lab0][r["lab"] or "none"] += 1
    with open(D / "measurements.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, cols, delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
    spec = json.loads((T / "covariates.json").read_text()); spec["vocab"]["lab"] = [f"gc{k}" for k in range(8)]
    (D / "covariates.json").write_text(json.dumps(spec, indent=1))
    print("rows", n, "\nlevel by original lab", json.dumps(by_lab, indent=1), flush=True)
    # width of the plain model
    from minicandi.registry import build_model
    cfg = json.loads(Path(a.config).read_text())
    m = build_model(cfg); print("plain width", m.width, "params", m.param_count())
    for name, ch in (("nodna", {"dna": "off"}),
                     ("seqtracks", {"dna": "precomputed", "dna_embedding_dim": 4, "dna_embedding_norm": False})):
        m2 = build_model({**cfg, **ch, "width": int(m.width)}); print(name, "params at the plain width", m2.param_count())
    return 0


if __name__ == "__main__":
    sys.exit(main())
