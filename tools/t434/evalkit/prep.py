"""t434 evalkit: the one-time cache and the reference entries (CPU; validation and training data only).

    python prep.py base --run RUN      regions.json, annot_chr21.npz, truth_chr21.npz (45 validation bigWigs)
    python prep.py average             avg_train_chr21.npz: per assay, the per-bin mean of the
                                       challenge's training bigWigs (the round-1 Average baseline)
    python prep.py refs --run RUN      refs/average_training_signal.json and
                                       refs/observed_counts_through_transform.json

No blind file is opened: the only folders read are <challenge>/validation_data and
<challenge>/training_data, and the dataset's validation targets and their controls.
"""
from __future__ import annotations

import argparse
import json
import re
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ek_lib as K  # noqa: E402

from onion_eval import eic_score as E  # noqa: E402

VAL = Path(K.CHALLENGE) / "validation_data"
TRAIN = Path(K.CHALLENGE) / "training_data"


def _bin(path) -> np.ndarray:
    return E.bin_bigwig(str(path), [K.CHROM])[K.CHROM]


def _atomic_npz(path, **arrs) -> None:
    tmp = Path(str(path) + ".tmp.npz")
    np.savez(tmp, **arrs)
    tmp.replace(path)


def predictor(run):
    import torch
    from minicandi.dataset import tables_sha256
    from minicandi.predict import Predictor
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from score import remap_cfg
    cfg = remap_cfg(dict(torch.load(Path(run) / "ckpt.pt", map_location="cpu",
                                    weights_only=False)["config"]))
    ev = json.loads(Path(K.EVALSET).read_text())
    ev["tables_sha256"] = tables_sha256(K.TABLES)
    tmp = Path(tempfile.mkdtemp())
    (tmp / "evalset.json").write_text(json.dumps(ev))
    return Predictor(run, K.TABLES, tmp / "evalset.json", split="val", out=tmp / "o",
                     model=torch.nn.Identity(), config=cfg, device="cpu", log=lambda *m: None)


def base(a) -> None:
    K.CACHE.mkdir(parents=True, exist_ok=True)
    p = predictor(a.run)
    n = int(p.ds.n_bins[K.CHROM])
    K.write_json(K.CACHE / "regions.json", {"chrom": K.CHROM, "n_bins": n, "region_bins": K.REGION_BINS,
                                            "seed": K.REGION_SEED, "edge": K.EDGE,
                                            "starts": K.draw_regions(n)})
    prom, body, enh = E.load_annotations(E.asset_dir())
    bl = E.load_blacklist_bins(E.asset_dir()).get(K.CHROM, np.zeros(0, np.int64))
    cover = {}
    for name, iv in (("prom", prom), ("gene", body), ("enh", enh)):
        w = np.zeros(n, np.int32)
        np.add.at(w, E._flat_idx(iv.get(K.CHROM), n), 1)
        cover[name] = w
    black = np.zeros(n, np.int8)
    black[bl[bl < n]] = 1
    _atomic_npz(K.CACHE / "annot_chr21.npz", blacklist=black, **cover)
    tracks = sorted(j["track"] for j in p.jobs)
    print(f"{len(tracks)} validation targets; chr21 {n} bins; blacklist {int(black.sum())} bins", flush=True)
    missing = [t for t in tracks if not (VAL / f"{t}.bigwig").is_file()]
    if missing:
        raise FileNotFoundError(f"no validation bigWig for {missing}")
    t0 = time.time()
    with ProcessPoolExecutor(a.workers) as ex:
        arrs = list(ex.map(_bin, [VAL / f"{t}.bigwig" for t in tracks]))
    _atomic_npz(K.CACHE / "truth_chr21.npz", **{t: x[:n] for t, x in zip(tracks, arrs)})
    print(f"truth binned in {time.time() - t0:.0f} s", flush=True)


def _mean_of(paths) -> tuple:
    acc = None
    for q in paths:
        x = _bin(q).astype(np.float64)
        acc = x if acc is None else acc + x
    return acc, len(paths)


def average(a) -> None:
    assays = sorted({re.search(r"M\d+", q.name).group(0) for q in VAL.glob("C*M*.bigwig")})
    out, members = {}, {}
    t0 = time.time()
    for m in assays:
        paths = sorted(TRAIN.glob(f"C*{m}.bigwig"))
        members[m] = [q.name for q in paths]
        if not paths:
            continue
        parts = [paths[i::a.workers] for i in range(a.workers) if paths[i::a.workers]]
        with ProcessPoolExecutor(len(parts)) as ex:
            res = list(ex.map(_mean_of, parts))
        out[m] = (sum(r[0] for r in res) / sum(r[1] for r in res)).astype(np.float32)
        print(f"{m}: {len(paths)} training tracks, {time.time() - t0:.0f} s", flush=True)
    _atomic_npz(K.CACHE / "avg_train_chr21.npz", **out)
    K.write_json(K.CACHE / "avg_train_members.json", members)


def refs(a) -> None:
    from onion_eval import signal_from_counts as SIG
    reg = K.load_regions()
    starts = reg["starts"]
    masks = K.load_masks(starts)
    truth = np.load(K.CACHE / "truth_chr21.npz")
    avg = np.load(K.CACHE / "avg_train_chr21.npz")
    p = predictor(a.run)
    G = K.REGION_BINS
    meta = {"chrom": K.CHROM, "regions": len(starts), "region_bins": G, "edge": K.EDGE,
            "kept_bins": int(masks["keep"].sum())}
    rows_avg, rows_obs = [], []
    for job in p.jobs:
        row = p.ds.rows[job["target"]]
        base_row = {"track": job["track"], "target": job["target"], "assay": row["assay"],
                    "cell": row["cell"]}
        tr = K.gather(truth[job["track"]], starts)
        m = re.search(r"M\d+", job["track"]).group(0)
        if m in avg.files:
            r = K.signal_metrics(tr, K.gather(avg[m], starts), masks)
            rows_avg += [{**base_row, "cond": c, **r} for c in K.CONDS]
        y = np.concatenate([p.ds.read(job["target"], K.CHROM, s, G) for s in starts]).astype(np.float64)
        try:
            sig, src = SIG.signal_from_nb(np.ones_like(y), y, p.signal_row(job["target"])[0], ds=p.ds,
                                          regions=[(K.CHROM, s) for s in starts], rb=G, mode="plug_in")
            r = K.signal_metrics(tr, np.asarray(sig, np.float64), masks)
            rows_obs += [{**base_row, "cond": c, "lambda_source": src, **r} for c in K.CONDS]
        except (ValueError, KeyError) as e:
            print(f"{job['track']}: no observed-count signal ({e})", flush=True)
        print(job["track"], flush=True)
    d = K.CACHE.parent / "refs"
    K.write_json(d / "average_training_signal.json", {
        **meta, "name": "REF average of training (signal)", "ranked": True, "complete": True,
        "note": "per assay, the per-bin mean of the challenge's training bigWigs (round-1 Average); "
                "no model; the same row is written under both input conditions",
        "summary": K.summarize(rows_avg), "rows": rows_avg})
    K.write_json(d / "observed_counts_through_transform.json", {
        **meta, "name": "CEILING observed counts through the transform", "ranked": False, "complete": True,
        "note": "the target's own observed counts through the count-to-signal route; it reads the "
                "truth, so it is the ceiling of the transform and never a ranked entry",
        "summary": K.summarize(rows_obs), "rows": rows_obs})


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=("base", "average", "refs"))
    ap.add_argument("--run", default="/project/compbio-lab/mfa76/t434_iter/runs/c1_base/seed0")
    ap.add_argument("--workers", type=int, default=6)
    a = ap.parse_args(argv)
    {"base": base, "average": average, "refs": refs}[a.step](a)
    return 0


if __name__ == "__main__":
    sys.exit(main())
