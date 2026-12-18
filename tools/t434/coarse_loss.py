"""Coarse-scale loss lead: the loss-magnitude probe and the pilot scorer.

    python -m tools.t434.coarse_loss probe --run <run dir> --tables <dir> --batches 16 --out <json>
        Loads the run's checkpoint and config, draws training batches (training cell types only,
        the run's own sampler), and reports the per-bin NB loss and the NB loss of the counts summed
        over blocks of 8, 40 and 200 bins (200 bp, 1 kb, 5 kb) under the summed predicted means
        and the moment-matched size (`minicandi.losses.pool_nb`), each with its gradient norm
        over the model parameters. The weight of the coarse term is chosen from this file.

    python -m tools.t434.coarse_loss score --npy <rendered .npy> --track <id> --arm <name> \
        --chroms chr1,chr8,chr21 --out <tsv>
        The frozen scorer's nine measures of one rendered track (pooled chromosomes and each
        chromosome), plus five measures after averaging prediction and truth over consecutive
        blocks of 40 and 200 scored bins (1 kb and 5 kb): mse, gwcorr, gwspear, mse1obs, mse1imp.
        The same five at block size 1 (columns `_25bp`) come from this file's own numpy code, not
        from the frozen scorer: a second route to the scorer's mse, gwcorr and gwspear.
        Truth: the validation board's own cache. Blocks are cut on the blacklist-deleted grid of
        each chromosome, so a block that spans a deleted region joins bins that are not adjacent
        in the genome; the trailing remainder of each chromosome is dropped.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

MEASURES = ("mse", "gwcorr", "gwspear", "mseprom", "msegene", "mseenh", "msevar", "mse1obs",
            "mse1imp")
POOL_MEASURES = ("mse", "gwcorr", "gwspear", "mse1obs", "mse1imp")
POOLS = {"25bp": 1, "1kb": 40, "5kb": 200}
SCALES = (8, 40, 200)


def log(msg):
    print(f"[coarse_loss] {msg}", flush=True)


# ---------------------------------------------------------------------------- probe
def cmd_probe(a) -> int:
    import torch
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from minicandi import train as T
    from minicandi.dataset import OnionDataset
    from minicandi.losses import multiscale_nll, total_loss
    from minicandi.registry import build_model
    run = Path(a.run)
    cfg = T.full_config(json.loads((run / "run.json").read_text())["config"])
    ck = torch.load(run / "ckpt.pt", map_location="cpu", weights_only=False)
    torch.manual_seed(0)
    model = build_model(cfg)
    model.load_state_dict(ck["state_dict"])
    model.train()                       # the loss as training sees it
    ds = OnionDataset(a.tables, "train", cfg, a.seed)
    params = [p for p in model.parameters() if p.requires_grad]
    rows = []
    for k in range(a.batches):
        b = T.to_device(ds.batch(int(cfg["batch_size"]), np.random.default_rng([a.seed, 77, k])),
                        "cpu")
        out = model(b)
        main, parts = total_loss(out, b, cfg)
        import minicandi.contract as C
        mask = C.loss_mask(b)
        terms = {"main": main}
        for s in SCALES:
            terms[f"ms{s}"] = multiscale_nll(out["n"], out["mu"], b["y_counts"], mask, s)
            terms[f"ms{s}_detached_n"] = multiscale_nll(out["n"].detach(), out["mu"],
                                                        b["y_counts"], mask, s)
        r = {"batch": k}
        for name, t in terms.items():
            g = torch.autograd.grad(t, params, retain_graph=True, allow_unused=True)
            r[name] = float(t.detach())
            r[name + "_gradnorm"] = float(torch.sqrt(sum((x * x).sum() for x in g if x is not None)))
        rows.append(r)
        log(json.dumps(r))
    keys = [k for k in rows[0] if k != "batch"]
    summary = {k: float(np.mean([r[k] for r in rows])) for k in keys}
    res = {"run": str(run), "batches": a.batches, "batch_size": int(cfg["batch_size"]),
           "scales_bins": list(SCALES), "mean": summary, "rows": rows}
    Path(a.out).write_text(json.dumps(res, indent=1) + "\n")
    log(f"wrote {a.out}: {json.dumps(summary)}")
    return 0


# ---------------------------------------------------------------------------- score
def _pool(x: np.ndarray, k: int) -> np.ndarray:
    n = x.shape[0] // k
    return x[:n * k].astype(np.float64).reshape(n, k).mean(1)


def pooled_measures(yt: np.ndarray, yp: np.ndarray) -> dict:
    from scipy.stats import spearmanr
    d = yt - yp
    n1 = max(1, int(round(0.01 * yt.shape[0])))
    top_t = np.argsort(-yt, kind="stable")[:n1]
    top_p = np.argsort(-yp, kind="stable")[:n1]
    return {"mse": float(np.mean(d * d)), "gwcorr": float(np.corrcoef(yt, yp)[0, 1]),
            "gwspear": float(spearmanr(yt, yp)[0]),
            "mse1obs": float(np.mean(d[top_t] ** 2)), "mse1imp": float(np.mean(d[top_p] ** 2))}


def write_tsv(path, rows):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def cmd_score(a) -> int:
    from tools.t406 import common as C
    from tools.t406 import conversion as CV
    SE = CV.frozen()[0]
    _, E = C._frozen()
    chroms = sorted(a.chroms.split(","))
    cache = SE.BOARDS["validation"]["cache"]
    adir = E.asset_dir()
    ann = E.load_annotations(adir)
    bl = E.load_blacklist_bins(adir)
    truth = {c: np.load(Path(cache) / "truth" / a.track / f"{c}.npy") for c in chroms}
    pred = E.load_prediction(a.npy, chroms, bl)
    P, T = E.align(pred, truth, chroms)
    rows = []
    for name, cs in [("pooled", chroms)] + [(c, [c]) for c in chroms]:
        r = E.score_reference(T, P, cs, *ann, None)
        yt = np.concatenate([T[c] for c in cs]).astype(np.float64)
        row = {"track": a.track, "arm": a.arm, "chrom_set": name,
               **{m: repr(float(r[m])) for m in MEASURES}, "var_truth": repr(float(yt.var())),
               "n_bins": int(yt.shape[0])}
        for tag, k in POOLS.items():
            pt = np.concatenate([_pool(T[c], k) for c in cs])
            pp = np.concatenate([_pool(P[c], k) for c in cs])
            row.update({f"{m}_{tag}": repr(v) for m, v in pooled_measures(pt, pp).items()})
        rows.append(row)
    write_tsv(a.out, rows)
    log(f"{a.track} {a.arm}: wrote {a.out}")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="tools.t434.coarse_loss", description=__doc__.split("\n")[0])
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("probe")
    p.add_argument("--run", required=True)
    p.add_argument("--tables", required=True)
    p.add_argument("--batches", type=int, default=16)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--out", required=True)
    p.set_defaults(fn=cmd_probe)
    p = sp.add_parser("score")
    p.add_argument("--npy", required=True)
    p.add_argument("--track", required=True)
    p.add_argument("--arm", required=True)
    p.add_argument("--chroms", default="chr1,chr8,chr21")
    p.add_argument("--out", required=True)
    p.set_defaults(fn=cmd_score)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
