"""t412 fast loop: count-level scores of one trained run on chr1, chr8 and chr21.

    python tools/t412/fastloop/fast_score.py --run <run dir> --eval-tables <real c3 tables>
        --eval-dir <prep.py eval dir> --evalset <sparse evalset json> --out <score.json>
        [--train-tables <tables the run trained on; default run.json "tables">]
        [--device cuda] [--workers 8] [--stride-bins 512] [--max-targets N]

Two eval sets, both leave-one-assay-out, both on the sparse evalset's regions that lie on the three
chromosomes (16,384-bin blocks; chr1 22, chr8 9, chr21 4 on eic_v1_3_1, i.e. 573,440 bins):
  val      the sparse validation targets (split val of --evalset)
  holdout  the shifted-setup holdout (<eval dir>/evalset_holdout.json, prep.py)
Each block is tiled as predict.py tiles a chromosome (windows of the run's L every --stride-bins
bins, centre crops kept). The target's own track reads as zeros while windows are built.

Arms (only c_out[:, t] of the target changes; inputs never change):
  F  fair (primary)   the class's training-typical setup (<eval dir>/typical_setup.json, prep.py)
  A  original         the target's own covariates (diagnostic)
  B  blind setup      run type, read length, lab, platform of the blind targets of the class
                      (BLIND_SETUP, copied from t406 cf_predict.py; diagnostic)
Covariates are encoded with the TRAINING tables' covariates.json (categorical ids are vocabulary
indices, so the run's own vocabulary must encode them). The per-position Average input is the core
tables' Average (<eval dir>/core_average.h5), the same for every run.

Per target and arm, over the blocks' bins minus the ENCODE blacklist (eic_score's rule):
r_mu_obs = Pearson(predicted NB mean, observed target counts); nb_nll = mean NB negative
log-likelihood of the observed counts (contract.nb_nll); poisson_dev = mean Poisson deviance of
the observed counts from mu. r_avg_obs = Pearson(the Average rate of the target's assay, observed
counts): the per-position Average baseline.
Per target also a bin-block bootstrap 95 % interval of r (resampling the evalset regions;
`r_mu_obs_<arm>_block_ci`): the interval of the holdout, which is a single-experiment check.
Summary per eval set: median r_mu_obs per arm with a bootstrap 95 % interval of the median over
targets; the paired median of A - B and F - B with a bootstrap interval (10,000 resamples,
seed 0; the rule of t406 common.paired_bootstrap).
"""
from __future__ import annotations

import argparse
import gzip
import json
import sys
import time
from pathlib import Path

import numpy as np
import torch

_TOOLS = Path(__file__).resolve().parents[2]
_REPO = _TOOLS.parent
if str(_TOOLS) not in sys.path:
    sys.path.insert(0, str(_TOOLS))

from minicandi import contract as K  # noqa: E402
from minicandi.covariates import CATEGORICAL, CovariateEncoder, load_covariates_json  # noqa: E402
from minicandi.dataset import OnionDataset  # noqa: E402
from minicandi.predict import tiles  # noqa: E402

CHROMS = ("chr1", "chr8", "chr21")
ARMS = ("F", "A", "B")
#: copied from chunk/t406-CF tools/t406/cf_predict.py (the blind setup of each class)
FIELDS = {"run_type_pe": "run_type", "read_length": "read_length", "lab_id": "lab",
          "platform_id": "platform"}
_SNYDER = {"run_type": "paired-ended", "read_length": "100", "lab": "Michael Snyder, Stanford",
           "platform": "OBI:0002049"}
BLIND_SETUP = {"broad_histone": _SNYDER, "narrow_histone": _SNYDER, "accessibility_atac": _SNYDER,
               "accessibility_dnase": {"run_type": "paired-ended", "read_length": "76",
                                       "lab": "John Stamatoyannopoulos, UW",
                                       "platform": "OBI:0002049"}}
BLACKLIST = _REPO / "src" / "candi" / "bench" / "assets" / "hg38.blacklist.bed.gz"
N_BOOT = 10_000


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def row_class(row) -> str:
    return row.get("assay_class") or K.assay_class(row["assay"])


def blacklist_bins(path=BLACKLIST) -> dict:
    """chrom -> sorted bin ids overlapping the blacklist (eic_score.load_blacklist_bins)."""
    bins = {}
    with gzip.open(path, "rt") as fh:
        for line in fh:
            f = line.split()
            if f:
                bins.setdefault(f[0], set()).update(range(int(f[1]) // 25, int(f[2]) // 25 + 1))
    return {c: np.array(sorted(v), np.int64) for c, v in bins.items()}


def blind_values(row, enc) -> dict:
    """{c_out column: value} of arm B (cf_predict.blind_values)."""
    v = enc.c_out({**row, **BLIND_SETUP[row_class(row)]})
    return {K.META_COLUMNS.index(c): float(v[K.META_COLUMNS.index(c)]) for c in FIELDS}


def fair_values(row, enc, typical: dict) -> dict:
    """{c_out column: value} of arm F: every META column from typical_setup.json."""
    t = typical[row_class(row)]
    pseudo = {f: t[f] for f in ("pipeline", "pipeline_version", "lab", "platform")}
    pseudo["antibody"] = typical["_antibody_by_assay"].get(row["assay"]) or t["antibody_class_mode"]
    pseudo["donor"] = typical["_donor_by_cell"].get(row["cell"]) or t["donor_class_mode"]
    out = {K.META_COLUMNS.index("log2_depth"): float(t["log2_depth"])}
    for c in ("run_type_pe", "read_length", "dedup_on", "mapq_threshold"):
        out[K.META_COLUMNS.index(c)] = float(t[c])
    for col, field in CATEGORICAL.items():
        out[K.META_COLUMNS.index(col)] = float(enc.cat_id(field, pseudo[field]))
    return out


def apply_override(batch: dict, t: int, values: dict | None) -> dict:
    """A shallow copy of `batch` whose c_out[:, t, i] = values[i] (cf_predict.apply_override)."""
    if not values:
        return batch
    b = dict(batch)
    c = batch["c_out"].clone()
    for i, v in values.items():
        c[:, t, i] = v
    b["c_out"] = c
    return b


def pearson(x, y) -> float:
    x = np.asarray(x, np.float64)
    y = np.asarray(y, np.float64)
    dx, dy = x - x.mean(), y - y.mean()
    den = np.sqrt(np.dot(dx, dx) * np.dot(dy, dy))
    return float(np.dot(dx, dy) / den) if den > 0 else float("nan")


def boot_median(v, seed=0) -> tuple:
    """(median, 2.5 %, 97.5 %) of the medians of N_BOOT resamples over targets (common.paired_bootstrap)."""
    d = np.asarray(v, np.float64)
    d = d[~np.isnan(d)]
    if d.size == 0:
        return (float("nan"),) * 3
    rng = np.random.default_rng(seed)
    meds = np.median(d[rng.integers(0, d.size, size=(N_BOOT, d.size))], axis=1)
    lo, hi = np.percentile(meds, [2.5, 97.5])
    return float(np.median(d)), float(lo), float(hi)


class Blocks(torch.utils.data.Dataset):
    """Item k = (job, block): every tile window of the block with the target hidden, collated, plus
    the target's observed counts and the Average rate on the block."""

    def __init__(self, ds: OnionDataset, items: list, L: int, stride: int):
        self.ds, self.items, self.L, self.stride = ds, items, L, stride

    def __len__(self):
        return len(self.items)

    def __getitem__(self, k):
        job, chrom, s0, n = self.items[k]
        ds = self.ds
        row = ds.rows[job["target"]]
        t = K.TRACK_INDEX[row["assay"]]
        obs = ds.read(job["target"], chrom, s0, n).astype(np.float64)
        avg = ds.average(row["cell"], chrom, s0, n)[:, t].astype(np.float64)
        keep = set(job["inputs"]) | set(ds.train_base.values())
        hide = {m for m, r in ds.rows.items()
                if r["cell"] == row["cell"] and r["assay"] == row["assay"]} - keep
        orig = ds.read

        def read(mid, ch, start, L=None, which="counts"):
            if mid in hide:
                return np.zeros(ds.L if L is None else int(L), np.int32)
            return orig(mid, ch, start, L, which)
        ds.read = read
        try:
            tl = [(w + s0, lo + s0, hi + s0) for w, lo, hi in tiles(n, self.L, self.stride)]
            batch = K.collate([ds.window(chrom, w, job["inputs"], [job["target"]])
                               for w, _, _ in tl])
        finally:
            ds.read = orig
        return {"k": k, "batch": batch, "tiles": tl, "obs": obs, "avg": avg}


def block_boot_r(xs: list, ys: list, seed=0) -> list:
    """[2.5 %, 97.5 %] of Pearson r over N_BOOT resamples of the bin blocks (evalset regions) with
    replacement: the interval of ONE target's r (the holdout is one experiment)."""
    st = np.array([[x.size, x.sum(), y.sum(), (x * x).sum(), (y * y).sum(), (x * y).sum()]
                   for x, y in zip(xs, ys)], np.float64)
    if len(st) < 2:
        return [float("nan"), float("nan")]
    rng = np.random.default_rng(seed)
    w = np.stack([np.bincount(rng.integers(0, len(st), len(st)), minlength=len(st))
                  for _ in range(N_BOOT)]).astype(np.float64)
    n, sx, sy, sxx, syy, sxy = (w @ st).T
    cov = sxy - sx * sy / n
    den = np.sqrt((sxx - sx * sx / n) * (syy - sy * sy / n))
    r = np.where(den > 0, cov / np.where(den > 0, den, 1.0), np.nan)
    lo, hi = np.nanpercentile(r, [2.5, 97.5])
    return [float(lo), float(hi)]


def nb_nll_mean(n, mu, y) -> float:
    return float(K.nb_nll(torch.as_tensor(n), torch.as_tensor(mu), torch.as_tensor(y)))


def poisson_dev(mu, y) -> float:
    mu = np.maximum(mu, 1e-6)
    term = np.where(y > 0, y * np.log(np.where(y > 0, y, 1.0) / mu), 0.0)
    return float(np.mean(2.0 * (term - (y - mu))))


def score_set(name, model, ds, jobs, regions, rb, enc, typical, bl, device, workers, stride,
              infer_batch) -> list:
    """Per-target metric dicts of one eval set."""
    L = ds.L
    items = []
    for j in jobs:
        for chrom, s in regions:
            n = min(rb, ds.n_bins[chrom] - int(s))
            if n >= L:
                items.append((j, chrom, int(s), n))
    acc = {j["target"]: {"mu": {a: [] for a in ARMS}, "n": {a: [] for a in ARMS}, "obs": [],
                         "avg": []} for j in jobs}
    vals = {}
    for j in jobs:
        row = ds.rows[j["target"]]
        vals[j["target"]] = {"F": fair_values(row, enc, typical), "A": None,
                             "B": blind_values(row, enc)}
    loader = torch.utils.data.DataLoader(Blocks(ds, items, L, stride), batch_size=None,
                                         num_workers=workers, shuffle=False,
                                         prefetch_factor=4 if workers else None,
                                         persistent_workers=False)
    t0 = time.time()
    echo = {}
    for i, it in enumerate(loader):
        job, chrom, s0, n = items[it["k"]]
        row = ds.rows[job["target"]]
        t = K.TRACK_INDEX[row["assay"]]
        a = acc[job["target"]]
        ids = bl.get(chrom)
        mask = np.ones(n, bool)
        if ids is not None and len(ids):
            sel = ids[(ids >= s0) & (ids < s0 + n)] - s0
            mask[sel] = False
        a["obs"].append(np.asarray(it["obs"], np.float64)[mask])
        a["avg"].append(np.asarray(it["avg"], np.float64)[mask])
        a.setdefault("blocks", []).append(f"{chrom}:{s0}")
        for arm in ARMS:
            b = apply_override(it["batch"], t, vals[job["target"]][arm])
            echo.setdefault((job["target"], arm), b["c_out"][0, t].tolist())
            mu = np.empty(n)
            nn_ = np.empty(n)
            B = b["c_out"].shape[0]
            for b0 in range(0, B, infer_batch):
                sub = {k: (v[b0:b0 + infer_batch].to(device) if torch.is_tensor(v) else v)
                       for k, v in b.items()}
                with torch.no_grad():
                    o = model(sub)
                pm = o["mu"][:, :, t].double().cpu().numpy()
                pn = o["n"][:, :, t].double().cpu().numpy()
                for q, (w, lo, hi) in enumerate(it["tiles"][b0:b0 + infer_batch]):
                    mu[lo - s0:hi - s0] = pm[q, lo - w:hi - w]
                    nn_[lo - s0:hi - s0] = pn[q, lo - w:hi - w]
            a["mu"][arm].append(mu[mask])
            a["n"][arm].append(nn_[mask])
        if (i + 1) % 50 == 0 or i + 1 == len(items):
            log(f"{name}: {i + 1}/{len(items)} blocks in {time.time() - t0:.0f} s")
    out = []
    for j in jobs:
        a = acc[j["target"]]
        if not a["obs"]:
            continue
        row = ds.rows[j["target"]]
        y = np.concatenate(a["obs"])
        rec = {"target": j["target"], "eic_track": row.get("eic_track", ""), "cell": row["cell"],
               "assay": row["assay"], "assay_class": row_class(row), "n_inputs": len(j["inputs"]),
               "n_bins": int(y.size), "obs_mean": float(y.mean()),
               "r_avg_obs": pearson(np.concatenate(a["avg"]), y)}
        rec["n_blocks"] = len(a["obs"])
        for arm in ARMS:
            mu = np.concatenate(a["mu"][arm])
            nb = np.concatenate(a["n"][arm])
            rec[f"r_mu_obs_{arm}"] = pearson(mu, y)
            rec[f"r_mu_obs_{arm}_block_ci"] = block_boot_r(a["mu"][arm], a["obs"])
            rec[f"nb_nll_{arm}"] = nb_nll_mean(nb, mu, y)
            rec[f"poisson_dev_{arm}"] = poisson_dev(mu, y)
            rec[f"mu_mean_{arm}"] = float(mu.mean())
            rec[f"c_out_{arm}"] = dict(zip(K.META_COLUMNS, echo[(j["target"], arm)]))
        out.append(rec)
    return out


def summarize(per: list) -> dict:
    s = {"n_targets": len(per)}
    for arm in ARMS:
        s[f"median_r_mu_obs_{arm}"] = boot_median([r[f"r_mu_obs_{arm}"] for r in per])
        s[f"median_nb_nll_{arm}"] = float(np.median([r[f"nb_nll_{arm}"] for r in per])) \
            if per else float("nan")
    s["median_r_avg_obs"] = boot_median([r["r_avg_obs"] for r in per])
    s["paired_A_minus_B"] = boot_median([r["r_mu_obs_A"] - r["r_mu_obs_B"] for r in per])
    s["paired_F_minus_B"] = boot_median([r["r_mu_obs_F"] - r["r_mu_obs_B"] for r in per])
    s["paired_F_minus_A"] = boot_median([r["r_mu_obs_F"] - r["r_mu_obs_A"] for r in per])
    return s


def evalset_jobs(ds, ev: dict, split: str) -> list:
    jobs = []
    for t in ev["imputation_targets"]:
        if t.get("split") != split or t.get("regime", "leave_one_assay_out") != "leave_one_assay_out":
            continue
        if ds.rows[t["target"]]["assay"] == K.CONTROL:
            continue
        jobs.append({"target": t["target"], "inputs": list(t["inputs"])})
    return jobs


def score(run, eval_tables, eval_dir, evalset, out, train_tables=None, device="cuda", workers=8,
          stride=512, max_targets=None, infer_batch=32, chroms=CHROMS) -> dict:
    from minicandi.registry import load_run
    t0 = time.time()
    run = Path(run)
    eval_dir = Path(eval_dir)
    rj = json.loads((run / "run.json").read_text(encoding="utf-8"))
    train_tables = Path(train_tables or rj["tables"])
    model, config = load_run(run, map_location=device)
    model.eval()
    cfg = dict(config)
    cfg.update({"chroms": list(chroms), "allow_blind": False, "evalset": str(evalset),
                "average_h5": str(eval_dir / "core_average.h5")})
    gdir = Path(eval_tables).parent.parent / "genome"
    cfg["genome_dir"] = str(gdir)
    enc = CovariateEncoder(load_covariates_json(train_tables / "covariates.json"))
    typical = json.loads((eval_dir / "typical_setup.json").read_text(encoding="utf-8"))
    bl = blacklist_bins()
    res = {"run": str(run.resolve()), "train_tables": str(train_tables), "eval_tables":
           str(eval_tables), "eval_dir": str(eval_dir), "stride_bins": stride,
           "chroms": list(chroms), "windows_seen": rj.get("windows_seen"),
           "train_wall_seconds": rj.get("wall_seconds"), "tables_sha256": rj.get("tables_sha256"),
           "sets": {}}
    for name, path, split in (("val", evalset, "val"),
                              ("holdout", eval_dir / "evalset_holdout.json", "holdout")):
        ev = json.loads(Path(path).read_text(encoding="utf-8"))
        ds = OnionDataset(eval_tables, "val", cfg, seed=0)
        ds.encoder = enc                              # the run's own vocabulary
        if name == "holdout":                         # holdout targets are in_eic = train rows
            ds.allowed |= {t["target"] for t in ev["imputation_targets"]}
        jobs = evalset_jobs(ds, ev, split)[: max_targets or None]
        regions = [(c, int(s)) for c, s in ev["regions"] if c in chroms]
        rb = int(ev.get("region_bins", 16384))
        per = score_set(name, model, ds, jobs, regions, rb, enc, typical, bl, device, workers,
                        stride, infer_batch)
        res["sets"][name] = {"evalset": str(path), "n_regions": len(regions),
                             "summary": summarize(per), "per_target": per}
        if name == "holdout":
            res["sets"][name]["label"] = (
                "single-experiment check (ENCSR987PNT-type holdout), not a distribution: read "
                "r_mu_obs_<arm> with its bin-block bootstrap interval r_mu_obs_<arm>_block_ci")
        s = res["sets"][name]["summary"]
        log(f"{name}: n {s['n_targets']}, median r_mu_obs F {s['median_r_mu_obs_F'][0]:.4f} "
            f"A {s['median_r_mu_obs_A'][0]:.4f} B {s['median_r_mu_obs_B'][0]:.4f}, "
            f"Average {s['median_r_avg_obs'][0]:.4f}")
    res["score_wall_seconds"] = time.time() - t0
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=1), encoding="utf-8")
    return res


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--run", required=True)
    ap.add_argument("--eval-tables", required=True)
    ap.add_argument("--eval-dir", required=True)
    ap.add_argument("--evalset", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--train-tables", default=None)
    ap.add_argument("--device", default="cuda")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--stride-bins", type=int, default=512)
    ap.add_argument("--max-targets", type=int, default=None)
    ap.add_argument("--chroms", default=",".join(CHROMS))
    a = ap.parse_args(argv)
    score(a.run, a.eval_tables, a.eval_dir, a.evalset, a.out, a.train_tables, a.device, a.workers,
          a.stride_bins, a.max_targets, chroms=a.chroms.split(","))
    return 0


if __name__ == "__main__":
    sys.exit(main())
