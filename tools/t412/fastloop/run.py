"""t412 fast loop: one tables dir -> a trained miniCANDI (3 chromosomes) -> its scores, one command.

    python tools/t412/fastloop/run.py --tables <tables dir> --name <arm name> --seed <k>
        [--eval-dir <prep.py eval dir>] [--windows N] [--out-root <dir>] [--device cuda]
        [--workers 10] [--skip-headline] [--chroms chr1,chr8,chr21]
    python tools/t412/fastloop/run.py table [--out-root <dir>]   # per-arm mean and seed range

Steps (each skipped when its output exists, so a rerun resumes):
  1 filter  the tables lose the shifted-setup holdout experiments and the dropped controls
            (prep.py filter) -> <run>/tables/<name>
  2 average the per-position Average of the filtered tables on the 3 chromosomes, cached by the
            tables' sha256 -> <out root>/cache/average_<sha12>.h5
  3 train   train.py with base_config.json + chroms, windows_seen, average_h5, genome_dir
  4 headline the project scorer (onion_eval/score.py, legacy path, in-memory model) on
            <eval dir>/evalset_c3.json -> <run>/headline/scores.json; the three goal terms are read
            with select_rule.seed_from_scores (composite version 3, oracle floor of the eval dir)
  5 fast    fast_score.py (arms F, A, B; val and holdout sets) -> <run>/score.json
  6 row     one row appended to <out root>/runs.tsv

--chroms restricts training, the Average and the fast scores to those chromosomes (default the 3).
Pass an --eval-dir built by `prep.py eval --chroms` with the same list, and its own --out-root
(t412 C25: chr21 only, eval dir data/eval/fastloop_chr21, out root t412/fastloop_chr21).

Vocabulary rule: the tables' covariates.json vocabulary must extend the eval tables' one (every
eval value at the same index), because a categorical id is a vocabulary index and the project
scorer encodes with the eval tables' file. A tables dir that breaks it is refused at step 1.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import sys
import time
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_TOOLS = _HERE.parents[1]
if str(_TOOLS) not in sys.path:
    sys.path.insert(0, str(_TOOLS))
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))

DATA = Path("/project/compbio-lab/mfa76/t412/data")
CHROMS = ("chr1", "chr8", "chr21")
DEFAULT_WINDOWS = 160_000
ROW_COLS = ("time", "name", "seed", "tables", "tables_sha256", "windows_seen", "train_seconds",
            "score_seconds", "headline_seconds", "imputation", "correction", "calibration",
            "composite_v3", "val_n", "val_r_F", "val_r_A", "val_r_B", "val_r_avg", "val_A_minus_B",
            "val_nb_nll_F", "holdout_n", "holdout_r_F", "holdout_r_F_lo", "holdout_r_F_hi", "holdout_r_A", "holdout_r_B",
            "holdout_r_avg", "run_dir")


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def check_vocab(train_tables: Path, eval_tables: Path) -> None:
    tv = json.loads((train_tables / "covariates.json").read_text())["vocab"]
    ev = json.loads((eval_tables / "covariates.json").read_text())["vocab"]
    for f, vals in ev.items():
        if tv.get(f, [])[: len(vals)] != vals:
            raise SystemExit(f"refused: {train_tables}/covariates.json vocab[{f!r}] does not extend "
                             f"the eval tables' one (keep every eval value at its index, append "
                             f"new values at the end)")


def headline(run_dir: Path, model_config: dict, eval_dir: Path, device: str) -> dict:
    """Step 4: the project scorer's goal terms."""
    out = run_dir / "headline"
    if not (out / "scores.json").is_file():
        from minicandi.registry import load_run
        from onion_eval import score as S
        ev_path = eval_dir / "evalset_c3.json"
        ev = json.loads(ev_path.read_text())
        model, cfg = load_run(run_dir, map_location=device)
        cfg = dict(cfg)
        cfg["average_h5"] = str(eval_dir / "core_average.h5")
        cfg["genome_dir"] = str(Path(ev["tables_dir"]).parent.parent / "genome")
        # the run trained on filtered (or synthetic) tables, never on validation rows (train mode
        # of OnionDataset reads in_eic = train only); the eval set's sha stands in, and the run's
        # own sha is recorded beside it in run.json
        S.score(ev_path, out, model=model, config=cfg, run_tables_sha256=ev["tables_sha256"],
                device=device)
    from onion_eval.select_rule import seed_from_scores
    s = json.loads((out / "scores.json").read_text())
    t = seed_from_scores(s, out / "scores.json", oracle="auto", composite_version=3)
    return {"imputation": t["goals"]["imputation"], "correction": t["goals"]["correction"],
            "calibration": t["goals"]["uncertainty"], "composite_v3": t["composite"],
            "composite_version": t["composite_version"], "goal_reasons": t["goal_reasons"],
            "copy_leak_pass": t["copy_leak_pass"]}


def run(a) -> int:
    from minicandi import train as T
    from minicandi.dataset import build_average_h5, tables_sha256
    import prep
    import fast_score as FS
    t_all = time.time()
    tables = Path(a.tables).resolve()
    eval_dir = Path(a.eval_dir)
    ev3 = json.loads((eval_dir / "evalset_c3.json").read_text())
    eval_tables = Path(ev3["tables_dir"])
    off = sorted({c for c, _ in ev3["regions"]} - set(a.chroms.split(",")))
    if off:
        raise SystemExit(f"refused: {eval_dir}/evalset_c3.json has regions on {off}, outside "
                         f"--chroms {a.chroms} (build the eval dir with prep.py eval --chroms)")
    root = Path(a.out_root)
    rdir = root / "runs" / a.name / f"seed{a.seed}"
    rdir.mkdir(parents=True, exist_ok=True)
    check_vocab(tables, eval_tables)
    # 1 filter
    ftab = rdir / "tables" / tables.name
    if not (ftab / "measurements.tsv").is_file():
        ftab, info = prep.filter_tables(tables, rdir, prep.drop_set(eval_dir))
        (rdir / "filter.json").write_text(json.dumps(info, indent=1))
        log(f"filter: {info['rows_kept']} of {info['rows']} rows kept")
    sha = tables_sha256(ftab)
    # 2 average
    chroms = tuple(a.chroms.split(","))
    tag = "" if chroms == CHROMS else "_" + "-".join(chroms)
    avg = root / "cache" / f"average_{sha[:12]}{tag}.h5"
    if not avg.is_file():
        t0 = time.time()
        part = avg.with_name(avg.name + f".{os.getpid()}.part")
        part.parent.mkdir(parents=True, exist_ok=True)
        build_average_h5(ftab, part, {"chroms": list(chroms), "dna": "off",
                                      "genome_dir": str(tables.parent.parent / "genome")})
        os.replace(part, avg)
        log(f"average: {avg} in {time.time() - t0:.0f} s")
    # 3 train
    cfg = json.loads((_HERE / "base_config.json").read_text())
    cfg.update({"chroms": list(chroms), "windows_seen": int(a.windows), "average_h5": str(avg),
                "genome_dir": str(tables.parent.parent / "genome")})
    run_dir = rdir / "run"
    t0 = time.time()
    info = T.train(cfg, ftab, a.seed, run_dir, a.device, a.max_windows, workers=a.workers,
                   log_every=200, stage_dir=a.stage_dir)
    log(f"train: {info['windows_seen']} windows, wall {info['wall_seconds']:.0f} s")
    # 4 headline
    hl, t_hl = {}, time.time()
    if not a.skip_headline:
        hl = headline(run_dir, cfg, eval_dir, a.device)
        log(f"headline: {hl}")
    t_hl = time.time() - t_hl
    # 5 fast scores
    sp = rdir / "score.json"
    if not sp.is_file():
        FS.score(run_dir, eval_tables, eval_dir, a.evalset or eval_dir / "evalset_c3.json", sp,
                 train_tables=ftab, device=a.device, workers=a.workers, chroms=chroms)
    sc = json.loads(sp.read_text())
    sc["headline"] = hl
    sc["headline_seconds"] = t_hl
    sp.write_text(json.dumps(sc, indent=1))
    # 6 row
    v, h = sc["sets"]["val"]["summary"], sc["sets"]["holdout"]["summary"]
    hp = sc["sets"]["holdout"]["per_target"]
    row = {"time": time.strftime("%Y-%m-%dT%H:%M:%S"), "name": a.name, "seed": a.seed,
           "tables": str(tables), "tables_sha256": sha, "windows_seen": info["windows_seen"],
           "train_seconds": round(info["wall_seconds"]),
           "score_seconds": round(sc["score_wall_seconds"]), "headline_seconds": round(t_hl),
           **{k: hl.get(k) for k in ("imputation", "correction", "calibration", "composite_v3")},
           "val_n": v["n_targets"], "val_r_F": v["median_r_mu_obs_F"][0],
           "val_r_A": v["median_r_mu_obs_A"][0], "val_r_B": v["median_r_mu_obs_B"][0],
           "val_r_avg": v["median_r_avg_obs"][0], "val_A_minus_B": v["paired_A_minus_B"][0],
           "val_nb_nll_F": v["median_nb_nll_F"], "holdout_n": h["n_targets"],
           "holdout_r_F": h["median_r_mu_obs_F"][0],
           "holdout_r_F_lo": (hp[0]["r_mu_obs_F_block_ci"][0] if len(hp) == 1 else None),
           "holdout_r_F_hi": (hp[0]["r_mu_obs_F_block_ci"][1] if len(hp) == 1 else None),
           "holdout_r_A": h["median_r_mu_obs_A"][0],
           "holdout_r_B": h["median_r_mu_obs_B"][0], "holdout_r_avg": h["median_r_avg_obs"][0],
           "run_dir": str(rdir)}
    tsv = root / "runs.tsv"
    new = not tsv.is_file()
    with open(tsv, "a", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=ROW_COLS, delimiter="\t", lineterminator="\n")
        if new:
            w.writeheader()
        w.writerow({k: (f"{x:.6g}" if isinstance(x, float) else x) for k, x in row.items()})
    log(f"done in {time.time() - t_all:.0f} s; row appended to {tsv}")
    return 0


TABLE_METRICS = ("imputation", "correction", "calibration", "composite_v3", "val_r_F", "val_r_A",
                 "val_r_B", "val_A_minus_B", "holdout_r_F", "train_seconds")


def table(a) -> int:
    """Per arm: seeds, then mean and range (max - min) over seeds of each metric (the last row
    of a (name, seed) wins)."""
    tsv = Path(a.out_root) / "runs.tsv"
    last = {}
    with open(tsv) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            last[(r["name"], r["seed"])] = r
    arms = sorted({n for n, _ in last})
    print("\t".join(["arm", "n_seeds"] + [f"{m}.{s}" for m in TABLE_METRICS
                                          for s in ("mean", "range")]))
    for arm in arms:
        rs = [r for (n, _), r in last.items() if n == arm]
        cells = [arm, str(len(rs))]
        for m in TABLE_METRICS:
            v = [float(r[m]) for r in rs if r.get(m) not in (None, "", "None")]
            cells += ([f"{sum(v) / len(v):.4f}", f"{max(v) - min(v):.4f}"] if v else ["NA", "NA"])
        print("\t".join(cells))
    return 0


def main(argv=None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv[:1] == ["table"]:
        ap = argparse.ArgumentParser()
        ap.add_argument("--out-root", default=str(DATA.parent / "fastloop"))
        return table(ap.parse_args(argv[1:]))
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--tables", required=True)
    ap.add_argument("--name", required=True)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--eval-dir", default=str(DATA / "eval" / "fastloop"))
    ap.add_argument("--evalset", default=None,
                    help="sparse validation evalset for score.py (default: <eval dir>/evalset_c3.json)")
    ap.add_argument("--windows", type=int, default=DEFAULT_WINDOWS)
    ap.add_argument("--max-windows", type=int, default=None)
    ap.add_argument("--out-root", default=str(DATA.parent / "fastloop"))
    ap.add_argument("--device", default="cuda")
    ap.add_argument("--workers", type=int, default=10)
    ap.add_argument("--stage-dir", default=None)
    ap.add_argument("--skip-headline", action="store_true")
    ap.add_argument("--chroms", default=",".join(CHROMS),
                    help="comma list; must match the --eval-dir's prep.py eval --chroms")
    return run(ap.parse_args(argv))


if __name__ == "__main__":
    sys.exit(main())
