"""t412: a self-contained 3-chromosome copy of the eic_v1_3_1 data for miniCANDI on Solar.

    python tools/t412/subset.py build    --out OUT [--solar-root R] [--workers 8] [source flags]
    python tools/t412/subset.py average  --out OUT [--solar-root R]
    python tools/t412/subset.py manifest --out OUT [--workers 8]
    python tools/t412/subset.py verify   --out OUT [--solar-root R] [--workers 8] [--smoke]

`build` writes under OUT (laid out so that OUT can be copied verbatim to R, the Solar data root):

  genome/{dna.h5, mask.h5}         the chromosomes CHROMS only (raw chunks copied, attrs kept)
  genome/chrom_sizes.json          the source file with `chrom_sizes` and `n_bins` cut to CHROMS,
                                   so OnionDataset and predict.py see only CHROMS
  measurements/<mid>/{counts,pr1,pr2}.h5 (+ provenance.json)
                                   one dataset per chromosome of CHROMS, raw chunks copied
                                   (same dtype, chunks, gzip level, shuffle), root attrs kept
  tables/<NAME>/measurements.tsv   rows kept (below), byte-identical except `counts_path`, which
                                   becomes h5:<R>/measurements/<mid>/counts.h5. The `sha256`
                                   column keeps the SOURCE counts.h5 hash: the dataset reads it only
                                   to match tools/onion_eval/defective_rows.tsv, so the train-mode
                                   drop of defective rows is unchanged.
  tables/<NAME>/covariates.json, withheld.tsv, missing.tsv, CHANGES.md
                                   byte copies (covariates.json identical, so the encoder's
                                   vocabulary ids match the baseline)
  tables/<NAME>/pairs.tsv, pairs_shared_reads.tsv (both members kept), ext.tsv,
               covariates_fill.tsv, evaluation_only.tsv (measurement_id kept)
  tables/<NAME>/build_info.json    this build (no `addon_of`: mode train accepts the tables)
  tables/<NAME>/dropped_controls.tsv   the control rows the PI ruling drops (below)
  aux/eic_v1_fraglen.tsv           byte copy (predict.py --fraglen-table)
  aux/eic_v1_3_1_average_c3.h5     the source eic_v1_3_1 Average cut to CHROMS (reference only:
                                   it sums dropped controls, so OnionDataset refuses it)
  eval/<NAME>/evalset.json         the dense validation eval set; evalset_sparse.json the sparse
                                   one (t406 S1). `regions` and `fit_regions` are cut to CHROMS;
                                   targets and pairs are unchanged; `tables`, `tables_dir`,
                                   `tables_sha256` name the subset tables. predict.py and the
                                   train loop's heldout_loss read these.
  eval/<NAME>/{assignment.tsv, scorable.tsv, non_scorable_assays.tsv}   byte copies
  eval/<NAME>/tracks_sparse.tsv    the t406 index, Fir paths of staged files rewritten to R
  score/val_truth/truth/<track>/<chrom>.npy   the validation truth cache of the scored sparse
                                   targets, CHROMS only (eic_score.load_truth layout)
  score/covariates_sparse.tsv      the scorer covariates of the sparse entry, paths rewritten
  score/frozen_code/               a copy of the frozen t399 scorer code (reference; it hardcodes
                                   Fir paths, see tools/t412/PULL_TO_SOLAR.md)

`average` (after build) writes aux/<NAME>_average.h5 with `dataset.build_average_h5` over the
subset tables, so the Average sums exactly the subset's training base views. A run sets
`average_h5` to <R>/aux/<NAME>_average.h5.

Rows kept: every row of the source tables with in_eic != blind (blind counts are never opened),
minus the control rows of the PI ruling of 2026-12-08: a chipseq-control row is dropped when its
experiment is cited by no non-blind row (`control_measurement_id`, matched by experiment, so the
views of a cited control stay), or when its `cell` is empty.

`manifest` writes MANIFEST.tsv (path, bytes, sha256 of EVERY file) and SHA256SUMS
(`sha256sum -c` format, paths relative to OUT). `verify` re-opens every staged h5 against its
source (chromosome set, shapes, dtype, chunks, filters, attrs, and chr21 values), checks the
tables, eval sets, Average and genome, and with --smoke builds OnionDataset batches (train with
the baseline settings, heldout, and val on the sparse eval set) from a local copy of the tables
whose paths point at OUT.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import sys
import time
from multiprocessing import Pool
from pathlib import Path

CHROMS = ("chr1", "chr8", "chr21")
NAME = "eic_v1_3_1_c3"
SOLAR_ROOT = "/project/compbio-lab/mfa76/t412/data"
CONTROL = "chipseq-control"
FIR = {
    "tables": "/project/def-maxwl/mforooz/ONION/tables/eic_v1_3_1",
    "genome": "/project/def-maxwl/mforooz/CANDI_STORE/genome",
    "average": "/scratch/mforooz/onion/aux/eic_v1_3_1_average.h5",
    "fraglen": "/project/def-maxwl/mforooz/ONION/e2/eic_v1_fraglen.tsv",
    "eval_dir": "/scratch/mforooz/t406/sparse_v131",
    "assignment": "/scratch/mforooz/t406/sparse_v131/build/assignment.tsv",
    "index": "cruxvault/results/t406/sparse/tracks_sparse.tsv",
    "truth_cache": "/scratch/mforooz/eicx/val/score_cache",
    "cov_tsv": "/scratch/mforooz/t406/entry/val_t401_seed0_sparse/covariates.tsv",
    "frozen_code": "/scratch/mforooz/t399/entry/code",
}
#: table files filtered on `measurement_id`; on both pair members; copied byte for byte
BY_ID = ("ext.tsv", "covariates_fill.tsv", "evaluation_only.tsv")
BY_PAIR = ("pairs.tsv", "pairs_shared_reads.tsv")
COPY = ("covariates.json", "withheld.tsv", "missing.tsv", "CHANGES.md")
H5_FILES = ("counts.h5", "pr1.h5", "pr2.h5")
SUMS = ("MANIFEST.tsv", "SHA256SUMS")


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


# ---------------------------------------------------------------------------- tsv (byte-faithful)
def read_lines(path) -> tuple[str, list[str], list[list[str]]]:
    """(header line, columns, rows as field lists); lines keep no newline."""
    lines = Path(path).read_text(encoding="utf-8").split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    cols = lines[0].split("\t")
    return lines[0], cols, [ln.split("\t") for ln in lines[1:]]


def write_lines(path, header: str, rows: list[list[str]]) -> None:
    Path(path).write_text("\n".join([header] + ["\t".join(r) for r in rows]) + "\n",
                          encoding="utf-8")


def rows_as_dicts(path) -> list[dict]:
    _, cols, rows = read_lines(path)
    return [dict(zip(cols, r)) for r in rows]


# ---------------------------------------------------------------------------- selection
def select_rows(rows: list[dict]) -> tuple[list[dict], list[dict]]:
    """(kept rows, dropped control rows with a `reason`): non-blind rows minus the controls of the
    PI ruling (experiment cited by no non-blind row, or an empty cell)."""
    nonblind = [r for r in rows if r["in_eic"] != "blind"]
    by_id = {r["measurement_id"]: r for r in rows}
    cited = {by_id[r["control_measurement_id"]]["experiment"] for r in nonblind
             if r.get("control_measurement_id") in by_id}
    kept, dropped = [], []
    for r in nonblind:
        if r["assay"] == CONTROL:
            why = [w for w, bad in (("no_cell", not r["cell"].strip()),
                                    ("uncited", r["experiment"] not in cited)) if bad]
            if why:
                dropped.append({**r, "reason": "+".join(why)})
                continue
        kept.append(r)
    return kept, dropped


def src_counts(row) -> Path:
    p = row["counts_path"]
    if not p.startswith("h5:"):
        raise ValueError(f"{row['measurement_id']}: counts_path {p!r} is not h5:")
    return Path(p[3:])


# ---------------------------------------------------------------------------- h5
def copy_attrs(src, dst) -> None:
    for k in src.attrs:
        aid = src.attrs.get_id(k)
        dst.attrs.create(k, src.attrs[k], shape=aid.shape, dtype=aid.dtype)


def copy_h5(src: Path, dst: Path, chroms=CHROMS) -> int:
    """Copy the root attrs and the datasets `chroms` (raw chunks, H5Ocopy); atomic; skip if done."""
    import h5py
    if dst.is_file():
        return dst.stat().st_size
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_name(dst.name + ".part")
    with h5py.File(src, "r") as fs, h5py.File(tmp, "w") as fd:
        copy_attrs(fs, fd)
        for c in chroms:
            if c not in fs:
                raise KeyError(f"{src}: no dataset {c}")
            fs.copy(fs[c], fd, name=c)
    os.replace(tmp, dst)
    return dst.stat().st_size


def copy_grouped_h5(src: Path, dst: Path, chroms=CHROMS) -> int:
    """The Average layout: root attrs, then per group its attrs and the datasets `chroms`."""
    import h5py
    if dst.is_file():
        return dst.stat().st_size
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_name(dst.name + ".part")
    with h5py.File(src, "r") as fs, h5py.File(tmp, "w") as fd:
        copy_attrs(fs, fd)
        for g in fs:
            gd = fd.create_group(g)
            copy_attrs(fs[g], gd)
            for c in chroms:
                if c in fs[g]:
                    fs[g].copy(fs[g][c], gd, name=c)
    os.replace(tmp, dst)
    return dst.stat().st_size


def _copy_row(job) -> tuple[str, int]:
    mid, src_dir, out_dir = job
    n = 0
    for f in H5_FILES:
        n += copy_h5(Path(src_dir) / f, Path(out_dir) / f)
    prov = Path(src_dir) / "provenance.json"
    if prov.is_file() and not (Path(out_dir) / "provenance.json").is_file():
        shutil.copyfile(prov, Path(out_dir) / "provenance.json")
    return mid, n


def _copy_file(job) -> int:
    src, dst = (Path(x) for x in job)
    if not dst.is_file():
        dst.parent.mkdir(parents=True, exist_ok=True)
        tmp = dst.with_name(dst.name + ".part")
        shutil.copyfile(src, tmp)
        os.replace(tmp, dst)
    return dst.stat().st_size


# ---------------------------------------------------------------------------- tables
def table_sha256(tables_dir) -> str:
    """dataset.tables_sha256 (kept identical; tested against it)."""
    h = hashlib.sha256()
    for name in ("measurements.tsv", "pairs.tsv", "withheld.tsv", "covariates.json",
                 "scorable.tsv", "missing.tsv"):
        p = Path(tables_dir) / name
        if p.is_file():
            h.update(name.encode() + b"\0" + p.read_bytes() + b"\0")
    return h.hexdigest()


def write_tables(src: Path, dst: Path, kept: list[dict], dropped: list[dict], root: str,
                 info: dict) -> dict:
    """The subset tables dir; returns {file: (rows in, rows out)}."""
    dst.mkdir(parents=True, exist_ok=True)
    keep = {r["measurement_id"] for r in kept}
    counts = {}
    header, cols, rows = read_lines(src / "measurements.tsv")
    i_id, i_cp = cols.index("measurement_id"), cols.index("counts_path")
    out = []
    for r in rows:
        if r[i_id] in keep:
            r = list(r)
            r[i_cp] = f"h5:{root}/measurements/{r[i_id]}/counts.h5"
            out.append(r)
    write_lines(dst / "measurements.tsv", header, out)
    counts["measurements.tsv"] = (len(rows), len(out))
    for name in BY_ID + BY_PAIR:
        if not (src / name).is_file():
            continue
        header, cols, rows = read_lines(src / name)
        if name in BY_PAIR:
            ia, ib = cols.index("a"), cols.index("b")
            out = [r for r in rows if r[ia] in keep and r[ib] in keep]
        else:
            ii = cols.index("measurement_id")
            out = [r for r in rows if r[ii] in keep]
        write_lines(dst / name, header, out)
        counts[name] = (len(rows), len(out))
    for name in COPY:
        if (src / name).is_file():
            shutil.copyfile(src / name, dst / name)
    dcols = ["measurement_id", "experiment", "cell", "in_eic", "arm_knob", "arm_value", "reason"]
    write_lines(dst / "dropped_controls.tsv", "\t".join(dcols),
                [[d.get(c, "") for c in dcols] for d in dropped])
    src_info = json.loads((src / "build_info.json").read_text()) \
        if (src / "build_info.json").is_file() else None
    (dst / "build_info.json").write_text(json.dumps(
        {**info, "row_counts": counts, "source_build_info": src_info}, indent=1) + "\n")
    return counts


def write_evalset(src: Path, dst: Path, tables_dst: Path, root: str) -> dict:
    ev = json.loads(src.read_text(encoding="utf-8"))
    before = {k: len(ev.get(k, [])) for k in ("regions", "fit_regions")}
    for k in ("regions", "fit_regions"):
        if k in ev:
            ev[k] = [x for x in ev[k] if x[0] in CHROMS]
    after = {k: len(ev.get(k, [])) for k in ("regions", "fit_regions")}
    ev["t412_subset"] = {"source": str(src), "source_tables": ev.get("tables"),
                         "source_tables_sha256": ev.get("tables_sha256"), "chroms": list(CHROMS),
                         "regions_before": before, "regions_after": after}
    ev["tables"] = tables_dst.name
    ev["tables_dir"] = f"{root}/tables/{tables_dst.name}"
    ev["tables_sha256"] = table_sha256(tables_dst)
    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_text(json.dumps(ev, indent=1) + "\n", encoding="utf-8")
    return {"before": before, "after": after}


def eval_ids(ev: dict) -> set:
    ids = set()
    for t in ev.get("imputation_targets", []) + ev.get("control_targets", []):
        ids |= {t["target"], *t["inputs"]}
    for p in ev.get("correction_pairs", []):
        ids |= {p["source"], p["target"]}
    return ids


def rewrite_paths(src: Path, dst: Path, mapping: dict) -> int:
    """Copy a text file, replacing each mapped Fir path prefix; returns the replacements made."""
    text = src.read_text(encoding="utf-8")
    n = 0
    for a in sorted(mapping, key=len, reverse=True):
        n += text.count(a)
        text = text.replace(a, mapping[a])
    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_text(text, encoding="utf-8")
    return n


# ---------------------------------------------------------------------------- build
def cmd_build(a) -> int:
    out, root = Path(a.out), a.solar_root.rstrip("/")
    tsrc = Path(a.tables)
    rows = rows_as_dicts(tsrc / "measurements.tsv")
    kept, dropped = select_rows(rows)
    keep = {r["measurement_id"] for r in kept}
    log(f"{len(rows)} rows; kept {len(kept)}; blind {sum(r['in_eic'] == 'blind' for r in rows)}; "
        f"dropped controls {len(dropped)} rows over "
        f"{len({d['experiment'] for d in dropped})} experiments")

    # eval sets must reference kept rows only (a dropped row would break predict / heldout)
    evs = {n: json.loads((Path(a.eval_dir) / n).read_text()) for n in
           ("evalset.json", "evalset_sparse.json")}
    for n, ev in evs.items():
        miss = sorted(eval_ids(ev) - keep)
        if miss:
            raise SystemExit(f"{n}: references {len(miss)} rows outside the subset: {miss[:5]}")
    dropped_ids = {d["measurement_id"] for d in dropped}
    citing = [r for r in kept if r.get("control_measurement_id") in dropped_ids]
    log(f"kept rows citing a dropped control: {len(citing)} "
        f"(val {sum(r['in_eic'] == 'val' for r in citing)})")

    # genome
    g = out / "genome"
    with Pool(min(a.workers, 2)) as pool:
        pool.map(_copy_genome, [(str(Path(a.genome) / f), str(g / f)) for f in
                                ("dna.h5", "mask.h5")])
    cs = json.loads((Path(a.genome) / "chrom_sizes.json").read_text())
    if "chrom_sizes" in cs:                         # the store's wrapped form
        for k in ("chrom_sizes", "n_bins"):
            if k in cs:
                cs[k] = {c: cs[k][c] for c in CHROMS}
        cs["t412_subset"] = f"cut to {list(CHROMS)} from {Path(a.genome) / 'chrom_sizes.json'}"
    else:                                           # the bare {chrom: length} form
        cs = {c: cs[c] for c in CHROMS}
    (g / "chrom_sizes.json").write_text(json.dumps(cs, indent=2) + "\n")
    log("genome done")

    # measurements (the bulk)
    jobs = [(r["measurement_id"], str(src_counts(r).parent),
             str(out / "measurements" / r["measurement_id"])) for r in kept]
    t0, nb = time.time(), 0
    with Pool(a.workers) as pool:
        for i, (mid, n) in enumerate(pool.imap_unordered(_copy_row, jobs, chunksize=4)):
            nb += n
            if (i + 1) % 200 == 0:
                log(f"  {i + 1}/{len(jobs)} rows, {nb / 1e9:.1f} GB, {time.time() - t0:.0f} s")
    log(f"measurements done: {len(jobs)} rows, {nb / 1e9:.2f} GB")

    # tables
    tdst = out / "tables" / NAME
    info = {"schema": 1, "tool": "tools/t412/subset.py", "task": "t412",
            "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "source_tables": str(tsrc), "chroms": list(CHROMS), "solar_root": root,
            "rule": "in_eic != blind; chipseq-control rows dropped when their experiment is "
                    "cited by no non-blind row or their cell is empty (PI ruling 2026-12-08)",
            "counts_path": "h5:<solar_root>/measurements/<mid>/counts.h5; sha256 column = source "
                           "counts.h5 hash (defective_rows.tsv match)",
            "dropped_controls": {"rows": len(dropped),
                                 "experiments": len({d['experiment'] for d in dropped}),
                                 "no_cell_experiments": len({d['experiment'] for d in dropped
                                                             if 'no_cell' in d['reason']}),
                                 "uncited_experiments": len({d['experiment'] for d in dropped
                                                             if 'uncited' in d['reason']})},
            "kept_rows_citing_dropped_control": len(citing)}
    counts = write_tables(tsrc, tdst, kept, dropped, root, info)
    log(f"tables: {counts}")

    # aux
    aux = out / "aux"
    _copy_file((a.fraglen, str(aux / Path(a.fraglen).name)))
    copy_grouped_h5(Path(a.average), aux / "eic_v1_3_1_average_c3.h5")
    log("aux done")

    # eval sets
    edst = out / "eval" / NAME
    for n in evs:
        r = write_evalset(Path(a.eval_dir) / n, edst / n, tdst, root)
        log(f"{n}: regions {r}")
    for f in ("scorable.tsv", "non_scorable_assays.tsv"):
        _copy_file((str(Path(a.eval_dir) / f), str(edst / f)))
    _copy_file((a.assignment, str(edst / "assignment.tsv")))

    # scoring side: truth cache, covariates, index, frozen code
    mapping = {str(src_counts(r).parent) + "/": f"{root}/measurements/{r['measurement_id']}/"
               for r in kept}
    mapping[a.truth_cache.rstrip("/")] = f"{root}/score/val_truth"
    idx = rows_as_dicts(a.index)
    tracks = [r["track"] for r in idx if r["board"] == "validation" and r["scored"] == "1"]
    tjobs = [(str(Path(a.truth_cache) / "truth" / t / f"{c}.npy"),
              str(out / "score" / "val_truth" / "truth" / t / f"{c}.npy"))
             for t in tracks for c in CHROMS]
    with Pool(a.workers) as pool:
        tb = sum(pool.map(_copy_file, tjobs))
    log(f"truth: {len(tracks)} tracks, {tb / 1e9:.2f} GB")
    m2 = dict(mapping)
    for col_path in {r["average_h5"] for r in idx if r.get("average_h5")}:
        m2[col_path] = f"{root}/aux/{NAME}_average.h5"
    n1 = rewrite_paths(Path(a.index), edst / "tracks_sparse.tsv", m2)
    n2 = rewrite_paths(Path(a.cov_tsv), out / "score" / "covariates_sparse.tsv", mapping)
    log(f"index paths rewritten {n1}; covariates paths rewritten {n2}")
    fc = out / "score" / "frozen_code"
    if not fc.is_dir():
        shutil.copytree(a.frozen_code, fc, symlinks=True,
                        ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
    (out / "BUILD.json").write_text(json.dumps({**info, "row_counts": counts,
                                                "truth_tracks": tracks}, indent=1) + "\n")
    log("build done")
    return 0


def _copy_genome(job) -> int:
    return copy_h5(Path(job[0]), Path(job[1]))


# ---------------------------------------------------------------------------- local tables
def local_tables(out: Path, root: str, work: Path) -> Path:
    """A copy of the subset tables whose counts_path points at OUT (for Fir-side use)."""
    t = work / "tables" / NAME
    t.mkdir(parents=True, exist_ok=True)
    src = out / "tables" / NAME
    for f in src.iterdir():
        if f.name == "measurements.tsv":
            f2 = f.read_text(encoding="utf-8").replace(f"h5:{root}/", f"h5:{out}/")
            (t / f.name).write_text(f2, encoding="utf-8")
        else:
            shutil.copyfile(f, t / f.name)
    return t


def cmd_average(a) -> int:
    from minicandi.dataset import build_average_h5
    out, root = Path(a.out), a.solar_root.rstrip("/")
    dst = out / "aux" / f"{NAME}_average.h5"
    if dst.is_file():
        log(f"skip: {dst} exists")
        return 0
    t = local_tables(out, root, Path(a.work))
    tmp = dst.with_name(dst.name + ".part.h5")
    t0 = time.time()
    build_average_h5(t, tmp, {"genome_dir": str(out / "genome")})
    os.replace(tmp, dst)
    log(f"average: {dst} {dst.stat().st_size / 1e9:.2f} GB in {time.time() - t0:.0f} s")
    return 0


# ---------------------------------------------------------------------------- manifest
def sha256_file(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def _hash(job):
    p, rel = job
    return rel, os.path.getsize(p), sha256_file(p)


def cmd_manifest(a) -> int:
    out = Path(a.out)
    files = sorted(str(p.relative_to(out)) for p in out.rglob("*")
                   if (p.is_file() or p.is_symlink()) and str(p.relative_to(out)) not in SUMS)
    part = [f for f in files if f.endswith(".part")]
    if part:
        raise SystemExit(f"unfinished files: {part[:5]}")
    with Pool(a.workers) as pool:
        res = sorted(pool.map(_hash, [(str(out / f), f) for f in files], chunksize=8))
    with open(out / "MANIFEST.tsv", "w") as fh:
        fh.write("path\tbytes\tsha256\n")
        for rel, n, h in res:
            fh.write(f"{rel}\t{n}\t{h}\n")
    with open(out / "SHA256SUMS", "w") as fh:
        for rel, _, h in res:
            fh.write(f"{h}  {rel}\n")
    log(f"manifest: {len(res)} files, {sum(n for _, n, _ in res) / 1e9:.2f} GB")
    return 0


# ---------------------------------------------------------------------------- verify
def _h5_same(src: Path, dst: Path, groups: bool = False, values: tuple = ("chr21",)) -> list[str]:
    """Problems of a subset h5 against its source ([] = fine)."""
    import h5py
    import numpy as np
    errs = []
    with h5py.File(src, "r") as fs, h5py.File(dst, "r") as fd:
        if dict(fs.attrs).keys() != dict(fd.attrs).keys() or any(
                not np.array_equal(np.asarray(fs.attrs[k]), np.asarray(fd.attrs[k]))
                for k in fs.attrs):
            errs.append("root attrs differ")
        pairs = [(fs[g], fd[g]) for g in fs] if groups else [(fs, fd)]
        if groups and set(fs) != set(fd):
            errs.append(f"groups {sorted(set(fs) ^ set(fd))}")
        for gs, gd in pairs:
            want = {c for c in CHROMS if c in gs}
            if set(gd.keys()) != want:
                errs.append(f"{gd.name}: datasets {sorted(gd.keys())}, want {sorted(want)}")
                continue
            for c in want:
                s, d = gs[c], gd[c]
                for k in ("shape", "dtype", "chunks", "compression", "compression_opts",
                          "shuffle"):
                    if getattr(s, k) != getattr(d, k):
                        errs.append(f"{d.name}: {k} {getattr(d, k)} != {getattr(s, k)}")
                if c in values and not np.array_equal(s[:], d[:]):
                    errs.append(f"{d.name}: values differ")
    return errs


def _verify_row(job):
    mid, src_dir, dst_dir = job
    errs = []
    for f in H5_FILES:
        d = Path(dst_dir) / f
        if not d.is_file():
            errs.append(f"{mid}/{f}: missing")
            continue
        errs += [f"{mid}/{f}: {e}" for e in _h5_same(Path(src_dir) / f, d)]
    return errs


def _ids(group) -> list[str]:
    import numpy as np
    return [x.decode() if isinstance(x, bytes) else str(x)
            for x in np.atleast_1d(group.attrs["measurement_ids"])]


def cmd_verify(a) -> int:
    import numpy as np
    out, root = Path(a.out), a.solar_root.rstrip("/")
    errs = []
    rows = rows_as_dicts(Path(a.tables) / "measurements.tsv")
    by_id = {r["measurement_id"]: r for r in rows}
    kept, dropped = select_rows(rows)
    tdir = out / "tables" / NAME
    sub = rows_as_dicts(tdir / "measurements.tsv")
    ids = [r["measurement_id"] for r in sub]
    if ids != [r["measurement_id"] for r in kept]:
        errs.append("measurements.tsv rows differ from the selection rule")
    if any(r["in_eic"] == "blind" for r in sub):
        errs.append("a blind row is in the subset")
    for r in sub:
        if r["counts_path"] != f"h5:{root}/measurements/{r['measurement_id']}/counts.h5":
            errs.append(f"{r['measurement_id']}: counts_path {r['counts_path']}")
        s = by_id[r["measurement_id"]]
        if any(r[k] != s[k] for k in r if k != "counts_path"):
            errs.append(f"{r['measurement_id']}: a column other than counts_path changed")
    if (tdir / "covariates.json").read_bytes() != (Path(a.tables) / "covariates.json").read_bytes():
        errs.append("covariates.json differs from the source")
    blind_dirs = [str(src_counts(r).parent.name) for r in rows if r["in_eic"] == "blind"]
    present = {p.name for p in (out / "measurements").iterdir()}
    if present - set(ids):
        errs.append(f"measurement dirs not in the tables: {sorted(present - set(ids))[:5]}")
    if set(blind_dirs) & present:
        errs.append("a blind measurement dir was staged")
    log(f"tables: {len(sub)} rows, {len(present)} measurement dirs, {len(dropped)} dropped "
        f"control rows")

    jobs = [(m, str(src_counts(by_id[m]).parent), str(out / "measurements" / m)) for m in ids]
    with Pool(a.workers) as pool:
        for e in pool.imap_unordered(_verify_row, jobs, chunksize=8):
            errs += e
    log(f"h5: {len(jobs)} rows x 3 files checked")

    for f in ("dna.h5", "mask.h5"):
        errs += [f"genome/{f}: {e}" for e in _h5_same(Path(a.genome) / f, out / "genome" / f)]
    cs = json.loads((out / "genome" / "chrom_sizes.json").read_text())
    cs = cs.get("chrom_sizes", cs)
    src_cs = json.loads((Path(a.genome) / "chrom_sizes.json").read_text())
    src_cs = src_cs.get("chrom_sizes", src_cs)
    if cs != {c: src_cs[c] for c in CHROMS}:
        errs.append(f"chrom_sizes.json {cs}")
    errs += [f"aux average_c3: {e}" for e in
             _h5_same(Path(a.average), out / "aux" / "eic_v1_3_1_average_c3.h5", groups=True)]

    tsha = table_sha256(tdir)
    for n in ("evalset.json", "evalset_sparse.json"):
        ev = json.loads((out / "eval" / NAME / n).read_text())
        if ev["tables_sha256"] != tsha:
            errs.append(f"{n}: tables_sha256 is not the subset's")
        if any(c not in CHROMS for c, _ in ev["regions"] + ev.get("fit_regions", [])):
            errs.append(f"{n}: a region off {CHROMS}")
        if eval_ids(ev) - set(ids):
            errs.append(f"{n}: references rows outside the subset")
    for line in (out / "eval" / NAME / "tracks_sparse.tsv").read_text().splitlines()[1:]:
        for f in line.split("\t"):
            if f.startswith(root) and not (out / f[len(root) + 1:]).exists():
                errs.append(f"tracks_sparse.tsv names a missing staged file {f}")

    # the rebuilt Average: unaffected groups equal the source's, bit for bit
    avg = out / "aux" / f"{NAME}_average.h5"
    if avg.is_file():
        import h5py
        with h5py.File(avg, "r") as fn, h5py.File(out / "aux" / "eic_v1_3_1_average_c3.h5",
                                                  "r") as fo:
            same, diff = [], []
            for g in fn:
                a_ids = _ids(fn[g])
                o_ids = _ids(fo[g]) if g in fo else []
                if set(a_ids) - set(ids):
                    errs.append(f"average {g}: sums rows outside the subset")
                if a_ids == o_ids:
                    eq = all(np.array_equal(fn[g][c][:], fo[g][c][:]) for c in CHROMS)
                    (same if eq else diff).append(g)
                    if not eq:
                        errs.append(f"average {g}: same rows as the source, other values")
                else:
                    diff.append(f"{g} ({len(o_ids)} -> {len(a_ids)} cells)")
            log(f"average: {len(same)} groups bit-equal to the source; rebuilt with other rows: "
                f"{diff}")
    else:
        errs.append(f"{avg}: missing (run `average`)")

    if (out / "SHA256SUMS").is_file():
        listed = {ln.split("  ", 1)[1] for ln in (out / "SHA256SUMS").read_text().splitlines()}
        files = {str(p.relative_to(out)) for p in out.rglob("*") if p.is_file()} - set(SUMS)
        if listed != files:
            errs.append(f"SHA256SUMS lists {len(listed)} files, OUT holds {len(files)}")
    else:
        errs.append("SHA256SUMS missing (run `manifest`)")

    if a.smoke:
        errs += smoke(out, root, Path(a.work))
    for e in errs[:50]:
        log(f"ERROR {e}")
    log(f"verify: {'PASS' if not errs else f'FAIL ({len(errs)} problems)'}")
    return 0 if not errs else 1


def smoke(out: Path, root: str, work: Path) -> list[str]:
    """OnionDataset on the subset with the baseline run's data settings."""
    import numpy as np
    from minicandi.dataset import OnionDataset
    from minicandi import train as T
    t = local_tables(out, root, work)
    cfg = {"average_input": True, "average_h5": str(out / "aux" / f"{NAME}_average.h5"),
           "control_input": True, "predict_control": True, "dna": "own", "batch_size": 4,
           "context_bins": 1024, "train_halves": "pairs", "genome_dir": str(out / "genome"),
           "evalset": str(out / "eval" / NAME / "evalset.json"),
           "heldout_loss": {"batches": 1, "every": 20}}
    errs = []
    try:
        ds = OnionDataset(t, "train", cfg, seed=0)
        rng = np.random.default_rng(0)
        for _ in range(2):
            b = ds.batch(4, rng)
        log(f"smoke train: chroms {ds.chroms}, cells {len(ds.train_cells)}, "
            f"batch keys {sorted(b)[:6]}..., x_obs sum {float(b['x_obs'].sum()) if 'x_obs' in b else 'NA'}")
        held = T.heldout_batches(t, cfg)
        log(f"smoke heldout: {len(held)} batch(es)")
        vds = OnionDataset(t, "val", {**cfg, "evalset": str(out / "eval" / NAME /
                                                           "evalset_sparse.json")}, seed=0)
        items = vds.evalset_items()
        vb = next(iter(vds))
        log(f"smoke val (sparse): {len(items)} items; first batch {len(vb['meta'])} windows")
    except Exception as e:                                      # noqa: BLE001
        import traceback
        traceback.print_exc()
        errs.append(f"smoke: {type(e).__name__}: {e}")
    return errs


# ---------------------------------------------------------------------------- cli
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sp = ap.add_subparsers(dest="cmd", required=True)
    for name in ("build", "average", "manifest", "verify"):
        p = sp.add_parser(name)
        p.add_argument("--out", required=True)
        p.add_argument("--solar-root", default=SOLAR_ROOT)
        p.add_argument("--workers", type=int, default=8)
        p.add_argument("--work", default=None, help="scratch dir for local tables "
                                                    "(default: OUT/../subset_work)")
        for k, v in FIR.items():
            p.add_argument(f"--{k.replace('_', '-')}", default=v)
        if name == "verify":
            p.add_argument("--smoke", action="store_true")
    a = ap.parse_args(argv)
    if a.work is None:
        a.work = str(Path(a.out).resolve().parent / "subset_work")
    return {"build": cmd_build, "average": cmd_average, "manifest": cmd_manifest,
            "verify": cmd_verify}[a.cmd](a)


if __name__ == "__main__":
    _t = Path(__file__).resolve().parents[1]
    if str(_t) not in sys.path:
        sys.path.insert(0, str(_t))
    sys.exit(main())
