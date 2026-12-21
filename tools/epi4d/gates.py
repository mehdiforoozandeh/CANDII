"""Epi4D gates: reproduction gates (a) and (b), the filtered-count gate, and the emulation gate.

    gates.reproduction(m, cfg, meta) -> dict          # gate (a) and gate (b) of one measurement
    gates.filtered_count(m, cfg, meta) -> dict        # decision A8, per replicate
    gates.emulation_pass(r_emulated, r_halves, lfc_emulated, lfc_halves) -> bool
    gates.compare_views(h5_a, h5_b, top_bins_of) -> dict   # pearson_r, peak_log2_ratio

    python -m epi4d gate reproduction <measurement_id> --config <json> --catalogue <dir>
    python -m epi4d gate filtered-count <measurement_id> --config <json> --catalogue <dir>
    python -m epi4d gate emulation --emulated <h5> --real <h5> --base <h5> --pr1 <h5> --pr2 <h5>
    python -m epi4d gate compare <h5_a> <h5_b> --top-bins-of <h5>
    python -m epi4d gate counts --samstats <qc> --flagstat <qc>
    python -m epi4d gate refs --eic <tsv> --index <txt> --tars <txt> --nearline-dir <dir> \\
        --testbed-listing <txt> --testbed-root <dir> --solar-listing <txt> --solar-root <dir> --out <tsv>

Rules, fixed before any result (pilot `cruxvault/results/t399/PILOT.md` section 0; `DESIGN.md`
section 4; the gate plan is `cruxvault/results/t405/gates/GATES.md`):

- Gate (a): our MACS2 signal p-value and fold-change tracks (chip-seq-pipeline2 v2.2.2 task
  scripts in the image) against the released bigwigs, 25 bp bin means on chr1-22, X, Y,
  uncovered base = 0. Pass: Pearson r >= R_MIN (0.99) on both tracks. DNase-seq has no released
  MACS2 track: gate (a) does not apply, and the Spearman correlation of our p-value track with
  the read-depth normalized signal is a diagnostic. A control has no released track: not
  applicable.
- Gate (b): the base view's extended count equals MACS2 2.2.4 `treat_pileup` (no --SPMR, no
  control, the same --shift and --extsize) at base 25 i + 12 of every bin. Pass: 0 differing bins.
- Filtered count (A8): our filtered read count (the `total` line of the `samstats.qc` that
  `encode_task_filter.py` writes) equals the released filtered BAM's flagstat total, per
  replicate. A pipeline version passes when every replicate checked is exact.
- Emulation: `1 - r_emulated <= 1 - r_halves` and `abs(lfc_emulated) <= abs(lfc_halves)`. r is the
  genome-wide Pearson r of the 25 bp extended counts; lfc is the t133 peak-height log2 ratio,
  log2(mean a / mean b) over the base view's top 1% bins (raw counts, no blacklist).

Every result dict has the key `pass`: True, False, or None (not applicable or not run), which
`build.py --gates` reads.
"""
from __future__ import annotations

import argparse
import csv
import glob
import json
import math
import os
import re
import shlex
import subprocess
import sys
import time
import urllib.request
from collections import defaultdict
from pathlib import Path

import numpy as np

_TOOLS = Path(__file__).resolve().parents[1]
if str(_TOOLS) not in sys.path:
    sys.path.insert(0, str(_TOOLS))

try:
    from . import ids as _ids
except ImportError:  # run as a script
    import ids as _ids  # type: ignore

R_MIN = 0.99
TOP_FRACTION = 0.01
RES = 25
MAIN = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
TRACKS = ("signal p-value", "fold change over control")
DNASE_TRACK = "read-depth normalized signal"
CTL_DEPTH_LIMIT, EXP_CTL_RATIO = 200_000_000, 5.0  # chip.wdl choose_ctl, as in the pilot
ENCODE = "https://www.encodeproject.org"
STRATA = ("crop36", "crop50", "pe2se_unfiltered", "pe2se_filtered")
REF_COLUMNS = ("row", "kind", "experiment", "real_view_fir", "real_view_nibi", "base_reads_nibi",
               "base_reads_state", "path")
REF_STATES = ("present", "nearline", "missing", "fir_unreachable")
STEP_COLUMNS = ("experiment", "stage", "step", "view", "wall_s", "rss_kb")


# =========================================================================== small helpers

def _nan_to_none(x):
    return None if isinstance(x, float) and x != x else x


def read_extended(path) -> dict:
    """{chrom: float64 array} of an h5's extended counts: the `extended/<chrom>` group of an Epi4D
    view, or top-level chromosome datasets (the t400 `measurements_ext` counts.h5)."""
    import h5py
    with h5py.File(path, "r") as f:
        g = f["extended"] if "extended" in f else f
        return {c: np.asarray(g[c], np.float64) for c in g if isinstance(g[c], h5py.Dataset)}


def _aligned(*tracks: dict) -> list[list[np.ndarray]]:
    """Per track, the arrays of the chromosomes all tracks share (MAIN order), cut to the shortest."""
    chroms = [c for c in MAIN if all(c in t for t in tracks)]
    out = [[] for _ in tracks]
    for c in chroms:
        n = min(t[c].size for t in tracks)
        for i, t in enumerate(tracks):
            out[i].append(t[c][:n])
    return out


def pearson(x: np.ndarray, y: np.ndarray) -> float:
    x = np.asarray(x, np.float64)
    y = np.asarray(y, np.float64)
    mx, my = x.mean(), y.mean()
    den = math.sqrt(float(((x - mx) ** 2).sum()) * float(((y - my) ** 2).sum()))
    return float(((x - mx) * (y - my)).sum() / den) if den > 0 else float("nan")


def top_bins(x: np.ndarray, fraction: float = TOP_FRACTION) -> np.ndarray:
    """Indices of the top `fraction` of bins by value, k = max(1, round(fraction * n)). Ties at
    the cut are broken by position (stable sort), so the set is deterministic."""
    k = max(1, int(round(fraction * x.size)))
    return np.argsort(-np.asarray(x, np.float64), kind="stable")[:k]


# =========================================================================== emulation gate

def compare_views(h5_a, h5_b, top_bins_of) -> dict:
    """Genome-wide Pearson r of the 25 bp extended counts of 2 views, and the peak-height log2
    ratio log2(mean a / mean b) over the top 1% bins of `top_bins_of` (the base view)."""
    a, b, t = _aligned(read_extended(h5_a), read_extended(h5_b), read_extended(top_bins_of))
    x, y, base = np.concatenate(a), np.concatenate(b), np.concatenate(t)
    top = top_bins(base)
    ma, mb = float(x[top].mean()), float(y[top].mean())
    lfc = math.log2(ma / mb) if ma > 0 and mb > 0 else float("nan")
    return {"a": str(h5_a), "b": str(h5_b), "top_bins_of": str(top_bins_of),
            "pearson_r": pearson(x, y), "peak_log2_ratio": lfc, "n_bins": int(x.size),
            "n_top_bins": int(top.size), "mean_a_top": ma, "mean_b_top": mb,
            "sum_a": float(x.sum()), "sum_b": float(y.sum())}


def emulation_pass(r_emulated, r_halves, lfc_emulated, lfc_halves) -> bool:
    """DESIGN.md section 4: the emulated view differs from the real view by no more than the base
    view's 2 halves differ from each other, on both numbers. A NaN fails."""
    vals = (r_emulated, r_halves, lfc_emulated, lfc_halves)
    if any(v is None or (isinstance(v, float) and v != v) for v in vals):
        return False
    return (1.0 - r_emulated <= 1.0 - r_halves) and (abs(lfc_emulated) <= abs(lfc_halves))


def emulation_gate(emulated, real, base, pr1, pr2) -> dict:
    emu = compare_views(emulated, real, base)
    halves = compare_views(pr1, pr2, base)
    ok = emulation_pass(emu["pearson_r"], halves["pearson_r"], emu["peak_log2_ratio"],
                        halves["peak_log2_ratio"])
    return {"emulated_vs_real": emu, "halves": halves, "pass": bool(ok),
            "rule": "1 - r_emulated <= 1 - r_halves and |lfc_emulated| <= |lfc_halves|"}


# =========================================================================== gate (b)

def gate_b(view_h5, bdg) -> dict:
    """Extended counts of a view h5 against a MACS2 treat_pileup bedGraph at every bin centre."""
    from onion_data import extended_counts as EC  # lazy: imports the t400 builder
    got = read_extended(view_h5)
    sizes = {c: v.size * RES for c, v in got.items()}
    centre, _ = EC.bdg_bins(bdg, sizes)
    n = nd = 0
    max_abs = 0.0
    for c, a in got.items():
        d = np.abs(a - centre[c])
        n += a.size
        nd += int(np.count_nonzero(d > 1e-6))
        if a.size:
            max_abs = max(max_abs, float(d.max()))
    return {"counts": str(view_h5), "bdg": str(bdg), "n_bins": n, "n_differing": nd,
            "max_abs_diff": max_abs, "pass": nd == 0}


# =========================================================================== gate (a)

def gate_a_verdict(cmp: dict, assay: str) -> dict:
    """Gate (a) from compare_bw results {label: {"pearson": r, ...}}. Pass: r >= R_MIN on both the
    p-value and the fold-change track. DNase-seq: not applicable (diagnostic only)."""
    if assay == "DNase-seq":
        d = cmp.get(DNASE_TRACK, {})
        return {"pass": None, "reason": "DNase-seq: no released MACS2 track (PILOT.md section 0)",
                "diagnostic_spearman": d.get("spearman_2M_sample"),
                "diagnostic_pearson": d.get("pearson")}
    rs = {t: _nan_to_none(cmp[t]["pearson"]) if t in cmp else None for t in TRACKS}
    if any(v is None for v in rs.values()):
        return {"pass": False, "r": rs, "reason": "a track pair is missing or r is NaN"}
    return {"pass": all(v >= R_MIN for v in rs.values()), "r": rs, "threshold": R_MIN}


def _ver(f: dict):
    a = (f.get("analyses") or [{}])[0]
    if isinstance(a, str):
        return (False, ()), a
    t = a.get("title", "")
    v = tuple(int(p) for p in (a.get("pipeline_version") or "0").split(".") if p.isdigit())
    return (t.startswith("ENCODE4"), v), t


def pick_tracks(files: list, assay: str) -> list[dict]:
    """The released GRCh38 comparison bigwigs of one ENCODE experiment (its `files`, embedded):
    the newest ENCODE4 analysis with the widest replicate set, as the pilot's resolve_picks.py.
    Returns [{"output_type", "accession", "url", "md5", "analysis"}]."""
    types = [DNASE_TRACK] if assay == "DNase-seq" else list(TRACKS)
    sigs = [f for f in files if f.get("file_format") == "bigWig" and f.get("assembly") == "GRCh38"
            and f.get("status") == "released" and f.get("output_type") in types]
    if not sigs:
        return []
    best = max(sigs, key=lambda f: (_ver(f)[0], len(f.get("biological_replicates", []))))
    title = _ver(best)[1]
    reps = best.get("biological_replicates", [])
    out = []
    for t in types:
        ch = [f for f in sigs if f["output_type"] == t and _ver(f)[1] == title
              and f.get("biological_replicates", []) == reps]
        if ch:
            f = max(ch, key=lambda f: f.get("date_created", ""))
            out.append({"output_type": t, "accession": f["accession"],
                        "url": f"{ENCODE}{f['href']}", "md5": f.get("md5sum", ""),
                        "analysis": title})
    return out


def released_tracks(accession: str, assay: str) -> list[dict]:
    """ENCODE REST lookup of the comparison bigwigs (metadata only; client name generic-client)."""
    req = urllib.request.Request(f"{ENCODE}/experiments/{accession}/?frame=embedded&format=json",
                                 headers={"User-Agent": "generic-client",
                                          "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=120) as r:
        e = json.load(r)
    return pick_tracks(e.get("files", []), assay)


# =========================================================================== filtered count

_TOTAL = re.compile(r"^\s*(\d+)\s*\+\s*(\d+)\s+(?:in\s+)?total\b")


def flagstat_total(text: str) -> int:
    """The QC-passed number of the `total` line of samtools flagstat text, or of the
    `samstats.qc` that encode_task_filter.py writes (same format)."""
    for line in text.splitlines():
        m = _TOTAL.match(line)
        if m:
            return int(m.group(1))
    raise ValueError("no 'N + M total' line")


def compare_counts(pairs: list[dict]) -> dict:
    """pairs: [{"replicate", "unfiltered", "filtered", "ours", "theirs"}]. A replicate is exact
    when ours == theirs; the result passes when every replicate checked is exact, and is None
    when no replicate could be checked."""
    reps = []
    for p in pairs:
        r = dict(p)
        ok = isinstance(r.get("ours"), int) and isinstance(r.get("theirs"), int)
        r["diff"] = (r["ours"] - r["theirs"]) if ok else None
        r["exact"] = (r["diff"] == 0) if ok else None
        reps.append(r)
    checked = [r for r in reps if r["exact"] is not None]
    return {"replicates": reps, "n_checked": len(checked),
            "n_exact": sum(1 for r in checked if r["exact"]),
            "max_abs_diff": max((abs(r["diff"]) for r in checked), default=None),
            "pass": (all(r["exact"] for r in checked) if checked else None)}


def version_verdicts(results: list[dict]) -> dict:
    """{pipeline_version: {"n_replicates", "n_exact", "pass"}} over filtered_count results; a
    version passes when every replicate checked is exact (decision A8)."""
    agg: dict = defaultdict(lambda: {"n_replicates": 0, "n_exact": 0})
    for res in results:
        a = agg[res.get("pipeline_version", "")]
        a["n_replicates"] += res.get("n_checked", 0)
        a["n_exact"] += res.get("n_exact", 0)
    return {v: dict(a, **{"pass": (a["n_exact"] == a["n_replicates"]) if a["n_replicates"] else None})
            for v, a in sorted(agg.items())}


def replicate_pairs(inputs: list[dict]) -> list[tuple[str, dict | None, dict | None]]:
    """(replicate, unfiltered row, filtered row) per replicate of an `inputs.tsv` row list."""
    by: dict = defaultdict(dict)
    for r in inputs:
        if r.get("role") in ("unfiltered", "filtered"):
            by[str(r.get("replicate", ""))][r["role"]] = r
    return [(k, v.get("unfiltered"), v.get("filtered")) for k, v in sorted(by.items())]


def filter_args(assay_row: dict, paired_end: bool, chrsz: str, nth: int, mem_gb: float) -> str:
    """encode_task_filter.py arguments of the base arm (pilot `filter_args`, values from
    assays.tsv: mapq, multimapping, filter_chrs)."""
    chrs = [] if assay_row.get("filter_chrs", "none") in ("", "none") else \
        assay_row["filter_chrs"].split(",")
    return (f"{' --paired-end' if paired_end else ''} --multimapping {assay_row['multimapping']}"
            f" --dup-marker picard --mapq-thresh {assay_row['mapq']}"
            f" --filter-chrs {' '.join(chrs)} --chrsz {chrsz} --mito-chr-name chrM --nth {nth}"
            f" --mem-gb {mem_gb} --picard-java-heap 10G")


def _samstats_in(d: Path):
    c = sorted(d.glob("*.nodup.samstats.qc")) or sorted(d.glob("*.samstats.qc"))
    return c[0] if len(c) == 1 else None


def filtered_count(m: dict, cfg: dict, meta: dict, runner=None) -> dict:
    """Our filtered read count per replicate against ENCODE's (decisions A8 and A38).

    Ours: `meta["filter_qc"][<unfiltered file name>]` (the samstats.qc of the prep's own filter),
    else, for base source `our_filter`, the samstats.qc in the prep's base filter directory
    `<work>/<measurement_id>/rep<r>/base`, else the filter is run here on
    `<dl>/<unfiltered file name>` (a gate step).
    Theirs, base source `released_filtered`: `meta["released_flagstat"][<filtered file name>]`,
    else `samtools flagstat` in the image on `<dl>/<filtered file name>`. Both files must have been
    downloaded by the prep stage.
    Theirs, base source `our_filter` (A38): the `encode_filtered_reads` column of the replicate's
    unfiltered inputs row (ENCODE's samtools flagstat metric of its filtered BAM). An empty column
    gives the replicate status `no_reference`, which is not a failure. The `our_filter` result is
    `advisory`: the store's base view comes from our filter either way, so a mismatch only says
    that the released BAM of that pipeline version may not replace it."""
    run = runner or _Runner(cfg, m["measurement_id"])
    work = Path(cfg["work"]) / m["measurement_id"] / "gate_fc"
    ours_filter = m.get("base_source") == "our_filter"
    pe = bool(meta.get("paired_end"))
    fq, fs = meta.get("filter_qc") or {}, meta.get("released_flagstat") or {}

    def ours(rep, uname):
        qc = fq.get(uname)
        if not qc and ours_filter:
            qc = _samstats_in(Path(cfg["work"]) / m["measurement_id"] / f"rep{rep}" / "base")
        if not qc:
            d = work / f"rep{rep}"
            d.mkdir(parents=True, exist_ok=True)
            qc = _samstats_in(d)
            if qc is None:
                run(f"python3 $(which encode_task_filter.py) {Path(cfg['dl']) / uname}"
                    + filter_args(m["assay_row"], pe, cfg["chrsz"], int(cfg["threads"]),
                                  run.mem_gb) + f" --out-dir {d}",
                    step="filtered_count_filter", view=f"rep{rep}", cwd=d, image=True)
                qc = _samstats_in(d)
        return flagstat_total(Path(qc).read_text()) if qc else None

    pairs = []
    for rep, unf, flt in replicate_pairs(m.get("inputs", [])):
        p = {"replicate": rep, "unfiltered": unf["file"] if unf else "",
             "filtered": flt["file"] if flt else "", "ours": None, "theirs": None}
        if ours_filter:
            ref = str((unf or {}).get("encode_filtered_reads", "") or "").strip()
            p["reference"] = "encode_api_flagstat"
            if unf is None:
                p["status"] = "no_unfiltered"
            elif not ref:
                p["status"] = "no_reference"
            else:
                p["theirs"] = int(ref)
                p["ours"] = ours(rep, Path(unf["file"]).name)
                p["status"] = "checked" if p["ours"] is not None else "no_ours"
        elif unf and flt:
            uname, fname = Path(unf["file"]).name, Path(flt["file"]).name
            p["ours"] = ours(rep, uname)
            fl = fs.get(fname)
            if not fl:
                fl = work / f"{fname}.flagstat.qc"
                if not fl.exists():
                    fl.parent.mkdir(parents=True, exist_ok=True)
                    run(f"samtools flagstat -@ {int(cfg['threads'])} {Path(cfg['dl']) / fname}"
                        f" > {fl}.part && mv {fl}.part {fl}", step="filtered_count_flagstat",
                        view=f"rep{rep}", cwd=work, image=True)
            p["theirs"] = flagstat_total(Path(fl).read_text())
        pairs.append(p)
    res = compare_counts(pairs)
    res.update({"measurement_id": m["measurement_id"],
                "pipeline_version": m.get("pipeline_version", ""),
                "base_source": m.get("base_source", "")})
    if ours_filter:
        res["advisory"] = True
        res["n_no_reference"] = sum(1 for p in pairs if p.get("status") == "no_reference")
        if res["n_checked"] == 0 and pairs and res["n_no_reference"] == len(pairs):
            res["status"] = "no_reference"
    return res


# =========================================================================== reproduction

class _Runner:
    """Runs a bash command, optionally in the pipeline image, and logs gate steps to
    `<store>/<measurement_id>/steps_gates.tsv` (the count stage's columns)."""

    def __init__(self, cfg: dict, mid: str):
        self.cfg, self.mid = cfg, mid
        self.steps = Path(cfg["store"]) / mid / "steps_gates.tsv"
        mem_mb = os.environ.get("SLURM_MEM_PER_NODE", "")
        self.mem_gb = round(0.85 * int(mem_mb) / 1024, 1) if mem_mb.isdigit() else 14.0

    def wrap(self, cmd: str, cwd, image: bool) -> str:
        if not image:
            return cmd
        c = self.cfg
        binds = sorted({str(Path(p).resolve().parent if Path(p).suffix else Path(p))
                        for p in (c["root"], c["store"], c["work"], c["dl"], c["chrsz"], c["sif"])})
        bind = " ".join(f"-B {shlex.quote(b)}" for b in binds)
        return (f"{c['runtime']} exec --cleanenv --no-home {bind} --pwd {shlex.quote(str(cwd))} "
                f"{shlex.quote(c['sif'])} bash -c {shlex.quote(cmd)}")

    def log(self, step: str, view: str, wall: float) -> None:
        self.steps.parent.mkdir(parents=True, exist_ok=True)
        new = not self.steps.exists()
        with open(self.steps, "a") as f:
            if new:
                f.write("\t".join(STEP_COLUMNS) + "\n")
            f.write(f"{self.mid}\tgates\t{step}\t{view}\t{wall:.1f}\t\n")

    def __call__(self, cmd: str, step: str, view: str = "base", cwd=None, image: bool = False):
        t0 = time.time()
        r = subprocess.run(["bash", "-c", "set -o pipefail; " + self.wrap(cmd, cwd or ".", image)],
                           cwd=cwd)
        self.log(step, view, time.time() - t0)
        if r.returncode != 0:
            raise RuntimeError(f"gate step {step} failed ({r.returncode}): {cmd[:300]}")


def ctl_subsample(n_chip: int, n_ctl: int) -> int:
    limit = int(max(n_chip * EXP_CTL_RATIO, CTL_DEPTH_LIMIT))
    return limit if n_ctl > limit else 0


def _lines(meta: dict, view: str = "base") -> int:
    lines = meta.get("lines") or {}
    return int(lines.get(view) or lines.get("base") or 0)


def signal_command(m: dict, cfg: dict, meta: dict, cmeta: dict | None, out_dir, mem_gb) -> str | None:
    """The image command that writes our MACS2 p-value (and, for ChIP-seq, fold-change) bigwigs
    of the base view (pilot `build`). None for a control."""
    cls = (m.get("assay_row") or {}).get("assay_class", m.get("assay_class", ""))
    ta = meta["views"]["base"]
    if cls == "control":
        return None
    if cls == "accessibility":
        return (f"python3 $(which encode_task_macs2_signal_track_atac.py) {ta} --gensz hs"
                f" --chrsz {cfg['chrsz']} --pval-thresh 0.01 --smooth-win 150 --mem-gb {mem_gb}"
                f" --out-dir {out_dir}")
    if cmeta is None:
        raise ValueError(f"{m['measurement_id']}: ChIP-seq gate (a) needs its control's meta.json")
    sub = ctl_subsample(_lines(meta), _lines(cmeta))
    return (f"python3 $(which encode_task_macs2_signal_track_chip.py) {ta} "
            f"{cmeta['views']['base']} --fraglen {meta['fraglen']} --chrsz {cfg['chrsz']}"
            f" --gensz hs --pval-thresh 0.01 --ctl-subsample {sub}"
            f"{' --ctl-paired-end' if cmeta.get('paired_end') else ''} --mem-gb {mem_gb}"
            f" --out-dir {out_dir}")


def pileup_command(tagalign, shift: int, extsize: int, out_dir) -> str:
    """Gate (b) MACS2 call: treat_pileup without --SPMR and without a control."""
    return (f"macs2 callpeak -t {tagalign} -f BED -g hs --nomodel --shift {shift}"
            f" --extsize {extsize} --keep-dup all -B -n base --outdir {out_dir}"
            f" 2> {out_dir}/macs2.log")


def _download(url: str, md5: str, dest: Path, run) -> Path:
    if dest.exists() and Path(str(dest) + ".md5ok").exists():
        return dest
    run(f"curl -sSfL -A generic-client -o {dest}.part {shlex.quote(url)} && "
        f"echo '{md5}  {dest}.part' | md5sum -c - >/dev/null && mv {dest}.part {dest} && "
        f"touch {dest}.md5ok", step="gate_a_download", cwd=dest.parent)
    return dest


def reproduction(m: dict, cfg: dict, meta: dict, runner=None) -> dict:
    """Gate (b) on the base view, then gate (a) against the released tracks.

    The released tracks are `m["comparison"]` ([{"output_type", "url", "md5"}]) when given, else
    the ENCODE REST lookup `released_tracks` (ENCODE only; an EpiATLAS measurement must carry
    `m["comparison"]`, or gate (a) is not run)."""
    from . import compare_bw as CB
    run = runner or _Runner(cfg, m["measurement_id"])
    mid = m["measurement_id"]
    ver = (m.get("view_versions") or {}).get("base", 1)
    base_h5 = _ids.view_path(cfg["store"], _ids.view_id(mid, "base", ver))
    G = Path(cfg["work"]) / mid / "gate"
    G.mkdir(parents=True, exist_ok=True)
    import h5py
    with h5py.File(base_h5, "r") as f:
        shift, extsize = int(f.attrs["ext_shift"]), int(f.attrs["ext_extsize"])
    # gate (b)
    gb = G / "gate_b"
    gb.mkdir(exist_ok=True)
    bdg = gb / "base_treat_pileup.bdg"
    done = gb / "base_treat_pileup.bdg.done"  # a job killed mid-write leaves a truncated bedGraph
    if not (bdg.exists() and done.exists()):
        bdg.unlink(missing_ok=True)
        run(pileup_command(meta["views"]["base"], shift, extsize, gb), step="macs2_pileup",
            cwd=gb, image=True)
        done.touch()
    res_b = gate_b(base_h5, bdg)
    # gate (a)
    assay = m.get("assay", "")
    cls = (m.get("assay_row") or {}).get("assay_class", m.get("assay_class", ""))
    if cls == "control":
        res_a = {"pass": None, "reason": "control: no released signal track"}
    else:
        tracks = m.get("comparison")
        if tracks is None and m.get("source") == "ENCODE":
            tracks = released_tracks(m["accession"], assay)
        if not tracks:
            res_a = {"pass": None, "reason": "no comparison track listed or found"}
        else:
            S = G / "signal"
            S.mkdir(exist_ok=True)
            if not list(S.glob("*.pval.signal.bigwig")):
                cmeta = None
                if cls != "accessibility":
                    cmeta = json.loads((Path(cfg["work"]) / m["control_unit"] / "meta.json")
                                       .read_text())
                run(signal_command(m, cfg, meta, cmeta, S, run.mem_gb), step="signal", cwd=S,
                    image=True)
            ours = {"signal p-value": sorted(S.glob("*.pval.signal.bigwig"))[0]}
            fc = sorted(S.glob("*.fc.signal.bigwig"))
            if fc:
                ours["fold change over control"] = fc[0]
            cmp = {}
            for t in tracks:
                theirs = _download(t["url"], t.get("md5", ""), G / Path(t["url"]).name, run)
                label = t["output_type"]
                mine = ours.get(label) if label in ours else (
                    ours["signal p-value"] if label == DNASE_TRACK else None)
                if mine is not None:
                    t0 = time.time()
                    cmp[label] = CB.compare(mine, theirs)
                    run.log("compare_bw", label.replace(" ", "_"), time.time() - t0)
            (G / "gate_a.json").write_text(json.dumps(cmp, indent=1) + "\n")
            res_a = gate_a_verdict(cmp, assay)
    passed = bool(res_b["pass"]) and res_a["pass"] is not False
    out = {"measurement_id": mid, "gate_a": res_a, "gate_b": res_b, "pass": passed}
    (G / "reproduction.json").write_text(json.dumps(out, indent=1, default=str) + "\n")
    return out


# =========================================================================== emulation refs

def _tsv(path) -> list[dict]:
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def parse_index(lines) -> dict:
    """`grep -H "" index/*.txt` of the nearline archive -> {member path: (tar name, bytes)}."""
    out = {}
    for line in lines:
        if ".txt:" not in line:
            continue
        tar, rest = line.rstrip("\n").split(".txt:", 1)
        p = rest.split()
        if len(p) < 6 or p[0].startswith("d"):
            continue
        out[p[-1]] = (Path(tar).name + ".tar", int(p[2]))
    return out


def parse_tars(lines) -> dict:
    """`ls -l <nearline dir>` -> {tar name: bytes}."""
    out = {}
    for line in lines:
        p = line.split()
        if len(p) >= 9 and p[-1].endswith(".tar"):
            out[p[-1]] = int(p[4])
    return out


def build_refs(eic_rows, index: dict, tars: dict, nearline_dir: str, testbed: list,
               testbed_root: str, solar: list, solar_root: str,
               pilot=("ENCSR011CSR", "ENCSR975GZA")) -> list[dict]:
    """The emulation reference rows: every crop and se row of eic_v1_3, plus the pilot's 2 real
    pe2se realignments. `testbed` holds (relative dir, bytes, file name) lines of the testbed
    tagAligns on Nibi; `solar` holds (bytes, relative path) lines of the pilot root on Solar."""
    rows = []
    by_mid = {r["measurement_id"]: r for r in eic_rows}

    def members(prefix, pat):
        return sorted(k for k in index if k.startswith(prefix) and re.search(pat, k[len(prefix):]))

    def tar_of(ms):
        return sorted({index[k][0] for k in ms})

    tb = defaultdict(list)  # relative dir -> [file names]
    for d, _, name in testbed:
        tb[d].append(name)
    for r in sorted(eic_rows, key=lambda r: r["measurement_id"]):
        knob, val, layer = r["arm_knob"], r["arm_value"], r["layer"]
        if knob not in ("crop", "se"):
            continue
        e, mid = r["experiment"], r["measurement_id"]
        fir = r["counts_path"].removeprefix("h5:")
        row = {"row": mid, "experiment": e, "real_view_fir": fir}
        if layer == "uniform":
            arm = f"crop{val}" if knob == "crop" else "se"
            row["kind"] = arm
            real = members(f"onion/work/{e}/{arm}/", r"^rep\d+\.tagAlign\.gz$")
            base = members(f"onion/work/{e}/base/", r"^rep\d+\.tagAlign\.gz$")
            row["real_view_nibi"] = (f"{';'.join(tar_of(real))}:onion/work/{e}/{arm}/rep*.tagAlign.gz"
                                     if real else "-")
            row["base_reads_nibi"] = (f"{';'.join(tar_of(base))}:onion/work/{e}/base/rep*.tagAlign.gz"
                                      if base else "-")
            row["base_reads_state"] = "nearline" if base else "fir_unreachable"
            need = tar_of(real) + tar_of(base)
            row["path"] = ";".join(f"{nearline_dir}/{t}" for t in sorted(set(need))) or "-"
        elif layer == "testbed":
            track = r["eic_track"]
            pe_dir = f"fastqarms/harvest/{track}__pe__pe"
            pe_files = [n for n in tb.get(pe_dir, []) if re.search(r"\.(30M|50M)\.tagAlign\.gz$", n)]
            acc = pe_files[0].split(".")[0] if len(pe_files) == 1 else ""
            se_base = [n for n in tb.get("ta", []) if acc and n.startswith(acc + ".")]
            if knob == "crop":
                row["kind"] = f"crop{val}"
                cdir = f"fastqarms/harvest/{track}__crop__{val}"
                real = [n for n in tb.get(cdir, []) if acc and n.startswith(acc + ".")]
                row["real_view_nibi"] = f"{testbed_root}/{cdir}/{real[0]}" if len(real) == 1 else "-"
                base = se_base
                row["base_reads_nibi"] = f"{testbed_root}/ta/{base[0]}" if len(base) == 1 else "-"
            else:  # the row is the paired-end run; its parent (testbed base) is the real SE view
                row["kind"] = "se_testbed"
                parent = by_mid.get(r["parent_measurement_id"], {})
                row["real_view_fir"] = parent.get("counts_path", "").removeprefix("h5:") or "-"
                row["real_view_nibi"] = (f"{testbed_root}/ta/{se_base[0]}" if len(se_base) == 1
                                         else "-")
                row["base_reads_nibi"] = (f"{testbed_root}/{pe_dir}/{pe_files[0]}"
                                          if len(pe_files) == 1 else "-")
            ok = row["base_reads_nibi"] != "-"
            row["base_reads_state"] = "present" if ok else "missing"
            row["path"] = testbed_root if ok else "-"
        else:
            continue
        rows.append(row)
    have = {p for _, p in solar}
    for e in pilot:
        real = f"out/{e}/views/pe2se.h5"
        base = f"work/{e}/pooled/base.tagAlign.gz"
        rows.append({"row": f"pilot.{e}.pe2se", "kind": "pe2se_pilot", "experiment": e,
                     "real_view_fir": "-", "real_view_nibi": "-",
                     "base_reads_nibi": f"solar:{solar_root}/{base}",
                     "base_reads_state": "present" if base in have and real in have else "missing",
                     "path": f"solar:{solar_root}/{real}" if real in have else "-"})
    return rows


def refs_main(a) -> int:
    with open(a.index) as f:
        index = parse_index(f)
    with open(a.tars) as f:
        tars = parse_tars(f)
    testbed = []
    with open(a.testbed_listing) as f:
        for line in f:
            p = line.split()
            if len(p) == 3 and p[1].isdigit():
                testbed.append((p[0], int(p[1]), p[2]))
    solar = []
    with open(a.solar_listing) as f:
        for line in f:
            p = line.split()
            if len(p) == 2 and p[0].isdigit():
                solar.append((int(p[0]), p[1]))
    rows = build_refs(_tsv(a.eic), index, tars, a.nearline_dir, testbed, a.testbed_root, solar,
                      a.solar_root)
    with open(a.out, "w", newline="") as f:
        f.write("\t".join(REF_COLUMNS) + "\n")
        for r in rows:
            f.write("\t".join(str(r[c]) for c in REF_COLUMNS) + "\n")
    # path B restore list: whole tars (a tape recall reads the whole file) and member bytes
    need: dict = defaultdict(int)
    for r in rows:
        for fld in ("real_view_nibi", "base_reads_nibi"):
            v = r[fld]
            if v.startswith(("onion-", "t112_", "EIC_")):
                pat = v.split(":", 1)[1]
                prefix = pat.split("rep*")[0]
                for k, (t, b) in index.items():
                    if k.startswith(prefix) and re.search(r"rep\d+\.tagAlign\.gz$", k):
                        need[t] += b
    kinds = defaultdict(int)
    for r in rows:
        kinds[r["kind"]] += 1
    print("rows", len(rows), dict(sorted(kinds.items())))
    for t in sorted(need):
        print(f"restore {t} tar_bytes {tars.get(t, 0)} member_bytes {need[t]}")
    print(f"restore_total tar_bytes {sum(tars.get(t, 0) for t in need)} "
          f"member_bytes {sum(need.values())}")
    return 0


# =========================================================================== command line

def main(argv=None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    ap = argparse.ArgumentParser(prog="epi4d gate", description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("reproduction", "filtered-count"):
        p = sub.add_parser(name)
        p.add_argument("measurement_id")
        p.add_argument("--config", required=True)
        p.add_argument("--catalogue", required=True)
        p.add_argument("--comparisons", help="TSV measurement_id, output_type, url, md5")
    p = sub.add_parser("emulation")
    for k in ("emulated", "real", "base", "pr1", "pr2"):
        p.add_argument(f"--{k}", required=True)
    p.add_argument("--out")
    p = sub.add_parser("compare")
    p.add_argument("h5_a")
    p.add_argument("h5_b")
    p.add_argument("--top-bins-of", required=True)
    p = sub.add_parser("counts")
    p.add_argument("--samstats", required=True)
    p.add_argument("--flagstat", required=True)
    p = sub.add_parser("refs")
    for k in ("eic", "index", "tars", "nearline-dir", "testbed-listing", "testbed-root",
              "solar-listing", "solar-root", "out"):
        p.add_argument(f"--{k}", required=True)
    a = ap.parse_args(argv)

    if a.cmd == "refs":
        return refs_main(a)
    if a.cmd == "compare":
        print(json.dumps(compare_views(a.h5_a, a.h5_b, a.top_bins_of), indent=1))
        return 0
    if a.cmd == "emulation":
        res = emulation_gate(a.emulated, a.real, a.base, a.pr1, a.pr2)
        text = json.dumps(res, indent=1)
        if a.out:
            Path(a.out).write_text(text + "\n")
        print(text)
        return 0 if res["pass"] else 1
    if a.cmd == "counts":
        res = compare_counts([{"replicate": "1", "unfiltered": a.samstats, "filtered": a.flagstat,
                               "ours": flagstat_total(Path(a.samstats).read_text()),
                               "theirs": flagstat_total(Path(a.flagstat).read_text())}])
        print(json.dumps(res, indent=1))
        return 0 if res["pass"] else 1
    from . import build as _build
    from . import catalogue as _catalogue
    from . import config as _config
    cfg = _config.load(a.config)
    m = _build.measurement(_catalogue.load(a.catalogue), a.measurement_id)
    if a.comparisons:
        m["comparison"] = [r for r in _tsv(a.comparisons) if r["measurement_id"] == a.measurement_id]
    meta = json.loads((Path(cfg["work"]) / a.measurement_id / "meta.json").read_text())
    res = (reproduction if a.cmd == "reproduction" else filtered_count)(m, cfg, meta)
    print(json.dumps(res, indent=1, default=str))
    return 0 if res["pass"] is not False else 1


if __name__ == "__main__":
    sys.exit(main())
