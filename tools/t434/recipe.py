"""t434 recipe library (plan interface I3, recipe file I4): render a stored core at a processing
and write a scorable track.

Core (I1): v = the head's density of distinct fragments relative to a uniform library, per 25 bp
bin. At a processing with T tags and fragment length d, the expected extension count before
deduplication is mu0 = v T d / G_BP. Render:

  tag cap  T -> min(T, run-type cap)  (recipe key `tag_cap`, rule "run_type": 30 M tags for
           ChIP-seq that is not paired-end, 60 M for paired-end ChIP-seq, 50 M for DNase-seq and
           ATAC-seq). This caps the DEPTH COVARIATE, so a deeper library is rendered as if it had
           been sequenced to the cap. It does not bound the rendered value.
  cap      v -> min(v, cap)                       (Max's ceiling, per assay; inf = no cap)
  dedup    single-end and deduplicated with a removal depth only: mu = mu0 K(lam, n), lam =
           mu0 (removal_reads / T) / (2 d), K the kept share of `tools/minicandi/mm_head.kept_share`
           (numpy copy below); a paired-end library has no single-end deduplication
  convert  the frozen MACS2-style conversion, `onion_eval.signal_from_counts.signal_track`, read
           through `tools/t406/conversion.frozen` (plug-in, extended counting, mu + EPS as
           `tools/t399/score_ext.convert_ext`); on a machine without the frozen scorer, the repo copy
           `tools/onion_eval/signal_from_counts.py` (the output json names the source)
  control  ChIP-seq: "predicted" = the predicted control core at control_tags and extension AVG_EXT;
           "mixed" = 0.5 x predicted + 0.5 x the class-average training control (`tools/t406/pconv.py`
           mixC, its avgctl h5 in units of FAIR_DEPTH reads at AVG_EXT, rescaled to control_tags).
           "none" (DNase-seq, ATAC-seq): MACS2 without control, lambda = max(lambda_bg, llocal mean),
           at extension frag_len (150 bp; the MOESM2 "recorded" window is PIPELINE_2019's, 73 bp).

No shrinkage (PI 2026-12-19). `materialize` writes the rendered track itself. `shrink` and
`fit_rho` stay here for the boards that were stamped with them, and `materialize` refuses a recipe
whose `height.rule` is anything but "none" rather than quietly rendering it without the step.

Fits (reimplemented from `tools/t406/recipe.py`, which ports Max's ceiling_cal.py and fit_val.py):
`fit_cap` is the ceiling rule (CEILS, TOL, MIN_FIT); `fit_rho` is the mean of max(r, 0) per mark
group over uncapped renderings. No fit row may come from the blind split.

Fairness of "recorded" on blind rows (I3, PI ruling): `load_blind_rows` keeps only the recorded
metadata columns of `truth_depth.tsv` (ALLOWED_BLIND); every other column (the truth-derived ones of
FORBIDDEN_BLIND, and any column not on the allow list) is dropped before any code sees a row.

    python -m tools.t434.recipe grid --store S --run RUN --ensemble arithmetic --targets T --task-id i
        --tables TABLES --truth-cache C --chroms chr1,chr8,chr21 --out DIR
    python -m tools.t434.recipe fit --grid DIR_OR_TSV [--loco cell] --out fits.json
    python -m tools.t434.recipe materialize --recipe recipe.json --store S --targets T --task-id i
        --truth validation|moesm2|moesm4 --out ENTRY [--tables TABLES | --truth-depth TSV]
        [--avg-ctl avg.h5] [--loco-fits fits.json] [--chroms ...]
    python -m tools.t434.recipe validate recipe.json
"""
from __future__ import annotations

import argparse
import csv
import dataclasses
import hashlib
import json
import math
import os
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from tools.t406 import recipe as T6

REPO = Path(__file__).resolve().parents[2]
G_BP = 2.7e9                       # I1: genome size of the core's uniform library
EPS = 1e-6                         # score_entry --eps; score_ext.convert_ext adds it to mu
LAM_MIN = 1e-12                    # mm_head.LAM_MIN
ACC_D = 150.0                      # DNase-seq / ATAC-seq extension (signal_from_counts.ATAC_SMOOTH_WIN)
AVG_EXT = 150.0                    # pconv.AVG_EXT: extension of the stored class-average control
FAIR_DEPTH = 50_000_000            # pconv.FAIR_DEPTH: units of the class-average control
CEILS, TOL, MIN_FIT = T6.CEILS, T6.TOL, T6.MIN_FIT
CHIP_CLASSES = ("narrow_histone", "broad_histone")
CONTROLS = ("mixed", "predicted", "none")
#: "corrected" processing (MOESM4; Zenodo 14736608, cruxvault/results/t406/blindtruth/REPORT.md):
#: single-end, deduplicated, 30 M tags for ChIP-seq, 50 M for DNase-seq and ATAC-seq.
CORRECTED_TAGS = {"chip": 30_000_000, "dnase": 50_000_000, "atac": 50_000_000}
#: Run-type cap on the DEPTH COVARIATE of the rendering (recipe key `tag_cap`, rule "run_type";
#: PI 2026-12-19, ported from the blend-fix lead's board, `leads/xcell-blendfix/gwboard.py` lines
#: 30 and 53). It caps the tags the MACS2-style rendering is asked for, so a very deep library is
#: rendered as if it had been sequenced to the cap. It is NOT a ceiling on the rendered value;
#: the ceiling is the separate `cap` key. Single-end and mixed ChIP-seq share the 30 M entry,
#: because a run type that is not paired-end becomes Processing.run_type "single".
RUN_TYPE_CAP_TAGS = {"chip": 30_000_000.0, "dnase": 50_000_000.0, "atac": 50_000_000.0}
CHIP_PAIRED_CAP_TAGS = 60_000_000.0     # paired-end ChIP-seq, in tags (both mates counted)
TAG_CAP_RULES = ("run_type", "none")
#: Settings of the 2019 pipeline behind the MOESM2 truth ("recorded" processing of a blind row).
#: Two alternatives; the foreman picks one after the PI rules (PIPELINE_2019_DEFAULT, or the
#: `pipeline_2019` argument of processing_for / `--pipeline-2019` of materialize).
#:   cap_tags        depth cap per route, in tags (both mates counted)
#:   acc_window_bp   MACS2 extension (smoothing window) of DNase-seq and ATAC-seq
_P2019_REPORT = "cruxvault/results/t406/blindtruth/REPORT.md"
PIPELINE_2019 = {
    "inferred": {
        "cap_tags": {"chip": 60_000_000, "dnase": 100_000_000, "atac": 100_000_000},
        "acc_window_bp": 73.0,
        "provenance": ("inferred from the blind truth's read counts, pipeline-level constant, "
                       "admissibility: PI ruling pending 2026-12-13. "
                       f"{_P2019_REPORT} lines 7-8 (ChIP-seq truth at 60 M tags = 30 M pairs; "
                       "DNase-seq/ATAC-seq at ~100 M tags = 50 M pairs, window 73 bp) and line 26 "
                       "(chip-seq-pipeline2 <= v1.3.6 subsample_ta_pe keeps `subsample` pairs; "
                       "atac-seq-pipeline v1.4.2 / v1.5.4 default smooth_win = 73)"),
    },
    "docs": {
        "cap_tags": {"chip": 50_000_000, "dnase": 50_000_000, "atac": 50_000_000},
        "acc_window_bp": 150.0,
        "provenance": ("code and documents only: the paper (Genome Biology 24:79, pp. 18-19) and "
                       "wiki pages 588650/588653 state a maximum of 50 million reads and a 150 bp "
                       "window; chip-seq-pipeline2 from v1.4.0 subsample_ta_pe keeps subsample/2 "
                       f"pairs = 50 M tags ({_P2019_REPORT} lines 25-26)"),
    },
}
PIPELINE_2019_DEFAULT = "inferred"
#: The removal depth of a blind row is an approximation: treatment_reads_reported /
#: treatment_fragments_reported count raw reads (pairs) before filtering, which is more than the
#: reads kept by deduplication, so the single-end kept share is too small (it over-deduplicates).
#: Its check against the 48 single-end reprocessed tracks (EIC_REPRO) is a later validation step.
REMOVAL_PROXY_NOTE = ("approximation: removal_reads from the portal's raw read (pair) count before "
                      "filtering; over-deduplicates; unchecked against the 48 EIC_REPRO SE tracks")
#: Recorded metadata columns of truth_depth.tsv (I3); portal fields are allowed under PORTAL_PREFIX.
ALLOWED_BLIND = ("target", "assay", "class", "experiment", "lab", "run_type", "read_length",
                 "treatment_files", "treatment_reads_reported", "treatment_fragments_reported",
                 "control_experiment", "control_reads_reported", "d_xcor_encode")
PORTAL_PREFIX = "portal_"
#: Columns derived from the blind truth (I3). The loader drops these and every non-allowed column.
FORBIDDEN_BLIND = ("lambda_bg_truth", "lambda_bg_truth_pi", "d_step_truth", "d_step_peak_ratio",
                   "N_truth_step_d", "N_truth_xcor_d", "N_truth_pi", "cap_tags", "effective_depth_used",
                   "control_depth_used", "N_se_truth_step_d", "lambda_ratio_truth_over_fair",
                   "depth_ratio_truth_over_fair")
BLIND_CLASS = {"narrow": "narrow_histone", "broad": "broad_histone", "dnase": "accessibility_dnase",
               "atac": "accessibility_atac"}
_PE = {"paired-ended", "paired-end", "paired", "pe", "1"}   # tools/minicandi/covariates._PE
RECIPE_KEYS = ("version", "model_run", "trainval_run", "seeds", "ensemble", "processing", "moesm4_qn",
               "height", "cap", "control", "cross_cell", "icc_distribution", "arms", "fits")
ARM_COLS = ("fork", "arm", "set", "n_targets", "metric", "value", "lo", "hi", "delta_vs_default",
            "delta_lo", "delta_hi", "verdict")
GRID_COLS = ("split", "track", "cell", "assay", "assay_class", "rendering", "ceiling", "n", "mean_x",
             "mean_y", "var_x", "var_y", "cov_xy", "r", "s", "offset", "mse", "r2_raw")
FIT_SPLITS = ("train", "val")


def log(msg):
    print(f"[t434.recipe] {msg}", file=sys.stderr, flush=True)


def route_of(assay_class: str) -> str:
    if assay_class in CHIP_CLASSES:
        return "chip"
    if assay_class == "accessibility_dnase":
        return "dnase"
    if assay_class == "accessibility_atac":
        return "atac"
    raise ValueError(f"no route for assay class {assay_class!r}")


# ---------------------------------------------------------------------------- processing
@dataclass(frozen=True)
class Processing:
    run_type: str                  # "single" | "paired"
    tags: float
    frag_len: float
    dedup: bool
    read_length: float
    removal_reads: float | None    # reads kept by the library's deduplication; None = no SE dedup
    control: str                   # "mixed" | "predicted" | "none"
    control_tags: float | None

    def __post_init__(self):
        if self.run_type not in ("single", "paired"):
            raise ValueError(f"run_type {self.run_type!r}")
        if self.control not in CONTROLS:
            raise ValueError(f"control {self.control!r} not in {CONTROLS}")
        if not (self.tags > 0 and self.frag_len > 0):
            raise ValueError(f"tags and frag_len must be > 0: {self.tags}, {self.frag_len}")


def _f(v) -> float | None:
    s = "" if v is None else str(v).strip()
    return float(s) if s not in ("", "NA", "nan") else None


def processing_for(row: dict, mode: str, pipeline_2019: str | None = None) -> Processing:
    """The Processing of one target. `row` is a blind row of `load_blind_rows` (row_kind "blind") or
    a validation row of `validation_rows` (row_kind "validation"). mode "recorded" | "corrected".

    A blind "recorded" row takes the depth cap and the DNase-seq/ATAC-seq window of
    PIPELINE_2019[pipeline_2019] (default PIPELINE_2019_DEFAULT). A blind row's removal_reads (single-
    end "recorded", every "corrected") is the approximation of REMOVAL_PROXY_NOTE: the raw read count
    (pairs for paired-end) before filtering, so it over-deduplicates."""
    if mode not in ("recorded", "corrected"):
        raise ValueError(f"mode {mode!r}")
    p19 = PIPELINE_2019[pipeline_2019 or PIPELINE_2019_DEFAULT]
    bad = [k for k in row if k in FORBIDDEN_BLIND]
    if bad:
        raise ValueError(f"row carries truth-derived columns {bad}; load it with load_blind_rows")
    kind = row.get("row_kind")
    route = route_of(row["assay_class"])
    rl = _f(row.get("read_length")) or 36.0
    if kind == "blind":
        tags_rec = float(row["treatment_reads_reported"])
        pe = str(row["run_type"]).strip().lower() in _PE
        d_cor = ACC_D if route != "chip" else float(row["d_xcor_encode"])
        d = p19["acc_window_bp"] if route != "chip" else d_cor
        frags = _f(row.get("treatment_fragments_reported"))
        library = (frags if (pe and frags) else tags_rec)      # SE reads of the library
        ctl_tags = _f(row.get("control_reads_reported"))
        rec = dict(run_type="paired" if pe else "single",
                   tags=min(tags_rec, p19["cap_tags"][route]), dedup=True,
                   removal_reads=None if pe else tags_rec)
    elif kind == "validation":
        tags_rec = float(row["depth_reads"])
        pe = str(row["run_type"]).strip().lower() in _PE
        d = d_cor = ACC_D if route != "chip" else float(row["extsize"])
        dedup = str(row.get("dedup", "1")).strip() in ("1", "true", "True")
        removal = _f(row.get("removal_reads")) or tags_rec
        frags = _f(row.get("depth_fragments"))
        library = (frags if (pe and frags) else removal)
        ctl_tags = _f(row.get("control_depth_reads"))
        rec = dict(run_type="paired" if pe else "single", tags=tags_rec, dedup=dedup,
                   removal_reads=None if (pe or not dedup) else removal)
    else:
        raise ValueError(f"row_kind {kind!r}: load rows with load_blind_rows or validation_rows")
    control = "mixed" if route == "chip" else "none"
    ctl_tags = (ctl_tags or float(FAIR_DEPTH)) if route == "chip" else None
    if mode == "recorded":
        return Processing(frag_len=d, read_length=rl, control=control, control_tags=ctl_tags, **rec)
    return Processing(run_type="single", tags=float(CORRECTED_TAGS[route]), frag_len=d_cor,
                      dedup=True, read_length=rl, removal_reads=float(library), control=control,
                      control_tags=ctl_tags)


def cap_tags_for(assay_class: str, run_type: str) -> float:
    """The run-type cap on the depth covariate, in tags: 60 M for paired-end ChIP-seq, 30 M for
    every other ChIP-seq run type, 50 M for DNase-seq and ATAC-seq."""
    route = route_of(assay_class)
    if route == "chip" and run_type == "paired":
        return CHIP_PAIRED_CAP_TAGS
    return RUN_TYPE_CAP_TAGS[route]


def apply_tag_cap(proc: Processing, assay_class: str) -> Processing:
    """`proc` with its depth covariate held at the run-type cap. Every other field is unchanged,
    so the library's own removal depth, fragment length and control are kept as recorded."""
    cap = cap_tags_for(assay_class, proc.run_type)
    return proc if proc.tags <= cap else dataclasses.replace(proc, tags=cap)


def load_blind_rows(path) -> dict:
    """{target: row} of truth_depth.tsv with only ALLOWED_BLIND (and portal_*) columns kept."""
    out = {}
    with open(path, encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            k = {c: v for c, v in r.items() if c in ALLOWED_BLIND or c.startswith(PORTAL_PREFIX)}
            k["row_kind"] = "blind"
            k["assay_class"] = BLIND_CLASS[k["class"]]
            out[k["target"]] = k
    return out


def validation_rows(tables, tracks=None) -> dict:
    """{eic_track: row} of the pooled uniform base rows of measurements.tsv, with `extsize` (ext.tsv),
    `removal_reads` (depth_reads of the row, as tools/minicandi/mm_track_table.py) and
    `control_depth_reads` (the control row's depth_reads). A blind row is refused."""
    tables = Path(tables)
    with open(tables / "measurements.tsv", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    with open(tables / "ext.tsv", encoding="utf-8") as fh:
        ext = {r["measurement_id"]: r["extsize"] for r in csv.DictReader(fh, delimiter="\t")}
    by_id = {r["measurement_id"]: r for r in rows}
    out = {}
    for r in rows:
        t = r.get("eic_track", "")
        if not t or (tracks is not None and t not in tracks):
            continue
        if r.get("arm_knob", "") or r.get("unit") != "pooled" or r.get("layer") != "uniform":
            continue
        if r.get("in_eic") == "blind":
            raise ValueError(f"{t}: a blind row is never a validation row")
        if t in out:
            raise ValueError(f"{t}: more than one pooled uniform base row")
        c = by_id.get(r.get("control_measurement_id", ""), {})
        out[t] = dict(r, row_kind="validation", extsize=ext[r["measurement_id"]],
                      removal_reads=r.get("depth_reads", ""),
                      control_depth_reads=c.get("depth_reads", ""))
    return out


def target_row_by_id(tables, measurement_id: str) -> dict:
    """The validation row of one target, read by the measurement id its targets.tsv row names.

    validation_rows() re-derives the row from (unit pooled, layer uniform). Seven of the 43
    validation board targets have no such row: their board row names a native-layer or a
    single-replicate measurement, so validation_rows raised KeyError and those seven never
    scored. The board's target list is the authority on which measurement each track is, so
    read that row directly. The returned shape matches validation_rows' values.
    """
    tables = Path(tables)
    with open(tables / "measurements.tsv", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    with open(tables / "ext.tsv", encoding="utf-8") as fh:
        ext = {r["measurement_id"]: r["extsize"] for r in csv.DictReader(fh, delimiter="\t")}
    by_id = {r["measurement_id"]: r for r in rows}
    if measurement_id not in by_id:
        raise KeyError(f"{measurement_id}: no row in {tables}/measurements.tsv")
    r = by_id[measurement_id]
    if r.get("in_eic") == "blind":
        raise ValueError(f"{measurement_id}: a blind row is never a validation row")
    c = by_id.get(r.get("control_measurement_id", ""), {})
    return dict(r, row_kind="validation", extsize=ext[measurement_id],
                removal_reads=r.get("depth_reads", ""),
                control_depth_reads=c.get("depth_reads", ""))


# ---------------------------------------------------------------------------- render
def kept_share(lam, n=None) -> np.ndarray:
    """numpy copy of tools/minicandi/mm_head.kept_share: (1 - e^-lam) / lam, or averaged over a gamma
    of shape n and mean lam: (1 - (1 + lam / n)^-n) / lam."""
    lam = np.maximum(np.asarray(lam, np.float64), LAM_MIN)
    z = lam if n is None else np.asarray(n, np.float64) * np.log1p(lam / np.asarray(n, np.float64))
    return -np.expm1(-z) / lam


def counts(v, n, proc: Processing, cap: float = math.inf) -> np.ndarray:
    """Expected extension counts of the core at `proc` (cap, then single-end deduplication)."""
    v = np.asarray(v, np.float64)
    if math.isfinite(cap):
        v = np.minimum(v, cap)
    mu0 = v * proc.tags * proc.frag_len / G_BP
    if proc.run_type == "single" and proc.dedup and proc.removal_reads:
        lam = mu0 * (proc.removal_reads / proc.tags) / (2.0 * proc.frag_len)
        nn = None if n is None else np.clip(np.asarray(n, np.float64), 1e-3, 1e4)   # mm_head N clamp
        mu0 = mu0 * kept_share(lam, nn)
    return mu0


_SFC = None


def sfc():
    """(signal_from_counts module, source label): the frozen scorer's copy, else the repo's."""
    global _SFC
    if _SFC is None:
        try:
            from tools.t406 import conversion as CV
            _SFC = (CV.frozen()[1], "frozen")
        except RuntimeError:
            tools = str(REPO / "tools")
            if tools not in sys.path:
                sys.path.insert(0, tools)
            from onion_eval import signal_from_counts as S
            _SFC = (S, "repo tools/onion_eval")
    return _SFC


def render(v, n, ctl_v, proc: Processing, cap: float = math.inf, avg_ctl=None, with_source=False):
    """Raw -log10 p per bin (float32) of core `v` (size `n`, predicted control core `ctl_v`) at `proc`.
    `avg_ctl`: the class-average control of pconv avgctl (FAIR_DEPTH reads, AVG_EXT bp), for "mixed".

    with_source=True returns (signal, lambda_source) instead of the signal alone. lambda_source is
    one of signal_from_counts.LAMBDA_SOURCES, and names where the background rate came from. The
    frozen scorer's collect step reads it out of every raw json it finds, so the recipe must record
    the same label the scorer's own rendering path would have recorded.
    """
    S, _ = sfc()
    mu = counts(v, n, proc, cap) + EPS
    if proc.control == "none":
        lam = S.macs2_lambda(lambda_bg=proc.frag_len * proc.tags / S.MACS2_GSIZE_HS, treat_pileup=mu)
        sig = S.plug_in_neglog10p(mu, 1.0, lam).astype(np.float32)
        return (sig, "local_background") if with_source else sig
    if ctl_v is None:
        raise ValueError(f"control {proc.control!r} needs the predicted control core ctl_v")
    ct = float(proc.control_tags or FAIR_DEPTH)
    ctl = np.asarray(ctl_v, np.float64) * ct * AVG_EXT / G_BP
    if proc.control == "mixed":
        if avg_ctl is None:
            raise ValueError("control 'mixed' needs avg_ctl (pconv avgctl)")
        ctl = 0.5 * (ctl + np.asarray(avg_ctl, np.float64) * (ct / FAIR_DEPTH))
    cov = {"depth_reads": proc.tags, "read_length": proc.read_length, "extsize": proc.frag_len,
           "control_depth_reads": ct, "control_extsize": AVG_EXT, "control_is_predicted": True}
    sig, src = S.signal_track(mu, None, "narrow_histone", ctl, cov, mode="plug_in",
                              dnase_route="macs2_no_control", counting="extended")
    return (sig, src) if with_source else sig


# ---------------------------------------------------------------------------- fits
def moments(x, y) -> dict:
    """n, mean_x, mean_y, var_x, var_y, cov_xy, r, s, offset, mse, r2_raw (tools/t406/recipe.moments)."""
    return T6.moments(x, y)


def shrink(x, m: float, rho: float) -> np.ndarray:
    """m + rho (x - m): keeps gwcorr; raw R^2 becomes 2 rho r s - rho^2 s^2 - offset.

    NOT part of the recipe since the PI's ruling of 2026-12-19. It is kept for the arm and proxy
    code that measures it, and for reading the boards that were stamped with it."""
    x = np.asarray(x, np.float64)
    return m + rho * (x - m)


def _fit_rows(rows: list[dict]) -> list[dict]:
    """Refuse any row not from the train or validation split; map our rendering name to t406's."""
    out = []
    for r in rows:
        if r.get("row_kind") == "blind" or r.get("split") not in FIT_SPLITS:
            raise ValueError(f"fit row {r.get('track')!r} has split {r.get('split')!r}: a fit reads "
                             f"only {FIT_SPLITS} rows, never a blind row")
        rend = r.get("rendering", "recorded")
        out.append(dict(r, rendering="requested" if rend in ("recorded", "requested") else rend))
    return out


def fit_cap(rows: list[dict]) -> dict[str, float]:
    """{assay: ceiling} by Max's rule (tools/t406/recipe.fit_ceilings: CEILS, TOL, MIN_FIT)."""
    return {a: d["ceiling"] for a, d in T6.fit_ceilings(_fit_rows(rows)).items()}


def fit_rho(rows: list[dict]) -> dict[str, float]:
    """{mark group: mean of max(r, 0)} over the uncapped renderings (tools/t406/recipe.fit_rho)."""
    return {g: d["rho"] for g, d in T6.fit_rho(_fit_rows(rows)).items()}


def fit_all(rows: list[dict]) -> dict:
    return {"cap": fit_cap(rows), "rho": fit_rho(rows), "n_rows": len(rows),
            "tracks": sorted({r["track"] for r in rows})}


def fit_loco(rows: list[dict], key: str = "cell") -> dict:
    """{cell: fit_all(rows of every other cell)}: the fit for a cell never reads that cell's rows."""
    out = {}
    for c in sorted({r[key] for r in rows}):
        out[c] = fit_all([r for r in rows if r[key] != c])
    return out


def cap_of(caps: dict, assay: str) -> float:
    c = caps.get(assay)
    return math.inf if c is None else float(c)


def rho_of(rhos: dict, assay: str, assay_class: str) -> float:
    return float(rhos.get(T6.mark_group(assay, assay_class), 1.0))


# ---------------------------------------------------------------------------- recipe file
def sha256_file(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def _resolve(p, base: Path) -> Path:
    p = Path(p)
    if p.is_absolute():
        return p
    for root in (Path.cwd(), REPO, base):
        if (root / p).exists():
            return root / p
    return REPO / p


def validate(recipe: dict, base: Path = REPO) -> list[str]:
    """Problems of an I4 recipe (empty = valid): every key, enums, fit hashes, arm files."""
    errs = [f"missing key {k!r}" for k in RECIPE_KEYS if k not in recipe]
    if errs:
        return errs
    R = recipe
    if R["ensemble"] not in ("arithmetic", "geometric"):
        errs.append(f"ensemble {R['ensemble']!r}")
    proc = R["processing"]
    for b in ("validation", "moesm2", "moesm4"):
        if proc.get(b) not in ("recorded", "corrected"):
            errs.append(f"processing.{b} {proc.get(b)!r}")
    if not isinstance(R["moesm4_qn"], bool):
        errs.append("moesm4_qn must be a bool")
    h = R["height"]
    if h.get("rule") not in ("rho", "rho_strength", "none") or not isinstance(h.get("rho"), dict):
        errs.append(f"height {h!r}")
    c = R["cap"]
    if c.get("rule") not in ("ceiling", "none") or not isinstance(c.get("values"), dict):
        errs.append(f"cap {c!r}")
    if "tag_cap" in R:                       # optional: absent means no cap on the depth covariate
        t = R["tag_cap"]
        if not isinstance(t, dict) or t.get("rule") not in TAG_CAP_RULES:
            errs.append(f"tag_cap {t!r}")
        elif t["rule"] == "run_type":
            if t.get("values") != RUN_TYPE_CAP_TAGS:
                errs.append(f"tag_cap.values {t.get('values')!r} is not {RUN_TYPE_CAP_TAGS}")
            if t.get("chip_paired") != CHIP_PAIRED_CAP_TAGS:
                errs.append(f"tag_cap.chip_paired {t.get('chip_paired')!r} is not "
                            f"{CHIP_PAIRED_CAP_TAGS}")
    if R["control"] not in ("mixed", "predicted"):
        errs.append(f"control {R['control']!r}")
    x = R["cross_cell"]
    if x.get("mode") not in ("late", "attention", "none") or "weight" not in x:
        errs.append(f"cross_cell {x!r}")
    if "mean_match" in R["cross_cell"] and not isinstance(R["cross_cell"]["mean_match"], bool):
        errs.append("cross_cell.mean_match must be a bool")
    if R["icc_distribution"] not in ("calibrated_nb", "shrink_mu_keep_n", "none"):
        errs.append(f"icc_distribution {R['icc_distribution']!r}")
    for p, want in R["fits"].items():
        f = _resolve(p, base)
        if not f.is_file():
            errs.append(f"fit {p}: missing")
        elif sha256_file(f) != want:
            errs.append(f"fit {p}: sha256 differs")
    for fork, p in R["arms"].items():
        f = _resolve(p, base)
        if not f.is_file():
            errs.append(f"arm {fork}: {p} missing")
            continue
        with open(f, encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        if not rows or tuple(rows[0].keys()) != ARM_COLS:
            errs.append(f"arm {fork}: {p} has not the I7 columns")
        elif {r["fork"] for r in rows} != {str(fork)}:
            errs.append(f"arm {fork}: {p} is for fork {sorted({r['fork'] for r in rows})}")
    return errs


# ---------------------------------------------------------------------------- store io
def _read_targets(path) -> list[dict]:
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def core_path(store, run: str, rule: str, split: str, track: str) -> Path:
    """I2 ensemble layout: <store>/<run>/ens_<rule>/<split>/<track>.h5 (run = the run dir's name)."""
    return Path(store) / Path(run).name / f"ens_{rule}" / split / f"{track}.h5"


def load_core(path, chroms) -> tuple:
    """(attrs, {chrom: (v, n, ctl_v or None)}) of a finished I2 core file."""
    import h5py
    path = Path(path)
    if not Path(str(path) + ".done").exists():
        raise FileNotFoundError(f"{path}: no .done marker")
    out = {}
    with h5py.File(path, "r") as f:
        attrs = {k: (v.decode() if isinstance(v, bytes) else v) for k, v in f.attrs.items()}
        have = [c for c in chroms if c in f["v"]] if chroms else sorted(f["v"].keys())
        if chroms and len(have) != len(chroms):
            raise KeyError(f"{path}: missing chromosomes {sorted(set(chroms) - set(have))}")
        for c in have:
            ctl = f["ctl_v"][c][:] if "ctl_v" in f and c in f["ctl_v"] else None
            out[c] = (f["v"][c][:], f["n"][c][:], ctl)
    return attrs, out


def _blacklist():
    from tools.t406 import common as C
    try:
        return C.blacklist()
    except RuntimeError:
        return None


def _scored(x: np.ndarray, bl, chrom) -> np.ndarray:
    if bl is None or bl.get(chrom) is None:
        return x
    ids = bl[chrom]
    return np.delete(x, ids[ids < len(x)])


def _avg_ctl(avg_h5, chrom, cell):
    if avg_h5 is None:
        return None
    from tools.t406 import pconv
    return pconv.avg_control(avg_h5, chrom, cell)


# ---------------------------------------------------------------------------- commands
def cmd_grid(a):
    """Moments of one validation target at its recorded processing, uncapped and at every ceiling."""
    from tools.t406 import common as C
    import h5py
    tgt = _read_targets(a.targets)[a.task_id]["track"]
    chroms = a.chroms.split(",") if a.chroms != "all" else C.CHROMS23
    attrs, core = load_core(core_path(a.store, a.run, a.ensemble, "val", tgt), chroms)
    row = validation_rows(a.tables, {tgt})[tgt]
    proc = processing_for(row, "recorded")
    if a.control:
        proc = dataclasses.replace(proc, control=a.control if proc.control != "none" else "none")
    avg = h5py.File(a.avg_ctl, "r") if (a.avg_ctl and proc.control == "mixed") else None
    bl = C.blacklist()
    truth = C.load_truth(a.truth_cache, tgt)
    meta = {"split": "val", "track": tgt, "cell": attrs.get("cell", row.get("cell", "")),
            "assay": attrs.get("assay", row["assay"]), "assay_class": row["assay_class"]}
    rows = []
    for cap in CEILS:
        raw = {c: render(*core[c], proc, cap, _avg_ctl(avg, c, meta["cell"])) for c in chroms}
        x, y = C.scorer_bins(raw, {c: truth[c] for c in chroms}, bl=bl, chroms=chroms)
        rows.append({**meta, "rendering": "recorded", "ceiling": cap, **moments(x, y)})
    out = Path(a.out) / f"grid_{tgt}.tsv"
    T6.write_tsv(out, GRID_COLS, rows)
    log(f"wrote {out}: {len(rows)} rows")
    return 0


def read_grid(path) -> list[dict]:
    p = Path(path)
    files = sorted(p.glob("*.tsv")) if p.is_dir() else [p]
    rows = []
    for f in files:
        rows += T6.read_tsv(f)
    return rows


def cmd_fit(a):
    rows = read_grid(a.grid)
    res = ({"loco": a.loco, "by_" + a.loco: fit_loco(rows, a.loco)} if a.loco else fit_all(rows))
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps(res, indent=1, default=lambda v: "inf") + "\n")
    log(f"wrote {a.out} from {len(rows)} grid rows")
    return 0


def _num(v) -> float:
    return math.inf if v in (None, "inf", "Infinity") else float(v)


def cmd_materialize(a):
    import h5py
    recipe = json.loads(Path(a.recipe).read_text())
    errs = validate(recipe, Path(a.recipe).resolve().parent)
    if errs:
        raise SystemExit(f"{a.recipe}: invalid recipe: {errs}")
    blind = a.truth in ("moesm2", "moesm4")
    split = "blind" if blind else "val"
    run = recipe["trainval_run"] if blind else recipe["model_run"]
    store = a.store
    if recipe["cross_cell"]["mode"] == "late":
        store = recipe["cross_cell"].get("store") or a.fused_store
        if not store or not Path(store).is_dir():
            raise SystemExit(f"cross_cell.mode late: the fused store {store!r} is missing "
                             "(run tools.t434.fusion blend first)")
    trow = _read_targets(a.targets)[a.task_id]
    tgt = trow["track"]
    chroms = a.chroms.split(",") if a.chroms != "all" else [f"chr{i}" for i in range(1, 23)] + ["chrX"]
    attrs, core = load_core(core_path(store, run, recipe["ensemble"], split, tgt), chroms)
    if blind:
        row = load_blind_rows(a.truth_depth)[tgt]
    else:
        row = target_row_by_id(a.tables, trow["measurement_id"])
    proc = processing_for(row, recipe["processing"][a.truth], a.pipeline_2019)
    if proc.control != "none":
        proc = dataclasses.replace(proc, control=recipe["control"])
    assay, cls, cell = row["assay"], row["assay_class"], attrs.get("cell", row.get("cell", ""))
    # The recipe no longer shrinks the rendered track (PI 2026-12-19). `shrink` stays in this
    # module for the historical boards that were built with it; a recipe that still asks for it
    # is refused here rather than rendered without it.
    if recipe["height"]["rule"] != "none":
        raise SystemExit(
            f"height rule {recipe['height']['rule']!r}: the shrinkage step was dropped from the "
            "recipe on 2026-12-19, so this code renders no shrinkage at all. Set height.rule to "
            "'none', or rebuild that board with the code of the version that stamped it.")
    recorded_tags = proc.tags
    tag_cap_rule = recipe.get("tag_cap", {}).get("rule", "none")
    if tag_cap_rule == "run_type":
        proc = apply_tag_cap(proc, cls)
    if recipe["cap"]["rule"] == "ceiling":
        caps = (json.loads(Path(a.loco_fits).read_text())["by_cell"][cell]["cap"] if a.loco_fits
                else recipe["cap"]["values"])
    else:
        caps = {}
    cap = _num(caps.get(assay)) if caps.get(assay) is not None else math.inf
    if a.cap_override:   # the ceiling sweep: one ceiling for this target
        cap = _num(a.cap_override)
    avg = h5py.File(a.avg_ctl, "r") if (a.avg_ctl and proc.control == "mixed") else None
    rendered = {c: render(*core[c], proc, cap, _avg_ctl(avg, c, cell), with_source=True)
                for c in chroms}
    raw = {c: r[0] for c, r in rendered.items()}
    srcs = {r[1] for r in rendered.values()}
    if len(srcs) != 1:
        raise SystemExit(f"{tgt}: the chromosomes disagree on the lambda source: {sorted(srcs)}")
    lambda_source = srcs.pop()
    track = {c: raw[c].astype(np.float32) for c in chroms}
    out = Path(a.out) / "raw" / tgt / f"{tgt}.npy"
    out.parent.mkdir(parents=True, exist_ok=True)
    arr = np.empty((), dtype=object)
    arr[()] = track
    tmp = out.with_name(out.name + ".tmp.npy")
    np.save(tmp, arr, allow_pickle=True)
    os.replace(tmp, out)
    info = {"track": tgt, "assay": assay, "assay_class": cls, "cell": cell, "truth": a.truth,
            "lambda_source": lambda_source,
            "recipe": str(a.recipe), "recipe_sha256": sha256_file(a.recipe),
            "core": str(core_path(store, run, recipe["ensemble"], split, tgt)),
            "processing": dataclasses.asdict(proc), "pipeline_2019": (
                {"choice": a.pipeline_2019, **PIPELINE_2019[a.pipeline_2019]} if blind else None),
            "removal_reads_note": (REMOVAL_PROXY_NOTE if blind and proc.removal_reads else None),
            "cap": cap, "shrink": None,
            "tag_cap_rule": tag_cap_rule, "recorded_tags": recorded_tags,
            "tag_cap": (cap_tags_for(cls, proc.run_type) if tag_cap_rule == "run_type" else None),
            "chroms": chroms, "conversion": sfc()[1], "eps": EPS}
    Path(str(out) + ".json").write_text(json.dumps(info, indent=1, default=str) + "\n")
    log(f"wrote {out} (ceiling {cap}, tags {recorded_tags:.0f} -> {proc.tags:.0f}, no shrinkage)")
    return 0


def cmd_validate(a):
    errs = validate(json.loads(Path(a.recipe).read_text()), Path(a.recipe).resolve().parent)
    for e in errs:
        print(e)
    if errs:
        return 1
    print(f"{a.recipe}: valid")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="tools.t434.recipe", description=__doc__.split("\n")[0])
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("grid")
    p.add_argument("--store", required=True)
    p.add_argument("--run", required=True)
    p.add_argument("--ensemble", default="arithmetic")
    p.add_argument("--targets", required=True)
    p.add_argument("--task-id", type=int, required=True)
    p.add_argument("--tables", required=True)
    p.add_argument("--truth-cache", required=True)
    p.add_argument("--avg-ctl", default="")
    p.add_argument("--control", choices=("mixed", "predicted"), default="")
    p.add_argument("--chroms", default="chr1,chr8,chr21")
    p.add_argument("--out", required=True)
    p.set_defaults(fn=cmd_grid)
    p = sp.add_parser("fit")
    p.add_argument("--grid", required=True)
    p.add_argument("--loco", choices=("cell",), default="")
    p.add_argument("--out", required=True)
    p.set_defaults(fn=cmd_fit)
    p = sp.add_parser("materialize")
    p.add_argument("--recipe", required=True)
    p.add_argument("--store", required=True)
    p.add_argument("--fused-store", default="")
    p.add_argument("--targets", required=True)
    p.add_argument("--task-id", type=int, required=True)
    p.add_argument("--truth", choices=("validation", "moesm2", "moesm4"), required=True)
    p.add_argument("--tables", default="")
    p.add_argument("--truth-depth", default=str(REPO / "cruxvault/results/t406/blindtruth/truth_depth.tsv"))
    p.add_argument("--avg-ctl", default="")
    p.add_argument("--pipeline-2019", choices=tuple(PIPELINE_2019), default=PIPELINE_2019_DEFAULT)
    p.add_argument("--loco-fits", default="")
    p.add_argument("--cap-override", default="",
                   help="a ceiling (a number or inf) used in place of the recipe's or the LOCO fit's")
    p.add_argument("--chroms", default="all")
    p.add_argument("--out", required=True)
    p.set_defaults(fn=cmd_materialize)
    p = sp.add_parser("validate")
    p.add_argument("recipe")
    p.set_defaults(fn=cmd_validate)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
