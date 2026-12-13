# (Written by Claude for Max 2026-12-01)
"""Per-track parameters of the measurement model (sprint 24, line spec), as a schema.

One `TrackParams` per track (one experiment's signal, one replicate or a pool, under one processing). The fields follow
`notes/spec_params.md` (sections 1 and 4): the numbers the fixed formulas need, each with a `*_source` field saying
where it came from: "recorded" (metadata), "measured" (from the reads), "from_track" (read off the released track) or
"assumed" (a fallback of section 3). A test of a step leaves out tracks whose parameter for that step is "assumed".

`COLUMNS` is the TSV column list for Mehdi's `measurements.tsv` (existing columns first, then the new ones of
spec_params section 4). `TrackParams.from_row` / `to_row` convert; `fill_defaults` applies the fallbacks of section 3;
`dedup_inputs` returns what the deduplication step needs per replicate; `track_tensors` (in `head.py`) packs a batch.

Units. T counts tags: the lines given to the signal step, a read pair being two tags (ENCODE, EpiATLAS). Read counts
before and after deduplication count the same units as T. The PCR duplication factor m is reads per distinct molecule
apart from chance collisions (about 1/NRF, or the no-dedup over dedup ratio outside peaks).
"""
from __future__ import annotations

import math
import statistics
from dataclasses import dataclass, field, fields

NAN = float("nan")
SOURCES = ("recorded", "measured", "from_track", "assumed")
DEDUP_RULES = ("none", "se", "pe")          # none removed; one read per 5' position and strand; both ends must match
RULE_CODE = {"none": 0, "se": 1, "pe": 2}
SVAL_RULES = ("min", "chip")                # MACS2's depth: min(T, C) (ENCODE3), the ChIP's tags T (ENCODE4, EpiATLAS,
                                            # the 2019 challenge's truth); required per track (added 2026-12-01)
KAPPA_OFFSET_MMLIB = 24.0                   # (L + 24) / 25 bins per read: exact for half-open read spans (mmlib, S19, S23)
KAPPA_OFFSET_MEHDI = 25.0                   # (L + 25) / 25: Mehdi's store counts floor(start/25)..floor(end/25), end exclusive
PCR_FACTOR_MEDIAN = 1.07                    # median over 291 EIC experiments of 35 assays (S23 exact.md, 2026-11-29 10:12)
TYPICAL_FRAG_LEN = {"ATAC-seq": 150.0, "DNase-seq": 150.0}   # MACS2's box for no-control assays (shift -75, ext 150)


def sval_rule_from_pipeline(pipeline: str, version: str) -> str | None:
    """MACS2's depth rule from the pipeline that made a p-value track (sprint 24, line h2h, notes/h2h.md 06:27, from
    sprint 19's ladder of T2 replicate tracks): ENCODE4 chip-seq-pipeline2 (v1.5 to v1.10) scales a control-limited
    track (C < T) to the ChIP's own tags T (40 of 40 tracks), ENCODE3 to min(T, C) (9 of 9); EpiATLAS uses the ChIP's
    tags (sprint 19); the 2019 challenge's ChIP-seq truth sits at exactly 60 M = T (line deep, 45 of 45). None when
    the string does not say; then read the rule off the track's lattice of attainable p-values."""
    t = f"{pipeline} {version}".upper()
    if "ENCODE4" in t or "EPIATLAS" in t or "IHEC" in t:
        return "chip"
    if "ENCODE3" in t:
        return "min"
    return None


def _isnan(x) -> bool:
    try:
        return x is None or (isinstance(x, float) and math.isnan(x))
    except TypeError:
        return False


@dataclass
class TrackParams:
    """The parameters of one track. Floats are NaN when unknown; `fill_defaults` replaces them by section 3's rules.
    Per-replicate lists (pooled tracks) hold one value per replicate in the same order; an empty list means "one
    removal unit" (the whole track)."""
    track_id: str
    assay: str
    T: float                                  # 1: tags in the final track
    read_length: float                        # 7: aligned read length L (after trimming or cropping)
    run_type: str = "se"                      # 3: "se" | "pe"
    dedup_rule: str = "se"                    # 4: "none" | "se" | "pe"
    reads_used: str = "all"                   # 2: "all" | "mate1" | "both_as_se" | "pairs"
    reads_before_dedup: float = NAN           # 5: N_removal, reads among which duplicates were removed (whole track)
    reads_after_dedup: float = NAN            # 5: reads kept by deduplication (gives the kept share f)
    pcr_factor: float = NAN                   # 6: m, reads per distinct molecule apart from chance collisions
    mapq_threshold: float = 30.0              # 8: learned step (a covariate of the network); NaN = no filter
    cap: float = NAN                          # 9: subsampling cap after deduplication
    cap_unit: str = ""                        # 9: "reads" | "pairs"
    frag_len: float = NAN                     # 10: d, MACS2's fragment length
    frag_len_method: str = ""                 # 10: "xcor" | "insert" | "assay_median" | ...
    control_id: str = ""                      # 11: the control's measurement id ("" = none or unknown)
    control_depth_used: float = NAN           # 11: C, the control's tags as MACS2 used them
    control_read_length: float = NAN          # 11
    sval_rule: str | None = None              # 12: "min" | "chip", REQUIRED (no default): the depth MACS2 used
    exact_depth: bool = False                 # 12: T (and C) known to the read: MACS2's truncation can be emulated
    pipeline: str = ""                        # 13
    pipeline_version: str = ""                # 13
    genome_build: str = "GRCh38"              # 14
    replicate_shares: list = field(default_factory=list)          # 15: share of T from each replicate (sums to 1)
    replicate_reads_before_dedup: list = field(default_factory=list)
    replicate_reads_after_dedup: list = field(default_factory=list)
    replicate_pcr_factor: list = field(default_factory=list)
    tn5_shift: bool = False                   # ATAC-seq: reads shifted to the Tn5 cut site
    source: dict = field(default_factory=dict)   # field name -> one of SOURCES

    def __post_init__(self):
        if self.dedup_rule not in DEDUP_RULES:
            raise ValueError(f"dedup_rule {self.dedup_rule!r} not in {DEDUP_RULES}")
        if self.run_type not in ("se", "pe"):
            raise ValueError(f"run_type {self.run_type!r}")
        if self.sval_rule is None:
            raise ValueError(f"{self.track_id}: sval_rule is required: 'chip' = MACS2's depth is the ChIP's own tags T "
                             f"even when the control is shallower (ENCODE4 v1.5 and later, EpiATLAS, the 2019 truth), "
                             f"'min' = min(T, C) (ENCODE3); read it off the track's lattice or its pipeline version "
                             f"(sval_rule_from_pipeline)")
        if self.sval_rule not in SVAL_RULES:
            raise ValueError(f"sval_rule {self.sval_rule!r}")
        for k, v in self.source.items():
            if v not in SOURCES:
                raise ValueError(f"source of {k}: {v!r} not in {SOURCES}")

    # ---------------------------------------------------------------- derived quantities used by the formulas
    def src(self, name: str) -> str:
        return self.source.get(name, "assumed" if _isnan(getattr(self, name, NAN)) else "recorded")

    def macs2_depth(self) -> float:
        """MACS2's depth m: min(T, C) under the ENCODE3 rule with a control, else T."""
        if self.sval_rule == "min" and not _isnan(self.control_depth_used):
            return min(self.T, self.control_depth_used)
        return self.T

    def n_replicates(self) -> int:
        return max(1, len(self.replicate_shares))

    def dedup_inputs(self, when_unknown: str = "off") -> dict:
        """What the deduplication step needs, per removal unit u (replicate):
          active      bool: the single-end collision formula is applied (rule "se" and, unless when_unknown =
                      "lower_bound", reads_before_dedup recorded, measured or read off the track)
          share       w_u, share of the track's T tags from unit u (sums to 1)
          nd_per_tag  distinct molecules of unit u (reads before deduplication / PCR factor) per tag of the track
          f_c         unit u's genome-wide kept share of the collision step alone: reads after deduplication x m /
                      reads before (clipped to (0, 1]); 1 when unknown
        With when_unknown = "lower_bound" an unknown removal depth is taken as "the track is the whole deduplicated
        library" (N_d,u = w_u T, f_c = 1): the smallest collision density consistent with the track's own tags (as
        sprint 19's head for a missing id). With "off" (the advisor's rule, notes/advisor_review_2026-12-01.md
        section 4) the formula is not applied then."""
        R = self.n_replicates()
        w = list(self.replicate_shares) if self.replicate_shares else [1.0]
        s = sum(w)
        w = [x / s for x in w]
        if self.replicate_reads_before_dedup:
            nb = list(self.replicate_reads_before_dedup)
        else:
            nb = [self.reads_before_dedup * wu for wu in w] if R > 1 else [self.reads_before_dedup]
        if self.replicate_reads_after_dedup:
            na = list(self.replicate_reads_after_dedup)
        else:
            na = [self.reads_after_dedup * wu for wu in w] if R > 1 else [self.reads_after_dedup]
        m = list(self.replicate_pcr_factor) if self.replicate_pcr_factor else [self.pcr_factor] * R
        m = [PCR_FACTOR_MEDIAN if _isnan(x) else max(float(x), 1.0) for x in m]
        known = self.src("reads_before_dedup") != "assumed" and not any(_isnan(x) for x in nb)
        active = self.dedup_rule == "se" and (known or when_unknown == "lower_bound")
        nd, fc = [], []
        for u in range(R):
            if known:
                ndu = nb[u] / m[u]
                fcu = 1.0 if _isnan(na[u]) else min(max(na[u] * m[u] / nb[u], 1e-3), 1.0)
            else:
                ndu, fcu = w[u] * self.T, 1.0
            nd.append(ndu / self.T)
            fc.append(fcu)
        return dict(active=bool(active), share=w, nd_per_tag=nd, f_c=fc, pcr_factor=m)

    # ---------------------------------------------------------------- TSV rows
    @classmethod
    def from_row(cls, row: dict) -> "TrackParams":
        """From a `measurements.tsv` row with the columns of COLUMNS (missing columns are unknown)."""
        def f(k):
            v = row.get(k, "")
            return NAN if v in ("", None, "NA", "nan") else float(v)

        def lst(k):
            v = row.get(k, "")
            return [] if v in ("", None, "NA") else [float(x) for x in str(v).split(",")]

        rule = row.get("dedup_rule") or ("none" if str(row.get("dedup", "1")) in ("0", "False", "false")
                                         else ("pe" if row.get("run_type") in ("pe", "paired-ended", "PE") else "se"))
        src = {k[:-len("_source")]: v for k, v in row.items() if k.endswith("_source") and v}
        return cls(track_id=row.get("measurement_id", row.get("track_id", "")), assay=row.get("assay", ""),
                   T=f("depth_reads"), read_length=f("read_length_aligned") if row.get("read_length_aligned")
                   else f("read_length"),
                   run_type="pe" if row.get("run_type") in ("pe", "paired-ended", "PE") else "se",
                   dedup_rule=rule, reads_used=row.get("reads_used") or "all",
                   reads_before_dedup=f("reads_before_dedup"), reads_after_dedup=f("reads_after_dedup"),
                   pcr_factor=f("pcr_factor") if row.get("pcr_factor") else
                   (1.0 / f("nrf") if not _isnan(f("nrf")) and f("nrf") > 0 else NAN),
                   mapq_threshold=f("mapq_threshold"), cap=f("cap"), cap_unit=row.get("cap_unit", ""),
                   frag_len=f("frag_len"), frag_len_method=row.get("frag_len_method", ""),
                   control_id=row.get("control_measurement_id", ""), control_depth_used=f("control_depth_used"),
                   control_read_length=f("control_read_length"),
                   sval_rule=row.get("sval_rule") or sval_rule_from_pipeline(row.get("pipeline", ""),
                                                                             row.get("pipeline_version", "")),
                   exact_depth=str(row.get("exact_depth", "")).lower() in ("1", "true", "yes"),
                   pipeline=row.get("pipeline", ""), pipeline_version=row.get("pipeline_version", ""),
                   genome_build=row.get("genome_build") or "GRCh38",
                   replicate_shares=lst("replicate_shares"),
                   replicate_reads_before_dedup=lst("replicate_reads_before_dedup"),
                   replicate_reads_after_dedup=lst("replicate_reads_after_dedup"),
                   replicate_pcr_factor=lst("replicate_pcr_factor"),
                   tn5_shift=str(row.get("tn5_shift", "")).lower() in ("1", "true", "yes"), source=src)

    def to_row(self) -> dict:
        def s(x):
            return "" if _isnan(x) else (repr(float(x)) if isinstance(x, float) else str(x))
        r = {"measurement_id": self.track_id, "assay": self.assay, "depth_reads": s(self.T),
             "run_type": self.run_type, "read_length": s(self.read_length), "read_length_aligned": s(self.read_length),
             "dedup": "0" if self.dedup_rule == "none" else "1", "dedup_rule": self.dedup_rule,
             "reads_used": self.reads_used, "reads_before_dedup": s(self.reads_before_dedup),
             "reads_after_dedup": s(self.reads_after_dedup), "pcr_factor": s(self.pcr_factor),
             "mapq_threshold": s(self.mapq_threshold), "cap": s(self.cap), "cap_unit": self.cap_unit,
             "frag_len": s(self.frag_len), "frag_len_method": self.frag_len_method,
             "control_measurement_id": self.control_id, "control_depth_used": s(self.control_depth_used),
             "control_read_length": s(self.control_read_length), "sval_rule": self.sval_rule,
             "exact_depth": "1" if self.exact_depth else "0", "pipeline": self.pipeline,
             "pipeline_version": self.pipeline_version, "genome_build": self.genome_build,
             "replicate_shares": ",".join(s(x) for x in self.replicate_shares),
             "replicate_reads_before_dedup": ",".join(s(x) for x in self.replicate_reads_before_dedup),
             "replicate_reads_after_dedup": ",".join(s(x) for x in self.replicate_reads_after_dedup),
             "replicate_pcr_factor": ",".join(s(x) for x in self.replicate_pcr_factor),
             "tn5_shift": "1" if self.tn5_shift else "0"}
        for k in SOURCED:
            r[k + "_source"] = self.src(k)
        return r


#: Fields that carry a `<field>_source` column (the formulas' inputs).
SOURCED = ("T", "read_length", "reads_before_dedup", "reads_after_dedup", "pcr_factor", "frag_len",
           "control_depth_used", "cap", "sval_rule")

#: The TSV columns: Mehdi's existing columns used by the rendering, then the new ones (notes/spec_params.md section 4).
COLUMNS = (
    # existing in eic_v1_2/measurements.tsv
    "measurement_id", "assay", "depth_reads", "run_type", "read_length", "dedup", "mapq_threshold", "pipeline",
    "pipeline_version", "frag_len", "nrf", "pbc1", "pbc2", "control_measurement_id", "unit", "bio_rep", "tech_rep",
    # new
    "source_files", "genome_build", "aligner", "reads_used", "read_length_aligned", "dedup_rule",
    "reads_before_dedup", "reads_after_dedup", "pcr_factor", "cap", "cap_unit", "frag_len_method",
    "control_depth_used", "control_read_length", "control_pooled", "sval_rule", "macs2_version", "exact_depth",
    "tn5_shift", "runs_merged", "replicate_shares", "replicate_reads_before_dedup", "replicate_reads_after_dedup",
    "replicate_pcr_factor",
) + tuple(k + "_source" for k in SOURCED)


def fill_defaults(p: TrackParams, assay_median_frag_len: dict | None = None,
                  assay_median_pcr: dict | None = None) -> TrackParams:
    """Section 3 of spec_params.md: replace unknown values by the fallbacks and mark them "assumed". Returns a copy.
    T and the read length are required (no fallback here: read T off the track's background first)."""
    q = TrackParams(**{f.name: getattr(p, f.name) for f in fields(p)})
    q.source = dict(p.source)
    if _isnan(q.T) or _isnan(q.read_length):
        raise ValueError(f"{q.track_id}: T and read_length are required")
    for k in SOURCED:
        if not _isnan(getattr(q, k)):
            q.source.setdefault(k, "recorded")
    if _isnan(q.pcr_factor):
        q.pcr_factor = (assay_median_pcr or {}).get(q.assay, PCR_FACTOR_MEDIAN)
        q.source["pcr_factor"] = "assumed"
    if _isnan(q.frag_len):
        q.frag_len = (assay_median_frag_len or {}).get(q.assay, TYPICAL_FRAG_LEN.get(q.assay, 200.0))
        q.source["frag_len"] = "assumed"
    if _isnan(q.reads_before_dedup) and not _isnan(q.reads_after_dedup):
        q.reads_before_dedup = q.reads_after_dedup * q.pcr_factor      # T / f with f = 1 / m
        q.source["reads_before_dedup"] = "assumed"
    return q


def typical_depths(tracks) -> dict:
    """assay -> median T over the given training tracks (`TrackParams`): the T_typ of `render.gate`. Tracks with an
    unknown T are skipped."""
    by: dict = {}
    for t in tracks:
        if not _isnan(t.T):
            by.setdefault(t.assay, []).append(float(t.T))
    return {a: float(statistics.median(v)) for a, v in by.items()}


__all__ = ["typical_depths", "TrackParams", "sval_rule_from_pipeline", "COLUMNS", "SOURCED", "SOURCES", "DEDUP_RULES", "RULE_CODE", "SVAL_RULES", "fill_defaults",
           "KAPPA_OFFSET_MMLIB", "KAPPA_OFFSET_MEHDI", "PCR_FACTOR_MEDIAN"]
