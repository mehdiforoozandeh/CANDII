"""Epi4D input files: resolve every file of every measurement, pick the base source, draw the
10% sample, and sum the download in bytes (plan chunk C6; DESIGN.md section 5).

    PYTHONPATH=tools python -m epi4d inputs --catalogue configs/epi4d_v1 --cache <dir> \
        [--units <units.tsv>] [--results cruxvault/results/t405/inputs] [--offline]

Reads `measurements.tsv` and `assays.tsv` of the catalogue. Writes `inputs.tsv` and
`build_spec.tsv` into the catalogue, `bytes_summary.tsv` and `unresolved.tsv` into the results
folder, and `cache_sha256.tsv` (path, bytes, sha256 of every cached answer) into the cache.

Network: metadata only. ENCODE REST bulk searches (one per assay and object type) and the IHEC
EpiATLAS listing (readme tables, one md5 listing per experiment directory, one HTTP HEAD per
noseq.bam for its size). Every raw answer is kept under `--cache`; a second run reads the cache and
makes no request. `--offline` fails on a cache miss instead of fetching.

Rules (plan chunk C6):
1. base source (decision A8): `released_filtered` for ChIP-seq and ATAC-seq analyses titled
   ENCODE4 with a version in RELEASED_FILTERED_VERSIONS; `our_filter` for DNase-seq and every other
   version; `noseq_filter` for EpiATLAS.
2. files: the filtered BAM when the base source is `released_filtered`; the unfiltered BAM when the
   measurement is paired-end, accessibility, in the 10% sample, or `our_filter`; the `noseq.bam`
   for EpiATLAS.
3. the 10% sample: strata assay x source x run_type; per stratum the round-half-up(0.1 n) rows with
   the smallest ids.seed(measurement_id); then add (smallest seed first) or remove (largest seed
   first) over all strata until the total is round-half-up(0.1 N).
4. views = registry.views_for(row, sample10) with run_type resolved from the files, and (ENCODE)
   an unknown read length resolved from the files' mapped_read_length (decision A44);
   pe2se_source `unfiltered` for ENCODE paired-end, `filtered` for EpiATLAS paired-end.
5. control: each ChIP-seq measurement gets a control_unit; a control outside the scope enters
   inputs.tsv with in_scope 0 and its filtered BAM (EpiATLAS: its ctl_noseq.bam) only.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

try:
    from . import ids as _ids
    from . import registry as _registry
    from .catalogue import TABLES, read_tsv
except ImportError:  # pragma: no cover - run as a script
    import ids as _ids  # type: ignore
    import registry as _registry  # type: ignore
    from catalogue import TABLES, read_tsv  # type: ignore

ENCODE = "https://www.encodeproject.org"
EPIATLAS = "https://ihec-epigenomes.org/epiatlas/index/base_data"
EPIATLAS_README = "https://ihec-epigenomes.org/epiatlas/index/readme"
UA = "generic-client"

# Decision A8: pipeline versions whose released filtered BAM reproduced exactly on the pilot.
RELEASED_FILTERED_VERSIONS = ("1.4.0", "1.5.1", "1.6.0", "1.6.1", "1.8.0", "1.8.1", "1.9.1")
RELEASED_FILTERED_PIPELINES = ("chip-seq-pipeline2", "atac-seq-pipeline")
# Aligner of each pipeline (the pipelines' own documentation): ENCODE ChIP-seq and DNase-seq use
# BWA, ENCODE ATAC-seq uses Bowtie2, the IHEC ChIP-seq container wraps ENCODE ChIP-seq v1.1.4.
ALIGNER = {"chip-seq-pipeline2": "bwa", "dnase-seq-pipeline": "bwa", "atac-seq-pipeline": "bowtie2",
           "ihec-chipseq-container": "bwa"}
ENCODE_ASSAYS = ("ChIP-seq", "Mint-ChIP-seq", "ATAC-seq", "DNase-seq")
CHIP_ASSAYS = ("ChIP-seq", "Mint-ChIP-seq")
FILTERED_TYPES = ("alignments", "redacted alignments")
UNFILTERED_TYPES = ("unfiltered alignments", "redacted unfiltered alignments")
BAM_FIELDS = ("accession", "md5sum", "file_size", "dataset", "output_type", "biological_replicates",
              "analyses.@id", "analyses.title", "analyses.status", "analyses.pipeline_version",
              "mapped_run_type", "mapped_read_length", "href", "date_created")
STOP_RULE_BYTES = 60 * 10**12  # 1.5 x the 40 TB bound of PLAN.md section 1 (decimal TB)
# inputs.tsv: the pinned columns plus ENCODE's filtered read count of the replicate's released
# filtered BAM, on the unfiltered rows of `our_filter` measurements (decision A38; else empty).
INPUT_COLUMNS = TABLES["inputs"] + ("encode_filtered_reads",)
UNRESOLVED_COLUMNS = ("measurement_id", "source", "assay", "in_build_spec", "reason")
SUMMARY_COLUMNS = ("source", "role", "in_scope", "n_files", "bytes", "tb")


class Unresolved(Exception):
    """A measurement whose files do not resolve; the message is the reason."""


def half_up(x: float) -> int:
    return int(x + 0.5)


# ------------------------------------------------------------------------------- the cache

class Cache:
    """Raw API answers on disk. `get` returns the cached bytes or fetches and stores them."""

    def __init__(self, root, offline: bool = False):
        self.root = Path(root)
        self.offline = offline
        self.root.mkdir(parents=True, exist_ok=True)
        self.heads_path = self.root / "ihec" / "heads.tsv"
        self._heads = None

    def _fetch(self, url: str, accept_json: bool) -> bytes:
        hdr = {"User-Agent": UA}
        if accept_json:
            hdr["Accept"] = "application/json"
        last = None
        for i in range(5):
            try:
                req = urllib.request.Request(url, headers=hdr)
                return urllib.request.urlopen(req, timeout=600).read()
            except urllib.error.HTTPError as e:
                if e.code == 404:
                    raise
                last = e
            except Exception as e:  # noqa: BLE001
                last = e
            time.sleep(2 + 5 * i)
        raise RuntimeError(f"fetch failed: {url}: {last}")

    def get(self, rel: str, url: str, accept_json: bool = False, missing_ok: bool = False):
        p = self.root / rel
        miss = p.with_name(p.name + ".404")
        if p.exists():
            return p.read_bytes()
        if miss.exists() and missing_ok:
            return None
        if self.offline:
            raise RuntimeError(f"cache miss in offline mode: {rel}")
        try:
            data = self._fetch(url, accept_json)
        except urllib.error.HTTPError as e:
            if e.code == 404 and missing_ok:
                miss.parent.mkdir(parents=True, exist_ok=True)
                miss.write_text(url + "\n")
                return None
            raise
        p.parent.mkdir(parents=True, exist_ok=True)
        tmp = p.with_name(p.name + ".part")
        tmp.write_bytes(data)
        tmp.replace(p)
        with open(self.root / "urls.tsv", "a") as fh:
            fh.write(f"{rel}\t{url}\n")
        return data

    def json(self, rel: str, url: str):
        return json.loads(self.get(rel, url, accept_json=True))

    def heads(self) -> dict:
        if self._heads is None:
            self._heads = {}
            if self.heads_path.exists():
                for line in self.heads_path.read_text().splitlines():
                    u, n = line.split("\t")
                    self._heads[u] = int(n)
        return self._heads

    def head_sizes(self, urls, workers: int = 8) -> dict:
        """Content-Length of each url by HTTP HEAD, cached in ihec/heads.tsv."""
        have = self.heads()
        todo = sorted(set(u for u in urls if u not in have))
        if todo and self.offline:
            raise RuntimeError(f"cache miss in offline mode: {len(todo)} HEAD sizes")

        def one(u):
            for i in range(5):
                try:
                    req = urllib.request.Request(u, method="HEAD", headers={"User-Agent": UA})
                    with urllib.request.urlopen(req, timeout=120) as r:
                        n = r.headers.get("Content-Length")
                        return u, int(n) if n is not None else -1
                except urllib.error.HTTPError as e:
                    if e.code == 404:
                        return u, -1
                except Exception:  # noqa: BLE001
                    pass
                time.sleep(2 + 5 * i)
            return u, None

        self.heads_path.parent.mkdir(parents=True, exist_ok=True)
        with ThreadPoolExecutor(workers) as ex, open(self.heads_path, "a") as fh:
            for u, n in ex.map(one, todo):
                if n is None:
                    continue  # transient failure: not cached, retried next run
                have[u] = n
                fh.write(f"{u}\t{n}\n")
        return {u: have.get(u) for u in urls}

    def sha256_list(self) -> list[tuple[str, int, str]]:
        out = []
        for p in sorted(self.root.rglob("*")):
            if p.is_file() and not p.name.endswith(".part"):
                out.append((p.relative_to(self.root).as_posix(), p.stat().st_size,
                            _ids.sha256_file(p)))
        return out


def search_url(params: list[tuple[str, str]], fields=()) -> str:
    q = list(params) + [("limit", "all"), ("format", "json")] + [("field", f) for f in fields]
    return f"{ENCODE}/search/?" + urllib.parse.urlencode(q)


# ------------------------------------------------------------------------------- ENCODE index

def _acc(x: str) -> str:
    return x.rstrip("/").split("/")[-1]


def _run_type(f: dict) -> str:
    return {"paired-ended": "PE", "single-ended": "SE"}.get(f.get("mapped_run_type") or "", "unknown")


def version_tuple(v: str) -> tuple:
    return tuple(int(x) for x in re.findall(r"\d+", v or ""))


class EncodeIndex:
    """ENCODE answers, indexed: BAMs by dataset, QC totals by file, signal-bigwig sources by
    (dataset, analysis), platforms and possible controls by dataset."""

    def __init__(self, bams, bigwigs=(), qc_chip=(), qc_flagstat=(), fastqs=(), experiments=()):
        self.bams = defaultdict(list)
        self.file_dataset = {}
        for f in bams:
            ds = _acc(f["dataset"])
            self.bams[ds].append(f)
            self.file_dataset[f["accession"]] = ds
        self.sig_sources = defaultdict(set)
        for f in bigwigs:
            ds = _acc(f["dataset"])
            for a in f.get("analyses") or []:
                for d in f.get("derived_from") or []:
                    self.sig_sources[(ds, a.get("@id"))].add(_acc(d))
        self.qc = {}
        self._qc_conflict = set()
        # the pipeline's own filtered-stage metric first, then samtools flagstat
        for kind, rows in (("chip", qc_chip), ("flagstat", qc_flagstat)):
            got = defaultdict(set)
            for q in rows:
                tot = q.get("total_reads", q.get("total"))
                if tot is None:
                    continue
                for of in q.get("quality_metric_of") or []:
                    got[_acc(of)].add(int(tot))
            for f, vals in got.items():
                if f in self.qc:
                    continue
                if len(vals) == 1:
                    self.qc[f] = vals.pop()
                else:
                    self._qc_conflict.add(f)
        self.platforms = defaultdict(set)
        for f in fastqs:
            p = (f.get("platform") or {}).get("term_name")
            if p:
                self.platforms[_acc(f["dataset"])].add(p)
        self.possible_controls = {}
        for e in experiments:
            self.possible_controls[e["accession"]] = sorted(
                _acc(c["accession"] if isinstance(c, dict) else c)
                for c in e.get("possible_controls") or [])

    @classmethod
    def fetch(cls, cache: Cache) -> "EncodeIndex":
        def graph(rel, params, fields):
            # ENCODE answers a search with no hits by HTTP 404
            b = cache.get(rel, search_url(params, fields), accept_json=True, missing_ok=True)
            return json.loads(b).get("@graph", []) if b is not None else []

        bams, bws, qc_chip, qc_fs, fq, ex = [], [], [], [], [], []
        for a in ENCODE_ASSAYS:
            tag = a.replace("-", "").lower()
            bams += graph(f"encode/bam_{tag}.json",
                          [("type", "File"), ("file_format", "bam"), ("assembly", "GRCh38"),
                           ("status", "released"), ("assay_term_name", a)], BAM_FIELDS)
            fq += graph(f"encode/fastq_{tag}.json",
                        [("type", "File"), ("file_format", "fastq"), ("assay_term_name", a)],
                        ("dataset", "platform.term_name"))
            qc_fs += graph(f"encode/qc_flagstat_{tag}.json",
                           [("type", "SamtoolsFlagstatsQualityMetric"), ("assay_term_name", a)],
                           ("quality_metric_of", "total"))
            ex += graph(f"encode/experiments_{tag}.json",
                        [("type", "Experiment"), ("assay_term_name", a)],
                        ("accession", "possible_controls.accession"))
        for a in CHIP_ASSAYS:
            tag = a.replace("-", "").lower()
            bws += graph(f"encode/bigwig_pval_{tag}.json",
                         [("type", "File"), ("file_format", "bigWig"), ("assembly", "GRCh38"),
                          ("status", "released"), ("output_type", "signal p-value"),
                          ("assay_term_name", a)], ("dataset", "analyses.@id", "derived_from"))
        qc_chip += graph("encode/qc_chip_filtered.json",
                         [("type", "ChipAlignmentQualityMetric"), ("processing_stage", "filtered")],
                         ("quality_metric_of", "total_reads"))
        qc_chip += graph("encode/qc_atac_filtered.json",
                         [("type", "AtacAlignmentQualityMetric"), ("processing_stage", "filtered")],
                         ("quality_metric_of", "total_reads"))
        return cls(bams, bws, qc_chip, qc_fs, fq, ex)


def rank_analyses(files: list[dict]) -> list[tuple[str, str]]:
    """The newest ENCODE uniform-pipeline analysis of a dataset with a GRCh38 filtered BAM (titles
    starting with ENCODE; `Lab custom` analyses are skipped): ENCODE4 first, then the
    highest pipeline version, released status, more biological replicates, the newest file.
    Returns [(analysis @id, title)], best first."""
    by = defaultdict(list)
    meta = {}
    for f in files:
        if f.get("output_type") not in FILTERED_TYPES:
            continue
        for a in f.get("analyses") or []:
            # ENCODE uniform-pipeline analyses only; a lab's own GRCh38 alignment is not used
            if a.get("@id") and (a.get("title") or "").startswith("ENCODE"):
                by[a["@id"]].append(f)
                meta[a["@id"]] = a
    def key(aid):
        a = meta[aid]
        t = a.get("title") or ""
        reps = {r for f in by[aid] for r in f.get("biological_replicates") or []}
        newest = max(f.get("date_created", "") for f in by[aid])
        return (t.startswith("ENCODE4"), version_tuple(a.get("pipeline_version") or ""),
                a.get("status") == "released", len(reps), newest, aid)

    return [(aid, meta[aid].get("title") or "") for aid in sorted(by, key=key, reverse=True)]


def choose_analysis(files: list[dict]):
    """The best of rank_analyses, or None."""
    r = rank_analyses(files)
    return r[0] if r else None


def _pick_per_rep(files, types):
    """One file per biological-replicate set: the first output type in `types` that exists,
    then the newest file."""
    out = {}
    for t in types:
        for f in files:
            if f.get("output_type") != t:
                continue
            k = tuple(sorted(f.get("biological_replicates") or []))
            if k in out and out[k]["output_type"] != t:
                continue
            if k not in out or f.get("date_created", "") > out[k].get("date_created", ""):
                out[k] = f
    return out


def pipeline_version_of(title: str) -> str:
    m = re.match(r"^ENCODE4 (v\S+) GRCh38$", title or "")
    return m.group(1) if m else (title or "unknown")


def base_source_for(source: str, pipeline: str, title: str) -> str:
    """Rule 1 (decision A8)."""
    if source == "EpiATLAS":
        return "noseq_filter"
    pv = pipeline_version_of(title)
    if (pipeline in RELEASED_FILTERED_PIPELINES and title.startswith("ENCODE4 ")
            and pv.lstrip("v") in RELEASED_FILTERED_VERSIONS):
        return "released_filtered"
    return "our_filter"


def resolve_encode_files(acc: str, idx: EncodeIndex, pipeline: str | None = None):
    """The chosen analysis of one ENCODE experiment and its filtered and unfiltered BAMs per
    replicate: (analysis @id, title, filtered by replicate, unfiltered by replicate, title of
    the skipped better-ranked analysis or ""). With `pipeline`, an analysis whose base source is
    `our_filter` but which lacks an unfiltered BAM for some replicate is skipped, and the next
    analysis in rank order is tried (analysis fallback). Raises Unresolved."""
    files = idx.bams.get(acc, [])
    if not files:
        raise Unresolved("no released GRCh38 BAM")
    ranked = rank_analyses(files)
    if not ranked:
        raise Unresolved("no ENCODE GRCh38 analysis with a released filtered BAM")
    first_reason = None
    for aid, title in ranked:
        inan = [f for f in files if any(a.get("@id") == aid for a in f.get("analyses") or [])]
        filt = _pick_per_rep(inan, FILTERED_TYPES)
        unf = _pick_per_rep(inan, UNFILTERED_TYPES)
        missing = sorted(k for k in filt if k not in unf)
        if pipeline and missing and base_source_for("ENCODE", pipeline, title) == "our_filter":
            first_reason = first_reason or (f"our_filter needs the unfiltered BAM; none released for "
                                            f"replicates {missing} of {title}")
            continue
        skipped = ranked[0][1] if aid != ranked[0][0] else ""
        return aid, title, filt, unf, skipped
    raise Unresolved(first_reason + f" (and no other ENCODE GRCh38 analysis has both)"
                     if len(ranked) > 1 else first_reason)


def _input_row(unit_id, in_scope, f, role, pv):
    url = ENCODE + f["href"]
    return {"unit_id": unit_id, "in_scope": in_scope, "file": url.rsplit("/", 1)[-1], "role": role,
            "url": url, "md5": f.get("md5sum", ""), "bytes": f.get("file_size", ""),
            "replicate": ",".join(str(r) for r in sorted(f.get("biological_replicates") or [])),
            "run_type": _run_type(f), "read_length": f.get("mapped_read_length") or "",
            "pipeline_version": pv}


def resolved_run_type(run_types, fallback: str) -> str:
    s = {r for r in run_types if r in ("SE", "PE")}
    if s == {"PE"}:
        return "PE"
    if s == {"SE"}:
        return "SE"
    if s == {"SE", "PE"}:
        return "mixed"
    return fallback


# ------------------------------------------------------------------------------- EpiATLAS index

def resolved_read_length(catalogue_value, file_values) -> str:
    """The read length the crop rule (decision A44) reads: the catalogue's value when it is a
    positive integer, else the shortest `mapped_read_length` of the measurement's files when every
    file has one, else `unknown`."""
    if _registry.read_length_int(catalogue_value) is not None:
        return str(catalogue_value)
    n = [_registry.read_length_int(v) for v in file_values]
    return str(min(n)) if n and None not in n else "unknown"


def parse_epiatlas_accession(acc: str):
    """`IHECRE00000001.4:<uuid>` -> (epirr, version, uuid)."""
    m = re.match(r"^(IHECRE\d+)\.(\d+):([0-9a-f-]+)$", acc)
    if not m:
        raise Unresolved(f"bad EpiATLAS accession {acc!r}")
    return m.group(1), m.group(2), m.group(3)


def parse_md5_listing(text: str) -> dict:
    out = {}
    for line in (text or "").splitlines():
        parts = line.split()
        if len(parts) == 2:
            out[parts[1]] = parts[0]
    return out


class EpiIndex:
    """EpiATLAS answers: experiment metadata by uuid, QC by uuid, Input matching by EpiRR, md5
    listings by (epirr, directory), sizes by url."""

    def __init__(self, experiments, qc, control_matching, listings, sizes):
        self.exp = {r["uuid"]: r for r in experiments}
        self.qc = {r["uuid"]: r for r in qc}
        self.input_epirr = {r["EpiRR_ID_data"]: r["EpiRR_ID_Input_control_used"]
                            for r in control_matching}
        self.listings = listings  # (epirr, dir) -> {name: md5} or None when the listing is absent
        self.sizes = sizes  # url -> bytes (or -1 / None)
        self.by_ctl = defaultdict(list)
        for r in experiments:
            ctl = r.get("inputs_ctl") or ""
            if ctl and ctl != "nan" and "chipseq" in (r.get("software_version") or ""):
                self.by_ctl[ctl].append(r)

    @staticmethod
    def readme(cache: Cache, name: str) -> str:
        return cache.get(f"ihec/readme/{name}", f"{EPIATLAS_README}/{name}").decode()

    @classmethod
    def fetch(cls, cache: Cache, ms: list[dict]) -> "EpiIndex":
        exps = list(csv.DictReader(io.StringIO(cls.readme(cache, "EpiATLAS_experiment_metadata.csv"))))
        qc = list(csv.DictReader(io.StringIO(cls.readme(cache, "EpiATLAS_chipseq_qc_summary.csv"))))
        cm = list(csv.DictReader(io.StringIO(
            cls.readme(cache, "EpiATLAS_chipseq_data_control_matching.tsv")), delimiter="\t"))
        tmp = cls(exps, qc, cm, {}, {})
        dirs = set()
        for m in ms:
            if m["source"] != "EpiATLAS":
                continue
            if m["assay"] == "control":
                for epirr in tmp.control_epirrs(m["accession"]):
                    dirs.add((epirr, "Input"))
            else:
                try:
                    epirr, _, _ = parse_epiatlas_accession(m["accession"])
                except Unresolved:
                    continue
                dirs.add((epirr, m["assay"]))
                ctl_epirr = tmp.input_epirr.get(epirr, epirr)
                dirs.add((ctl_epirr, "Input"))

        def one(d):
            epirr, sub = d
            b = cache.get(f"ihec/md5/{epirr}.{sub}.md5", f"{EPIATLAS}/{epirr}/{sub}/{epirr}.{sub}.md5",
                          missing_ok=True)
            return d, (parse_md5_listing(b.decode()) if b is not None else None)

        with ThreadPoolExecutor(8) as ex:
            listings = dict(ex.map(one, sorted(dirs)))
        urls = []
        for (epirr, sub), lst in listings.items():
            for name in lst or {}:
                if name.endswith("noseq.bam"):
                    urls.append(f"{EPIATLAS}/{epirr}/{sub}/{name}")
        sizes = cache.head_sizes(urls)
        return cls(exps, qc, cm, listings, sizes)

    def control_epirrs(self, ctl_accession: str) -> list[str]:
        """EpiRRs whose Input directory may hold this control: the Input used by each ChIP-seq
        experiment that names this control (control matching table, else its own EpiRR)."""
        egars = ctl_accession.split(":", 1)[1] if ctl_accession.startswith("ctl:") else ctl_accession
        out = set()
        for r in self.by_ctl.get(egars, []):
            e = r["epirr_id_without_version"] or r["epirr_id"].split(".")[0]
            out.add(self.input_epirr.get(e, e))
        return sorted(out)


def _epi_row(unit_id, in_scope, url, name, md5, size, run_type, read_length, pv):
    return {"unit_id": unit_id, "in_scope": in_scope, "file": name, "role": "noseq", "url": url,
            "md5": md5, "bytes": size, "replicate": "1", "run_type": run_type,
            "read_length": read_length, "pipeline_version": pv}


def _size_ok(n) -> bool:
    return isinstance(n, int) and n > 0


def resolve_epiatlas_chip(m: dict, epi: EpiIndex) -> dict:
    epirr, ver, uuid = parse_epiatlas_accession(m["accession"])
    e = epi.exp.get(uuid)
    if e is None:
        raise Unresolved(f"uuid {uuid} not in EpiATLAS_experiment_metadata.csv")
    sw = e.get("software_version") or ""
    lst = epi.listings.get((epirr, m["assay"]))
    if lst is None:
        raise Unresolved(f"no md5 listing for {epirr}/{m['assay']}")
    name = f"ihec.chipseq.{sw}.{epirr}.{ver}.{uuid}.noseq.bam"
    if name not in lst:
        raise Unresolved(f"{name} not in the md5 listing")
    url = f"{EPIATLAS}/{epirr}/{m['assay']}/{name}"
    size = epi.sizes.get(url)
    if not _size_ok(size):
        raise Unresolved(f"no size from HEAD for {name}")
    q = epi.qc.get(uuid, {})
    ctl = e.get("inputs_ctl") or ""
    return {"pipeline_version": sw.split("container", 1)[-1] or sw,
            "files": [(url, name, lst[name], size)],
            "depth_reads": q.get("nodup_flagstat_qc:total") or "unknown",
            "centre": e.get("data_generating_centre") or m["lab"],
            "control_uid": f"EpiATLAS|ctl:{ctl}" if ctl and ctl != "nan" else ""}


def resolve_epiatlas_control(accession: str, epi: EpiIndex) -> dict:
    """The ctl_noseq.bam of an EpiATLAS control unit (uid `EpiATLAS|ctl:<EGAR;...>`)."""
    egars = accession.split(":", 1)[1] if accession.startswith("ctl:") else accession
    users = epi.by_ctl.get(egars, [])
    if not users:
        raise Unresolved(f"no ChIP-seq experiment names control {egars}")
    uuids = {r["uuid"] for r in users}
    cands = []
    for epirr in epi.control_epirrs(accession):
        lst = epi.listings.get((epirr, "Input"))
        for name, md5 in (lst or {}).items():
            if name.endswith(".ctl_noseq.bam"):
                cands.append((epirr, name, md5, name.split(".")[-3] in uuids))
    hit = [c for c in cands if c[3]] or (cands if len(cands) == 1 else [])
    if len(hit) != 1:
        raise Unresolved(f"control {egars}: {len(cands)} ctl_noseq.bam candidates, {len(hit)} by uuid")
    epirr, name, md5, _ = hit[0]
    url = f"{EPIATLAS}/{epirr}/Input/{name}"
    size = epi.sizes.get(url)
    if not _size_ok(size):
        raise Unresolved(f"no size from HEAD for {name}")
    depth = {epi.qc.get(u, {}).get("ctl_nodup_flagstat_qc:total") for u in uuids} - {None, ""}
    sw = users[0].get("software_version") or ""
    return {"pipeline_version": sw.split("container", 1)[-1] or sw,
            "files": [(url, name, md5, size)],
            "depth_reads": depth.pop() if len(depth) == 1 else "unknown",
            "centre": users[0].get("data_generating_centre") or ""}


# ------------------------------------------------------------------------------- the 10% sample

def draw_sample10(ms: list[dict], frac: float = 0.1) -> set:
    """Rule 3: stratified by assay x source x run_type, smallest seeds first."""
    strata = defaultdict(list)
    for m in ms:
        strata[(m["assay"], m["source"], m["run_type"])].append(m["measurement_id"])
    seed = {m["measurement_id"]: _ids.seed(m["measurement_id"]) for m in ms}
    chosen = set()
    for k, mids in strata.items():
        mids.sort(key=lambda x: (seed[x], x))
        chosen.update(mids[:half_up(frac * len(mids))])
    target = half_up(frac * len(ms))
    order = sorted(seed, key=lambda x: (seed[x], x))
    if len(chosen) < target:
        for x in order:
            if len(chosen) == target:
                break
            chosen.add(x)
    elif len(chosen) > target:
        for x in reversed(order):
            if len(chosen) == target:
                break
            chosen.discard(x)
    return chosen


# ------------------------------------------------------------------------------- the build

def _component_map(units_path):
    """uid -> component from the unit table (optional)."""
    out = {}
    if not units_path:
        return out
    with open(units_path, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            out[r["uid"]] = r["component"]
    return out


def build(ms: list[dict], assays: dict, enc: EncodeIndex | None, epi: EpiIndex | None,
          components: dict | None = None, sample: set | None = None):
    """(inputs rows, build_spec rows, unresolved rows, notes dict). `sample` overrides the drawn
    10% sample (tests)."""
    components = components or {}
    by_acc = {(m["source"], m["accession"]): m["measurement_id"] for m in ms}
    by_comp = {m["component"]: m["measurement_id"] for m in ms}
    sample = draw_sample10(ms) if sample is None else set(sample)
    inputs, spec, unresolved = [], [], []
    notes = Counter()
    out_of_scope = {}  # unit_id -> list of rows

    def control_mid(source, uid):
        acc = uid.split("|", 1)[1]
        if (source, acc) in by_acc:
            return by_acc[(source, acc)], True
        comp = components.get(uid)
        if comp and comp in by_comp:
            notes["control_via_component"] += 1
            return by_comp[comp], True
        return _ids.measurement_id(uid), False

    def add_oos_encode(acc, mid):
        if mid in out_of_scope:
            return out_of_scope[mid] is not None
        try:
            _, title, filt, _, _ = resolve_encode_files(acc, enc)
            pv = pipeline_version_of(title)
            out_of_scope[mid] = [_input_row(mid, "0", f, "filtered", pv) for f in filt.values()]
        except Unresolved as e:
            notes[f"oos_control_unresolved: {e}"] += 1
            out_of_scope[mid] = None
        return out_of_scope[mid] is not None

    def add_oos_epi(accession, mid):
        if mid in out_of_scope:
            return out_of_scope[mid] is not None
        try:
            r = resolve_epiatlas_control(accession, epi)
            out_of_scope[mid] = [_epi_row(mid, "0", u, n, md5, s, "unknown", "", r["pipeline_version"])
                                 for u, n, md5, s in r["files"]]
        except Unresolved as e:
            notes[f"oos_control_unresolved: {e}"] += 1
            out_of_scope[mid] = None
        return out_of_scope[mid] is not None

    for m in sorted(ms, key=lambda r: r["measurement_id"]):
        mid, src, assay = m["measurement_id"], m["source"], m["assay"]
        a = assays[assay]
        cls = a["assay_class"]
        s10 = mid in sample
        partial = []
        try:
            if src == "ENCODE":
                rows, row = _encode_measurement(m, a, enc, s10, partial)
                if cls in _registry.CHIP_CLASSES:
                    row["control_unit"] = _encode_control(m, enc, row["_analysis"], control_mid,
                                                          add_oos_encode,
                                                          partial, notes)
            elif src == "EpiATLAS":
                rows, row = _epiatlas_measurement(m, a, epi, s10)
                if cls in _registry.CHIP_CLASSES:
                    cu = row.pop("_control_uid")
                    if not cu:
                        partial.append("control: no inputs_ctl in the metadata")
                        row["control_unit"] = ""
                    else:
                        cmid, ins = control_mid("EpiATLAS", cu)
                        if ins or add_oos_epi(cu.split("|", 1)[1], cmid):
                            row["control_unit"] = cmid
                        else:
                            partial.append("control: its ctl_noseq.bam does not resolve")
                            row["control_unit"] = ""
                else:
                    row.pop("_control_uid", None)
            else:
                raise Unresolved(f"unknown source {src!r}")
        except Unresolved as e:
            unresolved.append({"measurement_id": mid, "source": src, "assay": assay,
                               "in_build_spec": "0", "reason": str(e)})
            continue
        if cls in _registry.CHIP_CLASSES and not row.get("control_unit"):
            row["views"] = [v for v in row["views"] if not v.startswith("ctlmix")]
        row["views"] = ",".join(row["views"])
        row["sample10"] = "1" if s10 else "0"
        if partial:
            unresolved.append({"measurement_id": mid, "source": src, "assay": assay,
                               "in_build_spec": "1", "reason": "; ".join(partial)})
        inputs.extend(rows)
        spec.append(row)
    # an out-of-scope control is kept only when a measurement names it
    used = {r["control_unit"] for r in spec}
    for mid, rows in out_of_scope.items():
        if rows and mid in used:
            inputs.extend(rows)
    # a control_unit that is an unresolved in-scope measurement has no files: clear it
    units = {r["unit_id"] for r in inputs}
    partial_by = {r["measurement_id"]: r for r in unresolved if r["in_build_spec"] == "1"}
    m_by_id = {x["measurement_id"]: x for x in ms}
    for row in spec:
        cu = row["control_unit"]
        if cu and cu not in units:
            row["control_unit"] = ""
            row["views"] = ",".join(v for v in row["views"].split(",") if not v.startswith("ctlmix"))
            why = f"control: {cu} does not resolve"
            if row["measurement_id"] in partial_by:
                partial_by[row["measurement_id"]]["reason"] += "; " + why
            else:
                m = m_by_id[row["measurement_id"]]
                unresolved.append({"measurement_id": m["measurement_id"], "source": m["source"],
                                   "assay": m["assay"], "in_build_spec": "1", "reason": why})
    inputs.sort(key=lambda r: (r["unit_id"], r["file"]))
    spec.sort(key=lambda r: r["measurement_id"])
    unresolved.sort(key=lambda r: r["measurement_id"])
    notes["sample10"] = len(sample)
    return inputs, spec, unresolved, notes


def _encode_measurement(m, a, enc, s10, partial):
    mid = m["measurement_id"]
    pipeline = a["pipeline"]
    aid, title, filt, unf, skipped = resolve_encode_files(m["accession"], enc, pipeline)
    if skipped:
        partial.append(f"analysis fallback: {skipped} has no unfiltered BAM for our_filter; "
                       f"used {title}")
    pv = pipeline_version_of(title)
    base = base_source_for("ENCODE", pipeline, title)
    rt = resolved_run_type([_run_type(f) for f in filt.values()], m["run_type"])
    accessibility = a["assay_class"] == "accessibility"
    rows = []
    if base == "released_filtered":
        rows += [_input_row(mid, "1", f, "filtered", pv) for f in filt.values()]
    need_unf = base == "our_filter" or rt == "PE" or accessibility or s10
    views_row = dict(m, run_type=rt, read_length=resolved_read_length(
        m["read_length"], [f.get("mapped_read_length") for f in filt.values()]))
    views = _registry.views_for(views_row, s10)
    if need_unf:
        missing = sorted(k for k in filt if k not in unf)
        if missing:
            if base == "our_filter":
                raise Unresolved(f"our_filter needs the unfiltered BAM; none released for "
                                 f"replicates {missing} of {title}")
            drop = [v for v in views if v in ("pe2se", "nodedup", "mapq0")]
            views = [v for v in views if v not in drop]
            partial.append(f"no unfiltered BAM for replicates {missing}; views {drop} dropped")
        else:
            for k in sorted(unf):
                if k not in filt:
                    continue
                r = _input_row(mid, "1", unf[k], "unfiltered", pv)
                if base == "our_filter":  # decision A38: ENCODE's count for the filtered-count gate
                    n = enc.qc.get(filt[k]["accession"])
                    r["encode_filtered_reads"] = "" if n is None else str(n)
                rows.append(r)
    depth = [enc.qc.get(f["accession"]) for f in filt.values()]
    plat = sorted(enc.platforms.get(m["accession"], ()))
    row = {"measurement_id": mid, "pipeline": pipeline, "pipeline_version": pv, "base_source": base,
           "control_unit": "", "aligner": ALIGNER.get(pipeline, "unknown"), "centre": m["lab"],
           "platform": ";".join(plat) if plat else "unknown",
           "depth_reads": str(sum(depth)) if depth and None not in depth else "unknown",
           "sample10": "", "pe2se_source": "unfiltered" if "pe2se" in views else "",
           "views": views}
    row["_analysis"] = aid
    return rows, row


def _encode_control(m, enc, analysis, control_mid, add_oos, partial, notes):
    acc = m["accession"]
    aid = analysis  # the analysis chosen for the measurement
    srcs = enc.sig_sources.get((acc, aid), set())
    ctl = Counter(enc.file_dataset[f] for f in srcs if f in enc.file_dataset
                  and enc.file_dataset[f] != acc)
    how = "signal"
    if not ctl:
        ctl = Counter({c: 0 for c in enc.possible_controls.get(acc, [])})
        how = "possible_controls"
    if not ctl:
        partial.append("control: none in the signal sources or possible_controls")
        return ""
    cands = []
    for c, n in ctl.items():
        cmid, ins = control_mid("ENCODE", f"ENCODE|{c}")
        cands.append((not ins, -n, c, cmid, ins))
    cands.sort()
    if len(cands) > 1:
        notes[f"chip_with_several_controls ({how})"] += 1
    for _, _, c, cmid, ins in cands:
        if ins or add_oos(c, cmid):
            notes[f"control_from_{how}"] += 1
            return cmid
    partial.append(f"control: none of {[c[2] for c in cands]} resolves")
    return ""


def _epiatlas_measurement(m, a, epi, s10):
    mid = m["measurement_id"]
    if m["assay"] == "control":
        r = resolve_epiatlas_control(m["accession"], epi)
        r["control_uid"] = ""
    else:
        r = resolve_epiatlas_chip(m, epi)
    rt = m["run_type"]
    rows = [_epi_row(mid, "1", u, n, md5, s, rt, m["read_length"], r["pipeline_version"])
            for u, n, md5, s in r["files"]]
    views = _registry.views_for(m, s10)
    row = {"measurement_id": mid, "pipeline": "ihec-chipseq-container",
           "pipeline_version": r["pipeline_version"], "base_source": "noseq_filter",
           "control_unit": "", "aligner": ALIGNER["ihec-chipseq-container"],
           "centre": r["centre"] or m["lab"], "platform": "unknown",
           "depth_reads": str(r["depth_reads"]), "sample10": "",
           "pe2se_source": "filtered" if "pe2se" in views else "", "views": views,
           "_control_uid": r["control_uid"]}
    return rows, row


# ------------------------------------------------------------------------------- outputs

def bytes_summary(inputs: list[dict], source_of) -> list[dict]:
    agg = defaultdict(lambda: [0, 0])
    for r in inputs:
        k = (source_of(r), r["role"], r["in_scope"])
        agg[k][0] += 1
        agg[k][1] += int(r["bytes"])
    rows = [{"source": s, "role": ro, "in_scope": i, "n_files": n, "bytes": b,
             "tb": f"{b / 1e12:.3f}"} for (s, ro, i), (n, b) in sorted(agg.items())]
    n = sum(r["n_files"] for r in rows)
    b = sum(r["bytes"] for r in rows)
    rows.append({"source": "total", "role": "all", "in_scope": "all", "n_files": n, "bytes": b,
                 "tb": f"{b / 1e12:.3f}"})
    return rows


def write_tsv(path, columns, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(columns), delimiter="\t", lineterminator="\n",
                           extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c, "") for c in columns})
    return path


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="epi4d inputs", description=__doc__.split("\n\n")[0])
    ap.add_argument("--catalogue", required=True)
    ap.add_argument("--cache", required=True)
    ap.add_argument("--units", default="", help="unit table, for control components (optional)")
    ap.add_argument("--results", default="cruxvault/results/t405/inputs")
    ap.add_argument("--offline", action="store_true")
    a = ap.parse_args(argv)
    cat = Path(a.catalogue)
    _, ms = read_tsv(cat / "measurements.tsv")
    _, ar = read_tsv(cat / "assays.tsv")
    assays = {r["assay"]: r for r in ar}
    cache = Cache(a.cache, offline=a.offline)
    enc = EncodeIndex.fetch(cache) if any(m["source"] == "ENCODE" for m in ms) else None
    epi = EpiIndex.fetch(cache, ms) if any(m["source"] == "EpiATLAS" for m in ms) else None
    inputs, spec, unresolved, notes = build(ms, assays, enc, epi, _component_map(a.units))
    write_tsv(cat / "inputs.tsv", INPUT_COLUMNS, inputs)
    write_tsv(cat / "build_spec.tsv", TABLES["build_spec"], spec)
    res = Path(a.results)
    write_tsv(res / "unresolved.tsv", UNRESOLVED_COLUMNS, unresolved)
    src = {m["measurement_id"]: m["source"] for m in ms}

    def source_of(r):
        return src.get(r["unit_id"]) or r["unit_id"].split(".", 1)[0]

    summ = bytes_summary(inputs, source_of)
    write_tsv(res / "bytes_summary.tsv", SUMMARY_COLUMNS, summ)
    write_tsv(cache.root / "cache_sha256.tsv", ("path", "bytes", "sha256"),
              [{"path": p, "bytes": n, "sha256": h} for p, n, h in cache.sha256_list()
               if p != "cache_sha256.tsv"])
    total = summ[-1]["bytes"]
    for k, v in sorted(notes.items()):
        print(f"note {k}: {v}")
    print(f"measurements {len(ms)} build_spec {len(spec)} unresolved "
          f"{sum(r['in_build_spec'] == '0' for r in unresolved)} partial "
          f"{sum(r['in_build_spec'] == '1' for r in unresolved)} inputs {len(inputs)}")
    print(f"total_bytes {total} ({total / 1e12:.2f} TB); stop rule {STOP_RULE_BYTES / 1e12:.0f} TB: "
          f"{'ABOVE' if total > STOP_RULE_BYTES else 'below'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
