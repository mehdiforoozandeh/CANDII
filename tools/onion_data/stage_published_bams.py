"""Stage ENCODE's own published alignments into a run dir, so the existing build runs unchanged.

t434: four accessibility experiments had only their single-end ablation arm built. Two of them
(ENCSR275ICP, ENCSR269SIA) were produced by the pipeline generation we run, so their published
alignments are fetched instead of rebuilt (D180, D196). This kit does the fetching. It writes NO
workflow code and changes no pipeline: it only puts files where the existing downstream looks.

How it plugs in. `fastq_dnase.py:756` skips the align step when the run dir holds `ALIGN_DONE`.
`align_views.py:1512-1521` then requires `ALIGN_DONE` and `arm.json`, and reads each replicate as
`{"path": rep<k>.filtered.bam, "unfiltered": rep<k>.unfiltered.bam}`. So after this script runs,
`build_row.sh` behaves normally: its align step is a no-op and its views step does the work.

WHICH FILE FEEDS WHICH MEASUREMENT. Read from align_views.py, 2026-12-20; this corrects D180,
which said every view comes from re-running our filter on the unfiltered BAM. That is false for
DNase whenever a filtered BAM is present:
  base            align_views.py:741-743 reads rep<k>.filtered.bam DIRECTLY, no re-filter.
  depth0.50/0.25/0.125  thinned from base, so also from rep<k>.filtered.bam.
  nodedup         align_views.py:814-818 reads rep<k>.filtered.bam with flag 0x400 kept.
  mapq0           align_views.py:820 re-runs OUR filter (dnase_filter_command, min_mapq 0) on
                  rep<k>.unfiltered.bam. The only view that reads the unfiltered file.
  signal          from the base halves, so from rep<k>.filtered.bam.
So on this route rep<k>.filtered.bam is ENCODE's published filtered alignment and is the source of
five of the six measurements; it is NOT merely a check. The unfiltered file is still required,
because without it align_views.py:805 skips BOTH nodedup and mapq0. Consequence for the arms:
base comes from ENCODE's filter at 3.0.0-alpha.2 and mapq0 from ours at v3.0.0, so base against
mapq0 differs by the mapq setting AND by any difference between the two filters.
`--check-refilter` measures exactly that second term: on this route it re-runs OUR base filter on
the unfiltered file and compares its line count with base, which is ENCODE's filtered file, so it
is a count-level test of our filter against ENCODE's published output.

RUN TYPE IS MEASURED, NEVER PREDICTED. The 2026-12-20 failure on ENCSR269SIA: the staging kit
first reached for `fastq_uniform.MIXED_RUN_TYPE_NOTE`, which is the CHIP/ATAC kit's rule, and
predicted a mixed replicate would be single-end. The measurement said otherwise in two ways --
replicate 1 held 382,472,984 paired records among 454,180,589, and replicate 2 was 100% paired.
The DNase kit never had that rule: `fastq_dnase.py:418-420` sets BOTH `pe_fastqs` and `se_fastqs`
on one replicate, `concatenate_trim_and_align_fastqs.wdl` aligns each and returns an ARRAY, and
`merge_mark_and_filter_bams.wdl` merges that array into one BAM. So a DNase replicate of mixed
run types is a case the pipeline already understands, and `fastq_dnase.arm_record` already
records it as `paired_end` plus the `se_fastqs` and `pe_pairs` counts. This kit now mirrors that
record exactly, and counts the fetched BAM to confirm it before writing anything.

`rep<k>.tagAlign.gz` is NOT produced here. `align_views.py:752` guards its use with
`Path(pta).is_file()`, so the pipeline-tagAlign line-count cross-check is skipped on this route.
That is the one check the fetch route gives up, and it is recorded rather than worked around.

Usage (stdlib only, runs on a login node or in a job):

    python3 tools/onion_data/stage_published_bams.py --build-list BL --row N --work W \
        [--catalog FILES.TSV] [--pipeline-version 3.0.0-alpha.2] [--assembly GRCh38] [--dry-run]

It refuses rather than guesses: a replicate without exactly one released unfiltered alignment and
one released filtered alignment at the requested pipeline version stops the run.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fastq_uniform as FU  # noqa: E402  (sibling, stdlib only: build list, fetch, md5)

CATALOG = "/project/def-maxwl/mforooz/ONION/catalog/encode/files.tsv"
WORK = "/scratch/mforooz/onion/work"
ASSEMBLY = "GRCh38"
PIPELINE_VERSION = "3.0.0-alpha.2"
PIPELINE_NAME = "DNase-seq pipeline"
UNFILTERED, FILTERED = "unfiltered alignments", "alignments"
#: fastq_dnase.MAPQ_THRESH and align_views.BASE_MAPQ["dnase"] are both 10. Read from the code,
#: not assumed: an earlier version of this file guessed 0 and was wrong.
MAPQ_THRESH = 10
#: The ChIP route (--pipeline chip): ENCODE's ChIP-seq pipeline is chip-seq-pipeline2, and its
#: base MAPQ threshold is align_views.BASE_MAPQ["chip"] = 30 (chip.wdl `mapq_thresh`).
CHIP_PIPELINE_NAME = "chip-seq-pipeline2"
CHIP_MAPQ_THRESH = 30


CHIP_NOTES = (
    "ENCODE's own released ChIP-seq alignments, fetched not rebuilt (t434). Per align_views.py: "
    "base and the three depth arms are built from rep<k>.filtered.bam, ENCODE's published "
    "filtered alignment; nodedup and mapq0 re-run OUR chip-seq-pipeline2 v2.2.2 filter on "
    "rep<k>.unfiltered.bam. So base against those two arms also carries any difference between "
    "ENCODE's filter at the recorded pipeline_version and ours. Run type and read length in `reps` "
    "were MEASURED from the fetched BAMs; `catalog_paired_end` keeps what the FASTQ metadata said. "
    "The control is the build list's control_experiment, unchanged. FRAGMENT LENGTH (PI ruling "
    "2026-12-20): ENCODE's published cross-correlation frag_len of each filtered alignment is in "
    "`published_frag_len_per_rep`, and their rounded mean (chip.wdl fraglen_mean) in "
    "`published_frag_len_pooled`; any count extension must read these, never our own xcor.")


def log(msg):
    print(f"[stage_published_bams] {msg}", flush=True)


def die(msg):
    raise SystemExit(f"[stage_published_bams] {msg}")


def read_catalog(path, experiment) -> list[dict]:
    """Every catalog row of one experiment. The catalog is the project's own copy of the ENCODE
    file table; it carries url, md5 and file_size, so no portal call is needed here."""
    with open(path, newline="") as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t") if r["experiment"] == experiment]
    if not rows:
        die(f"{experiment}: no rows in {path}")
    return rows


def pick(rows, bio_rep, output_type, assembly, pipeline_version, status="released") -> dict:
    """The one released BAM of this replicate, output type and pipeline version. Refuses on 0 or
    2+, because a silent choice here would stage a different experiment under the same name."""
    hits = [r for r in rows
            if r["file_format"] == "bam"
            and r["output_type"] == output_type
            and r["assembly"] == assembly
            and r["bio_reps"] == bio_rep
            and r["status"] == status
            and r["pipeline_version"] == pipeline_version]
    if len(hits) != 1:
        die(f"bio_rep {bio_rep} {output_type} {assembly} {pipeline_version!r}: expected 1 {status} "
            f"file, found {len(hits)}: {[h['file'] for h in hits]}. Staging stopped; nothing was "
            f"written. Check the catalog before you relax any of these filters.")
    return hits[0]


def replicate_facts(rows, bio_rep) -> dict:
    """What `fastq_dnase.arm_record` records for a replicate, derived the same way. A replicate
    may hold BOTH paired and single-end runs; that is not an error and needs no rule. Mirrors
    `fastq_dnase.py:418-420` and `:742`: a replicate with any paired run is paired_end."""
    fq = [r for r in rows if r["file_format"] == "fastq" and r["bio_reps"] == bio_rep]
    if not fq:
        die(f"bio_rep {bio_rep}: no FASTQ rows, so run type and read length cannot be recorded")
    pe_mates = [r for r in fq if r["run_type"] == "paired-ended"]
    se_files = [r for r in fq if r["run_type"] == "single-ended"]
    lengths = sorted({int(r["read_length"]) for r in fq if r["read_length"]})
    return {"paired_end": bool(pe_mates),
            "pe_pairs": len([r for r in pe_mates if r.get("paired_end") == "1"]),
            "se_fastqs": len(se_files),
            "read_length": min(lengths) if lengths else 0,
            "read_lengths": lengths,
            "platforms": sorted({r["platform"] for r in fq if r["platform"]})}


def count_bam(path) -> dict:
    """Records in a BAM, and how many carry flag 0x1 (read paired). This is the AUTHORITY on a
    fetched file's run type. Needs samtools on PATH."""
    out = {}
    for key, args in (("records_total", []), ("records_paired", ["-f", "1"])):
        p = subprocess.run(["samtools", "view", "-c", *args, str(path)],
                           capture_output=True, text=True)
        if p.returncode != 0:
            die(f"samtools view -c {' '.join(args)} {path} failed rc={p.returncode}: "
                f"{p.stderr.strip()[:300]}")
        out[key] = int(p.stdout.strip())
    out["records_unpaired"] = out["records_total"] - out["records_paired"]
    return out


def measured_read_length(path, n=200000) -> int:
    """The longest read among the first n records of a BAM. ENCODE4 ChIP may crop reads before
    alignment (ENCSR539TKY: 76 bp FASTQs, 36 bp mapped), so the FASTQ length is not the answer."""
    p = subprocess.run(f"samtools view {path} | head -n {n} | awk '{{print length($10)}}' "
                       f"| sort -n | tail -1", shell=True, capture_output=True, text=True)
    if p.returncode != 0 or not p.stdout.strip():
        die(f"cannot measure the read length of {path}: {p.stderr.strip()[:300]}")
    return int(p.stdout.strip())


def run_type_verdict(pipeline, catalog_pe, measured_pe) -> str | None:
    """None when the fetched BAM's run type is acceptable, else the reason to refuse.
    DNase: the BAM must match the catalog (fastq_dnase aligns every released run as sequenced).
    ChIP: a paired catalog with a single-end BAM is accepted and recorded, because ENCODE4 ChIP
    aligns a replicate single-end when its mates are cropped or archived (ENCSR539TKY rep2: mate 2
    archived; rep1: cropped to 36 bp). A single-end catalog with a paired BAM is never explained,
    so it refuses on both routes."""
    if measured_pe == catalog_pe:
        return None
    if pipeline == "chip" and catalog_pe and not measured_pe:
        return None
    return (f"the catalog implies paired_end={catalog_pe} but the BAM says {measured_pe}. The "
            f"fetched file is not what the metadata describes. Nothing was written; take this to "
            f"the PI.")


def published_qc(filtered_row) -> dict:
    """ENCODE's QC published WITH the filtered alignment (the catalog's copy of the portal's
    quality metrics). PI ruling 2026-12-20: every measurement uses the fragment length ENCODE
    published for the alignment its counts come from; for ChIP that is this cross-correlation
    `frag_len`. Empty strings stay empty: a missing value is never filled with an estimate here."""
    return {k: (filtered_row.get(k) or "").strip()
            for k in ("frag_len", "nsc", "rsc", "mapped_reads")} | {"file": filtered_row["file"]}


def pooled_frag_len(reps) -> int | None:
    """chip.wdl `fraglen_mean`: the rounded mean of the replicates' xcor fragment lengths. None
    when any replicate has no published value."""
    vals = [r["published_qc"]["frag_len"] for r in reps]
    if not vals or not all(vals):
        return None
    return int(round(sum(float(v) for v in vals) / len(vals)))


def plan(rows, assembly, pipeline_version, status="released") -> list[dict]:
    """One entry per biological replicate, in replicate-number order; rep<k> is the k-th."""
    bios = sorted({r["bio_reps"] for r in rows
                   if r["file_format"] == "bam" and r["assembly"] == assembly
                   and r["pipeline_version"] == pipeline_version and r["status"] == status},
                  key=lambda b: int(b))
    if not bios:
        die(f"no {status} {assembly} BAMs at pipeline version {pipeline_version!r}")
    out = []
    for k, bio in enumerate(bios, start=1):
        unf = pick(rows, bio, UNFILTERED, assembly, pipeline_version, status)
        fil = pick(rows, bio, FILTERED, assembly, pipeline_version, status)
        out.append({"rep": k, "bio_rep": int(bio), "unfiltered": unf, "filtered": fil,
                    "published_qc": published_qc(fil), **replicate_facts(rows, bio)})
    return out


def plan_explicit(rows, filtered, unfiltered, assembly) -> list[dict]:
    """One replicate from NAMED files, for a row whose catalog holds several pairs of the same
    pipeline (ENCSR191FOV: the filtered ENCFF730MFU has two unfiltered parents on different
    flowcells, ENCFF013QBP and ENCFF482VGY; diagnosis in the reproduction report, section 6).
    Every named file must be a GRCh38 BAM of this experiment, of the right output type, and of
    one biological replicate."""
    by = {r["file"]: r for r in rows}
    want = [(filtered, FILTERED)] + [(u, UNFILTERED) for u in unfiltered]
    for acc, ot in want:
        r = by.get(acc)
        if r is None or r["file_format"] != "bam" or r["assembly"] != assembly \
                or r["output_type"] != ot:
            die(f"{acc}: not a {assembly} '{ot}' BAM of this experiment in the catalog")
    bios = {by[a]["bio_reps"] for a, _ in want}
    if len(bios) != 1:
        die(f"named files span biological replicates {sorted(bios)}; one replicate only")
    bio = bios.pop()
    fil = by[filtered]
    return [{"rep": 1, "bio_rep": int(bio), "filtered": fil, "unfiltered": by[unfiltered[0]],
             "unfiltered_parts": [by[u] for u in unfiltered],
             "published_qc": published_qc(fil), **replicate_facts(rows, bio)}]


def sort_order(bam) -> str:
    h = subprocess.run(["samtools", "view", "-H", str(bam)], capture_output=True, text=True)
    hd = [l for l in h.stdout.splitlines() if l.startswith("@HD")]
    so = [f[3:] for f in (hd[0].split("\t") if hd else []) if f.startswith("SO:")]
    return so[0] if so else "unknown"


def name_sorted_unfiltered(parts, out_bam, nth=4) -> str:
    """Make `out_bam` the name-sorted unfiltered BAM that the DNase filter needs: stampipes
    filter_reads.py reads mates as consecutive records ("must be sorted by name"). The v3.0.0
    files are already SO:queryname. The 2018 ENCODE3 files are SO:coordinate (seen 2026-12-21 on
    ENCFF013QBP, ENCFF482VGY, ENCFF162YGR), so they are merged and name-sorted here
    (samtools sort -n, the same order the v3 pipeline's own name sort gives). Returns the command
    run, or "" when nothing needed doing."""
    orders = [sort_order(b) for b in parts]
    tmp = Path(str(out_bam) + ".tmp")
    if all(o == "queryname" for o in orders):
        if len(parts) == 1:
            return ""
        cmd = ["samtools", "merge", "-n", "-f", "-@", str(nth), str(tmp), *map(str, parts)]
        p = subprocess.run(cmd, capture_output=True, text=True)
        how = " ".join(cmd)
    else:
        src = " ".join(map(str, parts))
        how = (f"samtools merge -u -f -@ {nth} - {src} | samtools sort -n -@ {nth} -m 2G "
               f"-T {tmp}.sorttmp -o {tmp} -")
        p = subprocess.run(["bash", "-o", "pipefail", "-c", how], capture_output=True, text=True)
    if p.returncode != 0:
        die(f"name-sorting the unfiltered BAM failed rc={p.returncode}: {p.stderr.strip()[:300]}")
    tmp.rename(out_bam)
    log(f"{out_bam}: name-sorted from {len(parts)} part(s) with sort order(s) {orders}")
    return how


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--build-list", required=True)
    p.add_argument("--row", required=True)
    p.add_argument("--work", default=WORK)
    p.add_argument("--catalog", default=CATALOG)
    p.add_argument("--assembly", default=ASSEMBLY)
    p.add_argument("--pipeline-version", default=PIPELINE_VERSION)
    p.add_argument("--pipeline", choices=("dnase", "chip"), default="dnase",
                   help="dnase (default) or chip: the ChIP route writes chip-seq-pipeline2's "
                        "arm.json (MAPQ 30, the row's assay) and measures run type and read length "
                        "from the fetched BAM")
    p.add_argument("--file-status", default="released",
                   help="catalog status of the files to stage. 'archived' only by PI ruling: the "
                        "named experiment's own 2018 ENCODE3 alignments (D249, D250), whose "
                        "catalog pipeline_version is empty, so pass --pipeline-version ''")
    p.add_argument("--filtered-file", default=None, metavar="ENCFF",
                   help="one-replicate rows only: name the filtered alignment, with "
                        "--unfiltered-files, instead of picking by pipeline version")
    p.add_argument("--unfiltered-files", default=None, metavar="ENCFF[,ENCFF]",
                   help="its unfiltered parent(s); two or more are merged (samtools merge -n) "
                        "into rep1.unfiltered.bam")
    p.add_argument("--dry-run", action="store_true", help="print the plan; download nothing")
    p.add_argument("--force", action="store_true", help="restage over an existing ALIGN_DONE")
    p.add_argument("--substitute-experiment", default=None, metavar="ENCSRxxxxxx",
                   help="take the alignments from THIS experiment instead of the one the build "
                        "list names, and record the substitution in arm.json. Use only when the "
                        "named experiment is archived with no reusable alignment and the "
                        "substitute matches it on the PI's identity test, which is the DONOR.")
    p.add_argument("--substitution-reason", default="",
                   help="why the substitute is the same track: state the donor and biosample.")
    p.add_argument("--substitution-difference", default="",
                   help="what is KNOWN TO DIFFER: library, read length, depth.")
    a = p.parse_args(argv)

    row = FU.get_row(FU.read_build_list(a.build_list), a.row)
    exp = row["experiment"]
    if row["arm"] != "base" or row["unit"] != "pooled":
        die(f"row {a.row} is {row['unit']}.{row['arm']}; this kit stages the pooled base row only")
    out = FU.arm_dir(a.work, row)
    if (out / "ALIGN_DONE").exists() and not a.force:
        log(f"{out}/ALIGN_DONE exists; nothing to do (use --force to restage)")
        return 0

    src_exp = a.substitute_experiment or exp
    if a.substitute_experiment:
        if not (a.substitution_reason and a.substitution_difference):
            die("--substitute-experiment needs --substitution-reason and "
                "--substitution-difference. A substitution that does not say why it is the same "
                "track, and what differs, is not reviewable a year from now.")
        log(f"SUBSTITUTION: the build list names {exp}; taking alignments from {src_exp}")
    if bool(a.filtered_file) != bool(a.unfiltered_files):
        die("--filtered-file and --unfiltered-files go together")
    if a.filtered_file:
        reps = plan_explicit(read_catalog(a.catalog, src_exp), a.filtered_file,
                             a.unfiltered_files.split(","), a.assembly)
    else:
        reps = plan(read_catalog(a.catalog, src_exp), a.assembly, a.pipeline_version,
                    a.file_status)
    total = sum(int(r["filtered"]["file_size"]) + sum(int(u["file_size"]) for u in
                (r.get("unfiltered_parts") or [r["unfiltered"]])) for r in reps)
    log(f"{exp} row {a.row}: {len(reps)} replicate(s), {total / 2**30:.1f} GiB into {out}")
    for r in reps:
        log(f"  rep{r['rep']} (bio_rep {r['bio_rep']}, "
            f"{'paired-ended' if r['paired_end'] else 'single-ended'} by catalog, "
            f"{r['pe_pairs']} pe pair file(s), {r['se_fastqs']} se file(s), "
            f"{r['read_length']} bp): "
            f"unfiltered {'+'.join(u['file'] for u in (r.get('unfiltered_parts') or [r['unfiltered']]))} "
            f"{sum(int(u['file_size']) for u in (r.get('unfiltered_parts') or [r['unfiltered']])) / 2**30:.2f} GiB, "
            f"filtered {r['filtered']['file']} "
            f"{int(r['filtered']['file_size']) / 2**30:.2f} GiB, "
            f"published frag_len {r['published_qc']['frag_len'] or 'none'}")
    if a.dry_run:
        log("dry run: downloaded nothing, wrote nothing, removed nothing")
        return 0

    out.mkdir(parents=True, exist_ok=True)
    # THE REFUSAL PATH MUST BE REAL. From here on this run owns the run dir, so the previous
    # ALIGN_DONE and arm.json are removed NOW, before any check that can refuse. Otherwise a
    # --force run that stops at the contradiction check below would leave the STALE, wrong
    # record in place, and `fastq_dnase.py:756` would skip the align step and build from it.
    # A refusal must leave the directory unmistakably un-staged, never stale.
    for stale in ("ALIGN_DONE", "arm.json"):
        f = out / stale
        if f.exists():
            f.unlink()
            log(f"removed the previous {stale}; this run now owns {out}")

    items, merges = [], []
    for r in reps:
        f = r["filtered"]
        items.append({"url": f["url"], "dest": str(out / f"rep{r['rep']}.filtered.bam"),
                      "md5": f["md5"], "bytes": int(f["file_size"])})
        parts = r.get("unfiltered_parts") or [r["unfiltered"]]
        final = out / f"rep{r['rep']}.unfiltered.bam"
        if len(parts) == 1 and final.exists() and sort_order(final) == "queryname":
            items.append({"url": parts[0]["url"], "dest": str(final), "md5": parts[0]["md5"],
                          "bytes": int(parts[0]["file_size"])})
            r["unfiltered_prep"] = ""
            continue
        if len(parts) == 1 and final.exists():
            # staged before name-sorting existed: it IS the downloaded file, so keep it as part 1
            final.rename(out / f"rep{r['rep']}.unfiltered.part1.{parts[0]['file']}.bam")
        dests = [out / f"rep{r['rep']}.unfiltered.part{i}.{u['file']}.bam"
                 for i, u in enumerate(parts, 1)]
        items += [{"url": u["url"], "dest": str(d), "md5": u["md5"],
                   "bytes": int(u["file_size"])} for u, d in zip(parts, dests)]
        merges.append((r, dests, final))
    t0 = time.time()
    stats = FU.fetch_many(items)
    log(f"fetched: {json.dumps(stats)}")
    for r, dests, final in merges:
        if len(dests) == 1 and sort_order(dests[0]) == "queryname":
            dests[0].rename(final)              # already what the filter needs
            r["unfiltered_prep"] = ""
        else:
            r["unfiltered_prep"] = name_sorted_unfiltered(dests, final)

    # MEASURE before writing anything. The fetched BAM is the authority on its own run type;
    # the catalog only says what went in. A contradiction stops the run (2026-12-20, ENCSR269SIA).
    for r in reps:
        r["counts"] = count_bam(out / f"rep{r['rep']}.unfiltered.bam")
        measured_pe = r["counts"]["records_paired"] > 0
        r["catalog_paired_end"] = r["paired_end"]
        log(f"  rep{r['rep']}: {r['counts']['records_total']} records, "
            f"{r['counts']['records_paired']} paired, "
            f"{r['counts']['records_unpaired']} unpaired; "
            f"catalog says paired_end={r['paired_end']}, BAM says {measured_pe}")
        why = run_type_verdict(a.pipeline, r["paired_end"], measured_pe)
        if why:
            die(f"rep{r['rep']} (bio_rep {r['bio_rep']}, {r['counts']['records_paired']} paired "
                f"of {r['counts']['records_total']} records): {why}")
        if a.pipeline == "chip":     # the BAM is the authority on what the views will read
            r["paired_end"] = measured_pe
            r["read_length"] = measured_read_length(out / f"rep{r['rep']}.filtered.bam")
            log(f"  rep{r['rep']}: ChIP route, measured paired_end={measured_pe}, "
                f"read length {r['read_length']} bp")

    # arm.json in fastq_dnase.arm_record's form, key for key, so align_views cannot tell a
    # fetched replicate from a built one. A replicate holding BOTH paired and single-end runs is
    # ordinary here: the DNase pipeline aligns each and merges them into one BAM.
    pe = [r["paired_end"] for r in reps]
    chip = a.pipeline == "chip"
    armj = {
        "experiment": exp, "unit": row["unit"], "arm": "base", "layer": "uniform",
        "assay": row["assay"] if chip else "DNase-seq",
        "assay_class": row["assay_class"] if chip else "accessibility_dnase",
        "eic_track": row.get("eic_track", ""), "build_list_row": row["row"],
        "pipeline": CHIP_PIPELINE_NAME if chip else PIPELINE_NAME,
        "pipeline_version": a.pipeline_version,
        "pipeline_type": FU.pipeline_key(row)[1] if chip else "dnase",
        "image": "", "image_digest": "",
        "workflow": "none (published alignment fetched, not rebuilt)",
        "products": [f"rep{r['rep']}" for r in reps],
        "reps": [{"rep": r["rep"], "bio_rep": r["bio_rep"], "read_length": r["read_length"],
                  "paired_end": r["paired_end"], "se_fastqs": r["se_fastqs"],
                  "pe_pairs": r["pe_pairs"], "measured": r["counts"],
                  "catalog_paired_end": r["catalog_paired_end"],
                  "published_qc": r["published_qc"]} for r in reps],
        "published_frag_len_per_rep": [r["published_qc"]["frag_len"] for r in reps],
        "published_frag_len_pooled": pooled_frag_len(reps),
        "arm_knob": "", "arm_value": "", "paired_end_per_rep": pe, "crop_length": 0,
        "run_type": ("paired-ended" if all(pe) else "single-ended" if not any(pe) else "mixed"),
        "read_length": min(r["read_length"] for r in reps),
        "read_lengths_source": sorted({x for r in reps for x in r["read_lengths"]}),
        "platforms": sorted({x for r in reps for x in r["platforms"]}),
        "dedup": "on", "mapq_threshold": CHIP_MAPQ_THRESH if chip else MAPQ_THRESH,
        "mixed_run_types": "",
        "source_kind": ("published_alignment_substituted" if a.substitute_experiment
                        else "published_alignment"),
        "substitution": ({
            "challenge_accession": exp,
            "accession_used": src_exp,
            "why_the_same_track": a.substitution_reason,
            "known_differences": a.substitution_difference,
            "rule": ("Track identity normally follows the accession the challenge used. This row "
                     "breaks that rule deliberately, because the challenge's accession is "
                     "archived with no alignment from our pipeline generation. Anyone reading "
                     "this row must treat it as the substitute, not as the named accession."),
        } if a.substitute_experiment else None),
        "source": {f"rep{r['rep']}": {
            "bio_rep": r["bio_rep"],
            "unfiltered": ({k: r["unfiltered"][k] for k in ("file", "md5", "file_size")}
                           if len(r.get("unfiltered_parts") or [1]) == 1 else
                           {"merged_from": [{k: u[k] for k in ("file", "md5", "file_size")}
                                            for u in r["unfiltered_parts"]],
                            "merge": "merged and name-sorted, see unfiltered_prep"}),
            "unfiltered_prep": r.get("unfiltered_prep", ""),
            "filtered": {k: r["filtered"][k] for k in ("file", "md5", "file_size")},
            "encode_pipeline": r["filtered"].get("pipeline", ""),
            "file_status": a.file_status,
            "assembly": a.assembly} for r in reps},
        "notes": CHIP_NOTES if chip else ("ENCODE's own released alignments, fetched not rebuilt (D180/D196). Per "
                  "align_views.py: base, the three depth arms, nodedup and signal are built from "
                  "rep<k>.filtered.bam, which is ENCODE's published filtered alignment; only mapq0 "
                  "re-runs our filter, on rep<k>.unfiltered.bam. So base against mapq0 also carries "
                  "any difference between ENCODE's 3.0.0-alpha.2 filter and ours at v3.0.0; "
                  "--check-refilter measures that at the line-count level. No rep<k>.tagAlign.gz "
                  "exists on this route, so the pipeline-tagAlign cross-check is skipped. Every run "
                  "type in `reps` was MEASURED from the fetched BAM, not inferred."),
        "staged_by": "tools/onion_data/stage_published_bams.py",
        "slurm_job_id": os.environ.get("SLURM_JOB_ID"),
    }
    (out / "arm.json").write_text(json.dumps(armj, indent=1) + "\n")
    (out / "ALIGN_DONE").write_text(json.dumps({
        "experiment": exp, "row": row["row"], "route": "published_alignment",
        "cpu_hours": 0.0, "wall_hours": round((time.time() - t0) / 3600, 4),
        "bytes": total, "fetch": stats,
        "cpu_hours_source": "no alignment ran; the reads were never realigned here",
    }, indent=1) + "\n")
    log(f"wrote {out}/arm.json and {out}/ALIGN_DONE; build_row.sh will now skip align and "
        f"run views")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
