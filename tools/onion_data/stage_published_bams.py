"""Stage ENCODE's own published alignments into a run dir, so the existing build runs unchanged.

t434: four accessibility experiments had only their single-end ablation arm built. Two of them
(ENCSR275ICP, ENCSR269SIA) were produced by the pipeline generation we run, so their published
alignments are fetched instead of rebuilt (D180, D196). This kit does the fetching. It writes NO
workflow code and changes no pipeline: it only puts files where the existing downstream looks.

How it plugs in. `fastq_dnase.py:756` skips the align step when the run dir holds `ALIGN_DONE`.
`align_views.py:1512-1521` then requires `ALIGN_DONE` and `arm.json`, and reads each replicate as
`{"path": rep<k>.filtered.bam, "unfiltered": rep<k>.unfiltered.bam}`. So after this script runs,
`build_row.sh` behaves normally: its align step is a no-op and its views step does the work.

WHY THE UNFILTERED FILE IS THE SOURCE OF RECORD (D180). `align_views.py` builds the base view AND
both counterfactual arms by re-running OUR filter on the unfiltered BAM with one setting changed.
The filtered file cannot produce the arms, because the arms need reads it has removed. We take the
filtered file anyway, as a CHECK: pass `ONION_VIEWS_ARGS=--check-refilter` and align_views
compares our regenerated filtered BAM against the portal's. That is the PI's
reproduce-the-published-track test applied at the alignment level, and it needs both files.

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
#: align_views.py:1536 falls back to BASE_MAPQ when arm.json has no mapq_threshold. The DNase
#: pipeline's own filter keeps everything above 0, so the base view's threshold is 0; the `mapq0`
#: arm is what varies it. Stated here because arm.json must carry it explicitly.
BASE_MAPQ = 0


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


def pick(rows, bio_rep, output_type, assembly, pipeline_version) -> dict:
    """The one released BAM of this replicate, output type and pipeline version. Refuses on 0 or
    2+, because a silent choice here would stage a different experiment under the same name."""
    hits = [r for r in rows
            if r["file_format"] == "bam"
            and r["output_type"] == output_type
            and r["assembly"] == assembly
            and r["bio_reps"] == bio_rep
            and r["status"] == "released"
            and r["pipeline_version"] == pipeline_version]
    if len(hits) != 1:
        die(f"bio_rep {bio_rep} {output_type} {assembly} {pipeline_version}: expected 1 released "
            f"file, found {len(hits)}: {[h['file'] for h in hits]}. Staging stopped; nothing was "
            f"written. Check the catalog before you relax any of these filters.")
    return hits[0]


def replicate_facts(rows, bio_rep, mixed_rule="refuse") -> dict:
    """Run type, read length and platform of a replicate, taken from its FASTQ rows. arm.json
    records these and align_views.py passes them into every provenance.json."""
    fq = [r for r in rows if r["file_format"] == "fastq" and r["bio_reps"] == bio_rep]
    if not fq:
        die(f"bio_rep {bio_rep}: no FASTQ rows, so run type and read length cannot be recorded")
    run_types = sorted({r["run_type"] for r in fq if r["run_type"]})
    lengths = sorted({int(r["read_length"]) for r in fq if r["read_length"]})
    if len(run_types) != 1 and mixed_rule == "single-end":
        log(f"bio_rep {bio_rep}: mixed run types {run_types}; applying the kit's "
            f"rule, the whole unit is recorded single-end. VERIFY against the BAM.")
        return {"run_type": "single-ended", "read_length": min(lengths) if lengths else 0,
                "read_lengths": lengths, "mixed": True,
                "platforms": sorted({r["platform"] for r in fq if r["platform"]})}
    if len(run_types) != 1:
        # fastq_uniform.py:331-341 and MIXED_RUN_TYPE_NOTE: ENCODE4 aligned such a replicate
        # single-end from mate 1, and the whole unit then goes single-end. That rule is about
        # what OUR pipeline does to FASTQs. Here we are taking ENCODE's finished BAM, so the
        # rule is a prediction about that BAM, not a setting we apply. It must be confirmed
        # against the fetched file's own paired flags before the measurement is trusted.
        die(f"bio_rep {bio_rep}: mixed run types {run_types}. The kit's rule "
            f"(fastq_uniform.MIXED_RUN_TYPE_NOTE) says such a replicate is single-end from "
            f"mate 1 and turns the whole unit single-end, but that rule describes our own "
            f"alignment, not ENCODE's. Pass --mixed-run-types single-end to apply it, and then "
            f"CHECK it against the fetched BAM (`samtools view -c -f 1`) before trusting the "
            f"measurement. Staging stopped; nothing was written.")
    return {"run_type": run_types[0],
            "read_length": min(lengths) if lengths else 0,
            "read_lengths": lengths,
            "platforms": sorted({r["platform"] for r in fq if r["platform"]})}


def plan(rows, assembly, pipeline_version, mixed_rule="refuse") -> list[dict]:
    """One entry per biological replicate, in replicate-number order; rep<k> is the k-th."""
    bios = sorted({r["bio_reps"] for r in rows
                   if r["file_format"] == "bam" and r["assembly"] == assembly
                   and r["pipeline_version"] == pipeline_version and r["status"] == "released"},
                  key=lambda b: int(b))
    if not bios:
        die(f"no released {assembly} BAMs at pipeline version {pipeline_version}")
    out = []
    for k, bio in enumerate(bios, start=1):
        unf = pick(rows, bio, UNFILTERED, assembly, pipeline_version)
        fil = pick(rows, bio, FILTERED, assembly, pipeline_version)
        out.append({"rep": k, "bio_rep": int(bio), "unfiltered": unf, "filtered": fil,
                    **replicate_facts(rows, bio, mixed_rule)})
    if any(r.get("mixed") for r in out):          # fastq_uniform.py:337-341: the unit follows
        for r in out:
            r["run_type"] = "single-ended"
    return out


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--build-list", required=True)
    p.add_argument("--row", required=True)
    p.add_argument("--work", default=WORK)
    p.add_argument("--catalog", default=CATALOG)
    p.add_argument("--assembly", default=ASSEMBLY)
    p.add_argument("--pipeline-version", default=PIPELINE_VERSION)
    p.add_argument("--dry-run", action="store_true", help="print the plan; download nothing")
    p.add_argument("--force", action="store_true", help="restage over an existing ALIGN_DONE")
    p.add_argument("--mixed-run-types", choices=("refuse", "single-end"), default="refuse",
                   help="a replicate mixing single-end and paired-end runs: refuse (default), or "
                        "apply the kit's rule and record the whole unit single-end")
    a = p.parse_args(argv)

    row = FU.get_row(FU.read_build_list(a.build_list), a.row)
    exp = row["experiment"]
    if row["arm"] != "base" or row["unit"] != "pooled":
        die(f"row {a.row} is {row['unit']}.{row['arm']}; this kit stages the pooled base row only")
    out = FU.arm_dir(a.work, row)
    if (out / "ALIGN_DONE").exists() and not a.force:
        log(f"{out}/ALIGN_DONE exists; nothing to do (use --force to restage)")
        return 0

    reps = plan(read_catalog(a.catalog, exp), a.assembly, a.pipeline_version,
            a.mixed_run_types)
    total = sum(int(r[k]["file_size"]) for r in reps for k in ("unfiltered", "filtered"))
    log(f"{exp} row {a.row}: {len(reps)} replicate(s), {total / 2**30:.1f} GiB into {out}")
    for r in reps:
        log(f"  rep{r['rep']} (bio_rep {r['bio_rep']}, {r['run_type']}, {r['read_length']} bp): "
            f"unfiltered {r['unfiltered']['file']} "
            f"{int(r['unfiltered']['file_size']) / 2**30:.2f} GiB, "
            f"filtered {r['filtered']['file']} "
            f"{int(r['filtered']['file_size']) / 2**30:.2f} GiB")
    if a.dry_run:
        log("dry run: downloaded nothing, wrote nothing")
        return 0

    out.mkdir(parents=True, exist_ok=True)
    items = []
    for r in reps:
        for kind in ("unfiltered", "filtered"):
            f = r[kind]
            items.append({"url": f["url"], "dest": str(out / f"rep{r['rep']}.{kind}.bam"),
                          "md5": f["md5"], "bytes": int(f["file_size"])})
    t0 = time.time()
    stats = FU.fetch_many(items)
    log(f"fetched: {json.dumps(stats)}")

    # arm.json: exactly the keys align_views.py:1514-1535 and run_notes() read, plus a `source`
    # block naming every portal file, so provenance.json can be traced back to an accession.
    run_types = sorted({r["run_type"] for r in reps})
    armj = {
        "arm": "base",
        "products": [f"rep{r['rep']}" for r in reps],
        "reps": [{"rep": r["rep"], "bio_rep": r["bio_rep"], "read_length": r["read_length"]}
                 for r in reps],
        "paired_end_per_rep": [r["run_type"] == "paired-ended" for r in reps],
        "run_type": run_types[0] if len(run_types) == 1 else "mixed",
        "mixed_run_types": (FU.MIXED_RUN_TYPE_NOTE + " [RECORDED FROM THE KIT'S RULE, NOT "
                            "MEASURED FROM ENCODE'S BAM: verify with samtools view -c -f 1]"
                            if any(r.get("mixed") for r in reps) else ""),
        "read_length": {f"rep{r['rep']}": r["read_length"] for r in reps},
        "platforms": sorted({p for r in reps for p in r["platforms"]}),
        "pipeline": PIPELINE_NAME,
        "pipeline_version": a.pipeline_version,
        "image_digest": "",
        "mapq_threshold": BASE_MAPQ,
        "source_kind": "published_alignment",
        "source": {f"rep{r['rep']}": {
            "bio_rep": r["bio_rep"],
            "unfiltered": {k: r["unfiltered"][k] for k in ("file", "md5", "file_size")},
            "filtered": {k: r["filtered"][k] for k in ("file", "md5", "file_size")},
            "assembly": a.assembly} for r in reps},
        "notes": ("ENCODE's own released alignments, fetched not rebuilt (D180/D196). Base and "
                  "both counterfactual arms are produced here by re-running our filter on the "
                  "unfiltered BAM. The filtered BAM is kept only as the reproduce-the-published-"
                  "track check (--check-refilter). No rep<k>.tagAlign.gz exists on this route, so "
                  "align_views' pipeline-tagAlign line-count cross-check is skipped."),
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
