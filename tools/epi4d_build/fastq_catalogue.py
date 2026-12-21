"""One-measurement catalogue for the count of one FASTQ-route unit by the ENCODE route's code.

    python fastq_catalogue.py <fastq_units.tsv> <unit> <align meta txt> <assays.tsv> <views.tsv> <out dir>

Writes measurements.tsv, build_spec.tsv, inputs.tsv (and copies assays.tsv and views.tsv) so that
`python -m epi4d build <measurement_id> --catalogue <out dir> --stage all --gates` runs the assay's ENCODE
filter on our unfiltered BAM (base_source our_filter), bam2ta, the cross-correlation (ChIP-seq), and the count
of the base view with its two halves: the same steps as an ENCODE measurement. Prints the measurement id.
The measurement id is ids.measurement_id("ChIP-Atlas-FASTQ|<SRX>"), e.g. ChIP-Atlas-FASTQ.SRX123.pooled.
Cell, lab and donor fields are left empty: the aggregation step joins them from the build list.
"""
import csv
import shutil
import sys
from pathlib import Path


def tsv(path, cols, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main():
    units, unit, meta, assays, views, out = sys.argv[1:7]
    u = next(r for r in csv.DictReader(open(units), delimiter="\t") if r["unit"] == unit)
    kv = dict(line.rstrip("\n").split("=", 1) for line in open(meta) if "=" in line)
    ar = {r["assay"]: r for r in csv.DictReader(open(assays), delimiter="\t")}[u["assay"]]
    mid = f"ChIP-Atlas-FASTQ.{u['srx']}.pooled"
    rl = round(int(u["base_count"]) / int(u["read_count"]) / (2 if u["layout"] == "PE" else 1))
    o = Path(out)
    o.mkdir(parents=True, exist_ok=True)
    shutil.copy(assays, o / "assays.tsv")
    shutil.copy(views, o / "views.tsv")
    tsv(o / "measurements.tsv",
        ["measurement_id", "uid", "source", "accession", "cell_key", "assay", "assay_class", "lab", "project",
         "donor", "run_type", "read_length", "rl_bin", "component"],
        [{"measurement_id": mid, "uid": f"ChIP-Atlas-FASTQ|{u['srx']}", "source": "ChIP-Atlas-FASTQ",
          "accession": u["srx"], "cell_key": "", "assay": u["assay"], "assay_class": ar["assay_class"], "lab": "",
          "project": "ChIP-Atlas", "donor": "", "run_type": u["layout"], "read_length": rl, "rl_bin": "",
          "component": f"ChIP-Atlas|{u['srx']}"}])
    tsv(o / "build_spec.tsv",
        ["measurement_id", "pipeline", "pipeline_version", "base_source", "control_unit", "aligner", "centre",
         "platform", "depth_reads", "sample10", "pe2se_source", "views"],
        [{"measurement_id": mid, "pipeline": "epi4d-fastq", "pipeline_version": "fastp0.24.0+bowtie2-2.5.4",
          "base_source": "our_filter", "control_unit": "", "aligner": "bowtie2", "centre": "", "platform": "",
          "depth_reads": "", "sample10": "0", "pe2se_source": "", "views": "base"}])
    tsv(o / "inputs.tsv",
        ["unit_id", "in_scope", "file", "role", "url", "md5", "bytes", "replicate", "run_type", "read_length",
         "pipeline_version", "encode_filtered_reads"],
        [{"unit_id": mid, "in_scope": "1", "file": f"{unit}.raw.bam", "role": "unfiltered",
          "url": f"file:///scratch/mforooz/epi4d_build/fastq/bam/{unit}.raw.bam", "md5": kv["bam_md5"],
          "bytes": kv["bam_bytes"], "replicate": "1", "run_type": u["layout"], "read_length": rl,
          "pipeline_version": "fastp0.24.0+bowtie2-2.5.4", "encode_filtered_reads": ""}])
    print(mid)


if __name__ == "__main__":
    main()
