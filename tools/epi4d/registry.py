"""The Epi4D view registry: the 11 view recipes of DESIGN.md section 4, as data.

    python -m epi4d registry --out configs/epi4d_v1/views.tsv
    registry.views_for(m_row, sample10) -> list of view names (decision rows 3, 4, 5)

Columns of views.tsv: view, version, applies_to, needs, parameters, established_operation, gate.

- `applies_to`: `all`, `chip` (ChIP-seq, not control), `accessibility`, `sample10` (the stratified 10%
  sample), `PE` (paired-end run type) or `read_length>k` (the catalogue read length exceeds k bp;
  decision A44); a comma means "any of".
- `needs`: the inputs a view reads, from the vocabulary `base` (the measurement's base reads, made from
  its `base_source`), `unfiltered` (the unfiltered BAM), `noseq` (the EpiATLAS noseq.bam), `control`
  (the control unit's base reads) and `umap` (the Umap single-read track for k). A `|` means "one of"
  (ENCODE uses the unfiltered BAM, EpiATLAS the noseq.bam).
- `parameters`: `key=value` pairs joined by `; `. Every view has the halves pr1 and pr2 (foreman
  ruling 1, DESIGN.md section 1): `encode_task_spr.py` on the view's own tagAlign with the seed
  `ids.seed(view_id)`.
- `gate`: the checks that must pass for the view; `halves_sum` (pr1 + pr2 == view on every bin) holds
  for every view.

A new recipe, or a changed recipe, is a new row (a new version); an existing row is never edited
(DESIGN.md section 2).
"""
from __future__ import annotations

import argparse
import csv
import io
import sys
from pathlib import Path

COLUMNS = ("view", "version", "applies_to", "needs", "parameters", "established_operation", "gate")
VIEW_ORDER = ("base", "depth50", "depth25", "depth10", "ctlmix25", "ctlmix50", "nodedup", "mapq0",
              "crop36", "crop50", "pe2se")
HALVES = "halves=pr1,pr2; halves_method=encode_task_spr.py; halves_seed=ids.seed(view_id)"
CHIP_CLASSES = ("narrow_histone", "broad_histone", "TF")
ASSAY_CLASSES = CHIP_CLASSES + ("accessibility", "control")


# Nested depth ladder (foreman decision A25): each rung thins the rung above it, with its own
# view seed, so depth10 reads are a subset of depth25 reads, which are a subset of depth50 reads.
# (view, parent, fraction of the parent kept, fraction of base kept)
DEPTH_LADDER = (("depth50", "base", 0.5, 0.5), ("depth25", "depth50", 0.5, 0.25),
                ("depth10", "depth25", 0.4, 0.1))


def _depth(view, parent, frac, of_base):
    return dict(
        view=view, version=1, applies_to="all", needs="base",
        parameters=f"parent={parent}; fraction_of_parent={frac}; fraction_of_base={of_base}; "
                   f"nested=1 ({view} = {parent} thinned at {frac}); unit=fragment (PE: both mates "
                   f"of a fragment kept together); seed=ids.seed(view_id); {HALVES}",
        established_operation="ENCODE subsampling (choose_ctl) as in the pilot: nested Bernoulli "
                              "thinning, each rung drawn from the rung above",
        gate="halves_sum,nesting")


def _ctlmix(frac, pct):
    return dict(
        view=f"ctlmix{pct}", version=1, applies_to="chip", needs="base,control",
        parameters=f"fraction={frac}; replace a fraction of the ChIP reads with control reads at "
                   f"equal depth; synthetic=1; seed=ids.seed(view_id); {HALVES}",
        established_operation="antibody-efficiency proxy of the t112 testbed (labelled synthetic)",
        gate="halves_sum")


def _crop(k):
    return dict(
        view=f"crop{k}", version=1, applies_to=f"read_length>{k}", needs=f"base,umap",
        parameters=f"k={k}; umap_track=umap_k{k}; keep a read when its 5' k-mer is uniquely mappable "
                   f"(plus strand [start,start+k), minus strand [end-k,end)); PE: keep a fragment "
                   f"when both mates are kept; fraglen=xcor on the kept reads; {HALVES}",
        established_operation="Umap single-read mappability tracks (Karimzadeh et al. 2018) on GRCh38; "
                              "ENCODE xcor",
        gate="halves_sum,emulation")


RECIPES = (
    dict(view="base", version=1, applies_to="all", needs="base",
         parameters="released_filtered: encode_task_bam2ta.py on the released filtered BAM; "
                    "our_filter: the assay's ENCODE filter on the unfiltered BAM, then bam2ta; "
                    "noseq_filter: the assay's ENCODE filter on the EpiATLAS noseq.bam, then bam2ta; "
                    f"filter per assay: assays.tsv; {HALVES}",
         established_operation="chip-seq-pipeline2 v2.2.2 filter and bam2ta tasks; dnase-seq-pipeline "
                               "v3.0.0 filter settings for DNase-seq",
         gate="halves_sum,filtered_count,reproduction"),
    *(_depth(*d) for d in DEPTH_LADDER),
    _ctlmix(0.25, 25), _ctlmix(0.5, 50),
    dict(view="nodedup", version=1, applies_to="accessibility,sample10", needs="unfiltered|noseq",
         parameters=f"filter=the assay's ENCODE filter with --no-dup-removal; {HALVES}",
         established_operation="chip-seq-pipeline2 v2.2.2 encode_task_filter.py --no-dup-removal",
         gate="halves_sum"),
    dict(view="mapq0", version=1, applies_to="sample10", needs="unfiltered|noseq",
         parameters=f"filter=the assay's ENCODE filter with --mapq-thresh 0; ATAC-seq also "
                    f"--multimapping 0; {HALVES}",
         established_operation="chip-seq-pipeline2 v2.2.2 encode_task_filter.py --mapq-thresh 0",
         gate="halves_sum"),
    _crop(36), _crop(50),
    dict(view="pe2se", version=1, applies_to="PE", needs="unfiltered|noseq",
         parameters="unfiltered: both mates of the unfiltered PE BAM as independent SE reads; "
                    "filtered (EpiATLAS noseq.bam): read 1 only (samtools view -f 64), pair flags "
                    "cleared; then the SE ENCODE filter (MAPQ, -F 1804, no -f 2), SE Picard dedup, "
                    f"extension by the SE xcor fraglen; no realignment; {HALVES}",
         established_operation="chip-seq-pipeline2 v2.2.2 single-end filter and xcor; EIC single-end "
                               "reprocessing",
         gate="halves_sum,emulation"),
)


def recipes() -> list[dict]:
    """The recipes as views.tsv rows (all values strings), sorted by (view, version)."""
    rows = [{c: str(r[c]) for c in COLUMNS} for r in RECIPES]
    return sorted(rows, key=lambda r: (r["view"], int(r["version"])))


def to_tsv(rows) -> str:
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
    w.writeheader()
    for r in rows:
        if any("\t" in str(v) or "\n" in str(v) for v in r.values()):
            raise ValueError(f"tab or newline in a value of {r['view']}")
        w.writerow(r)
    return buf.getvalue()


def write(path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(to_tsv(recipes()))
    return path


CROP_K = {"crop36": 36, "crop50": 50}


def read_length_int(v) -> int | None:
    """A catalogue read length as a positive int, or None when it is unknown (empty, `unknown`,
    not an integer, or not positive)."""
    try:
        n = int(str(v).strip())
    except (TypeError, ValueError):
        return None
    return n if n > 0 else None


def crop_applies(read_length, k: int) -> bool:
    """Decision A44: crop k only when the read length exceeds k. An unknown read length keeps the
    crop; `reads.prepare` then skips it, with a recorded reason, when the base reads are not
    longer than k."""
    n = read_length_int(read_length)
    return n is None or n > k


def views_for(m_row: dict, sample10: bool) -> list[str]:
    """Views a measurement gets (decision rows 3, 4, 5; A44), in VIEW_ORDER.

    Every measurement: base, depth50, depth25, depth10; crop36 and crop50 when `read_length`
    exceeds 36 or 50 bp, or is unknown (decision A44). ChIP-seq (assay_class
    narrow_histone, broad_histone or TF): ctlmix25, ctlmix50. accessibility: nodedup. run_type PE:
    pe2se (`mixed` and `unknown` get none until the run type is resolved per file). sample10:
    nodedup and mapq0, on any assay class. An assay_class outside ASSAY_CLASSES raises ValueError.
    """
    cls = m_row.get("assay_class")
    if cls not in ASSAY_CLASSES:
        raise ValueError(f"unknown assay_class {cls!r} for {m_row.get('measurement_id', m_row)}")
    v = {"base", "depth50", "depth25", "depth10"}
    v |= {c for c, k in CROP_K.items() if crop_applies(m_row.get("read_length", ""), k)}
    if cls in CHIP_CLASSES:
        v |= {"ctlmix25", "ctlmix50"}
    if cls == "accessibility":
        v.add("nodedup")
    if m_row.get("run_type") == "PE":
        v.add("pe2se")
    if sample10:
        v |= {"nodedup", "mapq0"}
    return [x for x in VIEW_ORDER if x in v]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="epi4d registry", description="write views.tsv")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    p = write(a.out)
    print(f"views {len(RECIPES)} -> {p}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
