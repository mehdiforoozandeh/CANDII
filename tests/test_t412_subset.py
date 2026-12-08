"""tools/t412/subset.py on the synthetic tables: build, average, manifest and verify --smoke."""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np
import pytest

_ROOT = Path(__file__).resolve().parents[1]
if str(_ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(_ROOT / "tools"))

from minicandi import contract as C  # noqa: E402
from minicandi.dataset import build_average_h5, tables_sha256  # noqa: E402
from minicandi.synth import make_evalset, make_synthetic_tables  # noqa: E402
from t412 import subset as S  # noqa: E402

SOLAR = "/solar/t412/data"


def _edit_rows(path: Path, fn) -> None:
    with open(path, newline="", encoding="utf-8") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        cols, rows = rd.fieldnames, list(rd)
    for r in rows:
        fn(r)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


@pytest.fixture(scope="module")
def staged(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("t412")
    bins = {"chr1": 8192, "chr8": 4096, "chr21": 4096, "chr2": 1024}
    tdir = make_synthetic_tables(tmp / "src", chrom_bins=bins, n_cells=6)
    ctl = {}
    with open(tdir / "measurements.tsv", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["assay"] == C.CONTROL and not r["arm_knob"]:
                ctl[r["cell"]] = r["measurement_id"]

    def edit(r):
        # s0, s2, s3, s4 cite their control; s1's control loses its cell; s5's is uncited
        if r["assay"] != C.CONTROL and r["cell"] in ("s0", "s2", "s3", "s4"):
            r["control_measurement_id"] = ctl[r["cell"]]
        if r["assay"] == C.CONTROL and r["cell"] == "s1":
            r["cell"] = ""
    _edit_rows(tdir / "measurements.tsv", edit)

    ev_dir = tmp / "src" / "evaldir"
    ev = make_evalset(tdir, n_regions=6, region_bins=64, out=ev_dir / "evalset.json")
    spec = json.loads(ev.read_text())
    spec["region_bins"] = 64
    spec["tables_sha256"] = tables_sha256(tdir)
    ev.write_text(json.dumps(spec))
    (ev_dir / "evalset_sparse.json").write_text(json.dumps(spec))
    for f in ("scorable.tsv", "non_scorable_assays.tsv", "assignment.tsv"):
        (ev_dir / f).write_text("x\n1\n")
    avg = build_average_h5(tdir, tmp / "src" / "avg.h5", {"genome_dir": str(tmp / "src" / "genome")})

    rows = list(csv.DictReader(open(tdir / "measurements.tsv"), delimiter="\t"))
    by = {r["measurement_id"]: r for r in rows}
    truth = tmp / "src" / "truth_cache"
    idx = tmp / "src" / "tracks_sparse.tsv"
    with open(idx, "w") as fh:
        fh.write("board\ttrack\tscored\tobs_counts\taverage_h5\ttruth_cache\n")
        for t in spec["imputation_targets"]:
            r = by[t["target"]]
            for c in S.CHROMS:
                (truth / "truth" / r["eic_track"]).mkdir(parents=True, exist_ok=True)
                np.save(truth / "truth" / r["eic_track"] / f"{c}.npy", np.zeros(5, np.float32))
            fh.write(f"validation\t{r['eic_track']}\t1\t{r['counts_path'][3:]}\t{avg}\t{truth}\n")
    cov = tmp / "src" / "covariates.tsv"
    cov.write_text("track\tobserved_counts\nx\t" + rows[0]["counts_path"][3:] + "\n")
    code = tmp / "src" / "frozen"
    code.mkdir()
    (code / "a.py").write_text("x = 1\n")
    frag = tmp / "src" / "fraglen.tsv"
    frag.write_text("measurement_id\tfrag_len\n")

    out = tmp / "stage" / "subset"
    flags = ["--out", str(out), "--solar-root", SOLAR, "--workers", "2",
             "--tables", str(tdir), "--genome", str(tmp / "src" / "genome"), "--average", str(avg),
             "--fraglen", str(frag), "--eval-dir", str(ev_dir),
             "--assignment", str(ev_dir / "assignment.tsv"), "--index", str(idx),
             "--truth-cache", str(truth), "--cov-tsv", str(cov), "--frozen-code", str(code)]
    assert S.main(["build"] + flags) == 0
    assert S.main(["average"] + flags) == 0
    assert S.main(["manifest"] + flags) == 0
    return {"out": out, "flags": flags, "src_tables": tdir, "rows": rows}


def test_verify_and_smoke_pass(staged):
    assert S.main(["verify", "--smoke"] + staged["flags"]) == 0


def test_rows_controls_and_paths(staged):
    out, rows = staged["out"], staged["rows"]
    t = out / "tables" / S.NAME
    sub = list(csv.DictReader(open(t / "measurements.tsv"), delimiter="\t"))
    ids = {r["measurement_id"] for r in sub}
    assert not any(r["in_eic"] == "blind" for r in sub)
    blind = {r["measurement_id"] for r in rows if r["in_eic"] == "blind"}
    assert blind and not (blind & {p.name for p in (out / "measurements").iterdir()})
    dropped = list(csv.DictReader(open(t / "dropped_controls.tsv"), delimiter="\t"))
    reasons = {d["measurement_id"].split(".")[0]: d["reason"] for d in dropped}
    exp_s1 = next(r["experiment"] for r in rows if r["assay"] == C.CONTROL and not r["cell"])
    exp_s5 = next(r["experiment"] for r in rows if r["assay"] == C.CONTROL and r["cell"] == "s5")
    assert reasons == {exp_s1: "no_cell+uncited", exp_s5: "uncited"}
    assert not ids & {d["measurement_id"] for d in dropped}
    assert all(r["counts_path"] == f"h5:{SOLAR}/measurements/{r['measurement_id']}/counts.h5"
               for r in sub)
    assert (t / "covariates.json").read_bytes() == \
        (staged["src_tables"] / "covariates.json").read_bytes()
    for n in ("evalset.json", "evalset_sparse.json"):
        ev = json.loads((out / "eval" / S.NAME / n).read_text())
        assert ev["tables_sha256"] == tables_sha256(t)        # the dataset's own hash
        assert all(c in S.CHROMS for c, _ in ev["regions"])


def test_h5_subset_and_manifest(staged):
    import h5py
    out = staged["out"]
    m = next((out / "measurements").iterdir())
    with h5py.File(m / "pr1.h5", "r") as f:
        assert sorted(f) == sorted(S.CHROMS) and f["chr1"].dtype == np.uint32
    with h5py.File(out / "genome" / "dna.h5", "r") as f:
        assert sorted(f) == sorted(S.CHROMS)
    assert sorted(json.loads((out / "genome" / "chrom_sizes.json").read_text())) == \
        sorted(S.CHROMS)
    lines = (out / "SHA256SUMS").read_text().splitlines()
    files = {str(p.relative_to(out)) for p in out.rglob("*") if p.is_file()} - set(S.SUMS)
    assert {ln.split("  ", 1)[1] for ln in lines} == files
    rel, h = lines[0].split("  ", 1)[1], lines[0].split("  ", 1)[0]
    assert S.sha256_file(out / rel) == h
