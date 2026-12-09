"""t412 synthetic-data generator (tools/t412/synthgen.py) on tiny chromosomes.

Checks: the rows load through miniCANDI's OnionDataset and give a valid contract batch; the
covariates encode with the real eic_v1_3_1 vocabulary (tests/data/eic_v1_3_1_covariates.json);
the blind setup appears in every assay class generated; the planted read-length / run-type
mappability effect is recoverable from two views of one synthetic track; merge and the Average.
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest
import torch

_ROOT = Path(__file__).resolve().parents[1]
for p in (_ROOT / "tools", _ROOT / "tools" / "t412", _ROOT / "src"):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

from minicandi import contract as C  # noqa: E402
from minicandi import dataset as D  # noqa: E402
from minicandi import synth  # noqa: E402
from minicandi.covariates import CovariateEncoder, load_covariates_json  # noqa: E402
import synthgen as G  # noqa: E402

COV = _ROOT / "tests" / "data" / "eic_v1_3_1_covariates.json"
CHROMS = {"chr21": 16000, "chr8": 10000}          # bins of 25 bp
#: small-genome scales so a few hundred kb hold genes, domains and compartments
PRIORS = {"annot": {"genes_per_mb": 40, "comp_scale_bp": 150000, "tad_len_median_bp": 60000,
                    "gene_len_median_bp": 8000, "enh_per_mb": 120},
          "setup": {"blind_view_frac": 1.0}, "_source": "test"}
ASSAYS = ["H3K4me3", "H3K27ac", "H3K27me3", "DNase-seq", "ATAC-seq", C.CONTROL]


def _genome(gdir: Path, seed: int = 0) -> None:
    """Random DNA with GC variation, CpG-rich islands, and one 3 kb segment copied 25 times per
    chromosome (low k-mer uniqueness); an N run at each chromosome start."""
    rng = np.random.default_rng(seed)
    gdir.mkdir(parents=True, exist_ok=True)
    with h5py.File(gdir / "dna.h5", "w") as fd, h5py.File(gdir / "mask.h5", "w") as fm:
        rep = rng.integers(0, 4, 3000).astype(np.uint8)
        for chrom, nb in CHROMS.items():
            n = nb * C.RES
            p_gc = np.repeat(np.clip(0.42 + 0.08 * rng.standard_normal(nb // 400 + 1), .3, .6),
                             400 * C.RES)[:n]
            is_gc = rng.random(n) < p_gc
            codes = np.where(is_gc, rng.integers(1, 3, n), rng.choice([0, 3], n)).astype(np.uint8)
            for s in rng.integers(0, n - 1000, nb // 200):            # CpG islands
                codes[s:s + 600] = rng.integers(1, 3, 600)
            for s in rng.choice(np.arange(5000, n - 4000, 4000), 25, replace=False):
                codes[s:s + 3000] = rep
            codes[:20 * C.RES] = 4
            fd.create_dataset(chrom, data=codes)
            m = np.ones(nb, np.uint8)
            m[:20] = 0
            fm.create_dataset(chrom, data=m)
    (gdir / "chrom_sizes.json").write_text(json.dumps({c: nb * C.RES for c, nb in
                                                       CHROMS.items()}))


@pytest.fixture(scope="module")
def gen(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("t412")
    _genome(tmp / "genome_src")
    pri = tmp / "priors.json"
    pri.write_text(json.dumps(PRIORS))
    td = G.generate(tmp / "syn", tmp / "genome_src", COV, priors=pri, n_cells=3, n_views=2,
                    assays=ASSAYS, arms=("depth0.50", "mapq0"), seed=1)
    return tmp, td


def _rows(td: Path) -> list:
    return list(csv.DictReader(open(td / "measurements.tsv", encoding="utf-8"), delimiter="\t"))


def test_rows_load_and_batch(gen):
    _, td = gen
    rows = _rows(td)
    assert rows and all(r["in_eic"] == "train" for r in rows)
    assert all(r["cell"].startswith("syn_c") and r["donor"].startswith("syn_d") for r in rows)
    ds = D.OnionDataset(td, "train", {"context_bins": 256, "batch_size": 4}, seed=0)
    b = ds.batch(4)
    C.validate_batch(b)
    assert int(b["y_avail"].sum()) > 0 and int(b["x_counts"].sum()) > 0
    kinds = set()
    for s in range(6):
        kinds |= set(D.OnionDataset(td, "train", {"context_bins": 256, "batch_size": 4},
                                    seed=s).batch(4)["y_kind"].unique().tolist())
    assert {C.KIND_IMPUTE, C.KIND_CORRECT, C.KIND_SAME} <= kinds


def test_halves_and_arms_consistent(gen):
    _, td = gen
    rows = {r["measurement_id"]: r for r in _rows(td)}
    for mid, r in list(rows.items())[:12]:
        p = Path(r["counts_path"][3:])
        with h5py.File(p) as f, h5py.File(p.parent / "pr1.h5") as f1, \
                h5py.File(p.parent / "pr2.h5") as f2:
            for c in CHROMS:
                assert np.array_equal(f[c][:], f1[c][:].astype(np.int64) + f2[c][:])
        if r["arm_knob"] == "depth":
            base = rows[r["reads_subset_of"]]
            assert float(r["depth_reads"]) < float(base["depth_reads"])
        if r["arm_knob"] == "mapq":
            base = rows[r["parent_measurement_id"]]
            with h5py.File(p) as f, h5py.File(Path(base["counts_path"][3:])) as fb:
                assert all((f[c][:] >= fb[c][:]).all() for c in CHROMS)


def test_covariates_real_vocab_and_blind_setup(gen):
    _, td = gen
    rows = _rows(td)
    assert (td / "covariates.json").read_bytes() == COV.read_bytes()
    enc = CovariateEncoder(load_covariates_json(COV))
    col = {c: i for i, c in enumerate(C.META_COLUMNS)}
    for r in rows:
        v = enc.meta(r)
        for c in ("pipeline_id", "pipeline_version_id", "lab_id", "platform_id"):
            assert v[col[c]] > 0, (c, r[c.replace("_id", "")])
        if r["antibody"]:
            assert v[col["antibody_id"]] > 0
        assert v[col["donor_id"]] == 0                       # synthetic donors are unknown
    blind = {r["assay_class"] for r in rows if not r["arm_knob"]
             and (r["lab"], r["platform"], r["read_length"], r["run_type"])
             == (G.BLIND[r["assay_class"]][0], "OBI:0002049",
                 str(G.BLIND[r["assay_class"]][2]), "paired-ended")}
    assert blind == {C.assay_class(a) for a in ASSAYS}


def test_planted_read_length_effect_recoverable(gen):
    """Two views of one track (<= 36 bp SE vs the 100 bp PE blind setup): per read, the 100 bp PE
    view keeps more coverage inside long repeats (uniqueness < 0.3 over 1 kb) relative to unique
    bins. Planted mappability ratio there is about 5 (0.96 / 0.19); the test asks for > 2."""
    tmp, td = gen
    rows = [r for r in _rows(td) if not r["arm_knob"]]
    feats = G.genome_features(tmp / "genome_src", tmp / "syn" / "synthgen" / "features.h5", 24)
    found = 0
    for cell in sorted({r["cell"] for r in rows}):
        for a in ("H3K27me3", "H3K4me3", "H3K27ac", C.CONTROL):
            v = [r for r in rows if r["cell"] == cell and r["assay"] == a]
            se = [r for r in v if r["run_type"] == "single-ended" and int(r["read_length"]) <= 36]
            pe = [r for r in v if r["run_type"] == "paired-ended" and r["read_length"] == "100"]
            if not (se and pe):
                continue
            ratio = {}
            for name, r in (("se", se[0]), ("pe", pe[0])):
                with h5py.File(Path(r["counts_path"][3:])) as f:
                    low = sum(float(f[c][:][G.box_mean(feats[c].uniq, 41) < 0.3].sum())
                              for c in CHROMS)
                    high = sum(float(f[c][:][(feats[c].uniq > 0.97) & feats[c].valid].sum())
                               for c in CHROMS)
                ratio[name] = low / high
            print("ratio", cell, a, ratio)
            assert ratio["pe"] > 2.0 * ratio["se"], ratio
            found += 1
    assert found >= 2


def test_merge_and_average(gen, tmp_path):
    tmp, _ = gen
    real_td = synth.make_synthetic_tables(tmp_path / "real", chrom_bins=CHROMS)
    (real_td / "covariates.json").write_bytes(COV.read_bytes())
    syn_td = G.generate(tmp_path / "syn2", tmp_path / "real" / "genome", COV, priors=None,
                        n_cells=3, n_views=2, assays=["H3K4me3", "H3K27me3", C.CONTROL], seed=2)
    n_real = len({r["cell"] for r in _rows(real_td) if r["in_eic"] == "train"})
    out = G.merge(real_td, syn_td, tmp_path / "merged", mix="real_base_syn", syn_frac=0.25,
                  genome=tmp_path / "real" / "genome")
    info = json.loads((out / "build_info.json").read_text())
    k = round(0.25 * n_real / 0.75)
    assert info["train_cells_synthetic"] == k and info["train_cells_real"] == n_real
    rows = _rows(out)
    assert not [r for r in rows if r["in_eic"] == "train" and not r["cell"].startswith("syn")
                and r["arm_knob"]]
    assert (out / "covariates.json").read_bytes() == COV.read_bytes()
    ds = D.OnionDataset(out, "train", {"context_bins": 256, "batch_size": 4})
    C.validate_batch(ds.batch(4))
    only = G.merge(real_td, syn_td, tmp_path / "merged", mix="synthetic", name="synonly")
    assert {r["cell"][:4] for r in _rows(only)} == {"syn_"}
    avg = G.build_average(syn_td, tmp_path / "avg.h5", {"context_bins": 1})
    ds = D.OnionDataset(syn_td, "train", {"context_bins": 256, "batch_size": 2,
                                          "average_input": True, "average_h5": str(avg)})
    b = ds.batch(2)
    assert "avg" in b and float(b["avg"].sum()) > 0


def test_unmeasured_effects_are_per_view_and_priors_fix_a_lab(gen, tmp_path):
    """An unmeasured lab effect is drawn per view (no fabricated effect is tied to a real lab
    label); a priors key fixes it for every view of that lab."""
    tmp, td = gen
    st = list(csv.DictReader(open(tmp / "syn" / "synthgen" / "setups.tsv"), delimiter="\t"))
    snyder = [r for r in st if r["lab"] == G.SNYDER]
    assert len({r["gc_lin"] for r in snyder}) > 1 and not any(r["measured"] for r in st)
    P, unknown = G.load_priors(None)
    P[f"lab.{G.SNYDER}.snr"] = 1.7
    rng = np.random.default_rng(0)
    fx = [G.view_effects({"lab": G.SNYDER, "platform": "OBI:0002049", "kind": "blind"}, P, rng)
          for _ in range(40)]
    assert {f["snr"] for f in fx} == {1.7} and all(f["measured"] == "snr" for f in fx)
    assert len({f["gc_lin"] for f in fx}) == 40
    assert 10 < sum(f["antibody_unknown"] for f in fx) < 38      # prior 0.7 of blind views


def test_assays_and_views_are_not_exact_copies():
    """Two assays of one family in one cell, and two repeat views, differ by the planted smooth
    jitter (log sd 0.3 and 0.2), so one is not a noise-free function of the other."""
    rng = np.random.default_rng(3)
    P, _ = G.load_priors(None)
    j = np.log(np.stack([G._jitter(rng, 40000, P["signal.assay_jitter_sd"], P) for _ in range(4)]))
    assert abs(float(j.std()) - 0.3) < 0.05
    assert abs(float(np.corrcoef(j[0], j[1])[0, 1])) < 0.2
    assert float(np.corrcoef(j[0, :-20], j[0, 20:])[0, 1]) > 0.5     # smooth over 500 bp
    assert G._jitter(rng, 10, 0.0, P) == 1.0


def test_anchor_places_elements_at_the_training_average(gen, tmp_path):
    """With an Average h5, TSSs and heterochromatin follow the Average, not the CpG heuristic."""
    tmp, _ = gen
    feats = G.genome_features(tmp / "genome_src", tmp / "syn" / "synthgen" / "features.h5", 24)
    P, _ = G.load_priors(None)
    P.update({"annot.genes_per_mb": 40.0, "annot.enh_per_mb": 120.0})
    rng = np.random.default_rng(5)
    avg = tmp_path / "avg.h5"
    hot = {}
    with h5py.File(avg, "w") as f:
        for track in ("H3K4me3", "H3K27ac", "H3K9me3", "H3K36me3"):
            g = f.create_group(track)
            g.attrs["n_cells"] = 4
            for c, nb in CHROMS.items():
                x = np.full(nb, 0.4, np.float32)
                pos = rng.choice(np.arange(200, nb - 200), 12, replace=False)
                if track == "H3K9me3":
                    x[nb // 2: nb // 2 + 1500] = 8.0
                else:
                    for q in pos:
                        x[q - 4:q + 5] = 80.0
                hot[(track, c)] = pos
                g.create_dataset(c, data=x)
    anchor = G.load_anchor(avg, {c: ft.n for c, ft in feats.items()})
    for i, c in enumerate(CHROMS):
        an = G.build_annotation(feats[c], P, np.random.default_rng([9, i]), anchor[c])
        d = np.abs(an.g_tss[:, None] - hot[("H3K4me3", c)][None, :]).min(1)
        assert (d <= 12).mean() > 0.8, (c, d)
        de = np.abs(an.e_pos[:, None] - hot[("H3K27ac", c)][None, :]).min(1)
        assert (de <= 12).mean() > 0.6
        nb = feats[c].n
        inside = an.het_score[nb // 2 + 100: nb // 2 + 1400].mean()
        assert inside > an.het_score[feats[c].valid].mean() + 1.0
        free = G.build_annotation(feats[c], P, np.random.default_rng([9, i]))
        d0 = np.abs(free.g_tss[:, None] - hot[("H3K4me3", c)][None, :]).min(1)
        assert (d0 <= 12).mean() < 0.5


def test_biology_controls(gen, tmp_path):
    """`single`: one assay per cell (view contrasts only). `shifted`: the tables still load."""
    tmp, _ = gen
    for mode in ("single", "shifted"):
        td = G.generate(tmp_path / mode, tmp / "genome_src", COV, n_cells=3, n_views=2,
                        assays=["H3K4me3", "H3K27me3", C.CONTROL], seed=4, biology=mode)
        rows = _rows(td)
        per_cell = {c: {r["assay"] for r in rows if r["cell"] == c} for c in {r["cell"] for r in rows}}
        assert all(len(v) == (1 if mode == "single" else 3) for v in per_cell.values())
        ds = D.OnionDataset(td, "train", {"context_bins": 256, "batch_size": 4}, seed=0)
        b = ds.batch(4)
        C.validate_batch(b)
        if mode == "single":
            assert C.KIND_IMPUTE not in set(b["y_kind"][b["y_avail"] > 0].tolist())
    with pytest.raises(ValueError):
        G.generate(tmp_path / "bad", tmp / "genome_src", COV, n_cells=1, biology="nope")


# ------------------------------------------------------------------ measured priors and the gate

PRIORS_JSON = _ROOT / "cruxvault" / "results" / "t412" / "covstudy" / "priors.json"
TRACK_STATS = _ROOT / "cruxvault" / "results" / "t412" / "covstudy" / "track_stats.tsv"


def _features(gdir: Path, out: Path, feats: dict) -> Path:
    """A covstudy-style features h5 for the tiny genome: valid, gc225, and a mapproxy that rises
    in low k-mer uniqueness (the copied 3 kb segment), cut at the covstudy quantiles."""
    import covstudy as CS
    rng = np.random.default_rng(11)
    prox = {c: np.where(ft.valid, (1.0 - G.box_mean(ft.uniq, 9)) * 4.0, 0.0)
            + 0.5 * G.coarse_field(rng, ft.n, 200) for c, ft in feats.items()}
    allv = np.concatenate([prox[c][feats[c].valid] for c in feats])
    cuts = np.quantile(allv, CS.MAP_Q)
    with h5py.File(out, "w") as f:
        for c, ft in feats.items():
            f.create_dataset(f"valid/{c}", data=ft.valid.astype(np.uint8))
            f.create_dataset(f"gc225/{c}", data=G.box_mean(ft.gc, 9))
            f.create_dataset(f"mapproxy/{c}", data=prox[c].astype(np.float32))
        f["mapproxy"].attrs["cuts"] = cuts
    return out


@pytest.fixture(scope="module")
def mapped(gen, tmp_path_factory):
    import priors_map as PM
    tmp, _ = gen
    out = tmp_path_factory.mktemp("pm")
    m = PM.build(PRIORS_JSON, TRACK_STATS)
    m.update({f"annot.{k}": v for k, v in PRIORS["annot"].items()})
    (out / "mapped.json").write_text(json.dumps(m))
    feats = G.genome_features(tmp / "genome_src", out / "gf.h5", 24)
    fh = _features(tmp / "genome_src", out / "features.h5", feats)
    td = G.generate(out / "syn", tmp / "genome_src", COV, priors=out / "mapped.json",
                    n_cells=3, n_views=2, assays=ASSAYS, arms=("mapq0", "nodedup"), seed=3,
                    features=fh, counts_root="/solar/root/set")
    return out, td, fh


def test_priors_map_keys_are_known_and_measured():
    import priors_map as PM
    m = PM.build(PRIORS_JSON, TRACK_STATS)
    P, unknown = G.load_priors(None)
    assert not [k for k in m if not k.startswith("_") and k not in P
                and not k.startswith("lab.")], "keys the generator does not know"
    assert m["map.empirical"] == 1.0 and m["ext.empirical"] == 1.0
    assert abs(m["lab.snr_sd"] - 0.238) < 0.01                   # between-lab SD, COVSTUDY B
    P.update({k: v for k, v in m.items() if not k.startswith("_")})
    # histone 36 SE -> 100 PE through the measured model vs the measured sum of steps
    g = G.map_logmult(P, "narrow_histone", 100, True) - G.map_logmult(P, "narrow_histone", 36, False)
    tot = json.loads(PRIORS_JSON.read_text())["blind_setup_path"]["histone"]["total_mean"]
    assert np.max(np.abs(g - np.array(tot))) < 0.15
    # single-end read length matters much more than paired-end read length in the tail strata
    se = G.map_logmult(P, "narrow_histone", 76, False) - G.map_logmult(P, "narrow_histone", 36, False)
    pe = G.map_logmult(P, "narrow_histone", 76, True) - G.map_logmult(P, "narrow_histone", 36, True)
    assert se[5] > 0.8 and abs(pe[5]) < 0.15
    # the Snyder lab has no measured ChIP extension: it is drawn per view, never planted
    assert not [k for k in m if k.startswith(f"lab.{G.SNYDER}.")]
    assert m["ext.narrow_histone.median_bp"] < 250 and m["ext.tail_hi_bp"] >= 400


def test_empirical_mappability_and_paths(mapped):
    out, td, fh = mapped
    rows = _rows(td)
    assert all(r["counts_path"].startswith("h5:/solar/root/set/measurements/") for r in rows)
    pu = json.loads((out / "syn" / "synthgen" / "priors_used.json").read_text())
    assert pu["features"] and pu["unknown_keys_in_file"] == []
    st = list(csv.DictReader(open(out / "syn" / "synthgen" / "setups.tsv"), delimiter="\t"))
    chip = [r for r in st if r["assay"] in ("H3K4me3", "H3K27ac", "H3K27me3")]
    assert chip and all(80 <= float(r["ext_bp"]) <= 500 for r in chip)
    # the per-view map draws differ between views (domain randomization)
    assert len({r["map_z_se"] for r in st}) == len(st)
    # mapq0 adds reads in the low-mappability strata only, nodedup adds reads
    with h5py.File(fh) as f:
        cuts = f["mapproxy"].attrs["cuts"]
        cls = {c: np.searchsorted(cuts, f["mapproxy"][c][:], side="right") for c in CHROMS}
    by = {r["measurement_id"]: r for r in rows}
    root = out / "syn"
    for r in rows:
        if r["arm_knob"] != "mapq":
            continue
        b = by[r["parent_measurement_id"]]
        with h5py.File(root / "measurements" / r["measurement_id"] / "counts.h5") as fv, \
                h5py.File(root / "measurements" / b["measurement_id"] / "counts.h5") as fb:
            lo = sum(float(fv[c][:][cls[c] == 0].sum()) / max(float(fb[c][:][cls[c] == 0].sum()), 1)
                     for c in CHROMS) / len(CHROMS)
            hi = sum(float(fv[c][:][cls[c] >= 5].sum()) / max(float(fb[c][:][cls[c] >= 5].sum()), 1)
                     for c in CHROMS) / len(CHROMS)
        assert hi > 2 * lo, (r["measurement_id"], lo, hi)


def test_gate_runs_and_flags(mapped, tmp_path):
    import synth_gate as SG
    out, td, fh = mapped
    res = SG.run(td, fh, PRIORS_JSON, tmp_path / "gate.json", workers=1)
    assert res["n_tracks"] == 3 * len(ASSAYS)
    assert "H3K4me3" in res["per_assay"] and "top1pct_frac" in res["per_assay"]["H3K4me3"]
    for e in res["per_assay"]["H3K4me3"].values():
        if isinstance(e, dict):
            assert e["flag"] in ("pass", "warn", "report")
    assert res["cross_assay"]["n_pairs"] > 5
    assert any(g.startswith("all view pairs") for g in res["contrasts"])
    txt = SG.fmt_table(res)
    assert "cross-assay" in txt
    # one calibration round moves signal_frac toward the measured top-1 % share
    import priors_map as PM
    m = PM.build(PRIORS_JSON, TRACK_STATS, prev=out / "mapped.json", gate=tmp_path / "gate.json")
    assert m["_source"]["calibration_log"]


def test_regeneration_is_reproducible(gen, tmp_path):
    """Same priors, inputs and seed in another root (with --counts-root fixed) give the same
    decoded counts and the same tables: the Solar regeneration of a Fir-calibrated set."""
    tmp, _ = gen
    outs = []
    for k, w in (("a", 1), ("b", 2)):
        td = G.generate(tmp_path / k, tmp / "genome_src", COV, n_cells=2, n_views=2,
                        assays=["H3K4me3", "H3K27me3", C.CONTROL], seed=7, workers=w,
                        counts_root="/solar/x")
        outs.append((G.content_sums(tmp_path / k), (td / "measurements.tsv").read_bytes()))
    assert outs[0] == outs[1]
