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


# ------------------------------------------------------------------ broad-mark activity domains

def _acf(x: np.ndarray, lag: int) -> float:
    y = np.log1p(x / max(float(x.mean()), 1e-9))
    y = y - y.mean()
    return float((y[:-lag] @ y[lag:]) / max(float(y @ y), 1e-12))


def test_domains_off_by_default_and_broaden_the_signal(gen, tmp_path):
    """With emission.<assay>.dom = 0 (default) no domain field is built; with it on, the H3K36me3
    and H3K27me3 counts gain long-range autocorrelation (lag 32 bins = 0.8 kb)."""
    tmp, _ = gen
    P0, _ = G.load_priors(None)
    assert G.domain_assays(P0) == []
    pri = {**PRIORS, "_source": "test"}
    pri_dom = json.loads(json.dumps(pri))
    pri_dom.update({f"emission.{a}.dom": 0.8 for a in ("H3K36me3", "H3K27me3")})
    pri_dom.update({f"dom.len_bins.{a}": 300.0 for a in ("H3K36me3", "H3K27me3")})
    pri_dom.update({f"signal_frac.{a}": 0.6 for a in ("H3K36me3", "H3K27me3")})
    pri_nod = {k: v for k, v in pri_dom.items() if not k.startswith("emission.")}
    acf = {}
    for tag, p in (("dom", pri_dom), ("nodom", pri_nod)):
        f = tmp_path / f"{tag}.json"
        f.write_text(json.dumps(p))
        td = G.generate(tmp_path / tag, tmp / "genome_src", COV, priors=f, n_cells=2, n_views=1,
                        assays=["H3K36me3", "H3K27me3", "H3K4me3", C.CONTROL], seed=5)
        for r in _rows(td):
            with h5py.File(r["counts_path"][3:]) as h:
                x = np.concatenate([h[c][:].astype(float) for c in CHROMS])
            acf.setdefault((tag, r["assay"]), []).append(_acf(x, 32))
    for a in ("H3K36me3", "H3K27me3"):
        assert np.mean(acf[("dom", a)]) > np.mean(acf[("nodom", a)]) + 0.05, (a, acf)


def test_domain_segments_and_field():
    P, _ = G.load_priors(None)
    P["dom.len_bins.H3K36me3"] = 500.0
    st = G.domain_segments(200000, P, "H3K36me3", np.random.default_rng(0))
    lens = np.diff(np.concatenate([st, [200000]]))
    assert st[0] == 0 and (lens[:-1] >= 40).all() and (lens <= 4000).all()
    assert 300 < np.median(lens[:-1]) < 800
    F = {"body3": np.zeros(200000, np.float32)}
    F["body3"][50000:90000] = 1.0
    valid = np.ones(200000, bool)
    P["dom.cov.H3K36me3"] = 0.1
    D = G.domain_field(F, st, "H3K36me3", valid, P, np.random.default_rng(1))
    assert abs(float(D.mean()) - 1.0) < 1e-3
    assert 0.07 < float((D > 0.05).mean()) < 0.2              # coverage near dom.cov
    assert D[55000:85000].mean() > 3 * D.mean()               # the driver's region is on


def test_domain_keys_fit_from_measured_acf():
    import priors_map as PM
    m = PM.build(PRIORS_JSON, TRACK_STATS)
    bio = json.loads(PRIORS_JSON.read_text())["biology"]["per_assay"]
    for a in PM.DOMAIN_ASSAYS:
        assert 40 <= m[f"dom.len_bins.{a}"] <= 4000
        assert m[f"dom.cov.{a}"] == bio[a]["domain_frac"]["median"]
        assert m[f"emission.{a}.dom"] == PM.DOM_W0
    # H3K36me3 decays more slowly than H3K4me1 in the measured curves (gene bodies vs enhancers)
    assert m["dom.len_bins.H3K36me3"] > 2 * m["dom.len_bins.H3K4me1"]


def test_calibration_moves_domain_weight_and_gc_term():
    import priors_map as PM
    gate = {"per_assay": {
        "H3K36me3": {"n_meas": 22, "acf_32": {"syn": 0.2, "meas": 0.4},
                     "gc_slope": {"syn": -1.0, "meas": 2.4}},
        "H3K27ac": {"n_meas": 21, "gc_slope": {"syn": 1.6, "meas": 3.9}},
        "H4K12ac": {"n_meas": 1, "gc_slope": {"syn": 1.5, "meas": 12.2}}}}
    P, log = PM.calibrate({"emission.H3K36me3.dom": 0.5}, gate)
    assert P["emission.H3K36me3.dom"] == pytest.approx(0.9)          # 0.5 + 2 x (0.4 - 0.2)
    P, log = PM.calibrate({"emission.H3K36me3.dom": 1.0}, gate)
    assert P["emission.H3K36me3.dom"] == pytest.approx(PM.DOM_W_MAX)  # 1.0 + 2 x 0.2, capped
    assert P["gc_lin.H3K36me3"] == pytest.approx(3.4)
    assert P["gc_lin.H3K27ac"] == pytest.approx(2.3)
    assert "gc_lin.H4K12ac" not in P                                 # one measured track
    assert "emission.H3K27ac.dom" not in P                           # domains off: untouched


def test_label_only_files_stay_byte_consistent():
    import priors_map as PM
    for s in ("anchored", "unanchored"):
        d = json.loads((_ROOT / "tools" / "t412" / f"priors_calibrated_{s}.json").read_text())
        lo = (_ROOT / "tools" / "t412" / f"priors_calibrated_{s}_labelonly.json").read_text()
        assert json.dumps(PM.label_only(d), indent=1) == lo
    d = {"emission.H3K36me3.dom": 2.0, "gc_lin.H3K27ac": 1.5, "view.snr_sd": 0.6,
         f"lab.{G.SNYDER}.snr": 1.2}
    lo = PM.label_only(d)
    assert lo["view.snr_sd"] == 0.0 and f"lab.{G.SNYDER}.snr" not in lo
    assert lo["emission.H3K36me3.dom"] == 2.0 and lo["gc_lin.H3K27ac"] == 1.5   # per cell/assay


# ------------------------------------------------------------------ held-out fold exclusion

FOLD = _ROOT / "tools" / "t412" / "pefold_exclude.txt"


def _fold_tables(tmp_path: Path) -> Path:
    """Fixture real tables in which two experiments carry fold ids: ENCSR987PNT (train) and
    ENCSR806XIU (validation); every view keeps the experiment column."""
    td = synth.make_synthetic_tables(tmp_path / "real", chrom_bins=CHROMS)
    (td / "covariates.json").write_bytes(COV.read_bytes())
    rows = _rows(td)
    ren = {"ENCSR000002": "ENCSR987PNT", "ENCSR000003": "ENCSR806XIU"}
    for r in rows:
        r["experiment"] = ren.get(r["experiment"], r["experiment"])
    G.write_tsv(td / "measurements.tsv", D.MEASUREMENT_COLUMNS, rows)
    return td


def test_exclusion_list_and_row_rule(tmp_path):
    ids = G.read_exclusions(FOLD)
    assert len(ids) == 15 and "ENCSR987PNT" in ids and "ENCSR536SZD" in ids
    empty = tmp_path / "e.txt"
    empty.write_text("# nothing\n\n")
    with pytest.raises(ValueError):
        G.read_exclusions(empty)
    assert G.row_excluded({"experiment": "ENCSR987PNT"}, ids)
    assert G.row_excluded({"experiment": "", "measurement_id": "ENCSR987PNT.br1.uniform.base"},
                          ids)
    assert G.row_excluded({"experiment": "X", "measurement_id": "X.a",
                           "parent_measurement_id": "ENCSR536SZD.pooled.uniform.base"}, ids)
    assert not G.row_excluded({"experiment": "ENCSR000001",
                               "measurement_id": "ENCSR000001.pooled.uniform.base"}, ids)


def test_merge_and_average_drop_the_fold(gen, tmp_path):
    tmp, _ = gen
    real_td = _fold_tables(tmp_path)
    syn_td = G.generate(tmp_path / "syn", tmp_path / "real" / "genome", COV, n_cells=2,
                        n_views=2, assays=["H3K4me3", C.CONTROL], seed=2)
    fold = {"ENCSR987PNT", "ENCSR806XIU"}
    n_fold = sum(r["experiment"] in fold for r in _rows(real_td))
    assert n_fold == 8
    for mix in ("real_base", "real_aug", "real_base_syn", "real_aug_syn"):
        out = G.merge(real_td, syn_td, tmp_path / "m", mix=mix, name=mix,
                      exclude_experiments=FOLD)
        rows = _rows(out)
        assert not [r for r in rows if r["experiment"] in fold], mix
        ids = {r["measurement_id"] for r in rows}
        pairs = list(csv.DictReader(open(out / "pairs.tsv"), delimiter="\t"))
        assert all(p["a"] in ids and p["b"] in ids for p in pairs)
        info = json.loads((out / "build_info.json").read_text())
        assert len(info["excluded_experiments"]) == 15
        assert sorted(set(info["excluded_experiments"]) - set(info["excluded_ids_not_found"])) \
            == sorted(fold)
        if mix == "real_aug":
            assert info["rows_excluded"] == n_fold
    keep = G.merge(real_td, syn_td, tmp_path / "m", mix="real_aug", name="all")
    assert len(_rows(keep)) == len(_rows(real_td))
    avg = G.build_average(real_td, tmp_path / "avg.h5", {"context_bins": 1},
                          exclude_experiments=FOLD)
    full = G.build_average(real_td, tmp_path / "avg_full.h5", {"context_bins": 1})
    with h5py.File(avg) as f, h5py.File(full) as g:
        summed = {m for k in f for m in f[k].attrs["measurement_ids"]}
        summed_full = {m for k in g for m in g[k].attrs["measurement_ids"]}
        assert len(f.attrs["exclude_experiments"]) == 15
    assert "ENCSR000002.pooled.uniform.base" in summed_full
    assert "ENCSR000002.pooled.uniform.base" not in summed
    assert summed == summed_full - {"ENCSR000002.pooled.uniform.base"}
    assert not (tmp_path / ".avg_tables").exists()


def test_priors_map_and_gate_need_a_priors_file_built_without_the_fold(tmp_path):
    import priors_map as PM
    with pytest.raises(ValueError, match="COVSTUDY_EXCLUDE"):
        PM.build(PRIORS_JSON, TRACK_STATS, exclude_experiments=FOLD)
    pri = json.loads(PRIORS_JSON.read_text())
    pri["source"]["exclude_experiments"] = sorted(G.read_exclusions(FOLD))
    del pri["biology"]["per_assay"]["H3F3A"]       # its only prior track is in the fold
    pj = tmp_path / "priors.json"
    pj.write_text(json.dumps(pri))
    m = PM.build(pj, TRACK_STATS, exclude_experiments=FOLD)
    assert m["_source"]["exclude_experiments"] == pri["source"]["exclude_experiments"]
    # H3F3A takes its shape keys from H2AFZ instead of failing
    assert m["_source"]["shape_donors"] == {"H3F3A": "H2AFZ"}
    P, _ = G.load_priors(None)
    for s in PM.SHAPE_KEYS:
        assert m[f"{s}.H3F3A"] == m.get(f"{s}.H2AFZ", P[f"{s}.H2AFZ"])
    # the fold's tracks leave the extension prior (ENCSR987PNT is not in track_stats as prior)
    full = PM.build(PRIORS_JSON, TRACK_STATS)
    ts = [t for t in csv.DictReader(open(TRACK_STATS), delimiter="\t")
          if t["set"] == "prior" and G.row_excluded(t, G.read_exclusions(FOLD))]
    assert ts and m["ext.narrow_histone.median_bp"] > 0
    assert any(m[k] != full[k] for k in m if k.startswith("ext.") and k in full)


def test_covstudy_read_rows_drops_the_fold(tmp_path):
    import covstudy as CS
    td = _fold_tables(tmp_path)
    rows, _ = CS.read_rows(td, exclude=str(FOLD))
    fold = [r for r in rows if r["experiment"] in ("ENCSR987PNT", "ENCSR806XIU")]
    assert fold and all(r["excluded"] and not r["prior"] and not r["usable"]
                        and not r["holdout"] for r in fold)
    rest = [r for r in rows if r not in fold and r["in_eic"] == "train"
            and r["assay"] != C.CONTROL]
    assert any(r["prior"] for r in rest) and all(r["prior"] or r["holdout"] for r in rest)


def test_chip_se_pe_step_falls_back_to_dnase_without_histone_se_views(tmp_path):
    """All histone se views are in the paired-end fold: the ChIP SE -> PE mappability step is
    then the DNase-seq step with its 36 bp anchor (and the gate skips the histone path)."""
    import priors_map as PM
    pri = json.loads(PRIORS_JSON.read_text())
    del pri["blind_setup_path"]["histone"]
    pj = tmp_path / "p.json"
    pj.write_text(json.dumps(pri))
    m = PM.build(pj, TRACK_STATS)
    dn = pri["blind_setup_path"]["accessibility_dnase"]["steps"]["36SE_to_36PE"]["mean"]
    assert [m[f"map.sepe.chip.{i}"] for i in range(G.N_MAP)] == [float(x) for x in dn]
    assert m["map.sepe_anchor.chip"] == 36.0
    import synth_gate as SG
    assert SG.compare_contrasts({}, {}, pri, None) == {}


def test_average_biology_follows_the_average_and_dedup_caps(gen, tmp_path):
    """Version 4 (`biology='average'`): tracks follow the training Average of their assay, the
    control follows the control Average, and the dedup cap flattens strong single-end peaks."""
    tmp, _ = gen
    rng = np.random.default_rng(3)
    avg = tmp_path / "avg.h5"
    hot = {}
    with h5py.File(avg, "w") as f:
        for track in ("H3K4me3", "H3K27me3", C.CONTROL):
            g = f.create_group(track)
            g.attrs["n_cells"] = 2
            for c, nb in CHROMS.items():
                x = np.full(nb, 0.5, np.float32)
                pos = rng.choice(np.arange(300, nb - 300), 10, replace=False)
                for q in pos:
                    x[q - 3:q + 4] = 60.0
                hot[(track, c)] = pos
                g.create_dataset(c, data=x)
    out = {}
    for P_dedup in (0.0, 2.0):
        pri = tmp_path / f"p{P_dedup}.json"
        pri.write_text(json.dumps({**PRIORS, "dedup.positions_per_bin": P_dedup,
                                   "library.enrich_logsd": 0.0}))
        td = G.generate(tmp_path / f"avg{P_dedup}", tmp / "genome_src", COV, priors=pri,
                        n_cells=2, n_views=1, assays=["H3K4me3", "H3K27me3", C.CONTROL], seed=2,
                        biology="average", anchor_average=avg)
        rows = _rows(td)
        ds = D.OnionDataset(td, "train", {"context_bins": 256, "batch_size": 4}, seed=0)
        C.validate_batch(ds.batch(4))
        r = next(r for r in rows if r["assay"] == "H3K4me3")
        with h5py.File(r["counts_path"].split(":", 1)[1]) as f:
            c = list(CHROMS)[0]
            y = f[c][:].astype(np.float64)
        pos = hot[("H3K4me3", c)]
        peak = np.mean([y[q - 2:q + 3].mean() for q in pos])
        out[P_dedup] = (peak, float(np.median(y)))
        assert peak > 5 * max(np.median(y), 0.5)            # the Average's peaks are there
    assert out[2.0][0] < out[0.0][0]                        # the dedup cap lowers the peaks
    with pytest.raises(ValueError):
        G.generate(tmp_path / "noavg", tmp / "genome_src", COV, n_cells=1, biology="average")


# ------------------------------------------------------------------ version 5 (covfx wiring)

V4_PRIORS = _ROOT / "tools" / "t412" / "priors_calibrated_v3_anchored.json"
V5_PRIORS = _ROOT / "tools" / "t412" / "priors_covfx_v5.json"
AVG_ASSAYS = ["H3K4me3", "H3K27me3", "DNase-seq", "ATAC-seq", C.CONTROL]
ALL_ARMS = ("depth0.50", "depth0.25", "depth0.125", "mapq0", "nodedup")
#: tiny-genome overrides: more reads per bin (the genome is 26 k bins, not 124 M)
SMALL = {"genome.bins_total": 2.0e5, "setup.blind_view_frac": 1.0}


def _avg_h5(path: Path, seed: int = 5) -> Path:
    """An Average h5 for AVG_ASSAYS on the tiny genome: background 0.5, ten 7-bin peaks of 60."""
    rng = np.random.default_rng(seed)
    with h5py.File(path, "w") as f:
        for track in AVG_ASSAYS:
            g = f.create_group(track)
            g.attrs["n_cells"] = 2
            for c, nb in CHROMS.items():
                x = np.full(nb, 0.5, np.float32)
                for q in rng.choice(np.arange(300, nb - 300), 10, replace=False):
                    x[q - 3:q + 4] = 60.0
                g.create_dataset(c, data=x)
    return path


def _avg_digest(tmp: Path, name: str, priors: dict, seed: int = 4, biology: str = "average",
                gen=None) -> str:
    """sha256 of a set with every arm: the decoded counts / pr1 / pr2 of every row
    (`content_sums`), measurements.tsv and pairs.tsv. counts_root fixes the written paths.
    `gen`: the synthgen module to run (default G; the fixture used the base commit's copy)."""
    gen = G if gen is None else gen
    import hashlib
    gdir = tmp / "genome_src"
    if not gdir.exists():
        _genome(gdir)
    feats = G.genome_features(gdir, tmp / f"gf_{name}.h5", 24)
    fh = _features(gdir, tmp / f"features_{name}.h5", feats)
    avg = _avg_h5(tmp / f"avg_{name}.h5")
    pri = tmp / f"priors_{name}.json"
    pri.write_text(json.dumps(priors))
    td = gen.generate(tmp / name, gdir, COV, priors=pri, n_cells=2, n_views=2,
                      assays=AVG_ASSAYS, arms=ALL_ARMS, seed=seed, biology=biology,
                      anchor_average=avg if biology == "average" else None, features=fh,
                      counts_root="/fixed/root")
    h = hashlib.sha256(json.dumps(gen.content_sums(tmp / name)).encode())
    h.update((td / "measurements.tsv").read_bytes())
    h.update((td / "pairs.tsv").read_bytes())
    return h.hexdigest()


def _v4_configs() -> dict:
    """name -> (priors, biology) of the version-4 bit-exact fixture."""
    v4 = json.loads(V4_PRIORS.read_text())
    d40 = {"dedup.positions_per_bin": 40.0, "dedup.pe_position_mult": 100.0}
    annot = {f"annot.{k}": v for k, v in PRIORS["annot"].items()}
    return {"v4file": ({**v4, **SMALL}, "average"),
            "v4file_dedup40": ({**v4, **SMALL, **d40}, "average"),
            "planted_v4file_dedup40": ({**v4, **SMALL, **d40, **annot}, "planted")}


#: digests of `_avg_digest` under the version-4 priors, computed by running the synthgen.py of
#: commit 9092514e (before the version-5 wiring; `git show 9092514e:tools/t412/synthgen.py`);
#: a change here is a defect of the version-5 code
V4_DIGESTS = {
    "v4file": "37420dec8291e502f34fbe6a94f2fea6dc8c1f31994ace1b7e92f69a892c052a",
    "v4file_dedup40": "d6ca3c6cd73f7be27c13a55d12b5ca8143bb40567f4e9b746faecbe01ba21091",
    "planted_v4file_dedup40":
        "e4edcb8570452662f0af367e11e26feee59bda21db111b0f597815985213a6cd",
}


@pytest.mark.skipif(sys.platform != "darwin", reason="digests were recorded on macOS (candii env); "
                    "Fir's numpy build gives other float sums, so the digests differ there")
def test_v4_priors_output_is_bit_exact(tmp_path):
    """Under the version-4 priors (also with the dedup cap on) the average-mode and the planted
    output (decoded arrays of every arm, measurements.tsv, pairs.tsv) equal the output of the
    pre-version-5 code."""
    for name, (pri, bio) in _v4_configs().items():
        assert _avg_digest(tmp_path, name, pri, biology=bio) == V4_DIGESTS[name], name


def test_v5_priors_file_is_v4_plus_covfx_keys():
    v4 = json.loads(V4_PRIORS.read_text())
    v5 = json.loads(V5_PRIORS.read_text())
    P, unknown = G.load_priors(V5_PRIORS)
    assert unknown == []
    changed = set(v5["_covfx"]["changed_keys"])
    # every key not named as changed keeps its version-4 value
    assert all(v5[k] == v for k, v in v4.items() if not k.startswith("_") and k not in changed)
    assert P["map.mapq_param_set"] == "calibrated"
    assert P["dedup.positions_per_bin"] == 40.0 and P["dedup.pe_position_mult"] == 100.0
    assert P["depth.thin_after_dedup"] == 1.0
    # not wired: lab / platform effects, runtype (map.sepe), view.snr_sd keep version 4
    for k in v4:
        if k.startswith(("lab.", "platform.", "map.sepe", "view.snr_sd", "ext.")):
            assert k not in changed, k
    # the least-squares set is selectable and differs from the calibrated one
    s = 8
    assert P[f"map.q0_local.narrow_histone.{s}"] > P[f"map.q0_local_cal.narrow_histone.{s}"] > 0


def test_enrich_logsd_differs_by_class(tmp_path, monkeypatch):
    P4, _ = G.load_priors(V4_PRIORS)
    P5, _ = G.load_priors(V5_PRIORS)
    assert G.enrich_logsd(P4, "H3K4me3") == G.enrich_logsd(P4, "DNase-seq") == 0.9
    assert G.enrich_logsd(P5, "H3K4me3") == G.enrich_logsd(P5, "H3K27me3") == 0.745
    assert G.enrich_logsd(P5, "DNase-seq") == G.enrich_logsd(P5, "ATAC-seq") == 0.157
    # the realized s_l of `_gen_cell_average` (captured before any view is simulated)
    seen = []
    monkeypatch.setattr(G, "_cell_rows",
                        lambda cell, *a: (seen.append(dict(cell.lib_s)), [[], []])[1])
    _genome(tmp_path / "g")
    avg = _avg_h5(tmp_path / "avg.h5")
    pri = tmp_path / "v5.json"
    pri.write_text(V5_PRIORS.read_text())
    feats = G.genome_features(tmp_path / "g", tmp_path / "gf.h5", 24)
    fh = _features(tmp_path / "g", tmp_path / "features.h5", feats)
    G.generate(tmp_path / "s", tmp_path / "g", COV, priors=pri, n_cells=40, n_views=1,
               assays=["H3K4me3", "DNase-seq", C.CONTROL], seed=9, biology="average",
               anchor_average=avg, features=fh)
    sd = {a: float(np.std([np.log(d[a]) for d in seen])) for a in ("H3K4me3", "DNase-seq")}
    assert len(seen) == 40
    assert 0.5 < sd["H3K4me3"] < 1.0 and sd["DNase-seq"] < 0.3


def test_v5_mapq_param_sets_drive_the_added_reads():
    """`mapq0_lost`: the added rate is q0_local[s] lam + q0_uniform[s] mean(lam) of the chosen set;
    the realized lost units of a ViewSim recover both parts per stratum."""
    P5, _ = G.load_priors(V5_PRIORS)
    n_s, cls = 40000, "accessibility_dnase"
    mapcls = np.repeat(np.arange(G.N_MAP), n_s).astype(np.int8)
    lam = np.tile(np.repeat([1.0, 9.0], n_s // 2), G.N_MAP)          # mean 5 in every stratum
    ft = G.Feat(gc=None, cpg=None, uniq=None, valid=np.ones(lam.size, bool), mapcls=mapcls)
    lost = {}
    for qset, sfx in (("calibrated", "_cal"), ("least_squares", "")):
        P = {**P5, "map.mapq_param_set": qset}
        L = G.mapq0_lost(P, cls, lam, lam, np.ones_like(lam), ft)
        lost[qset] = L
        sim = G.ViewSim(cls, lam, L, 1e6, False, 150.0, 1.0, 150.0, np.random.default_rng(2))
        u = sim.lost[0].astype(float)
        for s in range(1, G.N_MAP):
            lo = slice(s * n_s, s * n_s + n_s // 2)
            hi = slice(s * n_s + n_s // 2, (s + 1) * n_s)
            r_lo, r_hi = u[lo].mean() / 1.0, u[hi].mean() / 9.0
            qu = (r_lo - r_hi) / (5.0 - 5.0 / 9.0)
            ql = r_hi - qu * 5.0 / 9.0
            el, eu = P[f"map.q0_local{sfx}.{cls}.{s}"], P[f"map.q0_uniform{sfx}.{cls}.{s}"]
            assert abs(ql - el) < 0.05 + 0.05 * el, (qset, s, ql, el)
            assert abs(qu - eu) < 0.05 + 0.05 * eu, (qset, s, qu, eu)
    assert not np.allclose(lost["calibrated"], lost["least_squares"])
    v4 = G.mapq0_lost({**P5, "map.mapq_param_set": ""}, cls, lam, lam, np.full_like(lam, 0.5), ft)
    assert np.allclose(v4, 0.5 * lam)                               # version 4: lam0 (1 - m)
    # the calibrated set's kept fraction comes from the same k-scaled b, c
    Pc, Pl = {**P5, "map.mapq_param_set": "calibrated"}, {**P5, "map.mapq_param_set": "least_squares"}
    assert not np.allclose(G.map_table(Pc, cls, 36, False), G.map_table(Pl, cls, 36, False))


def test_v5_shorter_reads_lose_reads_in_low_mappability_bins():
    P5, _ = G.load_priors(V5_PRIORS)
    for cls in ("narrow_histone", "accessibility_dnase"):
        m36, m100 = G.map_table(P5, cls, 36, False), G.map_table(P5, cls, 100, False)
        assert (m36[1:8] < m100[1:8]).all()              # every lower-mappability stratum
        assert m36[5] < 0.5 * m100[5]                    # strongly so in a repeat stratum
        assert abs(np.log(m36[0] / m100[0])) < 0.01      # most mappable half: no change


def test_v5_depth_arms_are_nested_subsets_of_the_deduped_base():
    """ViewSim with the dedup cap: thinning after dedup gives arms that never exceed the base in
    any unit class, and a saturated bin's arm is about q x the cap (version 4: near the cap)."""
    n = 400
    lam = np.full(n, 2.0)
    lam[100:200] = 400.0                                 # saturated under P = 5 per strand
    ratio = {}
    for after in (False, True):
        sim = G.ViewSim("narrow_histone", lam, np.zeros(n), 1e6, False, 200.0, 1.0, 200.0,
                        np.random.default_rng(1), 0.1, 0.0, 5.0, 100.0,
                        thin_after_dedup=after)
        base = sim.files(None)[0]
        arm = sim.files("depth0.25")[0]
        if after:
            bu, bp = sim._base()
            assert all((u >= 0).all() for u in bu)
            assert (arm <= base).all()
        ratio[after] = arm[120:180].mean() / base[120:180].mean()
    assert abs(ratio[True] - 0.25) < 0.05
    assert ratio[False] > 0.6                            # version 4: the cap hides the thinning


def _v5_generate(tmp: Path, name: str, extra: dict | None = None):
    if not (tmp / "genome_src").exists():
        _genome(tmp / "genome_src")
    feats = G.genome_features(tmp / "genome_src", tmp / "gf.h5", 24)
    fh = _features(tmp / "genome_src", tmp / "features.h5", feats)
    avg = _avg_h5(tmp / "avg.h5")
    pri = tmp / f"{name}.json"
    pri.write_text(json.dumps({**json.loads(V5_PRIORS.read_text()),
                               "genome.bins_total": 1.0e7, "setup.blind_view_frac": 1.0,
                               **(extra or {})}))
    td = G.generate(tmp / name, tmp / "genome_src", COV, priors=pri, n_cells=2, n_views=2,
                    assays=AVG_ASSAYS, arms=ALL_ARMS, seed=4, biology="average",
                    anchor_average=avg, features=fh)
    G.load_map_features(fh, feats)
    return td, feats, avg


@pytest.fixture(scope="module")
def v5set(tmp_path_factory):
    td, feats, avg = _v5_generate(tmp_path_factory.mktemp("v5"), "syn")
    with h5py.File(avg) as f:
        peaks = {c: f["H3K4me3"][c][:] >= 60.0 for c in CHROMS}
    return td, feats, peaks


def test_v5_mapq_param_set_changes_the_mapq0_arms(tmp_path):
    """"calibrated", "least_squares" and "" (version 4) give three different mapq0 arms."""
    sums = {}
    for qset in ("calibrated", "least_squares", ""):
        td, _, _ = _v5_generate(tmp_path, f"q{qset or 'v4'}", {"map.mapq_param_set": qset})
        rows = [r for r in _rows(td) if r["arm_knob"] == "mapq"]
        X = _arrays(rows, lambda r: r["measurement_id"])
        sums[qset] = np.array([X[m][c].sum() for m in sorted(X) for c in CHROMS])
    assert not np.array_equal(sums["calibrated"], sums["least_squares"])
    assert not np.array_equal(sums["calibrated"], sums[""])
    assert not np.array_equal(sums["least_squares"], sums[""])


def _arrays(rows, mid_of):
    out = {}
    for r in rows:
        with h5py.File(r["counts_path"].split(":", 1)[1]) as f:
            out[mid_of(r)] = {c: f[c][:].astype(np.float64) for c in CHROMS}
    return out


def test_v5_generate_arms_follow_the_wired_transforms(v5set):
    td, feats, peaks = v5set
    rows = _rows(td)
    X = _arrays(rows, lambda r: r["measurement_id"])
    by_base = {}
    for r in rows:
        if r["arm_knob"]:
            by_base.setdefault(r["parent_measurement_id"], {})[r["arm_knob"] + r["arm_value"]] = (
                r["measurement_id"])
    num, den = np.zeros(G.N_MAP), np.zeros(G.N_MAP)
    for base, arms in by_base.items():
        b = X[base]
        for k in ("depth0.50", "depth0.25", "depth0.125"):          # nested subsets
            for c in CHROMS:
                assert (X[arms[k]][c] <= b[c]).all(), (base, k)
        for c in CHROMS:                                            # MAPQ-0 extra by stratum
            v, s = feats[c].valid, feats[c].mapcls
            extra = X[arms["mapq0"]][c] - b[c]       # mapq0 is deduped anew: compare sums
            num += np.bincount(s[v], extra[v], G.N_MAP)
            den += np.bincount(s[v], b[c][v], G.N_MAP)
    rel = num / np.maximum(den, 1)
    assert rel[-2:].mean() > 3 * rel[0]          # mapq0 adds reads in low-mappability bins
    # dedup caps strong bins: the deduped base keeps a smaller share of the nodedup reads at
    # the H3K4me3 peaks than in the background
    assay = {r["measurement_id"]: r["assay"] for r in rows}
    pk, bg = np.zeros(2), np.zeros(2)
    for base, arms in by_base.items():
        if assay[base] != "H3K4me3":
            continue
        for c in CHROMS:
            p = peaks[c]
            v = feats[c].valid & ~np.convolve(p, np.ones(41), "same").astype(bool)
            pk += [X[base][c][p].sum(), X[arms["nodedup"]][c][p].sum()]
            bg += [X[base][c][v].sum(), X[arms["nodedup"]][c][v].sum()]
    assert pk[1] > 0 and bg[1] > 0
    assert pk[0] / pk[1] < bg[0] / bg[1]
