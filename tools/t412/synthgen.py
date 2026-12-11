"""Synthetic training data for miniCANDI, generated from scratch with biology and covariate priors.

No real experiment's counts are read. The only real inputs are (1) the genome subset (dna.h5,
mask.h5, chrom_sizes.json: real hg38 coordinates, so the DNA that miniCANDI reads is real) and
(2) the real `covariates.json`, whose vocabulary every synthetic categorical value must belong to.
Design, the priors schema and the Average policy: tools/t412/SYNTHGEN.md.

Subcommands
  generate  ROOT/{genome -> --genome, measurements/<mid>/{counts,pr1,pr2}.h5,
            tables/<name>/{measurements.tsv,pairs.tsv,withheld.tsv,covariates.json},
            synthgen/{priors_used.json,genes.tsv,cells.tsv,setups.tsv,features.h5}}
  merge     a real tables dir + a synthetic one -> one tables dir (mix and synthetic share knobs)
  average   the per-position Average h5 over a tables dir's training tracks (dataset rule)

Model, per 25 bp bin (all vectorized numpy; Python loops only over genes and domains):
  genome features  GC, CpG density, k-mer uniqueness (canonical k-mers, per chromosome)
  annotation       (with --anchor-average the elements sit where real training cells have them)
                   A/B compartment field (~1 Mb), TAD-like domains (~400 kb) with CTCF sites at
                   boundaries, genes at CpG-rich A-compartment sites (housekeeping / tissue /
                   Polycomb-target), enhancers near genes, H3K9me3 heterochromatin in repeat-rich B
  cell types       tissue groups; per cell an expression program (genes on/off, TAD co-regulation),
                   active/primed enhancers, compartment perturbation, copy-number field
  components       tss, enh, enh_weak, biv, ctcf (impulses, smoothed per assay width); body,
                   body3, body5, pc, het, bcomp (domains); assay signal = emission-weighted sum
  jitter           one smooth log-normal field per (cell, assay) and one per view, so assays and
                   repeat experiments of a cell are not exact functions of each other
  reads            fragment midpoints (or DNase/ATAC cuts) ~ NB(lambda, size); lambda mixes signal
                   and background by the signal fraction x lab SNR, times a lab/platform GC curve,
                   times read-length mappability; counts = ENCODE/MACS2 pileup at bin centres
                   (SE: one strand per fragment extended by the xcor estimate; PE: both mates);
                   pr1/pr2 = binomial halves of the fragments (pr1 + pr2 = counts exactly)
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import multiprocessing as mp
import os
import shutil
import sys
from dataclasses import dataclass, field
from pathlib import Path

import h5py
import numpy as np

_TOOLS = Path(__file__).resolve().parents[1]
if str(_TOOLS) not in sys.path:
    sys.path.insert(0, str(_TOOLS))

from minicandi import contract as C  # noqa: E402
from minicandi.dataset import MEASUREMENT_COLUMNS, PAIR_COLUMNS, WITHHELD_COLUMNS  # noqa: E402

RES = C.RES
CLASSES = C.ASSAY_CLASSES
COMPONENTS = ("tss", "enh", "enh_weak", "biv", "ctcf", "body", "body3", "body5", "pc", "het",
              "bcomp")
IMPULSES = ("tss", "enh", "enh_weak", "biv", "ctcf")
EXCLUDE_CHROMS = ("chrY", "chrM")

# ------------------------------------------------------------------ assay families (defaults)

FAMILY_OF = {
    "H3K4me3": "k4me3", "H3K4me2": "k4me2", "H3K9ac": "promoter_ac", "H3K4ac": "promoter_ac",
    "H3K56ac": "promoter_ac", "H2AK9ac": "promoter_ac", "H3T11ph": "promoter_weak",
    "H3K27ac": "acetyl", "H3K18ac": "acetyl", "H3K23ac": "acetyl", "H3K14ac": "acetyl",
    "H2BK120ac": "acetyl", "H2BK12ac": "acetyl", "H2BK15ac": "acetyl", "H2BK20ac": "acetyl",
    "H2BK5ac": "acetyl", "H2AK5ac": "acetyl", "H4K12ac": "acetyl", "H4K5ac": "acetyl",
    "H4K8ac": "acetyl", "H4K91ac": "acetyl", "H2AFZ": "h2az", "H3K4me1": "k4me1",
    "H3K36me3": "k36me3", "H3K79me2": "k79me2", "H3K79me1": "k79me1", "H4K20me1": "h4k20me1",
    "H3K27me3": "k27me3", "H3K9me3": "k9me3", "H3K9me2": "k9me2", "H3K9me1": "k9me1",
    "H3K23me2": "k23me2", "H3F3A": "h33", "DNase-seq": "access", "ATAC-seq": "access",
    C.CONTROL: "control",
}
assert set(FAMILY_OF) == set(C.TRACKS)
#: family -> (emission weights by component, peak width sd in bins, compartment beta,
#:            signal fraction, NB size of fragment counts)
FAMILIES = {
    "k4me3": ({"tss": 1.0, "biv": 0.5, "enh": 0.05}, 20, 0.2, 0.55, 5.0),
    "k4me2": ({"tss": 0.7, "enh": 0.4, "enh_weak": 0.2, "biv": 0.4}, 20, 0.2, 0.45, 5.0),
    "promoter_ac": ({"tss": 1.0, "enh": 0.2}, 15, 0.2, 0.40, 5.0),
    "promoter_weak": ({"tss": 0.5, "enh": 0.1}, 15, 0.1, 0.15, 5.0),
    "acetyl": ({"tss": 0.7, "enh": 0.6}, 15, 0.2, 0.35, 5.0),
    "h2az": ({"tss": 0.6, "enh": 0.3, "enh_weak": 0.2, "biv": 0.3}, 15, 0.1, 0.30, 5.0),
    "k4me1": ({"enh": 0.6, "enh_weak": 0.5, "tss": 0.1, "body": 0.05}, 30, 0.2, 0.40, 4.0),
    "k36me3": ({"body3": 1.0, "body": 0.3}, 4, 0.2, 0.45, 4.0),
    "k79me2": ({"body5": 1.0}, 4, 0.2, 0.45, 4.0),
    "k79me1": ({"body5": 0.6, "body": 0.3}, 4, 0.1, 0.35, 4.0),
    "h4k20me1": ({"body": 0.8, "body5": 0.2}, 4, 0.1, 0.30, 4.0),
    "k27me3": ({"pc": 1.0, "biv": 0.4, "bcomp": 0.1}, 4, -0.1, 0.35, 3.0),
    "k9me3": ({"het": 1.0}, 4, -0.3, 0.30, 3.0),
    "k9me2": ({"bcomp": 1.0, "het": 0.3}, 4, -0.3, 0.25, 3.0),
    "k9me1": ({"body": 0.3, "bcomp": 0.3}, 4, 0.0, 0.15, 4.0),
    "k23me2": ({"het": 0.5, "bcomp": 0.5}, 4, -0.2, 0.15, 4.0),
    "h33": ({"body": 0.5, "enh": 0.4, "tss": 0.4}, 15, 0.2, 0.30, 5.0),
    "access": ({"tss": 1.0, "enh": 0.7, "ctcf": 0.5}, 2, 0.1, 0.50, 5.0),
    "control": ({}, 4, 0.0, 0.0, 10.0),
}
#: the most frequent antibody of each assay among the eic_v1_3_1 in_eic = train base rows
ANTIBODY = {
    "H2AFZ": "ENCAB000ASY", "H2AK5ac": "ENCAB000APA", "H2AK9ac": "ENCAB000ARP",
    "H2BK120ac": "ENCAB000AQJ", "H2BK12ac": "ENCAB000AOS", "H2BK15ac": "ENCAB000API",
    "H2BK20ac": "ENCAB000ARU", "H2BK5ac": "ENCAB000AQK", "H3F3A": "ENCAB494QXU",
    "H3K14ac": "ENCAB000ARW", "H3K18ac": "ENCAB000AOL", "H3K23ac": "ENCAB000ARX",
    "H3K23me2": "ENCAB000ASZ", "H3K27ac": "ENCAB000AQN", "H3K27me3": "ENCAB000ASB",
    "H3K36me3": "ENCAB000ADU", "H3K4ac": "ENCAB000ASH", "H3K4me1": "ENCAB000APS",
    "H3K4me2": "ENCAB000ANF", "H3K4me3": "ENCAB000ARB", "H3K56ac": "ENCAB000ASJ",
    "H3K79me1": "ENCAB000AOM", "H3K79me2": "ENCAB000AOQ", "H3K9ac": "ENCAB000ANK",
    "H3K9me1": "ENCAB000APT", "H3K9me2": "ENCAB681ELK", "H3K9me3": "ENCAB000ANX",
    "H3T11ph": "ENCAB000AQQ", "H4K12ac": "ENCAB000AQT", "H4K20me1": "ENCAB000ANZ",
    "H4K5ac": "ENCAB000ARQ", "H4K8ac": "ENCAB000ART", "H4K91ac": "ENCAB000APB",
}
#: pipeline, version, MAPQ threshold per class (eic_v1_3_1 train base rows, most frequent)
PIPELINE = {"accessibility_dnase": ("dnase-seq-pipeline", "v3.0.0", 10),
            "accessibility_atac": ("atac-seq-pipeline", "v2.2.3", 30),
            "narrow_histone": ("chip-seq-pipeline2", "v2.2.2", 30),
            "broad_histone": ("chip-seq-pipeline2", "v2.2.2", 30),
            "control": ("chip-seq-pipeline2", "v2.2.2", 30)}

# ------------------------------------------------------------------ setups

SNYDER, UW = "Michael Snyder, Stanford", "John Stamatoyannopoulos, UW"
REN, BERNSTEIN, COSTELLO = "Bing Ren, UCSD", "Bradley Bernstein, Broad", "Joseph Costello, UCSF"
#: the EIC blind sequencing setup per class (cruxvault/results/t406/covshift/COVSHIFT.md)
BLIND = {c: (SNYDER, "OBI:0002049", 100, "paired-ended") for c in CLASSES}
BLIND["accessibility_dnase"] = (UW, "OBI:0002049", 76, "paired-ended")
#: training-typical setups: (lab, platform, read length, run type, count among eic_v1_3_1
#: in_eic = train base rows of the class); counted on Fir 2026-12-08
TYPICAL = {
    "narrow_histone": [(REN, "OBI:0002001", 36, "single-ended", 88),
                       (REN, "OBI:0000703", 36, "single-ended", 61),
                       (BERNSTEIN, "OBI:0002002", 76, "single-ended", 35),
                       (REN, "OBI:0002001", 30, "single-ended", 30),
                       (UW, "NTR:0004974", 36, "single-ended", 19),
                       (BERNSTEIN, "OBI:0002001", 36, "single-ended", 10),
                       (BERNSTEIN, "OBI:0002002", 76, "paired-ended", 8),
                       (COSTELLO, "OBI:0002001", 75, "single-ended", 5)],
    "broad_histone": [(REN, "OBI:0000703", 36, "single-ended", 28),
                      (REN, "OBI:0002000", 36, "single-ended", 27),
                      (BERNSTEIN, "OBI:0002002", 76, "single-ended", 22),
                      (REN, "OBI:0002001", 36, "single-ended", 21),
                      (UW, "NTR:0004974", 36, "single-ended", 12),
                      (BERNSTEIN, "OBI:0002002", 76, "paired-ended", 11),
                      (BERNSTEIN, "OBI:0000703", 36, "single-ended", 10),
                      (COSTELLO, "OBI:0002001", 75, "single-ended", 9)],
    "control": [(BERNSTEIN, "OBI:0002002", 76, "single-ended", 15),
                (REN, "OBI:0000703", 36, "single-ended", 13),
                (UW, "NTR:0004974", 36, "single-ended", 8),
                (REN, "OBI:0002001", 36, "single-ended", 8),
                (REN, "OBI:0002000", 36, "single-ended", 6)],
    "accessibility_dnase": [(UW, "OBI:0002000", 36, "single-ended", 14),
                            (UW, "OBI:0000703,OBI:0002128", 36, "single-ended", 6),
                            (UW, "OBI:0002001", 36, "single-ended", 4)],
    "accessibility_atac": [(SNYDER, "OBI:0002049", 100, "paired-ended", 3),
                           (SNYDER, "OBI:0002001", 100, "paired-ended", 1)],
}
#: the randomized setup space (domain randomization): read lengths 36..150, both run types,
#: any lab and any single-platform term of the vocabulary, for every class
READ_LENGTHS = (36, 50, 75, 76, 100, 101, 150)


# ------------------------------------------------------------------ priors

def default_priors() -> dict:
    """The flat PRIORS dict (dotted keys -> numbers). SYNTHGEN.md documents every key."""
    p = {
        "genome.bins_total": 3.1e9 / RES,       # hg38 bins: depth refers to the whole genome
        "genome.map_k": 24,                     # k-mer length of the uniqueness proxy
        "genome.map_lambda_bp": 60.0,           # repeat fraction decays as exp(-(R-k)/lambda)
        "genome.pe_rescue_bp": 120.0,           # PE: mate rescue adds this to the read length
        "genome.map_floor": 0.02,
        "annot.genes_per_mb": 8.0,
        "annot.gene_len_median_bp": 20000.0, "annot.gene_len_sigma": 1.1,
        "annot.frac_housekeeping": 0.35, "annot.frac_pcg_target": 0.15,
        "annot.enh_per_mb": 40.0, "annot.enh_near_gene_frac": 0.7,
        "annot.enh_gene_dist_bp": 20000.0, "annot.enh_ubiquitous_frac": 0.2,
        "annot.ctcf_random_per_mb": 10.0,
        "annot.tad_len_median_bp": 400000.0, "annot.tad_len_sigma": 0.5,
        "annot.comp_scale_bp": 1.0e6, "annot.het_frac": 0.12,
        "annot.pc_domain_median_bp": 20000.0, "annot.body5_decay_bp": 5000.0,
        "cells.n_groups": 6,
        "cells.p_on_housekeeping": 0.95, "cells.p_on_in_group": 0.7,
        "cells.p_on_out_group": 0.05, "cells.p_flip": 0.03, "cells.tad_coreg": 1.0,
        "cells.expr_sigma": 1.0, "cells.cell_expr_sigma": 0.3,
        "cells.p_enh_active_in": 0.6, "cells.p_enh_active_out": 0.05,
        "cells.p_enh_active_ubiq": 0.5, "cells.p_enh_primed": 0.5, "cells.p_ctcf": 0.95,
        "cells.comp_group_weight": 0.5, "cells.comp_cell_weight": 0.3,
        "cells.cnv_sigma": 0.10, "cells.cnv_scale_bp": 5.0e6,
        "signal.floor": 0.05, "background.open_bias": 1.0,
        "background.open_q": 0.995,
        # a smooth coverage field shared by every cell, assay and view (the broad coverage
        # structure that real tracks share: fragmentation, sonication and GC bias beyond the
        # GC curve); log sd and correlation length; 0 = off (version 2)
        "background.field_sd": 0.0, "background.field_scale_bp": 1000.0,
        # assay-specific biology (one field per cell and assay, shared by its views) and
        # experiment-to-experiment biology (one field per view): log sd of a smooth field
        "signal.assay_jitter_sd": 0.3, "view.rep_jitter_sd": 0.2, "signal.jitter_scale_bp": 2000.0,
        "anchor.power": 2.0,                    # element weight = (train Average / mean) ** power
        "dup.rate": 0.10,
        # average biology (version 4, cruxvault/INSTRUCTIONS/synthetic_data/GENERATOR.md)
        "library.enrich_logsd": 0.9,            # log SD of library enrichment s_l (Max s27: x2.5)
        "dedup.positions_per_bin": 0.0,         # SE 5' positions per bin and strand; 0 = no cap
        "dedup.pe_position_mult": 100.0,        # PE: distinct fragment ends per SE position
        "average.floor": 0.02,                  # floor of the library signal (x genome mean)
        "average.map_typ_floor": 0.05,          # floor of the typical kept fraction undone
        "lab.snr_sd": 0.25, "lab.gc_lin_mean": 0.0, "lab.gc_lin_sd": 1.5,
        "lab.gc_quad_mean": -4.0, "lab.gc_quad_sd": 3.0, "lab.frag_sd_bp": 25.0,
        "platform.gc_lin_sd": 0.4, "platform.nb_size_mult_sd": 0.2,
        "view.snr_sd": 0.1, "view.gc_lin_sd": 0.2,
        "xcor.err_se_bp": 40.0, "xcor.err_pe_bp": 20.0,
        "setup.blind_view_frac": 0.5, "setup.random_view_frac": 1.0,
        # 36 of 51 blind targets have an antibody outside the vocabulary (COVSHIFT.md, result 6)
        "setup.blind_antibody_unknown_frac": 0.7,
        # empirical mappability (--features): off until priors_map.py fills the map.* keys
        "map.empirical": 0.0, "map.floor_emp": 1e-3,
        # extension (xcor fragment length) model: off until priors_map.py fills the ext.* keys
        "ext.empirical": 0.0, "ext.between_lab_logsd": 0.2, "ext.within_lab_logsd": 0.15,
        "ext.lab_tail_frac": 0.0, "ext.track_tail_frac": 0.0, "ext.tail_lo_bp": 300.0,
        "ext.tail_hi_bp": 450.0,
        # broad-mark activity domains (`domain_field`): log sd of segment lengths, of the
        # per-domain amplitude and of the per-cell selection noise; edge smoothing sd in bins
        "dom.len_sigma": 0.8, "dom.amp_sd": 0.5, "dom.select_sd": 0.5, "dom.edge_sd": 4.0,
        # version 5 (covfx wiring, SYNTHGEN.md "Version 5"); these defaults give version-4 output
        "depth.thin_after_dedup": 0.0,          # 1: depth arms thin the deduplicated base units
        "map.mapq_param_set": "",               # "" = version-4 lost reads lam0 (1 - m);
                                                # "calibrated" | "least_squares": covfx mapq
                                                # (also picks map.base_log_cal | map.base_log)
        # version 6 (SYNTHGEN.md "Version 6"); "" gives version-5 output bit for bit
        "noise.model": "",                      # "trend": NB dispersion a0 + a1 / mu per assay
                                                # (noise.a0.<assay>, noise.a1.<assay>, noise.zi.)
        "library.var_model": "",                # "fitted": libvar.draw per (cell, assay);
                                                # "off": the Average alone (no library field)
    }
    for a, fam in FAMILY_OF.items():
        emit, width, beta, sig, size = FAMILIES[fam]
        for comp in COMPONENTS:
            p[f"emission.{a}.{comp}"] = float(emit.get(comp, 0.0))
        # activity domains (off until priors_map.py sets the weight) and a per-assay GC slope
        # added to every view's GC curve (calibrated by priors_map.py; 0 = version-3 output)
        p[f"emission.{a}.dom"] = 0.0
        p[f"dom.len_bins.{a}"] = 800.0
        p[f"dom.cov.{a}"] = 0.08
        p[f"gc_lin.{a}"] = 0.0
        p[f"width.{a}"] = float(width)
        p[f"comp_beta.{a}"] = float(beta)
        p[f"signal_frac.{a}"] = float(sig)
        p[f"nb_size.{a}"] = float(size)
        p[f"floor.{a}"] = p["signal.floor"]     # per-assay signal floor (calibrated, priors_map)
    # depth: log2 reads of base views (eic_v1_3_1 train base rows: median, (q90 - q10) / 2.56)
    for cls, (med, q10, q90) in {"accessibility_dnase": (25.15, 23.9, 26.17),
                                 "accessibility_atac": (26.38, 24.66, 27.16),
                                 "narrow_histone": (24.56, 23.36, 25.73),
                                 "broad_histone": (24.63, 23.37, 25.99),
                                 "control": (24.89, 23.4, 26.71)}.items():
        p[f"depth.{cls}.log2_mean"] = med
        p[f"depth.{cls}.log2_sd"] = round((q90 - q10) / 2.56, 3)
    # fragment length (bp) of ChIP classes; median frag_len of train rows 140 / 162.5
    p["frag.narrow_histone.mean_bp"] = 180.0
    p["frag.broad_histone.mean_bp"] = 200.0
    p["frag.control.mean_bp"] = 200.0
    p["frag.sd_bp"] = 50.0
    for cls in CLASSES:
        p[f"dup.{cls}.rate"] = p["dup.rate"]    # PCR duplicate share of the nodedup arm
        p[f"dup.{cls}.signal_exp"] = 0.0         # duplicates ~ (local rate)^exp (0: uniform)
        p[f"ext.{cls}.median_bp"] = p.get(f"frag.{cls}.mean_bp", 150.0)
        fam = MAP_FAMILY[cls]
        p[f"map.typ_len.{cls}"] = 100.0 if fam == "atac" else 36.0
        p[f"map.typ_pe.{cls}"] = 1.0 if fam == "atac" else 0.0
        for i in range(N_MAP):
            p[f"map.base_log.{cls}.{i}"] = 0.0
            # covfx mapq: MAPQ-0 added reads = q0_local x lam + q0_uniform x mean(lam), per
            # map stratum; `_cal` = the k-scaled (calibrated) set, else least squares
            for k in ("q0_local", "q0_uniform", "q0_local_cal", "q0_uniform_cal",
                      "base_log_cal"):
                p[f"map.{k}.{cls}.{i}"] = 0.0
    for i in range(N_MAP):
        for k in ("se_beta", "se_beta_sd", "pe_beta", "pe_beta_sd"):
            p[f"map.{k}.{i}"] = 0.0
        for fam in ("chip", "dnase", "atac"):
            p[f"map.sepe.{fam}.{i}"] = 0.0
            p[f"map.sepe_sd.{fam}.{i}"] = 0.0
    for fam, a in (("chip", 76.0), ("dnase", 36.0), ("atac", 100.0)):
        p[f"map.sepe_anchor.{fam}"] = a
    return p


def flatten(d: dict, prefix: str = "") -> dict:
    out = {}
    for k, v in d.items():
        key = f"{prefix}{k}"
        if isinstance(v, dict):
            out.update(flatten(v, key + "."))
        else:
            out[key] = v
    return out


def load_priors(path=None) -> tuple[dict, list]:
    """(priors, keys of the file that are not in the defaults). The file may be flat (dotted keys)
    or nested; entries starting with `_` (comments, provenance) are kept but not used. A key the
    defaults lack is kept when it is a lab or platform override (`lab.<lab name>.<param>`,
    `platform.<id>.<param>`) or a per-class library spread (`library.enrich_logsd.<class>`),
    else reported as unknown. A key whose default is a string (`map.mapq_param_set`) takes a
    string."""
    p = default_priors()
    unknown = []
    if path:
        raw = json.loads(Path(path).read_text(encoding="utf-8"))
        for k, v in flatten(raw).items():
            if k.startswith("_") or "._" in k:
                continue
            if k not in p and not (k.startswith("lab.") or k.startswith("platform.")
                                   or k.startswith("setup_weight.")
                                   or k.startswith("library.enrich_logsd.")
                                   or k.startswith(V6_PREFIXES)):
                unknown.append(k)
            if isinstance(p.get(k), str):
                p[k] = str(v)
            elif isinstance(v, (int, float)) and not isinstance(v, bool):
                p[k] = float(v)
    return p, unknown


#: per-assay and per-parameter version-6 keys (`priors_v6.py`); load_priors accepts them
V6_PREFIXES = ("noise.a0.", "noise.a1.", "noise.zi.", "library.peak_logsd.",
               "library.peak_scale_bp.", "library.field_logsd.", "library.field_scale_bp.",
               "nuisance.", "gc_resid.", "gc.average_residual", "library.var_only.",
               "access.pair.", "dup.mix.", "dup.cluster_size.", "map.q0_gc.",
               "arms.depth_pe.", "dup.same_strand", "dup.map.", "map.q0_map.",
               "average.sharpen.")
#: view_effects draw -> nuisance parameter whose measured bounds clip it (version 6). The
#: platform NB-size multiplier is not bounded: its platform spread was not above the
#: permutation null (tools/t412/fits/nuisance_bounds.json), so it is not wired.
NUISANCE_OF = {"snr": "lab.snr", "gc_lin": "lab.gc_lin", "frag_shift_bp": "lab.frag_shift_bp",
               "plat_gc_lin": "platform.gc_lin"}


# ------------------------------------------------------------------ array helpers

def box_mean(x: np.ndarray, w: int) -> np.ndarray:
    """Centered moving mean of width w (odd), same length, edges averaged over the part inside."""
    w = max(1, int(w) | 1)
    if w == 1:
        return x.astype(np.float32, copy=True)
    n, h = x.shape[0], w // 2
    c = np.concatenate([[0.0], np.cumsum(x, dtype=np.float64)])
    i = np.arange(n)
    a, b = np.clip(i - h, 0, n), np.clip(i + h + 1, 0, n)
    return ((c[b] - c[a]) / (b - a)).astype(np.float32)


def gauss_smooth(x: np.ndarray, sd: float) -> np.ndarray:
    """Gaussian smoothing (sd in bins) by three box passes."""
    if sd < 0.5:
        return x.astype(np.float32, copy=True)
    w = int(round(math.sqrt(4 * sd * sd + 1)))
    y = x
    for _ in range(3):
        y = box_mean(y, w)
    return y


def coarse_field(rng, n: int, scale_bins: float) -> np.ndarray:
    """A standardized smooth random field over n bins with correlation length ~scale_bins."""
    step = max(1, int(scale_bins // 4))
    m = n // step + 3
    z = gauss_smooth(rng.standard_normal(m), 2.0).astype(np.float64)
    f = np.interp(np.arange(n) / step, np.arange(m), z)
    return ((f - f.mean()) / (f.std() + 1e-9)).astype(np.float32)


def shifted_box(x: np.ndarray, lo: int, hi: int, idx: np.ndarray) -> np.ndarray:
    """y[i] = sum_{d=lo..hi} x[i-d]: each unit at bin j covers bins j+lo..j+hi (exact ints)."""
    n = x.shape[0]
    c = np.concatenate([[0], np.cumsum(x, dtype=np.int64)])
    a = np.clip(idx - lo + 1, 0, n)
    b = np.clip(idx - hi, 0, n)
    return c[a] - c[b]


def nb_draw(rng, mu: np.ndarray, size: float) -> np.ndarray:
    size = max(float(size), 1e-3)
    return rng.negative_binomial(size, size / (size + mu.astype(np.float64)))


def nb_draw_bins(rng, mu: np.ndarray, size: np.ndarray) -> np.ndarray:
    """NB draw with one size per bin (version-6 noise trend); sizes floored at 1e-3."""
    size = np.maximum(np.asarray(size, np.float64), 1e-3)
    return rng.negative_binomial(size, size / (size + mu.astype(np.float64)))


# ------------------------------------------------------------------ genome features

def kmer_unique(codes: np.ndarray, k: int) -> np.ndarray:
    """bool per base: the canonical k-mer starting here occurs once in `codes` (N-free only)."""
    n = codes.shape[0] - k + 1
    if n <= 0:
        return np.zeros(codes.shape[0], bool)
    isn = (codes > 3)
    cn = np.concatenate([[0], np.cumsum(isn, dtype=np.int64)])
    valid = (cn[k:k + n] - cn[:n]) == 0
    c = np.where(isn, 0, codes).astype(np.uint64)
    fw = np.zeros(n, np.uint64)
    rc = np.zeros(n, np.uint64)
    for j in range(k):
        fw = (fw << np.uint64(2)) | c[j:j + n]
        rc |= (np.uint64(3) - c[j:j + n]) << np.uint64(2 * j)
    km = np.minimum(fw, rc)
    del fw, rc
    km = km[valid]
    s = np.sort(km)
    dup = np.unique(s[1:][s[1:] == s[:-1]])
    del s
    uniq_valid = np.ones(km.shape[0], bool)
    if dup.size:
        pos = np.searchsorted(dup, km)
        pos[pos >= dup.size] = dup.size - 1
        uniq_valid = dup[pos] != km
    out = np.zeros(codes.shape[0], bool)
    out[np.flatnonzero(valid)] = uniq_valid
    return out


@dataclass
class Feat:
    gc: np.ndarray          # float32 GC fraction of ACGT bases
    cpg: np.ndarray         # float32 CpG dinucleotides per bin
    uniq: np.ndarray        # float32 fraction of unique canonical k-mers starting in the bin
    valid: np.ndarray       # bool: mask.h5 == 1 (and not all N)
    mapcls: np.ndarray | None = None   # int8 map stratum of the empirical proxy (--features)

    @property
    def n(self) -> int:
        return self.gc.shape[0]


def chrom_list(genome_dir: Path, only=None) -> dict:
    """chrom -> bins; chrom_sizes.json may be flat or the store layout ({"chrom_sizes": {...}}).
    `only`: keep these chromosomes (version 6 `--chroms`); a name the genome lacks is an error."""
    sizes = json.loads((Path(genome_dir) / "chrom_sizes.json").read_text(encoding="utf-8"))
    if isinstance(sizes.get("chrom_sizes"), dict):
        sizes = sizes["chrom_sizes"]
    out = {c: int(s) // RES for c, s in sizes.items() if c not in EXCLUDE_CHROMS}
    if only:
        miss = [c for c in only if c not in out]
        if miss:
            raise ValueError(f"--chroms: {miss} not in {genome_dir}/chrom_sizes.json")
        out = {c: n for c, n in out.items() if c in set(only)}
    return out


def genome_features(genome_dir, cache, k: int, only=None) -> dict:
    """chrom -> Feat; computed from dna.h5 / mask.h5 once and cached in `cache` (an h5).
    `only`: these chromosomes only (`chrom_list`)."""
    genome_dir, cache = Path(genome_dir), Path(cache)
    chroms = chrom_list(genome_dir, only)
    out = {}
    if cache.is_file():
        with h5py.File(cache, "r") as f:
            if int(f.attrs.get("map_k", -1)) == k and all(c in f for c in chroms):
                for c in chroms:
                    g = f[c]
                    out[c] = Feat(g["gc"][:], g["cpg"][:], g["uniq"][:], g["valid"][:] > 0)
                return out
    mask_path = genome_dir / "mask.h5"
    with h5py.File(genome_dir / "dna.h5", "r") as fd:
        fm = h5py.File(mask_path, "r") if mask_path.is_file() else None
        for c, nb in chroms.items():
            codes = fd[c][: nb * RES]
            if codes.shape[0] < nb * RES:
                codes = np.concatenate([codes, np.full(nb * RES - codes.shape[0], 4, np.uint8)])
            b = codes.reshape(nb, RES)
            acgt = (b < 4).sum(1)
            gc = (((b == 1) | (b == 2)).sum(1) / np.maximum(acgt, 1)).astype(np.float32)
            cg = np.zeros(codes.shape[0], bool)
            cg[:-1] = (codes[:-1] == 1) & (codes[1:] == 2)
            cpg = cg.reshape(nb, RES).sum(1).astype(np.float32)
            uniq = kmer_unique(codes, k).reshape(nb, RES).mean(1).astype(np.float32)
            valid = acgt > 0
            if fm is not None and c in fm:
                valid &= fm[c][:nb] > 0
            out[c] = Feat(gc, cpg, uniq, valid)
        if fm is not None:
            fm.close()
    cache.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(cache, "w") as f:
        f.attrs["map_k"] = k
        for c, ft in out.items():
            g = f.create_group(c)
            for name in ("gc", "cpg", "uniq"):
                g.create_dataset(name, data=getattr(ft, name), compression="gzip")
            g.create_dataset("valid", data=ft.valid.astype(np.uint8), compression="gzip")
    return out


N_MAP = 9                    # map strata of the covariate study (priors.json map_strata)
MAP_FAMILY = {"narrow_histone": "chip", "broad_histone": "chip", "control": "chip",
              "accessibility_dnase": "dnase", "accessibility_atac": "atac"}


def load_map_features(path, feats: dict) -> dict:
    """Attach the empirical map stratum to each Feat, from a covstudy features h5
    (`mapproxy/<chrom>`, cut points in its `cuts` attribute; t412 covstudy.py stage_mapproxy).
    Stratum 0 is the most mappable half of the bins, stratum 8 the top 0.1 % multi-mapping excess."""
    with h5py.File(path, "r") as f:
        cuts = np.asarray(f["mapproxy"].attrs["cuts"], float)
        if cuts.shape[0] != N_MAP - 1:
            raise ValueError(f"{path}: {cuts.shape[0]} map cuts, expected {N_MAP - 1}")
        for c, ft in feats.items():
            if c not in f["mapproxy"]:
                raise ValueError(f"{path}: no mapproxy/{c}")
            m = f["mapproxy"][c][:]
            if m.shape[0] != ft.n:
                raise ValueError(f"{path}: mapproxy/{c} has {m.shape[0]} bins, genome {ft.n}")
            ft.mapcls = np.searchsorted(cuts, m, side="right").astype(np.int8)
    return feats


def map_logmult(P: dict, cls: str, read_length: float, paired: bool, z=(0.0, 0.0, 0.0)):
    """Per-stratum log coverage multiplier of a setup relative to 36 bp single-end (stratum 0 = 0),
    from the measured crop and se-view effects (priors_map.py; COVSTUDY.md A):
      SE:  g(L) = b_SE (1/L - 1/36)
      PE:  g(L) = g_SE(A) + d_PE + b_PE (1/L - 1/A),  A = the anchor read length of the family
    z = (z_SE, z_PE, z_d): per-view standard-normal draws; each moves its term by z x its SE."""
    fam = MAP_FAMILY[cls]
    s = np.arange(N_MAP)
    b_se = np.array([P[f"map.se_beta.{i}"] + z[0] * P[f"map.se_beta_sd.{i}"] for i in s])
    g = b_se * (1.0 / read_length - 1.0 / 36.0)
    if not paired:
        return g
    A = P[f"map.sepe_anchor.{fam}"]
    b_pe = np.array([P[f"map.pe_beta.{i}"] + z[1] * P[f"map.pe_beta_sd.{i}"] for i in s])
    d = np.array([P[f"map.sepe.{fam}.{i}"] + z[2] * P[f"map.sepe_sd.{fam}.{i}"] for i in s])
    return b_se * (1.0 / A - 1.0 / 36.0) + d + b_pe * (1.0 / read_length - 1.0 / A)


def map_table(P: dict, cls: str, read_length: float, paired: bool, z=(0.0, 0.0, 0.0)):
    """Kept fraction (MAPQ >= threshold) per map stratum for one setup: the measured absolute
    log mappability at the class's typical setup (`map.base_log.<cls>.<s>`, from the MAPQ-0
    knob) plus the setup contrast g(setup) - g(typical), capped at 1, floored at map.floor_emp.
    Under `map.mapq_param_set` = "calibrated" the base is `map.base_log_cal` (from the k-scaled
    covfx mapq b, c), so the kept fraction and the drawn MAPQ-0 reads come from one set."""
    bk = "map.base_log_cal" if P.get("map.mapq_param_set", "") == "calibrated" else "map.base_log"
    base = np.array([P[f"{bk}.{cls}.{i}"] for i in range(N_MAP)])
    typ = map_logmult(P, cls, P[f"map.typ_len.{cls}"], P[f"map.typ_pe.{cls}"] > 0.5, z)
    lm = base + map_logmult(P, cls, read_length, paired, z) - typ
    return np.clip(np.exp(np.minimum(lm, 0.0)), P["map.floor_emp"], 1.0)


def mappability(feat: Feat, read_length: int, paired: bool, P: dict, cls: str | None = None,
                z=(0.0, 0.0, 0.0)) -> np.ndarray:
    """Fraction of reads kept at MAPQ >= threshold, per bin. With the empirical map strata
    (`--features`, priors from priors_map.py, `map.empirical` = 1): `map_table` looked up by
    stratum. Fallback (no features): 1 - repeat x exp(-(R_eff - k) / lambda), from k-mer
    uniqueness within each chromosome."""
    if feat.mapcls is not None and P.get("map.empirical", 0) > 0.5 and cls is not None:
        return map_table(P, cls, read_length, paired, z).astype(np.float32)[feat.mapcls]
    k = P["genome.map_k"]
    r_eff = read_length + (P["genome.pe_rescue_bp"] if paired else 0.0)
    rep = 1.0 - box_mean(feat.uniq, 3)
    m = 1.0 - rep * math.exp(-max(r_eff - k, 0.0) / P["genome.map_lambda_bp"])
    return np.clip(m, P["genome.map_floor"], 1.0).astype(np.float32)


# ------------------------------------------------------------------ shared annotation

@dataclass
class ChromAnnot:
    comp: np.ndarray                  # shared compartment field (A > 0)
    comp_group: np.ndarray            # [n_groups, n] group perturbation fields
    het_score: np.ndarray             # shared heterochromatin propensity
    het_thr: float
    tad_start: np.ndarray             # bin starts of TAD-like domains
    tad_of_bin: np.ndarray            # int32 [n] domain index
    ctcf: np.ndarray                  # CTCF-like site bins
    g_tss: np.ndarray                 # gene TSS bin
    g_start: np.ndarray
    g_end: np.ndarray
    g_strand: np.ndarray              # +1 / -1
    g_cls: np.ndarray                 # 0 housekeeping, 1 tissue, 2 Polycomb target
    g_group: np.ndarray
    g_level: np.ndarray               # shared log expression level
    g_tad: np.ndarray
    g_pcd: np.ndarray                 # Polycomb domain half-width (bins)
    e_pos: np.ndarray                 # enhancer bins
    e_gene: np.ndarray                # target gene index, -1 = none
    e_group: np.ndarray
    e_ubiq: np.ndarray
    e_amp: np.ndarray
    tad_u: np.ndarray                 # [n_tads, n_groups] domain co-regulation
    bfield: np.ndarray | None = None  # standardized shared coverage field (background.field_*)
    dom_seg: dict | None = None       # assay -> int64 segment starts (activity domains)


def load_anchor(average_h5, chroms: dict) -> dict:
    """chrom -> {track: float32 [n] mean training rate} from an Average h5 (`build_average_h5`:
    per-track sums over in_eic = train base rows, attr `n_cells`). An aggregate of training rows
    only, so it is a prior under the PI's fairness ruling; no single experiment is read."""
    out = {c: {} for c in chroms}
    with h5py.File(average_h5, "r") as f:
        for track in ("H3K4me3", "H3K27ac", "H3K4me1", "H3K36me3", "H3K9me3"):
            if track not in f:
                continue
            g = f[track]
            k = max(int(g.attrs["n_cells"]), 1)
            for c, nb in chroms.items():
                if c in g:
                    a = np.zeros(nb, np.float32)
                    v = g[c][:nb]
                    a[: v.shape[0]] = v / k
                    out[c][track] = a
    return out


def load_eta(average_h5, feats: dict) -> dict:
    """chrom -> {track: float32 [n]} ground truth of the average biology (GENERATOR.md 1): every
    track of an Average h5 (training cells' mean rate), divided by its mean over valid bins of
    all chromosomes, so eta has mean 1 (a fold enrichment over the genome mean)."""
    out = {c: {} for c in feats}
    with h5py.File(average_h5, "r") as f:
        for track in f:
            if track not in C.TRACK_INDEX:
                continue
            g = f[track]
            k = max(int(g.attrs.get("n_cells", 1)), 1)
            arrs = {}
            for c, ft in feats.items():
                a = np.zeros(ft.n, np.float32)
                if c in g:
                    v = g[c][: ft.n]
                    a[: v.shape[0]] = v / k
                arrs[c] = a * ft.valid
            tot = sum(float(arrs[c].sum()) for c in feats)
            nv = sum(int(feats[c].valid.sum()) for c in feats)
            m = tot / max(nv, 1)
            if m <= 0:
                continue
            for c in feats:
                out[c][track] = (arrs[c] / m).astype(np.float32)
    return out


def _rel(x: np.ndarray, valid: np.ndarray, sd: float) -> np.ndarray:
    y = gauss_smooth(x, sd)
    return y / max(float(y[valid].mean()) if valid.any() else 0.0, 1e-9)


def build_annotation(feat: Feat, P: dict, rng, anchor: dict | None = None) -> ChromAnnot:
    """`anchor` ({track: mean training rate}, `load_anchor`) places the elements where real
    training cells have them: TSSs at Average H3K4me3, enhancers at Average H3K27ac / H3K4me1
    away from H3K4me3, gene bodies toward Average H3K36me3, heterochromatin at Average H3K9me3.
    Without it the placement uses DNA features only (CpG, GC, k-mer uniqueness)."""
    anchor = anchor or {}
    n = feat.n
    G = int(P["cells.n_groups"])
    valid = feat.valid
    mb = n * RES / 1e6
    gcz = (feat.gc - feat.gc[valid].mean()) / (feat.gc[valid].std() + 1e-6)
    comp_scale = P["annot.comp_scale_bp"] / RES
    comp = coarse_field(rng, n, comp_scale) + 0.8 * gauss_smooth(gcz, comp_scale / 8)
    comp = (comp - comp.mean()) / (comp.std() + 1e-6)
    comp_group = np.stack([coarse_field(rng, n, comp_scale) for _ in range(G)])
    rep = 1.0 - feat.uniq
    repz = gauss_smooth((rep - rep.mean()) / (rep.std() + 1e-6), 40)
    het_score = coarse_field(rng, n, 200000 / RES) - 0.8 * comp + 0.6 * repz
    if "H3K9me3" in anchor:
        h = np.log1p(_rel(anchor["H3K9me3"], valid, 40))
        het_score = het_score + 1.5 * (h - h[valid].mean()) / (h[valid].std() + 1e-6)
    het_thr = float(np.quantile(het_score[valid], 1 - P["annot.het_frac"])) if valid.any() else 0.0
    # TAD-like domains
    med = P["annot.tad_len_median_bp"] / RES
    lens = np.maximum(rng.lognormal(math.log(med), P["annot.tad_len_sigma"],
                                    size=int(n / med * 3) + 4).astype(np.int64), 40)
    starts = np.concatenate([[0], np.cumsum(lens)])
    starts = starts[starts < n]
    tad_of_bin = (np.searchsorted(starts, np.arange(n), side="right") - 1).astype(np.int32)
    n_rand = rng.poisson(P["annot.ctcf_random_per_mb"] * mb)
    ctcf = np.unique(np.concatenate([starts[1:], rng.integers(0, n, n_rand)])).astype(np.int64)
    # genes at CpG-rich, A-compartment sites
    cpgz = gauss_smooth(feat.cpg, 20)
    cpgz = (cpgz - cpgz[valid].mean()) / (cpgz[valid].std() + 1e-6)
    w = np.exp(np.clip(1.5 * cpgz + 1.0 * comp, -20, 20)) * valid
    k4 = _rel(anchor["H3K4me3"], valid, 4) if "H3K4me3" in anchor else None
    if k4 is not None and float((k4 * valid).sum()) > 0:
        w = (k4.astype(np.float64) ** P["anchor.power"]) * valid
    n_genes = max(4, rng.poisson(P["annot.genes_per_mb"] * mb))
    tss = np.unique(rng.choice(n, size=n_genes, p=w / w.sum()))
    ng = tss.shape[0]
    strand = rng.choice([-1, 1], size=ng)
    glen = np.clip(rng.lognormal(math.log(P["annot.gene_len_median_bp"] / RES),
                                 P["annot.gene_len_sigma"], ng), 40, 40000).astype(np.int64)
    if "H3K36me3" in anchor:                    # the gene body lies on the side with more H3K36me3
        c36 = np.concatenate([[0.0], np.cumsum(anchor["H3K36me3"], dtype=np.float64)])
        right = c36[np.clip(tss + glen, 0, n)] - c36[tss]
        left = c36[tss] - c36[np.clip(tss - glen, 0, n)]
        strand = np.where(right > left, 1, np.where(left > right, -1, strand))
    end_other = np.clip(tss + strand * glen, 0, n - 1)
    g_start, g_end = np.minimum(tss, end_other), np.maximum(tss, end_other) + 1
    u = rng.random(ng)
    hk, pc = P["annot.frac_housekeeping"], P["annot.frac_pcg_target"]
    cls = np.where(u < hk, 0, np.where(u < hk + pc, 2, 1)).astype(np.int8)
    group = rng.integers(0, G, ng)
    level = rng.normal(0.0, P["cells.expr_sigma"], ng).astype(np.float32)
    pcd = np.maximum(rng.lognormal(math.log(P["annot.pc_domain_median_bp"] / RES), 0.6, ng),
                     20).astype(np.int64)
    # enhancers: near genes (Laplace offset) or anywhere weighted to A
    n_enh = max(4, rng.poisson(P["annot.enh_per_mb"] * mb))
    near = rng.random(n_enh) < P["annot.enh_near_gene_frac"]
    e_gene = np.where(near, rng.integers(0, ng, n_enh), -1)
    off = rng.laplace(0.0, P["annot.enh_gene_dist_bp"] / RES, n_enh).astype(np.int64)
    wa = np.exp(np.clip(comp, -10, 10)) * valid
    far = rng.choice(n, size=n_enh, p=wa / wa.sum())
    e_pos = np.clip(np.where(near, tss[np.maximum(e_gene, 0)] + off, far), 0, n - 1)
    enh_tracks = [t for t in ("H3K27ac", "H3K4me1") if t in anchor]
    if enh_tracks:
        we = sum(_rel(anchor[t], valid, 4) for t in enh_tracks).astype(np.float64)
        we = (we / (1.0 + (k4 if k4 is not None else 0.0))) ** P["anchor.power"] * valid
        if float(we.sum()) > 0:
            e_pos = rng.choice(n, size=n_enh, p=we / we.sum())
            j = np.clip(np.searchsorted(tss, e_pos), 1, max(ng - 1, 1))
            j = np.where(np.abs(tss[j - 1] - e_pos) < np.abs(tss[np.minimum(j, ng - 1)] - e_pos),
                         j - 1, np.minimum(j, ng - 1))
            near = near & (np.abs(tss[j] - e_pos) <= 5 * P["annot.enh_gene_dist_bp"] / RES)
            e_gene = np.where(near, j, -1)
    e_group = np.where(near & (cls[np.maximum(e_gene, 0)] > 0), group[np.maximum(e_gene, 0)],
                       rng.integers(0, G, n_enh))
    e_ubiq = rng.random(n_enh) < P["annot.enh_ubiquitous_frac"]
    e_amp = rng.lognormal(0.0, 0.5, n_enh).astype(np.float32)
    tad_u = rng.standard_normal((starts.shape[0], G)).astype(np.float32)
    bfield = coarse_field(rng, n, P["background.field_scale_bp"] / RES)
    return ChromAnnot(comp.astype(np.float32), comp_group, het_score.astype(np.float32), het_thr,
                      starts, tad_of_bin, ctcf, tss, g_start, g_end, strand, cls, group, level,
                      tad_of_bin[tss], pcd, e_pos, e_gene, e_group, e_ubiq, e_amp, tad_u, bfield)


# ------------------------------------------------------------------ cells

@dataclass
class Cell:
    index: int
    name: str
    group: int
    donor: str
    assays: list
    seed: int
    views: dict = field(default_factory=dict)       # assay -> list of setup dicts


def _logit(p):
    p = min(max(p, 1e-4), 1 - 1e-4)
    return math.log(p / (1 - p))


def cell_program(cell: Cell, an: ChromAnnot, P: dict, rng) -> tuple:
    """(gene on, gene level, enhancer active, enhancer primed, ctcf bound) of one cell."""
    g = cell.group
    in_g = an.g_group == g
    p_tis = np.where(in_g, _logit(P["cells.p_on_in_group"]), _logit(P["cells.p_on_out_group"]))
    p_tis = p_tis + P["cells.tad_coreg"] * an.tad_u[an.g_tad, g]
    logit = np.where(an.g_cls == 0, _logit(P["cells.p_on_housekeeping"]), p_tis)
    on = rng.random(logit.shape[0]) < 1 / (1 + np.exp(-logit))
    flip = rng.random(on.shape[0]) < P["cells.p_flip"]
    on = on ^ flip
    level = an.g_level + rng.normal(0, P["cells.cell_expr_sigma"], on.shape[0]).astype(np.float32)
    e_in = an.e_group == g
    p_act = np.where(an.e_ubiq, P["cells.p_enh_active_ubiq"],
                     np.where(e_in, P["cells.p_enh_active_in"], P["cells.p_enh_active_out"]))
    linked = an.e_gene >= 0
    gene_on = np.where(linked, on[np.maximum(an.e_gene, 0)], True)
    p_act = np.where(linked & ~gene_on, p_act * 0.3, p_act)
    active = rng.random(p_act.shape[0]) < p_act
    primed = ~active & (e_in | an.e_ubiq) & (rng.random(p_act.shape[0]) < P["cells.p_enh_primed"])
    bound = rng.random(an.ctcf.shape[0]) < P["cells.p_ctcf"]
    return on, level, active, primed, bound


def cell_fields(cell: Cell, an: ChromAnnot, feat: Feat, P: dict, rng) -> dict:
    """The component fields (float32 [n]) of one cell on one chromosome, plus `comp` and `cnv`."""
    n = feat.n
    on, level, active, primed, bound = cell_program(cell, an, P, rng)
    comp = (an.comp + P["cells.comp_group_weight"] * an.comp_group[cell.group]
            + P["cells.comp_cell_weight"] * coarse_field(rng, n, P["annot.comp_scale_bp"] / RES))
    amp = np.exp(0.5 * level).astype(np.float32)          # sqrt of expression
    F = {c: np.zeros(n, np.float32) for c in COMPONENTS}
    act = amp * np.exp(0.3 * np.clip(comp[an.g_tss], -3, 3))
    np.add.at(F["tss"], an.g_tss[on], act[on])
    pc_off = (an.g_cls == 2) & ~on
    np.add.at(F["biv"], an.g_tss[pc_off], 1.0)
    np.add.at(F["enh"], an.e_pos[active], an.e_amp[active])
    np.add.at(F["enh_weak"], an.e_pos[primed], 0.5 * an.e_amp[primed])
    np.add.at(F["ctcf"], an.ctcf[bound], 1.0)
    decay = P["annot.body5_decay_bp"] / RES
    for i in np.flatnonzero(on):
        s, e, a = int(an.g_start[i]), int(an.g_end[i]), float(amp[i])
        L = e - s
        F["body"][s:e] += a
        ramp = np.linspace(0.2, 1.0, L, dtype=np.float32)
        d = np.arange(L, dtype=np.float32)
        if an.g_strand[i] < 0:
            ramp, d = ramp[::-1], d[::-1]
        F["body3"][s:e] += a * ramp
        F["body5"][s:e] += a * np.exp(-d / decay)
    for i in np.flatnonzero(pc_off):
        t, h = int(an.g_tss[i]), int(an.g_pcd[i])
        F["pc"][max(0, t - h):t + h] += 1.0
    neg = np.maximum(-comp, 0.0)
    F["pc"] += 0.15 * neg
    het = an.het_score + 0.3 * coarse_field(rng, n, 200000 / RES) - 0.5 * (comp - an.comp)
    F["het"] = (het > an.het_thr).astype(np.float32)
    F["bcomp"] = neg.astype(np.float32)
    for c in ("body", "body3", "body5", "pc", "het"):
        F[c] = gauss_smooth(F[c], 3)
    cnv = np.exp(P["cells.cnv_sigma"] * coarse_field(rng, n, P["cells.cnv_scale_bp"] / RES))
    F["_comp"] = comp.astype(np.float32)
    F["_cnv"] = cnv.astype(np.float32)
    return F


#: the cell component whose mean over a segment selects the activity domains of an assay family
#: (transcription-coupled marks over expressed gene bodies, Polycomb and heterochromatin marks
#: over their repressive components, H3K4me1 over enhancer clusters)
DOMAIN_DRIVER = {"k36me3": ("body3",), "k79me2": ("body5",), "k79me1": ("body5", "body"),
                 "h4k20me1": ("body",), "k27me3": ("pc",), "k9me3": ("het",),
                 "k9me2": ("bcomp",), "k4me1": ("enh", "enh_weak")}


def domain_assays(P: dict) -> list:
    """Assays whose activity-domain weight is on (`emission.<assay>.dom` > 0)."""
    return [a for a in C.TRACKS if P.get(f"emission.{a}.dom", 0.0) > 0
            and FAMILY_OF[a] in DOMAIN_DRIVER]


def domain_segments(n: int, P: dict, assay: str, rng) -> np.ndarray:
    """Starts of a genome-tied partition of n bins into segments with log-normal lengths (median
    `dom.len_bins.<assay>`, log sd `dom.len_sigma`), clipped to 40-4000 bins (1-100 kb), with a
    random phase. Shared by every cell, so domain boundaries sit at the same loci in all cells."""
    med = float(np.clip(P[f"dom.len_bins.{assay}"], 40, 4000))
    k = int(n / med * 3) + 8
    lens = np.clip(rng.lognormal(math.log(med), P["dom.len_sigma"], k), 40, 4000).astype(np.int64)
    while lens.sum() < 2 * n:
        lens = np.concatenate([lens, lens])
    ends = np.cumsum(lens) - int(rng.integers(0, lens[0]))
    return np.concatenate([[0], ends[(ends > 0) & (ends < n)]]).astype(np.int64)


def domain_field(F: dict, starts: np.ndarray, assay: str, valid: np.ndarray, P: dict,
                 rng) -> np.ndarray:
    """Activity domains of one assay in one cell: the segments (`domain_segments`) with the
    highest mean of the cell's driver component (`DOMAIN_DRIVER`) x a log-normal selection noise
    (`dom.select_sd`) are on until they cover `dom.cov.<assay>` of the valid bins; each carries a
    log-normal amplitude (`dom.amp_sd`); edges are smoothed (`dom.edge_sd`). Returned with mean
    1 over the valid bins (float32)."""
    n = valid.shape[0]
    drv = sum(F[c] for c in DOMAIN_DRIVER[FAMILY_OF[assay]]).astype(np.float64)
    ends = np.concatenate([starts[1:], [n]])
    cs = np.concatenate([[0.0], np.cumsum(drv)])
    cv = np.concatenate([[0], np.cumsum(valid, dtype=np.int64)])
    lens = ends - starts
    mean = (cs[ends] - cs[starts]) / np.maximum(lens, 1)
    sd = P["dom.select_sd"]
    score = (mean + 1e-3 * float(drv.mean()) + 1e-12) * np.exp(sd * rng.standard_normal(lens.size))
    order = np.argsort(-score, kind="stable")
    nval = (cv[ends] - cv[starts])[order]
    target = P[f"dom.cov.{assay}"] * float(valid.sum())
    k = int(np.searchsorted(np.cumsum(nval), target)) + 1
    amp = np.zeros(lens.size)
    asd = P["dom.amp_sd"]
    amp[order[:k]] = np.exp(asd * rng.standard_normal(min(k, lens.size)) - 0.5 * asd * asd)
    D = gauss_smooth(np.repeat(amp, lens).astype(np.float32), P["dom.edge_sd"])
    m = float(D[valid].mean()) if valid.any() else 0.0
    return (D / max(m, 1e-9)).astype(np.float32)


def assay_signal(assay: str, F: dict, cache: dict, P: dict) -> np.ndarray:
    """Unnormalized signal: (floor + sum_c w[a,c] F_c) x exp(beta_a comp). The activity domains
    (`domain_field`) are mixed in by `_gen_cell`: signal = (1 - w) S / mean(S) + w D_a, with
    w = emission.<assay>.dom the domain share in [0, 1]."""
    width = P[f"width.{assay}"]
    s = np.full(F["tss"].shape[0], P.get(f"floor.{assay}", P["signal.floor"]), np.float32)
    for comp in COMPONENTS:
        w = P[f"emission.{assay}.{comp}"]
        if w == 0:
            continue
        if comp in IMPULSES:
            key = (comp, width)
            if key not in cache:
                cache[key] = gauss_smooth(F[comp], width) * (2.5 * max(width, 1.0))
            s += w * cache[key]
        else:
            s += w * F[comp]
    s *= np.exp(P[f"comp_beta.{assay}"] * np.clip(F["_comp"], -3, 3))
    return s


# ------------------------------------------------------------------ setups and lab effects

def view_effects(st: dict, P: dict, rng) -> dict:
    """The lab and platform effects of one view: (snr, gc_lin, gc_quad, frag_shift_bp) of its lab
    and (gc_lin, nb_mult) of its platform. A value the priors fix (`lab.<lab name>.<param>`,
    `platform.<id>.<param>`, e.g. measured on training rows) is used as it is. Every other value
    is drawn per view, so an unmeasured effect is a nuisance that no lab or platform label
    predicts (a fabricated effect is never tied to a real label).

    A fixed value may carry its measurement error: `<key>_se` (log scale for `snr` and
    `nb_size_mult`, else additive) adds a per-view normal draw with that SD (domain randomization
    within the measured uncertainty). Also drawn per view: `map_z_*`, the standard-normal shifts of
    the three measured mappability terms (`map_logmult`), and `ext_bp` / `frag_core_bp`, the
    pileup extension and the true fragment length (`draw_extension`)."""
    lab, plat = st["lab"], st["platform"]
    draws = {
        "snr": float(np.exp(rng.normal(0, P["lab.snr_sd"]))),
        "gc_lin": float(rng.normal(P["lab.gc_lin_mean"], P["lab.gc_lin_sd"])),
        "gc_quad": float(min(rng.normal(P["lab.gc_quad_mean"], P["lab.gc_quad_sd"]), 0.0)),
        "frag_shift_bp": float(rng.normal(0, P["lab.frag_sd_bp"])),
        "plat_gc_lin": float(rng.normal(0, P["platform.gc_lin_sd"])),
        "nb_mult": float(np.exp(rng.normal(0, P["platform.nb_size_mult_sd"]))),
        "antibody_unknown": float(st["kind"] == "blind"
                                  and rng.random() < P["setup.blind_antibody_unknown_frac"]),
    }
    keys = {"snr": f"lab.{lab}.snr", "gc_lin": f"lab.{lab}.gc_lin",
            "gc_quad": f"lab.{lab}.gc_quad", "frag_shift_bp": f"lab.{lab}.frag_shift_bp",
            "plat_gc_lin": f"platform.{plat}.gc_lin", "nb_mult": f"platform.{plat}.nb_size_mult"}
    if any(k.startswith("nuisance.") for k in P):     # version 6 (D18): clip each drawn effect
        from t412 import nuisance as NU               # to the measured real lab/platform range
        for k, param in NUISANCE_OF.items():
            draws[k] = NU.bound(draws[k], param, P)
    fx = {k: float(P.get(keys[k], v)) if k in keys else v for k, v in draws.items()}
    for k, key in keys.items():
        se = P.get(key + "_se", 0.0) if key in P else 0.0
        if se > 0:
            e = float(rng.normal(0, se))
            fx[k] = fx[k] * math.exp(e) if k in ("snr", "nb_mult") else fx[k] + e
    if any(k.startswith("nuisance.") for k in P):     # version 6 (D29): measured per-lab values
        for k, param in NUISANCE_OF.items():          # and their SE perturbations stay in range
            fx[k] = NU.bound(fx[k], param, P)
    fx["measured"] = ",".join(k for k in keys if keys[k] in P)
    for i, name in enumerate(("map_z_se", "map_z_pe", "map_z_sepe")):
        fx[name] = float(rng.standard_normal())
    fx.update(draw_extension(st, P, rng))
    return fx


def draw_extension(st: dict, P: dict, rng) -> dict:
    """Pileup extension (the xcor fragment-length estimate, `ext_bp`) and the true mean fragment
    length (`frag_core_bp`) of one ChIP view. With `ext.empirical` (priors_map.py, from the
    measured extsize of prior tracks): the lab median is the measured one
    (`lab.<lab>.ext_median_bp.<class>`, labs with >= 5 prior tracks in the class) or a per-view
    draw: class median x exp(N(0, ext.between_lab_logsd)), replaced with probability
    ext.lab_tail_frac by U(ext.tail_lo_bp, ext.tail_hi_bp) (the heavy upper tail of xcor
    estimates; no lab's value is planted). The view's core length is the lab median x
    exp(N(0, ext.within_lab_logsd)); the extension equals the core, except with probability
    ext.track_tail_frac, when it is a tail draw (an xcor failure: the fragments stay at the core).
    Without `ext.empirical` both are 0 and `_gen_view` keeps the version-2 rule."""
    cls = st.get("class", "")
    if P.get("ext.empirical", 0) < 0.5 or cls not in CLASSES or cls.startswith("accessibility"):
        return {"ext_bp": 0.0, "frag_core_bp": 0.0, "ext_measured": 0.0}
    key = f"lab.{st['lab']}.ext_median_bp.{cls}"
    tail = (P["ext.tail_lo_bp"], P["ext.tail_hi_bp"])
    if key in P:
        med, measured = P[key], 1.0
    elif rng.random() < P["ext.lab_tail_frac"]:
        med, measured = float(rng.uniform(*tail)), 0.0
    else:
        med = P[f"ext.{cls}.median_bp"] * math.exp(rng.normal(0, P["ext.between_lab_logsd"]))
        measured = 0.0
    core = float(np.clip(med * math.exp(rng.normal(0, P["ext.within_lab_logsd"])), 80, 500))
    ext = float(rng.uniform(*tail)) if rng.random() < P["ext.track_tail_frac"] else core
    return {"ext_bp": ext, "frag_core_bp": core, "ext_measured": measured}


def _setup(cls, lab, plat, rl, rt, kind):
    return {"lab": lab, "platform": plat, "read_length": int(rl), "run_type": rt, "kind": kind,
            "class": cls}


def draw_views(cls: str, n_views: int, vocab: dict, P: dict, rng, assay: str | None = None,
               alloc: dict | None = None) -> list:
    """Views of one track: view 0 a training-typical setup (count-weighted); then the blind setup
    with probability setup.blind_view_frac; the rest randomized (read length in READ_LENGTHS,
    both run types, any lab and single-term platform of the vocabulary) with probability
    setup.random_view_frac, else typical again. Setups are distinct within a track.
    Version 6 (`alloc`, an allocation.json dict): every view after view 0 is an allocation cell
    of `assay` (`gaptable.draw_setup`, which also draws the view's log2 depth in the cell's
    band); an assay with no allocation cell keeps the rule above."""
    if alloc is not None and assay is not None and any(c["assay"] == assay
                                                       for c in alloc["cells"]):
        from t412 import gaptable as GT
    else:
        GT = None
    typ = TYPICAL[cls]
    wt = np.array([P.get("setup_weight.{}.{}".format(cls, i), t[4]) for i, t in enumerate(typ)],
                  float)
    labs = list(vocab.get("lab", [])) or [t[0] for t in typ]
    plats = [p for p in vocab.get("platform", []) if "," not in p] or [t[1] for t in typ]
    views, seen = [], set()
    for v in range(n_views):
        for _ in range(50):
            if v == 0:
                t = typ[int(rng.choice(len(typ), p=wt / wt.sum()))]
                s = _setup(cls, t[0], t[1], t[2], t[3], "typical")
            elif GT is not None:
                d = GT.draw_setup(alloc, assay, rng)
                s = _setup(cls, d["lab"], d["platform"], d["read_length"], d["run_type"],
                           d["kind"])
                s["depth_log2"] = float(d["depth_log2"])
            elif v == 1 and rng.random() < P["setup.blind_view_frac"]:
                s = _setup(cls, *BLIND[cls], "blind")
            elif rng.random() < P["setup.random_view_frac"]:
                s = _setup(cls, labs[int(rng.integers(len(labs)))],
                           plats[int(rng.integers(len(plats)))],
                           READ_LENGTHS[int(rng.integers(len(READ_LENGTHS)))],
                           ("single-ended", "paired-ended")[int(rng.integers(2))], "random")
            else:
                t = typ[int(rng.choice(len(typ), p=wt / wt.sum()))]
                s = _setup(cls, t[0], t[1], t[2], t[3], "typical")
            key = (s["lab"], s["platform"], s["read_length"], s["run_type"])
            if key not in seen:
                seen.add(key)
                views.append(s)
                break
    return views


# ------------------------------------------------------------------ read simulation

ARMS = {"depth0.50": ("depth", "0.50"), "depth0.25": ("depth", "0.25"),
        "depth0.125": ("depth", "0.125"), "mapq0": ("mapq", "0"), "nodedup": ("nodedup", ""),
        # version 6, round 4: read-length crop of the same library (real arms crop36, crop50)
        "crop36": ("crop", "36"), "crop50": ("crop", "50")}


def crop_applies(st: dict, arm: str) -> bool:
    """A crop arm exists for a single-end view longer than the crop length. The real crop arms
    (the `readlen` reference of QC v2) are single-end only; a paired-end crop has no reference."""
    knob, value = ARMS[arm]
    return (knob == "crop" and st["run_type"] != "paired-ended"
            and int(st["read_length"]) > int(value))


def depth_applies(st: dict, arm: str, P: dict, cls: str) -> bool:
    """Round 7: `arms.depth_pe.<class>` = 0 drops the depth arms of the class's paired-end views
    (the real depth arms of that class are single-end only, so a paired-end depth pair has no
    real reference). No key: every view gets its depth arms, as before."""
    return not (ARMS[arm][0] == "depth" and st["run_type"] == "paired-ended"
                and float(P.get(f"arms.depth_pe.{cls}", 1.0)) < 0.5)


def _len_classes(mean_bp: float, sd_bp: float, k: int = 4) -> np.ndarray:
    q = (np.arange(k) + 0.5) / k
    z = np.sqrt(2) * _erfinv(2 * q - 1)
    return np.maximum(mean_bp + sd_bp * z, 50.0)


def _erfinv(y):
    a = 0.147
    ln = np.log(1 - y * y)
    t = 2 / (np.pi * a) + ln / 2
    return np.sign(y) * np.sqrt(np.sqrt(t * t - ln / a) - t)


class ViewSim:
    """Reads of one view on one chromosome: draws the fragment (or cut) units once, so the base
    counts, the halves and every arm are consistent (halves sum to counts; depth arms are
    binomial subsets; mapq0 / nodedup add reads to the base)."""

    def __init__(self, cls: str, lam: np.ndarray, lam_lost: np.ndarray, nb_size: float,
                 paired: bool, frag_mean: float, frag_sd: float, ext_bp: float, rng,
                 dup_rate: float | None = None, dup_exp: float = 0.0,
                 dedup_positions: float = 0.0, pe_mult: float = 100.0,
                 thin_after_dedup: bool = False, size_fn=None, zi: float = 0.0,
                 pairs: list | None = None, dup_mix: float = 1.0, dup_k: float = 0.0,
                 dup_map: np.ndarray | None = None, dup_same_strand: bool = False):
        """size_fn (version 6, noise.model = "trend"): coverage mean -> NB dispersion phi of the
        coverage counts (`noisefit.phi_trend`). The unit size per bin is then set so that the
        coverage, a weighted sum of units over the kernel (`_kernel_moments`), has that
        dispersion; it replaces the constant nb_size. zi > 0: each bin's units are zeroed with
        probability zi (zero inflation).

        pairs (round 5, paired-end accessibility views with `access.pair.<cls>.*` keys): a list
        of (mate offset in bins, weight). The unit is then a fragment with two cuts D bins apart
        (centred on the unit's bin), each covering 6 bins, so thinning, the halves and dedup act
        on both cuts together, as in the real arms (`align_views.thin_nested`, spr in paired-end
        mode). Fragments are drawn at half the cut rate, split over the offset classes by weight
        with one NB p per bin; the size is set from the fragment kernel moments, so the NB part
        of the coverage dispersion is the fitted phi(M), and the mates add the overlap Poisson
        term (S2 - S1) / (S1 M), as for paired-end ChIP (the ATAC noise fit is the DNase-like
        class fit, with no paired-end pair). None: independent cuts, as before (bit-exact)."""
        self.cls, self.paired, self.rng = cls, paired, rng
        # version 5 (covfx depth): depth arms thin the deduplicated base units (cached at the
        # first base call), so each depth arm is a nested subset of the base, as in real arms
        self.thin_after = bool(thin_after_dedup)
        self._base_dd = None
        # round 4: crop arm -> per-bin kept share of the units at the shorter read length
        self.crop = {}
        # deduplication cap (0 = off): a bin holds `dedup_positions` distinct 5' positions per
        # strand; n reads keep Binomial(P, 1 - exp(-n / P)) distinct ones
        self.dedup_P = float(dedup_positions)
        self.pe_mult = float(pe_mult)
        self.dup_rate = DUP_RATE[0] if dup_rate is None else float(dup_rate)
        # duplicate weight per bin ~ (local rate)^dup_exp, rate-weighted mean 1
        self.dup_w = None
        if dup_exp > 0:
            r = lam / max(float(lam.mean()), 1e-12)
            w = np.power(np.maximum(r, 1e-6), dup_exp)
            self.dup_w = (w / max(float((w * lam).sum() / max(lam.sum(), 1e-12)), 1e-12)
                          ).astype(np.float32)
            # round 7 (`dup.mix.<class>` < 1): only a share of the duplicates follows the local
            # rate, the rest follow the reads (weight 1); the rate-weighted mean stays 1
            if dup_mix < 1.0:
                self.dup_w = ((1.0 - dup_mix) + dup_mix * self.dup_w).astype(np.float32)
        # round 8 (`dup.map.<class>.<s>`): per-bin weight of the duplicate rate by mappability
        # stratum; the product is renormalized to a rate-weighted mean of 1, so the arm's
        # duplicate total is unchanged
        if dup_map is not None:
            w = (np.ones(lam.shape[0], np.float64) if self.dup_w is None
                 else self.dup_w.astype(np.float64)) * np.asarray(dup_map, np.float64)
            m = float((w * lam).sum() / max(float(lam.sum()), 1e-12))
            self.dup_w = (w / max(m, 1e-12)).astype(np.float32)
        # round 8 (`dup.same_strand` = 1): a PCR copy of a single-end read keeps its strand;
        # before, each copy drew its strand anew, which put reads where the parent had none
        self.dup_same_strand = bool(dup_same_strand)
        # round 7 (`dup.cluster_size.<class>` > 0): PCR copies per kept unit ~ NB(mean rate x w,
        # size k), so a bin's copies are NB(rate w u, k u); 0: Poisson(rate w u), as before
        self.dup_k = float(dup_k)
        self.access = cls.startswith("accessibility")
        self.idx = np.arange(lam.shape[0])
        self.pairs = bool(pairs) and self.access and paired
        self.kw = None                                  # class weights (None: equal)
        if self.pairs:
            wsum = float(sum(w for _, w in pairs))
            self.kernels, self.kw = [], []
            for d, w in pairs:
                d = int(d)
                h = d // 2
                self.kernels.append(((-h - 3, -h + 2), (d - h - 3, d - h + 2)))
                self.kw.append(float(w) / wsum)
            lf = lam / 2.0                              # fragments: two cuts each
            if size_fn is None:
                self.units = [nb_draw(rng, lf * w, nb_size * w) for w in self.kw]
            else:
                size = self._trend_size(lf, size_fn)
                self.units = [nb_draw_bins(rng, lf * w, size * w) for w in self.kw]
            self.lost = [rng.poisson(lam_lost / 2.0 * w) for w in self.kw]
        elif self.access:
            self.kernels = [((-3, 2), None)]
            if size_fn is None:
                self.units = [nb_draw(rng, lam, nb_size)]
            else:                                   # a cut covers 6 bins (kernel -3..2)
                self.units = [nb_draw_bins(rng, lam, self._trend_size(lam, size_fn))]
            self.lost = [rng.poisson(lam_lost)]
        else:
            e = max(1, int(round(ext_bp / RES)))
            K = 4
            self.kernels = []
            for Lk in _len_classes(frag_mean, frag_sd, K):
                h = int(round(Lk / 2 / RES))
                self.kernels.append(((-h, -h + e - 1), (h - e + 1, h)))
            # size / K per class: the K classes then sum to NB(lam, nb_size) per bin
            if size_fn is None:
                self.units = [nb_draw(rng, lam / K, nb_size / K) for _ in range(K)]
            else:       # one p per bin, so the K classes still sum to NB(lam, size) per bin
                size = self._trend_size(lam, size_fn)
                self.units = [nb_draw_bins(rng, lam / K, size / K) for _ in range(K)]
            self.lost = [rng.poisson(lam_lost / K) for _ in range(K)]
        if zi > 0:
            zero = rng.random(lam.shape[0]) < zi
            self.units = [np.where(zero, 0, u) for u in self.units]
        # strand split for SE ChIP (each fragment gives one read, + or -)
        self.plus = ([rng.binomial(u, 0.5) for u in self.units]
                     if not self.access and not paired else None)

    def _kernel_moments(self, paired: bool | None = None) -> tuple:
        """(S1, S2): the mean over the length classes of the sum, and of the sum of squares, of
        the expected weight w_j of a unit at offset j in one bin's coverage. A DNase/ATAC cut
        and each PE mate add 1 over its window; an SE fragment adds its read to one strand
        window, so 1/2 to each in expectation (both where the windows overlap). `paired`
        overrides the view's run type (False: the same fragments read single-end)."""
        pe = self.paired if paired is None else paired
        s1 = s2 = 0.0
        kw = self.kw or [1.0 / len(self.kernels)] * len(self.kernels)
        for (kp, km), q in zip(self.kernels, kw):
            w = {}
            for win, c in ((kp, 1.0 if (self.access or pe) else 0.5),
                           (km, (1.0 if self.pairs else 0.0) if self.access
                            else (1.0 if pe else 0.5))):
                if win is None or c == 0:
                    continue
                for j in range(win[0], win[1] + 1):
                    w[j] = w.get(j, 0.0) + c
            if self.kw is None:
                s1 += sum(w.values())
                s2 += sum(x * x for x in w.values())
            else:
                s1 += q * sum(w.values())
                s2 += q * sum(x * x for x in w.values())
        if self.kw is None:
            k = len(self.kernels)
            return s1 / k, s2 / k
        return s1, s2

    def _trend_size(self, lam: np.ndarray, phi_fn) -> np.ndarray:
        """Unit NB size per bin so that the coverage of these fragments, read single-end (mean
        M = S1 lam, locally flat rate), has the dispersion phi_fn(M), i.e. (var - M) / M^2: the
        unit overdispersion lam^2 / size enters as S2 lam^2 / size, so
        size = S2 / (S1^2 phi_fn(M)). With every w_j = 1 over c bins (DNase/ATAC) this is
        `noisefit.units_size(lam, c, a0, a1)`.

        Paired-end ChIP uses the single-end moments of the same fragments. Real tracks count
        each tagAlign line, so both mates of a PE fragment, each extended by the fragment
        length (`tools/onion_data/extended_counts.py`, EXT_RULE): a fragment adds 2 to the bins
        both mates cover. The noise fit saw almost only single-end pairs (every histone pair;
        8 of 10 control pairs), so phi holds no mate doubling. The pileup (`_cover`) adds the
        doubling once, as in the real PE tracks."""
        s1, s2 = self._kernel_moments(False if not self.access else None)
        mu = s1 * np.asarray(lam, np.float64)
        return s2 / (s1 * s1 * np.maximum(np.asarray(phi_fn(mu), np.float64), 1e-8))

    def _cover(self, units: list, plus: list | None) -> np.ndarray:
        y = np.zeros(self.idx.shape[0], np.int64)
        for j, (kp, km) in enumerate(self.kernels):
            u = units[j]
            if self.access:
                y += shifted_box(u, kp[0], kp[1], self.idx)
                if self.pairs:
                    y += shifted_box(u, km[0], km[1], self.idx)
            elif self.paired:
                y += shifted_box(u, kp[0], kp[1], self.idx) + shifted_box(u, km[0], km[1],
                                                                          self.idx)
            else:
                p = plus[j]
                y += shifted_box(p, kp[0], kp[1], self.idx) + shifted_box(u - p, km[0], km[1],
                                                                          self.idx)
        return y

    def _dedup(self, units: list, plus: list | None) -> tuple:
        """Cap the reads per bin by the distinct read positions (dedup on). Single-end ChIP: per
        strand, P positions; paired-end: P x pe_mult (pairs of ends); DNase/ATAC cuts: 2P. The
        kept share of the summed length classes is split back over the classes binomially."""
        if self.dedup_P <= 0:
            return units, plus
        rng = self.rng

        def sat(n, P):
            q = -np.expm1(-n / P)
            return rng.binomial(np.int64(max(1, round(P))), q)

        def split(parts, kept):
            tot = sum(parts)
            r = np.where(tot > 0, kept / np.maximum(tot, 1), 0.0)
            out, left = [], kept.copy()
            for j, u in enumerate(parts):
                k = left if j == len(parts) - 1 else np.minimum(rng.binomial(u, np.clip(r, 0, 1)), left)
                out.append(k)
                left = left - k
            return out
        if plus is not None:                                    # SE ChIP: per strand
            minus = [u - p for u, p in zip(units, plus)]
            kp = split(plus, sat(sum(plus), self.dedup_P))
            km = split(minus, sat(sum(minus), self.dedup_P))
            return [a + b for a, b in zip(kp, km)], kp
        P = 2 * self.dedup_P if self.access else self.dedup_P * self.pe_mult
        return split(units, sat(sum(units), P)), None

    def _base(self) -> tuple:
        """The deduplicated base units (and plus strand), drawn once and cached."""
        if self._base_dd is None:
            self._base_dd = self._dedup(self.units, self.plus)
        return self._base_dd

    def reads(self, units: list) -> int:
        """Read lines of these units: a DNase/ATAC cut is one line; a PE ChIP fragment two; a
        paired accessibility fragment (round 5) two."""
        s = int(sum(int(u.sum()) for u in units))
        return 2 * s if (self.paired and (not self.access or self.pairs)) else s

    def files(self, arm: str | None) -> tuple:
        """(counts, pr1, pr2, reads on this chromosome) of the base view or an arm."""
        rng = self.rng
        units, plus = self.units, self.plus
        deduped = False
        if self.thin_after and (arm is None or ARMS[arm][0] in ("depth", "crop")):
            units, plus = self._base()
            deduped = True
        if arm is not None:
            knob, value = ARMS[arm]
            if knob == "depth" and deduped:
                q = float(value)
                if plus is not None:
                    bu, bp = units, plus
                    plus = [rng.binomial(p, q) for p in bp]
                    units = [p + rng.binomial(u - p0, q) for p, u, p0 in zip(plus, bu, bp)]
                else:
                    units = [rng.binomial(u, q) for u in units]
            elif knob == "depth":
                q = float(value)
                if plus is not None:
                    plus = [rng.binomial(p, q) for p in plus]
                    units = [p + rng.binomial(u - p0, q) for p, u, p0 in
                             zip(plus, self.units, self.plus)]
                else:
                    units = [rng.binomial(u, q) for u in units]
            elif knob == "crop":
                # reads that no longer map uniquely at the shorter length drop out: each unit is
                # kept with m(crop length) / m(view length) of its start bin (map_table)
                r = self.crop[arm]
                if plus is not None:
                    bu, bp = units, plus
                    plus = [rng.binomial(p, r) for p in bp]
                    units = [p + rng.binomial(u - p0, r) for p, u, p0 in zip(plus, bu, bp)]
                else:
                    units = [rng.binomial(u, r) for u in units]
            elif knob == "mapq":
                add = self.lost
                units = [u + a for u, a in zip(units, add)]
                if plus is not None:
                    plus = [p + rng.binomial(a, 0.5) for p, a in zip(plus, add)]
            elif plus is not None and self.dup_same_strand:         # nodedup, SE ChIP
                w = 1.0 if self.dup_w is None else self.dup_w
                ap, am = [], []
                for u, p in zip(units, plus):
                    for side, out in ((p, ap), (u - p, am)):
                        if self.dup_k > 0:
                            out.append(dup_copies(rng, self.dup_rate * side * w,
                                                  self.dup_k * side))
                        else:
                            out.append(rng.poisson(self.dup_rate * side * w))
                units = [u + a + b for u, a, b in zip(units, ap, am)]
                plus = [p + a for p, a in zip(plus, ap)]
            else:                                                   # nodedup
                w = 1.0 if self.dup_w is None else self.dup_w
                if self.dup_k > 0:
                    add = [dup_copies(rng, self.dup_rate * u * w, self.dup_k * u) for u in units]
                else:
                    add = [rng.poisson(self.dup_rate * u * w) for u in units]
                units = [u + a for u, a in zip(units, add)]
                if plus is not None:
                    plus = [p + rng.binomial(a, 0.5) for p, a in zip(plus, add)]
        if not deduped and (arm is None or ARMS[arm][0] != "nodedup"):
            units, plus = self._dedup(units, plus)
        h_units = [rng.binomial(u, 0.5) for u in units]
        if plus is not None:
            h_plus = [rng.binomial(p, 0.5) for p in plus]
            h_units = [hp + rng.binomial(u - p, 0.5) for hp, u, p in zip(h_plus, units, plus)]
        else:
            h_plus = None
        counts = self._cover(units, plus)
        pr1 = self._cover(h_units, h_plus)
        return counts, pr1, counts - pr1, self.reads(units)


DUP_RATE = [0.1]


def dup_copies(rng, mean: np.ndarray, size: np.ndarray) -> np.ndarray:
    """PCR copies of a bin's units: NB(mean, size) where size > 0, else 0 (no unit, no copy)."""
    mean = np.asarray(mean, np.float64) * np.ones_like(size, np.float64)
    size = np.asarray(size, np.float64)
    out = np.zeros(size.shape, np.int64)
    m = (size > 0) & (mean > 0)
    if m.any():
        out[m] = rng.negative_binomial(size[m], size[m] / (size[m] + mean[m]))
    return out


# ------------------------------------------------------------------ generation

@dataclass
class Ctx:
    root: Path
    feats: dict
    annots: dict
    P: dict
    arms: list
    vocab: dict
    biology: str = "planted"
    counts_root: str = ""
    eta: dict | None = None                     # average biology: chrom -> track -> eta


_CTX: Ctx | None = None


def _write_h5(path: Path, arrays: dict, mid: str, depth: float, frags: float, attrs: dict):
    path.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(path, "w") as f:
        for chrom, v in arrays.items():
            f.create_dataset(chrom, data=np.minimum(v, 2 ** 32 - 1).astype(np.uint32),
                             chunks=(min(4096, v.size),), compression="gzip", track_times=False)
        f.attrs.update({"schema": 1, "measurement_id": mid, "depth_reads": depth,
                        "depth_fragments": frags, "resolution": RES,
                        "counting_rule": "synthetic (tools/t412/synthgen.py): ENCODE/MACS2 "
                                         "pileup at bin centres", **attrs})


def _jitter(rng, n: int, sd: float, P: dict) -> np.ndarray | float:
    """exp of a smooth field with log sd `sd` (correlation length signal.jitter_scale_bp)."""
    if sd <= 0:
        return 1.0
    return np.exp(sd * coarse_field(rng, n, P["signal.jitter_scale_bp"] / RES)
                  - 0.5 * sd * sd).astype(np.float32)


def _gen_cell(cell: Cell) -> list:
    ctx = _CTX
    P, feats = ctx.P, ctx.feats
    chroms = list(feats)
    rng = np.random.default_rng([cell.seed, 1])
    S, acc, cnv, comp = {}, {}, {}, {}
    dom = [a for a in domain_assays(P) if a in cell.assays]
    if ctx.biology == "average":
        return _gen_cell_average(cell)
    for ci, c in enumerate(chroms):
        F = cell_fields(cell, ctx.annots[c], feats[c], P, rng)
        for a in dom:                           # own stream: the main draws stay as before
            F[f"_dom.{a}"] = domain_field(F, ctx.annots[c].dom_seg[a], a, feats[c].valid, P,
                                          np.random.default_rng([cell.seed, 3, ci,
                                                                 C.TRACK_INDEX[a]]))
        cache = {}
        S[c] = {a: assay_signal(a, F, cache, P) * _jitter(rng, feats[c].n,
                                                          P["signal.assay_jitter_sd"], P)
                for a in cell.assays if a != C.CONTROL}
        v = feats[c].valid
        for a in dom:                           # activity domains take the share w of the signal
            w = min(max(P[f"emission.{a}.dom"], 0.0), 1.0)
            m = float(S[c][a][v].mean()) if v.any() else 1.0
            S[c][a] = ((1.0 - w) * S[c][a] / max(m, 1e-9) + w * F[f"_dom.{a}"]).astype(np.float32)
        if ctx.biology == "shifted":            # control: each assay moved by its own offset
            n = feats[c].n
            S[c] = {a: np.roll(s, int(rng.integers(n // 4, max(n // 4 + 1, 3 * n // 4))))
                    for a, s in S[c].items()}
        acc[c] = (gauss_smooth(F["tss"], 4) + gauss_smooth(F["enh"], 4)
                  + 0.5 * gauss_smooth(F["ctcf"], 4))
        cnv[c], comp[c] = F["_cnv"], F["_comp"]
        del F, cache
    vsum = sum(int(feats[c].valid.sum()) for c in chroms)

    def gmean(arrs):
        return sum(float(arrs[c][feats[c].valid].sum()) for c in chroms) / max(vsum, 1)

    # open-chromatin share of the input background: scaled to 1 at the 99.5th percentile of
    # valid bins and capped there, so input is at most (1 + open_bias) x enriched at open sites
    # (version 2 divided by the mean of a sparse impulse field, which made input peaks of 10-100x)
    q = float(np.quantile(np.concatenate([acc[c][feats[c].valid] for c in chroms]),
                          P["background.open_q"]))
    for c in chroms:
        acc[c] = np.minimum(acc[c] / max(q, 1e-9), 1.0).astype(np.float32)
    for a in [a for a in cell.assays if a != C.CONTROL]:
        m = gmean({c: S[c][a] for c in chroms})
        for c in chroms:
            S[c][a] /= max(m, 1e-9)
    rows, pairs = [], []
    ctrl_mid = {}
    order = sorted(cell.assays, key=lambda a: a != C.CONTROL)      # control first
    for a in order:
        cls = C.assay_class(a)
        tmids = []
        for v, st in enumerate(cell.views[a]):
            r, mids = _gen_view(cell, a, cls, v, st, S, acc, cnv, rng, ctrl_mid)
            rows += r
            tmids += mids
            if a == C.CONTROL:
                ctrl_mid[v] = mids[0]
        by = {r["measurement_id"]: r for r in rows}
        for ma in tmids:
            for mb in tmids:
                if ma == mb:
                    continue
                ra, rb = by[ma], by[mb]
                diff = [k for k in ("lab", "platform", "read_length", "run_type", "arm_knob",
                                    "arm_value") if ra[k] != rb[k]]
                sub = int(rb["reads_subset_of"] == ma or ra["reads_subset_of"] == mb)
                pairs.append({"pair_id": "", "a": ma, "b": mb, "rung": "synthetic", "assay": a,
                              "cell": cell.name, "knobs_differing": ",".join(diff),
                              "subset_pair": str(sub), "split": "train", "never_trained": "0"})
    return [rows, pairs]


def _cell_rows(cell, S, acc, cnv, rng) -> list:
    """Views of every assay of a cell (control first) and the view pairs within each track."""
    rows, pairs = [], []
    ctrl_mid = {}
    order = sorted(cell.assays, key=lambda a: a != C.CONTROL)      # control first
    for a in order:
        cls = C.assay_class(a)
        tmids = []
        for v, st in enumerate(cell.views[a]):
            r, mids = _gen_view(cell, a, cls, v, st, S, acc, cnv, rng, ctrl_mid)
            rows += r
            tmids += mids
            if a == C.CONTROL:
                ctrl_mid[v] = mids[0]
        by = {r["measurement_id"]: r for r in rows}
        for ma in tmids:
            for mb in tmids:
                if ma == mb:
                    continue
                ra, rb = by[ma], by[mb]
                diff = [k for k in ("lab", "platform", "read_length", "run_type", "arm_knob",
                                    "arm_value") if ra[k] != rb[k]]
                sub = int(rb["reads_subset_of"] == ma or ra["reads_subset_of"] == mb)
                pairs.append({"pair_id": "", "a": ma, "b": mb, "rung": "synthetic", "assay": a,
                              "cell": cell.name, "knobs_differing": ",".join(diff),
                              "subset_pair": str(sub), "split": "train", "never_trained": "0"})
    return [rows, pairs]


def enrich_logsd(P: dict, assay: str) -> float:
    """Log SD of the library enrichment s_l of an assay: `library.enrich_logsd.<class>` when the
    priors set it (version 5: measured per class), else `library.enrich_logsd`."""
    return float(P.get(f"library.enrich_logsd.{C.assay_class(assay)}", P["library.enrich_logsd"]))


def _gen_cell_average(cell: Cell) -> list:
    """Average biology (GENERATOR.md): the ground truth of assay a is eta_a, the training
    Average with mean 1; a library is eta_a x a smooth log-normal field z_l, with its own
    enrichment strength s_l = exp(Normal(0, library.enrich_logsd)) applied around the
    background in `_gen_view`. The typical setup's kept fraction is divided out, so the view's
    own mappability applies once. The background is the control's eta."""
    ctx = _CTX
    P, feats, eta = ctx.P, ctx.feats, ctx.eta
    chroms = list(feats)
    rng = np.random.default_rng([cell.seed, 11])
    S, acc, cnv = {}, {}, {}
    cell.lib_s = {a: float(math.exp(rng.normal(0.0, enrich_logsd(P, a))))
                  for a in cell.assays if a != C.CONTROL}
    fl = P["average.map_typ_floor"]
    var = P.get("library.var_model", "")
    for ci, c in enumerate(chroms):
        ft = feats[c]
        S[c] = {}
        for a in cell.assays:
            if a == C.CONTROL:
                continue
            cls = C.assay_class(a)
            mt = mappability(ft, int(P[f"map.typ_len.{cls}"]), P[f"map.typ_pe.{cls}"] > 0.5, P, cls)
            if var:     # version 6: fitted library field, or none (the Average alone)
                field = _libvar_field(cell, a, ci, eta[c][a], ft.valid, P)
            else:
                field = _jitter(rng, ft.n, P["signal.assay_jitter_sd"], P)
            S[c][a] = (sharpen(eta[c][a], P, a) / np.maximum(mt, fl) * field).astype(np.float32)
        ctrl = eta[c].get(C.CONTROL)
        mt = mappability(ft, int(P["map.typ_len.narrow_histone"]),
                         P["map.typ_pe.narrow_histone"] > 0.5, P, "narrow_histone")
        cnv[c] = ((ctrl if ctrl is not None else ft.valid.astype(np.float32))
                  / np.maximum(mt, fl)).astype(np.float32)
        if var == "fitted" and ctrl is not None and C.CONTROL in cell.assays:
            # the cell's input library varies around the control Average as real inputs do
            cnv[c] = (cnv[c] * _libvar_field(cell, C.CONTROL, ci, ctrl, ft.valid, P)
                      ).astype(np.float32)
        acc[c] = np.zeros(ft.n, np.float32)
    vsum = sum(int(feats[c].valid.sum()) for c in chroms)
    for a in [a for a in cell.assays if a != C.CONTROL]:
        m = sum(float(S[c][a][feats[c].valid].sum()) for c in chroms) / max(vsum, 1)
        for c in chroms:
            S[c][a] /= max(m, 1e-9)
    return _cell_rows(cell, S, acc, cnv, rng)


def sharpen(eta_a: np.ndarray, P: dict, a: str) -> np.ndarray:
    """Round 8 (`average.sharpen.<assay>` = g): the library's ground truth is eta^g instead of
    eta, so peaks stand higher over the background and the log signal stays linear in log eta.
    The scale is set by the per-assay mean normalization of `_gen_cell_average`. No key, or
    g = 1: eta itself (bit-exact)."""
    g = float(P.get(f"average.sharpen.{a}", 1.0))
    if g == 1.0:
        return eta_a
    return np.power(np.maximum(np.asarray(eta_a, np.float64), 0.0), g)


def libvar_on(P: dict, a: str) -> bool:
    """Round 4 of version 6: `library.var_only.<assay>` = 1 restricts the fitted library field
    to the listed assays (the rest get 1.0, the Average alone). No such key: every assay, as
    before (bit-exact). The field keeps its own random stream, so the listed assays draw the same
    field as under the unrestricted model."""
    only = [k for k, v in P.items() if k.startswith("library.var_only.")
            and isinstance(v, float) and v > 0.5]
    return not only or f"library.var_only.{a}" in only


def _libvar_field(cell: Cell, a: str, ci: int, eta_a: np.ndarray, valid: np.ndarray,
                  P: dict):
    """Version 6 library field of (cell, assay) on chromosome ci: `libvar.draw` with the
    assay's fitted parameters under library.var_model = "fitted", 1.0 under "off". Its own
    random stream ([cell.seed, 13, ci, track]), so "fitted" and "off" share every other draw."""
    if P["library.var_model"] == "off":
        return 1.0
    if not libvar_on(P, a):
        return 1.0
    from t412 import libvar as LV
    rng = np.random.default_rng([cell.seed, 13, ci, C.TRACK_INDEX[a]])
    return LV.draw(rng, eta_a, valid, P[f"library.peak_logsd.{a}"],
                   P[f"library.peak_scale_bp.{a}"], P[f"library.field_logsd.{a}"],
                   P[f"library.field_scale_bp.{a}"], res=RES)


def mapq0_lost(P: dict, cls: str, lam, lam0, mp, ft: Feat) -> np.ndarray:
    """Rate of the reads the MAPQ filter removed (added back by the mapq0 arm). Version 4
    (`map.mapq_param_set` = ""): lam0 (1 - m). covfx mapq ("calibrated" | "least_squares"):
    q0_local[s] lam(i) + q0_uniform[s] mean(lam), mean over the valid bins of the chromosome,
    with the `_cal` (k-scaled) or the least-squares values."""
    qset = P.get("map.mapq_param_set", "")
    if not qset:
        return lam0 * (1 - mp)
    sfx = {"calibrated": "_cal", "least_squares": ""}[qset]
    q_loc = np.array([P[f"map.q0_local{sfx}.{cls}.{i}"] for i in range(N_MAP)], np.float32)
    q_uni = np.array([P[f"map.q0_uniform{sfx}.{cls}.{i}"] for i in range(N_MAP)], np.float32)
    lbar = float(lam[ft.valid].mean()) if ft.valid.any() else 0.0
    lost = (q_loc[ft.mapcls] * lam + q_uni[ft.mapcls] * lbar) * ft.valid
    g = q0_gc_weights(P, cls)
    if g is not None and ft.valid.any():
        # round 7: the lost reads of GC decile b (deciles of the chromosome's valid bins) scale
        # by map.q0_gc.<class>.<b>, renormalized so the chromosome's lost total is unchanged
        gcb = gc_deciles(ft)
        tot = float(lost.sum())
        new = lost * g[gcb]
        s = float(new.sum())
        lost = (new * (tot / s)).astype(lost.dtype) if s > 0 else lost
    m = stratum_weights(P, f"map.q0_map.{cls}")
    if m is not None and ft.valid.any():
        # round 8: then the lost reads of mappability stratum s scale by map.q0_map.<class>.<s>,
        # renormalized the same way
        tot = float(lost.sum())
        new = lost * m[ft.mapcls]
        s = float(new.sum())
        lost = (new * (tot / s)).astype(lost.dtype) if s > 0 else lost
    return lost


def dup_map_bins(P: dict, cls: str, ft: Feat):
    """Round 8: per-bin duplicate weight `dup.map.<class>.<stratum of the bin>`, or None."""
    m = stratum_weights(P, f"dup.map.{cls}")
    if m is None or ft.mapcls is None:
        return None
    return m[ft.mapcls]


def stratum_weights(P: dict, prefix: str):
    """Round 8: the N_MAP mappability-stratum weights `<prefix>.<s>`, or None when the priors do
    not set all of them (then the output is that of round 7, bit-exact)."""
    k = [f"{prefix}.{s}" for s in range(N_MAP)]
    if not all(x in P for x in k):
        return None
    return np.array([float(P[x]) for x in k], np.float64)


def q0_gc_weights(P: dict, cls: str):
    """Round 7: the 10 GC-decile weights `map.q0_gc.<class>.<b>` of the MAPQ-0 lost reads, or
    None when the class has none (version-6 round-6 output)."""
    k = [f"map.q0_gc.{cls}.{b}" for b in range(10)]
    if not all(x in P for x in k):
        return None
    return np.array([float(P[x]) for x in k], np.float64)


def gc_deciles(ft: Feat) -> np.ndarray:
    """GC decile (0..9) of every bin, cut at the deciles of the valid bins' GC fraction, as QC v2
    bins GC (`realism.load_features`, one chromosome)."""
    gc = np.asarray(ft.gc, np.float64)
    cuts = np.quantile(gc[ft.valid], np.arange(1, 10) / 10)
    return np.searchsorted(cuts, gc, side="right").astype(np.int64)


def access_pairs(P: dict, cls: str) -> list | None:
    """Round 5 of version 6: the mate-offset classes of a paired-end accessibility class,
    [(offset in bins, weight)], from `access.pair.<cls>.n` and `access.pair.<cls>.{d,w}.<j>`
    (fitted from real pseudoreplicate halves: cruxvault/results/t412_v6_r5/atac_pairs.py). No
    key (or n = 0): None, the independent cuts of before."""
    n = int(P.get(f"access.pair.{cls}.n", 0.0))
    if n <= 0 or not cls.startswith("accessibility"):
        return None
    return [(int(P[f"access.pair.{cls}.d.{j}"]), float(P[f"access.pair.{cls}.w.{j}"]))
            for j in range(n)]


def gc_assay_term(P: dict, a: str, avg: bool) -> float:
    """The assay's GC term added to every view's GC slope. Default: `gc_lin.<assay>`, calibrated
    on planted biology, which has no GC response of its own. Round 3 of version 6
    (`gc.average_residual` = 1, average biology only): the Average already carries the mean GC
    response of real tracks, so the term is only the measured residual `gc_resid.<assay>` = median
    real gc_slope - the Average's own gc_slope (chr21; cruxvault/results/t412_v6_r3)."""
    if avg and P.get("gc.average_residual", 0.0) > 0.5:
        return float(P.get(f"gc_resid.{a}", 0.0))
    return float(P.get(f"gc_lin.{a}", 0.0))


def _gen_view(cell, a, cls, v, st, S, acc, cnv, rng, ctrl_mid):
    ctx = _CTX
    P, feats = ctx.P, ctx.feats
    chroms = list(feats)
    fx = st["fx"]
    lab = fx
    plat = {"gc_lin": fx["plat_gc_lin"], "nb_mult": fx["nb_mult"]}
    paired = st["run_type"] == "paired-ended"
    depth = float(2 ** rng.normal(P[f"depth.{cls}.log2_mean"], P[f"depth.{cls}.log2_sd"]))
    if "depth_log2" in st:                      # version 6: an allocation cell fixes the depth
        depth = float(2 ** st["depth_log2"])
    if st["kind"] == "blind":
        depth = min(depth, 50e6)
    access = cls.startswith("accessibility")
    lines = 2 if (paired and not access) else 1          # read lines per simulated unit
    units_total = depth / lines
    frag_per_read = 0.5 if (paired and cls != "accessibility_dnase") else 1.0
    avg = ctx.biology == "average"
    if avg:     # enrichment k = s_l x lab snr x view jitter, applied around the background
        f = 0.0 if a == C.CONTROL else 1.0
        k_enr = (cell.lib_s.get(a, 1.0) * lab["snr"] * math.exp(rng.normal(0, P["view.snr_sd"]))
                 if a != C.CONTROL else 0.0)
    else:
        f = 0.0 if a == C.CONTROL else min(0.95, P[f"signal_frac.{a}"] * lab["snr"]
                                           * math.exp(rng.normal(0, P["view.snr_sd"])))
    gc_lin = (lab["gc_lin"] + plat["gc_lin"] + rng.normal(0, P["view.gc_lin_sd"])
              + gc_assay_term(P, a, avg))
    gc_quad = lab["gc_quad"]
    nb = P[f"nb_size.{a}"] * plat["nb_mult"]
    size_fn, zi = None, 0.0
    if P.get("noise.model", "") == "trend":     # version 6 (D16): fitted dispersion trend; the
        from t412 import noisefit as NF        # platform NB multiplier is not applied
        a0, a1 = P[f"noise.a0.{a}"], P[f"noise.a1.{a}"]
        zi = float(P.get(f"noise.zi.{a}", 0.0))

        def size_fn(mu, a0=a0, a1=a1):
            return NF.phi_trend(mu, a0, a1)
    err = P["xcor.err_pe_bp"] if paired else P["xcor.err_se_bp"]
    if cls.startswith("accessibility"):
        frag_mean, ext = 150.0, 150.0
    elif fx.get("ext_bp", 0.0) > 0:                 # measured extension model (draw_extension)
        ext = fx["ext_bp"]
        frag_mean = float(np.clip(fx["frag_core_bp"] + rng.normal(0, err), 80, 500))
    else:
        frag_mean = max(100.0, P[f"frag.{cls}.mean_bp"] + lab["frag_shift_bp"]
                        + rng.normal(0, 10))
        ext = float(np.clip(frag_mean + rng.normal(0, err), 80, 400))
    # background and GC curve (normalized over all valid bins of the subset)
    gcb, bg = {}, {}
    for c in chroms:
        x = box_mean(feats[c].gc, 7) - 0.42
        gcb[c] = np.exp(np.clip(gc_lin * x + gc_quad * x * x, -8, 8)).astype(np.float32)
        bg[c] = cnv[c] * (1.0 + P["background.open_bias"] * acc[c])
    vsum = sum(int(feats[c].valid.sum()) for c in chroms)
    gm = {k: sum(float(d[c][feats[c].valid].sum()) for c in chroms) / max(vsum, 1)
          for k, d in (("gcb", gcb), ("bg", bg))}
    scale = units_total / P["genome.bins_total"]
    sims = {}
    signal_reads = 0.0
    total_reads = 0.0
    z = (fx.get("map_z_se", 0.0), fx.get("map_z_pe", 0.0), fx.get("map_z_sepe", 0.0))
    lam0s, mps, sigs = {}, {}, {}
    for c in chroms:
        ft = feats[c]
        mix = (1 - f) * bg[c] / gm["bg"]
        if f > 0:
            sv = S[c][a] * _jitter(rng, ft.n, P["view.rep_jitter_sd"], P)
            if avg:                             # S_l = b + k (S - b), floored
                bn = bg[c] / gm["bg"]
                sv = np.maximum(bn + k_enr * (sv - bn), P["average.floor"]).astype(np.float32)
            mix = mix + f * sv
            sigs[c] = f * sv
        lam0s[c] = scale * mix * (gcb[c] / gm["gcb"]) * ft.valid
        sd_b = P["background.field_sd"]
        if sd_b > 0 and ctx.annots.get(c) is not None and ctx.annots[c].bfield is not None:
            lam0s[c] = lam0s[c] * np.exp(sd_b * ctx.annots[c].bfield - 0.5 * sd_b * sd_b)
        mps[c] = mappability(ft, st["read_length"], paired, P, cls, z)
    # depth_reads counts reads kept after the MAPQ filter, so the kept rate is renormalized to
    # the drawn depth; the reads the filter removed (mapq0 arm) scale with it
    kept = sum(float((lam0s[c] * mps[c]).sum()) for c in chroms)
    renorm = sum(float(lam0s[c].sum()) for c in chroms) / max(kept, 1e-12)
    dup_rate, dup_exp = P[f"dup.{cls}.rate"], P[f"dup.{cls}.signal_exp"]
    for c in chroms:
        ft = feats[c]
        lam0 = lam0s[c] * renorm
        mp_ = mps[c]
        lam = lam0 * mp_
        lost = mapq0_lost(P, cls, lam, lam0, mp_, ft)
        if f > 0:
            sig = scale * sigs[c] * (gcb[c] / gm["gcb"]) * ft.valid * mp_ * renorm
            signal_reads += float(sig.sum())
        total_reads += float(lam.sum())
        sims[c] = ViewSim(cls, lam, lost, nb, paired, frag_mean, P["frag.sd_bp"],
                          ext, rng, dup_rate, dup_exp, P["dedup.positions_per_bin"],
                          P["dedup.pe_position_mult"], P["depth.thin_after_dedup"] > 0.5,
                          size_fn, zi, access_pairs(P, cls) if paired else None,
                          float(P.get(f"dup.mix.{cls}", 1.0)),
                          float(P.get(f"dup.cluster_size.{cls}", 0.0)),
                          dup_map_bins(P, cls, ft), P.get("dup.same_strand", 0.0) > 0.5)
        for arm in ctx.arms:
            if ARMS[arm][0] == "crop" and crop_applies(st, arm):
                mc = mappability(ft, int(ARMS[arm][1]), paired, P, cls, z)
                sims[c].crop[arm] = np.clip(mc / np.maximum(mp_, 1e-9), 0.0, 1.0)
        del lam0s[c], mps[c]
        sigs.pop(c, None)
    exp = f"SYN{cell.index:04d}{C.TRACK_INDEX[a]:02d}V{v}"
    base_mid = f"{exp}.pooled.uniform.base"
    pipe, pver, mapq = PIPELINE[cls]
    out_rows, mids = [], []
    frip = signal_reads / max(total_reads, 1e-9)
    for arm in [None] + list(ctx.arms):
        if arm is not None and ARMS[arm][0] == "crop" and not crop_applies(st, arm):
            continue
        if arm is not None and not depth_applies(st, arm, P, cls):
            continue
        mid = base_mid if arm is None else f"{exp}.pooled.uniform.{arm}"
        arrs = {c: sims[c].files(arm) for c in chroms}
        reads_sub = sum(arrs[c][3] for c in chroms)
        d = depth * (reads_sub / max(sum(sims[c].reads(sims[c].units) for c in chroms), 1))
        mdir = ctx.root / "measurements" / mid
        extra = {"ext_extsize": ext, "synthetic_setup": st["kind"]}
        frags = d * frag_per_read
        for i, name in enumerate(("counts", "pr1", "pr2")):
            dd = d if i == 0 else d / 2
            _write_h5(mdir / f"{name}.h5", {c: arrs[c][i] for c in chroms}, mid, dd,
                      frags if i == 0 else frags / 2, extra)
        del arrs
        knob, value = ("", "") if arm is None else ARMS[arm]
        row = {k: "" for k in MEASUREMENT_COLUMNS}
        dup = P[f"dup.{cls}.rate"]
        row.update({
            "measurement_id": mid, "experiment": exp, "assay": a, "assay_class": cls,
            "cell": cell.name, "eic_track": f"{cell.name}M{C.TRACK_INDEX[a] + 1:02d}",
            "in_eic": "train", "unit": "pooled", "layer": "uniform", "arm_knob": knob,
            "arm_value": value, "parent_measurement_id": "" if arm is None else base_mid,
            "reads_subset_of": base_mid if knob == "depth" else "",
            "depth_reads": f"{d:.0f}", "depth_fragments": f"{frags:.0f}",
            "run_type": st["run_type"],
            "read_length": value if knob == "crop" else str(st["read_length"]),
            "platform": st["platform"], "lab": st["lab"], "pipeline": pipe,
            "pipeline_version": pver, "dedup": "0" if knob == "nodedup" else "1",
            "mapq_threshold": "0" if knob == "mapq" else str(mapq),
            "antibody": "" if fx["antibody_unknown"] else ANTIBODY.get(a, ""),
            "donor": cell.donor,
            "control_measurement_id": (ctrl_mid.get(v, ctrl_mid.get(0, ""))
                                       if cls in ("narrow_histone", "broad_histone") else ""),
            "has_pseudoreps": "1", "has_signal": "0",
            "nsc": f"{1.0 + 0.8 * frip:.4f}", "rsc": f"{0.5 + 2.5 * frip:.4f}",
            "nrf": f"{1 - dup:.4f}" if knob in ("", "nodedup") else "",
            "pbc1": f"{1 - dup:.4f}" if knob in ("", "nodedup") else "",
            "pbc2": f"{1 / dup:.4f}" if knob in ("", "nodedup") else "",
            "frip": "",
            "frag_len": f"{ext:.0f}" if cls in ("narrow_histone", "broad_histone") else "",
            "counts_path": (f"h5:{ctx.counts_root}/measurements/{mid}/counts.h5"
                            if ctx.counts_root else f"h5:{(mdir / 'counts.h5').resolve()}"),
            "sha256": "",
        })
        out_rows.append(row)
        mids.append(mid)
    return out_rows, mids


def plan_cells(n_cells: int, n_views: int, n_extra: int, core: list, P: dict, vocab: dict,
               seed: int, assay_list: list | None = None, biology: str = "planted",
               alloc: dict | None = None, have: set | None = None) -> list:
    """have: the assays with an Average (biology "average"). A drawn extra assay without one
    (H3F3A has no fold-free Average) is replaced by one that has it, drawn from its own stream
    ([seed, 7, 1, cell]), so every plan that drew no such assay is unchanged."""
    rng = np.random.default_rng([seed, 7])
    G = int(P["cells.n_groups"])
    extra_pool = [a for a in C.TRACKS if a not in core and a not in ("DNase-seq", "ATAC-seq")]
    cells = []
    for i in range(n_cells):
        if assay_list is not None:
            assays = list(assay_list)
        else:
            assays = list(core)
            if rng.random() < 0.5:
                assays.append("DNase-seq")
            if rng.random() < 0.2:
                assays.append("ATAC-seq")
            k = min(n_extra, len(extra_pool))
            drawn = [str(x) for x in rng.choice(extra_pool, size=k, replace=False)]
            if have is not None and any(x not in have for x in drawn):
                keep = [x for x in drawn if x in have]
                pool = [x for x in extra_pool if x in have and x not in keep]
                rr = np.random.default_rng([seed, 7, 1, i])
                keep += [str(x) for x in rr.choice(pool, size=min(k - len(keep), len(pool)),
                                                   replace=False)]
                drawn = keep
            assays += drawn
        if biology == "single":                 # one assay per cell: no cross-assay relation
            pool = [a for a in sorted(set(assays)) if a != C.CONTROL] or assays
            assays = [pool[i % len(pool)]]
        cell = Cell(i, f"syn_c{i:03d}", i % G, f"syn_d{i:03d}", sorted(set(assays)),
                    int(rng.integers(2 ** 31)))
        for a in cell.assays:
            cell.views[a] = draw_views(C.assay_class(a), n_views, vocab, P, rng, a, alloc)
            for st in cell.views[a]:
                st["fx"] = view_effects(st, P, rng)
        cells.append(cell)
    return cells


BIOLOGY = ("planted", "shifted", "single", "average")
#: the planted effects of each view, written to synthgen/setups.tsv (`view_effects`)
FX_COLUMNS = ("snr", "gc_lin", "gc_quad", "frag_shift_bp", "plat_gc_lin", "nb_mult",
              "antibody_unknown", "measured", "map_z_se", "map_z_pe", "map_z_sepe", "ext_bp",
              "frag_core_bp", "ext_measured")
CORE = ["H3K4me3", "H3K27ac", "H3K4me1", "H3K36me3", "H3K27me3", "H3K9me3", C.CONTROL]


def generate(root, genome_dir, covariates, *, priors=None, n_cells=32, n_views=2, n_extra=3,
             core=None, assays=None, arms=(), seed=0, workers=1, name="synth",
             withheld=None, anchor_average=None, biology="planted", features=None,
             counts_root=None, allocation=None, chroms=None, library_var=None) -> Path:
    """Write a synthetic tables directory (module docstring) and return it.

    anchor_average: an Average h5 over in_eic = train rows; elements are then placed where real
    training cells have them (`build_annotation`). biology: `planted`; `shifted` (control: each
    assay of a cell is moved along the chromosome by its own offset, so cross-assay and
    DNA-to-signal relations are destroyed and the views of one track still share their signal);
    `single` (one assay per cell: view contrasts only, no cross-assay input).
    features: a covstudy features h5 (`mapproxy/<chrom>`): mappability then follows the measured
    per-stratum effects (`map_table`; needs the map.* priors of priors_map.py). counts_root:
    write counts_path as h5:<counts_root>/measurements/<mid>/counts.h5 (the root the set will
    have on another cluster) instead of the local path.
    Version 6: allocation (an allocation.json path): views after view 0 are allocation cells
    (`draw_views`). chroms: generate these chromosomes only (a QC set, not a slice of a full
    set: the Average is renormalized over them). library_var ("fitted" | "off"): overrides
    library.var_model; "off" is the Average-alone control arm (same seeds, no library field)."""
    if biology not in BIOLOGY:
        raise ValueError(f"biology {biology!r} not in {BIOLOGY}")
    global _CTX
    root, genome_dir = Path(root).resolve(), Path(genome_dir).resolve()
    P, unknown = load_priors(priors)
    if library_var is not None:
        P["library.var_model"] = str(library_var)
    if P["noise.model"] not in ("", "trend"):
        raise ValueError(f"noise.model {P['noise.model']!r}: use 'trend' (or '' for version 5)")
    if P["library.var_model"] not in ("", "fitted", "off"):
        raise ValueError(f"library.var_model {P['library.var_model']!r}: use 'fitted' or 'off' "
                         "(or '' for version 5)")
    if P["library.var_model"] and biology != "average":
        raise ValueError("library.var_model needs biology 'average'")
    alloc = json.loads(Path(allocation).read_text(encoding="utf-8")) if allocation else None
    DUP_RATE[0] = float(P["dup.rate"])
    for arm in arms:
        if arm not in ARMS:
            raise ValueError(f"arm {arm!r} not in {sorted(ARMS)}")
    cov_text = Path(covariates).read_text(encoding="utf-8")
    vocab = json.loads(cov_text)["vocab"]
    root.mkdir(parents=True, exist_ok=True)
    gl = root / "genome"
    if not gl.exists():
        gl.symlink_to(genome_dir, target_is_directory=True)
    sdir = root / "synthgen"
    sdir.mkdir(exist_ok=True)
    feats = genome_features(genome_dir, sdir / "features.h5", int(P["genome.map_k"]),
                            list(chroms) if chroms else None)
    if features:
        if P["map.empirical"] < 0.5:
            raise ValueError("--features needs priors with map.empirical = 1 (priors_map.py)")
        load_map_features(features, feats)
    if P["map.mapq_param_set"] not in ("", "calibrated", "least_squares"):
        raise ValueError(f"map.mapq_param_set {P['map.mapq_param_set']!r}: use "
                         "'calibrated' or 'least_squares' (or '' for version 4)")
    if P["map.mapq_param_set"] and not features:
        raise ValueError("map.mapq_param_set needs --features (the map strata)")
    eta = None
    if biology == "average":        # GENERATOR.md: eta = training Average; no planted biology
        if not anchor_average:
            raise ValueError("biology 'average' needs --anchor-average (the training Average)")
        eta = load_eta(anchor_average, feats)
        have = {t for d in eta.values() for t in d}
        if assays is not None and set(assays) - have - {C.CONTROL}:
            raise ValueError(f"no Average for {sorted(set(assays) - have - {C.CONTROL})}")
        anchor, annots = {}, {c: None for c in feats}
    else:
        anchor = (load_anchor(anchor_average, {c: ft.n for c, ft in feats.items()})
                  if anchor_average else {})
        annots = {c: build_annotation(ft, P, np.random.default_rng([seed, 1, i]), anchor.get(c))
                  for i, (c, ft) in enumerate(feats.items())}
        for i, (c, ft) in enumerate(feats.items()):     # activity-domain boundaries (own stream)
            annots[c].dom_seg = {a: domain_segments(ft.n, P, a, np.random.default_rng(
                [seed, 5, i, C.TRACK_INDEX[a]])) for a in domain_assays(P)}
    cells = plan_cells(n_cells, n_views, n_extra, list(core or CORE), P, vocab, seed, assays,
                       biology, alloc, ({t for d in eta.values() for t in d} | {C.CONTROL})
                       if eta is not None else None)
    _check_v6_keys(P, sorted({a for c in cells for a in c.assays}))
    _CTX = Ctx(root, feats, annots, P, list(arms), vocab, biology,
               str(counts_root).rstrip("/") if counts_root else "", eta)
    if workers > 1:
        with mp.get_context("fork").Pool(workers) as pool:
            res = pool.map(_gen_cell, cells, chunksize=1)
    else:
        res = [_gen_cell(c) for c in cells]
    rows = [r for rr, _ in res for r in rr]
    pairs = [p for _, pp in res for p in pp]
    for i, p in enumerate(pairs):
        p["pair_id"] = f"syn{i:07d}"
    tdir = root / "tables" / name
    tdir.mkdir(parents=True, exist_ok=True)
    write_tsv(tdir / "measurements.tsv", MEASUREMENT_COLUMNS, rows)
    write_tsv(tdir / "pairs.tsv", PAIR_COLUMNS, pairs)
    if withheld:
        shutil.copyfile(withheld, tdir / "withheld.tsv")
    else:
        write_tsv(tdir / "withheld.tsv", WITHHELD_COLUMNS, [])
    (tdir / "covariates.json").write_text(cov_text, encoding="utf-8")
    check_vocab(rows, vocab)
    # provenance and the planted truth
    (sdir / "priors_used.json").write_text(json.dumps(
        {"priors": P, "unknown_keys_in_file": unknown, "priors_file": str(priors or ""),
         "seed": seed, "n_cells": n_cells, "n_views": n_views, "arms": list(arms),
         "biology": biology, "features": str(Path(features).resolve()) if features else "",
         "counts_root": str(counts_root or ""),
         "anchor_average": str(Path(anchor_average).resolve()) if anchor_average else "",
         "anchor_tracks": sorted({t for d in anchor.values() for t in d}),
         "allocation": str(Path(allocation).resolve()) if allocation else "",
         "chroms": list(feats)},
        indent=1), encoding="utf-8")
    write_tsv(sdir / "cells.tsv", ("cell", "group", "donor", "assays"),
              [{"cell": c.name, "group": c.group, "donor": c.donor,
                "assays": ",".join(c.assays)} for c in cells])
    write_tsv(sdir / "setups.tsv", ("cell", "assay", "view", "kind", "lab", "platform",
                                    "read_length", "run_type") + FX_COLUMNS,
              [{"cell": c.name, "assay": a, "view": v, **{k: s[k] for k in
                ("kind", "lab", "platform", "read_length", "run_type")}, **s["fx"]}
               for c in cells for a in c.assays for v, s in enumerate(c.views[a])])
    grows = []
    for chrom, an in annots.items():
        if an is None:
            continue
        for i in range(an.g_tss.shape[0]):
            grows.append({"chrom": chrom, "tss_bin": int(an.g_tss[i]),
                          "start_bin": int(an.g_start[i]), "end_bin": int(an.g_end[i]),
                          "strand": int(an.g_strand[i]),
                          "class": ("housekeeping", "tissue", "polycomb_target")[an.g_cls[i]],
                          "group": int(an.g_group[i])})
    write_tsv(sdir / "genes.tsv", ("chrom", "tss_bin", "start_bin", "end_bin", "strand",
                                   "class", "group"), grows)
    return tdir


def _check_v6_keys(P: dict, assays: list) -> None:
    """Every generated assay has its version-6 keys when the model that reads them is on."""
    need = []
    if P["noise.model"] == "trend":
        need += [f"noise.{k}.{a}" for a in assays for k in ("a0", "a1")]
    if P["library.var_model"] == "fitted":
        need += [f"library.{k}.{a}" for a in assays for k in
                 ("peak_logsd", "peak_scale_bp", "field_logsd", "field_scale_bp")]
    miss = [k for k in need if k not in P]
    if miss:
        raise ValueError(f"priors lack version-6 keys {miss[:6]} ({len(miss)} in all); "
                         "build them with tools/t412/priors_v6.py")


def check_vocab(rows: list, vocab: dict) -> None:
    """Every categorical value of a synthetic row is in the real vocabulary, except `donor`
    (synthetic donors are new strings; the CovariateEncoder maps them to id 0, unknown)."""
    bad = {}
    for r in rows:
        for fld in ("pipeline", "pipeline_version", "lab", "platform", "antibody"):
            v = r.get(fld, "")
            if v and v not in vocab.get(fld, []):
                bad.setdefault(fld, set()).add(v)
    if bad:
        raise ValueError(f"values outside the real vocabulary: {bad}")


def write_tsv(path: Path, columns: tuple, rows: list) -> None:
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(columns), delimiter="\t", lineterminator="\n",
                           extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def read_tsv(path) -> list:
    with open(path, newline="", encoding="utf-8") as fh:
        return [dict(r) for r in csv.DictReader(fh, delimiter="\t")]


def estimate(n_cells, n_views, n_extra, arms, n_bins_total, core=None) -> dict:
    """Row count and a disk-size estimate: 1.0 byte per bin per measurement for the three gzip
    files (measured 0.98 on a 5 Mb test chromosome, 2026-12-08)."""
    per_cell = len(core or CORE) + n_extra + 0.5 + 0.2
    n_meas = n_cells * per_cell * n_views * (1 + len(arms))
    return {"measurements": int(n_meas), "gb": round(n_meas * n_bins_total * 1.0 / 1e9, 2)}


# ------------------------------------------------------------------ experiment exclusion

def read_exclusions(path) -> set:
    """Experiment ids (one ENCSR id per line; blank lines and `#` comments skipped) of a held-out
    fold. An empty list is an error: an exclusion that removes nothing must not pass silently."""
    ids = set()
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        s = line.split("#", 1)[0].strip()
        if s:
            ids.add(s)
    if not ids:
        raise ValueError(f"{path}: no experiment ids")
    return ids


def _exp_of(mid: str) -> str:
    return (mid or "").split(".", 1)[0]


def row_excluded(r: dict, ids: set) -> bool:
    """A row is excluded when its experiment is in `ids`, or its measurement id, parent or
    subset source belongs to such an experiment (every view of a held-out experiment)."""
    return bool(ids) and ((r.get("experiment") or "") in ids
                          or _exp_of(r.get("measurement_id", "")) in ids
                          or _exp_of(r.get("parent_measurement_id", "")) in ids
                          or _exp_of(r.get("reads_subset_of", "")) in ids)


def check_priors_exclusion(pri: dict, ids: set, path="priors.json") -> None:
    """A covstudy priors.json is an aggregate: it must have been built with the same exclusion
    (covstudy.py COVSTUDY_EXCLUDE writes source.exclude_experiments)."""
    have = set((pri.get("source") or {}).get("exclude_experiments") or [])
    if have != set(ids):
        raise ValueError(f"{path} was aggregated with {len(have)} excluded experiments, not the "
                         f"{len(ids)} given: rerun covstudy.py with COVSTUDY_EXCLUDE=<file>")


# ------------------------------------------------------------------ merge

MIXES =("synthetic", "real_base", "real_aug", "real_base_syn", "real_aug_syn")


def merge(real_tables, syn_tables, out_root, *, mix: str, name: str = "merged",
          syn_frac: float | None = None, genome=None, rewrite_prefix=(),
          exclude_experiments=None) -> Path:
    """Write out_root/tables/<name> from a real tables dir and a synthetic one.

    mix: synthetic (synthetic rows only; score on the real tables, whose covariates.json is the
    same file), real_base (real rows; real training rows keep base views only), real_aug (all real
    rows), real_base_syn / real_aug_syn (those plus synthetic rows). Real validation and blind
    rows are always kept as they are. `syn_frac` (the synthetic share of training windows): the
    sampler draws a training cell uniformly, so the share is n_syn / (n_syn + n_real) over
    training cells; the first n_syn = round(f n_real / (1 - f)) synthetic cells are kept.
    covariates.json and withheld.tsv are copied byte-identical from the real tables.
    exclude_experiments: a file of experiment ids (`read_exclusions`); every real row and view
    of those experiments (any in_eic) is removed, and so are pairs that touch them."""
    if mix not in MIXES:
        raise ValueError(f"mix {mix!r} not in {MIXES}")
    real_tables, syn_tables = Path(real_tables), Path(syn_tables)
    out_root = Path(out_root)
    tdir = out_root / "tables" / name
    tdir.mkdir(parents=True, exist_ok=True)
    vocab = json.loads((real_tables / "covariates.json").read_text(encoding="utf-8"))["vocab"]
    real = read_tsv(real_tables / "measurements.tsv") if mix != "synthetic" else []
    xids = read_exclusions(exclude_experiments) if exclude_experiments else set()
    n_before = len(real)
    found = {r["experiment"] for r in real if row_excluded(r, xids)} | {
        _exp_of(r["measurement_id"]) for r in real if row_excluded(r, xids)}
    real = [r for r in real if not row_excluded(r, xids)]
    gone = n_before - len(real)
    for old, new in rewrite_prefix:
        for r in real:
            if r["counts_path"].startswith("h5:" + old):
                r["counts_path"] = "h5:" + new + r["counts_path"][3 + len(old):]
    if mix.startswith("real_base"):
        real = [r for r in real if r["in_eic"] != "train" or not (r["arm_knob"] or "").strip()]
    syn = read_tsv(syn_tables / "measurements.tsv") if mix in (
        "synthetic", "real_base_syn", "real_aug_syn") else []
    check_vocab(syn, vocab)
    n_real = len({r["cell"] for r in real if r["in_eic"] == "train"})
    syn_cells = sorted({r["cell"] for r in syn})
    if syn_frac is not None and syn and mix != "synthetic":
        if not 0 < syn_frac < 1:
            raise ValueError("syn_frac must be in (0, 1)")
        k = int(round(syn_frac * n_real / (1 - syn_frac)))
        if k > len(syn_cells):
            print(f"merge: syn_frac {syn_frac} needs {k} synthetic cells; only "
                  f"{len(syn_cells)} exist", file=sys.stderr)
        keep = set(syn_cells[:k])
        syn = [r for r in syn if r["cell"] in keep]
    n_syn = len({r["cell"] for r in syn})
    rows = real + syn
    ids = {r["measurement_id"] for r in rows}
    if len(ids) != len(rows):
        raise ValueError("duplicate measurement ids between real and synthetic rows")
    write_tsv(tdir / "measurements.tsv", MEASUREMENT_COLUMNS, rows)
    pairs = []
    for src, use in ((real_tables, mix != "synthetic"), (syn_tables, bool(syn))):
        p = src / "pairs.tsv"
        if use and p.is_file():
            pairs += [q for q in read_tsv(p) if q["a"] in ids and q["b"] in ids]
    write_tsv(tdir / "pairs.tsv", PAIR_COLUMNS, pairs)
    shutil.copyfile(real_tables / "covariates.json", tdir / "covariates.json")
    if (real_tables / "withheld.tsv").is_file():
        shutil.copyfile(real_tables / "withheld.tsv", tdir / "withheld.tsv")
    if mix != "synthetic":
        for p in real_tables.iterdir():
            if p.is_file() and p.name not in ("measurements.tsv", "pairs.tsv", "covariates.json",
                                              "withheld.tsv", "build_info.json"):
                shutil.copyfile(p, tdir / p.name)
    share = n_syn / max(n_syn + n_real, 1)
    info = {"merged_by": "tools/t412/synthgen.py merge", "mix": mix,
            "real_tables": str(real_tables.resolve()), "syn_tables": str(syn_tables.resolve()),
            "rows_real": len(real), "rows_synthetic": len(syn),
            "train_cells_real": n_real, "train_cells_synthetic": n_syn,
            "synthetic_window_share": round(share, 4), "syn_frac_requested": syn_frac,
            "rewrite_prefix": [list(x) for x in rewrite_prefix],
            "exclude_experiments_file": str(Path(exclude_experiments).resolve())
            if exclude_experiments else "",
            "excluded_experiments": sorted(xids), "rows_excluded": gone,
            "excluded_ids_not_found": sorted(xids - found) if mix != "synthetic" else []}
    (tdir / "build_info.json").write_text(json.dumps(info, indent=1), encoding="utf-8")
    g = out_root / "genome"
    if genome and not g.exists():
        g.symlink_to(Path(genome).resolve(), target_is_directory=True)
    return tdir


def build_average(tables_dir, out_h5, config: dict | None = None,
                  exclude_experiments=None) -> Path:
    """The dataset's Average (`dataset.build_average_h5`) over the tables' training tracks.
    Policy (SYNTHGEN.md): synthetic-only tables -> build it over the synthetic tables; mixed
    tables -> keep the real run's average_h5 (real cells see the baseline Average), or build it
    over the merged tables to give synthetic cells an Average of their own biology.
    exclude_experiments: a file of experiment ids; the Average is then built over a copy of the
    tables without any row of those experiments (the anchor of `--anchor-average` for a held-out
    fold), and the root attr `exclude_experiments` lists them."""
    from minicandi.dataset import build_average_h5
    tables_dir, out_h5 = Path(tables_dir), Path(out_h5)
    if not exclude_experiments:
        return build_average_h5(tables_dir, out_h5, config)
    xids = read_exclusions(exclude_experiments)
    cfg = dict(config or {})
    cfg.setdefault("genome_dir", str((tables_dir.parent.parent / "genome").resolve()))
    tmp = out_h5.parent / f".{out_h5.stem}_tables"
    if tmp.exists():
        shutil.rmtree(tmp)
    tmp.mkdir(parents=True)
    try:
        rows = [r for r in read_tsv(tables_dir / "measurements.tsv")
                if not row_excluded(r, xids)]
        write_tsv(tmp / "measurements.tsv", MEASUREMENT_COLUMNS, rows)
        ids = {r["measurement_id"] for r in rows}
        if (tables_dir / "pairs.tsv").is_file():
            write_tsv(tmp / "pairs.tsv", PAIR_COLUMNS,
                      [q for q in read_tsv(tables_dir / "pairs.tsv")
                       if q["a"] in ids and q["b"] in ids])
        for p in tables_dir.iterdir():
            if p.is_file() and p.name not in ("measurements.tsv", "pairs.tsv"):
                shutil.copyfile(p, tmp / p.name)
        build_average_h5(tmp, out_h5, cfg)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    with h5py.File(out_h5, "a") as f:
        f.attrs["exclude_experiments"] = np.asarray(sorted(xids), dtype=h5py.string_dtype())
    return out_h5


def content_sums(root) -> list:
    """(measurement_id, file, sha256 of the decoded uint32 arrays in chromosome order) for every
    counts/pr1/pr2 h5 under ROOT/measurements: a checksum that does not depend on the h5 or zlib
    build, so a set regenerated on another cluster can be checked against this one."""
    import hashlib
    out = []
    for d in sorted((Path(root) / "measurements").iterdir()):
        for name in ("counts", "pr1", "pr2"):
            h = hashlib.sha256()
            with h5py.File(d / f"{name}.h5", "r") as f:
                for c in sorted(f):
                    h.update(c.encode())
                    h.update(np.ascontiguousarray(f[c][:], np.uint32).tobytes())
            out.append((d.name, name, h.hexdigest()))
    return out


# ------------------------------------------------------------------ CLI

def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    g = sub.add_parser("generate")
    g.add_argument("--genome", required=True)
    g.add_argument("--covariates", required=True, help="the real covariates.json")
    g.add_argument("--out", required=True)
    g.add_argument("--priors")
    g.add_argument("--name", default="synth")
    g.add_argument("--n-cells", type=int, default=32)
    g.add_argument("--views", type=int, default=2)
    g.add_argument("--n-extra", type=int, default=3)
    g.add_argument("--arms", default="", help="comma list of " + ",".join(ARMS))
    g.add_argument("--withheld", help="copy this withheld.tsv (e.g. the real one)")
    g.add_argument("--seed", type=int, default=0)
    g.add_argument("--workers", type=int, default=1)
    g.add_argument("--dry-run", action="store_true")
    g.add_argument("--anchor-average", help="an Average h5 over in_eic = train rows: place the "
                                            "synthetic elements where real training cells have them")
    g.add_argument("--biology", default="planted", choices=BIOLOGY)
    g.add_argument("--features", help="covstudy features h5 with mapproxy/<chrom>: empirical "
                                      "mappability strata (else the k-mer model)")
    g.add_argument("--counts-root", help="write counts_path under this root (e.g. the Solar "
                                         "path of the set) instead of --out")
    g.add_argument("--allocation", help="version 6: allocation.json (gaptable.py); views after "
                                        "view 0 are its covariate cells")
    g.add_argument("--chroms", default="", help="version 6: comma list; generate only these "
                                                "chromosomes (a QC set, not a slice of a full set)")
    g.add_argument("--library-var", choices=("fitted", "off"),
                   help="version 6: override library.var_model; 'off' = the Average-alone "
                        "control arm (no library field, every other draw the same)")
    m = sub.add_parser("merge")
    m.add_argument("--real-tables", required=True)
    m.add_argument("--syn-tables", required=True)
    m.add_argument("--out", required=True)
    m.add_argument("--name", default="merged")
    m.add_argument("--mix", required=True, choices=MIXES)
    m.add_argument("--syn-frac", type=float)
    m.add_argument("--genome")
    m.add_argument("--rewrite-real-prefix", action="append", default=[],
                   help="OLD=NEW prefix of real counts paths")
    m.add_argument("--exclude-experiments", help="file of experiment ids (one per line): drop "
                                                 "every real row and view of them")
    cs = sub.add_parser("content-sums", help="decoded-array sha256 of every measurement file")
    cs.add_argument("--root", required=True)
    cs.add_argument("--out", required=True)
    a = sub.add_parser("average")
    a.add_argument("--tables", required=True)
    a.add_argument("--out", required=True)
    a.add_argument("--exclude-experiments", help="file of experiment ids (one per line): the "
                                                 "Average skips every row of them")
    args = ap.parse_args(argv)
    if args.cmd == "generate":
        arms = [x for x in args.arms.split(",") if x]
        chroms = [x for x in args.chroms.split(",") if x] or None
        if args.dry_run:
            nb = sum(chrom_list(Path(args.genome), chroms).values())
            print(json.dumps(estimate(args.n_cells, args.views, args.n_extra, arms, nb)))
            return 0
        t = generate(args.out, args.genome, args.covariates, priors=args.priors,
                     n_cells=args.n_cells, n_views=args.views, n_extra=args.n_extra, arms=arms,
                     seed=args.seed, workers=args.workers, name=args.name,
                     withheld=args.withheld, anchor_average=args.anchor_average,
                     biology=args.biology, features=args.features,
                     counts_root=args.counts_root, allocation=args.allocation, chroms=chroms,
                     library_var=args.library_var)
        print(t)
    elif args.cmd == "merge":
        rp = [tuple(x.split("=", 1)) for x in args.rewrite_real_prefix]
        print(merge(args.real_tables, args.syn_tables, args.out, mix=args.mix, name=args.name,
                    syn_frac=args.syn_frac, genome=args.genome, rewrite_prefix=rp,
                    exclude_experiments=args.exclude_experiments))
    elif args.cmd == "content-sums":
        rows = content_sums(args.root)
        Path(args.out).write_text("".join(f"{m}\t{n}\t{h}\n" for m, n, h in rows),
                                  encoding="utf-8")
        print(args.out, len(rows))
    else:
        print(build_average(args.tables, args.out,
                            exclude_experiments=args.exclude_experiments))
    return 0


if __name__ == "__main__":
    sys.exit(main())
