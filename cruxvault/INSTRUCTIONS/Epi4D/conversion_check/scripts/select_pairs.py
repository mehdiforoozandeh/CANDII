"""Pick the calibration pairs (development and held-out) by a fixed, written rule.

A calibration pair is one ChIP-Atlas experiment (SRX) and the ENCODE biological replicate that holds
exactly the same SRA runs, with a released GRCh38 filtered BAM ("alignments") for that replicate.

Input : pairs_all2.tsv  (ChIP-Atlas x ENCODE rows that share a read-set component in the survey table
        1_survey_all_experiments.tsv.gz, branch origin/data-acquisition/t405-epi4d-build, plus the
        ChIP-Atlas experimentList.tab processing log: spots, % mapped, % duplicates).
Output: dev_pairs.tsv, heldout_pairs.tsv, select_log.tsv

The rule (written before any download):
  eligible   = every ChIP-Atlas run is an ENCODE run of the experiment; 10 M <= ChIP-Atlas spots <= 60 M
               (80 M for ATAC/DNase); one ENCODE biological replicate whose SRA runs equal the SRX runs;
               a released GRCh38 'alignments' BAM of that one replicate; the ChIP-Atlas bigWig answers 200.
  order      = random permutation of the eligible rows of a class, numpy seed below; the first row that
               resolves is taken.
  development classes: CLASSES_DEV, seed 1. A class with no resolvable pair in 25 tries is reported empty;
               the held-out list then takes one fallback class (held_H3K36me3_SE).  held-out classes: CLASSES_HELD, seed 20261216, and any ENCODE
               experiment or cell type used in development is excluded.
"""
import json, sys, time, urllib.request, urllib.error
import numpy as np, pandas as pd

UA = {"User-Agent": "epi4d-conversion-check/0.1 (research script)", "Accept": "application/json"}
ENC = "https://www.encodeproject.org"
CA_BW = "https://chip-atlas.dbcls.jp/data/hg38/eachData/bw/{}.bw"

CLASSES_DEV = [  # name, assays, layout, read-length range
    ("broad_SE36", ["H3K27me3", "H3K9me3"], "SE", (36, 36)),
    ("H3K4me3_SE50-76", ["H3K4me3"], "SE", (50, 76)),
    ("H3K27ac_SE", ["H3K27ac"], "SE", (36, 101)),
    ("H3K27ac_PE", ["H3K27ac"], "PE", (36, 151)),
    ("CTCF_SE", ["CTCF"], "SE", (36, 101)),
    ("POLR2A_PE", ["POLR2A"], "PE", (36, 151)),
    ("ATAC_PE", ["ATAC-seq"], "PE", (36, 151)),
    ("DNase_PE", ["DNase-seq"], "PE", (36, 151)),
]
CLASSES_HELD = [
    ("held_H3K9me3_SE", ["H3K9me3"], "SE", (36, 101)),
    ("held_H3K4me1_SE", ["H3K4me1"], "SE", (36, 101)),
    ("held_H3K4me3_PE", ["H3K4me3"], "PE", (36, 151)),
    ("held_CTCF_PE", ["CTCF"], "PE", (36, 151)),
    ("held_ATAC_PE", ["ATAC-seq"], "PE", (36, 151)),
    # fallback, added after held_H3K4me3_PE found no resolvable pair in its first 25 tries (no data opened):
    ("held_H3K36me3_SE", ["H3K36me3"], "SE", (36, 101)),
]
# Fresh held-out batch (DIAGNOSIS.md), drawn after the revised recipe was written into METHODS.md section 3.
# Weighted to what failed: two paired-end transcription factors, one paired-end histone mark, one single-end
# H3K9me3 or H3K27me3, one single-end transcription factor, one mark not checked before. Within a class the
# assays are tried in the order listed. Seed 20261217. Every ENCODE experiment and cell type of the development
# and the first held-out list is excluded, and every experiment of the fragment-length calibration set and of the
# ChIP-Atlas-only held-out list (usage: select_pairs.py fresh pairs_all2.tsv.gz OUTDIR).
CLASSES_FRESH = [
    ("fresh_CTCF_PE", ["CTCF"], "PE", (36, 151)),
    ("fresh_POLR2A_PE", ["POLR2A"], "PE", (36, 151)),
    ("fresh_histone_PE", ["H3K4me3", "H3K4me1", "H3K36me3", "H3K27me3", "H3K9me3"], "PE", (36, 151)),
    ("fresh_repressive_SE", ["H3K9me3", "H3K27me3"], "SE", (36, 101)),
    ("fresh_TF_SE", ["CTCF", "POLR2A"], "SE", (36, 101)),
    ("fresh_other_SE", ["H3K79me2", "H3K4me2", "H3K9ac", "H2AFZ", "H4K20me1"], "SE", (36, 101)),
    # two more paired-end histone slots (FRESH.md; the class DIAGNOSIS.md names at risk), added 2026-12-17 before the
    # draw and before any download. A pair already taken by an earlier class is skipped.
    ("fresh_histone_PE2", ["H3K27ac", "H3K27me3", "H3K4me1", "H3K4me3"], "PE", (36, 151)),
    ("fresh_histone_PE3", ["H3K36me3", "H3K9me3", "H3K4me1", "H3K27me3"], "PE", (36, 151)),
    # fallback, added after fresh_other_SE had 0 eligible rows (no data opened; before the list was written):
    ("fresh_other_PE", ["H3K79me2", "H3K4me2", "H3K9ac", "H2AFZ", "H4K20me1"], "PE", (36, 151)),
]
# Second fresh held-out batch (FRESH2.md), drawn after the revised recipe (variable-span decoder) was written into
# METHODS.md section 3. Seed 20261218. Two Mint-ChIP-seq classes (ENCODE assay_title; the 4th field restricts a
# class to the ENCODE experiments of MINT_LIST, the others exclude them), one H3K9me3 or H3K27me3 single-end 36 bp
# class, and transcription-factor and histone classes over both layouts. Every spent experiment (development,
# held-out, ChIP-Atlas-only held-out, first fresh batch), its cell type, and the fragment-length calibration set
# are excluded (usage: select_pairs.py fresh2 pairs_all2.tsv.gz OUTDIR MINT_LIST).
CLASSES_FRESH2 = [
    ("fresh2_mint_narrow", ["H3K27ac", "H3K4me3"], "PE", (36, 151), "mint"),
    ("fresh2_mint_broad", ["H3K27me3", "H3K4me1", "H3K9me3", "H3K36me3"], "PE", (36, 151), "mint"),
    ("fresh2_repressive_SE36", ["H3K9me3", "H3K27me3"], "SE", (36, 36), "nomint"),
    ("fresh2_TF_PE", ["POLR2A", "CTCF"], "PE", (36, 151), "nomint"),
    ("fresh2_TF_SE", ["POLR2A", "CTCF"], "SE", (36, 101), "nomint"),
    ("fresh2_histone_SE", ["H3K4me3", "H3K27ac", "H3K4me1", "H3K36me3"], "SE", (37, 101), "nomint"),
    ("fresh2_histone_PE", ["H3K4me1", "H3K27me3", "H3K4me3", "H3K27ac", "H3K9me3"], "PE", (36, 151), "nomint"),
    ("fresh2_other", ["H3K79me2", "H3K4me2", "H3K9ac", "H2AFZ", "H4K20me1"], "SE", (36, 101), "nomint"),
]
# Third fresh held-out batch (MATEFIX.md), drawn after the mate-aware paired-end decoder was written into METHODS.md
# section 3. Seed 20261219. Six paired-end conventional ChIP-seq slots (two transcription factor, two narrow mark, two
# broad mark; the second slot of a class tries the assays in another order, and a pair already taken is skipped) and
# one single-end slot as a no-change control. Mint-ChIP-seq is excluded (ruling 20). Every spent experiment
# (development, held-out, ChIP-Atlas-only held-out, first and second fresh batch), its cell type, and the
# fragment-length calibration set are excluded (usage: select_pairs.py fresh3 pairs_all2.tsv.gz OUTDIR MINT_LIST).
CLASSES_FRESH3 = [
    ("fresh3_TF_PE1", ["CTCF", "POLR2A"], "PE", (36, 151), "nomint"),
    ("fresh3_TF_PE2", ["POLR2A", "CTCF"], "PE", (36, 151), "nomint"),
    ("fresh3_narrow_PE1", ["H3K27ac", "H3K4me3", "H3K9ac", "H3K4me2", "H2AFZ"], "PE", (36, 151), "nomint"),
    ("fresh3_narrow_PE2", ["H3K4me3", "H3K27ac", "H3K4me2", "H3K9ac", "H2AFZ"], "PE", (36, 151), "nomint"),
    ("fresh3_broad_PE1", ["H3K27me3", "H3K36me3", "H3K4me1", "H3K9me3", "H3K79me2", "H4K20me1"], "PE", (36, 151), "nomint"),
    ("fresh3_broad_PE2", ["H3K36me3", "H3K9me3", "H3K4me1", "H3K27me3", "H4K20me1", "H3K79me2"], "PE", (36, 151), "nomint"),
    ("fresh3_SE_control", ["H3K4me3", "H3K27ac", "H3K4me1", "H3K36me3", "H3K27me3", "H3K9me3", "CTCF", "POLR2A"], "SE",
     (36, 101), "nomint"),
]
# Input-control check (MATEFIX.md, reported apart): ENCODE-linked ChIP input experiments, same pair rule, seed 20261219.
CLASSES_CONTROL = [
    ("control_SE", ["control"], "SE", (36, 101), "nomint"),
    ("control_PE", ["control"], "PE", (36, 151), "nomint"),
    ("control_SE2", ["control"], "SE", (36, 101), "nomint"),
]
MINT_EXP = set()   # ENCODE experiments with assay_title Mint-ChIP-seq (fresh2 only)
DRY = False        # count the eligible rows of each class only (no API call); used to check a rebuilt table
CHECK_BAM_FASTQS = False   # fresh2 on: the reference BAM must derive only from FASTQs of the SRX's SRA runs


def get(url, tries=3):
    for i in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=60) as r:
                return json.load(r)
        except Exception as e:  # noqa: BLE001
            err = e; time.sleep(2 + 3 * i)
    raise err


def head_ok(url):
    try:
        req = urllib.request.Request(url, headers={"User-Agent": UA["User-Agent"]}, method="HEAD")
        with urllib.request.urlopen(req, timeout=60) as r:
            return r.status == 200, int(r.headers.get("Content-Length", 0))
    except Exception:  # noqa: BLE001
        return False, 0


def resolve(enc_exp, ca_runs):
    """Return (rep, bam accession, bam size, enc biosample, run_type, read length) or a reason string."""
    d = get(f"{ENC}/experiments/{enc_exp}/?format=json&frame=embedded")
    rep_runs = {}
    for f in d["files"]:
        if f.get("file_format") != "fastq":
            continue
        reps = f.get("biological_replicates") or []
        srr = {x.split(":", 1)[1] for x in f.get("dbxrefs", []) if x.startswith("SRA:SRR")}
        for r in reps:
            rep_runs.setdefault(r, set()).update(srr)
    hit = [r for r, s in rep_runs.items() if s == ca_runs]
    if len(hit) != 1:
        return f"no replicate with exactly these runs ({len(hit)})"
    rep = hit[0]
    bams = [f for f in d["files"] if f.get("file_format") == "bam" and f.get("assembly") == "GRCh38"
            and f.get("output_type") == "alignments" and f.get("status") == "released"
            and (f.get("biological_replicates") or []) == [rep]]
    if not bams:
        return "no released GRCh38 alignments BAM for the replicate"
    b = sorted(bams, key=lambda f: f.get("date_created", ""))[-1]
    if CHECK_BAM_FASTQS:
        # FRESH2.md: every FASTQ the BAM derives from must carry an SRA run of the SRX (FRESH.md section 4.1: a
        # FASTQ with no SRA run escaped the run-set test above)
        fq = [get(f"{ENC}{u}?format=json&frame=object") for u in b.get("derived_from", [])]
        fq = [f for f in fq if f.get("file_format") == "fastq"]
        bad = [f["accession"] for f in fq
               if not ({x.split(":", 1)[1] for x in f.get("dbxrefs", []) if x.startswith("SRA:SRR")} & ca_runs)]
        if not fq or bad:
            return f"BAM FASTQ without an SRA run of the SRX ({len(bad)} of {len(fq)})"
    return dict(enc_rep=rep, enc_bam=b["accession"], enc_bam_bytes=b.get("file_size", 0),
                enc_biosample=d.get("biosample_ontology", {}).get("term_name", ""), enc_assay_title=d.get("assay_title", ""),
                enc_run_type=b.get("run_type", ""), enc_mapped_rl=b.get("mapped_read_length", ""),
                enc_pipeline=";".join(sorted({a.get("pipeline_version", "") or "" for a in d.get("analyses", [])
                                              if isinstance(a, dict)})) if d.get("analyses") else "")


def pick(ce, classes, seed, exclude_exp=(), exclude_cell=(), log=None):
    out = []
    for name, assays, layout, (rl0, rl1), *mint in classes:
        hi = 80e6 if assays[0] in ("ATAC-seq", "DNase-seq") else 60e6
        m = (ce.assay_enc.isin(assays) & (ce.layout_ca == layout) & (ce.layout_enc == layout)
             & ce.read_length_ca.between(rl0, rl1) & ce.srr_sub & ce.ca_spots.between(10e6, hi)
             & ~ce.exp_id_enc.isin(exclude_exp) & ~ce.cell_type.isin(exclude_cell))
        if mint:   # fresh2: restrict to, or exclude, the Mint-ChIP-seq ENCODE experiments
            m &= ce.exp_id_enc.isin(MINT_EXP) if mint[0] == "mint" else ~ce.exp_id_enc.isin(MINT_EXP)
            if mint[0] == "mint":
                # added 2026-12-18 after the first fresh2 draw (no data opened): most Mint-ChIP-seq ENCODE replicates
                # hold the runs of several SRX, so 50 of 50 tries failed the replicate test; keep only rows whose
                # ChIP-Atlas runs equal all the runs of the ENCODE experiment (necessary for that test)
                m &= pd.Series([set(str(a).split(";")) == set(str(b).split(";"))
                                for a, b in zip(ce.runs_ca, ce.runs_enc)], index=ce.index)
        c = ce[m]
        if DRY:
            print(name, "eligible", int(m.sum()), flush=True)
            out.append(dict(cls=name, n_eligible=int(m.sum())))
            continue
        # assay order inside a class is a preference: the first assay is tried first
        order = []
        for a in assays:
            ca = c[c.assay_enc == a]
            order += list(ca.index[np.random.default_rng(seed).permutation(len(ca))])
        got = None
        taken = {g["srx"] for g in out} | {g["enc_exp"] for g in out}
        order = [i for i in order if ce.loc[i, "exp_id_ca"] not in taken and ce.loc[i, "exp_id_enc"] not in taken]
        for i in order[:25]:
            r = ce.loc[i]
            runs = set(str(r.runs_ca).split(";"))
            try:
                res = resolve(r.exp_id_enc, runs)
            except Exception as e:  # noqa: BLE001
                res = f"api error {e}"
            ok, size = (head_ok(CA_BW.format(r.exp_id_ca)) if isinstance(res, dict) else (False, 0))
            if isinstance(res, dict) and not ok:
                res = "ChIP-Atlas bigWig missing"
            if log is not None:
                log.append(dict(cls=name, srx=r.exp_id_ca, enc=r.exp_id_enc, result=res if isinstance(res, str) else "ok"))
            if isinstance(res, dict):
                got = dict(cls=name, srx=r.exp_id_ca, enc_exp=r.exp_id_enc, assay=r.assay_enc, layout=layout,
                           read_length=r.read_length_ca, ca_spots=r.ca_spots, ca_pct_mapped=r.ca_map, ca_pct_dup=r.ca_dup,
                           ca_bw_bytes=size, cell_type=r.cell_type, n_eligible=int(m.sum()), **res)
                break
        print(name, "eligible", int(m.sum()), "->", got["srx"] if got else None, flush=True)
        if got:
            out.append(got)
    return pd.DataFrame(out)


def load_excluded(src, outdir, used_files):
    """Candidate table without the calibration, ChIP-Atlas-only and used experiments; returns (ce, used, cal)."""
    ce = pd.read_csv(src, sep="\t", low_memory=False)
    ce["cell_type"] = ce["cell_key"]
    used = pd.concat([pd.read_csv(f"{outdir}/{f}", sep="\t") for f in used_files])
    cal = pd.read_csv(f"{outdir}/fraglen_calib.tsv", sep="\t")
    cao = pd.read_csv(f"{outdir}/caonly_pairs.tsv", sep="\t")
    return ce[~ce.exp_id_ca.isin(set(cal.srx) | set(cao.srx) | set(used.srx))], used, cal


if __name__ == "__main__" and sys.argv[1] in ("verify", "fresh3", "control"):
    # verify: eligible-row counts of the fresh and fresh2 classes on a (rebuilt) table, no API call (MATEFIX.md 6.1)
    src, outdir, mint_list = sys.argv[2:5]
    MINT_EXP |= set(pd.read_csv(mint_list, sep="\t").enc_exp)
    if sys.argv[1] == "verify":
        DRY = True
        ce, used, cal = load_excluded(src, outdir, ("dev_pairs.tsv", "heldout_pairs.tsv"))
        a = pick(ce, CLASSES_FRESH, 20261217, exclude_exp=set(used.enc_exp) | set(cal.enc_exp.dropna()),
                 exclude_cell=set(used.cell_type))
        ce, used, cal = load_excluded(src, outdir, ("dev_pairs.tsv", "heldout_pairs.tsv", "fresh_pairs.tsv"))
        b = pick(ce, CLASSES_FRESH2, 20261218, exclude_exp=set(used.enc_exp) | set(cal.enc_exp.dropna()),
                 exclude_cell=set(used.cell_type))
        pd.concat([a, b]).to_csv(f"{outdir}/verify_counts.tsv", sep="\t", index=False)
    else:
        CHECK_BAM_FASTQS = True
        ce, used, cal = load_excluded(src, outdir, ("dev_pairs.tsv", "heldout_pairs.tsv", "fresh_pairs.tsv",
                                                    "fresh2_pairs.tsv") + (("fresh3_pairs.tsv",) if sys.argv[1] == "control" else ()))
        log = []
        classes = CLASSES_FRESH3 if sys.argv[1] == "fresh3" else CLASSES_CONTROL
        got = pick(ce, classes, 20261219, exclude_exp=set(used.enc_exp) | set(cal.enc_exp.dropna()),
                   exclude_cell=set(used.cell_type), log=log)
        got.to_csv(f"{outdir}/{sys.argv[1]}_pairs.tsv", sep="\t", index=False)
        pd.DataFrame(log).to_csv(f"{outdir}/select_log_{sys.argv[1]}.tsv", sep="\t", index=False)
elif __name__ == "__main__" and sys.argv[1] == "fresh2":
    src, outdir, mint_list = sys.argv[2:5]
    CHECK_BAM_FASTQS = True
    MINT_EXP |= set(pd.read_csv(mint_list, sep="\t").enc_exp)
    ce = pd.read_csv(src, sep="\t", low_memory=False)
    ce["cell_type"] = ce["cell_key"]
    used = pd.concat([pd.read_csv(f"{outdir}/{f}", sep="\t") for f in ("dev_pairs.tsv", "heldout_pairs.tsv",
                                                                        "fresh_pairs.tsv")])
    cal = pd.read_csv(f"{outdir}/fraglen_calib.tsv", sep="\t")
    cao = pd.read_csv(f"{outdir}/caonly_pairs.tsv", sep="\t")
    ce = ce[~ce.exp_id_ca.isin(set(cal.srx) | set(cao.srx) | set(used.srx))]
    log = []
    fresh2 = pick(ce, CLASSES_FRESH2, 20261218, exclude_exp=set(used.enc_exp) | set(cal.enc_exp.dropna()),
                  exclude_cell=set(used.cell_type), log=log)
    fresh2.to_csv(f"{outdir}/fresh2_pairs.tsv", sep="\t", index=False)
    pd.DataFrame(log).to_csv(f"{outdir}/select_log_fresh2.tsv", sep="\t", index=False)
elif __name__ == "__main__" and sys.argv[1] == "fresh":
    src, outdir = sys.argv[2], sys.argv[3]
    ce = pd.read_csv(src, sep="\t", low_memory=False)
    ce["cell_type"] = ce["cell_key"]
    used = pd.concat([pd.read_csv(f"{outdir}/{f}", sep="\t") for f in ("dev_pairs.tsv", "heldout_pairs.tsv")])
    # the fragment-length calibration set (fraglen_calib.py) fitted the recipe: its experiments are excluded too
    cal = pd.read_csv(f"{outdir}/fraglen_calib.tsv", sep="\t")
    cao = pd.read_csv(f"{outdir}/caonly_pairs.tsv", sep="\t")
    ce = ce[~ce.exp_id_ca.isin(set(cal.srx) | set(cao.srx) | set(used.srx))]
    log = []
    fresh = pick(ce, CLASSES_FRESH, 20261217, exclude_exp=set(used.enc_exp) | set(cal.enc_exp.dropna()),
                 exclude_cell=set(used.cell_type), log=log)
    fresh.to_csv(f"{outdir}/fresh_pairs.tsv", sep="\t", index=False)
    pd.DataFrame(log).to_csv(f"{outdir}/select_log_fresh.tsv", sep="\t", index=False)
elif __name__ == "__main__":
    src, outdir = sys.argv[1], sys.argv[2]
    ce = pd.read_csv(src, sep="\t", low_memory=False)
    ce["cell_type"] = ce["cell_key"]
    log = []
    dev = pick(ce, CLASSES_DEV, 1, log=log)
    dev.to_csv(f"{outdir}/dev_pairs.tsv", sep="\t", index=False)
    held = pick(ce, CLASSES_HELD, 20261216, exclude_exp=set(dev.enc_exp), exclude_cell=set(dev.cell_type), log=log)
    held.to_csv(f"{outdir}/heldout_pairs.tsv", sep="\t", index=False)
    pd.DataFrame(log).to_csv(f"{outdir}/select_log.tsv", sep="\t", index=False)
