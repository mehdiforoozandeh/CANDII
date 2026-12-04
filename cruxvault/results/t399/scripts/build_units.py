"""Build one experiment table across ENCODE, ChIP-Atlas and EpiATLAS, link records that share
reads, and deduplicate (t399 availability survey).

Inputs (paths relative to <scratch>): work/encode_experiments.tsv, work/encode_files.tsv,
work/chipatlas_hg38.tsv, dl/ena/*.tsv, dl/epiatlas/*.csv, work/epiatlas_dirs.tsv.
Outputs: <scratch>/work/units.tsv (one row per source experiment, with its dedup component),
<scratch>/work/links.tsv (every link edge and its method).

usage: python -I build_units.py <scratch>
"""
import glob
import os
import re
import statistics
import sys
from collections import Counter, defaultdict

import pandas as pd

S = sys.argv[1]
W = os.path.join(S, "work")
READ_OK = {"released", "archived"}
BAM_OUT = {"alignments", "unfiltered alignments", "redacted alignments",
           "redacted unfiltered alignments"}
KEEP_VARIANTS = {"H2AFZ", "H3F3A"}
MARK_RE = re.compile(r"(ac|me\d?|ph|ub\d?|Ub|cit|la|cr|bhb|hib|bu|pr|su|suc|sc|ox)$")


def tsv(p):
    return pd.read_csv(p, sep="," if p.endswith(".csv") else "\t", dtype=str,
                       keep_default_na=False)


def cell_key(x):
    return re.sub(r"[^a-z0-9]", "", x.lower())


def rl_bin(x):
    if x is None:
        return "unknown"
    for hi, lab in [(36, "<=36"), (50, "37-50"), (75, "51-75"), (100, "76-100"),
                    (150, "101-150")]:
        if x <= hi:
            return lab
    return ">150"


def assay_group(a):
    if a in ("DNase-seq", "ATAC-seq"):
        return "accessibility"
    if a in ("CTCF", "POLR2A"):
        return a
    if a == "control":
        return "control"
    if a == "RNA-seq":
        return "RNA-seq"
    return "histone"


def is_candidate_histone(a):
    return a in KEEP_VARIANTS or bool(MARK_RE.search(a))


# ------------------------------------------------------------------ ENA runs
ena = pd.concat([tsv(p) for p in glob.glob(os.path.join(S, "dl/ena/ena_*.tsv"))])
ena = ena.drop_duplicates("run_accession")
run2srx = dict(zip(ena.run_accession, ena.experiment_accession))
ena_by_exp = {k: g for k, g in ena.groupby("experiment_accession")}


def ena_layout_rl(srx):
    g = ena_by_exp.get(srx)
    if g is None or len(g) == 0:
        return "unknown", None, "", "", ""
    lays = set(g.library_layout)
    lay = "PE" if lays == {"PAIRED"} else "SE" if lays == {"SINGLE"} else "mixed"
    rls = []
    for _, r in g.iterrows():
        try:
            rc, bc = int(r.read_count), int(r.base_count)
        except ValueError:
            continue
        if rc > 0:
            rls.append(bc / rc / (2 if r.library_layout == "PAIRED" else 1))
    rl = round(statistics.median(rls)) if rls else None
    study = ";".join(sorted(set(g.study_accession)))
    center = ";".join(sorted(set(g.center_name)))
    blob = " ".join(g.experiment_title) + " " + " ".join(g.experiment_alias) + " " + \
        " ".join(g.library_name)
    return lay, rl, study, center, blob


units = []

# ------------------------------------------------------------------ ENCODE
ee = tsv(os.path.join(W, "encode_experiments.tsv"))
ef = tsv(os.path.join(W, "encode_files.tsv"))
ef = ef[ef.restricted != "True"]
fq = ef[(ef.file_format == "fastq") & ef.status.isin(READ_OK)]
bam = ef[(ef.file_format == "bam") & ef.status.isin(READ_OK) & ef.output_type.isin(BAM_OUT)]
fq_by = {k: g for k, g in fq.groupby("dataset")}
bam38 = set(bam[bam.assembly == "GRCh38"].dataset)
bam19 = set(bam[bam.assembly == "hg19"].dataset)
encff2exp = dict(zip(ef.accession, ef.dataset))
QMAP = {"dnase": "DNase-seq", "atac": "ATAC-seq", "control": "control", "control_mint": "control",
        "rna_total": "RNA-seq", "rna_polya": "RNA-seq", "rna_polyaminus": "RNA-seq",
        "tf_ctcf": "CTCF", "tf_polr2a": "POLR2A"}
for _, e in ee.iterrows():
    assay = QMAP.get(e["query"]) or e["target.label"]
    g = fq_by.get(e.accession)
    srr, lay, rl = [], "unknown", None
    if g is not None:
        rts = set(g.run_type) - {""}
        lay = ("PE" if rts == {"paired-ended"} else "SE" if rts == {"single-ended"}
               else "mixed" if rts else "unknown")
        rls = [int(x) for x in g.read_length if x.isdigit()]
        rl = round(statistics.median(rls)) if rls else None
        for d in g.dbxrefs:
            srr += re.findall(r"SRA:(\w+)", d)
    status = ("bam" if e.accession in bam38 else
              "reads_only" if g is not None else
              "bam_hg19_only" if e.accession in bam19 else "none")
    srx = sorted({run2srx[r] for r in srr if r in run2srx})
    units.append(dict(
        source="ENCODE", exp_id=e.accession, assay=assay, assay_detail=e.assay_title,
        cell_type=e["biosample_ontology.term_name"], donor=e["replicates.library.biosample.donor.accession"],
        lab=e["lab.title"], project=e["award.project"], status=status, layout=lay,
        read_length=rl, runs=";".join(sorted(set(srr))), srx=";".join(srx),
        n_runs_unmapped=len({r for r in srr if r not in run2srx}),
        gsm=";".join(re.findall(r"GEO:(GSM\d+)", e.dbxrefs)), enc_refs="",
        study="", ena_blob="", has_runs_public=int(g is not None)))

# ------------------------------------------------------------------ ChIP-Atlas
ca = tsv(os.path.join(W, "chipatlas_hg38.tsv"))
for _, r in ca.iterrows():
    lay, rl, study, center, blob = ena_layout_rl(r.experiment)
    found = r.experiment in ena_by_exp
    units.append(dict(
        source="ChIP-Atlas", exp_id=r.experiment, assay=r.assay, assay_detail=r.antigen,
        cell_type=r.cell_type, donor=r.donor, lab=study or "unknown_study", project=center,
        status="reads_only" if found else "reads_unverified", layout=lay, read_length=rl,
        runs=";".join(sorted(ena_by_exp[r.experiment].run_accession)) if found else "",
        srx=r.experiment, n_runs_unmapped=0, gsm=r.gsm, enc_refs=r.encode_accessions,
        study=study, ena_blob=(r.title + " " + blob)[:400], has_runs_public=int(found)))

# ------------------------------------------------------------------ EpiATLAS
em = tsv(os.path.join(S, "dl/epiatlas/EpiATLAS_experiment_metadata.csv"))
sm = tsv(os.path.join(S, "dl/epiatlas/IHEC_sample_metadata_harmonization.v2.0_extended.csv"))
sm["epi"] = sm.EpiRR.str.split(".").str[0]
cell = {r.epi: (r.harmonized_cell_line or r.automated_harmonized_sample_ontology_term)
        for _, r in sm.iterrows()}
donor = dict(zip(sm.epi, sm.harmonized_donor_id))
dirs = tsv(os.path.join(W, "epiatlas_dirs.tsv"))
has_input = {r.epirr for _, r in dirs.iterrows() if "Input" in r.subdirs.split(";")}


def epi_runs(field):
    toks = [t for t in field.split(";") if t and t != "nan"]
    srr = [t for t in toks if re.match(r"^[SED]RR\d+$", t)]
    encff = [t for t in toks if t.startswith("ENCFF")]
    ctrl = [t for t in toks if t[:4] in ("EGAR", "EGAX", "JGAR")]
    return toks, srr, encff, ctrl


def epi_lay(v):
    return {"true": "PE", "false": "SE", "mix": "mixed"}.get(v, "unknown")


def epi_rl(v):
    xs = []
    for x in v.split(";"):  # values such as "42-43" (a range) count as their upper end
        nums = re.findall(r"\d+(?:\.\d+)?", x)
        if nums:
            xs.append(max(float(n) for n in nums))
    return round(statistics.median(xs)) if xs else None


ctl_sets = defaultdict(list)
for _, r in em.iterrows():
    epi = r.epirr_id_without_version
    toks, srr, encff, ctrl = epi_runs(r.inputs)
    public = len(toks) > 0 and not ctrl
    srx = sorted({run2srx[x] for x in srr if x in run2srx})
    encx = sorted({encff2exp[x] for x in encff if x in encff2exp})
    if r.assay_type == "ChIP-Seq":
        assay, status = r.experiment_type, "bam"
    elif r.assay_type == "RNA-Seq":
        assay = "RNA-seq"
        status = "quant_only+reads" if public else "quant_only"
    else:
        continue  # WGBS excluded by the spec
    units.append(dict(
        source="EpiATLAS", exp_id=f"{r.epirr_id}:{r.uuid}", assay=assay, assay_detail=r.experiment_type,
        cell_type=cell.get(epi, ""), donor=donor.get(epi, ""), lab=r.data_generating_centre,
        project=r.data_generating_centre, status=status, layout=epi_lay(r.paired_end),
        read_length=epi_rl(r.original_read_length), runs=";".join(srr + encff), srx=";".join(srx),
        n_runs_unmapped=len([x for x in srr if x not in run2srx]) + len([x for x in encff if x not in encff2exp]),
        gsm="", enc_refs=";".join(encx), study="", ena_blob="",
        has_runs_public=int(public)))
    if r.assay_type == "ChIP-Seq" and r.inputs_ctl not in ("", "nan"):
        ctl_sets[r.inputs_ctl].append(r)
for key, rows in ctl_sets.items():
    r = rows[0]
    toks, srr, encff, ctrl = epi_runs(key)
    epis = {x.epirr_id_without_version for x in rows}
    status = "bam" if epis & has_input else "bam_not_found"
    srx = sorted({run2srx[x] for x in srr if x in run2srx})
    encx = sorted({encff2exp[x] for x in encff if x in encff2exp})
    units.append(dict(
        source="EpiATLAS", exp_id="ctl:" + key[:60], assay="control", assay_detail="Input",
        cell_type=cell.get(r.epirr_id_without_version, ""), donor=donor.get(r.epirr_id_without_version, ""),
        lab=r.data_generating_centre, project=r.data_generating_centre, status=status,
        layout=epi_lay(r.paired_end), read_length=epi_rl(r.original_read_length_ctl),
        runs=";".join(srr + encff), srx=";".join(srx),
        n_runs_unmapped=len([x for x in srr if x not in run2srx]) + len([x for x in encff if x not in encff2exp]),
        gsm="", enc_refs=";".join(encx), study="", ena_blob="",
        has_runs_public=int(len(toks) > 0 and not ctrl),
        extra_cells=";".join(sorted({cell.get(x.epirr_id_without_version, "") for x in rows}))))

U = pd.DataFrame(units)
U["extra_cells"] = U.get("extra_cells", pd.Series(dtype=str)).fillna("")
U["extra_cell_keys"] = U.extra_cells.map(lambda v: ";".join(sorted({cell_key(x) for x in v.split(";") if x})))
U["uid"] = U.source + "|" + U.exp_id
U["assay_group"] = U.assay.map(assay_group)
U["candidate"] = U.apply(lambda r: r.assay_group != "histone" or is_candidate_histone(r.assay), axis=1)
U["cell_key"] = U.cell_type.map(cell_key)
# ChIP-Atlas placeholder cell types carry no identity; they enter no cell-type count
U.loc[U.cell_key.isin({"unclassified", "nodescription", "nan", "na"}), "cell_key"] = ""
U["rl_bin"] = U.read_length.map(lambda x: rl_bin(None if pd.isna(x) else x))

# ------------------------------------------------------------------ links
idx = {}
for _, r in U.iterrows():
    idx[r.uid] = r
enc_by_acc = {r.exp_id: r.uid for _, r in U[U.source == "ENCODE"].iterrows()}
for _, e in ee.iterrows():
    for lib in filter(None, e["replicates.library.accession"].split(";")):
        enc_by_acc[lib] = "ENCODE|" + e.accession
enc_by_srx = defaultdict(set)
enc_by_gsm = defaultdict(set)
for _, r in U[U.source == "ENCODE"].iterrows():
    for x in filter(None, r.srx.split(";")):
        enc_by_srx[x].add(r.uid)
    for x in filter(None, r.gsm.split(";")):
        enc_by_gsm[x].add(r.uid)
ca_by_srx = {r.exp_id: r.uid for _, r in U[U.source == "ChIP-Atlas"].iterrows()}
edges = []
for _, r in U[U.source == "ChIP-Atlas"].iterrows():
    for u in enc_by_srx.get(r.exp_id, ()):
        edges.append((r.uid, u, "run_accession"))
    for a in filter(None, r.enc_refs.split(";")):
        if a in enc_by_acc:
            edges.append((r.uid, enc_by_acc[a], "encode_accession_in_metadata"))
    for gsm in filter(None, r.gsm.split(";")):
        for u in enc_by_gsm.get(gsm, ()):
            edges.append((r.uid, u, "gsm"))
for _, r in U[U.source == "EpiATLAS"].iterrows():
    for a in filter(None, r.enc_refs.split(";")):
        if a in enc_by_acc:
            edges.append((r.uid, enc_by_acc[a], "encff_input"))
    for x in filter(None, r.srx.split(";")):
        for u in enc_by_srx.get(x, ()):
            edges.append((r.uid, u, "run_accession"))
        if x in ca_by_srx:
            edges.append((r.uid, ca_by_srx[x], "run_accession"))
L = pd.DataFrame(edges, columns=["a", "b", "method"]).drop_duplicates()
L["assay_a"] = L.a.map(lambda u: idx[u].assay)
L["assay_b"] = L.b.map(lambda u: idx[u].assay)
L["same_assay"] = (L.assay_a == L.assay_b).astype(int)
L.to_csv(os.path.join(W, "links.tsv"), sep="\t", index=False)

parent = {u: u for u in U.uid}


def find(x):
    while parent[x] != x:
        parent[x] = parent[parent[x]]
        x = parent[x]
    return x


for _, e in L[L.same_assay == 1].iterrows():
    ra, rb = find(e.a), find(e.b)
    if ra != rb:
        parent[ra] = rb
U["component"] = U.uid.map(find)
U.to_csv(os.path.join(W, "units.tsv"), sep="\t", index=False)
print(U.groupby(["source", "assay_group"]).size())
print("components", U.component.nunique(), "units", len(U))
print(L.groupby(["method", "same_assay"]).size())
