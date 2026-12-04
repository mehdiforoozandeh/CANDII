"""Summary tables for the t399 availability survey, from work/units.tsv and work/links.tsv.

usage: python -I summarize.py <scratch> <results_dir>
"""
import glob
import os
import sys
from collections import defaultdict

import pandas as pd

S, R = sys.argv[1], sys.argv[2]
W = os.path.join(S, "work")
os.makedirs(R, exist_ok=True)
U = pd.read_csv(os.path.join(W, "units.tsv"), sep="\t", dtype=str, keep_default_na=False)
L = pd.read_csv(os.path.join(W, "links.tsv"), sep="\t", dtype=str, keep_default_na=False)
U["candidate"] = U.candidate == "True"
arch = pd.read_csv(os.path.join(W, "chipatlas_encode_archived.tsv"), sep="\t", dtype=str)
SRC = ["ENCODE", "ChIP-Atlas", "EpiATLAS"]
PRIO = {"ENCODE": 0, "EpiATLAS": 1, "ChIP-Atlas": 2}


def out(df, name):
    df.to_csv(os.path.join(R, name), sep="\t", index=False)
    return df


# ------------------------------------------------------------------ components
U["prio"] = U.source.map(PRIO)
Us = U.sort_values(["component", "prio"])
C = Us.groupby("component").agg(
    assay=("assay", "first"), assay_group=("assay_group", "first"),
    candidate=("candidate", "first"), cell_key=("cell_key", "first"),
    cell_type=("cell_type", "first"), lab=("lab", "first"),
    sources=("source", lambda s: "+".join(sorted(set(s), key=PRIO.get))),
    statuses=("status", lambda s: ";".join(sorted(set(s)))),
    n_members=("uid", "size"),
    n_encode=("source", lambda s: (s == "ENCODE").sum()),
    blob=("ena_blob", " ".join), enc_refs=("enc_refs", ";".join),
    extra_cell_keys=("extra_cell_keys", lambda s: ";".join(x for x in s if x))).reset_index()


def comp_status(st):
    s = set(st.split(";"))
    if "bam" in s:
        return "bam_released"
    if s & {"reads_only", "quant_only+reads", "bam_hg19_only"}:
        return "reads_only"
    if "quant_only" in s:
        return "quant_only"
    return "unverified"


C["status"] = C.statuses.map(comp_status)
C.drop(columns=["blob"]).to_csv(os.path.join(W, "components.tsv"), sep="\t", index=False)

# ------------------------------------------------------------------ (a) experiments per assay
rows = []
for (assay, grp, cand), g in U.groupby(["assay", "assay_group", "candidate"]):
    c = C[C.assay == assay]
    r = dict(assay=assay, assay_group=grp, candidate=int(cand))
    for s in SRC:
        gs = g[g.source == s]
        r[f"{s}_total"] = len(gs)
        for st in ["bam", "reads_only", "bam_hg19_only", "quant_only", "quant_only+reads",
                   "reads_unverified", "bam_not_found", "none"]:
            n = int((gs.status == st).sum())
            if n:
                r[f"{s}_{st}"] = n
    r["dedup_total"] = len(c)
    r["dedup_bam_released"] = int((c.status == "bam_released").sum())
    r["dedup_reads_only"] = int((c.status == "reads_only").sum())
    r["dedup_quant_only"] = int((c.status == "quant_only").sum())
    r["dedup_unverified"] = int((c.status == "unverified").sum())
    r["dedup_merged_across_sources"] = int(c.sources.str.contains(r"\+").sum())
    r["dedup_chipatlas_only"] = int((c.sources == "ChIP-Atlas").sum())
    r["dedup_epiatlas_only"] = int((c.sources == "EpiATLAS").sum())
    rows.append(r)
A = pd.DataFrame(rows).fillna(0)
for col in A.columns:
    if col not in ("assay", "assay_group"):
        A[col] = A[col].astype(int)
A = A.sort_values(["assay_group", "dedup_total"], ascending=[True, False])
out(A, "per_assay_experiments.tsv")
G = A.groupby(["assay_group", "candidate"]).sum(numeric_only=True).reset_index()
G["n_assays"] = A.groupby(["assay_group", "candidate"]).size().values
out(G, "per_group_experiments.tsv")

# ------------------------------------------------------------------ (b) cell types and donors
rows = []
for assay, g in U.groupby("assay"):
    r = dict(assay=assay, assay_group=g.assay_group.iloc[0], candidate=int(g.candidate.iloc[0]))
    for s in SRC:
        gs = g[(g.source == s) & (g.cell_key != "")]
        r[f"{s}_cell_types"] = gs.cell_key.nunique()
        d = gs.donor.str.split(";").explode()
        r[f"{s}_donors"] = d[(d != "") & (d.str.lower() != "nan")].nunique()
        r[f"{s}_exps_with_donor"] = int(((gs.donor != "") & (gs.donor.str.lower() != "nan")).sum())
    c = C[(C.assay == assay) & (C.cell_key != "")]
    r["dedup_cell_types"] = c.cell_key.nunique()
    r["dedup_cell_types_bam_released"] = c[c.status == "bam_released"].cell_key.nunique()
    rows.append(r)
out(pd.DataFrame(rows).sort_values(["assay_group", "dedup_cell_types"], ascending=[True, False]),
    "per_assay_celltypes.tsv")
rows = []
for (grp, cand), g in U.groupby(["assay_group", "candidate"]):
    r = dict(assay_group=grp, candidate=int(cand))
    for s in SRC:
        gs = g[(g.source == s) & (g.cell_key != "")]
        r[f"{s}_cell_types"] = gs.cell_key.nunique()
        d = gs.donor.str.split(";").explode()
        r[f"{s}_donors"] = d[(d != "") & (d.str.lower() != "nan")].nunique()
    c = C[(C.assay_group == grp) & (C.candidate == cand) & (C.cell_key != "")]
    r["dedup_cell_types"] = c.cell_key.nunique()
    rows.append(r)
out(pd.DataFrame(rows), "per_group_celltypes.tsv")

# ------------------------------------------------------------------ (c) layout and read length
BINS = ["<=36", "37-50", "51-75", "76-100", "101-150", ">150", "unknown"]
rows = []
for (grp, cand, s), g in U.groupby(["assay_group", "candidate", "source"]):
    r = dict(assay_group=grp, candidate=int(cand), source=s, n=len(g))
    for lay in ["SE", "PE", "mixed", "unknown"]:
        r[lay] = int((g.layout == lay).sum())
    for b in BINS:
        r[f"rl_{b}"] = int((g.rl_bin == b).sum())
    rl = pd.to_numeric(g.read_length, errors="coerce").dropna()
    r["rl_median"] = int(rl.median()) if len(rl) else ""
    r["rl_p10"] = int(rl.quantile(0.1)) if len(rl) else ""
    r["rl_p90"] = int(rl.quantile(0.9)) if len(rl) else ""
    rows.append(r)
out(pd.DataFrame(rows), "layout_readlength_by_group.tsv")
rows = []
for (assay, s), g in U.groupby(["assay", "source"]):
    r = dict(assay=assay, source=s, n=len(g))
    for lay in ["SE", "PE", "mixed", "unknown"]:
        r[lay] = int((g.layout == lay).sum())
    rl = pd.to_numeric(g.read_length, errors="coerce").dropna()
    r["rl_median"] = int(rl.median()) if len(rl) else ""
    r["rl_min"] = int(rl.min()) if len(rl) else ""
    r["rl_max"] = int(rl.max()) if len(rl) else ""
    rows.append(r)
out(pd.DataFrame(rows), "layout_readlength_by_assay.tsv")

# ------------------------------------------------------------------ (d) replicate ladder
def ladder(df, comp_level):
    rows = []
    for assay, g in df[df.cell_key != ""].groupby("assay"):
        k = g.groupby("cell_key")
        n_exp = k.size()
        n_lab = k.lab.nunique()
        rows.append(dict(assay=assay, assay_group=g.assay_group.iloc[0],
                         candidate=int(g.candidate.iloc[0]), groups=len(n_exp),
                         groups_ge2_experiments=int((n_exp >= 2).sum()),
                         groups_ge2_labs=int((n_lab >= 2).sum()),
                         experiments_in_ge2_groups=int(n_exp[n_exp >= 2].sum())))
    return pd.DataFrame(rows)


lad = []
for s in SRC:
    d = ladder(U[U.source == s], False)
    d.insert(0, "scope", s)
    lad.append(d)
d = ladder(C, True)
d.insert(0, "scope", "dedup_all")
lad.append(d)
d = ladder(C[C.status == "bam_released"], True)
d.insert(0, "scope", "dedup_bam_released")
lad.append(d)
LAD = pd.concat(lad)
out(LAD, "replicate_ladder_by_assay.tsv")
LG = LAD.groupby(["scope", "assay_group", "candidate"])[
    ["groups", "groups_ge2_experiments", "groups_ge2_labs", "experiments_in_ge2_groups"]].sum().reset_index()
out(LG, "replicate_ladder_by_group.tsv")

# ------------------------------------------------------------------ cross-assay view
def coverage(df, scope):
    df = df[df.cell_key != ""]
    cand = df[df.candidate & ~df.assay_group.isin(["control", "RNA-seq"])]
    per = cand.groupby("cell_key").assay.apply(lambda s: sorted(set(s)))
    cdf = df[df.assay == "control"]
    ctl = set(cdf.cell_key) | {x for v in cdf.extra_cell_keys for x in v.split(";") if x}
    rna = set(df[df.assay == "RNA-seq"].cell_key)
    cells = sorted(set(per.index) | ctl | rna)
    rows = []
    for c in cells:
        a = per.get(c, [])
        rows.append(dict(scope=scope, cell_key=c, n_candidate_assays=len(a),
                         has_control=int(c in ctl), has_rna=int(c in rna), assays=",".join(a)))
    return pd.DataFrame(rows)


cov = []
for s in SRC:
    cov.append(coverage(U[U.source == s], s))
cov.append(coverage(C, "dedup_all"))
cov.append(coverage(C[C.status == "bam_released"], "dedup_bam_released"))
cov.append(coverage(C[C.status.isin(["bam_released", "quant_only"])], "dedup_bam_released_plus_rna_quant"))
COV = pd.concat(cov)
names = C.groupby("cell_key").cell_type.first()
COV["example_name"] = COV.cell_key.map(names).fillna("")
out(COV[COV.scope == "dedup_all"].sort_values("n_candidate_assays", ascending=False),
    "celltype_coverage_dedup.tsv")
COV.to_csv(os.path.join(W, "celltype_coverage_all_scopes.tsv"), sep="\t", index=False)
rows = []
for scope, g in COV.groupby("scope", sort=False):
    for k in [1, 3, 5, 8]:
        h = g[g.n_candidate_assays >= k]
        rows.append(dict(scope=scope, k=k, cell_types=len(h), with_rna=int(h.has_rna.sum()),
                         with_control=int(h.has_control.sum()),
                         with_rna_and_control=int((h.has_rna & h.has_control).sum())))
out(pd.DataFrame(rows), "celltype_coverage_k.tsv")

# ------------------------------------------------------------------ dedup mapping stats
rows = []
ca = U[U.source == "ChIP-Atlas"]
rows.append(dict(item="chipatlas_experiments", n=len(ca)))
rows.append(dict(item="chipatlas_experiments_with_ena_runs", n=int((ca.runs != "").sum())))
rows.append(dict(item="chipatlas_experiments_without_ena_runs_unmappable", n=int((ca.runs == "").sum())))
rows.append(dict(item="chipatlas_with_gsm_in_title", n=int((ca.gsm != "").sum())))
rows.append(dict(item="chipatlas_with_encode_accession_in_metadata", n=int((ca.enc_refs != "").sum())))
enc = U[U.source == "ENCODE"]
noread = enc[enc.runs == ""]
rows.append(dict(item="encode_experiments", n=len(enc)))
rows.append(dict(item="encode_experiments_with_sra_runs", n=int((enc.runs != "").sum())))
rows.append(dict(item="encode_experiments_no_sra_run_dbxref", n=len(noread)))
rows.append(dict(item="encode_experiments_with_runs_mapped_to_srx", n=int((enc.srx != "").sum())))
rows.append(dict(item="encode_runs_not_found_in_ena_non_rna", n=int(pd.to_numeric(enc[enc.assay_group != "RNA-seq"].n_runs_unmapped).sum())))
epi = U[U.source == "EpiATLAS"]
rows.append(dict(item="epiatlas_units", n=len(epi)))
rows.append(dict(item="epiatlas_units_with_public_reads", n=int((epi.has_runs_public == "1").sum())))
rows.append(dict(item="epiatlas_units_public_reads_linked", n=int(((epi.has_runs_public == "1") & ((epi.srx != "") | (epi.enc_refs != ""))).sum())))
rows.append(dict(item="epiatlas_units_controlled_reads_only_EGA_JGA", n=int((epi.has_runs_public == "0").sum())))
rows.append(dict(item="epiatlas_run_tokens_unmapped", n=int(pd.to_numeric(epi.n_runs_unmapped).sum())))
for (m, sa), g in L.groupby(["method", "same_assay"]):
    rows.append(dict(item=f"link_edges_{m}_same_assay={sa}", n=len(g)))
rows.append(dict(item="units_total", n=len(U)))
rows.append(dict(item="components_total", n=len(C)))
rows.append(dict(item="components_with_ge2_encode_experiments", n=int((C.n_encode >= 2).sum())))
for k, v in C.sources.value_counts().items():
    rows.append(dict(item=f"components_sources={k}", n=int(v)))
rows.append(dict(item="chipatlas_experiments_matching_archived_encode", n=len(arch)))
rows.append(dict(item="chipatlas_cell_type_placeholder_unclassified", n=int((ca.cell_key == "").sum())))
SC = r"(?i)single[- ]?cell|scATAC|snATAC|10x|chromium|sci-ATAC|scRNA|multiome"
for grp, g in ca[ca.ena_blob.str.contains(SC, regex=True)].groupby("assay_group"):
    rows.append(dict(item=f"chipatlas_title_suggests_single_cell_{grp}", n=len(g)))
enc_ca = set(C[C.sources.str.contains("ENCODE") & C.sources.str.contains("ChIP-Atlas")].component)
for grp in ["accessibility", "histone", "CTCF", "POLR2A", "control"]:
    e = enc[(enc.assay_group == grp) & (enc.srx != "")]
    rows.append(dict(item=f"encode_{grp}_with_srx", n=len(e)))
    rows.append(dict(item=f"encode_{grp}_with_srx_found_in_chipatlas", n=int(e.component.isin(enc_ca).sum())))
out(pd.DataFrame(rows), "dedup_summary.tsv")
xa = L[L.same_assay == "0"]
out(xa.groupby(["assay_a", "assay_b", "method"]).size().reset_index(name="n_edges")
    .sort_values("n_edges", ascending=False), "cross_assay_link_conflicts.tsv")

# ------------------------------------------------------------------ ChIP-Atlas re-uploads
ena = pd.concat([pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
                 for p in glob.glob(os.path.join(S, "dl/ena/ena_*.tsv"))]).drop_duplicates("run_accession")
ena = ena[ena.experiment_accession.isin(set(ca.exp_id))]
ena["rc"] = pd.to_numeric(ena.read_count, errors="coerce")
ena = ena[ena.rc >= 100000]
fp = ena.groupby(["read_count", "base_count"]).experiment_accession.apply(lambda s: sorted(set(s)))
fp = fp[fp.map(len) >= 2]
parent = {}


def find(x):
    parent.setdefault(x, x)
    while parent[x] != x:
        parent[x] = parent[parent[x]]
        x = parent[x]
    return x


for exps in fp:
    for e in exps[1:]:
        a, b = find(exps[0]), find(e)
        if a != b:
            parent[a] = b
groups = defaultdict(list)
for x in parent:
    groups[find(x)].append(x)
cai = ca.set_index("exp_id")
rows = []
for i, (k, xs) in enumerate(sorted(groups.items())):
    sub = cai.loc[sorted(xs)]
    rows.append(dict(group=i, n_experiments=len(xs), experiments=";".join(sorted(xs)),
                     assays=";".join(sorted(set(sub.assay))),
                     cell_types=";".join(sorted(set(sub.cell_type)))[:200],
                     studies=";".join(sorted(set(sub.study))),
                     gsms=";".join(sorted(set(sub.gsm)))[:200]))
RU = pd.DataFrame(rows)
out(RU, "chipatlas_suspected_reuploads.tsv")
same = RU[~RU.assays.str.contains(";")] if len(RU) else RU
extra = pd.DataFrame([
    dict(item="chipatlas_reupload_groups", n=len(RU)),
    dict(item="chipatlas_reupload_experiments", n=int(RU.n_experiments.sum())),
    dict(item="chipatlas_reupload_groups_spanning_ge2_studies", n=int(RU.studies.str.contains(";").sum())),
    dict(item="chipatlas_reupload_groups_spanning_ge2_assays", n=int(RU.assays.str.contains(";").sum())),
    dict(item="chipatlas_reupload_possible_further_reduction_same_assay", n=int((same.n_experiments - 1).sum()))])
pd.concat([pd.read_csv(os.path.join(R, "dedup_summary.tsv"), sep="\t"), extra]).to_csv(
    os.path.join(R, "dedup_summary.tsv"), sep="\t", index=False)
gsm_dup = ca[ca.gsm != ""].assign(g=ca.gsm.str.split(";")).explode("g").groupby("g").exp_id.nunique()
print("reupload groups", len(RU), "experiments", int(RU.n_experiments.sum()) if len(RU) else 0,
      "GSMs on >=2 SRX", int((gsm_dup >= 2).sum()))

# ------------------------------------------------------------------ AlphaGenome estimate
cc = C[C.candidate | (C.assay == "control")].copy()
cc = cc[cc.assay_group != "RNA-seq"]
cc["no_encode_member"] = cc.n_encode == 0
cc["encode_hint"] = cc.blob.str.contains(r"ENCODE|ENC(?:SR|LB|BS|FF)\d", regex=True) | (cc.enc_refs.str.strip(";") != "")
arch_uids = set("ChIP-Atlas|" + arch.experiment)
arch_comp = set(U[U.uid.isin(arch_uids)].component)
cc["encode_hint"] = cc.encode_hint | cc.component.isin(arch_comp)
cc["roadmap_or_encode_centre"] = cc.lab.isin(["ENCODE", "NIH_Roadmap_Epigenomics"])
cc["outside_estimate"] = cc.no_encode_member & ~cc.encode_hint & ~cc.roadmap_or_encode_centre
rows = []
for grp, g in cc.groupby("assay_group"):
    h = g[g.outside_estimate]
    rows.append(dict(assay_group=grp, dedup_total=len(g), no_encode_member=int(g.no_encode_member.sum()),
                     dropped_encode_hint=int((g.no_encode_member & (g.encode_hint | g.roadmap_or_encode_centre)).sum()),
                     outside_estimate=len(h),
                     outside_bam_released=int((h.status == "bam_released").sum()),
                     outside_reads_only=int((h.status == "reads_only").sum()),
                     outside_from_epiatlas=int(h.sources.str.contains("EpiATLAS").sum()),
                     outside_chipatlas_only=int((h.sources == "ChIP-Atlas").sum()),
                     outside_cell_types=h.cell_key.nunique()))
AG = pd.DataFrame(rows)
tot = AG.sum(numeric_only=True)
tot["assay_group"] = "all"
tot["outside_cell_types"] = cc[cc.outside_estimate].cell_key.replace("", pd.NA).dropna().nunique()
AG = pd.concat([AG, pd.DataFrame([tot])])
out(AG, "alphagenome_outside_estimate.tsv")
h = cc[cc.outside_estimate & cc.sources.str.contains("EpiATLAS")]
out(h.groupby(["lab", "assay_group"]).size().reset_index(name="n"), "alphagenome_outside_epiatlas_by_centre.tsv")
print(AG.to_string())
print(pd.read_csv(os.path.join(R, "celltype_coverage_k.tsv"), sep="\t").to_string())
print(G.to_string())
