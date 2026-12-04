"""Epi4D pilot: gather the small summaries from the node into TSVs (run on cs-venus-03).

usage: python collect.py <out dir>

Writes experiments.tsv, views.tsv, replicates.tsv, gate_a.tsv, steps.tsv, jobs.tsv, disk.tsv.
jobs.tsv is `sacct` for every pilot job (name prefix e4_ or epi4d_), job-hours = ElapsedRaw x
AllocCPUS / 3600.
"""
import csv
import glob
import json
import os
import subprocess
import sys
from pathlib import Path

R = Path("/localscratch/mfa76/epi4d_pilot")


def write(path, rows):
    if not rows:
        return
    keys = []
    for r in rows:
        keys += [k for k in r if k not in keys]
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main(out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    exps, views, reps, gates, steps = [], [], [], [], []
    for mp in sorted(glob.glob(str(R / "work" / "*" / "meta.json"))):
        exp = Path(mp).parent.name
        wm = json.load(open(mp))
        om_p = R / "out" / exp / "meta.json"
        om = json.load(open(om_p)) if om_p.exists() else {}
        gb_p = R / "out" / exp / "gate" / "gate_b.json"
        gb = json.load(open(gb_p)) if gb_p.exists() else {}
        ga_p = R / "out" / exp / "gate" / "gate_a.json"
        ga = json.load(open(ga_p)) if ga_p.exists() else {}
        chk = om.get("view_checks", {})
        row = {"experiment": exp, "kind": wm["kind"], "assay": wm["assay"],
               "n_bams": len(wm["reps"]), "paired_end": wm.get("paired_end"),
               "lines_base": wm.get("lines_base"), "lines_nodedup": wm.get("lines_nodedup"),
               "lines_mapq0": wm.get("lines_mapq0"),
               "fraglen_reps": ",".join(map(str, wm.get("fraglen_reps", []))),
               "fraglen": wm.get("fraglen", ""), "ext": ",".join(map(str, om.get("ext", []))),
               "ctl_subsample": om.get("ctl_subsample", ""),
               "check_pr_sum": chk.get("pr_halves_sum_to_base"),
               "check_depth_nested": chk.get("depth_nested"),
               "check_starts_total": all(chk.get("starts_total_equals_main_chrom_lines", {}).values())
               if chk else "",
               "check_base_lines": chk.get("base_lines_equal_pooled_filtered_lines"),
               "gate_b": gb.get("result", ""), "gate_b_n_bins": gb.get("n_bins", ""),
               "gate_b_n_differing": gb.get("n_differing_centre", ""),
               "gate_b_nmse_vs_bin_mean": gb.get("nmse_vs_bin_mean", "")}
        for k, g in ga.items():
            tag = {"signal p-value": "pval", "fold change over control": "fc"}.get(k, "dnase_diag")
            row[f"{tag}_pearson"] = round(g["pearson"], 5)
            row[f"{tag}_spearman"] = round(g["spearman_2M_sample"], 5)
            row[f"{tag}_median_abs_diff"] = round(g["median_abs_diff"], 5)
            gates.append({"experiment": exp, "assay": wm["assay"], "track": k,
                          **{kk: v for kk, v in g.items() if kk not in ("per_chrom_pearson", "chroms")}})
        exps.append(row)
        for v, d in om.get("views", {}).items():
            views.append({"experiment": exp, "assay": wm["assay"], "view": v, **d})
        pj = R / "out" / exp / "pe2se.json"
        if pj.exists():
            p = json.load(open(pj))
            views.append({"experiment": exp, "assay": wm["assay"], "view": "pe2se",
                          "lines": p["pe2se_lines"], "h5_bytes": p["h5_bytes"],
                          "rep1_pe_base_lines": p["rep1_pe_base_lines"]})
        for name, r in wm["reps"].items():
            fs = r.get("flagstat_unfiltered", "").splitlines()
            reps.append({"experiment": exp, "bam": name, "paired_end": r["paired_end"],
                         "unfiltered_total": fs[0].split()[0] if fs else "",
                         "lines_base": r["arms"]["base"]["lines"],
                         "lines_nodedup": r["arms"]["nodedup"]["lines"],
                         "lines_mapq0": r["arms"]["mapq0"]["lines"],
                         "fraglen": r.get("fraglen", ""),
                         "flagstat_duplicates": next((l.split()[0] for l in fs if "duplicates" in l), "")})
    for sp in sorted(glob.glob(str(R / "out" / "*" / "steps_*.tsv"))):
        steps += list(csv.DictReader(open(sp), delimiter="\t"))
    write(out / "experiments.tsv", exps)
    write(out / "views.tsv", views)
    write(out / "replicates.tsv", reps)
    write(out / "gate_a.tsv", gates)
    write(out / "steps.tsv", steps)
    s = subprocess.run(["sacct", "-u", os.environ.get("USER", "mfa76"), "-S", "2026-12-02", "-X", "-P",
                        "--format=JobID,JobName%60,State,ElapsedRaw,AllocCPUS,ReqMem,Start,End"],
                       capture_output=True, text=True).stdout.splitlines()
    m = subprocess.run(["sacct", "-u", os.environ.get("USER", "mfa76"), "-S", "2026-12-02", "-P",
                        "--format=JobID,MaxRSS"], capture_output=True, text=True).stdout.splitlines()
    rss = {}
    for line in m[1:]:
        j, v = line.split("|")
        base = j.split(".")[0]
        if v:
            kb = float(v[:-1]) * {"K": 1, "M": 1024, "G": 1024 ** 2}.get(v[-1], 1 / 1024) if v[-1] in "KMG" else float(v) / 1024
            rss[base] = max(rss.get(base, 0), kb)
    jobs = []
    hdr = s[0].split("|") if s else []
    for line in s[1:]:
        d = dict(zip(hdr, line.split("|")))
        if not (d["JobName"].startswith("e4_") or d["JobName"].startswith("epi4d_")):
            continue
        d["job_hours"] = round(int(d["ElapsedRaw"] or 0) * int(d["AllocCPUS"] or 0) / 3600, 3)
        d["MaxRSS_GB"] = round(rss.get(d["JobID"], 0) / 1024 ** 2, 2)
        jobs.append(d)
    write(out / "jobs.tsv", jobs)
    disk = []
    for d in sorted(glob.glob(str(R / "work" / "*")) + glob.glob(str(R / "out" / "*"))
                    + [str(R / "dl" / "files"), str(R / "env"), str(R / "images")]):
        b = subprocess.run(["du", "-sb", d], capture_output=True, text=True).stdout.split()
        disk.append({"path": d, "bytes": b[0] if b else ""})
    write(out / "disk.tsv", disk)


if __name__ == "__main__":
    main(sys.argv[1])
