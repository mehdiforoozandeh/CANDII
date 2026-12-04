"""Epi4D pilot: one experiment from its downloaded BAMs to the base view, the view arms, the
signal tracks and the reproduction gate.

    python pilot_run.py prep  <exp>   # filters, tagAligns, xcor, pooling, BAM-level arm tagAligns
    python pilot_run.py build <exp>   # signal tracks, control mixing, counts per view, checks, gates
    python pilot_run.py pe2se <exp>   # paired-end to single-end cost probe on replicate 1

ENCODE steps run the chip-seq-pipeline2 v2.2.2 image's own task scripts (filter, bam2ta, xcor,
spr, macs2_signal_track_*), with chip.wdl / atac.wdl defaults:
  ChIP-seq (histone and TF) and control: encode_task_filter.py --multimapping 0 --mapq-thresh 30
    --dup-marker picard (MAPQ >= 30, -F 1804, -f 2 + fixmate for PE, Picard dedup);
  ATAC-seq: --multimapping 4 --filter-chrs chrM (atac.wdl; MAPQ is not applied when multimapping
    > 0), Tn5 shift in bam2ta;
  DNase-seq (no image of the DNase pipeline here): the same filter with --mapq-thresh 10 (the
    dnase-seq-pipeline v3.0.0 default) and --filter-chrs chrM chrEBV; one tagAlign line per read.
Fragment length: chip.wdl, i.e. xcor of the no-dedup filtered tagAlign (PE: read 1 only, as
chip.wdl does from FASTQ; it also trims R1 to 50 bp, which a BAM start cannot), 15 M reads,
exclusion range -500..max(read length + 10, 100 histone / 50 TF); pooled = rounded mean.
Signal: pooled tagAlign; ChIP against the pooled control, subsampled to
max(5 x ChIP reads, 200 M) when deeper (choose_ctl); ATAC and DNase: the ATAC script (ruling 19).

Views (SPEC section 3), every one a tagAlign that the t400 builder scans
(`read_starts.scan(..., ext=(shift, extsize))`, branch implementation/t400-encode-counts):
  base; pr1, pr2 (encode_task_spr.py, seed = file size); depth50, depth25, depth10 (nested
  Bernoulli thinning of the base, per fragment for PE, seed 7); nodedup (filter
  --no-dup-removal); mapq0 (filter --mapq-thresh 0; ATAC also --multimapping 0); ctlmix25,
  ctlmix50 (ChIP only, synthetic: a fraction a of the ChIP reads is replaced by control reads at
  equal depth); pe2se (2 PE experiments, replicate 1: R1 and R2 realigned as SE with bwa aln).
Counts per view (SPEC section 4): strand-specific 5' starts per 25 bp bin, and the extended
count = MACS2 treat_pileup without --SPMR at the bin-centre base 25 i + 12 (ChIP and control:
shift 0, extsize fraglen; ATAC and DNase: shift -75, extsize 150).
"""
from __future__ import annotations

import csv
import glob
import json
import math
import os
import resource
import shlex
import shutil
import subprocess
import sys
import time
from pathlib import Path

import h5py
import numpy as np

R = Path("/localscratch/mfa76/epi4d_pilot")
CODE = R / "code"
sys.path.insert(0, str(CODE / "t400" / "tools"))
sys.path.insert(0, str(CODE / "t400" / "tools" / "t112"))
from onion_data import read_starts as RS  # noqa: E402

SIF = R / "images" / "chip-seq-pipeline_v2.2.2.sif"
DL = R / "dl" / "files"
CHRSZ = R / "dl" / "ref" / "GRCh38_EBV.chrom.sizes.tsv"
MAIN = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
NTH = int(os.environ.get("SLURM_CPUS_PER_TASK", "4"))
MEM_GB = 14.0
TF = ("CTCF", "POLR2A")
DEPTHS = (0.5, 0.25, 0.1)
MIX = (0.25, 0.5)
CTL_DEPTH_LIMIT, EXP_CTL_RATIO = 200_000_000, 5.0


# --------------------------------------------------------------------------- bookkeeping

def tsv(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


FILES = tsv(CODE / "pilot" / "files.tsv")
PICKS = {r["experiment"]: r for r in tsv(CODE / "pilot" / "picks.tsv")}


def fname(row):
    return row["url"].rstrip("/").split("/")[-1]


def experiment(exp):
    """{kind, assay, bams [(name, pe)], control, users, comparison {kind: path}}."""
    if exp in PICKS:
        p = PICKS[exp]
        a = p["assay"]
        kind = ("atac" if a == "ATAC-seq" else "dnase" if a == "DNase-seq" else "chip")
        rows = [r for r in FILES if r["experiment"] == exp]
        bams = sorted({(fname(r), r["run_type"] == "paired-ended") for r in rows if r["role"] == "chip"})
        ctl = sorted({r["dataset"] for r in rows if r["role"] == "control"})
        comp = {r["kind"]: str(DL / fname(r)) for r in rows if r["role"] == "comparison"}
        return {"exp": exp, "kind": kind, "assay": a, "bams": bams,
                "control": ctl[0] if ctl else None, "comparison": comp, "users": []}
    rows = [r for r in FILES if r["role"] == "control" and r["dataset"] == exp]
    if not rows:
        raise SystemExit(f"unknown experiment {exp}")
    bams = sorted({(fname(r), r["run_type"] == "paired-ended") for r in rows})
    users = sorted({r["experiment"] for r in rows})
    return {"exp": exp, "kind": "control", "assay": "control", "bams": bams, "control": None,
            "comparison": {}, "users": users}


class Steps:
    def __init__(self, exp, stage):
        self.path = R / "out" / exp / f"steps_{stage}.tsv"
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.rows = []
        self.exp, self.stage = exp, stage

    def add(self, step, view, wall, rss_kb=""):
        self.rows.append({"experiment": self.exp, "stage": self.stage, "step": step, "view": view,
                          "wall_s": round(wall, 1), "rss_kb": rss_kb})
        with open(self.path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(self.rows[0]), delimiter="\t",
                               lineterminator="\n")
            w.writeheader()
            w.writerows(self.rows)
        print(f"[{time.strftime('%H:%M:%S')}] {self.exp} {step} {view} {wall:.1f}s", flush=True)


def sh(cmd, cwd=None, image=False, ok_if=None):
    """Run a bash command; `image` runs it inside the pipeline SIF (pilot root bound, /tmp = pilot tmp)."""
    if image:
        cmd = (f"singularity exec --cleanenv --no-home -B {R} -B {R}/tmp:/tmp "
               f"--pwd {shlex.quote(str(cwd or R))} {SIF} bash -c {shlex.quote(cmd)}")
    r = subprocess.run(["bash", "-c", "set -o pipefail; " + cmd], cwd=cwd)
    if r.returncode != 0:
        if ok_if is not None and ok_if():
            print(f"[sh] rc={r.returncode} accepted: outputs complete ({cmd[:120]})", flush=True)
            return
        raise SystemExit(f"failed ({r.returncode}): {cmd[:400]}")


def timed(steps, step, view, cmd, cwd=None, image=False, ok_if=None):
    t0 = time.time()
    sh(cmd, cwd=cwd, image=image, ok_if=ok_if)
    steps.add(step, view, time.time() - t0)


def nlines(path):
    out = subprocess.run(["bash", "-c", f"zcat -f {shlex.quote(str(path))} | wc -l"],
                         capture_output=True, text=True, check=True).stdout
    return int(out.split()[0])


def one(pattern):
    m = sorted(glob.glob(pattern))
    if len(m) != 1:
        raise SystemExit(f"{pattern}: {len(m)} matches {m}")
    return m[0]


# --------------------------------------------------------------------------- prep

def filter_args(e, pe, arm):
    kind = e["kind"]
    mm, mapq, chrs = 0, 30, []
    if kind == "atac":
        mm, chrs = 4, ["chrM"]
    if kind == "dnase":
        mapq, chrs = 10, ["chrM", "chrEBV"]
    nodup = arm == "nodedup"
    if arm == "mapq0":
        mapq, mm = 0, 0
    return (f"{' --paired-end' if pe else ''} --multimapping {mm} --dup-marker picard"
            f" --mapq-thresh {mapq} --filter-chrs {' '.join(chrs)} --chrsz {CHRSZ}"
            f"{' --no-dup-removal' if nodup else ''} --mito-chr-name chrM --nth {NTH}"
            f" --mem-gb {MEM_GB} --picard-java-heap 10G")


def filter_done(d):
    """encode_task_filter.py finished in `d`: one BAM, its index, and the PBC QC it writes last."""
    return (len(list(d.glob("*.bam"))) == 1 and len(list(d.glob("*.bam.bai"))) == 1
            and bool(list(d.glob("*lib_complexity.qc"))))


def raw_index_only_failure(d, raw):
    """The filter's last step copies the raw input BAM into `d` and indexes it, for nothing but
    temp cleanup. Some ENCODE BAMs (old DNase-seq ones) cannot be indexed ("NO_COOR reads not in a
    single block at the end"). If the PBC QC exists, every output was already written: finish the
    script's cleanup (drop the raw copy and the temp BAMs, keep the final BAM and its index)."""
    if not list(d.glob("*lib_complexity.qc")):
        return False
    final = [b for b in d.glob("*.bam") if (d / (b.name + ".bai")).exists()
             and not b.name.endswith(".dupmark.bam") and b.name != raw]
    if len(final) != 1:
        return False
    for f in list(d.glob("*.bam")) + list(d.glob("*.bai")):
        if f not in (final[0], d / (final[0].name + ".bai")):
            f.unlink()
    return True


def prep(exp):
    e = experiment(exp)
    st = Steps(exp, "prep")
    W = R / "work" / exp
    W.mkdir(parents=True, exist_ok=True)
    meta = {"exp": exp, "kind": e["kind"], "assay": e["assay"], "reps": {}}
    tn5 = "" if e["kind"] == "atac" else " --disable-tn5-shift"
    for name, pe in e["bams"]:
        bam = DL / name
        if not (DL / (name + ".md5ok")).exists():
            raise SystemExit(f"{name}: not downloaded or md5 not verified")
        rep = {"bam": str(bam), "paired_end": pe, "arms": {}}
        t0 = time.time()
        fs = subprocess.run(["bash", "-c", f"singularity exec --cleanenv --no-home -B {R} {SIF} "
                             f"samtools flagstat -@ {NTH} {bam}"], capture_output=True, text=True)
        rep["flagstat_unfiltered"] = fs.stdout
        st.add("flagstat", name, time.time() - t0)
        for arm in ("base", "nodedup", "mapq0"):
            d = W / name / arm
            if not list(d.glob("ta/*.tagAlign.gz")):
                d.mkdir(parents=True, exist_ok=True)
                if not filter_done(d):
                    timed(st, f"filter_{arm}", name,
                          f"python3 $(which encode_task_filter.py) {bam}{filter_args(e, pe, arm)} --out-dir {d}",
                          cwd=d, image=True, ok_if=lambda d=d, raw=bam.name: raw_index_only_failure(d, raw))
                fb = [p for p in d.glob("*.bam")]
                if len(fb) != 1:
                    raise SystemExit(f"{d}: {len(fb)} BAMs after filter")
                # bam2ta runs with the pipeline's default out_dir ('', the cwd), as chip.wdl runs it:
                # v2.2.2 bam2ta_pe calls samtools_name_sort(bam, nth, out_dir), so a non-empty
                # --out-dir lands in mem_gb and crashes the paired-end path.
                shutil.rmtree(d / "ta", ignore_errors=True)
                (d / "ta").mkdir()
                timed(st, f"bam2ta_{arm}", name,
                      f"python3 $(which encode_task_bam2ta.py) {fb[0]}{tn5}"
                      f"{' --paired-end' if pe else ''} --mito-chr-name chrM --nth {NTH}"
                      f" --mem-gb {MEM_GB}", cwd=d / "ta", image=True)
            ta = one(f"{d}/ta/*.tagAlign.gz")
            rep["arms"][arm] = {"ta": ta, "lines": nlines(ta)}
        if e["kind"] == "chip":
            d = W / name / "xcor"
            if not list(d.glob("*.cc.fraglen.txt")):
                d.mkdir(parents=True, exist_ok=True)
                nd = one(f"{W / name / 'nodedup'}/*.bam")
                src = nd
                if pe:  # chip.wdl: xcor on read 1 only, as single-end
                    timed(st, "xcor_r1", name, f"samtools view -@ {NTH} -b -f 64 -o {d}/R1.bam {nd}",
                          cwd=d, image=True)
                    src = f"{d}/R1.bam"
                timed(st, "xcor_bam2ta", name,
                      f"python3 $(which encode_task_bam2ta.py) {src} --disable-tn5-shift"
                      f" --mito-chr-name chrM --nth {NTH} --mem-gb {MEM_GB} --out-dir {d}/ta",
                      cwd=d, image=True)
                ctype = "tf" if e["assay"] in TF else "histone"
                timed(st, "xcor", name,
                      f"python3 $(which encode_task_xcor.py) {one(f'{d}/ta/*.tagAlign.gz')}"
                      f" --subsample 15000000 --chip-seq-type {ctype} --exclusion-range-min -500"
                      f" --mito-chr-name chrM --nth {NTH} --out-dir {d}", cwd=d, image=True)
            rep["fraglen"] = int(open(one(f"{d}/*.cc.fraglen.txt")).read().split()[0])
            rep["xcor_qc"] = open(one(f"{d}/*.cc.qc")).read().strip()
        meta["reps"][name] = rep
    # pool replicates per arm (encode_task_pool_ta.py is zcat-concat; concatenated gzip is valid)
    P = W / "pooled"
    P.mkdir(exist_ok=True)
    pe_any = any(pe for _, pe in e["bams"])
    meta["paired_end"] = pe_any
    for arm in ("base", "nodedup", "mapq0"):
        out = P / f"{arm}.tagAlign.gz"
        tas = [meta["reps"][n]["arms"][arm]["ta"] for n, _ in e["bams"]]
        if not out.exists():
            timed(st, "pool", arm, f"cat {' '.join(tas)} > {out}.part && mv {out}.part {out}")
        meta[f"lines_{arm}"] = sum(meta["reps"][n]["arms"][arm]["lines"] for n, _ in e["bams"])
    if e["kind"] == "chip":
        fl = [meta["reps"][n]["fraglen"] for n, _ in e["bams"]]
        meta["fraglen_reps"] = fl
        meta["fraglen"] = int(round(sum(fl) / len(fl)))  # chip.wdl rounded_mean (python3 round)
    # pseudoreplicate halves of the pooled base
    V = W / "views"
    V.mkdir(exist_ok=True)
    if not (V / "pr2.tagAlign.gz").exists():
        d = V / "spr"
        d.mkdir(exist_ok=True)
        timed(st, "spr", "pr1+pr2",
              f"python3 $(which encode_task_spr.py) {P}/base.tagAlign.gz"
              f"{' --paired-end' if pe_any else ''} --pseudoreplication-random-seed 0 --out-dir {d}",
              cwd=d, image=True)
        os.replace(one(f"{d}/*.pr1.tagAlign.gz"), V / "pr1.tagAlign.gz")
        os.replace(one(f"{d}/*.pr2.tagAlign.gz"), V / "pr2.tagAlign.gz")
    # nested depth ladder: one uniform draw per fragment (PE: per mate pair, 2 lines)
    if not (V / f"depth{int(DEPTHS[-1] * 100)}.tagAlign.gz").exists():
        outs = " ".join(f'f{int(f * 100)}="{V}/depth{int(f * 100)}.tagAlign"' for f in DEPTHS)
        conds = " ".join(f'if (u < {f}) print > f{int(f * 100)};' for f in DEPTHS)
        step = 2 if pe_any else 1
        timed(st, "thin", "depth",
              f"zcat {P}/base.tagAlign.gz | awk -v {' -v '.join(o for o in outs.split())} "
              f"'BEGIN{{srand(7)}} {{if ((NR - 1) % {step} == 0) u = rand(); {conds}}}' && "
              + " && ".join(f"gzip -nf {V}/depth{int(f * 100)}.tagAlign" for f in DEPTHS))
    json.dump(meta, open(W / "meta.json", "w"), indent=1)


# --------------------------------------------------------------------------- build

def sizes_main():
    s = {}
    for line in open(CHRSZ):
        c, n = line.split()[:2]
        if c in MAIN:
            s[c] = int(n)
    return {c: s[c] for c in MAIN if c in s}


def write_view(path, res, attrs):
    """starts/<chrom> [n, 2] (plus, minus) and extended/<chrom> [n]; uint16 when it fits."""
    tmp = Path(str(path) + ".tmp")
    with h5py.File(tmp, "w") as f:
        for grp in ("starts", "extended"):
            g = f.create_group(grp)
            big = any(v.size and int(v.max()) > 65535 for v in res[grp].values())
            for c, v in res[grp].items():
                g.create_dataset(c, data=v.astype(np.uint32 if big else np.uint16),
                                 chunks=(min(4096, len(v)),) + v.shape[1:], compression="gzip",
                                 compression_opts=4, shuffle=True)
        for k, v in attrs.items():
            f.attrs[k] = v
    os.replace(tmp, path)


def scan_view(st, view, ta, sizes, ext, out, attrs):
    t0 = time.time()
    res = RS.scan([str(ta)], sizes, ext=ext)
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    a = dict(attrs)
    a.update({"view": view, "tagalign": str(ta), "ext_shift": ext[0], "ext_extsize": ext[1],
              "n_lines": int(res["n_lines"]), "n_main": int(res["n_main"]),
              "n_off_grid": int(res["n_off_grid"]),
              "n_reads_strand": np.asarray(res["n_reads_strand"], np.int64),
              "resolution": 25, "count_rule": "starts: 5' base // 25 per strand; extended: MACS2 "
              "treat_pileup without --SPMR at base 25 i + 12 (t400 EXT_RULE)"})
    write_view(out, res, a)
    st.add("scan", view, time.time() - t0, rss)
    return res


def ctl_subsample(n_chip, n_ctl):
    limit = int(max(n_chip * EXP_CTL_RATIO, CTL_DEPTH_LIMIT))
    return limit if n_ctl > limit else 0


def view_checks(vdir, meta, sizes):
    """Store checks, read back from the written files: pr1 + pr2 == base on every bin; the depth
    ladder nests (base >= depth50 >= depth25 >= depth10 on every bin); start totals equal the
    main-chromosome lines; the base holds every pooled filtered line."""
    chk = {"pr_halves_sum_to_base": True, "depth_nested": True}
    nest = ["base"] + [f"depth{int(f * 100)}" for f in DEPTHS]
    fs = {v: h5py.File(vdir / f"{v}.h5", "r") for v in ["pr1", "pr2"] + nest}
    for c in sizes:
        st = {v: np.asarray(f["starts"][c], np.int64) for v, f in fs.items()}
        if not np.array_equal(st["pr1"] + st["pr2"], st["base"]):
            chk["pr_halves_sum_to_base"] = False
        for a, b in zip(nest, nest[1:]):
            if not np.all(st[a] >= st[b]):
                chk["depth_nested"] = False
    for f in fs.values():
        f.close()
    V = meta["views"]
    chk["starts_total_equals_main_chrom_lines"] = {
        v: V[v]["starts_total"] == V[v]["main_chrom_lines"] for v in V}
    chk["base_lines_equal_pooled_filtered_lines"] = V["base"]["lines"] == meta["lines_base"]
    chk["depth_fraction"] = {v: V[v]["lines"] / V["base"]["lines"] for v in nest[1:]}
    chk["pr_fraction"] = {v: V[v]["lines"] / V["base"]["lines"] for v in ("pr1", "pr2")}
    return chk


def build(exp):
    e = experiment(exp)
    st = Steps(exp, "build")
    W = R / "work" / exp
    O = R / "out" / exp
    (O / "views").mkdir(parents=True, exist_ok=True)
    meta = json.load(open(W / "meta.json"))
    P, V = W / "pooled", W / "views"
    sizes = sizes_main()
    # extension per assay class
    if e["kind"] in ("atac", "dnase"):
        ext = (-75, 150)
    elif e["kind"] == "chip":
        ext = (0, meta["fraglen"])
    else:  # control: rounded mean of its treatments' fraglen (t400 fraglen rule 4)
        fl = [json.load(open(R / "work" / u / "meta.json"))["fraglen"] for u in e["users"]]
        ext = (0, int(round(sum(fl) / len(fl))))
        meta["fraglen_users"] = dict(zip(e["users"], fl))
    meta["ext"] = list(ext)
    # signal tracks (reproduction path)
    S = O / "signal"
    S.mkdir(exist_ok=True)
    if e["kind"] == "chip" and not list(S.glob("*.pval.signal.bigwig")):
        cw = R / "work" / e["control"]
        cmeta = json.load(open(cw / "meta.json"))
        sub = ctl_subsample(meta["lines_base"], cmeta["lines_base"])
        meta["ctl_subsample"] = sub
        timed(st, "signal_chip", "base",
              f"python3 $(which encode_task_macs2_signal_track_chip.py) {P}/base.tagAlign.gz "
              f"{cw}/pooled/base.tagAlign.gz --fraglen {meta['fraglen']} --chrsz {CHRSZ} --gensz hs"
              f" --pval-thresh 0.01 --ctl-subsample {sub}"
              f"{' --ctl-paired-end' if cmeta['paired_end'] else ''} --mem-gb {MEM_GB} --out-dir {S}",
              cwd=S, image=True)
    if e["kind"] in ("atac", "dnase") and not list(S.glob("*.pval.signal.bigwig")):
        timed(st, "signal_atac", "base",
              f"python3 $(which encode_task_macs2_signal_track_atac.py) {P}/base.tagAlign.gz"
              f" --gensz hs --chrsz {CHRSZ} --pval-thresh 0.01 --smooth-win 150 --mem-gb {MEM_GB}"
              f" --out-dir {S}", cwd=S, image=True)
    # control mixing (ChIP only; synthetic): keep each ChIP fragment with prob 1 - a, add each
    # control fragment with prob a * N_chip / N_ctl
    views = {"base": P / "base.tagAlign.gz", "pr1": V / "pr1.tagAlign.gz",
             "pr2": V / "pr2.tagAlign.gz", "nodedup": P / "nodedup.tagAlign.gz",
             "mapq0": P / "mapq0.tagAlign.gz"}
    views.update({f"depth{int(f * 100)}": V / f"depth{int(f * 100)}.tagAlign.gz" for f in DEPTHS})
    if e["kind"] == "chip":
        cw = R / "work" / e["control"]
        cmeta = json.load(open(cw / "meta.json"))
        n_chip, n_ctl = meta["lines_base"], cmeta["lines_base"]
        for a in MIX:
            out = V / f"ctlmix{int(a * 100)}.tagAlign.gz"
            if not out.exists():
                p_ctl = min(1.0, a * n_chip / n_ctl)
                sc = 2 if meta["paired_end"] else 1
                cc = 2 if cmeta["paired_end"] else 1
                timed(st, "ctlmix", out.name,
                      f"{{ zcat {P}/base.tagAlign.gz | awk 'BEGIN{{srand(11)}} {{if ((NR-1)%{sc}==0) u=rand(); if (u >= {a}) print}}'; "
                      f"zcat {cw}/pooled/base.tagAlign.gz | awk 'BEGIN{{srand(13)}} {{if ((NR-1)%{cc}==0) u=rand(); if (u < {p_ctl}) print}}'; }}"
                      f" | gzip -nc > {out}.part && mv {out}.part {out}")
                meta[f"ctlmix{int(a * 100)}_p_ctl"] = p_ctl
            views[f"ctlmix{int(a * 100)}"] = out
    # counts per view
    attrs = {"experiment": exp, "assay": e["assay"], "kind": e["kind"]}
    meta["views"] = {}
    for v, ta in views.items():
        out = O / "views" / f"{v}.h5"
        r = scan_view(st, v, ta, sizes, ext, out, attrs)
        meta["views"][v] = {"lines": int(r["n_lines"]), "main_chrom_lines": int(r["n_main"]),
                            "starts_total": int(sum(int(x.sum()) for x in r["starts"].values())),
                            "h5": str(out), "h5_bytes": os.path.getsize(out),
                            "tagalign_bytes": os.path.getsize(ta)}
        if v == "base":
            G = O / "gate"
            G.mkdir(exist_ok=True)
            with h5py.File(G / "base_counts.h5", "w") as f:
                for c, x in r["extended"].items():
                    f.create_dataset(c, data=x.astype(np.uint32))
        del r
    meta["view_checks"] = view_checks(O / "views", meta, sizes)
    # gate (b): MACS2 treat_pileup (no --SPMR, no control) of the base view vs extended counts
    G = O / "gate"
    counts = G / "base_counts.h5"
    gb = W / "gate_b"
    gb.mkdir(exist_ok=True)
    bdg = gb / "base_treat_pileup.bdg"
    if not bdg.exists():
        timed(st, "macs2_pileup", "base",
              f"macs2 callpeak -t {P}/base.tagAlign.gz -f BED -g hs --nomodel --shift {ext[0]}"
              f" --extsize {ext[1]} --keep-dup all -B -n base --outdir {gb} 2> {gb}/macs2.log",
              cwd=gb, image=True)
    t0 = time.time()
    sh(f"python -c 'import sys; sys.path[:0] = [\"{CODE}/t400/tools\", \"{CODE}/t400/tools/t112\"]; "
       f"from onion_data import extended_counts as EC; EC.macs2gate(\"{counts}\", \"{bdg}\", \"{G}/gate_b.json\")'")
    st.add("gate_b", "base", time.time() - t0)
    # gate (a): our signal tracks vs the released ones
    if e["comparison"]:
        ours = {"signal p-value": one(f"{S}/*.pval.signal.bigwig")}
        fc = glob.glob(f"{S}/*.fc.signal.bigwig")
        if fc:
            ours["fold change over control"] = fc[0]
        pairs = [(k, ours[k], e["comparison"][k]) for k in ours if k in e["comparison"]]
        if "read-depth normalized signal" in e["comparison"]:  # DNase: diagnostic only
            pairs.append(("pval vs read-depth normalized signal", ours["signal p-value"],
                          e["comparison"]["read-depth normalized signal"]))
        t0 = time.time()
        sh(f"python {CODE}/pilot/compare_bw.py {G}/gate_a.json "
           + " ".join(shlex.quote(f"{k}={a}={b}") for k, a, b in pairs))
        st.add("gate_a", "base", time.time() - t0)
    json.dump(meta, open(O / "meta.json", "w"), indent=1)


# --------------------------------------------------------------------------- pe2se

BWA_TAR = ("https://www.encodeproject.org/files/ENCFF643CGH/@@download/ENCFF643CGH.tar.gz",
           "a7fbafdd9c1616ca09008ffb2241f9d5")


def pe2se(exp):
    """Replicate 1 of a PE experiment: R1 and R2 as one single-end FASTQ, bwa aln (encode_task_bwa.py
    SE), the SE ChIP filter, bam2ta. The view's counts are built by `build`."""
    e = experiment(exp)
    st = Steps(exp, "pe2se")
    W = R / "work" / exp / "pe2se"
    W.mkdir(parents=True, exist_ok=True)
    name, pe = e["bams"][0]
    assert pe, f"{exp}: replicate 1 is not paired-end"
    idx = R / "dl" / "ref" / "ENCFF643CGH.tar.gz"
    if not (R / "dl" / "ref" / "ENCFF643CGH.md5ok").exists():
        timed(st, "download_bwa_index", "", f"curl -fsSL -A generic-client -o {idx} {BWA_TAR[0]}")
        got = subprocess.run(["md5sum", str(idx)], capture_output=True, text=True).stdout.split()[0]
        if got != BWA_TAR[1]:
            raise SystemExit("bwa index md5 mismatch")
        open(R / "dl" / "ref" / "ENCFF643CGH.md5ok", "w").write(got + "\n")
    fq = W / "R1R2.fastq.gz"
    if not fq.exists():
        timed(st, "bam2fastq", name,
              f"samtools fastq -@ {NTH} -F 0x900 -n {DL / name} | gzip -1 > {fq}.part && mv {fq}.part {fq}",
              cwd=W, image=True)
    a = W / "align"
    if not list(a.glob("*.bam")):
        a.mkdir(exist_ok=True)
        timed(st, "bwa_aln_se", name,
              f"python3 $(which encode_task_bwa.py) {idx} {fq} --nth {NTH} --mem-gb {MEM_GB} --out-dir {a}",
              cwd=a, image=True)
    f = W / "filter"
    if not list(f.glob("ta/*.tagAlign.gz")):
        f.mkdir(exist_ok=True)
        timed(st, "filter_se", name,
              f"python3 $(which encode_task_filter.py) {one(f'{a}/*.bam')}"
              f"{filter_args(e, False, 'base')} --out-dir {f}", cwd=f, image=True)
        timed(st, "bam2ta_se", name,
              f"python3 $(which encode_task_bam2ta.py) {one(f'{f}/*.bam')} --disable-tn5-shift"
              f" --mito-chr-name chrM --nth {NTH} --mem-gb {MEM_GB} --out-dir {f}/ta", cwd=f, image=True)
    if not (W / "pe2se.tagAlign.gz").exists():
        os.replace(one(f"{f}/ta/*.tagAlign.gz"), W / "pe2se.tagAlign.gz")
    meta = json.load(open(R / "work" / exp / "meta.json"))
    O = R / "out" / exp / "views"
    O.mkdir(parents=True, exist_ok=True)
    r = scan_view(st, "pe2se", W / "pe2se.tagAlign.gz", sizes_main(), (0, meta["fraglen"]),
                  O / "pe2se.h5", {"experiment": exp, "assay": e["assay"], "kind": e["kind"],
                                   "synthetic": "no", "replicate_bam": name})
    rep1 = meta["reps"][name]["arms"]["base"]["lines"]
    json.dump({"pe2se_lines": int(r["n_lines"]), "rep1_pe_base_lines": rep1,
               "h5_bytes": os.path.getsize(O / "pe2se.h5")},
              open(R / "out" / exp / "pe2se.json", "w"), indent=1)


if __name__ == "__main__":
    {"prep": prep, "build": build, "pe2se": pe2se}[sys.argv[1]](sys.argv[2])
