"""EpiATLAS p-value scale diagnosis (t405, decision row 19). One job = one arm family on one experiment.

    python diag.py <job> <experiment>
      job sval          one callpeak with the pilot inputs; bdgcmp ppois three times:
                        replay (the pilot sval), sval_ihec (IHEC ChIP read total), sval_min
                        (min of the IHEC ChIP and control read totals)
      job fraglen_ihec  callpeak with --extsize = IHEC est_frag_len; pilot sval rule
      job no_filter     treatment = the pilot's no-dedup pooled tagAlign; sval = its lines / 1e6
      job macs2_v114    the replay commands in the ENCODE chip-seq-pipeline2 v1.1.4 image (MACS2 2.1.1)

The signal steps are the ones of encode_task_macs2_signal_track_chip.py (v2.2.2 and v1.1.4 alike):
macs2 callpeak -B --SPMR, bdgcmp -m ppois -S sval, bedtools slop | bedClip, sort, overlap drop,
bedGraphToBigWig. Each arm writes arms/<exp>/<arm>/arm.json. See PLAN.md for the arms and the verdict.
Runs on cs-venus-03 only; reads the pilot root, writes under the diagnosis root.
"""
import json
import shlex
import subprocess
import sys
import time
from pathlib import Path

P = Path("/localscratch/mfa76/epi4d_pilot")           # read only
D = Path("/localscratch/mfa76/epi4d_build/epiatlas_diag")
SIF = {"v2.2.2": P / "images" / "chip-seq-pipeline_v2.2.2.sif",
       "v1.1.4": D / "images" / "chip-seq-pipeline_v1.1.4.sif"}
CHRSZ = P / "dl" / "ref" / "GRCh38_EBV.chrom.sizes.tsv"
EXPS = {"IHECRE00000004.H3K27ac": "IHECRE00000004.Input",
        "IHECRE00001002.H3K4me3": "IHECRE00001002.Input"}
JOBS = ("sval", "fraglen_ihec", "no_filter", "macs2_v114")
sys.path.insert(0, str(P / "code" / "pilot"))


def mark(d, msg):
    with open(d / "progress.txt", "a") as fh:
        fh.write(f"{time.strftime('%Y-%m-%dT%H:%M:%S')} {msg}\n")
    print(f"[{time.strftime('%H:%M:%S')}] {d.name}: {msg}", flush=True)


def sx(cmd, cwd, image="v2.2.2"):
    full = (f"singularity exec --cleanenv --no-home -B /localscratch/mfa76 -B {D}/tmp:/tmp "
            f"--pwd {shlex.quote(str(cwd))} {SIF[image]} bash -c {shlex.quote('set -eo pipefail; ' + cmd)}")
    r = subprocess.run(["bash", "-c", full], cwd=cwd)
    if r.returncode:
        raise SystemExit(f"rc={r.returncode}: {cmd[:200]}")


def nlines(path):
    out = subprocess.run(["bash", "-c", f"zcat -f {shlex.quote(str(path))} | wc -l"],
                         capture_output=True, text=True, check=True).stdout
    return int(out.split()[0])


def callpeak(d, ta, ctl, fraglen, image):
    sx(f"macs2 callpeak -t {ta} -c {ctl} -f BED -n cp -g hs -p 0.01 --nomodel --shift 0"
       f" --extsize {fraglen} --keep-dup all -B --SPMR 2> callpeak.log", d, image)
    return d / "cp_treat_pileup.bdg", d / "cp_control_lambda.bdg"


def ppois(d, treat, lam, sval, image):
    """bdgcmp ppois and the script's bedgraph-to-bigwig chain; returns the bigwig path."""
    d.mkdir(parents=True, exist_ok=True)
    sx(f"macs2 bdgcmp -t {treat} -c {lam} --o-prefix o -m ppois -S {sval!r} 2> bdgcmp.log"
       f" && bedtools slop -i o_ppois.bdg -g {CHRSZ} -b 0 | bedClip stdin {CHRSZ} o.bedgraph"
       f" && LC_COLLATE=C sort -k1,1 -k2,2n -S 8G o.bedgraph | awk 'BEGIN{{OFS=\"\\t\"}}"
       f"{{if (NR==1 || NR>1 && (prev_chr!=$1 || prev_chr==$1 && prev_chr_e<=$2)) {{print $0}};"
       f" prev_chr=$1; prev_chr_e=$3;}}' > o.srt.bedgraph"
       f" && bedGraphToBigWig o.srt.bedgraph {CHRSZ} pval.signal.bigwig"
       f" && rm -f o_ppois.bdg o.bedgraph o.srt.bedgraph", d, image)
    return d / "pval.signal.bigwig"


def finish(d, exp, arm, bw, t0, ours, theirs, extra):
    from compare_bw import compare  # the pilot's gate (a) measure
    vs_ihec = compare(str(bw), theirs)
    vs_pilot = compare(str(bw), ours)
    keep = ("pearson", "ratio_of_means", "spearman_2M_sample", "mean_ours", "mean_theirs",
            "min_chrom_pearson")
    rec = {"experiment": exp, "arm": arm, "pearson_r": vs_ihec["pearson"],
           "ratio_of_means": vs_ihec["ratio_of_means"],
           "wall_s": round(time.time() - t0, 1),  # since job start, so it includes the shared callpeak
           "vs_ihec": {k: vs_ihec[k] for k in keep}, "vs_pilot": {k: vs_pilot[k] for k in keep},
           "bigwig": str(bw), "ihec_bigwig": theirs, "pilot_bigwig": ours, **extra}
    json.dump(rec, open(d / "arm.json", "w"), indent=1)
    mark(d, f"arm.json r={rec['pearson_r']:.5f} ratio={rec['ratio_of_means']:.5f}")


def main():
    job, exp = sys.argv[1], sys.argv[2]
    if job not in JOBS or exp not in EXPS:
        raise SystemExit(f"usage: diag.py {{{','.join(JOBS)}}} {{{','.join(EXPS)}}}")
    t0 = time.time()
    ctl_exp = EXPS[exp]
    meta = json.load(open(P / "out" / exp / "meta.json"))
    if meta.get("ctl_subsample", 0) != 0:
        raise SystemExit("pilot subsampled the control; the arms assume it did not")
    gate = json.load(open(P / "out" / exp / "gate" / "gate_a.json"))["signal p-value"]
    ours, theirs = gate["ours"], gate["theirs"]
    qc_path = Path(theirs.replace(".pval.signal.bigwig", ".qc.json"))
    qc = json.load(open(qc_path))
    ihec = {"chip_reads": qc["nodup_flagstat_qc"][0]["total"],
            "ctl_reads": qc["ctl_nodup_flagstat_qc"][0]["total"],
            "fraglen": qc["xcor_score"][0]["est_frag_len"]}
    ta = P / "work" / exp / "pooled" / "base.tagAlign.gz"
    ctl = P / "work" / ctl_exp / "pooled" / "base.tagAlign.gz"
    base = {"pilot_fraglen": meta["fraglen"], "pilot_chip_lines": meta["lines_base"], "ihec": ihec}

    root = D / "arms" / exp
    W = root / f"_{job}_work"
    W.mkdir(parents=True, exist_ok=True)
    (D / "tmp").mkdir(parents=True, exist_ok=True)
    mark(W, f"start {job} {exp}")
    image, fraglen, treat_ta = "v2.2.2", meta["fraglen"], ta
    if job == "fraglen_ihec":
        fraglen = ihec["fraglen"]
    elif job == "no_filter":
        treat_ta = P / "work" / exp / "pooled" / "nodedup.tagAlign.gz"
    elif job == "macs2_v114":
        image = "v1.1.4"
        if not SIF[image].exists():
            mark(W, f"image missing: {SIF[image]}; arm not run")
            sys.exit(3)
    n_treat = nlines(treat_ta)
    mark(W, f"treatment lines {n_treat}; callpeak fraglen {fraglen} image {image}")
    treat, lam = callpeak(W, treat_ta, ctl, fraglen, image)
    mark(W, "callpeak done")
    if job == "sval":
        svals = {"replay": n_treat / 1e6, "sval_ihec": ihec["chip_reads"] / 1e6,
                 "sval_min": min(ihec["chip_reads"], ihec["ctl_reads"]) / 1e6}
    else:
        svals = {job: n_treat / 1e6}
    for arm, sval in svals.items():
        d = root / arm
        d.mkdir(parents=True, exist_ok=True)
        mark(d, f"bdgcmp sval {sval!r}")
        bw = ppois(d, treat, lam, sval, image)
        mark(d, "bigwig done")
        finish(d, exp, arm, bw, t0, ours, theirs,
               {**base, "job": job, "image": image, "fraglen": fraglen, "sval": sval,
                "treatment_tagalign": str(treat_ta), "treatment_lines": n_treat,
                "control_tagalign": str(ctl)})
    for f in (treat, lam):
        if f.exists():
            f.unlink()
    mark(W, f"done {round(time.time() - t0, 1)} s")


if __name__ == "__main__":
    main()
