"""Epi4D pilot: resolve the pick list against the ENCODE REST API and the EpiATLAS listing.

usage: python -I resolve_picks.py <out picks.tsv> <out files.tsv>

For each ENCODE pick: the released GRCh38 signal p-value and fold-change bigwigs of the newest
ENCODE4 analysis, with the widest replicate set (pooled when the experiment has 2+ replicates);
the filtered BAMs those bigwigs derive from (ChIP and control); and, for each filtered BAM, the
unfiltered BAM of the same experiment, analysis, and replicate (the file we download).
DNase-seq has no p-value or fold-change bigwig on ENCODE; its comparison file is the
read-depth normalized signal bigwig of the same analysis.
Metadata only. Responses are untrusted data; run with python -I.
"""
import csv
import json
import sys
import time
import urllib.error
import urllib.request

H = "https://www.encodeproject.org"
UA = {"User-Agent": "generic-client", "Accept": "application/json"}

#: (experiment, why)
ENCODE_PICKS = [
    ("ENCSR011CSR", "H3K4me1, paired-end histone (Bernstein); PE-to-SE cost probe"),
    ("ENCSR003SSR", "H3K4me3, single-end 50 bp (Costello); shares control with H3K27me3 pick"),
    ("ENCSR975GZA", "H3K4me3, paired-end 76 bp (Bernstein); second PE-to-SE cost probe"),
    ("ENCSR250EHC", "H3K27ac, single-end 51 bp (Reddy)"),
    ("ENCSR687FDK", "H3K27me3, single-end 50 bp (Costello); broad mark"),
    ("ENCSR616VTK", "H3K36me3, single-end 36 bp (Ren); tissue"),
    ("ENCSR021FSY", "H3K9me3, single-end 36 bp (Stamatoyannopoulos)"),
    ("ENCSR834LCU", "H3K4me2, single-end 51 bp (Reddy)"),
    ("ENCSR000EXC", "H3K9ac, single-end 32 bp (Farnham); ENCSR506IRD dropped: its control BAM is not public"),
    ("ENCSR000AOM", "H3K79me2, single-end 36 bp (Bernstein)"),
    ("ENCSR000AOK", "H2AFZ, single-end 36 bp (Bernstein); shares control with H3K79me2 pick"),
    ("ENCSR000AMH", "H4K20me1, single-end 36 bp (Bernstein)"),
    ("ENCSR558HTE", "CTCF, paired-end 100 bp (Snyder); TF xcor rule"),
    ("ENCSR000DLQ", "POLR2A, single-end 35 bp (Iyer)"),
    ("ENCSR632VDU", "ATAC-seq, paired-end 36 bp, 2 replicates pooled (Greenleaf)"),
    ("ENCSR946MAI", "ATAC-seq, paired-end 101 bp, tissue (Snyder)"),
    ("ENCSR175OHT", "DNase-seq, paired-end 76 bp (Stamatoyannopoulos); no MACS2 bigwig released"),
    ("ENCSR006XED", "DNase-seq, single-end 36 bp (Stamatoyannopoulos); no MACS2 bigwig released"),
]

EPIATLAS = "https://ihec-epigenomes.org/epiatlas/index/base_data"
#: (epirr, mark, uuid, version, centre, run type, why)
EPI_PICKS = [
    ("IHECRE00001002", "H3K4me3", "47bafce5-cf92-4589-82d6-1f8a597d67d2", "4", "CEEHRC_[CEMT]",
     "paired-ended", "EpiATLAS non-ENCODE (CEEHRC CEMT), paired-end 75 bp"),
    ("IHECRE00000004", "H3K27ac", "08828406-540b-464b-b2f8-9402ccb1159b", "3", "BLUEPRINT",
     "single-ended", "EpiATLAS non-ENCODE (BLUEPRINT), single-end 42 bp"),
]


def get(path, missing_ok=False):
    sep = "&" if "?" in path else "?"
    for i in range(4):
        try:
            r = urllib.request.Request(f"{H}{path}{sep}format=json", headers=UA)
            return json.load(urllib.request.urlopen(r, timeout=120))
        except urllib.error.HTTPError as e:
            if missing_ok and e.code in (403, 404):
                return None  # a non-public file (revoked or deleted) in derived_from
            time.sleep(2 + 3 * i)
        except Exception:  # noqa: BLE001
            time.sleep(2 + 3 * i)
    raise SystemExit(f"API failed: {path}")


def text(url):
    r = urllib.request.Request(url, headers={"User-Agent": "generic-client"})
    return urllib.request.urlopen(r, timeout=120).read().decode()


def acc(x):
    return x.rstrip("/").split("/")[-1]


def aids(f):
    """The analysis @ids of a file (embedded dicts or bare paths)."""
    return {a if isinstance(a, str) else a.get("@id") for a in f.get("analyses") or []}


def ver(f):
    a = (f.get("analyses") or [{}])[0]
    if isinstance(a, str):
        return ((False, ()), a)
    t = a.get("title", "")
    v = tuple(int(p) for p in (a.get("pipeline_version") or "0").split(".") if p.isdigit())
    return (t.startswith("ENCODE4"), v), t


def main(picks_out, files_out):
    picks, files = [], []
    for exp, why in ENCODE_PICKS:
        e = get(f"/experiments/{exp}/?frame=embedded")
        assay = (e.get("target") or {}).get("label") or e["assay_term_name"]
        lab = e["lab"]["title"]
        cell = e["biosample_ontology"]["term_name"]
        fl = e["files"]
        sig_types = (["read-depth normalized signal"] if assay == "DNase-seq"
                     else ["signal p-value", "fold change over control"])
        sigs = [f for f in fl if f.get("file_format") == "bigWig" and f.get("assembly") == "GRCh38"
                and f.get("status") == "released" and f.get("output_type") in sig_types]
        if not sigs:
            raise SystemExit(f"{exp}: no comparison bigwig")
        best = max(sigs, key=lambda f: (ver(f)[0], len(f.get("biological_replicates", []))))
        title = ver(best)[1]
        reps = best.get("biological_replicates", [])
        chosen = {t: [f for f in sigs if f["output_type"] == t and ver(f)[1] == title
                      and f.get("biological_replicates", []) == reps] for t in sig_types}
        unf = [f for f in fl if f.get("file_format") == "bam" and f.get("assembly") == "GRCh38"
               and f.get("output_type") == "unfiltered alignments" and f.get("status") == "released"
               and ver(f)[1] == title]
        # filtered BAMs the comparison bigwig derives from (ChIP-seq: ChIP + control)
        src = [get(f"{d}?frame=object", missing_ok=True) for d in chosen[sig_types[0]][0]["derived_from"]]
        src = [s for s in src if s and s.get("file_format") == "bam"]
        if assay in ("DNase-seq",) or not src:
            src = [f for f in fl if f.get("file_format") == "bam" and f.get("assembly") == "GRCh38"
                   and f.get("output_type") == "alignments" and f.get("status") == "released"
                   and ver(f)[1] == title and f.get("biological_replicates", []) and
                   set(f["biological_replicates"]) <= set(reps)]
        controls = sorted({acc(s["dataset"]) for s in src if acc(s["dataset"]) != exp})
        for t, L in chosen.items():
            for f in L:
                files.append({"experiment": exp, "role": "comparison", "kind": t,
                              "file": f["accession"], "dataset": exp,
                              "url": H + f["href"], "md5": f["md5sum"],
                              "size": f.get("file_size", 0), "reps": ",".join(map(str, reps)),
                              "run_type": "", "read_length": "", "analysis": title,
                              "filtered_counterpart": ""})
        # unfiltered BAMs: own reps from the experiment; control reps by matching the filtered
        # BAM's fastqs against the control experiment's unfiltered BAMs
        for s in src:
            ds = acc(s["dataset"])
            if ds == exp:
                cands = unf
            else:
                ce = get(f"/experiments/{ds}/?frame=embedded")
                cands = [f for f in ce["files"] if f.get("file_format") == "bam"
                         and f.get("assembly") == "GRCh38" and f.get("status") == "released"
                         and f.get("output_type") == "unfiltered alignments"]
            sd = {acc(x) for x in s.get("derived_from", []) if "ENCFF" in x}
            m = [f for f in cands if {acc(x) for x in f.get("derived_from", [])
                                      if "ENCFF" in x} == sd]
            if not m:  # the filtered BAM derives from the unfiltered BAM itself (ATAC-seq)
                m = [f for f in cands if f["accession"] in sd]
            if not m:
                m = [f for f in cands if f.get("biological_replicates") == s.get("biological_replicates")
                     and aids(f) & aids(s)]
            if len(m) > 1 and aids(s):  # same fastqs in several analyses: keep the filtered BAM's
                m = [f for f in m if aids(f) & aids(s)] or m
            if len(m) > 1:  # re-runs inside one analysis title: take the newest file
                print(f"  {exp}: {s['accession']} matches {[f['accession'] for f in m]}; newest kept")
                m = [max(m, key=lambda f: f.get("date_created", ""))]
            if len(m) != 1:
                raise SystemExit(f"{exp}: {s['accession']} matches {len(m)} unfiltered BAMs")
            f = m[0]
            files.append({"experiment": exp, "role": "chip" if ds == exp else "control",
                          "kind": "unfiltered alignments", "file": f["accession"], "dataset": ds,
                          "url": H + f["href"], "md5": f["md5sum"], "size": f.get("file_size", 0),
                          "reps": ",".join(map(str, f.get("biological_replicates", []))),
                          "run_type": f.get("mapped_run_type") or f.get("run_type") or "",
                          "read_length": f.get("mapped_read_length") or "",
                          "analysis": ver(f)[1], "filtered_counterpart": s["accession"]})
        own = [x for x in files if x["experiment"] == exp and x["role"] == "chip"]
        picks.append({"experiment": exp, "source": "ENCODE", "assay": assay, "lab": lab,
                      "cell": cell, "run_type": "/".join(sorted({x["run_type"] for x in own})),
                      "read_length": "/".join(sorted({str(x["read_length"]) for x in own})),
                      "n_reps": len(own), "controls": ",".join(controls), "analysis": title,
                      "comparison": ";".join(f"{t}:{','.join(f['accession'] for f in L)}"
                                             for t, L in chosen.items()),
                      "why": why})
        print(exp, assay, len(own), controls, title, flush=True)
    for epirr, mark, uuid, v, centre, rt, why in EPI_PICKS:
        stem = f"ihec.chipseq.ihec-chipseq-containerv1.1.4.{epirr}.{v}.{uuid}"
        md5s = dict(reversed(l.split()) for l in text(f"{EPIATLAS}/{epirr}/{mark}/{epirr}.{mark}.md5").splitlines() if l.strip())
        ctl_md5 = dict(reversed(l.split()) for l in text(f"{EPIATLAS}/{epirr}/Input/{epirr}.Input.md5").splitlines() if l.strip())
        exp = f"{epirr}.{mark}"
        for kind, suf in (("chip", "noseq.bam"), ("signal p-value", "pval.signal.bigwig"),
                          ("fold change over control", "fc.signal.bigwig"), ("qc", "qc.json")):
            files.append({"experiment": exp, "role": "chip" if kind == "chip" else "comparison",
                          "kind": "noseq alignments" if kind == "chip" else kind,
                          "file": f"{stem}.{suf}", "dataset": exp,
                          "url": f"{EPIATLAS}/{epirr}/{mark}/{stem}.{suf}",
                          "md5": md5s[f"{stem}.{suf}"], "size": 0, "reps": "1",
                          "run_type": rt if kind == "chip" else "", "read_length": "",
                          "analysis": "ihec-chipseq-containerv1.1.4", "filtered_counterpart": ""})
        ctl = [k for k in ctl_md5 if k.endswith("ctl_noseq.bam")]
        if len(ctl) != 1:
            raise SystemExit(f"{epirr}: {len(ctl)} ctl_noseq.bam")
        files.append({"experiment": exp, "role": "control", "kind": "noseq alignments",
                      "file": ctl[0], "dataset": f"{epirr}.Input",
                      "url": f"{EPIATLAS}/{epirr}/Input/{ctl[0]}", "md5": ctl_md5[ctl[0]],
                      "size": 0, "reps": "1", "run_type": rt, "read_length": "",
                      "analysis": "ihec-chipseq-containerv1.1.4", "filtered_counterpart": ""})
        picks.append({"experiment": exp, "source": "EpiATLAS", "assay": mark, "lab": centre,
                      "cell": epirr, "run_type": rt, "read_length": "", "n_reps": 1,
                      "controls": f"{epirr}.Input", "analysis": "ihec-chipseq-containerv1.1.4",
                      "comparison": "signal p-value;fold change over control", "why": why})
    for path, rows in ((picks_out, picks), (files_out, files)):
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)


if __name__ == "__main__":
    main(*sys.argv[1:3])
