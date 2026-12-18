"""Calibration of a per-experiment fragment length from the ChIP-Atlas MACS2 peak file (DIAGNOSIS.md).

MACS2 callpeak sets the minimum peak length to the fragment size d of its own model when --min-length is not
given, so the shortest peak of a ChIP-Atlas bed05 file (q < 1e-5) is the MACS2 d of the experiment, estimated
by MACS2 from the stranded BAM. This script measures, on linked ChIP-Atlas x ENCODE experiments that are
not used anywhere else in the check, how well that value (and simple rules built on it) predicts ENCODE's own
cross-correlation fragment length (estimated_fragment_len of the replicate's GRCh38 BAM), the d of the
reference.

usage: fraglen_calib.py sample pairs_all2.tsv.gz USED.tsv[,USED2.tsv] OUT.tsv [per_target]   (choose rows)
       fraglen_calib.py fetch  OUT.tsv PEAKDIR                                                  (fill values)
A replicate whose runs contain the ChIP-Atlas runs also counts (resolve_loose).
Rows: random (numpy seed 7) eligible ChIP-seq rows (srr_sub, same layout, 10-60 M spots), at most per_target
(default 30) per target and layout, ENCODE experiments and cell types of USED excluded.
"""
import json, os, sys, time, urllib.request
import numpy as np, pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import select_pairs as S  # noqa: E402

UA = "epi4d-conversion-check/0.1 (research script)"


def resolve_loose(enc_exp, ca_runs):
    """select_pairs.resolve, but a replicate whose runs contain all ChIP-Atlas runs also counts (the d of a
    replicate BAM is a property of the library, measured on a superset of the same reads)."""
    res = S.resolve(enc_exp, ca_runs)
    if not isinstance(res, str) or not res.startswith("no replicate"):
        return res
    d = S.get(f"{S.ENC}/experiments/{enc_exp}/?format=json&frame=embedded")
    rep_runs = {}
    for f in d["files"]:
        if f.get("file_format") != "fastq":
            continue
        srr = {x.split(":", 1)[1] for x in f.get("dbxrefs", []) if x.startswith("SRA:SRR")}
        for r in f.get("biological_replicates") or []:
            rep_runs.setdefault(r, set()).update(srr)
    hit = [r for r, s in rep_runs.items() if ca_runs <= s]
    if len(hit) != 1:
        return f"no replicate containing these runs ({len(hit)})"
    bams = [f for f in d["files"] if f.get("file_format") == "bam" and f.get("assembly") == "GRCh38"
            and f.get("output_type") == "alignments" and f.get("status") == "released"
            and (f.get("biological_replicates") or []) == [hit[0]]]
    if not bams:
        return "no released GRCh38 alignments BAM for the replicate"
    return dict(enc_bam=sorted(bams, key=lambda f: f.get("date_created", ""))[-1]["accession"], loose=True)


def bed_widths(path):
    w = []
    with open(path) as f:
        for line in f:
            p = line.split("\t")
            if len(p) >= 3 and p[1].isdigit():
                w.append(int(p[2]) - int(p[1]))
    return np.array(w)


def main():
    mode = sys.argv[1]
    if mode == "sample":
        src, used, out = sys.argv[2:5]
        per = int(sys.argv[5]) if len(sys.argv) > 5 else 30
        ce = pd.read_csv(src, sep="\t", low_memory=False)
        U = pd.concat([pd.read_csv(u, sep="\t") for u in used.split(",")])
        m = (ce.srr_sub & (ce.layout_ca == ce.layout_enc) & ce.ca_spots.between(10e6, 60e6)
             & ~ce.assay_enc.isin(["ATAC-seq", "DNase-seq", "control"])
             & ~ce.exp_id_enc.isin(set(U.enc_exp)) & ~ce.cell_key.isin(set(U.cell_type)))
        c = ce[m].copy()
        c["r"] = np.random.default_rng(7).random(len(c))
        c = c.sort_values("r").groupby(["assay_enc", "layout_ca"]).head(per)
        c[["exp_id_ca", "exp_id_enc", "assay_enc", "layout_ca", "read_length_ca", "runs_ca", "cell_key",
           "ca_spots"]].rename(columns={"exp_id_ca": "srx", "exp_id_enc": "enc_exp", "assay_enc": "assay",
                                        "layout_ca": "layout", "read_length_ca": "read_length",
                                        "cell_key": "cell_type"}).to_csv(out, sep="\t", index=False)
        print(c.groupby(["assay_enc", "layout_ca"]).size().to_string())
        return
    out, peakdir = sys.argv[2:4]
    T = pd.read_csv(out, sep="\t")
    os.makedirs(peakdir, exist_ok=True)
    for col in ("enc_bam", "enc_d", "macs_d", "n_peaks", "n_at_min", "match", "note"):
        if col not in T:
            T[col] = None
    for i, r in T.iterrows():
        if pd.notna(T.at[i, "macs_d"]) or (pd.notna(T.at[i, "note"]) and not str(T.at[i, "note"]).startswith("no replicate with")):
            continue
        T.at[i, "note"] = None
        try:
            res = resolve_loose(r.enc_exp, set(str(r.runs_ca).split(";")))
            if isinstance(res, str):
                T.at[i, "note"] = res; continue
            T.at[i, "enc_bam"] = res["enc_bam"]
            T.at[i, "match"] = "superset" if res.get("loose") else "exact"
            q = S.get(f"{S.ENC}/files/{res['enc_bam']}/?format=json&frame=embedded")
            T.at[i, "enc_d"] = next((x["estimated_fragment_len"] for x in q.get("quality_metrics", [])
                                     if "estimated_fragment_len" in x), None)
            p = f"{peakdir}/{r.srx}.05.bed"
            if not os.path.exists(p):
                req = urllib.request.Request(f"https://chip-atlas.dbcls.jp/data/hg38/eachData/bed05/{r.srx}.05.bed",
                                             headers={"User-Agent": UA})
                with urllib.request.urlopen(req, timeout=120) as f, open(p + ".part", "wb") as g:
                    g.write(f.read())
                os.rename(p + ".part", p)
            w = bed_widths(p)
            T.at[i, "n_peaks"] = int(w.size)
            if w.size:
                T.at[i, "macs_d"] = int(w.min()); T.at[i, "n_at_min"] = int((w == w.min()).sum())
            else:
                T.at[i, "note"] = "no peaks"
        except Exception as e:  # noqa: BLE001
            T.at[i, "note"] = f"error {e}"[:200]
        if i % 20 == 0:
            T.to_csv(out, sep="\t", index=False); print(i, time.strftime("%T"), flush=True)
    T.to_csv(out, sep="\t", index=False)


if __name__ == "__main__":
    main()
