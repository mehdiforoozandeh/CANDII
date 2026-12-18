"""Step 7 of the combined recipe (METHODS.md section 3): the fragment length d of each ChIP-seq experiment,
and the d of the side rows of FRESH.md (MACS2 model only; per-target median).

Route B (default): the smoothed SPP rule (fraglen_xcor.smooth_argmax) on the cross-correlation curve of the
first 5 M reads of read 1 (fraglen.sbatch MODE=fastq, NS=2000000,5000000 -> ROUTEB_DIR/<SRX>.<OUTTAG>.json);
the 2 M prefix when 2 M <= reads < 5 M. Route C (fallback): fraglen_model.predict on the MACS2 d of the
ChIP-Atlas log (else the shortest bed05 peak). Route C is used for Mint-ChIP-seq, when route B has no local
maximum, and when fewer than 2 M reads were streamed (including a failed stream).
Mint-ChIP-seq: the linked ENCODE experiment's assay_title is "Mint-ChIP-seq"; without an ENCODE link, the ENA
experiment_title, library_name or library_construction_protocol contains "mint-chip" or "mintchip" (case ignored).

usage: fresh_dtable.py EXPS.tsv ROUTEB_DIR OUTTAG MODEL.tsv BY_TARGET.tsv OUT.tsv [PEAKS_DIR]
       EXPS.tsv: srx, assay, layout, read_length, and enc_exp (may be empty)
"""
import json, os, sys, time, urllib.request
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fraglen_xcor import smooth_argmax  # noqa: E402
import fraglen_model as FM  # noqa: E402
import fraglen_calog as CL  # noqa: E402
from build_pair import per_assay_d, assay_class  # noqa: E402

UA = "epi4d-conversion-check/0.1 (research script)"
NMIN, NFULL = 2000000, 5000000


def jget(url, tsv=False):
    for k in range(4):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
            t = urllib.request.urlopen(req, timeout=120).read().decode("utf-8", "replace")
            return t if tsv else json.loads(t)
        except Exception as e:  # noqa: BLE001
            err = e; time.sleep(3 + 5 * k)
    raise err


def mint(srx, enc_exp):
    if isinstance(enc_exp, str) and enc_exp.startswith("ENCSR"):
        t = jget(f"https://www.encodeproject.org/experiments/{enc_exp}/?format=json&frame=object").get("assay_title", "")
        return int(t == "Mint-ChIP-seq"), f"ENCODE assay_title={t}"
    txt = jget("https://www.ebi.ac.uk/ena/portal/api/filereport?accession=" + srx + "&result=read_run&format=tsv"
               "&fields=experiment_title,library_name,library_construction_protocol", tsv=True).lower()
    hit = ("mint-chip" in txt) or ("mintchip" in txt)
    return int(hit), "ENA experiment_title/library_name/library_construction_protocol"


def main():
    exps, rbdir, tag, model_p, bytgt, out = sys.argv[1:7]
    peaks = sys.argv[7] if len(sys.argv) > 7 else ""
    E = pd.read_csv(exps, sep="\t")
    model = pd.read_csv(model_p, sep="\t")
    rows = []
    for e in E.itertuples():
        L = int(e.read_length); cls = "histone" if str(e.assay)[:2] in ("H2", "H3", "H4") else "tf"
        r = dict(srx=e.srx, assay=e.assay, layout=e.layout, read_length=L, xcor_cls=cls)
        r["d_median"] = per_assay_d(bytgt, e.assay, assay_class(e.assay))
        r["mint"], r["mint_source"] = mint(e.srx, getattr(e, "enc_exp", ""))
        # route C input: the MACS2 d of the ChIP-Atlas log, else the shortest bed05 peak
        lg = CL.one(e.srx, "hg38")
        macs, src = lg.get("log_d"), "chipatlas_log"
        if (macs is None or macs != macs) and peaks and os.path.exists(f"{peaks}/{e.srx}.05.bed"):
            w = [int(l.split("\t")[2]) - int(l.split("\t")[1]) for l in open(f"{peaks}/{e.srx}.05.bed")
                 if l.split("\t")[1:2] and l.split("\t")[1].isdigit()]
            macs, src = (min(w), "bed05_shortest_peak") if w else (None, "none")
        elif macs is None or macs != macs:
            src = "none"
        r["macs_d"], r["macs_d_source"] = macs, src
        dm, rule = FM.predict(model, e.assay, e.layout, L, macs, r["d_median"])
        r["d_model"], r["model_rule"] = int(round(dm)), rule
        # route B
        f = f"{rbdir}/{e.srx}.{tag}.json"
        j = json.load(open(f)) if os.path.exists(f) else None
        n_in = j["n_input_reads"] if j else 0
        r["n_stream_reads"] = n_in
        key = str(NFULL) if j and str(NFULL) in j["by_n"] else (str(NMIN) if j and str(NMIN) in j["by_n"] else None)
        r["routeB_prefix"] = key
        dB = smooth_argmax(np.array(j["by_n"][key]["cc_head"]), min(L, 50), cls) if key and n_in >= NMIN else None
        r["d_routeB"] = dB
        if r["mint"]:
            route, why = "C", "Mint-ChIP-seq"
        elif j is None or n_in < NMIN:
            route, why = "C", f"stream gave {n_in} reads (< {NMIN})"
        elif dB is None:
            route, why = "C", "route B: no local maximum"
        else:
            route, why = "B", f"route B, prefix {key}"
        r["d_route"], r["d_reason"] = route, why
        r["d_recipe"] = int(dB) if route == "B" else r["d_model"]
        rows.append(r)
        print(r, flush=True)
    pd.DataFrame(rows).to_csv(out, sep="\t", index=False)


if __name__ == "__main__":
    main()
