"""Route C of METHODS.md section 3, step 7 (ruling 25): the MACS2 fallback model for the fragment length d.

    python route_c.py SRX ASSAY LAYOUT READ_LENGTH [--peaks-dir DIR]      -> prints one json line

d = fraglen_model.predict(model, target, layout, read length, MACS2 d of ChIP-Atlas, target median), rounded.
The MACS2 d is the "predicted fragment length" of the ChIP-Atlas processing log
(https://chip-atlas.dbcls.jp/data/hg38/log/<SRX>.log.txt; fraglen_calog.py); when the log has no d, the width of
the shortest bed05 peak (https://chip-atlas.dbcls.jp/data/hg38/eachData/bed05/<SRX>.05.bed); when neither exists,
predict returns its group median. The target median is that of build_pair.per_assay_d (enc_fraglen_by_target.tsv,
at least 20 BAMs, else the T400 class value). Frozen model table md5 e43e44e2059c53a5e83cb098091f4d7e."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import sys
import time
import urllib.error
import urllib.request

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "frozen"))
import fraglen_model as FM  # noqa: E402

MODEL = os.path.join(HERE, "frozen", "fraglen_model.tsv")
MODEL_MD5 = "e43e44e2059c53a5e83cb098091f4d7e"
BY_TARGET = os.path.join(HERE, "frozen", "enc_fraglen_by_target.tsv")
UA = "epi4d-build/0.1 (research script)"
LOG = "https://chip-atlas.dbcls.jp/data/hg38/log/{s}.log.txt"
BED = "https://chip-atlas.dbcls.jp/data/hg38/eachData/bed05/{s}.05.bed"
BROAD = {"H3K27me3", "H3K9me3", "H3K36me3", "H3K4me1", "H3K79me2", "H4K20me1", "H3K9me2"}
NARROW = {"H3K4me3", "H3K27ac", "H3K9ac", "H3K4me2", "H2AFZ"}
D_CLASS = {"broad": 179, "narrow": 150, "tf": 150}


def _get(url, tries=3):
    err = ""
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA})
            return urllib.request.urlopen(req, timeout=120).read().decode("utf-8", "replace"), ""
        except urllib.error.HTTPError as e:
            return None, f"HTTP {e.code}"
        except Exception as e:  # noqa: BLE001
            err = repr(e)[:100]
            time.sleep(2 + 3 * k)
    return None, err


def target_median(assay: str) -> int:
    t = pd.read_csv(BY_TARGET, sep="\t", index_col=0)
    if assay in t.index and t.loc[assay, "count"] >= 20:
        return int(round(t.loc[assay, "50%"]))
    return D_CLASS["broad" if assay in BROAD else "narrow" if assay in NARROW else "tf"]


def macs_d(srx: str, peaks_dir: str = ""):
    txt, err = _get(LOG.format(s=srx))
    if txt:
        d = re.findall(r"predicted fragment length is (\d+) bps", txt)
        if d:
            return int(d[0]), "log"
    if peaks_dir and os.path.exists(f"{peaks_dir}/{srx}.05.bed"):
        bed = open(f"{peaks_dir}/{srx}.05.bed").read()
    else:
        bed, err2 = _get(BED.format(s=srx))
    if bed:
        w = [int(p[2]) - int(p[1]) for p in (l.split("\t") for l in bed.splitlines()) if len(p) > 2 and p[1].isdigit()]
        if w:
            return min(w), "bed05_shortest_peak"
    return None, f"no MACS2 d ({err or 'log without d'})"


def route_c(srx: str, assay: str, layout: str, read_length: int, peaks_dir: str = "") -> dict:
    assert hashlib.md5(open(MODEL, "rb").read()).hexdigest() == MODEL_MD5
    lay = {"SINGLE": "SE", "PAIRED": "PE"}.get(layout, layout)
    md, src = macs_d(srx, peaks_dir)
    tm = target_median(assay)
    d, rule = FM.predict(pd.read_csv(MODEL, sep="\t"), assay, lay, int(read_length), md, tm)
    return dict(srx=srx, d=int(round(d)), d_route="C", d_rule=rule, macs_d=md, macs_d_source=src, d_target_median=tm)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("srx"); ap.add_argument("assay"); ap.add_argument("layout"); ap.add_argument("read_length", type=int)
    ap.add_argument("--peaks-dir", default="")
    a = ap.parse_args()
    print(json.dumps(route_c(a.srx, a.assay, a.layout, a.read_length, a.peaks_dir)))
