"""Route C of FRAGLEN.md: the MACS2 fragment length that ChIP-Atlas wrote in its per-experiment log.

ChIP-Atlas v1 serves the processing log of each experiment at
https://chip-atlas.dbcls.jp/data/<genome>/log/<SRX>.log.txt. It holds the MACS2 2.1.1 callpeak output of the
three q-value runs (-f BAM -g hs, model on): "#2 number of paired peaks: P", "#2 predicted fragment length is
D bps", "#2 alternative fragment length(s) may be ...", "#1 tag size = T". Only these fields are kept.

usage: fraglen_calog.py IN.tsv OUT.tsv [genome]      (IN.tsv needs a column srx; other columns are carried)
"""
import re, sys, time, urllib.request
from concurrent.futures import ThreadPoolExecutor
import pandas as pd

UA = "epi4d-conversion-check/0.1 (research script)"
URL = "https://chip-atlas.dbcls.jp/data/{g}/log/{s}.log.txt"


def one(srx, g):
    for k in range(3):
        try:
            req = urllib.request.Request(URL.format(g=g, s=srx), headers={"User-Agent": UA})
            txt = urllib.request.urlopen(req, timeout=60).read().decode("utf-8", "replace")
            break
        except urllib.error.HTTPError as e:
            return dict(srx=srx, log_ok=0, log_err=f"HTTP {e.code}")
        except Exception as e:  # noqa: BLE001
            err = repr(e)[:100]; time.sleep(2 + 3 * k)
    else:
        return dict(srx=srx, log_ok=0, log_err=err)
    d = [int(x) for x in re.findall(r"predicted fragment length is (\d+) bps", txt)]
    alt = re.findall(r"alternative fragment length\(s\) may be ([0-9, ]+) bps", txt)
    pp = [int(x) for x in re.findall(r"number of paired peaks: (\d+)", txt)]
    ts = re.findall(r"tag size = (\d+)", txt)
    lay = re.findall(r"Read layout: (\w+)", txt)
    few = len(re.findall(r"[Tt]oo few paired peaks", txt))
    return dict(srx=srx, log_ok=1, log_layout=lay[0] if lay else "", log_tag_size=int(ts[0]) if ts else None,
                log_d=d[0] if d else None, log_d_n=len(d), log_d_distinct=len(set(d)),
                log_alt=alt[0].replace(" ", "") if alt else "", log_paired_peaks=pp[0] if pp else None,
                log_too_few=few, log_macs_runs=len(re.findall(r"# Command line: callpeak", txt)))


if __name__ == "__main__":
    T = pd.read_csv(sys.argv[1], sep="\t")
    g = sys.argv[3] if len(sys.argv) > 3 else "hg38"
    with ThreadPoolExecutor(4) as ex:
        out = list(ex.map(lambda s: one(s, g), T.srx.tolist()))
    O = T.merge(pd.DataFrame(out), on="srx", how="left")
    O.to_csv(sys.argv[2], sep="\t", index=False)
    print(O.log_ok.value_counts(), (O.log_d.isna()).sum(), "without a d")
