"""Concatenate the per-target pilot tables pulled from Fir (scores/<track>.tsv, diag/<track>.tsv)
into pilot_scores.tsv and pilot_diag.tsv.  python gather.py <pulled dir>"""
import sys
from pathlib import Path
import pandas as pd
src, H = Path(sys.argv[1]), Path(__file__).parent
for sub, name in (("scores", "pilot_scores.tsv"), ("diag", "pilot_diag.tsv")):
    fs = sorted((src / sub).glob("C*M*.tsv"))
    pd.concat([pd.read_csv(f, sep="\t") for f in fs]).to_csv(H / name, sep="\t", index=False)
    print(f"{name}: {len(fs)} targets")
