"""Pilot control pairs (BUILD_PLAN.md section 9, requirement (d)): draw 7 more ChIP-Atlas input controls with an
ENCODE copy, by the rule of the MATEFIX input-control check (select_pairs.py control: same pair rule, every spent
experiment, its cell type and the fragment-length calibration set excluded, the 3 controls of MATEFIX section 7.1
excluded too), with 4 single-end and 3 paired-end slots and seed 20261220. With the 3 MATEFIX controls this gives 10.

usage: control_select.py PAIRS_ALL2.tsv.gz TABLE_DIR MINT_LIST
TABLE_DIR holds copies of dev_pairs.tsv, heldout_pairs.tsv, fresh_pairs.tsv, fresh2_pairs.tsv, fresh3_pairs.tsv,
control_pairs.tsv, fraglen_calib.tsv and caonly_pairs.tsv; outputs go to TABLE_DIR/pilot_control_pairs.tsv."""
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "frozen"))
import select_pairs as SP  # noqa: E402

src, outdir, mint_list = sys.argv[1:4]
SP.MINT_EXP |= set(pd.read_csv(mint_list, sep="\t").enc_exp)
SP.CHECK_BAM_FASTQS = True
ce, used, cal = SP.load_excluded(src, outdir, ("dev_pairs.tsv", "heldout_pairs.tsv", "fresh_pairs.tsv", "fresh2_pairs.tsv",
                                               "fresh3_pairs.tsv", "control_pairs.tsv"))
classes = [(f"pilot_control_SE{i}", ["control"], "SE", (36, 101), "nomint") for i in range(1, 5)] + \
          [(f"pilot_control_PE{i}", ["control"], "PE", (36, 151), "nomint") for i in range(1, 4)]
log = []
got = SP.pick(ce, classes, 20261220, exclude_exp=set(used.enc_exp) | set(cal.enc_exp.dropna()),
              exclude_cell=set(used.cell_type), log=log)
got.to_csv(f"{outdir}/pilot_control_pairs.tsv", sep="\t", index=False)
pd.DataFrame(log).to_csv(f"{outdir}/pilot_control_select_log.tsv", sep="\t", index=False)
print(got.to_string())
