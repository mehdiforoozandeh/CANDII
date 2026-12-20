"""d table of the pilot control pairs, in the columns build_pair.py --d-table reads (srx, d_recipe, d_model, d_median,
d_route, d_reason). d is route C of the control itself, as in the MATEFIX input-control check (section 7.1).
usage: control_dtable.py PAIRS.tsv OUT.tsv"""
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import route_c as RC  # noqa: E402

P = pd.read_csv(sys.argv[1], sep="\t")
rows = []
for r in P.itertuples():
    c = RC.route_c(r.srx, r.assay, r.layout, int(r.read_length))
    rows.append(dict(srx=r.srx, d_recipe=c["d"], d_model=c["d"], d_median=c["d_target_median"], d_route="C",
                     d_reason=f"control: route C of the control ({c['d_rule']}, MACS2 d {c['macs_d']})"))
pd.DataFrame(rows).to_csv(sys.argv[2], sep="\t", index=False)
print(pd.DataFrame(rows).to_string())
