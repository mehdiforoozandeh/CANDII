"""Training curve of the base model (3 seeds): train loss parts in 2,000-step blocks, held-out loss points."""
import json, sys, statistics as st
R = "/project/def-maxwl/mforooz/ONION/runs_t434/base_mm_nd_trainonly/seed%d/log.jsonl"
print("seed\tblock_end_step\tlr_end\ttrain_loss\ttrain_impute\ttrain_correct\ttrain_same\theldout_points")
for s in (0, 1, 2):
    rows = [json.loads(l) for l in open(R % s)]
    for hi in range(2000, 20001, 2000):
        b = [r for r in rows if hi - 2000 < r["step"] <= hi]
        ho = ["%d:%.4f" % (r["step"], r["heldout_loss"]) for r in b if "heldout_loss" in r]
        print(s, hi, "%.2e" % b[-1]["lr"], *["%.4f" % st.mean(r["parts"][k] if k != "loss" else r["loss"] for r in b) for k in ("loss", "impute", "correct", "same")], ",".join(ho), sep="\t")
