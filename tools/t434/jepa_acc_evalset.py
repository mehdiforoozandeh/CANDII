"""t434 jepa: an evaluation set of TRAINING accessibility tracks held out of a pilot training.

    python jepa_acc_evalset.py --tables T --evalset E --out OUT.json [--min-tracks 4]

Targets: every training ATAC-seq / DNase-seq base track of a cell that has at least --min-tracks
training base tracks. Inputs of a target: the cell's other training base tracks, without any
accessibility track (all of them are held out of the training). Prints the --holdout-keys string.
No validation or blind row is read or written.
"""
import argparse
import csv
import json

ACC = ("ATAC-seq", "DNase-seq")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tables", required=True)
    ap.add_argument("--evalset", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-tracks", type=int, default=4)
    a = ap.parse_args()
    rows = [r for r in csv.DictReader(open(f"{a.tables}/measurements.tsv"), delimiter="\t")
            if r["in_eic"] == "train" and r["measurement_id"].endswith(".pooled.uniform.base")]
    by_cell = {}
    for r in rows:
        by_cell.setdefault(r["cell"], []).append(r)
    targets, keys = [], []
    for cell, rs in sorted(by_cell.items()):
        if len(rs) < a.min_tracks:
            continue
        inputs = sorted(r["measurement_id"] for r in rs if r["assay"] not in ACC)
        for r in rs:
            if r["assay"] in ACC and len(inputs) >= 2:
                targets.append({"target": r["measurement_id"], "inputs": inputs,
                                "regime": "leave_one_assay_out", "split": "val",
                                "assay": r["assay"], "cell": cell, "has_halves": False})
                keys.append(f"{cell}:{r['assay']}")
    ev = json.load(open(a.evalset))
    ev["imputation_targets"] = targets
    json.dump(ev, open(a.out, "w"))
    print(len(targets), "targets")
    print(",".join(keys))


if __name__ == "__main__":
    main()
