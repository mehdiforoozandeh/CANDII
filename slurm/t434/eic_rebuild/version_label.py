"""The tables version name, computed from the data rather than typed.

eic_v1_5_acc<N>of<T>, where T is the number of accessibility (digestion assay) TRAINING
experiments the tables hold and N is how many of them have a primary view. A reader sees at
once whether the dataset is complete: at N = T it is. The published challenge has 34.
"""
import csv
import sys

PREFIX = sys.argv[2] if len(sys.argv) > 2 else "eic_v1_5"
rows = list(csv.DictReader(open(sys.argv[1] + "/measurements.tsv"), delimiter="\t"))
train = [r for r in rows if r["assay"] == "DNase-seq" and r["in_eic"] == "train"]
total = len({r["experiment"] for r in train})
primary = len({r["experiment"] for r in train if r["measurement_id"].endswith(".base")})
print(f"{PREFIX}_acc{primary}of{total}")
