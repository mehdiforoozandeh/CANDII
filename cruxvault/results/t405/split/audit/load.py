import pandas as pd, numpy as np
import os as _os
REPO = _os.path.abspath(_os.path.join(_os.path.dirname(__file__), "../../../../.."))
D = _os.path.join(REPO, "configs/epi4d_v1") + "/"
OUT = _os.path.dirname(_os.path.abspath(__file__)) + "/"
r = lambda f: pd.read_csv(D + f, sep="\t", dtype=str, keep_default_na=False)


def load():
    m = r("measurements.tsv"); s = r("split.tsv"); ch = r("split_changes.tsv")
    b = r("build_spec.tsv"); ct = r("cell_types.tsv"); g = r("groups.tsv")
    last = ch.groupby("measurement_id").new_split.last()
    s = s.set_index("measurement_id")
    s["final"] = s["split"]
    s.loc[last.index, "final"] = last
    df = m.merge(s[["split", "final", "group_id", "rule"]], left_on="measurement_id", right_index=True, how="left")
    df = df.merge(b, on="measurement_id", how="left", suffixes=("", "_b"))
    df = df.merge(ct[["cell_key", "name", "ontology_id", "ontology_source"]], on="cell_key", how="left")
    df["depth"] = pd.to_numeric(df.depth_reads, errors="coerce")
    df["log10_depth"] = np.log10(df.depth.where(df.depth > 0))
    df["pipe"] = df.pipeline.fillna("") + " " + df.pipeline_version.fillna("")
    df["cls"] = np.where(df.ontology_source.str.startswith("cancer_line"), "cancer line",
                np.where(df.ontology_id.str.startswith("UBERON"), "tissue", "primary/non-cancer line"))
    import sys; sys.path.insert(0, _os.path.join(REPO, "tools"))
    try:
        from epi4d.split import LINEAGE
    except Exception:
        import importlib.util
        spec = importlib.util.spec_from_file_location("sp", _os.path.join(REPO, "tools/epi4d/split.py"))
        LINEAGE = None
    df["lineage"] = df.group_id.map(LINEAGE) if LINEAGE else ""
    return df, ct, g
