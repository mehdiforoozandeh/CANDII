"""t399: why the extension-count floor has a scale error on some validation tracks.
python floor_scale_probe.py <code_root> <val_floor dir> <out.tsv> <chrom> <track>...
Per track and chrom: the extended conversion of the observed extension counts (float64, and from
the float16 pred file the board used), the old overlap conversion of the overlap counts, our own
pipeline's MACS2 signal.h5, and the truth bigWig; mean, top-1% mean, nMSE vs truth and vs signal.h5.
"""
import csv, sys
from pathlib import Path
import numpy as np, h5py
ROOT, VF, OUT, CH = sys.argv[1:5]; TR = sys.argv[5:]
sys.path.insert(0, f"{ROOT}/tools/eic_entry"); sys.path.insert(0, f"{ROOT}/tools")
import os; os.environ["EIC_CLUSTER"] = "fir"
import score_entry as SE
from onion_eval import signal_from_counts as SFC
E = SE.E
def nmse(x, t): return float(np.mean((x - t) ** 2) / np.var(t))
def top(x, ref):
    k = max(1, int(0.01 * len(ref))); i = np.argpartition(ref, -k)[-k:]; return float(x[i].mean())
cols = ["track","chrom","series","mean","top1_on_truth","max","n_inf","nmse_vs_truth","nmse_vs_pipeline","r_vs_truth"]
rows = []
for t in TR:
    cov = next(csv.DictReader(open(f"{VF}/cov/{t}.tsv"), delimiter="\t"))
    truth = E.bin_bigwig(f"{SE.VAL_TRUTH}/{t}.bigwig", [CH])[CH].astype(np.float64)
    n = len(truth)
    def fit(x):
        y = np.zeros(n); m = min(n, len(x)); y[:m] = x[:m]; return y
    mid = cov["measurement_id"]
    with h5py.File(f"/scratch/mforooz/onion/measurements/{mid}/signal.h5") as f:
        pipe = fit(f[CH][:].astype(np.float64))
    with h5py.File(cov["observed_counts"]) as f: ext = f[CH][:].astype(np.float64)
    with h5py.File(f"{VF}/pred/counts/{t}.h5") as f: p16 = f["mu"][CH][:].astype(np.float64)
    with h5py.File(f"/scratch/mforooz/onion/measurements/{mid}/counts.h5") as f: ovl = f[CH][:].astype(np.float64)
    route = SE.ROUTE_CLASS[cov["route"]]
    ce = {"depth_reads": cov["depth_reads"], "read_length": cov["read_length"], "extsize": cov["extsize"]}
    co = {"depth_reads": cov["depth_reads"], "read_length": cov["read_length"]}
    ctl_e = ctl_o = None
    if cov["route"] == "chip":
        ce.update(control_depth_reads=cov["control_depth_reads"], control_extsize=cov["control_extsize"], control_is_predicted=False)
        co.update(frag_len=cov["frag_len"], control_depth_reads=cov["control_depth_reads"], control_read_length=cov["control_read_length"], control_is_predicted=False)
        ctl_e = SE._control(cov["control"], CH)[0]
        cmid = cov["control"].split("/")[-2]
        ctl_o = SE._control(f"/scratch/mforooz/onion/measurements/{cmid}/counts.h5", CH)[0]
    se = SFC.signal_track(ext + 1e-6, None, route, ctl_e, ce, mode="plug_in", dnase_route="macs2_no_control", counting="extended")[0]
    s16 = SFC.signal_track(p16 + 1e-6, None, route, ctl_e, ce, mode="plug_in", dnase_route="macs2_no_control", counting="extended")[0]
    so = SFC.signal_track(ovl + 1e-6, None, route, ctl_o, co, mode="plug_in", pileup="box_d", dnase_route="macs2_no_control")[0]
    for name, x in (("truth", truth), ("pipeline_signal", pipe), ("ext_f64", fit(se)), ("ext_f16_board", fit(s16)), ("overlap", fit(so)),
                    ("ext_counts_raw", fit(ext)), ("ext_counts_f16", fit(p16))):
        rows.append([t, CH, name, x.mean(), top(x, truth), x.max(), int(np.isinf(x).sum()),
                     nmse(x, truth), nmse(x, pipe), float(np.corrcoef(np.nan_to_num(x, posinf=0), truth)[0, 1])])
    print(t, "done", flush=True)
with open(OUT, "w") as f:
    f.write("\t".join(cols) + "\n")
    for r in rows: f.write("\t".join(f"{v:.5g}" if isinstance(v, float) else str(v) for v in r) + "\n")
