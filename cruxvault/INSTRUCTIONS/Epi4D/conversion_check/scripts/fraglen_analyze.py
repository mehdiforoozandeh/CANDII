"""Tables of FRAGLEN.md from the Fir outputs (fraglen.sbatch) and the ChIP-Atlas logs (fraglen_calog.py).

usage: fraglen_analyze.py OUTDIR LOGDIR     (OUTDIR: the *.bam_xcor.json, *.bw.json, *.fastq.json files;
                                            LOGDIR: the fraglen_<job>_<task>.out logs of the fastq array)
writes results/fraglen_bam.tsv, fraglen_routeA.tsv, fraglen_routeB.tsv, fraglen_compare.tsv
"""
import glob, json, os, re, sys
import numpy as np
import pandas as pd
from scipy.ndimage import median_filter, uniform_filter1d
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fraglen_xcor import smooth_argmax  # noqa: E402
import fraglen_model as FM  # noqa: E402

H = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
OUT, LOGS = sys.argv[1], sys.argv[2]
E = pd.read_csv(f"{H}/fraglen_experiments.tsv", sep="\t").set_index("srx")
CL = pd.read_csv(f"{H}/fraglen_calog_test.tsv", sep="\t").set_index("srx")
TM = pd.read_csv(f"{H}/enc_fraglen_by_target.tsv", sep="\t", index_col=0)["50%"]
PD = pd.read_csv(f"{H}/predictd.tsv", sep="\t").set_index("srx").predictd_d
FMOD = pd.read_csv(f"{H}/fraglen_model.tsv", sep="\t")   # the MACS2-based rule of DIAGNOSIS.md section 3.2


def acf_est(acf, L, smooth=1, detrend=101, lo=50, hi=400):
    """d from the autocorrelation of unstranded starts: detrend by a running median, mask lags within 3 of a
    multiple of L, argmax for d in [lo, hi). Confidence z = (peak residual - median) / (1.4826 MAD) of the
    residuals in the window."""
    a = uniform_filter1d(np.asarray(acf, float), smooth) if smooth > 1 else np.asarray(acf, float)
    r = a - median_filter(a, size=detrend, mode="nearest")
    lag = np.arange(r.size)
    ok = np.abs((lag + 3) % L - 3) > 3
    w = (lag >= max(lo - L, 5)) & (lag < hi - L) & ok
    idx = np.flatnonzero(w)
    j = idx[np.argmax(r[idx])]
    rr = r[idx]; mad = 1.4826 * np.median(np.abs(rr - np.median(rr)))
    return int(j + L), float((r[j] - np.median(rr)) / mad) if mad > 0 else np.nan


RUNS = {"fastq": "11407764", "fastq_halves": "11413472"}   # route B runs: prefix sizes; 5 M and its halves
CALIB_JOBS = ("11421837",)   # route B on fraglen_experiments_calib.tsv (11414912 and 11421047 parsed the table wrongly;
# their outputs were deleted, FRAGLEN.md section 11)
rows_bam, rows_a, rows_b = [], [], []
for srx, e in E.iterrows():
    L = int(e.read_length)
    truth = e.enc_fraglen
    f = f"{OUT}/{srx}.bam_xcor.json"
    if os.path.exists(f):
        j = json.load(open(f))
        Lm = j["L_modal"]
        acf_all, acf_same = np.array(j["acf_all"]), np.array(j["acf_same"])
        cross = acf_all - acf_same
        dc = int(np.argmax(cross[5:600]) + 5 + Lm)       # cross-strand part of the start autocorrelation
        rb = dict(srx=srx, assay=e.assay, layout=e.layout, L=L, L_modal=Lm, set=e.set, enc_d=truth,
                  bam_d_bp=j["d_bp"], bam_d_bp_at_bound=j["d_bp_at_bound"], bam_d_spp=j["d_spp"],
                  bam_d_smooth=smooth_argmax(j["cc"], Lm, e.cls),
                  bam_spp_top3=",".join(map(str, j["spp_top3"])), bam_NSC=j["NSC"], bam_RSC=j["RSC"],
                  insert_median=j.get("insert_median"), insert_mode=j.get("insert_mode"),
                  macs3_predictd_bam=PD.get(srx), n_r1=j["n_r1"], seconds=round(j["seconds"]),
                  startacf_cross_argmax_d=dc,
                  startacf_cross_share_at_peak=float(cross[dc - Lm] / acf_all[dc - Lm]))
        rb["bam_startacf_d"], rb["bam_startacf_z"] = acf_est(acf_all, Lm)
        rows_bam.append(rb)
    f = f"{OUT}/{srx}.bw.json"
    if os.path.exists(f):
        j = json.load(open(f))
        ra = dict(srx=srx, assay=e.assay, layout=e.layout, L=L, enc_d=truth, reads=j["reads"],
                  share_corrected=j["share_corrected_median"], seconds=round(j["seconds"]))
        ra["A1_acf_d"], ra["A1_acf_z"] = acf_est(j["acf"], L)
        ra["A1s_acf_d"], ra["A1s_acf_z"] = acf_est(j["acf"], L, smooth=11, detrend=151)
        for d0 in (120, 200, 300):
            s = j[f"strand_d0_{d0}"]
            ra[f"A2_d0_{d0}_smooth"] = smooth_argmax(j[f"strand_d0_{d0}_cc"], L, e.cls); ra[f"A2_d0_{d0}_spp"] = s["d_spp"]; ra[f"A2_d0_{d0}_bp"] = s["d_bp"]; ra[f"A2_d0_{d0}_RSC"] = s["RSC"]
        rows_a.append(ra)
    for run, job in RUNS.items():
        f = f"{OUT}/{srx}.{run}.json"
        if not os.path.exists(f):
            continue
        j = json.load(open(f))
        lg = f"{LOGS}/fraglen_{job}_{list(E.index).index(srx)}.out"
        txt = open(lg).read() if os.path.exists(lg) else ""
        g = lambda p: (re.findall(p, txt) or [None])[0]  # noqa: E731
        for N, s in j["by_n"].items():
            rows_b.append(dict(srx=srx, assay=e.assay, layout=e.layout, L=L, enc_d=truth, run=run, job=job,
                               subset=N, N=int(N.split("_")[0].lstrip("h")) // (2 if N.startswith("h") else 1),
                               n_q30_dedup=s["n_q30_dedup"], d_spp=s["d_spp"],
                               d_smooth=smooth_argmax(s["cc_head"], min(L, 50), e.cls), d_bp=s["d_bp"], NSC=s["NSC"],
                               RSC=s["RSC"], spp_top3=",".join(map(str, s["spp_top3"])), curve_seconds=s.get("seconds"),
                               insert_median=j.get("insert_median"), insert_mode=j.get("insert_mode"),
                               stream_bytes_r1=g(r"STREAM r1 reads=\d+ bytes=(\d+)"),
                               stream_seconds_r1=g(r"STREAM r1 .* seconds=(\d+)"),
                               stream_bytes_r2=g(r"STREAM r2 reads=\d+ bytes=(\d+)"),
                               align_seconds=g(r"ALIGN r1 seconds=(\d+)"), py_seconds=g(r"PY seconds=(\d+)"),
                               total_seconds=g(r"TOTAL seconds=(\d+)"),
                               local_fallback=int("local fallback" in txt)))
B = pd.DataFrame(rows_bam); A = pd.DataFrame(rows_a); Rb = pd.DataFrame(rows_b)
B.to_csv(f"{H}/fraglen_bam.tsv", sep="\t", index=False)
A.to_csv(f"{H}/fraglen_routeA.tsv", sep="\t", index=False)
Rb.to_csv(f"{H}/fraglen_routeB.tsv", sep="\t", index=False)

# ---- comparison against the truth: ENCODE's d; for the ChIP-Atlas-only experiments, our BAM SPP emulation
T = B.set_index("srx")
truth = E.enc_fraglen.copy()
src = pd.Series(np.where(truth.notna(), "encode", "bam_spp"), index=E.index)
truth = truth.fillna(T.bam_d_spp.reindex(E.index))
cmp_rows = []
for srx, e in E.iterrows():
    t = truth.get(srx)
    ld = CL.log_d.get(srx)
    m = {"target_median": TM.get(e.assay), "chipatlas_log_macs2": ld,
         "macs2_model_diagnosis": FM.predict(FMOD, e.assay, e.layout, int(e.read_length), ld if ld == ld else None,
                                             TM.get(e.assay))[0],
         "bam_xcor_buildpair": T.bam_d_bp.get(srx), "bam_spp_emulation": T.bam_d_spp.get(srx),
         "bam_smooth51": T.bam_d_smooth.get(srx), "pe_insert_median_bam": T.insert_median.get(srx)}
    if len(A):
        a = A.set_index("srx")
        m["A1_bigwig_start_acf"] = a.A1_acf_d.get(srx); m["A1s_bigwig_start_acf_smooth"] = a.A1s_acf_d.get(srx)
        for d0 in (120, 200, 300):
            m[f"A2_bigwig_strand_d0_{d0}_smooth"] = a[f"A2_d0_{d0}_smooth"].get(srx)
    if len(Rb):
        for N in (500000, 1000000, 2000000, 5000000):
            q = Rb[(Rb.srx == srx) & (Rb.run == "fastq") & (Rb.subset == str(N))]
            m[f"B_fastq_{N // 1000}k_spp"] = q.d_spp.iloc[0] if len(q) else None
            m[f"B_fastq_{N // 1000}k_smooth51"] = q.d_smooth.iloc[0] if len(q) else None
        q = Rb[Rb.srx == srx]
        m["B_pe_insert_median_1M_pairs"] = q.insert_median.iloc[0] if len(q) else None
    for k, v in m.items():
        ok = v is not None and v == v
        cmp_rows.append(dict(srx=srx, assay=e.assay, layout=e.layout, set=e.set, truth=t, truth_source=src[srx],
                             method=k, d=v, err_bp=(v - t) if ok and t == t else None,
                             rel_err=round(v / t - 1, 4) if ok and t == t else None))
C = pd.DataFrame(cmp_rows)
C.to_csv(f"{H}/fraglen_compare.tsv", sep="\t", index=False)
C["abs_rel"] = C.rel_err.abs()
C = C[C.srx != "SRX24345799"]   # CUT&Tag (HELDOUT_CAONLY.md deviation 3); listed in fraglen_compare.tsv, not summarized
S = C.groupby(["truth_source", "method"]).agg(n=("d", lambda x: int(x.notna().sum())),
                            median_abs_err_bp=("err_bp", lambda x: float(np.nanmedian(np.abs(x))) if x.notna().any() else np.nan),
                            within15=("abs_rel", lambda x: int((x <= 0.15).sum())),
                            within10=("abs_rel", lambda x: int((x <= 0.10).sum())),
                            max_abs_rel=("abs_rel", "max"))     # counts over the n rows with an estimate
print(S.to_string())
S.to_csv(f"{H}/fraglen_summary.tsv", sep="\t")
print(C.pivot(index="srx", columns="method", values="d").to_string())

# ---- route B on 36 calibration experiments (fraglen_experiments_calib.tsv; out-of-sample for route B)
EC = pd.read_csv(f"{H}/fraglen_experiments_calib.tsv", sep="\t")
LOO = pd.read_csv(f"{H}/fraglen_loo.tsv", sep="\t").set_index("srx")
rows = []
for i, e in EC.iterrows():
    f = f"{OUT}/{e.srx}.fastq_calib.json"
    txt = ""
    for job in CALIB_JOBS:
        lg = f"{LOGS}/fraglen_{job}_{i}.out"
        if os.path.exists(lg) and "PY seconds" in open(lg).read() and "Traceback" not in open(lg).read():
            txt = open(lg).read()
    g = lambda p: (re.findall(p, txt) or [None])[0]  # noqa: E731
    r = dict(srx=e.srx, assay=e.assay, layout=e.layout, read_length=e.read_length, run=e.run, run_reads=e.run_reads,
             enc_d=e.enc_fraglen, target_median=TM.get(e.assay), macs2_model_loo=LOO.d_loo.get(e.srx),
             stream_bytes_r1=g(r"STREAM r1 reads=\d+ bytes=(\d+)"), stream_seconds_r1=g(r"STREAM r1 .* seconds=(\d+)"),
             align_seconds=g(r"ALIGN r1 seconds=(\d+)"), done=int(os.path.exists(f)))
    if os.path.exists(f):
        j = json.load(open(f))
        r["n_input_reads"] = j["n_input_reads"]; r["insert_median"] = j.get("insert_median")
        for N, s in j["by_n"].items():
            r[f"d_smooth_{N}"] = smooth_argmax(s["cc_head"], min(int(e.read_length), 50), "histone")
            r[f"d_spp_{N}"] = s["d_spp"]; r[f"RSC_{N}"] = s["RSC"]; r[f"curve_seconds_{N}"] = s.get("seconds")
    rows.append(r)
RC = pd.DataFrame(rows)
RC.to_csv(f"{H}/fraglen_routeB_calib.tsv", sep="\t", index=False)
if RC.done.any():
    D = RC[RC.done == 1].copy()
    D["d_routeB"] = D.get("d_smooth_5000000", pd.Series(np.nan, index=D.index)).fillna(D.get("d_smooth_2000000"))
    for col in ("d_routeB", "macs2_model_loo", "target_median", "insert_median"):
        if col in D:
            x = (D[col] / D.enc_d - 1).abs()
            print(f"calib {col}: n={int(x.notna().sum())} within15={int((x <= .15).sum())} within10={int((x <= .10).sum())} "
                  f"median_abs_err_bp={np.nanmedian((D[col] - D.enc_d).abs()):.1f}",
                  " | by layout:", {k: f"{int((v <= .15).sum())}/{int(v.notna().sum())}" for k, v in x.groupby(D.layout)})
