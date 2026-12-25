"""gaze3: annotation lenses. Each lens is a partition of the 25 bp bins of a chromosome into classes."""
import json
import numpy as np
from scipy.ndimage import uniform_filter1d, maximum_filter1d
import g3, feat

REP = json.loads((g3.ANNOT / "rep_classes.json").read_text()) if (g3.ANNOT / "rep_classes.json").exists() else []


NAMES = json.loads((g3.ANNOT / "rep_names.json").read_text()) if (g3.ANNOT / "rep_names.json").exists() else []


def lenses(chrom):
    A = lambda n: np.asarray(g3.ann(n, chrom))
    L = {}
    rc = A("rep_class"); L["repeat_class"] = (rc, REP)
    div = A("rep_div")
    rn = A("rep_name").astype(np.int64)
    L["repeat_name_top300"] = (np.where(rn <= 300, rn, 301), NAMES[:301] + ["other_name"])
    age = np.digitize(div, [50, 100, 200]) + 1
    L["L1_age"] = (np.where(rc == 1, age, 0), ["not_L1", "L1_div<5%", "L1_div5-10%", "L1_div10-20%", "L1_div>20%"])
    L["Alu_age"] = (np.where(rc == 4, np.digitize(div, [50, 100, 150]) + 1, 0), ["not_Alu", "Alu_div<5%", "Alu_div5-10%", "Alu_div10-15%", "Alu_div>15%"])
    ltr = np.where(np.isin(rc, [7, 8, 9, 10, 11]), np.digitize(div, [50, 100, 200]) + 1, 0)
    L["LTR_age"] = (ltr, ["not_LTR", "LTR_div<5%", "LTR_div5-10%", "LTR_div10-20%", "LTR_div>20%"])
    cd = A("cgi_dist"); cg = A("cgi")
    L["cpg_island"] = (np.where(cg > 0, 0, np.digitize(cd, [80, 400]) + 1), ["in_island", "shore_<2kb", "2-10kb", ">10kb"])
    td = A("tss_dist")
    edges = [-2000, -400, -80, -8, 0, 8, 80, 400, 2000]
    L["tss_signed"] = (np.digitize(td, edges), ["up>50kb", "up10-50kb", "up2-10kb", "up0.2-2kb", "up<200bp", "down<200bp",
                                                "down0.2-2kb", "down2-10kb", "down10-50kb", "down>50kb"])
    rel = A("gene_rel").astype(np.float32); gp = A("gb_plus"); gm = A("gb_minus")
    q = np.where(np.isnan(rel), 0, np.minimum((np.nan_to_num(rel) * 5).astype(int), 4) + 1)
    L["gene_body_fifth"] = (q, ["intergenic", "5prime_0-20%", "20-40%", "40-60%", "60-80%", "3prime_80-100%"])
    L["gene_strand"] = (gp + 2 * gm, ["intergenic", "plus_gene", "minus_gene", "both"])
    L["exon"] = (np.where((gp + gm) == 0, 0, np.where(A("exon") > 0, 2, 1)), ["intergenic", "intron", "exon"])
    gid = A("gene_id")
    L["_gene_id"] = (gid, None)
    ph = A("phast").astype(np.float32)
    L["phastcons"] = (np.where(np.isnan(ph), 0, np.digitize(np.nan_to_num(ph), [0.1, 0.5, 0.9]) + 1), ["no_data", "<0.1", "0.1-0.5", "0.5-0.9", ">0.9"])
    um = A("umap36"); L["umap36"] = (np.digitize(um, [1, 13, 25]), ["0_unique_bases", "1-12", "13-24", "25_all_unique"])
    L["segdup"] = ((A("segdup") > 0).astype(int), ["no", "segmental_dup"])
    gc = uniform_filter1d(A("gc").astype(np.float32) / 25, 40, mode="nearest")
    L["gc_1kb"] = (np.digitize(gc, [0.34, 0.37, 0.40, 0.43, 0.47, 0.52, 0.58]), ["<.34", ".34-.37", ".37-.40", ".40-.43", ".43-.47", ".47-.52", ".52-.58", ">.58"])
    L["ccre_EXTERNAL"] = (A("ccre"), ["none", "PLS", "pELS", "dELS", "DNase-H3K4me3", "CTCF-only"])
    thr = feat.motif_thr(chrom)
    for m in feat.MOT:
        if m in thr:
            hit = (np.asarray(g3.ann(f"motif_{m}", chrom), np.float32) >= thr[m])
            near = maximum_filter1d(hit.astype(np.uint8), 21, mode="nearest")
            L[f"motif_{m}"] = (hit.astype(int) + near, ["none", "within_250bp", "motif_bin"])
    ctl = np.load(g3.CACHE / chrom / "ctl_fold.npy")
    L["control_fold"] = (np.digitize(ctl, [0.5, 1.5, 3, 6]), ["<0.5", "0.5-1.5", "1.5-3", "3-6", ">6"])
    art = np.zeros(rc.size, int)
    art[(A("segdup") > 0)] = 1; art[um < 13] = 2; art[(um < 13) & (A("segdup") > 0)] = 3; art[rc == 13] = 4
    L["artifact_prone"] = (art, ["clean", "segdup_only", "low_umap_only", "segdup+low_umap", "satellite"])
    return L
