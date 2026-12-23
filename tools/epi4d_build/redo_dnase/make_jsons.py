"""Build dnase-seq-pipeline v3.0.0 input JSONs for the 11 DNase-seq G_ units (Epi4D ENCODE-DCC redo, PI rulings 47/54).
Read length: SE 50/51 bp -> 36 (the pipeline trims every read to read_length; ENCODE GRCh38 DNase references exist for
K36 and K76 only, set ENCSR083JOX); PE 2x125 -> 76. PE adapters: TruSeq adapter prefixes seen in the reads
(R1 AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC, R2 AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT); cutadapt matches a 3-prime adapter prefix.
Not runnable: units with 20 bp tags followed by adapter (the SE path of the pipeline has no adapter trimming).
Writes json/<unit>.json, queue.tsv, not_runnable.tsv. Units whose FASTQs are not ready are listed in pending.tsv."""
import csv, json, os
R = "/scratch/mforooz/epi4d_build/encode_redo"; D = R + "/dnase"; REF = D + "/ref"
WDL = R + "/pipelines/dnase-seq-pipeline/dnase.wdl"; SIF = D + "/sif/dnase-seq-pipeline_v3.0.0.sif"
WHY = ("20 bp DNase tags followed by adapter (AGTCGTGATGTTCGTATGCCGTCTTCTGCTT); the pipeline SE path trims reads to 36 bp "
       "and has no adapter step, so every read keeps 16 bp of adapter")
NOT_RUNNABLE = {"G_SRX2236975": WHY, "G_SRX2236976": WHY}
ADAPT = {"sequence_R1": "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC", "sequence_R2": "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"}
def refs(k):
    g = REF + "/GRCh38/GRCh38.fa"; kd = "%s/K%d" % (REF, k)
    return {"genome_name": "GRCh38",
            "indexed_fasta": {"fasta": g, "fai": g + ".fai"},
            "bwa_index": {"bwt": g + ".bwt", "fasta": g, "pac": g + ".pac", "ann": g + ".ann", "amb": g + ".amb", "sa": g + ".sa"},
            "nuclear_chroms": REF + "/GRCh38/nuclear_chroms.txt",
            "narrow_peak_auto_sql": REF + "/narrowPeak.as",
            "hotspot1": {"chrom_info": kd + "/GRCh38.chromInfo.bed", "mappable_regions": "%s/GRCh38.K%d.mappable_only.bed" % (kd, k)},
            "hotspot2": {"chrom_sizes": kd + "/GRCh38.chrom_sizes.bed", "center_sites": "%s/GRCh38.K%d.center_sites.n100.starch" % (kd, k),
                         "mappable_regions": "%s/GRCh38.K%d.mappable_only.bed" % (kd, k)},
            "bias_model": REF + "/vierstra_et_al.txt"}
SIZES = {"align": "large2x", "concatenate": "medium", "convert": "medium", "filter": "large", "footprint": "medium2x", "mark": "large",
         "merge": "large", "normalize": "medium2x", "peaks": "medium2x", "qc": "medium2x", "score": "medium", "trim": "large2x", "unpack": "medium"}
os.makedirs(D + "/json", exist_ok=True)
cols = "unit route srx assay band layout n_runs runs read_count base_count fastq_bytes urls md5s".split()
q, nr, pend = [], [], []
for row in csv.reader(open(R + "/meta/g_units.tsv"), delimiter="\t"):
    r = dict(zip(cols, row))
    if r["assay"] != "DNase-seq": continue
    u = r["unit"]
    if u in NOT_RUNNABLE: nr.append((u, NOT_RUNNABLE[u])); continue
    runs = r["runs"].split(";"); pe = r["layout"] == "PE"
    if os.path.exists("%s/fq/%s/convert.ok" % (D, u)): src = "%s/fq/%s" % (D, u)
    elif os.path.exists("%s/in/%s/fetch.ok" % (R, u)): src = "%s/in/%s" % (R, u)
    else: pend.append((u, "FASTQ not ready")); continue
    rl = int(round(int(r["base_count"]) / int(r["read_count"]) / (2 if pe else 1)))
    k = 76 if rl >= 76 else 36
    rep = {"accession": r["srx"], "number": 1, "read_length": k}
    if pe:
        rep["pe_fastqs"] = [{"R1": "%s/%s_1.fastq.gz" % (src, x), "R2": "%s/%s_2.fastq.gz" % (src, x)} for x in runs]
        rep["adapters"] = ADAPT
    else:
        fs = []
        for x in runs:
            f = "%s/%s.fastq.gz" % (src, x)
            fs.append(f if os.path.exists(f) else "%s/%s_1.fastq.gz" % (src, x))
        rep["se_fastqs"] = fs
    for f in rep.get("se_fastqs", []) + [v for p in rep.get("pe_fastqs", []) for v in p.values()]:
        assert os.path.exists(f), f
    j = {"dnase.replicates": [rep], "dnase.references": refs(k), "dnase.machine_sizes": SIZES}
    p = "%s/json/%s.json" % (D, u); json.dump(j, open(p, "w"), indent=2)
    q.append("%s\t%s\t%s\t--singularity %s --options %s/cromwell_options.json" % (u, WDL, p, SIF, D))
open(D + "/queue.tsv", "w").write("".join(x + "\n" for x in q))
open(D + "/not_runnable.tsv", "w").write("".join("%s\t%s\n" % x for x in nr))
open(D + "/pending.tsv", "w").write("".join("%s\t%s\n" % x for x in pend))
print(len(q), "runnable;", len(nr), "not runnable;", len(pend), "pending")
