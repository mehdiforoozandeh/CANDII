# t404 recorded commands

Hand-written provenance note (not an output). These are the exact commands that produced the cluster outputs this folder pulls; `runall.sh` stops and points here when a cluster output is missing. Code: tools/t404/cap_counts.py at commit 97d446d1; scorer copy of tools/t399 in /scratch/mforooz/t404/entry/code.

## 1. Scale probe (blind floor vs the 2019 truth, chr19+chr21; read only)

```bash
SP=/private/tmp/claude-501/-Users-mforooz-Desktop-research-libbrechteam-sfu-CANDII--claude-worktrees-baselines-competitor-methods-2699ef/e28e1a0c-d243-4b61-aa04-9890dfd9a293/scratchpad; ssh -o BatchMode=yes nibi 'mkdir -p /scratch/mforooz/t404/probe/logs; ls /scratch/maxwl/epi_imputation/s04/cache/se/truth | wc -l' && rsync -a -e 'ssh -o BatchMode=yes' $SP/scale_probe.py nibi:/scratch/mforooz/t404/probe/ && ssh -o BatchMode=yes nibi 'cd /scratch/mforooz/t404/probe && sbatch --parsable --account=def-maxwl --gres=none --job-name=t404_scale --cpus-per-task=1 --mem=8G --time=1:00:00 --output=logs/%x_%j.out --wrap="module load StdEnv/2023 python/3.11 scipy-stack; python scale_probe.py scale_chr19_21.tsv chr19,chr21"'
```

## 2. Validation depth probe (validation truth only)

```bash
SP=/private/tmp/claude-501/-Users-mforooz-Desktop-research-libbrechteam-sfu-CANDII--claude-worktrees-baselines-competitor-methods-2699ef/e28e1a0c-d243-4b61-aa04-9890dfd9a293/scratchpad; rsync -a -e 'ssh -o BatchMode=yes' $SP/val_probe.py nibi:/scratch/mforooz/t404/probe/ && ssh -o BatchMode=yes nibi 'cd /scratch/mforooz/t404/probe && sbatch --parsable --account=def-maxwl --gres=none --job-name=t404_valprobe --cpus-per-task=1 --mem=8000M --time=1:00:00 --output=logs/%x_%j.out --wrap="module load StdEnv/2023 python/3.11 scipy-stack; virtualenv -q --no-download --system-site-packages \$SLURM_TMPDIR/v; source \$SLURM_TMPDIR/v/bin/activate; pip install -q --no-index h5py pyBigWig; python val_probe.py val_depth_chr19_21.tsv"'
```

## 3. Capped counts, three probe tracks

```bash
D=/Users/mforooz/Desktop/research/libbrechteam@sfu/CANDII/.claude/worktrees/baselines-competitor-methods-2699ef/cruxvault/results/t404; J=/Users/mforooz/.claude/projects/-Users-mforooz-Desktop-research-libbrechteam-sfu-CANDII--claude-worktrees-baselines-competitor-methods-2699ef/e28e1a0c-d243-4b61-aa04-9890dfd9a293.jsonl
python3 - "$J" "$D/RUN_COMMANDS.md" <<'EOF'
import json,sys
want={"cap3":None,"cap48":None,"floor":None,"board":None,"scale":None,"val":None,"probefloor":None}
for line in open(sys.argv[1]):
    try: d=json.loads(line)
    except: continue
    m=d.get("message",{})
    if not isinstance(m.get("content"),list): continue
    for c in m["content"]:
        if c.get("type")!="tool_use" or c.get("name")!="Bash": continue
        cmd=c["input"].get("command","")
        if "sbatch" not in cmd and "run_score" not in cmd: continue
        if "for t in C19M22 C40M17 C12M02" in cmd and "t404_cap_" in cmd: want["cap3"]=cmd
        elif "store/JOBS.txt" in cmd and "t404_cap_" in cmd: want["cap48"]=cmd
        elif "run_score" in cmd and "blind_cap" in cmd: want["floor"]=cmd
        elif "run_score" in cmd and "cap_probe" in cmd and "floor" in cmd: want["probefloor"]=cmd
        elif "t404_boardstats" in cmd: want["board"]=cmd
        elif "t404_scale" in cmd: want["scale"]=cmd
        elif "t404_valprobe" in cmd: want["val"]=cmd
title={"scale":"1. Scale probe (blind floor vs the 2019 truth, chr19+chr21; read only)","val":"2. Validation depth probe (validation truth only)","cap3":"3. Capped counts, three probe tracks","probefloor":"4. Floor score, three probe tracks","cap48":"5. Capped counts, the other 48 tracks","floor":"6. Floor score, all 51 tracks","board":"7. Board positions and nMSE"}
with open(sys.argv[2],"w") as o:
    o.write("# t404 recorded commands\n\nHand-written provenance note (not an output). These are the exact commands that produced the cluster outputs this folder pulls; `runall.sh` stops and points here when a cluster output is missing. Code: tools/t404/cap_counts.py at commit 97d446d1; scorer copy of tools/t399 in /scratch/mforooz/t404/entry/code.\n\n")
    for k in ["scale","val","cap3","probefloor","cap48","floor","board"]:
        o.write(f"## {title[k]}\n\n```bash\n{want[k] or '(not found in the session record)'}\n```\n\n")
print({k:bool(v) for k,v in want.items()})
EOF
```

## 4. Floor score, three probe tracks

```bash
ssh -o BatchMode=yes nibi 'cd /scratch/mforooz/t404/entry; python3 - <<EOF
import csv
src="/scratch/mforooz/t399/blind/cov_blind51_ext.tsv"
r=list(csv.DictReader(open(src),delimiter="\t"))
out=[]
for x in r:
    if x["track"] in ("C19M22","C40M17","C12M02"):
        x=dict(x); x["observed_counts"]="/scratch/mforooz/t404/store/%s.cap50000000/counts.h5"%x["measurement_id"]; x["depth_reads"]="50000000"; out.append(x)
w=csv.DictWriter(open("cov_cap_probe.tsv","w"),fieldnames=list(r[0].keys()),delimiter="\t"); w.writeheader(); w.writerows(out)
EOF
cut -f1,3,9,13 cov_cap_probe.tsv; ROOT=/scratch/mforooz/t404/entry bash code/tools/t399/run_score.sh floor /scratch/mforooz/t404/entry/cov_cap_probe.tsv /scratch/mforooz/t404/entry/cap_probe 2>&1 | tail -5'
```

## 5. Capped counts, the other 48 tracks

```bash
ssh -o BatchMode=yes nibi 'cd /scratch/mforooz/t404; ids=""; for t in $(awk -F"\t" "NR>1{print \$1}" /scratch/mforooz/t399/blind/cov_blind51_ext.tsv); do case $t in C19M22|C40M17|C12M02) continue;; esac; m=$(awk -F"\t" -v t=$t "\$1==t{print \$9}" /scratch/mforooz/t399/blind/cov_blind51_ext.tsv); c=$(awk -F"\t" -v t=$t "\$1==t{print \$11}" /scratch/mforooz/t399/blind/cov_blind51_ext.tsv); [ -f store/$m.cap50000000/provenance.json ] && continue; j=$(sbatch --parsable --account=def-maxwl --gres=none --job-name=t404_cap_$t --cpus-per-task=2 --mem=32000M --time=1:30:00 --output=store/logs/%x_%j.out --wrap="source /etc/profile >/dev/null 2>&1; module load StdEnv/2023 python/3.11 scipy-stack; virtualenv -q --no-download --system-site-packages \$SLURM_TMPDIR/v; source \$SLURM_TMPDIR/v/bin/activate; pip install -q --no-index h5py; export PYTHONPATH=/scratch/mforooz/t404/capcode/src; python /scratch/mforooz/t404/capcode/tools/t404/cap_counts.py run --measurement $m --measurements /scratch/mforooz/onion/measurements --ext-table /scratch/mforooz/t399/blind/ext_nibi.tsv --ext-store /scratch/mforooz/t399/blind/store --assay-class $c --cap 50000000 --seed 0 --tmp \$SLURM_TMPDIR/cap --out /scratch/mforooz/t404/store"); echo "$t $j" >> store/JOBS.txt; ids="$ids,$j"; done; echo ${ids#,} | tr , "\n" | wc -l; echo ${ids#,} > store/last_ids.txt; head -2 store/JOBS.txt; tail -1 store/JOBS.txt'
```

## 6. Floor score, all 51 tracks

```bash
J=/Users/mforooz/.claude/projects/-Users-mforooz-Desktop-research-libbrechteam-sfu-CANDII--claude-worktrees-baselines-competitor-methods-2699ef/e28e1a0c-d243-4b61-aa04-9890dfd9a293.jsonl; python3 - "$J" <<'EOF'
import json,sys
for line in open(sys.argv[1]):
    try: d=json.loads(line)
    except: continue
    m=d.get("message",{})
    if not isinstance(m.get("content"),list): continue
    for c in m["content"]:
        if c.get("type")=="tool_use" and c.get("name")=="Bash":
            cmd=c["input"].get("command","")
            if "run_score" in cmd and "blind_cap" in cmd: print("-----\n",cmd[:1500])
EOF
```

## 7. Board positions and nMSE

```bash
ssh -o BatchMode=yes nibi 'cd /scratch/mforooz/t404/entry; sbatch --account=def-maxwl --parsable --gres=none --job-name=t404_boardstats --cpus-per-task=2 --mem=48G --time=02:00:00 --dependency=afterany:29469691 --output=blind_cap/logs/%x_%j.out --wrap="source /etc/profile >/dev/null 2>&1; module load StdEnv/2023 python/3.11 scipy-stack; virtualenv -q --no-download --system-site-packages \$SLURM_TMPDIR/venv; source \$SLURM_TMPDIR/venv/bin/activate; pip install -q --no-index h5py; export EIC_CLUSTER=nibi; python code/tools/t399/board_stats.py /scratch/mforooz/t404/entry/code /scratch/mforooz/t404/entry/blind_cap"'
```

