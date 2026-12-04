#!/bin/bash
# Collect the Epi4D cluster setup into this folder. Run from the worktree root, on the laptop:
#   bash cruxvault/results/t405/setup/collect_setup.sh
# It reads each cluster once: Nibi through `hpc run nibi`, Solar through one `srun` on cs-venus-03
# (its /localscratch is node-local). It writes, next to this script:
#   versions_nibi.txt, versions_solar.txt   <root>/env/versions.txt of each cluster (item<TAB>value)
#   runtime.tsv               item, nibi, solar  (the items that must agree across clusters)
#   task_script_hashes.tsv    script, nibi_sha256, solar_sha256
#   download_rate_nibi.tsv    the Nibi probe's download rate table
# and fills runtime, runtime_version and sif_sha256 in configs/epi4d/{nibi,solar}.json.
# A file a cluster does not have yet (a setup job still running) gives PENDING values.
# When runtime or runtime_version differ, it appends a `runtime difference:` line to SETUP.md
# (foreman ruling 17) unless one is there.
set -euo pipefail
D=cruxvault/results/t405/setup
PY=${PYTHON:-/Users/mforooz/miniforge3/envs/candii/bin/python}
[ -d "$D" ] && [ -d configs/epi4d ] || { echo "run from the worktree root" >&2; exit 2; }
NIBI_ROOT=$("$PY" -c 'import json;print(json.load(open("configs/epi4d/nibi.json"))["root"])')
SOLAR_ROOT=$("$PY" -c 'import json;print(json.load(open("configs/epi4d/solar.json"))["root"])')
FILES="env/versions.txt env/task_script_hashes.tsv setup/download_rate.tsv setup/probe_net.txt setup/probe_env.tsv"
T=$(mktemp -d)
trap 'rm -rf "$T"' EXIT

reader() {  # root -> a bash program that prints every file between markers
  printf 'for f in %s; do echo "@@@ BEGIN $f"; cat "%s/$f" 2>/dev/null || echo "@@@ MISSING"; echo "@@@ END"; done; echo "@@@ DONE"\n' \
    "$FILES" "$1" | base64 | tr -d '\n'
}
split() {  # cluster: splits $T/<cluster>.raw into $T/<cluster>/<file with / as _>; first copy wins
  mkdir -p "$T/$1"
  awk -v d="$T/$1" '
    /^@@@ BEGIN / {f = $3; gsub("/", "_", f); out = (f in seen) ? "" : d "/" f; seen[f] = 1; next}
    /^@@@ MISSING/ {if (out != "") {close(out); system("rm -f \"" out "\""); out = ""}; next}
    /^@@@ END/ {if (out != "") close(out); out = ""; next}
    out != "" {print > out}' "$T/$1.raw"
  grep -q '^@@@ DONE' "$T/$1.raw" || echo "warning: $1 read incomplete" >&2
}

B=$(reader "$NIBI_ROOT")
hpc run nibi "echo $B | base64 -d | bash" > "$T/nibi.raw" 2>&1 || true
B=$(reader "$SOLAR_ROOT")
hpc run solar "srun -n 1 -A compbio-lab -w cs-venus-03 -c 1 --mem=1G -t 0:05:00 -J e4b_collect_setup bash -c 'echo $B | base64 -d | bash'" \
  > "$T/solar.raw" 2>&1 || true
split nibi
split solar

for c in nibi solar; do
  if [ -s "$T/$c/env_versions.txt" ]; then cp "$T/$c/env_versions.txt" "$D/versions_$c.txt"
  else printf 'status\tPENDING\n' > "$D/versions_$c.txt"; fi
done
if [ -s "$T/nibi/setup_download_rate.tsv" ]; then cp "$T/nibi/setup_download_rate.tsv" "$D/download_rate_nibi.tsv"
else printf 'cluster\tfile\thost\tstreams\tbytes\tseconds\tMBps\thttp_codes\nnibi\tPENDING\t\t\t\t\t\t\n' > "$D/download_rate_nibi.tsv"; fi

"$PY" - "$T" "$D" <<'EOF'
import csv, json, sys
T, D = sys.argv[1], sys.argv[2]
def kv(path):
    try:
        return dict(l.rstrip("\n").split("\t", 1) for l in open(path) if "\t" in l)
    except FileNotFoundError:
        return {}
v = {c: kv(f"{T}/{c}/env_versions.txt") for c in ("nibi", "solar")}
items = ["runtime", "runtime_version", "image_ref", "n_task_scripts", "image_macs2", "image_samtools",
         "image_bedtools"]
items += sorted(k for k in set(v["nibi"]) | set(v["solar"]) if k.startswith(("env_macs.", "env_counts.")))
items += ["chrsz_md5", "umap_k36_sha256", "umap_k50_sha256"]
with open(f"{D}/runtime.tsv", "w") as f:
    f.write("item\tnibi\tsolar\n")
    for k in items:
        f.write(f"{k}\t{v['nibi'].get(k, 'PENDING')}\t{v['solar'].get(k, 'PENDING')}\n")
h = {c: kv(f"{T}/{c}/env_task_script_hashes.tsv") for c in ("nibi", "solar")}
with open(f"{D}/task_script_hashes.tsv", "w") as f:
    f.write("script\tnibi_sha256\tsolar_sha256\n")
    for s in sorted(set(h["nibi"]) | set(h["solar"])) or ["PENDING"]:
        f.write(f"{s}\t{h['nibi'].get(s, 'PENDING')}\t{h['solar'].get(s, 'PENDING')}\n")
for c in ("nibi", "solar"):
    p = f"configs/epi4d/{c}.json"
    cfg = json.load(open(p))
    for k in ("runtime", "runtime_version", "sif_sha256"):
        if k in v[c]:
            cfg[k] = v[c][k]
    with open(p, "w") as f:
        json.dump(cfg, f, indent=2)
        f.write("\n")
rt = {c: (v[c].get("runtime"), v[c].get("runtime_version")) for c in ("nibi", "solar")}
if None not in rt["nibi"] + rt["solar"] and rt["nibi"] != rt["solar"]:
    s = open(f"{D}/SETUP.md").read()
    if "\nruntime difference:" not in s:
        net = {c: kv(f"{T}/{c}/setup_probe_net.txt") for c in ("nibi", "solar")}
        offer = "; ".join(f"{c} offers apptainer = {net[c].get('apptainer --version', '?')}, "
                          f"singularity = {net[c].get('singularity --version', '?')}"
                          f"{', modules ' + net[c]['module avail'] if net[c].get('module avail') else ''}"
                          for c in ("nibi", "solar"))
        with open(f"{D}/SETUP.md", "a") as f:
            f.write(f"\nruntime difference: nibi {' '.join(rt['nibi'])}, solar {' '.join(rt['solar'])}; "
                    f"reason: no runtime version is offered on both compute nodes ({offer}). "
                    "The smoke check nibi_equals_solar decides whether the difference matters.\n")
print("collect_setup: wrote", D)
EOF
awk -F'\t' 'NR>1 && $2!=$3' "$D/runtime.tsv" | sed 's/^/runtime differs: /'
awk -F'\t' 'NR>1 && $2!=$3' "$D/task_script_hashes.tsv" | sed 's/^/task script differs: /'
