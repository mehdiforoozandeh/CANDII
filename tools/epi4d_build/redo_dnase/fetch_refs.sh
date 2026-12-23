#!/bin/bash
# DNase-seq pipeline v3.0.0 GRCh38 references, from ENCODE reference sets ENCSR083JOX (ENCODE4 DNase uniform pipeline).
UA="epi4d-build/0.1 (research script)"
cd /scratch/mforooz/epi4d_build/encode_redo/dnase/ref
while read acc ext md5; do
  f=$acc.$ext
  for t in 1 2 3; do
    [ -s $f ] && echo "$md5  $f" | md5sum -c --status - && break
    curl -sSL -A "$UA" -o $f "https://www.encodeproject.org/files/$acc/@@download/$f"
  done
  echo "$md5  $f" | md5sum -c - 
done <<LIST
ENCFF405EUN tar.gz 4162d405fe9897af1fcdccef0d6626d1
ENCFF180EJG tar.gz 141f59a0f2d4fa3037caa8f5bce3b370
ENCFF304SVB tar.gz 9732a40cde1e89e7c621c3bb936faf91
ENCFF162AKB tar.gz 58e25bcf87320824789aacb6dd2f8277
ENCFF499QKB tar.gz 6c4ee6c10d21e049d5391f1c2fbdbfbf
ENCFF884HOA tar.gz b51b024f1d0091b7c160bcfc85d17c94
ENCFF762MJQ txt.gz 21dd8c5316e69937fc88141269865f29
ENCFF119KWQ txt.gz 3cc463a5bf73637abf4a8d3869fa923f
LIST
echo REFS_DONE
