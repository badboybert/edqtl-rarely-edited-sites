#!/usr/bin/env bash
# P2.1 — resumable, generation-pinned download of GTEx v8 edQTL nominal.allpairs files.
# Each file lands in its own directory (untrusted-data hygiene). Integrity (size + MD5 vs GCS
# object metadata) is asserted by 37b_allpairs_integrity.py, not here.
# Usage: scripts/37a_allpairs_download.sh <Tissue> [<Tissue> ...]
set -u
cd "$(dirname "$0")/.."
B=adult-gtex; PFX=bulk-qtl/v8/editing-qtl/all_associations
LOG=logs/p21_download.log
for t in "$@"; do
  obj="$PFX/$t.nominal.allpairs.txt.gz"
  enc=$(python -c "import urllib.parse,sys;print(urllib.parse.quote(sys.argv[1],safe=''))" "$obj")
  d="data/gtex_allpairs/$t"; mkdir -p "$d"
  meta="$d/object_metadata.json"
  [ -s "$meta" ] || curl -sS --fail "https://storage.googleapis.com/storage/v1/b/$B/o/$enc?fields=name,size,md5Hash,crc32c,generation,updated" -o "$meta"
  gen=$(python -c "import json,sys;print(json.load(open(sys.argv[1]))['generation'])" "$meta")
  size=$(python -c "import json,sys;print(json.load(open(sys.argv[1]))['size'])" "$meta")
  f="$d/$t.nominal.allpairs.txt.gz"
  have=$( [ -f "$f" ] && stat -c %s "$f" || echo 0 )
  if [ "$have" = "$size" ]; then echo "[$(date +%T)] $t complete ($size B), skip" | tee -a "$LOG"; continue; fi
  echo "[$(date +%T)] $t start gen=$gen have=$have/$size" | tee -a "$LOG"
  for i in 1 2 3 4 5 6; do
    curl -sS --fail -C - --retry 5 --retry-delay 10 -o "$f" "https://storage.googleapis.com/$B/$obj?generation=$gen" 2>>"$LOG"
    have=$(stat -c %s "$f"); [ "$have" = "$size" ] && break
    echo "[$(date +%T)] $t attempt $i ended at $have/$size, resuming" | tee -a "$LOG"; sleep 15
  done
  echo "[$(date +%T)] $t done bytes=$(stat -c %s "$f") expected=$size" | tee -a "$LOG"
done
