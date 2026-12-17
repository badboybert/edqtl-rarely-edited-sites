#!/usr/bin/env bash
# P2.3 step 01b (fix round 1) - full per-gene cis windows from eQTL Catalogue QTD000261 (GTEx v8 kidney
# cortex, ge, GRCh38) for every gene of results/phase2/p23_kidney/gene_set.tsv with tested_in_QTD000261=True.
# Why: step 01 kept QTD000261 rows within +/-1.5 Mb of the editing SITE, which truncates the cis window
# (gene TSS +/-1 Mb) of genes whose TSS is > 0.5 Mb from the site (verifier minor defect). Here rows are
# kept by molecular_trait_id only, so each gene's complete cis window as published is retained.
# Integrity: source size asserted == server Content-Length (same constant as step 01); stream under pipefail
# (gzip CRC/length error -> fail); output written to .tmp, then renamed, then a marker <out>.ok with the
# output md5 + line count. Re-run skips only if the marker parses and the output md5 still matches.
# Run: bash scripts/39_p23_kidney_01b_extract_genewindows.sh   (log: logs/phase2_p23_kidney_01b_extract.log)
set -euo pipefail
export LC_ALL=C
ROOT="${EDQTL_ROOT:-.}"
OUT="$ROOT/results/phase2/p23_kidney/extract"
LOG="$ROOT/logs/phase2_p23_kidney_01b_extract.log"
EQ="${EDQTL_EXTERNAL:-.}/paper 6/analysis/data/eqtl/QTD000261.all.tsv.gz"
EQ_REMOTE_BYTES=2567217208   # Content-Length recorded in step 01 (ftp.ebi.ac.uk .../QTS000015/QTD000261/QTD000261.all.tsv.gz)
F="$OUT/QTD000261_genewindows.tsv"
GL="$OUT/QTD000261_genewindows.genes.txt"
log(){ echo "[$(date +%H:%M:%S)] $*" | tee -a "$LOG"; }
ok_valid(){ local f=$1 m=$1.ok; [ -f "$m" ] && [ -f "$f" ] || return 1
  local want; want=$(sed -n 's/.*out_md5=\([0-9a-f]\{32\}\).*/\1/p' "$m"); [ -n "$want" ] || return 1
  [ "$(md5sum "$f" | cut -d' ' -f1)" = "$want" ]; }
log "=== 01b run start ==="
awk -F'\t' 'NR==1{for(i=1;i<=NF;i++){if($i=="ensg") e=i; if($i=="tested_in_QTD000261") t=i}; next}
            $t=="True"{print $e}' "$ROOT/results/phase2/p23_kidney/gene_set.tsv" | sort -u > "$GL"
log "genes requested: $(wc -l < "$GL")"
if ok_valid "$F"; then log "skip (verified marker): $(cat "$F.ok")"; exit 0; fi
sz=$(stat -c %s "$EQ"); log "QTD000261 local bytes=$sz remote=$EQ_REMOTE_BYTES"
[ "$sz" = "$EQ_REMOTE_BYTES" ] || { log "FAIL size mismatch"; exit 1; }
zcat "$EQ" | awk -F'\t' -v OFS='\t' -v GL="$GL" '
  BEGIN{while((getline g < GL)>0) keep[g]=1}
  NR==1{print; next}
  ($1 in keep){print}
  NR%10000000==0{printf("[stream] %d lines\n", NR) > "/dev/stderr"; fflush("/dev/stderr")}
  END{print NR > SRCN}' SRCN="$F.srclines" > "$F.tmp" 2>>"$LOG"
mv "$F.tmp" "$F"
om=$(md5sum "$F" | cut -d' ' -f1)
echo "src_bytes=$sz remote_bytes=$EQ_REMOTE_BYTES zcat_pipefail=0 src_lines_streamed=$(cat "$F.srclines") genes_requested=$(wc -l < "$GL") genes_found=$(awk -F'\t' 'NR>1{print $1}' "$F" | sort -u | wc -l) out_lines=$(wc -l < "$F") out_md5=$om" > "$F.ok.tmp"
sync; mv "$F.ok.tmp" "$F.ok"
log "QTD000261_genewindows.tsv OK: $(cat "$F.ok")"
