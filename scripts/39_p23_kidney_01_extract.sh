#!/usr/bin/env bash
# P2.3 (kidney evidence for the 4 core loci) - step 01: region extraction by streaming (v2, post-crash).
# Streams large read-only inputs ONCE each and keeps rows near the 4 core editing sites (GRCh38):
#   CELA2B chr1_15490612, ALDOA chr16_30068553, DNASE1 chr16_3678761, RABGEF1 chr7_66740097
#   (1) eQTL Catalogue QTD000261 (GTEx v8 kidney cortex, ge, GRCh38): position within +/-1.5 Mb of a site.
#   (2) CKDGen eGFR (GCST008059) and Wuttke BUN (EA): build NOT assumed here; a +/-3 Mb window around the
#       GRCh38 site coordinate (covers the GRCh37 position too; build is determined in step 00).
#   (3) GTEx v8 edQTL allpairs (rsID-keyed) for the record tissues + Kidney-Cortex: rows of the 4 sites.
#       The source MD5 is computed in the same run and compared with the GCS object md5Hash.
#   (4) GTEx v8 WGS lookup table (shared download): MD5 vs GCS object; rows within +/-3 Mb of a site.
# Integrity: every stream runs under pipefail (gzip CRC/length error -> step fails). Each output gets a
# marker <out>.ok holding source bytes/MD5 and the OUTPUT's own md5 + line count; on re-run a step is
# skipped only if the marker parses and the output md5 still matches (a crash zero-filled two markers
# of the first run - they are quarantined in results/phase2/p23_kidney/_crashed_run_2026-10-14/).
# Run:  bash scripts/39_p23_kidney_01_extract.sh   (resumable; log: logs/phase2_p23_kidney_01_extract.log)
set -euo pipefail
export LC_ALL=C
ROOT="${EDQTL_ROOT:-.}"
OUT="$ROOT/results/phase2/p23_kidney/extract"
LOG="$ROOT/logs/phase2_p23_kidney_01_extract.log"
mkdir -p "$OUT"
log(){ echo "[$(date +%H:%M:%S)] $*" | tee -a "$LOG"; }
log "=== run start (v2) ==="

EQ="${EDQTL_EXTERNAL:-.}/paper 6/analysis/data/eqtl/QTD000261.all.tsv.gz"
EQ_REMOTE_BYTES=2567217208   # Content-Length, ftp.ebi.ac.uk .../QTS000015/QTD000261/QTD000261.all.tsv.gz (HEAD 2026-10-14)
EGFR="${EDQTL_EXTERNAL:-.}/paper 6/analysis/data/outcomes/eGFR_GCST008059.txt.gz"
BUN="$ROOT/data/gwas/BUN_EA_Wuttke2019.txt.gz"
AP="$ROOT/data/gtex_allpairs"
LK="$ROOT/data/phase2_downloads/gtex_v8_lookup/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_838Indiv_Analysis_Freeze.lookup_table.txt.gz"
LK_SIZE=821916072; LK_MD5_B64="4gP9vQ2upX9CxgIKP2Lnwg=="   # GCS adult-gtex/references/v8/reference-tables/..., generation 1702050766313730

b64hex(){ python -I -c "import base64,sys;print(base64.b64decode(sys.argv[1]).hex())" "$1"; }
ok_valid(){ # $1=output file: marker exists, has out_md5=..., and the output still hashes to it
  local f=$1 m=$1.ok
  [ -f "$m" ] && [ -f "$f" ] || return 1
  local want; want=$(sed -n 's/.*out_md5=\([0-9a-f]\{32\}\).*/\1/p' "$m")
  [ -n "$want" ] || return 1
  [ "$(md5sum "$f" | cut -d' ' -f1)" = "$want" ]
}
finish(){ # $1=output (from .tmp)  $2=marker text
  local f=$1
  mv "$f.tmp" "$f"
  local om; om=$(md5sum "$f" | cut -d' ' -f1)
  echo "$2 out_lines=$(wc -l < "$f") out_md5=$om" > "$f.ok.tmp"; sync; mv "$f.ok.tmp" "$f.ok"
  log "$(basename "$f") OK: $(cat "$f.ok")"
}

# ---------- (1) eQTL Catalogue kidney cortex ----------
eq_step(){
  local F="$OUT/QTD000261_regions.tsv"
  if ok_valid "$F"; then log "skip QTD000261 (verified marker)"; return; fi
  local sz; sz=$(stat -c %s "$EQ"); log "QTD000261 local bytes=$sz remote=$EQ_REMOTE_BYTES"
  [ "$sz" = "$EQ_REMOTE_BYTES" ] || { log "FAIL QTD000261 size mismatch"; return 1; }
  zcat "$EQ" | awk -F'\t' -v OFS='\t' '
    NR==1 {print; next}
    ($2=="1"  && $3>=13990612 && $3<=16990612) ||
    ($2=="16" && $3>=28568553 && $3<=31568553) ||
    ($2=="16" && $3>=2178761  && $3<=5178761)  ||
    ($2=="7"  && $3>=65240097 && $3<=68240097) {print}' > "$F.tmp"
  finish "$F" "src_bytes=$sz remote_bytes=$EQ_REMOTE_BYTES zcat_pipefail=0"
}

# ---------- (2) GWAS: +/-3 Mb around the GRCh38 coordinate on the site chromosomes ----------
gw_step(){ # name file
  local name=$1 src=$2 F="$OUT/gwas_${1}_regions.tsv"
  if ok_valid "$F"; then log "skip gwas $name (verified marker)"; return; fi
  local sz; sz=$(stat -c %s "$src"); log "streaming gwas $name ($sz bytes)"
  zcat "$src" | awk -v OFS='\t' '
    NR==1 {$1=$1; print; next}
    ($1=="1"  && $2>=12490612 && $2<=18490612) ||
    ($1=="16" && $2>=27068553 && $2<=33068553) ||
    ($1=="16" && $2>=1        && $2<=6678761)  ||
    ($1=="7"  && $2>=63740097 && $2<=69740097) {$1=$1; print}' > "$F.tmp"
  finish "$F" "src_bytes=$sz zcat_pipefail=0"
}

# ---------- (3) GTEx edQTL allpairs rows for the 4 core sites ----------
ap_step(){ # tissue
  local T=$1 F="$OUT/allpairs_${1}_coresites.tsv"
  if ok_valid "$F"; then log "skip allpairs $T (verified marker)"; return; fi
  local src="$AP/$T/$T.nominal.allpairs.txt.gz" sz ref refmd5
  sz=$(stat -c %s "$src")
  ref=$(python -I -c "import json,sys;print(json.load(open(sys.argv[1]))['size'])" "$AP/$T/object_metadata.json")
  refmd5=$(b64hex "$(python -I -c "import json,sys;print(json.load(open(sys.argv[1]))['md5Hash'])" "$AP/$T/object_metadata.json")")
  if [ "$sz" != "$ref" ]; then log "allpairs $T size $sz != bucket $ref - NOT USED"; return 1; fi
  log "streaming allpairs $T ($sz bytes = bucket size); md5 in parallel"
  md5sum "$src" | cut -d' ' -f1 > "$OUT/allpairs_${T}.src_md5" &
  local mpid=$!
  local hdr; hdr=$(zcat "$src" 2>/dev/null | head -1 || true)
  [ "$hdr" = $'gene_id\tvariant_id\ttss_distance\tma_samples\tma_count\tmaf\tpval_nominal\tslope\tslope_se' ] || { log "FAIL allpairs $T header: $hdr"; return 1; }
  { echo "$hdr"; zcat "$src" | (grep -E $'^(chr1_15490612|chr16_30068553|chr16_3678761|chr7_66740097)\t'; s=$?; [ $s -le 1 ]); } > "$F.tmp"
  wait $mpid
  local got; got=$(cat "$OUT/allpairs_${T}.src_md5")
  if [ "$got" != "$refmd5" ]; then log "FAIL allpairs $T md5 $got != bucket $refmd5"; rm -f "$F.tmp"; return 1; fi
  finish "$F" "src_bytes=$sz bucket_bytes=$ref src_md5=$got bucket_md5=$refmd5 zcat_pipefail=0"
}

# ---------- (4) GTEx v8 lookup table (shared download; read-only) ----------
lk_step(){
  local F="$OUT/gtex_lookup_regions.tsv"
  if ok_valid "$F"; then log "skip lookup (verified marker)"; return; fi
  local sz; sz=$(stat -c %s "$LK"); local want; want=$(b64hex "$LK_MD5_B64")
  [ "$sz" = "$LK_SIZE" ] || { log "FAIL lookup size $sz != $LK_SIZE"; return 1; }
  md5sum "$LK" | cut -d' ' -f1 > "$OUT/gtex_lookup.src_md5" &
  local mpid=$!
  zcat "$LK" | awk -F'\t' -v OFS='\t' '
    NR==1 {print; next}
    ($2=="chr1"  && $3>=12490612 && $3<=18490612) ||
    ($2=="chr16" && $3>=27068553 && $3<=33068553) ||
    ($2=="chr16" && $3>=1        && $3<=6678761)  ||
    ($2=="chr7"  && $3>=63740097 && $3<=69740097) {print}' > "$F.tmp"
  wait $mpid
  local got; got=$(cat "$OUT/gtex_lookup.src_md5")
  [ "$got" = "$want" ] || { log "FAIL lookup md5 $got != $want"; rm -f "$F.tmp"; return 1; }
  finish "$F" "src_bytes=$sz gcs_bytes=$LK_SIZE src_md5=$got gcs_md5=$want zcat_pipefail=0"
}

STEP=${1:-all}
case "$STEP" in
  eq) eq_step ;;
  gwas) gw_step eGFR "$EGFR"; gw_step BUN "$BUN" ;;
  lookup) lk_step ;;
  allpairs) for T in Pancreas Artery-Tibial Adipose-Subcutaneous Kidney-Cortex; do ap_step "$T" & done; wait ;;
  ap_one) ap_step "$2" ;;
  all) eq_step; gw_step eGFR "$EGFR"; gw_step BUN "$BUN"; lk_step
       for T in Pancreas Artery-Tibial Adipose-Subcutaneous Kidney-Cortex; do ap_step "$T"; done ;;
esac
log "=== step $STEP finished ==="
