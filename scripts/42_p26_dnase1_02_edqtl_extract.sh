#!/usr/bin/env bash
# P2.6 step 2: edQTL data for editing site chr16_3678761 (GRCh38).
#  (a) official .edsite row (one lead per tested site) in every GTEx tissue -> edsite_rows.tsv (+ tissue col; header kept)
#  (b) official .signif_variant_site_pairs rows for the site in every tissue -> signif_pairs.tsv
#  (c) nominal allpairs rows for the site in each of the 11 CKM tissues on disk -> edqtl_allpairs/<Tissue>.tsv
#      Rows for one site are written contiguously by GTEx; the scan exits early once the site block ends.
#      Completeness is asserted downstream: rows in the block must equal the .edsite num_var for that tissue.
#  Resumable: (c) writes <Tissue>.tsv.part and renames to <Tissue>.tsv on success; finished tissues are skipped.
#  Progress -> logs/phase2_p26_dnase1_edqtl_extract.log
# Usage: bash scripts/42_p26_dnase1_02_edqtl_extract.sh
set -u
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
SITE=chr16_3678761
EX="$ROOT/data/edqtl/extracted"; AP="$ROOT/data/gtex_allpairs"
O="$ROOT/results/phase2/p26_dnase1"; mkdir -p "$O/edqtl_allpairs"
LOG="$ROOT/logs/phase2_p26_dnase1_edqtl_extract.log"
log () { echo "[$(date '+%F %T')] $*" | tee -a "$LOG"; }

# (a)+(b): small files, always recomputed
if [ ! -s "$O/edsite_rows.tsv" ] || [ ! -s "$O/signif_pairs.tsv" ]; then
  rm -f "$O/edsite_rows.tsv.part" "$O/signif_pairs.tsv.part"
  n=0
  for f in "$EX"/*.edsite.txt.gz; do
    t=$(basename "$f" .edsite.txt.gz)
    gzip -dc "$f" | awk -F'\t' -v OFS='\t' -v s="$SITE" -v t="$t" -v hdr="$([ $n = 0 ] && echo 1 || echo 0)" \
      'NR==1{ if(hdr==1) print "tissue",$0; next} $1==s{print t,$0}' >> "$O/edsite_rows.tsv.part"
    g="$EX/$t.signif_variant_site_pairs.txt.gz"
    gzip -dc "$g" | awk -F'\t' -v OFS='\t' -v s="$SITE" -v t="$t" -v hdr="$([ $n = 0 ] && echo 1 || echo 0)" \
      'NR==1{ for(i=1;i<=NF;i++) if($i=="gene_id") c=i; if(hdr==1) print "tissue",$0; next} $c==s{print t,$0}' >> "$O/signif_pairs.tsv.part"
    n=$((n+1))
  done
  mv "$O/edsite_rows.tsv.part" "$O/edsite_rows.tsv"; mv "$O/signif_pairs.tsv.part" "$O/signif_pairs.tsv"
  log "edsite/signif scan: $n tissue files; site rows: edsite=$(($(wc -l < "$O/edsite_rows.tsv")-1)) signif=$(($(wc -l < "$O/signif_pairs.tsv")-1))"
fi

# (c) allpairs, 11 CKM tissues
for d in "$AP"/*/; do
  t=$(basename "$d"); f="$d/$t.nominal.allpairs.txt.gz"; out="$O/edqtl_allpairs/$t.tsv"
  [ -s "$out" ] && { log "$t already done ($(($(wc -l < "$out")-1)) rows) - skip"; continue; }
  meta=$(python -I -c "import json,sys;print(json.load(open(sys.argv[1]))['size'])" "$d/object_metadata.json")
  have=$(stat -c %s "$f")
  if [ "$have" != "$meta" ]; then log "$t allpairs INCOMPLETE ($have/$meta) - not used"; continue; fi
  log "$t scan start (file bytes=$have == object size)"
  gzip -dc "$f" | awk -F'\t' -v OFS='\t' -v s="$SITE" -v t="$t" '
      NR==1{print; next}
      $1==s{print; inb=1; n++; next}
      inb==1{exit}
      NR%50000000==0{printf("[%s] %s scanned %d rows (at %s)\n", strftime("%T"), t, NR, $1) > "/dev/stderr"}
      END{printf("%s rows_for_site=%d last_row_seen=%d\n", t, n, NR) > "/dev/stderr"}' > "$out.part" 2>>"$LOG"
  mv "$out.part" "$out"
  log "$t done: $(($(wc -l < "$out")-1)) rows for $SITE"
done
log "ALL DONE"
