#!/usr/bin/env bash
# Stage B extraction (resumable, checkpointed per tissue/outcome).
# Phase 1: stream each CKM-tissue edQTL allpairs once, keep rows for that tissue's HIT editing sites.
# Phase 2: collect union cis rsIDs, extract each outcome GWAS to those rsIDs (full cis windows).
set -u
cd "$(dirname "$0")/.."
SB=results/stageB
LOG=logs/stageB_extract.log
: > "$LOG"
say(){ echo "[$(date +%H:%M:%S)] $*" | tee -a "$LOG"; }
BASE="https://storage.googleapis.com/adult-gtex/bulk-qtl/v8/editing-qtl/all_associations"

TISSUES="Adipose-Subcutaneous Artery-Tibial Whole-Blood Liver Pancreas Adipose-Visceral-Omentum Artery-Aorta Heart-Atrial-Appendage Heart-Left-Ventricle Artery-Coronary Kidney-Cortex"

say "PHASE 1: edQTL cis extraction"
for t in $TISSUES; do
  out="$SB/edqtl_cis_${t}.tsv"
  sites="$SB/hitsites_${t}.txt"
  [ ! -f "$sites" ] && { say "  $t: no hitsites, skip"; continue; }
  if [ -s "$out" ]; then say "  $t: cached ($(wc -l < "$out") rows), skip"; continue; fi
  say "  $t: streaming allpairs -> filter $(wc -l < "$sites") hit sites"
  curl -sL "$BASE/${t}.nominal.allpairs.txt.gz" 2>>"$LOG" | zcat 2>/dev/null | \
    awk -F'\t' -v OFS='\t' -v SF="$sites" 'BEGIN{while((getline s < SF)>0) keep[s]=1}
      NR==1{print "editing_site","rsid","tss_distance","maf","pval","slope","slope_se"; next}
      ($1 in keep){print $1,$2,$3,$6,$7,$8,$9}' > "$out"
  say "     -> $(wc -l < "$out") rows"
done

say "PHASE 2: union cis rsIDs"
cat $SB/edqtl_cis_*.tsv 2>/dev/null | awk -F'\t' 'NR>1 && $2 ~ /^rs/{print $2}' | sort -u > "$SB/cis_rsids.txt"
say "  union cis rsIDs: $(wc -l < "$SB/cis_rsids.txt")"

# outcome file | rsid_col | beta_col | se_col | eaf_col
P6="${EDQTL_EXTERNAL:-.}/paper 6/analysis/data/outcomes"
WLO="${EDQTL_EXTERNAL:-.}/weight-loss.omics/data/eqtl"
extract_outcome(){ # name file rsidcol betacol secol eafcol
  local name="$1" f="$2" rc="$3" bc="$4" sc="$5" ec="$6"
  local out="$SB/outcome_${name}.tsv"
  if [ -s "$out" ]; then say "  $name: cached, skip"; return; fi
  say "  $name: extracting cis rsIDs"
  zcat "$f" 2>/dev/null | awk -F'\t' -v OFS='\t' -v RS_F="$SB/cis_rsids.txt" -v rc="$rc" -v bc="$bc" -v sc="$sc" -v ec="$ec" \
    'BEGIN{while((getline r < RS_F)>0) k[r]=1}
     FNR==1{print "rsid","beta","se","eaf"; next}
     ($rc in k){print $rc,$bc,$sc,$ec}' > "$out"
  say "     -> $(($(wc -l < "$out")-1)) rows"
}
say "PHASE 2b: outcome extraction"
extract_outcome HF     "$P6/HF_GCST90728695.tsv.gz"     9 5 6 7
extract_outcome Stroke "$P6/Stroke_GCST90104539.h.tsv.gz" 15 5 6 7
extract_outcome NAFLD  "$P6/NAFLD_GCST90091033.h.tsv.gz"  2 19 20 18
extract_outcome AF     "$WLO/AF.h.tsv.gz"                 2 7 21 11
# CKDGen (space-delim): handle separately
for name in eGFR CKD; do
  out="$SB/outcome_${name}.tsv"; f="$P6/${name}_GCST00${name/eGFR/8059}.txt.gz"
  [ "$name" = eGFR ] && f="$P6/eGFR_GCST008059.txt.gz" || f="$P6/CKD_GCST008065.txt.gz"
  if [ -s "$out" ]; then say "  $name: cached, skip"; continue; fi
  say "  $name (CKDGen space-delim): extracting"
  zcat "$f" 2>/dev/null | awk -v OFS='\t' -v RS_F="$SB/cis_rsids.txt" \
    'BEGIN{while((getline r < RS_F)>0) k[r]=1}
     FNR==1{print "rsid","beta","se","eaf"; next}
     ($3 in k){print $3,$7,$8,$6}' > "$out"
  say "     -> $(($(wc -l < "$out")-1)) rows"
done
say "DONE. edqtl_cis + outcome extracts in $SB/"
