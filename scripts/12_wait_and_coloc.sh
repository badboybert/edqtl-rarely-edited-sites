#!/usr/bin/env bash
cd "$(dirname "$0")/.."
LOG=logs/stageB_extract.log
# wait up to 100 min for the extractor's DONE sentinel; liveness = log mtime
for i in $(seq 1 200); do
  grep -q "] DONE\." "$LOG" 2>/dev/null && { echo "extraction DONE at iter $i"; break; }
  sleep 30
done
if ! grep -q "] DONE\." "$LOG"; then echo "TIMEOUT waiting for extraction"; exit 1; fi
echo "=== extract inventory ==="; ls -la results/stageB/edqtl_cis_*.tsv results/stageB/outcome_*.tsv | awk '{print $5,$9}'
echo "=== running graded coloc ==="
Rscript scripts/11_coloc_stageB.R 2>&1 | grep -vE "^(Note|Warning|package|If|Using|Coloc|Please)" 
echo "=== COLOC_STAGEB_COMPLETE ==="
