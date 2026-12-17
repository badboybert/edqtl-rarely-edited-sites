#!/usr/bin/env bash
# After 37c finishes: re-run the tissues scanned with an earlier 37b revision (Pancreas, Adipose-Subcutaneous)
# and Kidney-Cortex (failed on empty edsite slope fields) so all 11 JSONs come from the final 37b.
cd "$(dirname "$0")/.."
until grep -q "ALL SCANS FINISHED" logs/p21_scan_all.log; do sleep 20; done
rm -f results/phase2/p21/Pancreas_integrity.json results/phase2/p21/Adipose-Subcutaneous_integrity.json
for t in Pancreas Adipose-Subcutaneous Kidney-Cortex; do
  python -I -u scripts/37b_allpairs_integrity.py "$t" >> logs/p21_scan_all.log 2>&1 || echo "[FAIL] $t exit $?" >> logs/p21_scan_all.log
done
echo "RESCAN FINISHED" >> logs/p21_scan_all.log
