#!/usr/bin/env bash
# Run 37b on each tissue once its download is complete (resumable: 37b skips checkpointed tissues).
cd "$(dirname "$0")/.."
for t in Pancreas Adipose-Subcutaneous Kidney-Cortex Whole-Blood Liver Heart-Left-Ventricle Heart-Atrial-Appendage Artery-Coronary Artery-Tibial Artery-Aorta Adipose-Visceral-Omentum; do
  until grep -q "$t done\|$t complete" logs/p21_download.log; do sleep 20; done
  python -I -u scripts/37b_allpairs_integrity.py "$t" >> logs/p21_scan_all.log 2>&1 || echo "[FAIL] $t exit $?" >> logs/p21_scan_all.log
done
echo "ALL SCANS FINISHED" >> logs/p21_scan_all.log
