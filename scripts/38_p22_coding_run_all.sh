#!/usr/bin/env bash
# P2.2 coding / neighbor-gene screen of the four kidney-core loci - run every step in order (resumable: Ensembl/UCSC/NCBI responses are cached
# with a manifest (bytes + sha256) and re-verified before reuse; plink output per chromosome is reused if present).
# Usage: bash scripts/38_p22_coding_run_all.sh      (from the edQTL_CKM project root)
set -euo pipefail
cd "$(dirname "$0")/.."
LOG=logs/phase2_p22_coding_run_all.log
# 13_findings writes FINDINGS.md from the output tables; 11_gate is LAST because it checks FINDINGS.md against the tables (G14).
# 02_ld_plink's cache is keyed on the exact lead list (a chromosome that gains a lead is re-run).
for s in 01_variant_set 00_lead_consistency 02_ld_plink 02b_verify_ld_panel 02c_ld_completeness 03_ensembl_fetch 04_annotate 05_vep_region_check \
         06_ensembl_ld 07_classify 07b_borderline_em_r2 08_ucsc_refseq_check 09_lead_identity 10_site_adjacent 12_summary_stats 13_findings 11_gate; do
  echo "[$(date +%H:%M:%S)] START $s" | tee -a "$LOG"
  python -I -u "scripts/38_p22_coding_${s}.py" >> "$LOG" 2>&1
  echo "[$(date +%H:%M:%S)] OK    $s" | tee -a "$LOG"
done
echo "[$(date +%H:%M:%S)] ALL STEPS DONE" | tee -a "$LOG"
