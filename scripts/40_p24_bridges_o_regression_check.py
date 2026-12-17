#!/usr/bin/env python
"""
40_p24_bridges_o_regression_check.py  (P2.4 fix round 1: did the re-run change any pre-fix number?)

Fix round 1 re-ran c2, d and f with added columns/rows and relabels. This script asserts that every value present
before the fix is unchanged after it: for each pre-fix table (copied, unmodified, to _pre_fix_round1/ before any
re-run) it compares every pre-fix column that still exists (renamed columns mapped explicitly) on the pre-fix rows.
Text columns whose wording was deliberately changed (rule/estimator/label/warnings) are reported, not asserted.
Output: results/phase2/p24_bridges/fix_round1_regression_check.tsv
Run: python -I scripts/40_p24_bridges_o_regression_check.py
"""
import os
import numpy as np, pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
P = os.path.join(ROOT, "results", "phase2", "p24_bridges"); OLD = os.path.join(P, "_pre_fix_round1")
RENAME = {"mr_instrument_rsid": "coloc_site_instrument_rsid", "mr_instrument_variant": "coloc_site_instrument_variant",
          "mr_instrument_equals_official_lead": "coloc_site_instrument_equals_official_lead"}
WORDING = {"rule", "estimator", "label", "warnings", "resolved", "reason_if_not", "ld_caveat"}
FILES = ["source_bridge.tsv", "source_bridge_variants.tsv", "source_bridge_lead_ld.tsv", "calib_factors.tsv", "build_check.tsv",
         "positive_control_coloc.tsv", "bun_coloc.tsv", "calib_sensitivity.tsv", "susie_diagnostics.tsv", "susie_coloc.tsv",
         "susie_status.tsv", "susie_positive_control_cached.tsv", "extra_ld.tsv", "gwas_precision_check.tsv",
         "susie/CELA2B_credible_sets.tsv", "susie/ALDOA_credible_sets.tsv", "susie/DNASE1_credible_sets.tsv", "susie/RABGEF1_credible_sets.tsv"]
rows = []
for f in FILES:
    a = pd.read_csv(os.path.join(OLD, f), sep="\t").rename(columns=RENAME)
    b = pd.read_csv(os.path.join(P, f), sep="\t")
    if f == "calib_sensitivity.tsv":        # pre-fix rows = coloc.abf at the median c
        b = b[(b.method == "coloc.abf") & (b.c_choice == "median")]
    if f == "susie_diagnostics.tsv":
        b = b[b.get("set", "common") == "common"] if "set" in b else b
    b = b.reset_index(drop=True)
    gone = [c for c in a.columns if c not in b.columns and c not in WORDING]
    relabelled = [c for c in a.columns if c not in b.columns and c in WORDING]   # e.g. 'resolved' -> cs_level_result/state
    same_rows = len(a) == len(b)
    diff_cols, wording_cols = [], []
    for c in a.columns:
        if c in gone or c in relabelled or not same_rows:
            continue
        x, y = a[c], b[c]
        if pd.api.types.is_numeric_dtype(x) and pd.api.types.is_numeric_dtype(y):
            ok = np.allclose(x.astype(float), y.astype(float), rtol=0, atol=0, equal_nan=True)
        else:
            ok = x.fillna("").astype(str).equals(y.fillna("").astype(str))
        if not ok:
            (wording_cols if c in WORDING else diff_cols).append(c)
    rows.append(dict(file=f, pre_fix_rows=len(a), post_fix_rows_compared=len(b), rows_match=same_rows,
                     pre_fix_columns=len(a.columns), columns_removed=";".join(gone),
                     value_columns_changed=";".join(diff_cols), wording_columns_changed=";".join(wording_cols),
                     columns_relabelled_by_design=";".join(relabelled),
                     unchanged=(same_rows and not gone and not diff_cols)))
O = pd.DataFrame(rows)
O.to_csv(os.path.join(P, "fix_round1_regression_check.tsv"), sep="\t", index=False)
print(O.to_string())
