#!/usr/bin/env python
"""Author: Bertrand Chin-Ming Tan
A6 pilot step 4: three-state calls (PRESPEC.txt), pairs.tsv, count tables (work/tables.txt, tables.json).
Usage: python -X utf8 -I 04_report.py
Counts only; no model. Reads work/coloc_runs.tsv (step 3), work/units.tsv, work/tests.tsv, join audits,
work/gtex_signif_eqtl_hosts_<T>.tsv (step 2).
"""
import json
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
W = os.path.join(HERE, "work")
TIS = ["Whole-Blood", "Pancreas", "Artery-Aorta"]
out = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    out.append(s)


def call3(h, status):
    if status.startswith("NA1") or status.startswith("NA2"):
        return "NOT ASSESSABLE", status
    if any(pd.isna(x) for x in h):
        return "", "not run (no calibration factor)"
    if h[4] >= 0.8:
        return "SHARED", ""
    if h[3] >= 0.8:
        return "DISTINCT", ""
    if h[0] + h[1] + h[2] >= 0.8:
        w = int(np.argmax(h[:3]))
        return "NOT ASSESSABLE", ["NA3 low power: neither trait (H0 largest)", "NA3 low power: edQTL only, no eQTL signal (H1 largest)",
                                  "NA3 low power: eQTL only, no edQTL signal (H2 largest)"][w]
    return "NOT ASSESSABLE", "NA4 ambiguous"


R = pd.read_csv(f"{W}/coloc_runs.tsv", sep="\t")
U = pd.read_csv(f"{W}/units.tsv", sep="\t")
Tt = pd.read_csv(f"{W}/tests.tsv", sep="\t")
assert len(R) == len(U) == 208 and len(Tt) == 234
P = U.merge(R.drop(columns=["host"]), on=["editing_site", "tissue"], validate="one_to_one")
A = pd.concat([pd.read_csv(f"{W}/join_audit_{t}.tsv", sep="\t") for t in TIS])
P = P.merge(A[["editing_site", "tissue", "ed_rows", "ed_after_filters", "ed_not_rsid", "ed_unmapped", "ed_ambiguous_in_lookup", "ed_mapped",
               "eq_after_filters", "ed_mapped_in_eq_span", "eq_in_ed_span", "yield_vs_smaller_in_overlap", "rsid_agree", "maf_abs_diff_median"]],
            on=["editing_site", "tissue"], validate="one_to_one")
for sc in ("rel", "cal"):
    for pr in ("1e5", "1e6"):
        hs = [f"H{i}_{pr}_{sc}" for i in range(5)]
        cr = [call3(list(h), s) for h, s in zip(P[hs].values, P.status)]
        P[f"call_{pr}_{sc}"] = [c[0] for c in cr]
        P[f"reason_{pr}_{sc}"] = [c[1] for c in cr]
        P[f"H012_{pr}_{sc}"] = P[hs[:3]].sum(axis=1, min_count=3)
# lookup calls
P["lookup_r1_linked_eQTL_or_sQTL"] = P.linked_r1.astype(str) == "True"
G = pd.concat([pd.read_csv(f"{W}/gtex_signif_eqtl_hosts_{t}.tsv", sep="\t").assign(tissue=t) for t in TIS])
gp = set(zip(G.tissue, G.variant_id, G.ensg))
eg = set(zip(G.tissue, G.ensg))
P["lookup_lead_is_host_eQTL"] = [(t, v, h) in gp for t, v, h in zip(P.tissue, P.lead, P.host)]
P["host_is_GTEx_eGene_in_tissue"] = [(t, h) in eg for t, h in zip(P.tissue, P.host)]
assert not (P.lookup_lead_is_host_eQTL & ~P.lookup_r1_linked_eQTL_or_sQTL).any(), "eQTL-linked lead not linked at rung 1"
P["lookup_call_r1"] = np.where(P.lookup_r1_linked_eQTL_or_sQTL, "linked (eQTL or sQTL of host)", "editing-specific")
P["lookup_call_r1_3way"] = np.where(P.lookup_lead_is_host_eQTL, "lead is host eQTL", np.where(P.lookup_r1_linked_eQTL_or_sQTL, "lead is host sQTL only", "editing-specific"))
P["support"] = np.where(P.any_SM, "strong/moderate", "other")
P["ed_lead_in_shared_set"] = [isinstance(e, str) for e in P.ed_lead]
first = ["editing_site", "tissue", "host", "gene", "n_tests", "outcomes", "tiers", "any_SM", "lead", "lookup_call_r1", "lookup_call_r1_3way",
         "host_is_GTEx_eGene_in_tissue", "status", "nSNP", "n_eqtl", "call_1e5_rel", "reason_1e5_rel"]
P = P[first + [c for c in P.columns if c not in first]]
with open(f"{HERE}/pairs.tsv", "w", encoding="utf-8", newline="") as fh:
    fh.write("# Author: Bertrand Chin-Ming Tan. A6 pilot, one row per editing site x tissue pair. Read with comment='#'.\n")
    P.to_csv(fh, sep="\t", index=False)

J = {}


def tab(d, r, c, title):
    t = pd.crosstab(d[r], d[c], margins=True, margins_name="total")
    say("\n" + title + "\n" + t.to_string())
    return t


PRI = "call_1e5_rel"
say("UNITS: 234 tests, 208 site x tissue pairs, host gene x tissue pairs:", P[["host", "tissue"]].drop_duplicates().shape[0],
    "| by tissue (pairs):", P.groupby("tissue").size().to_dict(), "| tests:", Tt.groupby("tissue").size().to_dict())
say("\n== PRIMARY (released scale, p12 = 1e-5), site x tissue pairs ==")
vc = P[PRI].value_counts()
n = len(P)
J["pairs"] = n
for k in ("SHARED", "DISTINCT", "NOT ASSESSABLE"):
    J[k] = int(vc.get(k, 0))
    say(f"{k}: {J[k]} of {n} ({100 * J[k] / n:.1f}%)")
ass = J["SHARED"] + J["DISTINCT"]
say(f"assessable: {ass} of {n} ({100 * ass / n:.1f}%); among assessable SHARED {J['SHARED']} ({100 * J['SHARED'] / max(ass, 1):.1f}%), DISTINCT {J['DISTINCT']} ({100 * J['DISTINCT'] / max(ass, 1):.1f}%)")
rs = P[P[PRI] == "NOT ASSESSABLE"].reason_1e5_rel.value_counts()
J["reasons"] = {k: int(v) for k, v in rs.items()}
say("not assessable by reason:\n" + rs.to_string())
tab(P, "tissue", PRI, "by tissue (pairs)")
tab(P[P[PRI] == "NOT ASSESSABLE"], "tissue", "reason_1e5_rel", "not-assessable reasons by tissue (pairs)")
x1 = tab(P, "lookup_call_r1", PRI, "CROSS-TABLE pairs: lookup call at the narrowest scope (rows) x colocalization call (columns)")
x2 = tab(P, "lookup_call_r1_3way", PRI, "CROSS-TABLE pairs: lookup call split by eQTL / sQTL-only (rows) x colocalization call")
x3 = tab(P, "support", PRI, "pairs: outcome support (any test Strong/Moderate at tier_1e5) x colocalization call")
for s in ("strong/moderate", "other"):
    tab(P[P.support == s], "lookup_call_r1", PRI, f"CROSS-TABLE pairs, support = {s}")
    tab(P[P.support == s], "lookup_call_r1_3way", PRI, f"CROSS-TABLE pairs (3-way lookup), support = {s}")
J["x_pairs"] = x1.to_dict()
J["x_pairs_3way"] = x2.to_dict()
J["x_support"] = x3.to_dict()

# test level (each test inherits its pair's calls)
Tt = Tt.merge(P[["editing_site", "tissue", PRI, "reason_1e5_rel", "lookup_call_r1", "lookup_call_r1_3way", "call_1e6_rel", "call_1e5_cal"]], on=["editing_site", "tissue"], validate="many_to_one")
Tt["support"] = np.where(Tt.tier_1e5.isin(["Strong", "Moderate"]), "strong/moderate", "other")
Tt.to_csv(f"{W}/tests_with_calls.tsv", sep="\t", index=False)
say("\n== TEST LEVEL (234 tests; a test takes the call of its site x tissue pair) ==")
t1 = tab(Tt, "lookup_call_r1", PRI, "CROSS-TABLE tests: lookup call x colocalization call")
t2 = tab(Tt, "support", PRI, "tests: registry tier_1e5 Strong/Moderate vs other x colocalization call")
for s in ("strong/moderate", "other"):
    tab(Tt[Tt.support == s], "lookup_call_r1", PRI, f"CROSS-TABLE tests, support = {s}")
tab(Tt, "tier_1e5", PRI, "tests: registry tier_1e5 x colocalization call")
J["x_tests"] = t1.to_dict()
J["x_tests_support"] = t2.to_dict()

say("\n== SECONDARY ==")
for c in ("call_1e6_rel", "call_1e5_cal", "call_1e6_cal"):
    d = P[P[c] != ""]
    say(f"{c}: n={len(d)}", d[c].value_counts().to_dict(), "| not run:", int((P[c] == "").sum()))
    J[c] = {k: int(v) for k, v in d[c].value_counts().items()}
d = P[P.call_1e5_cal != ""]
tab(d, PRI, "call_1e5_cal", "released (rows) x calibrated (columns) call, p12 = 1e-5, pairs with a calibration factor")
tab(P, PRI, "call_1e6_rel", "p12 1e-5 (rows) x 1e-6 (columns), released scale")
tab(d, "lookup_call_r1", "call_1e5_cal", "CROSS-TABLE pairs: lookup x colocalization call, CALIBRATED scale, p12 = 1e-5")
tab(P, "lookup_call_r1", "call_1e6_rel", "CROSS-TABLE pairs: lookup x colocalization call, released scale, p12 = 1e-6")

say("\n== CHECKS AGAINST THE GTEx v8 SIGNIFICANT eQTL FILE ==")
run = P[P.status == "coloc.abf returned posteriors"].copy()
run["P_eqtl_signal"] = run.H2_1e5_rel + run.H3_1e5_rel + run.H4_1e5_rel
run["P_edqtl_signal"] = run.H1_1e5_rel + run.H3_1e5_rel + run.H4_1e5_rel
run["eqtl_signal_coloc"] = np.where(run.P_eqtl_signal >= 0.8, "P(eQTL signal) >= 0.8", "< 0.8")
tab(run, "host_is_GTEx_eGene_in_tissue", "eqtl_signal_coloc", "host gene has >= 1 significant GTEx v8 eQTL pair in the tissue (rows) x coloc posterior that the eQTL trait has a signal")
say("edQTL signal posterior (H1+H3+H4) >= 0.8:", int((run.P_edqtl_signal >= 0.8).sum()), "of", len(run), "run pairs; edQTL official lead present in the shared variant set:",
    int((run.lead == run.ed_lead).sum()), "pairs have official lead == lowest-P shared edQTL variant")
sh = P[P[PRI] == "SHARED"]
say("SHARED pairs:", len(sh), "| lead is a significant GTEx host eQTL at", int(sh.lookup_lead_is_host_eQTL.sum()), "| host is a GTEx eGene at", int(sh.host_is_GTEx_eGene_in_tissue.sum()),
    "| top-H4 variant is a significant GTEx host eQTL at", int(sum((t, v, h) in gp for t, v, h in zip(sh.tissue, sh.top_snp_H4, sh.host))))
di = P[P[PRI] == "DISTINCT"]
say("DISTINCT pairs:", len(di), "| lead is a significant GTEx host eQTL at", int(di.lookup_lead_is_host_eQTL.sum()), "| host is a GTEx eGene at", int(di.host_is_GTEx_eGene_in_tissue.sum()))

say("\n== JOIN AUDIT ==")
say("edQTL rows:", int(P.ed_rows.sum()), "| after filters:", int(P.ed_after_filters.sum()), "| not rsID:", int(P.ed_not_rsid.sum()), "| unmapped in lookup:", int(P.ed_unmapped.sum()),
    "| ambiguous (rsID, position) in lookup:", int(P.ed_ambiguous_in_lookup.sum()), "| mapped:", int(P.ed_mapped.sum()),
    f"({100 * P.ed_mapped.sum() / P.ed_after_filters.sum():.2f}% of filtered)")
y = P[P.nSNP > 0].yield_vs_smaller_in_overlap
say("shared / smaller input within the overlapping span, per pair: min", round(y.min(), 3), "median", round(y.median(), 3), "max", round(y.max(), 3),
    "| nSNP: min", int(P[P.nSNP > 0].nSNP.min()), "median", int(P[P.nSNP > 0].nSNP.median()), "max", int(P.nSNP.max()))
say("rsID agreement on shared variants:", int(P.rsid_agree.sum()), "of", int(P.nSNP.sum()), "| median |MAF edQTL - MAF eQTL| per pair, max over pairs:", round(P.maf_abs_diff_median.max(), 5))
say("calibration factor available:", int(P.c_factor.notna().sum()), "of", len(P), "pairs; c min/median/max", round(P.c_factor.min(), 3), round(P.c_factor.median(), 3), round(P.c_factor.max(), 3))
open(f"{W}/tables.txt", "w", encoding="utf-8").write("Author: Bertrand Chin-Ming Tan\n" + "\n".join(out) + "\n")
json.dump(J, open(f"{W}/tables.json", "w"), indent=1)
