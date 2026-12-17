# Author: Bertrand Chin-Ming Tan
# 06_report.py - assembles RESULTS.md and result_rows.tsv from PREREGISTERED_RULES.md, numbers.json, posthoc.json, site_level.tsv,
# RESULTS_numbers.md and RESULTS_posthoc.md. Every number in the verdict block is read from those files, none is typed.
# Run: python -I scripts/06_report.py
import os, json, csv, time
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))
N = json.load(open(os.path.join(HERE, "numbers.json"))); P = json.load(open(os.path.join(HERE, "posthoc.json")))
D = pd.read_csv(os.path.join(HERE, "site_level.tsv"), sep="\t", comment="#")
B = lambda s: s.astype(str).eq("True")
VARS = ["V1", "V2", "V3", "V4"]
draft = open(os.path.join(ROOT, "_writer", "full_draft", "full_draft.txt"), encoding="utf-8").read().split("\n")
def quote(line, text):
    assert text in draft[line - 1], (line, text[:60])
    return 'L%d: "%s"' % (line, text)
Q51 = quote(51, "At screen-associated sites whose edQTL lead variant was also a significant eQTL of the host gene, the edQTL and eQTL slopes had the same sign at a minority of sites, which is unexplained (Supplementary Fig. 11d).")
Q409 = quote(409, "the fraction whose edQTL and eQTL slopes have the same sign, by whether the alternative allele is minor (105 of 529) or major (43 of 184).")
Q69 = quote(69, "In subcutaneous adipose tissue, the tissue of the TRAP1 test, the editing level at the site had a mean of 0.007 and a median of 0.")
Q81 = quote(81, "In subcutaneous adipose tissue, the tissue of the TRAP1 test, the edQTL and the TRAP1 eQTL colocalized (H4 0.9995/0.9948 at the default and conservative priors), with the same lead variant, rs4786429 (Fig. 5b,c).")
Q101 = quote(101, "Editing at the TRAP1 site is low, and editing level and transcript abundance are estimated from the same reads, so an effect of expression on the measurement of editing has not been excluded.")
Q121 = quote(121, "within each tissue, editing levels were logit-transformed, editing-level principal components were regressed out and the residuals were normalized to a standard normal distribution across individuals.")

# ---------- verdicts by the pre-registered rules ----------
gw = {v: N["rules"]["genomewide"][v] for v in VARS}
gw_out = {v: gw[v]["outcome"] for v in VARS}
# TRAP1 site: assessable pairs = tissues where the site is significant and pred is available
S = D[(D.site == "chr16_3678761") & B(D.significant)]
site = {}
for v in VARS:
    T = S[S["pred_" + v].notna()]
    excl = (T["b_" + v] / T["se_" + v]).abs() >= 1.96; match = T["sign_match_" + v].astype(float).eq(1)
    tt = T[T.tissue == "Adipose-Subcutaneous"].iloc[0]; ratio = float(tt["ratio_" + v])
    sign_all = bool((excl & match).all())
    tt_sign = bool(abs(tt["b_" + v] / tt["se_" + v]) >= 1.96 and tt["sign_match_" + v] == 1)
    out = ("A" if 0.5 <= ratio <= 2 else "B" if abs(ratio) > 2 else "C") if sign_all else "C"
    out_tt = ("A" if 0.5 <= ratio <= 2 else "B" if abs(ratio) > 2 else "C") if tt_sign else "C"
    site[v] = dict(n_pairs=len(T), tissues=T.tissue.tolist(), n_sign_match=int(match.sum()), n_b_ci_excludes_0=int(excl.sum()), n_both=int((excl & match).sum()),
                   test_tissue_b=float(tt["b_" + v]), test_tissue_b_se=float(tt["se_" + v]), test_tissue_pred=float(tt["pred_" + v]), test_tissue_obs=float(tt.edqtl_slope), test_tissue_ratio=ratio,
                   outcome=out, outcome_test_tissue_only=out_tt)
intr = {}
for v in VARS:
    r = N["trap1_intron_rules"][v]
    ok = r["n_b_ci_excl_0"] >= 5 and r.get("share", 0) >= 0.8
    intr[v] = dict(r, outcome=("A" if 0.5 <= r["median_ratio"] <= 2 else "B" if r["median_abs_ratio"] > 2 else "C") if ok else "C")
json.dump(dict(genomewide=gw_out, trap1_site=site, trap1_intron=intr), open(os.path.join(HERE, "verdicts.json"), "w"), indent=1)
M = D[B(D.scope_manuscript_713)]; same = M.opposite_sign_ed_vs_eqtl.astype(float).eq(0)
ms_minor = (int(same[M.ref_factor == 1].sum()), int((M.ref_factor == 1).sum())); ms_major = (int(same[M.ref_factor == -1].sum()), int((M.ref_factor == -1).sum()))
C = N["requestC"]; g1 = gw["V1"]; g3 = gw["V3"]
def f(x, d=3): return ("%." + str(d) + "f") % x
letters = lambda d: ", ".join("%s %s" % (v, d[v] if isinstance(d[v], str) else d[v]["outcome"]) for v in VARS)

# ---------- result_rows.tsv ----------
rows = []
def add(analysis, question, result, bears, notes): rows.append(dict(analysis=analysis, question=question, result=result, bears_on=bears, notes=notes))
add("A2.1 genome-wide outcome", "Does adjustment for host-gene expression account for the opposite-sign pattern (pre-registered rules R1-R3)?",
    "Outcome C under all four transformation variants (%s). Sign(pred) = sign(obs) at %d of %d pairs (%s) in V1, %s in V2, %s in V3, %s in V4; rule needs >= 0.60 plus discrimination by the sign of b." %
    (letters(gw_out), g1["sign_match"], g1["n_pairs"], f(g1["sign_match_share"]), f(gw["V2"]["sign_match_share"]), f(g3["sign_match_share"]), f(gw["V4"]["sign_match_share"])), Q51,
    "Set: %d site-tissue pairs, %d unique sites, %d clusters, nine tissues. Cluster-level shares %s (V1) to %s (V3)." % (N["genomewide_pairs"], N["genomewide_unique_sites"], N["genomewide_clusters"], f(g1["cl_match_share"]), f(g3["cl_match_share"])))
add("A2.2 genome-wide, discrimination by sign of b", "Is the opposite-sign share higher where b > 0, as the hypothesis predicts?",
    "No; it is lower. V1, |b/SE| >= 1.96: opposite at %d of %d (%s) where b > 0 and %d of %d (%s) where b < 0; one-sided Fisher P (hypothesis direction) = %s; two-sided P = %.2g in the reverse direction. Same direction in V2-V4." %
    (g1["bsig_opp_bpos"], g1["bsig_n_bpos"], f(g1["bsig_opp_share_bpos"]), g1["bsig_opp_bneg"], g1["bsig_n_bneg"], f(g1["bsig_opp_bneg"] / g1["bsig_n_bneg"]), "%.3g" % g1["bsig_fisher_p"], P["opp_by_bsign_V1_sig"]["p"]), Q51,
    "All pairs (V1): b > 0 %d/%d, b < 0 %d/%d opposite." % (g1["ball_opp_bpos"], g1["ball_n_bpos"], g1["ball_opp_bneg"], g1["ball_n_bneg"]))
add("A2.3 genome-wide, size", "Are observed slopes the size the adjustment predicts?",
    "No. Median |obs| %s versus median |pred| %s (V1); median |b| %s, median |eQTL slope| %s. Among sign-matching pairs the median |obs|/|pred| is %s (V1), %s (V2), %s (V3), %s (V4). Slope of obs on pred through the origin %s (95%% CI %s to %s) in V1; it is negative in all four variants." %
    (f(g1["median_abs_obs"]), f(g1["median_abs_pred"]), f(g1["median_abs_b"]), f(g1["median_abs_a"]), f(g1["median_abs_ratio_signmatch"], 1), f(gw["V2"]["median_abs_ratio_signmatch"], 1), f(g3["median_abs_ratio_signmatch"], 1),
     f(gw["V4"]["median_abs_ratio_signmatch"], 1), f(g1["slope_origin"], 2), f(g1["slope_ci_lo"], 2), f(g1["slope_ci_hi"], 2)), Q51,
    "|obs| > 2|pred| at %s of pairs (V1). The predicted effect reaches half the observed one, with the right sign, at %s of pairs." % (f(g1["share_abs_ratio_gt2_all"]), f(g1["share_pred_ge_half_obs_and_match"])))
add("A2.4 manuscript count", "Is the manuscript's same-sign count reproduced?",
    "Yes: %d pairs, %d same sign, %d opposite; by allele: alternative allele minor %d of %d, major %d of %d. Key set, leads and slopes identical to the project table: %s / %s." %
    (N["manuscript_rederived_n"], N["manuscript_rederived_same_sign"], N["manuscript_rederived_n"] - N["manuscript_rederived_same_sign"], ms_minor[0], ms_minor[1], ms_major[0], ms_major[1], N["manuscript_rederived_equals_keys"], N["manuscript_slopes_identical"]),
    Q51 + " | " + Q409, "Re-derived from xref_sites.tsv (screen-associated, host on the edited strand, screen tissue) joined to .edsite leads and the eQTL files; the project pair table was used only for comparison.")
m = N["rules"]["manuscript_713"]
add("A2.5 manuscript set outcome", "Outcome on the manuscript's 713 pairs", "Outcome %s. V1: sign match %d of %d (%s); opposite share where b > 0 and |b/SE| >= 1.96: %s, where b < 0: %s." %
    (letters({v: m[v]["outcome"] for v in VARS}), m["V1"]["sign_match"], m["V1"]["n_pairs"], f(m["V1"]["sign_match_share"]), f(m["V1"]["bsig_opp_share_bpos"]), f(m["V1"]["bsig_opp_bneg"] / m["V1"]["bsig_n_bneg"])), Q51, "")
add("A2.6 genome-wide opposite-sign share", "Share of opposite-sign pairs in the genome-wide set",
    "%d of %d (%s); clusters: %d opposite, %d same, %d tied." % (N["genomewide_pairs"] - int(D[B(D.scope_genomewide)].opposite_sign_ed_vs_eqtl.astype(float).eq(0).sum()), N["genomewide_pairs"],
                                                               f(D[B(D.scope_genomewide)].opposite_sign_ed_vs_eqtl.astype(float).mean()), N["gw_cluster_opp"], N["gw_cluster_same"], N["gw_cluster_tie"]), Q51,
    "Per tissue %s to %s (table in RESULTS.md); strand-aware host and GTF-rule host give similar shares." %
    (f(D[B(D.scope_genomewide)].groupby("tissue").opposite_sign_ed_vs_eqtl.mean().min()), f(D[B(D.scope_genomewide)].groupby("tissue").opposite_sign_ed_vs_eqtl.mean().max())))
add("A2.7 post hoc: editing level", "Where is the opposite-sign pattern? (post hoc, not pre-registered)",
    "At sites whose median editing ratio is 0: %d of %d opposite (%s). At sites with median > 0: %d of %d (%s), not different from one half." %
    (P["opp_median0"][0], P["opp_median0"][1], f(P["opp_median0"][0] / P["opp_median0"][1]), P["opp_medianpos"][0], P["opp_medianpos"][1], f(P["opp_medianpos"][0] / P["opp_medianpos"][1])), Q51 + " | " + Q101,
    "Seen in each of the nine tissues and at cluster level (RESULTS_posthoc.md). Exploratory; found after the pre-registered comparison.")
s1 = site["V1"]
add("A2.8 TRAP1 site", "Does the adjustment account for the edQTL at chr16_3678761 (subcutaneous adipose)?",
    "Outcome by variant: %s. Observed slope %s; predicted %s (V1), %s (V2), %s (V3), %s (V4). b = %s (SE %s, n = %d) in V1. b needed for the adjustment to give the observed slope: %s, outside the 95%% CI of b in all four variants." %
    (letters(site), f(s1["test_tissue_obs"]), f(s1["test_tissue_pred"]), f(site["V2"]["test_tissue_pred"]), f(site["V3"]["test_tissue_pred"]), f(site["V4"]["test_tissue_pred"]), f(s1["test_tissue_b"]), f(s1["test_tissue_b_se"]),
     int(D[(D.site == "chr16_3678761") & (D.tissue == "Adipose-Subcutaneous")].n_V1.iloc[0]), f(P["trap1_needed_b"])), Q81 + " | " + Q69 + " | " + Q101,
    "Test tissue alone: %s. V1 is C under the pre-registered all-tissue clause because the CI of b includes 0 in tibial artery. Not robust: B only when NA samples are dropped." % ", ".join("%s %s" % (v, site[v]["outcome_test_tissue_only"]) for v in VARS))
i1 = intr["V1"]
add("A2.9 TRAP1 intron", "Does the adjustment account for the edQTLs of the TRAP1 intron sites?",
    "Outcome by variant: %s. %d significant site-tissue pairs in four tissues, %d with a lead that is a significant TRAP1 eQTL. V1: sign match at %d of %d pairs whose b CI excludes 0; median obs/pred %s. V3: %d of %d." %
    (letters(intr), N["trap1_intron_sig_pairs"], N["trap1_intron_sig_pairs_with_a"], i1["sign_match_among_bsig"], i1["n_b_ci_excl_0"], f(i1["median_ratio"], 1), intr["V3"]["sign_match_among_bsig"], intr["V3"]["n_b_ci_excl_0"]), Q81,
    "b > 0 at nearly all intron pairs in V1, so the intron cannot discriminate the hypothesis from any other cause of opposite signs.")
add("A2.10 request C", "How many strong or moderate colocalization tests share the TRAP1 profile (median editing ratio 0 in the test tissue; lead is a significant host-gene eQTL there with the opposite sign)?",
    "%d of %d assessable tests (of %d); %d not assessable (no host gene on the edited strand). %d unique site-tissue pairs of %d; %d host genes." %
    (C["trap1_profile"], C["assessable"], C["n_tests"], C["not_assessable_no_host"] + C["not_assessable_no_matrix_row"], C["trap1_profile_unique_site_tissue"], C["assessable_unique_site_tissue"], len(C["trap1_profile_unique_genes"])),
    Q69 + " | " + Q51, "Among assessable tests: median 0 at %d; lead a significant host eQTL at %d, opposite sign at %d; median 0 and host eQTL of either sign %d. List: requestC_tests.tsv." %
    (C["median_zero"], C["lead_host_eqtl"], C["lead_host_eqtl_opposite"], C["median_zero_and_eqtl_any_sign"]))
add("A2.11 phenotype preparation", "Can the released phenotype's preparation be confirmed from these data?", "No. The transformation, the NA fill and whether host-gene expression was regressed out remain unknown; b was estimated from the public raw ratios under four variants.",
    Q121, "The adjusted-versus-unadjusted question needs individual genotypes (unadjusted slope c), which are not public.")
with open(os.path.join(HERE, "result_rows.tsv"), "w", newline="", encoding="utf-8") as fh:
    fh.write("# Author: Bertrand Chin-Ming Tan\n")
    w = csv.DictWriter(fh, fieldnames=["analysis", "question", "result", "bears_on", "notes"], delimiter="\t"); w.writeheader(); w.writerows(rows)

# ---------- RESULTS.md ----------
pre = open(os.path.join(HERE, "PREREGISTERED_RULES.md"), encoding="utf-8").read()
body = open(os.path.join(HERE, "RESULTS_body.md"), encoding="utf-8").read()
ver = ["## 3. Outcomes by the pre-registered rules", "",
       "| scope | V1 | V2 | V3 | V4 | robust across variants |", "|---|---|---|---|---|---|",
       "| TRAP1 site chr16_3678761 | %s | %s | %s | %s | %s |" % tuple([site[v]["outcome"] for v in VARS] + ["no"]),
       "| TRAP1 site, test tissue only (not the pre-registered clause) | %s | %s | %s | %s | no |" % tuple(site[v]["outcome_test_tissue_only"] for v in VARS),
       "| TRAP1 intron | %s | %s | %s | %s | %s |" % tuple([intr[v]["outcome"] for v in VARS] + ["no"]),
       "| genome-wide | %s | %s | %s | %s | %s |" % tuple([gw_out[v] for v in VARS] + ["yes" if len(set(gw_out.values())) == 1 else "no"]), "",
       "Result rows with the numbers behind each cell: `result_rows.tsv`. Machine-readable: `verdicts.json`.", ""]
for r in rows: ver += ["- **%s.** %s %s" % (r["analysis"], r["result"], r["notes"])]
out = pre.rstrip() + "\n\n" + body.rstrip() + "\n\n" + "\n".join(ver) + "\n\n---\n\n" + open(os.path.join(HERE, "RESULTS_numbers.md"), encoding="utf-8").read() + "\n---\n\n" + open(os.path.join(HERE, "RESULTS_posthoc.md"), encoding="utf-8").read()
out += "\n---\n\nAssembled %s by scripts/06_report.py.\n" % time.strftime("%Y-%m-%d %H:%M:%S")
open(os.path.join(HERE, "RESULTS.md"), "w", encoding="utf-8").write(out)
print(json.dumps(dict(genomewide=gw_out, site={v: (site[v]["outcome"], site[v]["outcome_test_tissue_only"]) for v in VARS}, intron={v: intr[v]["outcome"] for v in VARS}, ms_minor=ms_minor, ms_major=ms_major), indent=1))
for r in rows: print(r["analysis"], "::", r["result"])
