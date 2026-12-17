# Author: Bertrand Chin-Ming Tan
# 04_posthoc.py - POST HOC descriptives, written after the pre-registered comparison had been seen (not part of the decision rules).
# Input: site_level.tsv (03_analyze.py). Output: RESULTS_posthoc.md, posthoc.json
# Run: python -I scripts/04_posthoc.py
import os, json
import numpy as np, pandas as pd
from scipy.stats import fisher_exact, binomtest
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = pd.read_csv(os.path.join(HERE, "site_level.tsv"), sep="\t", comment="#")
G = D[D.scope_genomewide.astype(str).eq("True")].copy()
G["opp"] = G.opposite_sign_ed_vs_eqtl.astype(float).astype(bool)
G["obs"] = G.edqtl_slope.astype(float); G["a"] = G.eqtl_slope.astype(float)
G["miss_frac"] = 1 - G.n_measured / G.n_matrix_samples
L = ["# Post hoc descriptives (written by scripts/04_posthoc.py; not pre-registered; made after the rule results had been seen)", "", "Author: Bertrand Chin-Ming Tan", ""]
J = {}
def row(S, lab): return "| %s | %d | %d | %.3f |" % (lab, len(S), S.opp.sum(), S.opp.mean() if len(S) else float("nan"))
H = ["| stratum | pairs | opposite sign | share |", "|---|---|---|---|"]
# 1. reverse test of R1b: is the opposite-sign share LOWER where b > 0?
L += ["## 1. Opposite-sign share by sign of b, two-sided", ""]
for v in ["V1", "V2", "V3", "V4"]:
    S = G[G["b_" + v].notna()]; sig = (S["b_" + v] / S["se_" + v]).abs() >= 1.96
    for lab, T in (("|b/SE| >= 1.96", S[sig]), ("all", S)):
        p = T[T["b_" + v] > 0]; n = T[T["b_" + v] < 0]
        orr, pv = fisher_exact([[int(p.opp.sum()), int((~p.opp).sum())], [int(n.opp.sum()), int((~n.opp).sum())]])
        L.append("%s, %s: b > 0 %d/%d (%.3f); b < 0 %d/%d (%.3f); odds ratio %.3f, two-sided Fisher P = %.3g" % (v, lab, p.opp.sum(), len(p), p.opp.mean(), n.opp.sum(), len(n), n.opp.mean(), orr, pv))
        J["opp_by_bsign_%s_%s" % (v, "sig" if "1.96" in lab else "all")] = dict(bpos=[int(p.opp.sum()), len(p)], bneg=[int(n.opp.sum()), len(n)], odds_ratio=float(orr), p=float(pv))
# 2. by median editing ratio and by missingness
S = G[G.in_matrix.astype(str).eq("True") & G.n_measured.gt(0)].copy()
L += ["", "## 2. Opposite-sign share by editing level and by missingness (pairs with a matrix row: %d)" % len(S), ""] + H
L += [row(S[S.median_ratio == 0], "median editing ratio = 0"), row(S[S.median_ratio > 0], "median editing ratio > 0")]
for lo, hi in ((0, 0.01), (0.01, 0.05), (0.05, 0.2), (0.2, 1.01)):
    L.append(row(S[(S.mean_ratio >= lo) & (S.mean_ratio < hi)], "mean editing ratio in [%.2f, %.2f)" % (lo, hi)))
for lo, hi in ((0, 0.5), (0.5, 0.8), (0.8, 0.95), (0.95, 1.01)):
    L.append(row(S[(S.frac_zero >= lo) & (S.frac_zero < hi)], "share of measured samples with ratio 0 in [%.2f, %.2f)" % (lo, hi)))
q = S.miss_frac.quantile([0, 0.25, 0.5, 0.75, 1]).values
for i in range(4):
    T = S[(S.miss_frac >= q[i]) & ((S.miss_frac < q[i + 1]) | (i == 3))]
    L.append(row(T, "missing fraction quartile %d (%.2f to %.2f)" % (i + 1, q[i], q[i + 1])))
for mz, lab in ((True, "median = 0"), (False, "median > 0")):
    T0 = S[(S.median_ratio == 0) == mz]
    for i in range(4):
        T = T0[(T0.miss_frac >= q[i]) & ((T0.miss_frac < q[i + 1]) | (i == 3))]
        L.append(row(T, "%s, missing fraction quartile %d" % (lab, i + 1)))
J["opp_median0"] = [int(S[S.median_ratio == 0].opp.sum()), int((S.median_ratio == 0).sum())]; J["opp_medianpos"] = [int(S[S.median_ratio > 0].opp.sum()), int((S.median_ratio > 0).sum())]
orr, pv = fisher_exact([[J["opp_median0"][0], J["opp_median0"][1] - J["opp_median0"][0]], [J["opp_medianpos"][0], J["opp_medianpos"][1] - J["opp_medianpos"][0]]])
J["median0_vs_pos_fisher"] = [float(orr), float(pv)]
bt = binomtest(J["opp_medianpos"][0], J["opp_medianpos"][1], 0.5)
L += ["", "Median 0 versus median > 0: odds ratio %.2f, two-sided Fisher P = %.3g. Opposite share at median > 0 against one half: two-sided binomial P = %.3g." % (orr, pv, bt.pvalue)]
cl = S.groupby(["cluster", S.median_ratio == 0]).opp.mean().reset_index()
for mz, lab in ((True, "median = 0"), (False, "median > 0")):
    c = cl[cl.median_ratio == mz].opp; L.append("Cluster level, %s: opposite %d, same %d, tied %d." % (lab, (c > 0.5).sum(), (c < 0.5).sum(), (c == 0.5).sum()))
# by tissue
L += ["", "| tissue | median = 0: opposite/pairs (share) | median > 0: opposite/pairs (share) |", "|---|---|---|"]
for t, T in S.groupby("tissue"):
    z = T[T.median_ratio == 0]; p = T[T.median_ratio > 0]
    L.append("| %s | %d/%d (%.3f) | %d/%d (%.3f) |" % (t, z.opp.sum(), len(z), z.opp.mean(), p.opp.sum(), len(p), p.opp.mean()))
# manuscript set
M = S[S.scope_manuscript_713.astype(str).eq("True")]
L += ["", "Manuscript set (713 pairs; %d with a matrix row): median = 0, %d/%d opposite; median > 0, %d/%d opposite." %
      (len(M), M[M.median_ratio == 0].opp.sum(), (M.median_ratio == 0).sum(), M[M.median_ratio > 0].opp.sum(), (M.median_ratio > 0).sum())]
# 3. median-zero x sign of b (V1 and V3)
L += ["", "## 3. Opposite-sign share by median editing ratio and sign of b", ""] + H
for v in ("V1", "V3"):
    for mz, lab in ((True, "median = 0"), (False, "median > 0")):
        for sg, sl in ((1, "b > 0"), (-1, "b < 0")):
            T = S[((S.median_ratio == 0) == mz) & (np.sign(S["b_" + v]) == sg)]
            L.append(row(T, "%s, %s, %s" % (v, lab, sl)))
# 4. alternative reading: unadjusted, expression-mediated association of the mean-filled phenotype, pred_alt = +b*a
L += ["", "## 4. Sign of the observed slope against +b*a (the association expected if the phenotype were NOT adjusted for expression and editing tracked expression across samples)", ""]
for v in ["V1", "V2", "V3", "V4"]:
    T = G[G["b_" + v].notna() & (G["b_" + v] != 0)]; alt = T["b_" + v] * T.a; m = np.sign(alt) == np.sign(T.obs)
    L.append("%s: sign(obs) = sign(+b*a) at %d/%d (%.3f); median |obs|/|b*a| = %.1f; median |b*a| = %.3f" % (v, m.sum(), len(T), m.mean(), (T.obs.abs() / alt.abs()).median(), alt.abs().median()))
    J["alt_" + v] = [int(m.sum()), len(T)]
# 5. how large would b have to be?
T = G[G.b_V1.notna()].copy(); need = T.obs.abs() / np.sqrt(T.obs ** 2 + T.a ** 2)   # |b| solving |b a|/sqrt(1-b^2) = |obs|
L += ["", "## 5. |b| needed for -b*a/sqrt(1-b^2) to equal the observed slope", "",
      "Genome-wide (V1 pairs, n = %d): median needed |b| = %.3f (quartiles %.3f to %.3f); median estimated |b| = %.3f; estimated |b| reaches the needed value at %d pairs (%.3f); "
      "of those, %d also have the predicted sign." % (len(T), need.median(), need.quantile(0.25), need.quantile(0.75), T.b_V1.abs().median(), (T.b_V1.abs() >= need).sum(), (T.b_V1.abs() >= need).mean(),
                                                     ((T.b_V1.abs() >= need) & T.sign_match_V1.astype(float).eq(1)).sum())]
r = D[(D.site == "chr16_3678761") & (D.tissue == "Adipose-Subcutaneous")].iloc[0]
nb = abs(r.edqtl_slope) / np.sqrt(r.edqtl_slope ** 2 + r.eqtl_slope ** 2)
L.append("TRAP1 site, subcutaneous adipose: needed b = %.3f; estimated b and 95%% CI: " % nb + "; ".join("%s %.3f (%.3f to %.3f)" % (v, r["b_" + v], r["b_" + v] - 1.96 * r["se_" + v], r["b_" + v] + 1.96 * r["se_" + v]) for v in ["V1", "V2", "V3", "V4"]) + ".")
J["trap1_needed_b"] = float(nb)
open(os.path.join(HERE, "RESULTS_posthoc.md"), "w", encoding="utf-8").write("\n".join(L) + "\n")
json.dump(J, open(os.path.join(HERE, "posthoc.json"), "w"), indent=1)
print("\n".join(L))
