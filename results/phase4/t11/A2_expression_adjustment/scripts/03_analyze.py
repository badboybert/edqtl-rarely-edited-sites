# Author: Bertrand Chin-Ming Tan
# 03_analyze.py - predicted adjustment-induced edQTL slope versus the observed slope; applies the rules of PREREGISTERED_RULES.md.
# Inputs: ckpt/<Tissue>.pairs.tsv (02_extract_b.py), registry/coloc_records.tsv, results/phase3/xref/{orientation_anchor_pairs,xref_sites}.tsv (read only).
# Outputs (this folder): site_level.tsv, numbers.json, RESULTS_numbers.md, requestC_tests.tsv
# Run: python -I scripts/03_analyze.py
import os, json, glob
import numpy as np, pandas as pd
from scipy.stats import binomtest, fisher_exact, spearmanr
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))
VARS = ["V1", "V2", "V3", "V4"]
VDESC = dict(V1="rank-normal editing, NA dropped; rank-normal TPM", V2="logit((p+0.01)/1.02), NA dropped; log2(TPM+1)",
             V3="rank-normal editing, NA = site mean; rank-normal TPM", V4="logit((p+0.01)/1.02), NA = site mean; log2(TPM+1)")
TISSUES = ["Adipose-Subcutaneous", "Adipose-Visceral-Omentum", "Artery-Aorta", "Artery-Tibial", "Heart-Atrial-Appendage", "Heart-Left-Ventricle", "Liver", "Pancreas", "Whole-Blood"]
fs = [os.path.join(HERE, "ckpt", t + ".pairs.tsv") for t in TISSUES]
assert all(os.path.exists(f) for f in fs), "a tissue checkpoint is missing: run 02_extract_b.py"
D = pd.concat([pd.read_csv(f, sep="\t", comment="#") for f in fs], ignore_index=True)
assert not D.duplicated(["tissue", "site"]).any()
for c in ["significant", "in_trap1_window", "lead_is_host_eqtl", "in_matrix"]:
    D[c] = D[c].astype(str).eq("True")
D["obs"] = D.edqtl_slope.astype(float); D["a"] = pd.to_numeric(D.eqtl_slope, errors="coerce"); D["a_se"] = pd.to_numeric(D.eqtl_se, errors="coerce")
for v in VARS:
    b = D["b_" + v]; se = D["se_" + v]
    D["pred_" + v] = -b * D.a / np.sqrt(1 - b ** 2)
    D["pred_se_" + v] = np.sqrt((D.a * se / (1 - b ** 2) ** 1.5) ** 2 + (b * D.a_se / np.sqrt(1 - b ** 2)) ** 2)
    D["sign_match_" + v] = np.where(D["pred_" + v].notna() & (D["pred_" + v] != 0), np.sign(D["pred_" + v]) == np.sign(D.obs), np.nan)
    D["ratio_" + v] = D.obs / D["pred_" + v]
    D["b_sig_" + v] = (b / se).abs() >= 1.96
D["opposite_sign_ed_vs_eqtl"] = np.where(D.a.notna(), np.sign(D.obs) != np.sign(D.a), np.nan)
D["strand_aware_host"] = D.host_source.isin(["registry", "host_v3_allsites"])
D["cluster"] = D.tissue + "|" + D.host.fillna("").astype(str) + "|" + D.lead
D["scope_genomewide"] = D.significant & D.lead_is_host_eqtl
# manuscript set (Supplementary Fig. 11d): keys of the project pair table, and an independent re-derivation of the same definition
ms = pd.read_csv(os.path.join(ROOT, "results", "phase3", "xref", "orientation_anchor_pairs.tsv"), sep="\t", dtype=str)
D["scope_manuscript_713"] = (D.tissue + "|" + D.site).isin(set(ms.gtex_tissue + "|" + ms.editing_site))
xs = pd.read_csv(os.path.join(ROOT, "results", "phase3", "xref", "xref_sites.tsv"), sep="\t", dtype=str, keep_default_na=False, usecols=["editing_site", "gtex_tissue", "host_status", "host_v3_gene_id", "in_MR_hit"])
xs = xs[(xs.in_MR_hit == "True") & (xs.host_status == "host")]
D["scope_manuscript_rederived"] = (D.tissue + "|" + D.site + "|" + D.host.fillna("").astype(str)).isin(set(xs.gtex_tissue + "|" + xs.editing_site + "|" + xs.host_v3_gene_id)) & D.lead_is_host_eqtl
D["scope_trap1_intron"] = D.in_trap1_window & D.significant
D["scope_trap1_site"] = D.site.eq("chr16_3678761")
N = {}
rng = np.random.default_rng(20261127)

def frac(k, n): return "%d/%d (%.3f)" % (k, n, k / n) if n else "0/0"

def evaluate(S, v):
    """Pre-registered rules R1-R3 on a set of pairs under variant v."""
    S = S[S["pred_" + v].notna() & (S["pred_" + v] != 0)].copy()
    r = dict(variant=v, n_pairs=len(S))
    if len(S) < 10: return r
    m = S["sign_match_" + v].astype(bool)
    r["sign_match"] = int(m.sum()); r["sign_match_share"] = m.mean(); r["sign_binom_p"] = binomtest(int(m.sum()), len(S), 0.5, alternative="greater").pvalue
    cl = S.assign(m=m).groupby("cluster").m.mean(); cl = cl[cl != 0.5]
    r["n_clusters"] = int(S.cluster.nunique()); r["cl_voting"] = len(cl); r["cl_match"] = int((cl > 0.5).sum()); r["cl_match_share"] = (cl > 0.5).mean()
    r["cl_binom_p"] = binomtest(int((cl > 0.5).sum()), len(cl), 0.5, alternative="greater").pvalue
    r["R1a"] = bool(r["sign_match_share"] >= 0.60 and r["sign_binom_p"] < 0.05 and r["cl_match_share"] >= 0.60 and r["cl_binom_p"] < 0.05)
    opp = np.sign(S.obs) != np.sign(S.a)
    for lab, T in (("bsig", S[S["b_sig_" + v]]), ("ball", S)):
        o = opp[T.index]; pos = T["b_" + v] > 0; neg = T["b_" + v] < 0
        r[lab + "_n_bpos"] = int(pos.sum()); r[lab + "_opp_bpos"] = int(o[pos].sum()); r[lab + "_n_bneg"] = int(neg.sum()); r[lab + "_opp_bneg"] = int(o[neg].sum())
        r[lab + "_fisher_p"] = fisher_exact([[int(o[pos].sum()), int((~o[pos]).sum())], [int(o[neg].sum()), int((~o[neg]).sum())]], alternative="greater")[1] if pos.sum() and neg.sum() else np.nan
        r[lab + "_same_share_bneg"] = float((~o[neg]).mean()) if neg.sum() else np.nan
        r[lab + "_opp_share_bpos"] = float(o[pos].mean()) if pos.sum() else np.nan
    r["R1b"] = bool(r["bsig_fisher_p"] < 0.05 and r["bsig_same_share_bneg"] > 0.5)
    r["R1"] = r["R1a"] and r["R1b"]
    p = S["pred_" + v].values; o = S.obs.values
    r["median_ratio"] = float(np.median(o / p))
    r["slope_origin"] = float((o * p).sum() / (p * p).sum())
    # cluster bootstrap: resample clusters with replacement; the through-origin slope needs only per-cluster sums
    cs = pd.DataFrame(dict(c=S.cluster.values, op=o * p, pp=p * p)).groupby("c")[["op", "pp"]].sum().values
    ii = rng.integers(0, len(cs), size=(2000, len(cs)))
    bs = cs[ii, 0].sum(axis=1) / cs[ii, 1].sum(axis=1)
    r["slope_ci_lo"], r["slope_ci_hi"] = [float(x) for x in np.percentile(bs, [2.5, 97.5])]
    sp = spearmanr(np.abs(o), np.abs(p)); r["spearman_abs"] = float(sp[0]); r["spearman_abs_p_one_sided"] = float(sp[1] / 2 if sp[0] > 0 else 1 - sp[1] / 2)
    r["R2"] = bool(0.5 <= r["median_ratio"] <= 2 and 0.5 <= r["slope_origin"] <= 2 and r["spearman_abs"] > 0 and r["spearman_abs_p_one_sided"] < 0.05)
    r["median_abs_ratio_signmatch"] = float(np.median(np.abs(o[m.values]) / np.abs(p[m.values]))) if m.sum() else np.nan
    r["R3"] = bool(r["median_abs_ratio_signmatch"] > 2)
    r["median_abs_obs"] = float(np.median(np.abs(o))); r["median_abs_pred"] = float(np.median(np.abs(p))); r["median_abs_b"] = float(S["b_" + v].abs().median())
    r["median_abs_a"] = float(S.a.abs().median())
    r["share_pred_ge_half_obs_and_match"] = float(((np.abs(p) >= 0.5 * np.abs(o)) & m.values).mean())
    r["share_abs_ratio_gt2_all"] = float((np.abs(o) > 2 * np.abs(p)).mean())
    r["outcome"] = "A" if r["R1"] and r["R2"] else "B" if r["R1"] and r["R3"] else "C"
    return r

L = ["# Numbers (written by scripts/03_analyze.py; do not edit by hand)", "", "Author: Bertrand Chin-Ming Tan", ""]
# ---------------- coverage ----------------
metas = [json.load(open(os.path.join(HERE, "ckpt", t + ".meta.json"))) for t in TISSUES]
L += ["## Coverage by tissue", "", "| tissue | sites tested (.edsite) | significant sites | host from project strand-aware tables | host from GTF unique-span rule | lead is a significant host-gene eQTL | matrix samples | with TPM |", "|---|---|---|---|---|---|---|---|"]
for m in metas:
    w = m["sig_with_host_by_source"]
    L.append("| %s | %d | %d | %d | %d | %d | %d | %d |" % (m["tissue"], m["n_edsite"], m["n_significant_sites"], w.get("registry", 0) + w.get("host_v3_allsites", 0), w.get("gtf_unique_span", 0),
                                                         m["n_sig_lead_is_host_eqtl"], m["n_matrix_samples"], m["n_common"]))
    assert m["n_sig_lead_in_signif_pairs"] == m["n_significant_sites"], m
G = D[D.scope_genomewide]
N["genomewide_pairs"] = len(G); N["genomewide_in_matrix"] = int(G.in_matrix.sum()); N["genomewide_strand_aware"] = int(G.strand_aware_host.sum())
N["genomewide_unique_sites"] = int(G.site.nunique()); N["genomewide_clusters"] = int(G.cluster.nunique())
L += ["", "Genome-wide set (significant site, lead is a significant eQTL of the host gene, same tissue): %d site-tissue pairs, %d unique sites, %d clusters (tissue, host gene, lead); "
      "%d with a strand-aware host, %d with the GTF unique-span host; %d have a row in the editing matrix." % (len(G), G.site.nunique(), G.cluster.nunique(), G.strand_aware_host.sum(), (~G.strand_aware_host).sum(), G.in_matrix.sum()), ""]
# ---------------- opposite-sign share; manuscript count ----------------
def opp_line(S, lab):
    o = S.opposite_sign_ed_vs_eqtl.astype(bool); return "| %s | %d | %d | %d | %.3f |" % (lab, len(S), int((~o).sum()), int(o.sum()), o.mean())
M = D[D.scope_manuscript_713]; MR = D[D.scope_manuscript_rederived]
N["manuscript_keys_in_project_table"] = len(ms); N["manuscript_keys_found"] = len(M); N["manuscript_same_sign"] = int((~M.opposite_sign_ed_vs_eqtl.astype(bool)).sum())
N["manuscript_rederived_n"] = len(MR); N["manuscript_rederived_same_sign"] = int((~MR.opposite_sign_ed_vs_eqtl.astype(bool)).sum())
N["manuscript_rederived_equals_keys"] = bool(set(MR.tissue + "|" + MR.site) == set(ms.gtex_tissue + "|" + ms.editing_site))
# slope identity with the project table
mm = M.merge(ms, left_on=["tissue", "site"], right_on=["gtex_tissue", "editing_site"])
N["manuscript_slopes_identical"] = bool(np.allclose(mm.obs, mm.edqtl_slope_as_published.astype(float)) and np.allclose(mm.a, mm.eqtl_slope_y.astype(float)) and (mm.lead == mm.variant_id).all())
L += ["## Opposite-sign share (edQTL slope versus host-gene eQTL slope of the same lead variant)", "", "| set | pairs | same sign | opposite sign | opposite share |", "|---|---|---|---|---|",
      opp_line(M, "manuscript set, keys of results/phase3/xref/orientation_anchor_pairs.tsv"), opp_line(MR, "manuscript set, re-derived here (screen-associated site, its screen tissue, strand-aware host, lead is a host eQTL)"),
      opp_line(G, "genome-wide, all"), opp_line(G[G.strand_aware_host], "genome-wide, strand-aware host"), opp_line(G[~G.strand_aware_host], "genome-wide, GTF unique-span host"),
      opp_line(G[G.ref_factor == 1], "genome-wide, alternative allele minor"), opp_line(G[G.ref_factor == -1], "genome-wide, alternative allele major")]
for t in TISSUES: L.append(opp_line(G[G.tissue == t], "genome-wide, " + t))
cl = G.groupby("cluster").opposite_sign_ed_vs_eqtl.mean(); N["gw_cluster_opp"] = int((cl > 0.5).sum()); N["gw_cluster_same"] = int((cl < 0.5).sum()); N["gw_cluster_tie"] = int((cl == 0.5).sum())
L += ["", "Cluster level (one vote per tissue, host gene and lead): opposite %d, same %d, tied %d." % (N["gw_cluster_opp"], N["gw_cluster_same"], N["gw_cluster_tie"]),
      "Manuscript count re-derived: %d pairs, %d same sign (project table: %d rows); re-derived key set identical to the project table: %s; slopes and leads identical: %s." %
      (N["manuscript_rederived_n"], N["manuscript_rederived_same_sign"], len(ms), N["manuscript_rederived_equals_keys"], N["manuscript_slopes_identical"]), ""]
# ---------------- rules by scope and variant ----------------
EV = {}
scopes = [("genomewide", G), ("genomewide_strand_aware_host", G[G.strand_aware_host]), ("genomewide_gtf_host", G[~G.strand_aware_host]), ("manuscript_713", M)]
keys = ["n_pairs", "sign_match", "sign_match_share", "sign_binom_p", "cl_voting", "cl_match", "cl_match_share", "cl_binom_p", "R1a",
        "bsig_n_bpos", "bsig_opp_bpos", "bsig_opp_share_bpos", "bsig_n_bneg", "bsig_opp_bneg", "bsig_same_share_bneg", "bsig_fisher_p", "R1b", "R1",
        "ball_n_bpos", "ball_opp_bpos", "ball_n_bneg", "ball_opp_bneg", "ball_fisher_p",
        "median_ratio", "slope_origin", "slope_ci_lo", "slope_ci_hi", "spearman_abs", "spearman_abs_p_one_sided", "R2", "median_abs_ratio_signmatch", "R3",
        "median_abs_obs", "median_abs_pred", "median_abs_b", "median_abs_a", "share_pred_ge_half_obs_and_match", "share_abs_ratio_gt2_all", "outcome"]
def fmt(x):
    if isinstance(x, (bool, np.bool_)): return "yes" if x else "no"
    if isinstance(x, float): return "%.3g" % x
    return str(x)
for name, S in scopes:
    EV[name] = {v: evaluate(S, v) for v in VARS}
    L += ["## Rules, scope = %s (%d pairs; %d with a matrix row)" % (name, len(S), S.in_matrix.sum()), "", "| quantity | " + " | ".join(VARS) + " |", "|---|" + "---|" * len(VARS)]
    for k in keys: L.append("| %s | " % k + " | ".join(fmt(EV[name][v].get(k, "")) for v in VARS) + " |")
    L.append("")
N["rules"] = EV
L += ["Variants: " + "; ".join("%s = %s" % (v, VDESC[v]) for v in VARS) + ".",
      "Key to rows: sign_match = pairs with sign(pred) = sign(obs); cl_* = one vote per cluster; bsig_* = pairs with |b/SE| >= 1.96, ball_* = all pairs; opp = edQTL and eQTL slopes of opposite sign; "
      "fisher_p one-sided (opposite share higher where b > 0); slope_origin = OLS slope of obs on pred through the origin with cluster-bootstrap 95% CI; median_abs_ratio_signmatch = median |obs|/|pred| among sign-matching pairs.", ""]
# b distribution and median-zero stratification (V1)
Gv = G[G.pred_V1.notna()]
N["gw_b_V1_quantiles"] = [float(x) for x in Gv.b_V1.quantile([0.05, 0.25, 0.5, 0.75, 0.95])]
N["gw_b_V1_pos_share"] = float((Gv.b_V1 > 0).mean()); N["gw_b_V1_sig_share"] = float(Gv.b_sig_V1.mean())
L += ["## Distribution of b (V1), genome-wide set", "", "b quantiles 5/25/50/75/95%%: %s; share b > 0: %.3f; share with |b/SE| >= 1.96: %.3f; median n = %d." %
      (", ".join("%.3f" % x for x in N["gw_b_V1_quantiles"]), N["gw_b_V1_pos_share"], N["gw_b_V1_sig_share"], Gv.n_V1.median()), "",
      "| stratum (V1) | pairs | opposite sign | share | median b | median abs pred | median abs obs |", "|---|---|---|---|---|---|---|"]
def strat(S, lab):
    o = S.opposite_sign_ed_vs_eqtl.astype(bool)
    return "| %s | %d | %d | %.3f | %.3f | %.3f | %.3f |" % (lab, len(S), o.sum(), o.mean() if len(S) else np.nan, S.b_V1.median(), S.pred_V1.abs().median(), S.obs.abs().median())
L += [strat(Gv[Gv.b_V1 > 0], "b > 0"), strat(Gv[Gv.b_V1 < 0], "b < 0"), strat(Gv[(Gv.b_V1 > 0) & Gv.b_sig_V1], "b > 0, |b/SE| >= 1.96"), strat(Gv[(Gv.b_V1 < 0) & Gv.b_sig_V1], "b < 0, |b/SE| >= 1.96"),
      strat(Gv[~Gv.b_sig_V1], "|b/SE| < 1.96"), strat(Gv[Gv.median_ratio == 0], "median editing ratio = 0"), strat(Gv[Gv.median_ratio > 0], "median editing ratio > 0"),
      strat(Gv[Gv.b_V1.abs() >= 0.3], "|b| >= 0.3"), strat(Gv[Gv.b_V1.abs() < 0.1], "|b| < 0.1")]
nm = G[~G.in_matrix]; L += ["", "Pairs of the genome-wide set without a matrix row or with fewer than 30 measured samples with TPM (b not estimable): %d; their opposite-sign share: %s." %
                            (len(G) - len(Gv), frac(int(G[G.pred_V1.isna()].opposite_sign_ed_vs_eqtl.sum()), len(G) - len(Gv))), ""]
# ---------------- TRAP1 ----------------
cols = ["tissue", "site", "lead", "significant", "qval", "obs", "edqtl_se", "edqtl_p", "lead_is_host_eqtl", "a", "eqtl_p", "in_matrix", "n_measured", "median_ratio", "mean_ratio", "frac_zero"]
def tab(S, extra):
    out = ["| " + " | ".join(extra) + " |", "|" + "---|" * len(extra)]
    for r in S.itertuples():
        out.append("| " + " | ".join(fmt(getattr(r, c)) if not (isinstance(getattr(r, c), float) and np.isnan(getattr(r, c))) else "NA" for c in extra) + " |")
    return out
TS = D[D.scope_trap1_site].sort_values("tissue")
L += ["## TRAP1 site chr16_3678761, every tissue of the nine in which the site was tested", ""] + tab(TS, cols) + [""]
vc = ["tissue", "site", "significant"] + [x for v in VARS for x in ("b_" + v, "se_" + v, "n_" + v, "pred_" + v, "pred_se_" + v, "ratio_" + v)]
L += tab(TS, vc) + [""]
TN = D[D.site.eq("chr16_3678734")].sort_values("tissue")
L += ["## Neighbour chr16_3678734", ""] + tab(TN, cols) + [""] + tab(TN, vc) + [""]
TI = D[D.scope_trap1_intron].sort_values(["tissue", "site"])
N["trap1_intron_sig_pairs"] = len(TI); N["trap1_intron_sig_pairs_with_a"] = int(TI.lead_is_host_eqtl.sum()); N["trap1_intron_by_tissue"] = TI.groupby("tissue").size().to_dict()
L += ["## TRAP1 intron (chr16:3,658,000-3,718,000), significant sites: %d site-tissue pairs, %d with a lead that is a significant TRAP1 eQTL" % (len(TI), TI.lead_is_host_eqtl.sum()), "",
      "Host of every window site (as assigned): " + json.dumps(D[D.in_trap1_window].groupby(["host_source", "host"], dropna=False).size().reset_index().values.tolist()), "",
      "Significant TRAP1 eQTL variants per tissue (file) and smallest |slope| among them: " + "; ".join("%s %d (%.3f)" % (m["tissue"], m["n_signif_TRAP1_eqtl_variants"], m["min_abs_signif_TRAP1_eqtl_slope"]) for m in metas), ""]
L += tab(TI, ["tissue", "site", "lead", "obs", "edqtl_p", "host", "lead_is_host_eqtl", "a", "n_measured", "median_ratio", "b_V1", "se_V1", "n_V1", "pred_V1", "ratio_V1", "b_V2", "pred_V2", "b_V3", "pred_V3", "b_V4", "pred_V4"]) + [""]
TR = {}
for v in VARS:
    S = TI[TI["pred_" + v].notna()]; sg = S[S["b_sig_" + v]]
    r = dict(n_assessable=len(S), n_b_ci_excl_0=len(sg))
    if len(sg): r.update(sign_match_among_bsig=int(sg["sign_match_" + v].astype(bool).sum()), share=float(sg["sign_match_" + v].astype(bool).mean()))
    if len(S): r.update(sign_match_all=int(S["sign_match_" + v].astype(bool).sum()), median_ratio=float(S["ratio_" + v].median()), median_abs_ratio=float(S["ratio_" + v].abs().median()),
                        max_abs_pred=float(S["pred_" + v].abs().max()), median_abs_obs=float(S.obs.abs().median()))
    TR[v] = r
N["trap1_intron_rules"] = TR
L += ["TRAP1 intron, rule quantities by variant: " + json.dumps(TR), ""]
# b for every significant window site irrespective of whether a is available (relation of editing to TRAP1 expression)
L += ["b (V1) of all significant window site-tissue pairs with an estimable b: n = %d, median %.3f, range %.3f to %.3f; b > 0 in %d." %
      (TI.b_V1.notna().sum(), TI.b_V1.median(), TI.b_V1.min(), TI.b_V1.max(), (TI.b_V1 > 0).sum()), ""]
# ---------------- Request C ----------------
reg = pd.read_csv(os.path.join(ROOT, "registry", "coloc_records.tsv"), sep="\t", dtype=str, keep_default_na=False)
sm = reg[reg.tier_1e5.isin(["Strong", "Moderate"])].copy(); assert len(sm) == 218
X = sm.merge(D, left_on=["tissue", "editing_site"], right_on=["tissue", "site"], how="left", indicator=True)
assert (X._merge == "both").all(), X[X._merge != "both"][["tissue", "editing_site"]]
N["C_lead_equals_edsite_lead"] = int((X.edqtl_lead_official == X.lead).sum())
X["has_host"] = X.host_status.eq("host")
X["median_assessable"] = X.in_matrix & X.n_measured.gt(0)
X["median_zero"] = X.median_assessable & X.median_ratio.eq(0)
X["eqtl_opposite"] = X.lead_is_host_eqtl & (np.sign(X.obs) != np.sign(X.a))
X["assessable"] = X.has_host & X.median_assessable
X["trap1_profile"] = X.assessable & X.median_zero & X.eqtl_opposite
X["trap1_profile_any_sign"] = X.assessable & X.median_zero & X.lead_is_host_eqtl
C = dict(n_tests=len(X), not_assessable_no_host=int((~X.has_host).sum()), not_assessable_no_matrix_row=int((X.has_host & ~X.median_assessable).sum()), assessable=int(X.assessable.sum()),
         median_zero=int((X.assessable & X.median_zero).sum()), lead_host_eqtl=int((X.assessable & X.lead_is_host_eqtl).sum()), lead_host_eqtl_opposite=int((X.assessable & X.eqtl_opposite).sum()),
         median_zero_and_eqtl_any_sign=int(X.trap1_profile_any_sign.sum()), trap1_profile=int(X.trap1_profile.sum()),
         trap1_profile_unique_site_tissue=int(X[X.trap1_profile].drop_duplicates(["tissue", "editing_site"]).shape[0]), assessable_unique_site_tissue=int(X[X.assessable].drop_duplicates(["tissue", "editing_site"]).shape[0]),
         trap1_profile_unique_genes=sorted(X[X.trap1_profile].gene.unique().tolist()),
         no_matrix_row_with_eqtl_opposite=int((X.has_host & ~X.median_assessable & X.eqtl_opposite).sum()), no_host_median_zero=int((~X.has_host & X.median_zero).sum()))
N["requestC"] = C
out = X[["record_key", "editing_site", "tissue", "outcome", "tier_1e5", "gene", "gene_id", "host_status", "lead", "obs", "lead_is_host_eqtl", "a", "eqtl_p", "in_matrix", "n_measured", "median_ratio", "mean_ratio",
         "frac_zero", "has_host", "median_assessable", "median_zero", "eqtl_opposite", "assessable", "trap1_profile", "b_V1", "se_V1", "pred_V1"]]
with open(os.path.join(HERE, "requestC_tests.tsv"), "w", newline="") as f:
    f.write("# Author: Bertrand Chin-Ming Tan\n"); out.to_csv(f, sep="\t", index=False)
L += ["## Request C: tests with strong or moderate support (tier_1e5) that share the TRAP1 profile", "", json.dumps(C, indent=1), "",
      "Tests with the profile:", ""] + tab(X[X.trap1_profile].sort_values(["gene", "tissue"]), ["gene", "editing_site", "tissue", "outcome", "tier_1e5", "n_measured", "mean_ratio", "frac_zero", "obs", "a", "b_V1", "pred_V1"]) + [""]
# ---------------- outputs ----------------
keepc = ["tissue", "site", "lead", "significant", "qval", "edqtl_slope", "edqtl_se", "edqtl_p", "edqtl_maf", "ref_factor", "host", "host_source", "strand_aware_host", "edited_strand", "expr_gene_used",
         "lead_is_host_eqtl", "eqtl_slope", "eqtl_se", "eqtl_p", "opposite_sign_ed_vs_eqtl", "in_matrix", "n_matrix_samples", "n_common_samples", "n_measured", "n_measured_common", "median_ratio", "mean_ratio",
         "frac_zero", "sd_ratio", "host_tpm_median"] + [x for v in VARS for x in ("b_" + v, "se_" + v, "n_" + v, "pred_" + v, "pred_se_" + v, "sign_match_" + v, "ratio_" + v)] + \
        ["cluster", "scope_genomewide", "scope_manuscript_713", "scope_trap1_intron", "scope_trap1_site", "in_trap1_window"]
with open(os.path.join(HERE, "site_level.tsv"), "w", newline="") as f:
    f.write("# Author: Bertrand Chin-Ming Tan. One row per (tissue, editing site). obs = edqtl_slope; a = eqtl_slope; pred_Vk = -b*a/sqrt(1-b^2); ratio = obs/pred. Variants: " + "; ".join("%s = %s" % (v, VDESC[v]) for v in VARS) + "\n")
    D[keepc].to_csv(f, sep="\t", index=False)
def clean(o):
    if isinstance(o, dict): return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if isinstance(o, (np.bool_,)): return bool(o)
    if isinstance(o, (np.integer,)): return int(o)
    if isinstance(o, (float, np.floating)): return None if np.isnan(o) else float(o)
    return o
json.dump(clean(N), open(os.path.join(HERE, "numbers.json"), "w"), indent=1)
open(os.path.join(HERE, "RESULTS_numbers.md"), "w", encoding="utf-8").write("\n".join(L) + "\n")
print("\n".join(L))
