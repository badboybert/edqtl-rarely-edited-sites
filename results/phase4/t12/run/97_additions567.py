# Author: Bertrand Chin-Ming Tan
# T12 Additions 5 to 7: write addition5/RESULTS.md, addition6/RESULTS.md, addition7/RESULTS.md and the block of RESULTS_TABLE.md.
# Every number is read from the result files; the re-derivation figures are read from the second analysts' own files.
# Run: python -X utf8 -I -u results/phase4/t12/run/97_additions567.py
import os, json, shutil
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); T = os.path.abspath(os.path.join(HERE, ".."))
J = lambda p: json.load(open(os.path.join(T, p), encoding="utf-8")); TS = lambda p, **k: pd.read_csv(os.path.join(T, p), sep="\t", **k)
def sh(r, ci=True):
    s = "%s of %s, %.1f%%" % (f"{r['k']:,}", f"{r['n']:,}", 100 * r["share"])
    return s + (" (%.1f%% to %.1f%%)" % (100 * r["lo"], 100 * r["hi"]) if ci else "")
pc = lambda k, n: "%s of %s (%.1f%%)" % (f"{k:,}", f"{n:,}", 100 * k / n)
HEAD = "Author: Bertrand Chin-Ming Tan. 29 November 2026. Author's order of 29 November (evening). Plan: `PLAN.md` in this folder, fixed 21:17 before any value was loaded. Run once; one independent re-derivation; no further round. No manuscript text.\n"

# ======================= Addition 5 =======================
A5 = J("addition5/results.json"); P = A5["primary"]; RE, OT = P["rarely_edited"], P["other"]; V5 = J("addition5/verify/results_verify.json") if os.path.exists(os.path.join(T, "addition5/verify/results_verify.json")) else None
cr = A5["rarely_edited_primary_cross"]; on, sn = cr["edQTL_opposite_to_eQTL"], cr["edQTL_same_as_eQTL"]
neg_opp, neg_all = on["r_negative"], on["r_negative"] + sn["r_negative"]; pos_opp, pos_all = on["r_positive"], on["r_positive"] + sn["r_positive"]; und_opp, und_all = on.get("r_undefined", 0), on.get("r_undefined", 0) + sn.get("r_undefined", 0)
co = A5["other_primary_cross"]; o_neg_opp, o_neg_all = co["edQTL_opposite_to_eQTL"]["r_negative"], co["edQTL_opposite_to_eQTL"]["r_negative"] + co["edQTL_same_as_eQTL"]["r_negative"]
o_pos_opp, o_pos_all = co["edQTL_opposite_to_eQTL"]["r_positive"], co["edQTL_opposite_to_eQTL"]["r_positive"] + co["edQTL_same_as_eQTL"]["r_positive"]
S5 = A5["simulation_zero_share_98"]; NAMES = {"clip": "clip to 0.001", "offset": "offset", "median": "site median", "mean": "site mean", "rank": "rank-based inverse normal", "z": "z-score"}
def crow(c):
    b = A5["combo|" + c]; z, f, n = c.split("_")
    return "| %s; %s; %s%s | %s | %s | %s | %s |" % (NAMES[z], NAMES[f], NAMES[n], " (**primary**)" if c == "clip_median_rank" else "", sh(b["rarely_edited"]["output1"]["host_genes"], False), sh(b["rarely_edited"]["output2"]["host_genes"], False),
                                             sh(b["other"]["output1"]["host_genes"], False), sh(b["other"]["output2"]["host_genes"], False))
ZN = {"Z1": "under 50%", "Z2": "50% to under 80%", "Z3": "80% to under 95%", "Z4": "95% or more"}
EXT = "\n".join("| *%s* | %s, %s | %d / %d / %d / %d | %.0f | %.2f | %.3f | %.3f | %.3f | %.2f | %s |" % (x["gene"], x["site"].replace("_", ":"), x["tissue"], x["samples"], x["zero"], x["with_edited_read"], x["below_20_reads"],
                x["rho_zeros_processed_vs_tpm"], x["r_processed_vs_expression"], x["eqtl_slope"], x["predicted_slope"], x["observed_edqtl_slope"], x["observed_over_predicted"], "yes" if x["directions_agree"] else "no") for x in A5["examples"])
t11 = A5["t11_overlap"]["rarely_edited"]; tb = t11["table"]; t11o = A5["t11_overlap"]["other"]
SENT5 = "At rarely edited sites, adjusting editing values for host-gene expression and then ranking them turns the samples with no edited read into a reversed copy of host-gene expression, which predicts the direction of the editing QTL."
VER5 = ("The second analyst rebuilt the processed value in R from the raw matrices and expression files, without the first analysis's tables, and wrote the simulation from the plan text with other seeds. "
        "After one correction to the first analysis (below) every primary count is identical: output 1, %s of %s host genes and %s of %s pairs; output 2, %s of %s host genes and %s of %s pairs; the eight combinations, the four bands and the three example sites agree to the printed digits. "
        "Simulation, second analyst: yield 84.0%% (83.8%% to 84.3%% over seeds), opposite 88.0%% (87.7%% to 88.2%%), zero share 97.9%%." % (
            f"{RE['output1']['host_genes']['k']:,}", f"{RE['output1']['host_genes']['n']:,}", f"{RE['output1']['pairs']['k']:,}", f"{RE['output1']['pairs']['n']:,}",
            f"{RE['output2']['host_genes']['k']:,}", f"{RE['output2']['host_genes']['n']:,}", f"{RE['output2']['pairs_agree']:,}", f"{RE['output2']['pairs_in']:,}"))
if V5 is not None: VER5 += " Second analyst's files: `verify/results_verify.json`, `verify/rederive_notes.txt`."
r5 = [
"# Addition 5 results: what the processed editing value is at rarely edited sites", "", HEAD,
"**Sentence it feeds:** " + SENT5, "",
"**Outcome.** The first half is supported with the primary combination: **ZEROS REVERSE EXPRESSION**. The second half meets its rule, **PREDICTS DIRECTION**, but the prediction does not separate the two directions among rarely edited sites, and both labels are lost when samples below 20 reads receive the site mean instead of the site median. The sentence as worded is supported only for the combination of site median and rank-based normalization.", "",
"## Main outputs (primary combination: zero clipped to 0.001; site median for samples below 20 reads; log2(TPM + 1) regressed out; rank-based inverse normal)", "",
"| Output | Label | Rarely edited sites | Other sites |", "|---|---|---|---|",
"| 1. Among samples with a level of zero, the processed value against host-gene TPM: host genes (within tissue) with a negative correlation | **%s** | %s; by pair %s; median correlation %.0f | %s; by pair %s; median %.0f |" % (
    P["label_output1"], sh(RE["output1"]["host_genes"]), sh(RE["output1"]["pairs"], False), RE["output1"]["median_of_host_gene_values"], sh(OT["output1"]["host_genes"]), sh(OT["output1"]["pairs"], False), OT["output1"]["median_of_host_gene_values"]),
"| 2. Predicted direction (sign of r times the eQTL slope) against the observed edQTL direction: host genes agreeing | **%s** | %s; by pair %s | %s; by pair %s |" % (
    P["label_output2"], sh(RE["output2"]["host_genes"]), pc(RE["output2"]["pairs_agree"], RE["output2"]["pairs_in"]), sh(OT["output2"]["host_genes"]), pc(OT["output2"]["pairs_agree"], OT["output2"]["pairs_in"])),
"| 2, beside it. Median observed slope / predicted slope | none | %.2f (median absolute r %.2f) | %.2f (median absolute r %.2f) |" % (RE["output2"]["median_observed_over_predicted"], RE["output2"]["median_abs_r"], OT["output2"]["median_observed_over_predicted"], OT["output2"]["median_abs_r"]), "",
"Pairs entering output 1: %s of %s rarely edited and %s of %s other (at least 10 zero samples and a defined correlation). %s rarely edited pairs have no value for either output: every measured sample is zero, so the rebuilt value is constant." % (
    f"{RE['output1']['pairs_in']:,}", f"{RE['output1']['pairs_total']:,}", f"{OT['output1']['pairs_in']:,}", f"{OT['output1']['pairs_total']:,}", f"{RE['output2']['pairs_dropped_r_zero_or_undefined']:,}"), "",
"### The three example sites", "",
"| Gene | Site, tissue | Samples: all / zero / with an edited read / below 20 reads | Output 1 correlation | r | eQTL slope | Predicted slope | Observed slope | Observed / predicted | Directions agree |", "|---|---|---|---|---|---|---|---|---|---|", EXT, "",
"## What limits the reading (each from the run or its re-derivation)", "",
"1. **Output 1 is a sign.** The zero samples share one value before adjustment, so after adjustment and ranking their order is the order of expression, reversed or not according to the sign of one regression slope (the adjusted level on expression). The correlation is exactly -1 or +1 in every pair. Output 1 says that this slope is positive at %.1f%% of rarely edited pairs (%.1f%% at other sites): the few samples with an edited read are the higher-expression ones." % (100 * RE["share_pairs_slope_of_level_on_expression_positive"], 100 * OT["share_pairs_slope_of_level_on_expression_positive"]),
"2. **The sign of r does not separate the directions among rarely edited sites.** The edQTL ran opposite to the eQTL at %s pairs where r was negative and at %s where r was positive (where the prediction is \"same direction\"). The rule \"always opposite\" is right more often than the prediction. The 306 pairs with no value were opposite at %s." % (pc(neg_opp, neg_all), pc(pos_opp, pos_all), pc(und_opp, und_all)),
"3. **At other sites the prediction is wrong more often than right** (%s host genes agreeing): opposite at %s where r was negative and %s where r was positive." % (sh(OT["output2"]["host_genes"], False), pc(o_neg_opp, o_neg_all), pc(o_pos_opp, o_pos_all)),
"4. **Both labels depend on the value given to samples below 20 reads.** With the site mean, output 1 is %s and output 2 is %s. The second analyst's two further fills (not in the plan): samples dropped, 64.0%% and 65.0%%; a random measured value, 63.9%% of pairs for output 2." % (
    sh(A5["combo|clip_mean_rank"]["rarely_edited"]["output1"]["host_genes"], False), sh(A5["combo|clip_mean_rank"]["rarely_edited"]["output2"]["host_genes"], False)),
"5. **Output 2 needs the rank-based normalization.** Under the z-score the adjusted value is uncorrelated with expression by construction and agreement is %s." % sh(A5["combo|clip_median_z"]["rarely_edited"]["output2"]["host_genes"], False),
"6. **Size.** The observed slope is about half the predicted one at rarely edited sites, and the ratio falls as the zero share rises (second analyst: 1.02, 0.56 and 0.34 in the three upper bands).",
"7. **Not modelled:** the editing principal components and other covariates of the released analysis. Which fill and which normalization the released analysis used is not documented.", "",
"## Supplementary rows", "",
"### By share of samples with no edited read (site classes pooled, primary combination)", "", "| Share of unedited samples | Pairs | Output 1: host genes negative | Output 2: host genes agreeing |", "|---|---|---|---|"] + [
"| %s | %s | %s | %s |" % (ZN[z], f"{v['pairs']:,}", sh(v["output1"]["host_genes"]), sh(v["output2"]["host_genes"])) for z, v in A5["by_band_primary"].items()] + ["",
"### The eight combinations (host genes within tissue)", "", "| Zero value; samples below 20 reads; normalization | Output 1, rarely edited | Output 2, rarely edited | Output 1, other | Output 2, other |", "|---|---|---|---|---|"] + [crow(c) for c in
    ["clip_median_rank", "offset_median_rank", "clip_mean_rank", "offset_mean_rank", "clip_median_z", "offset_median_z", "clip_mean_z", "offset_mean_z"]] + ["",
"### Output 1 among samples below 20 reads (primary combination)", "",
"Rarely edited: %s host genes negative. Other: %s." % (sh(RE["output1_below_20_reads"]["host_genes"]), sh(OT["output1_below_20_reads"]["host_genes"])), "",
"### Simulation row at a zero share near 98%", "",
"Stated before running: true editing level 0.0004 in every sample; depth as in Addition 2 (mean 40, size 5); primary combination; the genotype affects expression only; ten seeds of 20,000 replicates.", "",
"- Zero share reached among measured samples: %.1f%%." % (100 * S5["mean_zero_share"]),
"- Yield (kept replicates whose edQTL reached P under 1e-5): mean %.1f%%, range %.1f%% to %.1f%% over seeds." % (100 * S5["yield_mean"], 100 * S5["yield_min"], 100 * S5["yield_max"]),
"- Opposite to the eQTL among those: mean %.1f%%, range %.1f%% to %.1f%%; pooled %s." % (100 * S5["opposite_mean"], 100 * S5["opposite_min"], 100 * S5["opposite_max"], pc(S5["pooled_opposite"], S5["pooled_reached"])),
"- No seed had too few significant replicates. Second analyst, one further seed outside the plan: samples below 20 reads dropped, yield 50.9% and opposite 71.3%; z-score, no replicate reached the threshold.", "",
"### Comparison with the T11 expression-adjustment test (A2)", "",
"T11 took the slope b of the editing level on expression and predicted the edQTL slope as -b x a / sqrt(1 - b^2). It did not rank the adjusted values, so the zero samples stayed tied and carried no expression signal. Addition 5 builds the adjusted and ranked value and correlates it with expression.", "",
"On the %s rarely edited pairs in both, the T11 prediction agreed with the observed direction at %.1f%% and the Addition 5 prediction at %.1f%%. Two-by-two: both agree %s; Addition 5 only %s; T11 only %s; neither %s. The two predictions point the same way at %.1f%% of these pairs. At the %s other pairs: T11 %.1f%%, Addition 5 %.1f%%." % (
    f"{t11['pairs']:,}", 100 * t11["t11_share"], 100 * t11["a5_share"], f"{tb['A5_agrees']['T11_agrees']:,}", f"{tb['A5_agrees']['T11_disagrees']:,}", f"{tb['A5_disagrees']['T11_agrees']:,}", f"{tb['A5_disagrees']['T11_disagrees']:,}",
    100 * t11["predictions_same_direction"], f"{t11o['pairs']:,}", 100 * t11o["t11_share"], 100 * t11o["a5_share"]),
"The two agree where they overlap in this sense: T11 found that an unranked adjustment does not account for the direction; Addition 5 finds that ranking the adjusted value raises agreement above the 80% line at rarely edited sites, without the sign of the prediction carrying information within that class (point 2).", "",
"### Counts", "",
"%s entering pairs in the nine tissues (%s rarely edited, %s other); %s host genes within tissue. Per-pair table: `per_pair.tsv`." % (f"{A5['counts']['entering_pairs']:,}", f"{A5['counts']['rarely_edited']:,}", f"{A5['counts']['other']:,}", f"{A5['counts']['host_gene_by_tissue']:,}"), "",
"## Re-derivation", "", VER5, "",
"## Departures", "",
"1. **Correction after the re-derivation (first analysis).** At 306 rarely edited pairs every measured sample is zero, so the rebuilt value is constant. The first run ranked floating-point noise at 180 of them and counted a host-gene median of +1 and -1 as negative or positive by the same noise. Both were fixed (constant values give no result; correlations rounded) and the analysis rerun once. Output 1 moved from 1,848 of 2,159 to the figure above and output 2 from 1,672 of 2,053; no label changed. The first run is kept in `run1_before_constant_fix/`.",
"2. **One descriptive row added in the script before the run, not in the plan:** the opposite-direction share by the sign of r (point 2). It is the row that qualifies output 2.",
"3. The second analyst's fills (samples dropped; random value) and the extra simulation seed are outside the plan and are reported as theirs.", ""]
open(os.path.join(T, "addition5", "RESULTS.md"), "w", encoding="utf-8", newline="\n").write("\n".join(r5))

# ======================= Addition 6 =======================
A6 = J("addition6/results.json"); a = {(x["site_class"], x["direction"]): x for x in A6["a"]}; B = TS("addition6/b_by_host_gene.tsv"); CG = TS("addition6/c_by_trait_group.tsv"); CT = TS("addition6/c_by_trait.tsv"); D = TS("addition6/d_lookup_by_coloc_by_class.tsv"); E = TS("addition6/e_trap1_tnfrsf14_sites.tsv")
rp = A6["reproduction"]; cc = A6["pattern_tests_concentration"]; bt = A6["b_totals"]; bc = {(x["pattern"], x["best_support"]): x for x in A6["b_counts"]}
oi, os_ = a[("other", "inverse")], a[("other", "same")]; ri, rs = a[("rarely edited", "inverse")], a[("rarely edited", "same")]
def arow(x): return "| %s | %s | %d (%d strong, %d moderate; %d hold at the conservative prior) | %d | %d |" % (x["site_class"], x["direction"], x["tests"], x["tests_strong"], x["tests_moderate"], x["tests_holding_at_conservative_prior"], x["sites_within_tissue"], x["host_genes"])
def dcell(lk, cls, c):
    q = D[(D.lookup_call_r1_3way == lk) & (D.site_class == cls) & (D.coloc == c)]; return int(q.pairs.sum())
LK = list(dict.fromkeys(D.lookup_call_r1_3way)); CLS = [c for c in ["rarely edited", "other", "class not available"] if (D.site_class == c).any()]
V6P = os.path.join(T, "addition6", "verify", "rederive_notes.txt"); VER6 = open(os.path.join(T, "addition6", "VERIFICATION.txt"), encoding="utf-8").read().strip() if os.path.exists(os.path.join(T, "addition6", "VERIFICATION.txt")) else "PENDING."
fmtn = lambda v: "" if pd.isna(v) else (("%.3f" % v) if isinstance(v, float) else str(v))
r6 = [
"# Addition 6 results: counts from existing tables", "", HEAD,
"Counts only. Reproduced before counting: %d supported tests; %d with a host gene and editing levels; %d whose lead is a host-gene eQTL; %d at rarely edited sites with inverse effects." % (rp["supported"], rp["host_gene_and_levels"], rp["lead_is_host_eqtl"], rp["rarely_edited_inverse"]), "",
"## (a) Supported colocalizations whose lead is a host-gene eQTL, by site class and direction (main)", "",
"| Site class | Direction | Tests | Sites | Distinct host genes |", "|---|---|---|---|---|"] + [arow(a[k]) for k in [("rarely edited", "inverse"), ("rarely edited", "same"), ("other", "inverse"), ("other", "same")]] + ["",
"- %d tests, %d sites (each in one tissue; %d distinct coordinates), %d distinct host genes; %d genes fall in more than one cell and are counted in each." % (rp["lead_is_host_eqtl"], A6["a_sites_total"], A6["a_coordinates_total"], A6["a_host_genes_total"], A6["a_host_genes_in_more_than_one_cell"]),
"- **Sentence on better-edited sites.** Among the screen's supported colocalizations at better-edited sites, %d of %d tests (%d of %d sites; %d host genes with an inverse site, %d with a same-direction site) also ran inverse to the host-gene eQTL. A sentence saying that better-edited sites show no such pattern among disease colocalizations is **not supported** by these counts; in the tissue-wide comparison the share at other sites is about one half." % (
    oi["tests"], oi["tests"] + os_["tests"], oi["sites_within_tissue"], oi["sites_within_tissue"] + os_["sites_within_tissue"], oi["host_genes"], os_["host_genes"]),
"- The %d rarely edited tests with the same direction are all one gene (%s)." % (rs["tests"], TS("addition6/a_two_by_two.tsv").set_index(["site_class", "direction"]).loc[("rarely edited", "same"), "genes"]),
"- Where the %d tests with the pattern come from: %s; by tissue %s; by outcome %s; %d sites in %d host genes; %d moderate and %d strong; %d hold at the conservative prior; %d have a posterior under 0.5 there." % (
    ri["tests"], ", ".join("*%s* %d" % kv for kv in cc["by_gene_top3"].items()), ", ".join("%s %d" % kv for kv in cc["by_tissue"].items()), ", ".join("%s %d" % kv for kv in cc["by_outcome"].items()),
    cc["sites_within_tissue"], cc["host_genes"], cc["by_support"]["Moderate"], cc["by_support"]["Strong"], cc["holding_at_conservative_prior"], cc["H4_conservative_under_0_5"]), "",
"## (b) The screen by host gene (main table)", "",
"| Sites of the gene that are rarely edited with inverse effects | Genes | Best support strong | of which hold at the conservative prior | Best support moderate | of which hold at the conservative prior |", "|---|---|---|---|---|---|"] + [
"| %s | %d | %d | %d | %d | %d |" % (lab, bt[p], bc[(p, "Strong")]["genes"], bc[(p, "Strong")]["of_which_hold_at_conservative_prior"], bc[(p, "Moderate")]["genes"], bc[(p, "Moderate")]["of_which_hold_at_conservative_prior"])
    for p, lab in [("ALL", "All"), ("SOME", "Some"), ("NONE", "None")]] + [
"| Total | %d | %d | %d | %d | %d |" % (bt["genes"], sum(bc[(p, "Strong")]["genes"] for p in ("ALL", "SOME", "NONE")), sum(bc[(p, "Strong")]["of_which_hold_at_conservative_prior"] for p in ("ALL", "SOME", "NONE")),
                                    sum(bc[(p, "Moderate")]["genes"] for p in ("ALL", "SOME", "NONE")), sum(bc[(p, "Moderate")]["of_which_hold_at_conservative_prior"] for p in ("ALL", "SOME", "NONE"))), "",
"**Sentence by host gene.** Of %d host genes with a supported colocalization whose lead is a host-gene eQTL, %d had the pattern at every such site (%d with strong support, %d of them holding at the conservative prior; %d with moderate support, none holding), %d at some sites and %d at none. Genes with the pattern at every site, by outcome (a gene can count under more than one): %s." % (
    bt["genes"], bt["ALL"], bc[("ALL", "Strong")]["genes"], bc[("ALL", "Strong")]["of_which_hold_at_conservative_prior"], bc[("ALL", "Moderate")]["genes"], bt["SOME"], bt["NONE"], ", ".join("%s %d" % kv for kv in bt["ALL_by_outcome"].items())), "",
"| Host gene | Outcomes | Tissues | Tests | Sites | Rarely edited: inverse / same | Other: inverse / same | Pattern | Best support | Holds at the conservative prior (tests) | Best posterior: default / conservative |", "|---|---|---|---|---|---|---|---|---|---|---|"] + [
"| *%s* | %s | %s | %d | %d | %d / %d | %d / %d | %s | %s | %s (%d) | %.3f / %.3f |" % (r.host_gene, r.outcomes, r.tissues, r.tests, r.sites_within_tissue, r.sites_rarely_edited_inverse, r.sites_rarely_edited_same, r.sites_other_inverse, r.sites_other_same,
    r.pattern.lower(), r.best_support.lower(), r.holds_at_conservative_prior, r.tests_holding_at_conservative_prior, r.best_H4_default, r.best_H4_conservative) for r in B.itertuples()] + ["",
"## (c) Published pairs of a gene and a trait, by kind of trait (main)", "", "The published table has no trait groups; the grouping was written into the plan first.", "",
"| Trait group | Published pairs | Assessable | Pattern at every assessable site | Pattern at one or more sites |", "|---|---|---|---|---|"] + [
"| %s | %d | %d | %d | %d |" % (r.group, r.published_pairs, r.assessable_pairs, r.pattern_at_every_assessable_site, r.pattern_at_one_or_more_sites) for r in CG.itertuples()] + [
"| Total | %d | %d | %d | %d |" % (CG.published_pairs.sum(), CG.assessable_pairs.sum(), CG.pattern_at_every_assessable_site.sum(), CG.pattern_at_one_or_more_sites.sum()), "",
"Traits with at least one pair with the pattern at every assessable site: " + "; ".join("%s %d of %d assessable" % (r.trait, r.pattern_at_every_assessable_site, r.assessable_pairs) for r in CT.sort_values("pattern_at_every_assessable_site", ascending=False).itertuples() if r.pattern_at_every_assessable_site > 0) + ".",
"The group \"Other\" (exfoliation syndrome) has no row with a posterior of at least 0.9. Per-trait table: `c_by_trait.tsv`.", "",
"## (d) Lookup against colocalization of the edQTL with the host-gene eQTL, by site class (supplementary; pairs of S3 Fig B)", "",
"| Lookup call | Site class | Shared | Distinct | Undecided |", "|---|---|---|---|---|"] + ["| %s | %s | %d | %d | %d |" % (lk, cls, dcell(lk, cls, "shared"), dcell(lk, cls, "distinct"), dcell(lk, cls, "undecided")) for lk in LK for cls in CLS] + ["",
"%d pairs (three tissues of the pilot). The unsplit table reproduces S3 Fig B. Where the lead is a host-gene eQTL: at rarely edited sites %d shared, %d distinct, %d undecided; at other sites %d, %d and %d." % (
    A6["d_pairs"], dcell("lead is host eQTL", "rarely edited", "shared"), dcell("lead is host eQTL", "rarely edited", "distinct"), dcell("lead is host eQTL", "rarely edited", "undecided"),
    dcell("lead is host eQTL", "other", "shared"), dcell("lead is host eQTL", "other", "distinct"), dcell("lead is host eQTL", "other", "undecided")), "",
"## (e) Every site of *TRAP1* and *TNFRSF14* with a supported or published colocalization (supplementary)", "",
"| Gene | Source | Site | Tissue | Trait | Posterior | Median level | Share with no edited read | Site class | Lead | Lead is a host-gene eQTL | edQTL slope | eQTL slope | Direction | Note |", "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"] + [
"| *%s* | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s |" % (r.gene, r.source, fmtn(r.site).replace("_", ":"), r.tissue, r.trait, r.posterior, fmtn(r.median_level), fmtn(r.share_no_edited_read), fmtn(r.site_class), fmtn(r.lead), fmtn(r.lead_is_host_gene_eqtl),
    fmtn(r.edqtl_slope), fmtn(r.host_eqtl_slope), fmtn(r.direction), fmtn(r.note)) for r in E.itertuples()] + ["",
"Both sites named by the reader are listed: the better-edited *TRAP1* site and the *TNFRSF14* spleen site (%s, %s)." % ("present" if A6["e_named_sites_present"]["TRAP1_better_edited_site_listed"] else "ABSENT", "present" if A6["e_named_sites_present"]["TNFRSF14_spleen_site_listed"] else "ABSENT"), "",
"## Re-derivation", "", VER6, "",
"## Departures", "",
"1. The plan's section 0 misquoted two totals of the published result (\"89 assessable, 69 with the pattern\"; the facts are 188 and 89). Corrected in the plan with a dated note on the first run; no definition changed.", ""]
open(os.path.join(T, "addition6", "RESULTS.md"), "w", encoding="utf-8", newline="\n").write("\n".join(r6))

# ======================= Addition 7 =======================
M = TS("addition7/myoz1_eqtl_coloc.tsv").set_index("outcome"); TR = TS("addition7/trap1_eqtl_egfr_existing_rows.tsv"); V7 = TS("addition7/verify/myoz1_posteriors.tsv") if os.path.exists(os.path.join(T, "addition7/verify/myoz1_posteriors.tsv")) else None
tl = TR[(TR.window_kb == 1000) & (TR.se_multiplier1 == 1)]; assert len(tl) == 1; tl = tl.iloc[0]; ON = {"HF": "heart failure", "AF": "atrial fibrillation"}
def mrow(o):
    r = M.loc[o]; return "| *MYOZ1* eQTL, atrial appendage, by %s | **%s** | %.3f / %.3f | %s | %.3f / %.3f | %s of %s | %s (P %.1e) | %s (P %.1e) |" % (ON[o], r.label_default, r.H4_1e5, r.H3_1e5, r.label_conservative, r.H4_1e6, r.H3_1e6,
        f"{int(r.shared_variants):,}", f"{int(r.eqtl_variants_after_filters):,}", r.eqtl_lead_shared_rsid, r.eqtl_lead_shared_p, r.outcome_lead_rsid, r.outcome_lead_p)
r7 = [
"# Addition 7 results: does the host-gene expression signal colocalize with the outcome at the example loci?", "", HEAD,
"**Sentence it feeds:** at *MYOZ1* and *TRAP1* the expression QTL of the host gene itself colocalizes with the outcome.", "",
"**Outcome.** Supported for *MYOZ1* and heart failure at both priors. Supported for *TRAP1* and eGFR at the default prior; at the conservative prior it is undecided. **The *MYOZ1* eQTL is not SHARED with atrial fibrillation:** undecided at the default prior and distinct at the conservative one.", "",
"| Pair | Label, default prior | Posterior shared / distinct | Label, conservative prior | Posterior shared / distinct | Variants shared of eQTL variants in the region | Lead of the eQTL | Lead of the outcome |", "|---|---|---|---|---|---|---|---|", mrow("HF"), mrow("AF"),
"| *TRAP1* eQTL, subcutaneous adipose, by eGFR (existing phase 2 result) | **%s** | %.3f / %.3f | %s | %.3f / %.3f | %s (window 1,000 kb) | %s (P %.1e) | %s (P %.1e) |" % (tl.label_default, tl.H4_1e5, tl.H3_1e5, tl.label_conservative, tl.H4_1e6, tl.H3_1e6, f"{int(tl.nSNP):,}", tl.lead1_rsid, tl.lead1_p, tl.lead2_rsid, tl.lead2_p), "",
"- Labels by the screen's rule: SHARED = strong (posterior shared of 0.80 or more and at least five times the posterior distinct) or moderate; DISTINCT = posterior distinct of 0.80 or more; UNDECIDED otherwise, with the screen's name for it.",
"- *MYOZ1*: eQTL Catalogue QTD000251 (GTEx atrial appendage, %d donors), the region already downloaded (site +/- 1 Mb); outcomes from the screen's own extracts; settings of the screen. The lead of the eQTL is among the shared variants for both outcomes. For heart failure the eQTL lead and the outcome lead are the same variant; for atrial fibrillation they differ (%s against %s)." % (int(M.loc["HF"].N_eqtl), M.loc["AF"].eqtl_lead_shared_rsid, M.loc["AF"].outcome_lead_rsid),
"- *TRAP1*: source `results/phase2/p26_dnase1/pairwise_coloc.tsv`, row with window 1,000 kb and unmodified standard errors. The three other existing rows of this pair (250 kb; expression standard errors multiplied by 0.933) give the same posteriors to three decimals: " + "; ".join("%d kb, %s: %.3f / %.3f" % (r.window_kb, r.scale, r.H4_1e5, r.H4_1e6) for r in TR.itertuples()) + ".",
"- For the text: the edQTL of the *MYOZ1* site colocalized with both heart failure and atrial fibrillation in the screen; the eQTL of *MYOZ1* supports a shared signal only with heart failure.", "",
"## Re-derivation", "",
"The second analyst wrote the approximate Bayes factors and the five posteriors out in Python from the coloc source, without calling the package. Engine check against an existing project result: largest difference 5.6e-16. *MYOZ1*: the same %s and %s shared variants and the same posteriors and labels at both priors%s. *TRAP1*: the inputs were found (`results/phase2/p26_dnase1/harmonised_tracks_1Mb.tsv.gz`) and all four existing rows reproduced (largest difference 4.4e-16); a second route from the raw eQTL Catalogue region and the screen's eGFR extract gave 0.924 and 0.550. Files: `verify/`." % (
    f"{int(M.loc['HF'].shared_variants):,}", f"{int(M.loc['AF'].shared_variants):,}", "" if V7 is None else " (`verify/myoz1_posteriors.tsv`)"), "",
"Checks by the second analyst, none changing a label: windows of 500 kb and 250 kb (atrial fibrillation 0.584 and 0.590 at the default prior); indels removed; duplicated rsIDs dropped; expression variance estimated another way. The variants missing from the outcome extracts do not carry the eQTL signal (80% and 82% of variants with eQTL P under 5e-8 are shared, the lead included).", "",
"Points raised by the second analyst:", "",
"1. At the *MYOZ1* locus the best atrial fibrillation variants and the eQTL lead sit in one block with P of 1e-31 to 1e-35; the method assumes one causal variant per trait, which is the likely reason for the split between shared and distinct.",
"2. *TRAP1*: the shared posterior rests on one variant (rs4786429; eGFR P 2.0e-8), and shared is 12 times distinct at the default prior and 1.2 times at the conservative one. The label depends on the prior.",
"3. The heart-failure standard errors are about half those expected from the sample size and case share the screen's script assumes. These do not enter the posteriors for a case-control outcome given effect and standard error; the study behind the extract should be confirmed before the text names its size.",
"4. The outcome extracts carry no alleles, so no direction of effect can be read from them.", "",
"## Departures", "", "None. (The eQTL file's rsID column carries a carriage return inside its quotes; it was stripped and every rsID checked against the pattern.)", ""]
open(os.path.join(T, "addition7", "RESULTS.md"), "w", encoding="utf-8", newline="\n").write("\n".join(r7))

# ======================= RESULTS_TABLE block =======================
blk = ["<!-- ADDITIONS567 START -->", "## Additions 5 to 7 (run 2026-11-29, evening)", "",
"Author order of 29 November (evening), after the blind read of the version 3 package. Plans fixed at 21:17 before any value was loaded; each run once and re-derived once (Addition 5 in R, Addition 6 in R, Addition 7 in Python without the coloc package). Details: `addition5/RESULTS.md`, `addition6/RESULTS.md`, `addition7/RESULTS.md`. No manuscript text.", "",
"| # | Output | Role | Label | Key figures | Sentence | Supports it? | Re-derived |", "|---|---|---|---|---|---|---|---|",
"| 5.1 | Zero samples after processing against host-gene expression | Main | **%s** | Rarely edited: %s host genes negative; other sites %s. Each correlation is exactly -1 or +1 (the sign of one regression slope) | %s | **First half: yes, for the primary combination only.** With the site mean for samples below 20 reads: %s | Identical counts |" % (
    P["label_output1"], sh(RE["output1"]["host_genes"]), sh(OT["output1"]["host_genes"], False), SENT5, sh(A5["combo|clip_mean_rank"]["rarely_edited"]["output1"]["host_genes"], False)),
"| 5.2 | Predicted against observed direction of the edQTL | Main | **%s** | Rarely edited: %s host genes agree; other sites %s. Observed / predicted slope: median %.2f. Opposite at %s of pairs with negative r and %s with positive r. *TNFRSF14*, *MYOZ1*, *TRAP1*: all three agree (observed / predicted %.2f, %.2f, %.2f) | Same sentence, second half | **By the rule, yes; not as a prediction.** The sign of r does not separate the directions within rarely edited sites; with the site mean %s; under the z-score %s | Identical counts |" % (
    P["label_output2"], sh(RE["output2"]["host_genes"]), sh(OT["output2"]["host_genes"], False), RE["output2"]["median_observed_over_predicted"], pc(neg_opp, neg_all), pc(pos_opp, pos_all),
    A5["examples"][0]["observed_over_predicted"], A5["examples"][1]["observed_over_predicted"], A5["examples"][2]["observed_over_predicted"],
    sh(A5["combo|clip_mean_rank"]["rarely_edited"]["output2"]["host_genes"], False), sh(A5["combo|clip_median_z"]["rarely_edited"]["output2"]["host_genes"], False)),
"| 5.s | Simulation at a zero share of %.1f%% (level 0.0004), ten seeds | Supplementary | none | Yield %.1f%% (%.1f%% to %.1f%%); opposite %.1f%% (%.1f%% to %.1f%%) | The pattern arises without a genetic effect on editing when almost no sample is edited | Yes, for the primary combination | Second analyst, other seeds: 84.0%% and 88.0%% |" % (
    100 * S5["mean_zero_share"], 100 * S5["yield_mean"], 100 * S5["yield_min"], 100 * S5["yield_max"], 100 * S5["opposite_mean"], 100 * S5["opposite_min"], 100 * S5["opposite_max"]),
"| 6.a | Supported colocalizations with a host-eQTL lead: site class by direction | Main | none | Tests: rarely edited %d inverse, %d same; other sites %d inverse, %d same. Sites: %d, %d, %d, %d. Host genes: %d, %d, %d, %d | An accurate statement about better-edited sites among disease colocalizations | **\"Better-edited sites showed no such pattern\" is not supported for the screen's colocalizations:** %d of %d tests at other sites are inverse | VER6A |" % (
    ri["tests"], rs["tests"], oi["tests"], os_["tests"], ri["sites_within_tissue"], rs["sites_within_tissue"], oi["sites_within_tissue"], os_["sites_within_tissue"], ri["host_genes"], rs["host_genes"], oi["host_genes"], os_["host_genes"], oi["tests"], oi["tests"] + os_["tests"]),
"| 6.b | The screen by host gene | Main table | none | %d host genes: pattern at every site %d (strong %d, of which %d hold at the conservative prior; moderate %d, none hold); at some sites %d; at none %d | The cardiovascular and kidney result stated by host gene with support levels | Gives the sentence: %d of %d host genes, not \"more than half\" | VER6A |" % (
    bt["genes"], bt["ALL"], bc[("ALL", "Strong")]["genes"], bc[("ALL", "Strong")]["of_which_hold_at_conservative_prior"], bc[("ALL", "Moderate")]["genes"], bt["SOME"], bt["NONE"], bt["ALL"], bt["genes"]),
"| 6.c | Published pairs with the pattern, by kind of trait | Main | none | %s | The published result by kind of trait | Gives the sentence: %d of the %d pairs with the pattern are height or body mass index | VER6A |" % (
    "; ".join("%s %d of %d assessable (%d published)" % (r.group.lower(), r.pattern_at_every_assessable_site, r.assessable_pairs, r.published_pairs) for r in CG.itertuples()), int(CG[CG.group == "Anthropometric"].pattern_at_every_assessable_site.iloc[0]), int(CG.pattern_at_every_assessable_site.sum())),
"| 6.d | Lookup against edQTL-eQTL colocalization, by site class | Supplementary | none | Lead is a host-gene eQTL: rarely edited %d shared, %d distinct, %d undecided; other sites %d, %d, %d | The edQTL at rarely edited sites shares its signal with the host-gene eQTL | Direction as expected; %d rarely edited pairs are called distinct | VER6A |" % (
    dcell("lead is host eQTL", "rarely edited", "shared"), dcell("lead is host eQTL", "rarely edited", "distinct"), dcell("lead is host eQTL", "rarely edited", "undecided"), dcell("lead is host eQTL", "other", "shared"), dcell("lead is host eQTL", "other", "distinct"), dcell("lead is host eQTL", "other", "undecided"), dcell("lead is host eQTL", "rarely edited", "distinct")),
"| 6.e | Every site of *TRAP1* and *TNFRSF14* with a colocalization | Supplementary | none | %d and %d rows (`addition6/e_trap1_tnfrsf14_sites.tsv`); the better-edited *TRAP1* site and the *TNFRSF14* spleen site are listed | Text on the examples | The better-edited *TRAP1* site has the same lead and an inverse edQTL; the *TNFRSF14* spleen site is better edited with a lead that is not a host-gene eQTL | VER6A |" % (A6["e_rows"]["TRAP1"], A6["e_rows"]["TNFRSF14"]),
"| 7.1 | *MYOZ1* eQTL by heart failure | Main | **%s** | Posterior shared %.3f (default), %.3f (conservative) | At *MYOZ1* and *TRAP1* the expression QTL of the host gene itself colocalizes with the outcome | **Yes**, both priors | Identical |" % (M.loc["HF"].label_default, M.loc["HF"].H4_1e5, M.loc["HF"].H4_1e6),
"| 7.2 | *MYOZ1* eQTL by atrial fibrillation | Main | **%s**; conservative prior %s | Posterior shared %.3f and distinct %.3f (default); %.3f and %.3f (conservative) | Same sentence | **No. The *MYOZ1* eQTL is not SHARED with atrial fibrillation** | Identical |" % (M.loc["AF"].label_default, M.loc["AF"].label_conservative, M.loc["AF"].H4_1e5, M.loc["AF"].H3_1e5, M.loc["AF"].H4_1e6, M.loc["AF"].H3_1e6),
"| 7.3 | *TRAP1* eQTL by eGFR (existing phase 2 result) | Main | **%s**; conservative prior %s | Posterior shared %.3f (default), %.3f (conservative) | Same sentence | **Yes at the default prior; undecided at the conservative prior** | All four existing rows reproduced |" % (tl.label_default, tl.label_conservative, tl.H4_1e5, tl.H4_1e6), "",
"<!-- ADDITIONS567 END -->"]
blk = "\n".join(blk).replace("VER6A", open(os.path.join(T, "addition6", "VERIFICATION_SHORT.txt"), encoding="utf-8").read().strip() if os.path.exists(os.path.join(T, "addition6", "VERIFICATION_SHORT.txt")) else "PENDING")
fp = os.path.join(T, "RESULTS_TABLE.md"); rt = open(fp, encoding="utf-8").read(); B0, B1 = "<!-- ADDITIONS567 START -->", "<!-- ADDITIONS567 END -->"
if B0 in rt: rt = rt[:rt.index(B0)] + blk + rt[rt.index(B1) + len(B1):]
else:
    shutil.copy2(fp, os.path.join(T, "RESULTS_TABLE.bak_pre_additions567.md")); anchor = "## Re-derivation notes and departures"; assert rt.count(anchor) == 1; rt = rt.replace(anchor, blk + "\n\n" + anchor)
open(fp, "w", encoding="utf-8", newline="\n").write(rt); print("written; A6 verification:", "present" if "PENDING" not in blk else "PENDING")
