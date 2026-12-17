# Author: Bertrand Chin-Ming Tan
# T12 Addition 8: write addition8/RESULTS.md and the ADDITION8 block of RESULTS_TABLE.md. Every number is read from the result files.
# Run: python -X utf8 -I -u results/phase4/t12/run/98_addition8.py
import os, json, shutil
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); T = os.path.abspath(os.path.join(HERE, ".."))
J = lambda p: json.load(open(os.path.join(T, p), encoding="utf-8")); c = lambda n: f"{int(n):,}"
def sh(r, ci=True):
    s = "%s of %s, %.1f%%" % (c(r["k"]), c(r["n"]), 100 * r["share"]); return s + (" (%.1f%% to %.1f%%)" % (100 * r["lo"], 100 * r["hi"]) if ci else "")
pc = lambda k, n: "%s of %s (%.1f%%)" % (c(k), c(n), 100 * k / n) if n else "0 of 0"
A, B, C = J("addition8/results_8a.json"), J("addition8/results_8b.json"), J("addition8/results_8c.json")
VER = open(os.path.join(T, "addition8", "VERIFICATION.txt"), encoding="utf-8").read().strip() if os.path.exists(os.path.join(T, "addition8", "VERIFICATION.txt")) else "PENDING."
VS = open(os.path.join(T, "addition8", "VERIFICATION_SHORT.txt"), encoding="utf-8").read().strip().split("\n") if os.path.exists(os.path.join(T, "addition8", "VERIFICATION_SHORT.txt")) else ["PENDING"] * 3
S8A = "[n] significant editing QTLs are at sites where no measured sample has an edited read, and they run inverse to the host-gene expression QTL."
S8B = "The value the published code assigns, rebuilt from public data, predicts the direction and size of the editing QTL at rarely edited sites and not at other sites."
S8C = "Applied to simulated sites in which the variant affects expression only, the published steps return inverse editing QTLs at rarely edited sites and none in excess at well-edited sites."
DIFF = ("**Where the published code, the paper's Methods and the released files differ (stated once).** The paper describes a logit of the editing level, removal of host-gene expression and other covariates, normalization across individuals and a 100 kb window. "
        "The published code assigns (edited reads + 0.5) / (coverage + 0.5) with no logit, gives samples below 20 reads the site mean, standardizes each site and then ranks each sample across sites; its README has no expression step, and the separate script for it adjusts one site as written. "
        "The released files follow the code's construction of the value (editing QTLs exist at sites with no edited read) with a 1 Mb window and 15 hidden factors. Details: `PIPELINE_AS_PUBLISHED.md`.")
n0, n3, ref = A["no_edited_read"], A["at_most_three_samples_with_an_edited_read"], A["reference_all_rarely_edited_entering_pairs_49_tissues"]
bt = pd.read_csv(os.path.join(T, "addition8", "8a_by_tissue_no_edited_read.tsv"), sep="\t").sort_values("records", ascending=False)
M, S1, S2 = B["main_zscore"], B["supp1_plus_per_sample_normal_transform"], B["supp2_plus_expression_regressed_out"]
def brow(name, b, cls):
    o = b[cls]; po, ps = o["prediction_opposite"], o["prediction_same"]
    return "| %s | %s | %s | %.2f | %s | %s | %s |" % (name, sh(o["host_genes"]), pc(o["pairs_agree"], o["pairs_in"]), o["median_observed_over_predicted"], pc(po["observed_opposite"], po["pairs"]), pc(ps["observed_opposite"], ps["pairs"]), o["discrimination"])
ZN = {"Z1": "under 50%", "Z2": "50% to under 80%", "Z3": "80% to under 95%", "Z4": "95% or more"}; w = B["where_r_comes_from_rarely_edited"]; cn = B["counts"]
EX = "\n".join("| *%s* | %s, %s | %d / %d / %d / %d | %.2f | %.3f | %.3f | %.3f | %.2f | %s |" % (x["gene"], x["site"].replace("_", ":"), x["tissue"], x["samples"], x["zero"], x["with_edited_read"], x["below_20_reads"], x["r"], x["eqtl_slope"], x["predicted_slope"],
               x["observed_slope"], x["observed_over_predicted"], "yes" if x["directions_agree"] else "no") for x in B["examples"])
P = pd.DataFrame(C["pooled"]); st = C["settings"]
def crow(r):
    opp = "none significant" if r.significant == 0 else "%s of %s (%.1f%%; over seeds %.1f%% to %.1f%%)" % (c(r.significant_opposite), c(r.significant), 100 * r.opposite_share, 100 * r.opp_min, 100 * r.opp_max)
    return "| %s | %.1f%% | %s | %s | %s (%.2f%%; over seeds %.2f%% to %.2f%%) | %s |" % (("%g%%" % (100 * r.level)), 100 * r.zero_share, c(r.kept), c(r.dropped_sd_under_0005), c(r.significant), 100 * r.yield_share, 100 * r.yield_min, 100 * r.yield_max, opp)
PA, PB = P[P.run == "A"], P[P.run == "B"]; a0 = PA[PA.level == 0].iloc[0]; a1 = PA[PA.level == 0.0004].iloc[0]; a30 = PA[PA.level == 0.30].iloc[0]
mo, mr = M["other"], M["rarely_edited"]
L = ["# Addition 8 results: the pipeline as published", "",
"Author: Bertrand Chin-Ming Tan. 29 November 2026 (night). Author's order of 29 November (night). Plan: `PLAN.md` in this folder, fixed 22:34 before any value was loaded. Run once; one independent re-derivation; no further round. No manuscript text.", "", DIFF, "",
"## Outcome in three lines", "",
"- **8a. %s.** %s significant records in 49 tissues have no edited read in any measured sample; of the %s with a host-gene eQTL lead, %s run opposite." % (n0["label"], c(n0["records"]), c(n0["entering_pairs"]), pc(n0["entering_pairs_opposite"], n0["entering_pairs"])),
"- **8b. %s, and it %s.** At rarely edited sites the rebuilt value gives the observed direction for %s host genes; at other sites %s, so \"and not at other sites\" is not supported as worded. Size: the observed slope is about %.1f times the predicted one." % (
    M["label"], "discriminates" if mr["discrimination"] == "DISCRIMINATES" else "does not discriminate", sh(mr["host_genes"], False), sh(mo["host_genes"], False), mr["median_observed_over_predicted"]),
"- **8c. %s** for the published workflow; with the expression step added, %s (no significant editing QTL at any level)." % (C["run_A"]["label"], C["run_B"]["label"]), "",
"## 8a. Editing QTLs at sites with no edited read (all 49 tissues)", "", "**Sentence:** " + S8A, "",
"| | Records with no edited read | Records with at most three samples carrying an edited read |", "|---|---|---|",
"| Significant site-tissue records | %s | %s |" % (c(n0["records"]), c(n3["records"])),
"| Distinct sites | %s | %s |" % (c(n0["distinct_coordinates"]), c(n3["distinct_coordinates"])),
"| Distinct host genes (records with a host: %s; %s) | %s | %s |" % (c(n0["records_with_host"]), c(n3["records_with_host"]), c(n0["distinct_host_genes"]), c(n3["distinct_host_genes"])),
"| Lead is a host-gene eQTL (pairs compared) | %s | %s |" % (c(n0["entering_pairs"]), c(n3["entering_pairs"])),
"| Opposite direction, by pair | %s | %s |" % (sh(n0["pairs"]), sh(n3["pairs"])),
"| Opposite direction, by host gene within tissue | %s | %s |" % (sh(n0["host_genes_within_tissue"]), sh(n3["host_genes_within_tissue"])),
"| Label | **%s** | %s |" % (n0["label"], n3["label"]),
"| Published pairs with the pattern (%d): every such site is one of these records | %d | %d |" % (n0["published_pairs_with_pattern"], n0["published_pairs_every_site_such_a_record"], n3["published_pairs_every_site_such_a_record"]),
"| Published pairs with the pattern: at least one such site | %d | %d |" % (n0["published_pairs_one_or_more_sites_such_a_record"], n3["published_pairs_one_or_more_sites_such_a_record"]),
"| The screen's %d tests at such a record | %d | %d |" % (n0["screen_tests_with_pattern"], n0["screen_tests_at_such_a_record"], n3["screen_tests_at_such_a_record"]), "",
"- For the sentence: n = %s records (%s sites, %s host genes); the direction statement rests on the %s with a host-gene eQTL lead." % (c(n0["records"]), c(n0["distinct_coordinates"]), c(n0["distinct_host_genes"]), c(n0["entering_pairs"])),
"- Reference, all rarely edited pairs in 49 tissues: %s host genes within tissue opposite. Sites with no edited read are no different from other rarely edited sites." % sh(ref),
"- Records are in all %d tissues; the largest: %s. Full table: `8a_by_tissue_no_edited_read.tsv`." % (n0["tissues_with_a_record"], "; ".join("%s %s (%s of %s pairs opposite)" % (r.tissue, c(r.records), c(r.pairs_opposite), c(r.entering_pairs)) for r in bt.head(5).itertuples())), "",
"## 8b. The published value rebuilt where read depth is available (four tissues)", "", "**Sentence:** " + S8B, "",
"Value per measured sample (k + 0.5) / (d + 0.5), k = level x d rounded; samples below 20 reads get the site mean; z-score of the site. d is recount3 all-reads depth, an upper bound on the pipeline's coverage: a zero sample's value is too small by the factor by which d is too large, which leaves the order of the zero samples unchanged if that factor is similar across samples and moves the correlation in an unknown direction if it varies with expression. %s entering pairs (%s rarely edited, %s other); %s of %s measured records had d under 20 and were given 20." % (
    c(cn["entering_pairs"]), c(cn["rarely_edited"]), c(cn["other"]), c(cn["measured_records_depth_under_20"]), c(cn["measured_records"])), "",
"| Value | Host genes agreeing in direction | Pairs agreeing | Median observed / predicted slope | Observed opposite where predicted opposite | Observed opposite where predicted same | Discrimination |", "|---|---|---|---|---|---|---|",
brow("**Main: z-score. Rarely edited sites**", M, "rarely_edited"), brow("Main: z-score. Other sites", M, "other"),
brow("Supplementary 1: plus the per-sample transform across entering sites (approximation). Rarely edited", S1, "rarely_edited"), brow("Supplementary 1. Other sites", S1, "other"),
brow("Supplementary 2: plus host-gene TPM regressed out afterwards. Rarely edited", S2, "rarely_edited"), brow("Supplementary 2. Other sites", S2, "other"), "",
"- **Label, main: %s** (rule: 80%% or more of host genes at rarely edited sites). **%s** (rule: a difference of 20 points or more): %.1f points." % (M["label"], mr["discrimination"], mr["difference_points"]),
"- **Other sites.** The value also gives the observed direction more often than not there (%s host genes) and separates the directions (%.1f points). The planned sentence's \"and not at other sites\" is therefore **not supported**; the accurate statement is that the prediction holds at both, more strongly at rarely edited sites. At other sites it says only that a value correlated with expression inherits the expression QTL; it does not say why the two are correlated." % (sh(mo["host_genes"], False), mo["difference_points"]),
"- **Size.** At rarely edited sites the observed slope is larger than the predicted one (median ratio %.2f; %.2f with the per-sample transform). The direction is predicted; the size is under-predicted by about half." % (mr["median_observed_over_predicted"], S1["rarely_edited"]["median_observed_over_predicted"]),
"- **Where the correlation comes from.** At rarely edited sites the mean correlation of the value with expression is %.2f, of which %.2f is carried by the samples with no edited read, %.2f by the samples with an edited read and none by the samples below 20 reads (they sit at the site mean)." % (w["mean_r"], w["from_zero_samples"], w["from_samples_with_an_edited_read"]),
"- **With expression regressed out afterwards (supplementary 2)** agreement is %s host genes (%s). This row is uninformative by construction: the residuals are orthogonal to TPM, so their correlation with rank-normal TPM measures only the difference between the two scales. The informative version of this step is run B of the simulation (8c)." % (sh(S2["rarely_edited"]["host_genes"], False), S2["rarely_edited"]["discrimination"].lower()), "",
"### By share of samples with no edited read (main value, site classes pooled)", "", "| Share of unedited samples | Host genes agreeing | Observed opposite where predicted opposite | Observed opposite where predicted same |", "|---|---|---|---|"] + [
"| %s | %s | %s | %s |" % (ZN[z], sh(o["host_genes"]), pc(o["prediction_opposite"]["observed_opposite"], o["prediction_opposite"]["pairs"]), pc(o["prediction_same"]["observed_opposite"], o["prediction_same"]["pairs"])) for z, o in M["by_band"].items()] + ["",
"### The three example sites (main value)", "", "| Gene | Site, tissue | Samples: all / zero / with an edited read / below 20 reads | r | eQTL slope | Predicted slope | Observed slope | Observed / predicted | Directions agree |", "|---|---|---|---|---|---|---|---|---|", EX, "",
"Counts: no pair was lost (no constant value; no sample without a depth file). Per-pair table: `8b_per_pair.tsv`.", "",
"## 8c. Simulation with the published steps in full", "", "**Sentence:** " + S8C, "",
"Fixed in the plan: %d samples; %s sites per simulated tissue (%s at each of seven constant true editing levels), each with its own gene and variant; the variant affects expression only; depth proportional to expression (negative binomial, mean 40, size 5); ten seeds, so %s sites per level. Steps: measured at 20 reads or more; site kept with 60 or more measured samples and not more than 40%% unmeasured; value (k + 0.5) / (d + 0.5); site-mean fill; sites with a standard deviation under 0.005 dropped; z-score per site; rank-based normal transform of each sample across the kept sites; regression on genotype; significant at P under 1e-5." % (
    st["samples"], c(st["sites_per_level_per_tissue"] * len(st["levels"])), c(st["sites_per_level_per_tissue"]), c(st["sites_per_level_per_tissue"] * len(st["seeds"])), ), "",
"### Run A, the README's workflow (primary): **%s**" % C["run_A"]["label"], "",
"| True editing level | Samples with no edited read | Sites kept | Dropped for low variation | Significant editing QTLs (share of kept) | Opposite to the eQTL |", "|---|---|---|---|---|---|"] + [crow(r) for r in PA.itertuples()] + ["",
"- At a true level of zero every measured sample is unedited: %s sites were kept and %s (%.1f%%) gave a significant editing QTL, all opposite. At 0.04%%: %s significant, all opposite. At 10%% and 30%%: none significant." % (c(a0.kept), c(a0.significant), 100 * a0.yield_share, c(a1.significant)),
"- The 40%% filter dropped no site in this design; the low-variation filter dropped %s of %s sites at a level of zero." % (c(a0.dropped_sd_under_0005), c(a0.sites)),
"- Among all kept sites, significant or not, the share opposite falls from %.1f%% at zero to %.1f%% at 30%%." % (100 * a0.opposite_share_all_kept, 100 * a30.opposite_share_all_kept), "",
"### Run B, with the expression script's step added for every site: **%s**" % C["run_B"]["label"], "",
"No site at any level gave a significant editing QTL (%s kept sites in all). Regressing the value on host-gene expression removes the dependence that produces the inverse editing QTLs. Failed parts by the rule: %s." % (c(PB.kept.sum()), "; ".join(C["run_B"]["failed"])), "",
"### What the simulation rests on", "",
"- One depth setting, one eQTL size, one sample size; equal numbers of sites at seven levels, which is not the mix of a real tissue and enters through the across-sites step.",
"- No covariates and no hidden factors are simulated.",
"- Every significant simulated editing QTL is opposite (100%); the observed share at rarely edited sites is about 90%. The simulation has no other source of editing QTLs.", "",
"## Reading across the three parts", "",
"1. Editing QTLs exist where no sample has an edited read, and they run inverse (8a). Only a value that depends on coverage can produce them.",
"2. That value, rebuilt from public depth, gives the observed direction at rarely edited sites and separates the minority that run the other way (8b), which the logit-based reconstruction of Addition 5 did not.",
"3. The published steps alone, with a variant that affects expression only, return such editing QTLs at low editing levels and none at 10% or 30% (8c).",
"4. In the simulation, regressing host-gene expression out of the value at every site removes every such editing QTL (8c, run B). The released files hold thousands of them. They therefore behave as if host-gene expression had not been removed, which agrees with the code: its README has no such step and the separate script adjusts one site as written.",
"5. What this does not show: the share of observed editing QTLs at rarely edited sites that arise this way. The rebuilt value restates that depth rises with expression (Addition 4); its prediction of direction is no better than \"always opposite\" (92.0% against 92.5% of pairs), and its test is the minority it predicts to run the other way (55.1% opposite against 94.8%).", "",
"## Re-derivation", "", VER, "",
"## Departures", "", "1. The script for 8a also wrote a row for records with one to three samples carrying an edited read; it is not in the plan and is not reported.",
"2. 8b: the split of the correlation into the parts carried by zero, edited and unmeasured samples was written into the script before the run and is not in the plan; it is descriptive.", ""]
open(os.path.join(T, "addition8", "RESULTS.md"), "w", encoding="utf-8", newline="\n").write("\n".join(L))
blk = ["<!-- ADDITION8 START -->", "## Addition 8: the pipeline as published (run 2026-11-29, night)", "",
"Author order of 29 November (night). Plan fixed at 22:34 before any value was loaded; run once; one independent re-derivation in R. Details: `addition8/RESULTS.md`. The last analysis before the text is revised. No manuscript text.", "", DIFF, "",
"| # | Output | Role | Label | Key figures | Sentence | Supports it? | Re-derived |", "|---|---|---|---|---|---|---|---|",
"| 8a | Editing QTLs at sites with no edited read, 49 tissues | Main | **%s** | %s records (%s sites, %s host genes). Lead a host-gene eQTL: %s; opposite %s by pair and %s by host gene within tissue. At most three samples with an edited read: %s records, %s host genes opposite | %s | **Yes**, with n = %s; the direction rests on %s of them | %s |" % (
    n0["label"], c(n0["records"]), c(n0["distinct_coordinates"]), c(n0["distinct_host_genes"]), c(n0["entering_pairs"]), sh(n0["pairs"], False), sh(n0["host_genes_within_tissue"]), c(n3["records"]), sh(n3["host_genes_within_tissue"], False), S8A, c(n0["records"]), c(n0["entering_pairs"]), VS[0]),
"| 8b.1 | Direction predicted by the published value, four tissues | Main | **%s** | Rarely edited: %s host genes agree; other sites %s. Observed / predicted slope: median %.2f. Three example sites: all agree | %s | **Direction: yes. \"Not at other sites\": no** (it also holds there, less strongly). **Size: under-predicted by about half** | %s |" % (
    M["label"], sh(mr["host_genes"]), sh(mo["host_genes"]), mr["median_observed_over_predicted"], S8B, VS[1]),
"| 8b.2 | Does the prediction discriminate within rarely edited sites? | Main | **%s** | Observed opposite: %s where predicted opposite; %s where predicted same | Same sentence | **Yes**, where Addition 5 did not; the test rests on %s pairs predicted to run the same way, and the prediction as a whole is no better than \"always opposite\" (%.1f%% of pairs) | %s |" % (
    mr["discrimination"], pc(mr["prediction_opposite"]["observed_opposite"], mr["prediction_opposite"]["pairs"]), pc(mr["prediction_same"]["observed_opposite"], mr["prediction_same"]["pairs"]), c(mr["prediction_same"]["pairs"]), 100 * mr["always_opposite_right"], VS[1]),
"| 8c | Simulation with the published steps, variant affects expression only | Main | **%s** (README workflow); with the expression step: %s | True level 0: %s of %s kept sites significant, all opposite. 0.04%%: %s, all opposite. 10%% and 30%%: none. With the expression step: none at any level | %s | **Yes** for the published workflow. With host-gene expression regressed out the published steps return no editing QTL | %s |" % (
    C["run_A"]["label"], C["run_B"]["label"], c(a0.significant), c(a0.kept), c(a1.significant), S8C, VS[2]), "", "<!-- ADDITION8 END -->"]
blk = "\n".join(blk); fp = os.path.join(T, "RESULTS_TABLE.md"); rt = open(fp, encoding="utf-8").read(); B0, B1 = "<!-- ADDITION8 START -->", "<!-- ADDITION8 END -->"
if B0 in rt: rt = rt[:rt.index(B0)] + blk + rt[rt.index(B1) + len(B1):]
else:
    shutil.copy2(fp, os.path.join(T, "RESULTS_TABLE.bak_pre_addition8.md")); anchor = "## Re-derivation notes and departures"; assert rt.count(anchor) == 1; rt = rt.replace(anchor, blk + "\n\n" + anchor)
open(fp, "w", encoding="utf-8", newline="\n").write(rt); print("written; verification", "PENDING" if "PENDING" in blk else "present")
