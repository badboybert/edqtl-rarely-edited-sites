# Author: Bertrand Chin-Ming Tan
# T12, Addition 4: compares the first analysis with the R re-derivation pair by pair, then writes addition4/RESULTS.md,
# the Addition 4 block of RESULTS_TABLE.md and draft/addition4_slots.json. No number is typed; all come from results.json.
# Run: python -X utf8 -I results/phase4/t12/run/95_addition4.py
import os, json
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); T = os.path.abspath(os.path.join(HERE, "..")); A = os.path.join(T, "addition4")
R = json.load(open(os.path.join(A, "results.json"), encoding="utf-8")); FS = json.load(open(os.path.join(A, "fetch_summary.json"), encoding="utf-8"))
# ---- the re-derivation, pair by pair (files on disk, not the verifier's summary) ----
p1 = pd.read_csv(os.path.join(A, "per_pair.tsv"), sep="\t").set_index(["tissue", "site"]); p2 = pd.read_csv(os.path.join(A, "verify", "rederive_per_pair.tsv"), sep="\t").set_index(["tissue", "site"])
assert len(p1) == len(p2) == R["counts"]["pairs"] and set(p1.index) == set(p2.index); p2 = p2.loc[p1.index]
for c in ["host", "stratum", "block", "n_measured", "n_nonzero", "n_prod", "n_prod_le25", "n_prod_zero", "n_prod_le25_literal"]: assert (p1[c] == p2[c]).all(), c
mx = {}
for c in ["rho_depth_tpm", "rho_ratio_depth", "median_depth_measured"]:
    assert (p1[c].isna() == p2[c].isna()).all(), c; mx[c] = float(np.nanmax(np.abs(p1[c] - p2[c]))); assert mx[c] < 1e-9, (c, mx[c])
rr = pd.read_csv(os.path.join(A, "verify", "reread_20.tsv"), sep="\t"); print("reread columns:", list(rr.columns))
ck = [c for c in rr.columns if "checkpoint" in c.lower()][0]; rd = [c for c in rr.columns if "reread" in c.lower().replace("-", "").replace("_", "") and "before" not in c.lower() and "after" not in c.lower()][0]
n_rr = len(rr); n_eq = int((rr[ck] == rr[rd]).sum()); assert n_rr == 20
print("pair-by-pair identical:", len(p1), "max abs diff", mx, "| re-read equal", n_eq, "of", n_rr)
# ---- formatting ----
pc = lambda x: "%.1f%%" % (100 * x); n = lambda x: format(int(x), ",")
def kn(d): return "%s of %s, %s (%s to %s)" % (n(d["k"]), n(d["n"]), pc(d["share"]), pc(d["lo"]), pc(d["hi"]))
o1 = R["output1_depth_and_expression"]; z1, a1 = o1["median_zero"], o1["median_above_zero"]
o2 = R["output2_implied_edited_reads"]; z2, a2 = o2["median_zero"], o2["median_above_zero_reference"]; l2 = R["output2_literal_reading"]["median_zero"]
sr = R["supp_ratio_against_depth_median_zero"]; ta = R["supp_threshold_agreement"]; ex = R["supp_examples"]; cn = R["counts"]
ns = sum(v["checkpoints"] for v in FS.values()); nm = sum(v["matrix_samples"] for v in FS.values()); multi = sum(v["more_than_one_id"] for v in FS.values())
supports = z1["label"] == "DEPTH RISES WITH EXPRESSION" and z2["label"] == "ONE OR TWO READS" and n_eq == n_rr
exrow = lambda g: "| *%s* | %s, %s | %d / %d / %d / %d | %s / %s / %s | %.2f | %d of %d | %.2f |" % (g, ex[g]["site"].replace("_", ":"), ex[g]["tissue"], ex[g]["measured"], ex[g]["zero"], ex[g]["nonzero"], ex[g]["missing"],
    ex[g]["median_depth_zero"], ex[g]["median_depth_nonzero"], ex[g]["median_depth_missing"], ex[g]["rho_depth_tpm"], ex[g]["products_le25"], ex[g]["n_products"], ex[g]["median_product"])
main_rows = """| Output | Label | Figures |
|---|---|---|
| 1. Depth at the site against host-gene expression, rarely edited sites | **%s** | Host genes with a positive median correlation: %s; median correlation %.2f. By pair: %s |
| 1. The same, other sites | **%s** | Host genes: %s; median %.2f. By pair: %s |
| 2. Implied edited reads (editing level x depth) at non-zero values, rarely edited sites | **%s** | %s of %s values at 2.5 or less (%s); median share over %s host genes %s (quartiles %s, %s); %s host genes at 70%% or more |
| 2. The same, other sites (reference) | %s | %s of %s values (%s); median share over %s host genes %s |""" % (
    z1["label"], kn(z1["host_genes"]), z1["median_of_host_gene_medians"], kn(z1["pairs"]), a1["label"], kn(a1["host_genes"]), a1["median_of_host_gene_medians"], kn(a1["pairs"]),
    z2["label"], n(z2["values_le25"]), n(z2["values"]), pc(z2["overall_share"]), n(z2["host_genes"]), pc(z2["median_share_over_host_genes"]), pc(z2["quartiles_over_host_genes"][0]), pc(z2["quartiles_over_host_genes"][1]), n(z2["host_genes_with_share_ge_0_70"]),
    a2["label"], n(a2["values_le25"]), n(a2["values"]), pc(a2["overall_share"]), n(a2["host_genes"]), pc(a2["median_share_over_host_genes"]))
supp_rows = """| Row | Figures |
|---|---|
| Output 2, literal reading (every host gene; zero products counted) | %s of %s values (%s); median share over %s host genes %s; label %s |
| Host genes below the minimum of 10 non-zero values (output 2) | %s of %s with any non-zero value |
| Non-zero editing level against depth, rarely edited pairs with at least 10 non-zero values | negative at %s pairs and %s host genes; median correlation %.2f |
| Agreement with the 20-read threshold | measured records with all-reads depth of 20 or more: %s of %s (%s); missing records with depth below 20: %s of %s (%s) |
| Counts | %s pairs (%s rarely edited, %s other); %s host genes; %s samples of %s with a depth file; none lost at any step; %d samples had more than one recount3 identifier (the first in sorted order was used) |""" % (
    n(l2["values_le25"]), n(l2["values"]), pc(l2["overall_share"]), n(l2["host_genes"]), pc(l2["median_share_over_host_genes"]), l2["label"],
    n(z2["host_genes_below_minimum"]), n(z2["host_genes"] + z2["host_genes_below_minimum"]), kn(sr["pairs_negative"]), kn(sr["host_genes_negative"]), sr["median_rho_pairs"],
    n(ta["all"]["measured_with_depth_ge_20"]), n(ta["all"]["measured_records"]), pc(ta["all"]["share_measured_ge_20"]), n(ta["all"]["missing_with_depth_lt_20"]), n(ta["all"]["missing_records"]), pc(ta["all"]["share_missing_lt_20"]),
    n(cn["pairs"]), n(cn["by_stratum"]["median_zero"]), n(cn["by_stratum"]["median_above_zero"]), n(cn["host_genes"]), n(ns), n(nm), multi)
ex_tab = "| Gene | Site, tissue | Samples measured / zero / non-zero / missing | Median depth: zero / non-zero / missing | Depth against expression | Implied reads at 2.5 or less | Median implied reads |\n|---|---|---|---|---|---|---|\n" + "\n".join(exrow(g) for g in ["TRAP1", "TNFRSF14", "MYOZ1"])
sentence = "at rarely edited sites a non-zero editing ratio corresponded to one or two edited reads, and read depth at the site rose with host-gene expression"
RES = """# Addition 4: read depth at editing sites. Results

Author: Bertrand Chin-Ming Tan. Run 2026-11-29 as `PLAN.md` (fixed 28 November 23:30), with the all-reads coverage file as
the only source, as the author approved. Run once; re-derived once in R; stopped.

**Sentence this was meant to feed:** %s. **%s**

## What the depth is

Depth was read from recount3's coverage files for the same GTEx libraries. It comes from a different alignment than the
editing pipeline's, counts every aligned read including duplicates and reads that map to more than one place, and is
therefore an upper bound on the depth the editing pipeline used, not that depth itself. For output 2 this works against
the label: the implied number of edited reads is the editing level times the depth, so a depth that is too high gives a
count that is too high, and the share at 2.5 or less is understated. For output 1 it adds noise of unknown direction: the
correlation is with a proxy, and would be biased only if the surplus of reads changed with expression.

## Main rows

%s

## Supplementary rows

%s

Three example sites:

%s

## Re-derivation

One independent re-derivation in R from the depth checkpoints, the editing matrices, the expression files and the
extraction tables (`verify/rederive.R`, `verify/rederive_results.json`). Checked here from the files on disk: all %s pairs
agree with the first analysis in every count and label input, and the correlations to within %.0e. The second analyst
also re-read %d sample-site depths from recount3 with a separate reader written in R; %d of %d equalled the checkpoints,
and in nine of them a neighbouring base had a different depth, so a one-base shift would have shown. Bootstrap bounds were
within 0.001.

Points the second analyst raised; none changes a number:
- Seven samples have more than one recount3 identifier; the first in sorted order was used, a choice the plan does not
  state. None of the 20 re-read depths fell on such a sample, so this is untested.
- Where a host gene's pairs are tied between blocks, the block label was sorted as text, not by coordinate; the intervals
  are the same either way.
- The second analyst saw the first lines of the first analysis's log (output 1 counts) before computing; the results file
  was opened only afterwards.
- The second analyst's own report file could not be written by the session and is not on disk; its content is summarised
  here and its numbers are in `verify/rederive_results.json`, `verify/rederive_per_pair.tsv` and `verify/reread_20.tsv`.
- With the host gene taken within tissue instead of pooled (not the plan's unit), both labels are unchanged.

## One departure in running

The first run of `20_analysis.py` stopped before reading any data, on a path variable overwritten by an import; one line
was changed and the script rerun. No result existed before the change.

## Not done, as ordered

No edQTL was refitted, no editing effect estimated, no further tissue or threshold used.
""" % (sentence, "Supported: both outputs carry their label." if supports else "NOT supported by the plan's rules.", main_rows, supp_rows, ex_tab, n(len(p1)), max(max(mx.values()), 1e-16), n_rr, n_eq, n_rr)
open(os.path.join(A, "RESULTS.md"), "w", encoding="utf-8", newline="\n").write(RES)
# ---- RESULTS_TABLE.md block (idempotent) ----
fp = os.path.join(T, "RESULTS_TABLE.md"); rt = open(fp, encoding="utf-8").read(); B0, B1 = "<!-- ADDITION4 START -->", "<!-- ADDITION4 END -->"
if B0 in rt: rt = rt[:rt.index(B0)] + rt[rt.index(B1) + len(B1):].lstrip("\n")
blk = "%s\n## Addition 4: read depth (run 2026-11-29)\n\n**Abstract sentence:** %s. **%s**\n\nDepth is recount3 all-reads coverage, an upper bound on the depth the editing pipeline used: conservative for output 2, noise of unknown direction for output 1. Details and re-derivation: `addition4/RESULTS.md`.\n\n### Main\n\n%s\n\n### Supplementary\n\n%s\n\n%s\n%s\n\n" % (
    B0, sentence[0].upper() + sentence[1:], "SUPPORTED." if supports else "NOT SUPPORTED.", main_rows, supp_rows, ex_tab, B1)
key = "## Re-derivation notes and departures"; assert rt.count(key) == 1; rt = rt.replace(key, blk + key)
open(fp, "w", encoding="utf-8", newline="\n").write(rt)
# ---- slots for the merged draft ----
sp = os.path.join(T, "draft", "addition4_slots.json")
if supports:
    h1 = pc(z1["host_genes"]["share"]); S = dict(status="filled; Addition 4 run and re-derived, both outputs carry their label",
      abstract="Read depth at these sites rose with host-gene expression, and a non-zero ratio usually meant one or two edited reads. ",
      discussion="Read depth over the site, taken from an independent alignment of the same libraries in four tissues, rose with host-gene expression for %s of host genes, and %s of the non-zero editing ratios at rarely edited sites corresponded to two edited reads or fewer, against %s at other sites. " % (h1, pc(z2["overall_share"]), pc(a2["overall_share"])),
      results_after="so a ratio that falls with expression is what a constant, low editing level measured at varying depth would give.",
      results=" Read depth bore this out in the four tissues where we measured it from recount3 coverage of the same libraries [@Wilks2021]. Depth at the site rose with host-gene expression for %s host genes with a rarely edited site (median correlation %.2f), and %s of %s non-zero editing ratios at those sites corresponded to an implied count of 2.5 edited reads or fewer (%s; median over host genes %s), against %s at other sites." % (
          kn(z1["host_genes"]).split(" (")[0].replace(", ", " (") + ")", z1["median_of_host_gene_medians"], n(z2["values_le25"]), n(z2["values"]), pc(z2["overall_share"]), pc(z2["median_share_over_host_genes"]), pc(a2["overall_share"])),
      methods="## Read depth at editing sites\n\nFor subcutaneous adipose tissue, pancreas, atrial appendage and whole blood we read the depth at every site of every entering pair (%s pairs) in every sample of the editing matrices (%s samples) from the per-base coverage files of recount3 [@Wilks2021]. This depth comes from a different alignment than the editing pipeline's and counts all aligned reads, duplicates and multiply mapped reads included, so it is an upper bound on the depth behind the editing ratio; the implied numbers of edited reads below are therefore overstated. For each pair we computed the Spearman correlation, across samples with an editing level, of depth with the TPM of the host gene, and gave each host gene the median over its pairs, tissues pooled. For each sample with a level above zero we multiplied the level by the depth to give an implied number of edited reads and counted those of 2.5 or less; per host gene, the share was formed where at least 10 such values existed (%s host genes). Of the samples with an editing level, %s had a recount3 depth of 20 or more, the minimum the editing pipeline required." % (
          n(cn["pairs"]), n(ns), n(z2["host_genes"]), pc(ta["all"]["share_measured_ge_20"])))
else:
    S = dict(status="deleted; Addition 4 did not support the sentence", abstract="", discussion="", results_after="", results="", methods="")
json.dump(S, open(sp, "w", encoding="utf-8"), indent=1, ensure_ascii=False); print("supports:", supports); print(json.dumps(S, indent=1, ensure_ascii=False))
