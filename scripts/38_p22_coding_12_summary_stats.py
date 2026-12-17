"""P2.2 step 12 - every summary number quoted in FINDINGS.md, computed from the output files (n / min / median / max, sign splits).

Writes results/phase2/p22_coding/coding_screen_summary_stats.tsv with columns: claim, n, min, median, max, value, output_file, row_or_column
"""
import glob
import importlib.util
import json
import pathlib

import numpy as np
import pandas as pd

spec = importlib.util.spec_from_file_location("c", pathlib.Path(__file__).with_name("38_p22_coding_common.py"))
C = importlib.util.module_from_spec(spec)
spec.loader.exec_module(C)
log = C.Logger("12_summary_stats")
O = C.OUT
rows = []


def put(claim, file, where, vals=None, value=None):
    if vals is not None:
        v = pd.to_numeric(pd.Series(list(vals)), errors="coerce").dropna()
        rows.append({"claim": claim, "n": len(v), "min": float(v.min()) if len(v) else "", "median": float(v.median()) if len(v) else "",
                     "max": float(v.max()) if len(v) else "", "value": "", "output_file": file, "row_or_column": where})
    else:
        rows.append({"claim": claim, "n": "", "min": "", "median": "", "max": "", "value": value, "output_file": file, "row_or_column": where})


roles = pd.read_csv(O / "variant_roles.tsv", sep="\t", dtype=str, keep_default_na=False)
core_roles = roles[roles.scope != "control"]
rec = pd.read_csv(O / "coding_screen_core_records.tsv", sep="\t", dtype=str, keep_default_na=False)
pairs = pd.read_csv(O / "ld_pairs.tsv", sep="\t")
pl = pd.read_csv(O / "panel_lookup.tsv", sep="\t", dtype=str, keep_default_na=False)
va = pd.read_csv(O / "variant_annotation.tsv", sep="\t", dtype=str, keep_default_na=False)
tc = pd.read_csv(O / "vep_transcript_consequences_all.tsv", sep="\t", dtype=str, keep_default_na=False)
P = pd.read_csv(O / "coding_screen_core_pairs.tsv", sep="\t", dtype=str, keep_default_na=False)

put("core leads screened (distinct rsIDs, controls excluded)", "variant_roles.tsv", "variant, scope != control", value=core_roles.variant.nunique())
put("core leads in the 1000G EUR panel", "panel_lookup.tsv", "in_panel == True & variant in core leads",
    value=int(pl[pl.variant.isin(set(core_roles.variant)) & (pl.in_panel == "True")].shape[0]))
cl = set(core_roles.variant) & set(pl[pl.in_panel == "True"].variant)
n08 = [int(((pairs.lead == v) & (pairs.proxy != v) & (pairs.r2 >= 0.8)).sum()) for v in sorted(cl)]
n06 = [int(((pairs.lead == v) & (pairs.r2 >= 0.6) & (pairs.r2 < 0.8)).sum()) for v in sorted(cl)]
put("proxies at r2>=0.8 per in-panel core lead (excluding self)", "ld_pairs.tsv", "count(lead==v, proxy!=v, r2>=0.8) per core lead", vals=n08)
put("proxies at 0.6<=r2<0.8 per in-panel core lead", "ld_pairs.tsv", "count(lead==v, 0.6<=r2<0.8) per core lead", vals=n06)
put("ld_pairs rows (r2>=0.6 incl. self rows)", "ld_pairs.tsv", "rows", value=len(pairs))
put("distinct variants annotated (leads + proxies + 4 build anchors)", "variant_annotation.tsv", "rows", value=len(va))
put("panel positions equal to Ensembl GRCh37 (of in-panel non-anchor variants)", "panel_build_check.json", "n_pos_matches_GRCh37 / n_panel_variants_checked",
    value=f"{json.loads((O / 'panel_build_check.json').read_text())['n_pos_matches_GRCh37']}/{json.loads((O / 'panel_build_check.json').read_text())['n_panel_variants_checked']}")
put("merged/obsolete rsIDs resolved through Ensembl synonyms", "variant_annotation.tsv", "ens_resolution == synonym", value=int((va.ens_resolution == "synonym").sum()))
put("VEP transcript-consequence rows", "vep_transcript_consequences_all.tsv", "rows", value=len(tc))
put("VEP rows with a protein-altering term (any allele)", "vep_transcript_consequences_all.tsv", "is_PA == True", value=int((tc.is_PA == "True").sum()))
put("VEP rows with a protein-altering term on a panel allele", "vep_transcript_consequences_all.tsv", "is_PA == True & allele_applicable == True",
    value=int(((tc.is_PA == "True") & (tc.allele_applicable == "True")).sum()))
put("variants with >=1 protein-altering consequence on a panel allele", "variant_annotation.tsv", "PA_genes != ''", value=int((va.PA_genes != "").sum()))
put("variants with a canonical splice donor/acceptor consequence (any allele)", "vep_transcript_consequences_all.tsv", "is_splice_canonical == True",
    value=int((tc.is_splice_canonical == "True").sum()))
put("variants with a near-splice (region/5th base/polypyrimidine) consequence on a panel allele", "variant_annotation.tsv", "near_splice_genes != ''", value=int((va.near_splice_genes != "").sum()))
# r2 of PA hits >= 0.8
hits = P[(P.band.isin([">=0.8", "self", "annotated alone (not in panel)"])) & (P.scope == "core") & (P.PA_or_canonical_splice_hits_panel_alleles != "")]
put("r2 of protein-altering lead-proxy pairs at r2>=0.8 (core, pair level)", "coding_screen_core_pairs.tsv", "r2_plink_1000G_EUR where band >=0.8 and PA hits non-empty",
    vals=hits.r2_plink_1000G_EUR.astype(float))
sub = P[(P.band == "0.6-0.8") & (P.scope == "core") & (P.PA_or_canonical_splice_hits_panel_alleles != "")]
put("r2 of protein-altering lead-proxy pairs at 0.6<=r2<0.8 (core, pair level)", "coding_screen_core_pairs.tsv", "r2_plink_1000G_EUR where band 0.6-0.8 and PA hits non-empty",
    vals=sub.r2_plink_1000G_EUR.astype(float))
# second readers
x = pd.read_csv(O / "ld_verify" / "r2_numpy_vs_plink.tsv", sep="\t")
put("|r2 numpy - r2 plink| over all ld_pairs rows", "ld_verify/r2_numpy_vs_plink.tsv", "absdiff", vals=x.absdiff)
pp = pd.read_csv(O / "ld_verify" / "panel_properties_by_chr.tsv", sep="\t")
put("panel MAF floor (plink --freq minimum MAF) by chromosome", "ld_verify/panel_properties_by_chr.tsv", "maf_min", vals=pp.maf_min)
put("panel non-SNP alleles (sum over chromosomes used)", "ld_verify/panel_properties_by_chr.tsv", "n_non_snp_alleles", value=int(pp.n_non_snp_alleles.sum()))
lm = pd.read_csv(O / "ld_verify" / "lead_panel_maf.tsv", sep="\t")
lm = lm[lm.variant.isin(cl)]
put("panel MAF of the in-panel core leads", "ld_verify/lead_panel_maf.tsv", "panel_MAF", vals=lm.panel_MAF)
q = lm.panel_MAF.min()
put("lowest MAF a proxy of the lowest-MAF core lead can have at r2>=0.8 (= q/(1-q)*0.8 solved)", "ld_verify/lead_panel_maf.tsv", "panel_MAF min",
    value=round(float((0.8 * q / (1 - q)) / (1 + 0.8 * q / (1 - q))), 4))
ev = pd.read_csv(O / "vep_region_crosscheck.tsv", sep="\t", dtype=str, keep_default_na=False)
put("VEP id-input vs region-input: variants with identical transcript-consequence sets", "vep_region_crosscheck.tsv", "identical == True", value=f"{(ev.identical == 'True').sum()}/{len(ev)}")
u = pd.read_csv(O / "ucsc_refseq_crosscheck.tsv", sep="\t", dtype=str, keep_default_na=False)
ct = pd.crosstab(u.vep_PA_panel_alleles, u.ucsc_refseq_protein_altering_for_panel_alleles)
put("VEP-PA & RefSeq(UCSC)-PA", "ucsc_refseq_crosscheck.tsv", "both True", value=int(ct.loc["True", "True"]))
put("VEP-PA only (RefSeq coding track does not call it)", "ucsc_refseq_crosscheck.tsv", "vep True, ucsc False", value=int(ct.loc["True", "False"]))
put("RefSeq(UCSC)-PA only (VEP does not call it)", "ucsc_refseq_crosscheck.tsv", "vep False, ucsc True", value=int(ct.loc["False", "True"]) if "True" in ct.columns else 0)
put("neither", "ucsc_refseq_crosscheck.tsv", "both False", value=int(ct.loc["False", "False"]))
disc = u[(u.vep_PA_panel_alleles == "True") & (u.ucsc_refseq_protein_altering_for_panel_alleles == "False")]
nc = va.set_index("variant").loc[disc.variant]
put("VEP-only calls that are NOT on a canonical/MANE transcript", "variant_annotation.tsv", "PA_on_canonical_or_MANE_transcript == False for the VEP-only variants",
    value=f"{int((nc.PA_on_canonical_or_MANE_transcript == 'False').sum())}/{len(disc)}")
# Ensembl LD second reader
es = pd.read_csv(O / "ensembl_ld_vs_plink_summary.tsv", sep="\t", dtype=str, keep_default_na=False)
put("leads for which Ensembl LD returned records", "ensembl_ld_vs_plink_summary.tsv", "ensembl_ld_status == LD returned", value=f"{(es.ensembl_ld_status == 'LD returned').sum()}/{len(es)}")
put("Ensembl-vs-plink shared pairs / plink-only / Ensembl-only (within +/-250 kb)", "ensembl_ld_vs_plink_summary.tsv", "sum shared_pairs / plink_only_pairs / ensembl_only_pairs",
    value=f"{es.shared_pairs.astype(int).sum()} / {es.plink_only_pairs.astype(int).sum()} / {es.ensembl_only_pairs.astype(int).sum()}")
ep = pd.read_csv(O / "ensembl_ld_pairs.tsv", sep="\t")
shared = P[(P.band.isin([">=0.8", "0.6-0.8"])) & (P.ensembl_ld_r2_same_pair != "")].copy()
d = shared.r2_plink_1000G_EUR.astype(float) - shared.ensembl_ld_r2_same_pair.astype(float)
put("r2(plink) - r2(Ensembl LD) on pairs seen by both readers", "coding_screen_core_pairs.tsv", "r2_plink_1000G_EUR - ensembl_ld_r2_same_pair", vals=d)
eo = pd.read_csv(O / "ensembl_ld_only_variants.tsv", sep="\t", dtype=str, keep_default_na=False)
hi = eo[eo.r2_ensembl.astype(float) >= 0.8]
put("Ensembl-only pairs at r2>=0.8", "ensembl_ld_only_variants.tsv", "r2_ensembl >= 0.8", value=len(hi))
put("  of which indel/insertion/deletion", "ensembl_ld_only_variants.tsv", "var_class in indel,insertion,deletion", value=int(hi.var_class.isin(["indel", "insertion", "deletion"]).sum()))
put("  of which protein-altering (all alleles treated as applicable)", "ensembl_ld_only_variants.tsv", "PA_consequence == True", value=int((hi.PA_consequence == "True").sum()))
put("  of which NOT assessed (no annotation)", "ensembl_ld_only_variants.tsv", "annotation_status != annotated", value=int((hi.annotation_status != "annotated").sum()))
# identity
idc = pd.read_csv(O / "lead_identity_checks.tsv", sep="\t", dtype=str, keep_default_na=False)
put("lead identity checks passed", "lead_identity_checks.tsv", "pass == True", value=f"{(idc['pass'] == 'True').sum()}/{len(idc)}")
# official vs coloc input
oc = pd.read_csv(O / "official_vs_coloc_input_lead.tsv", sep="\t")
put("official .edsite lead p vs same variant in coloc input: log10 ratio", "official_vs_coloc_input_lead.tsv", "log10(coloc_input_pval_same_variant / official_pval_nominal)",
    vals=np.log10(oc.coloc_input_pval_same_variant / oc.official_pval_nominal))
put("official-lead slope / coloc-input slope for the same variant", "official_vs_coloc_input_lead.tsv", "official_slope / coloc_input_slope_same_variant",
    vals=oc.official_slope / oc.coloc_input_slope_same_variant)
put("site x tissue pairs where the official lead is the coloc-input minimum-p variant", "official_vs_coloc_input_lead.tsv", "coloc_input_rank_of_official_lead == 1",
    value=f"{int((oc.coloc_input_rank_of_official_lead == 1).sum())}/{len(oc)}")
# downloads
tot = {}
for d_ in ("p22_ensembl_rest", "p22_ucsc_snp151coding"):
    mf = C.ROOT / "data" / "phase2_downloads" / d_ / "MANIFEST.jsonl"
    ms = [json.loads(l) for l in open(mf, encoding="utf-8") if l.strip()]
    tot[d_] = (len(ms), sum(m["bytes_received"] for m in ms), sum(1 for m in ms if m.get("content_length_header") is not None))
    put(f"manifest {d_}: responses, bytes, responses with a Content-Length header", f"data/phase2_downloads/{d_}/MANIFEST.jsonl", "lines; sum(bytes_received); count(content_length_header)",
        value=f"{tot[d_][0]} / {tot[d_][1]} / {tot[d_][2]}")
cmp_ = pd.read_csv(O / "ld_verify" / "ld_completeness_numpy_vs_plink.tsv", sep="	", dtype=str, keep_default_na=False)
put("in-panel leads whose numpy brute-force r2>=0.6 proxy set (whole +/-1 Mb window) differs from the plink list", "ld_verify/ld_completeness_numpy_vs_plink.tsv",
    "only_numpy != '' or only_plink != ''", value=f"{int(((cmp_.only_numpy != '') | (cmp_.only_plink != '')).sum())}/{len(cmp_)}")
put("window variants scanned per lead by the brute-force check", "ld_verify/ld_completeness_numpy_vs_plink.tsv", "window_variants", vals=cmp_.window_variants.astype(float))
# FIX R1: record-level counts for the full 20-record scope
put("records screened (every registry record of the four core genes)", "coding_screen_core_records.tsv", "rows", value=len(rec))
put("records by scope", "coding_screen_core_records.tsv", "scope", value="; ".join(f"{k}={v}" for k, v in rec.scope.value_counts().sort_index().items()))
put("records by status", "coding_screen_core_records.tsv", "coding_screen_status", value="; ".join(f"{k}={v}" for k, v in rec.coding_screen_status.value_counts().sort_index().items()))
put("records by gene x status", "coding_screen_core_records.tsv", "gene_registry x coding_screen_status",
    value="; ".join(f"{g}:{s}={n}" for (g, s), n in rec.groupby(["gene_registry", "coding_screen_status"]).size().items()))
only_mr = rec[(rec.status_coloc_side_roles == "screened_negative") & (rec.coding_screen_status != "screened_negative")]
put("positive records whose coloc-side leads are screened-negative (positive rests on the gene-MR representative lead alone)", "coding_screen_core_records.tsv",
    "status_coloc_side_roles == screened_negative & coding_screen_status != screened_negative", value=f"{len(only_mr)}: " + "; ".join(only_mr.record_key))
put("records with >=1 borderline pair (|r2-0.8|<=0.03)", "coding_screen_core_records.tsv", "borderline_pairs_within_0.03_of_0.8 != ''",
    value=f"{int((rec['borderline_pairs_within_0.03_of_0.8'] != '').sum())}/{len(rec)}")
put("records with >=1 sub-threshold (0.6<=r2<0.8) PA/splice proxy", "coding_screen_core_records.tsv", "n_subthreshold_hits > 0",
    value=f"{int((rec.n_subthreshold_hits.astype(int) > 0).sum())}/{len(rec)}")
put("registry records of the four genes whose ensg is blank or non-standard", "coding_screen_core_records.tsv", "ensg_registry != ensg_standardised",
    value=f"{int((rec.ensg_registry != rec.ensg_standardised).sum())}/{len(rec)}")
S = pd.DataFrame(rows)
S.to_csv(O / "coding_screen_summary_stats.tsv", sep="\t", index=False)
pd.set_option("display.width", 250, "display.max_colwidth", 90)
log("\n" + S[["claim", "n", "min", "median", "max", "value"]].to_string(index=False))
log("done")
