#!/usr/bin/env python
"""P2.3 step d1 (v2, fix round 1) - per-record status table keyed by the exact registry record_key, derived
ONLY from this item's output files (nothing typed). Writes results/phase2/p23_kidney/locus_status.tsv,
locus_status.md (the table embedded verbatim in FINDINGS.md), coloc_label_counts.tsv,
kidney_eqtl_coloc_labels.tsv and s12_audit.tsv.

FIX ROUND 1 (both verifiers): the ad hoc pair labels (colocalizes H4>=0.5 / distinct H3>=0.5 /
underpowered H0+H1+H2>=0.5, p12=1e-5 only) are replaced by the project's PRE-REGISTERED graded tiers
(Methods_Graded_Coloc.md; rule identical to scripts/36_build_registry.py grade(); computed in b2):
    Strong      H4 >= 0.80 and H4/H3 >= 5
    Moderate    H4 >= 0.50 and RCP >= 0.66          (RCP = H4/(H3+H4))
    Suggestive  RCP >= 0.50 and H4 >= 0.20
    Distinct    H3 >= 0.80
    LowPower    H0+H1+H2 >= 0.80                    (uninformative - NOT a negative)
    Ambiguous   none of the above
always printed at BOTH p12 = 1e-5 and 1e-6 ('tier@1e-5/tier@1e-6'). "Colocalized" is never claimed from
Moderate/Suggestive alone.

Label definitions (used verbatim in FINDINGS.md):
  Susztak lookup (seeds + r2>=0.8 1000G EUR proxies; significant-only lists; GRCh37 position + alleles):
    positive          = >=1 variant of the locus is in a significant-only list (gene list; 'seed' if a seed
                        variant itself is listed, else 'proxy only')
    screened-negative = no variant of the locus in either list (NOT evidence of no eQTL)
    not assessable    = variant is not an SNV and both lists are SNV-only (per variant; given separately)
  Competing kidney-expression mechanism for the record's outcome (GTEx kidney-cortex eQTL vs that outcome,
  plus the Susztak lookup, which cannot be colocalized):
    positive candidate = >=1 gene Strong/Moderate vs the outcome at p12=1e-5 (a competing CANDIDATE, not
                         proof); 'prior-sensitive' if its tier at p12=1e-6 is not Strong/Moderate
    screened-negative  = every tested gene Distinct at both priors AND no Susztak hit in the locus variant set
    unresolved         = screened but neither of the above: 'conflicting' if a gene that is a Susztak eQTL
                         at a SEED variant is Distinct/LowPower/Ambiguous in GTEx kidney (n=73); otherwise
                         'inconclusive' (GTEx kidney n=73 LowPower/Ambiguous). Unresolved is NOT negative.
    not screened       = outcome not tested in P2.3 (AF)
  Kidney editing at the exact site (GTEx phenotype matrix; rule in kidney_editing_exact.tsv):
    detected / not detected at available coverage / not assessed (no matrix row: absence is not evidence)

FIX ROUND 2 (verifiers, minor defects):
  * every quoted tier carries its sensitivity outcome '[sensitivity: robust to S.. | fragile: S.. tier@1e-5/tier@1e-6]'
    from kidney_eqtl_coloc_sensitivity.tsv (S1 site-N, S2 full gene cis window; b5) and
    kidney_eqtl_coloc_sensitivity_t58.tsv (S3a kidney eQTL entered via reported p-values; S3b t58-calibrated z; b6).
    'fragile' = the tier changes at either prior under at least one applicable sensitivity analysis.
    New column tier_sensitivity: per record, the tier changes of its (i) pairs and of its locus's (ii) pairs
    (record outcome and BUN) under each sensitivity analysis.
  * positive candidate gets an explicit qualifier: 'prior-dependent' when its tier at p12=1e-6 is not
    Strong/Moderate, and 'single-signal coloc.abf assumption; multi-signal (coloc.susie) not tested' always.
  * unresolved (inconclusive) states its dominant cause from the data: if the outcome has no genome-wide-significant
    association (P < 5e-8) in the GRCh38 site +/-1 Mb window, competing expression cannot be tested there;
    otherwise the GTEx kidney eQTLs (n=73) are uninformative. Median H0/H1/H2 across the tested genes is printed.
  * not screened (AF record): the outcome-agnostic Susztak lookup evidence of the same locus is reported in the cell.
  * REDIportal flag 0 is labelled 'not assessed (not reported as edited in REDIportal Kidney-Cortex; reported
    edited in N body sites; per-body-site coverage not reported)'.
"""
import pandas as pd, numpy as np

ROOT = __import__("os").environ.get("EDQTL_ROOT", ".")
OUT = f"{ROOT}/results/phase2/p23_kidney"
reg = pd.read_csv(f"{ROOT}/registry/coloc_records.tsv", sep="\t")
SITES = {"chr1_15490612": "CELA2B", "chr16_30068553": "ALDOA", "chr16_3678761": "DNASE1", "chr7_66740097": "RABGEF1"}
rec = reg[reg.editing_site.isin(SITES)].copy()
sz = pd.read_csv(f"{OUT}/susztak_locus_summary.tsv", sep="\t")
sl = pd.read_csv(f"{OUT}/susztak_lookup.tsv", sep="\t", dtype=str, keep_default_na=False)
co = pd.read_csv(f"{OUT}/kidney_eqtl_coloc.tsv", sep="\t", keep_default_na=False, na_values=[""])
ke = pd.read_csv(f"{OUT}/kidney_editing_exact.tsv", sep="\t", keep_default_na=False, dtype=str)
ld = pd.read_csv(f"{OUT}/kidney_lead_seed_ld.tsv", sep="\t", dtype=str, keep_default_na=False)
kl = pd.read_csv(f"{OUT}/kidney_cortex_seed_lookup.tsv", sep="\t", dtype=str, keep_default_na=False)
gw = pd.read_csv(f"{OUT}/gwas_window_audit.tsv", sep="\t")
rw = pd.read_csv(f"{OUT}/rediportal_core_windows.tsv", sep="\t", dtype=str, keep_default_na=False)
GOOD = ("Strong", "Moderate")
GWS = 5e-8   # genome-wide significance, used only to state the dominant cause of an inconclusive result
# ---- sensitivity analyses (fix round 2) ----
SHORT = {"S1_site_N": "S1", "S2_full_gene_cis_window": "S2", "S3a_keqtl_pvalue_input": "S3a", "S3b_keqtl_t_calibrated_z": "S3b"}
SENS = pd.concat([pd.read_csv(f"{OUT}/kidney_eqtl_coloc_sensitivity.tsv", sep="\t", keep_default_na=False, na_values=[""]),
                  pd.read_csv(f"{OUT}/kidney_eqtl_coloc_sensitivity_t58.tsv", sep="\t", keep_default_na=False, na_values=[""])],
                 ignore_index=True)
SENS["s"] = SENS.analysis.map(SHORT)
assert SENS.s.notna().all() and not SENS.duplicated(["analysis", "pair_id_main"]).any()
SENS = SENS[SENS.status == "completed"]


def sens_txt(pair_id, t5, t6):
    ss = SENS[SENS.pair_id_main == pair_id]
    if ss.empty: return "no sensitivity run"
    ch = ss[(ss.tier_1e5 != t5) | (ss.tier_1e6 != t6)]
    if ch.empty: return "robust to " + "/".join(sorted(ss.s))
    out = "fragile: " + "; ".join(f"{z.s} {z.tier_1e5}/{z.tier_1e6}" for z in ch.sort_values("s").itertuples())
    same = sorted(set(ss.s) - set(ch.s))
    return out + (f"; unchanged under {'/'.join(same)}" if same else "")

# ---- tier tables ----
assert {"tier_1e5", "tier_1e6", "RCP_1e5", "RCP_1e6"} <= set(co.columns), "run b2 (fix round 1) first"
co["tiers"] = co.tier_1e5 + "@1e-5/" + co.tier_1e6 + "@1e-6"
co["prior_sensitive"] = (co.status == "completed") & (co.tier_1e5 != co.tier_1e6)
co[["pair_id", "pair_type", "locus", "record_key", "gene_name", "trait2", "status", "H4_1e5", "H3_1e5", "H012_1e5", "RCP_1e5", "tier_1e5",
    "H4_1e6", "H3_1e6", "H012_1e6", "RCP_1e6", "tier_1e6", "prior_sensitive"]].to_csv(f"{OUT}/kidney_eqtl_coloc_labels.tsv", sep="\t", index=False)
# unique units: (i) pairs of the two RABGEF1 records (AF, eGFR) share one Artery-Tibial edQTL input -> identical rows
co["edqtl_input"] = co.trait1.where(~co.trait1.str.startswith("edQTL|"), co.trait1.str.split("|").str[1:3].str.join("|"))
co["unit"] = co.pair_type + " :: " + co.edqtl_input + " :: " + co.trait2
H = ["nSNP", "H0_1e5", "H1_1e5", "H2_1e5", "H3_1e5", "H4_1e5", "H0_1e6", "H1_1e6", "H2_1e6", "H3_1e6", "H4_1e6"]
dups = co[co.pair_type == "(i) edQTL_vs_kidney_eQTL"].groupby("unit")
for u, g in dups:
    if len(g) > 1:
        assert (g[H].nunique(dropna=False) == 1).all(), ("duplicate (i) units differ", u)
cu = co.drop_duplicates("unit")
cnt = []
for (scope, d) in (("per record (as run)", co), ("unique edQTL-input x trait pairs", cu)):
    for pr in ("1e5", "1e6"):
        t = pd.crosstab(d.pair_type, d[f"tier_{pr}"])
        for pt, r in t.iterrows():
            cnt.append(dict(scope=scope, p12=pr.replace("1e", "1e-"), pair_type=pt, n=int(r.sum()), **{k: int(v) for k, v in r.items()}))
C = pd.DataFrame(cnt).fillna(0)
for c in C.columns[4:]: C[c] = C[c].astype(int)
C.to_csv(f"{OUT}/coloc_label_counts.tsv", sep="\t", index=False)


def fmt(x):
    return (f"{x.gene_name} {x.tier_1e5}/{x.tier_1e6} (H4 {x.H4_1e5:.2f}/{x.H4_1e6:.2f}, H3 {x.H3_1e5:.2f}/{x.H3_1e6:.2f}, H0-2 {x.H012_1e5:.2f})"
            f" [sensitivity: {sens_txt(x.pair_id, x.tier_1e5, x.tier_1e6)}]")


def record_sens(rec_key, loc, outcome):
    """tier changes under each sensitivity analysis for the record's (i) pairs and its locus's (ii) pairs (outcome + BUN)."""
    p = co[(co.status == "completed") & (((co.pair_type == "(i) edQTL_vs_kidney_eQTL") & (co.record_key == rec_key)) |
           ((co.pair_type == "(ii) kidney_eQTL_vs_GWAS") & (co.locus == loc) & co.trait2.isin([f"GWAS|{outcome}", "GWAS|BUN"])))]
    parts = []
    for s in ("S1", "S2", "S3a", "S3b"):
        ss = SENS[(SENS.s == s) & SENS.pair_id_main.isin(p.pair_id)].merge(
            p[["pair_id", "tier_1e5", "tier_1e6"]], left_on="pair_id_main", right_on="pair_id", suffixes=("", "_main"))
        if ss.empty: continue
        ch = ss[(ss.tier_1e5 != ss.tier_1e5_main) | (ss.tier_1e6 != ss.tier_1e6_main)]
        desc = ", ".join(f"{z.gene_name} {'(i)' if z.pair_type.startswith('(i)') else '~' + z.trait2.split('|')[1]} "
                         f"{z.tier_1e5_main}/{z.tier_1e6_main} -> {z.tier_1e5}/{z.tier_1e6}" for z in ch.sort_values("gene_name").itertuples())
        parts.append(f"{s}: {len(ch)}/{len(ss)} pairs change tier" + (f" ({desc})" if len(ch) else ""))
    return "; ".join(parts) if parts else "no sensitivity run"


def tier_counts(d, pr):
    vc = d[f"tier_{pr}"].value_counts()
    return ", ".join(f"{k} {v}" for k, v in vc.items())


def summarize_pairs(d, label):
    if d.empty: return f"not screened ({label})"
    inf = d[~(d.tier_1e5.isin(["LowPower", "Ambiguous"]) & d.tier_1e6.isin(["LowPower", "Ambiguous"]))]
    head = f"{len(d)} genes; @1e-5: {tier_counts(d, '1e5')}; @1e-6: {tier_counts(d, '1e6')}"
    if len(inf): head += ". Not LowPower/Ambiguous at both priors: " + "; ".join(fmt(x) for x in inf.sort_values("H4_1e5", ascending=False).itertuples())
    return head


def seed_hit_genes(loc):
    s = sz[(sz.locus == loc) & (sz.n_seed_variants_hit > 0)]
    return sorted(set(s.gene_symbol))


rows = []
for r in rec.itertuples():
    loc = SITES[r.editing_site]
    s = sz[sz.locus == loc]
    # --- Susztak lookup, three-state ---
    if len(s):
        parts = []
        for gname, g in s.groupby("gene_symbol", sort=False):
            gp = ", ".join(f"{c[:4]} {p:.1e}" for c, p in g.sort_values("compartment")[["compartment", "min_p"]].itertuples(index=False))
            parts.append((g.min_p.min(), f"{gname} ({gp}; {'seed' if (g.n_seed_variants_hit > 0).any() else 'proxy only'})"))
        sz_lab = f"positive ({len(parts)} gene{'s' if len(parts) > 1 else ''}): " + ", ".join(t for _, t in sorted(parts))
    else:
        sz_lab = "screened-negative (no locus variant in either significant-only list; NOT evidence of no eQTL)"
    na = sl[(sl.locus == loc) & sl.status.str.startswith("not assessable")]
    sz_na = ("; ".join(sorted(set(f"{x.rsid} ({x.b38 or x.b37}): {x.status}" for x in na.itertuples()))) if len(na) else
             "none (every variant of the set is an SNV)")
    nv = sl[sl.locus == loc].drop_duplicates("b37")
    sz_cov = (f"{len(nv)} variants ({int((nv.is_seed == 'True').sum())} seeds; {int((nv.b38 == '').sum())} proxies with panel-only "
              f"GRCh37 coordinates)")
    # --- (i) record edQTL vs kidney eQTL ---
    ci = co[(co.pair_type == "(i) edQTL_vs_kidney_eQTL") & (co.record_key == r.record_key)]
    i_txt = summarize_pairs(ci, "no (i) pairs")
    # --- (ii) kidney eQTL vs outcome / BUN ---
    cii_b = co[(co.pair_type == "(ii) kidney_eQTL_vs_GWAS") & (co.locus == loc) & (co.trait2 == "GWAS|BUN")]
    bun_txt = summarize_pairs(cii_b, "BUN")
    g_e = gw[(gw.locus == loc) & (gw.outcome == "eGFR")].iloc[0]; g_b = gw[(gw.locus == loc) & (gw.outcome == "BUN")].iloc[0]
    gw_txt = (f"eGFR min P {g_e.lead_retained_p:.2e} ({g_e.lead_retained_rsid}); BUN min P {g_b.lead_retained_p:.2e} "
              f"({g_b.lead_retained_rsid}) [GRCh38 site +/-1 Mb]")
    seedg = seed_hit_genes(loc)
    if r.outcome == "eGFR":
        cii = co[(co.pair_type == "(ii) kidney_eQTL_vs_GWAS") & (co.locus == loc) & (co.trait2 == "GWAS|eGFR")]
        out_txt = summarize_pairs(cii, "eGFR")
        pos = cii[cii.tier_1e5.isin(GOOD)]
        seed_genes_gtex = cii[cii.gene_name.isin(seedg) & ~cii.tier_1e5.isin(GOOD)]
        conflict = seed_genes_gtex[seed_genes_gtex.tier_1e5.eq("Distinct") | seed_genes_gtex.tier_1e6.eq("Distinct")]
        inconcl = seed_genes_gtex[~seed_genes_gtex.gene_name.isin(conflict.gene_name)]
        eg_lead = str(r.out_lead)

        def seeds_of(gname):
            x = sl[(sl.locus == loc) & (sl.is_seed == "True") & (sl.gene_symbol == gname)]
            return sorted(set(x.rsid))
        if len(pos):
            pdep = any(x.tier_1e6 not in GOOD for x in pos.itertuples())
            comp = ("positive candidate (" + ("prior-dependent: " + "; ".join(f"{x.gene_name} {x.tier_1e5} at p12=1e-5, {x.tier_1e6} at p12=1e-6"
                                                                         for x in pos.itertuples() if x.tier_1e6 not in GOOD) + "; " if pdep else "")
                    + "single-signal coloc.abf assumption; multi-signal (coloc.susie) not tested; a competing CANDIDATE, not proof): "
                    + "; ".join(fmt(x) for x in pos.itertuples()))
            if len(seedg): comp += f". Susztak eQTL at a seed variant for: {', '.join(seedg)} (lookup only; cannot be colocalized)"
        elif len(conflict):
            bits = []
            for x in conflict.itertuples():
                lead = ld[(ld.locus == loc) & (ld.gene == x.gene_name)]
                l2 = lead[lead.seed_rsid == eg_lead]
                r2 = l2.r2_1000G_EUR.iloc[0] if len(l2) else "n/a"
                gl = lead.kidney_lead_rsid.iloc[0] if len(lead) else "n/a"
                s_at = sl[(sl.locus == loc) & (sl.rsid == eg_lead) & (sl.gene_symbol == x.gene_name)]
                s_txt = (", ".join(f"{c[:4]} P {float(p):.1e} beta/ALT {float(b):+.3f}" for c, p, b in s_at[["compartment", "p", "beta_per_alt"]].itertuples(index=False))
                         if len(s_at) else "not in either list")
                k_at = kl[(kl.locus == loc) & (kl.seed_rsid == eg_lead) & (kl.gene == x.gene_name)]
                k_txt = (f"GTEx beta/ALT {float(k_at.beta_per_gtex_alt.iloc[0]):+.3f} P {float(k_at.p.iloc[0]):.2g}" if len(k_at) and k_at.status.iloc[0] == "tested" else "GTEx: not tested")
                bits.append(f"{x.gene_name}: Susztak at the {r.outcome} lead {eg_lead}: {s_txt}; GTEx kidney (n=73) vs {r.outcome} {x.tier_1e5}/{x.tier_1e6} "
                            f"(H3 {x.H3_1e5:.2f}/{x.H3_1e6:.2f}) [sensitivity: {sens_txt(x.pair_id, x.tier_1e5, x.tier_1e6)}]; "
                            f"GTEx kidney lead {gl} r2 {r2} with {eg_lead}; {k_txt} at {eg_lead}")
            comp = "unresolved (conflicting): " + " | ".join(bits)
            if len(inconcl):
                comp += (" | also Susztak eQTL at a seed variant with GTEx kidney inconclusive: "
                         + "; ".join(f"{x.gene_name} (seeds {', '.join(seeds_of(x.gene_name))}; GTEx vs {r.outcome} {x.tier_1e5}/{x.tier_1e6})" for x in inconcl.itertuples()))
        elif len(seed_genes_gtex):
            comp = ("unresolved (inconclusive): Susztak eQTL at a seed variant, GTEx kidney (n=73) inconclusive: "
                    + "; ".join(f"{x.gene_name} (seeds {', '.join(seeds_of(x.gene_name))}; GTEx vs {r.outcome} {x.tier_1e5}/{x.tier_1e6})" for x in seed_genes_gtex.itertuples()))
        elif (cii.tier_1e5.eq("Distinct") & cii.tier_1e6.eq("Distinct")).all() and not len(s):
            comp = f"screened-negative (all {len(cii)} genes Distinct at both priors; no Susztak hit)"
        else:
            n_unf = int((cii.tier_1e5.isin(["LowPower", "Ambiguous"])).sum())
            g_o = gw[(gw.locus == loc) & (gw.outcome == r.outcome)].iloc[0]
            med = cii[["H0_1e5", "H1_1e5", "H2_1e5"]].median()
            hdesc = (f"median H0/H1/H2 across the {len(cii)} genes {med.H0_1e5:.2f}/{med.H1_1e5:.2f}/{med.H2_1e5:.2f} at p12=1e-5; "
                     f"LowPower/Ambiguous for {n_unf}/{len(cii)} genes")
            if g_o.lead_retained_p >= GWS:
                comp = (f"unresolved (inconclusive): no genome-wide-significant {r.outcome} association in the GRCh38 site +/-1 Mb window "
                        f"(min P {g_o.lead_retained_p:.2e} at {g_o.lead_retained_rsid}), so a competing kidney-expression mechanism cannot be "
                        f"tested here at any eQTL sample size ({hdesc})")
            else:
                comp = (f"unresolved (inconclusive): {r.outcome} association present in the window (min P {g_o.lead_retained_p:.2e} at "
                        f"{g_o.lead_retained_rsid}) but the GTEx kidney eQTLs (n=73) are uninformative ({hdesc})")
            comp += (f"; Susztak lookup positive in the locus variant set ({', '.join(sorted(set(s.gene_symbol)))}; "
                     f"{'seed' if len(seedg) else 'proxy only'}) - lookup only, cannot be colocalized" if len(s) else "; Susztak: no hit in the locus variant set")
    else:
        out_txt = f"not screened (kidney eQTL vs {r.outcome} not run in P2.3)"
        comp = f"not screened against {r.outcome} (kidney eQTL vs {r.outcome} coloc not run in P2.3)"
        if seedg:
            eg_rec = [k for k in rec.record_key if k.startswith(r.editing_site + "|") and k.endswith("|eGFR")]
            comp += (f"; Susztak lookup positive at seed variants for {len(seedg)} genes: {', '.join(seedg)} (lookup only, outcome-agnostic; "
                     f"competing-candidate assessment against eGFR in record {', '.join(eg_rec) if eg_rec else 'none'})")
    k = ke[ke.gene == loc].iloc[0]
    gt = ("detected" if k.kidney_status == "detected" else
          "not detected at available coverage" if k.kidney_status.startswith("not detected") else "not assessed")
    gt_txt = (f"{gt} (n={k.n_quantified} quantified; {k.n_ratio_ge_0_01} with ratio >= 0.01; {k.n_ratio_gt0} > 0; mean {float(k.mean_ratio):.3f}, "
              f"median {float(k.median_ratio):.4f}, max {float(k.max_ratio):.3f})" if gt != "not assessed"
              else f"not assessed (no row in the 73-sample coverage-filtered level matrix; absence is not evidence of no editing)")
    r0 = rw[(rw.core_gene == loc) & (rw.offset_from_edsite == "0")]
    assert len(r0) == 1 and r0.kidney_cortex_flag.iloc[0] == k.rediportal_kidney_cortex_flag
    nbs = len([t for t in r0.edited_body_sites.iloc[0].split(";") if t])
    assert nbs == int(r0.nBodySites.iloc[0]), (loc, nbs, r0.nBodySites.iloc[0])
    rp = ("detected (REDIportal kidney-cortex flag 1; summary " + k.rediportal_kidney_cortex_PlotsBody_raw + f"; reported edited in {nbs} REDIportal body sites, nBodySites, which counts cell lines)"
          if k.rediportal_kidney_cortex_flag == "1" else
          f"not assessed (not reported as edited in REDIportal Kidney-Cortex, flag 0, while reported edited in {nbs} other REDIportal body sites, "
          f"nBodySites, which counts cell lines; "
          f"per-body-site coverage not reported)")
    rows.append(dict(record_key=r.record_key, locus=loc, edited_strand=k.edited_strand_from_ref,
                     susztak_lookup=sz_lab, susztak_genes_hit_by_seed_variants=", ".join(seedg) if seedg else "none of the seed variants",
                     susztak_variant_set=sz_cov, susztak_not_assessable=sz_na,
                     edQTL_vs_kidney_eQTL=i_txt, kidney_eQTL_vs_record_outcome=out_txt, kidney_eQTL_vs_BUN=bun_txt,
                     outcome_signal_in_window=gw_txt, tier_sensitivity=record_sens(r.record_key, loc, r.outcome),
                     competing_kidney_expression_mechanism=comp,
                     kidney_editing_GTEx_matrix=gt_txt, kidney_editing_REDIportal=rp,
                     kidney_edsite=("tested (q=" + str(k.kidney_edsite_qval) + "; not in signif pairs)") if k.kidney_edsite_tested == "True"
                     else "not in Kidney-Cortex .edsite (not tested there; not evidence of no editing)",
                     kidney_allpairs_rows=k.kidney_allpairs_rows))
# S12 audit: which S12 rows (results/stageB/kidney_editing_levels.tsv, +/-1 bp match) measured the edQTL adenosine
at = pd.read_csv(f"{OUT}/core_sites_all_tissues_exact.tsv", sep="\t", dtype=str, keep_default_na=False)
s12 = at[at.S12_matched_id != ""]
aud = s12.groupby(["gene", "S12_matched_id", "S12_matched_id_as_1based", "S12_matched_1based_ref_base", "S12_row_is_same_adenosine"]).size().reset_index(name="n_S12_rows")
aud.loc[len(aud)] = ["ALL", "", "", "", "same adenosine (True) total", int((s12.S12_row_is_same_adenosine == "True").sum())]
aud.loc[len(aud)] = ["ALL", "", "", "", "different adenosine (False) total", int((s12.S12_row_is_same_adenosine == "False").sum())]
aud.to_csv(f"{OUT}/s12_audit.tsv", sep="\t", index=False)
T = pd.DataFrame(rows).sort_values(["locus", "record_key"])
assert not T.record_key.duplicated().any() and set(T.record_key) == set(rec.record_key)
T.to_csv(f"{OUT}/locus_status.tsv", sep="\t", index=False)
with open(f"{OUT}/locus_status.md", "w", encoding="utf-8") as o:
    cols = list(T.columns)
    o.write("| " + " | ".join(cols) + " |\n|" + "---|" * len(cols) + "\n")
    for r in T.itertuples(index=False):
        o.write("| " + " | ".join(str(v).replace("|", "\\|") for v in r) + " |\n")
print(T.to_string())
print(C.to_string())
