# Author: Bertrand Chin-Ming Tan
# T12, version 4 (written by run/110b_make_111.py): supporting tables S1-S5 and S1 Dataset (version 4.3, written by run/92_make_v4_3.py: wording of the S3 and S4 Table titles and notes and two sheet names; no value changed) (the list of edQTLs at rarely edited sites with inverse effects, and the values behind
# each figure). Every value is read from an existing results file or the extraction tables; counts are asserted against the facts.
# No new analysis. Output: results/phase4/t12/supporting/v4/*.xlsx. Run: python -X utf8 -I -u results/phase4/t12/run/111_supporting_v4.py
import os, sys, json, glob, datetime
import numpy as np, pandas as pd, openpyxl
from openpyxl.styles import Font
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); from common import *
T = os.path.abspath(os.path.join(HERE, "..")); O = os.path.join(T, "supporting", "v4_4"); os.makedirs(O, exist_ok=True); FD = os.path.join(T, "figs", "data")
J = lambda p: json.load(open(os.path.join(T, p), encoding="utf-8")); F = J("draft/facts_t12_v4_4.json"); fv = lambda k: F[k]["value"]; num = lambda s: int(s.replace(",", ""))
A2 = J("addition2/results.json"); AUTH = "Bertrand Chin-Ming Tan"
def book(name, title, sheets, notes):
    wb = openpyxl.Workbook(); ws = wb.active; ws.title = "Read me"; ws.append([title]); ws["A1"].font = Font(bold=True); ws.append([])
    for n in notes: ws.append([n])
    ws.column_dimensions["A"].width = 120
    for sn, df in sheets:
        w = wb.create_sheet(sn[:31]); w.append(list(df.columns))
        for c in w[1]: c.font = Font(bold=True)
        for row in df.itertuples(index=False): w.append([None if (isinstance(v, float) and np.isnan(v)) else (v.item() if hasattr(v, "item") else v) for v in row])
        w.freeze_panes = "A2"
    wb.properties.creator = AUTH; wb.properties.lastModifiedBy = AUTH; wb.properties.title = title; wb.properties.description = ""; wb.properties.created = datetime.datetime(2026, 12, 6); wb.properties.modified = datetime.datetime(2026, 12, 6)
    p = os.path.join(O, name + ".xlsx"); wb.save(p); print(name, [(s, len(d)) for s, d in sheets], flush=True); return p
fd = lambda n: pd.read_csv(os.path.join(FD, n + ".tsv"), sep="\t")
# ---------------- S1 Table ----------------
pt = fd("fig1c_s1table"); assert len(pt) == 49
book("S1_Table", "S1 Table. Counts of opposite and same directions by tissue for all 49 tissues.", [("By tissue", pt)],
     ["One row per GTEx tissue. 'zero' = rarely edited sites (median editing level of zero); 'above' = other sites.", "pairs_*: pairs of a site and a tissue compared; pairs_opp_*: those with opposite directions of the edQTL and the host-gene eQTL.",
      "hosts_*: host genes within the tissue after majority vote over their pairs (ties dropped, ties_*); hosts_opp_*: host genes counted as opposite.", "eligible: at least 20 host genes in both groups (shares are reported per tissue only then).", "samples: number of samples in the tissue's editing-level matrix."])
# ---------------- S2 Table ----------------
mt = A2["model"]["terms"]; NM = {"const": "Intercept", "zero_share": "Share of samples with no edited read (per unit)", "missing_frac": "Share of samples without a value (per unit)", "intronic": "Intronic against exonic site", "log10_dist": "Distance from lead variant to site (per log10 bp)"}
m = pd.DataFrame([dict(term=NM[k], log_odds_ratio=v["log_or"], standard_error=v["se"], odds_ratio=v["OR"], ci_low=v["lo"], ci_high=v["hi"], p=v["p"]) for k, v in mt.items()])
book("S2_Table", "S2 Table. Logistic model of opposite direction.", [("Model", m)], ["Logistic regression of opposite direction, by pair, in the nine tissues (%s pairs; standard errors clustered on %s linkage disequilibrium blocks)." % (fv("model_n"), fv("model_blocks"))])
# ---------------- S3 Table ----------------
rows = []
for lab, key in [("0.005", "c_simulation_editing_0.005"), ("0.30", "c_simulation_editing_0.30_comparator")]:
    for k, v in A2[key].items():
        z, im, nm = k.split("|"); rows.append(dict(true_editing_level=lab, zeros=z, missing_values=im, normalization=nm, simulated_sites_kept=v["replicates_kept"], significant=v["reached"], opposite_among_significant=v.get("opposite_share_among_reaching"),
                                                 opposite_among_all=v.get("opposite_share_all_replicates", v.get("opposite_share_all")), meets_rule=(k in A2["c_cells_reproduced"]) if lab == "0.005" else False))
s1 = pd.DataFrame(rows); print("first-implementation keys", list(A2["c_simulation_editing_0.005"]["clip_0.001|median|rank_normal"].keys()))
v2 = pd.read_csv(os.path.join(T, "addition2", "verify", "sim_cells_all_variants.tsv"), sep="\t"); v2 = v2[v2.variant == "P0_primary"]; assert len(v2) == 24   # the one variant the text describes
ZM = {"clip0.001": "clip_0.001", "offset": "offset_0.01", "depthdep": "depth_dependent"}; NMAP = {"zscore": "zscore", "rankINT": "rank_normal"}; LV = {0.005: "0.005", 0.3: "0.30"}
s2 = pd.DataFrame(dict(true_editing_level=v2.true_editing.map(LV).values, zeros=v2.zero.map(ZM).values, missing_values=v2.impute.values, normalization=v2.norm.map(NMAP).values, simulated_sites_kept=v2.kept.values, significant=v2.sig.values,
                       opposite_among_significant=v2.opp_share_sig.values, opposite_among_all=v2.opp_share_all.values,
                       meets_rule=((v2.true_editing == 0.005) & (v2.sig >= num(fv("sim_min_sig"))) & (v2.opp_share_sig >= float(fv("sim_rule_pct").rstrip("%")) / 100)).values))
st_ok = (s2.meets_rule.values == (v2.status == "REPRODUCED").values).all(); K4 = ["true_editing_level", "zeros", "missing_values", "normalization"]; assert not s1.duplicated(K4).any() and not s2.duplicated(K4).any(); n2_ = len(s2); s2 = s1[K4].merge(s2, on=K4, how="left"); assert len(s2) == n2_ == len(s1) and not s2.significant.isna().any()   # row order of sheet 3
assert list(s2.columns) == list(s1.columns) and not s2[["true_editing_level", "zeros", "normalization"]].isna().any().any() and set(s1.zeros) == set(s2.zeros) and set(s1.normalization) == set(s2.normalization) and set(s1.true_editing_level) == set(s2.true_editing_level)
assert int(s2.meets_rule.sum()) == num(fv("sim2_p0_cells")) and st_ok and int(s1.meets_rule.sum()) == num(fv("sim_cells_reproduced"))
# sheet 5: the other settings of the simulation with the published steps that S1 Text cites (second implementation); read from its result files
vp = pd.read_csv(os.path.join(T, "addition8", "verify", "c_pooled.tsv"), sep="\t"); vfp = pd.read_csv(os.path.join(T, "addition8", "verify", "c_filters_pooled.tsv"), sep="\t"); FC = ["sites", "drop_lt60", "drop_gt40pct_unmeasured", "drop_sd", "kept"]
vf = pd.read_csv(os.path.join(T, "addition8", "verify", "c_filters_per_seed.tsv"), sep="\t").groupby(["variant", "level"], as_index=False)[FC].sum()
ck_ = vfp.merge(vf, on=["variant", "level"], suffixes=("", "_s")); assert len(ck_) == len(vfp) and all((ck_[c_] == ck_[c_ + "_s"]).all() for c_ in FC)   # the sums over simulated tissues equal the pooled file
vs = pd.read_csv(os.path.join(T, "addition8", "verify", "c_per_seed.tsv"), sep="\t")
SET = {"main": "Settings of sheets 1 and 2", "mix_mostly_rare": "More sites at the low true levels", "mix_mostly_edited": "More sites at the high true levels", "no_across_site_step": "Without the transformation across sites",
       "no_sd_filter": "Without the filter on low variation", "no_40pct_filter": "Without the filter on sites with over 40% of samples below 20 reads", "depth_mean_100": "Mean read depth 100", "depth_mean_100_no_sd_filter": "Mean read depth 100, without the filter on low variation", "depth_mean_25": "Mean read depth 25"}
assert set(vp.variant) == set(SET) and set(vf.variant) == set(SET) and set(vs.variant) == set(SET) and set(vp.run) == {"A", "B"}
o5 = vp.merge(vf, on=["variant", "level"], how="left", suffixes=("", "_filters")); assert len(o5) == len(vp) and (o5.kept_filters.isna() | (o5.kept == o5.kept_filters)).all() and int(o5.kept_filters.isna().sum()) == 0
o5["order"] = o5.variant.map({k: i for i, k in enumerate(SET)}); o5 = o5.sort_values(["order", "run", "level"])
o5 = pd.DataFrame(dict(setting=o5.variant.map(SET).values, simulated_tissues=o5.variant.map(vs.groupby("variant").seed.nunique()).values, steps=o5.run.map({"A": "published steps", "B": "published steps, expression of the gene removed from the value"}).values, level=o5.level.values,
                       sites=o5.sites.values, dropped_under_60_measured=o5.drop_lt60.values, dropped_over_40pct_unmeasured=o5.drop_gt40pct_unmeasured.values, dropped_sd_under_0005=o5.drop_sd.values, kept=o5.kept.values, significant=o5.sig.values, significant_opposite=o5.opp.values,
                       yield_share=np.where(o5.kept.values > 0, o5.sig.values / np.maximum(o5.kept.values, 1), np.nan)))
assert (o5.significant >= o5.significant_opposite).all() and (o5[o5.steps == "published steps"].significant == o5[o5.steps == "published steps"].significant_opposite).all() and int(o5[o5.steps != "published steps"].significant.sum()) == 0
c8 = pd.read_csv(os.path.join(T, "addition8", "8c_pooled.tsv"), sep="\t"); c8s = pd.read_csv(os.path.join(T, "addition8", "8c_by_seed.tsv"), sep="\t"); RUN = {"A": "published steps", "B": "published steps, expression of the gene removed from the value"}
c8["steps"] = c8.run.map(RUN); c8s["steps"] = c8s.run.map(RUN); assert format(int(c8[(c8.run == "A") & (c8.level == 0)].significant.iloc[0]), ",") == fv("c8a_l0_sig")
book("S3_Table", "S3 Table. Simulations: the published steps by true editing level, with and without removal of expression; and the simulation of the steps as described in the paper.",
     [("Published steps, pooled", c8.drop(columns="run")), ("Published steps, by tissue", c8s.drop(columns="run").rename(columns={"seed": "simulated_tissue_seed"})), ("Steps as described, first", s1), ("Steps as described, repeat", s2), ("Published steps, other settings", o5)],
     ["SHEETS 1 AND 2: simulation with the published steps (Methods). One row per true editing level and set of steps; %s simulated tissues of %s sites each. significant: simulated edQTLs with P below 1e-5; significant_opposite: those opposite to the eQTL." % (fv("c8_tissues"), fv("c8_sites_tissue")),
      "dropped_*: sites removed by the filters of the published code; kept_all_zero: kept sites at which no measured sample had an edited read.",
      "SHEETS 3 AND 4: the simulation of the steps as described in the paper (S1 Text). It applied the steps as the paper's Methods describe them (logit, removal of host-gene expression, normalization of each site across samples), one site at a time. The published code standardizes each site across samples, then transforms each sample to normal quantiles across sites. It uses no logit transformation.",
      "Each combination of this simulation: handling of a level of zero before the logit, value given to samples below 20 reads, normalization. Significant: simulated edQTLs with P below %s; meets_rule: at least %s significant and %s or more opposite." % (fv("sim_p"), fv("sim_min_sig"), fv("sim_rule_pct")),
      "SHEET 4 repeats sheet 3 with different random seeds; same columns.",
      "SHEET 5: the simulation with the published steps under other settings, from the repeat with different random seeds (S1 Text). setting: what differs from sheets 1 and 2; simulated_tissues: the number of simulated tissues pooled; other columns as in sheet 1.",
      "In sheet 5, dropped_sd_under_0005 counts the sites under the line of the filter on low variation; in the settings without that filter these sites are kept. yield_share is blank where no site is kept."])
# ---------------- S4 Table ----------------
reg = pd.read_csv(os.path.join(ROOT, "registry", "coloc_records.tsv"), sep="\t", dtype=str, keep_default_na=False, comment="#"); sup = reg[reg.tier_1e5.isin(["Strong", "Moderate"])].copy(); assert len(sup) == num(fv("ckm_supported"))
d = load_sites(); d["zero_share"] = d.n_zero / (d.n_samples - d.n_missing); S = d.set_index(["site", "tissue"]); rows = []
for r in sup.itertuples():
    k = (r.editing_site, r.tissue); s = S.loc[k] if k in S.index else None
    has = s is not None and s.host_sa != "" and s.in_matrix == 1 and not np.isnan(s["median"]); lead_eq = bool(has and not np.isnan(s.host_sa_eqtl_slope))
    rare = bool(has and s["median"] == 0); opp = bool(lead_eq and np.sign(s.edqtl_slope) != np.sign(s.host_sa_eqtl_slope))
    rows.append(dict(editing_site=r.editing_site.replace("_", ":"), tissue=r.tissue, outcome=r.outcome, host_gene_id=(s.host_sa if s is not None else ""), support=r.tier_1e5, H4_default_prior=float(r.H4_1e5), H4_conservative_prior=float(r.H4_1e6),
                     H4_default_prior_calibrated=(float(r.H4_1e5_cal) if r.H4_1e5_cal not in ("", "NA") else None), H4_conservative_prior_calibrated=(float(r.H4_1e6_cal) if r.H4_1e6_cal not in ("", "NA") else None),
                     host_gene_and_editing_levels_available=bool(has), median_editing_level=(float(s["median"]) if has else None), share_of_samples_with_no_edited_read=(float(s.zero_share) if has else None), rarely_edited=rare if has else None,
                     lead_variant=(s.lead if s is not None else ""), lead_variant_rsid=r.edqtl_lead_official_rsid, lead_is_host_gene_eqtl=lead_eq if has else None, edqtl_slope=(float(s.edqtl_slope) if s is not None else None), host_gene_eqtl_slope=(float(s.host_sa_eqtl_slope) if lead_eq else None),
                     rarely_edited_with_inverse_effects=bool(rare and opp)))
s4 = pd.DataFrame(rows); assert (sup.edqtl_lead_official.values == s4.lead_variant.values).all() and s4.lead_variant_rsid.str.match(r"^rs\d+$").all() and {fv("pick_lead"), fv("trap1_lead")} <= set(s4.lead_variant_rsid); assert int(s4.host_gene_and_editing_levels_available.sum()) == num(fv("ckm_assessable")) and int((s4.lead_is_host_gene_eqtl == True).sum()) == num(fv("ckm_lead_host_eqtl")) and int(s4.rarely_edited_with_inverse_effects.sum()) == num(fv("ckm_profile"))
hg = pd.read_csv(os.path.join(T, "addition6", "b_by_host_gene.tsv"), sep="\t"); assert len(hg) == num(fv("a6_genes")) and int((hg.pattern == "ALL").sum()) == num(fv("a6_genes_all"))
book("S4_Table", "S4 Table. Supported colocalizations of editing QTLs with six outcomes on both scales, with site class and direction of the host-gene eQTL, and the host genes of the screen.", [("Supported colocalizations", s4), ("Host genes", hg)],
     ["The %s colocalization tests that supported a shared signal (strong or moderate support at the default prior, released scale)." % fv("ckm_supported"), "H4: posterior probability of a shared signal, at the default (1e-5) and conservative (1e-6) priors, on the released and the calibrated scale of the edQTL statistics.",
      "Slopes are per alternative allele of the lead variant of the significant edQTL call released by GTEx in the tested tissue. lead_variant_rsid: its rsID in the variant lookup table of GTEx v8.", "Outcomes: eGFR, CKD (chronic kidney disease), AF (atrial fibrillation), HF (heart failure), Stroke, NAFLD (nonalcoholic fatty liver disease).",
      "Sheet 'Host genes': one row per host gene with a supported colocalization whose lead variant is a host-gene eQTL (%s genes). pattern: ALL, SOME or NONE of the gene's sites are rarely edited with inverse effects; best_support: Strong if any test is strong; holds_at_conservative_prior: any test supported at the conservative prior." % fv("a6_genes")])
# ---------------- S5 Table ----------------
u = pd.read_csv(os.path.join(T, "addition3", "units.tsv"), sep="\t", comment="#"); assert len(u) == num(fv("pub_units_assessable")) and int(u.profile_conservative.sum()) == num(fv("pub_units_profile"))
u = u.rename(columns={"rows": "published_rows", "sites_with_profile": "sites_rarely_edited_with_inverse_effects", "profile_conservative": "every_assessable_site", "profile_any_site": "at_least_one_site", "eqtl_coloc_same_gene_trait": "host_gene_eqtl_colocalizes_with_trait_in_published_table"})
import re as _re
_src = open(os.path.join(HERE, "..", "addition6", "10_counts.py"), encoding="utf-8").read(); GROUP = eval(_re.search(r"GROUP = (\{.*?\})\nT2G", _src, _re.S).group(1)); T2G = {t: g for g, L in GROUP.items() for t in L}
u.insert(2, "trait_group", u.trait.map(T2G)); assert u.trait_group.notna().all(); tg = pd.read_csv(os.path.join(T, "addition6", "c_by_trait_group.tsv"), sep="\t"); tt = pd.read_csv(os.path.join(T, "addition6", "c_by_trait.tsv"), sep="\t")
assert (u.groupby("trait_group").every_assessable_site.sum().reindex(tg.group).values == tg.pattern_at_every_assessable_site.values).all()
GLAB = {"Anthropometric": "Height and body mass index", "Immune-mediated": "Immune-mediated diseases", "Cardiometabolic": "Cardiometabolic traits", "Neurological and psychiatric": "Neurological and psychiatric traits"}; assert set(u.trait_group) == set(GLAB) == set(tg[tg.columns[0]]) == set(tt[tt.columns[0]]); assert (u.trait_group == "Anthropometric").any() and (tg[tg.columns[0]] == "Anthropometric").any() and (tt[tt.columns[0]] == "Anthropometric").any()   # the name printed in Fig 4A
u["trait_group"] = u.trait_group.replace(GLAB); tg[tg.columns[0]] = tg[tg.columns[0]].replace(GLAB); tt[tt.columns[0]] = tt[tt.columns[0]].replace(GLAB)
book("S5_Table", "S5 Table. Assessable published pairs of a gene and a trait, with counts of their sites, by group of traits.", [("Gene and trait pairs", u), ("By group of traits", tg), ("By trait", tt)],
     ["One row per assessable pair of a gene and a trait from the published colocalization table of Li et al. (posterior probability of a shared signal of at least 0.9).",
      "assessable_sites: sites hosted by the gene with a significant edQTL in the reported tissue, editing levels available and a lead variant that is a host-gene eQTL.", "every_assessable_site = 1: the pair is counted as at rarely edited sites with inverse effects.",
      "published_rows: rows of the published table for the pair (posterior of at least 0.9); the %s rows with an assessable site are those of these pairs that reach one." % fv("pub_rows_assessable"), "Sheets by group and by trait: published_pairs counts all %s published pairs, assessable or not." % fv("pub_units"), "trait: the label of the trait in the published table; trait_group and group: the groups of Fig 4A."])
# ---------------- S1 Data ----------------
e = entering(d, "host_sa"); fl = e[(e.stratum == "median_zero") & (e.opp == 1)].copy()
assert len(fl) == num(fv("n9_pair_zero_kn").split(" of ")[0]) + num(fv("ho_pair_zero_kn").split(" of ")[0]), len(fl)
st = pd.read_csv(os.path.join(T, "strand_step", "site_host_v3_t12.tsv"), sep="\t", dtype=str, keep_default_na=False).set_index("editing_site")
fl = pd.DataFrame(dict(editing_site=fl.site.str.replace("_", ":"), tissue=fl.tissue, first_nine_tissues=fl.nine, host_gene=st.reindex(fl.site).host_v3.values, host_gene_id=fl.host, region=fl.region, lead_variant=fl.lead,
                       samples_with_editing_level=(fl.n_samples - fl.n_missing).astype(int), median_editing_level=fl["median"], share_of_samples_with_no_edited_read=fl.zero_share.round(4), edqtl_slope=fl.edqtl_slope, host_gene_eqtl_slope=fl.host_sa_eqtl_slope)).sort_values(["tissue", "editing_site"])
PANEL = {"fig1a": "Fig1A", "fig1b": "Fig1B", "fig2a": "Fig2A", "v4_fig2b": "Fig2B", "fig2d_rho": "Fig2C_depth_expression", "fig2d_hist": "Fig2C_implied_reads", "v4_fig2c_level_depth": "Fig2C_level_depth", "v4_fig2d": "Fig2D", "v4_fig2e": "Fig2E",
         "fig2b": "Fig3A", "v4_fig3b": "Fig3B", "fig2f": "Fig3C", "fig2g": "Fig3D", "v4_fig4a": "Fig4A", "v4_fig4b": "Fig4B", "v4_fig4c": "Fig4C", "s1fig": "S1Fig", "s2fig_a": "S2FigA", "s2fig_b": "S2FigB", "s2fig_c": "S2FigC", "s3fig_a": "S3FigA", "s3fig_b": "S3FigB", "s3fig_c": "S3FigC"}
def panel(k):   # the values behind a panel, with columns and values named as the panel prints them (no value changed)
    x = pd.read_csv(os.path.join(FD, k + ".tsv"), sep="\t")
    if k == "s3fig_a":
        assert x.scope.str.contains("index tissue").sum() == 2
        x = pd.DataFrame(dict(scope_searched=x.scope.str.replace("index tissue", "tested tissue"), with_supported_colocalization_count=x.coloc_spec, with_supported_colocalization_total=x.coloc_units, without_supported_colocalization_count=x.other_spec, without_supported_colocalization_total=x.other_units))
    if k == "s3fig_b":
        LK = {"lead is host sQTL only": "Lead is a host-gene splicing QTL only", "lead is host eQTL": "Lead is a host-gene eQTL", "editing-specific": "Lead is neither a host-gene eQTL nor a splicing QTL"}; CL = {"SHARED": "Shared", "DISTINCT": "Distinct", "NOT ASSESSABLE": "Undecided"}
        assert set(x.lookup_call_r1_3way) == set(LK) and set(x.call_1e5_rel) == set(CL); tot = int(x.pairs.sum())
        x = x.set_index(["lookup_call_r1_3way", "call_1e5_rel"]).reindex(pd.MultiIndex.from_product([list(LK), list(CL)], names=["lookup_call_r1_3way", "call_1e5_rel"]), fill_value=0).reset_index()   # the two empty cells, printed as 0 in the panel
        x = pd.DataFrame(dict(lookup_of_the_lead_variant=x.lookup_call_r1_3way.map(LK), colocalization_with_the_host_gene_eqtl=x.call_1e5_rel.map(CL), pairs=x.pairs)); assert len(x) == 9 and int(x.pairs.sum()) == tot == num(fv("pilot_pairs"))
    if k == "fig2b": assert x.label.str.contains(" | ", regex=False).all(); x["label"] = x.label.str.replace(" | ", " ", regex=False)
    if k == "v4_fig4a": assert set(x.group) == set(GLAB) and len(x) == 4; x["group"] = x.group.replace(GLAB)
    if k == "fig1b": assert (x["set"] == "Host genes new to the forty").sum() == 2; x["set"] = x["set"].replace({"Host genes new to the forty": "Host genes the nine had not contributed"})
    if k == "s2fig_b": assert x.kind.isin(["UTR (3')", "UTR (5')"]).any(); x["kind"] = x.kind.replace({"UTR (3')": "3′ UTR", "UTR (5')": "5′ UTR"})
    return x
sheets = [("edQTLs flagged", fl)] + [(nm, panel(k)) for k, nm in PANEL.items()]
for nm_, df_ in sheets:
    for bad_ in ("editing-specific", "NOT ASSESSABLE", "index tissue", " | ", "Anthropometric"): assert not df_.astype(str).apply(lambda c_: c_.str.contains(bad_, regex=False)).any().any() and bad_ not in " ".join(df_.columns), (nm_, bad_)
book("S1_Dataset", "S1 Dataset. Editing QTLs at rarely edited sites with inverse effects in 49 tissues, and the values behind each figure.", sheets,
     ["Sheet 'edQTLs flagged': every pair of a site and a tissue with a significant edQTL at a rarely edited site (median editing level of zero) whose lead variant is a significant eQTL of the host gene in the same tissue with a slope of opposite sign (%s pairs)." % format(len(fl), ","),
      "Slopes are per alternative allele of the lead variant, as released by GTEx. Coordinates are GRCh38.", "Other sheets: the values behind each figure panel, named by panel (Fig1A ... S3FigC). The values behind Fig 1C are S1 Table.",
      "Recurring columns: k = count, n = total, share = k / n, lo and hi = lower and upper bound of the 95% interval drawn in the panel, label = the label printed in the panel.",
      "band Z1 to Z4: share of measured samples with no edited read (under 50%, 50% to 80%, 80% to 95%, 95% or more; also in the column label). missing M1 to M3: share of samples without a value (under 5%, 5% to 30%, over 30%).",
      "stratum: median_zero = rarely edited sites (median editing level of zero), median_above_zero = other sites. host: host gene (Ensembl identifier). median_rho: for each host gene, the median over its pairs of a site and a tissue of the correlation shown in the panel.",
      "Fig2C_implied_reads: lo and hi are the bounds of each bin of implied edited reads. Fig2D: cls = rarely_edited or other sites; predicted and observed = predicted and released edQTL slope; example = locus marked in the panel.",
      "Fig2E: run A = published steps, run B = published steps with the expression of the gene removed from the value; level = true editing level; kept = simulated sites kept; yield_share = significant / kept, with its minimum and maximum over the simulated tissues.",
      "Fig3D: vid = GTEx variant identifier; z_edqtl and z_eqtl = z-scores per alternative allele; is_lead marks the lead variant. Fig4A: every, some, none = pairs at which every, some or no assessable site is rarely edited with inverse effects. Fig4B: pattern ALL, SOME, NONE as in S4 Table.",
      "Fig4C: value_z = the published value, reconstructed and standardized within the site; sample_class as in the key of the panel; r = the Pearson correlation of value_z with host-gene expression (host_tpm) after a rank-based inverse normal transformation, across the samples of the locus (one value per locus).",
      "S3FigA: count = units whose lead variant is no significant eQTL or splicing QTL in the scope searched; total = units in the group. The unit is the lead variant with host gene and tissue (host gene, tested tissue), with tissue (any gene, tested tissue), with host gene (host gene, nine tissues), or the lead variant alone (any gene, nine tissues).",
      "Fig1A: pairs = pairs of a site and a tissue behind the host genes counted. Fig2C_implied_reads: count = values in the bin (one value per site and sample with an edited read). Fig3D: pos = position of the variant and site_pos = position of the editing site (GRCh38); p_edqtl and p_eqtl = P values. Fig4B: of_which_hold_at_conservative_prior = genes whose support holds at the conservative prior."])
print("flag list rows", len(fl), "tissues", fl.tissue.nunique())
