# Author: Bertrand Chin-Ming Tan
# T12 Addition 6 (addition6/PLAN.md): counts from existing tables. No statistic, no test.
# Run: python -X utf8 -I -u results/phase4/t12/addition6/10_counts.py
import os, sys, json, gzip, re, collections
import numpy as np, pandas as pd, openpyxl
A6 = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(A6, "..", "run"))
from common import *
HERE = A6; T12 = os.path.abspath(os.path.join(A6, "..")); R = {}
def W(name, df): df.to_csv(os.path.join(A6, name + ".tsv"), sep="\t", index=False); return df
sym = collections.defaultdict(set); id2sym = {}
with gzip.open(os.path.join(ROOT, "data", "gencode.v26.genes.gtf.gz"), "rt") as f:
    for ln in f:
        if ln.startswith("#"): continue
        p = ln.split("\t")
        if p[2] == "gene" and "_PAR_Y" not in p[8]:
            n = re.search(r'gene_name "([^"]+)"', p[8]).group(1); i = re.search(r'gene_id "([^"]+)"', p[8]).group(1).split(".")[0]; sym[n].add(i); id2sym[i] = n
d = load_sites(); d["zero_share"] = d.n_zero / (d.n_samples - d.n_missing); S = d.set_index(["site", "tissue"]); assert S.index.is_unique

# ---------------- screen: supported tests with site class and direction (definitions of S4 Table) ----------------
reg = pd.read_csv(os.path.join(ROOT, "registry", "coloc_records.tsv"), sep="\t", dtype=str, keep_default_na=False, comment="#")
sup = reg[reg.tier_1e5.isin(["Strong", "Moderate"])].copy(); rows = []
for r in sup.itertuples():
    k = (r.editing_site, r.tissue); s = S.loc[k] if k in S.index else None
    has = s is not None and s.host_sa != "" and s.in_matrix == 1 and not np.isnan(s["median"]); lead_eq = bool(has and not np.isnan(s.host_sa_eqtl_slope))
    rows.append(dict(site=r.editing_site, tissue=r.tissue, outcome=r.outcome, host=(s.host_sa if s is not None else ""), registry_gene=r.gene, support=r.tier_1e5, support_conservative=r.tier_1e6,
                     H4_default=float(r.H4_1e5), H4_conservative=float(r.H4_1e6), has=bool(has), lead_eq=lead_eq, median=(float(s["median"]) if has else np.nan), zero_share=(float(s.zero_share) if has else np.nan),
                     lead=(s.lead if s is not None else ""), edqtl_slope=(float(s.edqtl_slope) if s is not None else np.nan), eqtl_slope=(float(s.host_sa_eqtl_slope) if lead_eq else np.nan)))
t = pd.DataFrame(rows); t["cls"] = np.where(~t.has, "", np.where(t["median"] == 0, "rarely edited", "other"))
t["direction"] = np.where(~t.lead_eq, "", np.where(np.sign(t.edqtl_slope) != np.sign(t.eqtl_slope), "inverse", "same")); t["pattern"] = (t.cls == "rarely edited") & (t.direction == "inverse")
t["host_symbol"] = t.host.map(id2sym).fillna(""); t["holds_conservative"] = t.support_conservative.isin(["Strong", "Moderate"])
R["reproduction"] = dict(supported=len(t), host_gene_and_levels=int(t.has.sum()), lead_is_host_eqtl=int(t.lead_eq.sum()), rarely_edited_inverse=int(t.pattern.sum()))
assert (R["reproduction"]["supported"], R["reproduction"]["host_gene_and_levels"], R["reproduction"]["lead_is_host_eqtl"], R["reproduction"]["rarely_edited_inverse"]) == (218, 205, 97, 56), R["reproduction"]
W("screen_supported_tests", t)
L = t[t.lead_eq].copy(); L["st"] = L.site + "|" + L.tissue
# (a)
a = []
for cls in ("rarely edited", "other"):
    for di in ("inverse", "same"):
        x = L[(L.cls == cls) & (L.direction == di)]
        a.append(dict(site_class=cls, direction=di, tests=len(x), tests_strong=int((x.support == "Strong").sum()), tests_moderate=int((x.support == "Moderate").sum()),
                      tests_holding_at_conservative_prior=int(x.holds_conservative.sum()), sites_within_tissue=x.st.nunique(), distinct_coordinates=x.site.nunique(), host_genes=x.host.nunique(), genes=", ".join(sorted(x.host_symbol.unique()))))
A = W("a_two_by_two", pd.DataFrame(a)); R["a"] = A.drop(columns="genes").to_dict("records")
gc = L.groupby("host").apply(lambda x: len(set(zip(x.cls, x.direction)))); R["a_host_genes_total"] = int(L.host.nunique()); R["a_host_genes_in_more_than_one_cell"] = int((gc > 1).sum())
R["a_sites_total"] = int(L.st.nunique()); R["a_coordinates_total"] = int(L.site.nunique())
R["a_other_class_by_gene"] = {di: int(L[(L.cls == "other") & (L.direction == di)].host.nunique()) for di in ("inverse", "same")}
# concentration of the tests with the pattern
pt = L[L.pattern]; R["pattern_tests_concentration"] = dict(by_gene_top3=pt.host_symbol.value_counts().head(3).to_dict(), by_tissue=pt.tissue.value_counts().to_dict(), by_outcome=pt.outcome.value_counts().to_dict(),
                                                           by_support=pt.support.value_counts().to_dict(), holding_at_conservative_prior=int(pt.holds_conservative.sum()), H4_conservative_under_0_5=int((pt.H4_conservative < 0.5).sum()),
                                                           sites_within_tissue=int(pt.st.nunique()), coordinates=int(pt.site.nunique()), host_genes=int(pt.host.nunique()))
# (b)
b = []
for h, x in L.groupby("host"):
    sp = x.drop_duplicates("st"); k = int(sp.pattern.sum()); n = len(sp)
    b.append(dict(host_gene=id2sym.get(h, h), gene_id=h, outcomes=", ".join(sorted(x.outcome.unique())), tissues=", ".join(sorted(x.tissue.unique())), tests=len(x), sites_within_tissue=n, distinct_coordinates=x.site.nunique(),
                  sites_rarely_edited_inverse=k, sites_rarely_edited_same=int(((sp.cls == "rarely edited") & (sp.direction == "same")).sum()), sites_other_inverse=int(((sp.cls == "other") & (sp.direction == "inverse")).sum()),
                  sites_other_same=int(((sp.cls == "other") & (sp.direction == "same")).sum()), pattern=("ALL" if k == n else ("SOME" if k > 0 else "NONE")),
                  best_support=("Strong" if (x.support == "Strong").any() else "Moderate"), tests_strong=int((x.support == "Strong").sum()), tests_moderate=int((x.support == "Moderate").sum()),
                  holds_at_conservative_prior=("yes" if x.holds_conservative.any() else "no"), tests_holding_at_conservative_prior=int(x.holds_conservative.sum()),
                  best_H4_default=float(x.H4_default.max()), best_H4_conservative=float(x.H4_conservative.max())))
B = W("b_by_host_gene", pd.DataFrame(b).sort_values(["pattern", "best_support", "host_gene"], ascending=[True, False, True]))
R["b_counts"] = [dict(pattern=p, best_support=s, genes=int(((B.pattern == p) & (B.best_support == s)).sum()), of_which_hold_at_conservative_prior=int(((B.pattern == p) & (B.best_support == s) & (B.holds_at_conservative_prior == "yes")).sum()))
                 for p in ("ALL", "SOME", "NONE") for s in ("Strong", "Moderate")]
R["b_totals"] = dict(genes=len(B), ALL=int((B.pattern == "ALL").sum()), SOME=int((B.pattern == "SOME").sum()), NONE=int((B.pattern == "NONE").sum()), hold_conservative=int((B.holds_at_conservative_prior == "yes").sum()),
                     ALL_by_outcome={o: int(B[(B.pattern == "ALL") & B.outcomes.str.contains(o)].shape[0]) for o in sorted(L.outcome.unique())})

# ---------------- (c) published pairs by trait group ----------------
src = open(os.path.join(T12, "run", "40_addition3.py"), encoding="utf-8").read(); TRAIT = eval(re.search(r"TRAIT = (\{.*?\})\ndef trait", src, re.S).group(1)); trait = lambda x: TRAIT.get(x, x)
GROUP = {"Anthropometric": ["Height", "BMI"],
         "Immune-mediated": ["Asthma", "Atopic-Dermatitis_EAGLE_2015", "Autoimmune-Thyroid-Disease_Cooper_2012", "Celiac-Disease_Trynka_2011", "Crohns-Disease", "Inflammatory-Bowel-Disease", "Ulcerative-Colitis", "Lupus_Bentham_2015",
                             "Multiple-Sclerosis", "Primary-Biliary-Cirrhosis_Cordell_2015", "Primary-Sclerosing-Cholangitis_Ji_2017", "Psoriasis_Tsoi_2012", "Rheumatoid arthritis", "Systemic-Sclerosis_Lopez-Isac_2019", "Type 1 diabetes"],
         "Cardiometabolic": ["Coronary-Artery-Disease_Nelson_2017", "HDL cholesterol", "LDL cholesterol", "Total cholesterol", "Triglycerides", "T2D_Mahajan_Europeans"],
         "Neurological and psychiatric": ["Alzheimers_Jansen_2018", "Amyotrophic lateral sclerosis", "Parkinsons_Pankratz_2012", "Depression-Meta-Analysis", "Neuroticism_Luciano_2017", "Schizophrenia"],
         "Other": ["Exfoliation-Syndrome_Aung_2017"]}
T2G = {tr: g for g, L_ in GROUP.items() for tr in L_}; assert len(T2G) == 30
wb = openpyxl.load_workbook(os.path.join(ROOT, "data", "edqtl", "M5.xlsx"), read_only=True); hdr = None; rr = []
for r in wb["edQTL_gwas_coloc"].iter_rows(values_only=True):
    if r[0] is None or str(r[0]).startswith("#"): continue
    if hdr is None: hdr = [str(x) for x in r]; continue
    rr.append(r)
ed = pd.DataFrame(rr, columns=hdr); ed["COLOC_h4"] = ed.COLOC_h4.astype(float); ed["trait"] = ed.GWAS_trait.map(trait); ed["gene_name"] = ed.gene_name.astype(str)
assert set(ed.trait) == set(T2G), set(ed.trait) ^ set(T2G)
P = ed[ed.COLOC_h4 >= 0.9].copy(); assert len(P) == 1974; allu = P.drop_duplicates(["gene_name", "trait"])[["gene_name", "trait"]]; assert len(allu) == 831
u = pd.read_csv(os.path.join(T12, "addition3", "units.tsv"), sep="\t", comment="#"); FV = json.load(open(os.path.join(T12, "draft", "facts_t12_v3.json"), encoding="utf-8")); NA_, NP_ = int(FV["pub_units_assessable"]["value"]), int(FV["pub_units_profile"]["value"]); assert len(u) == NA_ and int(u.profile_conservative.sum()) == NP_
c = allu.merge(u, left_on=["gene_name", "trait"], right_on=["gene", "trait"], how="left"); c["assessable"] = c.gene.notna().astype(int); c["group"] = c.trait.map(T2G); assert int(c.assessable.sum()) == NA_
def agg(g): return pd.Series(dict(published_pairs=len(g), assessable_pairs=int(g.assessable.sum()), pattern_at_every_assessable_site=int(g.profile_conservative.fillna(0).sum()), pattern_at_one_or_more_sites=int(g.profile_any_site.fillna(0).sum())))
CG = c.groupby("group").apply(agg).reset_index(); CT = c.groupby(["group", "trait"]).apply(agg).reset_index()
order = list(GROUP); CG["o"] = CG.group.map(order.index); CG = CG.sort_values("o").drop(columns="o"); W("c_by_trait_group", CG); W("c_by_trait", CT); R["c_by_group"] = CG.to_dict("records"); R["c_by_trait"] = CT.to_dict("records")
assert int(CG.published_pairs.sum()) == 831 and int(CG.pattern_at_every_assessable_site.sum()) == NP_

# ---------------- (d) lookup against colocalization, by site class ----------------
pl = pd.read_csv(os.path.join(ROOT, "results", "phase4", "t11", "A6_coloc_call_pilot", "pairs.tsv"), sep="\t", comment="#", dtype=str, keep_default_na=False)
def cl(r):
    k = (r.editing_site, r.tissue)
    if k not in S.index: return "class not available"
    s = S.loc[k]
    if s.in_matrix != 1 or np.isnan(s["median"]): return "class not available"
    return "rarely edited" if s["median"] == 0 else "other"
pl["site_class"] = [cl(r) for r in pl.itertuples()]; pl["coloc"] = pl.call_1e5_rel.replace({"NOT ASSESSABLE": "undecided"}).str.lower()
D0 = pl.groupby(["lookup_call_r1_3way", "call_1e5_rel"]).size().reset_index(name="pairs"); fb = pd.read_csv(os.path.join(T12, "figs", "data", "s3fig_b.tsv"), sep="\t")
assert D0.merge(fb, on=["lookup_call_r1_3way", "call_1e5_rel"], how="outer", suffixes=("", "_fig")).eval("pairs == pairs_fig").all(), "S3 Fig B not reproduced"
D = pl.groupby(["lookup_call_r1_3way", "site_class", "coloc"]).size().reset_index(name="pairs"); W("d_lookup_by_coloc_by_class", D); R["d"] = D.to_dict("records"); R["d_unsplit"] = D0.to_dict("records"); R["d_pairs"] = len(pl)

# ---------------- (e) every site of TRAP1 and TNFRSF14 with a colocalization ----------------
GENES = {"TRAP1": "ENSG00000126602", "TNFRSF14": "ENSG00000157873"}; assert all(sym[g] == {i} for g, i in GENES.items())
def siterow(site, tissue):
    k = (site, tissue)
    if k not in S.index: return dict(note="site has no significant edQTL in this tissue")
    s = S.loc[k]; has = s.in_matrix == 1 and not np.isnan(s["median"]); le = not np.isnan(s.host_sa_eqtl_slope)
    return dict(median_level=(float(s["median"]) if has else None), share_no_edited_read=(float(s.zero_share) if has else None), site_class=(("rarely edited" if s["median"] == 0 else "other") if has else "no editing levels"),
                lead=s.lead, lead_is_host_gene_eqtl=("yes" if le else "no"), edqtl_slope=float(s.edqtl_slope), host_eqtl_slope=(float(s.host_sa_eqtl_slope) if le else None),
                direction=(("inverse" if np.sign(s.edqtl_slope) != np.sign(s.host_sa_eqtl_slope) else "same") if le else "not defined (lead not a host-gene eQTL)"), note="")
E = []
for g, gid in GENES.items():
    for r in t[t.host == gid].itertuples():
        E.append(dict(gene=g, source="screen", site=r.site, tissue=r.tissue, trait=r.outcome, posterior="%.3f / %.3f (default / conservative; %s)" % (r.H4_default, r.H4_conservative, r.support)) | siterow(r.site, r.tissue))
    by = {k: x for k, x in d[d.host_sa == gid].groupby("tissue")}
    for r in P[P.gene_name == g].itertuples():
        ti = str(r.tissue).replace("_", "-"); Sg = by.get(ti)
        if Sg is None: E.append(dict(gene=g, source="published", site="", tissue=ti, trait=r.trait, posterior="%.3f" % r.COLOC_h4, note="no significant site hosted by the gene in this tissue")); continue
        key = str(r.ref_SNP); hits = set()
        with gzip.open(os.path.join(ROOT, "data", "edqtl", "extracted", ti + ".signif_variant_site_pairs.txt.gz"), "rt") as f:
            h = f.readline().rstrip("\n").split("\t"); ia, ib = h.index("variant_id"), h.index("gene_id")
            for ln in f:
                p = ln.split("\t"); v = p[ia].split("_")
                if v[0][3:] + "_" + v[1] == key: hits.add(p[ib])
        hit = Sg[Sg.site.isin(hits)]; how = "through the reported variant" if len(hit) else "all sites of the gene"; use = hit if len(hit) else Sg
        for s in use.itertuples(): E.append(dict(gene=g, source="published", site=s.site, tissue=ti, trait=r.trait, posterior="%.3f" % r.COLOC_h4, reached=how) | siterow(s.site, ti))
Edf = W("e_trap1_tnfrsf14_sites", pd.DataFrame(E)); R["e_rows"] = {g: int((Edf.gene == g).sum()) for g in GENES}
R["e_named_sites_present"] = dict(TRAP1_better_edited_site_listed=bool(((Edf.gene == "TRAP1") & (Edf.site_class == "other")).any()), TNFRSF14_spleen_site_listed=bool(((Edf.gene == "TNFRSF14") & (Edf.tissue == "Spleen") & (Edf.site != "")).any()))
dflt = lambda o: o.item() if hasattr(o, "item") else str(o)
json.dump(R, open(os.path.join(A6, "results.json"), "w"), indent=1, default=dflt); print(json.dumps(R, indent=1, default=dflt))
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30); pd.set_option("display.max_rows", 200); pd.set_option("display.max_colwidth", 60)
print(B.drop(columns=["gene_id", "tissues"]).to_string(index=False)); print(Edf.drop(columns=["lead"]).to_string(index=False))
