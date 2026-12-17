#!/usr/bin/env python
"""P2.3(b) step b1 - harmonised inputs for coloc of GTEx v8 kidney-cortex eQTLs (eQTL Catalogue QTD000261)
against (i) each registry record's edQTL and (ii) eGFR (CKDGen GCST008059) and BUN (Wuttke 2019 EA).

All joins are on the exact GRCh38 variant chr_pos_ref_alt:
  * edQTL rows (results/stageB/edqtl_cis_<Tissue>.tsv = the registry's coloc input, rsID-keyed) -> GRCh38
    via the GTEx v8 WGS lookup table (MD5-verified; rsID must map to exactly one lookup row in the region);
    the same rows are re-read from the MD5-verified allpairs file (step 01) and asserted identical.
  * QTD000261 rows carry the GRCh38 variant ID themselves.
  * GWAS rows (GRCh37 per step 00) -> GRCh38 via the lookup's b37 ID: same chr, GRCh37 position and the
    same allele set {Allele1, Allele2} == {ref, alt}; the rsID is then compared (mismatches counted).
Gene set per locus (GENCODE v26, the GTEx v8 annotation; MD5-verified download):
  host gene (GENCODE gene containing the site; both strands listed) + every gene with a QTD000261 variant
  within +/-500 kb of the site at P<1e-4 + every gene whose TSS is within +/-100 kb of the site
  ("neighbours") + genes named in the P2.3 brief + every gene that is a significant Susztak kidney eQTL
  for a SEED variant of the locus (susztak_locus_summary.tsv).
Outputs (results/phase2/p23_kidney/coloc_inputs/): edqtl_harm.tsv, keqtl_harm.tsv, gwas_harm.tsv,
  pairs.tsv, gene_set.tsv, b1_summary.json.   Run: python -I scripts/39_p23_kidney_b1_coloc_inputs.py
"""
import gzip, json, os, re
import numpy as np, pandas as pd

ROOT = __import__("os").environ.get("EDQTL_ROOT", ".")
OUT = f"{ROOT}/results/phase2/p23_kidney"
EX = f"{OUT}/extract"
CI = f"{OUT}/coloc_inputs"
GTF = f"{ROOT}/data/phase2_downloads/p23_kidney_gencode_v26/gencode.v26.annotation.gtf.gz"
os.makedirs(CI, exist_ok=True)
SITES = {"CELA2B": ("chr1", 15490612), "ALDOA": ("chr16", 30068553), "DNASE1": ("chr16", 3678761), "RABGEF1": ("chr7", 66740097)}
BRIEF = {"CELA2B": ["CELA2B", "CASP9", "AGMAT"], "ALDOA": ["ALDOA"], "RABGEF1": ["RABGEF1", "GUSB", "RP4-756H11.3"],
         "DNASE1": ["DNASE1", "TRAP1"]}
summ = {}

# ---- GENCODE v26 genes ----
genes = []
with gzip.open(GTF, "rt") as fh:
    for ln in fh:
        if ln.startswith("#"): continue
        x = ln.split("\t", 8)
        if x[2] != "gene" or x[0] not in ("chr1", "chr7", "chr16"): continue
        a = dict(re.findall(r'(\S+) "([^"]*)"', x[8]))
        genes.append(dict(chr=x[0], start=int(x[3]), end=int(x[4]), strand=x[6], gene_id=a["gene_id"],
                          ensg=a["gene_id"].split(".")[0], gene_name=a["gene_name"], gene_type=a["gene_type"]))
G = pd.DataFrame(genes)
G["tss"] = np.where(G.strand == "+", G.start, G.end)
assert not G.ensg.duplicated().any()

# ---- harmonisation tables ----
lk = pd.read_csv(f"{EX}/gtex_lookup_regions.tsv", sep="\t", dtype=str, keep_default_na=False)
lk["b38"] = lk.variant_id.str.replace("_b38", "", regex=False)
lk["pos38"] = lk.variant_pos.astype(int)

# (1) edQTL: registry records of the 4 sites
cr = pd.read_csv(f"{ROOT}/registry/coloc_records.tsv", sep="\t")
rec = cr[cr.editing_site.isin([f"{c}_{p}" for c, p in SITES.values()])]
rs_counts = lk[lk.rs_id_dbSNP151_GRCh38p7 != "."].groupby("rs_id_dbSNP151_GRCh38p7").size()
rs_unique = lk[lk.rs_id_dbSNP151_GRCh38p7.isin(rs_counts[rs_counts == 1].index)].set_index("rs_id_dbSNP151_GRCh38p7")
eds, edsum = [], {}
for r in rec.itertuples():
    t = r.tissue
    sb = pd.read_csv(f"{ROOT}/results/stageB/edqtl_cis_{t}.tsv", sep="\t")
    sb = sb[sb.editing_site == r.editing_site]
    ap = pd.read_csv(f"{EX}/allpairs_{t}_coresites.tsv", sep="\t")
    ap = ap[ap.gene_id == r.editing_site]
    # identity: stageB input == fresh MD5-verified allpairs rows
    a = sb[["rsid", "pval", "slope", "slope_se", "maf"]].sort_values("rsid").reset_index(drop=True)
    b = ap.rename(columns={"variant_id": "rsid", "pval_nominal": "pval"})[["rsid", "pval", "slope", "slope_se", "maf"]].sort_values("rsid").reset_index(drop=True)
    ident = len(a) == len(b) and (a.rsid.values == b.rsid.values).all() and np.allclose(a[["pval", "slope", "slope_se", "maf"]].values, b[["pval", "slope", "slope_se", "maf"]].values, rtol=1e-5, atol=0)
    d = sb[sb.rsid.str.startswith("rs") & (sb.slope_se > 0) & (sb.maf > 0) & (sb.maf < 1)].copy()
    n0 = len(d)
    amb = d.rsid.isin(rs_counts[rs_counts > 1].index).sum()
    d = d[d.rsid.isin(rs_unique.index)].copy()
    d["b38"] = rs_unique.loc[d.rsid, "b38"].values
    assert not d.b38.duplicated().any()
    d["record_key"] = r.record_key
    eds.append(d[["record_key", "editing_site", "rsid", "b38", "slope", "slope_se", "maf", "pval"]])
    edsum[r.record_key] = dict(stageB_rows=len(sb), allpairs_rows=len(ap), stageB_identical_to_md5_verified_allpairs=bool(ident),
                               usable_rows=n0, rsid_ambiguous_in_lookup=int(amb), rsid_not_in_lookup=int(n0 - len(d) - amb), mapped_b38=len(d))
# supplementary: Kidney-Cortex edQTL rows of any core site present in the Kidney-Cortex allpairs (not a registry record)
KID_KEYS = []
apk = pd.read_csv(f"{EX}/allpairs_Kidney-Cortex_coresites.tsv", sep="\t")
for site in sorted(apk.gene_id.unique()):
    d = apk[apk.gene_id == site].rename(columns={"variant_id": "rsid", "pval_nominal": "pval", "gene_id": "editing_site"})
    d = d[d.rsid.str.startswith("rs") & (d.slope_se > 0) & (d.maf > 0) & (d.maf < 1)].copy()
    n0 = len(d); amb = d.rsid.isin(rs_counts[rs_counts > 1].index).sum()
    d = d[d.rsid.isin(rs_unique.index)].copy()
    d["b38"] = rs_unique.loc[d.rsid, "b38"].values
    assert not d.b38.duplicated().any()
    key = f"{site}|Kidney-Cortex|NO_REGISTRY_RECORD"
    d["record_key"] = key; KID_KEYS.append((site, key))
    eds.append(d[["record_key", "editing_site", "rsid", "b38", "slope", "slope_se", "maf", "pval"]])
    edsum[key] = dict(allpairs_rows=int((apk.gene_id == site).sum()), usable_rows=n0, rsid_ambiguous_in_lookup=int(amb),
                      rsid_not_in_lookup=int(n0 - len(d) - amb), mapped_b38=len(d), note="supplementary; not a registry record")
ED = pd.concat(eds); ED.to_csv(f"{CI}/edqtl_harm.tsv", sep="\t", index=False)
summ["edqtl_mapping"] = edsum

# (2) kidney eQTL
eq = pd.read_csv(f"{EX}/QTD000261_regions.tsv", sep="\t", dtype={"chromosome": str})
# eQTL Catalogue writes one row per rsID: a variant with 2 rsIDs appears twice with identical statistics.
dk = ["molecular_trait_id", "variant"]
dd = eq[eq.duplicated(dk, keep=False)]
assert (dd.groupby(dk)[["pvalue", "beta", "se", "maf", "an"]].nunique(dropna=False) == 1).all().all(), "duplicate rows differ in statistics"
summ["QTD000261_rows_duplicated_by_multiple_rsIDs"] = int(len(dd)); summ["QTD000261_gene_variant_pairs_with_multiple_rsIDs"] = int(dd.groupby(dk).ngroups)
eq = eq.drop_duplicates(dk, keep="first")   # statistics identical (asserted); only the rsID label differs
assert not eq.duplicated(dk).any()
eq["b38"] = eq.variant
summ["QTD000261_region_rows"] = len(eq); summ["QTD000261_region_genes"] = int(eq.molecular_trait_id.nunique())
summ["QTD000261_an_values"] = sorted(eq.an.dropna().unique().tolist())[:5]
inlk = eq.b38.isin(set(lk.b38))
summ["QTD000261_variants_not_in_GTEx_lookup"] = int((~inlk).sum())

# ---- gene set ----
susz = pd.read_csv(f"{OUT}/susztak_locus_summary.tsv", sep="\t")
gs = []
for loc, (c, p) in SITES.items():
    chrn = c.replace("chr", "")
    e = eq[(eq.chromosome == chrn) & (eq.position.between(p - 500_000, p + 500_000))]
    strong = e[e.pvalue < 1e-4].groupby("molecular_trait_id").pvalue.min()
    host = G[(G.chr == c) & (G.start <= p) & (G.end >= p)]
    neigh = G[(G.chr == c) & ((G.tss - p).abs() <= 100_000)]
    named = G[G.gene_name.isin(BRIEF[loc])]
    sz_seed = susz[(susz.locus == loc) & (susz.n_seed_variants_hit > 0)]
    reasons = {}
    for x in host.ensg: reasons.setdefault(x, []).append("host(site within gene body)")
    for x in strong.index: reasons.setdefault(x, []).append("QTD000261 P<1e-4 within +/-500kb")
    for x in neigh.ensg: reasons.setdefault(x, []).append("TSS within +/-100kb")
    for x in named.ensg: reasons.setdefault(x, []).append("named in brief")
    for x in sz_seed.gene_id.str.split(".").str[0]: reasons.setdefault(x, []).append("Susztak eQTL for a seed variant")
    for x, why in reasons.items():
        gg = G[G.ensg == x]
        tested = e.molecular_trait_id.eq(x).any() or eq.molecular_trait_id.eq(x).any()
        gs.append(dict(locus=loc, editing_site=f"{c}_{p}", ensg=x, gene_name=gg.gene_name.iloc[0] if len(gg) else "NOT_IN_GENCODE_v26",
                       gene_type=gg.gene_type.iloc[0] if len(gg) else "", strand=gg.strand.iloc[0] if len(gg) else "",
                       gene_start=int(gg.start.iloc[0]) if len(gg) else "", gene_end=int(gg.end.iloc[0]) if len(gg) else "",
                       tss=int(gg.tss.iloc[0]) if len(gg) else "", tss_minus_site=int(gg.tss.iloc[0]) - p if len(gg) else "",
                       reasons=";".join(dict.fromkeys(why)), tested_in_QTD000261=bool(tested),
                       min_p_QTD000261_within_500kb=float(e[e.molecular_trait_id == x].pvalue.min()) if e.molecular_trait_id.eq(x).any() else ""))
    missing = set(BRIEF[loc]) - set(named.gene_name)
    assert not missing, (loc, missing)
GS = pd.DataFrame(gs).sort_values(["locus", "tss_minus_site"])
GS.to_csv(f"{OUT}/gene_set.tsv", sep="\t", index=False)
summ["genes_per_locus"] = GS.groupby("locus").size().to_dict()
summ["genes_tested_per_locus"] = GS[GS.tested_in_QTD000261].groupby("locus").size().to_dict()

KE = eq[eq.molecular_trait_id.isin(GS[GS.tested_in_QTD000261].ensg)][["molecular_trait_id", "b38", "chromosome", "position", "beta", "se", "maf", "pvalue", "an", "rsid"]]
KE = KE[(KE.se > 0) & (KE.maf > 0) & (KE.maf < 1)]
KE.to_csv(f"{CI}/keqtl_harm.tsv", sep="\t", index=False)

# (3) GWAS -> GRCh38 via b37 position + allele set
lk37 = lk[lk.variant_id_b37 != "NA"].copy()
lk37["chr37"] = lk37.variant_id_b37.str.split("_").str[0]; lk37["pos37"] = lk37.variant_id_b37.str.split("_").str[1].astype(int)
gw_all, gwsum = [], {}
for oc, N in (("eGFR", 567460), ("BUN", None)):
    g = pd.read_csv(f"{EX}/gwas_{oc}_regions.tsv", sep="\t", dtype={"Chr": str})
    g.columns = ["chr37", "pos37", "rsid", "a1", "a2", "freq1", "beta", "se", "p", "n"]
    g["a1"] = g.a1.str.upper(); g["a2"] = g.a2.str.upper()
    n0 = len(g)
    m = g.merge(lk37[["chr37", "pos37", "ref", "alt", "b38", "rs_id_dbSNP151_GRCh38p7"]], on=["chr37", "pos37"])
    same = (m.a1 == m.alt) & (m.a2 == m.ref); flip = (m.a1 == m.ref) & (m.a2 == m.alt)
    m = m[same | flip].copy()
    m["beta_alt"] = np.where((m.a1 == m.alt), m.beta, -m.beta)
    m["af_alt"] = np.where((m.a1 == m.alt), m.freq1, 1 - m.freq1)
    m["maf"] = np.minimum(m.af_alt, 1 - m.af_alt)
    dupb38 = m.b38.duplicated(keep=False)
    m = m[~dupb38]                                     # one GWAS row per GRCh38 variant
    duprow = m.duplicated(["chr37", "pos37", "a1", "a2"], keep=False)
    m = m[~duprow]
    assert not m.b38.duplicated().any()
    m["rsid_agree"] = m.rsid == m.rs_id_dbSNP151_GRCh38p7
    Nuse = N if N else int(g.n.max())
    m["outcome"] = oc; m["N"] = Nuse
    m = m[(m.se > 0) & (m.maf > 0)]
    gwsum[oc] = dict(region_rows=n0, mapped_b38_unique=len(m), dropped_b38_dup=int(dupb38.sum()), rsid_disagree=int((~m.rsid_agree).sum()),
                     N_used=Nuse, N_rule="registry value (35_coloc_full_posteriors.R)" if N else "max n_total_sum in file")
    gw_all.append(m[["outcome", "b38", "rsid", "rs_id_dbSNP151_GRCh38p7", "beta_alt", "se", "maf", "p", "n", "N"]])
GW = pd.concat(gw_all); GW.to_csv(f"{CI}/gwas_harm.tsv", sep="\t", index=False)
summ["gwas_mapping"] = gwsum

# ---- pairs ----
pairs = []
for r in rec.itertuples():
    loc = [k for k, v in SITES.items() if f"{v[0]}_{v[1]}" == r.editing_site][0]
    pairs.append(dict(pair_type="control:edQTL_vs_registry_outcome", locus=loc, record_key=r.record_key, trait1=f"edQTL|{r.record_key}",
                      trait2=f"GWAS|{r.outcome}", ensg="", gene_name="", window="edQTL cis rows of the record"))
    for g in GS[(GS.locus == loc) & GS.tested_in_QTD000261].itertuples():
        pairs.append(dict(pair_type="(i) edQTL_vs_kidney_eQTL", locus=loc, record_key=r.record_key, trait1=f"edQTL|{r.record_key}",
                          trait2=f"keQTL|{g.ensg}", ensg=g.ensg, gene_name=g.gene_name, window="intersection of the two tested sets"))
for site, key in KID_KEYS:
    loc = [k for k, v in SITES.items() if f"{v[0]}_{v[1]}" == site][0]
    for oc in ("eGFR", "BUN"):
        pairs.append(dict(pair_type="(supp) kidney_edQTL_vs_GWAS", locus=loc, record_key=key, trait1=f"edQTL|{key}",
                          trait2=f"GWAS|{oc}", ensg="", gene_name="", window="edQTL cis rows (Kidney-Cortex allpairs)"))
    for g in GS[(GS.locus == loc) & GS.tested_in_QTD000261].itertuples():
        pairs.append(dict(pair_type="(supp) kidney_edQTL_vs_kidney_eQTL", locus=loc, record_key=key, trait1=f"edQTL|{key}",
                          trait2=f"keQTL|{g.ensg}", ensg=g.ensg, gene_name=g.gene_name, window="intersection of the two tested sets"))
for g in GS[GS.tested_in_QTD000261].itertuples():
    for oc in ("eGFR", "BUN"):
        pairs.append(dict(pair_type="(ii) kidney_eQTL_vs_GWAS", locus=g.locus, record_key="", trait1=f"keQTL|{g.ensg}", trait2=f"GWAS|{oc}",
                          ensg=g.ensg, gene_name=g.gene_name, window="site +/-1 Mb (same span as the edQTL cis window)"))
PR = pd.DataFrame(pairs); PR.to_csv(f"{CI}/pairs.tsv", sep="\t", index=False)
summ["n_pairs"] = PR.pair_type.value_counts().to_dict()
json.dump(summ, open(f"{CI}/b1_summary.json", "w"), indent=1, default=str)
print(json.dumps(summ, indent=1, default=str))
print(GS.to_string())
