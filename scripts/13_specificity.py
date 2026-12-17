#!/usr/bin/env python
"""
13_specificity.py — editing-vs-eQTL/sQTL specificity test on the edQTL-colocalizing loci.
For each Strong/Moderate edQTL coloc locus, ask whether its LEAD cis-edQTL variant is ALSO a
significant eQTL / sQTL for the host gene (GTEx v8 significant pairs, same tissue).
  editing-specific(host) = lead variant is NOT a sig eQTL AND NOT a sig sQTL for the host gene
  editing-specific(strict)= lead variant is NOT a sig eQTL/sQTL for ANY gene (controls no expr/splice)
Variant-overlap proxy (significant pairs only); full eQTL-coloc needs requester-pays allpairs.

v3 (Phase 2b S2, 2026-10-15): the host gene id is the strand- and transcript-aware host v3 GENCODE v26 gene_id
(column gene_id of results/mr_screen_hits_annotated.tsv), joined on the exact editing_site. The v2 symbol ->
FIRST gene_id lookup (sym2ensg.setdefault) is removed: it mapped RABGEF1 to the duplicate record
ENSG00000284461, which has no GTEx rows. A record whose site has no edited-strand host (intergenic, or
unannotated on the edited strand) gets ensg NA, host flags NA and status 'not_assessed_no_host'
(three-state: linked / unlinked / not assessed); its any-gene (strict) flags are computed as before.
"""
import pandas as pd, numpy as np, os, warnings
warnings.simplefilter("ignore")
ROOT=os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),".."))
OUT=os.path.join(ROOT,"results"); ES=os.path.join(ROOT,"data","eqtl_sqtl")

# host v3 gene_id per editing site (exact key)
hits=pd.read_csv(os.path.join(OUT,"mr_screen_hits_annotated.tsv"),sep="\t",dtype=str,keep_default_na=False)
site_host=hits[["editing_site","gene_id","host_status"]].drop_duplicates()
assert site_host["editing_site"].is_unique, "a site carries two hosts"
assert ((site_host.host_status=="host")==site_host.gene_id.str.startswith("ENSG")).all()
HOSTID=dict(zip(site_host.editing_site,site_host.gene_id)); HSTAT=dict(zip(site_host.editing_site,site_host.host_status))

# per-tissue eQTL/sQTL significant membership sets
TIS=["Adipose_Subcutaneous","Artery_Tibial","Whole_Blood","Liver","Heart_Atrial_Appendage",
     "Heart_Left_Ventricle","Artery_Aorta","Pancreas","Adipose_Visceral_Omentum"]
eqtl_any={}; eqtl_host={}; sqtl_any={}; sqtl_host={}
for t in TIS:
    ef=os.path.join(ES,"GTEx_Analysis_v8_eQTL",f"{t}.v8.signif_variant_gene_pairs.txt.gz")
    e=pd.read_csv(ef,sep="\t",usecols=["variant_id","gene_id"])
    e["ensg"]=e["gene_id"].str.extract(r'(ENSG[0-9]+)')
    eqtl_any[t]=set(e["variant_id"]); eqtl_host[t]=set(zip(e["variant_id"],e["ensg"]))
    sf=os.path.join(ES,"GTEx_Analysis_v8_sQTL",f"{t}.v8.sqtl_signifpairs.txt.gz")
    s=pd.read_csv(sf,sep="\t",usecols=["variant_id","phenotype_id"])
    s["ensg"]=s["phenotype_id"].str.extract(r'(ENSG[0-9]+)')
    sqtl_any[t]=set(s["variant_id"]); sqtl_host[t]=set(zip(s["variant_id"],s["ensg"]))
    print(f"  {t}: eQTL pairs {len(e)}, sQTL pairs {len(s)}")

# lead cis-edQTL variant per (editing_site,tissue)
inst=pd.read_csv(os.path.join(OUT,"edqtl_instruments.tsv"),sep="\t")
inst["tis_us"]=inst["tissue"].str.replace("-","_")
lead=inst.sort_values("pval_beta").drop_duplicates(["editing_site","tissue"])
leadmap=lead.set_index(["editing_site","tissue"])["variant_id"].to_dict()

# colocalizing loci (Strong+Moderate)
co=pd.read_csv(os.path.join(OUT,"stageB","coloc_stageB_results.tsv"),sep="\t")
sm=co[co["tier"].isin(["Strong","Moderate"])].copy()
assert sm["editing_site"].isin(HOSTID.keys()).all(), "S/M record without a host-v3 row"
rows=[]
for _,r in sm.iterrows():
    t_us=r["tissue"].replace("-","_"); es=r["editing_site"]
    var=leadmap.get((es,r["tissue"]))
    ensg=HOSTID[es] if HSTAT[es]=="host" else None
    if var is None or t_us not in eqtl_any:
        rows.append({**r.to_dict(),"lead_variant":var,"ensg":ensg,"status":"unmapped","host_status":HSTAT[es]}); continue
    eA=var in eqtl_any[t_us]; sA=var in sqtl_any[t_us]
    spec_strict = (not eA) and (not sA)
    if ensg is None:
        eH=sH=spec_host=None; status="not_assessed_no_host"
    else:
        eH=(var,ensg) in eqtl_host[t_us]; sH=(var,ensg) in sqtl_host[t_us]
        spec_host = (not eH) and (not sH)
        status = "editing_specific" if spec_host else ("shared_eQTL" if eH else "shared_sQTL")
    rows.append({"editing_site":es,"tissue":r["tissue"],"gene":r["gene"],"outcome":r["outcome"],
        "tier":r["tier"],"PP.H4":r["PP.H4"],"recoding":r["recoding"],"lead_variant":var,"ensg":ensg,
        "eQTL_host":eH,"eQTL_any":eA,"sQTL_host":sH,"sQTL_any":sA,
        "editing_specific_host":spec_host,"editing_specific_strict":spec_strict,"status":status,"host_status":HSTAT[es]})
res=pd.DataFrame(rows)
res.to_csv(os.path.join(OUT,"specificity_novelCKM.tsv"),sep="\t",index=False,na_rep="NA")   # round 2: not-assessed host cells written as NA, not blank

m=res[~res["status"].isin(["unmapped"])]
a=m[m["status"]!="not_assessed_no_host"]
print(f"\ncolocalizing loci tested: {len(m)} (unmapped {len(res)-len(m)}; host not assessable, no edited-strand host: {len(m)-len(a)})")
print("\n=== status breakdown ===")
print(m["status"].value_counts().to_string())
print(f"\nediting-specific (host), of records with a host: {int(a['editing_specific_host'].astype(bool).sum())}/{len(a)}")
print(f"editing-specific (strict, no eQTL/sQTL for any gene): {m['editing_specific_strict'].sum()}/{len(m)} = {m['editing_specific_strict'].mean():.1%}")
print("\n=== editing-specific(host) STRONG colocalizing candidates ===")
sh=a[(a["editing_specific_host"].astype(bool))&(a["tier"]=="Strong")].sort_values(["outcome","PP.H4"],ascending=[True,False])
print(sh[["outcome","gene","tissue","PP.H4","recoding","eQTL_any","sQTL_any"]].to_string(index=False))
print("\nWROTE results/specificity_novelCKM.tsv")
