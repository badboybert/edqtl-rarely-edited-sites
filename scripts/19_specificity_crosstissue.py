#!/usr/bin/env python
"""
19_specificity_crosstissue.py — CORRECTED specificity after verification found the original
test only checked the index (coloc) tissue. Here: is the lead cis-edQTL variant a significant
eQTL/sQTL for the host gene (or ANY gene) in ANY of the 9 GTEx tissues?
  editing_specific_crosstissue = lead variant is NOT a sig eQTL/sQTL for the host gene in ANY tissue
  strict_crosstissue           = NOT a sig eQTL/sQTL for ANY gene in ANY tissue
This is the honest specificity filter (still a sig-pairs proxy: sub-threshold eQTLs remain possible).

v3 (Phase 2b S2, 2026-10-15): the host id is 13's ensg = host v3 GENCODE gene_id (no symbol lookup). A record with
no edited-strand host (13 status 'not_assessed_no_host', ensg NA) gets host_shared_xt and editing_specific_xt NA
(three-state: linked / unlinked / not assessed); any_qtl_xt and strict_xt do not depend on the host and are unchanged.
"""
import pandas as pd, os, warnings
warnings.simplefilter("ignore")
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); OUT=os.path.join(ROOT,"results")
ES=os.path.join(ROOT,"data","eqtl_sqtl")
TIS=["Adipose_Subcutaneous","Artery_Tibial","Whole_Blood","Liver","Heart_Atrial_Appendage",
     "Heart_Left_Ventricle","Artery_Aorta","Pancreas","Adipose_Visceral_Omentum"]
spec=pd.read_csv(os.path.join(OUT,"specificity_novelCKM.tsv"),sep="\t")
leadset=set(spec["lead_variant"].dropna())

# UNION across all 9 tissues
e_any=set(); e_hostpair=set(); s_any=set(); s_hostpair=set()
for t in TIS:
    e=pd.read_csv(os.path.join(ES,"GTEx_Analysis_v8_eQTL",f"{t}.v8.signif_variant_gene_pairs.txt.gz"),
                  sep="\t",usecols=["variant_id","gene_id"])
    e=e[e["variant_id"].isin(leadset)]; e["ensg"]=e["gene_id"].str.extract(r'(ENSG[0-9]+)')
    e_any|=set(e["variant_id"]); e_hostpair|=set(zip(e["variant_id"],e["ensg"]))
    s=pd.read_csv(os.path.join(ES,"GTEx_Analysis_v8_sQTL",f"{t}.v8.sqtl_signifpairs.txt.gz"),
                  sep="\t",usecols=["variant_id","phenotype_id"])
    s=s[s["variant_id"].isin(leadset)]; s["ensg"]=s["phenotype_id"].str.extract(r'(ENSG[0-9]+)')
    s_any|=set(s["variant_id"]); s_hostpair|=set(zip(s["variant_id"],s["ensg"]))

def classify(r):
    v=r["lead_variant"]; g=r["ensg"]
    anyg=(v in e_any) or (v in s_any)
    if pd.isna(g):                     # no edited-strand host: host-QTL linkage not assessable
        return pd.Series({"host_shared_xt":None,"any_qtl_xt":anyg,"editing_specific_xt":None,"strict_xt": not anyg})
    host=((v,g) in e_hostpair) or ((v,g) in s_hostpair)
    return pd.Series({"host_shared_xt":host,"any_qtl_xt":anyg,
        "editing_specific_xt": not host, "strict_xt": not anyg})
spec=pd.concat([spec, spec.apply(classify,axis=1)],axis=1)
spec.to_csv(os.path.join(OUT,"specificity_crosstissue.tsv"),sep="\t",index=False,na_rep="NA")   # round 2: not-assessed host cells written as NA, not blank

N=len(spec); NA_=int(spec['host_shared_xt'].isna().sum())
print(f"=== CROSS-TISSUE specificity on {N} Strong/Moderate coloc loci ({NA_} with no edited-strand host: host linkage not assessed) ===")
print(f"  host-shared in ANY tissue:            {int((spec['host_shared_xt']==True).sum())}")
print(f"  editing-specific (no host eQTL/sQTL any tissue): {int((spec['editing_specific_xt']==True).sum())}")
print(f"  STRICT (no eQTL/sQTL for ANY gene any tissue):   {spec['strict_xt'].sum()} ({spec['strict_xt'].mean():.0%})")

# corrected shortlist: coding-clean AND strict cross-tissue
cod=pd.read_csv(os.path.join(OUT,"stageB","coding_screen.tsv"),sep="\t")
clean=set(cod[~cod["coding_confounded_anyGene"]]["gene"])
sl=spec[(spec["strict_xt"])&(spec["gene"].isin(clean))].sort_values("PP.H4",ascending=False)
print("\n=== CORRECTED shortlist (strict cross-tissue + coding-clean), unique gene-outcome ===")
u=sl.drop_duplicates(["gene","outcome"])
print(u[["outcome","gene","tissue","tier","PP.H4"]].to_string(index=False) if len(u) else "  (none)")
print("\n=== prior 7 survivors — cross-tissue status ===")
for g in ["APOC1","BPNT1","MYO1C","RUFY3","TCEA3","MDM4","EIF2AK2"]:
    sub=spec[spec["gene"]==g]
    print(f"  {g:9} strict_xt={sub['strict_xt'].any()}  editing_specific_xt={sub['editing_specific_xt'].any()}  host_shared_xt={sub['host_shared_xt'].any()}")
print("\nWROTE results/specificity_crosstissue.tsv")
