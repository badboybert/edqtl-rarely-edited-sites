#!/usr/bin/env python
"""
Regenerate the tiered candidate table with the 2026-07-04 VERIFIED corrections:
 - DNASE1 reclassified as cisNAT-substrate (not clean causal-editing);
 - add p12=1e-6 PP.H4 + RCP + class (prior-sensitivity), gene-level MR FDR, and per-core annotations.
Supplementary-ready. Framing source of truth = Outstanding_Analysis_Results.md.
"""
import pandas as pd, numpy as np, os
OUT=os.path.dirname(__file__)+"/../results/stageB"; R=os.path.dirname(__file__)+"/../results"
t=pd.read_csv(OUT+"/tiered_candidates.tsv",sep="\t")
rcp=pd.read_csv(OUT+"/p12_rcp_resource.tsv",sep="\t")
# collapse per-site rows to one representative (best H4_1e6) per gene x outcome
rcp=rcp.loc[rcp.groupby(["gene","outcome"]).H4_1e6.idxmax()][["gene","outcome","H4_1e6","H3_1e6","RCP_1e6","class_1e6"]]
fdr=pd.read_csv(R+"/mr_screen_gene_level_fdr.tsv",sep="\t")[["gene","outcome","gene_fdr"]].rename(columns={"gene_fdr":"gene_mr_fdr"})
t=t.merge(rcp,on=["gene","outcome"],how="left").merge(fdr,on=["gene","outcome"],how="left")

# verified per-core annotations
core={
 "CELA2B":dict(mech="intronic (CELA2B); Alu (AluSz)",bun="BUN-sig p=3e-6",edited_tissues="4/49",
   note="editing-specific BUN-validated candidate; coloc PRIOR-SENSITIVE (0.934->0.586@1e-6, RCP 0.63); MR gene-FDR ns(0.085); anchor on BUN + editing-specificity"),
 "ALDOA":dict(mech="intronic; inverted-Alu (AluJb/AluY) dsRNA pair",bun="BUN-sig p=0.01",edited_tissues="26/49",
   note="editing-specific BUN-validated candidate; a MODERATE-tier coloc (default 0.627) rescued by RCP(0.72-0.96)+coloc.susie(0.943); MR gene-FDR PASS"),
 "DNASE1":dict(mech="DNASE1/TRAP1 antisense overlap; MIR (not Alu)",bun="BUN n.s. (concordant)",edited_tissues="30/49",
   note="cisNAT-SUBSTRATE (edit lead = TRAP1 antisense eQTL p=7.7e-122 >> any DNASE1 eQTL) -> flagship EXAMPLE of the cisNAT subclass, NOT clean causal-editing; coloc prior-robust"),
 "RABGEF1":dict(mech="5'UTR/upstream; Alu (AluJr)",bun="BUN n.s. (concordant)",edited_tissues="49/49",
   note="candidate; DISTINCT-LEANING at conservative prior (H3=0.65, RCP=0.35) -> weakest of the core; MR gene-FDR PASS"),
}
def tier_v2(r):
    g=r.gene
    if g in ("CELA2B","ALDOA"): return "A: editing-specific BUN-validated candidate (coloc prior-sensitive)"
    if g=="DNASE1": return "cisNAT-substrate mechanism example (TRAP1-antisense-driven)"
    if g=="RABGEF1": return "B: candidate, distinct-leaning at strict prior (weakest core)"
    return r.confidence_tier
t["tier_v2"]=t.apply(tier_v2,axis=1)
t["mechanism_v2"]=t.gene.map(lambda g: core.get(g,{}).get("mech",""))
t["BUN_v2"]=t.gene.map(lambda g: core.get(g,{}).get("bun",""))
t["edited_tissues"]=t.gene.map(lambda g: core.get(g,{}).get("edited_tissues",""))
t["note_v2"]=t.gene.map(lambda g: core.get(g,{}).get("note",""))

cols=["gene","outcome","best_tier","best_PP_H4","H4_1e6","H3_1e6","RCP_1e6","class_1e6","gene_mr_fdr",
      "editing_specific_gene","recoding","cisNAT_substrate","tier_v2","mechanism_v2","BUN_v2","edited_tissues","note_v2"]
t[cols].sort_values(["tier_v2","best_PP_H4"],ascending=[True,False]).to_csv(OUT+"/tiered_candidates_v2.tsv",sep="\t",index=False)
print("=== core loci, corrected ===")
print(t[t.gene.isin(core)][["gene","outcome","best_PP_H4","H4_1e6","RCP_1e6","gene_mr_fdr","tier_v2"]].to_string(index=False))
print("\nrows:",len(t)," WROTE results/stageB/tiered_candidates_v2.tsv")
