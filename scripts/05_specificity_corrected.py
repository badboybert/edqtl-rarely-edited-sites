#!/usr/bin/env python
"""
05_specificity_corrected.py
Corrected edQTL-vs-eQTL/sQTL specificity after adversarial verification found the
prior 64% inflated by chrN_pos pseudo-gene labels (editing sites in unannotated
regions) that cannot key-match the HGNC-symbol-based eQTL/sQTL sheets.
Fix: (1) restrict specificity to REAL gene symbols; (2) report raw vs real-gene;
(3) state the power-asymmetry caveat.
"""
import pandas as pd, numpy as np, json, os, re, warnings
warnings.simplefilter("ignore")
DATA=os.path.join(os.path.dirname(__file__),"..","data","edqtl","M5.xlsx")
OUT=os.path.join(os.path.dirname(__file__),"..","results")
SKIP={"edQTL_gwas_coloc":11,"eQTL_gwas_coloc":11,"sQTL_gwas_coloc":12}
PP4,RATIO=0.80,5.0
def load(s):
    d=pd.read_excel(DATA,sheet_name=s,skiprows=SKIP[s])
    for c in [c for c in d.columns if c.startswith("COLOC_h")]:
        d[c]=pd.to_numeric(d[c],errors="coerce")
    d["coloc"]=(d["COLOC_h4"]>=PP4)&(d["COLOC_h4"]>=RATIO*d["COLOC_h3"])
    return d
ed,eq,sq=load("edQTL_gwas_coloc"),load("eQTL_gwas_coloc"),load("sQTL_gwas_coloc")

# cardiometabolic traits: CAD, T2D, all lipids, BMI (Height excluded as non-disease; longevity absent)
CM=r"coronary|diabetes|cholesterol|triglycer|lipoprotein|\bBMI\b"
def isreal(g): return not str(g).lower().startswith("chr")
def keys(d, real_only):
    x=d[d["GWAS_trait"].str.contains(CM,case=False,regex=True,na=False)&d["coloc"]]
    if real_only: x=x[x["gene_name"].map(isreal)]
    return set(zip(x["gene_name"].astype(str), x["GWAS_trait"].astype(str)))

res={}
for real in [False,True]:
    ek,qk,sk=keys(ed,real),keys(eq,real),keys(sq,real)
    spec=ek-qk-sk
    tag="real_gene_only" if real else "raw_incl_pseudogene"
    res[tag]={"edQTL_cm_keys":len(ek),"also_eQTL":len(ek&qk),"also_sQTL":len(ek&sk),
              "edQTL_specific":len(spec),
              "specific_fraction":round(len(spec)/len(ek),3) if ek else None}
# pseudo-gene share of the raw edQTL keys
ek_raw=keys(ed,False)
pseudo=sum(1 for g,t in ek_raw if not isreal(g))
res["pseudogene_share_of_edQTL_keys"]=round(pseudo/len(ek_raw),3)

print(json.dumps(res,indent=2))
res["_note"]=("Cardiometabolic = CAD, T2D, all lipid platforms, BMI (Height & longevity excluded). "
  "Real-gene-only fraction is the defensible specificity estimate; it is a POWER-LIMITED UPPER BOUND "
  "(edQTL 20.6k tested rows vs eQTL 181k / sQTL 209k) — absence of an eQTL/sQTL coloc is not proof of "
  "no expression/splice effect. Prior 64% was inflated by chrN_pos pseudo-gene labels that cannot key-match.")
json.dump(res,open(os.path.join(OUT,"specificity_corrected.json"),"w"),indent=2)
print("WROTE results/specificity_corrected.json")
