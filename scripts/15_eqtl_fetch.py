#!/usr/bin/env python
"""
15_eqtl_fetch.py — fetch cis eQTL(ge) + sQTL(leafcutter) for the 7 causal-editing survivors
from the eQTL Catalogue (open GTEx v8 mirror; payment-free, unlike GTEx allpairs).
Writes per-gene cis tables for coloc against the outcome (upgrades the variant-overlap proxy
to a real eQTL/sQTL coloc-vs-outcome comparison).
"""
import urllib.request, json, time, os, pandas as pd
OUT=os.path.join(os.path.dirname(__file__),"..","results","stageB","eqtlcat"); os.makedirs(OUT,exist_ok=True)
API="https://www.ebi.ac.uk/eqtl/api/v2"

# survivor: gene, ENSG, tissue(sample_group), outcome
SURV=[("APOC1","ENSG00000130208","liver","NAFLD"),
      ("MYO1C","ENSG00000197879","adipose_subcutaneous","Stroke"),
      ("BPNT1","ENSG00000162813","artery_aorta","NAFLD"),
      ("RUFY3","ENSG00000018189","artery_tibial","AF"),
      ("TCEA3","ENSG00000204219","pancreas","AF"),
      ("MDM4","ENSG00000198625","adipose_subcutaneous","AF"),
      ("EIF2AK2","ENSG00000055332","artery_tibial","HF")]
GE={"adipose_subcutaneous":"QTD000116","artery_aorta":"QTD000131","artery_tibial":"QTD000141",
    "liver":"QTD000266","pancreas":"QTD000296"}
SPLC={"adipose_subcutaneous":"QTD000120","artery_aorta":"QTD000135","artery_tibial":"QTD000145",
      "liver":"QTD000270","pancreas":"QTD000300"}

def fetch(ds, params):
    rows=[]; start=0
    while True:
        url=f"{API}/datasets/{ds}/associations?{params}&size=1000&start={start}"
        try:
            js=json.load(urllib.request.urlopen(url,timeout=90))
        except Exception as e:
            print("   err",e); break
        if not js: break
        rows+=js
        if len(js)<1000: break
        start+=1000; time.sleep(0.3)
        if start>8000: break
    return rows

for gene,ensg,tis,out in SURV:
    # eQTL: query by gene_id = ENSG
    e=fetch(GE[tis], f"gene_id={ensg}")
    ed=pd.DataFrame(e)
    if len(ed):
        ed=ed[["rsid","chromosome","position","ref","alt","beta","se","maf","pvalue"]].dropna(subset=["beta","se"])
        ed.to_csv(os.path.join(OUT,f"{gene}_{tis}_eqtl.tsv"),sep="\t",index=False)
    # sQTL: query by gene_id = ENSG (leafcutter introns for the gene); keep best-intron per SNP later
    s=fetch(SPLC[tis], f"gene_id={ensg}")
    sd=pd.DataFrame(s)
    if len(sd):
        sd=sd[["molecular_trait_id","rsid","chromosome","position","ref","alt","beta","se","maf","pvalue"]].dropna(subset=["beta","se"])
        sd.to_csv(os.path.join(OUT,f"{gene}_{tis}_sqtl.tsv"),sep="\t",index=False)
    print(f"{gene:9} {tis:22} eQTL SNPs={len(ed):5}  sQTL rows={len(sd):5} ({sd['molecular_trait_id'].nunique() if len(sd) else 0} introns)")
print("WROTE per-gene eQTL/sQTL cis tables to results/stageB/eqtlcat/")
