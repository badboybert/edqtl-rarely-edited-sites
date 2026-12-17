#!/usr/bin/env python
"""
06_build_instruments.py
Build the edQTL exposure-instrument table across CKM tissues from the per-tissue
*.edsite.txt.gz (lead cis-edQTL per editing site, permutation-significant).
Exposure = editing level at a site; instrument = its lead cis-SNP.
GTEx slope is per ALT allele (effect on editing level).
Output: results/edqtl_instruments.tsv  (one row per editing_site x tissue).
Also emits a de-duplicated 'best instrument per editing site' (min pval_beta across tissues).
"""
import pandas as pd, numpy as np, glob, os, warnings
warnings.simplefilter("ignore")
ROOT=os.path.join(os.path.dirname(__file__),"..")
EDDIR=os.path.join(ROOT,"data","edqtl","extracted")
OUT=os.path.join(ROOT,"results"); os.makedirs(OUT,exist_ok=True)
CKM=["Adipose-Subcutaneous","Adipose-Visceral-Omentum","Artery-Aorta","Artery-Coronary",
     "Artery-Tibial","Heart-Atrial-Appendage","Heart-Left-Ventricle","Liver","Pancreas",
     "Whole-Blood","Kidney-Cortex"]
rows=[]
for t in CKM:
    fp=os.path.join(EDDIR,f"{t}.edsite.txt.gz")
    if not os.path.exists(fp): print("MISSING",t); continue
    df=pd.read_csv(fp,sep="\t")
    df=df[df["qval"]<0.05].copy()
    df["chr_b38"]=df["chr"]; df["pos_b38"]=pd.to_numeric(df["variant_pos"],errors="coerce")
    df["tissue"]=t
    df=df.rename(columns={"gene_id":"editing_site","rs_id_dbSNP151_GRCh38p7":"rsid"})
    rows.append(df[["editing_site","tissue","rsid","variant_id","chr_b38","pos_b38","ref","alt",
                    "maf","slope","slope_se","pval_nominal","pval_beta","qval","tss_distance"]])
allinst=pd.concat(rows,ignore_index=True)
allinst["F"]=(allinst["slope"]/allinst["slope_se"])**2
allinst.to_csv(os.path.join(OUT,"edqtl_instruments.tsv"),sep="\t",index=False)
print(f"instrument rows (site x tissue): {len(allinst)}  unique sites: {allinst['editing_site'].nunique()}  unique rsid: {allinst['rsid'].nunique()}")
# best per site (min pval_beta)
best=allinst.sort_values("pval_beta").drop_duplicates("editing_site",keep="first")
best.to_csv(os.path.join(OUT,"edqtl_instruments_best_per_site.tsv"),sep="\t",index=False)
print(f"best-per-site instruments: {len(best)}  with rsid: {best['rsid'].ne('.').sum()}")
print("missing rsid ('.'):", (allinst['rsid']=='.').sum(), "of", len(allinst))
print(allinst[["editing_site","tissue","rsid","ref","alt","slope","slope_se","F"]].head(4).to_string())
