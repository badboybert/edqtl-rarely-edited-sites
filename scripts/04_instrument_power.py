#!/usr/bin/env python
"""
04_instrument_power.py  — THE make-or-break compute.
For the CKM-relevant GTEx tissues, quantify usable cis-edQTL instruments:
  - N significant editing sites with a cis-edQTL (qval<0.05)
  - N with a STRONG instrument (F=(slope/slope_se)^2 > 10)  [MR instrument-strength rule]
  - N that are RECODING sites (protein-changing) via intersection with Gabay 2022 set
  - recoding fraction; per-tissue and union across CKM tissues
Uses the per-tissue *.edsite.txt.gz (one lead cis-edQTL per editing site).
Resumable: pure read of local files; safe to re-run.
"""
import pandas as pd, numpy as np, glob, os, json, gzip, warnings
warnings.simplefilter("ignore")
ROOT=os.path.join(os.path.dirname(__file__),"..")
EDDIR=os.path.join(ROOT,"data","edqtl","extracted")
OUT=os.path.join(ROOT,"results"); os.makedirs(OUT,exist_ok=True)
GABAY=os.path.join(ROOT,"..","Deep_Dive","gonogo_data","site_table.csv")

# CKM-relevant tissues (C + M + hepatic; kidney-cortex included but underpowered)
CKM_TISSUES=["Adipose-Subcutaneous","Adipose-Visceral-Omentum","Artery-Aorta","Artery-Coronary",
             "Artery-Tibial","Heart-Atrial-Appendage","Heart-Left-Ventricle","Liver","Pancreas",
             "Whole-Blood","Kidney-Cortex"]
FMIN=10.0

# recoding set (Gabay 2022): build set of chr_pos site ids + syn class
gab=pd.read_csv(GABAY)
gab["site"]=gab["chrom"].astype(str)+"_"+gab["pos"].astype(str)
recoding_sites=set(gab.loc[gab["syn"].astype(str).str.contains("nonsyn|stoploss|stopgain",case=False,na=False),"site"])
all_gabay_sites=set(gab["site"])
site2gene=dict(zip(gab["site"],gab["gene"]))
print(f"Gabay recoding sites: {len(recoding_sites)} nonsyn/stop of {len(all_gabay_sites)} total")

def find(t):
    for pat in [f"{t}.edsite.txt.gz", f"*{t}*edsite*txt.gz"]:
        g=glob.glob(os.path.join(EDDIR,"**",pat), recursive=True)
        if g: return g[0]
    return None

rows=[]; union_sig=set(); union_strong=set(); union_recode=set(); union_recode_strong=set()
for t in CKM_TISSUES:
    fp=find(t)
    if not fp:
        print(f"  {t}: FILE NOT FOUND"); continue
    df=pd.read_csv(fp, sep="\t", compression="gzip")
    for c in ["slope","slope_se","qval","pval_beta","maf"]:
        if c in df: df[c]=pd.to_numeric(df[c],errors="coerce")
    sig=df[df["qval"]<0.05].copy()
    sig["F"]=(sig["slope"]/sig["slope_se"])**2
    sig["site"]=sig["gene_id"].astype(str)
    strong=sig[sig["F"]>FMIN]
    rec=sig[sig["site"].isin(recoding_sites)]
    rec_strong=strong[strong["site"].isin(recoding_sites)]
    rows.append({"tissue":t,"n_tested":len(df),"n_sig_edsite":len(sig),
                 "n_strong_F>10":len(strong),"median_F":round(float(sig["F"].median()),1),
                 "n_recoding_edQTL":len(rec),"n_recoding_strong":len(rec_strong),
                 "recoding_genes":sorted(set(site2gene.get(s,"?") for s in rec["site"]))[:60]})
    union_sig|=set(sig["site"]); union_strong|=set(strong["site"])
    union_recode|=set(rec["site"]); union_recode_strong|=set(rec_strong["site"])
    print(f"  {t:26} tested={len(df):6} sig={len(sig):6} strong(F>10)={len(strong):6} recoding={len(rec):4} recoding_strong={len(rec_strong):4}")

summary={
 "F_min":FMIN,
 "CKM_tissues":CKM_TISSUES,
 "per_tissue":[{k:v for k,v in r.items() if k!="recoding_genes"} for r in rows],
 "union_across_CKM_tissues":{
    "n_unique_sig_editsites":len(union_sig),
    "n_unique_strong_instruments":len(union_strong),
    "n_unique_recoding_edQTL":len(union_recode),
    "n_unique_recoding_strong":len(union_recode_strong),
    "recoding_strong_genes":sorted(set(site2gene.get(s,"?") for s in union_recode_strong)),
 }}
json.dump({"summary":summary,"per_tissue_full":rows},
          open(os.path.join(OUT,"instrument_power.json"),"w"),indent=2)
print("\n=== UNION across CKM tissues ===")
for k,v in summary["union_across_CKM_tissues"].items():
    print(f"  {k}: {v if not isinstance(v,list) else str(len(v))+' genes: '+', '.join(v[:40])}")
print(f"\nWROTE {os.path.join(OUT,'instrument_power.json')}")
