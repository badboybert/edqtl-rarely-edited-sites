#!/usr/bin/env python
"""
Regenerate the two Source-Data TSVs the figure-plan verifiers flagged as missing (F4A, F5B):
  A) BUN_dumbbell_sourcedata.tsv  - allele-harmonized eGFR vs creatinine-independent BUN effects
     at each kidney locus's shared (eGFR-lead-among-edQTL-cis) variant.
  B) TRAP1_DNASE1_eqtl_sourcedata.tsv - the cisNAT quantification: TRAP1(antisense) vs DNASE1(host)
     eQTL p-values at/near the DNASE1 editing-lead variant, across GTEx tissues.
"""
import gzip, glob, os, pandas as pd, numpy as np
from scipy.stats import norm
SB="results/stageB"
EGFR_FULL="../../../CKM papers/paper 6/analysis/data/outcomes/eGFR_GCST008059.txt.gz"
BUN="data/gwas/BUN_EA_Wuttke2019.txt.gz"

# --- shared (eGFR-lead among edQTL cis) variant per kidney locus ---
leads={"CELA2B":"rs6667182","ALDOA":"rs8049837","DNASE1":"rs1635404","RABGEF1":"rs35072105"}
want=set(leads.values())
def scan(path):  # {rsid: (A1,A2,freq,eff,se,p)} for wanted rsids (schema: Chr Pos RSID A1 A2 Freq1 Effect StdErr P n)
    out={}
    with gzip.open(path,"rt") as fh:
        next(fh)
        for ln in fh:
            f=ln.split()
            if len(f)>=9 and f[2] in want:
                out[f[2]]=(f[3].upper(),f[4].upper(),float(f[5]),float(f[6]),float(f[7]),float(f[8]))
    return out
eg=scan(EGFR_FULL); bu=scan(BUN)
rows=[]
for g,rs in leads.items():
    if rs not in eg or rs not in bu:
        print(f"WARN {g} {rs} missing (eGFR={rs in eg} BUN={rs in bu})"); continue
    a1,a2,ef,eb,ese,ep = eg[rs]; b1,b2,bf,bb,bse,bp = bu[rs]
    # harmonize BUN to eGFR effect allele a1
    if (b1,b2)==(a1,a2): pass
    elif (b1,b2)==(a2,a1): bb=-bb
    else: print(f"WARN {g} allele mismatch {a1}/{a2} vs {b1}/{b2}")
    concordant = (np.sign(eb)!=np.sign(bb))  # kidney-concordant: eGFR down & BUN up (opposite signs, same allele)
    rows.append(dict(gene=g,rsid=rs,effect_allele=a1,other_allele=a2,eGFR_beta=eb,eGFR_se=ese,eGFR_p=ep,
        BUN_beta=round(bb,5),BUN_se=bse,BUN_p=bp,kidney_concordant=concordant,
        BUN_significant=(bp<0.05)))
d=pd.DataFrame(rows)
d.to_csv(f"{SB}/BUN_dumbbell_sourcedata.tsv",sep="\t",index=False)
print("=== A) BUN dumbbell source data ===")
print(d[["gene","rsid","effect_allele","eGFR_beta","eGFR_p","BUN_beta","BUN_p","kidney_concordant","BUN_significant"]].to_string(index=False))

# --- B) TRAP1 vs DNASE1 eQTL near the DNASE1 editing-lead (chr16_3678516) ---
EQTL=glob.glob("data/eqtl_sqtl/GTEx_Analysis_v8_eQTL/*.gz")
TRAP1="ENSG00000126602"; DNASE1="ENSG00000213918"; EDIT_POS=3678516
erows=[]
for f in EQTL:
    t=os.path.basename(f).split(".")[0]
    with gzip.open(f,"rt") as fh:
        next(fh)
        for ln in fh:
            c=ln.split("\t"); v=c[0]
            if not v.startswith("chr16_367"): continue
            g=c[1].split(".")[0]
            if g in (TRAP1,DNASE1):
                pos=int(v.split("_")[1])
                erows.append(dict(tissue=t,gene=("TRAP1" if g==TRAP1 else "DNASE1"),variant_id=v,
                    pos=pos,dist_to_editlead=pos-EDIT_POS,maf=float(c[5]),pval=float(c[6]),slope=float(c[7])))
e=pd.DataFrame(erows).sort_values(["gene","pval"])
e.to_csv(f"{SB}/TRAP1_DNASE1_eqtl_sourcedata.tsv",sep="\t",index=False)
print("\n=== B) TRAP1 vs DNASE1 eQTL near edit-lead chr16_3678516 (top rows) ===")
print(f"TRAP1 at exact edit-lead (chr16_3678516):")
print(e[(e.gene=='TRAP1')&(e.pos==EDIT_POS)][["tissue","pval","slope"]].to_string(index=False))
print(f"\nnearest DNASE1 eQTLs (min |dist|):")
dn=e[e.gene=='DNASE1'].copy(); dn["absd"]=dn.dist_to_editlead.abs()
print(dn.sort_values("absd").head(5)[["tissue","variant_id","dist_to_editlead","pval"]].to_string(index=False))
print(f"\nDNASE1 eQTL rows at the EXACT edit-lead: {len(e[(e.gene=='DNASE1')&(e.pos==EDIT_POS)])}")
print(f"\nWROTE {SB}/BUN_dumbbell_sourcedata.tsv + {SB}/TRAP1_DNASE1_eqtl_sourcedata.tsv")
