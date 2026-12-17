#!/usr/bin/env python
"""
02_overlap_novel_ckm.py
Bucket-free scoping: does the edQTL_gwas_overlap sheet (GWAS-Catalog-wide SNP
overlap in Li 2022 Supp Table 3) contain edQTL SNPs overlapping the NOVEL CKM
endpoints Li never colocalized (CKD, eGFR, kidney, HF, AF, stroke, NAFLD/MASLD)?
This is an instrument-availability signal at novel-trait loci (SNP overlap only;
no edQTL effect sizes here, so not MR/coloc).

Writes results/overlap_novel_ckm.json + prints summary.
"""
import pandas as pd, numpy as np, json, warnings, os, re
warnings.simplefilter("ignore")
DATA=os.path.join(os.path.dirname(__file__),"..","data","edqtl","M5.xlsx")
OUT=os.path.join(os.path.dirname(__file__),"..","results"); os.makedirs(OUT,exist_ok=True)

ov=pd.read_excel(DATA, sheet_name="edQTL_gwas_overlap", skiprows=13)
ov.columns=[str(c).strip() for c in ov.columns]
print("overlap cols:",list(ov.columns), "shape:",ov.shape)
dt=ov["DISEASE/TRAIT"].astype(str)

# novel-CKM trait regexes (endpoints Li 2022 did NOT test/coloc)
NOVEL={
 "CKD/kidney":     r"chronic kidney|kidney disease|renal|glomerul|nephro|eGFR|estimated glomerular|creatinine|albumin.?to.?creatinine|urate|BUN|cystatin",
 "eGFR/kidneyfxn": r"glomerular filtration|eGFR|kidney function",
 "HeartFailure":   r"heart failure|cardiac failure|\bHF\b|ejection fraction|cardiomyopath",
 "AtrialFib":      r"atrial fibrillation|atrial flutter",
 "Stroke":         r"\bstroke\b|ischemic stroke|ischaemic stroke|cerebral infarct|intracerebral",
 "NAFLD/MASLD":    r"fatty liver|nonalcoholic|non-alcoholic|NAFLD|MASLD|steatohepat|NASH|hepatic steatosis|liver fat",
}
# sanity: also count some traits Li DID test (positive control)
POS={"CAD":r"coronary|myocardial infarct", "T2D":r"type 2 diabetes",
     "Lipids":r"cholesterol|triglyceride|lipoprotein|lipid", "BMI":r"body mass index|\bBMI\b|obesity"}

def scan(label, pat):
    m=dt.str.contains(pat, case=False, regex=True, na=False)
    sub=ov[m]
    traits=sorted(sub["DISEASE/TRAIT"].astype(str).unique())
    return {"label":label,"n_rows":int(m.sum()),
            "n_distinct_SNP":int(sub["SNPS"].nunique()),
            "n_distinct_editing_site":int(sub["EDITING_SITE"].nunique()),
            "n_distinct_traitstrings":len(traits),
            "example_traits":traits[:12],
            "example_sites":sorted(sub["EDITING_SITE"].astype(str).unique())[:12]}

print("\n===== NOVEL CKM endpoints (Li 2022 never coloc'd) — SNP-level overlap =====")
res_novel={}
for k,p in NOVEL.items():
    r=scan(k,p); res_novel[k]=r
    print(f"\n[{k}] rows={r['n_rows']}  distinctSNP={r['n_distinct_SNP']}  distinctEditingSite={r['n_distinct_editing_site']}  distinctTraitStrings={r['n_distinct_traitstrings']}")
    print("   example traits:", "; ".join(r["example_traits"][:6]))
    print("   example editing sites:", ", ".join(r["example_sites"][:8]))

print("\n===== POSITIVE-CONTROL traits (Li 2022 DID test) =====")
res_pos={}
for k,p in POS.items():
    r=scan(k,p); res_pos[k]=r
    print(f"[{k}] rows={r['n_rows']} distinctSNP={r['n_distinct_SNP']} distinctEditingSite={r['n_distinct_editing_site']}")

json.dump({"note":"SNP-level GWAS-Catalog overlap of edQTL SNPs; instrument-availability signal only",
           "novel_ckm":res_novel,"positive_control":res_pos},
          open(os.path.join(OUT,"overlap_novel_ckm.json"),"w"), indent=2)
print(f"\nWROTE {os.path.join(OUT,'overlap_novel_ckm.json')}")
