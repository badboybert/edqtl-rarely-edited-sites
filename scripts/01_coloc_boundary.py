#!/usr/bin/env python
"""
01_coloc_boundary.py
Map the published novelty boundary from Li et al. 2022 (Nature s41586-022-05052-x),
Supplementary Table 3 (MOESM5): edQTL / eQTL / sQTL x GWAS colocalization.

Goal: which edited genes ALREADY colocalize with the cardiometabolic traits Li tested
(CAD, T2D, Blood Lipids, BMI), at the program's coloc threshold (PP.H4>=0.80 & H4/H3>=5),
and is the editing signal distinct from the expression (eQTL) signal at those loci.

Writes: results/coloc_boundary_summary.json  + prints a human summary.
Resumable: pure read of a local xlsx; safe to re-run.
"""
import pandas as pd, numpy as np, json, warnings, os
warnings.simplefilter("ignore")

DATA = os.path.join(os.path.dirname(__file__), "..", "data", "edqtl", "M5.xlsx")
OUT  = os.path.join(os.path.dirname(__file__), "..", "results")
os.makedirs(OUT, exist_ok=True)

SKIP = 11  # header row index (0-based) confirmed by inspection
PP4, RATIO = 0.80, 5.0  # program spine coloc rule

SKIP_BY = {"edQTL_gwas_coloc":11, "eQTL_gwas_coloc":11, "sQTL_gwas_coloc":12}
def load(sheet):
    df = pd.read_excel(DATA, sheet_name=sheet, skiprows=SKIP_BY[sheet])
    for c in [c for c in df.columns if c.startswith("COLOC_h")]:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    return df

ed = load("edQTL_gwas_coloc")
print(f"edQTL_gwas_coloc: {ed.shape}  cols={list(ed.columns)}")

# distinct traits
traits = sorted(ed["GWAS_trait"].dropna().unique())
print(f"\n# distinct GWAS_trait strings ({len(traits)}):")
for t in traits: print("   ", t)

# distinct tissues
tissues = sorted(ed["tissue"].dropna().unique())
print(f"\n# distinct tissues ({len(tissues)}):")
for t in tissues: print("   ", t)

# cardiometabolic trait strings (substring match, case-insensitive)
CM_KEYS = ["coronary","cad","diabetes","lipid","triglycer","ldl","hdl","cholesterol","bmi","longevity"]
def is_cm(s):
    s=str(s).lower(); return any(k in s for k in CM_KEYS)

ed["colocalized"] = (ed["COLOC_h4"]>=PP4) & (ed["COLOC_h4"]>=RATIO*ed["COLOC_h3"])

# per-trait colocalized-event counts (edQTL)
tab = (ed.groupby("GWAS_trait")["colocalized"].agg(["sum","count"])
         .rename(columns={"sum":"coloc_events","count":"tested_events"})
         .sort_values("coloc_events", ascending=False))
print("\n# edQTL coloc events per trait (PP.H4>=0.80 & H4/H3>=5):")
print(tab.to_string())

# cardiometabolic colocalized gene sets
cm = ed[ed["GWAS_trait"].map(is_cm) & ed["colocalized"]].copy()
print(f"\n# CARDIOMETABOLIC edQTL coloc hits (already published boundary): {len(cm)} events")
summary_cm = {}
for t, g in cm.groupby("GWAS_trait"):
    genes = sorted(g["gene_name"].dropna().unique())
    summary_cm[t] = genes
    print(f"   [{t}] {len(genes)} genes: {', '.join(genes[:40])}")

# eQTL / sQTL specificity comparator: same gene x trait colocalized in eQTL?
eq = load("eQTL_gwas_coloc"); sq = load("sQTL_gwas_coloc")
for d in (eq,sq):
    d["colocalized"]=(d["COLOC_h4"]>=PP4)&(d["COLOC_h4"]>=RATIO*d["COLOC_h3"])
eq_cm = eq[eq["GWAS_trait"].map(is_cm) & eq["colocalized"]]
sq_cm = sq[sq["GWAS_trait"].map(is_cm) & sq["colocalized"]]
def keyset(d):
    return set(zip(d["gene_name"].astype(str), d["GWAS_trait"].astype(str)))
ed_keys, eq_keys, sq_keys = keyset(cm), keyset(eq_cm), keyset(sq_cm)
edqtl_specific = ed_keys - eq_keys - sq_keys  # editing coloc with NO expression/splice coloc
print(f"\n# SPECIFICITY (cardiometabolic gene x trait coloc keys):")
print(f"   edQTL-coloc keys        : {len(ed_keys)}")
print(f"   also eQTL-coloc         : {len(ed_keys & eq_keys)}")
print(f"   also sQTL-coloc         : {len(ed_keys & sq_keys)}")
print(f"   edQTL-SPECIFIC (no e/s) : {len(edqtl_specific)}")
print("   edQTL-specific examples:", sorted(edqtl_specific)[:20])

out = {
  "source":"Li 2022 Nat s41586-022-05052-x SuppTable3 (MOESM5)",
  "coloc_rule":{"PP4_min":PP4,"H4_over_H3_min":RATIO},
  "n_traits":len(traits),"traits":traits,"n_tissues":len(tissues),"tissues":tissues,
  "edQTL_coloc_events_per_trait":tab.reset_index().to_dict(orient="records"),
  "cardiometabolic_colocalized_genes":summary_cm,
  "specificity":{
     "edQTL_cm_keys":len(ed_keys),"also_eQTL":len(ed_keys&eq_keys),
     "also_sQTL":len(ed_keys&sq_keys),"edQTL_specific":len(edqtl_specific),
     "edQTL_specific_keys":sorted([f"{g}|{t}" for g,t in edqtl_specific]) }
}
with open(os.path.join(OUT,"coloc_boundary_summary.json"),"w") as f:
    json.dump(out,f,indent=2)
print(f"\nWROTE {os.path.join(OUT,'coloc_boundary_summary.json')}")
