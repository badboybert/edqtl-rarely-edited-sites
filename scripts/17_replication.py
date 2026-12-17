#!/usr/bin/env python
"""
17_replication.py — trans-ancestry (EAS) replication of the colocalizing edQTL->CKM signals
for Stroke and eGFR (independent EAS GWAS on disk). Tests direction-concordance + nominal
replication of the discovery (EUR) edQTL->outcome MR effect. NAFLD has no independent GWAS on disk.
coloc.abf is sign-agnostic; here we harmonize alleles to compare MR direction.
v3 (Phase 2b S2, 2026-10-15): rows carry the exact record key (editing_site; the file is per outcome) and the host
v3 gene_id / gene_unit (joined on editing_site from results/mr_screen_hits_annotated.tsv), so consumers aggregate
by gene id, never by the gene label.
"""
import pandas as pd, numpy as np, os
from scipy.stats import norm
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); OUT=os.path.join(ROOT,"results")
BBJ=(__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/paper 6/analysis/data/outcomes/eas/eGFR_EAS_TWB2BBJ.gz")
STK=(__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/paper 6/analysis/data/outcomes/eas/Stroke_EAS_GCST90104545.tsv.gz")

inst=pd.read_csv(os.path.join(OUT,"edqtl_instruments.tsv"),sep="\t")
lead=inst.sort_values("pval_beta").drop_duplicates(["editing_site","tissue"])
mr=pd.read_csv(os.path.join(OUT,"mr_screen_all.tsv"),sep="\t")  # discovery mr_beta
co=pd.read_csv(os.path.join(OUT,"stageB","coloc_stageB_results.tsv"),sep="\t")
sm=co[co["tier"].isin(["Strong","Moderate"])].merge(
    lead[["editing_site","tissue","rsid","chr_b38","pos_b38","ref","alt","slope"]],on=["editing_site","tissue"],how="left").merge(
    mr[["editing_site","tissue","outcome","mr_beta"]],on=["editing_site","tissue","outcome"],how="left")
_h=pd.read_csv(os.path.join(OUT,"mr_screen_hits_annotated.tsv"),sep="\t",dtype=str,keep_default_na=False)[["editing_site","gene_id","gene_unit"]].drop_duplicates()
assert _h.editing_site.is_unique
_n=len(sm); sm=sm.merge(_h,on="editing_site",how="left",validate="many_to_one"); assert len(sm)==_n and sm.gene_unit.notna().all()

def report(name, sub, repl, join):
    rep=[]
    for _,r in sub.iterrows():
        row=join(r,repl)
        if row is None: continue
        rep.append(row)
    d=pd.DataFrame(rep)
    if not len(d): print(f"{name}: 0 matched"); return
    conc=(np.sign(d["rep_mr_beta"])==np.sign(d["disc_mr_beta"])).mean()
    nsig=(d["rep_p"]<0.05).sum()
    nsig_conc=((d["rep_p"]<0.05)&(np.sign(d["rep_mr_beta"])==np.sign(d["disc_mr_beta"]))).sum()
    print(f"\n=== {name}: {len(d)} coloc loci found in EAS GWAS ===")
    print(f"  direction-concordant: {conc:.0%}  |  nominal rep p<0.05: {nsig}  |  concordant AND p<0.05: {nsig_conc}")
    print(d.sort_values("rep_p")[["gene","tissue","rsid","disc_mr_beta","rep_mr_beta","rep_p","concordant"]].head(12).to_string(index=False))
    d.to_csv(os.path.join(OUT,"stageB",f"replication_{name}.tsv"),sep="\t",index=False)

# --- eGFR in BBJ (rsid=SNP; Allele1=effect, Effect=beta) ---
bbj=pd.read_csv(BBJ,sep=r"\s+",usecols=["SNP","Allele1","Allele2","Effect","StdErr","P"],dtype=str)
bbj=bbj.rename(columns={"SNP":"rsid"});
for c in ["Effect","StdErr","P"]: bbj[c]=pd.to_numeric(bbj[c],errors="coerce")
bbj["Allele1"]=bbj["Allele1"].str.upper(); bbj["Allele2"]=bbj["Allele2"].str.upper()
bbj=bbj[bbj["rsid"].astype(str).str.startswith("rs")].drop_duplicates("rsid").set_index("rsid")
def join_bbj(r,_):
    if r["rsid"] not in bbj.index: return None
    b=bbj.loc[r["rsid"]]
    ea,oa=b["Allele1"],b["Allele2"]; alt,ref=str(r["alt"]).upper(),str(r["ref"]).upper()
    if {ea,oa}!={alt,ref}: return None
    ob=b["Effect"] if ea==alt else -b["Effect"]      # align to exposure alt allele
    if r["slope"]==0 or pd.isna(b["StdErr"]) or b["StdErr"]<=0: return None
    mrb=ob/r["slope"]
    return {"gene":r["gene"],"tissue":r["tissue"],"rsid":r["rsid"],"disc_mr_beta":r["mr_beta"],
            "rep_mr_beta":mrb,"rep_p":b["P"],"concordant":np.sign(mrb)==np.sign(r["mr_beta"]),
            "editing_site":r["editing_site"],"gene_id":r["gene_id"],"gene_unit":r["gene_unit"]}
report("eGFR_EAS", sm[sm["outcome"]=="eGFR"], bbj, join_bbj)

# --- Stroke in EAS (match chr:pos b38; effect_allele/beta) ---
stk=pd.read_csv(STK,sep="\t",usecols=["chromosome","base_pair_location","effect_allele","other_allele","beta","standard_error","p_value"],dtype=str)
for c in ["beta","standard_error","p_value"]: stk[c]=pd.to_numeric(stk[c],errors="coerce")
stk["key"]=stk["chromosome"].astype(str)+"_"+stk["base_pair_location"].astype(str)
stk["effect_allele"]=stk["effect_allele"].str.upper(); stk["other_allele"]=stk["other_allele"].str.upper()
stk=stk.drop_duplicates("key").set_index("key")
def join_stk(r,_):
    key=str(r["chr_b38"]).replace("chr","")+"_"+str(int(r["pos_b38"]))
    if key not in stk.index: return None
    b=stk.loc[key]; ea,oa=b["effect_allele"],b["other_allele"]; alt,ref=str(r["alt"]).upper(),str(r["ref"]).upper()
    if {ea,oa}!={alt,ref}: return None
    ob=b["beta"] if ea==alt else -b["beta"]
    if r["slope"]==0 or pd.isna(b["standard_error"]) or b["standard_error"]<=0: return None
    mrb=ob/r["slope"]
    return {"gene":r["gene"],"tissue":r["tissue"],"rsid":r["rsid"],"disc_mr_beta":r["mr_beta"],
            "rep_mr_beta":mrb,"rep_p":b["p_value"],"concordant":np.sign(mrb)==np.sign(r["mr_beta"]),
            "editing_site":r["editing_site"],"gene_id":r["gene_id"],"gene_unit":r["gene_unit"]}
report("Stroke_EAS", sm[sm["outcome"]=="Stroke"], stk, join_stk)
print("\nNAFLD: no independent NAFLD GWAS on disk -> replication needs a download (FinnGen NAFLD / Ghodsian 2021 / MVP MASLD).")
