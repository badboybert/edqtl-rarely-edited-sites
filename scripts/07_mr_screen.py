#!/usr/bin/env python
"""
07_mr_screen.py — Stage A: two-sample cis-MR screen.
Exposure = editing level at a site (instrument = lead cis-edQTL SNP, effect allele = ALT,
beta = GTEx slope). Outcome = each of the 6 novel CKM GWAS (public, on disk).
Join by rsID (robust to b37/b38). Harmonize alleles, Wald-ratio MR, BH-FDR + Bonferroni.
Resumable: per-outcome instrument-matched extracts cached to results/outcome_extracts/.
"""
import pandas as pd, numpy as np, os, glob, warnings
from scipy.stats import norm
warnings.simplefilter("ignore")
ROOT=os.path.join(os.path.dirname(__file__),"..")
OUT=os.path.join(ROOT,"results"); EXT=os.path.join(OUT,"outcome_extracts"); os.makedirs(EXT,exist_ok=True)
OUTC=(__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/paper 6/analysis/data/outcomes")
WLO=(__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/weight-loss.omics/data/eqtl")

# outcome config: file, sep, col map, higher-effect-allele = risk?; 'beta_is_or'
OUTCOMES={
 "HF":   dict(f=f"{OUTC}/HF_GCST90728695.tsv.gz", sep="\t",
              rsid="rsid", ea="effect_allele", oa="other_allele", beta="beta", se="standard_error", p="p_value"),
 "AF":   dict(f=f"{WLO}/AF.h.tsv.gz", sep="\t",
              rsid="hm_rsid", ea="hm_effect_allele", oa="hm_other_allele", beta="hm_beta", se="standard_error", p="p_value"),
 "Stroke":dict(f=f"{OUTC}/Stroke_GCST90104539.h.tsv.gz", sep="\t",
              rsid="rsid", ea="effect_allele", oa="other_allele", beta="beta", se="standard_error", p="p_value"),
 "NAFLD":dict(f=f"{OUTC}/NAFLD_GCST90091033.h.tsv.gz", sep="\t",
              rsid="hm_rsid", ea="hm_effect_allele", oa="hm_other_allele", beta="hm_beta", se="standard_error", p="p_value"),
 "eGFR": dict(f=f"{OUTC}/eGFR_GCST008059.txt.gz", sep=r"\s+",
              rsid="RSID", ea="Allele1", oa="Allele2", beta="Effect", se="StdErr", p="P-value"),
 "CKD":  dict(f=f"{OUTC}/CKD_GCST008065.txt.gz", sep=r"\s+",
              rsid="RSID", ea="Allele1", oa="Allele2", beta="Effect", se="StdErr", p="P-value"),
}

def _bh(p):
    p=np.asarray(p,dtype=float); n=len(p); o=np.argsort(p)
    r=p[o]*n/np.arange(1,n+1)
    q=np.minimum.accumulate(r[::-1])[::-1]
    out=np.empty(n); out[o]=np.minimum(q,1.0); return out

inst=pd.read_csv(os.path.join(OUT,"edqtl_instruments_best_per_site.tsv"),sep="\t")
inst=inst[inst["rsid"].astype(str).str.startswith("rs")].copy()
inst["ref"]=inst["ref"].str.upper(); inst["alt"]=inst["alt"].str.upper()
rsset=set(inst["rsid"])
print(f"instruments with rsID: {len(inst)} (unique rsid {len(rsset)})")

def extract(name,cfg):
    cache=os.path.join(EXT,f"{name}.tsv")
    if os.path.exists(cache):
        return pd.read_csv(cache,sep="\t",dtype=str)
    cols=[cfg["rsid"],cfg["ea"],cfg["oa"],cfg["beta"],cfg["se"],cfg["p"]]
    ws=(cfg["sep"]!="\t")
    kw=dict(delim_whitespace=True) if ws else dict(sep="\t")
    keep=[]
    for ch in pd.read_csv(cfg["f"],usecols=cols,dtype=str,chunksize=500000,engine="c",**kw):
        keep.append(ch[ch[cfg["rsid"]].isin(rsset)])
    d=pd.concat(keep,ignore_index=True) if keep else pd.DataFrame(columns=cols)
    d.to_csv(cache,sep="\t",index=False)
    return d

def harmonize_mr(name,cfg):
    d=extract(name,cfg)
    d=d.rename(columns={cfg["rsid"]:"rsid",cfg["ea"]:"oea",cfg["oa"]:"ooa",
                        cfg["beta"]:"obeta",cfg["se"]:"ose",cfg["p"]:"op"})
    d=d[d["rsid"].notna()].drop_duplicates("rsid")
    for c in ["obeta","ose","op"]: d[c]=pd.to_numeric(d[c],errors="coerce")
    d["oea"]=d["oea"].str.upper(); d["ooa"]=d["ooa"].str.upper()
    m=inst.merge(d,on="rsid",how="inner")
    m=m[m["obeta"].notna()&m["ose"].notna()&(m["ose"]>0)]
    # allele harmonize: exposure effect allele = alt
    same=(m["oea"]==m["alt"])&(m["ooa"]==m["ref"])
    flip=(m["oea"]==m["ref"])&(m["ooa"]==m["alt"])
    m["obeta_al"]=np.where(flip.values,-m["obeta"].values,m["obeta"].values)
    m=m[(same|flip).values].copy()
    # palindromic flag (A/T,C/G) - drop ambiguous with MAF>0.42
    comp={"A":"T","T":"A","C":"G","G":"C"}
    m["palin"]=m.apply(lambda r: comp.get(r["alt"])==r["ref"],axis=1)
    m=m[~(m["palin"]&(m["maf"]>0.42))]
    # Wald ratio MR: exposure beta = slope (per alt on editing)
    m["mr_beta"]=m["obeta_al"]/m["slope"]
    m["mr_se"]=(m["ose"]/m["slope"]).abs()
    m["mr_z"]=m["mr_beta"]/m["mr_se"]
    m["mr_p"]=2*norm.sf(np.abs(m["mr_z"]))
    m["outcome"]=name
    return m

allres=[]
for name,cfg in OUTCOMES.items():
    m=harmonize_mr(name,cfg)
    if len(m):
        m["fdr"]=_bh(m["mr_p"].values)
        bonf=0.05/len(m)
        m["bonf_sig"]=m["mr_p"]<bonf
        nhit=int(m["bonf_sig"].sum()); nfdr=int((m["fdr"]<0.05).sum())
        print(f"{name:7} matched={len(m):6}  FDR<0.05={nfdr:4}  Bonf(p<{bonf:.1e})={nhit:4}  min_p={m['mr_p'].min():.2e}")
    allres.append(m)

res=pd.concat(allres,ignore_index=True)
cols=["outcome","editing_site","tissue","rsid","ref","alt","maf","slope","slope_se","F",
      "obeta_al","ose","op","mr_beta","mr_se","mr_p","fdr","bonf_sig","palin"]
res[cols].to_csv(os.path.join(OUT,"mr_screen_all.tsv"),sep="\t",index=False)
hits=res[res["fdr"]<0.05].sort_values(["outcome","mr_p"])
hits[cols].to_csv(os.path.join(OUT,"mr_screen_hits.tsv"),sep="\t",index=False)
print(f"\nTotal tests: {len(res)}  |  FDR<0.05 hits: {len(hits)}  |  unique sites among hits: {hits['editing_site'].nunique()}  unique loci(rsid): {hits['rsid'].nunique()}")
print("\n=== per-outcome FDR hits ===")
print(hits.groupby("outcome").agg(n_hits=("editing_site","size"),n_unique_rsid=("rsid","nunique"),min_p=("mr_p","min")).to_string())
print("\n=== top 20 hits ===")
print(hits[["outcome","editing_site","tissue","rsid","mr_beta","mr_p","fdr","F"]].head(20).to_string(index=False))
print("\nWROTE results/mr_screen_all.tsv + mr_screen_hits.tsv")
