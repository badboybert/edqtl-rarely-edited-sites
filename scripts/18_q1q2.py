#!/usr/bin/env python
"""
18_q1q2.py
Q2 (host-shared 67%): Steiger-style causal ordering editing vs expression/splicing.
  Both edQTL & eQTL/sQTL phenotypes are GTEx-normalized (~unit variance), so variance-explained
  r2 = 2*maf*(1-maf)*b^2 is comparable. editing UPSTREAM (candidate mechanism) if r2_edit > r2_qtl.
Q1 (neighbor 24%): is the neighbour the edQTL variant is an eQTL for an ANTISENSE/overlapping
  partner of the edited gene (cisNAT dsRNA-substrate mechanism)?

v3 (Phase 2b S2, 2026-10-15; interpretation J5 in results/phase2/p48_rederive/interpretations_S2.txt):
  * host id = 13's ensg = host v3 GENCODE gene_id (strand- and transcript-aware); no symbol lookup.
  * Q1 antisense partner = a QTL target gene (not the host) on the strand OPPOSITE the EDITED strand (A on '+',
    T on '-'), whose body lies within 5 kb of the anchor: the host gene body if the site has a host, else the
    editing site itself. v2 compared strands with the strand-blind host gene, so a partner could be on the
    edited strand (e.g. TRAP1 at the DNASE1-labelled site, edited on TRAP1's strand).
  * Q1 population = editing_specific records with >=1 index-tissue QTL gene (as v2) PLUS records whose site has
    no edited-strand host (13 status not_assessed_no_host) with >=1 QTL gene; host_status says which.
  * gene records keyed by versionless id skip the chrY PAR copies (which would overwrite the chrX record);
    partners are reported in sorted order (v2 joined a set -> order varied with Python hash randomisation).
  * both outputs carry the exact record key (editing_site, tissue, outcome) and the host gene_id.
  * amendment A2 (round 2, after verifier r1): the 5 kb rule admits partners that overlap nothing, so the screen is no longer
    labelled 'antisense-overlap'. Each partner carries its geometry class from the ONE implementation
    scripts/48_rederive_antisense.py ('spans site' / 'overlaps host body' / '<d> bp from site|host body'); new columns
    cisNAT_partner_ids (GENCODE v26 ids, same order as cisNAT_partner) and antisense_class (best class of the record).
    is_cisNAT_substrate keeps its v2 meaning for consumers: True iff >=1 partner within 5 kb (the J5 rule) -- a rule
    positive, not evidence that the site lies in a sense-antisense duplex; use antisense_class for overlap.
"""
import pandas as pd, numpy as np, os, re, gzip, json, importlib.util
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); OUT=os.path.join(ROOT,"results")
_sp=importlib.util.spec_from_file_location("as_geom",os.path.join(ROOT,"scripts","48_rederive_antisense.py"))
AS=importlib.util.module_from_spec(_sp); _sp.loader.exec_module(AS)
ES=os.path.join(ROOT,"data","eqtl_sqtl")
TIS=["Adipose_Subcutaneous","Artery_Tibial","Whole_Blood","Liver","Heart_Atrial_Appendage",
     "Heart_Left_Ventricle","Artery_Aorta","Pancreas","Adipose_Visceral_Omentum"]

spec=pd.read_csv(os.path.join(OUT,"specificity_novelCKM.tsv"),sep="\t")
inst=pd.read_csv(os.path.join(OUT,"edqtl_instruments.tsv"),sep="\t")
lead=inst.sort_values("pval_beta").drop_duplicates(["editing_site","tissue"])
spec=spec.merge(lead[["editing_site","tissue","slope","slope_se","maf"]],on=["editing_site","tissue"],how="left")
leadset=set(spec["lead_variant"].dropna())
NT={"Adipose_Subcutaneous":581,"Artery_Tibial":584,"Whole_Blood":670,"Liver":208,
    "Heart_Atrial_Appendage":372,"Heart_Left_Ventricle":386,"Artery_Aorta":387,
    "Pancreas":305,"Adipose_Visceral_Omentum":469}

# GENCODE gene coords/strand
G={}  # ensg -> (chrom,start,end,strand,name)
for ln in gzip.open(os.path.join(ROOT,"data","gencode.v26.genes.gtf.gz"),"rt"):
    f=ln.split("\t")
    if len(f)<9 or f[2]!="gene": continue
    gi=re.search(r'gene_id "(ENSG[0-9]+)',f[8]); gn=re.search(r'gene_name "([^"]+)"',f[8])
    if gi and "_PAR_Y" not in f[8]: G[gi.group(1)]=(f[0],int(f[3]),int(f[4]),f[6],gn.group(1) if gn else "?")
hits=pd.read_csv(os.path.join(OUT,"mr_screen_hits_annotated.tsv"),sep="\t",dtype=str,keep_default_na=False)
sst=hits[["editing_site","edited_strand"]].drop_duplicates(); assert sst.editing_site.is_unique
EDST=dict(zip(sst.editing_site,sst.edited_strand)); assert set(EDST.values())<={"+","-"}

# eQTL sig pairs filtered to lead variants: tissue -> variant -> {ensg:(slope,se,maf)}
def load_e(t):
    d=pd.read_csv(os.path.join(ES,"GTEx_Analysis_v8_eQTL",f"{t}.v8.signif_variant_gene_pairs.txt.gz"),
                  sep="\t",usecols=["variant_id","gene_id","slope","slope_se","maf"])
    d=d[d["variant_id"].isin(leadset)]; d["ensg"]=d["gene_id"].str.extract(r'(ENSG[0-9]+)')
    return d
def load_s(t):
    d=pd.read_csv(os.path.join(ES,"GTEx_Analysis_v8_sQTL",f"{t}.v8.sqtl_signifpairs.txt.gz"),
                  sep="\t",usecols=["variant_id","phenotype_id","slope","slope_se","maf"])
    d=d[d["variant_id"].isin(leadset)]; d["ensg"]=d["phenotype_id"].str.extract(r'(ENSG[0-9]+)')
    return d
E={t:load_e(t) for t in TIS}; S={t:load_s(t) for t in TIS}

def r2(b,se,N):  # scale-invariant Steiger r2 from t-stat
    if pd.isna(b) or pd.isna(se) or se<=0 or pd.isna(N): return np.nan
    t2=(b/se)**2; return t2/(t2+N-2)

# ---------- Q2 ----------
q2=[]
for _,r in spec[spec["status"].isin(["shared_eQTL","shared_sQTL"])].iterrows():
    t=r["tissue"].replace("-","_"); v=r["lead_variant"]; ens=r["ensg"]; N=NT.get(t)
    if r["status"]=="shared_eQTL":
        sub=E[t][(E[t]["variant_id"]==v)&(E[t]["ensg"]==ens)]; qt="expression"
    else:
        sub=S[t][(S[t]["variant_id"]==v)&(S[t]["ensg"]==ens)]; qt="splicing"
    if not len(sub): continue
    j=(sub["slope"].abs().values).argmax()
    b_qtl,se_qtl=sub["slope"].iloc[j],sub["slope_se"].iloc[j]
    re_,rq=r2(r["slope"],r["slope_se"],N),r2(b_qtl,se_qtl,N)
    if pd.isna(re_) or pd.isna(rq): continue
    direction="editing_upstream" if re_>rq else "qtl_upstream"
    q2.append({"outcome":r["outcome"],"gene":r["gene"],"tissue":r["tissue"],"tier":r["tier"],
        "PP.H4":r["PP.H4"],"shared_with":qt,"r2_edit":round(re_,4),"r2_qtl":round(rq,4),
        "ratio_edit_over_qtl":round(re_/rq,2) if rq>0 else np.inf,"steiger":direction,
        "editing_site":r["editing_site"],"gene_id":ens})
q2=pd.DataFrame(q2); q2.to_csv(os.path.join(OUT,"stageB","q2_steiger.tsv"),sep="\t",index=False)
print("=== Q2: causal ordering on host-shared coloc loci (editing vs expression/splicing) ===")
print(f"tested {len(q2)} host-shared loci")
print(q2["steiger"].value_counts().to_string())
print("  by shared type:"); print(q2.groupby(["shared_with","steiger"]).size().to_string())
print("\n  editing-UPSTREAM (editing is the mechanism, KEEP) examples:")
print(q2[q2["steiger"]=="editing_upstream"].sort_values("ratio_edit_over_qtl",ascending=False)
      [["outcome","gene","tissue","shared_with","r2_edit","r2_qtl","ratio_edit_over_qtl"]].head(12).to_string(index=False))

# ---------- Q1 ----------
q1=[]
anyq=(spec["eQTL_any"].astype(str)=="True")|(spec["sQTL_any"].astype(str)=="True")
neigh=spec[spec["status"].isin(["editing_specific","not_assessed_no_host"])&anyq]  # host-unlinked (or no host) but some eQTL/sQTL
for _,r in neigh.iterrows():
    t=r["tissue"].replace("-","_"); v=r["lead_variant"]; host=r["ensg"] if isinstance(r["ensg"],str) else None
    es=r["editing_site"]; est=EDST[es]; schr=es.split("_")[0]; spos=int(es.split("_")[1])
    if host is not None:
        hc=G[host]; assert hc[0]==schr and hc[3]==est and hc[1]<=spos<=hc[2], f"host {host} not on edited strand spanning {es}"
        anchor=(hc[1],hc[2]); anchor_kind="host gene body"
    else:
        anchor=(spos,spos); anchor_kind="editing site (no edited-strand host)"
    genes=set(E[t][E[t]["variant_id"]==v]["ensg"]) | set(S[t][S[t]["variant_id"]==v]["ensg"])
    genes.discard(host)
    partners=[]                                                            # (name, gene_id, rank, label)
    for ng in sorted(genes):
        gc=G.get(ng)
        if not gc or gc[0]!=schr: continue
        if gc[3]==est: continue                                            # partner must be OPPOSITE the EDITED strand
        pc=AS.partner_class(gc[1],gc[2],spos,anchor,host is not None)     # None = outside the 5 kb window (J5)
        if pc is not None: partners.append((gc[4],ng,pc[0],pc[1]))
    partners=sorted(partners)
    q1.append({"outcome":r["outcome"],"gene":r["gene"],"tissue":r["tissue"],"PP.H4":r["PP.H4"],
        "n_neighbor_qtl_genes":len(genes),"cisNAT_partner":"; ".join(f"{n} [{lab}]" for n,_,_,lab in partners),
        "is_cisNAT_substrate":len(partners)>0,"editing_site":es,"gene_id":host if host else "NA",
        "host_status":r["host_status"],"edited_strand":est,"anchor":anchor_kind,
        "cisNAT_partner_ids":";".join(i for _,i,_,_ in partners),"antisense_class":AS.record_class([k for _,_,k,_ in partners])})
q1=pd.DataFrame(q1); q1.to_csv(os.path.join(OUT,"stageB","q1_cisnat.tsv"),sep="\t",index=False)
print("\n=== Q1: neighbour-eQTL loci -- antisense partner screen (opposite the edited strand, <=5 kb of the anchor) ===")
print(f"tested {len(q1)} records; with an antisense partner within 5 kb of the anchor (J5 rule positive): {q1['is_cisNAT_substrate'].sum()}")
print("  by geometry class (A2):"); print(q1.groupby(["host_status","antisense_class"]).size().to_string())
print(q1[q1["is_cisNAT_substrate"]][["outcome","gene","tissue","antisense_class","cisNAT_partner"]].to_string(index=False) if q1["is_cisNAT_substrate"].any() else "  (none)")
print("\nWROTE q2_steiger.tsv + q1_cisnat.tsv")
