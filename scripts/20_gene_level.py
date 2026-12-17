#!/usr/bin/env python
"""
20_gene_level.py — Tier 0a: gene-level de-duplication of the edQTL->CKM coloc results.
Collapse (editing_site x tissue) -> one record per gene x outcome to kill pseudoreplication.
Adds: n_sites/n_tissues/n_leads, best tier+PP.H4, sibling-flip flag (needs coloc-SuSiE),
gene-level CROSS-TISSUE editing-specificity, coding status. Re-tabulates all counts gene-level.

v3 (Phase 2b S2, 2026-10-15): the aggregation key is gene_unit (interpretation J3), joined on the exact
editing_site from results/mr_screen_hits_annotated.tsv: the host v3 GENCODE gene_id; sites with no edited-strand
host form labelled non-gene units ('intergenic:<nearest id>', 'unannotated:<ids of all spanning records>', amendment A1), never a host.
v2 grouped by the gene SYMBOL of the strand-blind host. Coding status is joined to the screened RECORD
(results/stageB/coding_screen.tsv now carries editing_site) instead of by symbol; as in v2 a unit is
coding_confounded if ANY of its screened records (any outcome) has a protein-altering proxy.
Gene-level specificity is three-state: NA when the unit has no edited-strand host (host linkage not assessable).
Round 2 (after the S2 verifiers): the not-assessed state is written as the literal 'NA' (blank stays = not computed, the
unit-outcome has no S/M record, as in v2); the positive-control printout is restored, keyed by gene_id.
"""
import pandas as pd, numpy as np, os
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); OUT=os.path.join(ROOT,"results")
co=pd.read_csv(os.path.join(OUT,"stageB","coloc_stageB_results.tsv"),sep="\t")   # 883 runs, incl Distinct
spx=pd.read_csv(os.path.join(OUT,"specificity_crosstissue.tsv"),sep="\t")         # 218 S/M w/ xt flags
cod=pd.read_csv(os.path.join(OUT,"stageB","coding_screen.tsv"),sep="\t")
inst=pd.read_csv(os.path.join(OUT,"edqtl_instruments.tsv"),sep="\t")
lead=inst.sort_values("pval_beta").drop_duplicates(["editing_site","tissue"])[["editing_site","tissue","rsid"]]
co=co.merge(lead,on=["editing_site","tissue"],how="left")
hits=pd.read_csv(os.path.join(OUT,"mr_screen_hits_annotated.tsv"),sep="\t",dtype=str,keep_default_na=False)
su=hits[["editing_site","gene_id","gene_unit","host_status"]].drop_duplicates(); assert su.editing_site.is_unique
n=len(co); co=co.merge(su,on="editing_site",how="left",validate="many_to_one"); assert len(co)==n and co.gene_unit.notna().all()
assert (co.groupby("gene_unit")["gene"].nunique()==1).all(), "a unit carries two labels"
n=len(spx); spx=spx.merge(su[["editing_site","gene_unit"]],on="editing_site",how="left",validate="many_to_one"); assert len(spx)==n and spx.gene_unit.notna().all()
assert "editing_site" in cod.columns, "coding_screen.tsv lacks the record key (run 48_rederive_06 first)"
n=len(cod); cod=cod.merge(su[["editing_site","gene_unit"]],on="editing_site",how="left",validate="many_to_one"); assert len(cod)==n and cod.gene_unit.notna().all()

SM={"Strong","Moderate"}
codmap=cod.groupby("gene_unit")["coding_confounded_anyGene"].any().to_dict()
def tf3(x):
    return True if str(x)=="True" else False if str(x)=="False" else np.nan
for c in ("host_shared_xt","strict_xt"): spx[c]=spx[c].map(tf3)
# gene-level cross-tissue specificity: editing-specific iff NO S/M site is host-shared in ANY tissue (NA if the unit has no host)
spx_g=spx.groupby(["gene_unit","outcome"]).agg(any_host_shared_xt=("host_shared_xt",lambda s: np.nan if s.isna().all() else bool(s.fillna(False).any())),
        any_strict_xt=("strict_xt","any"), all_strict_xt=("strict_xt","all")).reset_index()

rows=[]
for (u,o),d in co.groupby(["gene_unit","outcome"]):
    sm=d[d["tier"].isin(SM)]
    best=d.loc[d["PP.H4"].idxmax()]
    n_sites=d["editing_site"].nunique(); n_tis=d["tissue"].nunique()
    n_leads=d["rsid"].nunique(); n_sm=len(sm)
    # sibling-flip: has a Strong/Moderate coloc site AND a Distinct (PP.H3>=0.8) site -> needs SuSiE
    flip=(sm.shape[0]>0) and ((d["PP.H3"]>=0.8).any())
    needs_susie = flip or (n_leads>1 and n_sm>0)
    sp=spx_g[(spx_g["gene_unit"]==u)&(spx_g["outcome"]==o)]
    espec = (np.nan if pd.isna(sp["any_host_shared_xt"].iloc[0]) else (not bool(sp["any_host_shared_xt"].iloc[0]))) if len(sp) else np.nan
    if d["host_status"].iloc[0]!="host": espec="NA"     # written explicitly: not assessed (no edited-strand host); blank = not computed (no S/M record)
    strict = (bool(sp["all_strict_xt"].iloc[0])) if len(sp) else np.nan
    rows.append({"gene":d["gene"].iloc[0],"outcome":o,"best_tier":best["tier"],"best_PP_H4":round(best["PP.H4"],3),
        "max_PP_H3":round(d["PP.H3"].max(),3),"n_sites":n_sites,"n_tissues":n_tis,"n_leads":n_leads,
        "n_SM_sites":n_sm,"recoding":bool(d["recoding"].any()),
        "editing_specific_gene":espec,"strict_gene":strict,
        "coding_confounded":codmap.get(u,False),"needs_susie":needs_susie,
        "gene_id":d["gene_id"].iloc[0],"gene_unit":u,"host_status":d["host_status"].iloc[0]})
gl=pd.DataFrame(rows)
gl=gl.sort_values(["gene","outcome"],kind="mergesort").reset_index(drop=True)
# gene-level tier = best tier if it has an S/M site else its best (Distinct/etc)
gl_sm=gl[gl["n_SM_sites"]>0].copy()
gl.to_csv(os.path.join(OUT,"stageB","gene_level_all.tsv"),sep="\t",index=False)
gl_sm.to_csv(os.path.join(OUT,"stageB","gene_level_coloc.tsv"),sep="\t",index=False)

hs=gl_sm[gl_sm.host_status=="host"]
print(f"=== GENE-LEVEL de-dup: {len(co)} coloc runs -> {len(gl)} unit x outcome pairs; {len(gl_sm)} with a Strong/Moderate site "
      f"({len(hs)} host-gene pairs, {len(gl_sm)-len(hs)} no-host units) ===")
print(f"unique HOST GENES (gene_id) with a Strong/Moderate coloc: {hs['gene_id'].nunique()}; no-host units: {gl_sm.loc[gl_sm.host_status!='host','gene_unit'].nunique()}")
print("\n=== colocalizing units per endpoint (Strong / Moderate, gene-level) ===")
for o in ["eGFR","AF","HF","Stroke","CKD","NAFLD"]:
    s=gl_sm[(gl_sm["outcome"]==o)]
    nS=(s["best_tier"]=="Strong").sum(); nM=(s["best_tier"]=="Moderate").sum()
    print(f"  {o:7} units: Strong={nS:3}  Moderate={nM:3}  total={len(s):3}")
print(f"\n=== gene-level specificity (of {len(gl_sm)} S/M unit-outcome pairs) ===")
print(f"  editing-specific-gene (no host eQTL/sQTL any tissue): {int((gl_sm['editing_specific_gene'].astype(str)=='True').sum())}  (not assessed, no host: {int((gl_sm['editing_specific_gene'].astype(str)=='NA').sum())})")
print(f"  strict-gene (no eQTL/sQTL any gene any tissue):       {int((gl_sm['strict_gene']==True).sum())}")
print(f"  need coloc-SuSiE (sibling-flip or multi-lead):        {gl_sm['needs_susie'].sum():.0f}")
# positive controls (restored after the S2 verifiers; v2 printed them by SYMBOL), keyed by GENCODE v26 gene_id (asserted
# against the GTF symbol). A v2 control whose sites now have another host is reported with the unit holding its v2-labelled sites.
import gzip, re
CTRL={"ENSG00000100344":"PNPLA3","ENSG00000177791":"MYOZ1","ENSG00000173641":"HSPB7","ENSG00000186510":"CLCNKA",
      "ENSG00000187498":"COL4A1","ENSG00000101000":"PROCR","ENSG00000171766":"GATM","ENSG00000130208":"APOC1"}
_sym={}
for ln in gzip.open(os.path.join(ROOT,"data","gencode.v26.genes.gtf.gz"),"rt"):
    f=ln.split("\t")
    if len(f)>8 and f[2]=="gene":
        i=re.search(r'gene_id "(ENSG[0-9]+)',f[8]).group(1)
        if i in CTRL: _sym[i]=re.search(r'gene_name "([^"]+)"',f[8]).group(1)
assert _sym==CTRL, f"control ids do not carry the expected GENCODE v26 symbols: {_sym}"
print("\n=== positive-control genes recover at gene level? (by gene_id) ===")
for gid,sym in CTRL.items():
    s=gl_sm[gl_sm["gene_unit"]==gid]
    v2u=sorted(set(hits.loc[hits.gene_v2==sym,"gene_unit"])-{gid})
    print(f"  {sym:8s} {gid} "+("; ".join(f"{r.outcome}:{r.best_tier}({r.best_PP_H4})" for r in s.itertuples()) if len(s) else "NOT S/M as a host unit")
          +(f"  [v2-labelled sites also in unit(s) {v2u}]" if v2u else ""))
print("\nWROTE gene_level_coloc.tsv + gene_level_all.tsv")
