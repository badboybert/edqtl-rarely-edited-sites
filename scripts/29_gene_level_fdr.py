#!/usr/bin/env python
"""
Stat-upgrade #9: GENE-LEVEL FDR across the 6 CKM endpoints (de-pseudoreplicate the
site-level MR screen). One representative instrument per gene x outcome = the site with
the STRONGEST EXPOSURE (max F) -> selection independent of the outcome (no winner's curse).
BH-FDR across genes WITHIN each endpoint.

v3 (Phase 2b S2, 2026-10-15): v2 carried its own strand-blind copy of the script-08 host rule (first spanning gene of
either strand, protein_coding preferred; nearest gene from the i-1..i+1 neighbours) and grouped by gene SYMBOL.
Now every tested site takes its host from results/phase2/p48_rederive/site_host_v3_allsites.tsv (rules R1-R6 of
scripts/45_host_v3_01_annotate.py applied to all tested sites by 48_rederive_03; equal to p45 at the 1,607 MR-hit
sites) and the test unit is gene_unit (interpretation J3): the host GENCODE v26 gene_id, or a labelled non-gene unit
('intergenic:<nearest id>', 'unannotated:<ids of all spanning records>' per amendment A1) for sites with no edited-strand host. The join is on
the exact editing_site and asserted complete and many-to-one.
Round 2 (after the S2 verifiers): adds gene_fdr_host_only (BH over host-gene units only; 'NA' for no-host units) next to
gene_fdr (BH over all units), and restores the positive-control printout, now keyed by gene_id.
"""
import pandas as pd, numpy as np, os, warnings
from statsmodels.stats.multitest import multipletests
warnings.simplefilter("ignore")
ROOT=os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),".."))
OUT=ROOT+"/results"
HOSTALL=ROOT+"/results/phase2/p48_rederive/site_host_v3_allsites.tsv"

d=pd.read_csv(OUT+"/mr_screen_all.tsv",sep="\t")
d=d[d.palin!=True] if d.palin.dtype==bool else d[d.palin.astype(str)!="True"]  # drop palindromic (as screen did)
hv=pd.read_csv(HOSTALL,sep="\t",dtype=str,keep_default_na=False)
assert hv.editing_site.is_unique
hv=hv.rename(columns={"gene_label_S2":"gene","host_v3_type":"gene_type"})
hv["gene_id"]=np.where(hv.host_status_v3=="host",hv.host_v3_gene_id_versionless,"NA")
hv["host_status"]=hv.host_status_v3.replace({"not assessed (non-A/T)":"not assessed"})   # same vocabulary as script 08
hv["gene_type"]=np.where(hv.host_status_v3=="host",hv.gene_type,"NA")
n=len(d)
d=d.merge(hv[["editing_site","gene","gene_type","gene_id","gene_unit","host_status"]],on="editing_site",how="left",validate="many_to_one",indicator=True)
assert len(d)==n and (d["_merge"]=="both").all(), f"tested sites without a host-v3 row: {(d['_merge']!='both').sum()}"
d=d.drop(columns="_merge")
assert (d.groupby("gene_unit")["gene"].nunique()==1).all(), "a unit carries two labels"

# representative per (gene_unit,outcome) = MAX F (strongest exposure; outcome-independent)
rep=d.sort_values("F",ascending=False).groupby(["outcome","gene_unit"],as_index=False).first()
# BH-FDR across units within each outcome
# Two BH universes per outcome (round 2, after the S2 verifiers): gene_fdr = all units (host genes + labelled no-host units;
# each locus tested once); gene_fdr_host_only = host-gene units only ('NA' for no-host units). A sentence about "host genes
# at FDR<0.05" must use gene_fdr_host_only (or state the universe).
rows=[]
for o,sub in rep.groupby("outcome"):
    sub=sub.copy()
    sub["gene_fdr"]=multipletests(sub.mr_p,method="fdr_bh")[1]
    sub["gene_bonf_p"]=np.minimum(sub.mr_p*len(sub),1.0)
    h=(sub.host_status=="host").values
    fh=np.full(len(sub),np.nan); fh[h]=multipletests(sub.mr_p.values[h],method="fdr_bh")[1]
    sub["gene_fdr_host_only"]=fh
    rows.append(sub)
g=pd.concat(rows)
assert (g.gene_fdr_host_only.notna()==(g.host_status=="host")).all()
keep=["outcome","gene","gene_type","editing_site","tissue","rsid","F","mr_beta","mr_se","mr_p","gene_fdr","gene_bonf_p",
      "gene_id","gene_unit","host_status","gene_fdr_host_only"]
assert not g[keep[:-1]].isna().any().any(), "unexpected missing value outside gene_fdr_host_only"
g[keep].sort_values(["outcome","gene_fdr"]).to_csv(OUT+"/mr_screen_gene_level_fdr.tsv",sep="\t",index=False,na_rep="NA")

print("=== gene-level tests per endpoint (units tested; host-gene units) and FDR<0.05 / Bonferroni<0.05 ===")
site_fdr=d[d.fdr<0.05].groupby("outcome").editing_site.nunique()  # site-level (pseudoreplicated) for contrast
for o in ["eGFR","CKD","HF","AF","Stroke","NAFLD"]:
    s=g[g.outcome==o]; h=s[s.host_status=="host"]
    print(f"{o:7s} units_tested={len(s):5d} (host genes {len(h):5d})  FDR<0.05={int((s.gene_fdr<0.05).sum()):4d} (host {int((h.gene_fdr<0.05).sum()):4d}; "
          f"host-only BH {int((h.gene_fdr_host_only<0.05).sum()):4d})  "
          f"Bonf<0.05={int((s.gene_bonf_p<0.05).sum()):4d}  [site-level FDR hits was ~{int(site_fdr.get(o,0))}]")
# positive controls (restored after the S2 verifiers; v2 printed them by SYMBOL): canonical / kidney-core genes, keyed by
# GENCODE v26 gene_id (each id asserted against the GTF symbol). A v2 control whose sites now have another host is reported
# with the unit that holds its v2-labelled MR-hit sites (results/mr_screen_hits_annotated.tsv gene_v2), never re-attached.
import gzip, re
CTRL={"ENSG00000171766":"GATM","ENSG00000100344":"PNPLA3","ENSG00000177791":"MYOZ1","ENSG00000173641":"HSPB7",
      "ENSG00000187498":"COL4A1","ENSG00000101000":"PROCR","ENSG00000105971":"CAV2","ENSG00000215704":"CELA2B",
      "ENSG00000149925":"ALDOA","ENSG00000213918":"DNASE1","ENSG00000154710":"RABGEF1"}
_sym={}
for ln in gzip.open(ROOT+"/data/gencode.v26.genes.gtf.gz","rt"):
    f=ln.split("\t")
    if len(f)>8 and f[2]=="gene":
        i=re.search(r'gene_id "(ENSG[0-9]+)',f[8]).group(1)
        if i in CTRL: _sym[i]=re.search(r'gene_name "([^"]+)"',f[8]).group(1)
assert _sym==CTRL, f"control ids do not carry the expected GENCODE v26 symbols: {_sym}"
_h=pd.read_csv(OUT+"/mr_screen_hits_annotated.tsv",sep="\t",dtype=str,keep_default_na=False)
print("\n=== positive controls: canonical genes + kidney core at gene level (by gene_id; FDR all units / host-only) ===")
for gid,sym in CTRL.items():
    r=g[g.gene_unit==gid]
    if len(r):
        for _,x in r.sort_values("gene_fdr").head(2).iterrows():
            print(f"  {sym:8s} {gid} {x.outcome:7s} mr_p={x.mr_p:.1e} FDR={x.gene_fdr:.1e} host-only FDR={x.gene_fdr_host_only:.1e} "
                  f"{'PASS' if x.gene_fdr<0.05 else 'ns'} (F={x.F:.0f})")
    else:
        u=sorted(set(_h.loc[_h.gene_v2==sym,"gene_unit"]))
        print(f"  {sym:8s} {gid} not a host unit under host v3; its v2-labelled MR-hit sites are in unit(s) {u}")
print("\nWROTE results/mr_screen_gene_level_fdr.tsv")
