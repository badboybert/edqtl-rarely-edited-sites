#!/usr/bin/env python
"""
08_annotate_hits.py  (host v3; Phase 2b S2, 2026-10-15)
Annotate MR-screen hit editing sites with their HOST GENE and emit per-outcome gene-level summaries.
Also flag recoding hits (Gabay) and note interpretation caveats.

v3 change (Phase 2b S2): the host is no longer computed here. It is read from the verified strand- and
transcript-aware host table results/phase2/p45_host_v3/site_host_v3.tsv (rules R1-R6 in
scripts/45_host_v3_01_annotate.py: GENCODE v26 transcripts on the EDITED strand, readthrough excluded, basic
preferred, protein_coding > lncRNA > other; true nearest gene when no gene record spans the site). The v2 rule
(first spanning gene of either strand, protein_coding preferred; nearest gene from the i-1..i+1 neighbours) is kept
only as traceability columns gene_v2 / gene_type_v2 / dist_to_gene_v2 (archived script: scripts/_archive_v2/).
  gene        = S2 label (interpretation J2 + amendment A1, scripts/48_rederive_hostlabel.py, via the all-sites table): host symbol, or
                'intergenic (nearest gene: X)', or 'no edited-strand host (overlapping: X;Y)' (amendment A1: all gene
                records spanning the site, either strand, readthrough included)
  gene_id     = versionless GENCODE v26 host gene_id ('NA' when there is no host) -- THE gene identity
  gene_unit   = aggregation unit (J3/A1): host gene_id | intergenic:<nearest id> | unannotated:<'+'-joined ids of all spanning records>
  host_status = host | intergenic | none on edited strand
  gene_type   = host gene_type ('NA' when no host); dist_to_gene = 0 (host), true nearest distance (intergenic), NA (none)
The site -> host join is on the exact editing_site and is asserted one-to-one and complete.
Recoding flag: the Gabay site table, read from the CN1 project copy (the original path ../Deep_Dive/gonogo_data/
no longer exists); the S2 diff asserts the flags equal the archived v2 output at all 1,763 rows.
"""
import pandas as pd, numpy as np, os, warnings
warnings.simplefilter("ignore")
ROOT=os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),".."))
OUT=os.path.join(ROOT,"results")
HOSTV3=os.path.join(OUT,"phase2","p45_host_v3","site_host_v3.tsv")
HOSTALL=os.path.join(OUT,"phase2","p48_rederive","site_host_v3_allsites.tsv")   # same rules, all tested sites; carries the S2 label/unit
GABAY=os.path.join(ROOT,"..","CN1_RecodeStruct-PTM","data","staged","site_table.csv")

# ---- host v3 per site (exact editing_site key): host fields from p45; S2 label/unit (J2/J3, scripts/48_rederive_hostlabel.py)
# from the all-sites table, whose host columns must equal p45 at every MR-hit site (asserted here, not assumed)
hv=pd.read_csv(HOSTV3,sep="\t",dtype=str,keep_default_na=False)
assert hv["editing_site"].is_unique, "host v3 table has duplicate sites"
ha=pd.read_csv(HOSTALL,sep="\t",dtype=str,keep_default_na=False)
CHK=["edited_strand","host_status_v3","host_v3","host_v3_gene_id","host_support","site_location_detail","nearest_gene_id","opposite_strand_gene_ids"]
n=len(hv); hv=hv.merge(ha[["editing_site","gene_label_S2","gene_unit"]+CHK].rename(columns={c:c+"_all" for c in CHK}),on="editing_site",how="left",validate="one_to_one")
assert len(hv)==n and hv["gene_unit"].ne("").all() and hv["gene_unit"].notna().all(), "MR-hit site missing from the all-sites table"
for c in CHK: assert (hv[c]==hv[c+"_all"]).all(), f"all-sites table disagrees with p45 on {c}"
hv["gene"]=hv["gene_label_S2"]
hv["host_status"]=hv["host_status_v3"].replace({"not assessed (non-A/T)":"not assessed"})
hv["gene_id"]=np.where(hv["host_status"]=="host",hv["host_v3_gene_id_versionless"],"NA")
hv["gene_type"]=np.where(hv["host_status"]=="host",hv["host_v3_type"],"NA")
hv["dist_to_gene"]=np.where(hv["host_status"]=="host","0",np.where(hv["host_status"]=="intergenic",hv["nearest_gene_dist"],"NA"))
site=hv[["editing_site","gene","gene_type","dist_to_gene","gene_id","gene_unit","host_status","host_support","site_location_detail",
         "edited_strand","nearest_gene","nearest_gene_id","nearest_gene_dist","host_v2","host_v2_type","host_v2_dist","change_reason"]].rename(
    columns={"host_v2":"gene_v2","host_v2_type":"gene_type_v2","host_v2_dist":"dist_to_gene_v2","change_reason":"host_change_reason_v2_to_v3"})

hits=pd.read_csv(os.path.join(OUT,"mr_screen_hits.tsv"),sep="\t")
sp=hits["editing_site"].str.split("_",expand=True)
hits["site_chr"]=sp[0]; hits["site_pos"]=pd.to_numeric(sp[1],errors="coerce")
n0=len(hits)
hits=hits.merge(site,on="editing_site",how="left",validate="many_to_one",indicator=True)
assert len(hits)==n0 and (hits["_merge"]=="both").all(), f"MR-hit sites without a host-v3 row: {(hits['_merge']!='both').sum()}"
assert set(site["editing_site"])==set(hits["editing_site"]), "host-v3 table and MR hits cover different sites"
hits=hits.drop(columns="_merge")
hits["dist_to_gene"]=pd.to_numeric(hits["dist_to_gene"],errors="coerce").astype("Int64")   # integer bp, empty when no host (v2 wrote ints)

# recoding flag
gab=pd.read_csv(GABAY); gab["site"]=gab["chrom"]+"_"+gab["pos"].astype(str)
recode=set(gab.loc[gab["syn"].astype(str).str.contains("nonsyn|stop",case=False,na=False),"site"])
hits["recoding"]=hits["editing_site"].isin(recode)

COLS=["outcome","editing_site","tissue","rsid","ref","alt","maf","slope","slope_se","F","obeta_al","ose","op","mr_beta","mr_se","mr_p",
      "fdr","bonf_sig","palin","site_chr","site_pos","gene","gene_type","dist_to_gene","recoding",
      "gene_id","gene_unit","host_status","host_support","site_location_detail","edited_strand","nearest_gene","nearest_gene_id",
      "nearest_gene_dist","gene_v2","gene_type_v2","dist_to_gene_v2","host_change_reason_v2_to_v3"]
hits[COLS].to_csv(os.path.join(OUT,"mr_screen_hits_annotated.tsv"),sep="\t",index=False)

# per-outcome gene summary (collapse to gene_unit x outcome, keep best p); one label per unit asserted
assert (hits.groupby("gene_unit")["gene"].nunique()==1).all(), "a gene_unit carries two labels"
g=(hits.sort_values("mr_p").groupby(["outcome","gene_unit"])
      .agg(gene=("gene","first"),best_p=("mr_p","min"),n_sites=("editing_site","nunique"),
           n_loci=("rsid","nunique"),any_recoding=("recoding","max"),
           gene_type=("gene_type","first"),gene_id=("gene_id","first"),host_status=("host_status","first")).reset_index()
      .sort_values(["outcome","best_p"]))
g[["outcome","gene","best_p","n_sites","n_loci","any_recoding","gene_type","gene_id","gene_unit","host_status"]].to_csv(
    os.path.join(OUT,"mr_screen_gene_summary.tsv"),sep="\t",index=False)

print("\n=== FDR hits: unique gene units per outcome (host genes / all units) ===")
print(hits.groupby("outcome").apply(lambda d: f"{d.loc[d.host_status=='host','gene_unit'].nunique()} / {d['gene_unit'].nunique()}").to_string())
print(f"\nhost_status of the {hits['editing_site'].nunique()} hit sites: {hits.drop_duplicates('editing_site')['host_status'].value_counts().to_dict()}")
print(f"recoding hits: {hits['recoding'].sum()} rows across {hits.loc[hits['recoding'],'gene_unit'].nunique()} units: "
      f"{sorted(hits.loc[hits['recoding'],'gene'].unique())}")
print("\n=== top 5 units per outcome (by best MR p) ===")
for o in ["eGFR","CKD","HF","AF","Stroke","NAFLD"]:
    sub=g[g["outcome"]==o].head(6)
    print(f"\n[{o}]")
    for _,r in sub.iterrows():
        print(f"   {r['gene']:14} best_p={r['best_p']:.1e}  sites={r['n_sites']} loci={r['n_loci']} {'RECODING' if r['any_recoding'] else ''} ({r['gene_type']})")
print("\nWROTE mr_screen_hits_annotated.tsv + mr_screen_gene_summary.tsv")
