# Item 6: editing + splicing + outcome shared-variant test (replaces refuted Steiger ordering).
# For each editing->splicing colocalizing locus: is the edQTL LEAD variant also a sig sQTL for
# the HOST gene, and does that same variant carry the outcome association? All three at one
# variant => editing/splicing/outcome co-localize (shared causal variant). NO causal ordering claimed.
# v3 (Phase 2b S2, 2026-10-15): loci are selected by host GENE ID (host v3 gene_id of the record's editing site,
# results/mr_screen_hits_annotated.tsv, exact editing_site join), not by the coloc gene label; the hard-coded
# symbol -> ENSG dict is asserted against GENCODE v26 (each id carries that symbol). Same 7 genes, same rows.
import gzip, glob, os, pandas as pd, numpy as np
from scipy.stats import norm
SB = "results/stageB"
# host ENSG (leafcutter phenotype_id embeds ENSG)
ENSG = {"FAM213A":"ENSG00000122378","GGCX":"ENSG00000115486","CEBPZOS":"ENSG00000218739",
        "CRLF3":"ENSG00000176390","PALMD":"ENSG00000099260","ORAI2":"ENSG00000160991",
        "TXNDC15":"ENSG00000113621"}
TISS_SQTL = {t.split(".")[0].replace("_","-"): t for t in os.listdir("data/eqtl_sqtl/GTEx_Analysis_v8_sQTL")}
_gid = {}
with gzip.open("data/gencode.v26.genes.gtf.gz","rt") as fh:
    for ln in fh:
        f = ln.split("\t")
        if len(f) > 8 and f[2] == "gene" and "_PAR_Y" not in f[8]:
            _gid[f[8].split('gene_id "')[1].split('"')[0].split(".")[0]] = f[8].split('gene_name "')[1].split('"')[0]
for g, i in ENSG.items(): assert _gid.get(i) == g, f"ENSG dict: {i} is {_gid.get(i)} in GENCODE v26, not {g}"
col = pd.read_csv(f"{SB}/coloc_stageB_results.tsv", sep="\t")
_h = pd.read_csv("results/mr_screen_hits_annotated.tsv", sep="\t", dtype=str, keep_default_na=False)[["editing_site","gene_id"]].drop_duplicates()
assert _h.editing_site.is_unique
_n = len(col); col = col.merge(_h, on="editing_site", how="left", validate="many_to_one"); assert len(col) == _n
ID2SYM = {i: g for g, i in ENSG.items()}
# best S/M coloc row per splicing gene (selected by host gene_id)
sub = col[col.gene_id.isin(ID2SYM) & col.tier.isin(["Strong","Moderate"])].sort_values("PP.H4",ascending=False)
best = sub.drop_duplicates("gene_id")
assert (best.gene == best.gene_id.map(ID2SYM)).all(), "selected record label differs from its host gene symbol"
rows=[]
for _,r in best.iterrows():
    g,es,ti,oc = r.gene, r.editing_site, r.tissue, r.outcome
    # edQTL lead (min pval) for this editing site/tissue
    ed = pd.read_csv(f"{SB}/edqtl_cis_{ti}.tsv", sep="\t")
    e = ed[ed.editing_site==es].sort_values("pval")
    if e.empty: continue
    lead_rs = e.iloc[0].rsid; lead_p_ed = e.iloc[0].pval
    # b38 variant pos of lead (from tss_distance + editing site pos)
    site_pos = int(es.split("_")[1]); lead_pos = site_pos + int(e.iloc[0].tss_distance)
    chrom = es.split("_")[0]
    lead_vid_prefix = f"{chrom}_{lead_pos}_"
    # host-gene sQTL: scan the tissue sQTL sig-pairs for the ENSG; does the edQTL lead variant appear?
    sfile = f"data/eqtl_sqtl/GTEx_Analysis_v8_sQTL/{ti.replace('-','_')}.v8.sqtl_signifpairs.txt.gz"
    sqtl_shares=False; sqtl_min_p=np.nan; sqtl_lead_vid=None
    if os.path.exists(sfile):
        best_p=1
        with gzip.open(sfile,"rt") as fh:
            next(fh)
            for line in fh:
                f=line.split("\t")
                if r.gene_id in f[1]:
                    p=float(f[6])
                    if p<best_p: best_p=p; sqtl_lead_vid=f[0]
                    if f[0].startswith(lead_vid_prefix): sqtl_shares=True
        sqtl_min_p = best_p if best_p<1 else np.nan
    # outcome assoc of the edQTL lead + regional min p
    od = pd.read_csv(f"{SB}/outcome_{oc}.tsv", sep="\t")
    orow = od[od.rsid==lead_rs]
    out_p_lead = float(2*norm.sf(abs(orow.beta.iloc[0]/orow.se.iloc[0]))) if len(orow) else np.nan
    rows.append(dict(gene=g,outcome=oc,tissue=ti,edQTL_lead=lead_rs,edQTL_p=f"{lead_p_ed:.1e}",
        coloc_PP_H4=r["PP.H4"], sQTL_min_p_host=(f"{sqtl_min_p:.1e}" if pd.notna(sqtl_min_p) else "NA"),
        sQTL_lead_vid=sqtl_lead_vid, edQTL_lead_is_host_sQTL=sqtl_shares,
        outcome_p_at_edQTL_lead=(f"{out_p_lead:.1e}" if pd.notna(out_p_lead) else "NA")))
    print(f"{g:8s} {oc:6s} {ti:22s} edLead={lead_rs} edP={lead_p_ed:.1e} PP.H4={r['PP.H4']} "
          f"hostSQTL_minP={sqtl_min_p:.1e} edLead_is_hostSQTL={sqtl_shares} out_P@lead={out_p_lead:.1e}", flush=True)
pd.DataFrame(rows).to_csv(f"{SB}/multitrait_splicing.tsv", sep="\t", index=False)
print("\nWROTE results/stageB/multitrait_splicing.tsv")
