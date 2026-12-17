#!/usr/bin/env python
"""P2.6 step 10: key-variant table and summary distributions used in FINDINGS.md (every number is written here).

key_variants.tsv : for rs4786429 (chr16_3678516_C_T_b38), rs1635404 (chr16_3697041_G_T_b38),
                   rs7203664 (chr16_3678707_T_C_b38) - alt-allele beta, se, P in every harmonised trait, plus the
                   OFFICIAL GTEx edQTL (signif pairs) and OFFICIAL GTEx v8 eQTL signif pairs (TRAP1/DNASE1, adipose),
                   all joined on the exact GRCh38 variant_id.
summary_stats.tsv: n/min/median/max of z_allpairs/z_official (per tissue); geometry flags; leads.
                   Fix round 1: + eQTL Catalogue/official TRAP1 z ratio; per-tissue strand census (adipose, artery);
                   DNASE1/TRAP1 eQTL minimum P per window; official GTEx v8 adipose signif-pair counts; gene-level
                   transcript counts spanning the site per annotation source; registry records for the site.
Run: python -I scripts/42_p26_dnase1_10_summary.py
"""
import os
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
O = os.path.join(ROOT, "results", "phase2", "p26_dnase1")
KEY = {"chr16_3678516_C_T_b38": "rs4786429", "chr16_3697041_G_T_b38": "rs1635404", "chr16_3678707_T_C_b38": "rs7203664"}
T = pd.read_csv(os.path.join(O, "harmonised_tracks_1Mb.tsv.gz"), sep="\t")
rows = []
for v, rs in KEY.items():
    x = T[T["variant_id"] == v]
    for _, r in x.iterrows():
        rows.append(dict(variant_id=v, rsid=rs, source=f"{r['trait']}:{r['feature']}:{r['tissue']}", dataset=r["dataset"],
                         beta_alt=r["beta"], se=r["se"], z=r["beta"] / r["se"], p=r["p"]))
sig = pd.read_csv(os.path.join(O, "signif_pairs.tsv"), sep="\t")
for _, r in sig[sig["variant_id"].isin(KEY)].iterrows():
    rows.append(dict(variant_id=r["variant_id"], rsid=KEY[r["variant_id"]], source=f"edQTL OFFICIAL signif pair:{r['tissue']}",
                     dataset="GTEx v8 edQTL signif_variant_site_pairs", beta_alt=r["slope"], se=r["slope_se"],
                     z=r["slope"] / r["slope_se"], p=r["pval_nominal"]))
GT = {"ENSG00000126602": "TRAP1", "ENSG00000213918": "DNASE1"}
for tis in ("Adipose_Subcutaneous",):
    e = pd.read_csv(os.path.join(ROOT, "data", "eqtl_sqtl", "GTEx_Analysis_v8_eQTL", f"{tis}.v8.signif_variant_gene_pairs.txt.gz"),
                    sep="\t", usecols=["variant_id", "gene_id", "pval_nominal", "slope", "slope_se"])
    e["ensg"] = e["gene_id"].str.split(".").str[0]
    e = e[e["ensg"].isin(GT) & e["variant_id"].isin(KEY)]
    for _, r in e.iterrows():
        rows.append(dict(variant_id=r["variant_id"], rsid=KEY[r["variant_id"]], source=f"eQTL OFFICIAL GTEx v8 signif:{GT[r['ensg']]}:{tis}",
                         dataset="GTEx v8 signif_variant_gene_pairs", beta_alt=r["slope"], se=r["slope_se"],
                         z=r["slope"] / r["slope_se"], p=r["pval_nominal"]))
K = pd.DataFrame(rows).sort_values(["rsid", "source"])
assert not K.duplicated(["variant_id", "source"]).any()
K.to_csv(os.path.join(O, "key_variants.tsv"), sep="\t", index=False)

S = []
c = pd.read_csv(os.path.join(O, "edqtl_allpairs_vs_official.tsv"), sep="\t")
for t, g in c.groupby("tissue"):
    v = g["z_ratio_allpairs_over_official"].dropna()
    S.append(dict(quantity=f"z_allpairs/z_official, {t}", n=len(v), n_official_pairs=len(g), min=v.min(), median=v.median(),
                  max=v.max(), note="exact variant_id join; all official pairs found in allpairs" if len(v) == len(g) else "some official pairs missing from allpairs"))
    se_ratio = (g["allpairs_se"] / g["official_se"]).dropna()
    S.append(dict(quantity=f"se_allpairs/se_official, {t}", n=len(se_ratio), min=se_ratio.min(), median=se_ratio.median(), max=se_ratio.max()))
    sl = (g["allpairs_slope"] / g["official_slope"]).dropna()
    S.append(dict(quantity=f"slope_allpairs/slope_official, {t}", n=len(sl), min=sl.min(), median=sl.median(), max=sl.max(),
                  note=f"sign agreement {int((np.sign(g['allpairs_slope']) == np.sign(g['official_slope'])).sum())}/{len(g)}"))
eds = pd.read_csv(os.path.join(O, "edsite_rows.tsv"), sep="\t")
sl = eds["slope"]
S.append(dict(quantity="official .edsite lead slope for chr16_3678761 across tissues where tested", n=len(sl), min=sl.min(),
              median=sl.median(), max=sl.max(), note=f"negative {int((sl < 0).sum())} / positive {int((sl > 0).sum())}; "
              f"lead = rs4786429 in {int((eds['variant_id'] == 'chr16_3678516_C_T_b38').sum())} tissues, rs7203664 in "
              f"{int((eds['variant_id'] == 'chr16_3678707_T_C_b38').sum())}; qval<0.05 in {int((eds['qval'] < 0.05).sum())}"))
geo = pd.read_csv(os.path.join(O, "geometry.tsv"), sep="\t")
for src, g in geo.groupby("source"):
    for gene, h in g.groupby("gene"):
        S.append(dict(quantity=f"geometry {src} {gene}", n=len(h), note=(f"transcripts overlapping +/-5kb={len(h)}; spanning site="
                      f"{int((~h['site_location'].str.startswith('outside')).sum())}; site exonic in "
                      f"{int(h['site_in_exon'].sum())}; strand {','.join(sorted(h['strand'].unique()))}")))
rp = pd.read_csv(os.path.join(O, "geometry_repeats.tsv"), sep="\t")
rp = rp[rp["source"] == "UCSC hg38 rmsk"]
for v, rs in KEY.items():
    pos = int(v.split("_")[1])
    hit = rp[(rp["start"] <= pos) & (rp["end"] >= pos)]
    S.append(dict(quantity=f"repeat containing {rs} ({v}), UCSC hg38 rmsk", n=len(hit),
                  note="; ".join(f"{r['name']}({r['strand']}) {r['start']}-{r['end']}" for _, r in hit.iterrows()) or
                  ("none within the +/-5 kb repeat table" if abs(pos - 3678761) <= 5000 else "outside +/-5 kb repeat table (not assessed)")))
# ---------------- fix round 1 additions ----------------
q = pd.read_csv(os.path.join(O, "eqtl_eqtlcat_vs_official.tsv"), sep="\t")
for gname, g in q.groupby("gene"):
    v = g["z_ratio_eqtlcat_over_official"].dropna()
    S.append(dict(quantity=f"z_eqtlcat/z_official, {gname} eQTL, Adipose-Subcutaneous", n=len(v), n_official_pairs=len(g),
                  min=v.min(), median=v.median(), max=v.max(),
                  note=f"QTD000116 vs GTEx v8 signif_variant_gene_pairs, exact variant_id; sign agreement "
                       f"{int((np.sign(g['eqtlcat_beta']) == np.sign(g['official_slope'])).sum())}/{len(g)}"))
for gname in ("TRAP1", "DNASE1"):
    S.append(dict(quantity=f"official GTEx v8 adipose signif_variant_gene_pairs rows, {gname}", n=int((q["gene"] == gname).sum()),
                  note="eqtl_eqtlcat_vs_official.tsv"))
for (tr, ft, ti), g in T[T["trait"] == "eQTL"].groupby(["trait", "feature", "tissue"]):
    for w in (250_000, 1_000_000):
        h = g[g["dist_to_site"].abs() <= w]
        S.append(dict(quantity=f"min P, {ft} eQTL {ti}, +/-{w // 1000} kb", n=len(h), min=h["p"].min(),
                      note=f"lead {h.sort_values(['p', 'variant_id'])['rsid'].iloc[0]} (harmonised_tracks_1Mb.tsv.gz)"))
sc = pd.read_csv(os.path.join(O, "strand_census_sites.tsv"), sep="\t")
for tis in ("Adipose-Subcutaneous", "Artery-Tibial", "Kidney-Cortex"):
    h = sc[sc["tissues_tested"].fillna("").str.split(",").apply(lambda xs: tis in xs)]
    win = h[(h["pos"] > 3677658) & (h["pos"] < 3679719)]
    S.append(dict(quantity=f"strand census, sites tested in {tis} (chr16:3,600,001-3,730,000)", n=len(h),
                  note=f"plus(A-ref)={int((h['edited_strand'] == '+').sum())}; minus(T-ref)={int((h['edited_strand'] == '-').sum())}; "
                       f"in target TRAP1 intron: {len(win)} (plus {int((win['edited_strand'] == '+').sum())}, minus "
                       f"{int((win['edited_strand'] == '-').sum())}) (strand_census_sites.tsv)"))
gt = pd.read_csv(os.path.join(O, "geometry_gene_transcripts.tsv"), sep="\t")
for (src, gene), g in gt.groupby(["source", "gene"]):
    S.append(dict(quantity=f"gene-level transcripts, {src}, {gene}", n=len(g),
                  note=f"spanning site={int(g['span_covers_site'].sum())} ({','.join(g.loc[g['span_covers_site'], 'transcript_id']) if gene == 'DNASE1' else 'see geometry_gene_transcripts.tsv'}); "
                       f"site exonic in {int(g['site_in_exon'].sum())}; MANE Select: {','.join(g.loc[g['mane_select'], 'transcript_id']) or 'n/a'} "
                       f"(span {', '.join(f'{a}-{b}' for a, b in zip(g.loc[g['mane_select'], 'tx_start'], g.loc[g['mane_select'], 'tx_end']))})"))
reg = pd.read_csv(os.path.join(ROOT, "registry", "coloc_records.tsv"), sep="\t")
rr = reg[reg["editing_site"] == "chr16_3678761"]
S.append(dict(quantity="registry coloc_records.tsv rows for editing_site chr16_3678761", n=len(rr),
              note="; ".join(f"{r.record_key} gene={r.gene} tier_1e5={r.tier_1e5} tier_1e6={r.tier_1e6} antisense_status={r.antisense_status}"
                             for r in rr.itertuples())))
pd.DataFrame(S).to_csv(os.path.join(O, "summary_stats.tsv"), sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 120)
print(K.to_string(index=False)); print(pd.DataFrame(S).to_string(index=False))
