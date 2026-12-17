#!/usr/bin/env python
"""P2.3(b) step b3 - diagnostics for interpreting the kidney-eQTL coloc (b2):
  (1) every SEED variant of each locus (variant_set.tsv is_seed) looked up in GTEx v8 kidney cortex
      (QTD000261 full summary statistics) for every gene of the locus gene set: beta per GTEx ALT, se, P
      (exact GRCh38 chr_pos_ref_alt join) -> kidney_cortex_seed_lookup.tsv
  (2) LD (r2, 1000G EUR, GRCh37 panel, plink 1.9) between each tested gene's kidney-cortex lead variant
      (within +/-1 Mb of the site, the (ii) window) and each seed of the locus -> kidney_lead_seed_ld.tsv
      Variants are passed to plink by rsID and the panel row is accepted only if its GRCh37 position and
      allele set equal the GTEx lookup b37 ID; otherwise r2 is 'not computable (not in panel)'.
Run: python -I scripts/39_p23_kidney_b3_seed_lookup_ld.py
"""
import os, subprocess
import pandas as pd

ROOT = __import__("os").environ.get("EDQTL_ROOT", ".")
OUT = f"{ROOT}/results/phase2/p23_kidney"
CI = f"{OUT}/coloc_inputs"
TMP = f"{OUT}/ld_tmp"
PLINK = (__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/paper 6/analysis/tools/plink19/plink.exe")
PANEL = (__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/lhcmr_eas_refs/1000G_EUR_Phase3_plink/1000G.EUR.QC.{c}")
SITEPOS = {"CELA2B": 15490612, "ALDOA": 30068553, "DNASE1": 3678761, "RABGEF1": 66740097}

vs = pd.read_csv(f"{OUT}/variant_set.tsv", sep="\t", dtype=str, keep_default_na=False)
seeds = vs[vs.is_seed == "True"]
gs = pd.read_csv(f"{OUT}/gene_set.tsv", sep="\t")
ke = pd.read_csv(f"{CI}/keqtl_harm.tsv", sep="\t")
lk = pd.read_csv(f"{OUT}/extract/gtex_lookup_regions.tsv", sep="\t", dtype=str, keep_default_na=False)
lk["b38"] = lk.variant_id.str.replace("_b38", "", regex=False)
lk = lk.set_index("b38")

# (1) seed lookup
rows = []
for s in seeds.itertuples():
    for g in gs[(gs.locus == s.locus) & gs.tested_in_QTD000261].itertuples():
        x = ke[(ke.molecular_trait_id == g.ensg) & (ke.b38 == s.b38)]
        assert len(x) <= 1
        rows.append(dict(locus=s.locus, seed_b38=s.b38, seed_rsid=s.rsid, seed_sources=s.seed_sources, gene=g.gene_name, ensg=g.ensg,
                         status="tested" if len(x) else "variant not tested for this gene in QTD000261",
                         beta_per_gtex_alt=x.beta.iloc[0] if len(x) else "", se=x.se.iloc[0] if len(x) else "",
                         p=x.pvalue.iloc[0] if len(x) else "", maf=x.maf.iloc[0] if len(x) else ""))
SL = pd.DataFrame(rows)
SL.to_csv(f"{OUT}/kidney_cortex_seed_lookup.tsv", sep="\t", index=False)

# (2) LD between each gene's kidney lead (within +/-1 Mb of the site) and the locus seeds
def panel_ok(b38, chrom):
    r = lk.loc[b38]
    rs, b37 = r.rs_id_dbSNP151_GRCh38p7, r.variant_id_b37
    if rs == "." or b37 == "NA": return None
    bim = BIM[chrom]
    h = bim[bim.snp == rs]
    _, pos, ref, alt, _ = b37.split("_")
    if len(h) == 1 and int(h.pos.iloc[0]) == int(pos) and {h.a1.iloc[0], h.a2.iloc[0]} == {ref, alt}: return rs
    return None

CHR = {"CELA2B": "1", "ALDOA": "16", "DNASE1": "16", "RABGEF1": "7"}
BIM = {c: pd.read_csv(PANEL.format(c=c) + ".bim", sep="\t", header=None, names=["chr", "snp", "cm", "pos", "a1", "a2"]) for c in set(CHR.values())}
out = []
for loc, site in SITEPOS.items():
    c = CHR[loc]
    lead = []
    for g in gs[(gs.locus == loc) & gs.tested_in_QTD000261].itertuples():
        x = ke[(ke.molecular_trait_id == g.ensg) & ((ke.position - site).abs() <= 1_000_000)]
        if x.empty: continue
        b = x.loc[x.pvalue.idxmin()]
        lead.append((g.gene_name, g.ensg, b.b38, b.pvalue))
    sd = seeds[seeds.locus == loc]
    ids = {v: panel_ok(v, c) for v in set([l[2] for l in lead]) | set(sd.b38)}
    snps = sorted({r for r in ids.values() if r})
    lst = f"{TMP}/{loc}_b3_snps.txt"; open(lst, "w").write("\n".join(snps) + "\n")
    res = subprocess.run([PLINK, "--bfile", PANEL.format(c=c), "--extract", lst, "--r2", "square", "--write-snplist",
                          "--out", f"{TMP}/{loc}_b3"], capture_output=True, text=True)
    assert res.returncode == 0, res.stdout + res.stderr
    order = open(f"{TMP}/{loc}_b3.snplist").read().split()
    mat = pd.read_csv(f"{TMP}/{loc}_b3.ld", sep=r"\s+", header=None).values
    R2 = {(a, b): mat[i][j] for i, a in enumerate(order) for j, b in enumerate(order)}
    for gname, ensg, lb38, lp in lead:
        for s in sd.itertuples():
            ra, rb = ids[lb38], ids[s.b38]
            r2 = R2.get((ra, rb)) if ra and rb else None
            out.append(dict(locus=loc, gene=gname, ensg=ensg, kidney_lead_b38=lb38, kidney_lead_rsid=lk.loc[lb38].rs_id_dbSNP151_GRCh38p7,
                            kidney_lead_p=lp, seed_b38=s.b38, seed_rsid=s.rsid, seed_sources=s.seed_sources,
                            r2_1000G_EUR=round(float(r2), 4) if r2 is not None else "not computable (variant not in 1000G EUR panel)"))
LD = pd.DataFrame(out)
LD.to_csv(f"{OUT}/kidney_lead_seed_ld.tsv", sep="\t", index=False)
print(SL[SL.status == "tested"].assign(p=lambda d: d.p.astype(float)).query("p < 1e-3").to_string())
print(LD[LD.kidney_lead_p < 1e-4].to_string())
