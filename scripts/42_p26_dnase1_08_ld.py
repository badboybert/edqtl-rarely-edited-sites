#!/usr/bin/env python
"""P2.6 step 8: LD (r^2, 1000G Phase3 EUR, plink 1.9) between every regional variant and each trait's lead.

Panel .bim is GRCh37 (build_check_summary.tsv). Panel variants are mapped to the GTEx GRCh38 variant_id by
rsID AND GRCh37 position (== GTEx lookup variant_id_b37 position) AND alleles ({A1,A2} == {ref,alt});
one-to-one asserted. Leads = min-P variant per trait within +/-250 kb in harmonised_tracks_1Mb.tsv.gz
(ties broken by variant_id order; tie counts reported).
Outputs: results/phase2/p26_dnase1/ld_leads.tsv (lead per trait + pairwise r2 among leads),
         results/phase2/p26_dnase1/ld_region.tsv.gz (variant_id x lead r2)
Run: python -I scripts/42_p26_dnase1_08_ld.py
"""
import os, shutil, subprocess
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
O = os.path.join(ROOT, "results", "phase2", "p26_dnase1"); W = os.path.join(O, "ld_work"); os.makedirs(W, exist_ok=True)
PLINK = (__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/paper 6/analysis/tools/plink19/plink.exe")
BF = (__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/lhcmr_eas_refs/1000G_EUR_Phase3_plink/1000G.EUR.QC.16")
SITE = 3678761

T = pd.read_csv(os.path.join(O, "harmonised_tracks_1Mb.tsv.gz"), sep="\t")
T["tid"] = T["trait"] + ":" + T["feature"] + ":" + T["tissue"]
lk = pd.read_csv(os.path.join(O, "gtex_lookup_region.tsv.gz"), sep="\t", dtype=str)
lk["pos37"] = pd.to_numeric(lk["variant_id_b37"].str.split("_").str[1], errors="coerce")
bim = pd.read_csv(BF + ".bim", sep=r"\s+", header=None, names=["chr", "rsid", "cm", "pos37", "a1", "a2"])
bim = bim[(bim["pos37"] > SITE + 50001 - 1_100_000) & (bim["pos37"] < SITE + 50001 + 1_100_000)]
m = bim.merge(lk[["variant_id", "rs_id_dbSNP151_GRCh38p7", "pos37", "ref", "alt"]],
              left_on=["rsid", "pos37"], right_on=["rs_id_dbSNP151_GRCh38p7", "pos37"], how="inner")
ok = ((m["a1"] == m["ref"]) & (m["a2"] == m["alt"])) | ((m["a1"] == m["alt"]) & (m["a2"] == m["ref"]))
m = m[ok]
m = m[~m.duplicated("variant_id", keep=False) & ~m.duplicated("rsid", keep=False)]
assert not m.duplicated("variant_id").any() and not m.duplicated("rsid").any()
print(f"panel variants in window={len(bim)}; mapped one-to-one to GTEx b38 ids={len(m)}")
P = T[T["dist_to_site"].abs() <= 250_000].copy()
leads = []
for tid, g in P.groupby("tid"):
    g = g.sort_values(["p", "variant_id"])
    leads.append(dict(tid=tid, lead_variant=g["variant_id"].iloc[0], lead_rsid=g["rsid"].iloc[0], lead_p=g["p"].iloc[0],
                      lead_ties=int((g["p"] == g["p"].iloc[0]).sum()),
                      lead_in_panel=g["variant_id"].iloc[0] in set(m["variant_id"])))
L = pd.DataFrame(leads)
snps = sorted(set(m.loc[m["variant_id"].isin(L["lead_variant"]), "rsid"]))
open(os.path.join(W, "leads.txt"), "w").write("\n".join(snps) + "\n")
open(os.path.join(W, "extract.txt"), "w").write("\n".join(m["rsid"]) + "\n")
cmd = [PLINK, "--bfile", BF, "--extract", os.path.join(W, "extract.txt"), "--r2", "--ld-snp-list",
       os.path.join(W, "leads.txt"), "--ld-window-kb", "2300", "--ld-window", "999999", "--ld-window-r2", "0",
       "--out", os.path.join(W, "ld")]
r = subprocess.run(cmd, capture_output=True, text=True)
assert r.returncode == 0, r.stdout + r.stderr
ld = pd.read_csv(os.path.join(W, "ld.ld"), sep=r"\s+")
r2l = ld[["SNP_A", "SNP_B", "R2"]]
# self rows are included by plink with r2=1
id_of = dict(zip(m["rsid"], m["variant_id"]))
r2l = r2l.assign(lead_variant=r2l["SNP_A"].map(id_of), variant_id=r2l["SNP_B"].map(id_of))
r2l[["lead_variant", "SNP_A", "variant_id", "SNP_B", "R2"]].to_csv(os.path.join(O, "ld_region.tsv.gz"), sep="\t", index=False)
# pairwise among leads
for i, row in L.iterrows():
    for j, row2 in L.iterrows():
        x = r2l[(r2l["lead_variant"] == row["lead_variant"]) & (r2l["variant_id"] == row2["lead_variant"])]
        L.loc[i, f"r2_with[{row2['tid']}]"] = x["R2"].iloc[0] if len(x) else (1.0 if row["lead_variant"] == row2["lead_variant"] else None)
L.to_csv(os.path.join(O, "ld_leads.tsv"), sep="\t", index=False)
pd.set_option("display.width", 250)
print(L[["tid", "lead_rsid", "lead_variant", "lead_p", "lead_ties", "lead_in_panel"]].to_string(index=False))
