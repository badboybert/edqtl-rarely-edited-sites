#!/usr/bin/env python
"""P2.6 step 6: harmonise every regional association track to one GRCh38 variant key.

Key = GTEx v8 variant_id (chr16_<pos>_<ref>_<alt>_b38), from the GTEx WGS lookup table (gtex_lookup_region.tsv.gz).
  edQTL allpairs (variant_id column holds rsIDs): position = site + tss_distance (convention checked against the
      official .edsite lead); joined on (rsID, GRCh38 position) -> exactly one GTEx variant required.
  eQTL Catalogue (variant = chr16_<pos>_<ref>_<alt>, GRCh38): exact string join to the GTEx variant_id.
  GWAS (eGFR CKDGen, BUN Wuttke; GRCh37 per build_check_summary.tsv): joined on rsID, then REQUIRED
      (i) GWAS Pos_b37 == GTEx lookup variant_id_b37 position (per-SNP build check) and
      (ii) {Allele1, Allele2} == {ref, alt}; effect re-signed to the GTEx alt allele.
      Palindromic SNPs (A/T, C/G) with alt-allele frequency in [0.40, 0.60] are dropped (strand unresolvable).
One-to-one is asserted after every join (no variant_id twice within a trait; no input row mapped twice).
All effects are per GTEx ALT allele.

Outputs (results/phase2/p26_dnase1/):
  harmonised_tracks_1Mb.tsv.gz  all traits, site +/- 1 Mb (coloc input)
  regional_tracks.tsv.gz        same, site +/- 250 kb (regional-track source data). Fix round 1: ALSO carries two
                                OFFICIAL GTEx v8 tracks that are NOT coloc inputs (trait = edQTL_official_signif: the
                                site's signif_variant_site_pairs rows in every tissue; trait = eQTL_official_signif:
                                GTEx v8 signif_variant_gene_pairs for TRAP1/DNASE1 in adipose subcutaneous).
  eqtl_eqtlcat_vs_official.tsv  (fix round 1) eQTL Catalogue QTD000116 vs official GTEx v8 adipose signif pairs for
                                TRAP1/DNASE1, exact variant_id join: z, slope and SE ratios (scale-sensitivity input).
  harmonisation_report.tsv      per trait: rows in, mapped, dropped by reason, rows out, one-to-one assertion
  edqtl_allpairs_vs_official.tsv  allpairs vs official signif pairs for the site (exact variant join)
Run: python -I scripts/42_p26_dnase1_06_harmonise.py
"""
import os
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
O = os.path.join(ROOT, "results", "phase2", "p26_dnase1")
SITE_ID, SITE = "chr16_3678761", 3678761
W1M, W250 = 1_000_000, 250_000
GENES = {"ENSG00000126602": "TRAP1", "ENSG00000213918": "DNASE1"}
EQTLCAT = {"QTD000116": "Adipose-Subcutaneous", "QTD000261": "Kidney-Cortex"}
rep = []


def one_to_one(df, key, label):
    dup = int(df.duplicated(key).sum())
    assert dup == 0, f"{label}: {dup} duplicated {key}"
    return f"PASS (0 duplicated {key})"


# integrity gate: every download used here must have passed size + checksum + gzip checks (script 01b)
integ = pd.read_csv(os.path.join(O, "download_integrity_v2.tsv"), sep="\t", dtype=str).set_index("name")
for nm in ("gtex_v8_lookup_table_SHARED_verify_only", "eqtlcat_QTD000116_tbi", "eqtlcat_QTD000261_tbi",
           "eqtlcat_dataset_metadata_r7"):
    r = integ.loc[nm]
    assert r["bytes_match"] == "PASS" and r["checksum_match"] in ("PASS", "not published") and \
        r["gzip_test"] in ("PASS", "not gzip"), f"integrity gate failed for {nm}: {r.to_dict()}"
assert integ.loc["eqtlcat_QTD000261_LOCAL_identity", "bytes_match"] == "PASS"
lk = pd.read_csv(os.path.join(O, "gtex_lookup_region.tsv.gz"), sep="\t", dtype=str)
lk["pos38"] = lk["variant_pos"].astype(int)
lk["pos37"] = pd.to_numeric(lk["variant_id_b37"].str.split("_").str[1], errors="coerce")
lk["chr37"] = lk["variant_id_b37"].str.split("_").str[0]
one_to_one(lk, "variant_id", "lookup")

# ---------------- edQTL allpairs ----------------
eds = pd.read_csv(os.path.join(O, "edsite_rows.tsv"), sep="\t")
# tss_distance convention: official lead variant_pos - site == tss_distance (checked on every tissue row)
conv = (eds["variant_pos"] - SITE == eds["tss_distance"]).all()
assert conv, "tss_distance convention not variant_pos - site"
sig = pd.read_csv(os.path.join(O, "signif_pairs.tsv"), sep="\t")
tracks, cmp_rows = [], []
for f in sorted(os.listdir(os.path.join(O, "edqtl_allpairs"))):
    if not f.endswith(".tsv"):
        continue
    t = f[:-4]
    a = pd.read_csv(os.path.join(O, "edqtl_allpairs", f), sep="\t")
    nin = len(a)
    e = eds[eds["tissue"] == t]
    num_var = int(e["num_var"].iloc[0]) if len(e) else None
    if nin == 0:
        rep.append(dict(trait=f"edQTL {SITE_ID}", tissue=t, rows_in=0, edsite_num_var=num_var,
                        completeness="site absent from this tissue's allpairs" + ("" if num_var is None else " BUT in .edsite (!)"),
                        mapped=0, rows_out=0, one_to_one="n/a"))
        continue
    assert (a["gene_id"] == SITE_ID).all()
    a["pos38"] = SITE + a["tss_distance"]
    isrs = a["variant_id"].astype(str).str.startswith("rs")
    m = a.merge(lk[["variant_id", "rs_id_dbSNP151_GRCh38p7", "pos38", "ref", "alt"]].rename(
        columns={"variant_id": "vid", "rs_id_dbSNP151_GRCh38p7": "variant_id"}), on=["variant_id", "pos38"], how="left")
    # rows not rs-coded: direct id
    nrs = ~m["variant_id"].astype(str).str.startswith("rs")
    m.loc[nrs, "vid"] = m.loc[nrs, "variant_id"]
    per_row = m.groupby(["variant_id", "pos38"]).size()
    multi = per_row[per_row > 1]
    n_amb = int(len(multi))
    m = m[~m.set_index(["variant_id", "pos38"]).index.isin(multi.index)]
    n_unm = int(m["vid"].isna().sum())
    m = m[m["vid"].notna()]
    # input-row duplicates (same rsID+pos listed twice in allpairs) are dropped as ambiguous too
    dupin = m.duplicated(["vid"], keep=False)
    n_dupin = int(dupin.sum()); m = m[~dupin]
    o2o = one_to_one(m, "vid", f"edQTL {t}")
    complete = "rows == .edsite num_var" if num_var == nin else f"rows {nin} != .edsite num_var {num_var}"
    tr = pd.DataFrame(dict(trait="edQTL", feature=SITE_ID, tissue=t, dataset="GTEx v8 edQTL nominal allpairs",
                           variant_id=m["vid"], rsid=m["variant_id"].where(m["variant_id"].str.startswith("rs")),
                           pos38=m["pos38"], beta=m["slope"], se=m["slope_se"], p=m["pval_nominal"], maf=m["maf"],
                           N=np.nan))
    tracks.append(tr)
    rep.append(dict(trait=f"edQTL {SITE_ID}", tissue=t, rows_in=nin, edsite_num_var=num_var, completeness=complete,
                    unmapped_to_lookup=n_unm, ambiguous_multi_variant=n_amb, duplicated_input_rows=n_dupin,
                    mapped=len(m), rows_out=len(m), one_to_one=o2o))
    # allpairs vs official significant pairs (exact variant_id join)
    s = sig[sig["tissue"] == t][["variant_id", "pval_nominal", "slope", "slope_se"]]
    j = s.merge(tr[["variant_id", "p", "beta", "se"]], on="variant_id", how="left")
    for _, r in j.iterrows():
        cmp_rows.append(dict(tissue=t, variant_id=r["variant_id"], official_p=r["pval_nominal"], official_slope=r["slope"],
                             official_se=r["slope_se"], allpairs_p=r["p"], allpairs_slope=r["beta"], allpairs_se=r["se"],
                             z_ratio_allpairs_over_official=(r["beta"] / r["se"]) / (r["slope"] / r["slope_se"])
                             if pd.notna(r["beta"]) else np.nan))
pd.DataFrame(cmp_rows).to_csv(os.path.join(O, "edqtl_allpairs_vs_official.tsv"), sep="\t", index=False)

# ---------------- eQTL Catalogue ----------------
for q, t in EQTLCAT.items():
    d = pd.read_csv(os.path.join(O, f"eqtlcat_{q}_region.tsv.gz"), sep="\t", dtype={"chromosome": str})
    for g, gname in GENES.items():
        x = d[d["molecular_trait_id"] == g].copy()
        nin = len(x)
        if nin == 0:
            rep.append(dict(trait=f"eQTL {gname}", tissue=t, rows_in=0, mapped=0, rows_out=0, one_to_one="n/a",
                            completeness=f"{q}: no rows for {g} in region"))
            continue
        x["variant_id"] = x["variant"] + "_b38"
        # eQTL Catalogue repeats a variant once per rsID annotation; identical statistics -> collapse to one row,
        # differing statistics -> ambiguous, drop the variant
        stats = ["beta", "se", "pvalue", "maf", "ma_samples", "an"]
        n_dupin = int(x.duplicated("variant_id", keep=False).sum())
        nun = x.groupby("variant_id")[stats].nunique()
        conflict = set(nun.index[(nun > 1).any(axis=1)])
        x = x[~x["variant_id"].isin(conflict)].drop_duplicates("variant_id")
        n_dupin = f"{n_dupin} rows (multi-rsID copies; identical stats collapsed; {len(conflict)} conflicting variants dropped)"
        j = x.merge(lk[["variant_id", "ref", "alt", "pos38", "rs_id_dbSNP151_GRCh38p7"]], on="variant_id", how="left",
                    suffixes=("", "_lk"))
        n_unm = int(j["pos38"].isna().sum())
        j = j[j["pos38"].notna()]
        assert (j["ref"] == j["ref_lk"]).all() and (j["alt"] == j["alt_lk"]).all() and (j["position"] == j["pos38"]).all()
        o2o = one_to_one(j, "variant_id", f"eQTL {gname} {q}")
        N = float(np.median(j["an"])) / 2
        tracks.append(pd.DataFrame(dict(trait="eQTL", feature=gname, tissue=t, dataset=f"eQTL Catalogue {q} (GTEx ge)",
                                        variant_id=j["variant_id"], rsid=j["rs_id_dbSNP151_GRCh38p7"], pos38=j["pos38"].astype(int),
                                        beta=j["beta"], se=j["se"], p=j["pvalue"], maf=j["maf"], N=N)))
        rep.append(dict(trait=f"eQTL {gname}", tissue=t, rows_in=nin, completeness=f"{q}; median_tpm={x['median_tpm'].iloc[0]}; N=an/2={N}",
                        unmapped_to_lookup=n_unm, duplicated_input_rows=n_dupin, mapped=len(j), rows_out=len(j), one_to_one=o2o))

# ---------------- GWAS ----------------
bsum = pd.read_csv(os.path.join(O, "build_check_summary.tsv"), sep="\t").set_index("file_column")
gsum = pd.read_csv(os.path.join(O, "gwas_file_summary.tsv"), sep="\t").set_index("trait")
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
for t in ("eGFR", "BUN"):
    assert bsum.loc[f"{t}_pos", "build"] == "GRCh37", f"{t} build not GRCh37"
    g = pd.read_csv(os.path.join(O, f"gwas_{t}_region_raw.tsv.gz"), sep=r"\s+", dtype={"RSID": str})
    nin = len(g)
    g = g[g["RSID"].str.startswith("rs", na=False)]
    n_nors = nin - len(g)
    n_dupin = int(g.duplicated("RSID", keep=False).sum()); g = g[~g.duplicated("RSID", keep=False)]
    j = g.merge(lk[["variant_id", "rs_id_dbSNP151_GRCh38p7", "pos38", "pos37", "chr37", "ref", "alt"]],
                left_on="RSID", right_on="rs_id_dbSNP151_GRCh38p7", how="inner")
    n_notlk = len(g) - j["RSID"].nunique()
    j = j[j["chr37"] == "16"]
    bmis = j["pos37"] != j["Pos_b37"]
    n_bmis_rows = int(bmis.sum()); j = j[~bmis]
    a1, a2 = j["Allele1"].str.upper(), j["Allele2"].str.upper()
    same = (a1 == j["alt"]) & (a2 == j["ref"])
    flip = (a1 == j["ref"]) & (a2 == j["alt"])
    j = j.assign(_same=same, _flip=flip)
    n_amis_rows = int((~(same | flip)).sum())
    j = j[same | flip].copy()
    j["beta_alt"] = np.where(j["_same"], j["Effect"], -j["Effect"])
    j["eaf_alt"] = np.where(j["_same"], j["Freq1"], 1 - j["Freq1"])
    pal = j.apply(lambda r: COMP.get(r["ref"]) == r["alt"], axis=1)
    amb = pal & j["eaf_alt"].between(0.40, 0.60)
    n_pal = int(amb.sum()); j = j[~amb]
    # an rsID matching >1 GTEx variant after the position+allele checks is ambiguous -> drop
    mult = j.duplicated("RSID", keep=False); n_mult = int(mult.sum()); j = j[~mult]
    o2o = one_to_one(j, "variant_id", f"GWAS {t}") + "; " + one_to_one(j, "RSID", f"GWAS {t}")
    N = int(gsum.loc[t, "max_n_total_sum_genomewide"])
    tracks.append(pd.DataFrame(dict(trait="GWAS", feature=t, tissue="(GWAS)", dataset=f"{t} {'CKDGen GCST008059' if t=='eGFR' else 'Wuttke 2019 EA'} (GRCh37 file, mapped to GRCh38)",
                                    variant_id=j["variant_id"], rsid=j["RSID"], pos38=j["pos38"], beta=j["beta_alt"],
                                    se=j["StdErr"], p=j["P-value"], maf=np.minimum(j["eaf_alt"], 1 - j["eaf_alt"]),
                                    N=N, eaf_alt=j["eaf_alt"], n_snp=j["n_total_sum"])))
    rep.append(dict(trait=f"GWAS {t}", tissue="(GWAS)", rows_in=nin, completeness=f"N=max n_total_sum genome-wide={N}",
                    non_rs_rows=n_nors, duplicated_input_rows=n_dupin, rsid_not_in_gtex_lookup=n_notlk,
                    build_pos37_mismatch_rows=n_bmis_rows, allele_mismatch_rows=n_amis_rows,
                    palindromic_dropped=n_pal, ambiguous_multi_variant=n_mult, mapped=len(j), rows_out=len(j), one_to_one=o2o))

T = pd.concat(tracks, ignore_index=True)
T["dist_to_site"] = T["pos38"] - SITE
T["log10p"] = -np.log10(T["p"].astype(float).clip(lower=1e-300))
T = T[T["dist_to_site"].abs() <= W1M]
one_to_one(T, ["trait", "feature", "tissue", "variant_id"], "all tracks")
T.to_csv(os.path.join(O, "harmonised_tracks_1Mb.tsv.gz"), sep="\t", index=False)

# ---------------- fix round 1: official GTEx tracks (regional source data only; NOT coloc inputs) ----------------
lk_ = lk.set_index("variant_id")
off = []
sg = sig.copy()                                   # official edQTL signif pairs for the site, every tissue
assert (sg["gene_id"] == SITE_ID).all()
for t, g in sg.groupby("tissue"):
    one_to_one(g, "variant_id", f"official edQTL signif {t}")
    assert g["variant_id"].isin(lk_.index).all(), f"official edQTL variant missing from lookup ({t})"
    off.append(pd.DataFrame(dict(trait="edQTL_official_signif", feature=SITE_ID, tissue=t,
                                 dataset="GTEx v8 edQTL signif_variant_site_pairs (official; not a coloc input)",
                                 variant_id=g["variant_id"], rsid=g["variant_id"].map(lk_["rs_id_dbSNP151_GRCh38p7"]),
                                 pos38=g["variant_id"].map(lk_["pos38"]).astype(int), beta=g["slope"], se=g["slope_se"],
                                 p=g["pval_nominal"], maf=g["maf"], N=np.nan)))
ge = pd.read_csv(os.path.join(ROOT, "data", "eqtl_sqtl", "GTEx_Analysis_v8_eQTL", "Adipose_Subcutaneous.v8.signif_variant_gene_pairs.txt.gz"),
                 sep="\t", usecols=["variant_id", "gene_id", "pval_nominal", "slope", "slope_se", "maf"])
ge["ensg"] = ge["gene_id"].str.split(".").str[0]
ge = ge[ge["ensg"].isin(GENES)]
cmpq = []
for g_id, gname in GENES.items():
    g = ge[ge["ensg"] == g_id]
    one_to_one(g, "variant_id", f"official eQTL signif {gname}")
    if len(g):
        assert g["variant_id"].isin(lk_.index).all()
        off.append(pd.DataFrame(dict(trait="eQTL_official_signif", feature=gname, tissue="Adipose-Subcutaneous",
                                     dataset="GTEx v8 signif_variant_gene_pairs (official; not a coloc input)",
                                     variant_id=g["variant_id"], rsid=g["variant_id"].map(lk_["rs_id_dbSNP151_GRCh38p7"]),
                                     pos38=g["variant_id"].map(lk_["pos38"]).astype(int), beta=g["slope"], se=g["slope_se"],
                                     p=g["pval_nominal"], maf=g["maf"], N=np.nan)))
    ec = T[(T["trait"] == "eQTL") & (T["feature"] == gname) & (T["tissue"] == "Adipose-Subcutaneous")]
    j = g.merge(ec[["variant_id", "beta", "se", "p"]], on="variant_id", how="left")
    for _, r in j.iterrows():
        cmpq.append(dict(gene=gname, variant_id=r["variant_id"], official_p=r["pval_nominal"], official_slope=r["slope"],
                         official_se=r["slope_se"], eqtlcat_p=r["p"], eqtlcat_beta=r["beta"], eqtlcat_se=r["se"],
                         z_ratio_eqtlcat_over_official=(r["beta"] / r["se"]) / (r["slope"] / r["slope_se"]) if pd.notna(r["beta"]) else np.nan))
    rep.append(dict(trait=f"official GTEx v8 eQTL signif {gname}", tissue="Adipose-Subcutaneous", rows_in=len(g),
                    completeness="official signif_variant_gene_pairs (regional track only; scale comparison)",
                    mapped=int(j["beta"].notna().sum()), rows_out=len(g), one_to_one="PASS (0 duplicated variant_id)"))
pd.DataFrame(cmpq, columns=["gene", "variant_id", "official_p", "official_slope", "official_se", "eqtlcat_p", "eqtlcat_beta",
                            "eqtlcat_se", "z_ratio_eqtlcat_over_official"]).to_csv(
    os.path.join(O, "eqtl_eqtlcat_vs_official.tsv"), sep="\t", index=False)
OFF = pd.concat(off, ignore_index=True)
OFF["dist_to_site"] = OFF["pos38"] - SITE
OFF["log10p"] = -np.log10(OFF["p"].astype(float).clip(lower=1e-300))
RT = pd.concat([T[T["dist_to_site"].abs() <= W250], OFF[OFF["dist_to_site"].abs() <= W250]], ignore_index=True)
one_to_one(RT, ["trait", "feature", "tissue", "variant_id"], "regional tracks incl. official")
RT.to_csv(os.path.join(O, "regional_tracks.tsv.gz"), sep="\t", index=False)
R = pd.DataFrame(rep)
R.to_csv(os.path.join(O, "harmonisation_report.tsv"), sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
print(R.to_string(index=False))
print(T.groupby(["trait", "feature", "tissue"]).agg(n=("variant_id", "size"), minp=("p", "min")).to_string())
