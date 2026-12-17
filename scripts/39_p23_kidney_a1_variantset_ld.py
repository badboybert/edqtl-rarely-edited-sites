#!/usr/bin/env python
"""P2.3(a) step a1 - variant set of each kidney-core locus, its r2>=0.8 1000G EUR proxies, and exact
GRCh38 / GRCh37 coordinates + alleles for every variant.

Seeds per locus (all from files, nothing typed):
  * registry/core_bridges.tsv  every role's rsid (gene = locus)
  * registry/coloc_records.tsv every record of the site: ed_lead_cis, ed_lead_merged, out_lead, top_snp_H4
  * GTEx .edsite lead variant (b38 ID) of the site in each record tissue (asserted == registry edqtl_lead_gtex)
Proxies: plink 1.9, 1000G EUR Phase3 (GRCh37 per step 00), --r2 --ld-snp-list --ld-window-r2 0.8, +/-1 Mb.
Coordinates: GTEx v8 WGS lookup table (MD5-verified, step 01 region extract): rsID -> b38 variant_id
and b37 variant_id. A seed/proxy is mapped only if (i) the rsID has exactly one lookup row in the
region, or (ii) for proxies, the panel GRCh37 position + allele set picks exactly one lookup row.
FIX ROUND 1 (verifier 'alignment' major defect): a proxy whose GRCh37 position is ABSENT from the GTEx
lookup is no longer dropped. It is kept with its 1000G panel GRCh37 coordinate + allele set (.bim) and a
GRCh37 REF base read from TWO independent sources (UCSC API hg19 and Ensembl GRCh37 REST; must agree,
must be one of the two .bim alleles), so b37 = chr_pos_REF_ALT; b38 is left empty and coord_source says
'1000G panel GRCh37 only'. The Susztak lookup (GRCh37) can then join it on position + alleles.
Reference-base responses are cached (and re-verified on every run) in
data/phase2_downloads/p23_kidney_hg19_refbase/refbase.json.
Outputs: results/phase2/p23_kidney/variant_set.tsv, ld_proxies_raw.tsv, a1_summary.json
Run: python -I scripts/39_p23_kidney_a1_variantset_ld.py
"""
import gzip, json, os, subprocess, collections, time, urllib.request
import pandas as pd

ROOT = __import__("os").environ.get("EDQTL_ROOT", ".")
OUT = f"{ROOT}/results/phase2/p23_kidney"
EX = f"{OUT}/extract"
TMP = f"{OUT}/ld_tmp"
PLINK = (__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/paper 6/analysis/tools/plink19/plink.exe")
PANEL = (__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/lhcmr_eas_refs/1000G_EUR_Phase3_plink/1000G.EUR.QC.{c}")
SITES = {"CELA2B": "chr1_15490612", "ALDOA": "chr16_30068553", "DNASE1": "chr16_3678761", "RABGEF1": "chr7_66740097"}
REFD = f"{ROOT}/data/phase2_downloads/p23_kidney_hg19_refbase"
os.makedirs(TMP, exist_ok=True); os.makedirs(REFD, exist_ok=True)
summ = {}


def _get(url, accept):
    for k in range(5):
        try:
            req = urllib.request.Request(url, headers={"Accept": accept, "User-Agent": "edQTL_CKM-p23"})
            with urllib.request.urlopen(req, timeout=60) as r:
                assert r.status == 200, r.status
                return r.read().decode()
        except Exception as e:
            if k == 4: raise
            time.sleep(2 + 3 * k)


def hg19_base(c, pos, cache):
    """GRCh37 reference base at 1-based (c, pos) from UCSC hg19 AND Ensembl GRCh37; both must agree."""
    key = f"{c}:{pos}"
    if key not in cache:
        u = json.loads(_get(f"https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chr{c};start={pos - 1};end={pos}",
                            "application/json"))["dna"].upper()
        e = _get(f"https://grch37.rest.ensembl.org/sequence/region/human/{c}:{pos}..{pos}:1", "text/plain").strip().upper()
        cache[key] = dict(ucsc_hg19=u, ensembl_grch37=e, fetched=time.strftime("%Y-%m-%d %H:%M:%S"))
        json.dump(cache, open(f"{REFD}/refbase.json", "w"), indent=1)
    x = cache[key]
    assert len(x["ucsc_hg19"]) == 1 and x["ucsc_hg19"] in "ACGT", x
    assert x["ucsc_hg19"] == x["ensembl_grch37"], ("hg19 reference readers disagree", key, x)
    return x["ucsc_hg19"]

cr = pd.read_csv(f"{ROOT}/registry/coloc_records.tsv", sep="\t")
cb = pd.read_csv(f"{ROOT}/registry/core_bridges.tsv", sep="\t")
rec = cr[cr.editing_site.isin(SITES.values())].copy()
summ["n_registry_records_core_sites"] = len(rec)
summ["registry_records"] = rec.record_key.tolist()

# ---- lookup (GRCh38 <-> GRCh37, rsID) restricted to the 4 regions ----
lk = pd.read_csv(f"{EX}/gtex_lookup_regions.tsv", sep="\t", dtype=str, keep_default_na=False)
lk.loc[lk.variant_id_b37 == "NA", "variant_id_b37"] = "NA_0_N_N_b37"   # region variants with no b37 ID in the GTEx lookup
lk["b38"] = lk.variant_id.str.replace("_b38", "", regex=False)
lk["b37"] = lk.variant_id_b37.str.replace("_b37", "", regex=False)
lk_by_rs = lk[lk.rs_id_dbSNP151_GRCh38p7 != "."].groupby("rs_id_dbSNP151_GRCh38p7")

seeds = []  # (locus, rsid or b38, source)
gene_of_site = {v: k for k, v in SITES.items()}
for _, r in cb.iterrows():
    seeds.append((r.gene, r.rsid, f"core_bridges:{r.role}"))
for _, r in rec.iterrows():
    g = gene_of_site[r.editing_site]
    for col in ["ed_lead_cis", "ed_lead_merged", "out_lead", "top_snp_H4"]:
        seeds.append((g, r[col], f"registry:{col}:{r.record_key}"))
# .edsite lead per record tissue
for (site, tis), grp in rec.groupby(["editing_site", "tissue"]):
    with gzip.open(f"{ROOT}/data/edqtl/extracted/{tis}.edsite.txt.gz", "rt") as fh:
        h = fh.readline().rstrip("\n").split("\t")
        row = None
        for ln in fh:
            if ln.startswith(site + "\t"):
                row = dict(zip(h, ln.rstrip("\n").split("\t"))); break
    assert row is not None, (site, tis)
    reg = set(grp.edqtl_lead_gtex)
    assert reg == {row["variant_id"]}, (site, tis, reg, row["variant_id"])
    seeds.append((gene_of_site[site], row["variant_id"].replace("_b38", ""), f"edsite_lead:{tis}"))

# resolve seeds to lookup rows
seed_rows = []
for g, v, src in seeds:
    if v.startswith("chr"):
        m = lk[lk.b38 == v]
    else:
        m = lk_by_rs.get_group(v) if v in lk_by_rs.groups else lk.iloc[0:0]
    seed_rows.append(dict(locus=g, query=v, source=src, n_lookup=len(m),
                          b38=";".join(m.b38), b37=";".join(m.b37), rsid=";".join(m.rs_id_dbSNP151_GRCh38p7)))
sr = pd.DataFrame(seed_rows)
bad = sr[sr.n_lookup != 1]
summ["seed_queries"] = len(sr); summ["seed_queries_not_uniquely_mapped"] = bad[["locus", "query", "source", "n_lookup"]].to_dict("records")
assert bad.empty, bad
seed_u = sr.drop_duplicates(["locus", "b38"])[["locus", "b38", "b37", "rsid"]].copy()
seed_u["sources"] = [";".join(sorted(set(sr[(sr.locus == r.locus) & (sr.b38 == r.b38)].source))) for r in seed_u.itertuples()]
summ["unique_seed_variants_per_locus"] = seed_u.groupby("locus").size().to_dict()

# ---- LD proxies in 1000G EUR (GRCh37 panel) ----
chrom_of = {"CELA2B": "1", "ALDOA": "16", "DNASE1": "16", "RABGEF1": "7"}
proxies = []
panel_status = []
for g in SITES:
    c = chrom_of[g]
    bim = pd.read_csv(PANEL.format(c=c) + ".bim", sep="\t", header=None, names=["chr", "snp", "cm", "pos", "a1", "a2"], dtype={"pos": int})
    ss = seed_u[seed_u.locus == g]
    in_panel = []
    for r in ss.itertuples():
        b37pos = int(r.b37.split("_")[1]); b37al = set(r.b37.split("_")[2:4])
        hit = bim[(bim.snp == r.rsid) & (bim.pos == b37pos)]
        ok = len(hit) == 1 and {hit.a1.iloc[0], hit.a2.iloc[0]} == b37al
        panel_status.append(dict(locus=g, b38=r.b38, rsid=r.rsid, in_panel_rsid_pos_alleles=ok))
        if ok: in_panel.append(r.rsid)
    lst = f"{TMP}/{g}_seeds.txt"
    open(lst, "w").write("\n".join(in_panel) + "\n")
    outp = f"{TMP}/{g}_ld"
    cmd = [PLINK, "--bfile", PANEL.format(c=c), "--r2", "--ld-snp-list", lst, "--ld-window-kb", "1000",
           "--ld-window", "999999", "--ld-window-r2", "0.8", "--out", outp]
    res = subprocess.run(cmd, capture_output=True, text=True)
    assert res.returncode == 0, res.stdout + res.stderr
    ld = pd.read_csv(outp + ".ld", sep=r"\s+")
    ld["locus"] = g
    proxies.append(ld)
ld = pd.concat(proxies)
ld.to_csv(f"{OUT}/ld_proxies_raw.tsv", sep="\t", index=False)
ps = pd.DataFrame(panel_status)

# map proxies (SNP_B, GRCh37 BP_B) to lookup rows by rsID + b37 position + allele set
bims = {c: pd.read_csv(PANEL.format(c=c) + ".bim", sep="\t", header=None, names=["chr", "snp", "cm", "pos", "a1", "a2"], dtype={"pos": int}).set_index("snp")
        for c in set(chrom_of.values())}
lk["b37pos"] = lk.b37.str.split("_").str[1].astype(int)
lk["b37chr"] = lk.b37.str.split("_").str[0]
rows, unm = [], collections.Counter()
REFC = json.load(open(f"{REFD}/refbase.json")) if os.path.exists(f"{REFD}/refbase.json") else {}
panel_only = []
for r in ld.itertuples():
    c = str(r.CHR_B)
    if r.SNP_B not in bims[c].index: unm["proxy_not_in_bim"] += 1; continue
    b = bims[c].loc[r.SNP_B]
    if isinstance(b, pd.DataFrame): unm["proxy_dup_in_bim"] += 1; continue
    assert int(b.pos) == int(r.BP_B), (r.SNP_B, b.pos, r.BP_B)
    m = lk[(lk.b37chr == c) & (lk.b37pos == int(r.BP_B))]
    m = m[[set(x.split("_")[2:4]) == {b.a1, b.a2} for x in m.b37]]
    if len(m) == 1:
        rows.append(dict(locus=r.locus, seed_rsid=r.SNP_A, proxy_rsid_panel=r.SNP_B, r2=r.R2, b38=m.b38.iloc[0], b37=m.b37.iloc[0],
                         rsid_lookup=m.rs_id_dbSNP151_GRCh38p7.iloc[0], ref=m.ref.iloc[0], alt=m.alt.iloc[0],
                         coord_source="GTEx v8 WGS lookup (GRCh38 + GRCh37 IDs)"))
        unm["proxy_rows_mapped_via_GTEx_lookup"] += 1
        continue
    if len(m) > 1: unm[f"proxy_lookup_matches_{len(m)}"] += 1; continue
    # FIX ROUND 1: position absent from the GTEx lookup -> keep with panel GRCh37 coordinates (no GRCh38 ID)
    if any(len(a) != 1 for a in (b.a1, b.a2)): unm["proxy_not_in_lookup_non_SNV_dropped"] += 1; continue
    ref = hg19_base(c, int(r.BP_B), REFC)
    assert ref in (b.a1, b.a2), ("hg19 REF not among .bim alleles", r.SNP_B, ref, b.a1, b.a2)
    alt = b.a2 if ref == b.a1 else b.a1
    rows.append(dict(locus=r.locus, seed_rsid=r.SNP_A, proxy_rsid_panel=r.SNP_B, r2=r.R2, b38="", b37=f"{c}_{int(r.BP_B)}_{ref}_{alt}",
                     rsid_lookup=r.SNP_B, ref=ref, alt=alt,
                     coord_source="1000G EUR panel GRCh37 only (position absent from GTEx v8 WGS lookup; no GRCh38 ID); "
                                  "REF = hg19 base (UCSC == Ensembl GRCh37)"))
    unm["proxy_rows_kept_panel_GRCh37_only"] += 1
    panel_only.append(dict(locus=r.locus, rsid=r.SNP_B, b37=f"{c}_{int(r.BP_B)}_{ref}_{alt}"))
px = pd.DataFrame(rows)
summ["proxy_rows_plink"] = len(ld); summ["proxy_row_disposition"] = dict(unm)
summ["proxy_rows_dropped"] = int(len(ld) - len(px))
po = pd.DataFrame(panel_only).drop_duplicates()
summ["panel_only_proxy_variants_per_locus"] = po.groupby("locus").size().to_dict() if len(po) else {}
summ["panel_only_proxy_variants"] = po.to_dict("records")
summ["hg19_refbase_cache"] = f"{REFD}/refbase.json ({len(REFC)} positions; every entry UCSC hg19 == Ensembl GRCh37, asserted)"
summ["proxy_rsid_mismatch_panel_vs_lookup"] = int((px.proxy_rsid_panel != px.rsid_lookup).sum())

# ---- final variant set: one row per (locus, GRCh37 chr_pos_ref_alt) ----
# key = b37 because the panel-only proxies have no GRCh38 ID; b38 stays one-to-one where present (asserted).
seed_u["coord_source"] = "GTEx v8 WGS lookup (GRCh38 + GRCh37 IDs)"
vs = []
for g in SITES:
    s = seed_u[seed_u.locus == g]
    p = px[px.locus == g]
    allb37 = sorted(set(s.b37) | set(p.b37))
    for v in allb37:
        is_seed = v in set(s.b37)
        pr = p[p.b37 == v]
        if is_seed or pr.coord_source.iloc[0].startswith("GTEx"):
            b38v = s[s.b37 == v].b38.iloc[0] if is_seed else pr.b38.iloc[0]
            lkr = lk[lk.b38 == b38v].iloc[0]
            assert lkr.b37 == v
            rs, ref, alt, src = lkr.rs_id_dbSNP151_GRCh38p7, lkr.ref, lkr.alt, "GTEx v8 WGS lookup (GRCh38 + GRCh37 IDs)"
        else:
            b38v, rs, ref, alt, src = "", pr.proxy_rsid_panel.iloc[0], pr.ref.iloc[0], pr.alt.iloc[0], pr.coord_source.iloc[0]
        vs.append(dict(locus=g, editing_site=SITES[g], b38=b38v, b37=v, rsid=rs,
                       ref=ref, alt=alt, is_seed=is_seed, coord_source=src,
                       seed_sources=s[s.b37 == v].sources.iloc[0] if is_seed else "",
                       seed_in_1000G_panel=bool(ps[(ps.locus == g) & (ps.b38 == b38v)].in_panel_rsid_pos_alleles.iloc[0]) if is_seed else "",
                       proxy_of=";".join(f"{a}(r2={b:.3f})" for a, b in zip(pr.seed_rsid, pr.r2) if a != pr.proxy_rsid_panel.iloc[0]) if len(pr) else "",
                       max_r2_with_seed=pr.r2.max() if len(pr) else ""))
vs = pd.DataFrame(vs)
assert not vs.duplicated(["locus", "b37"]).any()
assert not vs[vs.b38 != ""].duplicated(["locus", "b38"]).any()
summ["variant_set_assert"] = "one row per (locus, b37); one row per (locus, b38) where b38 present: PASS"
vs.to_csv(f"{OUT}/variant_set.tsv", sep="\t", index=False)
summ["variant_set_per_locus"] = vs.groupby("locus").size().to_dict()
summ["variant_set_by_coord_source"] = vs.groupby(["locus", "coord_source"]).size().rename("n").reset_index().to_dict("records")
summ["seeds_not_in_1000G_panel"] = ps[~ps.in_panel_rsid_pos_alleles][["locus", "rsid", "b38"]].to_dict("records")
json.dump(summ, open(f"{OUT}/a1_summary.json", "w"), indent=1, default=str)
print(json.dumps(summ, indent=1, default=str))
