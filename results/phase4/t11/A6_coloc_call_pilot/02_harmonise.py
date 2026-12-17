#!/usr/bin/env python
"""Author: Bertrand Chin-Ming Tan
A6 pilot step 2: harmonise edQTL (GTEx all-association, rsID + distance) and host-gene eQTL (eQTL Catalogue) rows to
the exact GRCh38 variant chr_pos_ref_alt, per editing site x tissue; write coloc inputs and the join audit.
Usage: python -X utf8 -I 02_harmonise.py
Needs work/{edqtl,eqtl}_<T>.done.json of all three tissues (step 1). Resumable: lookup subset and each tissue's
harmonised file are skipped when their .done.json exists. Raises instead of returning an empty join.
Also builds the engine-sanity unit (chr16_3678761 x TRAP1, Adipose-Subcutaneous, +/-250 kb) from the project's raw
extracts results/phase2/p26_dnase1/{edqtl_allpairs/Adipose-Subcutaneous.tsv, eqtlcat_QTD000116_region.tsv.gz}.
"""
import gzip
import json
import os
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))
W = os.path.join(HERE, "work")
TIS = {"Whole-Blood": "QTD000356", "Pancreas": "QTD000296", "Artery-Aorta": "QTD000131"}
GTEX_E = {"Whole-Blood": "Whole_Blood", "Pancreas": "Pancreas", "Artery-Aorta": "Artery_Aorta"}
LOOKUP = f"{ROOT}/data/phase2_downloads/gtex_v8_lookup/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_838Indiv_Analysis_Freeze.lookup_table.txt.gz"
P26 = f"{ROOT}/results/phase2/p26_dnase1"
SAN_SITE, SAN_GENE, SAN_T = "chr16_3678761", "ENSG00000126602", "Adipose-Subcutaneous"
LOG = open(f"{W}/harmonise.log", "a", buffering=1)


def say(*a):
    s = time.strftime("[%H:%M:%S] ") + " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + "\n")


def read_ed(path):
    d = pd.read_csv(path, sep="\t", dtype={"gene_id": str, "variant_id": str})
    assert list(d.columns) == ["gene_id", "variant_id", "tss_distance", "ma_samples", "ma_count", "maf", "pval_nominal", "slope", "slope_se"]
    sp = d.gene_id.str.split("_", expand=True)
    d["chr"] = sp[0]
    d["pos"] = sp[1].astype(int) + d.tss_distance.astype(int)
    return d


def read_eq(path):
    d = pd.read_csv(path, sep="\t", dtype={"chromosome": str, "ref": str, "alt": str, "variant": str, "rsid": str},
                    keep_default_na=False, na_values=["NA"])
    d["chr"] = "chr" + d.chromosome
    key = d.chr + "_" + d.position.astype(str) + "_" + d.ref + "_" + d.alt
    assert (key == d.variant).all(), "eQTL Catalogue variant column != chr_pos_ref_alt"
    d["vid"] = key + "_b38"
    return d


# ---------------- load extracts ----------------
units = pd.read_csv(f"{W}/units.tsv", sep="\t", dtype=str)
ED, EQ, meta = {}, {}, {}
for T in TIS:
    for k in ("edqtl", "eqtl"):
        assert os.path.exists(f"{W}/{k}_{T}.done.json"), f"step 1 not finished: {k} {T}"
    meta[T] = dict(ed=json.load(open(f"{W}/edqtl_{T}.done.json")), eq=json.load(open(f"{W}/eqtl_{T}.done.json")))
    ED[T] = read_ed(f"{W}/edqtl_{T}.tsv")
    EQ[T] = read_eq(f"{W}/eqtl_{T}.tsv")
    assert len(ED[T]) == meta[T]["ed"]["rows_kept"] and len(EQ[T]) == meta[T]["eq"]["rows_kept"]
    say(f"{T}: edQTL rows {len(ED[T]):,} ({ED[T].gene_id.nunique()} sites; missing {meta[T]['ed']['sites_missing']}); "
        f"eQTL rows {len(EQ[T]):,} ({EQ[T].gene_id.nunique()} genes; missing {meta[T]['eq']['genes_missing']}); an max {meta[T]['eq']['an_max']}")
    # cross-check with the project's cached coloc inputs (results/stageB): same rows as a multiset
    sb = pd.read_csv(f"{ROOT}/results/stageB/edqtl_cis_{T}.tsv", sep="\t")
    sb = sb[sb.editing_site.isin(set(units[units.tissue == T].editing_site))]
    a = ED[T][["gene_id", "variant_id", "tss_distance", "maf", "pval_nominal", "slope", "slope_se"]].sort_values(["gene_id", "variant_id", "tss_distance"]).reset_index(drop=True)
    b = sb[["editing_site", "rsid", "tss_distance", "maf", "pval", "slope", "slope_se"]].sort_values(["editing_site", "rsid", "tss_distance"]).reset_index(drop=True)
    same = len(a) == len(b) and (a.gene_id.values == b.editing_site.values).all() and (a.variant_id.values == b.rsid.values).all() and \
        np.allclose(a[["maf", "pval_nominal", "slope", "slope_se"]].values, b[["maf", "pval", "slope", "slope_se"]].values, rtol=1e-6, atol=0)
    meta[T]["stageB_identical"] = bool(same)
    say(f"{T}: fresh allpairs rows identical to results/stageB cache: {same} ({len(a):,} vs {len(b):,} rows)")
    assert same
# sanity inputs
ED[SAN_T] = read_ed(f"{P26}/edqtl_allpairs/Adipose-Subcutaneous.tsv")
assert (ED[SAN_T].gene_id == SAN_SITE).all()
q = read_eq(f"{P26}/eqtlcat_QTD000116_region.tsv.gz")
EQ[SAN_T] = q[q.gene_id == SAN_GENE].copy()
assert len(EQ[SAN_T]) > 0

# ---------------- lookup subset (one pass) ----------------
LK, LKD = f"{W}/lookup_sub.tsv", f"{W}/lookup_sub.done.json"
need = {}
for T in ED:
    for c, g in ED[T].groupby("chr"):
        need.setdefault(c, set()).update(g.pos.tolist())
n_need = sum(len(v) for v in need.values())
if not os.path.exists(LKD):
    n = k = 0
    with gzip.open(LOOKUP, "rt") as f, open(LK + ".tmp", "w", newline="") as o:
        hdr = f.readline()
        assert hdr.rstrip("\n").split("\t") == ["variant_id", "chr", "variant_pos", "ref", "alt", "num_alt_per_site", "rs_id_dbSNP151_GRCh38p7", "variant_id_b37"]
        o.write(hdr)
        for ln in f:
            n += 1
            x = ln.split("\t", 3)
            s = need.get(x[1])
            if s is not None and int(x[2]) in s:
                o.write(ln)
                k += 1
            if n % 10_000_000 == 0:
                say(f"lookup: {n:,} rows scanned, {k:,} kept")
    os.replace(LK + ".tmp", LK)
    json.dump(dict(src=LOOKUP, src_bytes=os.path.getsize(LOOKUP), rows_scanned=n, rows_kept=k, positions_needed=n_need), open(LKD, "w"), indent=1)
    say(f"lookup DONE: scanned {n:,}; kept {k:,}; positions needed {n_need:,}")
lk = pd.read_csv(LK, sep="\t", dtype=str)
lk["pos"] = lk.variant_pos.astype(int)
assert json.load(open(LKD))["positions_needed"] == n_need, "lookup subset was built for a different position set: delete lookup_sub.*"
assert not lk.variant_id.duplicated().any() and len(lk) > 0
lk = lk.rename(columns={"rs_id_dbSNP151_GRCh38p7": "rsid", "variant_id": "vid"})[["vid", "chr", "pos", "ref", "alt", "rsid"]]
# an (rsID, chr, pos) that maps to more than one GTEx variant is ambiguous -> dropped
amb = lk[lk.rsid != "."].duplicated(["rsid", "chr", "pos"], keep=False)
lk_amb = set(map(tuple, lk[lk.rsid != "."][amb][["rsid", "chr", "pos"]].values))
lk1 = lk[lk.rsid != "."].drop_duplicates(["rsid", "chr", "pos"], keep=False)


def harm(T, ulist, win=None):
    """ulist: rows (editing_site, host). Returns (long harmonised frame, audit frame)."""
    e = ED[T]
    rows, aud = [], []
    q_all = EQ[T]
    for site, host in ulist:
        a = e[e.gene_id == site]
        r = dict(editing_site=site, tissue=T, host=host, ed_rows=len(a))
        isrs = a.variant_id.str.startswith("rs")
        r["ed_not_rsid"] = int((~isrs).sum())
        a = a[isrs & a.slope_se.notna() & (a.slope_se > 0) & (a.maf > 0) & (a.maf < 1)]       # project filters (script 35)
        r["ed_after_filters"] = len(a)
        if win is not None:
            a = a[a.tss_distance.abs() <= win]
        r["ed_dup_rsid_pos"] = int(a.duplicated(["variant_id", "pos"], keep=False).sum())
        a = a.drop_duplicates(["variant_id", "pos"], keep=False)
        m = a.merge(lk1, left_on=["variant_id", "chr", "pos"], right_on=["rsid", "chr", "pos"], how="left")
        assert len(m) == len(a)
        r["ed_ambiguous_in_lookup"] = int(sum((v, c, p) in lk_amb for v, c, p in zip(a.variant_id, a.chr, a.pos)))
        r["ed_unmapped"] = int(m.vid.isna().sum()) - r["ed_ambiguous_in_lookup"]
        m = m[m.vid.notna()]
        r["ed_dup_vid"] = int(m.duplicated("vid", keep=False).sum())
        m = m.drop_duplicates("vid", keep=False)
        r["ed_mapped"] = len(m)
        b = q_all[q_all.gene_id == host]
        r["eq_rows"] = len(b)
        b = b[b.se.notna() & (b.se > 0) & (b.maf > 0) & (b.maf < 1) & b.beta.notna()]
        r["eq_after_filters"] = len(b)
        # eQTL Catalogue lists a variant once per rsID synonym (identical statistics): collapse to one row per variant.
        # (first run dropped these variants; the TRAP1 sanity unit then had 727 instead of the project's 744 variants)
        r["eq_dup_vid_rows"] = int(b.duplicated("vid", keep=False).sum())
        assert (b.groupby("vid")[["beta", "se", "maf", "an"]].nunique().max(axis=1) == 1).all(), "duplicate variant rows with different statistics"
        b_rs = set(zip(b.vid, b.rsid))
        b = b.drop_duplicates("vid", keep="first")
        r["eq_variants"] = len(b)
        if len(b):
            lo, hi = b.position.min(), b.position.max()
            r["eq_pos_min"], r["eq_pos_max"], r["eq_an_max"] = int(lo), int(hi), int(b.an.max())
            r["ed_mapped_in_eq_span"] = int(((m.pos >= lo) & (m.pos <= hi)).sum())
            r["eq_in_ed_span"] = int(((b.position >= m.pos.min()) & (b.position <= m.pos.max())).sum()) if len(m) else 0
        j = m.merge(b[["vid", "beta", "se", "maf", "pvalue", "an", "rsid"]], on="vid", how="inner", suffixes=("", "_eq"))
        assert not j.vid.duplicated().any()
        r["n_shared"] = len(j)
        if len(j):
            r["rsid_agree"] = int(sum((v, x) in b_rs for v, x in zip(j.vid, j.variant_id)))
            r["maf_abs_diff_median"] = float((j.maf - j.maf_eq).abs().median())
            r["yield_vs_smaller_in_overlap"] = len(j) / max(1, min(r.get("ed_mapped_in_eq_span", 0), r.get("eq_in_ed_span", 0)))
            rows.append(pd.DataFrame(dict(editing_site=site, tissue=T, host=host, vid=j.vid, rsid=j.variant_id, pos=j.pos,
                                          dist_to_site=j.tss_distance, e_beta=j.slope, e_se=j.slope_se, e_p=j.pval_nominal, e_maf=j.maf,
                                          q_beta=j.beta, q_se=j.se, q_p=j.pvalue, q_maf=j.maf_eq, q_an=j.an)))
        aud.append(r)
    return (pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()), pd.DataFrame(aud)


for T in TIS:
    out, done = f"{W}/harm_{T}.tsv", f"{W}/harm_{T}.done.json"
    if os.path.exists(done):
        say(f"harmonise {T}: already done, skipped")
        continue
    u = units[units.tissue == T]
    H, A = harm(T, list(zip(u.editing_site, u.host)))
    assert len(H) > 0, f"{T}: join yielded 0 rows (a bug, not a result)"
    H.to_csv(out, sep="\t", index=False)
    A.to_csv(f"{W}/join_audit_{T}.tsv", sep="\t", index=False)
    json.dump(dict(tissue=T, units=len(A), rows=len(H)), open(done, "w"))
    say(f"harmonise {T} DONE: {len(A)} pairs; shared rows {len(H):,}; pairs with eQTL rows {int((A.eq_rows > 0).sum())}; "
        f"pairs with >=20 shared {int((A.n_shared >= 20).sum())}; median yield in overlap {A.yield_vs_smaller_in_overlap.median():.3f} "
        f"(min {A.yield_vs_smaller_in_overlap.min():.3f}); ed unmapped total {int(A.ed_unmapped.sum())}, ambiguous {int(A.ed_ambiguous_in_lookup.sum())}, "
        f"not-rsID {int(A.ed_not_rsid.sum())}")
H, A = harm(SAN_T, [(SAN_SITE, SAN_GENE)], win=250_000)
assert len(H) > 0
H.to_csv(f"{W}/harm_SANITY_TRAP1_adipose_250kb.tsv", sep="\t", index=False)
A.to_csv(f"{W}/join_audit_SANITY.tsv", sep="\t", index=False)
say(f"sanity unit: {len(H)} shared variants (project: 744)")

# ---------------- dataset identity: eQTL Catalogue vs GTEx v8 significant eQTL pairs, same tissue ----------------
idr = []
for T in TIS:
    f = f"{ROOT}/data/eqtl_sqtl/GTEx_Analysis_v8_eQTL/{GTEX_E[T]}.v8.signif_variant_gene_pairs.txt.gz"
    hosts = set(units[units.tissue == T].host)
    keep = []
    for ch in pd.read_csv(f, sep="\t", chunksize=500_000, usecols=["variant_id", "gene_id", "maf", "pval_nominal", "slope", "slope_se"]):
        ch["ensg"] = ch.gene_id.str.split(".").str[0]
        keep.append(ch[ch.ensg.isin(hosts)])
    g = pd.concat(keep, ignore_index=True)
    g.to_csv(f"{W}/gtex_signif_eqtl_hosts_{T}.tsv", sep="\t", index=False)
    q = EQ[T]
    j = g.merge(q[["vid", "gene_id", "beta", "se", "maf", "an"]].drop_duplicates(["vid", "gene_id"]), left_on=["variant_id", "ensg"], right_on=["vid", "gene_id"], how="left", suffixes=("", "_cat"))
    ok = j[j.vid.notna()]
    zg, zc = ok.slope / ok.slope_se, ok.beta / ok.se
    idr.append(dict(tissue=T, dataset=TIS[T], host_genes=len(hosts), host_genes_with_gtex_signif_eqtl=g.ensg.nunique(),
                    gtex_signif_pairs=len(g), found_in_catalogue=len(ok), share_found=len(ok) / max(1, len(g)),
                    sign_concordance=float((np.sign(zg) == np.sign(zc)).mean()), z_pearson=float(np.corrcoef(zg, zc)[0, 1]),
                    median_abs_z_ratio_cat_over_gtex=float((zc.abs() / zg.abs()).median()),
                    maf_abs_diff_median=float((ok.maf - ok.maf_cat).abs().median()), catalogue_an_max=int(q.an.max()),
                    catalogue_n=int(q.an.max()) // 2))
ID = pd.DataFrame(idr)
ID.to_csv(f"{W}/dataset_identity.tsv", sep="\t", index=False)
say("dataset identity (eQTL Catalogue vs GTEx v8 significant pairs, host genes):\n" + ID.to_string(index=False))
