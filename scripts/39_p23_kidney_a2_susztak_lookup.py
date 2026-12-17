#!/usr/bin/env python
"""P2.3(a) step a2 - Susztak kidney eQTL LOOKUP for every variant of each core locus (variant_set.tsv:
seeds + r2>=0.8 1000G EUR proxies), matched on GRCh37 position + allele set (build per step 00), NOT rsID.

Source files (read-only): CKM papers/weight-loss.omics/data/eqtl_tissue/susztak_{glom_303,tubule_356}.txt.gz
  columns GeneID Gene_Symbol rsID SNP Ref Alt Beta Std Pvalue SNP_Location Compartment.
  These are SIGNIFICANT-ONLY lists (max P 0.024 glom / 0.009 tubule over ~0.9M rows; see a2_summary.json),
  so absence = "not in the significant-only list", never "no eQTL".
Effect alignment: every Susztak Beta is re-expressed per the ALT allele of the matched variant
(beta_per_alt), where REF = the reference base (GRCh37 and GRCh38 agree for every lookup-mapped variant, asserted)
and ALT = the other allele; for variants with a GRCh38 ID ALT is the GTEx v8 ALT. This assumes Susztak Beta
is per its 'Alt' column; that assumption is TESTED below against GTEx v8 kidney cortex (eQTL Catalogue
QTD000261, beta per alt) on all gene-variant pairs of the 4 regions that are significant in Susztak and
have P<1e-3 in QTD000261 (sign concordance).
FIX ROUND 1 (verifier 'alignment'): (1) the variant set now carries r2>=0.8 proxies whose position is absent
from the GTEx lookup (1000G panel GRCh37 coordinates; key = locus + b37 chr_pos_ref_alt); (2) Susztak file
profile recorded (rows, genes, chromosomes, rows with an allele longer than 1 nt); a variant whose REF or ALT
is longer than 1 nt is labelled 'not assessable (not an SNV; both Susztak lists are SNV-only)' when the
profile shows 0 such rows, instead of 'not in significant-only list'.
Source/sample size: the files carry no provenance header; 'glom n=303 / tubule n=356' comes from the FILE
NAMES only and is not verifiable from the files (stated in FINDINGS).
Outputs: results/phase2/p23_kidney/susztak_lookup.tsv (one row per variant x compartment x gene, or one
status row), susztak_locus_summary.tsv, susztak_allele_convention_check.tsv, susztak_file_profile.tsv,
a2_summary.json.   Run: python -I scripts/39_p23_kidney_a2_susztak_lookup.py
"""
import gzip, json, collections
import numpy as np, pandas as pd

ROOT = __import__("os").environ.get("EDQTL_ROOT", ".")
OUT = f"{ROOT}/results/phase2/p23_kidney"
EX = f"{OUT}/extract"
SZ = (__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/weight-loss.omics/data/eqtl_tissue")
FILES = {"glomerulus": f"{SZ}/susztak_glom_303.txt.gz", "tubule": f"{SZ}/susztak_tubule_356.txt.gz"}
# GRCh37 windows (lookup b37 positions span these; +/-3 Mb of the GRCh38 site is wider than needed)
WIN37 = {"1": (12_000_000, 19_500_000), "16a": (0, 7_000_000), "16b": (26_500_000, 33_500_000), "7": (63_000_000, 70_500_000)}
summ = {}
build = pd.read_csv(f"{OUT}/build_summary.tsv", sep="\t").set_index("file")
for f in ("susztak_glom_303", "susztak_tubule_356"):
    assert build.loc[f, "build_call"] == "GRCh37", build.loc[f]
summ["susztak_build"] = "GRCh37 (build_summary.tsv: " + "; ".join(
    f"{f}: {build.loc[f,'match_GRCh37']}/{build.loc[f,'n_resolved_both_builds']} GRCh37-only" for f in ("susztak_glom_303", "susztak_tubule_356")) + ")"


def inwin(c, p):
    if c == "1": return WIN37["1"][0] <= p <= WIN37["1"][1]
    if c == "7": return WIN37["7"][0] <= p <= WIN37["7"][1]
    if c == "16": return WIN37["16a"][0] <= p <= WIN37["16a"][1] or WIN37["16b"][0] <= p <= WIN37["16b"][1]
    return False


sz = []
prof = []
for comp, path in FILES.items():
    n_all, pmax, pmin = 0, 0.0, 1.0
    keep = []
    genes, chroms, n_long = set(), collections.Counter(), 0
    with gzip.open(path, "rt") as fh:
        h = fh.readline().rstrip("\n").split("\t")
        assert h == ["GeneID", "Gene_Symbol", "rsID", "SNP", "Ref", "Alt", "Beta", "Std", "Pvalue", "SNP_Location", "Compartment"], h
        for ln in fh:
            x = ln.rstrip("\n").split("\t"); n_all += 1
            p = float(x[8]); pmax = max(pmax, p); pmin = min(pmin, p)
            c, pos = x[9].split(":"); c = c.replace("chr", ""); pos = int(pos)
            genes.add(x[0]); chroms[c] += 1; n_long += (len(x[4]) > 1 or len(x[5]) > 1)
            if inwin(c, pos): keep.append(x + [c, pos])
    summ[f"{comp}_rows"] = n_all; summ[f"{comp}_max_P"] = pmax; summ[f"{comp}_min_P"] = pmin
    prof.append(dict(compartment=comp, file=path, rows=n_all, genes=len(genes), max_P=pmax, min_P=pmin,
                     rows_allele_longer_than_1nt=n_long, chromosomes=",".join(sorted(chroms, key=lambda z: (len(z), z))),
                     n_chromosomes=len(chroms), has_chrX=("X" in chroms or "23" in chroms),
                     provenance="no header metadata; n=303/356 and compartment from file name only"))
    d = pd.DataFrame(keep, columns=h + ["chr37", "pos37"])
    d["compartment"] = comp
    sz.append(d)
sz = pd.concat(sz, ignore_index=True)
for c in ("Beta", "Std", "Pvalue"): sz[c] = sz[c].astype(float)
sz["ensg"] = sz.GeneID.str.split(".").str[0]
summ["susztak_rows_in_region_windows"] = len(sz)

PF = pd.DataFrame(prof)
PF.to_csv(f"{OUT}/susztak_file_profile.tsv", sep="	", index=False)
summ["susztak_file_profile"] = PF.drop(columns=["file"]).to_dict("records")
SNV_ONLY = bool((PF.rows_allele_longer_than_1nt == 0).all())

vs = pd.read_csv(f"{OUT}/variant_set.tsv", sep="	", dtype=str, keep_default_na=False)
vs["chr37"] = vs.b37.str.split("_").str[0]
vs["pos37"] = vs.b37.str.split("_").str[1].astype(int)
vs["ref37"] = vs.b37.str.split("_").str[2]; vs["alt37"] = vs.b37.str.split("_").str[3]
assert (vs.ref37 == vs.ref).all() and (vs.alt37 == vs.alt).all(), "b37 ID alleles differ from the variant's REF/ALT"
assert not vs.duplicated(["locus", "b37"]).any()
vs["is_snv"] = (vs.ref.str.len() == 1) & (vs.alt.str.len() == 1)
summ["variant_set_rows"] = len(vs)
summ["variant_set_non_SNV"] = vs[~vs.is_snv][["locus", "rsid", "b38", "b37"]].to_dict("records")

# position join, then allele check (GRCh37 chr:pos + allele set; key = locus + b37)
m = vs.merge(sz, on=["chr37", "pos37"], how="left")
m["pos_match"] = m.GeneID.notna()
same = (m.Ref == m.ref37) & (m.Alt == m.alt37)
flip = (m.Ref == m.alt37) & (m.Alt == m.ref37)
m["allele_orientation"] = np.where(~m.pos_match, "", np.where(same, "same(Ref/Alt=REF/ALT)", np.where(flip, "swapped", "ALLELE_MISMATCH")))
mism = m[m.allele_orientation == "ALLELE_MISMATCH"]
summ["position_matches_with_allele_mismatch"] = mism[["locus", "b37", "compartment", "Gene_Symbol", "Ref", "Alt"]].drop_duplicates().to_dict("records")
hits = m[m.allele_orientation.isin(["same(Ref/Alt=REF/ALT)", "swapped"])].copy()
hits["beta_per_alt"] = np.where(hits.allele_orientation == "swapped", -hits.Beta, hits.Beta)
# one-to-one: a (variant, compartment, gene) must appear once
dup = hits.duplicated(["locus", "b37", "compartment", "GeneID"])
assert not dup.any(), hits[dup]
summ["join_assert"] = "one row per (locus, b37 variant, compartment, gene) after GRCh37 position+allele join: PASS"
summ["allele_orientation_counts"] = hits.allele_orientation.value_counts().to_dict()
# rsID-only join for comparison with Phase 1
rs_only = vs.merge(sz, left_on="rsid", right_on="rsID", how="inner")
summ["rsid_only_join_rows"] = len(rs_only)
summ["position_allele_join_rows"] = len(hits)
summ["rsid_only_rows_not_confirmed_by_position_allele"] = int(len(rs_only.merge(hits[["locus", "b37", "compartment", "GeneID"]], on=["locus", "b37", "compartment", "GeneID"], how="left", indicator=True).query("_merge=='left_only'")))
summ["rsid_differs_between_variant_set_and_susztak_for_position_allele_hits"] = int((hits.rsid != hits.rsID).sum())

STATUS_SIG = "significant kidney eQTL (in significant-only list)"
STATUS_ABSENT = "not in significant-only list"
STATUS_NA = "not assessable (not an SNV; both Susztak lists are SNV-only)"
hk = {k: g for k, g in hits.groupby(["locus", "b37", "compartment"])}
rows = []
for r in vs.itertuples():
    for comp in FILES:
        h = hk.get((r.locus, r.b37, comp))
        base = dict(locus=r.locus, editing_site=r.editing_site, b38=r.b38, b37=r.b37, rsid=r.rsid, ref=r.ref, alt=r.alt,
                    coord_source=r.coord_source, is_seed=r.is_seed, seed_sources=r.seed_sources, proxy_of=r.proxy_of,
                    max_r2_with_seed=r.max_r2_with_seed, compartment=comp)
        empty = {"gene_id": "", "gene_symbol": "", "beta_per_alt": "", "se": "", "p": "", "susztak_ref": "", "susztak_alt": "", "allele_orientation": ""}
        if h is None:
            st = STATUS_NA if (not r.is_snv and SNV_ONLY) else STATUS_ABSENT
            rows.append({**base, "status": st, **empty})
            continue
        for x in h.itertuples():
            rows.append({**base, "status": STATUS_SIG, "gene_id": x.GeneID,
                         "gene_symbol": x.Gene_Symbol, "beta_per_alt": x.beta_per_alt, "se": x.Std, "p": x.Pvalue,
                         "susztak_ref": x.Ref, "susztak_alt": x.Alt, "allele_orientation": x.allele_orientation})
out = pd.DataFrame(rows)
assert not out[out.status == STATUS_SIG].duplicated(["locus", "b37", "compartment", "gene_id"]).any()
out.to_csv(f"{OUT}/susztak_lookup.tsv", sep="	", index=False)
summ["lookup_status_counts"] = out.groupby(["status"]).size().to_dict()
summ["significant_pairs_by_coord_source"] = out[out.status == STATUS_SIG].groupby("coord_source").size().to_dict()

# locus summary: genes hit by seeds / by proxies, min p, sign of beta_per_alt
sig = out[out.status == STATUS_SIG].copy()
sig["p"] = sig.p.astype(float); sig["beta_per_alt"] = sig.beta_per_alt.astype(float)
ls = []
for (loc, comp, gs, gid), g in sig.groupby(["locus", "compartment", "gene_symbol", "gene_id"]):
    seeds_hit = g[g.is_seed == "True"]
    best = g.loc[g.p.idxmin()]
    ls.append(dict(locus=loc, compartment=comp, gene_symbol=gs, gene_id=gid, n_variants_hit=len(g), n_seed_variants_hit=len(seeds_hit),
                   n_panel_only_variants_hit=int((g.b38 == "").sum()),
                   seed_variants_hit=";".join(f"{a}({b})" for a, b in zip(seeds_hit.rsid, seeds_hit.seed_sources.str.slice(0, 60))),
                   min_p=best.p, min_p_variant=best.rsid, min_p_b37=best.b37, min_p_beta_per_alt=best.beta_per_alt,
                   min_p_seed_variant=(seeds_hit.loc[seeds_hit.p.idxmin()].rsid if len(seeds_hit) else ""),
                   min_p_at_seed=(seeds_hit.p.min() if len(seeds_hit) else ""),
                   n_beta_pos=int((g.beta_per_alt > 0).sum()), n_beta_neg=int((g.beta_per_alt < 0).sum())))
ls = pd.DataFrame(ls).sort_values(["locus", "compartment", "min_p"])
ls.to_csv(f"{OUT}/susztak_locus_summary.tsv", sep="	", index=False)
summ["variants_per_locus"] = vs.groupby("locus").size().to_dict()
summ["variants_with_any_sig_hit_per_locus"] = sig.groupby("locus").b37.nunique().to_dict()
summ["seed_variants_with_any_sig_hit_per_locus"] = sig[sig.is_seed == "True"].groupby("locus").b37.nunique().to_dict()
summ["significant_variant_gene_compartment_pairs"] = len(sig)

# ---- allele-convention test vs GTEx kidney cortex (QTD000261, beta per alt, GRCh38) ----
lk = pd.read_csv(f"{EX}/gtex_lookup_regions.tsv", sep="\t", dtype=str, keep_default_na=False)
lk = lk[lk.variant_id_b37 != "NA"]
lk["chr37"] = lk.variant_id_b37.str.split("_").str[0]; lk["pos37"] = lk.variant_id_b37.str.split("_").str[1].astype(int)
lk["b38"] = lk.variant_id.str.replace("_b38", "", regex=False)
s2 = sz.merge(lk[["chr37", "pos37", "ref", "alt", "b38"]], on=["chr37", "pos37"])
s2 = s2[((s2.Ref == s2.ref) & (s2.Alt == s2.alt)) | ((s2.Ref == s2.alt) & (s2.Alt == s2.ref))].copy()
s2["beta_alt"] = np.where(s2.Alt == s2.alt, s2.Beta, -s2.Beta)
eq = pd.read_csv(f"{EX}/QTD000261_regions.tsv", sep="\t", usecols=["molecular_trait_id", "variant", "pvalue", "beta", "se"])
eq["b38"] = eq.variant
cc = s2.merge(eq, left_on=["ensg", "b38"], right_on=["molecular_trait_id", "b38"])
assert not cc.duplicated(["compartment", "ensg", "b38"]).any()
rows = []
for thr in (1e-3, 1e-6):
    for comp in FILES:
        c = cc[(cc.compartment == comp) & (cc.pvalue < thr)]
        conc = int((np.sign(c.beta_alt) == np.sign(c.beta)).sum())
        rows.append(dict(compartment=comp, QTD000261_p_threshold=thr, n_pairs=len(c), n_genes=c.ensg.nunique(), n_sign_concordant=conc,
                         frac_concordant=round(conc / len(c), 4) if len(c) else "",
                         n_genes_majority_concordant=int(sum((np.sign(g.beta_alt) == np.sign(g.beta)).mean() > 0.5 for _, g in c.groupby("ensg")))))
cv = pd.DataFrame(rows)
cv.to_csv(f"{OUT}/susztak_allele_convention_check.tsv", sep="\t", index=False)
summ["allele_convention_check"] = cv.to_dict("records")
json.dump(summ, open(f"{OUT}/a2_summary.json", "w"), indent=1, default=str)
print(json.dumps(summ, indent=1, default=str))
print(ls.to_string())
