"""P2.2 step 1 - variant set per kidney-core locus: variant -> roles -> exact record_keys.

Sources (all read-only):
  registry/coloc_records.tsv  (ed_lead_cis, ed_lead_merged, out_lead, top_snp_H4, edqtl_lead_gtex)
  registry/core_bridges.tsv   (every variant behind a displayed statistic, all roles)
  data/edqtl/extracted/<Tissue>.edsite.txt.gz  (official GTEx v8 lead per tested site, b38 id + rsID)
Scope (FIX R1: "all their registry records" = every registry record whose gene is one of the four core genes; the first run
screened only the 4 headline editing sites + the gene-MR representative sites = 8 of 20 records):
  primary                    = every registry record of the four headline editing sites
  supplementary_mr_rep_site  = registry records of the gene-MR representative editing site named in core_bridges (a DIFFERENT site)
  other_site_same_gene       = every remaining registry record of the same gene (other editing sites / tissues / outcomes)
  control                    = positive-control leads (not part of the manuscript; used to prove the pipeline can detect coding proxies)
The expected record count is derived from the registry (gene in the four core genes), never hard-coded.
Writes results/phase2/p22_coding/variant_roles.tsv and variants_unique.tsv
"""
import gzip
import importlib.util
import pathlib
import sys

import pandas as pd

spec = importlib.util.spec_from_file_location("c", pathlib.Path(__file__).with_name("38_p22_coding_common.py"))
C = importlib.util.module_from_spec(spec)
spec.loader.exec_module(C)
log = C.Logger("01_variant_set")
C.OUT.mkdir(parents=True, exist_ok=True)

import hashlib
import json as _json
_hashes = {}
for _f in ("coloc_records.tsv", "core_bridges.tsv", "gene_outcome_axes.tsv", "invariants.txt"):
    _b = (C.REG / _f).read_bytes()
    _hashes[_f] = {"bytes": len(_b), "sha256": hashlib.sha256(_b).hexdigest()}
    log(f"registry input as read: {_f} bytes={len(_b)} sha256={_hashes[_f]['sha256'][:16]}...")
(C.OUT / "registry_input_hashes.json").write_text(_json.dumps(_hashes, indent=1))
reg = pd.read_csv(C.REG / "coloc_records.tsv", sep="\t", dtype=str, keep_default_na=False)
cb = pd.read_csv(C.REG / "core_bridges.tsv", sep="\t", dtype=str, keep_default_na=False)
log(f"registry coloc_records rows={len(reg)}, unique record_key={reg.record_key.nunique()}; core_bridges rows={len(cb)}")
assert len(reg) == 883 and reg.record_key.is_unique

sites = [s for _, s, _, _ in C.CORE]
genes = [g for g, _, _, _ in C.CORE]
prim = reg[reg.editing_site.isin(sites)].copy()
prim["scope"] = "primary"
prim["locus_gene"] = prim.editing_site.map({s: g for g, s, _, _ in C.CORE})
assert prim.locus_gene.notna().all()
log(f"primary records (the {len(sites)} headline editing sites): {len(prim)}")

# gene-MR representative site(s) named in core_bridges
cb["gene"] = cb["gene"].astype(str)
rep_sites = {}
for g, s, t, o in C.CORE:
    reps = set(cb[cb.gene == g].mr_rep_site)
    assert len(reps) == 1
    rep_sites[g] = reps.pop()
supp_list = []
for g, s, t, o in C.CORE:
    if rep_sites[g] != s:
        x = reg[(reg.editing_site == rep_sites[g]) & ~reg.record_key.isin(prim.record_key)].copy()
        x["scope"] = "supplementary_mr_rep_site"
        x["locus_gene"] = g
        supp_list.append(x)
        log(f"{g}: gene-MR representative site {rep_sites[g]} has {len(x)} registry record(s): {list(x.record_key)}")
supp = pd.concat(supp_list) if supp_list else prim.iloc[0:0]

# every other registry record of the same gene (by the registry 'gene' column); then check the gene-based and site-based scopes agree
done = set(prim.record_key) | set(supp.record_key)
other = reg[reg.gene.isin(genes) & ~reg.record_key.isin(done)].copy()
other["scope"] = "other_site_same_gene"
other["locus_gene"] = other.gene
recs = pd.concat([prim, supp, other], ignore_index=True)
assert recs.record_key.is_unique
gene_based = set(reg[reg.gene.isin(genes)].record_key)
assert set(recs.record_key) == gene_based, "scope must equal every registry record of the four genes"
site_based = set(reg[reg.editing_site.isin(set(recs.editing_site))].record_key)
assert site_based == gene_based, f"records at the same editing sites but another gene: {sorted(site_based - gene_based)}"
assert (recs.locus_gene == recs.gene).all(), "locus_gene must equal the registry gene column"
log(f"records in scope: {len(recs)} = registry records with gene in {genes} ({len(gene_based)}); "
    f"per scope {recs.scope.value_counts().to_dict()}; per gene {recs.groupby('locus_gene').size().to_dict()}; "
    f"distinct editing sites {recs.editing_site.nunique()}")


def edsite_lead(tissue, site):
    f = C.EDSITE / f"{tissue}.edsite.txt.gz"
    with gzip.open(f, "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for ln in fh:
            if ln.startswith(site + "\t"):
                d = dict(zip(hdr, ln.rstrip("\n").split("\t")))
                return d
    return None


rows = []


def add(var, rec, scope, gene, role, source, b38=""):
    if var in ("", None):
        return
    rows.append({"variant": var, "record_key": rec, "scope": scope, "locus_gene": gene, "role": role,
                 "source": source, "gtex_variant_id_b38": b38})


for _, r in recs.iterrows():
    ed = edsite_lead(r.tissue, r.editing_site)
    assert ed is not None, f"{r.editing_site} not in {r.tissue}.edsite"
    # integrity: registry's recorded official lead == the .edsite lead (exact)
    if r.edqtl_lead_gtex:
        assert ed["variant_id"] == r.edqtl_lead_gtex, (r.record_key, ed["variant_id"], r.edqtl_lead_gtex)
        log(f"{r.record_key}: .edsite lead {ed['variant_id']} = {ed['rs_id_dbSNP151_GRCh38p7']} (matches registry edqtl_lead_gtex)")
    else:
        log(f"{r.record_key}: .edsite lead {ed['variant_id']} = {ed['rs_id_dbSNP151_GRCh38p7']} (registry edqtl_lead_gtex is blank for this record)")
    add(ed["rs_id_dbSNP151_GRCh38p7"], r.record_key, r.scope, r.locus_gene, "edsite_lead", "official .edsite", ed["variant_id"])
    add(r.ed_lead_cis, r.record_key, r.scope, r.locus_gene, "ed_lead_cis", "registry ed_lead_cis")
    add(r.ed_lead_merged, r.record_key, r.scope, r.locus_gene, "ed_lead_merged", "registry ed_lead_merged (coloc input)")
    add(r.out_lead, r.record_key, r.scope, r.locus_gene, "out_lead", "registry out_lead (coloc input)")
    add(r.top_snp_H4, r.record_key, r.scope, r.locus_gene, "top_snp_H4", "registry top_snp_H4")
    # the gene-MR representative variant is named in the registry row itself (mr_rep_rsid); for the AF record of the RABGEF1 headline site
    # it is the only registry-named variant that core_bridges.tsv (eGFR headline records only) does not carry
    add(r.mr_rep_rsid, r.record_key, r.scope, r.locus_gene, "gene_mr_representative", "registry mr_rep_rsid")
    # tie flags
    for c in ("ed_lead_cis_ties", "ed_lead_merged_ties", "out_lead_ties"):
        if r[c] not in ("1", ""):
            log(f"  NOTE {r.record_key}: {c}={r[c]} (tied leads resolved by rsID order in registry)")

# core_bridges: all roles, joined to the headline record_key
ROLEMAP = {"edQTL lead (all cis)": "ed_lead_cis", "edQTL lead (coloc input)": "ed_lead_merged",
           "eGFR lead (coloc input)": "out_lead", "top shared-variant SNP": "top_snp_H4",
           "BUN test variant": "bun_test_variant", "gene-MR representative": "gene_mr_representative"}
for _, b in cb.iterrows():
    role = ROLEMAP[b.role]
    rk = b.headline_record
    assert rk in set(prim.record_key), rk
    # cross-check that core_bridges agrees with the registry record on the 4 lead roles
    pr = prim[prim.record_key == rk].iloc[0]
    if role in ("ed_lead_cis", "ed_lead_merged", "out_lead", "top_snp_H4"):
        assert b.rsid == pr[role], (rk, role, b.rsid, pr[role])
    add(b.rsid, rk, "primary", b.gene, role, "core_bridges.tsv")
    if role == "gene_mr_representative":
        # also attach to the supplementary rep-site record(s) if the registry names this rsID as their ed_lead_cis
        pass

# positive controls (pipeline proof; not manuscript loci)
CONTROLS = [("CONTROL|PNPLA3|rs2294915", "PNPLA3", "rs2294915"), ("CONTROL|FAM213A|rs66586255", "FAM213A", "rs66586255")]
for rk, g, v in CONTROLS:
    add(v, rk, "control", g, "control_lead", "scripts/14_coding_screen.py lead of prior positive")

vr = pd.DataFrame(rows).drop_duplicates()
vr = vr.sort_values(["scope", "locus_gene", "record_key", "role", "variant"]).reset_index(drop=True)
vr.to_csv(C.OUT / "variant_roles.tsv", sep="\t", index=False)

u = (vr.groupby("variant")
       .agg(roles=("role", lambda x: ";".join(sorted(set(x)))),
            record_keys=("record_key", lambda x: ";".join(sorted(set(x)))),
            loci=("locus_gene", lambda x: ";".join(sorted(set(x)))),
            scopes=("scope", lambda x: ";".join(sorted(set(x)))),
            gtex_variant_id_b38=("gtex_variant_id_b38", lambda x: ";".join(sorted(set(v for v in x if v)))))
       .reset_index())
u.to_csv(C.OUT / "variants_unique.tsv", sep="\t", index=False)
log(f"variant_roles rows={len(vr)}; unique variants={len(u)}")
for g in [c[0] for c in C.CORE] + ["PNPLA3", "FAM213A"]:
    x = vr[vr.locus_gene == g]
    log(f"  {g}: unique variants={x.variant.nunique()}: {sorted(x.variant.unique())}")
recs[["record_key", "scope", "locus_gene", "editing_site", "tissue", "outcome", "gene", "ensg", "H4_1e5", "tier_1e5"]].to_csv(
    C.OUT / "records_in_scope.tsv", sep="\t", index=False)
log("done")
