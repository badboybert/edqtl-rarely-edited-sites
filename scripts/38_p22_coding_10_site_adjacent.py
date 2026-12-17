"""P2.2 step 10 (observation only) - leads/proxies (r2 >= 0.8) that lie within +/-100 bp of the four core editing sites or of the
gene-MR representative sites (GRCh38).  Not a coding screen: these are sequence variants that could act on the editing event itself.
Reads coding_screen_core_pairs.tsv + the site coordinates in the editing-site ids; writes results/phase2/p22_coding/site_adjacent_variants.tsv
"""
import importlib.util
import pathlib

import pandas as pd

spec = importlib.util.spec_from_file_location("c", pathlib.Path(__file__).with_name("38_p22_coding_common.py"))
C = importlib.util.module_from_spec(spec)
spec.loader.exec_module(C)
log = C.Logger("10_site_adjacent")
P = pd.read_csv(C.OUT / "coding_screen_core_pairs.tsv", sep="\t", dtype=str, keep_default_na=False)
P = P[P.scope == "core"]
rec = pd.read_csv(C.OUT / "records_in_scope.tsv", sep="\t", dtype=str, keep_default_na=False)
cb = pd.read_csv(C.REG / "core_bridges.tsv", sep="\t", dtype=str, keep_default_na=False)
sites = {}
for r in rec.itertuples():
    sites.setdefault(r.editing_site, set()).add(r.locus_gene)
for s in cb.mr_rep_site.unique():
    sites.setdefault(s, set()).add("(gene-MR representative site)")
rows = []
for site, genes in sorted(sites.items()):
    chrom, pos = site.replace("chr", "").split("_")
    pos = int(pos)
    for r in P.itertuples():
        if r.band in ("0.6-0.8",) or not r.proxy_pos_b38_ensembl:
            continue
        pch, p0 = r.proxy_pos_b38_ensembl.split(":")[0], int(r.proxy_pos_b38_ensembl.split(":")[1].split("-")[0])
        if pch == chrom and abs(p0 - pos) <= 100:
            rows.append({"editing_site": site, "site_context": ";".join(sorted(genes)), "variant": r.proxy, "variant_pos_b38": r.proxy_pos_b38_ensembl,
                         "offset_bp": p0 - pos, "lead": r.lead, "lead_roles": r.lead_roles, "r2_with_lead": r.r2_plink_1000G_EUR, "band": r.band,
                         "var_class": r.proxy_var_class, "vep_most_severe": r.vep_most_severe})
X = pd.DataFrame(rows).drop_duplicates()
X.to_csv(C.OUT / "site_adjacent_variants.tsv", sep="\t", index=False)
log(f"{len(X)} (variant, lead) rows within +/-100 bp of a core / MR-representative editing site; sites hit: {sorted(set(X.editing_site))}")
for r in X.drop_duplicates(["editing_site", "variant"]).itertuples():
    log(f"  {r.editing_site} ({r.site_context}): {r.variant} at {r.variant_pos_b38} ({r.offset_bp:+d} bp) {r.var_class} {r.vep_most_severe}")
log("done")
