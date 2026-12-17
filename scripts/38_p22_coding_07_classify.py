"""P2.2 step 7 - classify every registry record of the four kidney-core editing sites; write the registry-ready tables.

Joins (all exact, asserted one-to-one):
  record_key (editing_site|tissue|outcome)  ->  registry/coloc_records.tsv (883 unique keys)  and  variant_roles.tsv
  lead (panel rsID)                          ->  ld_pairs.tsv (plink, 1000G EUR, GRCh37 panel)
  proxy (panel rsID)                         ->  variant_annotation.tsv (Ensembl GRCh38 VEP, allele-restricted)
  gene_id (Ensembl)                          ->  gene_standardization.tsv (HGNC) ; host test by Ensembl ID or HGNC current/previous symbol
Classes per record (r2 >= 0.8 incl. the lead itself, any lead of the record):
  host-gene protein-altering proxy | neighbor-gene protein-altering proxy | canonical splice donor/acceptor proxy |
  screened-negative ("no qualifying coding proxy detected at r2>=0.8 in 1000G EUR") | not screened.
Sub-threshold (0.6 <= r2 < 0.8) protein-altering / canonical-splice proxies are reported separately and are NOT negatives.
Includes a self-test with positive controls and five mutations that must each flip the verdict they name.

Writes results/phase2/p22_coding/: coding_screen_core_records.tsv, coding_screen_core_variants.tsv, coding_screen_core_pairs.tsv,
coding_screen_key_numbers.tsv, coding_screen_selftest.txt
"""
import copy
import importlib.util
import json
import pathlib

import pandas as pd

spec = importlib.util.spec_from_file_location("c", pathlib.Path(__file__).with_name("38_p22_coding_common.py"))
C = importlib.util.module_from_spec(spec)
spec.loader.exec_module(C)
log = C.Logger("07_classify")
THR, LOW = 0.8, 0.6
COLOC_ROLES = {"edsite_lead", "ed_lead_cis", "ed_lead_merged", "out_lead", "top_snp_H4", "bun_test_variant"}
MR_ROLES = {"gene_mr_representative"}

# ------------------------------------------------------------------ inputs
roles = pd.read_csv(C.OUT / "variant_roles.tsv", sep="\t", dtype=str, keep_default_na=False)
rec_scope = pd.read_csv(C.OUT / "records_in_scope.tsv", sep="\t", dtype=str, keep_default_na=False)
reg = pd.read_csv(C.REG / "coloc_records.tsv", sep="\t", dtype=str, keep_default_na=False)
pairs = pd.read_csv(C.OUT / "ld_pairs.tsv", sep="\t", dtype={"chr": str})
plook = pd.read_csv(C.OUT / "panel_lookup.tsv", sep="\t", dtype=str, keep_default_na=False)
va = pd.read_csv(C.OUT / "variant_annotation.tsv", sep="\t", dtype=str, keep_default_na=False)
tc = pd.read_csv(C.OUT / "vep_transcript_consequences_all.tsv", sep="\t", dtype=str, keep_default_na=False)
gs = pd.read_csv(C.OUT / "gene_standardization.tsv", sep="\t", dtype=str, keep_default_na=False)
overlap = json.loads((C.OUT / "editing_site_gene_overlap.json").read_text())
assert reg.record_key.is_unique and va.variant.is_unique and gs.ensembl_gene_id.is_unique
for c in ("is_PA", "is_splice_canonical", "is_near_splice", "is_NMD", "allele_applicable"):
    tc[c] = tc[c] == "True"
gs_i = gs.set_index("ensembl_gene_id")
va_i = va.set_index("variant")
PRIM = va_i.ens_primary_name.to_dict()
# independent annotation (RefSeq via UCSC) and the supplementary Ensembl-LD reader
_u = pd.read_csv(C.OUT / "ucsc_refseq_crosscheck.tsv", sep="\t", dtype=str, keep_default_na=False)
assert _u.variant.is_unique
UCSC = {r.variant: (r.ucsc_refseq_protein_altering_for_panel_alleles == "True") for r in _u.itertuples()}
_e = pd.read_csv(C.OUT / "ensembl_ld_pairs.tsv", sep="\t")
ENS_R2 = {(r.lead, r.ens_proxy_canon): r.r2 for r in _e.dropna(subset=["ens_proxy_canon"]).itertuples()}
ENS_ST = pd.read_csv(C.OUT / "ensembl_ld_vs_plink_summary.tsv", sep="\t", dtype=str, keep_default_na=False)
ENS_ONLY = pd.read_csv(C.OUT / "ensembl_ld_only_variants.tsv", sep="\t", keep_default_na=False)
ENS_ONLY["PA_consequence"] = ENS_ONLY.PA_consequence.map({True: True, "True": True, False: False, "False": False}).fillna(False)
for _c in ("PA_on_canonical_or_MANE", "PA_on_protein_coding_nonNMD"):
    ENS_ONLY[_c] = ENS_ONLY[_c].map({True: True, "True": True, False: False, "False": False})      # blank -> NaN (not a PA row)
ENS_ONLY["PA_transcripts"] = ENS_ONLY.PA_transcripts.fillna("")
RS14_LD = pd.read_csv(C.OUT / "ensembl_ld_rs143510625_vs_leads.tsv", sep="\t")
_rel = json.loads((C.OUT / "ensembl_release_info.json").read_text())
ENS_REL = _rel["grch38"]["data"]["releases"][0]
assert _rel["grch37"]["data"]["releases"][0] == ENS_REL, "GRCh37 and GRCh38 Ensembl servers on different releases"
_pp = pd.read_csv(C.OUT / "ld_verify" / "panel_properties_by_chr.tsv", sep="\t")
PANEL_MAF_FLOOR = float(_pp.maf_min.min())
assert int(_pp.n_non_snp_alleles.sum()) == 0, "panel is expected to be SNP-only (02b V4)"
N_PANEL = sum(1 for _ in open(C.PANEL.format(chr=1) + ".fam"))
PANEL_SCOPE = (f"1000G EUR Phase3 plink panel (GRCh37, {N_PANEL} samples) is SNP-only with MAF>={PANEL_MAF_FLOOR:.4f}: indel and rarer proxies are not "
               f"represented; indel proxies were assessed only within +/-250 kb and only by Ensembl LD (supplementary, not part of the label)")
inpanel = set(plook[plook.in_panel == "True"].variant)

# every proxy and lead in the pair table must have exactly one annotation row (one-to-one join)
assert set(pairs.proxy) <= set(va_i.index) and set(pairs.lead) <= set(va_i.index)
log(f"join check: {pairs.proxy.nunique()} distinct proxies and {pairs.lead.nunique()} leads all present exactly once in variant_annotation")

# ------------------------------------------------------------------ records (exact record_key membership in the registry)
rec_scope = rec_scope.merge(reg[["record_key", "coding_screen", "antisense_status", "kidney_cortex_status"]], on="record_key", how="left",
                            validate="one_to_one", indicator=True)
assert (rec_scope._merge == "both").all(), "a record in scope is not in the registry (exact key join failed)"
rec_scope = rec_scope.drop(columns="_merge")
assert (rec_scope.coding_screen == "not screened").all(), "registry already carries a coding label for a core record"
core_keys = list(rec_scope.record_key)
roles_core = roles[roles.record_key.isin(core_keys)]
assert set(roles_core.record_key) == set(core_keys)
log(f"records in scope: {len(core_keys)} = every registry record of the four core genes; per scope {rec_scope.scope.value_counts().to_dict()}; "
    f"per gene {rec_scope.groupby('locus_gene').size().to_dict()}")
SITEPOS = {s: int(s.split("_")[1]) for s in rec_scope.editing_site}
BORDER = 0.03        # pairs with |r2 - 0.8| <= 0.03 are flagged as borderline (estimator / reference-sample sensitivity)


def site_distance(gene_id, site):
    """bp from the editing site (GRCh38) to the nearest edge of the gene body; 0 if the site lies inside the gene; None if the gene
    is on another chromosome or has no coordinates."""
    if gene_id not in gs_i.index:
        return None
    g = gs_i.loc[gene_id]
    if str(g.chr_b38) != site.split("_")[0].replace("chr", "") or not g.start_b38:
        return None
    pos = SITEPOS[site]
    a, b = int(g.start_b38), int(g.end_b38)
    return 0 if a <= pos <= b else min(abs(pos - a), abs(pos - b))


# ------------------------------------------------------------------ gene helpers
def host_ids_for(symbol, registry_ensg):
    ids = set(gs[(gs.hgnc_symbol_current == symbol) | gs.hgnc_previous_symbols.apply(lambda x: symbol in x.split(";"))].ensembl_gene_id)
    if registry_ensg:
        ids.add(registry_ensg)
    return ids


def std_symbol(gid, fallback=""):
    r = gs_i.loc[gid] if gid in gs_i.index else None
    if r is None:
        return fallback or gid
    return r.hgnc_symbol_current or (f"{r.ensembl_display_name}*" if r.ensembl_display_name else (fallback or gid))


def build_hits(restrict_alleles=True):
    """variant -> list of hit dicts, one per (gene, kind); kind in {PA, SPLICE_CANONICAL}."""
    t = tc[tc.allele_applicable] if restrict_alleles else tc
    out = {}
    for flag, kind, terms in (("is_PA", "PA", C.PA_TERMS), ("is_splice_canonical", "SPLICE_CANONICAL", C.SPLICE_CANON)):
        sub = t[t[flag]]
        for (v, g), grp in sub.groupby(["variant", "gene_id"]):
            out.setdefault(v, []).append({
                "gene_id": g, "gene_symbol": std_symbol(g, grp.gene_symbol_vep.iloc[0]), "kind": kind,
                "terms": ";".join(sorted(set(";".join(grp.consequence_terms).split(";")) & terms)),
                "aa": ";".join(sorted({f"{r.amino_acids}@{r.variant_allele}" for r in grp.itertuples() if r.amino_acids})),
                "protein_coding_nonNMD": bool(((grp.biotype == "protein_coding") & ~grp.is_NMD).any()),
                "canonical_or_MANE": bool(((grp.canonical == "1") | (grp.mane_select != "")).any())})
    return out


HITS = build_hits(True)
HITS_UNRESTRICTED = build_hits(False)


def classify(leads, pair_df, hits, host, thr=THR, panel_set=inpanel, lowthr=LOW):
    """leads: list of (lead, roles_str).  Returns dict with qualifying and sub-threshold hit lists + coverage."""
    res = {"hits": [], "sub": [], "coverage": []}
    for lead, rl in leads:
        if lead in panel_set:
            pp = pair_df[pair_df.lead == lead]
            nprox = int(((pp.proxy != lead) & (pp.r2 >= thr)).sum())
            nsub = int(((pp.r2 >= lowthr) & (pp.r2 < thr)).sum())
            res["coverage"].append({"lead": lead, "roles": rl, "in_panel": True, "n_proxies_ge_thr": nprox, "n_proxies_sub": nsub})
            rows = list(zip(pp.proxy, pp.r2))
        else:
            res["coverage"].append({"lead": lead, "roles": rl, "in_panel": False, "n_proxies_ge_thr": None, "n_proxies_sub": None})
            rows = [(lead, float("nan"))]          # annotated alone
        for v, r2 in rows:
            for h in hits.get(v, []):
                d = dict(h, lead=lead, lead_roles=rl, proxy=v, r2=r2, is_lead_itself=(v == lead),
                         gene_class="host" if h["gene_id"] in host else "neighbor")
                if lead in panel_set and r2 < thr:
                    res["sub"].append(d)
                else:
                    res["hits"].append(d)
    return res


def label(res):
    hs = res["hits"]
    st = []
    if any(h["kind"] == "PA" and h["gene_class"] == "host" for h in hs):
        st.append("positive_host")
    if any(h["kind"] == "PA" and h["gene_class"] == "neighbor" for h in hs):
        st.append("positive_neighbor")
    if any(h["kind"] == "SPLICE_CANONICAL" for h in hs):
        st.append("positive_splice_canonical")
    return ";".join(st) if st else "screened_negative"


# ------------------------------------------------------------------ self-test (positive controls + mutations)
ST = []


def T(name, ok, detail=""):
    ST.append(f"{'PASS' if ok else 'FAIL'}  {name}  {detail}")
    log(ST[-1])
    assert ok, f"self-test failed: {name} {detail}"


ctrl = {}
for gene, lead in (("PNPLA3", "rs2294915"), ("FAM213A", "rs66586255")):
    host = host_ids_for(gene, "")
    r = classify([(lead, "control_lead")], pairs, HITS, host)
    ctrl[gene] = (r, host)
    T(f"control {gene}/{lead}: host-gene PA proxy detected at r2>=0.8", label(r) == "positive_host" or "positive_host" in label(r),
      f"label={label(r)}; host ids={sorted(host)}; hits={[(h['proxy'], round(h['r2'], 3), h['gene_symbol']) for h in r['hits'] if h['gene_class'] == 'host']}")
T("control FAM213A resolves to PRXL2A through the HGNC previous symbol (alias-aware host test)",
  "ENSG00000122378" in ctrl["FAM213A"][1] and std_symbol("ENSG00000122378") == "PRXL2A")

# the mutation tests run on the real ALDOA / CELA2B records, so they are defined after the real classification below
# ------------------------------------------------------------------ real classification
rows_rec, all_hits, all_sub, all_cov = [], [], [], []
for r in rec_scope.itertuples():
    rl = roles_core[roles_core.record_key == r.record_key]
    lead_roles = rl.groupby("variant").role.apply(lambda x: ";".join(sorted(set(x)))).to_dict()
    leads = sorted(lead_roles.items())
    host = host_ids_for(r.locus_gene, r.ensg)
    full = classify(leads, pairs, HITS, host)
    coloc = classify([(v, ro) for v, ro in leads if set(ro.split(";")) & COLOC_ROLES], pairs, HITS, host)
    mrs = classify([(v, ro) for v, ro in leads if set(ro.split(";")) & MR_ROLES], pairs, HITS, host)
    lab = label(full)
    cov = full["coverage"]
    n_out = [c["lead"] for c in cov if not c["in_panel"]]
    for h in full["hits"]:
        all_hits.append(dict(h, record_key=r.record_key))
    for h in full["sub"]:
        all_sub.append(dict(h, record_key=r.record_key))
    for c in cov:
        all_cov.append(dict(c, record_key=r.record_key))

    def fmt(h):
        flag = "" if h["protein_coding_nonNMD"] else " [NMD/non-coding transcript only]"
        flag += "" if h["canonical_or_MANE"] else " [not on canonical/MANE transcript]"
        u = UCSC.get(h["proxy"])
        if h["kind"] == "PA" and u is not None:
            flag += " [RefSeq/UCSC: " + ("protein-altering confirmed" if u else "not confirmed") + "]"
        e2 = ENS_R2.get((h["lead"], PRIM.get(h["proxy"], h["proxy"])))
        e2t = "" if e2 is None else f" (Ensembl-LD r2={e2:.3f})"
        return f"{h['gene_symbol']}({h['gene_id']}):{h['aa'] or h['terms']}:{h['proxy']}{' (lead itself)' if h['is_lead_itself'] else ''}:r2={h['r2']:.3f}{e2t}:via {h['lead']}[{h['lead_roles']}]{flag}"

    def gene_list(hs, cls):
        return sorted({f"{h['gene_symbol']} ({h['gene_id']})" for h in hs if h["gene_class"] == cls and h["kind"] == "PA"})

    neigh = gene_list(full["hits"], "neighbor")
    label_txt = []
    if "positive_host" in lab:
        label_txt.append("host-gene coding proxy (r2>=0.8)")
    if "positive_neighbor" in lab:
        label_txt.append("neighbor-gene coding proxy (r2>=0.8): " + ", ".join(neigh))
    if "positive_splice_canonical" in lab:
        label_txt.append("canonical splice donor/acceptor proxy (r2>=0.8)")
    if lab == "screened_negative":
        label_txt.append("screened: no qualifying coding proxy detected at r2>=0.8 in 1000G EUR")
    # ---- FIX R1: role-qualified label (coloc-side leads vs gene-MR representative), borderline pairs, neighbour distances, standardised ENSG
    def _hs(h):
        r2t = "lead itself, not in panel" if h["r2"] != h["r2"] else f"r2={h['r2']:.3f}"
        return f"{h['gene_symbol']} {h['aa'] or h['terms']} ({h['proxy']}) {r2t} via {h['lead']}"

    def _group_text(tag, glist, res):
        if not glist:
            return f"{tag}: n/a (no lead with this role in this record)"
        lb = label(res)
        t = f"{tag} [{', '.join(v for v, _ in glist)}]: "
        t += ("no qualifying coding proxy detected at r2>=0.8" if lb == "screened_negative"
              else lb.replace(";", "+") + " -> " + "; ".join(_hs(h) for h in res["hits"]))
        if res["sub"]:
            t += "; sub-threshold 0.6<=r2<0.8 (not negatives): " + "; ".join(_hs(h) for h in sorted(res["sub"], key=lambda z: -z["r2"]))
        return t
    coloc_leads = [(v, ro) for v, ro in leads if set(ro.split(";")) & COLOC_ROLES]
    mr_leads = [(v, ro) for v, ro in leads if set(ro.split(";")) & MR_ROLES]
    role_txt = _group_text("coloc-side leads", coloc_leads, coloc) + " || " + _group_text("gene-MR representative", mr_leads, mrs)
    border = [h for h in (full["hits"] + full["sub"]) if (not h["is_lead_itself"]) and abs(h["r2"] - THR) <= BORDER]
    border_txt = " | ".join(f"{_hs(h)} [{'>=0.8' if h['r2'] >= THR else '<0.8'}; borderline]" for h in sorted(border, key=lambda z: z["r2"]))
    nd = {}
    for h in full["hits"]:
        if h["gene_class"] == "neighbor" and h["kind"] == "PA":
            nd[h["gene_symbol"]] = site_distance(h["gene_id"], r.editing_site)
    nd_txt = "; ".join(f"{k}: " + ("n/a" if v is None else (f"{v:,} bp" if v else "0 bp (site inside gene)")) for k, v in sorted(nd.items()))
    std_ids = sorted(g_ for g_ in host if g_ in gs_i.index and gs_i.loc[g_, "hgnc_symbol_current"] == r.locus_gene)
    assert len(std_ids) == 1, (r.record_key, std_ids, sorted(host))
    ens_std = std_ids[0]
    if not r.ensg:
        ens_status = "blank in registry"
    elif r.ensg == ens_std:
        ens_status = "registry ENSG equals the HGNC-standard Ensembl gene ID"
    else:
        _e = gs_i.loc[r.ensg] if r.ensg in gs_i.index else None
        ens_status = (f"registry ENSG {r.ensg} is not the HGNC-standard ID for {r.locus_gene} "
                      f"(Ensembl: '{(_e.ensembl_description if _e is not None else '')}', {(_e.ensembl_biotype if _e is not None else '')}, no HGNC record)")
    # FIX R1: "complete" overstated what was excluded; the text now states ONLY that every lead is in the panel and what the panel cannot see
    covtxt = (f"leads_in_panel: all {len(cov)} of {len(cov)}; {PANEL_SCOPE}" if not n_out else
              f"incomplete ({len(n_out)} of {len(cov)} leads not in panel: {', '.join(n_out)}; annotated alone); {PANEL_SCOPE}")
    # ---- supplementary Ensembl-LD reader (not part of the primary label)
    rec_leads = [c["lead"] for c in cov]
    ens_stat = ENS_ST[ENS_ST.lead.isin(rec_leads)]
    no_ld = list(ens_stat[ens_stat.ensembl_ld_status != "LD returned"].lead)
    eo = ENS_ONLY[ENS_ONLY.lead.isin(rec_leads) & (ENS_ONLY.r2_ensembl >= THR)]
    eo_pa = eo[eo.PA_consequence == True]
    def _q(x):
        if x.PA_on_canonical_or_MANE is True:
            return "PA on canonical/MANE transcript"
        if x.PA_on_canonical_or_MANE is False:
            return "PA ONLY on non-canonical, non-MANE transcript(s)" + (f" [{x.PA_transcripts}]" if x.PA_transcripts else "")
        return "canonical/MANE status not assessed"
    eo_txt = " | ".join(f"{x.current_name} ({x.var_class}; as {x.ens_proxy_as_returned}) r2={x.r2_ensembl:.3f} via {x.lead}: {x.PA_detail} [{_q(x)}]" for x in eo_pa.itertuples())
    sup_cov = (f"Ensembl 1000G-EUR LD (+/-250 kb) returned for {len(rec_leads) - len(no_ld)} of {len(rec_leads)} leads"
               + (f"; no LD returned (not assessed) for {', '.join(no_ld)}" if no_ld else ""))
    if "rs143510625" in no_ld and not RS14_LD.empty:
        sup_cov += ("; rs143510625 (current name rs71572167, a 32-bp indel) does appear as a proxy of "
                    + ", ".join(f"{x.panel_lead} (r2={x.r2:.3f})" for x in RS14_LD.itertuples()))
    ov_ids = {o["id"] for o in overlap.get(r.editing_site, [])}
    ov_strand = {o["id"]: ("+" if o["strand"] == 1 else "-") for o in overlap.get(r.editing_site, [])}
    sup_genes = sorted({(x.PA_detail.split(":")[0].split("|")[1], x.PA_detail.split(":")[0].split("|")[0]) for x in eo_pa.itertuples()})

    def _gene_q(gid):
        xs = [x for x in eo_pa.itertuples() if x.PA_detail.split(":")[0].split("|")[0] == gid]
        on_canon = any(x.PA_on_canonical_or_MANE is True for x in xs)
        return "protein-altering on a canonical/MANE transcript" if on_canon else "protein-altering ONLY on non-canonical, non-MANE transcript(s)"
    sup_lab = "supplementary: no additional PA proxy from Ensembl-LD-only variants at r2>=0.8" if len(eo_pa) == 0 else \
        "supplementary: additional neighbor-gene PA proxy from Ensembl-LD-only variant(s): " + ", ".join(
            f"{sym} ({gid}) - {_gene_q(gid)}{' - gene overlaps this editing site (' + ov_strand[gid] + ' strand)' if gid in ov_ids else ''}" for sym, gid in sup_genes)
    rows_rec.append({
        "record_key": r.record_key, "scope": r.scope, "editing_site": r.editing_site, "tissue": r.tissue, "outcome": r.outcome,
        "gene_registry": r.gene, "ensg_registry": r.ensg,
        "ensg_standardised": ens_std, "hgnc_symbol_current": gs_i.loc[ens_std, "hgnc_symbol_current"],
        "hgnc_aliases_and_previous": ";".join(x for x in (gs_i.loc[ens_std, "hgnc_alias_symbols"], gs_i.loc[ens_std, "hgnc_previous_symbols"]) if x),
        "ensg_registry_status": ens_status, "ensg_other_ids_for_gene": ";".join(sorted(host - {ens_std})),
        "host_ensembl_ids_used": ";".join(sorted(host)), "host_hgnc_symbol": std_symbol(ens_std),
        "H4_1e5": r.H4_1e5, "tier_1e5": r.tier_1e5,
        "registry_coding_screen_before": r.coding_screen,
        "coding_screen_status": lab, "coding_screen_label": "; ".join(label_txt), "coding_screen_label_by_role": role_txt,
        "ld_coverage": covtxt, "n_leads": len(cov), "n_leads_in_panel": sum(c["in_panel"] for c in cov),
        "leads_with_roles": " | ".join(f"{c['lead']}[{c['roles']}]" for c in cov),
        "per_lead_coverage": " | ".join(f"{c['lead']}: in_panel={'Y' if c['in_panel'] else 'N'}, proxies_r2>=0.8={c['n_proxies_ge_thr'] if c['in_panel'] else 'NA (not in panel)'}, "
                                        f"proxies_0.6-0.8={c['n_proxies_sub'] if c['in_panel'] else 'NA (not in panel)'}" for c in cov),
        "host_PA_proxies": " | ".join(fmt(h) for h in full["hits"] if h["gene_class"] == "host" and h["kind"] == "PA"),
        "neighbor_PA_proxies": " | ".join(fmt(h) for h in full["hits"] if h["gene_class"] == "neighbor" and h["kind"] == "PA"),
        "neighbor_genes": "; ".join(neigh), "neighbor_gene_distance_to_editing_site_bp": nd_txt,
        "borderline_pairs_within_0.03_of_0.8": border_txt,
        "neighbor_genes_overlapping_editing_site": "; ".join(sorted({
            f"{o['symbol'] or o['id']}" for o in overlap.get(r.editing_site, []) for h in full["hits"]
            if h["gene_class"] == "neighbor" and h["gene_id"] == o["id"]})),
        "splice_canonical_proxies": " | ".join(fmt(h) for h in full["hits"] if h["kind"] == "SPLICE_CANONICAL"),
        "status_coloc_side_roles": label(coloc), "status_gene_mr_representative_role": label(mrs) if any(set(ro.split(";")) & MR_ROLES for _, ro in leads) else "n/a (no gene-MR role in this record)",
        "subthreshold_0.6_0.8_PA_or_splice_proxies": " | ".join(fmt(h) for h in sorted(full["sub"], key=lambda z: -z["r2"])),
        "n_subthreshold_hits": len(full["sub"]),
        "PA_hits_ge0.8_n_total": sum(h["kind"] == "PA" for h in full["hits"]),
        "PA_hits_ge0.8_on_canonical_or_MANE": sum(h["kind"] == "PA" and h["canonical_or_MANE"] for h in full["hits"]),
        "PA_hits_ge0.8_confirmed_by_RefSeq_UCSC": sum(h["kind"] == "PA" and bool(UCSC.get(h["proxy"])) for h in full["hits"]),
        "supplementary_ensembl_ld_coverage": sup_cov,
        "supplementary_ensembl_ld_only_pairs_ge0.8": int(len(eo)),
        "supplementary_ensembl_ld_only_PA_proxies": eo_txt,
        "supplementary_label": sup_lab,
        "coding_screen_variant_driving_label": ";".join(sorted({h["proxy"] for h in full["hits"] if h["kind"] in ("PA", "SPLICE_CANONICAL")})),
        "registry_note": f"Screened by exact record_key; variants = all registry/core_bridges/.edsite leads of the record; 1000G EUR (GRCh37 plink panel, {N_PANEL} samples), "
                         f"SNP-only MAF>={PANEL_MAF_FLOOR:.4f}; r2 = unphased genotype-correlation r^2 (plink 1.9 --r2; recomputed from the .bed in numpy), which can differ from "
                         f"EM-haplotype or phased-reference r2 by a few hundredths near the 0.8 threshold (see borderline column); VEP Ensembl release {ENS_REL} GRCh38, "
                         f"panel-allele-restricted. A negative means 'no qualifying coding proxy detected', not 'coding confounding excluded'."})
REC = pd.DataFrame(rows_rec)
assert REC.record_key.is_unique and len(REC) == len(core_keys)

# ------------------------------------------------------------------ independent re-derivation (merge path, no classify())
pa_var = {v for v, hl in HITS.items() if any(h["kind"] == "PA" for h in hl)}
for r in rec_scope.itertuples():
    leads = set(roles_core[roles_core.record_key == r.record_key].variant)
    m = pairs[pairs.lead.isin(leads) & (pairs.r2 >= THR) & pairs.proxy.isin(pa_var)]
    alone = {v for v in leads if v not in inpanel and v in pa_var}
    indep = set(zip(m.lead, m.proxy)) | {(v, v) for v in alone}
    mine = {(h["lead"], h["proxy"]) for h in all_hits if h["record_key"] == r.record_key and h["kind"] == "PA"}
    T(f"independent merge-path reproduces PA lead-proxy pairs for {r.record_key}", indep == mine, f"n={len(mine)}")

# ------------------------------------------------------------------ mutations: each must flip the verdict it names
by = REC.set_index("record_key")
# ---- FIX R1 self-tests (scope, standardised ENSG, supplementary transcript qualifier)
T("scope: screened records == every registry record of the four core genes (derived from registry/coloc_records.tsv, not hard-coded)",
  set(REC.record_key) == set(reg[reg.gene.isin([g for g, _, _, _ in C.CORE])].record_key), f"n={len(REC)}")
T("every record has a status in the vocabulary (none left not screened)", REC.coding_screen_status.str.len().gt(0).all() and
  all(set(x.split(";")) <= {"screened_negative", "positive_host", "positive_neighbor", "positive_splice_canonical"} for x in REC.coding_screen_status))
_want = {"RABGEF1": "ENSG00000154710", "DNASE1": "ENSG00000213918", "ALDOA": "ENSG00000149925", "CELA2B": "ENSG00000215704"}
T("ensg_standardised equals the HGNC-standard Ensembl ID in every record (RABGEF1 legacy ENSG00000284461 and blank DNASE1 ENSG replaced)",
  all(_want[r_.gene_registry] == r_.ensg_standardised for r_ in REC.itertuples()),
  f"{REC.groupby('gene_registry').ensg_standardised.agg(lambda x: ';'.join(sorted(set(x)))).to_dict()}")
_cs = by.loc["chr1_15490612|Pancreas|eGFR", "supplementary_label"]
T("supplementary CASP9 call carries the transcript qualifier (non-canonical, non-MANE only)", "CASP9" in _cs and "ONLY on non-canonical" in _cs, _cs)
ald = "chr16_30068553|Artery-Tibial|eGFR"
cel = "chr1_15490612|Pancreas|eGFR"
ald_leads = sorted(roles_core[roles_core.record_key == ald].groupby("variant").role.apply(lambda x: ";".join(sorted(set(x)))).to_dict().items())
cel_leads = sorted(roles_core[roles_core.record_key == cel].groupby("variant").role.apply(lambda x: ";".join(sorted(set(x)))).to_dict().items())
ald_host = host_ids_for("ALDOA", "ENSG00000149925")
cel_host = host_ids_for("CELA2B", "ENSG00000215704")
T("baseline ALDOA label unchanged by re-running classify()", label(classify(ald_leads, pairs, HITS, ald_host)) == by.loc[ald, "coding_screen_status"])
assert by.loc[ald, "coding_screen_status"] != "screened_negative", "ALDOA expected positive for the mutation tests to be meaningful"
# M1 threshold: r2(rs114588746, rs11864149)=0.987 -> at 0.99 the ALDOA verdict must become negative
m1 = label(classify(ald_leads, pairs, HITS, ald_host, thr=0.99))
T("M1 threshold 0.99 flips ALDOA to screened_negative", m1 == "screened_negative", f"{by.loc[ald, 'coding_screen_status']} -> {m1}")
# M2 drop the one decisive pair
pd_drop = pairs[~pairs.proxy.isin(["rs11864149"])]
m2 = label(classify(ald_leads, pd_drop, HITS, ald_host))
T("M2 deleting the rs11864149 pairs flips ALDOA to screened_negative", m2 == "screened_negative", f"-> {m2}")
# M3 host definition
m3 = label(classify(ald_leads, pairs, HITS, ald_host | {"ENSG00000149930"}))
T("M3 declaring TAOK2 (ENSG00000149930) a host gene turns ALDOA neighbor-positive into host-positive", "positive_host" in m3 and "positive_neighbor" not in m3, f"-> {m3}")
# M4 allele restriction
m4a = classify(cel_leads, pairs, HITS, cel_host)
m4b = classify(cel_leads, pairs, HITS_UNRESTRICTED, cel_host)
g4a = {h["gene_symbol"] for h in m4a["hits"] if h["kind"] == "PA"}
g4b = {h["gene_symbol"] for h in m4b["hits"] if h["kind"] == "PA"}
T("M4 removing the panel-allele restriction adds DNAJC16 (rs2236215, multi-allelic) to the CELA2B record", "DNAJC16" not in g4a and "DNAJC16" in g4b,
  f"restricted={sorted(g4a)}; unrestricted={sorted(g4b)}")
# M5 exact-key join must refuse a corrupted key
try:
    bad = rec_scope.copy()
    bad.loc[0, "record_key"] = bad.loc[0, "record_key"] + "x"
    bad.merge(reg[["record_key"]], on="record_key", how="left", validate="one_to_one", indicator=True).pipe(lambda d: (d._merge == "both").all() or (_ for _ in ()).throw(AssertionError("exact join failed")))
    T("M5 corrupted record_key is rejected by the exact join", False)
except AssertionError:
    T("M5 corrupted record_key is rejected by the exact join", True)
# M6 not-in-panel lead is annotated alone and flagged incomplete
m6 = REC.set_index("record_key").loc[cel, "ld_coverage"]
T("M6 CELA2B record reports incomplete LD coverage for rs143510625", "incomplete" in m6 and "rs143510625" in m6, m6)
(C.OUT / "coding_screen_selftest.txt").write_text("\n".join(ST) + "\n")

# ------------------------------------------------------------------ pair-level and variant-level tables
lead_role = roles_core.groupby("variant").agg(lead_roles=("role", lambda x: ";".join(sorted(set(x)))),
                                              record_keys=("record_key", lambda x: ";".join(sorted(set(x)))),
                                              locus_gene=("locus_gene", lambda x: ";".join(sorted(set(x))))).reset_index()
assert lead_role.variant.is_unique and not lead_role.locus_gene.str.contains(";").any(), "a lead belongs to more than one locus"
# add the controls (pipeline proof) as their own rows, flagged
ctl_roles = roles[roles.scope == "control"].groupby("variant").agg(lead_roles=("role", "first"), record_keys=("record_key", "first"),
                                                                    locus_gene=("locus_gene", "first")).reset_index()
lead_role = pd.concat([lead_role, ctl_roles], ignore_index=True)
lrole = lead_role.set_index("variant")
locus_of_lead = lrole.locus_gene.to_dict()
host_by_locus = {g: host_ids_for(g, "") | ({e for e in rec_scope[rec_scope.locus_gene == g].ensg if e}) for g in set(lead_role.locus_gene)}


def hit_text(v, locus):
    hl = HITS.get(v, [])
    return ";".join(f"{h['kind']}:{h['gene_symbol']}({h['gene_id']}):{'host' if h['gene_id'] in host_by_locus[locus] else 'neighbor'}:{h['aa'] or h['terms']}" for h in hl)


SCOPE = lambda loc: "pipeline_control (not a manuscript locus)" if loc in ("PNPLA3", "FAM213A") else "core"
prow = []
for p in pairs.itertuples():
    loc = locus_of_lead[p.lead]
    a = va_i.loc[p.proxy]
    prow.append({"scope": SCOPE(loc), "locus_gene": loc, "lead": p.lead, "lead_roles": lrole.loc[p.lead, "lead_roles"], "lead_record_keys": lrole.loc[p.lead, "record_keys"],
                 "lead_in_panel": True, "proxy": p.proxy, "is_lead_itself": p.proxy == p.lead, "r2_plink_1000G_EUR": round(p.r2, 6),
                 "band": "self" if p.proxy == p.lead else (">=0.8" if p.r2 >= THR else "0.6-0.8"),
                 "proxy_bp_b37_panel": p.proxy_bp, "proxy_pos_b38_ensembl": a.ens_b38_pos, "proxy_ens_primary_name": a.ens_primary_name,
                 "proxy_var_class": a.ens_var_class, "vep_most_severe": a.ens_most_severe_vep,
                 "PA_or_canonical_splice_hits_panel_alleles": hit_text(p.proxy, loc), "near_splice": a.near_splice_genes,
                 "ensembl_ld_r2_same_pair": ENS_R2.get((p.lead, PRIM.get(p.proxy, p.proxy)), float("nan"))})
for v in sorted(set(lead_role.variant) - inpanel):
    loc = locus_of_lead[v]
    a = va_i.loc[v]
    prow.append({"scope": SCOPE(loc), "locus_gene": loc, "lead": v, "lead_roles": lrole.loc[v, "lead_roles"], "lead_record_keys": lrole.loc[v, "record_keys"],
                 "lead_in_panel": False, "proxy": v, "is_lead_itself": True, "r2_plink_1000G_EUR": float("nan"),
                 "band": "annotated alone (not in panel)", "proxy_bp_b37_panel": "", "proxy_pos_b38_ensembl": a.ens_b38_pos,
                 "proxy_ens_primary_name": a.ens_primary_name, "proxy_var_class": a.ens_var_class, "vep_most_severe": a.ens_most_severe_vep,
                 "PA_or_canonical_splice_hits_panel_alleles": hit_text(v, loc), "near_splice": a.near_splice_genes, "ensembl_ld_r2_same_pair": float("nan")})
PAIRS = pd.DataFrame(prow)
assert not PAIRS.duplicated(["lead", "proxy"]).any()
PAIRS.to_csv(C.OUT / "coding_screen_core_pairs.tsv", sep="\t", index=False)

# variant table: one row per distinct variant (lead or proxy at r2>=0.6)
vrows = []
for v, g in PAIRS.groupby("proxy"):
    a = va_i.loc[v]
    ge = g[g.band.isin([">=0.8", "self", "annotated alone (not in panel)"])]
    gl = g[g.band == "0.6-0.8"]
    isl = v in lrole.index
    vrows.append({"scope": ";".join(sorted({SCOPE(x) for x in g.locus_gene})), "variant": v, "ens_primary_name": a.ens_primary_name, "ens_id_resolution": a.ens_resolution, "var_class": a.ens_var_class,
                  "in_panel": a.in_panel, "panel_bp_b37": a.panel_bp_b37, "panel_alleles_fwd": a.panel_alleles_fwd, "pos_b38_ensembl": a.ens_b38_pos,
                  "ens_b38_allele_string": a.ens_b38_alleles, "panel_pos_matches_ens_b37": a.panel_pos_matches_ens_b37, "allele_check": a.allele_check,
                  "is_lead": isl, "lead_roles": lrole.loc[v, "lead_roles"] if isl else "", "lead_record_keys": lrole.loc[v, "record_keys"] if isl else "",
                  "loci": ";".join(sorted(set(g.locus_gene))),
                  "proxy_of_ge0.8": ";".join(f"{r.lead}:{r.r2_plink_1000G_EUR:.3f}" for r in ge[ge.band == ">=0.8"].itertuples()),
                  "proxy_of_0.6_0.8": ";".join(f"{r.lead}:{r.r2_plink_1000G_EUR:.3f}" for r in gl.itertuples()),
                  "max_r2_to_any_lead_excluding_self": (g[g.band.isin([">=0.8", "0.6-0.8"])].r2_plink_1000G_EUR.max() if (g.band.isin([">=0.8", "0.6-0.8"])).any() else float("nan")),
                  "vep_most_severe": a.ens_most_severe_vep, "PA_genes_panel_alleles": a.PA_genes, "PA_terms": a.PA_terms, "PA_amino_acids": a.PA_amino_acids,
                  "PA_on_protein_coding_nonNMD": a.PA_on_protein_coding_nonNMD_transcript, "PA_on_canonical_or_MANE": a.PA_on_canonical_or_MANE_transcript,
                  "splice_canonical_genes": a.splice_canonical_genes, "near_splice_genes": a.near_splice_genes, "near_splice_terms": a.near_splice_terms,
                  "refseq_ucsc_PA_for_panel_alleles": UCSC.get(v)})
VAR = pd.DataFrame(vrows)
assert VAR.variant.is_unique
# gene standardisation carried on the variant rows
def gene_std(pa_genes):
    out = []
    for item in [x for x in pa_genes.split(";") if x]:
        gid = item.split("|")[0]
        r = gs_i.loc[gid] if gid in gs_i.index else None
        out.append(f"{gid}={std_symbol(gid, item.split('|')[1])}" + (f" (aliases: {r.hgnc_alias_symbols}; previous: {r.hgnc_previous_symbols})" if r is not None and (r.hgnc_alias_symbols or r.hgnc_previous_symbols) else ""))
    return " ; ".join(out)
VAR["PA_genes_standardised_ensembl_id=hgnc_symbol"] = VAR.PA_genes_panel_alleles.apply(gene_std)
VAR = VAR.sort_values(["loci", "is_lead", "max_r2_to_any_lead_excluding_self"], ascending=[True, False, False])
VAR.to_csv(C.OUT / "coding_screen_core_variants.tsv", sep="\t", index=False)
REC.to_csv(C.OUT / "coding_screen_core_records.tsv", sep="\t", index=False)

# ------------------------------------------------------------------ key numbers (every number quoted in FINDINGS comes from here)
K = []


def key(claim, value, file, where):
    K.append({"claim": claim, "value": value, "output_file": file, "row_or_column": where})


key("registry records screened (= every registry record of the four core genes)", int(len(REC)), "coding_screen_core_records.tsv", "rows")
for _sc, _n in REC.scope.value_counts().items():
    key(f"  records with scope = {_sc}", int(_n), "coding_screen_core_records.tsv", f"scope == {_sc}")
for _g, _n in REC.groupby("gene_registry").size().items():
    key(f"  records for gene {_g}", int(_n), "coding_screen_core_records.tsv", f"gene_registry == {_g}")
key("distinct editing sites covered", int(REC.editing_site.nunique()), "coding_screen_core_records.tsv", "editing_site")
for _st, _n in REC.coding_screen_status.value_counts().items():
    key(f"  records with status {_st}", int(_n), "coding_screen_core_records.tsv", f"coding_screen_status == {_st}")
key("distinct leads screened (core, excluding 2 pipeline controls)", int(roles_core.variant.nunique()), "variant_roles.tsv", "scope != control")
key("leads in 1000G EUR panel", int(len(set(roles_core.variant) & inpanel)), "panel_lookup.tsv", "in_panel")
key("lead pairs table rows (r2>=0.6 incl. self)", int(len(pairs)), "ld_pairs.tsv", "rows")
key("variants with an applicable PA consequence among all annotated", int((va.PA_genes != "").sum()), "variant_annotation.tsv", "PA_genes != ''")
key("variants with canonical splice donor/acceptor consequence among all annotated", int((va.splice_canonical_genes != "").sum()), "variant_annotation.tsv", "splice_canonical_genes != ''")
for r in REC.itertuples():
    key(f"label {r.record_key}", r.coding_screen_label, "coding_screen_core_records.tsv", f"record_key == {r.record_key}; coding_screen_label")
    key(f"status {r.record_key}", r.coding_screen_status, "coding_screen_core_records.tsv", f"record_key == {r.record_key}; coding_screen_status")
    key(f"LD coverage {r.record_key}", r.ld_coverage, "coding_screen_core_records.tsv", f"record_key == {r.record_key}; ld_coverage")
pd.DataFrame(K).to_csv(C.OUT / "coding_screen_key_numbers.tsv", sep="\t", index=False)
log(f"records={len(REC)} pairs={len(PAIRS)} variants={len(VAR)}")
pd.set_option("display.width", 250, "display.max_colwidth", 200)
log("\n" + REC[["record_key", "scope", "coding_screen_status", "coding_screen_label", "ld_coverage", "status_coloc_side_roles", "status_gene_mr_representative_role", "n_subthreshold_hits"]].to_string(index=False))
log("done")
