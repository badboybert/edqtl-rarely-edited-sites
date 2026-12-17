"""P2.2 step 6 - SUPPLEMENTARY second LD reader: Ensembl REST /ld (1000GENOMES:phase_3:EUR, GRCh38).

Why: the plink panel is SNP-only with MAF >= 0.5% (step 2b), so an indel or a multi-allelic coding variant in LD with a
lead is structurally invisible to the primary screen.  Ensembl's 1000G Phase 3 EUR LD includes indels.  This step is NOT
the primary screen (primary = plink, +/-1 Mb, r2 >= 0.8); it (a) cross-checks r2 for pairs seen by both readers and
(b) lists proxies that only Ensembl sees, annotated with VEP (all alleles treated as applicable = conservative).

Per lead: GET /ld/human/<rsID>/1000GENOMES:phase_3:EUR?r2=0.6;window_size=500 (raw JSON cached + manifest).  The endpoint's
window_size is the TOTAL width, i.e. +/-250 kb (empirical: the largest lead-proxy distance returned is 249,671 bp, see log).
A lead for which Ensembl returns an empty list is "no LD returned" (NOT assessed), never "no proxies".

NAME RECONCILIATION (the trap this script exists to avoid): Ensembl LD returns rsID names that may be old/merged, and the plink
panel carries 2012-era rsIDs; every name on both sides is mapped to the CURRENT Ensembl primary name (variation-record name or
synonym) before any join; names unknown to Ensembl are resolved through the NCBI dbSNP merge history (merged_into).
Writes results/phase2/p22_coding/ensembl_ld_pairs.tsv, ensembl_ld_vs_plink_summary.tsv, ensembl_ld_only_variants.tsv,
ensembl_ld_rs143510625_vs_leads.tsv
"""
import glob
import importlib.util
import json
import pathlib

import pandas as pd

spec = importlib.util.spec_from_file_location("c", pathlib.Path(__file__).with_name("38_p22_coding_common.py"))
C = importlib.util.module_from_spec(spec)
spec.loader.exec_module(C)
log = C.Logger("06_ensembl_ld")

POP = "1000GENOMES:phase_3:EUR"
WIN_KB = 500            # requested total window; effective +/-250 kb
HALF = 250_000
va = pd.read_csv(C.OUT / "variant_annotation.tsv", sep="\t", dtype=str, keep_default_na=False)
uv = pd.read_csv(C.OUT / "variants_unique.tsv", sep="\t", dtype=str, keep_default_na=False)
plink = pd.read_csv(C.OUT / "ld_pairs.tsv", sep="\t", dtype={"chr": str})
va_i = va.set_index("variant")
prim = va_i.ens_primary_name.to_dict()          # panel rsID -> current Ensembl primary name
leads = sorted(uv.variant)

# ----------------------------------------------------------------- fetch LD per lead
rows, status = [], []
for lead in leads:
    names = [lead] if prim[lead] == lead else [lead, prim[lead]]     # merged rsID: try the old and the current name
    got = None
    for nm in names:
        d = C.rest(f"{C.REST38}/ld/human/{nm}/{POP}?r2=0.6;window_size={WIN_KB}", tag="ld", log=log)
        if len(d) > 0:
            got = (nm, d)
            break
    if got is None:
        status.append({"lead": lead, "queried_as": ";".join(names), "ensembl_ld_status": "no LD returned (not assessed)", "n_pairs_r2_ge_0.6": 0})
        log(f"{lead}: Ensembl returned no LD records for {names} -> not assessed")
        continue
    nm, d = got
    for x in d:
        a, b = x["variation1"], x["variation2"]
        assert nm in (a, b), (nm, a, b)
        rows.append({"lead": lead, "queried_as": nm, "ens_proxy": b if a == nm else a, "r2": float(x["r2"]), "d_prime": float(x["d_prime"])})
    status.append({"lead": lead, "queried_as": nm, "ensembl_ld_status": "LD returned", "n_pairs_r2_ge_0.6": len(d)})
    log(f"{lead} (as {nm}): {len(d)} Ensembl pairs with r2>=0.6")
E = pd.DataFrame(rows)
assert not E.duplicated(["lead", "ens_proxy"]).any()
ST = pd.DataFrame(status)

# ----------------------------------------------------------------- canonical names
v_all = {}
for f in glob.glob(str(C.DL / "variation38_*.json")):
    v_all.update(json.load(open(f)))


def syn_map(v):
    m, amb = {}, set()
    for k, r in v.items():
        for n in [k] + list(r.get("synonyms") or []):
            if n in m and m[n] != k:
                amb.add(n)
            m[n] = k
    for n in amb:
        m.pop(n)
    return m, amb


s2p, amb = syn_map(v_all)
new_names = sorted({n for n in E.ens_proxy if n not in s2p})
log(f"Ensembl LD proxy names: {E.ens_proxy.nunique()} distinct; not resolvable from the {len(v_all)} variation records already cached: {len(new_names)}")
if new_names:
    vn, fv0 = C.ensembl_variation(new_names, C.REST38, log)
    assert not fv0
    v_all.update(vn)
    s2p, amb = syn_map(v_all)
merged_to = {}
still = sorted({n for n in E.ens_proxy if n not in s2p})
for rid in still:      # retired rsIDs -> NCBI merge history
    d = C.rest(f"https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/{rid.replace('rs', '')}", tag="ncbi", log=log)
    mi = (d.get("merged_snapshot_data") or {}).get("merged_into") or []
    if len(mi) == 1:
        merged_to[rid] = "rs" + mi[0]
log(f"names unknown to Ensembl: {len(still)} -> NCBI merged_into: {merged_to}; unresolved after NCBI: {[n for n in still if n not in merged_to]}")
cur_new = sorted(set(merged_to.values()) - set(s2p))
if cur_new:
    vc, fvc = C.ensembl_variation(cur_new, C.REST38, log)
    v_all.update(vc)
    s2p, amb = syn_map(v_all)
canon = dict(s2p)
for old, cur in merged_to.items():
    if cur in s2p:
        canon[old] = s2p[cur]
log(f"ambiguous synonyms dropped from the map: {sorted(amb)}")
E["ens_proxy_canon"] = E.ens_proxy.map(canon)
E["ens_proxy_route"] = E.ens_proxy.map(lambda n: "ensembl_name" if v_all.get(n, {}).get("name") == n else ("ncbi_merged_into" if n in merged_to else "ensembl_synonym"))
E.to_csv(C.OUT / "ensembl_ld_pairs.tsv", sep="\t", index=False)
unres = E[E.ens_proxy_canon.isna()]
log(f"Ensembl proxy names that stay unresolved: {unres.ens_proxy.nunique()} ({len(unres)} pairs; r2>=0.8: {(unres.r2 >= 0.8).sum()})")

# ----------------------------------------------------------------- compare with plink on canonical names, same window
panel_prim = set(prim.values())
pl = plink[plink.lead != plink.proxy].copy()
pl["proxy_canon"] = pl.proxy.map(prim)
pl["dist"] = (pl.proxy_bp.astype(int) - pl.lead_bp.astype(int)).abs()
assessed = set(ST[ST.ensembl_ld_status == "LD returned"].lead)
pl_w = pl[(pl.dist <= HALF) & pl.lead.isin(assessed)]
E_ok = E.dropna(subset=["ens_proxy_canon"]).copy()
E_ok = E_ok[E_ok.ens_proxy_canon != E_ok.lead.map(prim)]           # drop a lead listed as its own proxy via synonym
assert not E_ok.duplicated(["lead", "ens_proxy_canon"]).any(), "two Ensembl names collapse onto one canonical name for one lead"
M = pl_w[["lead", "proxy", "proxy_canon", "r2"]].rename(columns={"r2": "r2_plink"}).merge(
    E_ok[["lead", "ens_proxy", "ens_proxy_canon", "r2"]].rename(columns={"r2": "r2_ensembl"}),
    left_on=["lead", "proxy_canon"], right_on=["lead", "ens_proxy_canon"], how="outer", indicator=True)
M["ens_proxy_canon"] = M.ens_proxy_canon.fillna(M.proxy_canon)
both = M[M._merge == "both"]
log(f"window +/-{HALF} bp, pairs with r2>=0.6 in either reader: in both={len(both)}, plink only={int((M._merge == 'left_only').sum())}, "
    f"Ensembl only={int((M._merge == 'right_only').sum())}")
d = both.r2_plink - both.r2_ensembl
log(f"r2 agreement on shared pairs: n={len(both)}, median diff={d.median():.4f}, max|diff|={d.abs().max():.4f}, corr={both.r2_plink.corr(both.r2_ensembl):.4f}")
dist_e = []
for r in E_ok.itertuples():
    pos_l = va_i.loc[r.lead, "ens_b38_pos"].split(":")[1].split("-")[0]
    rec = v_all.get(r.ens_proxy_canon)
    if rec:
        mp = [m for m in rec["mappings"] if m["assembly_name"] == "GRCh38" and m["coord_system"] == "chromosome"]
        if mp:
            dist_e.append(abs(int(mp[0]["start"]) - int(pos_l)))
log(f"largest lead-proxy distance (GRCh38) among Ensembl LD pairs = {max(dist_e)} bp (so the effective window is +/-250 kb)")
out = []
for lead in leads:
    sub = M[M.lead == lead]
    s = ST[ST.lead == lead].iloc[0]
    out.append({"lead": lead, "ensembl_ld_status": s.ensembl_ld_status, "ens_pairs_ge0.6": int(s["n_pairs_r2_ge_0.6"]),
                "ens_proxies_ge0.8": int((E[E.lead == lead].r2 >= 0.8).sum()),
                "plink_proxies_ge0.8_within_250kb": int(((pl_w.lead == lead) & (pl_w.r2 >= 0.8)).sum()),
                "shared_pairs": int((sub._merge == "both").sum()), "plink_only_pairs": int((sub._merge == "left_only").sum()),
                "ensembl_only_pairs": int((sub._merge == "right_only").sum()),
                "ensembl_only_pairs_ge0.8": int(((sub._merge == "right_only") & (sub.r2_ensembl >= 0.8)).sum())})
OUTD = pd.DataFrame(out)
OUTD.to_csv(C.OUT / "ensembl_ld_vs_plink_summary.tsv", sep="\t", index=False)
log("per-lead summary:\n" + OUTD.to_string(index=False))
po = M[M._merge == "left_only"]
log(f"plink-only pairs within the Ensembl window: {len(po)}; r2_plink>=0.8: {int((po.r2_plink >= 0.8).sum())}")

# ----------------------------------------------------------------- annotate Ensembl-only proxies
need_vep = sorted({n for n in M[M._merge == "right_only"].ens_proxy_canon.dropna() if n not in panel_prim})
vepn, fv = C.ensembl_vep(need_vep, log)
log(f"VEP for {len(need_vep)} Ensembl-only current names: records={len(vepn)}; failed={fv}")
PA, SC = C.PA_TERMS, C.SPLICE_CANON
prim_to_panel = {}
for k, vv in prim.items():
    prim_to_panel.setdefault(vv, []).append(k)
eo = M[M._merge == "right_only"][["lead", "ens_proxy", "ens_proxy_canon", "r2_ensembl"]]
rows2 = []
for r in eo.itertuples():
    cur = r.ens_proxy_canon
    base = {"lead": r.lead, "ens_proxy_as_returned": r.ens_proxy, "current_name": cur, "r2_ensembl": r.r2_ensembl}
    if cur in prim_to_panel:
        a_ = va_i.loc[prim_to_panel[cur][0]]
        rows2.append(dict(base, route="panel variant (annotated in step 4, panel alleles)", var_class=a_.ens_var_class,
                          ens_allele_string=a_.ens_b38_alleles, pos_b38=a_.ens_b38_pos, annotation_status="annotated",
                          PA_consequence=a_.PA_genes != "", PA_detail=a_.PA_amino_acids, splice_canonical=a_.splice_canonical_genes,
                          most_severe=a_.ens_most_severe_vep,
                          PA_on_canonical_or_MANE=(a_.PA_on_canonical_or_MANE_transcript == "True") if a_.PA_genes != "" else None,
                          PA_on_protein_coding_nonNMD=(a_.PA_on_protein_coding_nonNMD_transcript == "True") if a_.PA_genes != "" else None,
                          PA_transcripts=""))
        continue
    rec = vepn.get(cur)
    cons = rec[0].get("transcript_consequences", []) if rec else []
    pa_t = [t for t in cons if set(t["consequence_terms"]) & PA]
    # FIX R1 (CASP9 call): carry the transcript qualifier -- a protein-altering term only on a non-canonical, non-MANE transcript is not
    # the same claim as one on the canonical/MANE Select transcript.  canonical == 1 or a non-empty mane_select marks the latter.
    pa_canon = any((t.get("canonical") == 1) or bool(t.get("mane_select")) for t in pa_t)
    pa_nonnmd = any(t.get("biotype") == "protein_coding" and "NMD_transcript_variant" not in t["consequence_terms"] for t in pa_t)
    pa_tx = ";".join(sorted({f"{t['transcript_id']}:{'+'.join(sorted(set(t['consequence_terms']) & PA))}:"
                             f"{'canonical' if t.get('canonical') == 1 else 'non-canonical'}{'+MANE' if t.get('mane_select') else ''}" for t in pa_t}))
    pa = sorted({f"{t['gene_id']}|{t.get('gene_symbol', '')}:{t.get('amino_acids', '')}@{t['variant_allele']}" for t in pa_t})
    sc = sorted({f"{t['gene_id']}|{t.get('gene_symbol', '')}" for t in cons if set(t["consequence_terms"]) & SC})
    vi = v_all.get(cur, {})
    mp = [m for m in vi.get("mappings", []) if m["assembly_name"] == "GRCh38" and m["coord_system"] == "chromosome"]
    rows2.append(dict(base, route=E[(E.lead == r.lead) & (E.ens_proxy == r.ens_proxy)].ens_proxy_route.iloc[0], var_class=vi.get("var_class", ""),
                      ens_allele_string=";".join(m["allele_string"] for m in mp), pos_b38=";".join(m["location"] for m in mp),
                      annotation_status="annotated" if rec else "NOT ASSESSED (VEP returned no record)",
                      PA_consequence=(bool(pa) if rec else None), PA_detail=(";".join(pa) + " (all alleles treated as applicable)") if pa else "",
                      splice_canonical=";".join(sc), most_severe=rec[0]["most_severe_consequence"] if rec else "",
                      PA_on_canonical_or_MANE=(pa_canon if pa_t else None), PA_on_protein_coding_nonNMD=(pa_nonnmd if pa_t else None),
                      PA_transcripts=pa_tx))
EO = pd.DataFrame(rows2)
EO.to_csv(C.OUT / "ensembl_ld_only_variants.tsv", sep="\t", index=False)
hi = EO[EO.r2_ensembl >= 0.8]
log(f"Ensembl-only pairs: n={len(EO)} (r2>=0.8: {len(hi)}); route counts {EO.route.str.split(' ').str[0].value_counts().to_dict()}; var_class {EO.var_class.value_counts().to_dict()}")
log(f"  r2>=0.8 Ensembl-only pairs: annotated={int((hi.annotation_status == 'annotated').sum())}, NOT ASSESSED={int((hi.annotation_status != 'annotated').sum())}, "
    f"PA consequence={int((hi.PA_consequence == True).sum())}, canonical splice={int((hi.splice_canonical != '').sum())}")
for x in hi[hi.PA_consequence == True].itertuples():
    log(f"  Ensembl-only PA pair: lead={x.lead} proxy={x.current_name} (as {x.ens_proxy_as_returned}; {x.var_class}) r2={x.r2_ensembl:.3f} {x.PA_detail}")
pcanon = canon.get("rs143510625")
nl = E[E.ens_proxy_canon == pcanon][["lead", "ens_proxy", "r2", "d_prime"]].rename(columns={"lead": "panel_lead", "ens_proxy": "not_in_panel_variant_as_returned"})
nl.to_csv(C.OUT / "ensembl_ld_rs143510625_vs_leads.tsv", sep="\t", index=False)
log(f"rs143510625 (current name {pcanon}; not in the plink panel) as an Ensembl proxy of in-panel leads: " + "; ".join(f"{x.panel_lead}:{x.r2:.3f}" for x in nl.itertuples()))
log("done")
