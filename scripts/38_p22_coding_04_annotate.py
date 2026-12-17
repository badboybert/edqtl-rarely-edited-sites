"""P2.2 step 4 - reconcile panel variants with Ensembl, determine the panel build, flatten VEP, standardise genes.

Reads only cached, manifest-verified Ensembl responses (data/phase2_downloads/p22_ensembl_rest/) written by step 03,
plus the panel .bim files and ld_pairs.tsv.  Writes (results/phase2/p22_coding/):
  variant_annotation.tsv                 one row per requested variant (lead or proxy; 4 build anchors flagged kind=anchor)
  vep_transcript_consequences_all.tsv    every VEP transcript consequence of every variant (nothing dropped)
  gene_standardization.tsv               Ensembl gene ID -> current HGNC symbol, aliases, previous symbols
  panel_build_check.json                 evidence for the panel genome build

JOIN RULES (asserted below):
  * a requested rsID resolves to an Ensembl variation record by NAME or by SYNONYM; exactly one record must claim it,
    and no record may be claimed by two requested IDs (otherwise the two panel IDs are the same variant: reported).
    13 of the 1,041 requested IDs are merged/obsolete rsIDs that come back under a different key; joining on the
    returned key would silently lose them (this is why the resolution table exists).
  * panel position/alleles are compared with Ensembl GRCh37 (the build the panel was found to be on) on the panel's
    chromosome (patch/alt loci ignored); alleles may match directly or after complementing.
  * VEP consequences are kept per variant_allele; a consequence is APPLICABLE only if its variant_allele is one of the
    panel's two alleles (forward strand, after the allele check).  For a variant with no panel record (the CELA2B
    lead, a 32-bp indel) all alleles are applicable.
"""
import glob
import importlib.util
import json
import pathlib

import pandas as pd

spec = importlib.util.spec_from_file_location("c", pathlib.Path(__file__).with_name("38_p22_coding_common.py"))
C = importlib.util.module_from_spec(spec)
spec.loader.exec_module(C)
log = C.Logger("04_annotate")

ANCHORS = ["rs738409", "rs429358", "rs7903146", "rs1260326"]
ld = pd.read_csv(C.OUT / "ld_pairs.tsv", sep="\t", dtype={"chr": str})
uv = pd.read_csv(C.OUT / "variants_unique.tsv", sep="\t", dtype=str, keep_default_na=False)
ids = sorted(set(ld.proxy) | set(ld.lead) | set(uv.variant) | set(ANCHORS))   # same expression as step 03 -> same cache keys
leads = set(uv.variant)
log(f"{len(ids)} requested variants")

v38, f38 = C.ensembl_variation(ids, C.REST38, log)
v37, f37 = C.ensembl_variation(ids, C.REST37, log)
vep, fv = C.ensembl_vep(ids, log)
assert not f38 and not f37 and not fv, (f38, f37, fv)

# ------------------------------------------------------------------ panel records for every variant (all chromosomes searched)
panel = {}
for ch in range(1, 23):
    b = pd.read_csv(C.PANEL.format(chr=ch) + ".bim", sep="\t", header=None, names=["chr", "id", "cm", "bp", "a1", "a2"],
                    dtype={"chr": str, "id": str})
    b = b[b.id.isin(ids)]
    for r in b.itertuples():
        assert r.id not in panel, f"{r.id} appears twice in the panel"
        panel[r.id] = (str(r.chr), int(r.bp), r.a1, r.a2)
log(f"requested variants found in panel by rsID: {len(panel)}/{len(ids)} (absent: {sorted(set(ids) - set(panel))})")
# panel positions that ld_pairs recorded must equal the .bim positions
for r in ld.itertuples():
    assert panel[r.proxy][1] == int(r.proxy_bp) and panel[r.lead][1] == int(r.lead_bp)


# ------------------------------------------------------------------ resolve each requested ID to ONE Ensembl record
def resolve(v, rid):
    if rid in v and v[rid]["name"] == rid:
        return rid, "name"
    hits = [k for k, r in v.items() if rid in (r.get("synonyms") or [])]
    if len(hits) == 1:
        return hits[0], "synonym"
    return None, f"unresolved(hits={len(hits)})"


res = {}
for rid in ids:
    k38, h38 = resolve(v38, rid)
    k37, h37 = resolve(v37, rid)
    res[rid] = (k38, h38, k37, h37)
unres = [r for r, x in res.items() if x[0] is None or x[2] is None]
assert not unres, f"unresolved: {unres}"
assert all(x[0] == x[2] for x in res.values()), "GRCh37/GRCh38 servers resolved to different primary names"
claim = pd.Series({r: x[0] for r, x in res.items()})
dups = claim[claim.duplicated(keep=False)]
n_syn = sum(1 for x in res.values() if x[1] == "synonym")
log(f"resolution: by name={len(ids) - n_syn}, by synonym (merged/obsolete rsID)={n_syn}; "
    f"primary names claimed by >1 requested ID: {sorted(dups.unique())}")
# VEP: input == requested id for every record (asserted), so VEP is joined on the requested ID
assert set(vep) == set(ids) and all(len(x) == 1 and x[0]["input"] == k for k, x in vep.items())

COMPL = {"A": "T", "T": "A", "C": "G", "G": "C"}


def allele_check(panel_alleles, ens_string):
    ea = set(ens_string.split("/"))
    pa = set(panel_alleles)
    if pa <= ea:
        return "consistent", pa
    pc = {COMPL.get(a, "?") for a in pa}
    if pc <= ea:
        return "consistent_after_complement", pc
    return "inconsistent", pa


rows = []
for rid in ids:
    k, how, _, _ = res[rid]
    r38, r37 = v38[k], v37[k]
    pch, pbp, pa1, pa2 = panel.get(rid, ("", None, "", ""))
    m37 = [m for m in r37["mappings"] if m["seq_region_name"] == pch] if pch else []
    m38 = [m for m in r38["mappings"] if m["coord_system"] == "chromosome" and m["assembly_name"] == "GRCh38"]
    prim38 = [m for m in m38 if m["seq_region_name"] in [str(i) for i in range(1, 23)] + ["X", "Y"]]
    row = {"variant": rid, "kind": "anchor" if (rid in ANCHORS and rid not in leads and rid not in set(ld.proxy)) else
           ("lead" if rid in leads else "proxy"),
           "in_panel": rid in panel, "panel_chr": pch, "panel_bp_b37": pbp, "panel_a1": pa1, "panel_a2": pa2,
           "ens_resolution": how, "ens_primary_name": k, "ens_var_class": r38.get("var_class"),
           "ens_most_severe_vep": vep[rid][0]["most_severe_consequence"],
           "ens_b37_pos_on_panel_chr": ";".join(f"{m['seq_region_name']}:{m['start']}-{m['end']}" for m in m37),
           "ens_b37_alleles": ";".join(sorted({m["allele_string"] for m in m37})),
           "ens_b38_pos": ";".join(f"{m['seq_region_name']}:{m['start']}-{m['end']}" for m in prim38),
           "ens_b38_alleles": ";".join(sorted({m["allele_string"] for m in prim38}))}
    if rid in panel:
        pos37 = any(m["start"] == pbp for m in m37)
        pos38 = any(m["start"] == pbp for m in prim38 if m["seq_region_name"] == pch)
        row["pos_check_method"] = "Ensembl variation GRCh37 mapping on the panel chromosome"
        astr = [m["allele_string"] for m in m37 if m["start"] == pbp]
        if not pos37 and not m37 and prim38:
            # the GRCh37 server lists this rsID only on a patch/alt locus: lift the GRCh38 position back with Ensembl /map
            mp = C.rest(f"{C.REST38}/map/human/GRCh38/{prim38[0]['seq_region_name']}:{prim38[0]['start']}..{prim38[0]['end']}/GRCh37",
                        tag="map", log=log)
            lifted = [(x["mapped"]["seq_region_name"], x["mapped"]["start"]) for x in mp["mappings"]]
            pos37 = (pch, pbp) in lifted
            row["pos_check_method"] = f"Ensembl /map GRCh38->GRCh37 (variation record has no GRCh37 mapping on chr{pch}); lifted={lifted}"
            if pos37:
                astr = [prim38[0]["allele_string"]]
        row["panel_pos_matches_ens_b37"] = pos37
        row["panel_pos_matches_ens_b38"] = pos38
        ok = [allele_check([pa1, pa2], a) for a in astr]
        if ok:
            row["allele_check"], fwd = ok[0]
        else:
            row["allele_check"], fwd = "no_position_match", {pa1, pa2}
        row["panel_alleles_fwd"] = "/".join(sorted(fwd))
    else:
        row.update({"panel_pos_matches_ens_b37": None, "panel_pos_matches_ens_b38": None, "allele_check": "not_in_panel",
                    "panel_alleles_fwd": "", "pos_check_method": ""})
    rows.append(row)
VA = pd.DataFrame(rows)

# ------------------------------------------------------------------ panel build
inpanel = VA[VA.in_panel & (VA.kind != "anchor")]
n = len(inpanel)
bld = {"n_panel_variants_checked": int(n),
       "n_pos_matches_GRCh37": int(inpanel.panel_pos_matches_ens_b37.sum()),
       "n_pos_matches_GRCh38": int(inpanel.panel_pos_matches_ens_b38.sum()),
       "n_pos_matches_neither": int((~inpanel.panel_pos_matches_ens_b37.astype(bool) & ~inpanel.panel_pos_matches_ens_b38.astype(bool)).sum()),
       "allele_check_counts": inpanel.allele_check.value_counts().to_dict(),
       "ensembl_grch37_server": C.REST37, "ensembl_grch38_server": C.REST38,
       "anchors": {}}
for a in ANCHORS:
    x = VA[VA.variant == a].iloc[0]
    bld["anchors"][a] = {"panel_chr_bp": [x.panel_chr, x.panel_bp_b37], "ens_b37": x.ens_b37_pos_on_panel_chr, "ens_b38": x.ens_b38_pos,
                         "panel_matches_b37": bool(x.panel_pos_matches_ens_b37), "panel_matches_b38": bool(x.panel_pos_matches_ens_b38)}
bld["conclusion"] = ("GRCh37 (hg19)" if bld["n_pos_matches_GRCh37"] == n and bld["n_pos_matches_GRCh38"] == 0 else "UNRESOLVED")
(C.OUT / "panel_build_check.json").write_text(json.dumps(bld, indent=1))
log(f"PANEL BUILD: {bld['n_pos_matches_GRCh37']}/{n} panel positions equal the Ensembl GRCh37 position of the same rsID; "
    f"{bld['n_pos_matches_GRCh38']}/{n} equal the GRCh38 position; neither={bld['n_pos_matches_neither']}; "
    f"allele checks={bld['allele_check_counts']} -> {bld['conclusion']}")
assert bld["conclusion"] == "GRCh37 (hg19)", bld

# ------------------------------------------------------------------ flatten VEP (all transcript consequences kept)
PA, SC, SN = C.PA_TERMS, C.SPLICE_CANON, C.SPLICE_NEAR
SYN = {"synonymous_variant", "stop_retained_variant", "start_retained_variant", "incomplete_terminal_codon_variant"}
alle = VA.set_index("variant")
tcs = []
for rid in ids:
    rec = vep[rid][0]
    fwd = set(alle.loc[rid, "panel_alleles_fwd"].split("/")) - {""}
    for t in rec.get("transcript_consequences", []):
        terms = set(t["consequence_terms"])
        tcs.append({
            "variant": rid, "vep_allele_string": rec["allele_string"], "vep_location": f"{rec['seq_region_name']}:{rec['start']}-{rec['end']}",
            "variant_allele": t["variant_allele"],
            "allele_applicable": (t["variant_allele"] in fwd) if fwd else True,
            "gene_id": t["gene_id"], "gene_symbol_vep": t.get("gene_symbol", ""), "hgnc_id_vep": t.get("hgnc_id", ""),
            "transcript_id": t["transcript_id"], "biotype": t["biotype"], "strand": t.get("strand"),
            "canonical": t.get("canonical", 0), "mane_select": t.get("mane_select", ""), "appris": t.get("appris", ""), "tsl": t.get("tsl", ""),
            "consequence_terms": ";".join(t["consequence_terms"]), "impact": t["impact"],
            "is_PA": bool(terms & PA), "is_splice_canonical": bool(terms & SC), "is_near_splice": bool(terms & SN),
            "is_coding_synonymous": bool(terms & SYN), "is_NMD": "NMD_transcript_variant" in terms,
            "amino_acids": t.get("amino_acids", ""), "codons": t.get("codons", ""), "protein_start": t.get("protein_start", ""),
            "exon": t.get("exon", ""), "intron": t.get("intron", ""), "hgvsc": t.get("hgvsc", ""), "hgvsp": t.get("hgvsp", ""),
            "distance": t.get("distance", "")})
TC = pd.DataFrame(tcs)
TC.to_csv(C.OUT / "vep_transcript_consequences_all.tsv", sep="\t", index=False)
log(f"VEP transcript consequences flattened: rows={len(TC)} for {TC.variant.nunique()} variants; "
    f"PA rows={int(TC.is_PA.sum())} (applicable {int((TC.is_PA & TC.allele_applicable).sum())}); "
    f"canonical-splice rows={int(TC.is_splice_canonical.sum())}")

# ------------------------------------------------------------------ per-variant summaries (applicable alleles only)


def summarise(g, flag):
    x = g[g[flag] & g.allele_applicable]
    if len(x) == 0:
        return pd.Series({"genes": "", "terms": "", "aa": "", "any_protein_coding_nonNMD": False, "any_canonical_or_MANE": False,
                          "n_rows": 0})
    genes = sorted({f"{r.gene_id}|{r.gene_symbol_vep}" for r in x.itertuples()})
    return pd.Series({"genes": ";".join(genes), "terms": ";".join(sorted(set(";".join(x.consequence_terms).split(";")))),
                      "aa": ";".join(sorted({f"{r.gene_symbol_vep}:{r.amino_acids}@{r.variant_allele}" for r in x.itertuples()})),
                      "any_protein_coding_nonNMD": bool(((x.biotype == "protein_coding") & ~x.is_NMD).any()),
                      "any_canonical_or_MANE": bool(((x.canonical == 1) | (x.mane_select != "")).any()),
                      "n_rows": len(x)})


out = []
for rid, g in TC.groupby("variant"):
    pa, sc, ns = summarise(g, "is_PA"), summarise(g, "is_splice_canonical"), summarise(g, "is_near_splice")
    out.append({"variant": rid,
                "PA_genes": pa.genes, "PA_terms": pa.terms, "PA_amino_acids": pa.aa,
                "PA_on_protein_coding_nonNMD_transcript": pa.any_protein_coding_nonNMD, "PA_on_canonical_or_MANE_transcript": pa.any_canonical_or_MANE,
                "splice_canonical_genes": sc.genes, "splice_canonical_terms": sc.terms,
                "splice_canonical_on_protein_coding_nonNMD": sc.any_protein_coding_nonNMD,
                "near_splice_genes": ns.genes, "near_splice_terms": ns.terms})
S = pd.DataFrame(out)
VA = VA.merge(S, on="variant", how="left", validate="one_to_one")
for c in ("PA_genes", "PA_terms", "PA_amino_acids", "splice_canonical_genes", "splice_canonical_terms", "near_splice_genes", "near_splice_terms"):
    VA[c] = VA[c].fillna("")
for c in ("PA_on_protein_coding_nonNMD_transcript", "PA_on_canonical_or_MANE_transcript", "splice_canonical_on_protein_coding_nonNMD"):
    VA[c] = VA[c].eq(True)
assert len(VA) == len(ids) and VA.variant.is_unique
VA["panel_bp_b37"] = VA["panel_bp_b37"].astype("Int64")
VA.to_csv(C.OUT / "variant_annotation.tsv", sep="\t", index=False)
log(f"variant_annotation rows={len(VA)}; with an applicable PA consequence={int((VA.PA_genes != '').sum())}; "
    f"canonical splice={int((VA.splice_canonical_genes != '').sum())}; allele inconsistencies={int((VA.allele_check == 'inconsistent').sum())}")

# ------------------------------------------------------------------ gene standardisation
gi = json.loads((C.OUT / "gene_info_raw.json").read_text())
lk, hg = gi["ensembl_lookup"], gi["hgnc"]
genes_needed = set(TC[(TC.is_PA | TC.is_splice_canonical | TC.is_near_splice) & TC.allele_applicable].gene_id) | set(lk)
rowsg = []
for gid in sorted(genes_needed):
    e = lk.get(gid)
    h = hg.get(gid)
    rowsg.append({"ensembl_gene_id": gid, "in_ensembl_lookup": e is not None,
                  "ensembl_display_name": (e or {}).get("display_name") or "", "ensembl_biotype": (e or {}).get("biotype", ""),
                  "chr_b38": (e or {}).get("seq_region_name", ""), "start_b38": (e or {}).get("start", ""), "end_b38": (e or {}).get("end", ""),
                  "strand": (e or {}).get("strand", ""), "ensembl_description": ((e or {}).get("description") or "").split(" [")[0],
                  "hgnc_id": (h or {}).get("hgnc_id", ""), "hgnc_symbol_current": (h or {}).get("symbol", ""),
                  "hgnc_name": (h or {}).get("name", ""), "hgnc_alias_symbols": ";".join((h or {}).get("alias_symbol", []) or []),
                  "hgnc_previous_symbols": ";".join((h or {}).get("prev_symbol", []) or []),
                  "symbol_standardised": (h or {}).get("symbol") or "",
                  "standardisation_note": "" if h else "no HGNC record for this Ensembl gene ID (Ensembl display name, if any, is not an HGNC-approved symbol for this ID)"})
G = pd.DataFrame(rowsg)
G.to_csv(C.OUT / "gene_standardization.tsv", sep="\t", index=False)
log(f"gene_standardization rows={len(G)}; with HGNC record={int((G.hgnc_id != '').sum())}; without={int((G.hgnc_id == '').sum())}: "
    f"{list(G[G.hgnc_id == ''].ensembl_gene_id)}")
log("done")
