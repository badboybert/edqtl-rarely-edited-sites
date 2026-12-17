#!/usr/bin/env python
"""Phase 1 locus/evidence registry (internal review C02, C04, C05, C08, C10).

Builds, from the RE-RUN coloc grid (35_coloc_full_posteriors.R) plus existing result files:
  registry/coloc_records.tsv        883 site-tissue-outcome records: stable key, full H0-H4 at
                                    p12=1e-5 and 1e-6, tiers by the original rule, 3-way
                                    conservative-prior class, deterministic lead variants (ties
                                    flagged), coverage-aware kidney status, renamed specificity,
                                    exact-record screen statuses, evidence links
  registry/gene_outcome_axes.tsv    70 Strong/Moderate gene-outcome pairs on THREE separate
                                    evidence axes (signal / mechanism resolution / external),
                                    aggregated over ALL of the pair's S/M records; no summed score
  registry/core_bridges.tsv         4 kidney-core loci: every variant behind each displayed
                                    statistic, and the pairwise LD (r2, 1000G EUR) between them
  registry/invariants.txt           every assertion below, with its result

v2 (2026-10-13) fixes the semantic defects found by the independent verifier: screens joined to
the exact screened record (not gene/tissue), three-state screen labels (positive / screened
negative / not screened), "not searched" instead of "none", unique-variant EAS counts, lead-variant
ties resolved deterministically and flagged, pair-level aggregation over all S/M records.
v3 (Phase 2b S2, 2026-10-15) -- host gene v3. `gene` / `ensg` are the strand- and transcript-aware host
(results/phase2/p45_host_v3, via results/mr_screen_hits_annotated.tsv, joined on the exact editing_site): `ensg` is the
host GENCODE v26 gene_id for EVERY record (empty when the site has no edited-strand host; v2 filled it only for S/M
records, from a symbol -> first-gene_id lookup). New columns gene_v2 (traceability), host_status, gene_unit.
Every join that used the gene SYMBOL now uses the exact record_key (coding and antisense screens, which now carry
editing_site) or gene_unit (gene-level MR, needs_susie, EAS); BUN rows (31, hard-coded v2 core labels) are mapped to
their core SITE. Host-QTL specificity is three-state ('not assessed (no edited-strand host)'). The v2 count invariant
"70 pairs / 61 genes" is replaced by a cross-check against the independently verified host-v3 claims
(results/phase2/p45_host_v3/claims.tsv S1A.24). Archived v2: scripts/_archive_v2/36_build_registry.py.
v3 round 2 (2026-10-15, after the S2 verifiers): antisense_status says 'antisense partner <=5 kb' (the J5 rule) instead of
'antisense-overlap'; new antisense_class (record) / M_antisense_best_class (pair) give the geometry (spans site / overlaps
host body / within 5 kb, no overlap); new mr_gene_fdr_host_only (BH over host-gene units only, script 29) next to
mr_gene_fdr (BH over all units); the coding status reads coding_confounded_hostGene, now alias-aware at source.
REGISTRY v3 (Phase 2b S3, 2026-10-15) -- Phase 2 integration. Archived S2 builder:
scripts/_archive_v2/36_build_registry.S2_hostv3_round2.py; archived S2 registry: registry/_archive_v2/ (original v2 registry:
results/_archive_v2/registry/). Adds, keyed by the exact record_key and joined one-to-one (asserted):
  (a) host v3 block: gene_id (canonical versionless GENCODE v26 id, or an explicit 'none (intergenic)' /
      'none (no edited-strand host)'), edited_strand, host_support, site_location (+ _detail), host_gene_type,
      host_v2_gene_id; ensg is kept and asserted == gene_id for hosts.
  (b) specificity / antisense / gene-level columns are the S2 regenerated files (unchanged here; cross-file checks added).
  (c) Phase 2 blocks: official .edsite edQTL lead for all 883 records and its relation to the allpairs min-P variant;
      SE-calibrated coloc for all 883 (p46); P2.2 coding screen merged into coding_screen (mapped to the registry
      vocabulary, coding_screen_source says which screen); P2.3 kidney evidence; S12 v3 kidney editing status (p47);
      P2.4 BUN coloc, source bridge and explicit SuSiE model statuses (flagged / attempted / converged / resolved);
      P2.6 TRAP1-locus pairwise coloc. Every Phase 2 block reads 'not screened' (text) / blank (numbers) outside its scope.
  (d) core_bridges.tsv rebuilt: 'edQTL lead (official)' (the .edsite lead) for every core locus; the allpairs min-P variants
      are labelled '(not official lead)' / '(= official lead)' (CELA2B rs143510625 was mislabelled 'GTEx's true lead');
      variant identity by rsID + GRCh37 position + alleles (GTEx v8 lookup vs 1000G panel); LD recomputed with the
      estimator stated and re-derived with numpy.
  (e) gene_outcome_axes.tsv regenerated under host v3: S_susie_status from P2.4 (the hard-coded scripts/21 dict is
      RETIRED: P2.4 showed its selection was inverted and its CELA2B 'did not converge' statement wrong); V_BUN carries the
      P2.4 coloc; calibration and kidney columns added; gene_id carries the explicit none label.
  (f) the S2 invariants that still apply are kept (retired ones are logged with the reason); the NEW invariants
      I01-I15 (scripts/49_registry_v3_lib.py) run on the WRITTEN tables read back from disk and are mutation-tested by
      scripts/49_registry_v3_02_mutation_tests.py.
S3 round 2 (2026-10-15, after the registry verifier verify_registry_r1; round-1 state archived in
results/phase2/p49_registry_v3/_archive_round1/):
  * coding_screen for the 20 P2.2 records = the COLOC-SIDE lead-role status (P2.2 status_coloc_side_roles), i.e. the meaning
    the column has for the Stage B records (the coloc lead). Round 1 used P2.2's record-level union over all roles, which
    labelled CELA2B eGFR and RABGEF1-site AF 'neighbor-gene coding proxy' although their colocalising leads screened negative
    (positive only via the gene-MR representative lead; P2.2 F4). The other roles are carried in coding_screen_p22_status_*,
    coding_screen_p22_label_any_role (renamed from coding_screen_p22_label) and coding_screen_p22_label_by_role; the
    divergence is named in coding_screen_role_qualifier (record) and M_coding_screen_role_note (axes).
  * coding_screen_variant now means one thing: the screened coloc-side lead(s); the coding proxy behind a positive label
    moved to coding_screen_proxy_variant.
  * explicit tokens: mr_gene_fdr_host_only 'not a host-gene unit (...)' / 'no gene-level MR row' (was 'NA' / blank);
    S12 v3 out-of-scope 'outside S12 v3 scope (...)' (no longer shares the 'not assessed' prefix); susie_attempted
    'not attempted (outside the P2.4 SuSiE scope)'; susie_converged and the SuSiE summaries lead with the convergence scope
    ('yes (common set and every full set)' / 'common set only (full-set fit not converged for <trait>)').
  * new VALUE invariants I07i, I16-I24 (numbers vs the raw Phase 2 sources) and I06 / I09 widened -- see the lib.
Run from edQTL_CKM/:  python -X utf8 -I scripts/36_build_registry.py
"""
import gzip
import importlib.util
import pathlib
import re

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
SB, RES, OUT = ROOT / "results/stageB", ROOT / "results", ROOT / "registry"
P2 = RES / "phase2"
OUT.mkdir(exist_ok=True)
ACCESSION = {"eGFR": "GCST008059", "CKD": "GCST008065", "HF": "GCST90728695", "Stroke": "GCST90104539",
             "NAFLD": "GCST90091033", "AF": "GCST006414"}
NINE = {"Adipose-Subcutaneous", "Adipose-Visceral-Omentum", "Artery-Aorta", "Artery-Tibial", "Heart-Atrial-Appendage",
        "Heart-Left-Ventricle", "Liver", "Pancreas", "Whole-Blood"}
KEY = ["editing_site", "tissue", "outcome"]
NS = "not screened"
log = []


def _load(name, fname):
    sp = importlib.util.spec_from_file_location(name, ROOT / "scripts" / fname)
    mod = importlib.util.module_from_spec(sp)
    sp.loader.exec_module(mod)
    return mod


AS = _load("as_geom", "48_rederive_antisense.py")       # class vocabulary of the antisense screen (A2)
LIB = _load("reg_v3", "49_registry_v3_lib.py")          # registry v3: references, vocabularies, NEW invariants
AS_POS, AS_NEG = "antisense partner <=5 kb: ", "screened: no antisense partner within 5 kb"
assert LIB.NS == NS


def check(name, ok, detail=""):
    log.append(f"{'PASS' if ok else 'FAIL'}  {name}" + (f"  [{detail}]" if detail else ""))
    if not ok:
        (OUT / "invariants.txt").write_text("\n".join(log) + "\n", encoding="utf-8")
        raise SystemExit(f"INVARIANT FAILED: {name} {detail}")


def info(msg):
    log.append(f"INFO  {msg}")
    print(f"INFO  {msg}", flush=True)


def retired(name, why):
    log.append(f"RETIRED  {name}  [{why}]")


def grade(h3, h4, low):  # identical rule to 11_coloc_stageB.R
    rcp = h4 / (h3 + h4) if (h3 + h4) > 0 else np.nan
    if h4 >= 0.80 and h4 / max(h3, 1e-9) >= 5:
        return rcp, "Strong"
    if h4 >= 0.50 and rcp >= 0.66:
        return rcp, "Moderate"
    if rcp >= 0.50 and h4 >= 0.20:
        return rcp, "Suggestive"
    if h3 >= 0.80:
        return rcp, "Distinct"
    return rcp, ("LowPower" if low else "Ambiguous")


def tier_of(row, p):
    """tier by the registry rule from a row with H0..H4 at prior p"""
    h = [float(row[f"H{i}_{p}"]) for i in range(5)]
    return grade(h[3], h[4], sum(h[:3]) >= 0.80)[1]


def tf(x):
    return str(x).strip().lower() == "true"


def fmt(x, nd=4):
    return "" if x in ("", None) or (isinstance(x, float) and np.isnan(x)) else f"{float(x):.{nd}g}"


def record_join(df, cr, label):
    """v3: attach a screen table to its registry records on the EXACT record_key (editing_site|tissue|outcome); the
    screen tables carry editing_site since Phase 2b S2. One-to-one asserted; the screen's (gene label, PP.H4 3 dp)
    must agree with the record it lands on (consistency check, not the join key)."""
    d = df.assign(record_key=df.editing_site + "|" + df.tissue + "|" + df.outcome)
    check(f"{label}: record_key unique in screen", d.record_key.is_unique, f"rows={len(d)}")
    d = d.merge(cr[["record_key", "gene", "H4_1e5"]].rename(columns={"gene": "_g"}), on="record_key", how="left", validate="one_to_one")
    check(f"{label}: every screen row matches a record", d._g.notna().all(), f"unmatched={d._g.isna().sum()}")
    check(f"{label}: screen label and PP.H4 agree with the record", ((d.gene == d._g) & ((d["PP.H4"] - d.H4_1e5.round(3)).abs() < 6e-4)).all(),
          f"disagreements={((d.gene != d._g) | ((d['PP.H4'] - d.H4_1e5.round(3)).abs() >= 6e-4)).sum()}")
    return d.drop(columns=["_g", "H4_1e5"])


def keyed(df, label, keys_expected=None):
    """index a Phase 2 table by record_key: unique, every key a registry record, optional exact key-set equality"""
    check(f"{label}: record_key unique", df.record_key.is_unique, f"rows={len(df)}")
    check(f"{label}: every record_key is a registry record", df.record_key.isin(set(cr.record_key)).all(),
          f"unmatched={(~df.record_key.isin(set(cr.record_key))).sum()}")
    if keys_expected is not None:
        check(f"{label}: record set == the 5 core records (P2.2 primary scope)", set(df.record_key) == keys_expected,
              f"source={sorted(set(df.record_key))[:2]}..")
    return df.set_index("record_key")


# ------------------------------------------------------------------ 1. coloc records
cr = pd.read_csv(SB / "coloc_full_posteriors.tsv", sep="\t")
check("883 re-run records, unique keys", len(cr) == 883 and not cr.duplicated(KEY).any(), f"n={len(cr)}")
for p in ("1e5", "1e6"):
    s = cr[[f"H{i}_{p}" for i in range(5)]].sum(axis=1)
    check(f"posteriors sum to 1 at p12={p}", (s - 1).abs().max() < 1e-6, f"max|dev|={(s - 1).abs().max():.1e}")
    cr[f"H012_{p}"] = cr[[f"H{i}_{p}" for i in range(3)]].sum(axis=1)
    g = [grade(a, b, c >= 0.80) for a, b, c in zip(cr[f"H3_{p}"], cr[f"H4_{p}"], cr[f"H012_{p}"])]
    cr[f"RCP_{p}"], cr[f"tier_{p}"] = [x[0] for x in g], [x[1] for x in g]

h4a = 0.1 * cr.H4_1e5 / (1 - 0.9 * cr.H4_1e5)
h3a = cr.H3_1e5 / (1 - 0.9 * cr.H4_1e5)
check("analytic p12 rescaling == re-run at 1e-6 (H4, H3)",
      max((h4a - cr.H4_1e6).abs().max(), (h3a - cr.H3_1e6).abs().max()) < 1e-6)

old = pd.read_csv(SB / "coloc_stageB_results.tsv", sep="\t")
m = old.merge(cr, on=KEY, how="outer", indicator=True)
check("stored and re-run cover identical records", (m["_merge"] == "both").all(), str(m["_merge"].value_counts().to_dict()))
dh = max((m["PP.H3"] - m.H3_1e5.round(3)).abs().max(), (m["PP.H4"] - m.H4_1e5.round(3)).abs().max())
check("re-run reproduces stored H3/H4 (3 dp)", dh <= 0.0011, f"max diff={dh:.4f}")
check("re-run reproduces stored tiers (all 883)", (m["tier"] == m["tier_1e5"]).all(),
      f"mismatches={(m['tier'] != m['tier_1e5']).sum()}")
tc = cr.tier_1e5.value_counts().to_dict()
check("tier counts 78/140/104/319/208/34",
      tc == {"Strong": 78, "Moderate": 140, "Suggestive": 104, "Distinct": 319, "Ambiguous": 208, "LowPower": 34}, str(tc))
rr = pd.read_csv(SB / "p12_resource_robustness.tsv", sep="\t").merge(cr, on=KEY)
check("re-run 1e-6 H4 reproduces stored p12_resource_robustness", (rr["PP.H4_1e6"] - rr.H4_1e6.round(3)).abs().max() <= 0.0011,
      f"n={len(rr)}")

cr["class_1e6"] = np.where(cr.RCP_1e6 >= 0.66, "shared-leaning",
                   np.where(cr.H3_1e6 >= cr.H4_1e6, "distinct-leaning", "ambiguous"))
st = cr[cr.tier_1e5 == "Strong"].class_1e6.value_counts().to_dict()
check("Strong records at 1e-6: 32 shared / 19 ambiguous / 27 distinct", st == {"shared-leaning": 32, "ambiguous": 19,
      "distinct-leaning": 27}, str(st))
cr["outcome_accession"] = cr.outcome.map(ACCESSION)
cr["record_key"] = cr.editing_site + "|" + cr.tissue + "|" + cr.outcome

# host gene v3 per editing site (exact key) -> gene / ensg / gene_unit / host_status / gene_v2 + (S3 a) host block
hv = pd.read_csv(RES / "mr_screen_hits_annotated.tsv", sep="\t", dtype=str, keep_default_na=False)[
    ["editing_site", "gene", "gene_id", "gene_unit", "host_status", "gene_v2", "host_support", "site_location_detail", "edited_strand"]].drop_duplicates()
check("host v3: one row per editing site", hv.editing_site.is_unique, f"sites={len(hv)}")
p45 = pd.read_csv(P2 / "p45_host_v3/site_host_v3.tsv", sep="\t", dtype=str, keep_default_na=False)[
    ["editing_site", "site_location", "host_v3_type", "host_v2_gene_id", "host_v3_gene_id_versionless", "host_support", "edited_strand",
     "site_location_detail", "host_status_v3"]]
x = hv.merge(p45, on="editing_site", how="left", validate="one_to_one", suffixes=("", "_p45"))
check("host v3 block: hits table and p45 site table agree on host id, status, support, edited strand and location detail at every MR-hit site "
      "(cross-file identity)", x.site_location.notna().all() and (x.host_status == x.host_status_v3).all()
      and ((x.host_status != "host") | (x.gene_id == x.host_v3_gene_id_versionless)).all()
      and (x.host_support == x.host_support_p45).all() and (x.edited_strand == x.edited_strand_p45).all()
      and (x.site_location_detail == x.site_location_detail_p45).all(), f"sites={len(x)}")
hv = x[["editing_site", "gene", "gene_id", "gene_unit", "host_status", "gene_v2", "host_support", "site_location_detail", "edited_strand",
        "site_location", "host_v3_type", "host_v2_gene_id"]]
cr = cr.merge(hv.rename(columns={"gene": "_gene_hits"}), on="editing_site", how="left", validate="many_to_one")
check("host v3: every record has a host row", cr.gene_unit.notna().all(), f"missing={cr.gene_unit.isna().sum()}")
check("host v3: coloc gene label == host-v3 label (label step applied)", (cr.gene == cr._gene_hits).all(),
      f"mismatches={(cr.gene != cr._gene_hits).sum()}")
cr = cr.drop(columns="_gene_hits")
cr["ensg"] = np.where(cr.host_status == "host", cr.gene_id, "")
check("host v3: ensg is a GENCODE gene_id exactly when the site has a host",
      ((cr.host_status == "host") == cr.ensg.str.startswith("ENSG")).all())
cr["gene_id"] = np.where(cr.host_status == "host", cr.gene_id, cr.host_status.map(LIB.NONE_ID))
check("S3: gene_id is the host id or an explicit 'none (...)' label for every record", cr.gene_id.notna().all() and
      (cr.gene_id.str.startswith("ENSG") | cr.gene_id.str.startswith("none (")).all())
cr["host_gene_type"] = np.where(cr.host_status == "host", cr.host_v3_type, "NA (no edited-strand host)")
cr["host_v2_gene_id"] = cr.host_v2_gene_id.map(LIB.nov)
check("S3: edited_strand present (+/-) for every record", cr.edited_strand.isin(["+", "-"]).all())
info(f"host v3: records by host_status {cr.host_status.value_counts().to_dict()}; v2 labels changed at "
     f"{(cr.gene != cr.gene_v2).sum()} records; host_support {cr.host_support.value_counts().to_dict()}")

# MR-screen hits that never entered colocalization (inherited from 10/11: no cached cis rows)
hits = pd.read_csv(RES / "mr_screen_hits_annotated.tsv", sep="\t")[KEY].drop_duplicates()
info(f"MR-screen hit keys={len(hits)}; with a coloc record={len(hits.merge(cr[KEY]))}; "
     f"never colocalized (no cached cis rows)={len(hits) - len(hits.merge(cr[KEY]))}")

# ---- official .edsite edQTL lead of every record (S3 c/d) -- the GTEx call-set lead, b38 variant_id + dbSNP151 rsID
OFF = LIB.official_leads(zip(cr.editing_site, cr.tissue))
cr = cr.merge(OFF.rename(columns={"variant_id": "edqtl_lead_official", "rs_id_dbSNP151_GRCh38p7": "edqtl_lead_official_rsid",
                                  "pval_nominal": "edqtl_lead_official_p", "variant_pos": "off_pos_tmp"})[
    ["editing_site", "tissue", "edqtl_lead_official", "edqtl_lead_official_rsid", "edqtl_lead_official_p", "off_pos_tmp"]],
    on=["editing_site", "tissue"], how="left", validate="many_to_one")
check("S3: every record has its official .edsite lead (site present in the tissue's .edsite file)", cr.edqtl_lead_official.notna().all())

# ---- deterministic lead variants with tie flags (same inputs/filters as 11_coloc_stageB.R)
otab = {}
for o in cr.outcome.unique():
    d = pd.read_csv(SB / f"outcome_{o}.tsv", sep="\t", usecols=["rsid", "beta", "se", "eaf"])
    d = d[d.rsid.astype(str).str.startswith("rs") & d.beta.notna() & d.se.notna() & (d.se > 0) & (d.eaf > 0) & (d.eaf < 1)]
    otab[o] = d.drop_duplicates("rsid").assign(z=lambda x: (x.beta / x.se).abs())[["rsid", "z"]]
lead_rows = []
for t in cr.tissue.unique():
    e = pd.read_csv(SB / f"edqtl_cis_{t}.tsv", sep="\t", usecols=["editing_site", "rsid", "pval", "slope_se", "maf", "tss_distance"])
    e = e[e.rsid.astype(str).str.startswith("rs") & (e.slope_se > 0) & (e.maf > 0) & (e.maf < 1)]
    egrp = dict(tuple(e.groupby("editing_site")))
    for r in cr[cr.tissue == t].itertuples():
        es = egrp[r.editing_site]
        mn = es.pval.min()
        cis_lead = es[es.pval == mn].rsid.sort_values()
        mg = es.merge(otab[r.outcome], on="rsid")
        mmin = mg.pval.min()
        ed_t = mg[mg.pval == mmin].rsid.sort_values()
        zmax = mg.z.max()
        out_t = mg[mg.z == zmax].rsid.sort_values()
        # official lead vs the allpairs rows: identity = rsID + b38 position (site position + tss_distance); allpairs has no alleles
        om = es[(es.rsid == r.edqtl_lead_official_rsid) & (int(r.editing_site.split("_")[1]) + es.tss_distance == int(r.off_pos_tmp))]
        if len(om) == 0:
            rel = "official lead not among the allpairs cis rows used for ed_lead_cis (rsID + b38 position)"
        elif om.pval.min() == mn:
            rel = ("official lead = allpairs all-cis min-P variant" if len(cis_lead) == 1
                   else f"official lead among {len(cis_lead)} tied allpairs all-cis min-P variants")
        else:
            rel = (f"allpairs all-cis min-P variant differs from the official lead (official lead allpairs P={om.pval.min():.3g}; "
                   f"allpairs min P={mn:.3g})")
        lead_rows.append({"record_key": r.record_key, "ed_lead_cis": cis_lead.iloc[0], "ed_lead_cis_p": mn,
                          "ed_lead_cis_ties": len(cis_lead), "ed_lead_merged": ed_t.iloc[0], "ed_lead_merged_p": mmin,
                          "ed_lead_merged_ties": len(ed_t), "out_lead": out_t.iloc[0], "out_lead_ties": len(out_t),
                          "n_merged": len(mg), "_r_ed": r.ed_lead, "_r_out": r.out_lead, "edqtl_lead_official_vs_allpairs": rel})
ld = pd.DataFrame(lead_rows)
_nm = ld.set_index("record_key").n_merged
_ns = cr.set_index("record_key").nSNP.reindex(_nm.index)
check("merged-set size equals coloc nSNP (inputs reproduced)", (_nm == _ns).all(), f"mismatches={(_nm != _ns).sum()}")
bad_ed = ld[(ld.ed_lead_merged != ld._r_ed) & (ld.ed_lead_merged_ties == 1)]
bad_out = ld[(ld.out_lead != ld._r_out) & (ld.out_lead_ties == 1)]
check("every lead disagreement with the R run is an exact tie", bad_ed.empty and bad_out.empty,
      f"non-tie ed={len(bad_ed)} out={len(bad_out)}")
info(f"lead ties resolved by rsID order: edQTL(merged)={(ld.ed_lead_merged_ties > 1).sum()} records, "
     f"outcome={(ld.out_lead_ties > 1).sum()} records")
cr = cr.drop(columns=["ed_lead", "ed_lead_p", "out_lead", "off_pos_tmp"]).merge(
    ld.drop(columns=["_r_ed", "_r_out", "n_merged"]), on="record_key")
cr["same_lead_variant"] = cr.ed_lead_merged == cr.out_lead
_rel = cr.edqtl_lead_official_vs_allpairs.str.extract(r"^(official lead = |official lead among|allpairs all-cis min-P variant differs|official lead not among)")[0]
info(f"S3 official lead vs allpairs all-cis min-P (883 records): {_rel.value_counts().to_dict()}")

# kidney coverage: exact-coordinate presence in the official GTEx Kidney-Cortex edQTL table
with gzip.open(ROOT / "data/edqtl/extracted/Kidney-Cortex.edsite.txt.gz", "rt") as fh:
    kid = {ln.split("\t", 1)[0] for ln in fh}
cr["kidney_cortex_status"] = np.where(cr.editing_site.isin(kid), "tested in GTEx kidney-cortex edQTL table",
                                      "absent from kidney table (below inclusion coverage or not edited; not assessed)")

# specificity, renamed (C02) -- defined only for the 218 Strong/Moderate records
sp = pd.read_csv(RES / "specificity_crosstissue.tsv", sep="\t")
NOHOST = "not assessed (no edited-strand host)"
_hs = cr.set_index("record_key").host_status
_sk = sp.editing_site + "|" + sp.tissue + "|" + sp.outcome
check("specificity ensg == host v3 gene_id (S/M records with a host); NA exactly where there is no host",
      all((h == "host" and e == cr.set_index("record_key").ensg[k]) or (h != "host" and pd.isna(e))
          for k, e, h in zip(_sk, sp.ensg, _sk.map(_hs))))
spec = pd.DataFrame({
    "editing_site": sp.editing_site, "tissue": sp.tissue, "outcome": sp.outcome,
    "edqtl_lead_gtex": sp.lead_variant,
    "host_qtl_unlinked_index": [("not assessed (index tissue not among the 9)" if t not in NINE else NOHOST if pd.isna(x) else str(tf(x)))
                                for t, x in zip(sp.tissue, sp.editing_specific_host)],
    "anygene_qtl_unlinked_index": [("not assessed (index tissue not among the 9)" if t not in NINE else str(tf(x)))
                                   for t, x in zip(sp.tissue, sp.editing_specific_strict)],
    "host_qtl_unlinked_9tissue": [NOHOST if pd.isna(x) else tf(x) for x in sp.editing_specific_xt],
    "anygene_qtl_unlinked_9tissue": sp.strict_xt.map(tf)})
_a = spec.host_qtl_unlinked_9tissue.map(lambda x: isinstance(x, bool))
check("three-state host flags: not assessed exactly for the S/M records without a host",
      (~_a).sum() == (_sk.map(_hs) != "host").sum(), f"not assessed={(~_a).sum()}")
check("specificity nesting: any-gene-unlinked implies host-unlinked (assessable records)",
      not (spec.anygene_qtl_unlinked_9tissue[_a] & ~spec.host_qtl_unlinked_9tissue[_a].astype(bool)).any())
_nv = pd.read_csv(RES / "specificity_novelCKM.tsv", sep="\t", dtype=str, keep_default_na=False)
_nv = _nv.assign(record_key=_nv.editing_site + "|" + _nv.tissue + "|" + _nv.outcome).set_index("record_key")
_spk = spec.assign(record_key=_sk.values).set_index("record_key")
_n9 = _spk[_spk.tissue.isin(NINE)]
check("S3 (b): registry index-tissue host flag == specificity_novelCKM editing_specific_host at the exact record (S/M records in the 9 tissues; "
      "cross-file identity of the two S2 specificity outputs)",
      all((a == NOHOST and _nv.at[k, "editing_specific_host"] == "NA") or a == str(_nv.at[k, "editing_specific_host"] == "True")
          for k, a in zip(_n9.index, _n9.host_qtl_unlinked_index)), f"records={len(_n9)}")
cr = cr.merge(spec, on=KEY, how="left")
sm = cr.tier_1e5.isin(["Strong", "Moderate"])
check("218 Strong/Moderate records, all with specificity", sm.sum() == 218 and cr.loc[sm, "host_qtl_unlinked_9tissue"].notna().all())
for c in ("host_qtl_unlinked_9tissue", "anygene_qtl_unlinked_9tissue", "host_qtl_unlinked_index", "anygene_qtl_unlinked_index"):
    cr[c] = cr[c].astype(object).where(sm, "not assessed (not Strong/Moderate)")

# gene-level MR representative (C04)
mr = pd.read_csv(RES / "mr_screen_gene_level_fdr.tsv", sep="\t")[
    ["outcome", "gene_unit", "editing_site", "tissue", "rsid", "gene_fdr", "gene_fdr_host_only"]].rename(
    columns={"editing_site": "mr_rep_site", "tissue": "mr_rep_tissue", "rsid": "mr_rep_rsid", "gene_fdr": "mr_gene_fdr",
             "gene_fdr_host_only": "mr_gene_fdr_host_only"})
check("gene-level MR: one row per (outcome, gene_unit)", not mr.duplicated(["outcome", "gene_unit"]).any())
cr = cr.merge(mr, on=["outcome", "gene_unit"], how="left", validate="many_to_one")
has_mr = cr.mr_rep_site.notna()
check("host-only BH FDR present exactly for host units with a gene-level MR row",
      (cr.mr_gene_fdr_host_only.notna() == (has_mr & (cr.host_status == "host"))).all())
cr["mr_gene_fdr_host_only"] = [(LIB.FDR_NOHOST if (m and h != "host") else (f"{x:.6g}" if pd.notna(x) else LIB.FDR_NOMR))
                               for m, h, x in zip(has_mr, cr.host_status, cr.mr_gene_fdr_host_only)]   # S3 round 2: one explicit token per state
check("S3 r2: mr_gene_fdr_host_only is numeric, or exactly one of the two explicit tokens (not a host-gene unit / no gene-level MR row)",
      all(v in (LIB.FDR_NOHOST, LIB.FDR_NOMR) or re.fullmatch(r"[0-9.e+-]+", v) for v in cr.mr_gene_fdr_host_only)
      and ((cr.mr_gene_fdr_host_only == LIB.FDR_NOMR) == ~has_mr).all())
cr["is_mr_rep_record"] = np.where(has_mr, ((cr.editing_site == cr.mr_rep_site) & (cr.tissue == cr.mr_rep_tissue)).astype(str),
                                  "no gene-level MR row")
rep_tier = cr[["editing_site", "tissue", "outcome", "H4_1e5", "tier_1e5"]].rename(
    columns={"editing_site": "mr_rep_site", "tissue": "mr_rep_tissue", "H4_1e5": "mr_rep_coloc_H4", "tier_1e5": "mr_rep_coloc_tier"})
cr = cr.merge(rep_tier, on=["mr_rep_site", "mr_rep_tissue", "outcome"], how="left")
cr["mr_rep_coloc_H4"] = cr.mr_rep_coloc_H4.round(3)
cr["mr_rep_coloc_tier"] = np.where(~has_mr, "no gene-level MR row",
                          np.where(cr.mr_rep_coloc_tier.isna(), "no coloc record (MR site never entered coloc)", cr.mr_rep_coloc_tier))

# coding screen (C09): exact screened record only; three states. Round 2: the host-gene flag is alias-aware AT SOURCE
# (48_rederive_06: host gene_id -> GENCODE v26 + Ensembl symbols), so the former symbol ALIAS patch here is removed.
cs = pd.read_csv(SB / "coding_screen.tsv", sep="\t")
def coding_status(r):
    if tf(r.coding_confounded_hostGene):
        return "host-gene coding proxy (r2>=0.8)"
    return "neighbor-gene coding proxy (r2>=0.8)" if tf(r.coding_confounded_anyGene) else "screened: no coding proxy at r2>=0.8"
cs["coding_screen"] = cs.apply(coding_status, axis=1)
# S3 round 2: the r2>=0.8 protein-altering proxies behind a Stage B positive (any gene), parsed from coding_proxies
cs["coding_screen_proxy_variant"] = [(";".join(sorted(set(re.findall(r"(rs\d+)\(r2=", str(p))))) if lab != "screened: no coding proxy at r2>=0.8" else LIB.PROXY_NONE)
                                     for lab, p in zip(cs.coding_screen, cs.coding_proxies.fillna(""))]
check("Stage B coding screen: every positive lists >=1 proxy rsID, every negative lists none",
      all((v != "" and v != LIB.PROXY_NONE) == (lab != "screened: no coding proxy at r2>=0.8") for v, lab in zip(cs.coding_screen_proxy_variant, cs.coding_screen))
      and (cs.coding_proxies.fillna("").eq("") == cs.coding_screen.eq("screened: no coding proxy at r2>=0.8")).all())
csj = record_join(cs, cr, "coding screen")
cr = cr.merge(csj[["record_key", "coding_screen", "lead", "coding_screen_proxy_variant"]].rename(columns={"lead": "coding_screen_variant"}), on="record_key", how="left")
cr["coding_screen_source"] = np.where(cr.coding_screen.notna(), LIB.CODING_SRC_SB, NS)
cr["coding_screen_role_qualifier"] = np.where(cr.coding_screen.notna(), LIB.CQ_SB, NS)
cr["coding_screen"] = cr.coding_screen.fillna(NS)
cr["coding_screen_variant"] = cr.coding_screen_variant.fillna("")
cr["coding_screen_proxy_variant"] = cr.coding_screen_proxy_variant.fillna(NS)
info(f"coding screen: {len(cs)} screened records; {(cr.coding_screen != NS).sum()} registry records labelled "
     f"(must equal); screened variant differs from ed_lead_cis for "
     f"{((cr.coding_screen != NS) & (cr.coding_screen_variant != cr.ed_lead_cis)).sum()}")
check("coding labels only on screened records", (cr.coding_screen != NS).sum() == len(cs))

# ---- (S3 c) P2.2 coding screen of the kidney-core records (20 records) -> the registry three-state vocabulary
# (INTEGRATION_NOTES item 15). positive_host > positive_neighbor (same precedence as coding_status above);
# screened_negative -> 'screened: no coding proxy at r2>=0.8' (P2.2 wording: 'no qualifying coding proxy detected at r2>=0.8
# in 1000G EUR'; kept verbatim in coding_screen_p22_label_any_role). positive_splice_canonical has no registry label -> refuse.
# S3 round 2 (verifier round 1, major): coding_screen = the COLOC-SIDE role status (status_coloc_side_roles) -- the meaning the
# column has for the Stage B records (their coloc lead). P2.2's record-level status is the union over the coloc-side leads AND the
# gene-MR representative lead; for 2 records the two roles differ (P2.2 F4), so the union would label a colocalising signal
# whose own leads screened negative as a coding proxy. The union and the gene-MR role are kept in their own columns.
p22 = pd.read_csv(P2 / "p22_coding/coding_screen_core_records.tsv", sep="\t", dtype=str, keep_default_na=False)
CORE5 = set(p22.loc[p22.scope == "primary", "record_key"])
check("P2.2: 5 core records (scope 'primary')", len(CORE5) == 5, str(sorted(CORE5)))
P22 = keyed(p22, "P2.2 coding screen")
check("P2.2: every record was 'not screened' before (disjoint from the Stage B screen)", (P22.registry_coding_screen_before == NS).all()
      and set(P22.index).isdisjoint(set(cr.loc[cr.coding_screen != NS, "record_key"])))
_c = cr.set_index("record_key")
check("P2.2: its v2 gene label and H4 agree with the record it lands on (consistency, not the join key)",
      all(_c.at[k, "gene_v2"] == g and abs(_c.at[k, "H4_1e5"] - float(h)) < 1e-6 for k, g, h in zip(P22.index, P22.gene_registry, P22.H4_1e5)))
NEG = "screened: no coding proxy at r2>=0.8"
RANK = {NEG: 0, "neighbor-gene coding proxy (r2>=0.8)": 1, "host-gene coding proxy (r2>=0.8)": 2}


_st = {x for c in ("coding_screen_status", "status_coloc_side_roles", "status_gene_mr_representative_role") for v in P22[c] for x in v.split(";")}
check("P2.2: every status (record-level and both role columns) is in the mappable vocabulary", _st <= {"screened_negative", "positive_host", "positive_neighbor"},
      str(sorted(_st)))


def p22_map(st):
    parts = set(st.split(";"))
    if "positive_host" in parts:
        return "host-gene coding proxy (r2>=0.8)"
    if "positive_neighbor" in parts:
        return "neighbor-gene coding proxy (r2>=0.8)"
    return NEG


def p22_split(k, txt):
    """coding_screen_label_by_role -> {role: (sorted leads, status, sorted r2>=0.8 proxy rsIDs)}"""
    out = {}
    for part in txt.split(" || "):
        m = re.match(r"^(coloc-side leads|gene-MR representative) \[([^\]]+)\]: (.*)$", part)
        if m is None:
            return None
        role = "coloc" if m.group(1) == "coloc-side leads" else "mr"
        pos = re.match(r"^positive_(host|neighbor) -> (.*)$", m.group(3))
        neg = m.group(3).startswith("no qualifying coding proxy detected at r2>=0.8")
        if role in out or bool(pos) == neg:
            return None
        prox = sorted(set(re.findall(r"\((rs\d+)\) r2=", pos.group(2).split("; sub-threshold")[0]))) if pos else []
        out[role] = (sorted(m.group(2).split(", ")), ("positive_" + pos.group(1)) if pos else "screened_negative", prox)
    return out if set(out) == {"coloc", "mr"} else None


P22["_lab"] = P22.status_coloc_side_roles.map(p22_map)
P22["_lab_mr"] = P22.status_gene_mr_representative_role.map(p22_map)
P22["_lab_any"] = P22.coding_screen_status.map(p22_map)
check("P2.2: its record-level status is the union (host > neighbor > negative) of its coloc-side and gene-MR-representative statuses",
      all(RANK[a] == max(RANK[c], RANK[m]) for a, c, m in zip(P22._lab_any, P22._lab, P22._lab_mr)))
check("P2.2: its own record-level label text agrees with the mapped record-level status (positives share the prefix; negatives say 'no qualifying coding proxy')",
      all((lab.startswith("screened") and t.startswith("screened: no qualifying coding proxy")) or t.startswith(lab)
          for lab, t in zip(P22._lab_any, P22.coding_screen_label)))
_sp = {k: p22_split(k, t) for k, t in P22.coding_screen_label_by_role.items()}
check("P2.2: every label_by_role parses into one coloc-side and one gene-MR representative part, each positive or 'no qualifying coding proxy detected'",
      all(v is not None for v in _sp.values()), str([k for k, v in _sp.items() if v is None][:3]))
check("P2.2: label_by_role statuses == its status_coloc_side_roles / status_gene_mr_representative_role columns",
      all(_sp[k]["coloc"][1] == P22.at[k, "status_coloc_side_roles"] and _sp[k]["mr"][1] == P22.at[k, "status_gene_mr_representative_role"] for k in P22.index))
check("P2.2: the gene-MR representative lead in label_by_role == the record's registry mr_rep_rsid (cross-file identity)",
      all(_sp[k]["mr"][0] == [_c.at[k, "mr_rep_rsid"]] for k in P22.index),
      str([(k, _sp[k]["mr"][0], _c.at[k, "mr_rep_rsid"]) for k in P22.index if _sp[k]["mr"][0] != [_c.at[k, "mr_rep_rsid"]]][:2]))
check("P2.2: the variant driving a record-level positive is among the proxies of a positive role; when the coloc side is positive, among ITS proxies",
      all((P22.at[k, "_lab_any"] == NEG) == (P22.at[k, "coding_screen_variant_driving_label"] == "") and
          (P22.at[k, "_lab_any"] == NEG or P22.at[k, "coding_screen_variant_driving_label"] in (_sp[k]["coloc"][2] if P22.at[k, "_lab"] != NEG else _sp[k]["mr"][2]))
          for k in P22.index))


def qualifier(k):
    c, m = P22.at[k, "_lab"], P22.at[k, "_lab_mr"]
    if c == m:
        return LIB.CQ_AGREE
    mr = _sp[k]["mr"]
    if c == NEG:
        return f"{LIB.CQ_MR_ONLY} {mr[0][0]} (r2>=0.8 coding proxy {';'.join(mr[2])}: {m}); see coding_screen_p22_label_by_role"
    return f"coloc-side leads: {c}; gene-MR representative lead {mr[0][0]}: {m}"


P22["_qual"] = [qualifier(k) for k in P22.index]
P22["_var"] = [";".join(_sp[k]["coloc"][0]) for k in P22.index]                     # the screened coloc-side leads
P22["_prox"] = [(";".join(_sp[k]["coloc"][2]) if P22.at[k, "_lab"] != NEG else LIB.PROXY_NONE) for k in P22.index]
check("P2.2: every coloc-side positive names >=1 proxy, every record lists its screened coloc-side leads",
      (P22._var != "").all() and all((p != LIB.PROXY_NONE and p != "") == (lab != NEG) for p, lab in zip(P22._prox, P22._lab)))
i22 = cr.record_key.isin(P22.index)
cr.loc[i22, "coding_screen"] = cr.loc[i22, "record_key"].map(P22._lab)
cr.loc[i22, "coding_screen_variant"] = cr.loc[i22, "record_key"].map(P22._var)
cr.loc[i22, "coding_screen_proxy_variant"] = cr.loc[i22, "record_key"].map(P22._prox)
cr.loc[i22, "coding_screen_role_qualifier"] = cr.loc[i22, "record_key"].map(P22._qual)
cr.loc[i22, "coding_screen_source"] = LIB.CODING_SRC_P22
cr["coding_screen_p22_scope"] = cr.record_key.map(P22.scope).fillna(NS)
cr["coding_screen_p22_status_any_role"] = cr.record_key.map(P22._lab_any).fillna(NS)
cr["coding_screen_p22_status_gene_mr_rep"] = cr.record_key.map(P22._lab_mr).fillna(NS)
cr["coding_screen_p22_label_any_role"] = cr.record_key.map(P22.coding_screen_label).fillna(NS)
cr["coding_screen_p22_label_by_role"] = cr.record_key.map(P22.coding_screen_label_by_role).fillna(NS)
cr["coding_screen_p22_ld_coverage"] = cr.record_key.map(P22.ld_coverage).fillna(NS)
cr["coding_screen_p22_n_subthreshold"] = cr.record_key.map(P22.n_subthreshold_hits).fillna("")
_div = sorted(P22.index[P22._lab != P22._lab_mr])
info(f"S3 coding screen: P2.2 merged at {i22.sum()} records; coloc-side {P22._lab.value_counts().to_dict()}; any-role {P22._lab_any.value_counts().to_dict()}; "
     f"roles differ at {len(_div)} records {_div}; registry coding_screen now {cr.coding_screen.value_counts().to_dict()}")

# cisNAT / antisense screen (C07): all screened records, exact join, three states. Round 2 (amendment A2): the J5 rule
# (opposite-strand QTL partner within 5 kb of the anchor) is labelled for what it is -- 'antisense partner <=5 kb' -- and the
# geometry class of the record (scripts/48_rederive_antisense.py, via 18) is carried as antisense_class.
q1 = pd.read_csv(SB / "q1_cisnat.tsv", sep="\t")
q1j = record_join(q1, cr, "cisNAT screen")
check("antisense screen: class present and consistent with the rule positive (positive <=> class != negative)",
      q1j.antisense_class.notna().all() and ((q1j.antisense_class != AS.NEG_CLASS) == q1j.is_cisNAT_substrate.map(tf)).all())
q1j["antisense_status"] = np.where(q1j.is_cisNAT_substrate.map(tf), AS_POS + q1j.cisNAT_partner.fillna("").astype(str), AS_NEG)
cr = cr.merge(q1j[["record_key", "antisense_status", "antisense_class"]], on="record_key", how="left")
cr["antisense_status"] = cr.antisense_status.fillna(NS)
cr["antisense_class"] = cr.antisense_class.fillna(NS)
pos = q1j[q1j.is_cisNAT_substrate.map(tf)].merge(cr[["record_key", "gene_unit"]], on="record_key")
for _cl, _p0 in (("rule positive, <=5 kb", pos), ("partner overlaps the site or the host body", pos[pos.antisense_class.isin([AS.RECORD_CLASS[0], AS.RECORD_CLASS[1]])]),
                 ("partner spans the editing site", pos[pos.antisense_class == AS.RECORD_CLASS[0]])):
    for _lab, _p in (("all", _p0), ("host records", _p0[_p0.host_status == "host"]), ("no-host records", _p0[_p0.host_status != "host"])):
        info(f"antisense screen [{_cl}] ({_lab}): {len(_p)} site-level records = "
             f"{_p.groupby(['outcome','gene_unit','tissue']).ngroups} unit-tissue-outcome configurations across {_p.gene_unit.nunique()} units "
             f"({_p.loc[_p.host_status == 'host', 'gene_unit'].nunique()} host genes)")
info(f"antisense screen: {len(q1)} screened records ({(q1.host_status == 'host').sum()} with a host, {(q1.host_status != 'host').sum()} without); "
     f"record classes {q1.antisense_class.value_counts().to_dict()}")
check("antisense labels only on screened records; positives == source",
      (cr.antisense_status != NS).sum() == len(q1) and cr.antisense_status.str.startswith(AS_POS).sum() == len(pos)
      and (cr.antisense_class != NS).sum() == len(q1))
check("record count unchanged by joins", len(cr) == 883 and not cr.duplicated(KEY).any(), f"n={len(cr)}")

# ---- (S3 c) SE-calibrated coloc for all 883 records (p46; per-site scale factor c from official significant pairs)
cal = keyed(pd.read_csv(P2 / "p46_calib883/calibrated_coloc_883.tsv", sep="\t", dtype=str, keep_default_na=False), "p46 calibration")
check("p46 calibration: covers all 883 records", set(cal.index) == set(cr.record_key))
_c = cr.set_index("record_key")
_dp = max((_c[f"H{i}_{p}"] - cal[f"H{i}_{p}_primary"].astype(float).reindex(_c.index)).abs().max() for i in range(5) for p in ("1e5", "1e6"))
check("p46 calibration: its primary (uncalibrated) posteriors == the registry posteriors (10 columns, all 883)", _dp <= 1e-6, f"max|d|={_dp:.2g}")
check("p46 calibration: its primary tiers/class == the registry tiers/class",
      all((_c[a] == cal[b].reindex(_c.index)).all() for a, b in (("tier_1e5", "tier_1e5_primary"), ("tier_1e6", "tier_1e6_primary"), ("class_1e6", "class_1e6_primary"))))
_cs = cal.calib_status
check("p46 calibration: status is 'calibrated' or 'not calibratable (...)' for every record",
      (_cs.eq("calibrated") | _cs.str.startswith("not calibratable")).all(), str(_cs.value_counts().to_dict()))
for p in ("1e5", "1e6"):
    blank = cal[f"tier_change_across_c_range_{p}"] == ""
    check(f"p46 calibration: tier_change_across_c_range_{p} blank exactly where the tier is unchanged at median c or not calibratable",
          (blank == cal[f"tier_change_{p}"].isin(["unchanged", "not calibratable"])).all())
    cal[f"tier_change_across_c_range_{p}"] = np.where(~blank, cal[f"tier_change_across_c_range_{p}"],
                                                      np.where(cal[f"tier_change_{p}"] == "unchanged", "n/a (tier unchanged at median c)", "not calibratable"))
CALMAP = {"calib_status": "calib_status", "c": "calib_c", "c_min": "calib_c_min", "c_max": "calib_c_max", "n_shared": "calib_n_shared",
          "H4_1e5_cal": "H4_1e5_cal", "H4_1e6_cal": "H4_1e6_cal", "tier_1e5_cal": "tier_1e5_cal", "tier_1e6_cal": "tier_1e6_cal",
          "class_1e6_cal": "class_1e6_cal", "tier_change_1e5": "calib_tier_change_1e5", "tier_change_1e6": "calib_tier_change_1e6",
          "tier_change_at_extreme_only_1e5": "calib_tier_change_at_extreme_only_1e5", "tier_change_at_extreme_only_1e6": "calib_tier_change_at_extreme_only_1e6",
          "tier_change_across_c_range_1e5": "calib_tier_across_c_range_1e5", "tier_change_across_c_range_1e6": "calib_tier_across_c_range_1e6",
          "SM_status_1e5": "calib_SM_status_1e5"}
for a, b in CALMAP.items():
    cr[b] = cr.record_key.map(cal[a])
info(f"S3 calibration: {cr.calib_status.value_counts().to_dict()}; tier change at median c (1e-5) {cr.calib_tier_change_1e5.value_counts().to_dict()}; "
     f"S/M status {cr.calib_SM_status_1e5.value_counts().to_dict()}")

# ---- (S3 c) S12 v3 kidney editing status (p47; exact adenosine, three-state) -- 4 core sites x 49 tissues
s12 = pd.read_csv(P2 / "p47_s12v3/kidney_editing_levels_v3.tsv", sep="\t", dtype=str, keep_default_na=False)
check("S12 v3: row_key unique; 4 sites x 49 tissues", s12.row_key.is_unique and len(s12) == 196 and s12.edsite_pos.nunique() == 4)
_s12st = s12.set_index("row_key")
_kc = s12[s12.tissue == "Kidney-Cortex"].set_index("edsite_pos")
check("S12 v3: one Kidney-Cortex row per site", len(_kc) == 4 and _kc.index.is_unique)
_ins = cr.editing_site.isin(_kc.index)
check("S12 v3: its edited strand == the registry edited strand at its sites (cross-file identity)",
      (cr.loc[_ins, "edited_strand"] == cr.loc[_ins, "editing_site"].map(_kc.edited_strand)).all())
check("S12 v3: every in-scope record's tissue has an S12 row", all(f"{s}|{t}" in _s12st.index for s, t in zip(cr.loc[_ins, "editing_site"], cr.loc[_ins, "tissue"])))
cr["kidney_editing_s12v3"] = np.where(_ins, cr.editing_site.map(_kc.tissue_status), LIB.S12_OUT)
cr["kidney_editing_s12v3_mean"] = np.where(_ins, cr.editing_site.map(_kc.mean_editing_full), "")
cr["kidney_editing_s12v3_n_quantified"] = np.where(_ins, cr.editing_site.map(_kc.n_quantified), "")
cr["index_tissue_editing_s12v3"] = [(_s12st.at[f"{s}|{t}", "tissue_status"] if i else LIB.S12_OUT)
                                    for s, t, i in zip(cr.editing_site, cr.tissue, _ins)]
info(f"S3 S12 v3: {int(_ins.sum())} records at the 4 S12 sites; kidney status {cr.loc[_ins, 'kidney_editing_s12v3'].value_counts().to_dict()}")

# ---- (S3 c) P2.3 kidney evidence (5 core records)
L23 = keyed(pd.read_csv(P2 / "p23_kidney/locus_status.tsv", sep="\t", dtype=str, keep_default_na=False), "P2.3 locus_status", CORE5)
_c = cr.set_index("record_key")
check("P2.3: its edited strand == the registry edited strand (cross-file identity)", all(_c.at[k, "edited_strand"] == s for k, s in L23.edited_strand.items()))
check("P2.3: its GTEx-matrix kidney editing call agrees with S12 v3 (P2.3 'detected'/'not assessed' prefix == p47 Kidney-Cortex status)",
      all(t.startswith(_kc.at[k.split("|")[0], "tissue_status"]) for k, t in L23.kidney_editing_GTEx_matrix.items()))
KQ = pd.read_csv(P2 / "p23_kidney/kidney_eqtl_coloc.tsv", sep="\t", dtype=str, keep_default_na=False)
K1 = KQ[KQ.pair_type == "(i) edQTL_vs_kidney_eQTL"]
check("P2.3 kidney coloc (i): every core record has edQTL x kidney-eQTL rows", set(K1.record_key) == CORE5)
_loc_site = K1.assign(site=K1.record_key.str.split("|").str[0]).groupby("locus").site.unique()
check("P2.3 kidney coloc: each locus label maps to exactly one core editing site (derived from its own (i) rows)",
      all(len(s) == 1 for s in _loc_site))
LOCSITE = {l: s[0] for l, s in _loc_site.items()}
K2 = KQ[KQ.pair_type == "(ii) kidney_eQTL_vs_GWAS"]
kq_cols = {c: {} for c in ("kidney_host_eqtl_H4_1e5", "kidney_host_eqtl_H4_1e6", "kidney_host_eqtl_tier_1e5", "kidney_host_eqtl_tier_1e6",
                           "kidney_host_eqtl_x_outcome_H4_1e5", "kidney_host_eqtl_x_outcome_H4_1e6")}
for k in sorted(CORE5):
    gid, outc, site = _c.at[k, "gene_id"], k.split("|")[2], k.split("|")[0]
    hr = K1[(K1.record_key == k) & (K1.ensg == gid)]
    check(f"P2.3 kidney coloc: host {gid} has exactly one edQTL x kidney-eQTL row for {k} (joined on gene_id)", len(hr) == 1)
    hr = hr.iloc[0]
    check(f"P2.3 kidney coloc: tier of {k} x {gid} reproduces the registry rule", tier_of(hr, "1e5") == hr.tier_1e5 and tier_of(hr, "1e6") == hr.tier_1e6)
    kq_cols["kidney_host_eqtl_H4_1e5"][k], kq_cols["kidney_host_eqtl_H4_1e6"][k] = fmt(hr.H4_1e5, 6), fmt(hr.H4_1e6, 6)
    kq_cols["kidney_host_eqtl_tier_1e5"][k], kq_cols["kidney_host_eqtl_tier_1e6"][k] = hr.tier_1e5, hr.tier_1e6
    loc = [l for l, s in LOCSITE.items() if s == site]
    h2 = K2[K2.locus.isin(loc) & (K2.trait1 == f"keQTL|{gid}") & (K2.trait2 == f"GWAS|{outc}")]
    check(f"P2.3 kidney coloc: at most one host kidney-eQTL x {outc} row for {k}", len(h2) <= 1)
    kq_cols["kidney_host_eqtl_x_outcome_H4_1e5"][k] = fmt(h2.H4_1e5.iloc[0], 6) if len(h2) else ""
    kq_cols["kidney_host_eqtl_x_outcome_H4_1e6"][k] = fmt(h2.H4_1e6.iloc[0], 6) if len(h2) else ""
A23 = "assessed (P2.3 kidney locus audit: GTEx v8 Kidney-Cortex eQTL coloc, Susztak lookup, REDIportal)"
cr["kidney_p23_status"] = np.where(cr.record_key.isin(CORE5), A23, NS)
for a, b in (("edQTL_vs_kidney_eQTL", "kidney_edqtl_x_kidney_eqtl"), ("kidney_eQTL_vs_record_outcome", "kidney_eqtl_x_outcome"),
             ("kidney_eQTL_vs_BUN", "kidney_eqtl_x_BUN"), ("competing_kidney_expression_mechanism", "kidney_competing_expression"),
             ("susztak_lookup", "kidney_susztak_lookup"), ("kidney_editing_REDIportal", "kidney_editing_rediportal"),
             ("outcome_signal_in_window", "kidney_outcome_window_signal")):
    cr[b] = cr.record_key.map(L23[a]).fillna(NS)
for b, d in kq_cols.items():
    cr[b] = cr.record_key.map(d).fillna(NS if "tier" in b else "")
info(f"S3 P2.3 kidney: {cr.kidney_p23_status.eq(A23).sum()} records; host kidney-eQTL coloc tiers "
     f"{dict(zip(sorted(CORE5), [kq_cols['kidney_host_eqtl_tier_1e5'][k] + '/' + kq_cols['kidney_host_eqtl_tier_1e6'][k] for k in sorted(CORE5)]))}")

# ---- (S3 c) P2.4 BUN coloc (5 core records; Wuttke 2019 BUN, European ancestry)
bc = pd.read_csv(P2 / "p24_bridges/bun_coloc.tsv", sep="\t", dtype=str, keep_default_na=False)
check("P2.4 BUN: record set == the 5 core records", set(bc.record_key) == CORE5)
check("P2.4 BUN: one row per (record, analysis, input)", not bc.duplicated(["record_key", "analysis", "input"]).any())
_pt = bc.loc[bc.input.str.startswith("primary"), "trait2"]          # the P-value-input sensitivity rows do not restate the cohort
_N = set(re.findall(r"N=(\d+)", " ".join(_pt)))
check("P2.4 BUN: every primary row names the Wuttke 2019 European-ancestry ('EA') file with one sample size",
      len(_N) == 1 and _pt.str.contains("Wuttke2019 EA ").all() and _pt.str.contains(r"N=\d+").all(), str(_N))
BUN_N = _N.pop()
for p in ("1e5", "1e6"):
    s = bc[[f"H{i}_{p}" for i in range(5)]].astype(float).sum(axis=1)
    check(f"P2.4 BUN: posteriors sum to 1 at p12={p}", (s - 1).abs().max() < 1e-6)
ABUN = f"assessed (P2.4 coloc.abf vs BUN: Wuttke 2019 EA, N={BUN_N})"
bun_cols = {c: {} for c in ("bun_edqtl_H4_1e5", "bun_edqtl_H4_1e6", "bun_edqtl_tier_1e5", "bun_edqtl_tier_1e6", "bun_edqtl_H4_1e5_pval_input",
                            "bun_egfr_x_bun_H4_1e5", "bun_egfr_x_bun_H4_1e6", "bun_window_lead")}
for k in sorted(CORE5):
    d = bc[bc.record_key == k]
    pr = d[(d.analysis == "edQTL_vs_BUN") & d.input.str.startswith("primary")]
    se = d[(d.analysis == "edQTL_vs_BUN") & d.input.str.startswith("sensitivity")]
    eb = d[(d.analysis == "eGFR_vs_BUN") & d.input.str.startswith("primary")]
    check(f"P2.4 BUN: {k} has the primary, P-value-input sensitivity and eGFR-x-BUN rows", len(pr) == len(se) == len(eb) == 1)
    pr, se, eb = pr.iloc[0], se.iloc[0], eb.iloc[0]
    bun_cols["bun_edqtl_H4_1e5"][k], bun_cols["bun_edqtl_H4_1e6"][k] = fmt(pr.H4_1e5, 6), fmt(pr.H4_1e6, 6)
    bun_cols["bun_edqtl_tier_1e5"][k], bun_cols["bun_edqtl_tier_1e6"][k] = tier_of(pr, "1e5"), tier_of(pr, "1e6")
    bun_cols["bun_edqtl_H4_1e5_pval_input"][k] = fmt(se.H4_1e5, 6)
    bun_cols["bun_egfr_x_bun_H4_1e5"][k], bun_cols["bun_egfr_x_bun_H4_1e6"][k] = fmt(eb.H4_1e5, 6), fmt(eb.H4_1e6, 6)
    bun_cols["bun_window_lead"][k] = pr.lead2
cr["bun_coloc_status"] = np.where(cr.record_key.isin(CORE5), ABUN, NS)
for b, d in bun_cols.items():
    cr[b] = cr.record_key.map(d).fillna(NS if ("tier" in b or "lead" in b) else "")
info(f"S3 P2.4 BUN: edQTL x BUN H4 (1e-5/1e-6) " + "; ".join(f"{k.split('|')[0]} {bun_cols['bun_edqtl_H4_1e5'][k]}/{bun_cols['bun_edqtl_H4_1e6'][k]} "
                                                          f"({bun_cols['bun_edqtl_tier_1e5'][k]}/{bun_cols['bun_edqtl_tier_1e6'][k]})" for k in sorted(CORE5)))

# ---- (S3 c) P2.4 source bridge (official call set vs public allpairs; 5 core records)
SBR = keyed(pd.read_csv(P2 / "p24_bridges/source_bridge.tsv", sep="\t", dtype=str, keep_default_na=False), "P2.4 source bridge", CORE5)
_c = cr.set_index("record_key")
check("P2.4 source bridge: its official lead (rsID and b38 variant) == the .edsite lead derived here (cross-file identity)",
      all(_c.at[k, "edqtl_lead_official_rsid"] == r.official_lead_rsid and _c.at[k, "edqtl_lead_official"] == r.official_lead_variant
          for k, r in SBR.iterrows()))
_dc = max(abs(float(r.calib_c_median) - float(_c.at[k, "calib_c"])) for k, r in SBR.iterrows())
check("P2.4 source bridge: its median z-ratio c == the p46 calibration factor c (same estimator; p46 stores 8 significant digits, |d| < 1e-7)",
      _dc < 1e-7, f"max|d|={_dc:.2g}")
ASB = "assessed (P2.4 source bridge: official GTEx call set vs public allpairs)"
cr["source_bridge_status"] = np.where(cr.record_key.isin(CORE5), ASB, NS)
cr["allpairs_vs_official_c_median"] = cr.record_key.map(SBR.calib_c_median.map(lambda v: fmt(v, 6))).fillna("")
cr["allpairs_vs_official_disagreement"] = cr.record_key.map(SBR.disagreement_label).fillna(NS)
cr["official_lead_eq_coloc_input_lead"] = cr.record_key.map(SBR.official_lead_eq_coloc_input_lead).fillna(NS)

# ---- (S3 c) P2.4 SuSiE: explicit model statuses (flagged / attempted / converged / resolved)
SS = pd.read_csv(P2 / "p24_bridges/susie_status.tsv", sep="\t", dtype=str, keep_default_na=False)
check("P2.4 SuSiE: one row per (record, trait pair); records within the 5 core records", not SS.duplicated(["record_key", "trait_pair"]).any()
      and set(SS.record_key) <= CORE5)
SUS = sorted(set(SS.record_key))
sus = {c: {} for c in ("susie_flagged", "susie_attempted", "susie_converged", "susie_resolved", "susie_H4_1e5", "susie_H4_1e6",
                       "susie_qualifiers", "susie_edqtl_x_BUN", "susie_egfr_x_BUN")}


check("P2.4 SuSiE: attempted / converged / full_set_converged_a / _b are TRUE or FALSE in every row",
      SS[["attempted", "converged", "full_set_converged_a", "full_set_converged_b"]].isin(["TRUE", "FALSE"]).all(axis=None))


def yn(x):
    assert x in ("TRUE", "FALSE"), x
    return "yes" if x == "TRUE" else "no"


def conv_label(r):
    """S3 round 2: lead the convergence status with its scope (CELA2B converged on the common set only; the full-set eGFR fit did not)"""
    if yn(r.converged) == "no":
        return "no"
    yn(r.full_set_converged_a), yn(r.full_set_converged_b)
    tp = r["trait_pair"] if "trait_pair" in r.index else r.name          # trait1_vs_trait2; full_set_converged_a/_b follow that order
    bad = [t for t, f in zip(tp.split("_vs_"), (r.full_set_converged_a, r.full_set_converged_b)) if f != "TRUE"]
    return "yes (common set and every full set)" if not bad else f"common set only (full-set fit not converged for {', '.join(bad)})"


def susie_compact(r):
    s = (f"attempted {yn(r.attempted)}; converged: {conv_label(r)} ({r.convergence_scope}); {r.cs_level_result}; state: {r.state}")
    return s + (f"; PP.H4 {float(r.coloc_susie_max_PP_H4_1e5):.3f}/{float(r.coloc_susie_max_PP_H4_1e6):.3f}" if r.coloc_susie_max_PP_H4_1e5 else "")


for k in SUS:
    d = SS[SS.record_key == k].set_index("trait_pair")
    o = k.split("|")[2]
    check(f"P2.4 SuSiE: {k} has edQTL_vs_{o}, edQTL_vs_BUN and eGFR_vs_BUN rows", {f"edQTL_vs_{o}", "edQTL_vs_BUN", "eGFR_vs_BUN"} <= set(d.index))
    mrow = d.loc[f"edQTL_vs_{o}"]
    sus["susie_flagged"][k] = mrow.flagged
    sus["susie_attempted"][k] = yn(mrow.attempted)
    sus["susie_converged"][k] = f"{conv_label(mrow)}: {mrow.convergence_scope}"
    sus["susie_resolved"][k] = f"{mrow.cs_level_result} | state: {mrow.state}"
    sus["susie_H4_1e5"][k], sus["susie_H4_1e6"][k] = fmt(mrow.coloc_susie_max_PP_H4_1e5, 6), fmt(mrow.coloc_susie_max_PP_H4_1e6, 6)
    sus["susie_qualifiers"][k] = mrow.qualifiers or "none"
    sus["susie_edqtl_x_BUN"][k], sus["susie_egfr_x_BUN"][k] = susie_compact(d.loc["edQTL_vs_BUN"]), susie_compact(d.loc["eGFR_vs_BUN"])
    check(f"P2.4 SuSiE: {k} flagged 'yes' and PP.H4 present iff a CS-level shared result", mrow.flagged.startswith("yes")
          and (sus["susie_H4_1e5"][k] != "") == mrow.cs_level_result.startswith("CS-level shared"))
NOTFL = "no (outside the P2.4 SuSiE scope: the eGFR records of the 4 kidney-core loci)"
for c, dflt in (("susie_flagged", NOTFL), ("susie_attempted", LIB.SUSIE_ATT_OUT), ("susie_converged", "not attempted"), ("susie_resolved", "not attempted"),
                ("susie_H4_1e5", ""), ("susie_H4_1e6", ""), ("susie_qualifiers", "not attempted"), ("susie_edqtl_x_BUN", "not attempted"),
                ("susie_egfr_x_BUN", "not attempted")):
    cr[c] = cr.record_key.map(sus[c]).fillna(dflt)
info(f"S3 P2.4 SuSiE: flagged/attempted {len(SUS)} records; core records not flagged: {sorted(CORE5 - set(SUS))}")

# ---- (S3 c) P2.6 TRAP1 (registry v2 'DNASE1') locus: pairwise coloc, GTEx v8 eQTL, +/-250 kb, published scale (P2.6 primary)
PW = pd.read_csv(P2 / "p26_dnase1/pairwise_coloc.tsv", sep="\t", dtype=str, keep_default_na=False)
K26 = set(PW.record_key_registry) - {""}
check("P2.6: exactly one registry record carries P2.6 results, and it is a core record", len(K26) == 1 and K26 <= CORE5, str(K26))
k26 = next(iter(K26))
s26, t26, o26 = k26.split("|")
_r26 = cr.set_index("record_key").loc[k26]
prim = PW[(PW.window_kb == "250") & (PW.scale == "published") & (PW.input2 == "beta/se")]
GMOD = LIB.GeneModel(*LIB.load_gtf(say=info))


def sym2id(sym):
    hit = GMOD.G[(GMOD.G.gene_name == sym) & ~GMOD.G.index.str.contains("_PAR_Y")]
    check(f"P2.6: symbol {sym} maps to exactly one GENCODE v26 gene_id", len(hit) == 1)
    return hit.index[0]


eq = prim[(prim.trait1 == f"edQTL:{s26}:{t26}") & prim.trait2.str.startswith("eQTL:")].copy()
eq["gid"] = eq.trait2.str.split(":").str[1].map(sym2id)
hrow = eq[eq.gid == _r26.gene_id]
check(f"P2.6: one edQTL x host-eQTL row whose gene_id == the registry host ({_r26.gene_id})", len(hrow) == 1)
hrow = hrow.iloc[0]
hsym = hrow.trait2.split(":")[1]
for col in ("tier_1e5_registry_rule", "tier_1e6_registry_rule"):
    check(f"P2.6: {col} of the host row reproduces the registry rule", tier_of(hrow, col.split("_")[1]) == hrow[col])
opp = eq[eq.gid != _r26.gene_id]
check("P2.6: every other eQTL gene of the edQTL rows is on the strand opposite the edited strand", (opp.gid.map(GMOD.G.strand) != _r26.edited_strand).all())
hx = prim[(prim.trait1 == f"eQTL:{hsym}:{t26}") & (prim.trait2 == f"GWAS:{o26}:(GWAS)")]
kx = prim[(prim.trait1 == f"eQTL:{hsym}:Kidney-Cortex") & (prim.trait2 == f"GWAS:{o26}:(GWAS)")]
check("P2.6: one host-eQTL x outcome row (index tissue) and one in Kidney-Cortex", len(hx) == 1 and len(kx) == 1)
hx, kx = hx.iloc[0], kx.iloc[0]
A26 = "assessed (P2.6 pairwise coloc.abf: GTEx v8 eQTL, +/-250 kb, published scale)"
p26 = {"p26_status": A26, "p26_host_eqtl_coloc_H4_1e5": fmt(hrow.H4_1e5, 6), "p26_host_eqtl_coloc_H4_1e6": fmt(hrow.H4_1e6, 6),
       "p26_host_eqtl_coloc_tier_1e5": hrow.tier_1e5_registry_rule, "p26_host_eqtl_coloc_tier_1e6": hrow.tier_1e6_registry_rule,
       "p26_host_eqtl_x_outcome_H4_1e5": fmt(hx.H4_1e5, 6), "p26_host_eqtl_x_outcome_H4_1e6": fmt(hx.H4_1e6, 6),
       "p26_opposite_strand_gene_eqtl_coloc": "; ".join(f"{GMOD.label(g)} [{g}] (opposite strand) eQTL: H4 {float(a):.3f}/{float(b):.3f} ({c}/{d})"
                                                        for g, a, b, c, d in zip(opp.gid, opp.H4_1e5, opp.H4_1e6, opp.tier_1e5_registry_rule, opp.tier_1e6_registry_rule)) or "none",
       "p26_kidney_host_eqtl_x_outcome": f"{hsym} [{_r26.gene_id}] Kidney-Cortex eQTL x {o26}: H4 {float(kx.H4_1e5):.3f}/{float(kx.H4_1e6):.3f} "
                                         f"({kx.tier_1e5_registry_rule}/{kx.tier_1e6_registry_rule})"}
for c, v in p26.items():
    cr[c] = np.where(cr.record_key == k26, v, NS if (c in LIB.BLOCK_TEXT["p26_status"] or c == "p26_status") else "")
info(f"S3 P2.6: {k26} host {hsym} [{_r26.gene_id}]: edQTL x host eQTL H4 {p26['p26_host_eqtl_coloc_H4_1e5']}/{p26['p26_host_eqtl_coloc_H4_1e6']}; "
     f"host eQTL x {o26} {p26['p26_host_eqtl_x_outcome_H4_1e5']}/{p26['p26_host_eqtl_x_outcome_H4_1e6']}; {p26['p26_opposite_strand_gene_eqtl_coloc']}")
check("record count unchanged by the Phase 2 joins", len(cr) == 883 and cr.record_key.is_unique, f"n={len(cr)}")
cr = cr.copy()                                   # de-fragment after the column-by-column Phase 2 joins (no value change)

COLS = ["record_key", "editing_site", "tissue", "outcome", "outcome_accession", "gene", "ensg", "recoding", "nSNP",
        "H0_1e5", "H1_1e5", "H2_1e5", "H3_1e5", "H4_1e5", "H012_1e5", "RCP_1e5", "tier_1e5",
        "H0_1e6", "H1_1e6", "H2_1e6", "H3_1e6", "H4_1e6", "H012_1e6", "RCP_1e6", "tier_1e6", "class_1e6",
        "edqtl_lead_gtex", "ed_lead_cis", "ed_lead_cis_p", "ed_lead_cis_ties", "ed_lead_merged", "ed_lead_merged_p",
        "ed_lead_merged_ties", "out_lead", "out_lead_ties", "same_lead_variant", "top_snp_H4", "top_snp_PP",
        "kidney_cortex_status", "host_qtl_unlinked_index", "anygene_qtl_unlinked_index", "host_qtl_unlinked_9tissue",
        "anygene_qtl_unlinked_9tissue", "mr_rep_site", "mr_rep_tissue", "mr_rep_rsid", "mr_gene_fdr", "is_mr_rep_record",
        "mr_rep_coloc_H4", "mr_rep_coloc_tier", "coding_screen", "coding_screen_variant", "antisense_status",
        "gene_v2", "host_status", "gene_unit", "antisense_class", "mr_gene_fdr_host_only"]
COLS_V3 = {  # block -> new columns (registry v3, S3); a legend row is written for each
    "host v3 (S3 a)": ["gene_id", "edited_strand", "host_support", "site_location", "site_location_detail", "host_gene_type", "host_v2_gene_id"],
    "official edQTL lead (S3 c/d)": ["edqtl_lead_official", "edqtl_lead_official_rsid", "edqtl_lead_official_p", "edqtl_lead_official_vs_allpairs"],
    "calibrated coloc, p46 (S3 c)": list(CALMAP.values()),
    "coding screen P2.2 (S3 c)": ["coding_screen_source", "coding_screen_proxy_variant", "coding_screen_role_qualifier", "coding_screen_p22_scope"]
                                 + LIB.P22_ROLE_COLS + ["coding_screen_p22_ld_coverage", "coding_screen_p22_n_subthreshold"],
    "kidney P2.3 (S3 c)": ["kidney_p23_status", "kidney_edqtl_x_kidney_eqtl", "kidney_host_eqtl_H4_1e5", "kidney_host_eqtl_H4_1e6",
                           "kidney_host_eqtl_tier_1e5", "kidney_host_eqtl_tier_1e6", "kidney_host_eqtl_x_outcome_H4_1e5",
                           "kidney_host_eqtl_x_outcome_H4_1e6", "kidney_eqtl_x_outcome", "kidney_eqtl_x_BUN", "kidney_competing_expression",
                           "kidney_susztak_lookup", "kidney_editing_rediportal", "kidney_outcome_window_signal"],
    "S12 v3 kidney editing, p47 (S3 c)": ["kidney_editing_s12v3", "kidney_editing_s12v3_mean", "kidney_editing_s12v3_n_quantified", "index_tissue_editing_s12v3"],
    "BUN coloc P2.4 (S3 c)": ["bun_coloc_status"] + list(bun_cols),
    "source bridge P2.4 (S3 c)": ["source_bridge_status", "allpairs_vs_official_c_median", "allpairs_vs_official_disagreement", "official_lead_eq_coloc_input_lead"],
    "SuSiE P2.4 (S3 c)": list(sus),
    "TRAP1 locus P2.6 (S3 c)": list(p26)}
ALLC = COLS + [c for v in COLS_V3.values() for c in v]
check("S3: no duplicated output column", len(ALLC) == len(set(ALLC)))
check("S3: every Phase 2 block column named in the shared library exists",
      all(c in ALLC for d in (LIB.BLOCK_TEXT, LIB.BLOCK_NUM) for v in d.values() for c in v) and all(c in ALLC for c in LIB.CAL_NUM + LIB.CAL_LAB))
cr = cr.sort_values(["tier_1e5", "H4_1e5", "record_key"], ascending=[True, False, True], kind="mergesort")
cr[ALLC].to_csv(OUT / "coloc_records.tsv", sep="\t", index=False, float_format="%.6g")

# ------------------------------------------------------------------ 2. evidence axes (one row per S/M gene_unit x outcome)
smr = cr[cr.tier_1e5.isin(["Strong", "Moderate"])]
srt = smr.sort_values(["H4_1e5", "record_key"], ascending=[False, True], kind="mergesort")
rep = srt.groupby(["gene_unit", "outcome"], as_index=False).first()
# near-tie (dH4 < 1e-5) flagged so a reader can see when the representative choice is effectively arbitrary
top_tie = srt.groupby(["gene_unit", "outcome"]).H4_1e5.apply(lambda s: ((s.max() - s) < 1e-5).sum() > 1).rename("rep_tie").reset_index()
check("one label per gene_unit", (smr.groupby("gene_unit").gene.nunique() == 1).all())
_cl = pd.read_csv(ROOT / "results/phase2/p45_host_v3/claims.tsv", sep="\t", dtype=str).set_index("claim_id")["value"]
_hostg = rep.loc[rep.host_status == "host", "gene_id"].nunique()
check("S/M host-gene count == independently verified host-v3 claim S1A.24 (results/phase2/p45_host_v3/claims.tsv)",
      _hostg == int(_cl["S1A.24"]), f"registry={_hostg} p45={_cl['S1A.24']}")
_v2pairs = smr.drop_duplicates(["gene_v2", "outcome"]);
check("v2 traceability: S/M gene_v2 x outcome pairs == 70 and gene_v2 == 61 (the v2 resource)",
      len(_v2pairs) == 70 and smr.gene_v2.nunique() == 61, f"pairs={len(_v2pairs)} genes={smr.gene_v2.nunique()}")
info(f"S/M units x outcome = {len(rep)} ({(rep.host_status == 'host').sum()} host-gene pairs across {_hostg} host genes; "
     f"{(rep.host_status != 'host').sum()} no-host unit pairs across {rep.loc[rep.host_status != 'host', 'gene_unit'].nunique()} units); "
     f"p45 convention (no-host pooled per outcome) = {(rep.host_status == 'host').sum() + rep.loc[rep.host_status != 'host', 'outcome'].nunique()} "
     f"(p45 claim S1A.27: {_cl['S1A.27']})")


def agg_coding(s):
    s = set(s)
    for lab in ("host-gene coding proxy (r2>=0.8)", "neighbor-gene coding proxy (r2>=0.8)", "screened: no coding proxy at r2>=0.8"):
        if lab in s:
            return lab + (" [not all records screened]" if NS in s else "")
    return NS


def agg_antisense(s):
    s = set(s)
    posl = sorted(x for x in s if x.startswith(AS_POS))
    if posl:
        return "; ".join(posl)
    if AS_NEG in s:
        return AS_NEG + (" [not all records screened]" if NS in s else "")
    return NS


def agg_antisense_class(s):
    """best geometry class among the pair's S/M records (spans site > overlaps host body > within 5 kb > negative)"""
    s = set(s)
    for lab in (AS.RECORD_CLASS[0], AS.RECORD_CLASS[1], AS.RECORD_CLASS[2]):
        if lab in s:
            return lab
    if AS.NEG_CLASS in s:
        return AS.NEG_CLASS + (" [not all records screened]" if NS in s else "")
    return NS


def agg_keyed(ks, vals, skip):
    """'record_key: value' for the pair's records whose value is not `skip`; `skip` itself when none"""
    got = [f"{k}: {v}" for k, v in sorted(zip(ks, vals)) if v != skip]
    return " || ".join(got) if got else skip


agg = smr.groupby(["gene_unit", "outcome"]).agg(
    n_SM_records=("record_key", "size"),
    any_host_unlinked=("host_qtl_unlinked_9tissue", lambda s: NOHOST if all(x == NOHOST for x in s) else bool(any(x is True for x in s))),
    any_anygene_unlinked=("anygene_qtl_unlinked_9tissue", lambda s: bool(any(x is True for x in s))),
    coding=("coding_screen", agg_coding), antisense=("antisense_status", agg_antisense),
    antisense_best=("antisense_class", agg_antisense_class),
    kidney=("kidney_cortex_status", lambda s: (f"{sum(x.startswith('tested') for x in s)}/{len(s)} records tested in kidney-cortex table")),
    any_same_lead=("same_lead_variant", "any")).reset_index()
def coding_role_note(d):
    """S3 round 2: the pair's S/M records whose P2.2 coding label is positive only via the gene-MR representative lead (their
    coloc-side leads screened negative); M_coding_screen aggregates the coloc-side labels"""
    div = agg_keyed(d.record_key, d.coding_screen_role_qualifier.where(d.coding_screen_role_qualifier.str.startswith(LIB.CQ_MR_ONLY), ""), "")
    if div:
        return div
    return LIB.CQ_AGREE + " (every P2.2-screened S/M record of the pair)" if (d.coding_screen_source == LIB.CODING_SRC_P22).any() else NS


agg2 = smr.groupby(["gene_unit", "outcome"]).apply(lambda d: pd.Series({
    "s12": agg_keyed(d.record_key, d.kidney_editing_s12v3, LIB.S12_OUT),
    "kcomp": agg_keyed(d.record_key, d.kidney_competing_expression, NS),
    "crole": coding_role_note(d)}), include_groups=False).reset_index()
gl = pd.read_csv(SB / "gene_level_all.tsv", sep="\t")[["gene_unit", "outcome", "needs_susie"]]
check("gene_level_all: one row per (gene_unit, outcome)", not gl.duplicated(["gene_unit", "outcome"]).any())
bun = pd.read_csv(SB / "BUN_dumbbell_sourcedata.tsv", sep="\t")
eas = pd.read_csv(SB / "replication_eGFR_EAS.tsv", sep="\t")
eas_u = eas.drop_duplicates(["gene_unit", "rsid"])
eas_s = eas_u.groupby("gene_unit").agg(n_unique=("rsid", "size"), n_conc=("concordant", lambda s: int(s.map(tf).sum()))).reset_index()
eas_s = eas_s.merge(eas.groupby("gene_unit").size().rename("n_records").reset_index(), on="gene_unit")
info(f"EAS variant-outcome check: {len(eas)} records = {len(eas_u)} unique unit-variant pairs "
     f"({int(eas_u.concordant.map(tf).sum())} sign-concordant)")
ax = (rep.merge(agg, on=["gene_unit", "outcome"]).merge(agg2, on=["gene_unit", "outcome"]).merge(gl, on=["gene_unit", "outcome"], how="left")
      .merge(top_tie, on=["gene_unit", "outcome"]))
check("axes: every pair has a needs_susie value from gene_level_all", ax.needs_susie.notna().all())
retired("SuSiE annotations land on existing pairs",
        "hard-coded SUSIE dict for ALDOA/CELA2B eGFR (source scripts/21_coloc_susie.R) superseded by P2.4 (results/phase2/p24_bridges/susie_status.tsv): the original SuSiE selection was inverted (INTEGRATION_NOTES item 10), "
        "ALDOA's PP.H4 is 0.971 not 0.943, and CELA2B converged on the common set (only the full-set eGFR fit did not); replaced by new invariant I11")
axes = pd.DataFrame({
    "gene": ax.gene, "outcome": ax.outcome, "representative_record": ax.record_key,
    "representative_tied": ax.rep_tie, "n_SM_records": ax.n_SM_records,
    # AXIS 1 -- statistical support for a shared molecular-outcome signal (representative record)
    "S_tier_default": ax.tier_1e5, "S_H4_default": ax.H4_1e5.round(3),
    "S_tier_conservative": ax.tier_1e6, "S_class_conservative_prior": ax.class_1e6,
    "S_H4_conservative": ax.H4_1e6.round(3), "S_H012_conservative": ax.H012_1e6.round(3),
    "S_multisignal_flag": ax.needs_susie.map(lambda x: "flagged (heuristic: sibling-flip or >1 lead)" if tf(x) else "not flagged (heuristic)"),
    "S_susie_status": "not run",
    # AXIS 2 -- resolution of the molecular mechanism (aggregated over all S/M records of the pair)
    "M_host_qtl_unlinked_9tissue_any": ax.any_host_unlinked, "M_anygene_qtl_unlinked_9tissue_any": ax.any_anygene_unlinked,
    "M_coding_screen": ax.coding, "M_antisense_status": ax.antisense,
    "M_edlead_equals_outlead_any": ax.any_same_lead, "M_kidney_cortex": ax.kidney,
    # AXIS 3 -- external evidence / coverage
    "V_BUN": [("n/a (not a kidney-function endpoint)" if o not in ("eGFR", "CKD") else "not tested") for o in ax.outcome],
    "V_EAS_variant_outcome": [("not tested" if o == "eGFR" else "n/a (eGFR only)") for o in ax.outcome],
    "V_independent_edQTL": "not searched",
    "mr_gene_fdr": ax.mr_gene_fdr, "mr_rep_is_representative_record": ax.is_mr_rep_record,
    "mr_rep_coloc_H4": ax.mr_rep_coloc_H4, "mr_rep_coloc_tier": ax.mr_rep_coloc_tier,
    "gene_id": ax.gene_id, "gene_unit": ax.gene_unit, "host_status": ax.host_status, "gene_v2": ax.gene_v2,
    "M_antisense_best_class": ax.antisense_best, "mr_gene_fdr_host_only": ax.mr_gene_fdr_host_only,
    # S3 additions (calibration of the representative record; kidney evidence aggregated over the pair's S/M records)
    "S_calib_status": ax.calib_status, "S_calib_tier_default": ax.tier_1e5_cal, "S_calib_tier_conservative": ax.tier_1e6_cal,
    "M_kidney_editing_s12v3": ax.s12, "M_kidney_competing_expression": ax.kcomp, "M_coding_screen_role_note": ax.crole})
# P2.4 SuSiE statuses (record -> its unit/outcome axes row)
for k in SUS:
    o = k.split("|")[2]
    mrow = SS[(SS.record_key == k) & (SS.trait_pair == f"edQTL_vs_{o}")].iloc[0]
    u = cr.set_index("record_key").at[k, "gene_unit"]
    i = (axes.gene_unit == u) & (axes.outcome == o)
    check(f"P2.4 SuSiE status of {k} lands on exactly one axes row (unit {u}, {o})", i.sum() == 1)
    axes.loc[i, "S_susie_status"] = (f"P2.4 coloc.susie on {k}: flagged; attempted {yn(mrow.attempted)}; converged: {conv_label(mrow)} "
                                     f"({mrow.convergence_scope}); {mrow.cs_level_result}"
                                     + (f"; PP.H4 {float(mrow.coloc_susie_max_PP_H4_1e5):.3f}/{float(mrow.coloc_susie_max_PP_H4_1e6):.3f}"
                                        if mrow.coloc_susie_max_PP_H4_1e5 else "") + f"; state: {mrow.state}")
# BUN rows (scripts/31_source_data.py) carry hard-coded v2 core labels -> map each to its core SITE, then to that site's unit
CORE_SITE = {"CELA2B": "chr1_15490612", "ALDOA": "chr16_30068553", "DNASE1": "chr16_3678761", "RABGEF1": "chr7_66740097"}
check("S3: the hard-coded v2 core sites == the sites of the 5 core records (P2.2 primary scope)",
      set(CORE_SITE.values()) == {k.split("|")[0] for k in CORE5})
for _, b in bun.iterrows():
    site = CORE_SITE[b.gene]
    _r = cr[(cr.editing_site == site) & (cr.outcome == "eGFR")]
    check(f"BUN row {b.gene}: core site {site} has eGFR records whose gene_v2 is {b.gene}", len(_r) > 0 and (_r.gene_v2 == b.gene).all())
    i = (axes.gene_unit == _r.gene_unit.iloc[0]) & (axes.outcome == "eGFR")
    check(f"BUN row {b.gene}: exactly one eGFR axes row for unit {_r.gene_unit.iloc[0]}", i.sum() == 1)
    sig = "nominally significant" if b.BUN_p < 0.05 else "not significant"
    kc = [k for k in CORE5 if k.startswith(site + "|") and k.endswith("|eGFR")]
    check(f"BUN row {b.gene}: one core eGFR record at {site}", len(kc) == 1)
    kc = kc[0]
    axes.loc[i, "V_BUN"] = (f"P2.4 coloc.abf edQTL x BUN (Wuttke 2019 EA, N={BUN_N}) on {kc}: H4 {float(bun_cols['bun_edqtl_H4_1e5'][kc]):.3f}/"
                            f"{float(bun_cols['bun_edqtl_H4_1e6'][kc]):.3f} ({bun_cols['bun_edqtl_tier_1e5'][kc]}/{bun_cols['bun_edqtl_tier_1e6'][kc]}); "
                            f"BUN at the eGFR regional lead {b.rsid}: direction {'concordant' if tf(b.kidney_concordant) else 'discordant'}, {sig} "
                            f"(P={b.BUN_p:.2g}); LD in core_bridges.tsv")
for _, e in eas_s.iterrows():
    i = (axes.gene_unit == e.gene_unit) & (axes.outcome == "eGFR")
    axes.loc[i, "V_EAS_variant_outcome"] = (f"{e.n_conc}/{e.n_unique} unique variants sign-concordant "
                                            f"({e.n_records} records; variant-outcome only, not editing)")
check("MYO1C annotation lands on an existing host-gene pair", ((axes.gene == "MYO1C") & (axes.host_status == "host")).sum() >= 1)
axes.loc[axes.gene == "MYO1C", "V_independent_edQTL"] = "cross-tissue support within GTEx (Dredge 2022 brain); not independent"
axes = axes.rename(columns={"representative_tied": "representative_near_tied_dH4_lt_1e-5"})
axes.sort_values(["outcome", "S_H4_default", "gene"], ascending=[True, False, True], kind="mergesort").to_csv(
    OUT / "gene_outcome_axes.tsv", sep="\t", index=False, float_format="%.6g")
check("FAM213A/eGFR pair shows its host-gene coding proxy",
      axes.loc[(axes.gene == "FAM213A") & (axes.outcome == "eGFR"), "M_coding_screen"].str.startswith("host-gene").all())

# ------------------------------------------------------------------ 3. core-locus bridges + LD (S3 d: official lead, true role labels)
# core loci = the eGFR records of the 5 core records (derived, not typed); the v2 label is used only to find the 31 BUN row
CORE = sorted((cr.set_index("record_key").at[k, "gene_v2"], k.split("|")[0], k.split("|")[1]) for k in CORE5 if k.endswith("|eGFR"))
check("S3: 4 core loci (eGFR records of the core set), one per core site", len(CORE) == 4 and len({s for _, s, _ in CORE}) == 4)
roles_all = []
for gene_v2, site, tis in CORE:
    r = cr[(cr.editing_site == site) & (cr.tissue == tis) & (cr.outcome == "eGFR")].iloc[0]
    check(f"core {site}: registry gene_v2 == {gene_v2}", r.gene_v2 == gene_v2)
    b = bun[bun.gene == gene_v2].iloc[0]
    o_rs = r.edqtl_lead_official_rsid
    EQ, NOTO = LIB.EQ_OFF, LIB.NOT_OFF
    sfx = lambda v: EQ if v == o_rs else NOTO
    roles = [(LIB.OFFICIAL, o_rs, ""),
             (LIB.ROLE_AP_CIS + sfx(r.ed_lead_cis), r.ed_lead_cis, f"{int(r.ed_lead_cis_ties)} tied" if r.ed_lead_cis_ties > 1 else ""),
             (LIB.ROLE_AP_MERGED + sfx(r.ed_lead_merged), r.ed_lead_merged, f"{int(r.ed_lead_merged_ties)} tied" if r.ed_lead_merged_ties > 1 else ""),
             ("eGFR lead (coloc input)", r.out_lead, f"{int(r.out_lead_ties)} tied" if r.out_lead_ties > 1 else ""),
             ("top shared-variant SNP", r.top_snp_H4, ""),
             ("BUN test variant (BUN P at the eGFR regional lead; scripts/31)", b.rsid, ""),
             ("BUN lead (edQTL x BUN coloc input, P2.4)", bun_cols["bun_window_lead"][r.record_key], ""),
             ("gene-MR representative", r.mr_rep_rsid, "")]
    roles_all.append((gene_v2, site, tis, r, roles))
RS = sorted({v for *_, roles in roles_all for _, v, _ in roles if isinstance(v, str) and v.startswith("rs")})
LK = LIB.gtex_lookup(RS, say=info)
NPAN = LIB.panel_n()
rows, ldmax = [], 0.0
for gene_v2, site, tis, r, roles in roles_all:
    chrom = site.split("_")[0].replace("chr", "")
    bim = LIB.read_bim(chrom)
    ident = {v: (LIB.panel_identity(chrom, v, LK, bim) if isinstance(v, str) and v.startswith("rs") else ("n/a", "n/a", "no variant"))
             for _, v, _ in roles}
    check(f"core {site}: the official lead's .edsite b38 variant is among the GTEx-lookup b38 ids of its rsID",
          r.edqtl_lead_official in ident[r.edqtl_lead_official_rsid][0].split(";"))
    inpan = sorted({v for v, (_, _, mt) in ident.items() if mt.startswith("rsID+GRCh37 pos+alleles")})
    r2, mx = LIB.plink_r2(chrom, inpan)
    ldmax = max(ldmax, mx)
    ref = {"r2_with_official_edQTL_lead": r.edqtl_lead_official_rsid, "r2_with_allpairs_min_P_all_cis": r.ed_lead_cis,
           "r2_with_allpairs_min_P_coloc_input": r.ed_lead_merged, "r2_with_eGFR_lead": r.out_lead,
           "r2_with_BUN_lead": bun_cols["bun_window_lead"][r.record_key]}
    for role, v, tie in roles:
        b38, b37, mt = ident[v]
        row = {"gene": r.gene, "gene_id": r.gene_id, "host_status": r.host_status, "gene_v2": gene_v2, "editing_site": site,
               "headline_record": r.record_key, "headline_H4_default": round(r.H4_1e5, 3), "role": role, "rsid": v, "tie_note": tie or "none",
               "variant_id_b38": r.edqtl_lead_official if role == LIB.OFFICIAL else b38, "variant_id_b37": b37, "panel_match": mt,
               "in_1000G_EUR_panel": v in inpan}
        for col, x in ref.items():
            row[col] = (round(r2[(x, v)], 3) if (x, v) in r2 else
                        f"not computable ({', '.join(sorted({y for y in (x, v) if y not in inpan}))} not in 1000G EUR panel by rsID+GRCh37 pos+alleles)")
        row.update({"mr_rep_site": r.mr_rep_site, "mr_rep_coloc_H4": r.mr_rep_coloc_H4, "mr_rep_coloc_tier": r.mr_rep_coloc_tier,
                    "kidney_cortex_status": r.kidney_cortex_status, "kidney_editing_s12v3": r.kidney_editing_s12v3,
                    "r2_estimator": LIB.R2_ESTIMATOR.format(n=NPAN)})
        rows.append(row)
br = pd.DataFrame(rows)
check("core bridges: plink --r2 == numpy r2 of --recode A allele counts (estimator re-derived), max |d| < 1e-4", ldmax < 1e-4, f"max|d|={ldmax:.2g}")
info(f"core bridges: LD estimator check plink vs numpy max |d| = {ldmax:.2g}; panel n = {NPAN}")
br.to_csv(OUT / "core_bridges.tsv", sep="\t", index=False)
check("core bridges: LD computed for every core locus", all(br[br.editing_site == s].in_1000G_EUR_panel.any() for _, s, _ in CORE))
info("core bridges: " + "; ".join(f"{g}: official {o} vs allpairs all-cis min-P {a}" for g, o, a in
                                  br[br.role == LIB.OFFICIAL][["gene", "rsid"]].assign(
                                      a=[br[(br.editing_site == s) & br.role.str.startswith(LIB.ROLE_AP_CIS + " (")].rsid.iloc[0]
                                         for s in br[br.role == LIB.OFFICIAL].editing_site]).itertuples(index=False)))

# ------------------------------------------------------------------ 4. NEW invariants on the WRITTEN tables (read back from disk)
T = {"records": LIB.read_tsv(OUT / "coloc_records.tsv"), "axes": LIB.read_tsv(OUT / "gene_outcome_axes.tsv"),
     "bridges": LIB.read_tsv(OUT / "core_bridges.tsv")}
C = LIB.build_context(say=info)
NEWINV = LIB.run_invariants(T, C)
for iid, name, ok, detail in NEWINV:       # log every new invariant before failing on any
    log.append(f"{'PASS' if ok else 'FAIL'}  [{iid}] {name}" + (f"  [{detail}]" if detail else ""))
if not all(x[2] for x in NEWINV):
    (OUT / "invariants.txt").write_text("\n".join(log) + "\n", encoding="utf-8")
    raise SystemExit("NEW INVARIANT FAILED: " + "; ".join(f"{i} {d}" for i, n, ok, d in NEWINV if not ok))

# ------------------------------------------------------------------ 5. column legend (every column of the three tables)
LEG = []
for tab, cols in (("coloc_records.tsv", list(T["records"].columns)), ("gene_outcome_axes.tsv", list(T["axes"].columns)),
                  ("core_bridges.tsv", list(T["bridges"].columns))):
    s2cols = set(LIB.read_tsv(OUT / "_archive_v2" / tab, nrows=1).columns)          # carried vs added: derived from the archived header
    for c in cols:
        blk = next((k for k, v in COLS_V3.items() if c in v), None) if tab == "coloc_records.tsv" else None
        LEG.append({"table": tab, "column": c, "status": "carried from S2 (registry/_archive_v2)" if c in s2cols else "added in v3 (S3)",
                    "block": blk or ("S2 column" if c in s2cols else "S3 (axes/bridges)")})
leg = pd.DataFrame(LEG)
NOTE = {
    "site_location": "location of the site in the host's candidate transcripts (exonic / intronic / intergenic / not assessed; p45 rule R4)",
    "site_location_detail": "finer location: CDS / UTR (5') / UTR (3') / exon (non-coding transcript) / intronic / intergenic / not assessed (p45)",
    "host_gene_type": "GENCODE v26 gene_type of the host; 'NA (no edited-strand host)' otherwise",
    "host_v2_gene_id": "versionless gene_id of the v2 strand-blind host (scripts/08); traceability next to gene_v2",
    "edqtl_lead_official_rsid": "dbSNP151 rsID of the official lead (.edsite rs_id_dbSNP151_GRCh38p7)",
    "edqtl_lead_official_p": ".edsite pval_nominal of the official lead (official call-set scale)",
    "calib_status": "p46 calibration: 'calibrated' or 'not calibratable (...)'",
    "calib_c": "p46 per-site SE scale factor c = median |z| ratio allpairs/official over shared significant pairs (blank when not calibratable)",
    "calib_c_min": "p46 minimum per-pair |z| ratio", "calib_c_max": "p46 maximum per-pair |z| ratio",
    "calib_n_shared": "official significant pairs joined one-to-one to allpairs with a valid z (0 when not calibratable)",
    "H4_1e5_cal": "coloc.abf PP.H4 with the edQTL SE rescaled by c, p12=1e-5 (p46)", "H4_1e6_cal": "same, p12=1e-6",
    "tier_1e5_cal": "registry tier of the calibrated posteriors, p12=1e-5", "tier_1e6_cal": "same, p12=1e-6",
    "class_1e6_cal": "conservative-prior class of the calibrated posteriors",
    "calib_tier_change_1e5": "tier at median c vs primary: unchanged / changed / not calibratable", "calib_tier_change_1e6": "same, p12=1e-6",
    "calib_tier_change_at_extreme_only_1e5": "True when the tier changes only at c_min or c_max", "calib_tier_change_at_extreme_only_1e6": "same, p12=1e-6",
    "calib_tier_across_c_range_1e5": "tier-changed records: stability across c_min / median / c_max; 'n/a (tier unchanged at median c)' or 'not calibratable' otherwise",
    "calib_tier_across_c_range_1e6": "same, p12=1e-6",
    "calib_SM_status_1e5": "Strong/Moderate membership after calibration: S/M retained / S/M ENTERS / S/M LEAVES / not S/M (both) / not calibratable",
    "coding_screen_p22_scope": ("P2.2 scope: primary (5 core records) / supplementary_mr_rep_site / other_site_same_gene; 'not screened' otherwise. "
                                "The scope names use the registry v2 gene label (gene_v2: CELA2B / ALDOA / DNASE1 / RABGEF1), not the host v3 gene "
                                "('other_site_same_gene' = another site whose v2 label is the same gene; e.g. v3 host TRAP1 / RP11-792A8.4)"),
    "coding_screen_p22_label_any_role": ("P2.2 record-level label verbatim = UNION over all screened lead roles (coloc-side leads AND the gene-MR "
                                         "representative lead); names the neighbor gene and its gene_id. Not the coloc-side status (that is coding_screen)"),
    "coding_screen_p22_status_any_role": "P2.2 record-level status (union over roles) mapped to the registry vocabulary",
    "coding_screen_p22_status_gene_mr_rep": "P2.2 status of the gene-MR representative lead alone, mapped to the registry vocabulary",
    "coding_screen_p22_label_by_role": "P2.2 coding_screen_label_by_role verbatim: 'coloc-side leads [..]: result || gene-MR representative [..]: result'",
    "coding_screen_role_qualifier": ("P2.2 records: 'roles agree ...' or 'coloc-side leads screened negative; positive only via the gene-MR representative "
                                     "lead <rsID> (...)'; Stage B records: 'n/a (Stage B screened only the lead cis-edQTL variant)'; 'not screened' otherwise"),
    "coding_screen_proxy_variant": ("the r2>=0.8 protein-altering proxy rsID(s) behind a positive coding_screen (coloc-side; Stage B: any gene, from "
                                    "coding_proxies); 'none (no qualifying coding proxy at r2>=0.8)' for screened negatives; 'not screened' otherwise"),
    "M_coding_screen_role_note": ("S/M records of the pair positive only via the gene-MR representative lead ('record: qualifier'); 'roles agree ...' when "
                                  "every P2.2-screened S/M record has equal role statuses; 'not screened' when no S/M record of the pair is in P2.2"),
    "coding_screen_p22_ld_coverage": "P2.2 LD coverage of the screened leads (1000G EUR panel, GRCh37)",
    "coding_screen_p22_n_subthreshold": "P2.2 number of 0.6<=r2<0.8 protein-altering/splice proxies (sub-threshold concerns, not negatives)",
    "kidney_p23_status": "P2.3 kidney audit scope: 'assessed (...)' on the 5 core records, 'not screened' elsewhere",
    "kidney_edqtl_x_kidney_eqtl": "P2.3: edQTL vs GTEx Kidney-Cortex eQTL coloc over the locus genes (tiers at both priors)",
    "kidney_host_eqtl_H4_1e5": "P2.3 coloc.abf edQTL x host-gene (gene_id) Kidney-Cortex eQTL, p12=1e-5", "kidney_host_eqtl_H4_1e6": "same, p12=1e-6",
    "kidney_host_eqtl_tier_1e5": "tier of the host kidney-eQTL coloc, p12=1e-5", "kidney_host_eqtl_tier_1e6": "same, p12=1e-6",
    "kidney_host_eqtl_x_outcome_H4_1e5": "P2.3 host Kidney-Cortex eQTL x the record outcome, p12=1e-5 (blank where P2.3 did not run it, e.g. AF)",
    "kidney_host_eqtl_x_outcome_H4_1e6": "same, p12=1e-6",
    "kidney_eqtl_x_outcome": "P2.3: kidney eQTL vs the record outcome (summary)", "kidney_eqtl_x_BUN": "P2.3: kidney eQTL vs BUN (summary)",
    "kidney_competing_expression": "P2.3 adjudicated competing kidney-expression mechanism",
    "kidney_susztak_lookup": "P2.3 Susztak kidney eQTL lookup (significant-only lists; absence is not evidence of no eQTL)",
    "kidney_editing_rediportal": "P2.3 REDIportal kidney-cortex flag at the exact site (undocumented semantics)",
    "kidney_outcome_window_signal": "P2.3 minimum eGFR / BUN P in the GRCh38 site +/-1 Mb window",
    "kidney_editing_s12v3_mean": "p47 Kidney-Cortex mean editing ratio at the exact adenosine (blank when not assessed / out of scope)",
    "kidney_editing_s12v3_n_quantified": "p47 Kidney-Cortex quantified samples at the exact adenosine (0 = no matrix row; blank = out of scope)",
    "index_tissue_editing_s12v3": "p47 editing status in the record's own tissue (three-state); out-of-scope label elsewhere",
    "bun_coloc_status": "P2.4 BUN coloc scope label, with the BUN sample size parsed from the P2.4 file",
    "bun_edqtl_H4_1e5": "P2.4 coloc.abf edQTL x BUN (beta/se input), p12=1e-5", "bun_edqtl_H4_1e6": "same, p12=1e-6",
    "bun_edqtl_tier_1e5": "registry tier of edQTL x BUN, p12=1e-5", "bun_edqtl_tier_1e6": "same, p12=1e-6",
    "bun_edqtl_H4_1e5_pval_input": "P2.4 edQTL x BUN with BUN as P-value+MAF+N (sensitivity), p12=1e-5",
    "bun_egfr_x_bun_H4_1e5": "P2.4 coloc.abf eGFR x BUN in the same window, p12=1e-5", "bun_egfr_x_bun_H4_1e6": "same, p12=1e-6",
    "bun_window_lead": "BUN lead variant of the edQTL x BUN coloc input set (P2.4)",
    "source_bridge_status": "P2.4 source bridge scope label (official call set vs public allpairs)",
    "allpairs_vs_official_c_median": "P2.4 median z-ratio allpairs/official (asserted == p46 calib_c)",
    "allpairs_vs_official_disagreement": "P2.4 description of the allpairs vs official statistic disagreement",
    "official_lead_eq_coloc_input_lead": "P2.4: the official lead equals the allpairs coloc-input min-P variant (TRUE/FALSE)",
    "susie_H4_1e5": "P2.4 coloc.susie max PP.H4, p12=1e-5 (blank when no CS-level shared result or not attempted)", "susie_H4_1e6": "same, p12=1e-6",
    "susie_qualifiers": "P2.4 qualifiers of the coloc.susie result", "susie_edqtl_x_BUN": "P2.4 coloc.susie status, edQTL x BUN",
    "susie_egfr_x_BUN": "P2.4 coloc.susie status, eGFR x BUN",
    "p26_status": "P2.6 scope label (one record: the TRAP1 site, Adipose-Subcutaneous, eGFR)",
    "p26_host_eqtl_coloc_H4_1e5": "P2.6 coloc.abf edQTL x host (TRAP1) eQTL, index tissue, +/-250 kb, published scale, p12=1e-5",
    "p26_host_eqtl_coloc_H4_1e6": "same, p12=1e-6", "p26_host_eqtl_coloc_tier_1e5": "registry-rule tier, p12=1e-5", "p26_host_eqtl_coloc_tier_1e6": "same, p12=1e-6",
    "p26_host_eqtl_x_outcome_H4_1e5": "P2.6 host eQTL x eGFR, p12=1e-5", "p26_host_eqtl_x_outcome_H4_1e6": "same, p12=1e-6",
    "p26_opposite_strand_gene_eqtl_coloc": "P2.6 edQTL x eQTL of the opposite-strand gene(s) (DNASE1), with gene_id and tiers",
    "p26_kidney_host_eqtl_x_outcome": "P2.6 Kidney-Cortex host eQTL x eGFR",
    "S_calib_status": "calibration status of the representative record", "S_calib_tier_default": "calibrated tier (p12=1e-5) of the representative record",
    "S_calib_tier_conservative": "calibrated tier (p12=1e-6) of the representative record",
    "M_kidney_editing_s12v3": "S12 v3 kidney editing of the pair's S/M records ('record: status'; out-of-scope label when none is in scope)",
    "M_kidney_competing_expression": "P2.3 competing kidney-expression verdict of the pair's S/M records ('record: verdict'; 'not screened' otherwise)",
    "M_coding_screen": ("coloc-side coding screen (coding_screen) aggregated over the pair's S/M records (Stage B + P2.2; host > neighbor > "
                        "negative), with '[not all records screened]'; gene-MR-representative-only positives are named in M_coding_screen_role_note"),
    "variant_id_b38": "GRCh38 variant id(s) of the rsID (GTEx v8 lookup; the .edsite variant_id for the official lead)",
    "variant_id_b37": "GRCh37 variant id(s) of the rsID (GTEx v8 lookup variant_id_b37)", "tie_note": "number of tied variants behind the role, 'none' if unique",
    "in_1000G_EUR_panel": "True only when matched by rsID + GRCh37 position + alleles",
    "r2_with_official_edQTL_lead": "r2 with the official edQTL lead", "r2_with_allpairs_min_P_all_cis": "r2 with the allpairs all-cis min-P variant",
    "r2_with_allpairs_min_P_coloc_input": "r2 with the allpairs min-P variant of the coloc input set", "r2_with_eGFR_lead": "r2 with the eGFR lead (coloc input)",
    "r2_with_BUN_lead": "r2 with the BUN lead of the P2.4 edQTL x BUN coloc input",
    "kidney_cortex_status": "membership in the GTEx Kidney-Cortex .edsite table (tested), not detection",
}
NOTE.update({
    "gene_id": "canonical versionless GENCODE v26 gene_id of the edited-strand host; 'none (intergenic)' / 'none (no edited-strand host)' otherwise",
    "edited_strand": "strand of the edited adenosine (+ if the GRCh38 reference base is A, - if T); results/mr_screen_hits_annotated.tsv (S2)",
    "host_support": "basic / non-basic only / none (...): transcript support of the host (p45 rule R2)",
    "edqtl_lead_official": "GTEx v8 official edQTL call-set lead of the record's site and tissue (.edsite variant_id, GRCh38)",
    "edqtl_lead_official_vs_allpairs": "official lead vs the allpairs all-cis min-P variant (identity = rsID + b38 position; allpairs carry no alleles)",
    "coding_screen_source": "which screen produced coding_screen (Stage B 11 records / P2.2 20 records / not screened)",
    "kidney_editing_s12v3": ("GTEx Kidney-Cortex editing at the exact adenosine (p47): detected / not detected at available coverage / not assessed; "
                             "'outside S12 v3 scope (site not among the 4 S12 v3 sites)' for every other site"),
    "susie_flagged": "P2.4 SuSiE model status 1/4: flagged for coloc.susie", 
    "susie_resolved": "model status 4/4: coloc.susie CS-level result | P2.4 state",
    "role": "variant role; 'edQTL lead (official)' = the .edsite lead; allpairs min-P roles say '(not official lead)' / '(= official lead)'",
    "r2_estimator": "the LD estimator used for every r2_with_* column", "panel_match": "identity of the rsID in the 1000G EUR panel: rsID + GRCh37 position (GTEx v8 lookup b37 id) + alleles",
    "S_susie_status": "P2.4 coloc.susie status of the unit's core record (S3; replaces the hard-coded scripts/21 dict); 'not run' elsewhere",
    "V_BUN": "P2.4 edQTL x BUN coloc (core eGFR units) + BUN P at the eGFR regional lead (scripts/31)",
    "coding_screen": ("three-state coding/neighbor-gene proxy screen of the COLOC-SIDE lead(s) (registry vocabulary): Stage B = the lead cis-edQTL "
                      "variant; P2.2 (20 records, v3) = status_coloc_side_roles. P2.2's union over all roles is coding_screen_p22_status_any_role"),
    "coding_screen_variant": "the screened coloc-side lead variant(s), ';'-joined (Stage B: its one lead; P2.2: the coloc-side leads of label_by_role)",
    "mr_gene_fdr_host_only": "BH FDR over host-gene units only (script 29); 'not a host-gene unit (no edited-strand host)' / 'no gene-level MR row' otherwise",
    "susie_attempted": "model status 2/4: yes / no; 'not attempted (outside the P2.4 SuSiE scope)' for records P2.4 did not flag",
    "susie_converged": ("model status 3/4, led by its scope: 'yes (common set and every full set)' or 'common set only (full-set fit not converged for "
                        "<trait>)', then P2.4's convergence_scope verbatim")})
leg["definition"] = leg.column.map(NOTE).fillna("carried unchanged from S2 (definition: scripts/_archive_v2/36_build_registry.S2_hostv3_round2.py)")
check("S3: every column added in v3 has a definition in the column legend",
      not ((leg.status == "added in v3 (S3)") & leg.definition.str.startswith("carried unchanged")).any(),
      str(leg.loc[(leg.status == "added in v3 (S3)") & leg.definition.str.startswith("carried unchanged"), "column"].tolist()))
leg.to_csv(OUT / "column_legend.tsv", sep="\t", index=False)

(OUT / "invariants.txt").write_text("\n".join(log) + "\n", encoding="utf-8")
print("\n".join(x for x in log if not x.startswith("INFO")))
print(f"WROTE registry/coloc_records.tsv ({len(T['records'])} x {T['records'].shape[1]}), gene_outcome_axes.tsv ({len(T['axes'])}), "
      f"core_bridges.tsv ({len(T['bridges'])}), column_legend.tsv ({len(leg)}), invariants.txt "
      f"({sum(x.startswith('PASS') for x in log)} PASS, {sum(x.startswith('RETIRED') for x in log)} RETIRED)")
