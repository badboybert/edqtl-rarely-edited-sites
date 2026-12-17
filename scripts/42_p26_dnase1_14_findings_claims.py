#!/usr/bin/env python
"""P2.6 step 14 (fix round 2): derive every number quoted in FINDINGS.md from the output files, in code.

Reads the p26 outputs (and registry/coloc_records.tsv, read-only) and writes results/phase2/p26_dnase1/findings_claims.tsv
with one row per claim: claim_id, claim, value, source_file, locator (row selector / column). FINDINGS.md quotes these
values and names the claim_id, so a number in the prose can be traced to the file it came from. Hard assertions guard
the claims the conclusions rest on (a claim that becomes false makes this script fail rather than print a stale value).
Run: python -I scripts/42_p26_dnase1_14_findings_claims.py
"""
import os
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
O = os.path.join(ROOT, "results", "phase2", "p26_dnase1")
REG = os.path.join(ROOT, "registry", "coloc_records.tsv")
FAM = (__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/lhcmr_eas_refs/1000G_EUR_Phase3_plink/1000G.EUR.QC.16.fam")
rows = []


def add(cid, claim, value, src, loc):
    rows.append(dict(claim_id=cid, claim=claim, value=value, source_file=src, locator=loc))


def rd(f):
    return pd.read_csv(os.path.join(O, f), sep="\t")


def one(df, **kw):
    m = df
    for k, v in kw.items():
        m = m[m[k] == v]
    assert len(m) == 1, (kw, len(m))
    return m.iloc[0]


# ---- registry ----
reg = pd.read_csv(REG, sep="\t")
add("R0", "registry/coloc_records.tsv bytes; rows", f"{os.path.getsize(REG)} bytes; {len(reg)} rows", "registry/coloc_records.tsv", "file")
r = reg[reg["editing_site"] == "chr16_3678761"]
assert len(r) == 1 and r.iloc[0]["record_key"] == "chr16_3678761|Adipose-Subcutaneous|eGFR"
r = r.iloc[0]
add("R1", "registry records for editing_site chr16_3678761", "1: chr16_3678761|Adipose-Subcutaneous|eGFR", "registry/coloc_records.tsv", "editing_site == chr16_3678761")
add("R2", "registry record H4 (1e-5/1e-6); H3_1e5; nSNP; tiers",
    f"{r.H4_1e5:.6f}/{r.H4_1e6:.6f}; H3 {r.H3_1e5:.6f}; nSNP {r.nSNP}; {r.tier_1e5}/{r.tier_1e6}", "registry/coloc_records.tsv", "record_key row")
add("R3", "registry record labels", f"gene={r.gene}; antisense_status={r.antisense_status}; coding_screen={r.coding_screen}; "
    f"kidney_cortex_status={r.kidney_cortex_status}", "registry/coloc_records.tsv", "record_key row")
dn = reg[reg["gene"] == "DNASE1"]
add("R4", "registry records with gene=DNASE1 (all editing sites)", f"{len(dn)} records at {dn.editing_site.nunique()} sites; "
    f"positions {dn.editing_site.str.split('_').str[1].astype(int).min()}-{dn.editing_site.str.split('_').str[1].astype(int).max()}",
    "registry/coloc_records.tsv", "gene == DNASE1")

# ---- geometry ----
gs = rd("geometry_site.tsv").iloc[0]
assert gs.ref_base_ensembl == "T" and gs.ref_base_ucsc == "T"
add("G1", "reference base at chr16:3678761 (plus strand), Ensembl / UCSC; edited strand", f"{gs.ref_base_ensembl} / {gs.ref_base_ucsc}; minus",
    "geometry_site.tsv", "ref_base_ensembl, ref_base_ucsc")
add("G1b", "Ensembl release / assembly", f"{gs.ensembl_release} / {gs.ensembl_assembly}", "geometry_site.tsv", "ensembl_release")
GT = rd("geometry_gene_transcripts.tsv")
for src in GT.source.unique():
    for g in ("DNASE1", "TRAP1"):
        s = GT[(GT.source == src) & (GT.gene == g)]
        add(f"G2:{src[:14]}:{g}", f"{src}: {g} transcripts; spanning site; site exonic", f"{len(s)}; {int(s.span_covers_site.sum())}; "
            f"{int(s.site_in_exon.sum())}; strand {','.join(sorted(s.strand.unique()))}; spanning: "
            f"{','.join(s[s.span_covers_site].transcript_id) if g == 'DNASE1' else '(see file)'}", "geometry_gene_transcripts.tsv", f"source, gene == {g}")
        assert int(s.site_in_exon.sum()) == 0
mane = GT[GT.mane_select.astype(bool)]
for _, m in mane.iterrows():
    add(f"G3:{m.gene}", f"MANE Select {m.gene}: id, strand, span; site location", f"{m.transcript_id} ({m.strand}) {m.tx_start}-{m.tx_end}; {m.site_location}",
        "geometry_gene_transcripts.tsv", "mane_select == True")
ov = rd("geometry_overlap.tsv")
c = ov[ov.scope.str.startswith("canonical") & ov.kind.str.startswith("exon-union")]
assert len(c) == 1
add("G4", "canonical (MANE) DNASE1 x TRAP1 exonic overlap; distance to site", f"{int(c.start.iloc[0])}-{int(c.end.iloc[0])} ({int(c.length_bp.iloc[0])} bp); "
    f"{int(c.dist_site_to_interval_bp.iloc[0])} bp", "geometry_overlap.tsv", "scope canonical, kind exon-union")
e = ov[ov.scope.str.startswith("gene-level") & ov.kind.str.startswith("exon-union") & ov.source.str.startswith("Ensembl")]
assert not e.site_inside.any()
near = e.sort_values("dist_site_to_interval_bp").iloc[0]
add("G5", "gene-level (all transcripts, Ensembl) exon-union overlaps containing the site; nearest one", f"0 of {len(e)}; nearest "
    f"{int(near.start)}-{int(near.end)} ({int(near.length_bp)} bp), {int(near.dist_site_to_interval_bp)} bp away",
    "geometry_overlap.tsv", "scope gene-level, Ensembl, exon-union")
geo = rd("geometry.tsv")
t = one(geo, source="Ensembl REST release 116 (GRCh38.p14)", transcript_id="ENST00000246957.10")
add("G6", "site location in TRAP1 MANE transcript", t.site_location, "geometry.tsv", "transcript_id ENST00000246957.10")
d1 = one(geo, source="Ensembl REST release 116 (GRCh38.p14)", transcript_id="ENST00000575479.1")
add("G7", "site location in DNASE1 ENST00000575479.1 (only DNASE1 transcript spanning the site)", f"{d1.site_location}; span {d1.tx_start}-{d1.tx_end}",
    "geometry.tsv", "transcript_id ENST00000575479.1")
ra = rd("geometry_refseq_all_tx.tsv")
ra1 = ra[ra.ucsc_track == "ncbiRefSeq"]
ex = ra1[ra1.site_in_exon]
assert len(ex) == 1 and ex.iloc[0].transcript_id == "XR_007064950.1" and ex.iloc[0].strand == "+"
assert not (ra1.gene == "DNASE1").any()
add("G8", "RefSeq ALL (ncbiRefSeq) transcripts overlapping site +/-5 kb; with site exonic", f"{len(ra1)} ({', '.join(ra1.gene + ':' + ra1.transcript_id + '(' + ra1.strand + ')')}); "
    f"exonic: {ex.iloc[0].gene} {ex.iloc[0].transcript_id} ({ex.iloc[0].strand}) {ex.iloc[0].tx_start}-{ex.iloc[0].tx_end}, {ex.iloc[0].site_location}; DNASE1 models: 0",
    "geometry_refseq_all_tx.tsv", "ucsc_track == ncbiRefSeq")
rep = rd("geometry_repeats.tsv")
ru = rep[(rep.source == "UCSC hg38 rmsk") & (rep.dist_to_site_bp <= 500)].sort_values("start")
add("G9", "UCSC rmsk elements within 500 bp of the site", "; ".join(f"{x.name}({x.strand}) {x.start}-{x.end} [{'contains site' if x.site_inside else str(x.dist_to_site_bp) + ' bp'}]"
    for x in ru.itertuples()), "geometry_repeats.tsv", "source UCSC hg38 rmsk, dist_to_site_bp <= 500")

# genes-level GENCODE v26 (the file the registry's antisense rule used): spans of the registry's antisense partners
import gzip, re
GG = os.path.join(ROOT, "data", "gencode.v26.genes.gtf.gz")
gl = {}
with gzip.open(GG, "rt") as fh:
    for ln in fh:
        f = ln.split("\t")
        if len(f) > 8 and f[0] == "chr16" and f[2] == "gene" and int(f[3]) < 3800000 and int(f[4]) > 3550000:
            gl[re.search(r'gene_name "([^"]+)"', f[8]).group(1)] = (int(f[3]), int(f[4]), f[6])
for gname in ("DNASE1", "TRAP1", "RP11-461A8.4"):
    s_, e_, st_ = gl[gname]
    dist = 0 if s_ <= 3678761 <= e_ else min(abs(3678761 - s_), abs(3678761 - e_))
    add(f"G10:{gname}", f"GENCODE v26 genes-level span of {gname} (data/gencode.v26.genes.gtf.gz); distance to site",
        f"{s_}-{e_} ({st_}); {dist} bp", "data/gencode.v26.genes.gtf.gz", f"gene_name {gname}")

# ---- strand census ----
cs = rd("strand_census_sites.tsv")
assert (cs.ref_ucsc.isin(["A", "T"])).all()
add("S1", "edQTL-tested sites (union of 49 tissues) in chr16:3,600,001-3,730,000: total; ref A (plus edit); ref T (minus edit); ref C/G",
    f"{len(cs)}; {int((cs.ref_ucsc == 'A').sum())}; {int((cs.ref_ucsc == 'T').sum())}; {int((~cs.ref_ucsc.isin(['A', 'T'])).sum())}",
    "strand_census_sites.tsv", "ref_ucsc")
intr = cs[(cs.pos >= 3677659) & (cs.pos <= 3679718)]
assert (intr.edited_strand == "-").all()
add("S2", "sites in target TRAP1 intron 3677659-3679718: n; minus; plus; with q<0.05 in any tissue", f"{len(intr)}; {int((intr.edited_strand == '-').sum())}; "
    f"{int((intr.edited_strand == '+').sum())}; {int((intr.n_tissues_q05 > 0).sum())}", "strand_census_sites.tsv", "3677659 <= pos <= 3679718")
add("S3", "target-intron sites by repeat element", "; ".join(f"{k} {v}" for k, v in intr.repeat_ucsc.value_counts().items()), "strand_census_sites.tsv", "repeat_ucsc, target intron")
pl = cs[cs.edited_strand == "+"]
add("S4", "plus-strand (A-ref) sites: n; position range; n with q<0.05 in any tissue; tissues tested (union)",
    f"{len(pl)}; {pl.pos.min()}-{pl.pos.max()}; {int((pl.n_tissues_q05 > 0).sum())}; "
    f"{','.join(sorted(set(','.join(pl.tissues_tested.dropna()).split(',')) - {''}))}", "strand_census_sites.tsv", "edited_strand == +")
for tis in ("Adipose-Subcutaneous", "Artery-Tibial", "Kidney-Cortex"):
    s = cs[cs.tissues_tested.fillna("").str.split(",").apply(lambda L: tis in L)]   # comma-separated list
    add(f"S5:{tis}", f"sites tested in {tis}: n; minus; plus", f"{len(s)}; {int((s.edited_strand == '-').sum())}; {int((s.edited_strand == '+').sum())}",
        "strand_census_sites.tsv", f"tissues_tested contains {tis}")
assert len(cs[cs.tissues_tested.fillna("").str.split(",").apply(lambda L: "Adipose-Subcutaneous" in L)]) > 0, "tissue parser blind"
ss = rd("site_strands.tsv")
add("S6", "DNASE1-labelled registry records: n; edited strand minus; registry gene on edited strand",
    f"{len(ss)}; {int((ss.editable_A_strand == '-').sum())}; {int(ss.registry_gene_on_edited_strand.sum())}", "site_strands.tsv", "all rows")
oa = rd("site_strands_offset_audit.tsv")
add("S7", "coordinate-offset audit (10 DNASE1-labelled sites): A/T at offset -1 / 0 / +1",
    " / ".join(f"{int(x.n_A_or_T)}" for x in oa.sort_values("offset").itertuples()), "site_strands_offset_audit.tsv", "n_A_or_T by offset")

# ---- official edsite ----
ed = rd("edsite_rows.tsv")
sig = ed[ed.qval < 0.05]
assert (sig.slope < 0).all()
add("E1", "official .edsite rows for chr16_3678761: tissues tested; slope n/min/median/max; sign split",
    f"{len(ed)}; n={len(ed)}, min {ed.slope.min():.4f}, median {ed.slope.median():.4f}, max {ed.slope.max():.4f}; "
    f"negative {int((ed.slope < 0).sum())} / positive {int((ed.slope > 0).sum())}", "edsite_rows.tsv", "slope")
add("E2", "official .edsite rows with qval<0.05: n; slope sign; lead variants", f"{len(sig)}; all negative; "
    + ", ".join(f"{k} x{v}" for k, v in sig.rs_id_dbSNP151_GRCh38p7.value_counts().items()), "edsite_rows.tsv", "qval < 0.05")
add("E3", "Kidney-Cortex in official .edsite for chr16_3678761", str("Kidney-Cortex" in set(ed.tissue)), "edsite_rows.tsv", "tissue")
ac = rd("absence_control_summary.tsv")
add("E4", "tissues where site is in .edsite but has 0 public allpairs rows", ", ".join(ac[(ac.target_site_in_edsite) & (ac.target_site_allpairs_rows == 0)].tissue),
    "absence_control_summary.tsv", "target_site_in_edsite & allpairs rows 0")
ap = pd.read_csv(os.path.join(O, "edqtl_allpairs", "Adipose-Subcutaneous.tsv"), sep="\t")
add("E5", "public allpairs rows for the site, Adipose: n; MAF min/median/max; .edsite num_var",
    f"{len(ap)}; {ap.maf.min():.4f}/{ap.maf.median():.4f}/{ap.maf.max():.4f}; {int(ed[ed.tissue == 'Adipose-Subcutaneous'].num_var.iloc[0])}",
    "edqtl_allpairs/Adipose-Subcutaneous.tsv; edsite_rows.tsv", "maf; num_var")
cmp = rd("edqtl_allpairs_vs_official.tsv")
for tis, g in cmp.groupby("tissue"):
    sr = g.allpairs_se / g.official_se
    add(f"E6:{tis}", f"allpairs/official SE ratio, {tis} (exact variant_id join to official signif pairs)",
        f"n={len(g)}, min {sr.min():.4f}, median {sr.median():.4f}, max {sr.max():.4f}; slope sign agreement "
        f"{int(((g.allpairs_slope > 0) == (g.official_slope > 0)).sum())}/{len(g)}", "edqtl_allpairs_vs_official.tsv", f"tissue == {tis}")

# ---- pairwise coloc ----
pc = rd("pairwise_coloc.tsv")
short = {"edQTL:chr16_3678761:Adipose-Subcutaneous": "E", "eQTL:TRAP1:Adipose-Subcutaneous": "T", "eQTL:DNASE1:Adipose-Subcutaneous": "D",
         "GWAS:eGFR:(GWAS)": "G", "GWAS:BUN:(GWAS)": "B", "eQTL:TRAP1:Kidney-Cortex": "Tk", "eQTL:DNASE1:Kidney-Cortex": "Dk",
         "edQTL:chr16_3678761:Artery-Tibial": "Ea"}
for x in pc.itertuples():
    if x.input2 != "beta/se":
        continue
    a, b = short[x.trait1], short[x.trait2]
    add(f"C:{a}x{b}:{x.window_kb}:{x.scale}", f"coloc.abf {x.trait1} x {x.trait2}, +/-{x.window_kb} kb, scale {x.scale}",
        f"nSNP {x.nSNP}; H0-H4(1e-5) {x.H0_1e5:.4f}/{x.H1_1e5:.4f}/{x.H2_1e5:.4f}/{x.H3_1e5:.4f}/{x.H4_1e5:.4f}; H4(1e-6) {x.H4_1e6:.4f}; "
        f"P_assoc {x.P_assoc1_1e5:.3f}/{x.P_assoc2_1e5:.3f}; tier {x.tier_1e5} / {x.tier_1e6}; leads {x.lead1_rsid}/{x.lead2_rsid}; "
        f"top {x.top_snp_rsid}; sign {int(x.sign_product_top)}; overlap: {x.sample_overlap.split(' (')[0]}",
        "pairwise_coloc.tsv", f"tissue={x.tissue}, trait1, trait2, window_kb={x.window_kb}, input2=beta/se, scale={x.scale}")
bun = pc[pc.trait1.str.contains("BUN") | pc.trait2.str.contains("BUN")]
pab = bun.apply(lambda x: x.P_assoc2_1e5 if "BUN" in x.trait2 else x.P_assoc1_1e5, axis=1)
add("C0", "BUN P_assoc (posterior BUN has an association in the window, p12=1e-5) over all BUN pairs: n, min, median, max",
    f"n={len(pab)}, min {pab.min():.4f}, median {pab.median():.4f}, max {pab.max():.4f}", "pairwise_coloc.tsv", "rows with BUN; P_assoc of the BUN trait")
kk = ["tissue", "trait1", "trait2", "window_kb", "scale"]
pv = bun[bun.input2 == "P-value+MAF+N"].merge(bun[bun.input2 == "beta/se"], on=kk, suffixes=("_p", "_b"), validate="one_to_one")
dd = (pv.H4_1e5_p - pv.H4_1e5_b).abs()
add("C000", "BUN as P-value+MAF+N vs beta/se input: |dH4| at 1e-5 over matched pairs: n, max", f"n={len(pv)}, max {dd.max():.5f}",
    "pairwise_coloc.tsv", "input2 P-value+MAF+N vs beta/se, same keys")
sp = rd("signif_pairs.tsv")
add("E7", "official edQTL signif pairs for chr16_3678761 (all tissues): n; MAF min/median/max",
    f"{len(sp)}; {sp.maf.min():.4f}/{sp.maf.median():.4f}/{sp.maf.max():.4f}", "signif_pairs.tsv", "maf")
gt_ = pc[pc.tier_1e5_registry_rule != pc.tier_1e5]
add("C00", "rows whose tier changed under the power gate (fix round 2): n; of which registry-rule tier was not LowPower",
    f"{len(gt_)}; {int((gt_.tier_1e5_registry_rule != 'LowPower').sum())} ({', '.join(sorted(set(gt_[gt_.tier_1e5_registry_rule != 'LowPower'].tier_1e5_registry_rule)))})",
    "pairwise_coloc.tsv", "tier_1e5 vs tier_1e5_registry_rule")
# guards on the load-bearing rows
g = lambda t1, t2, sc="published", w=250: one(pc, trait1=t1, trait2=t2, window_kb=w, scale=sc, input2="beta/se")
E, T, D, G = "edQTL:chr16_3678761:Adipose-Subcutaneous", "eQTL:TRAP1:Adipose-Subcutaneous", "eQTL:DNASE1:Adipose-Subcutaneous", "GWAS:eGFR:(GWAS)"
assert g(E, T).H4_1e5 > 0.99 and g(E, T).H4_1e6 > 0.99
assert g(E, G).H4_1e6 > 0.8 and g(E, G, "E_official_se").H4_1e6 < 0.8
assert g(T, G).H4_1e6 < 0.8
assert g(E, D).P_assoc2_1e5 < 0.8
assert g("eQTL:TRAP1:Kidney-Cortex", G).tier_1e5.startswith("LowPower")

# ---- fine-mapping / SuSiE / LD ----
fm = rd("finemap_single_trait.tsv")
for x in fm[(fm.window_kb == 250)].itertuples():
    add(f"F:{x.trait}:{x.scale}", f"finemap.abf (LD-free) {x.trait}, +/-250 kb, {x.scale}: top variant, PP; PP rs4786429 / rs1635404 / rs7203664; 95% set size",
        f"{x.top_rsid} {x.top_PP:.4f}; {x.PP_rs4786429:.4g} / {x.PP_rs1635404:.4g} / {x.PP_rs7203664:.4g}; {x.cs95_size}", "finemap_single_trait.tsv",
        f"trait, window_kb=250, scale={x.scale}")
su = rd("susie_credible_sets.tsv")
for x in su.itertuples():
    add(f"SU:{x.trait}", f"SuSiE-RSS (1000G EUR LD) {x.trait}: fit_status; credible sets; members", f"{x.fit_status}; {x.n_cs}; {x.members}; "
        f"estimate_s_rss {x.estimate_s_rss:.4f}", "susie_credible_sets.tsv", f"trait == {x.trait}")
assert "rs4786429" not in str(one(su, trait="G").members) and "rs1635404" not in str(one(su, trait="T").members)
csu = rd("coloc_susie.tsv")
for (t1, t2), gg in csu.groupby(["trait1", "trait2"], sort=False):
    h = gg.set_index("p12")["PP.H4.abf"]
    add(f"CS:{t1}x{t2}", f"coloc.susie {t1} x {t2}: H4 at 1e-5 / 1e-6; nsnps", f"{h.loc[1e-05]:.4f} / {h.loc[1e-06]:.4f}; {int(gg.nsnps.iloc[0])}",
        "coloc_susie.tsv", f"trait1={t1}, trait2={t2}")
ld = rd("ld_leads.tsv").drop_duplicates("lead_rsid").set_index("lead_rsid")   # a variant can lead several traits
add("L1", "1000G EUR r2: rs4786429-rs1635404; rs4786429-rs7203664; rs7203664-rs1635404",
    f"{ld.loc['rs4786429', 'r2_with[GWAS:eGFR:(GWAS)]']:.4f}; {ld.loc['rs4786429', 'r2_with[eQTL:TRAP1:Kidney-Cortex]']:.4f}; "
    f"{ld.loc['rs7203664', 'r2_with[GWAS:eGFR:(GWAS)]']:.4f}", "ld_leads.tsv", "r2_with columns")
add("L2", "1000G EUR chr16 panel individuals (.fam rows)", str(sum(1 for _ in open(FAM))), FAM, "rows")
kv = rd("key_variants.tsv")
for rs in ("rs4786429", "rs1635404", "rs7203664"):
    k = kv[kv.rsid == rs]
    def pick(src):
        m = k[k.source == src]
        assert len(m) == 1, (rs, src)
        m = m.iloc[0]
        return f"{m.beta_alt:+.4g} (z {m.z:+.2f}, p {m.p:.3g})"
    add(f"K:{rs}", f"{rs} ({k.variant_id.iloc[0]}) effect of GTEx ALT allele: TRAP1 eQTL adipose; edQTL allpairs adipose; edQTL official adipose; eGFR; BUN",
        f"{pick('eQTL:TRAP1:Adipose-Subcutaneous')}; {pick('edQTL:chr16_3678761:Adipose-Subcutaneous')}; {pick('edQTL OFFICIAL signif pair:Adipose-Subcutaneous')}; "
        f"{pick('GWAS:eGFR:(GWAS)')}; {pick('GWAS:BUN:(GWAS)')}", "key_variants.tsv", f"rsid == {rs}")

# ---- builds / harmonisation / downloads ----
bc = rd("build_check_summary.tsv")
add("B1", "build per file (anchors matching)", "; ".join(f"{x.file_column}={x.build} ({x.anchors_compared} anchors)" for x in bc.itertuples()),
    "build_check_summary.tsv", "all rows")
hr = rd("harmonisation_report.tsv")
for tr in ("GWAS eGFR", "GWAS BUN"):
    x = one(hr, trait=tr)
    add(f"H:{tr}", f"{tr} harmonisation: rows in; mapped; rsID not in GTEx lookup; allele mismatch; palindromic dropped; one-to-one",
        f"{x.rows_in}; {x.mapped}; {x.rsid_not_in_gtex_lookup:.0f}; {x.allele_mismatch_rows:.0f}; {x.palindromic_dropped:.0f}; {x.one_to_one}",
        "harmonisation_report.tsv", f"trait == {tr}")
x = one(hr, trait="edQTL chr16_3678761", tissue="Adipose-Subcutaneous")
add("H:E", "edQTL adipose harmonisation: rows in; unmapped; ambiguous multi-variant; mapped; one-to-one",
    f"{x.rows_in}; {x.unmapped_to_lookup:.0f}; {x.ambiguous_multi_variant:.0f}; {x.mapped}; {x.one_to_one}", "harmonisation_report.tsv", "edQTL Adipose")
dr = rd("download_reverify.tsv")
add("D1", "download re-verification checks: total; bytes_ok; check classes", f"{len(dr)}; {int(dr.bytes_ok.sum())}; "
    + ", ".join(f"{k} {v}" for k, v in dr.check.value_counts().items()), "download_reverify.tsv", "all rows")
st = rd("strandedness_evidence.tsv")
add("N1", "strandedness statements found per source", "; ".join(f"{k}: {v}" for k, v in st.groupby("source", sort=False).n_sentences_matched.first().items()),
    "strandedness_evidence.tsv", "n_sentences_matched")

out = pd.DataFrame(rows)
assert not out.claim_id.duplicated().any()
out.to_csv(os.path.join(O, "findings_claims.tsv"), sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 400)
for x in out.itertuples():
    print(f"[{x.claim_id}] {x.claim} -> {x.value}")
