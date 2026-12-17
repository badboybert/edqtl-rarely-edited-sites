"""P2.2 step 9 - is each lead rsID the same VARIANT in every file that names it? (rsID + position + allele + build)

The screen joins leads to the 1000G panel and to Ensembl by rsID.  An rsID join is only trusted here after the variant is
confirmed independently in the file that supplied it:
  edsite_lead              GTEx .edsite variant_id (chr_pos_ref_alt, GRCh38)       vs Ensembl GRCh38 position + allele_string
  gene_mr_representative   results/edqtl_instruments_best_per_site.tsv (GRCh38)     vs Ensembl GRCh38 position + allele_string
  ed_lead_cis / merged     coloc-input row: editing-site position + tss_distance   vs Ensembl GRCh38 position (alleles not in file)
  out_lead (eGFR)          CKDGen eGFR file Pos_b37 + Allele1/2                    vs panel GRCh37 position + alleles
  out_lead (AF)            harmonised AF GWAS (GRCh38 hm_pos + alleles)            vs Ensembl GRCh38 position + allele_string
  bun_test_variant         Wuttke BUN file Pos_b37 + Allele1/2                      vs panel GRCh37 position + alleles
  top_snp_H4               a variant of the merged coloc input: checked DIRECTLY like ed_lead_cis/merged (site + tss_distance vs Ensembl GRCh38 position).
                           FIX R1: the first run inherited the identity from another role of the same variant, which fails (and is vacuous) for a variant
                           that is ONLY a top-SNP (rs10215516, rs7793569 once all 20 records are in scope)
Writes results/phase2/p22_coding/lead_identity_checks.tsv
"""
import gzip
import importlib.util
import pathlib

import pandas as pd

spec = importlib.util.spec_from_file_location("c", pathlib.Path(__file__).with_name("38_p22_coding_common.py"))
C = importlib.util.module_from_spec(spec)
spec.loader.exec_module(C)
log = C.Logger("09_lead_identity")
COMPL = {"A": "T", "T": "A", "C": "G", "G": "C"}

roles = pd.read_csv(C.OUT / "variant_roles.tsv", sep="\t", dtype=str, keep_default_na=False)
roles = roles[roles.scope != "control"]
rec = pd.read_csv(C.OUT / "records_in_scope.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("record_key")
va = pd.read_csv(C.OUT / "variant_annotation.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("variant")
inst = pd.read_csv(C.ROOT / "results" / "edqtl_instruments_best_per_site.tsv", sep="\t", dtype=str)
leads = sorted(set(roles.variant))


def b38_pos(v):
    return int(va.loc[v, "ens_b38_pos"].split(":")[1].split("-")[0]) if va.loc[v, "ens_b38_pos"] else None


def alleles_ok(v, a, b):
    """a/b alleles from a file; direct or complement vs the Ensembl GRCh38 allele_string."""
    ea = set(va.loc[v, "ens_b38_alleles"].replace(";", "/").split("/"))
    s = {a.upper(), b.upper()}
    return "direct" if s <= ea else ("complement" if {COMPL.get(x, "?") for x in s} <= ea else "MISMATCH")


def panel_alleles_ok(v, a, b):
    pa = {va.loc[v, "panel_a1"], va.loc[v, "panel_a2"]}
    s = {a.upper(), b.upper()}
    return "direct" if s == pa else ("complement" if {COMPL.get(x, "?") for x in s} == pa else "MISMATCH")


rows = []


def add(lead, role, source, check, expected, observed, ok, note=""):
    rows.append({"lead": lead, "role": role, "source_file": source, "check": check, "expected_from_ensembl_or_panel": expected,
                 "observed_in_source": observed, "pass": ok, "note": note})


# --- official .edsite leads and gene-MR representatives (GTEx variant ids, GRCh38)
for r in roles[roles.role == "edsite_lead"].drop_duplicates(["variant", "gtex_variant_id_b38"]).itertuples():
    ch, pos, ref, alt, _ = r.gtex_variant_id_b38.split("_")
    ok_pos = b38_pos(r.variant) == int(pos) and va.loc[r.variant, "ens_b38_pos"].startswith(ch.replace("chr", "") + ":")
    al = alleles_ok(r.variant, ref, alt)
    add(r.variant, "edsite_lead", f"data/edqtl/extracted/*.edsite.txt.gz ({r.record_key})", "GRCh38 chr:pos + ref/alt",
        f"{va.loc[r.variant, 'ens_b38_pos']} {va.loc[r.variant, 'ens_b38_alleles']}", r.gtex_variant_id_b38, ok_pos and al != "MISMATCH", f"alleles {al}")
mr = roles[roles.role == "gene_mr_representative"].variant.unique()
for v in mr:
    x = inst[inst.rsid == v]
    assert len(x) >= 1, f"{v} not in instruments table"
    x = x.drop_duplicates(["variant_id"])
    assert len(x) == 1, f"{v} maps to {len(x)} instrument variant ids"
    x = x.iloc[0]
    ok_pos = b38_pos(v) == int(x.pos_b38)
    al = alleles_ok(v, x.ref, x.alt)
    add(v, "gene_mr_representative", "results/edqtl_instruments_best_per_site.tsv", "GRCh38 chr:pos + ref/alt",
        f"{va.loc[v, 'ens_b38_pos']} {va.loc[v, 'ens_b38_alleles']}", x.variant_id, ok_pos and al != "MISMATCH", f"alleles {al}")

# --- coloc-input edQTL leads: site position + tss_distance = GRCh38 position
need = roles[roles.role.isin(["ed_lead_cis", "ed_lead_merged", "top_snp_H4"])]
for (rk, v), g in need.groupby(["record_key", "variant"]):
    site, tissue = rec.loc[rk, "editing_site"], rec.loc[rk, "tissue"]
    chrom, spos = site.replace("chr", "").split("_")
    got = None
    for ch in pd.read_csv(C.ROOT / "results" / "stageB" / f"edqtl_cis_{tissue}.tsv", sep="\t", chunksize=2_000_000, dtype={"editing_site": str, "rsid": str}):
        x = ch[(ch.editing_site == site) & (ch.rsid == v)]
        if len(x):
            got = x.iloc[0]
            break
    if got is None:
        add(v, "/".join(sorted(set(g.role))), f"results/stageB/edqtl_cis_{tissue}.tsv ({rk})", "site + tss_distance", "row present", "ROW NOT FOUND", False)
        continue
    implied = int(spos) + int(got.tss_distance)
    is_indel = va.loc[v, "ens_var_class"] not in ("SNP",)
    ok = b38_pos(v) == implied or (is_indel and b38_pos(v) - 1 == implied)   # VCF-style indels carry a left anchor base
    add(v, "/".join(sorted(set(g.role))), f"results/stageB/edqtl_cis_{tissue}.tsv ({rk})", "GRCh38 pos = site + tss_distance",
        va.loc[v, "ens_b38_pos"], f"{chrom}:{implied} (site {spos} + tss_distance {got.tss_distance}); GTEx maf={got.maf}", ok,
        "alleles are not in this file (position only)" + ("; indel: GTEx/VCF position is the left anchor base, Ensembl start = anchor+1" if is_indel and b38_pos(v) != implied else ""))

# --- outcome leads
eg = {}
with gzip.open((__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/paper 6/analysis/data/outcomes/eGFR_GCST008059.txt.gz"), "rt") as fh:
    hdr = fh.readline().split()
    iR, iP, iC, i1, i2, iF = hdr.index("RSID"), hdr.index("Pos_b37"), hdr.index("Chr"), hdr.index("Allele1"), hdr.index("Allele2"), hdr.index("Freq1")
    want = set(roles[roles.role == "out_lead"].variant) | set(roles[roles.role == "bun_test_variant"].variant)
    for ln in fh:
        t = ln.split()
        if t[iR] in want:
            eg[t[iR]] = t
bun = {}
with gzip.open(C.BUN_FILE, "rt") as fh:
    hdr = fh.readline().split()
    iR, iP, iC, i1, i2 = hdr.index("RSID"), hdr.index("Pos_b37"), hdr.index("Chr"), hdr.index("Allele1"), hdr.index("Allele2")
    for ln in fh:
        t = ln.split()
        if t[iR] in want:
            bun[t[iR]] = t
for (rk, v), g in roles[roles.role.isin(["out_lead", "bun_test_variant"])].groupby(["record_key", "variant"]):
    outc = rec.loc[rk, "outcome"]
    role = ";".join(sorted(set(g.role)))
    src = bun if (g.role == "bun_test_variant").all() else eg
    if outc == "eGFR" or (g.role == "bun_test_variant").all():
        t = src.get(v)
        if t is None:
            add(v, role, "eGFR/BUN file", "row present", "row", "ROW NOT FOUND", False)
            continue
        pos_ok = str(va.loc[v, "panel_bp_b37"]) == t[iP] and va.loc[v, "panel_chr"] == t[iC]
        al = panel_alleles_ok(v, t[i1], t[i2])
        add(v, role, ("BUN_EA_Wuttke2019.txt.gz" if src is bun else "eGFR_GCST008059.txt.gz") + f" ({rk})", "GRCh37 chr:pos + alleles vs 1000G panel",
            f"{va.loc[v, 'panel_chr']}:{va.loc[v, 'panel_bp_b37']} {va.loc[v, 'panel_a1']}/{va.loc[v, 'panel_a2']}", f"{t[iC]}:{t[iP]} {t[i1].upper()}/{t[i2].upper()}",
            pos_ok and al != "MISMATCH", f"alleles {al}")
af_need = set(roles[(roles.role == "out_lead") & roles.record_key.isin([k for k in rec.index if rec.loc[k, "outcome"] == "AF"])].variant)
af = {}
with gzip.open((__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/weight-loss.omics/data/eqtl/AF.h.tsv.gz"), "rt") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    iR, iC, iP, iO, iE = hdr.index("hm_rsid"), hdr.index("hm_chrom"), hdr.index("hm_pos"), hdr.index("hm_other_allele"), hdr.index("hm_effect_allele")
    for ln in fh:
        t = ln.split("\t", 8)
        if t[iR] in af_need:
            af[t[iR]] = t
            if len(af) == len(af_need):
                break
for v in sorted(af_need):
    t = af.get(v)
    if t is None:
        add(v, "out_lead (AF)", "AF.h.tsv.gz", "row present", "row", "ROW NOT FOUND", False)
        continue
    pos_ok = va.loc[v, "ens_b38_pos"] == f"{t[iC]}:{t[iP]}-{t[iP]}"
    al = alleles_ok(v, t[iO], t[iE])
    add(v, "out_lead (AF)", "weight-loss.omics/data/eqtl/AF.h.tsv.gz", "GRCh38 chr:pos + alleles", va.loc[v, "ens_b38_pos"] + " " + va.loc[v, "ens_b38_alleles"],
        f"{t[iC]}:{t[iP]} {t[iO]}/{t[iE]}", pos_ok and al != "MISMATCH", f"alleles {al}")
# top_snp_H4: every (record, variant) must now have a DIRECT check row (no inherited identity)
for (rk, v), g in roles[roles.role == "top_snp_H4"].groupby(["record_key", "variant"]):
    assert any(x["lead"] == v and "top_snp_H4" in x["role"] and x["source_file"].endswith(f"({rk})") for x in rows), (rk, v)

R = pd.DataFrame(rows)
R.to_csv(C.OUT / "lead_identity_checks.tsv", sep="\t", index=False)
cov = {v: R[(R.lead == v)] for v in leads}
log(f"identity checks: {len(R)} rows; pass={int(R['pass'].sum())}, fail={int((~R['pass']).sum())}")
for v in leads:
    x = R[R.lead == v]
    log(f"  {v}: {len(x)} checks, all pass={bool(x['pass'].all())}" + ("" if len(x) else "  <-- NO CHECK"))
missing = [v for v in leads if v not in set(R.lead)]
log(f"leads without any identity check: {missing}")
for x in R[~R["pass"]].itertuples():
    log(f"  FAIL {x.lead} {x.role} {x.source_file}: expected {x.expected_from_ensembl_or_panel} observed {x.observed_in_source} {x.note}")
log("done")
