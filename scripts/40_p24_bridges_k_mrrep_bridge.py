#!/usr/bin/env python
"""
40_p24_bridges_k_mrrep_bridge.py  (P2.4 fix round 1: source bridge at the registry's gene-level MR representative)

Verifier defect (bridge_bun, major): for CELA2B, DNASE1 and RABGEF1 the registry's gene-level MR representative
(registry/coloc_records.tsv mr_rep_site / mr_rep_tissue / mr_rep_rsid) is a different editing site and variant from
the coloc site; the allpairs-vs-official bridge had only been run at the coloc sites. This script runs the SAME
bridge (join, identity, statistics) at the MR-representative sites and links them to the coloc-site signal by LD.

Implementation = the per-unit logic of 40_p24_bridges_c2_source_bridge.py rewritten as functions. POSITIVE CONTROL:
the functions are first applied to the 4 coloc sites and must reproduce c2's source_bridge_variants.tsv and the
statistics in source_bridge.tsv exactly (asserted) before any MR-rep number is written.

Inputs: extract_mrrep/ (script j; allpairs rows re-streamed from the a2-verified files, MD5 == live GCS) and
  extract_v2/ (lookup windows, bim, GWAS regional rows); results/edqtl_instruments_best_per_site.tsv.
Outputs (results/phase2/p24_bridges/): source_bridge_mrrep.tsv (1 row per gene), source_bridge_mrrep_variants.tsv,
  source_bridge_mrrep_ld.tsv, source_bridge_mrrep_positive_control.tsv
Run: python -I scripts/40_p24_bridges_k_mrrep_bridge.py     Log: logs/phase2_p24_bridges_k.log
"""
import os, subprocess, time
import numpy as np, pandas as pd
from scipy.stats import pearsonr, spearmanr

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
P24 = os.path.join(ROOT, "results", "phase2", "p24_bridges")
EX = os.path.join(P24, "extract_v2"); EM = os.path.join(P24, "extract_mrrep")
LDD = os.path.join(P24, "ld_v2")
PLINK = (__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/paper 6/analysis/tools/plink19/plink.exe")
REF = (__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/lhcmr_eas_refs/1000G_EUR_Phase3_plink")
CORE = {"chr1_15490612": "CELA2B", "chr16_30068553": "ALDOA", "chr16_3678761": "DNASE1", "chr7_66740097": "RABGEF1"}
LOG = open(os.path.join(ROOT, "logs", "phase2_p24_bridges_k.log"), "a", buffering=1)


def say(*a):
    m = f"[{time.strftime('%H:%M:%S')}] " + " ".join(str(x) for x in a)
    print(m, flush=True); LOG.write(m + "\n")


def dist(x):
    x = np.asarray(pd.Series(x, dtype=float).dropna(), float)
    return dict(n=0, min=np.nan, median=np.nan, max=np.nan) if len(x) == 0 else \
        dict(n=len(x), min=float(np.min(x)), median=float(np.median(x)), max=float(np.max(x)))


def fmt(d, nd=4):
    return "n=0" if d["n"] == 0 else f"n={d['n']}; min={d['min']:.{nd}g}; median={d['median']:.{nd}g}; max={d['max']:.{nd}g}"


lk = pd.read_csv(os.path.join(EX, "gtex_lookup_windows.tsv"), sep="\t", dtype=str)
lk["variant_pos"] = lk.variant_pos.astype(int)
lk_pos = {k: g for k, g in lk.groupby(["chr", "variant_pos"])}
bim = pd.read_csv(os.path.join(EX, "bim_region.tsv"), sep="\t", dtype={"chr": str})
b = lk[lk.rs_id_dbSNP151_GRCh38p7.str.startswith("rs")].copy()
b37 = b.variant_id_b37.str.split("_")
b["chr37"] = b37.str[0].str.replace("chr", ""); b["pos37"] = pd.to_numeric(b37.str[1], errors="coerce")
bb = b.drop_duplicates(["rs_id_dbSNP151_GRCh38p7", "chr37", "pos37"])
bb = bb[~bb.rs_id_dbSNP151_GRCh38p7.duplicated(keep=False)].set_index("rs_id_dbSNP151_GRCh38p7")


def read_official(prefix):
    oe = pd.read_csv(os.path.join(prefix[0], prefix[1]), sep="\t", dtype=str)
    for c in ("tss_distance", "ma_count"):
        oe[c] = oe[c].astype(int)
    for c in ("maf", "pval_nominal", "slope", "slope_se"):
        oe[c] = oe[c].astype(float)
    vpos = oe.variant_id.str.split("_").str[1].astype(int); spos = oe.gene_id.str.split("_").str[1].astype(int)
    assert int((vpos - spos != oe.tss_distance).sum()) == 0, "tss convention violated"
    return oe


def identity(ap, chrom):
    """c2 identity rule: rsID at implied GRCh38 position in the GTEx lookup (unique / multi-allelic / unresolved)."""
    vid, ires = [], []
    for r in ap.itertuples():
        g = lk_pos.get((chrom, r.pos38))
        if r.variant_id.startswith("rs"):
            m = g[g.rs_id_dbSNP151_GRCh38p7 == r.variant_id] if g is not None else pd.DataFrame()
            if len(m) == 1:
                v, st = m.variant_id.iloc[0], "resolved (rsID at implied position, unique)"
            elif len(m) > 1:
                v, st = "|".join(m.variant_id), "multi-allelic (same rsID, >1 alt at position)"
            else:
                v, st = None, "unresolved (rsID not at implied position in GTEx lookup)"
        elif r.variant_id.endswith("_b38"):
            okp = int(r.variant_id.split("_")[1]) == r.pos38
            v, st = r.variant_id, ("direct b38 ID (position consistent)" if okp else "direct b38 ID (POSITION INCONSISTENT)")
        else:
            v, st = None, "unrecognized ID"
        vid.append(v); ires.append(st)
    ap = ap.copy(); ap["variant_b38"] = vid; ap["identity_status"] = ires
    return ap


def bridge(site, tis, ap_all, oe, osg):
    chrom, spos = site.split("_"); spos = int(spos)
    ap = ap_all[ap_all.gene_id == site].reset_index(drop=True).copy()
    ap["pos38"] = spos + ap.tss_distance
    ap = identity(ap, chrom)
    sets = ap.variant_b38.fillna("").str.split("|")
    ed = oe[(oe.gene_id == site) & (oe.tissue == tis)]
    assert len(ed) == 1, (site, tis, len(ed)); ed = ed.iloc[0]
    sg = osg[(osg.gene_id == site) & (osg.tissue == tis)].copy().reset_index(drop=True)
    pairs = []
    for i, o in sg.iterrows():
        cand = ap[ap.tss_distance == o.tss_distance]
        if len(cand) == 0:
            pairs.append((i, None, "official variant absent from allpairs (no row at this tss_distance)")); continue
        hit = [j for j in cand.index if o.variant_id in sets.loc[j]]
        if len(hit) == 1 and not ap.loc[hit[0], "identity_status"].startswith("multi"):
            pairs.append((i, hit[0], "exact identity (lookup rsID+position+alleles)")); continue
        if len(hit) >= 1:
            j = (ap.loc[hit, "maf"] - o.maf).abs().idxmin()
            pairs.append((i, j, f"multi-allelic: closest MAF among {len(hit)} allpairs row(s) sharing the rsID")); continue
        unr = [j for j in cand.index if ap.loc[j, "identity_status"].startswith("unresolved")]
        if unr:
            j = (ap.loc[unr, "maf"] - o.maf).abs().idxmin()
            pairs.append((i, j, "identity unconfirmed: position match, allpairs rsID not placed here by lookup; closest MAF")); continue
        pairs.append((i, None, "position present in allpairs but a different allele/variant"))
    js = [j for _, j, _ in pairs if j is not None]
    assert len(js) == len(set(js)), "join not one-to-one"
    assert len(pairs) == len(sg)
    J = []
    for i, j, st in pairs:
        o = sg.loc[i]
        d = dict(editing_site=site, tissue=tis, official_variant=o.variant_id, tss_distance=o.tss_distance,
                 is_official_lead=(o.variant_id == ed.variant_id), join_status=st, maf_off=o.maf, p_off=o.pval_nominal,
                 slope_off=o.slope, se_off=o.slope_se)
        if j is not None:
            a = ap.loc[j]
            d.update(allpairs_variant_id=a.variant_id, allpairs_identity=a.variant_b38, maf_ap=a.maf, p_ap=a.pval_nominal,
                     slope_ap=a.slope, se_ap=a.slope_se)
        J.append(d)
    J = pd.DataFrame(J)
    sh = J.dropna(subset=["p_ap"]).copy()
    sh["z_off"] = sh.slope_off / sh.se_off; sh["z_ap"] = sh.slope_ap / sh.se_ap
    sh["z_ratio"] = sh.z_ap / sh.z_off
    n_sh = len(sh)
    m = [j for j in ap.index if ap.loc[j, "tss_distance"] == ed.tss_distance and ed.variant_id in sets.loc[j]]
    off_ap = ap.loc[m[0]] if m else None
    apmin = ap.pval_nominal.min(); ap_lead = ap[ap.pval_nominal == apmin]
    zr = sh.z_ratio.values
    st = dict(editing_site=site, tissue=tis, allpairs_rows=len(ap), official_num_var=int(ed.num_var),
              official_signif_rows=len(sg), shared_signif_variants=n_sh,
              official_signif_absent_from_allpairs=int(J.p_ap.isna().sum()) if "p_ap" in J else len(J),
              join_status_counts=";".join(f"{k}:{v}" for k, v in J.join_status.value_counts().items()),
              official_lead_variant=ed.variant_id, official_lead_rsid=ed.rs_id_dbSNP151_GRCh38p7,
              official_lead_p=ed.pval_nominal, official_lead_slope=ed.slope, official_lead_se=ed.slope_se, official_lead_maf=ed.maf,
              official_lead_in_allpairs=("yes" if m else "no"),
              official_lead_allpairs_p=(off_ap.pval_nominal if m else np.nan),
              official_lead_allpairs_slope=(off_ap.slope if m else np.nan),
              official_lead_allpairs_se=(off_ap.slope_se if m else np.nan),
              allpairs_allcis_lead=";".join(ap_lead.variant_id), allpairs_allcis_lead_p=apmin,
              official_lead_eq_allpairs_allcis_lead=ed.rs_id_dbSNP151_GRCh38p7 in ap_lead.variant_id.tolist(),
              z_pearson=(pearsonr(sh.z_ap, sh.z_off)[0] if n_sh >= 3 else np.nan),
              z_spearman=(spearmanr(sh.z_ap, sh.z_off)[0] if n_sh >= 3 else np.nan),
              abs_z_official_range=(f"{sh.z_off.abs().min():.3g}-{sh.z_off.abs().max():.3g}" if n_sh else ""),
              slope_sign_agree=int((np.sign(sh.slope_ap) == np.sign(sh.slope_off)).sum()),
              slope_ratio_ap_over_off=fmt(dist(sh.slope_ap / sh.slope_off)), se_ratio_ap_over_off=fmt(dist(sh.se_ap / sh.se_off)),
              p_ratio_ap_over_off=fmt(dist(sh.p_ap / sh.p_off)), z_ratio_ap_over_off=fmt(dist(sh.z_ratio)),
              abs_maf_diff=fmt(dist((sh.maf_ap - sh.maf_off).abs())),
              c_median_zratio=(float(np.median(zr)) if n_sh else np.nan),
              zratio_min=(float(zr.min()) if n_sh else np.nan), zratio_max=(float(zr.max()) if n_sh else np.nan))
    return st, J, ap


# ---------------- POSITIVE CONTROL: reproduce c2 at the 4 coloc sites ----------------
oe_c = read_official((EX, "official_edsite_core.tsv")); osg_c = read_official((EX, "official_signif_core.tsv"))
SBc = pd.read_csv(os.path.join(P24, "source_bridge.tsv"), sep="\t").drop_duplicates(["editing_site", "tissue"])
Vc = pd.read_csv(os.path.join(P24, "source_bridge_variants.tsv"), sep="\t")
pcs = []
CMP = ["allpairs_rows", "official_signif_rows", "shared_signif_variants", "official_signif_absent_from_allpairs",
       "join_status_counts", "official_lead_rsid", "official_lead_in_allpairs", "allpairs_allcis_lead",
       "official_lead_eq_allpairs_allcis_lead", "slope_ratio_ap_over_off", "se_ratio_ap_over_off", "p_ratio_ap_over_off",
       "z_ratio_ap_over_off", "abs_maf_diff", "slope_sign_agree", "abs_z_official_range"]
NUM = ["official_lead_allpairs_p", "official_lead_allpairs_slope", "official_lead_allpairs_se", "z_pearson", "z_spearman"]
for _, r in SBc.iterrows():
    ap_all = pd.read_csv(os.path.join(EX, f"allpairs_core_{r.tissue}.tsv"), sep="\t", dtype={"variant_id": str})
    st, J, _ = bridge(r.editing_site, r.tissue, ap_all, oe_c, osg_c)
    bad = [c for c in CMP if str(st[c]) != str(r[c])] + [c for c in NUM if not np.isclose(st[c], r[c], rtol=1e-12, equal_nan=True)]
    vref = Vc[(Vc.editing_site == r.editing_site) & (Vc.tissue == r.tissue)].reset_index(drop=True)
    vok = (len(vref) == len(J) and (vref.official_variant.values == J.official_variant.values).all() and
           np.allclose(vref.p_ap.values.astype(float), J.p_ap.values.astype(float), equal_nan=True) and
           (vref.join_status.values == J.join_status.values).all())
    pcs.append(dict(editing_site=r.editing_site, tissue=r.tissue, gene=r.gene, fields_compared=len(CMP) + len(NUM),
                    fields_differing=";".join(bad), variant_table_identical=bool(vok), reproduces=(not bad and vok)))
    say(f"positive control {r.gene} {r.tissue}: differing={bad} variant_table_identical={vok}")
PCT = pd.DataFrame(pcs)
PCT.to_csv(os.path.join(P24, "source_bridge_mrrep_positive_control.tsv"), sep="\t", index=False)
assert PCT.reproduces.all(), "k's bridge functions do not reproduce c2 at the coloc sites - stop"

# ---------------- MR-representative sites ----------------
reg = pd.read_csv(os.path.join(ROOT, "registry", "coloc_records.tsv"), sep="\t", dtype=str)
rec = reg[reg.editing_site.isin(CORE)]
MR = rec[["gene", "editing_site", "tissue", "mr_rep_site", "mr_rep_tissue", "mr_rep_rsid", "mr_gene_fdr",
          "mr_rep_coloc_H4", "mr_rep_coloc_tier"]].drop_duplicates(["gene"])
assert len(MR) == 4
oe_m = read_official((EM, "official_edsite_mrrep.tsv")); osg_m = read_official((EM, "official_signif_mrrep.tsv"))
ins = pd.read_csv(os.path.join(ROOT, "results", "edqtl_instruments_best_per_site.tsv"), sep="\t", dtype=str)
SB = pd.read_csv(os.path.join(P24, "source_bridge.tsv"), sep="\t")
rows, varr, ldrows = [], [], []
for r in MR.itertuples():
    ap_all = pd.read_csv(os.path.join(EM, f"allpairs_mrrep_{r.mr_rep_tissue}.tsv"), sep="\t", dtype={"variant_id": str})
    st, J, ap = bridge(r.mr_rep_site, r.mr_rep_tissue, ap_all, oe_m, osg_m)
    J.insert(0, "gene", r.gene); varr.append(J)
    insr = ins[(ins.editing_site == r.mr_rep_site) & (ins.tissue == r.mr_rep_tissue)]
    assert len(insr) == 1, (r.gene, len(insr)); insr = insr.iloc[0]
    ins_eq = (insr.variant_id == st["official_lead_variant"] and np.isclose(float(insr.slope), st["official_lead_slope"]) and
              np.isclose(float(insr.slope_se), st["official_lead_se"]))
    reg_rsid_eq = (insr.rsid == r.mr_rep_rsid)
    sbr = SB[(SB.editing_site == r.editing_site) & (SB.outcome == "eGFR")].iloc[0]
    # registry coloc records at the MR-rep site (any outcome) for context
    mrrec = reg[(reg.editing_site == r.mr_rep_site) & (reg.tissue == r.mr_rep_tissue)]
    row = dict(gene=r.gene, coloc_site=r.editing_site, coloc_tissue=r.tissue, mr_rep_site=r.mr_rep_site,
               mr_rep_tissue=r.mr_rep_tissue, mr_rep_is_coloc_site=(r.mr_rep_site == r.editing_site),
               registry_mr_rep_rsid=r.mr_rep_rsid, registry_mr_gene_fdr=r.mr_gene_fdr,
               mr_rep_instrument_rsid=insr.rsid, mr_rep_instrument_variant=insr.variant_id, mr_rep_instrument_F=float(insr.F),
               mr_rep_instrument_qval=float(insr.qval),
               mr_rep_instrument_equals_registry_rsid=bool(reg_rsid_eq), mr_rep_instrument_equals_official_lead=bool(ins_eq),
               coloc_site_instrument_rsid=sbr.coloc_site_instrument_rsid, coloc_site_instrument_F=sbr.coloc_site_instrument_F,
               registry_mr_rep_coloc_H4=r.mr_rep_coloc_H4, registry_mr_rep_coloc_tier=r.mr_rep_coloc_tier,
               registry_records_at_mr_rep_site=";".join(mrrec.record_key) if len(mrrec) else "none (MR-rep site never entered coloc)")
    row.update({k: v for k, v in st.items() if k not in ("editing_site", "tissue")})
    rows.append(row)
    say(f"{r.gene}: MR-rep {r.mr_rep_site} {r.mr_rep_tissue}: instrument {insr.rsid} == official lead {ins_eq}; official lead in allpairs "
        f"{st['official_lead_in_allpairs']}; same lead {st['official_lead_eq_allpairs_allcis_lead']} (allpairs {st['allpairs_allcis_lead']}); "
        f"shared signif {st['shared_signif_variants']}/{st['official_signif_rows']}; z ratio {st['z_ratio_ap_over_off']}")
    # ---- LD: MR-rep instrument vs coloc-site leads (1000G EUR; GRCh37 position + allele set checked) ----
    sbl = SB[SB.editing_site == r.editing_site].iloc[0]
    roles = {"mr_rep_instrument": insr.rsid, "mr_rep_allpairs_lead": st["allpairs_allcis_lead"].split(";")[0],
             "coloc_site_official_lead": sbl.official_lead_rsid, "coloc_site_allpairs_lead": sbl.allpairs_allcis_lead.split(";")[0],
             "eGFR_lead": sbr.egfr_lead.split(";")[0], "BUN_lead": sbr.bun_lead.split(";")[0]}
    chk = {}
    for role, rs in roles.items():
        bm = bim[bim.rsid == rs]
        if len(bm) != 1:
            chk[rs] = "not in 1000G EUR panel" if len(bm) == 0 else "ambiguous panel rows"; continue
        if rs not in bb.index:
            chk[rs] = "no unique GTEx lookup row"; continue
        g = bb.loc[rs]
        okp = int(g.pos37) == int(bm.pos.iloc[0]) and g.chr37 == str(bm.chr.iloc[0])
        oka = frozenset((g.ref.upper(), g.alt.upper())) == frozenset((bm.A1.iloc[0].upper(), bm.A2.iloc[0].upper()))
        chk[rs] = "ok (GRCh37 position and allele set match panel)" if okp and oka else f"MISMATCH pos_ok={okp} alleles_ok={oka}"
    snps = sorted({rs for rs in roles.values() if chk.get(rs, "").startswith("ok")})
    tag = f"mrrep_{r.gene}"
    sl = os.path.join(LDD, f"{tag}_leads.txt")
    open(sl, "w").write("\n".join(snps) + "\n")
    chrom = r.mr_rep_site.split("_")[0].replace("chr", "")
    outp = os.path.join(LDD, f"{tag}_leads")
    subprocess.run([PLINK, "--bfile", f"{REF}/1000G.EUR.QC.{chrom}", "--extract", sl, "--keep-allele-order", "--r", "square",
                    "--write-snplist", "--out", outp], check=True, capture_output=True)
    order = open(outp + ".snplist").read().split()
    assert sorted(order) == snps
    R = pd.DataFrame(np.loadtxt(outp + ".ld", ndmin=2), index=order, columns=order)
    rl = list(roles.items())
    for i in range(len(rl)):
        for j in range(i + 1, len(rl)):
            (ra, sa), (rb, sb_) = rl[i], rl[j]
            if sa == sb_:
                rr, stt = 1.0, "same variant"
            elif sa in R.index and sb_ in R.index:
                rr, stt = float(R.loc[sa, sb_]), "computed (plink --r, --keep-allele-order)"
            else:
                rr, stt = np.nan, f"not computable ({chk.get(sa, '?')} / {chk.get(sb_, '?')})"
            ldrows.append(dict(gene=r.gene, role_a=ra, snp_a=sa, role_b=rb, snp_b=sb_, r=rr, r2=(rr ** 2 if rr == rr else np.nan), status=stt))

S = pd.DataFrame(rows); V = pd.concat(varr, ignore_index=True); LDT = pd.DataFrame(ldrows)
S.to_csv(os.path.join(P24, "source_bridge_mrrep.tsv"), sep="\t", index=False)
V.to_csv(os.path.join(P24, "source_bridge_mrrep_variants.tsv"), sep="\t", index=False)
LDT.to_csv(os.path.join(P24, "source_bridge_mrrep_ld.tsv"), sep="\t", index=False)
say(f"WROTE source_bridge_mrrep.tsv ({len(S)}), source_bridge_mrrep_variants.tsv ({len(V)}), source_bridge_mrrep_ld.tsv ({len(LDT)})")
