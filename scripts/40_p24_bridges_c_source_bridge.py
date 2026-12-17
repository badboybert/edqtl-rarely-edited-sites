#!/usr/bin/env python
"""
40_p24_bridges_c_source_bridge.py  (P2.4 part a: SOURCE BRIDGE)

Compares, at the four kidney-core editing sites, the GTEx public nominal.allpairs statistics (coloc input of
record) with the OFFICIAL GTEx v8 edQTL call set (.edsite lead = MR instrument source; .signif_variant_site_pairs).

Variant identity (GRCh38):
  * allpairs rows carry an rsID (dbSNP151) + tss_distance. Implied position = site_pos + tss_distance
    (convention asserted on every official row: variant_pos - site_pos == tss_distance).
  * identity = the GTEx v8 lookup-table row (MD5-verified vs GCS) with chr, variant_pos == implied position AND
    rs_id_dbSNP151_GRCh38p7 == allpairs rsID. 0 matches -> 'unresolved'; >1 -> 'multi-allelic (same rsID)'.
  * official rows carry chr_pos_ref_alt_b38 directly.
Join allpairs <-> official on (editing_site, tissue, tss_distance); exact identity when the lookup resolves the
allpairs row to the official variant_id; at multi-allelic positions the official row is assigned to the allpairs
row with the closest MAF (reported). One-to-one is asserted.
Leads per record: official .edsite lead; allpairs all-cis lead; allpairs coloc-input lead (35-style merge);
outcome lead (35-style); BUN lead (35-style merge vs Wuttke 2019 BUN). LD (r, r2) in 1000G EUR (plink 1.9) after a
build (GRCh37 position via the lookup's variant_id_b37) and allele check against the .bim.
Calibration factors for the sensitivity analysis: c = median(z_allpairs / z_official) over shared significant
variants (primary) and least-squares c_ls = sum(za*zo)/sum(zo^2).

Outputs (results/phase2/p24_bridges/): source_bridge.tsv (one row per registry record), source_bridge_variants.tsv,
source_bridge_leads.tsv, source_bridge_lead_ld.tsv, calib_factors.tsv, allpairs_identity_<site>_<tissue>.tsv
Run: python -I scripts/40_p24_bridges_c_source_bridge.py
"""
import os, sys, subprocess, json, time
import numpy as np, pandas as pd
from scipy.stats import pearsonr, spearmanr

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
P24 = os.path.join(ROOT, "results", "phase2", "p24_bridges")
EX = os.path.join(P24, "extract")
LDD = os.path.join(P24, "ld"); os.makedirs(LDD, exist_ok=True)
SB = os.path.join(ROOT, "results", "stageB")
PLINK = (__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/paper 6/analysis/tools/plink19/plink.exe")
REF = (__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/lhcmr_eas_refs/1000G_EUR_Phase3_plink")
SITES = {"chr1_15490612": "CELA2B", "chr16_30068553": "ALDOA", "chr16_3678761": "DNASE1", "chr7_66740097": "RABGEF1"}
LOG = open(os.path.join(ROOT, "logs", "phase2_p24_bridges_c.log"), "a", buffering=1)


def say(*a):
    m = f"[{time.strftime('%H:%M:%S')}] " + " ".join(str(x) for x in a)
    print(m, flush=True); LOG.write(m + "\n")


def dist(x):
    x = np.asarray(pd.Series(x).dropna(), float)
    if len(x) == 0:
        return dict(n=0, min=np.nan, median=np.nan, max=np.nan)
    return dict(n=len(x), min=float(np.min(x)), median=float(np.median(x)), max=float(np.max(x)))


def fmt(d, nd=4):
    if d["n"] == 0:
        return "n=0"
    return f"n={d['n']}; min={d['min']:.{nd}g}; median={d['median']:.{nd}g}; max={d['max']:.{nd}g}"


# ---------------- registry records ----------------
reg = pd.read_csv(os.path.join(ROOT, "registry", "coloc_records.tsv"), sep="\t", dtype=str)
rec = reg[reg.editing_site.isin(SITES)].copy()
say(f"registry records for the 4 core sites: {len(rec)} -> {list(rec.record_key)}")
assert rec.record_key.is_unique

# ---------------- lookup (windows only) ----------------
need = {}
for s in SITES:
    c, p = s.split("_"); need.setdefault(c, []).append(int(p))
lk_parts = []
for ch in pd.read_csv(os.path.join(EX, "gtex_lookup_chr1_7_16.tsv"), sep="\t", dtype=str, chunksize=1_000_000):
    pos = ch.variant_pos.astype(int)
    keep = np.zeros(len(ch), bool)
    for c, ps in need.items():
        for p in ps:
            keep |= ((ch.chr == c) & (pos >= p - 1_050_000) & (pos <= p + 1_050_000)).values
    lk_parts.append(ch[keep])
lk = pd.concat(lk_parts, ignore_index=True)
lk["variant_pos"] = lk.variant_pos.astype(int)
say(f"lookup rows in windows: {len(lk)}")
lk_by_pos = lk.groupby(["chr", "variant_pos"])

# ---------------- official ----------------
oe = pd.read_csv(os.path.join(EX, "official_edsite_core.tsv"), sep="\t", dtype=str)
osg = pd.read_csv(os.path.join(EX, "official_signif_core.tsv"), sep="\t", dtype=str)
for d in (oe, osg):
    for c in ("tss_distance", "ma_samples", "ma_count"):
        d[c] = d[c].astype(int)
    for c in ("maf", "pval_nominal", "slope", "slope_se"):
        d[c] = d[c].astype(float)
# convention check: tss_distance == variant_pos - site_pos on every official row
for d, nm in ((oe, "edsite"), (osg, "signif")):
    vpos = d.variant_id.str.split("_").str[1].astype(int)
    spos = d.gene_id.str.split("_").str[1].astype(int)
    bad = int((vpos - spos != d.tss_distance).sum())
    say(f"tss convention check ({nm}): {len(d)} rows, violations={bad}")
    assert bad == 0

# ---------------- outcomes (35-style filters) ----------------
def load_outcome(fp):
    d = pd.read_csv(fp, sep="\t")
    d = d[d.rsid.astype(str).str.startswith("rs") & d.beta.notna() & d.se.notna() & (d.se > 0) & (d.eaf > 0) & (d.eaf < 1)]
    return d.drop_duplicates("rsid")


outc = {o: load_outcome(os.path.join(SB, f"outcome_{o}.tsv")) for o in ("eGFR", "AF")}
bun = pd.read_csv(os.path.join(EX, "gwas_BUN_region.tsv"), sep="\t")
bun = bun.rename(columns={"RSID": "rsid", "Effect": "beta", "StdErr": "se", "Freq1": "eaf", "P-value": "p", "n_total_sum": "n"})
bun = bun[bun.rsid.astype(str).str.startswith("rs") & bun.beta.notna() & bun.se.notna() & (bun.se > 0) & (bun.eaf > 0) & (bun.eaf < 1)]
bun = bun.drop_duplicates("rsid")
outc["BUN"] = bun[["rsid", "beta", "se", "eaf"]]
egfr_full = pd.read_csv(os.path.join(EX, "gwas_eGFR_region.tsv"), sep="\t").rename(columns={"RSID": "rsid"})

bim = pd.read_csv(os.path.join(EX, "bim_region.tsv"), sep="\t", dtype={"chr": str})

# ---------------- per site x tissue ----------------
rows_out, var_out, lead_out, calib_out = [], [], [], []
units = rec[["editing_site", "tissue"]].drop_duplicates().values.tolist()
ident_cache = {}
for site, tis in units:
    gene = SITES[site]
    chrom, spos = site.split("_"); spos = int(spos)
    ap = pd.read_csv(os.path.join(EX, f"allpairs_core_{tis}.tsv"), sep="\t", dtype={"variant_id": str})
    ap = ap[ap.gene_id == site].reset_index(drop=True)
    ap["pos38"] = spos + ap.tss_distance
    # --- identity via lookup ---
    vid, ires = [], []
    for r in ap.itertuples():
        vidr = None
        if r.variant_id.startswith("rs"):
            try:
                g = lk_by_pos.get_group((chrom, r.pos38))
                m = g[g.rs_id_dbSNP151_GRCh38p7 == r.variant_id]
            except KeyError:
                m = pd.DataFrame()
            if len(m) == 1:
                vidr, st = m.variant_id.iloc[0], "resolved (rsID at implied position, unique)"
            elif len(m) > 1:
                vidr, st = "|".join(m.variant_id), "multi-allelic (same rsID, >1 alt at position)"
            else:
                st = "unresolved (rsID not at implied position in GTEx lookup)"
        elif r.variant_id.endswith("_b38"):
            okp = int(r.variant_id.split("_")[1]) == r.pos38
            vidr, st = r.variant_id, ("direct b38 ID (position consistent)" if okp else "direct b38 ID (POSITION INCONSISTENT)")
        else:
            st = "unrecognized ID"
        vid.append(vidr); ires.append(st)
    ap["variant_b38"] = vid; ap["identity_status"] = ires
    ap.to_csv(os.path.join(P24, f"allpairs_identity_{gene}_{tis}.tsv"), sep="\t", index=False)
    ident_counts = ap.identity_status.value_counts().to_dict()
    say(f"{gene} {tis}: allpairs rows={len(ap)} identity={ident_counts}")
    # implied N per row
    ap["impliedN"] = ap.ma_count / (2 * ap.maf)
    # --- official ---
    ed = oe[(oe.gene_id == site) & (oe.tissue == tis)]
    assert len(ed) == 1, (site, tis, len(ed))
    ed = ed.iloc[0]
    sg = osg[(osg.gene_id == site) & (osg.tissue == tis)].copy().reset_index(drop=True)
    sg["impliedN"] = sg.ma_count / (2 * sg.maf)
    # --- join on (site, tissue, tss_distance) ---
    pairs = []
    used_ap = set()
    for i, o in sg.iterrows():
        cand = ap[ap.tss_distance == o.tss_distance]
        if len(cand) == 0:
            pairs.append((i, None, "official variant absent from allpairs (no row at this tss_distance)")); continue
        exact = cand[cand.variant_b38 == o.variant_id]
        if len(exact) == 1:
            pairs.append((i, exact.index[0], "exact identity (lookup rsID+position+alleles)")); continue
        # multi-allelic / ambiguous -> closest MAF among rows whose identity is ambiguous or contains this variant
        amb = cand[cand.variant_b38.fillna("").str.contains(o.variant_id, regex=False) |
                   cand.identity_status.str.startswith("multi") | cand.identity_status.str.startswith("unresolved")]
        if len(amb) == 0:
            pairs.append((i, None, "position present but different allele(s) in allpairs")); continue
        j = (amb.maf - o.maf).abs().idxmin()
        pairs.append((i, j, f"resolved by closest MAF among {len(amb)} candidate row(s)"))
    js = [j for _, j, _ in pairs if j is not None]
    assert len(js) == len(set(js)), "join not one-to-one (allpairs row used twice)"
    assert len(pairs) == len(sg), "join lost official rows"
    say(f"  join: official signif rows={len(sg)}; matched={len(js)}; one-to-one asserted")
    J = []
    for i, j, st in pairs:
        o = sg.loc[i]
        d = dict(editing_site=site, tissue=tis, gene=gene, official_variant=o.variant_id, tss_distance=o.tss_distance,
                 join_status=st, maf_off=o.maf, p_off=o.pval_nominal, slope_off=o.slope, se_off=o.slope_se,
                 impliedN_off=o.impliedN)
        if j is not None:
            a = ap.loc[j]
            d.update(allpairs_rsid=a.variant_id, allpairs_identity=a.variant_b38, maf_ap=a.maf, p_ap=a.pval_nominal,
                     slope_ap=a.slope, se_ap=a.slope_se, impliedN_ap=a.impliedN)
        J.append(d)
    J = pd.DataFrame(J)
    var_out.append(J)
    sh = J.dropna(subset=["p_ap"]).copy()
    sh["z_off"] = sh.slope_off / sh.se_off
    sh["z_ap"] = sh.slope_ap / sh.se_ap
    sh["slope_ratio"] = sh.slope_ap / sh.slope_off
    sh["se_ratio"] = sh.se_ap / sh.se_off
    sh["p_ratio"] = sh.p_ap / sh.p_off
    sh["log10p_ratio"] = np.log10(sh.p_ap) / np.log10(sh.p_off)
    sh["z_ratio"] = sh.z_ap / sh.z_off
    sh["abs_dmaf"] = (sh.maf_ap - sh.maf_off).abs()
    n_sh = len(sh)
    pr = pearsonr(sh.z_ap, sh.z_off)[0] if n_sh >= 3 else np.nan
    srho = spearmanr(sh.z_ap, sh.z_off)[0] if n_sh >= 3 else np.nan
    sign_agree = int((np.sign(sh.slope_ap) == np.sign(sh.slope_off)).sum())
    # --- leads ---
    off_lead = dict(variant=ed.variant_id, rsid=ed.rs_id_dbSNP151_GRCh38p7, p=ed.pval_nominal, slope=ed.slope,
                    se=ed.slope_se, tss=ed.tss_distance)
    m = ap[(ap.tss_distance == ed.tss_distance) & (ap.variant_b38.fillna("").str.contains(ed.variant_id, regex=False))]
    off_in_ap = len(m) > 0
    off_ap_p = float(m.pval_nominal.iloc[0]) if off_in_ap else np.nan
    apmin = ap.pval_nominal.min()
    ap_lead = ap[ap.pval_nominal == apmin]
    # 35-style coloc input filters
    ape = ap[ap.variant_id.str.startswith("rs") & ap.slope_se.notna() & (ap.slope_se > 0) & (ap.maf > 0) & (ap.maf < 1)]
    # per-record leads
    for r in rec[(rec.editing_site == site) & (rec.tissue == tis)].itertuples():
        oc = r.outcome
        od = outc[oc]
        mm = ape.merge(od, left_on="variant_id", right_on="rsid")
        ci_min = mm.pval_nominal.min(); ci_lead = mm[mm.pval_nominal == ci_min].variant_id.tolist()
        zo = (mm.beta / mm.se).abs(); out_lead = mm.loc[zo == zo.max(), "variant_id"].tolist()
        mb = ape.merge(outc["BUN"], left_on="variant_id", right_on="rsid")
        zb = (mb.beta / mb.se).abs(); bun_lead = mb.loc[zb == zb.max(), "variant_id"].tolist()
        me = ape.merge(outc["eGFR"], left_on="variant_id", right_on="rsid")
        ze = (me.beta / me.se).abs(); egfr_lead = me.loc[ze == ze.max(), "variant_id"].tolist()
        lead = dict(record_key=r.record_key, gene=gene, editing_site=site, tissue=tis, outcome=oc,
                    official_lead_variant=off_lead["variant"], official_lead_rsid=off_lead["rsid"],
                    official_lead_p=off_lead["p"], official_lead_in_allpairs=("yes" if off_in_ap else "no"),
                    official_lead_allpairs_p=off_ap_p,
                    allpairs_allcis_lead=";".join(ap_lead.variant_id), allpairs_allcis_lead_p=apmin,
                    allpairs_allcis_lead_ties=len(ap_lead),
                    allpairs_coloc_input_lead=";".join(ci_lead), allpairs_coloc_input_lead_p=ci_min,
                    registry_ed_lead_merged=r.ed_lead_merged, registry_ed_lead_cis=r.ed_lead_cis,
                    outcome_lead=";".join(out_lead), outcome_lead_absz=float(zo.max()), registry_out_lead=r.out_lead,
                    egfr_lead=";".join(egfr_lead), egfr_lead_absz=float(ze.max()), egfr_merge_n=len(me),
                    bun_lead=";".join(bun_lead), bun_lead_absz=float(zb.max()), bun_merge_n=len(mb),
                    registry_edqtl_lead_gtex=r.edqtl_lead_gtex)
        lead["official_lead_eq_allpairs_allcis_lead"] = off_lead["rsid"] in ap_lead.variant_id.tolist()
        lead["official_lead_eq_coloc_input_lead"] = off_lead["rsid"] in ci_lead
        lead["coloc_input_lead_reproduces_registry"] = r.ed_lead_merged in ci_lead
        lead["outcome_lead_reproduces_registry"] = r.out_lead in out_lead
        lead_out.append(lead)
        c_med = float(np.median(sh.z_ratio)) if n_sh else np.nan
        c_ls = float((sh.z_ap * sh.z_off).sum() / (sh.z_off ** 2).sum()) if n_sh else np.nan
        dd = {k: dist(sh[k]) for k in ("slope_ratio", "se_ratio", "p_ratio", "log10p_ratio", "z_ratio", "abs_dmaf")}
        row = dict(record_key=r.record_key, gene=gene, unit=f"{site}|{tis}", allpairs_rows=len(ap),
                   allpairs_identity=";".join(f"{k}:{v}" for k, v in ident_counts.items()),
                   official_num_var=int(ed.num_var), official_true_df=float(ed.true_df),
                   official_signif_rows=len(sg), shared_signif_variants=n_sh,
                   official_signif_absent_from_allpairs=int(J.p_ap.isna().sum()),
                   join_status_counts=";".join(f"{k}:{v}" for k, v in J.join_status.value_counts().items()),
                   impliedN_allpairs=fmt(dist(ap.impliedN), 5), impliedN_official_signif=fmt(dist(sg.impliedN), 5),
                   impliedN_official_lead=float(ed.ma_count) / (2 * float(ed.maf)),
                   z_pearson=pr, z_spearman=srho, slope_sign_agree=sign_agree, slope_sign_disagree=n_sh - sign_agree,
                   slope_ratio_ap_over_off=fmt(dd["slope_ratio"]), se_ratio_ap_over_off=fmt(dd["se_ratio"]),
                   p_ratio_ap_over_off=fmt(dd["p_ratio"]), log10p_ratio_ap_over_off=fmt(dd["log10p_ratio"]),
                   z_ratio_ap_over_off=fmt(dd["z_ratio"]), abs_maf_diff=fmt(dd["abs_dmaf"]),
                   calib_c_median=c_med, calib_c_ls=c_ls)
        row.update({k: v for k, v in lead.items() if k not in row})
        rows_out.append(row)
    calib_out.append(dict(editing_site=site, tissue=tis, gene=gene, n_shared=n_sh,
                          c_median=float(np.median(sh.z_ratio)) if n_sh else np.nan,
                          c_ls=float((sh.z_ap * sh.z_off).sum() / (sh.z_off ** 2).sum()) if n_sh else np.nan,
                          slope_ratio_median=float(np.median(sh.slope_ratio)) if n_sh else np.nan,
                          se_ratio_median=float(np.median(sh.se_ratio)) if n_sh else np.nan))

V = pd.concat(var_out, ignore_index=True)
V.to_csv(os.path.join(P24, "source_bridge_variants.tsv"), sep="\t", index=False)
L = pd.DataFrame(lead_out)
L.to_csv(os.path.join(P24, "source_bridge_leads.tsv"), sep="\t", index=False)
pd.DataFrame(calib_out).to_csv(os.path.join(P24, "calib_factors.tsv"), sep="\t", index=False)

# ---------------- LD among leads (1000G EUR, GRCh37 panel) ----------------
ld_rows = []
for r in L.itertuples():
    chrom = r.editing_site.split("_")[0].replace("chr", "")
    roles = {"official_lead": r.official_lead_rsid, "allpairs_allcis_lead": r.allpairs_allcis_lead.split(";")[0],
             "allpairs_coloc_input_lead": r.allpairs_coloc_input_lead.split(";")[0],
             "outcome_lead": r.outcome_lead.split(";")[0], "eGFR_lead": r.egfr_lead.split(";")[0],
             "BUN_lead": r.bun_lead.split(";")[0]}
    # build + allele check of each lead against the panel via the GTEx lookup's b37 ID
    chk = {}
    for role, rs in roles.items():
        g = lk[lk.rs_id_dbSNP151_GRCh38p7 == rs]
        b = bim[bim.rsid == rs]
        if len(b) == 0:
            chk[rs] = "not in 1000G EUR panel"; continue
        if len(g) != 1:
            chk[rs] = f"lookup rows={len(g)} (cannot build-check)"; continue
        b37 = g.variant_id_b37.iloc[0].split("_")
        ok_pos = int(b37[1]) == int(b.pos.iloc[0])
        al = {g.ref.iloc[0].upper(), g.alt.iloc[0].upper()}
        ok_al = al == {b.A1.iloc[0].upper(), b.A2.iloc[0].upper()}
        chk[rs] = ("ok (GRCh37 position and alleles match panel)" if ok_pos and ok_al else
                   f"MISMATCH pos_ok={ok_pos} alleles_ok={ok_al}")
    snps = sorted({rs for rs in roles.values() if chk.get(rs, "").startswith("ok")})
    tag = r.record_key.replace("|", "_")
    sl = os.path.join(LDD, f"{tag}_leads.txt")
    open(sl, "w").write("\n".join(snps) + "\n")
    R = None
    if len(snps) >= 2:
        outp = os.path.join(LDD, f"{tag}_leads")
        subprocess.run([PLINK, "--bfile", f"{REF}/1000G.EUR.QC.{chrom}", "--extract", sl, "--r", "square",
                        "--write-snplist", "--out", outp], check=True, capture_output=True)
        order = open(outp + ".snplist").read().split()
        R = pd.DataFrame(np.loadtxt(outp + ".ld", ndmin=2), index=order, columns=order)
    rl = list(roles.items())
    for i in range(len(rl)):
        for j in range(i + 1, len(rl)):
            (ra, sa), (rb, sb) = rl[i], rl[j]
            if sa == sb:
                r_, st = 1.0, "same variant"
            elif R is not None and sa in R.index and sb in R.index:
                r_, st = float(R.loc[sa, sb]), "computed (signed r relative to panel A1 alleles)"
            else:
                r_, st = np.nan, f"not computable ({chk.get(sa, '?')} / {chk.get(sb, '?')})"
            ld_rows.append(dict(record_key=r.record_key, role_a=ra, snp_a=sa, role_b=rb, snp_b=sb, r=r_,
                                r2=(r_ ** 2 if r_ == r_ else np.nan), status=st,
                                check_a=chk.get(sa, ""), check_b=chk.get(sb, "")))
LD = pd.DataFrame(ld_rows)
LD.to_csv(os.path.join(P24, "source_bridge_lead_ld.tsv"), sep="\t", index=False)

S = pd.DataFrame(rows_out)
assert S.record_key.is_unique and len(S) == len(rec)
S.to_csv(os.path.join(P24, "source_bridge.tsv"), sep="\t", index=False)
say(f"WROTE source_bridge.tsv ({len(S)} records), source_bridge_variants.tsv ({len(V)}), leads, lead LD ({len(LD)}), calib")
