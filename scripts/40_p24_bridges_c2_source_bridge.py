#!/usr/bin/env python
"""
40_p24_bridges_c2_source_bridge.py  (P2.4 part a: SOURCE BRIDGE)  -- supersedes 40_p24_bridges_c_source_bridge.py,
which was killed mid-run by the 2026-10-14 crash and never wrote its outputs. Changes vs c: reads the re-verified
extract_v2/ inputs; multi-allelic identity uses exact membership (split on '|') instead of substring search;
unresolved-identity rows get a diagnostic; MR instrument checked against the .edsite lead; genome-build check of
every non-GTEx input; calibration factors with a prespecified 'systematic disagreement' rule.

Compares, at the 4 kidney-core editing sites, GTEx public nominal.allpairs (coloc input of record) with the
OFFICIAL GTEx v8 edQTL call set (.edsite lead = MR instrument source; .signif_variant_site_pairs).

Variant identity (GRCh38):
  allpairs rows carry an rsID + tss_distance. Implied position = site_pos + tss_distance (convention asserted on
  every official row: variant_pos - site_pos == tss_distance). Identity = GTEx v8 lookup row(s) (MD5-verified vs
  live GCS by a2) with chr, variant_pos == implied position AND rs_id_dbSNP151_GRCh38p7 == allpairs rsID.
Join official signif rows <-> allpairs on (editing_site, tissue, tss_distance) then exact identity; multi-allelic
  rows sharing an rsID -> closest MAF (reported). One-to-one asserted after every join.
Calibration: c = median over shared significant variants of z_allpairs / z_official (primary), c_ls = least squares.
  Original prespecified rule (kept in col systematic_disagreement for the record): |c - 1| > 0.02.
  FIX ROUND 1 (verifier bridge_bun): that trigger fired at all 4 sites and carried little information. Reported label
  now = direction + whether the per-variant z-ratio RANGE excludes 1 (col disagreement_label); c gets a variant-level
  percentile bootstrap interval (B=2000, seed 1; ANTI-CONSERVATIVE because the variants are in LD) and the observed
  ratio range [min, max], which is what the calibration sensitivity in script d now sweeps. Whether the disagreement
  is MATERIAL is decided in script d from the resulting coloc change, not here.
  FIX ROUND 1: the 'MR instrument' columns are renamed coloc_site_instrument_* (= the per-(site, tissue) best
  instrument at the COLOC site, results/edqtl_instruments_best_per_site.tsv); the registry's gene-level MR
  representative (mr_rep_site/mr_rep_rsid) is carried alongside and bridged separately by 40_p24_bridges_k.
Outputs (results/phase2/p24_bridges/): source_bridge.tsv (1 row per registry record), source_bridge_variants.tsv,
  source_bridge_lead_ld.tsv, calib_factors.tsv, build_check.tsv, identity/allpairs_identity_<gene>_<tissue>.tsv
Run: python -I scripts/40_p24_bridges_c2_source_bridge.py      Log: logs/phase2_p24_bridges_c2.log
"""
import os, subprocess, time
import numpy as np, pandas as pd
from scipy.stats import pearsonr, spearmanr

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
P24 = os.path.join(ROOT, "results", "phase2", "p24_bridges")
EX = os.path.join(P24, "extract_v2")
IDD = os.path.join(P24, "identity"); os.makedirs(IDD, exist_ok=True)
LDD = os.path.join(P24, "ld_v2"); os.makedirs(LDD, exist_ok=True)
SB = os.path.join(ROOT, "results", "stageB")
PLINK = (__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/paper 6/analysis/tools/plink19/plink.exe")
REF = (__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/lhcmr_eas_refs/1000G_EUR_Phase3_plink")
SITES = {"chr1_15490612": "CELA2B", "chr16_30068553": "ALDOA", "chr16_3678761": "DNASE1", "chr7_66740097": "RABGEF1"}
SYSTEMATIC_TOL = 0.02
LOG = open(os.path.join(ROOT, "logs", "phase2_p24_bridges_c2.log"), "a", buffering=1)


def say(*a):
    m = f"[{time.strftime('%H:%M:%S')}] " + " ".join(str(x) for x in a)
    print(m, flush=True); LOG.write(m + "\n")


def dist(x):
    x = np.asarray(pd.Series(x, dtype=float).dropna(), float)
    if len(x) == 0:
        return dict(n=0, min=np.nan, median=np.nan, max=np.nan)
    return dict(n=len(x), min=float(np.min(x)), median=float(np.median(x)), max=float(np.max(x)))


def fmt(d, nd=4):
    return "n=0" if d["n"] == 0 else f"n={d['n']}; min={d['min']:.{nd}g}; median={d['median']:.{nd}g}; max={d['max']:.{nd}g}"


# ---------------- registry records (exact keys) ----------------
reg = pd.read_csv(os.path.join(ROOT, "registry", "coloc_records.tsv"), sep="\t", dtype=str)
rec = reg[reg.editing_site.isin(SITES)].copy()
assert rec.record_key.is_unique
assert (rec.record_key == rec.editing_site + "|" + rec.tissue + "|" + rec.outcome).all()
say(f"registry records for the 4 core sites: {len(rec)} -> {list(rec.record_key)}")

# ---------------- lookup windows ----------------
lk = pd.read_csv(os.path.join(EX, "gtex_lookup_windows.tsv"), sep="\t", dtype=str)
lk["variant_pos"] = lk.variant_pos.astype(int)
say(f"lookup rows in windows: {len(lk)}")
lk_pos = {k: g for k, g in lk.groupby(["chr", "variant_pos"])}
lk_rs = {k: g for k, g in lk[lk.rs_id_dbSNP151_GRCh38p7.str.startswith("rs")].groupby("rs_id_dbSNP151_GRCh38p7")}

# ---------------- official call set ----------------
oe = pd.read_csv(os.path.join(EX, "official_edsite_core.tsv"), sep="\t", dtype=str)
osg = pd.read_csv(os.path.join(EX, "official_signif_core.tsv"), sep="\t", dtype=str)
for d in (oe, osg):
    for c in ("tss_distance",):
        d[c] = d[c].astype(int)
    for c in ("maf", "pval_nominal", "slope", "slope_se"):
        d[c] = d[c].astype(float)
for d in (oe, osg):  # NB the .edsite header says ma_count (README calls it minor_allele_count)
    d["ma_count"] = d.ma_count.astype(int)
for d, nm in ((oe, "edsite"), (osg, "signif")):
    vpos = d.variant_id.str.split("_").str[1].astype(int)
    spos = d.gene_id.str.split("_").str[1].astype(int)
    bad = int((vpos - spos != d.tss_distance).sum())
    say(f"tss convention check ({nm}): {len(d)} rows, violations={bad}")
    assert bad == 0

# ---------------- MR instruments ----------------
ins = pd.read_csv(os.path.join(ROOT, "results", "edqtl_instruments_best_per_site.tsv"), sep="\t", dtype=str)
ins = ins[ins.editing_site.isin(SITES)]

# ---------------- outcomes (35-style filters) ----------------
def f35(d):
    d = d[d.rsid.astype(str).str.startswith("rs") & d.beta.notna() & d.se.notna() & (d.se > 0) & (d.eaf > 0) & (d.eaf < 1)]
    return d.drop_duplicates("rsid")


outc = {o: f35(pd.read_csv(os.path.join(SB, f"outcome_{o}.tsv"), sep="\t")) for o in ("eGFR", "AF")}
bun_raw = pd.read_csv(os.path.join(EX, "gwas_BUN_region.tsv"), sep="\t")
bun = bun_raw.rename(columns={"RSID": "rsid", "Effect": "beta", "StdErr": "se", "Freq1": "eaf"})
outc["BUN"] = f35(bun)[["rsid", "beta", "se", "eaf"]]
egfr_raw = pd.read_csv(os.path.join(EX, "gwas_eGFR_region.tsv"), sep="\t")
bim = pd.read_csv(os.path.join(EX, "bim_region.tsv"), sep="\t", dtype={"chr": str})

# ---------------- genome-build check of non-GTEx inputs ----------------
b = lk[lk.rs_id_dbSNP151_GRCh38p7.str.startswith("rs")].copy()
b37 = b.variant_id_b37.str.split("_")
b["chr37"] = b37.str[0].str.replace("chr", ""); b["pos37"] = pd.to_numeric(b37.str[1], errors="coerce")
b["chr38"] = b.chr.str.replace("chr", ""); b["pos38"] = b.variant_pos
bb = b.drop_duplicates(["rs_id_dbSNP151_GRCh38p7", "chr37", "pos37", "chr38", "pos38"])
bb = bb[~bb.rs_id_dbSNP151_GRCh38p7.duplicated(keep=False)].set_index("rs_id_dbSNP151_GRCh38p7")
bc_rows = []
for nm, d, rc, cc, pc, a1, a2 in (("CKDGen eGFR GCST008059 (Pos_b37 column)", egfr_raw, "RSID", "Chr", "Pos_b37", "Allele1", "Allele2"),
                                  ("Wuttke 2019 BUN EA (Pos_b37 column)", bun_raw, "RSID", "Chr", "Pos_b37", "Allele1", "Allele2"),
                                  ("1000G EUR Phase3 plink .bim", bim, "rsid", "chr", "pos", "A1", "A2")):
    x = d[d[rc].astype(str).isin(bb.index)].drop_duplicates(rc)
    j = bb.loc[x[rc].astype(str)]
    c_ = x[cc].astype(str).values; p_ = x[pc].astype(int).values
    m37 = (c_ == j.chr37.values) & (p_ == j.pos37.values)
    m38 = (c_ == j.chr38.values) & (p_ == j.pos38.values)
    al_f = [frozenset((str(u).upper(), str(v).upper())) for u, v in zip(x[a1], x[a2])]
    al_l = [frozenset((u.upper(), v.upper())) for u, v in zip(j.ref, j.alt)]
    alm = int(sum(u == v for u, v in zip(al_f, al_l)))
    bc_rows.append(dict(file=nm, rsids_compared=len(x), pos_equals_GRCh37=int(m37.sum()), pos_equals_GRCh38=int(m38.sum()),
                        equals_both=int((m37 & m38).sum()), neither=int((~m37 & ~m38).sum()),
                        allele_set_matches_lookup=alm,
                        verdict=("GRCh37" if m37.sum() > 0.95 * len(x) and m38.sum() < 0.05 * len(x) else "CHECK")))
BC = pd.DataFrame(bc_rows)
BC.to_csv(os.path.join(P24, "build_check.tsv"), sep="\t", index=False)
say("build check:\n" + BC.to_string(index=False))
assert (BC.verdict == "GRCh37").all(), "a non-GTEx input is not GRCh37 - stop"

# ---------------- per site x tissue ----------------
rows_out, var_out, calib_out, lead_rows = [], [], [], []
units = rec[["editing_site", "tissue"]].drop_duplicates().values.tolist()
for site, tis in units:
    gene = SITES[site]
    chrom, spos = site.split("_"); spos = int(spos)
    ap = pd.read_csv(os.path.join(EX, f"allpairs_core_{tis}.tsv"), sep="\t", dtype={"variant_id": str})
    ap = ap[ap.gene_id == site].reset_index(drop=True)
    ap["pos38"] = spos + ap.tss_distance
    vid, ires, diag = [], [], []
    for r in ap.itertuples():
        g = lk_pos.get((chrom, r.pos38))
        if r.variant_id.startswith("rs"):
            m = g[g.rs_id_dbSNP151_GRCh38p7 == r.variant_id] if g is not None else pd.DataFrame()
            if len(m) == 1:
                v, st, dg = m.variant_id.iloc[0], "resolved (rsID at implied position, unique)", ""
            elif len(m) > 1:
                v, st, dg = "|".join(m.variant_id), "multi-allelic (same rsID, >1 alt at position)", ""
            else:
                v, st = None, "unresolved (rsID not at implied position in GTEx lookup)"
                at = "none" if g is None else ",".join(f"{a}:{rr}" for a, rr in zip(g.variant_id, g.rs_id_dbSNP151_GRCh38p7))
                rp = lk_rs.get(r.variant_id)
                rpos = "rsID not in lookup windows" if rp is None else ",".join(rp.variant_id)
                dg = f"lookup rows at implied pos: {at}; lookup rows for rsID: {rpos}"
        elif r.variant_id.endswith("_b38"):
            okp = int(r.variant_id.split("_")[1]) == r.pos38
            v, st, dg = r.variant_id, ("direct b38 ID (position consistent)" if okp else "direct b38 ID (POSITION INCONSISTENT)"), ""
        else:
            v, st, dg = None, "unrecognized ID", ""
        vid.append(v); ires.append(st); diag.append(dg)
    ap["variant_b38"] = vid; ap["identity_status"] = ires; ap["identity_diag"] = diag
    ap["impliedN"] = ap.ma_count / (2 * ap.maf)
    ap.to_csv(os.path.join(IDD, f"allpairs_identity_{gene}_{tis}.tsv"), sep="\t", index=False)
    ident_counts = ap.identity_status.value_counts().to_dict()
    say(f"{gene} {tis}: allpairs rows={len(ap)} identity={ident_counts}")
    ap_sets = ap.variant_b38.fillna("").str.split("|")

    def contains(idx, v):
        return v in ap_sets.loc[idx]

    ed = oe[(oe.gene_id == site) & (oe.tissue == tis)]
    assert len(ed) == 1, (site, tis, len(ed))
    ed = ed.iloc[0]
    sg = osg[(osg.gene_id == site) & (osg.tissue == tis)].copy().reset_index(drop=True)
    sg["impliedN"] = sg.ma_count / (2 * sg.maf)
    # official lead must be one of the signif rows (or at least joinable): add it if absent
    lead_in_sg = bool((sg.variant_id == ed.variant_id).any())
    pairs = []
    for i, o in sg.iterrows():
        cand = ap[ap.tss_distance == o.tss_distance]
        if len(cand) == 0:
            pairs.append((i, None, "official variant absent from allpairs (no row at this tss_distance)")); continue
        hit = [j for j in cand.index if contains(j, o.variant_id)]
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
    assert len(js) == len(set(js)), "join not one-to-one (allpairs row used twice)"
    assert len(pairs) == len(sg)
    say(f"  join: official signif rows={len(sg)}; matched={len(js)}; ONE-TO-ONE ASSERTED (no allpairs row used twice)")
    J = []
    for i, j, st in pairs:
        o = sg.loc[i]
        d = dict(editing_site=site, tissue=tis, gene=gene, official_variant=o.variant_id, tss_distance=o.tss_distance,
                 is_official_lead=(o.variant_id == ed.variant_id), join_status=st, maf_off=o.maf, p_off=o.pval_nominal,
                 slope_off=o.slope, se_off=o.slope_se, impliedN_off=o.impliedN)
        if j is not None:
            a = ap.loc[j]
            d.update(allpairs_variant_id=a.variant_id, allpairs_identity=a.variant_b38, allpairs_identity_status=a.identity_status,
                     maf_ap=a.maf, p_ap=a.pval_nominal, slope_ap=a.slope, se_ap=a.slope_se, impliedN_ap=a.impliedN)
        J.append(d)
    J = pd.DataFrame(J)
    var_out.append(J)
    sh = J.dropna(subset=["p_ap"]).copy()
    sh["z_off"] = sh.slope_off / sh.se_off
    sh["z_ap"] = sh.slope_ap / sh.se_ap
    sh["slope_ratio"] = sh.slope_ap / sh.slope_off
    sh["se_ratio"] = sh.se_ap / sh.se_off
    sh["p_ratio"] = sh.p_ap / sh.p_off
    sh["z_ratio"] = sh.z_ap / sh.z_off
    sh["abs_dmaf"] = (sh.maf_ap - sh.maf_off).abs()
    sh["impliedN_ratio"] = sh.impliedN_ap / sh.impliedN_off
    n_sh = len(sh)
    pr = pearsonr(sh.z_ap, sh.z_off)[0] if n_sh >= 3 else np.nan
    srho = spearmanr(sh.z_ap, sh.z_off)[0] if n_sh >= 3 else np.nan
    sign_agree = int((np.sign(sh.slope_ap) == np.sign(sh.slope_off)).sum())
    c_med = float(np.median(sh.z_ratio)) if n_sh else np.nan
    c_ls = float((sh.z_ap * sh.z_off).sum() / (sh.z_off ** 2).sum()) if n_sh else np.nan
    systematic = bool(n_sh and abs(c_med - 1) > SYSTEMATIC_TOL)
    zr = sh.z_ratio.values
    rng = np.random.default_rng(1)
    boot = np.array([np.median(rng.choice(zr, size=len(zr), replace=True)) for _ in range(2000)]) if n_sh else np.array([np.nan])
    c_lo, c_hi = (float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5))) if n_sh else (np.nan, np.nan)
    zr_min, zr_max = (float(zr.min()), float(zr.max())) if n_sh else (np.nan, np.nan)
    excl1 = bool(n_sh and (zr_max < 1 or zr_min > 1))
    direction = "allpairs weaker (c<1)" if c_med < 1 else "allpairs stronger (c>1)"
    dlabel = (f"systematic, one direction: all {n_sh} z-ratios {'<1' if zr_max < 1 else '>1'} ({direction}); range {zr_min:.3g}-{zr_max:.3g}"
              if excl1 else f"present, not one-directional: z-ratio range {zr_min:.3g}-{zr_max:.3g} spans 1 (median {c_med:.3g})")
    azo = sh.z_off.abs()
    calib_out.append(dict(editing_site=site, tissue=tis, gene=gene, n_shared_signif=n_sh, c_median_zratio=c_med, c_ls=c_ls,
                          zratio=fmt(dist(sh.z_ratio)), zratio_min=zr_min, zratio_max=zr_max,
                          c_boot95_lo=c_lo, c_boot95_hi=c_hi,
                          c_boot_note="variant-level percentile bootstrap of the median (B=2000, seed 1); anti-conservative: variants are in LD (effectively one block)",
                          ratio_range_excludes_1=excl1, direction=direction, disagreement_label=dlabel,
                          abs_z_official_range=f"{azo.min():.3g}-{azo.max():.3g}" if n_sh else "",
                          systematic_disagreement=systematic,
                          rule=f"original prespecified rule |c_median-1|>{SYSTEMATIC_TOL} (superseded as the reported label by disagreement_label)",
                          estimator="SE_allpairs_rescaled = SE_allpairs * c (all cis variants of the site); slopes unchanged; with coloc's estimated sdY this is exactly z/c"))
    # official lead in allpairs
    m = [j for j in ap.index if ap.loc[j, "tss_distance"] == ed.tss_distance and contains(j, ed.variant_id)]
    off_in_ap = len(m) > 0
    off_ap = ap.loc[m[0]] if off_in_ap else None
    apmin = ap.pval_nominal.min(); ap_lead = ap[ap.pval_nominal == apmin]
    ape = ap[ap.variant_id.str.startswith("rs") & ap.slope_se.notna() & (ap.slope_se > 0) & (ap.maf > 0) & (ap.maf < 1)]
    insr = ins[(ins.editing_site == site) & (ins.tissue == tis)]
    assert len(insr) == 1, (site, tis, len(insr))
    insr = insr.iloc[0]
    ins_eq = (insr.variant_id == ed.variant_id and np.isclose(float(insr.slope), ed.slope) and
              np.isclose(float(insr.slope_se), ed.slope_se) and np.isclose(float(insr.pval_nominal), ed.pval_nominal))
    for r in rec[(rec.editing_site == site) & (rec.tissue == tis)].itertuples():
        oc = r.outcome
        mm = ape.merge(outc[oc], left_on="variant_id", right_on="rsid")
        ci_min = mm.pval_nominal.min(); ci_lead = mm[mm.pval_nominal == ci_min].variant_id.tolist()
        zo = (mm.beta / mm.se).abs(); out_lead = mm.loc[zo == zo.max(), "variant_id"].tolist()
        me = ape.merge(outc["eGFR"], left_on="variant_id", right_on="rsid")
        ze = (me.beta / me.se).abs(); egfr_lead = me.loc[ze == ze.max(), "variant_id"].tolist()
        mb = ape.merge(outc["BUN"], left_on="variant_id", right_on="rsid")
        zb = (mb.beta / mb.se).abs(); bun_lead = mb.loc[zb == zb.max(), "variant_id"].tolist()
        row = dict(record_key=r.record_key, gene=gene, editing_site=site, tissue=tis, outcome=oc,
                   allpairs_rows=len(ap), allpairs_identity=";".join(f"{k}:{v}" for k, v in ident_counts.items()),
                   official_num_var=int(ed.num_var), official_signif_rows=len(sg),
                   official_lead_in_signif_rows=lead_in_sg, shared_signif_variants=n_sh,
                   official_signif_absent_from_allpairs=int(J.p_ap.isna().sum()),
                   join_status_counts=";".join(f"{k}:{v}" for k, v in J.join_status.value_counts().items()),
                   official_lead_variant=ed.variant_id, official_lead_rsid=ed.rs_id_dbSNP151_GRCh38p7,
                   official_lead_p=ed.pval_nominal, official_lead_slope=ed.slope, official_lead_se=ed.slope_se,
                   official_lead_maf=ed.maf, coloc_site_instrument_rsid=insr.rsid, coloc_site_instrument_variant=insr.variant_id,
                   coloc_site_instrument_equals_official_lead=bool(ins_eq),
                   coloc_site_instrument_F=float(insr.F),
                   registry_mr_rep_site=r.mr_rep_site, registry_mr_rep_tissue=r.mr_rep_tissue, registry_mr_rep_rsid=r.mr_rep_rsid,
                   mr_rep_is_coloc_site=(r.mr_rep_site == site and r.mr_rep_tissue == tis),
                   official_lead_in_allpairs=("yes" if off_in_ap else "no"),
                   official_lead_allpairs_p=(off_ap.pval_nominal if off_in_ap else np.nan),
                   official_lead_allpairs_slope=(off_ap.slope if off_in_ap else np.nan),
                   official_lead_allpairs_se=(off_ap.slope_se if off_in_ap else np.nan),
                   official_lead_allpairs_maf=(off_ap.maf if off_in_ap else np.nan),
                   allpairs_allcis_lead=";".join(ap_lead.variant_id), allpairs_allcis_lead_p=apmin,
                   allpairs_allcis_lead_ties=len(ap_lead),
                   official_lead_eq_allpairs_allcis_lead=ed.rs_id_dbSNP151_GRCh38p7 in ap_lead.variant_id.tolist(),
                   coloc_merge_nSNP=len(mm), registry_nSNP=int(r.nSNP), nSNP_reproduces=(len(mm) == int(r.nSNP)),
                   allpairs_coloc_input_lead=";".join(ci_lead), allpairs_coloc_input_lead_p=ci_min,
                   official_lead_eq_coloc_input_lead=ed.rs_id_dbSNP151_GRCh38p7 in ci_lead,
                   registry_ed_lead_cis=r.ed_lead_cis, registry_ed_lead_merged=r.ed_lead_merged,
                   ed_lead_cis_reproduces=r.ed_lead_cis in ap_lead.variant_id.tolist(),
                   ed_lead_merged_reproduces=r.ed_lead_merged in ci_lead,
                   outcome_lead=";".join(out_lead), outcome_lead_absz=float(zo.max()), registry_out_lead=r.out_lead,
                   out_lead_reproduces=r.out_lead in out_lead,
                   egfr_lead=";".join(egfr_lead), egfr_lead_absz=float(ze.max()), egfr_merge_n=len(me),
                   bun_lead=";".join(bun_lead), bun_lead_absz=float(zb.max()), bun_merge_n=len(mb),
                   z_pearson=pr, z_spearman=srho, abs_z_official_range=(f"{sh.z_off.abs().min():.3g}-{sh.z_off.abs().max():.3g}" if n_sh else ""),
                   slope_sign_agree=sign_agree, slope_sign_disagree=n_sh - sign_agree,
                   slope_ratio_ap_over_off=fmt(dist(sh.slope_ratio)), se_ratio_ap_over_off=fmt(dist(sh.se_ratio)),
                   p_ratio_ap_over_off=fmt(dist(sh.p_ratio)), z_ratio_ap_over_off=fmt(dist(sh.z_ratio)),
                   abs_maf_diff=fmt(dist(sh.abs_dmaf)), impliedN_ratio_ap_over_off=fmt(dist(sh.impliedN_ratio)),
                   impliedN_allpairs=fmt(dist(ap.impliedN), 5), impliedN_official_signif=fmt(dist(sg.impliedN), 5),
                   calib_c_median=c_med, calib_c_ls=c_ls, calib_c_boot95=f"{c_lo:.3g}-{c_hi:.3g}",
                   zratio_min=zr_min, zratio_max=zr_max, ratio_range_excludes_1=excl1, disagreement_label=dlabel,
                   systematic_disagreement=systematic)
        rows_out.append(row)
        lead_rows.append(dict(record_key=r.record_key, editing_site=site,
                              roles={"official_lead": ed.rs_id_dbSNP151_GRCh38p7,
                                     "allpairs_allcis_lead": ap_lead.variant_id.iloc[0],
                                     "allpairs_coloc_input_lead": ci_lead[0], "outcome_lead": out_lead[0],
                                     "eGFR_lead": egfr_lead[0], "BUN_lead": bun_lead[0]}))

V = pd.concat(var_out, ignore_index=True)
V.to_csv(os.path.join(P24, "source_bridge_variants.tsv"), sep="\t", index=False)
pd.DataFrame(calib_out).to_csv(os.path.join(P24, "calib_factors.tsv"), sep="\t", index=False)

# ---------------- LD among leads (1000G EUR panel, GRCh37 per build_check) ----------------
ld_rows = []
for L in lead_rows:
    chrom = L["editing_site"].split("_")[0].replace("chr", "")
    roles = L["roles"]; chk = {}
    for role, rs in roles.items():
        g = bb.loc[[rs]] if rs in bb.index else None
        bm = bim[bim.rsid == rs]
        if len(bm) == 0:
            chk[rs] = "not in 1000G EUR panel"; continue
        if len(bm) > 1:
            chk[rs] = f"{len(bm)} panel rows (ambiguous)"; continue
        if g is None:
            chk[rs] = "no unique GTEx lookup row (cannot build/allele-check)"; continue
        okp = int(g.pos37.iloc[0]) == int(bm.pos.iloc[0]) and g.chr37.iloc[0] == str(bm.chr.iloc[0])
        oka = frozenset((g.ref.iloc[0].upper(), g.alt.iloc[0].upper())) == frozenset((bm.A1.iloc[0].upper(), bm.A2.iloc[0].upper()))
        chk[rs] = "ok (GRCh37 position and allele set match panel)" if okp and oka else f"MISMATCH pos_ok={okp} alleles_ok={oka}"
    snps = sorted({rs for rs in roles.values() if chk.get(rs, "").startswith("ok")})
    tag = L["record_key"].replace("|", "_")
    sl = os.path.join(LDD, f"{tag}_leads.txt")
    with open(sl, "w") as f:
        f.write("\n".join(snps) + "\n")
    R = None
    if len(snps) >= 2:
        outp = os.path.join(LDD, f"{tag}_leads")
        subprocess.run([PLINK, "--bfile", f"{REF}/1000G.EUR.QC.{chrom}", "--extract", sl, "--keep-allele-order",
                        "--r", "square", "--write-snplist", "--out", outp], check=True, capture_output=True)
        order = open(outp + ".snplist").read().split()
        assert sorted(order) == snps, (order, snps)
        R = pd.DataFrame(np.loadtxt(outp + ".ld", ndmin=2), index=order, columns=order)
    rl = list(roles.items())
    for i in range(len(rl)):
        for j in range(i + 1, len(rl)):
            (ra, sa), (rb, sb_) = rl[i], rl[j]
            if sa == sb_:
                r_, st = 1.0, "same variant"
            elif R is not None and sa in R.index and sb_ in R.index:
                r_, st = float(R.loc[sa, sb_]), "computed (r signed on panel .bim A1 dosage, --keep-allele-order)"
            else:
                r_, st = np.nan, f"not computable ({chk.get(sa, '?')} / {chk.get(sb_, '?')})"
            ld_rows.append(dict(record_key=L["record_key"], role_a=ra, snp_a=sa, role_b=rb, snp_b=sb_, r=r_,
                                r2=(r_ ** 2 if r_ == r_ else np.nan), status=st, check_a=chk.get(sa, ""), check_b=chk.get(sb_, "")))
LD = pd.DataFrame(ld_rows)
LD.to_csv(os.path.join(P24, "source_bridge_lead_ld.tsv"), sep="\t", index=False)
S = pd.DataFrame(rows_out)
assert S.record_key.is_unique and len(S) == len(rec) and set(S.record_key) == set(rec.record_key)
S.to_csv(os.path.join(P24, "source_bridge.tsv"), sep="\t", index=False)
say(f"WROTE source_bridge.tsv ({len(S)} records), source_bridge_variants.tsv ({len(V)}), lead LD ({len(LD)}), calib, build_check")
