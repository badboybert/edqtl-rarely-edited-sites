#!/usr/bin/env python
"""
46_calib883_01_estimate_c.py  (Phase 2b, S1B step 1)  -- run as:  python -I scripts/46_calib883_01_estimate_c.py

Per-site SE calibration factor c for every (editing_site, tissue) unit behind the 883 registry coloc records.
  c = median over SHARED official significant variant-site pairs of |z_allpairs| / |z_official|,  z = slope/slope_se.
  (P2.4 used the signed ratio; coloc uses z^2 so the sign is irrelevant, and a signed median would give a negative
  c_min if a pair's slope were sign-flipped. Both medians are reported; they must agree at the 5 core records.)

JOIN (exact record, one-to-one, asserted):
  allpairs rows (full file, verbatim; step 00) <-> official signif pairs (data/edqtl/extracted/<T>.signif_variant_site_pairs.txt.gz)
  on  editing_site + tss_distance + maf + ma_count   (all four must be equal; maf/ma_count compared as numbers parsed
  from the files' own strings). A key that occurs more than once on EITHER side (multi-allelic / tie ambiguity) is
  EXCLUDED, not resolved by 'closest MAF'. Rows whose tss_distance exists in allpairs but whose maf/ma_count differ are
  counted separately (different variant at the same position, or a different MAF), never forced.
  Variants are NOT matched by rsID: the public allpairs file carries rsIDs, the official file carries
  chr_pos_ref_alt IDs; position (tss_distance) + MAF + minor-allele count is the shared identity.
Three-state calib_status: calibrated / not calibratable (no official significant pair for the site) /
  not calibratable (official pairs exist, none joined one-to-one).

Outputs (results/phase2/p46_calib883/): c_factors_site_tissue.tsv (one row per site x tissue, 799 expected),
  c_join_pairs.tsv (one row per shared pair), c_join_audit.json
Log: logs/phase2b_S1B_c.log
"""
import gzip, io, json, os, sys, time
import numpy as np
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
OUT = os.path.join(ROOT, "results", "phase2", "p46_calib883")
APD = os.path.join(OUT, "allpairs_rows")
EDX = os.path.join(ROOT, "data", "edqtl", "extracted")
LOG = open(os.path.join(ROOT, "logs", "phase2b_S1B_c.log"), "a", buffering=1)


def say(*a):
    m = f"[{time.strftime('%H:%M:%S')}] " + " ".join(str(x) for x in a)
    print(m, flush=True)
    LOG.write(m + "\n")


reg = pd.read_csv(os.path.join(ROOT, "registry", "coloc_records.tsv"), sep="\t", dtype=str)
assert len(reg) == 883 and reg.record_key.is_unique
units = reg[["editing_site", "tissue"]].drop_duplicates()
assert len(units) == 799
tissues = sorted(units.tissue.unique())

KEY = ["gene_id", "tss_distance", "maf", "ma_count"]


def classify(ap, osg):
    """Join classification of every official row to the allpairs rows; returns (classified official rows, shared pairs)."""
    ap_cnt = ap.groupby(KEY).size().rename("n_ap")
    of_cnt = osg.groupby(KEY).size().rename("n_off")
    # classification of every official row
    osg = osg.merge(ap_cnt.reset_index(), on=KEY, how="left").merge(of_cnt.reset_index(), on=KEY, how="left")
    osg["n_ap"] = osg.n_ap.fillna(0).astype(int)
    ap_pos = ap.groupby(["gene_id", "tss_distance"]).size().rename("n_ap_pos").reset_index()
    osg = osg.merge(ap_pos, on=["gene_id", "tss_distance"], how="left")
    osg["n_ap_pos"] = osg.n_ap_pos.fillna(0).astype(int)
    osg["join_class"] = np.select(
        [(osg.n_ap == 1) & (osg.n_off == 1),
         (osg.n_ap >= 1) & ((osg.n_ap > 1) | (osg.n_off > 1)),
         (osg.n_ap == 0) & (osg.n_ap_pos >= 1),
         (osg.n_ap == 0) & (osg.n_ap_pos == 0)],
        ["shared (one-to-one on site+tss+maf+ma_count)", "excluded: multi-allelic / tie ambiguity",
         "position present in allpairs, maf/ma_count differ (not joined)", "absent from allpairs (no row at this tss_distance)"],
        default="UNCLASSIFIED")
    assert (osg.join_class != "UNCLASSIFIED").all()
    sh = osg[osg.join_class.str.startswith("shared")].merge(ap, on=KEY, how="inner", suffixes=("_off", "_ap"))
    # ONE-TO-ONE assertions after the join
    assert len(sh) == (osg.join_class.str.startswith("shared")).sum(), "join changed the number of shared pairs"
    assert not sh.duplicated(["gene_id", "tss_distance", "maf", "ma_count"]).any()
    assert not sh.duplicated(["gene_id", "variant_id_ap"]).any(), "an allpairs row used twice"
    assert not sh.duplicated(["gene_id", "variant_id_off"]).any(), "an official row used twice"
    return osg, sh


factors, pairs_out = [], []
audit = {}
for T in tissues:
    assert os.path.exists(os.path.join(APD, f"{T}.done.json")), f"scan not finished for {T}"
    want = set(units[units.tissue == T].editing_site)
    ap = pd.read_csv(os.path.join(APD, f"{T}.tsv"), sep="\t", dtype=str)
    for c in ("tss_distance", "ma_samples", "ma_count"):
        ap[c] = ap[c].astype(int)
    for c in ("maf", "pval_nominal", "slope", "slope_se"):
        ap[c] = pd.to_numeric(ap[c], errors="coerce")
    assert set(ap.gene_id) == want
    # official signif pairs, restricted to wanted sites
    with gzip.open(os.path.join(EDX, f"{T}.signif_variant_site_pairs.txt.gz"), "rt") as f:
        osg = pd.read_csv(f, sep="\t", dtype=str)
    assert list(osg.columns[:9]) == ["variant_id", "gene_id", "tss_distance", "ma_samples", "ma_count", "maf", "pval_nominal", "slope", "slope_se"]
    n_off_all = len(osg)
    osg = osg[osg.gene_id.isin(want)].copy()
    for c in ("tss_distance", "ma_samples", "ma_count"):
        osg[c] = osg[c].astype(int)
    for c in ("maf", "pval_nominal", "slope", "slope_se"):
        osg[c] = pd.to_numeric(osg[c], errors="coerce")
    # convention check on every official row: variant position - site position == tss_distance (GRCh38 both)
    vpos = osg.variant_id.str.split("_").str[1].astype(int)
    spos = osg.gene_id.str.split("_").str[1].astype(int)
    assert (vpos - spos == osg.tss_distance).all(), "official tss_distance convention violated"
    # same convention on allpairs: not testable for variant_id=rsID, but tss_distance is the shared coordinate
    say(f"{T}: allpairs rows {len(ap)} ({len(want)} sites); official signif rows (all sites) {n_off_all}, at wanted sites {len(osg)}")

    if T == "Pancreas":
        SELF = (ap.copy(), osg.copy())      # pre-join copies for the mutation self-test below
    osg, sh = classify(ap, osg)
    sh["z_off"] = sh.slope_off / sh.slope_se_off
    sh["z_ap"] = sh.slope_ap / sh.slope_se_ap
    ok = np.isfinite(sh.z_off) & np.isfinite(sh.z_ap) & (sh.slope_se_off > 0) & (sh.slope_se_ap > 0) & (sh.z_off != 0)
    sh["z_valid"] = ok
    sh["ratio_abs"] = np.where(ok, sh.z_ap.abs() / sh.z_off.abs(), np.nan)
    sh["ratio_signed"] = np.where(ok, sh.z_ap / sh.z_off, np.nan)
    sh["sign_agree"] = np.sign(sh.slope_ap) == np.sign(sh.slope_off)
    sh["tissue"] = T
    sh["editing_site"] = sh.gene_id
    pairs_out.append(sh[["editing_site", "tissue", "variant_id_off", "variant_id_ap", "tss_distance", "maf", "ma_count",
                         "ma_samples_off", "ma_samples_ap", "slope_off", "slope_se_off", "slope_ap", "slope_se_ap", "z_off", "z_ap",
                         "ratio_abs", "ratio_signed", "sign_agree", "z_valid"]])
    audit[T] = dict(allpairs_rows=len(ap), official_signif_rows_at_wanted_sites=len(osg),
                    **{k: int(v) for k, v in osg.join_class.value_counts().items()})
    for site in sorted(want):
        o = osg[osg.gene_id == site]
        s = sh[(sh.gene_id == site) & sh.z_valid]
        n_sh = len(s)
        if len(o) == 0:
            st = "not calibratable (no official significant pair for this site)"
        elif n_sh == 0:
            st = "not calibratable (official pairs present, none joined one-to-one with a valid z)"
        else:
            st = "calibrated"
        r = s.ratio_abs.values
        factors.append(dict(
            editing_site=site, tissue=T, n_allpairs_rows=int((ap.gene_id == site).sum()), n_official_signif=len(o),
            n_shared=n_sh,
            n_excluded_ambiguous=int(o.join_class.str.startswith("excluded").sum()),
            n_position_present_maf_differs=int(o.join_class.str.startswith("position present").sum()),
            n_absent_from_allpairs=int(o.join_class.str.startswith("absent").sum()),
            n_sign_disagree=int((~s.sign_agree).sum()),
            c=float(np.median(r)) if n_sh else np.nan,
            c_signed_median=float(np.median(s.ratio_signed.values)) if n_sh else np.nan,
            c_min=float(r.min()) if n_sh else np.nan, c_max=float(r.max()) if n_sh else np.nan,
            abs_z_off_min=float(s.z_off.abs().min()) if n_sh else np.nan, abs_z_off_max=float(s.z_off.abs().max()) if n_sh else np.nan,
            calib_status=st))
    say(f"  {T}: " + json.dumps(audit[T]))

F = pd.DataFrame(factors)
assert len(F) == 799 and not F.duplicated(["editing_site", "tissue"]).any()
P = pd.concat(pairs_out, ignore_index=True)
assert not P.duplicated(["editing_site", "tissue", "variant_id_off"]).any()
F.to_csv(os.path.join(OUT, "c_factors_site_tissue.tsv"), sep="\t", index=False, float_format="%.12g")
P.to_csv(os.path.join(OUT, "c_join_pairs.tsv"), sep="\t", index=False, float_format="%.12g")
json.dump(audit, open(os.path.join(OUT, "c_join_audit.json"), "w"), indent=1)

# ---- positive control: the 4 core sites (5 records) must reproduce P2.4's calib_factors.tsv
p24 = pd.read_csv(os.path.join(ROOT, "results", "phase2", "p24_bridges", "calib_factors.tsv"), sep="\t")
m = p24.merge(F, on=["editing_site", "tissue"], suffixes=("_p24", "_p46"))
assert len(m) == len(p24) == 4
m["d_c"] = (m.c_median_zratio - m.c).abs()
m["d_cmin"] = (m.zratio_min - m.c_min).abs()
m["d_cmax"] = (m.zratio_max - m.c_max).abs()
say("CORE POSITIVE CONTROL vs P2.4 calib_factors.tsv:\n" + m[["gene", "n_shared_signif", "n_shared", "c_median_zratio", "c", "c_signed_median", "d_c", "d_cmin", "d_cmax"]].to_string(index=False))
m[["editing_site", "tissue", "gene", "n_shared_signif", "n_shared", "c_median_zratio", "c", "c_signed_median", "zratio_min", "c_min",
   "zratio_max", "c_max", "d_c", "d_cmin", "d_cmax"]].to_csv(os.path.join(OUT, "core_c_vs_p24.tsv"), sep="\t", index=False, float_format="%.12g")
assert (m.n_shared_signif == m.n_shared).all(), "n_shared differs from P2.4 at a core site"
assert max(m.d_c.max(), m.d_cmin.max(), m.d_cmax.max()) < 1e-9, "c/c_min/c_max differ from P2.4 at a core site"
# ---- MUTATION SELF-TEST of classify() on Pancreas: each mutation must trip the join it names ----
ap0, of0 = SELF
base = int(classify(ap0, of0.copy())[0].join_class.str.startswith("shared").sum())
assert base > 100, base
muts = {}
m1 = of0.copy(); m1["tss_distance"] = m1.tss_distance + 1; muts["official tss_distance +1"] = (ap0, m1, "shared_drops")
m2 = of0.copy(); m2["maf"] = m2.maf * 1.001; muts["official maf x1.001"] = (ap0, m2, "shared_zero")
m3 = of0.copy(); m3["ma_count"] = m3.ma_count + 1; muts["official ma_count +1"] = (ap0, m3, "shared_zero")
m4 = pd.concat([of0, of0], ignore_index=True); muts["official rows duplicated"] = (ap0, m4, "all_ambiguous")
m5 = pd.concat([ap0, ap0], ignore_index=True); muts["allpairs rows duplicated"] = (m5, of0.copy(), "all_ambiguous")
selftest = {"baseline_shared_pancreas": base}
for nm, (a_, o_, expect) in muts.items():
    # target exists: the mutated frame differs from the original
    assert not (a_.equals(ap0) and o_.equals(of0)), nm
    o2 = classify(a_, o_)[0]
    nsh = int(o2.join_class.str.startswith("shared").sum()); namb = int(o2.join_class.str.startswith("excluded").sum())
    if expect == "shared_drops":
        ok_ = nsh <= 0.05 * base
    elif expect == "shared_zero":
        ok_ = nsh == 0
    else:
        ok_ = nsh == 0 and namb >= 0.9 * base
    selftest[nm] = dict(shared=nsh, excluded_ambiguous=namb, expected=expect, tripped=bool(ok_))
    say(f"SELF-TEST [{nm}]: shared {base} -> {nsh}, excluded-ambiguous {namb}; expected {expect}: {'TRIPPED' if ok_ else 'NOT TRIPPED'}")
    assert ok_, f"mutation '{nm}' did not trip the join"
json.dump(selftest, open(os.path.join(OUT, "c_join_selftest.json"), "w"), indent=1)
say(f"WROTE c_factors_site_tissue.tsv ({len(F)} units), c_join_pairs.tsv ({len(P)} pairs); status counts: {F.calib_status.value_counts().to_dict()}")
