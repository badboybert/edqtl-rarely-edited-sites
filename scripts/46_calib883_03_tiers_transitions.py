#!/usr/bin/env python
"""
46_calib883_03_tiers_transitions.py  (Phase 2b, S1B step 3)  -- run as:  python -X utf8 scripts/46_calib883_03_tiers_transitions.py

Applies the REGISTRY's tier and class rules (copied verbatim from scripts/36_build_registry.py `grade()` and the
`class_1e6` rule; identical to scripts/11_coloc_stageB.R grade) to the calibrated posteriors from step 2, builds the
per-record table, transition matrices, tier-change lists and the claims table.

  tier  : grade(h3, h4, low) with low = (H0+H1+H2) >= 0.80
            Strong      h4 >= 0.80 and h4/max(h3,1e-9) >= 5
            Moderate    h4 >= 0.50 and RCP >= 0.66
            Suggestive  RCP >= 0.50 and h4 >= 0.20
            Distinct    h3 >= 0.80
            LowPower / Ambiguous (by low)
          RCP = h4/(h3+h4)
  class : (p12 = 1e-6 only) RCP >= 0.66 -> shared-leaning; elif H3 >= H4 -> distinct-leaning; else ambiguous
POSITIVE CONTROL (asserted): the c = 1 runs reproduce the registry's tier_1e5, tier_1e6 and class_1e6 for all 883 records.

Outputs (results/phase2/p46_calib883/): calibrated_coloc_883.tsv, transitions.tsv, tier_changed_records.tsv,
  tier_changed_at_extreme_c_only.tsv, sm_leaves_enters.tsv, c_by_tissue.tsv, claims.tsv
Log: logs/phase2b_S1B_tiers.log
"""
import json, os, time
import numpy as np
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
OD = os.path.join(ROOT, "results", "phase2", "p46_calib883")
LOG = open(os.path.join(ROOT, "logs", "phase2b_S1B_tiers.log"), "a", buffering=1)
REL = lambda p: os.path.relpath(p, ROOT).replace("\\", "/")


def say(*a):
    m = f"[{time.strftime('%H:%M:%S')}] " + " ".join(str(x) for x in a)
    print(m, flush=True)
    LOG.write(m + "\n")


def grade(h3, h4, low):  # verbatim rule from scripts/36_build_registry.py (== 11_coloc_stageB.R)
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


def klass(rcp, h3, h4):  # verbatim from 36: class_1e6
    return "shared-leaning" if rcp >= 0.66 else ("distinct-leaning" if h3 >= h4 else "ambiguous")


TIERS = ["Strong", "Moderate", "Suggestive", "Distinct", "Ambiguous", "LowPower"]
CLASSES = ["shared-leaning", "ambiguous", "distinct-leaning"]
NC = "not calibratable"
reg = pd.read_csv(os.path.join(ROOT, "registry", "coloc_records.tsv"), sep="\t")
assert len(reg) == 883 and reg.record_key.is_unique
cf = pd.read_csv(os.path.join(OD, "c_factors_site_tissue.tsv"), sep="\t")
raw = pd.read_csv(os.path.join(OD, "coloc_runs_raw.tsv"), sep="\t")
assert (raw.model_status == "resolved").all() and not raw.duplicated(["record_key", "scenario"]).any()
HC = [f"H{i}_{p}" for p in ("1e5", "1e6") for i in range(5)]

# ---- tier/class for every record x scenario x prior
rows = []
for r in raw.itertuples(index=False):
    d = r._asdict()
    for p in ("1e5", "1e6"):
        h = [d[f"H{i}_{p}"] for i in range(5)]
        rcp, tier = grade(h[3], h[4], (h[0] + h[1] + h[2]) >= 0.80)
        d[f"RCP_{p}"], d[f"tier_{p}"] = rcp, tier
        if p == "1e6":
            d["class_1e6"] = klass(rcp, h[3], h[4])
    rows.append(d)
G = pd.DataFrame(rows)

# ---- POSITIVE CONTROL at the tier/class level
g1 = G[G.scenario == "c1"].set_index("record_key")
rg = reg.set_index("record_key")
assert set(g1.index) == set(rg.index) and len(g1) == 883
mm = {k: int((g1.loc[rg.index, k] != rg[k]).sum()) for k in ("tier_1e5", "tier_1e6", "class_1e6")}
say(f"POSITIVE CONTROL (c=1) tier/class mismatches vs registry: {mm}")
assert all(v == 0 for v in mm.values()), mm
pc = pd.read_csv(os.path.join(OD, "positive_control_c1.tsv"), sep="\t")
say(f"POSITIVE CONTROL max|dH| vs stageB full = {pc.max_abs_dH_vs_stageB_full.max():.3g}; vs registry = {pc.max_abs_dH_vs_registry.max():.3g}")

# ---- assemble the per-record table
out = reg[["record_key", "editing_site", "tissue", "outcome", "gene", "nSNP"]].merge(
    cf[["editing_site", "tissue", "calib_status", "n_official_signif", "n_shared", "n_excluded_ambiguous", "n_sign_disagree",
        "c", "c_signed_median", "c_min", "c_max"]], on=["editing_site", "tissue"], how="left", validate="m:1")
assert len(out) == 883 and out.calib_status.notna().all()
out["low_n_shared_lt5"] = np.where(out.calib_status == "calibrated", out.n_shared < 5, np.nan)
P = reg[["record_key"] + HC + ["tier_1e5", "tier_1e6", "class_1e6"]].rename(
    columns={**{h: h + "_primary" for h in HC}, "tier_1e5": "tier_1e5_primary", "tier_1e6": "tier_1e6_primary", "class_1e6": "class_1e6_primary"})
out = out.merge(P, on="record_key", validate="1:1")
for sc, suf in (("cmed", "cal"), ("cmin", "cmin"), ("cmax", "cmax")):
    g = G[G.scenario == sc].set_index("record_key")
    keep = HC + ["RCP_1e5", "RCP_1e6", "tier_1e5", "tier_1e6", "class_1e6"] if sc == "cmed" else ["H4_1e5", "H4_1e6", "tier_1e5", "tier_1e6", "class_1e6"]
    t = g[keep].add_suffix(f"_{suf}")
    out = out.merge(t, left_on="record_key", right_index=True, how="left")
calib = out.calib_status == "calibrated"
assert out.loc[calib, "tier_1e5_cal"].notna().all() and out.loc[~calib, "tier_1e5_cal"].isna().all()
for c in out.columns:  # three-state: not-calibratable records carry an explicit label in categorical columns
    if c.startswith(("tier_", "class_")) and c.endswith(("_cal", "_cmin", "_cmax")):
        out[c] = out[c].where(calib, NC)
for p in ("1e5", "1e6"):
    out[f"dH4_{p}"] = np.where(calib, out[f"H4_{p}_cal"] - out[f"H4_{p}_primary"], np.nan)
    out[f"tier_change_{p}"] = np.where(~calib, NC, np.where(out[f"tier_{p}_cal"] != out[f"tier_{p}_primary"], "changed", "unchanged"))
    sm_p = out[f"tier_{p}_primary"].isin(["Strong", "Moderate"])
    sm_c = out[f"tier_{p}_cal"].isin(["Strong", "Moderate"])
    out[f"SM_primary_{p}"] = sm_p
    out[f"SM_status_{p}"] = np.where(~calib, np.where(sm_p, "S/M primary; " + NC, "not S/M primary; " + NC),
                              np.where(sm_p & sm_c, "S/M retained", np.where(sm_p & ~sm_c, "S/M LEAVES", np.where(~sm_p & sm_c, "S/M ENTERS", "not S/M (both)"))))
out["class_change_1e6"] = np.where(~calib, NC, np.where(out.class_1e6_cal != out.class_1e6_primary, "changed", "unchanged"))
for p in ("1e5", "1e6"):
    def rng(r, p=p):
        if r.calib_status != "calibrated" or r[f"tier_change_{p}"] != "changed":
            return ""
        t0, tc = r[f"tier_{p}_primary"], r[f"tier_{p}_cal"]
        a, b = r[f"tier_{p}_cmin"], r[f"tier_{p}_cmax"]
        if a == tc and b == tc:
            return "same calibrated tier at c_min, median, c_max"
        if a != t0 and b != t0:
            return "calibrated tier varies with c; all three differ from primary"
        return "calibrated tier varies with c; at least one extreme returns to the primary tier"
    out[f"tier_change_across_c_range_{p}"] = out.apply(rng, axis=1)
    out[f"tier_change_at_extreme_only_{p}"] = np.where(
        calib & (out[f"tier_change_{p}"] == "unchanged") & ((out[f"tier_{p}_cmin"] != out[f"tier_{p}_primary"]) | (out[f"tier_{p}_cmax"] != out[f"tier_{p}_primary"])), True, False)
out = out.sort_values(["tissue", "editing_site", "outcome"], kind="mergesort").reset_index(drop=True)
assert len(out) == 883 and out.record_key.is_unique
calib = out.calib_status == "calibrated"      # recomputed AFTER the sort/reset_index (a stale mask would misalign on index)
assert calib.sum() == out.tier_1e5_cal.ne(NC).sum() == 863
out.to_csv(os.path.join(OD, "calibrated_coloc_883.tsv"), sep="\t", index=False, float_format="%.8g")
say(f"WROTE calibrated_coloc_883.tsv ({len(out)} records, {out.shape[1]} columns)")

# ---- transitions (long format)
tr = []
cal = out[calib]
strata = {"all calibratable": cal, "n_shared >= 5": cal[cal.n_shared >= 5], "n_shared < 5": cal[cal.n_shared < 5]}
for p in ("1e5", "1e6"):
    for sname, sd in strata.items():
        for sc, suf in (("cmed", "cal"), ("cmin", "cmin"), ("cmax", "cmax")):
            ct = pd.crosstab(sd[f"tier_{p}_primary"], sd[f"tier_{p}_{suf}"]).reindex(index=TIERS, columns=TIERS, fill_value=0)
            for a in TIERS:
                for b in TIERS:
                    tr.append(dict(measure="tier", prior=p, scenario=sc, stratum=sname, primary=a, calibrated=b, n_records=int(ct.loc[a, b])))
    for sname, sd in strata.items():
        for sc, suf in (("cmed", "cal"), ("cmin", "cmin"), ("cmax", "cmax")):
            if p != "1e6":
                continue
            ct = pd.crosstab(sd["class_1e6_primary"], sd[f"class_1e6_{suf}"]).reindex(index=CLASSES, columns=CLASSES, fill_value=0)
            for a in CLASSES:
                for b in CLASSES:
                    tr.append(dict(measure="class", prior=p, scenario=sc, stratum=sname, primary=a, calibrated=b, n_records=int(ct.loc[a, b])))
for p in ("1e5", "1e6"):  # records with no calibration, by primary tier (kept visible, not dropped)
    nc = out[~calib]
    for a in TIERS:
        tr.append(dict(measure="tier", prior=p, scenario="cmed", stratum="not calibratable", primary=a, calibrated=NC, n_records=int((nc[f"tier_{p}_primary"] == a).sum())))
TR = pd.DataFrame(tr)
PL = {"1e5": "p12=1e-5", "1e6": "p12=1e-6"}
# invariants: every matrix sums to its stratum size
for (m_, p_, sc_, st_), g in TR[TR.stratum != "not calibratable"].groupby(["measure", "prior", "scenario", "stratum"]):
    assert g.n_records.sum() == len(strata[st_]), (m_, p_, sc_, st_, g.n_records.sum(), len(strata[st_]))
TR.assign(prior=TR.prior.map(PL)).to_csv(os.path.join(OD, "transitions.tsv"), sep="\t", index=False)
say(f"WROTE transitions.tsv ({len(TR)} rows)")

# ---- lists
keepc = ["record_key", "gene", "calib_status", "n_shared", "c", "c_min", "c_max"]
lists = []
for p in ("1e5", "1e6"):
    d = out[out[f"tier_change_{p}"] == "changed"][keepc + [f"H3_{p}_primary", f"H4_{p}_primary", f"tier_{p}_primary", f"H3_{p}_cal", f"H4_{p}_cal",
                                                               f"tier_{p}_cal", f"H4_{p}_cmin", f"tier_{p}_cmin", f"H4_{p}_cmax", f"tier_{p}_cmax",
                                                               f"tier_change_across_c_range_{p}", f"SM_status_{p}"]].copy()
    d.insert(1, "prior", p)
    d.columns = [c.replace(f"_{p}", "") if c not in ("prior",) else c for c in d.columns]
    lists.append(d)
L = pd.concat(lists, ignore_index=True)
L.assign(prior=L.prior.map(PL)).to_csv(os.path.join(OD, "tier_changed_records.tsv"), sep="\t", index=False, float_format="%.6g")
ex = []
for p in ("1e5", "1e6"):
    d = out[out[f"tier_change_at_extreme_only_{p}"]][keepc + [f"tier_{p}_primary", f"tier_{p}_cal", f"tier_{p}_cmin", f"tier_{p}_cmax"]].copy()
    d.insert(1, "prior", p)
    d.columns = [c.replace(f"_{p}", "") if c != "prior" else c for c in d.columns]
    ex.append(d)
pd.concat(ex, ignore_index=True).assign(prior=lambda d: d.prior.map(PL)).to_csv(os.path.join(OD, "tier_changed_at_extreme_c_only.tsv"), sep="\t", index=False)
sm = []
for p in ("1e5", "1e6"):
    d = out[out[f"SM_status_{p}"].isin(["S/M LEAVES", "S/M ENTERS"])][keepc + [f"tier_{p}_primary", f"H4_{p}_primary", f"H3_{p}_primary", f"tier_{p}_cal",
                                                                         f"H4_{p}_cal", f"H3_{p}_cal", f"tier_{p}_cmin", f"tier_{p}_cmax", f"SM_status_{p}"]].copy()
    d.insert(1, "prior", p)
    d.columns = [c.replace(f"_{p}", "") if c != "prior" else c for c in d.columns]
    sm.append(d)
SMd = pd.concat(sm, ignore_index=True)
SMd.assign(prior=SMd.prior.map(PL)).to_csv(os.path.join(OD, "sm_leaves_enters.tsv"), sep="\t", index=False, float_format="%.6g")


# ---- c distribution by tissue
def dist(x):
    x = np.asarray(x, float)
    return dict(n=len(x), min=float(np.min(x)) if len(x) else np.nan, median=float(np.median(x)) if len(x) else np.nan,
                max=float(np.max(x)) if len(x) else np.nan, n_c_lt_1=int((x < 1).sum()), n_c_gt_1=int((x > 1).sum()), n_c_eq_1=int((x == 1).sum()))


cu = cf[cf.calib_status == "calibrated"]
rows_ = []
for lvl, d in (("site x tissue unit (calibrated)", cu), ("record (calibrated)", cal)):
    for t, g in [("ALL", d)] + list(d.groupby("tissue")):
        rows_.append(dict(level=lvl, tissue=t, **dist(g.c), n_shared_min=int(g.n_shared.min()), n_shared_median=float(g.n_shared.median()), n_shared_max=int(g.n_shared.max())))
for lvl, d in (("site x tissue unit (all)", cf), ("record (all)", out)):
    for t, g in [("ALL", d)] + list(d.groupby("tissue")):
        rows_.append(dict(level=lvl + " : status counts", tissue=t, n=len(g), **{k: int(v) for k, v in g.calib_status.value_counts().items()}))
CT = pd.DataFrame(rows_)
CT.to_csv(os.path.join(OD, "c_by_tissue.tsv"), sep="\t", index=False, float_format="%.6g")

# ---- claims
claims = []
SRC_T = REL(os.path.join(OD, "transitions.tsv")); SRC_C = REL(os.path.join(OD, "calibrated_coloc_883.tsv"))
SRC_F = REL(os.path.join(OD, "c_factors_site_tissue.tsv")); SRC_B = REL(os.path.join(OD, "c_by_tissue.tsv"))


def claim(cid, text, value, src, where):
    claims.append(dict(claim_id=cid, claim=text, value=value, source_file=src, source_row_or_column=where))


claim("C01", "registry coloc records processed", len(out), SRC_C, "rows")
claim("C02", "site x tissue units behind the records", len(cf), SRC_F, "rows")
vc = out.calib_status.value_counts()
claim("C03", "records calibrated (n_shared >= 1)", int(vc.get("calibrated", 0)), SRC_C, "calib_status == calibrated")
for k, v in vc.items():
    if k != "calibrated":
        claim("C04", f"records {k}", int(v), SRC_C, "calib_status")
uvc = cf.calib_status.value_counts()
claim("C05", "units calibrated", int(uvc.get("calibrated", 0)), SRC_F, "calib_status == calibrated")
for k, v in uvc.items():
    if k != "calibrated":
        claim("C06", f"units {k}", int(v), SRC_F, "calib_status")
claim("C07", "positive control c=1: max |dH| over 883 records x 10 posteriors vs results/stageB/coloc_full_posteriors.tsv", f"{pc.max_abs_dH_vs_stageB_full.max():.3g}", REL(os.path.join(OD, "positive_control_c1.tsv")), "max_abs_dH_vs_stageB_full")
claim("C08", "positive control c=1: max |dH| vs registry/coloc_records.tsv (6 significant digits stored)", f"{pc.max_abs_dH_vs_registry.max():.3g}", REL(os.path.join(OD, "positive_control_c1.tsv")), "max_abs_dH_vs_registry")
claim("C09", "positive control c=1: tier_1e5 / tier_1e6 / class_1e6 mismatches vs registry", json.dumps(mm), REL(os.path.join(ROOT, "logs", "phase2b_S1B_tiers.log")), "POSITIVE CONTROL line")
dc = dist(cu.c)
claim("C10", "c over calibrated units (n, min, median, max)", f"n={dc['n']}; min={dc['min']:.4g}; median={dc['median']:.4g}; max={dc['max']:.4g}", SRC_B, "level == site x tissue unit (calibrated), tissue == ALL")
claim("C11", "c sign split over calibrated units (c<1 allpairs weaker / c>1 allpairs stronger)", f"{dc['n_c_lt_1']} / {dc['n_c_gt_1']}", SRC_B, "n_c_lt_1, n_c_gt_1")
dr = dist(cal.c)
claim("C12", "c over calibrated records (n, min, median, max)", f"n={dr['n']}; min={dr['min']:.4g}; median={dr['median']:.4g}; max={dr['max']:.4g}", SRC_B, "level == record (calibrated), tissue == ALL")
ns = cu.n_shared
claim("C13", "n_shared over calibrated units (n, min, median, max)", f"n={len(ns)}; min={ns.min()}; median={ns.median():g}; max={ns.max()}", SRC_F, "n_shared")
claim("C14", "calibrated units with n_shared < 5", int((ns < 5).sum()), SRC_F, "n_shared")
claim("C15", "calibrated units with any slope-sign disagreement among shared pairs", int((cu.n_sign_disagree > 0).sum()), SRC_F, "n_sign_disagree")
claim("C16", "calibrated units where signed-median c differs from |z|-ratio median c (abs diff > 1e-12)", int(((cu.c - cu.c_signed_median).abs() > 1e-12).sum()), SRC_F, "c vs c_signed_median")
claim("C17", "calibrated units where the per-pair |z| ratio range [c_min, c_max] excludes 1 (one-directional)", int(((cu.c_max < 1) | (cu.c_min > 1)).sum()), SRC_F, "c_min, c_max")
for p in ("1e5", "1e6"):
    nch = int((cal[f"tier_change_{p}"] == "changed").sum())
    claim("C20", f"records whose tier changes at median c, {PL[p]}", f"{nch} of {len(cal)} calibrated", SRC_C, f"tier_change_{p}")
    claim("C21", f"records whose tier changes at c_min or c_max only (not at median), {PL[p]}", int(cal[f"tier_change_at_extreme_only_{p}"].sum()), SRC_C, f"tier_change_at_extreme_only_{p}")
    sm = out[f"SM_status_{p}"].value_counts()
    claim("C22", f"S/M records (primary) at {PL[p]}", int(out[f"SM_primary_{p}"].sum()), SRC_C, f"SM_primary_{p}")
    for k in ("S/M retained", "S/M LEAVES", "S/M ENTERS"):
        claim("C23", f"{k} at median c, {PL[p]}", int(sm.get(k, 0)), SRC_C, f"SM_status_{p}")
    claim("C24", f"S/M primary records not calibratable, {PL[p]}", int(sm.get("S/M primary; " + NC, 0)), SRC_C, f"SM_status_{p}")
    rg_ = cal[f"tier_change_across_c_range_{p}"].value_counts()
    for k, v in rg_.items():
        if k:
            claim("C25", f"tier-changed records at {PL[p]}: {k}", int(v), SRC_C, f"tier_change_across_c_range_{p}")
    h4 = cal[f"dH4_{p}"]
    claim("C26", f"dH4 (calibrated - primary) at median c, {PL[p]}: n, min, median, max; n<0 / n>0", f"n={len(h4)}; min={h4.min():.4g}; median={h4.median():.4g}; max={h4.max():.4g}; neg={int((h4<0).sum())}; pos={int((h4>0).sum())}", SRC_C, f"dH4_{p}")
claim("C27", "class_1e6 changes at median c", f"{int((cal.class_change_1e6 == 'changed').sum())} of {len(cal)} calibrated", SRC_C, "class_change_1e6")
# gene-outcome pairs (registry gene labels = strand-blind host, defect class #2 pending registry v3)
for p in ("1e5", "1e6"):
    pr = out[out[f"SM_primary_{p}"]]
    pairs = pr.groupby(["gene", "outcome"])
    n_pairs = pairs.ngroups
    def kept(g):
        return bool(((g[f"SM_status_{p}"] == "S/M retained") | (g[f"SM_status_{p}"].str.contains(NC))).any())
    n_lost = sum(not kept(g) for _, g in pairs)
    claim("C28", f"gene-outcome pairs with >=1 S/M record (primary, {PL[p]}; registry gene labels, strand-blind pending registry v3)", n_pairs, SRC_C, f"SM_primary_{p} grouped by gene, outcome")
    claim("C29", f"of those, pairs with NO S/M-retained and no not-calibratable S/M record after median-c calibration, {PL[p]}", n_lost, SRC_C, f"SM_status_{p} grouped by gene, outcome")
# core records
CORE = ["chr1_15490612|Pancreas|eGFR", "chr16_30068553|Artery-Tibial|eGFR", "chr16_3678761|Adipose-Subcutaneous|eGFR",
        "chr7_66740097|Artery-Tibial|eGFR", "chr7_66740097|Artery-Tibial|AF"]
for k in CORE:
    r = out[out.record_key == k].iloc[0]
    claim("C30", f"core record {k} ({r.gene}): n_shared; c [c_min, c_max]", f"{r.n_shared}; {r.c:.4f} [{r.c_min:.4f}, {r.c_max:.4f}]", SRC_C, "n_shared, c, c_min, c_max")
    for p in ("1e5", "1e6"):
        claim("C31", f"core record {k}: H4 primary -> calibrated (median c), tier primary -> calibrated, {PL[p]}",
              f"{r[f'H4_{p}_primary']:.3f} -> {r[f'H4_{p}_cal']:.3f}; {r[f'tier_{p}_primary']} -> {r[f'tier_{p}_cal']} (c_min: {r[f'H4_{p}_cmin']:.3f}/{r[f'tier_{p}_cmin']}; c_max: {r[f'H4_{p}_cmax']:.3f}/{r[f'tier_{p}_cmax']})",
              SRC_C, f"H4_{p}_primary, H4_{p}_cal, tier_{p}_*")
# cross-check core 5 vs P2.4 calib_sensitivity.tsv (every posterior, all three c choices, both priors)
cs = pd.read_csv(os.path.join(ROOT, "results", "phase2", "p24_bridges", "calib_sensitivity.tsv"), sep="\t")
cs = cs[cs.method == "coloc.abf"]
mx, nchk = 0.0, 0
for k in CORE:
    oc = k.split("|")[2]
    for ch, sc in (("median", "cmed"), ("min", "cmin"), ("max", "cmax")):
        p24 = cs[(cs.record_key == k) & (cs.versus == oc) & (cs.c_choice == ch)]
        assert len(p24) == 1, (k, ch, len(p24))
        p24 = p24.iloc[0]
        mine = G[(G.record_key == k) & (G.scenario == sc)].iloc[0]
        assert abs(p24.c_value - mine.c_value) < 1e-9, (k, ch, p24.c_value, mine.c_value)
        pairs_ = {"H0_1e5": "H0_1e5_cal", "H1_1e5": "H1_1e5_cal", "H2_1e5": "H2_1e5_cal", "H3_1e5": "H3_1e5_calibrated", "H4_1e5": "H4_1e5_calibrated",
                  "H0_1e6": "H0_1e6_cal", "H1_1e6": "H1_1e6_cal", "H2_1e6": "H2_1e6_cal", "H3_1e6": "H3_1e6_calibrated", "H4_1e6": "H4_1e6_calibrated"}
        for a, b in pairs_.items():
            mx = max(mx, abs(mine[a] - p24[b])); nchk += 1
say(f"CORE CROSS-CHECK vs P2.4 calib_sensitivity.tsv: {nchk} posteriors compared (5 records x 3 c choices x 10), max|d| = {mx:.3g}")
assert mx < 1e-9, mx
claim("C32", "cross-check: 5 core records x {median,min,max} c x 10 posteriors vs P2.4 calib_sensitivity.tsv, max |difference|", f"{mx:.3g} over {nchk} posteriors", REL(os.path.join(ROOT, "results/phase2/p24_bridges/calib_sensitivity.tsv")), "H*_cal / H3,H4_*_calibrated, c_value")
core_c = pd.read_csv(os.path.join(OD, "core_c_vs_p24.tsv"), sep="\t")
claim("C33", "cross-check: 4 core sites, c / c_min / c_max / n_shared vs P2.4 calib_factors.tsv, max abs difference (n_shared equal asserted)",
      f"{max(core_c.d_c.max(), core_c.d_cmin.max(), core_c.d_cmax.max()):.3g}", REL(os.path.join(OD, "core_c_vs_p24.tsv")), "d_c, d_cmin, d_cmax")
st = json.load(open(os.path.join(OD, "c_join_selftest.json")))
claim("C34", "join mutation self-test (Pancreas): mutations tripped / total", f"{sum(1 for k, v in st.items() if isinstance(v, dict) and v['tripped'])} / {sum(1 for v in st.values() if isinstance(v, dict))}", REL(os.path.join(OD, "c_join_selftest.json")), "tripped")
au = json.load(open(os.path.join(OD, "c_join_audit.json")))
tot = {}
for t_, d_ in au.items():
    for k, v in d_.items():
        tot[k] = tot.get(k, 0) + v
for k, v in tot.items():
    if k not in ("allpairs_rows",):
        claim("C35", f"official significant pairs at the 799 units, join class: {k}", v, REL(os.path.join(OD, "c_join_audit.json")), f"sum over tissues of {k}")
# verification claims (written by steps 04-06 on other tool stacks; read here, never recomputed here)
vf = {"abf": os.path.join(OD, "python_abf_check.json"), "cR": os.path.join(OD, "c_rederived_R_summary.tsv"), "tR": os.path.join(OD, "tier_recount_R.json")}
if all(os.path.exists(v) for v in vf.values()):
    a = json.load(open(vf["abf"]))
    claim("C40", "independent numpy re-implementation of coloc.abf vs R coloc.abf over every run (c1, cmed, cmin, cmax; both priors): runs checked; max |dH|", f"{a['n_runs_checked']} runs ({a['n_records']} records); {a['max_abs_dH_overall']:.3g}", REL(vf["abf"]), "n_runs_checked, max_abs_dH_overall")
    b = pd.read_csv(vf["cR"], sep="\t").iloc[0]
    claim("C41", "independent R/data.table re-derivation of c, c_min, c_max, n_shared for all units: units; calibrated; n_shared mismatches; max |dc| (python output is written at 12 significant digits)", f"{int(b.units)}; {int(b.calibrated)}; {int(b.n_shared_mismatches)}; {b.max_abs_dc:.3g}", REL(vf["cR"]), "units, calibrated, n_shared_mismatches, max_abs_dc")
    t_ = json.load(open(vf["tR"]))
    claim("C42", "independent R re-grading (original scripts/11 grade()) of every run: tier/class mismatches vs this table, by scenario", json.dumps(t_["mismatches"]), REL(vf["tR"]), "mismatches")
    claim("C43", "R recount at median c: tier changed p12=1e-5 / 1e-6; S/M leave/enter p12=1e-5; S/M leave/enter p12=1e-6", f"{t_['tier_changed_1e5']} / {t_['tier_changed_1e6']}; {t_['SM_leave_1e5']}/{t_['SM_enter_1e5']}; {t_['SM_leave_1e6']}/{t_['SM_enter_1e6']}", REL(vf["tR"]), "tier_changed_*, SM_*")
    assert (t_["tier_changed_1e5"], t_["tier_changed_1e6"]) == (int((cal.tier_change_1e5 == "changed").sum()), int((cal.tier_change_1e6 == "changed").sum()))
    assert (t_["SM_leave_1e5"], t_["SM_enter_1e5"], t_["SM_leave_1e6"], t_["SM_enter_1e6"]) == tuple(int((out[f"SM_status_{p}"] == k).sum()) for p in ("1e5", "1e6") for k in ("S/M LEAVES", "S/M ENTERS"))
else:
    say("verification summaries not all present yet; verification claims omitted (re-run this step after steps 04-06)")
for p in ("1e5", "1e6"):
    for nm, d in (("n_shared < 5", cal[cal.n_shared < 5]), ("n_shared >= 5", cal[cal.n_shared >= 5])):
        claim("C44", f"tier changes at median c, {PL[p]}, stratum {nm}", f"{int((d[f'tier_change_{p}'] == 'changed').sum())} of {len(d)}", SRC_C, f"tier_change_{p} by n_shared")
claim("C45", "official significant pairs at position present in allpairs whose maf AND ma_count are equal (shared) / total with position present",
      f"{tot['shared (one-to-one on site+tss+maf+ma_count)']} / {tot['shared (one-to-one on site+tss+maf+ma_count)'] + tot.get('position present in allpairs, maf/ma_count differ (not joined)', 0) + tot.get('excluded: multi-allelic / tie ambiguity', 0)}",
      REL(os.path.join(OD, "c_join_audit.json")), "join classes")
claim("C46", "official significant pairs excluded as multi-allelic / tie ambiguity (key duplicated on either side)", tot.get("excluded: multi-allelic / tie ambiguity", 0), REL(os.path.join(OD, "c_join_audit.json")), "excluded: multi-allelic / tie ambiguity (absent from every tissue audit = 0)")
cl = pd.DataFrame(claims)
cl["claim_id"] = cl.claim_id + "." + (cl.groupby("claim_id").cumcount() + 1).astype(str)   # unique ids
assert cl.claim_id.is_unique
for sf in cl.source_file.unique():
    assert os.path.exists(os.path.join(ROOT, sf)), f"claims source file missing: {sf}"
cl.to_csv(os.path.join(OD, "claims.tsv"), sep="\t", index=False)
say(f"WROTE claims.tsv ({len(claims)} claims)")
