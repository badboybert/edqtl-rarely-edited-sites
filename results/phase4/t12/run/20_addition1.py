# Author: Bertrand Chin-Ming Tan
# T12 positive control (PLAN_COMMON C3) and Addition 1 (addition1/PLAN.md). First analysis, Python.
# Run: python -X utf8 -I -u results/phase4/t12/run/20_addition1.py
import os, sys, json, glob
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *

OUT = os.path.join(ROOT, "results", "phase4", "t12", "addition1"); R = {}
d = load_sites()

# ---------------- positive control: T11 host rule, nine tissues ----------------
pc = entering(d[d.nine], "host_t11")
z = pc[pc.stratum == "median_zero"]; a = pc[pc.stratum == "median_above_zero"]
got = (int(z.opp.sum()), len(z), int(a.opp.sum()), len(a)); R["positive_control"] = dict(got=got, expected=(6998, 7567, 2029, 4066), dropped_zero_slope=pc.attrs["dropped_zero_slope"])
print("POSITIVE CONTROL (T11 host rule, nine tissues):", got, flush=True)
if got != (6998, 7567, 2029, 4066):
    json.dump(R, open(os.path.join(OUT, "positive_control_FAILED.json"), "w"), indent=1); raise SystemExit("positive control failed: stop and report")

if os.environ.get("T12_PC_ONLY") == "1":
    json.dump(R, open(os.path.join(ROOT, "results", "phase4", "t12", "positive_control.json"), "w"), indent=1); raise SystemExit(0)
e_all = entering(d, "host_sa"); e9 = e_all[e_all.nine]; e = e_all[~e_all.nine].copy()
R["losses_held_out"] = dict(
    significant_site_tissue_records=int((~d.nine).sum()),
    host_status=d[~d.nine].host_status.value_counts().to_dict(),
    with_strand_aware_host=int(((~d.nine) & (d.host_sa != "")).sum()),
    lead_is_host_eqtl=int(((~d.nine) & (d.host_sa != "") & d.host_sa_eqtl_slope.notna()).sum()),
    of_which_no_matrix_row=int(((~d.nine) & (d.host_sa != "") & d.host_sa_eqtl_slope.notna() & (d.in_matrix != 1)).sum()),
    dropped_zero_slope=e_all.attrs["dropped_zero_slope"], entering_pairs=len(e),
    entering_pairs_median_zero=int((e.stratum == "median_zero").sum()), entering_pairs_median_above_zero=int((e.stratum == "median_above_zero").sum()),
    entering_pairs_site_in_existing_table=int((e.in_existing_table == "Y").sum()))

def primary(ee, label):
    uz = units(ee[ee.stratum == "median_zero"], ["host", "tissue"]); ua = units(ee[ee.stratum == "median_above_zero"], ["host", "tissue"])
    A, B, D = two_strata(uz, ua)
    # per tissue
    per = []
    for t in sorted(ee.tissue.unique()):
        z_ = uz[uz.tissue == t]; a_ = ua[ua.tissue == t]
        per.append(dict(tissue=t, units_zero=len(z_), opp_zero=int(z_.vote.sum()), units_above=len(a_), opp_above=int(a_.vote.sum()),
                        eligible=bool(len(z_) >= MINN and len(a_) >= MINN), share_zero=(z_.vote.mean() if len(z_) else float("nan")),
                        share_above=(a_.vote.mean() if len(a_) else float("nan"))))
    per = pd.DataFrame(per); el = per[per.eligible]; n_el = len(el); n_ok = int((el.share_zero >= 0.65).sum())
    c1 = A["share"] >= 0.80; c2 = (D["diff"] >= 0.20) and (D["lo"] > 0); c3 = n_el > 0 and (n_ok / n_el >= 0.75)
    if A["n"] < MINN: cat = "TOO FEW"
    elif A["share"] < 0.65: cat = "NOT CONFIRMED"
    elif A["share"] < 0.80: cat = "ATTENUATED"
    elif c1 and c2 and c3: cat = "CONFIRMED"
    else: cat = "ATTENUATED (share at least 80%, unmet: " + "; ".join(x for x, ok in [("difference of 20 points with interval excluding 0", c2), ("65% in three quarters of eligible tissues", c3)] if not ok) + ")"
    res = dict(label=label, median_zero=strip(A), median_above_zero=strip(B), difference=D, ties_zero=uz.attrs["ties"], ties_above=ua.attrs["ties"],
               eligible_tissues=n_el, eligible_tissues_at_least_65pct=n_ok, category=cat,
               host_genes_zero=int(uz.host.nunique()), host_genes_above=int(ua.host.nunique()), blocks=int(len(set(uz.block) | set(ua.block))),
               pairs_zero=int((ee.stratum == "median_zero").sum()), pairs_above=int((ee.stratum == "median_above_zero").sum()),
               pair_level_zero=(int(ee[ee.stratum == "median_zero"].opp.sum()), int((ee.stratum == "median_zero").sum())),
               pair_level_above=(int(ee[ee.stratum == "median_above_zero"].opp.sum()), int((ee.stratum == "median_above_zero").sum())))
    return res, per
R["primary"], per = primary(e, "40 held-out tissues, strand-aware host"); per.to_csv(os.path.join(OUT, "per_tissue.tsv"), sep="\t", index=False)
hosts9 = set(e9.host)
R["second_row_hosts_never_in_nine"], per2 = primary(e[~e.host.isin(hosts9)], "host genes that never occur among entering pairs of the nine tissues")
R["nine_tissues_strand_aware_reference"], _ = primary(e9, "nine tissues, strand-aware host (reference only)")
R["overlap"] = dict(host_genes_held_out=int(e.host.nunique()), host_genes_also_in_nine=int(len(set(e.host) & hosts9)),
                    blocks_held_out=int(e.block.nunique()), blocks_also_in_nine=int(len(set(e.block) & set(e9.block))),
                    sites_held_out=int(e.site.nunique()), sites_also_in_nine=int(len(set(e.site) & set(e9.site))), donors="the same GTEx v8 donors")

# ---------------- control (i) ----------------
nh = pd.concat([pd.read_csv(f, sep="\t", keep_default_na=False) for f in sorted(glob.glob(os.path.join(EXT, "*.nonhost.tsv")))], ignore_index=True)
ez = e[e.stratum == "median_zero"][["tissue", "site", "lead", "lead_dist", "edqtl_slope", "host", "host_sa_eqtl_slope", "block"]]
c = ez.merge(nh, on=["tissue", "site", "lead"], how="inner"); c["eqtl_slope"] = c.eqtl_slope.astype(float); c = c[c.eqtl_slope != 0].copy()
c["opp"] = (np.sign(c.edqtl_slope) != np.sign(c.eqtl_slope)).astype(int); c["near"] = c.lead_dist.abs() <= 150
c["same_as_host"] = (np.sign(c.eqtl_slope) == np.sign(c.host_sa_eqtl_slope)).astype(int)
def ctrl(cc):
    u = units(cc, ["gene", "tissue"]); r = share_ci(u); r = strip(r); r["records"] = len(cc); r["ties"] = u.attrs["ties"]
    r["category"] = "TOO FEW" if r["n"] < MINN else ("HOST-SPECIFIC" if r["share"] < 0.65 else ("GENERIC" if r["share"] >= 0.80 else "PARTIAL"))
    return r
ns = c[c.gene_spans_site == 0]; sp = c[c.gene_spans_site == 1]
R["control_i"] = dict(non_spanning=ctrl(ns), non_spanning_lead_within_150bp=ctrl(ns[ns.near]), non_spanning_lead_beyond_150bp=ctrl(ns[~ns.near]),
                      spanning_genes=ctrl(sp),
                      nonhost_slope_same_sign_as_host_slope_non_spanning=dict(k=int(ns.same_as_host.sum()), n=len(ns), share=float(ns.same_as_host.mean()) if len(ns) else float("nan")),
                      median_zero_pairs=len(ez), median_zero_pairs_with_a_nonhost_record=int(c[["tissue", "site"]].drop_duplicates().shape[0]))

# ---------------- control (ii) ----------------
def ctrl2(ee, thr, only_opp_groups=False):
    g = ["tissue", "host", "lead"]
    zg = ee[ee.stratum == "median_zero"].groupby(g).agg(nz=("opp", "size"), kz=("opp", "sum")).reset_index()
    ab = ee[(ee.stratum == "median_above_zero") & (ee["median"] >= thr)] if thr > 0 else ee[ee.stratum == "median_above_zero"]
    m = ab.merge(zg, on=g, how="inner")
    if only_opp_groups: m = m[2 * m.kz > m.nz]
    u = m[["tissue", "site", "block", "opp"]].rename(columns={"opp": "vote"}); r = strip(share_ci(u)) if len(u) else dict(k=0, n=0, share=float("nan"), lo=float("nan"), hi=float("nan"))
    r["groups"] = int(m[g].drop_duplicates().shape[0]); r["host_genes"] = int(m.host.nunique())
    r["category"] = "TOO FEW" if r["n"] < MINN else ("HOST-LEVEL" if r["share"] >= 0.80 else ("SITE-LEVEL" if r["share"] <= 0.60 else "MIXED"))
    return r
R["control_ii"] = dict(main=ctrl2(e, 0), median_at_least_0_05=ctrl2(e, 0.05), groups_whose_median_zero_sites_are_mostly_opposite=ctrl2(e, 0, True))
json.dump(R, open(os.path.join(OUT, "results.json"), "w"), indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
print(json.dumps(R, indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o)))
