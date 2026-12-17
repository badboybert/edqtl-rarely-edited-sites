# Author: Bertrand Chin-Ming Tan
# T12: source data for Figs 1-3 and S1-S3 Figs, one table per panel (figs/data/*.tsv). Display only: every value is read from an
# existing results file or recounted from the extraction tables with the shared helpers, and asserted against the facts.
# No new statistic. Run: python -X utf8 -I -u results/phase4/t12/run/100_figdata.py
import os, sys, json, gzip, tarfile
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); from common import *
RUN = HERE; T = os.path.abspath(os.path.join(RUN, "..")); O = os.path.join(T, "figs", "data"); os.makedirs(O, exist_ok=True)
J = lambda p: json.load(open(os.path.join(T, p), encoding="utf-8")); F = J("draft/facts_t12_v2.json"); fv = lambda k: F[k]["value"]
A1 = J("addition1/results.json"); A2 = J("addition2/results.json"); A3 = J("addition3/results.json"); A4 = J("addition4/results.json"); EX = J("examples.json")
def W(name, rows, cols=None):
    d = rows if isinstance(rows, pd.DataFrame) else pd.DataFrame(rows, columns=cols); d.to_csv(os.path.join(O, name + ".tsv"), sep="\t", index=False); print(name, len(d), flush=True); return d
sh = lambda label, r, **kw: dict(label=label, k=r["k"], n=r["n"], share=r["share"], lo=r["lo"], hi=r["hi"], **kw)
n9 = A1["nine_tissues_strand_aware_reference"]; ho = A1["primary"]; nw = A1["second_row_hosts_never_in_nine"]; ci = A1["control_i"]; cii = A1["control_ii"]
RE, OT = "Rarely edited sites", "Other sites"
W("fig1a", [sh(RE, n9["median_zero"], pairs=n9["pairs_zero"]), sh(OT, n9["median_above_zero"], pairs=n9["pairs_above"])])
W("fig1b", [sh(RE, ho["median_zero"], set="Forty other tissues"), sh(OT, ho["median_above_zero"], set="Forty other tissues"),
            sh(RE, nw["median_zero"], set="Host genes new to the forty"), sh(OT, nw["median_above_zero"], set="Host genes new to the forty")])
# ---- per tissue, all 49 (Fig 1C and S1 Table) ----
d = load_sites(); e = entering(d, "host_sa"); rows = []
for t, g in e.groupby("tissue"):
    r = dict(tissue=t, first_nine=t in NINE, samples=int(g.n_samples.max()))
    for st, nm in [("median_zero", "zero"), ("median_above_zero", "above")]:
        x = g[g.stratum == st]; u = units(x, ["host"]); r.update({"pairs_" + nm: len(x), "pairs_opp_" + nm: int(x.opp.sum()), "hosts_" + nm: len(u), "hosts_opp_" + nm: int(u.vote.sum()), "ties_" + nm: u.attrs["ties"]})
    r["eligible"] = r["hosts_zero"] >= MINN and r["hosts_above"] >= MINN; r["share_zero"] = r["hosts_opp_zero"] / r["hosts_zero"] if r["hosts_zero"] else np.nan; r["share_above"] = r["hosts_opp_above"] / r["hosts_above"] if r["hosts_above"] else np.nan; rows.append(r)
pt = W("fig1c_s1table", rows); assert len(pt) == 49
old = pd.read_csv(os.path.join(T, "addition1", "per_tissue.tsv"), sep="\t").set_index("tissue"); q = pt.set_index("tissue").loc[old.index]
assert (q.hosts_zero == old.units_zero).all() and (q.hosts_opp_zero == old.opp_zero).all() and (q.hosts_above == old.units_above).all() and (q.hosts_opp_above == old.opp_above).all() and (q.eligible == old.eligible).all()
f9 = pt[pt.first_nine]; assert f9.hosts_opp_zero.sum() == n9["median_zero"]["k"] and f9.hosts_zero.sum() == n9["median_zero"]["n"] and f9.pairs_zero.sum() == n9["pairs_zero"]
# ---- Fig 2A grid ----
ZB = {"Z1": "under 50%", "Z2": "50% to 80%", "Z3": "80% to 95%", "Z4": "95% or more"}
W("fig2a", [sh(ZB[z], A2["a_grid"]["%s|%s" % (r, z)], region=r, band=z) for r in ["exonic", "intronic"] for z in ZB])
# ---- Fig 2B gradient and other genes ----
W("fig2b", [sh("Host gene, | rarely edited sites", ho["median_zero"], group="Sites of the host gene", unit="host genes"),
            sh("Better-edited sites, | groups mostly opposite", cii["groups_whose_median_zero_sites_are_mostly_opposite"], group="Sites of the host gene", unit="sites"),
            sh("Better-edited sites, | all groups", cii["main"], group="Sites of the host gene", unit="sites"),
            sh("Better-edited sites, | median 0.05 or more", cii["median_at_least_0_05"], group="Sites of the host gene", unit="sites"),
            sh("Other genes that | overlap the site", ci["spanning_genes"], group="Other genes", unit="genes"),
            sh("Other genes that | do not overlap", ci["non_spanning"], group="Other genes", unit="genes")])
json.dump(dict(expected_share_other_genes=float(fv("nonhost_predicted_pct").rstrip("%")) / 100, low_missing=dict(k=A2["filling_in"]["k"], n=A2["filling_in"]["n"], share=A2["filling_in"]["share"])), open(os.path.join(O, "fig2b_extra.json"), "w"), indent=1)
# ---- Fig 2C ratio against expression, per distinct host gene ----
x = e[e.nine & e.rho_nonzero_tpm.notna() & (e.n_nonzero_with_tpm >= 10)]; hc = x.groupby(["stratum", "host"]).rho_nonzero_tpm.median().reset_index(name="median_rho")
b = A2["b"]["host_genes"]; rf = A2["b_median_above_zero_reference"]["host_genes"]; z = hc[hc.stratum == "median_zero"]; a = hc[hc.stratum == "median_above_zero"]
assert (len(z), int((z.median_rho < 0).sum())) == (b["n"], b["k"]) and (len(a), int((a.median_rho < 0).sum())) == (rf["n"], rf["k"]), (len(z), (z.median_rho < 0).sum(), len(a), (a.median_rho < 0).sum())
ver = pd.read_csv(os.path.join(T, "addition2", "verify", "b_host_gene_median_rho.tsv"), sep="\t").set_index("host"); assert np.allclose(z.set_index("host").median_rho.reindex(ver.index), ver.med_rho, atol=1e-9)
W("fig2c", hc)
# ---- Fig 2D read depth: implied edited reads (binned) and depth-expression correlation per distinct host gene ----
pp = pd.read_csv(os.path.join(T, "addition4", "per_pair.tsv"), sep="\t"); W("fig2d_rho", pp.groupby(["stratum", "host"]).rho_depth_tpm.median().reset_index(name="median_rho"))
mt = tarfile.open(os.path.join(ROOT, "data", "edqtl", "phenotype_matrices.SUBSET-editing-levels-only.DO-NOT-USE-for-presence-absence.tar")); edges = np.concatenate([[0], np.logspace(np.log10(0.25), np.log10(4096), 57)]); H = {"median_zero": np.zeros(len(edges) - 1, int), "median_above_zero": np.zeros(len(edges) - 1, int)}
tot = {"median_zero": [0, 0], "median_above_zero": [0, 0]}; e4 = e[e.tissue.isin(A4["counts"]["by_tissue"])]
for t in A4["counts"]["by_tissue"]:
    od = os.path.join(T, "addition4", "depth", t); sites = open(os.path.join(od, "_sites.txt"), encoding="utf-8").read().split(); et = e4[e4.tissue == t].set_index("site")
    f = gzip.open(mt.extractfile(t + ".20cov.60samps.txt.gz"), "rt"); cols = f.readline().rstrip("\n").split("\t")[1:]; D = np.vstack([np.load(os.path.join(od, c + ".npy")) for c in cols]).astype(float)
    want = {"%s_%d" % (s.split("_")[0], int(s.split("_")[1]) - 1): j for j, s in enumerate(sites)}
    for ln in f:
        k = ln[:ln.index("\t")]
        if k in want:
            j = want[k]; v = np.array([float(q) if q != "NA" else np.nan for q in ln.rstrip("\n").split("\t")[1:]]); nz = v > 0; pr = v[nz] * D[nz, j]; st = et.loc[sites[j], "stratum"]
            H[st] += np.histogram(pr, bins=edges)[0]; tot[st][0] += len(pr); tot[st][1] += int(((pr > 0) & (pr <= 2.5)).sum())
    print("depth", t, flush=True)
o2 = A4["output2_implied_edited_reads"]
assert tot["median_zero"] == [o2["median_zero"]["values"], o2["median_zero"]["values_le25"]] and tot["median_above_zero"] == [o2["median_above_zero_reference"]["values"], o2["median_above_zero_reference"]["values_le25"]], tot
W("fig2d_hist", [dict(stratum=st, lo=edges[i], hi=edges[i + 1], count=int(H[st][i]), share=H[st][i] / tot[st][0]) for st in H for i in range(len(edges) - 1)])
# ---- Fig 2E simulation ----
sim = A2["c_simulation_editing_0.005"]; rows = []
for k, v in sim.items():
    zr, im, nm = k.split("|"); rows.append(dict(implementation="first", zero=zr, impute=im, norm=nm, significant=v["reached"], kept=v["replicates_kept"], opposite_share=v["opposite_share_among_reaching"], reproduced=k in A2["c_cells_reproduced"]))
sv = pd.read_csv(os.path.join(T, "addition2", "verify", "sim_cells_all_variants.tsv"), sep="\t"); sv = sv[(sv.variant == "P0_primary") & (sv.true_editing == 0.005)]
ZM = {"clip0.001": "clip_0.001", "offset": "offset_0.01", "depthdep": "depth_dependent"}; NM = {"zscore": "zscore", "rankINT": "rank_normal"}
for r in sv.itertuples(): rows.append(dict(implementation="second", zero=ZM[r.zero], impute=r.impute, norm=NM[r.norm], significant=int(r.sig), kept=int(r.kept), opposite_share=r.opp_share_sig, reproduced=bool(r.sig >= 100 and r.opp_share_sig >= 0.85)))
W("fig2e", rows)
# ---- Fig 2F across the locus (per distinct host gene) and Fig 2G two loci ----
fp = pd.read_csv(os.path.join(T, "free_computation", "per_pair.tsv"), sep="\t"); hz = fp.groupby(["stratum", "host"]).spearman.median().reset_index(name="median_rho"); W("fig2f", hz)
m = J("free_computation/results.json")["main_spearman"]; assert abs(hz[hz.stratum == "median_zero"].median_rho.median() - m["median_zero_stratum"]) < 1e-12 and (hz.stratum == "median_zero").sum() == m["host_genes_zero"]
LP = os.path.join(T, "locus_plots"); ck = json.load(open(os.path.join(LP, "checks_before_drawing.json"))); rows = []
for g, fn in [("MYOZ1", os.path.join(LP, "harm_MYOZ1_atrial.tsv")), ("TRAP1", os.path.join(ROOT, "results", "phase4", "t11", "A6_coloc_call_pilot", "work", "harm_SANITY_TRAP1_adipose_250kb.tsv"))]:
    if not ck[g]["drawable"]: continue
    h = pd.read_csv(fn, sep="\t"); h = h[(h.e_se > 0) & (h.q_se > 0)]; site_pos = int(ck[g]["site"].split("_")[1])
    rows.append(pd.DataFrame(dict(gene=g, tissue=ck[g]["tissue"], site=ck[g]["site"], vid=h.vid, rsid=h.rsid, pos=h.pos, site_pos=site_pos, z_edqtl=h.e_beta / h.e_se, z_eqtl=h.q_beta / h.q_se, p_edqtl=h.e_p, p_eqtl=h.q_p, is_lead=h.vid == ck[g]["lead_variant"])))
W("fig2g", pd.concat(rows))
# ---- Fig 3 ----
W("fig3a", [("At rarely edited sites with inverse effects, every assessable site", A3["units_with_profile_conservative"]), ("At some assessable sites", A3["units_with_profile_any_site"] - A3["units_with_profile_conservative"]),
            ("Assessable, at no site", A3["units_assessable"] - A3["units_with_profile_any_site"]), ("Not assessable", A3["units_unassessable"])], ["class", "pairs"])
ON = {"eGFR": "eGFR", "AF": "Atrial fibrillation", "Stroke": "Stroke", "HF": "Heart failure", "CKD": "Chronic kidney disease", "NAFLD": "Liver disease"}
W("fig3b", [dict(outcome=ON[r["outcome"]], pattern=r["profile"], lead_host_eqtl_other=r["assessable"] - r["profile"], lead_not_host_eqtl_or_not_assessed=r["supported"] - r["assessable"], supported=r["supported"]) for r in EX["ckm"]["by_outcome"]])
TP = [os.path.join(ROOT, "results", "phase4", "t9_measurement", "downloads"), os.path.join(ROOT, "results", "phase4", "t11", "A2_expression_adjustment", "downloads")]; rows = []
for g, s, t in [("TNFRSF14", "chr1_2561775", "Pancreas"), ("MYOZ1", "chr10_73637911", "Heart-Atrial-Appendage"), ("TRAP1", "chr16_3678761", "Adipose-Subcutaneous")]:
    host = e[(e.site == s) & (e.tissue == t)].host.iloc[0]; f = gzip.open(mt.extractfile(t + ".20cov.60samps.txt.gz"), "rt"); cols = f.readline().rstrip("\n").split("\t")[1:]; key = "%s_%d" % (s.split("_")[0], int(s.split("_")[1]) - 1); v = None
    for ln in f:
        if ln.startswith(key + "\t"): v = ln.rstrip("\n").split("\t")[1:]; break
    fn = "gene_tpm_2017-06-05_v8_%s.gct.gz" % t.lower().replace("-", "_"); fpth = [os.path.join(x, fn) for x in TP if os.path.exists(os.path.join(x, fn))][0]
    with gzip.open(fpth, "rt") as gz:
        gz.readline(); gz.readline(); tc = gz.readline().rstrip("\n").split("\t")[3:]
        for ln in gz:
            a_ = ln.split("\t", 3)
            if a_[1].split(".")[0] == host and "_PAR_Y" not in a_[1]: tp = dict(zip(tc, a_[3].rstrip("\n").split("\t"))); break
    x = pd.DataFrame(dict(gene=g, site=s, tissue=t, sample=cols, editing_level=[np.nan if q == "NA" else float(q) for q in v], host_tpm=[float(tp[c]) for c in cols])); rows.append(x)
    ex = A4["supp_examples"][g]; assert int((x.editing_level > 0).sum()) == ex["nonzero"] and int(x.editing_level.notna().sum()) == ex["measured"]
W("fig3c", pd.concat(rows))
# ---- S1 Fig: selection of pairs ----
lo = A1["losses_held_out"]; d9 = d[d.nine]; h9 = d9[d9.host_sa != ""]; l9 = h9[h9.host_sa_eqtl_slope.notna()]; e9 = e[e.nine]
assert len(e9) == n9["pairs_zero"] + n9["pairs_above"]
W("s1fig", [("Sites with a significant edQTL in a tissue", len(d9), lo["significant_site_tissue_records"]), ("with a host gene on the edited strand", len(h9), lo["with_strand_aware_host"]),
            ("whose lead variant is a host-gene eQTL in the tissue", len(l9), lo["lead_is_host_eqtl"]), ("with editing levels available: pairs compared", len(e9), lo["entering_pairs"]),
            ("at rarely edited sites", n9["pairs_zero"], lo["entering_pairs_median_zero"]), ("at other sites", n9["pairs_above"], lo["entering_pairs_median_above_zero"])], ["step", "nine_tissues", "forty_tissues"])
# ---- S2 Fig ----
MB = {"M1": "under 5% missing", "M2": "5% to 20%", "M3": "20% or more"}; g3 = A2["grid_three_way"]; print("three-way keys", sorted({k.split("|")[2] for k in g3}))
W("s2fig_a", [sh(ZB[k.split("|")[1]], v, region=k.split("|")[0], band=k.split("|")[1], missing=k.split("|")[2]) for k, v in g3.items()])
W("s2fig_b", [sh(ZB[k.split("|")[1]], v, kind=k.split("|")[0], band=k.split("|")[1]) for k, v in A2["by_region_detail"].items()])
W("s2fig_c", [sh("Lead variant within 150 bp of the site", ci["non_spanning_lead_within_150bp"]), sh("Lead variant beyond 150 bp", ci["non_spanning_lead_beyond_150bp"])])
# ---- S3 Fig ----
ld = pd.read_csv(os.path.join(ROOT, "results", "phase4", "reframe", "unit_ladder.tsv"), sep="\t"); W("s3fig_a", ld[["rung", "scope", "coloc_spec", "coloc_units", "other_spec", "other_units"]])
assert "%d of %d" % (ld.other_spec[0], ld.other_units[0]) == fv("scope_narrow").split(" (")[0]
pl = pd.read_csv(os.path.join(ROOT, "results", "phase4", "t11", "A6_coloc_call_pilot", "pairs.tsv"), sep="\t", comment="#", dtype=str, keep_default_na=False)
W("s3fig_b", pl.groupby(["lookup_call_r1_3way", "call_1e5_rel"]).size().reset_index(name="pairs"))
st = pd.read_csv(os.path.join(T, "strand_step", "site_host_v3_t12.tsv"), sep="\t", dtype=str, keep_default_na=False); span = st.span_gene_ids.where(st.span_gene_ids != "NA", ""); one = (span != "") & ~span.str.contains("+", regex=False); multi = span.str.contains("+", regex=False)
W("s3fig_c", [("In no annotated gene", int((span == "").sum())), ("In one gene, which is the host on the edited strand", int((one & (st.host_v3_gene_id_versionless == span)).sum())),
              ("In one gene, which is not the host on the edited strand", int((one & (st.host_v3_gene_id_versionless != span)).sum())), ("In more than one gene", int(multi.sum()))], ["class", "sites"])
print("done")
