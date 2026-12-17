# Author: Bertrand Chin-Ming Tan
# T12: source data for the panels that are new in version 4 (figs/data/v4_*.tsv). Display only: every value is read from an existing
# results file and asserted against the facts; the three example sites are rebuilt with the formula of Addition 8b and asserted
# against its correlations. No new statistic. Run: python -X utf8 -I -u results/phase4/t12/run/101_figdata_v4.py
import os, sys, json, gzip, tarfile
import numpy as np, pandas as pd
from scipy.stats import rankdata, norm
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); from common import *
T = os.path.abspath(os.path.join(HERE, "..")); O = os.path.join(T, "figs", "data"); J = lambda p: json.load(open(os.path.join(T, p), encoding="utf-8")); F = J("draft/facts_t12_v4.json"); fv = lambda k: F[k]["value"]
def W(name, d): d.to_csv(os.path.join(O, name + ".tsv"), sep="\t", index=False); print(name, len(d), flush=True); return d
sh = lambda label, r: dict(label=label, k=r["k"], n=r["n"], share=r["share"], lo=r["lo"], hi=r["hi"])
A = J("addition8/results_8a.json")
W("v4_fig2b", pd.DataFrame([sh("No measured sample with an edited read", A["no_edited_read"]["host_genes_within_tissue"]), sh("At most three samples with an edited read", A["at_most_three_samples_with_an_edited_read"]["host_genes_within_tissue"]),
                            sh("All rarely edited sites", A["reference_all_rarely_edited_entering_pairs_49_tissues"])]))
pp = pd.read_csv(os.path.join(T, "addition4", "per_pair.tsv"), sep="\t"); x = pp[(pp.stratum == "median_zero") & pp.rho_ratio_depth.notna()]; hg = x.groupby(["stratum", "host"]).rho_ratio_depth.median().reset_index(name="median_rho")
assert "%s of %s" % (format(int((hg.median_rho < 0).sum()), ","), format(len(hg), ",")) == fv("a4_ratio_depth_hosts_kn"), (int((hg.median_rho < 0).sum()), len(hg)); W("v4_fig2c_level_depth", hg)
P = pd.read_csv(os.path.join(T, "addition8", "8b_per_pair.tsv"), sep="\t"); P["predicted"] = P.r_z * P.a; EXS = {("Pancreas", "chr1_2561775"): "TNFRSF14", ("Heart-Atrial-Appendage", "chr10_73637911"): "MYOZ1", ("Adipose-Subcutaneous", "chr16_3678761"): "TRAP1"}
P["example"] = [EXS.get((t, s), "") for t, s in zip(P.tissue, P.site)]; assert (P.example != "").sum() == 3 and len(P) == int(fv("b8_rare_pairs").replace(",", "")) + int(fv("b8_other_pairs").replace(",", ""))
W("v4_fig2d", P[["tissue", "site", "cls", "predicted", "edqtl_slope", "example"]].rename(columns={"edqtl_slope": "observed"}))
C = pd.read_csv(os.path.join(T, "addition8", "8c_pooled.tsv"), sep="\t"); W("v4_fig2e", C[["run", "level", "kept", "significant", "significant_opposite", "yield_share", "yield_min", "yield_max"]])
D = pd.read_csv(os.path.join(T, "addition6", "d_lookup_by_coloc_by_class.tsv"), sep="\t"); W("v4_fig3b", D[D.lookup_call_r1_3way == "lead is host eQTL"][["site_class", "coloc", "pairs"]])
G = pd.read_csv(os.path.join(T, "addition6", "c_by_trait_group.tsv"), sep="\t"); G["every"] = G.pattern_at_every_assessable_site; G["some"] = G.pattern_at_one_or_more_sites - G.every; G["none"] = G.assessable_pairs - G.pattern_at_one_or_more_sites
assert int(G.every.sum()) == int(fv("pub_units_profile")) and int(G.assessable_pairs.sum()) == int(fv("pub_units_assessable")); W("v4_fig4a", G[["group", "assessable_pairs", "every", "some", "none"]])
B = pd.DataFrame(J("addition6/results.json")["b_counts"]); assert int(B.genes.sum()) == int(fv("a6_genes")); W("v4_fig4b", B)
# ---- Fig 4C: the three example sites with the rebuilt value (formula of Addition 8b) ----
mt = tarfile.open(os.path.join(ROOT, "data", "edqtl", "phenotype_matrices.SUBSET-editing-levels-only.DO-NOT-USE-for-presence-absence.tar")); TP = [os.path.join(ROOT, "results", "phase4", "t9_measurement", "downloads"), os.path.join(ROOT, "results", "phase4", "t11", "A2_expression_adjustment", "downloads")]
d = load_sites(); e = entering(d, "host_sa"); rows = []
for (t, s), g in EXS.items():
    host = e[(e.site == s) & (e.tissue == t)].host.iloc[0]; od = os.path.join(T, "addition4", "depth", t); sites = open(os.path.join(od, "_sites.txt"), encoding="utf-8").read().split(); j = sites.index(s)
    f = gzip.open(mt.extractfile(t + ".20cov.60samps.txt.gz"), "rt"); cols = f.readline().rstrip("\n").split("\t")[1:]; key = "%s_%d" % (s.split("_")[0], int(s.split("_")[1]) - 1); v = None
    for ln in f:
        if ln.startswith(key + "\t"): v = np.array([float(q) if q != "NA" else np.nan for q in ln.rstrip("\n").split("\t")[1:]]); break
    dep = np.array([float(np.load(os.path.join(od, c + ".npy"))[j]) for c in cols]); fn = "gene_tpm_2017-06-05_v8_%s.gct.gz" % t.lower().replace("-", "_"); fp = [os.path.join(q, fn) for q in TP if os.path.exists(os.path.join(q, fn))][0]
    with gzip.open(fp, "rt") as gz:
        gz.readline(); gz.readline(); tc = gz.readline().rstrip("\n").split("\t")[3:]
        for ln in gz:
            a_ = ln.split("\t", 3)
            if a_[1].split(".")[0] == host and "_PAR_Y" not in a_[1]: tpm = dict(zip(tc, a_[3].rstrip("\n").split("\t"))); break
    tp = np.array([float(tpm[c]) for c in cols]); meas = ~np.isnan(v); dd = dep.copy(); dd[meas & (dd < 20)] = 20.0; k = np.round(np.where(meas, v, 0.0) * dd); val = np.where(meas, (k + 0.5) / (dd + 0.5), np.nan); val = np.where(meas, val, np.nanmean(val)); z = (val - val.mean()) / val.std()
    it = norm.ppf((rankdata(tp) - 0.375) / (len(tp) + 0.25)); r = float(np.corrcoef(z, it)[0, 1]); r8 = float(P[(P.tissue == t) & (P.site == s)].r_z.iloc[0]); assert abs(r - r8) < 1e-9, (g, r, r8)
    rows.append(pd.DataFrame(dict(gene=g, tissue=t, site=s, sample=cols, host_tpm=tp, value_z=z, sample_class=np.where(~meas, "Below 20 reads (site mean)", np.where(v > 0, "Edited read", "No edited read")), r=r)))
W("v4_fig4c", pd.concat(rows)); print("done")
