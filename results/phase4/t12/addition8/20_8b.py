# Author: Bertrand Chin-Ming Tan
# T12 Addition 8b (addition8/PLAN.md): the published value (k + 0.5) / (d + 0.5) rebuilt in the four tissues with read depth.
# Run: python -X utf8 -I -u results/phase4/t12/addition8/20_8b.py
import os, sys, gzip, json, tarfile
import numpy as np, pandas as pd
from scipy.stats import rankdata, norm
A8 = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(A8, "..", "run"))
from common import *
HERE = A8; T12 = os.path.abspath(os.path.join(A8, "..")); R = {}
TIS = ["Adipose-Subcutaneous", "Pancreas", "Heart-Atrial-Appendage", "Whole-Blood"]
TPMDIRS = [os.path.join(ROOT, "results", "phase4", "t9_measurement", "downloads"), os.path.join(ROOT, "results", "phase4", "t11", "A2_expression_adjustment", "downloads")]
mt = tarfile.open(os.path.join(ROOT, "data", "edqtl", "phenotype_matrices.SUBSET-editing-levels-only.DO-NOT-USE-for-presence-absence.tar"))
d = load_sites(); e = entering(d[d.tissue.isin(TIS)], "host_sa")
def INT(y): return norm.ppf((rankdata(y) - 0.375) / (len(y) + 0.25))
def pear(a, b): return float(np.corrcoef(a, b)[0, 1]) if (np.ptp(a) > 1e-12 and np.ptp(b) > 1e-12) else np.nan
rows = []; cnt = dict(measured_records=0, measured_records_depth_under_20=0, pairs_value_constant=0)
for t in TIS:
    od = os.path.join(T12, "addition4", "depth", t); sites = open(os.path.join(od, "_sites.txt"), encoding="utf-8").read().split()
    et = e[e.tissue == t].set_index("site"); assert set(et.index) == set(sites)
    f = gzip.open(mt.extractfile(t + ".20cov.60samps.txt.gz"), "rt"); cols = f.readline().rstrip("\n").split("\t")[1:]
    assert all(os.path.exists(os.path.join(od, c + ".npy")) for c in cols), "sample without a depth file"
    want = {"%s_%d" % (s.split("_")[0], int(s.split("_")[1]) - 1): s for s in sites}; X = {}
    for ln in f:
        k = ln[:ln.index("\t")]
        if k in want: X[want[k]] = np.array([float(z) if z != "NA" else np.nan for z in ln.rstrip("\n").split("\t")[1:]])
    assert len(X) == len(sites)
    D = np.vstack([np.load(os.path.join(od, c + ".npy")) for c in cols]).astype(float)      # samples x sites
    fn = "gene_tpm_2017-06-05_v8_%s.gct.gz" % t.lower().replace("-", "_"); fp = [os.path.join(x, fn) for x in TPMDIRS if os.path.exists(os.path.join(x, fn))][0]; hosts = set(et.host); TP = {}
    with gzip.open(fp, "rt") as g:
        g.readline(); g.readline(); tc = g.readline().rstrip("\n").split("\t"); pos = {c: i for i, c in enumerate(tc[3:])}; ti = np.array([pos[c] for c in cols])
        for ln in g:
            a = ln.split("\t", 3); gid = a[1].split(".")[0]
            if gid in hosts and "_PAR_Y" not in a[1]: TP[gid] = np.array(a[3].rstrip("\n").split("\t"), dtype=float)[ti]
    # step 1 of the code: value, site-mean fill, z-score per site
    Z = np.full((len(sites), len(cols)), np.nan); ok_site = np.zeros(len(sites), bool)
    for j, s in enumerate(sites):
        x = X[s]; meas = ~np.isnan(x); dep = D[:, j].copy(); cnt["measured_records"] += int(meas.sum()); cnt["measured_records_depth_under_20"] += int((dep[meas] < 20).sum())
        dep[meas & (dep < 20)] = 20.0
        k = np.round(np.where(meas, x, 0.0) * dep); v = np.where(meas, (k + 0.5) / (dep + 0.5), np.nan); v = np.where(meas, v, np.nanmean(v))
        if np.ptp(v) < 1e-12: cnt["pairs_value_constant"] += 1; continue
        Z[j] = (v - v.mean()) / v.std(); ok_site[j] = True
    # step 2 of the code (approximation: across the entering sites of the tissue only): rank-based normal transform of each sample across sites, offset 0.5
    Q = np.full_like(Z, np.nan); ix = np.where(ok_site)[0]; n = len(ix)
    for c in range(Z.shape[1]): Q[ix, c] = norm.ppf((rankdata(Z[ix, c]) - 0.5) / n)
    for j, s in enumerate(sites):
        r = et.loc[s]; x = X[s]; meas = ~np.isnan(x); tp = TP[r.host]; it = INT(tp); o = dict(tissue=t, site=s, host=r.host, lead=r.lead, block=r.block, stratum=r.stratum, zero_share=r.zero_share, edqtl_slope=r.edqtl_slope, a=r.host_sa_eqtl_slope, opp=r.opp,
                 n=len(x), n_missing=int((~meas).sum()), n_zero=int((meas & (x == 0)).sum()), n_edit=int((meas & (x > 0)).sum()))
        if ok_site[j]:
            o["r_z"] = pear(Z[j], it); o["r_q"] = pear(Q[j], it)
            tc_ = tp - tp.mean(); q = Q[j] - Q[j].mean(); res = q - ((tc_ * q).sum() / (tc_ ** 2).sum()) * tc_ if np.ptp(tp) > 0 else q
            o["r_qreg"] = pear(res, it)
            zm = meas & (x == 0)                                           # where the correlation comes from: contribution of zero, edited and unmeasured samples to r_z
            zz = (Z[j] - Z[j].mean()) / Z[j].std(); ii = (it - it.mean()) / it.std(); o["r_z_part_zero"] = float((zz[zm] * ii[zm]).sum() / len(x)); o["r_z_part_edited"] = float((zz[meas & (x > 0)] * ii[meas & (x > 0)]).sum() / len(x)); o["r_z_part_unmeasured"] = float((zz[~meas] * ii[~meas]).sum() / len(x))
        rows.append(o)
    print(t, "pairs", len(sites), "kept", int(ok_site.sum()), flush=True)
P = pd.DataFrame(rows); P["cls"] = np.where(P.stratum == "median_zero", "rarely_edited", "other"); P["Z"] = np.where(P.zero_share < 0.5, "Z1", np.where(P.zero_share < 0.8, "Z2", np.where(P.zero_share < 0.95, "Z3", "Z4")))
P.to_csv(os.path.join(A8, "8b_per_pair.tsv"), sep="\t", index=False, float_format="%.10g"); R["counts"] = cnt | dict(entering_pairs=len(P), rarely_edited=int((P.cls == "rarely_edited").sum()), other=int((P.cls == "other").sum()))
def out(x, col):
    y = x[x[col].notna() & (x[col] != 0)].copy()
    if len(y) == 0: return dict(pairs_in=0)
    y["pred"] = y[col] * y.a; obs_opp = y.opp.values.copy(); y["opp"] = (np.sign(y.pred) == np.sign(y.edqtl_slope)).astype(int); u = units(y, ["host", "tissue"]); ratio = y.edqtl_slope / y.pred
    neg = y[col].values < 0; a_n, a_k = int(neg.sum()), int(obs_opp[neg].sum()); b_n, b_k = int((~neg).sum()), int(obs_opp[~neg].sum())
    sh = lambda k, n: (k / n if n else float("nan")); diff = sh(a_k, a_n) - sh(b_k, b_n)
    return dict(pairs_total=len(x), pairs_in=len(y), pairs_dropped=len(x) - len(y), pairs_agree=int(y.opp.sum()), host_genes=strip(share_ci(u)), ties_dropped=int(u.attrs["ties"]),
                median_observed_over_predicted=float(ratio.median()), median_observed_over_predicted_among_agreeing=float(ratio[y.opp == 1].median()), median_abs_r=float(y[col].abs().median()), median_r=float(y[col].median()),
                prediction_opposite=dict(pairs=a_n, observed_opposite=a_k, share=sh(a_k, a_n)), prediction_same=dict(pairs=b_n, observed_opposite=b_k, share=sh(b_k, b_n)), difference_points=100 * diff,
                discrimination=("TOO FEW" if min(a_n, b_n) < MINN else ("DISCRIMINATES" if diff >= 0.20 else "DOES NOT DISCRIMINATE")), always_opposite_right=float(obs_opp.mean()))
for col, name in [("r_z", "main_zscore"), ("r_q", "supp1_plus_per_sample_normal_transform"), ("r_qreg", "supp2_plus_expression_regressed_out")]:
    b = {cls: out(P[P.cls == cls], col) for cls in ("rarely_edited", "other")}; hg = b["rarely_edited"]["host_genes"]
    b["label"] = "TOO FEW" if hg["n"] < MINN else ("PREDICTS DIRECTION" if hg["share"] >= 0.80 else "label not met"); b["by_band"] = {z: out(P[P.Z == z], col) for z in ("Z1", "Z2", "Z3", "Z4")}; R[name] = b
x = P[P.cls == "rarely_edited"]; R["where_r_comes_from_rarely_edited"] = dict(mean_r=float(x.r_z.mean()), from_zero_samples=float(x.r_z_part_zero.mean()), from_samples_with_an_edited_read=float(x.r_z_part_edited.mean()), from_unmeasured_samples=float(x.r_z_part_unmeasured.mean()))
EX = [("TNFRSF14", "Pancreas", "chr1_2561775"), ("MYOZ1", "Heart-Atrial-Appendage", "chr10_73637911"), ("TRAP1", "Adipose-Subcutaneous", "chr16_3678761")]; ex = []
for g, t, s in EX:
    q = P[(P.tissue == t) & (P.site == s)]; assert len(q) == 1; q = q.iloc[0]
    ex.append(dict(gene=g, tissue=t, site=s, samples=int(q.n), zero=int(q.n_zero), with_edited_read=int(q.n_edit), below_20_reads=int(q.n_missing), r=float(q.r_z), eqtl_slope=float(q.a), predicted_slope=float(q.r_z * q.a), observed_slope=float(q.edqtl_slope),
                   observed_over_predicted=float(q.edqtl_slope / (q.r_z * q.a)), directions_agree=bool(np.sign(q.r_z * q.a) == np.sign(q.edqtl_slope)), r_with_second_step=float(q.r_q), r_with_expression_regressed=float(q.r_qreg)))
R["examples"] = ex
dflt = lambda o: o.item() if hasattr(o, "item") else str(o)
json.dump(R, open(os.path.join(A8, "results_8b.json"), "w"), indent=1, default=dflt); print(R["counts"])
for name in ["main_zscore", "supp1_plus_per_sample_normal_transform", "supp2_plus_expression_regressed_out"]:
    b = R[name]; print("==", name, b["label"])
    for cls in ("rarely_edited", "other"):
        o = b[cls]; print("  ", cls, fmt(o["host_genes"]), "| pairs", o["pairs_agree"], "/", o["pairs_in"], "| ratio", round(o["median_observed_over_predicted"], 3), "| med r", round(o["median_r"], 3), "| pred opp", o["prediction_opposite"], "| pred same", o["prediction_same"], "|", o["discrimination"], "| always-opp", round(o["always_opposite_right"], 3))
    for z, o in b["by_band"].items(): print("     ", z, fmt(o["host_genes"]), "| pred opp", o["prediction_opposite"]["observed_opposite"], "/", o["prediction_opposite"]["pairs"], "| pred same", o["prediction_same"]["observed_opposite"], "/", o["prediction_same"]["pairs"])
print(R["where_r_comes_from_rarely_edited"]); print(json.dumps(ex, indent=0, default=dflt))
