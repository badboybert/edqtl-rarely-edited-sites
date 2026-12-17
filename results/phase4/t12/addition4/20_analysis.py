# Author: Bertrand Chin-Ming Tan
# Addition 4 analysis (PLAN.md 23:30, approved with all-reads depth as the only source). First analysis, Python.
# Inputs: depth checkpoints (10_fetch.py), editing-level matrices, host-gene TPM, T12 extraction tables (host, median, block).
# Run: python -X utf8 -I -u results/phase4/t12/addition4/20_analysis.py
import os, sys, gzip, json, tarfile
import numpy as np, pandas as pd
from scipy.stats import spearmanr
HERE = os.path.dirname(os.path.abspath(__file__)); T = os.path.abspath(os.path.join(HERE, ".."))
A4 = HERE; sys.path.insert(0, os.path.join(T, "run")); from common import *; HERE = A4; T = os.path.abspath(os.path.join(HERE, ".."))
TIS = ["Adipose-Subcutaneous", "Pancreas", "Heart-Atrial-Appendage", "Whole-Blood"]
TPMDIRS = [os.path.join(ROOT, "results", "phase4", "t9_measurement", "downloads"), os.path.join(ROOT, "results", "phase4", "t11", "A2_expression_adjustment", "downloads")]
mt = tarfile.open(os.path.join(ROOT, "data", "edqtl", "phenotype_matrices.SUBSET-editing-levels-only.DO-NOT-USE-for-presence-absence.tar"))
d = load_sites(); e = entering(d[d.tissue.isin(TIS)], "host_sa"); R = {}; PAIRS = []; VALS = []; AGREE = []; EXS = {}
EXAMPLES = {("chr16_3678761", "Adipose-Subcutaneous"): "TRAP1", ("chr1_2561775", "Pancreas"): "TNFRSF14", ("chr10_73637911", "Heart-Atrial-Appendage"): "MYOZ1"}
lost = {}
for t in TIS:
    od = os.path.join(HERE, "depth", t); sites = open(os.path.join(od, "_sites.txt"), encoding="utf-8").read().split()
    et = e[e.tissue == t].set_index("site"); assert set(et.index) == set(sites), (t, len(et), len(sites))
    f = gzip.open(mt.extractfile(t + ".20cov.60samps.txt.gz"), "rt"); cols = f.readline().rstrip("\n").split("\t")[1:]
    have = [c for c in cols if os.path.exists(os.path.join(od, c + ".npy"))]; lost[t] = dict(matrix_samples=len(cols), samples_with_depth=len(have))
    ci = np.array([cols.index(c) for c in have]); want = {"%s_%d" % (s.split("_")[0], int(s.split("_")[1]) - 1): s for s in sites}; X = {}
    for ln in f:
        k = ln[:ln.index("\t")]
        if k in want: X[want[k]] = np.array([float(z) if z != "NA" else np.nan for z in ln.rstrip("\n").split("\t")[1:]])[ci]
    assert len(X) == len(sites)
    D = np.vstack([np.load(os.path.join(od, c + ".npy")) for c in have]).astype(float)      # samples x sites
    fn = "gene_tpm_2017-06-05_v8_%s.gct.gz" % t.lower().replace("-", "_"); fp = [os.path.join(x, fn) for x in TPMDIRS if os.path.exists(os.path.join(x, fn))][0]; hosts = set(et.host); TP = {}
    with gzip.open(fp, "rt") as g:
        g.readline(); g.readline(); tc = g.readline().rstrip("\n").split("\t"); pos = {c: i for i, c in enumerate(tc[3:])}; ti = np.array([pos[c] for c in have])
        for ln in g:
            a = ln.split("\t", 3); gid = a[1].split(".")[0]
            if gid in hosts and "_PAR_Y" not in a[1]: TP[gid] = np.array(a[3].rstrip("\n").split("\t"), dtype=float)[ti]
    for j, s in enumerate(sites):
        r = et.loc[s]; x = X[s]; dep = D[:, j]; meas = ~np.isnan(x); nz = meas & (x > 0); tp = TP.get(r.host)
        rho = np.nan
        if tp is not None and meas.sum() >= 10 and np.std(dep[meas]) > 0 and np.std(tp[meas]) > 0: rho = spearmanr(dep[meas], tp[meas]).statistic
        rho_rd = np.nan
        if nz.sum() >= 10 and np.std(x[nz]) > 0 and np.std(dep[nz]) > 0: rho_rd = spearmanr(x[nz], dep[nz]).statistic
        prod = x[nz] * dep[nz]
        PAIRS.append(dict(tissue=t, site=s, host=r.host, stratum=r.stratum, block=r.block, n_measured=int(meas.sum()), n_nonzero=int(nz.sum()), rho_depth_tpm=rho, rho_ratio_depth=rho_rd,
                          n_prod=len(prod), n_prod_le25=int(((prod > 0) & (prod <= 2.5)).sum()), n_prod_zero=int((prod == 0).sum()), n_prod_le25_literal=int((prod <= 2.5).sum()),
                          median_depth_measured=float(np.median(dep[meas])) if meas.any() else np.nan))
        AGREE.append((t, r.stratum, int(meas.sum()), int((dep[meas] >= 20).sum()), int((~meas).sum()), int((dep[~meas] < 20).sum())))
        if (s, t) in EXAMPLES:
            zr = meas & (x == 0)
            EXS[EXAMPLES[(s, t)]] = dict(site=s, tissue=t, samples=len(have), measured=int(meas.sum()), zero=int(zr.sum()), nonzero=int(nz.sum()), missing=int((~meas).sum()),
                median_depth_zero=float(np.median(dep[zr])) if zr.any() else None, median_depth_nonzero=float(np.median(dep[nz])) if nz.any() else None,
                median_depth_missing=float(np.median(dep[~meas])) if (~meas).any() else None, rho_depth_tpm=float(rho), n_products=len(prod),
                products_le25=int(((prod > 0) & (prod <= 2.5)).sum()), products_zero=int((prod == 0).sum()), median_product=float(np.median(prod)) if len(prod) else None,
                rho_ratio_depth=None if np.isnan(rho_rd) else float(rho_rd))
    print(t, "pairs", len(sites), "samples", len(have), flush=True)
P = pd.DataFrame(PAIRS); P.to_csv(os.path.join(HERE, "per_pair.tsv"), sep="\t", index=False)
def host_block(x):
    bl = x.groupby(["host", "block"]).size().reset_index(name="c").sort_values(["c", "block"], ascending=[False, True]).drop_duplicates("host"); return bl[["host", "block"]]
# ---------------- output 1 ----------------
o1 = {}
for st in ["median_zero", "median_above_zero"]:
    x = P[(P.stratum == st) & P.rho_depth_tpm.notna()]; hg = x.groupby("host").agg(med=("rho_depth_tpm", "median")).reset_index().merge(host_block(x), on="host"); hg["vote"] = (hg.med > 0).astype(int)
    r = strip(share_ci(hg)); pp = x[["block"]].copy(); pp["vote"] = (x.rho_depth_tpm > 0).astype(int).values; rp = strip(share_ci(pp))
    o1[st] = dict(host_genes=r, pairs=rp, median_of_host_gene_medians=float(hg.med.median()), median_rho_pairs=float(x.rho_depth_tpm.median()), pairs_in_stratum=int((P.stratum == st).sum()),
                  pairs_with_undefined_correlation=int(((P.stratum == st) & P.rho_depth_tpm.isna()).sum()),
                  label=("DEPTH RISES WITH EXPRESSION" if r["n"] >= MINN and r["share"] >= 0.80 else "no label"),
                  by_tissue={t: dict(k=int((x[x.tissue == t].rho_depth_tpm > 0).sum()), n=int((x.tissue == t).sum())) for t in TIS})
R["output1_depth_and_expression"] = o1
# ---------------- output 2 ----------------
def out2(st, literal=False, min_values=10):
    x = P[(P.stratum == st) & (P.n_prod > 0)]; num = "n_prod_le25_literal" if literal else "n_prod_le25"
    hg = x.groupby("host").agg(n=("n_prod", "sum"), k=(num, "sum")).reset_index(); hg["share"] = hg.k / hg.n; use = hg[hg.n >= (1 if literal else min_values)]
    return dict(values=int(x.n_prod.sum()), values_le25=int(x[num].sum()), overall_share=float(x[num].sum() / x.n_prod.sum()), values_with_zero_product=int(x.n_prod_zero.sum()),
                host_genes=len(use), host_genes_below_minimum=int(len(hg) - len(use)), median_share_over_host_genes=float(use.share.median()),
                quartiles_over_host_genes=[float(use.share.quantile(q)) for q in (0.25, 0.75)], host_genes_with_share_ge_0_70=int((use.share >= 0.70).sum()),
                label=("ONE OR TWO READS" if len(use) >= MINN and use.share.median() >= 0.70 else "no label"))
R["output2_implied_edited_reads"] = dict(median_zero=out2("median_zero"), median_above_zero_reference=out2("median_above_zero"))
R["output2_literal_reading"] = dict(median_zero=out2("median_zero", True), median_above_zero_reference=out2("median_above_zero", True))
# ---------------- supplementary ----------------
x = P[(P.stratum == "median_zero") & P.rho_ratio_depth.notna()]; pp = x[["block"]].copy(); pp["vote"] = (x.rho_ratio_depth < 0).astype(int).values
hg = x.groupby("host").agg(med=("rho_ratio_depth", "median")).reset_index().merge(host_block(x), on="host"); hg["vote"] = (hg.med < 0).astype(int)
R["supp_ratio_against_depth_median_zero"] = dict(pairs_negative=strip(share_ci(pp)), host_genes_negative=strip(share_ci(hg)), median_rho_pairs=float(x.rho_ratio_depth.median()))
A = pd.DataFrame(AGREE, columns=["tissue", "stratum", "meas", "meas_ge20", "miss", "miss_lt20"])
def ag(z): return dict(measured_records=int(z.meas.sum()), measured_with_depth_ge_20=int(z.meas_ge20.sum()), share_measured_ge_20=float(z.meas_ge20.sum() / z.meas.sum()),
                       missing_records=int(z.miss.sum()), missing_with_depth_lt_20=int(z.miss_lt20.sum()), share_missing_lt_20=float(z.miss_lt20.sum() / z.miss.sum()) if z.miss.sum() else None)
R["supp_threshold_agreement"] = dict(all=ag(A), by_tissue={t: ag(A[A.tissue == t]) for t in TIS}, by_stratum={s: ag(A[A.stratum == s]) for s in ["median_zero", "median_above_zero"]})
R["supp_examples"] = EXS; R["counts"] = dict(pairs=len(P), by_tissue=P.tissue.value_counts().to_dict(), by_stratum=P.stratum.value_counts().to_dict(), samples=lost,
                                             host_genes=int(P.host.nunique()), blocks=int(P.block.nunique()))
dflt = lambda o: o.item() if hasattr(o, "item") else str(o)
json.dump(R, open(os.path.join(HERE, "results.json"), "w"), indent=1, default=dflt); print(json.dumps(R, indent=1, default=dflt))
