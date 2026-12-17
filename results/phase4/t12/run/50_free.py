# Author: Bertrand Chin-Ming Tan
# T12 free computation (free_computation/PLAN.md). First analysis, Python. Reads only t11/A6_coloc_call_pilot/work/harm_<Tissue>.tsv
# and the site medians of the T12 extraction.
# Run: python -X utf8 -I -u results/phase4/t12/run/50_free.py
import os, sys, json
import numpy as np, pandas as pd
from scipy.stats import spearmanr, pearsonr, mannwhitneyu
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *
OUT = os.path.join(ROOT, "results", "phase4", "t12", "free_computation"); W = os.path.join(ROOT, "results", "phase4", "t11", "A6_coloc_call_pilot", "work")
d = load_sites(); med = {(r.site, r.tissue): r.median for r in d[d.in_matrix == 1][["site", "tissue", "median"]].itertuples()}
rows = []
for t in ["Artery-Aorta", "Pancreas", "Whole-Blood"]:
    h = pd.read_csv(os.path.join(W, "harm_%s.tsv" % t), sep="\t")
    h = h[(h.e_se > 0) & (h.q_se > 0)].copy(); h["ze"] = h.e_beta / h.e_se; h["zq"] = h.q_beta / h.q_se
    for (s, g), x in h.groupby(["editing_site", "host"]):
        m = med.get((s, t)); assert m is not None and not np.isnan(m), (s, t)
        rows.append(dict(tissue=t, site=s, host=g, n_variants=len(x), median=m, stratum="median_zero" if m == 0 else "median_above_zero",
                         spearman=spearmanr(x.ze, x.zq).statistic, pearson=pearsonr(x.ze, x.zq).statistic))
p = pd.DataFrame(rows); p.to_csv(os.path.join(OUT, "per_pair.tsv"), sep="\t", index=False); assert len(p) == 206, len(p)
def summ(pp, col):
    hz = pp[pp.stratum == "median_zero"].groupby("host")[col].median(); ha = pp[pp.stratum == "median_above_zero"].groupby("host")[col].median()
    u = mannwhitneyu(hz, ha, alternative="less"); mz, ma = float(hz.median()), float(ha.median())
    return dict(pairs_zero=int((pp.stratum == "median_zero").sum()), pairs_above=int((pp.stratum == "median_above_zero").sum()), host_genes_zero=len(hz), host_genes_above=len(ha),
                median_zero_stratum=mz, median_above_zero_stratum=ma, host_genes_zero_negative=int((hz < 0).sum()), host_genes_above_negative=int((ha < 0).sum()),
                rank_sum_U=float(u.statistic), p_one_sided=float(u.pvalue), category="MIRRORS" if (mz < 0 and mz < ma and u.pvalue < 0.05) else "DOES NOT MIRROR")
both = set(p[p.stratum == "median_zero"].host) & set(p[p.stratum == "median_above_zero"].host)
R = dict(main_spearman=summ(p, "spearman"), without_host_genes_in_both_strata=summ(p[~p.host.isin(both)], "spearman"), pearson=summ(p, "pearson"),
         host_genes_in_both_strata=len(both), variants_per_pair_min=int(p.n_variants.min()))
json.dump(R, open(os.path.join(OUT, "results.json"), "w"), indent=1); print(json.dumps(R, indent=1))
