# Author: Bertrand Chin-Ming Tan
# T12 Addition 8c (addition8/PLAN.md): simulation with the published steps in full. Resumable: one checkpoint per seed.
# Run: python -X utf8 -I -u results/phase4/t12/addition8/30_8c.py
import os, json, time
import numpy as np, pandas as pd
from scipy.stats import rankdata, norm, t as tdist
A8 = os.path.dirname(os.path.abspath(__file__)); CK = os.path.join(A8, "ckpt_8c"); os.makedirs(CK, exist_ok=True)
N, PER, LEVELS, SEEDS = 400, 1000, [0.0, 0.0004, 0.002, 0.005, 0.02, 0.10, 0.30], list(range(20261201, 20261211))
def INTm(y): return norm.ppf((rankdata(y, axis=1) - 0.375) / (y.shape[1] + 0.25))
def slope_p(y, g):
    gc = g - g.mean(1, keepdims=True); yc = y - y.mean(1, keepdims=True); sxx = (gc ** 2).sum(1); b = (gc * yc).sum(1) / sxx; res = yc - b[:, None] * gc
    se = np.sqrt((res ** 2).sum(1) / (y.shape[1] - 2) / sxx); return b, 2 * tdist.sf(np.abs(b / se), y.shape[1] - 2)
def one(seed):
    rng = np.random.default_rng(seed); S = PER * len(LEVELS); lev = np.repeat(LEVELS, PER)
    G = rng.binomial(2, 0.25, size=(S, N)).astype(float)
    while (G.std(1) == 0).any(): bad = G.std(1) == 0; G[bad] = rng.binomial(2, 0.25, size=(int(bad.sum()), N))
    T = np.exp(0.25 * G + rng.normal(0, 0.5, size=G.shape)); mu = 40 * T / np.median(T, axis=1, keepdims=True)
    D = rng.negative_binomial(5, 5 / (5 + mu)); K = rng.binomial(D, lev[:, None]); meas = D >= 20
    nm = meas.sum(1); f60 = nm >= 60; f40 = (~meas).sum(1) <= 0.4 * N
    v = np.where(meas, (K + 0.5) / (D + 0.5), np.nan); cntm = np.maximum(nm, 1); mean = np.where(nm > 0, np.where(meas, v, 0.0).sum(1) / cntm, np.nan)      # site mean of the measured values
    v = np.where(meas, v, mean[:, None]); sd = v.std(1); fsd = sd >= 0.005; keep = f60 & f40 & fsd
    zero_share = np.where(nm > 0, ((K == 0) & meas).sum(1) / np.maximum(nm, 1), np.nan); allzero = ((K == 0) | ~meas).all(1)
    ix = np.where(keep)[0]; Z = (v[ix] - v[ix].mean(1, keepdims=True)) / sd[ix][:, None]
    Q = norm.ppf((rankdata(Z, axis=0) - 0.5) / len(ix))                                   # each sample across the kept sites of the tissue
    be, _ = slope_p(INTm(T[ix]), G[ix]); out = []
    Tc = T[ix] - T[ix].mean(1, keepdims=True); qc = Q - Q.mean(1, keepdims=True); QB = qc - ((Tc * qc).sum(1) / (Tc ** 2).sum(1))[:, None] * Tc
    for run, Y in (("A", Q), ("B", QB)):
        b, p = slope_p(Y, G[ix]); sig = p < 1e-5; opp = np.sign(b) != np.sign(be)
        for L in LEVELS:
            a = lev == L; ai = lev[ix] == L
            out.append(dict(seed=seed, run=run, level=L, sites=int(a.sum()), dropped_under_60_measured=int((a & ~f60).sum()), dropped_over_40pct_unmeasured=int((a & f60 & ~f40).sum()), dropped_sd_under_0005=int((a & f60 & f40 & ~fsd).sum()),
                            kept=int(ai.sum()), kept_all_zero=int((allzero[ix] & ai).sum()), significant=int((sig & ai).sum()), significant_opposite=int((sig & opp & ai).sum()), opposite_all_kept=int((opp & ai).sum()),
                            zero_share_mean=float(np.nanmean(zero_share[a])), unmeasured_share_mean=float((~meas[a]).mean()), significant_among_all_zero=int((sig & ai & allzero[ix]).sum()), significant_opposite_among_all_zero=int((sig & opp & ai & allzero[ix]).sum())))
    return out
rows = []
for s in SEEDS:
    fp = os.path.join(CK, "%d.json" % s)
    if not os.path.exists(fp):
        t0 = time.time(); o = one(s); json.dump(o, open(fp + ".tmp", "w")); os.replace(fp + ".tmp", fp); print(time.strftime("%H:%M:%S"), "seed", s, "done", round(time.time() - t0, 1), "s", flush=True)
    rows += json.load(open(fp))
X = pd.DataFrame(rows); assert len(X) == len(SEEDS) * 2 * len(LEVELS); X.to_csv(os.path.join(A8, "8c_by_seed.tsv"), sep="\t", index=False)
X["yield"] = X.significant / X.kept.where(X.kept > 0); X["oppshare"] = X.significant_opposite / X.significant.where(X.significant > 0)
g = X.groupby(["run", "level"]); P = g[["sites", "dropped_under_60_measured", "dropped_over_40pct_unmeasured", "dropped_sd_under_0005", "kept", "kept_all_zero", "significant", "significant_opposite", "opposite_all_kept", "significant_among_all_zero", "significant_opposite_among_all_zero"]].sum().reset_index()
P["yield_share"] = P.significant / P.kept.where(P.kept > 0); P["opposite_share"] = P.significant_opposite / P.significant.where(P.significant > 0); P["opposite_share_all_kept"] = P.opposite_all_kept / P.kept.where(P.kept > 0)
P = P.merge(g.agg(yield_min=("yield", "min"), yield_max=("yield", "max"), opp_min=("oppshare", "min"), opp_max=("oppshare", "max"), zero_share=("zero_share_mean", "mean"), unmeasured_share=("unmeasured_share_mean", "mean")).reset_index(), on=["run", "level"])
P.to_csv(os.path.join(A8, "8c_pooled.tsv"), sep="\t", index=False)
def label(run):
    q = P[P.run == run].set_index("level"); fail = []
    for L in (0.0, 0.0004):
        r = q.loc[L]
        if r.significant < 100: fail.append("level %g: only %d significant" % (L, r.significant))
        elif r.opposite_share < 0.85: fail.append("level %g: opposite %.1f%%" % (L, 100 * r.opposite_share))
    r = q.loc[0.30]; ok30 = (r.significant >= 100 and r.opposite_share < 0.60) or (r.significant < 100 and r.yield_share < 0.001)
    if not ok30: fail.append("level 0.30: excess (%d significant, opposite %s, yield %.2f%%)" % (r.significant, "n/a" if r.significant == 0 else "%.1f%%" % (100 * r.opposite_share), 100 * r.yield_share))
    return ("REPRODUCED" if not fail else "NOT REPRODUCED"), fail
R = dict(settings=dict(samples=N, sites_per_level_per_tissue=PER, levels=LEVELS, seeds=SEEDS), run_A=dict(zip(("label", "failed"), label("A"))), run_B=dict(zip(("label", "failed"), label("B"))), pooled=P.to_dict("records"))
json.dump(R, open(os.path.join(A8, "results_8c.json"), "w"), indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
pd.set_option("display.width", 260); pd.set_option("display.max_columns", 40)
print(P[["run", "level", "kept", "kept_all_zero", "dropped_sd_under_0005", "dropped_over_40pct_unmeasured", "significant", "significant_opposite", "yield_share", "opposite_share", "opp_min", "opp_max", "opposite_share_all_kept", "zero_share", "significant_among_all_zero", "significant_opposite_among_all_zero"]].round(4).to_string(index=False))
print("A:", R["run_A"]); print("B:", R["run_B"])
