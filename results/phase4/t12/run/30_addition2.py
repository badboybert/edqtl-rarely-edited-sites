# Author: Bertrand Chin-Ming Tan
# T12 Addition 2 (addition2/PLAN.md with Amendment 1). First analysis, Python. Nine tissues, strand-aware host.
# Run: python -X utf8 -I -u results/phase4/t12/run/30_addition2.py
import os, sys, json
import numpy as np, pandas as pd
from scipy.stats import rankdata, norm, t as tdist
import statsmodels.api as sm
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *

OUT = os.path.join(ROOT, "results", "phase4", "t12", "addition2"); R = {}
d = load_sites(); e = entering(d[d.nine], "host_sa")
def zband(z): return np.where(z < 0.5, "Z1", np.where(z < 0.8, "Z2", np.where(z < 0.95, "Z3", "Z4")))
def mband(m): return np.where(m < 0.05, "M1", np.where(m <= 0.30, "M2", "M3"))
e["Z"] = zband(e.zero_share.values); e["M"] = mband(e.missing_frac.values)
R["counts"] = dict(entering_pairs=len(e), region=e.region.value_counts().to_dict(), region_detail=e.region_detail.value_counts().to_dict(),
                   median_zero=int((e.stratum == "median_zero").sum()), site_from_strand_step=int((e.in_existing_table == "N").sum()),
                   dropped_zero_slope=e.attrs["dropped_zero_slope"],
                   Z1_pairs_with_median_zero=int(((e.Z == "Z1") & (e.stratum == "median_zero")).sum()),
                   Z2to4_pairs_with_median_above_zero=int(((e.Z != "Z1") & (e.stratum != "median_zero")).sum()))

def cell(x): return strip(share_ci(units(x, ["host", "tissue"]))) | dict(pairs=len(x), pair_opp=int(x.opp.sum()))
# ---------------- (a) grid ----------------
grid = {}; REG = ["exonic", "intronic"]; ZB = ["Z1", "Z2", "Z3", "Z4"]
for r in REG:
    for zb in ZB: grid[r + "|" + zb] = cell(e[(e.region == r) & (e.Z == zb)])
R["a_grid"] = grid
ok = all(grid[r + "|" + zb]["n"] >= MINN for r in REG for zb in ZB)
S = lambda r, zb: grid[r + "|" + zb]["share"]
if not ok: cat = "UNRESOLVED (a cell has too few units)"
else:
    fz = all(S(r, "Z1") <= 0.60 and S(r, "Z4") >= 0.80 for r in REG) and all(abs(S("exonic", zb) - S("intronic", zb)) < 0.10 for zb in ZB)
    fr = all(min(S("exonic", zb), S("intronic", zb)) <= 0.60 and max(S("exonic", zb), S("intronic", zb)) >= 0.80 for zb in ZB) and all(abs(S(r, "Z1") - S(r, "Z4")) < 0.10 for r in REG)
    cat = "FOLLOWS ZERO SHARE" if fz else ("FOLLOWS REGION" if fr else "UNRESOLVED")
R["a_category"] = cat
R["a_region_gap_by_band"] = {zb: (S("exonic", zb) - S("intronic", zb)) for zb in ZB}
fi = cell(e[(e.stratum == "median_zero") & (e.missing_frac < 0.05)])
R["filling_in"] = fi | dict(category=("TOO FEW" if fi["n"] < MINN else ("FILLING-IN EXCLUDED" if fi["share"] >= 0.80 else "NOT EXCLUDED")))
R["grid_three_way"] = {r + "|" + zb + "|" + mb: cell(e[(e.region == r) & (e.Z == zb) & (e.M == mb)]) for r in REG for zb in ZB for mb in ["M1", "M2", "M3"]}
R["by_region_detail"] = {k + "|" + zb: cell(e[(e.region_detail == k) & (e.Z == zb)]) for k in sorted(e.region_detail.unique()) for zb in ZB}
R["other_regions"] = {k: cell(e[e.region == k]) for k in sorted(e.region.unique()) if k not in REG}

# ---------------- (b) non-zero ratio against host TPM ----------------
z = e[e.stratum == "median_zero"].copy(); MINNZ = 10
z["meets"] = (z.n_nonzero_with_tpm >= MINNZ) & z.rho_nonzero_tpm.notna()
R["b_minimum_by_band"] = {zb: dict(pairs_meeting=int(((z.Z == zb) & z.meets).sum()), pairs_not_meeting=int(((z.Z == zb) & ~z.meets).sum()),
                                   host_genes_meeting=int(z[(z.Z == zb) & z.meets].host.nunique()), host_genes_not_meeting=int(len(set(z[z.Z == zb].host) - set(z[(z.Z == zb) & z.meets].host))))
                          for zb in ["Z1", "Z2", "Z3", "Z4"]}
R["b_minimum_total"] = dict(pairs_meeting=int(z.meets.sum()), pairs_not_meeting=int((~z.meets).sum()), host_genes_meeting=int(z[z.meets].host.nunique()),
                            host_genes_median_zero_all=int(z.host.nunique()), met_n_but_correlation_undefined=int(((z.n_nonzero_with_tpm >= MINNZ) & z.rho_nonzero_tpm.isna()).sum()))
def bpart(x):
    p = x[["tissue", "site", "block"]].copy(); p["vote"] = (x.rho_nonzero_tpm < 0).astype(int).values
    hg = x.groupby("host").agg(med=("rho_nonzero_tpm", "median")).reset_index()
    bl = x.groupby(["host", "block"]).size().reset_index(name="c").sort_values(["c", "block"], ascending=[False, True]).drop_duplicates("host")
    hg = hg.merge(bl[["host", "block"]], on="host"); hg["vote"] = (hg.med < 0).astype(int)
    return dict(pairs=strip(share_ci(p)), host_genes=strip(share_ci(hg)), median_rho_pairs=float(x.rho_nonzero_tpm.median()), median_of_host_gene_medians=float(hg.med.median()))
b = bpart(z[z.meets]); hs = b["host_genes"]
b["category"] = "TOO FEW" if hs["n"] < MINN else ("RATIO FALLS WITH EXPRESSION" if hs["share"] >= 0.80 else ("NO SUCH RELATION" if hs["share"] <= 0.60 else "INTERMEDIATE"))
R["b"] = b
ab = e[(e.stratum != "median_zero") & (e.n_nonzero_with_tpm >= MINNZ) & e.rho_nonzero_tpm.notna()]
R["b_median_above_zero_reference"] = bpart(ab)

# ---------------- model (table only) ----------------
m = e[e.region.isin(REG)].copy()
X = pd.DataFrame(dict(zero_share=m.zero_share, missing_frac=m.missing_frac, intronic=(m.region == "intronic").astype(float), log10_dist=np.log10(m.lead_dist.abs() + 1)))
fit = sm.Logit(m.opp.values, sm.add_constant(X)).fit(disp=0, cov_type="cluster", cov_kwds={"groups": pd.factorize(m.block)[0], "use_correction": True})
R["model"] = dict(n=int(len(m)), blocks=int(m.block.nunique()), terms={k: dict(log_or=float(fit.params[k]), se=float(fit.bse[k]), OR=float(np.exp(fit.params[k])),
                  lo=float(np.exp(fit.params[k] - 1.96 * fit.bse[k])), hi=float(np.exp(fit.params[k] + 1.96 * fit.bse[k])), p=float(fit.pvalues[k])) for k in fit.params.index})

# ---------------- (c) simulation ----------------
def simulate(p_edit, seed, nrep=20000, n=400, chunk=2000):
    rng = np.random.default_rng(seed); ZERO = ["clip_0.001", "offset_0.01", "depth_dependent"]; FILL = ["mean", "median"]; NORM = ["zscore", "rank_normal"]
    acc = {(a, b, c): dict(kept=0, sig=0, sig_opp=0, opp=0) for a in ZERO for b in FILL for c in NORM}; tot = 0; share_missing = []; share_zero = []
    def INT(y): return norm.ppf((rankdata(y, axis=1) - 0.375) / (y.shape[1] + 0.25))
    def slope_p(y, g):
        gc = g - g.mean(1, keepdims=True); yc = y - y.mean(1, keepdims=True)
        sxx = (gc ** 2).sum(1); b = (gc * yc).sum(1) / sxx; res = yc - b[:, None] * gc
        se = np.sqrt((res ** 2).sum(1) / (y.shape[1] - 2) / sxx); tt = b / se
        return b, 2 * tdist.sf(np.abs(tt), y.shape[1] - 2)
    while tot < nrep:
        G = rng.binomial(2, 0.25, size=(chunk, n)).astype(float); G = G[G.std(1) > 0]
        T = np.exp(0.25 * G + rng.normal(0, 0.5, size=G.shape)); mu = 40 * T / np.median(T, axis=1, keepdims=True)
        D = rng.negative_binomial(5, 5 / (5 + mu)); K = rng.binomial(D, p_edit); meas = D >= 20
        with np.errstate(invalid="ignore", divide="ignore"): r = np.where(meas, np.round(K / np.maximum(D, 1), 3), np.nan)
        keep = (meas.sum(1) >= 60) & (np.nanstd(r, axis=1) > 0)
        G, T, D, K, meas, r = G[keep], T[keep], D[keep], K[keep], meas[keep], r[keep]; tot += chunk
        share_missing.append((~meas).mean()); share_zero.append((r == 0).sum() / meas.sum())   # among measured samples (first run divided by all samples)
        be, _ = slope_p(INT(T), G)
        Tc = T - T.mean(1, keepdims=True)
        for a in ZERO:
            if a == "clip_0.001": v = np.clip(r, 0.001, 0.999)
            elif a == "offset_0.01": v = (r + 0.01) / 1.02
            else: v = np.where(meas, (K + 0.5) / (D + 1.0), np.nan)
            for b_ in FILL:
                f = np.nanmean(v, axis=1, keepdims=True) if b_ == "mean" else np.nanmedian(v, axis=1, keepdims=True)
                y = np.where(meas, v, f); y = np.log(y / (1 - y))
                yc = y - y.mean(1, keepdims=True); y = yc - ((Tc * yc).sum(1) / (Tc ** 2).sum(1))[:, None] * Tc      # host TPM regressed out
                for c in NORM:
                    sd = y.std(1, ddof=1); okv = sd > 0
                    yy = (y[okv] / sd[okv][:, None]) if c == "zscore" else INT(y[okv])
                    bb, pp = slope_p(yy, G[okv]); opp = np.sign(bb) != np.sign(be[okv]); sg = pp < 1e-5
                    A = acc[(a, b_, c)]; A["kept"] += int(okv.sum()); A["sig"] += int(sg.sum()); A["sig_opp"] += int((sg & opp).sum()); A["opp"] += int(opp.sum())
    out = {}
    for k, A in acc.items():
        out["|".join(k)] = dict(replicates_kept=A["kept"], reached=A["sig"], share_reaching=A["sig"] / A["kept"] if A["kept"] else float("nan"),
                                opposite_among_reaching=A["sig_opp"], opposite_share_among_reaching=(A["sig_opp"] / A["sig"] if A["sig"] else float("nan")),
                                opposite_share_all_replicates=A["opp"] / A["kept"] if A["kept"] else float("nan"),
                                status=("too few" if A["sig"] < 100 else ("reproduced" if A["sig_opp"] / A["sig"] >= 0.85 else "not reproduced")))
    return out, dict(replicates_drawn=tot, mean_share_of_samples_below_20_reads=float(np.mean(share_missing)), mean_zero_share_among_measured=float(np.mean(share_zero)))
sim, meta = simulate(0.005, SEED); R["c_simulation_editing_0.005"] = sim; R["c_simulation_meta"] = meta
rep = [k for k, v in sim.items() if v["status"] == "reproduced"]
R["c_category"] = "REPRODUCED" if rep else "NOT REPRODUCED"; R["c_cells_reproduced"] = rep
sim2, meta2 = simulate(0.30, SEED + 1); R["c_simulation_editing_0.30_comparator"] = sim2; R["c_simulation_meta_comparator"] = meta2
dflt = lambda o: o.item() if hasattr(o, "item") else str(o)
json.dump(R, open(os.path.join(OUT, "results.json"), "w"), indent=1, default=dflt); print(json.dumps(R, indent=1, default=dflt))
