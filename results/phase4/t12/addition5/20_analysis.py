# Author: Bertrand Chin-Ming Tan
# T12 Addition 5 (addition5/PLAN.md), step 2: outputs 1 and 2, supplementary rows, simulation row, comparison with T11 A2.
# Run: python -X utf8 -I -u results/phase4/t12/addition5/20_analysis.py
import os, sys, json
import numpy as np, pandas as pd
from scipy.stats import rankdata, norm, t as tdist
A5 = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(A5, "..", "run"))
from common import *
HERE = A5; R = {}
COMBOS = ["%s_%s_%s" % (z, f, n) for z in ("clip", "offset") for f in ("median", "mean") for n in ("rank", "z")]; PRIM = "clip_median_rank"
d = load_sites(); e = entering(d[d.nine], "host_sa")
P = pd.concat([pd.read_csv(os.path.join(A5, "ckpt", t + ".tsv"), sep="\t") for t in NINE], ignore_index=True)
assert len(P) == len(e) and not P.duplicated(["tissue", "site"]).any()
m = e.merge(P, on=["tissue", "site"], how="left", suffixes=("", "_p")); assert m["n"].notna().all()
assert (m.n == m.n_samples).all() and (m.n_missing_p == m.n_missing).all() and (m.n_zero_p == m.n_zero).all()
m["a"] = m.host_sa_eqtl_slope; m["cls"] = np.where(m.stratum == "median_zero", "rarely_edited", "other")
m["Z"] = np.where(m.zero_share < 0.5, "Z1", np.where(m.zero_share < 0.8, "Z2", np.where(m.zero_share < 0.95, "Z3", "Z4")))
R["counts"] = dict(entering_pairs=len(m), rarely_edited=int((m.cls == "rarely_edited").sum()), other=int((m.cls == "other").sum()),
                   host_gene_by_tissue=int(m.groupby(["host", "tissue"]).ngroups))

def unit_block(x, keys):
    bl = x.groupby(keys + ["block"], sort=False).size().reset_index(name="c").sort_values(["c", "block"], ascending=[False, True]).drop_duplicates(keys)
    return bl[keys + ["block"]]
def out1(x, col):
    """Share of host genes within tissue whose median correlation is negative."""
    y = x[x[col].notna()]
    if len(y) == 0: return dict(pairs_in=0)
    u = y.groupby(["host", "tissue"], sort=False)[col].median().reset_index(name="med").merge(unit_block(y, ["host", "tissue"]), on=["host", "tissue"])
    u["vote"] = (u.med < 0).astype(int); pp = y[["block"]].copy(); pp["vote"] = (y[col] < 0).astype(int).values
    return dict(pairs_total=len(x), pairs_in=len(y), pairs_without_value=len(x) - len(y), host_genes=strip(share_ci(u)), pairs=strip(share_ci(pp)),
                median_of_host_gene_values=float(u.med.median()), median_of_pair_values=float(y[col].median()),
                share_of_pairs_at_minus_one=float((y[col] <= -0.999).mean()), share_of_pairs_at_plus_one=float((y[col] >= 0.999).mean()))
def out2(x, col):
    y = x[x[col].notna() & (x[col] != 0)].copy()
    if len(y) == 0: return dict(pairs_in=0)
    y["pred"] = y[col] * y.a; y["opp"] = (np.sign(y.pred) == np.sign(y.edqtl_slope)).astype(int)      # 'opp' reused by units(): 1 = agreement
    u = units(y, ["host", "tissue"]); ratio = y.edqtl_slope / y.pred
    return dict(pairs_total=len(x), pairs_in=len(y), pairs_dropped_r_zero_or_undefined=len(x) - len(y), pairs_agree=int(y.opp.sum()), host_genes=strip(share_ci(u)), ties_dropped=int(u.attrs["ties"]),
                median_observed_over_predicted=float(ratio.median()), median_abs_r=float(y[col].abs().median()), share_r_negative=float((y[col] < 0).mean()),
                median_observed_over_predicted_among_agreeing=float(ratio[y.opp == 1].median()))
def label(o, name): return "TOO FEW" if o["host_genes"]["n"] < MINN else (name if o["host_genes"]["share"] >= 0.80 else "label not met")

for c in COMBOS:
    blk = {}
    for cls in ("rarely_edited", "other"):
        x = m[m.cls == cls]; blk[cls] = dict(output1=out1(x, "rhozero_" + c), output2=out2(x, "rall_" + c), output1_below_20_reads=out1(x, "rhomiss_" + c),
                                             share_pairs_slope_of_level_on_expression_positive=float((x["b_" + c] > 0).mean()))
    blk["label_output1"] = label(blk["rarely_edited"]["output1"], "ZEROS REVERSE EXPRESSION"); blk["label_output2"] = label(blk["rarely_edited"]["output2"], "PREDICTS DIRECTION")
    R["combo|" + c] = blk
R["primary"] = R["combo|" + PRIM]
R["by_band_primary"] = {z: dict(output1=out1(m[m.Z == z], "rhozero_" + PRIM), output2=out2(m[m.Z == z], "rall_" + PRIM), pairs=int((m.Z == z).sum())) for z in ("Z1", "Z2", "Z3", "Z4")}
# opposite-direction share by sign of r (what the prediction rests on), primary, rarely edited
x = m[(m.cls == "rarely_edited")]; R["rarely_edited_primary_cross"] = pd.crosstab(np.sign(x["rall_" + PRIM]).map({-1.0: "r_negative", 1.0: "r_positive", 0.0: "r_zero"}).fillna("r_undefined"), x.opp.map({1: "edQTL_opposite_to_eQTL", 0: "edQTL_same_as_eQTL"})).to_dict()
x = m[(m.cls == "other")]; R["other_primary_cross"] = pd.crosstab(np.sign(x["rall_" + PRIM]).map({-1.0: "r_negative", 1.0: "r_positive", 0.0: "r_zero"}).fillna("r_undefined"), x.opp.map({1: "edQTL_opposite_to_eQTL", 0: "edQTL_same_as_eQTL"})).to_dict()

# ---- three example sites ----
EX = [("TNFRSF14", "Pancreas", "chr1_2561775"), ("MYOZ1", "Heart-Atrial-Appendage", "chr10_73637911"), ("TRAP1", "Adipose-Subcutaneous", "chr16_3678761")]; ex = []
for g, t, s in EX:
    q = m[(m.tissue == t) & (m.site == s)]; assert len(q) == 1, (g, len(q)); q = q.iloc[0]; r = float(q["rall_" + PRIM])
    ex.append(dict(gene=g, tissue=t, site=s, host=q.host, samples=int(q.n), below_20_reads=int(q.n_missing), zero=int(q.n_zero), with_edited_read=int(q.n_nonzero), median=float(q["median"]),
                   rho_zeros_processed_vs_tpm=float(q["rhozero_" + PRIM]), rho_below20_processed_vs_tpm=float(q["rhomiss_" + PRIM]), slope_logit_level_on_log2tpm=float(q["b_" + PRIM]),
                   r_processed_vs_expression=r, eqtl_slope=float(q.a), predicted_slope=r * float(q.a), observed_edqtl_slope=float(q.edqtl_slope),
                   observed_over_predicted=float(q.edqtl_slope) / (r * float(q.a)), directions_agree=bool(np.sign(r * q.a) == np.sign(q.edqtl_slope))))
R["examples"] = ex

# ---- comparison with T11 A2 on the overlap ----
t11 = pd.read_csv(os.path.join(ROOT, "results", "phase4", "t11", "A2_expression_adjustment", "site_level.tsv"), sep="\t", comment="#")
t11 = t11[["tissue", "site", "pred_V1", "edqtl_slope", "eqtl_slope", "b_V1"]].rename(columns={"edqtl_slope": "obs_t11", "eqtl_slope": "a_t11"})
o = m.merge(t11, on=["tissue", "site"], how="inner"); o = o[o.pred_V1.notna() & (o.pred_V1 != 0) & o["rall_" + PRIM].notna() & (o["rall_" + PRIM] != 0)].copy()
o["same_inputs"] = (np.isclose(o.obs_t11, o.edqtl_slope)) & (np.isclose(o.a_t11, o.a)); o = o[o.same_inputs]
o["t11_agree"] = np.sign(o.pred_V1) == np.sign(o.edqtl_slope); o["a5_agree"] = np.sign(o["rall_" + PRIM] * o.a) == np.sign(o.edqtl_slope)
R["t11_overlap"] = {cls: dict(pairs=int((o.cls == cls).sum()), table=pd.crosstab(o[o.cls == cls].t11_agree.map({True: "T11_agrees", False: "T11_disagrees"}), o[o.cls == cls].a5_agree.map({True: "A5_agrees", False: "A5_disagrees"})).to_dict(),
                                  t11_share=float(o[o.cls == cls].t11_agree.mean()), a5_share=float(o[o.cls == cls].a5_agree.mean()),
                                  predictions_same_direction=float((np.sign(o[o.cls == cls].pred_V1) == np.sign(o[o.cls == cls]["rall_" + PRIM] * o[o.cls == cls].a)).mean())) for cls in ("rarely_edited", "other")}

# ---- simulation row: zero share near 98% (plan section 5.4) ----
def INTm(y): return norm.ppf((rankdata(y, axis=1) - 0.375) / (y.shape[1] + 0.25))
def slope_p(y, g):
    gc = g - g.mean(1, keepdims=True); yc = y - y.mean(1, keepdims=True); sxx = (gc ** 2).sum(1); b = (gc * yc).sum(1) / sxx; res = yc - b[:, None] * gc
    se = np.sqrt((res ** 2).sum(1) / (y.shape[1] - 2) / sxx); return b, 2 * tdist.sf(np.abs(b / se), y.shape[1] - 2)
def sim(seed, p_edit=0.0004, nrep=20000, n=400, chunk=2000):
    rng = np.random.default_rng(seed); A = dict(drawn=0, kept=0, sig=0, sig_opp=0, rho_zero_neg=0, rho_zero_n=0); zs = []; ms = []
    while A["drawn"] < nrep:
        G = rng.binomial(2, 0.25, size=(chunk, n)).astype(float); A["drawn"] += chunk; G = G[G.std(1) > 0]
        T = np.exp(0.25 * G + rng.normal(0, 0.5, size=G.shape)); mu = 40 * T / np.median(T, axis=1, keepdims=True)
        D = rng.negative_binomial(5, 5 / (5 + mu)); K = rng.binomial(D, p_edit); meas = D >= 20
        with np.errstate(invalid="ignore", divide="ignore"): r = np.where(meas, np.round(K / np.maximum(D, 1), 3), np.nan)
        keep = (meas.sum(1) >= 60) & (np.nanstd(r, axis=1) > 0); G, T, meas, r = G[keep], T[keep], meas[keep], r[keep]
        if len(G) == 0: continue
        zs.append((r == 0).sum() / meas.sum()); ms.append((~meas).mean())
        be, _ = slope_p(INTm(T), G); v = np.clip(r, 0.001, 0.999); f = np.nanmedian(v, axis=1, keepdims=True); y = np.where(meas, v, f); y = np.log(y / (1 - y))
        L = np.log2(T + 1); Lc = L - L.mean(1, keepdims=True); yc = y - y.mean(1, keepdims=True); res = yc - ((Lc * yc).sum(1) / (Lc ** 2).sum(1))[:, None] * Lc
        okv = res.std(1) > 0; yy = INTm(res[okv]); bb, pp = slope_p(yy, G[okv]); sg = pp < 1e-5; opp = np.sign(bb) != np.sign(be[okv])
        A["kept"] += int(okv.sum()); A["sig"] += int(sg.sum()); A["sig_opp"] += int((sg & opp).sum())
    return dict(seed=seed, replicates_drawn=A["drawn"], replicates_kept=A["kept"], reached=A["sig"], opposite_among_reaching=A["sig_opp"],
                yield_share=A["sig"] / A["kept"] if A["kept"] else float("nan"), opposite_share=(A["sig_opp"] / A["sig"] if A["sig"] else float("nan")),
                note=("too few" if A["sig"] < 100 else ""), zero_share_among_measured=float(np.mean(zs)), share_below_20_reads=float(np.mean(ms)))
S = [sim(s) for s in range(20261129, 20261139)]; ys = [s["yield_share"] for s in S]; os_ = [s["opposite_share"] for s in S if s["reached"] > 0]
R["simulation_zero_share_98"] = dict(setting="true editing level 0.0004; depth negative binomial mean 40 x TPM / median TPM, size 5; primary combination; 20,000 replicates per seed", seeds=S,
                                     yield_mean=float(np.mean(ys)), yield_min=float(np.min(ys)), yield_max=float(np.max(ys)),
                                     opposite_mean=float(np.mean(os_)) if os_ else None, opposite_min=float(np.min(os_)) if os_ else None, opposite_max=float(np.max(os_)) if os_ else None,
                                     pooled_reached=int(sum(s["reached"] for s in S)), pooled_opposite=int(sum(s["opposite_among_reaching"] for s in S)), pooled_kept=int(sum(s["replicates_kept"] for s in S)),
                                     mean_zero_share=float(np.mean([s["zero_share_among_measured"] for s in S])))
keepc = ["tissue", "site", "host", "lead", "block", "cls", "Z", "zero_share", "missing_frac", "n", "n_missing", "n_zero", "n_nonzero", "edqtl_slope", "a", "opp"] + [c for c in m.columns if c.split("_")[0] in ("b", "rhozero", "rhomiss", "rall") and c.endswith(tuple(COMBOS))]
m[keepc].rename(columns={"a": "host_eqtl_slope", "opp": "edqtl_opposite_to_eqtl"}).to_csv(os.path.join(A5, "per_pair.tsv"), sep="\t", index=False, float_format="%.10g")
dflt = lambda o: o.item() if hasattr(o, "item") else str(o)
json.dump(R, open(os.path.join(A5, "results.json"), "w"), indent=1, default=dflt)
pr = R["primary"]
for cls in ("rarely_edited", "other"):
    print(cls, "OUT1", fmt(pr[cls]["output1"]["host_genes"]), "| pairs", fmt(pr[cls]["output1"]["pairs"]), "| med", pr[cls]["output1"]["median_of_host_gene_values"], "| in/total", pr[cls]["output1"]["pairs_in"], pr[cls]["output1"]["pairs_total"])
    print(cls, "OUT2", fmt(pr[cls]["output2"]["host_genes"]), "| pairs agree", pr[cls]["output2"]["pairs_agree"], "/", pr[cls]["output2"]["pairs_in"], "| ratio", pr[cls]["output2"]["median_observed_over_predicted"], "| r<0", pr[cls]["output2"]["share_r_negative"], "| |r|", pr[cls]["output2"]["median_abs_r"])
    print(cls, "MISS", fmt(pr[cls]["output1_below_20_reads"]["host_genes"]) if pr[cls]["output1_below_20_reads"].get("pairs_in") else "none", "| b>0", pr[cls]["share_pairs_slope_of_level_on_expression_positive"])
print(pr["label_output1"], "|", pr["label_output2"]); print(json.dumps(R["examples"], indent=1, default=dflt)); print(json.dumps(R["t11_overlap"], indent=1, default=dflt))
print(json.dumps(R["rarely_edited_primary_cross"]), json.dumps(R["other_primary_cross"]))
for z, v in R["by_band_primary"].items(): print(z, v["pairs"], "OUT1", fmt(v["output1"]["host_genes"]), "OUT2", fmt(v["output2"]["host_genes"]))
for c in COMBOS: print(c, "OUT1", fmt(R["combo|" + c]["rarely_edited"]["output1"]["host_genes"]), "OUT2", fmt(R["combo|" + c]["rarely_edited"]["output2"]["host_genes"]), "| other OUT2", fmt(R["combo|" + c]["other"]["output2"]["host_genes"]))
sv = R["simulation_zero_share_98"]; print({k: v for k, v in sv.items() if k != "seeds"}); [print(s) for s in sv["seeds"]]
