# Addition 7 independent re-derivation (Python, no coloc package).
# Run:  python -X utf8 -I rederive.py      (from anywhere; paths are derived from this file's location)
import json
import math
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import abf_engine as E  # noqa: E402

T12 = os.path.dirname(os.path.dirname(HERE))
ROOT = os.path.abspath(os.path.join(T12, "..", "..", ".."))
assert os.path.basename(ROOT) == "edQTL_CKM", ROOT
OUT = {}
LOG = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    LOG.append(s)


def rd(path, **kw):
    d = pd.read_csv(path, sep="\t", **kw)
    d.columns = [c.strip().strip('"') for c in d.columns]
    for c in d.columns:
        if d[c].dtype == object:
            d[c] = d[c].str.strip().str.strip('"')
    return d


def hrow(tag, r, extra=None):
    d = dict(analysis=tag)
    if extra:
        d.update(extra)
    for i in range(5):
        d["H%d_1e5" % i] = r["h5"][i]
    for i in range(5):
        d["H%d_1e6" % i] = r["h6"][i]
    d["label_1e5"] = E.label(r["h5"])
    d["label_1e6"] = E.label(r["h6"])
    return d


def fmt(h):
    return " ".join("H%d=%.6g" % (i, x) for i, x in enumerate(h))


# ====================================================================== 0. ENGINE CHECK
say("=" * 100)
say("0. ENGINE CHECK: edQTL chr16_3678761 x TRAP1 eQTL, Adipose-Subcutaneous, +/-250 kb")
W = os.path.join(ROOT, "results", "phase4", "t11", "A6_coloc_call_pilot", "work")
h = rd(os.path.join(W, "harm_SANITY_TRAP1_adipose_250kb.tsv"))
nq = h.q_an.max() / 2.0
say("harm rows", len(h), "distinct vid", h.vid.nunique(), "distinct rsid", h.rsid.nunique(), "N eQTL = max(q_an)/2 =", nq)
r = E.coloc(h.e_beta.values, h.e_se.values, "quant", h.q_beta.values, h.q_se.values, "quant",
            maf1=h.e_maf.values, n1=581, maf2=h.q_maf.values, n2=nq)
s = rd(os.path.join(W, "sanity_trap1.tsv"))
mine = dict(zip(["H%d_1e5" % i for i in range(5)] + ["H%d_1e6" % i for i in range(5)], r["h5"] + r["h6"]))
eng = []
for _, x in s.iterrows():
    eng.append(dict(H=x.H, mine=mine[x.H], pilot_code=x.pilot_code, project=x.project,
                    absdiff_vs_pilot=abs(mine[x.H] - x.pilot_code), reldiff_vs_pilot=abs(mine[x.H] - x.pilot_code) / x.pilot_code,
                    absdiff_vs_project=abs(mine[x.H] - x.project)))
eng = pd.DataFrame(eng)
eng.to_csv(os.path.join(HERE, "engine_check.tsv"), sep="\t", index=False)
say(eng.to_string(index=False, float_format=lambda v: "%.12g" % v))
say("nSNP mine", len(h), "| sanity file nSNP_pilot_code", int(s.nSNP_pilot_code.iloc[0]), "nSNP_project", int(s.nSNP_project.iloc[0]))
say("max |diff| vs pilot_code column: %.3g ; max relative diff: %.3g ; max |diff| vs project column: %.3g" % (
    eng.absdiff_vs_pilot.max(), eng.reldiff_vs_pilot.max(), eng.absdiff_vs_project.max()))
OUT["engine"] = dict(nSNP=len(h), max_abs_vs_pilot=float(eng.absdiff_vs_pilot.max()), max_rel_vs_pilot=float(eng.reldiff_vs_pilot.max()),
                     max_abs_vs_project=float(eng.absdiff_vs_project.max()))

# ====================================================================== 1. MYOZ1
say("=" * 100)
say("1. MYOZ1 eQTL (QTD000251, GTEx atrial appendage) x HF / AF")
SITE = 73637911
eq_raw = rd(os.path.join(T12, "locus_plots", "eqtl_MYOZ1_QTD000251.tsv"))
say("eQTL file rows", len(eq_raw), "| molecular_trait_id", eq_raw.molecular_trait_id.unique().tolist(), "| chr", eq_raw.chromosome.unique().tolist(),
    "| pos range", eq_raw.position.min(), eq_raw.position.max(), "(site +/-1Mb = %d-%d)" % (SITE - 10 ** 6, SITE + 10 ** 6))
eq_raw["vkey"] = eq_raw.chromosome.astype(str) + "_" + eq_raw.position.astype(str) + "_" + eq_raw.ref + "_" + eq_raw.alt
assert (eq_raw.vkey == eq_raw.variant.str.replace("chr", "", regex=False)).all()
eq = eq_raw[(eq_raw.se > 0) & (eq_raw.maf > 0) & (eq_raw.maf < 1) & eq_raw.beta.notna()].copy()
say("after filter (se>0, 0<maf<1): rows", len(eq), "| distinct variants", eq.vkey.nunique(), "| distinct rsIDs", eq.rsid.nunique(),
    "| rows with missing/non-rs rsid", int((~eq.rsid.fillna("").str.startswith("rs")).sum()))
NEQ = eq.an.max() / 2.0
say("N eQTL = max(an)/2 =", NEQ, "| an values:", eq.an.value_counts().to_dict())
# structure of duplicates in the eQTL file
vpr = eq.groupby("vkey").rsid.nunique()
rpv = eq.groupby("rsid").vkey.nunique()
ppos = eq.drop_duplicates("vkey").groupby("position").vkey.nunique()
say("variants with >1 rsID:", int((vpr > 1).sum()), "| rsIDs on >1 variant:", int((rpv > 1).sum()),
    "| positions with >1 variant (multi-allelic/overlapping):", int((ppos > 1).sum()),
    "| exact duplicate (vkey, rsid) rows:", int(eq.duplicated(["vkey", "rsid"]).sum()))
# z consistency of the file
zfile = eq.beta / eq.se
eqv = eq.drop_duplicates("vkey")
ilead = eqv.pvalue.idxmin()
LEAD = eqv.loc[ilead]
say("eQTL lead overall: %s %s P=%.4g beta=%.4g se=%.4g maf=%.4g dist_to_site=%d" % (LEAD.vkey, LEAD.rsid, LEAD.pvalue, LEAD.beta, LEAD.se, LEAD.maf, LEAD.position - SITE))
say("eQTL variants (distinct) with P<5e-8: %d ; P<1e-5: %d ; P<1e-3: %d" % ((eqv.pvalue < 5e-8).sum(), (eqv.pvalue < 1e-5).sum(), (eqv.pvalue < 1e-3).sum()))
# eQTL-alone fine-mapping weight over ALL region variants (single causal variant, same ABF)
l_all, sdy_all = E.labf(eqv.beta.values, eqv.se.values, "quant", eqv.maf.values, NEQ)
pp_all = np.exp(l_all - E.logsum(l_all))
eqv = eqv.assign(labf=l_all, pp_eqtl_alone=pp_all)
say("eQTL sdY estimated over all %d region variants: %.4f" % (len(eqv), sdy_all))

COHORT = dict(HF=dict(N=241501, s=0.108), AF=dict(N=1030836, s=0.059))
rows = []
detail = {}


def load_outcome(oc):
    o_raw = rd(os.path.join(ROOT, "results", "stageB", "outcome_%s.tsv" % oc))
    o = o_raw[o_raw.rsid.fillna("").str.startswith("rs") & o_raw.beta.notna() & o_raw.se.notna() & (o_raw.se > 0) & (o_raw.eaf > 0) & (o_raw.eaf < 1)]
    ndup = int(o.rsid.duplicated().sum())
    o = o[~o.rsid.duplicated()]
    return o_raw, o, ndup


def join(eqd, o):
    m = eqd.merge(o, on="rsid", suffixes=("", "_o"))
    n_join = len(m)
    m = m.sort_values(["vkey", "rsid"], kind="mergesort").drop_duplicates("vkey", keep="first")
    m = m.sort_values("position", kind="mergesort").reset_index(drop=True)
    return m, n_join


def run(m, maf_eqtl=None):
    return E.coloc(m.beta.values, m.se.values, "quant", m.beta_o.values, m.se_o.values, "cc",
                   maf1=(m.maf.values if maf_eqtl is None else maf_eqtl), n1=NEQ)


for oc in ("HF", "AF"):
    say("-" * 100)
    say("OUTCOME", oc, COHORT[oc])
    o_raw, o, ndup = load_outcome(oc)
    say("outcome extract rows", len(o_raw), "| after screen filters + first row per rsID", len(o), "| duplicated rsID rows removed", ndup)
    m, n_join = join(eq, o)
    say("eQTL rows (filtered)", len(eq), "| distinct variants", eq.vkey.nunique(), "| joined rows", n_join, "| shared variants after de-dup", len(m),
        "(%.1f%% of eQTL variants)" % (100.0 * len(m) / eq.vkey.nunique()))
    assert len(m) >= 20
    r = run(m)
    m = m.assign(z_o=m.beta_o / m.se_o, pp4=r["pp4"])
    m["p_o"] = [E.p_from_z(z) for z in m.z_o]
    ie = m.pvalue.idxmin()
    io = m.z_o.abs().idxmax()
    it = m.pp4.idxmax()
    say("p12=1e-5:", fmt(r["h5"]), "->", E.label(r["h5"]))
    say("p12=1e-6:", fmt(r["h6"]), "->", E.label(r["h6"]))
    say("sdY (eQTL, shared set) = %.4f" % r["sdY1"])
    say("eQTL lead in shared set: %s %s P=%.4g (ties %d)" % (m.vkey[ie], m.rsid[ie], m.pvalue[ie], (m.pvalue == m.pvalue[ie]).sum()))
    say("outcome lead in shared set: %s %s P=%.4g z=%.3f" % (m.vkey[io], m.rsid[io], m.p_o[io], m.z_o[io]))
    say("top H4 variant: %s %s SNP.PP.H4=%.4f (eQTL P=%.4g, outcome P=%.4g)" % (m.vkey[it], m.rsid[it], m.pp4[it], m.pvalue[it], m.p_o[it]))
    top5 = m.sort_values("pp4", ascending=False).head(5)[["vkey", "rsid", "pp4", "pvalue", "p_o"]]
    say("top-5 SNP.PP.H4:\n" + top5.to_string(index=False))
    rows.append(hrow("MYOZ1_eQTL_x_%s|main (+/-1Mb, all shared)" % oc, r, dict(outcome=oc, nSNP=len(m), n_eqtl_rows=len(eq), n_eqtl_variants=eq.vkey.nunique(),
                n_joined_rows=n_join, eqtl_lead=m.rsid[ie], eqtl_lead_vkey=m.vkey[ie], eqtl_lead_p=m.pvalue[ie], out_lead=m.rsid[io], out_lead_vkey=m.vkey[io],
                out_lead_p=m.p_o[io], top_snp_H4=m.rsid[it], top_snp_vkey=m.vkey[it], top_snp_PP_H4=m.pp4[it])))

    # ---- (i) coverage of the eQTL signal
    shared = set(m.vkey)
    ev = eqv.assign(shared=eqv.vkey.isin(shared))
    say("(i) eQTL lead overall (%s %s, P=%.4g) among shared variants: %s" % (LEAD.vkey, LEAD.rsid, LEAD.pvalue, LEAD.vkey in shared))
    say("(i) best shared eQTL P = %.4g  vs best overall %.4g  (ratio %.3g; -log10 %.2f vs %.2f)" % (
        m.pvalue.min(), LEAD.pvalue, m.pvalue.min() / LEAD.pvalue, -math.log10(m.pvalue.min()), -math.log10(LEAD.pvalue)))
    for thr in (5e-8, 1e-5, 1e-3):
        sub = ev[ev.pvalue < thr]
        say("(i) eQTL variants with P<%g: %d, of which shared %d (%.1f%%)" % (thr, len(sub), sub.shared.sum(), 100.0 * sub.shared.mean() if len(sub) else float("nan")))
    say("(i) eQTL-alone single-variant posterior weight (ABF over all %d region variants) carried by shared variants: %.4f" % (len(ev), ev.pp_eqtl_alone[ev.shared].sum()))
    t10 = ev.sort_values("pvalue").head(10)[["vkey", "rsid", "position", "pvalue", "pp_eqtl_alone", "shared"]]
    say("(i) top-10 eQTL variants overall:\n" + t10.to_string(index=False))
    # why is a variant missing? rsID in extract at all?
    oall = set(o.rsid)
    lead_rs = eq[eq.vkey == LEAD.vkey].rsid.tolist()
    say("(i) rsIDs of the overall lead:", lead_rs, "| in outcome extract:", [x in oall for x in lead_rs])
    detail[oc] = dict(lead_overall_shared=bool(LEAD.vkey in shared), best_shared_p=float(m.pvalue.min()), best_overall_p=float(LEAD.pvalue),
                      pp_weight_shared=float(ev.pp_eqtl_alone[ev.shared].sum()))

    # ---- (ii) narrower windows
    for w in (500000, 250000):
        mw = m[(m.position - SITE).abs() <= w]
        nev = int(((eqv.position - SITE).abs() <= w).sum())
        if len(mw) < 20:
            say("(ii) +/-%d kb: %d shared variants (<20) - not run" % (w // 1000, len(mw)))
            continue
        rw = run(mw)
        ppw = pd.Series(rw["pp4"], index=mw.index)
        say("(ii) +/-%d kb: nSNP %d (eQTL variants in window %d) | 1e-5: %s -> %s | 1e-6: %s -> %s | top H4 %s PP=%.4f" % (
            w // 1000, len(mw), nev, fmt(rw["h5"]), E.label(rw["h5"]), fmt(rw["h6"]), E.label(rw["h6"]), mw.rsid[ppw.idxmax()], ppw.max()))
        rows.append(hrow("MYOZ1_eQTL_x_%s|(ii) window +/-%dkb" % (oc, w // 1000), rw, dict(outcome=oc, nSNP=len(mw), n_eqtl_variants=nev,
                    top_snp_H4=mw.rsid[ppw.idxmax()], top_snp_PP_H4=ppw.max())))

    # ---- (iii) MAF source
    feaf = np.minimum(m.eaf.values, 1 - m.eaf.values)
    fmaf = np.minimum(m.maf.values, 1 - m.maf.values)
    say("(iii) outcome trait is type cc with beta/varbeta: coloc's process.dataset/approx.bf.estimates use prior SD 0.2 and V only; MAF, N and s do not enter."
        " Outcome posteriors are therefore identical whichever MAF is supplied (difference exactly 0).")
    say("(iii) eQTL maf vs folded outcome eaf on shared set: Pearson r = %.4f ; median |diff| = %.4f ; n |diff|>0.10 = %d ; n |diff|>0.20 = %d" % (
        np.corrcoef(fmaf, feaf)[0, 1], np.median(np.abs(fmaf - feaf)), (np.abs(fmaf - feaf) > 0.10).sum(), (np.abs(fmaf - feaf) > 0.20).sum()))
    r3 = run(m, maf_eqtl=m.eaf.values)
    say("(iii) extra: if the EXPRESSION trait's sdY were estimated from the outcome EAF instead of the eQTL MAF: sdY %.4f (vs %.4f) | 1e-5: %s -> %s | 1e-6: %s -> %s" % (
        r3["sdY1"], r["sdY1"], fmt(r3["h5"]), E.label(r3["h5"]), fmt(r3["h6"]), E.label(r3["h6"])))
    rows.append(hrow("MYOZ1_eQTL_x_%s|(iii) eQTL sdY from outcome EAF" % oc, r3, dict(outcome=oc, nSNP=len(m))))
    # outcome as if quant-style check is not applicable; also treat sdY=1 fixed for eQTL
    l1 = 0.5 * (np.log(1 - 0.0225 / (0.0225 + m.se.values ** 2)) + (0.0225 / (0.0225 + m.se.values ** 2)) * (m.beta.values / m.se.values) ** 2)
    l2 = r["l2"]
    r3b = dict(h5=E.combine(l1, l2, p12=1e-5), h6=E.combine(l1, l2, p12=1e-6))
    say("(iii) extra: eQTL sdY fixed at 1 (no estimation): 1e-5: %s -> %s | 1e-6: %s -> %s" % (fmt(r3b["h5"]), E.label(r3b["h5"]), fmt(r3b["h6"]), E.label(r3b["h6"])))
    rows.append(hrow("MYOZ1_eQTL_x_%s|(iii) eQTL sdY fixed 1" % oc, r3b, dict(outcome=oc, nSNP=len(m))))

    # ---- (iv) duplicates / multi-allelic
    jm = eq.merge(o, on="rsid", suffixes=("", "_o"))
    dupv = int(jm.vkey.duplicated().sum())
    rs_multi = jm.groupby("rsid").vkey.nunique()
    multi_rs = rs_multi[rs_multi > 1].index.tolist()
    pos_multi = m.groupby("position").vkey.nunique()
    multi_pos = pos_multi[pos_multi > 1].index.tolist()
    say("(iv) joined rows %d ; rows removed by one-row-per-variant de-dup %d ; rsIDs that matched >1 eQTL variant %d ; positions with >1 shared variant %d ;"
        " outcome rsID duplicates removed genome-wide %d" % (n_join, dupv, len(multi_rs), len(multi_pos), ndup))
    if multi_rs:
        say("(iv) rsIDs on >1 variant:\n" + m[m.rsid.isin(multi_rs)][["vkey", "rsid", "pvalue", "p_o", "pp4"]].to_string(index=False))
    if multi_pos:
        say("(iv) multi-variant positions in shared set:\n" + m[m.position.isin(multi_pos)][["vkey", "rsid", "pvalue", "p_o", "pp4"]].to_string(index=False))
    # variants whose rows carry several rsIDs: does the choice of rsID change the outcome statistic?
    g = jm.groupby("vkey").agg(nrs=("rsid", "nunique"), nb=("beta_o", "nunique"))
    say("(iv) shared variants reached through >1 rsID: %d ; of those with differing outcome beta across rsIDs: %d" % ((g.nrs > 1).sum(), ((g.nrs > 1) & (g.nb > 1)).sum()))
    # sensitivity: drop every multi-allelic position / multi-variant rsID / indel
    allpos_multi = set(ppos[ppos > 1].index)
    m4 = m[~m.position.isin(allpos_multi) & ~m.rsid.isin(multi_rs)]
    r4 = run(m4)
    say("(iv) dropping all multi-allelic positions and multi-variant rsIDs: nSNP %d | 1e-5: %s -> %s | 1e-6: %s -> %s" % (
        len(m4), fmt(r4["h5"]), E.label(r4["h5"]), fmt(r4["h6"]), E.label(r4["h6"])))
    rows.append(hrow("MYOZ1_eQTL_x_%s|(iv) no multi-allelic" % oc, r4, dict(outcome=oc, nSNP=len(m4))))
    m5 = m[m.type == "SNP"]
    r5 = run(m5)
    say("(iv) SNPs only (indels dropped): nSNP %d | 1e-5: %s -> %s | 1e-6: %s -> %s" % (len(m5), fmt(r5["h5"]), E.label(r5["h5"]), fmt(r5["h6"]), E.label(r5["h6"])))
    rows.append(hrow("MYOZ1_eQTL_x_%s|(iv) SNPs only" % oc, r5, dict(outcome=oc, nSNP=len(m5))))
    # no de-dup at all (joined rows as they come)
    jm2 = jm.sort_values("position", kind="mergesort")
    r6 = E.coloc(jm2.beta.values, jm2.se.values, "quant", jm2.beta_o.values, jm2.se_o.values, "cc", maf1=jm2.maf.values, n1=NEQ)
    say("(iv) no de-duplication (all joined rows): n %d | 1e-5: %s -> %s | 1e-6: %s -> %s" % (len(jm2), fmt(r6["h5"]), E.label(r6["h5"]), fmt(r6["h6"]), E.label(r6["h6"])))
    rows.append(hrow("MYOZ1_eQTL_x_%s|(iv) no de-dup" % oc, r6, dict(outcome=oc, nSNP=len(jm2))))
    m[["vkey", "rsid", "position", "ref", "alt", "maf", "beta", "se", "pvalue", "beta_o", "se_o", "eaf", "z_o", "p_o", "pp4"]].to_csv(
        os.path.join(HERE, "myoz1_%s_shared_variants.tsv" % oc), sep="\t", index=False)

pd.DataFrame(rows).to_csv(os.path.join(HERE, "myoz1_posteriors.tsv"), sep="\t", index=False)
OUT["myoz1_detail"] = detail

# ====================================================================== 2. TRAP1
say("=" * 100)
say("2. TRAP1 eQTL (Adipose-Subcutaneous) x eGFR")
P26 = os.path.join(ROOT, "results", "phase2", "p26_dnase1")
pc = rd(os.path.join(P26, "pairwise_coloc.tsv"))
ex = pc[(pc.trait1 == "eQTL:TRAP1:Adipose-Subcutaneous") & pc.trait2.str.contains("eGFR")].reset_index(drop=True)
say("existing rows:", len(ex), "| trait2 values:", ex.trait2.unique().tolist())
HC = ["H%d_1e5" % i for i in range(5)] + ["H%d_1e6" % i for i in range(5)]
say(ex[["window_kb", "input2", "scale", "se_multiplier1", "se_multiplier2", "nSNP"] + HC + ["tier_1e5", "tier_1e6", "tier_1e5_registry_rule", "tier_1e6_registry_rule",
        "lead1_rsid", "lead1_p", "lead2_rsid", "lead2_p", "top_snp_rsid", "top_snp_PP_H4"]].T.to_string(float_format=lambda v: "%.15g" % v))

T = rd(os.path.join(P26, "harmonised_tracks_1Mb.tsv.gz"))
T["tid"] = T.trait + ":" + T.feature + ":" + T.tissue
T = T[T.beta.notna() & T.se.notna() & (T.se > 0) & (T.maf > 0) & (T.maf <= 0.5)]
cmpT = rd(os.path.join(P26, "eqtl_eqtlcat_vs_official.tsv"))
zrT = float(cmpT[cmpT.gene == "TRAP1"].z_ratio_eqtlcat_over_official.median())
say("TRAP1 SE multiplier re-derived (median z ratio eQTL Catalogue / official, n=%d): %.15g" % ((cmpT.gene == "TRAP1").sum(), zrT))
trows = []
for _, x in ex.iterrows():
    w = int(x.window_kb) * 1000
    d1 = T[(T.tid == x.trait1) & (T.dist_to_site.abs() <= w)]
    d2 = T[(T.tid == x.trait2) & (T.dist_to_site.abs() <= w)]
    mm = d1.merge(d2, on="variant_id", suffixes=("_1", "_2"))
    assert not mm.variant_id.duplicated().any()
    k = zrT if x["scale"] == "E_and_T_official_z" else 1.0
    n1 = float(d1.N.iloc[0])
    r = E.coloc(mm.beta_1.values, k * mm.se_1.values, "quant", mm.beta_2.values, mm.se_2.values, "quant",
                maf1=mm.maf_1.values, n1=n1, maf2=mm.maf_2.values, n2=567460)
    mine = r["h5"] + r["h6"]
    diffs = [abs(a - float(x[c])) for a, c in zip(mine, HC)]
    rel = [abs(a - float(x[c])) / float(x[c]) for a, c in zip(mine, HC)]
    it = int(np.argmax(r["pp4"]))
    i1 = mm.p_1.idxmin()
    i2 = mm.p_2.idxmin()
    say("-" * 100)
    say("window %d kb | scale %s | k(TRAP1 se) %.6f | N eQTL %g | nSNP mine %d vs file %d" % (x.window_kb, x["scale"], k, n1, len(mm), x.nSNP))
    say("  mine 1e-5:", fmt(r["h5"]), "->", E.label(r["h5"]), "(tier", E.grade(r["h5"][3], r["h5"][4], sum(r["h5"][:3]) >= 0.8) + ")")
    say("  mine 1e-6:", fmt(r["h6"]), "->", E.label(r["h6"]), "(tier", E.grade(r["h6"][3], r["h6"][4], sum(r["h6"][:3]) >= 0.8) + ")")
    say("  max |diff| vs file = %.3g ; max relative diff = %.3g" % (max(diffs), max(rel)))
    say("  lead eQTL %s P=%.4g | lead eGFR %s P=%.4g | top H4 %s PP=%.6f | sdY eQTL %.4f sdY eGFR %.4f" % (
        mm.rsid_1[i1], mm.p_1[i1], mm.rsid_2[i2], mm.p_2[i2], mm.rsid_1[it], r["pp4"][it], r["sdY1"], r["sdY2"]))
    d = hrow("TRAP1_eQTL_x_eGFR|harmonised tracks (inputs of the existing row)", r, dict(window_kb=x.window_kb, scale=x["scale"], nSNP=len(mm), nSNP_file=x.nSNP,
             max_absdiff_vs_file=max(diffs), max_reldiff_vs_file=max(rel), eqtl_lead=mm.rsid_1[i1], eqtl_lead_p=mm.p_1[i1], out_lead=mm.rsid_2[i2], out_lead_p=mm.p_2[i2],
             top_snp_H4=mm.rsid_1[it], top_snp_PP_H4=r["pp4"][it]))
    trows.append(d)
    if x["scale"] == "published":
        # how sensitive is the label? eQTL lead variant vs eGFR lead; H4 without the single top variant
        pp = pd.Series(r["pp4"], index=mm.index)
        say("  top-5 SNP.PP.H4:\n" + mm.assign(pp4=pp).sort_values("pp4", ascending=False).head(5)[["variant_id", "rsid_1", "p_1", "p_2", "pp4"]].to_string(index=False))

# ---- independent route B: raw eQTL Catalogue region file x the screen's eGFR extract, rsID join (the MYOZ1 method)
say("-" * 100)
say("route B (independent inputs): eqtlcat_QTD000116_region.tsv.gz [ENSG00000126602] x results/stageB/outcome_eGFR.tsv, rsID join as in Part 1")
SITE16 = 3678761
q = rd(os.path.join(P26, "eqtlcat_QTD000116_region.tsv.gz"))
q = q[q.molecular_trait_id == "ENSG00000126602"].copy()
q["vkey"] = q.variant
q = q[(q.se > 0) & (q.maf > 0) & (q.maf < 1)]
NQ = q.an.max() / 2.0
say("raw TRAP1 eQTL rows", len(q), "distinct variants", q.vkey.nunique(), "N = max(an)/2 =", NQ, "pos range", q.position.min(), q.position.max())
og = rd(os.path.join(ROOT, "results", "stageB", "outcome_eGFR.tsv"))
og = og[og.rsid.fillna("").str.startswith("rs") & og.beta.notna() & og.se.notna() & (og.se > 0) & (og.eaf > 0) & (og.eaf < 1)]
og = og[~og.rsid.duplicated()]
for w in (1000000, 250000):
    qq = q[(q.position - SITE16).abs() <= w]
    mb = qq.merge(og, on="rsid", suffixes=("", "_o")).sort_values(["vkey", "rsid"], kind="mergesort").drop_duplicates("vkey").sort_values("position").reset_index(drop=True)
    for tag, maf2 in (("MAF2 = eaf as given (script 35 convention)", mb.eaf.values), ("MAF2 = folded eaf", np.minimum(mb.eaf.values, 1 - mb.eaf.values))):
        r = E.coloc(mb.beta.values, mb.se.values, "quant", mb.beta_o.values, mb.se_o.values, "quant", maf1=mb.maf.values, n1=NQ, maf2=maf2, n2=567460)
        zo = mb.beta_o / mb.se_o
        ie = mb.pvalue.idxmin()
        io = zo.abs().idxmax()
        it = int(np.argmax(r["pp4"]))
        say("  +/-%d kb | %s | eQTL variants in window %d | nSNP %d | 1e-5: %s -> %s | 1e-6: %s -> %s" % (
            w // 1000, tag, qq.vkey.nunique(), len(mb), fmt(r["h5"]), E.label(r["h5"]), fmt(r["h6"]), E.label(r["h6"])))
        say("     eQTL lead %s P=%.4g | eGFR lead %s P=%.4g | top H4 %s PP=%.6f" % (mb.rsid[ie], mb.pvalue[ie], mb.rsid[io], E.p_from_z(zo[io]), mb.rsid[it], r["pp4"][it]))
        trows.append(hrow("TRAP1_eQTL_x_eGFR|route B raw eQTLCat x stageB extract, rsID join; " + tag, r, dict(window_kb=w // 1000, scale="published", nSNP=len(mb),
                     eqtl_lead=mb.rsid[ie], eqtl_lead_p=mb.pvalue[ie], out_lead=mb.rsid[io], out_lead_p=E.p_from_z(zo[io]), top_snp_H4=mb.rsid[it], top_snp_PP_H4=r["pp4"][it])))
    lead_q = qq.loc[qq.pvalue.idxmin()]
    say("     overall eQTL lead in window: %s %s P=%.4g | among shared: %s" % (lead_q.vkey, lead_q.rsid, lead_q.pvalue, lead_q.vkey in set(mb.vkey)))
pd.DataFrame(trows).to_csv(os.path.join(HERE, "trap1_posteriors.tsv"), sep="\t", index=False)
ex.to_csv(os.path.join(HERE, "trap1_existing_rows.tsv"), sep="\t", index=False)

with open(os.path.join(HERE, "rederive_run.log"), "w", encoding="utf-8") as f:
    f.write("\n".join(LOG) + "\n")
with open(os.path.join(HERE, "rederive_summary.json"), "w", encoding="utf-8") as f:
    json.dump(OUT, f, indent=1)
say("DONE")
