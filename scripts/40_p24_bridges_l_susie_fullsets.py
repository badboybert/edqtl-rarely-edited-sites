#!/usr/bin/env python
"""
40_p24_bridges_l_susie_fullsets.py  (P2.4 fix round 1: per-trait FULL-SET SuSiE inputs + variant attrition table)

Verifier defects (susie_status / bridge_bun): (1) 'converged' was reported on the 3-trait common SNP set only; CELA2B
eGFR does not converge on the full eGFR SNP set; (2) attrition of strong edQTL variants by harmonisation was not
reported. This script builds, per locus, one input per trait on that trait's OWN harmonised SNP set in the same
window, with the same rules as 40_p24_bridges_e_susie_inputs.py except that presence in the other traits is not
required:
  edQTL_full: allpairs rows with |tss_distance| <= 200 kb, unique GTEx-lookup identity, 1000G EUR panel match
              (rsID + GRCh37 pos + allele set); palindromic with panel freq in [0.4,0.6] dropped; monomorphic dropped.
  eGFR_full / BUN_full: GWAS rows in the same window (GRCh37 window = GRCh38 window minus the local b38-b37 offset,
              which is asserted constant over lookup rows in the window), unique RSID, panel match (rsID + Pos_b37 +
              allele set), palindromic-ambiguous dropped, |Freq(A1) - panel freq(A1)| > 0.2 dropped, monomorphic dropped.
  z aligned to the panel .bim A1 exactly as script e (BUN z from P, eGFR z = Effect/StdErr, edQTL z = slope/se).
POSITIVE CONTROL: the intersection of the three full sets must equal script e's common set (susie_inputs/<GENE>_z.tsv)
  with identical z (asserted), i.e. the two scripts implement the same rules.
Attrition: every allpairs variant in the window with |z_edQTL| > 4 is classified by the FIRST step of script e's
  pipeline that removes it (or 'included').
Outputs: results/phase2/p24_bridges/susie_inputs_full/<GENE>_<trait>_{z.tsv, ld.ld, ld.snplist}, <GENE>_full_log.json;
  results/phase2/p24_bridges/susie_attrition.tsv (+ susie_attrition_summary.tsv)
Run: python -I scripts/40_p24_bridges_l_susie_fullsets.py     Log: logs/phase2_p24_bridges_l.log
"""
import os, json, subprocess, time
import numpy as np, pandas as pd
from scipy.stats import norm

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
P24 = os.path.join(ROOT, "results", "phase2", "p24_bridges")
EX = os.path.join(P24, "extract_v2"); SI = os.path.join(P24, "susie_inputs")
OD = os.path.join(P24, "susie_inputs_full"); os.makedirs(OD, exist_ok=True)
PLINK = (__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/paper 6/analysis/tools/plink19/plink.exe")
REF = (__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/lhcmr_eas_refs/1000G_EUR_Phase3_plink")
LOCI = [("CELA2B", "chr1_15490612", "Pancreas"), ("ALDOA", "chr16_30068553", "Artery-Tibial"),
        ("DNASE1", "chr16_3678761", "Adipose-Subcutaneous"), ("RABGEF1", "chr7_66740097", "Artery-Tibial")]
HALF = 200_000
PAL = {frozenset("AT"), frozenset("CG")}
LOG = open(os.path.join(ROOT, "logs", "phase2_p24_bridges_l.log"), "a", buffering=1)


def say(*a):
    m = f"[{time.strftime('%H:%M:%S')}] " + " ".join(str(x) for x in a)
    print(m, flush=True); LOG.write(m + "\n")


lk = pd.read_csv(os.path.join(EX, "gtex_lookup_windows.tsv"), sep="\t", dtype=str)
lk["variant_pos"] = lk.variant_pos.astype(int)
lk = lk.rename(columns={"variant_id": "variant_b38"})
bim = pd.read_csv(os.path.join(EX, "bim_region.tsv"), sep="\t", dtype={"chr": str})
G = {}
for nm in ("eGFR", "BUN"):
    d = pd.read_csv(os.path.join(EX, f"gwas_{nm}_region.tsv"), sep="\t", dtype={"Chr": str})
    d["Allele1"] = d.Allele1.str.upper(); d["Allele2"] = d.Allele2.str.upper()
    G[nm] = d
SB = pd.read_csv(os.path.join(P24, "source_bridge.tsv"), sep="\t")


def plink_freq(snps, c, tag):
    f = os.path.join(OD, f"{tag}_pre.txt"); open(f, "w").write("\n".join(snps) + "\n")
    subprocess.run([PLINK, "--bfile", f"{REF}/1000G.EUR.QC.{c}", "--extract", f, "--keep-allele-order", "--freq",
                    "--out", os.path.join(OD, f"{tag}_frq")], check=True, capture_output=True)
    fr = pd.read_csv(os.path.join(OD, f"{tag}_frq.frq"), sep=r"\s+")
    return fr.rename(columns={"SNP": "variant_id", "A1": "fA1", "MAF": "panel_freqA1", "NCHROBS": "nchrobs"})


def plink_ld(x, c, tag):
    f = os.path.join(OD, f"{tag}_snps.txt"); open(f, "w").write("\n".join(x.variant_id) + "\n")
    outp = os.path.join(OD, f"{tag}_ld")
    subprocess.run([PLINK, "--bfile", f"{REF}/1000G.EUR.QC.{c}", "--extract", f, "--keep-allele-order", "--r", "square",
                    "--write-snplist", "--out", outp], check=True, capture_output=True)
    order = open(outp + ".snplist").read().split()
    assert sorted(order) == sorted(x.variant_id)
    return x.set_index("variant_id").loc[order].reset_index()


def finish(x, c, tag, gwas_traits):
    """palindromic-ambiguous drop, GWAS freq check, monomorphic drop (script e steps 4-5), as a function of the set x."""
    fr = plink_freq(list(x.variant_id), c, tag)
    x = x.merge(fr[["variant_id", "fA1", "panel_freqA1", "nchrobs"]], on="variant_id", how="inner")
    assert (x.fA1.str.upper() == x.A1).all()
    pal = np.array([frozenset((a, b)) in PAL for a, b in zip(x.A1, x.A2)])
    amb = pal & (x.panel_freqA1 >= 0.4).values & (x.panel_freqA1 <= 0.6).values
    x = x.assign(drop_pal=amb)
    for nm in gwas_traits:
        x[f"drop_freq_{nm}"] = (x[f"freqA1_{nm}"] - x.panel_freqA1).abs() > 0.2
    x["drop_mono"] = ~x.panel_freqA1.between(1e-9, 1 - 1e-9)
    return x


def edqtl_set(site, tis, chrom, c, spos):
    ap = pd.read_csv(os.path.join(EX, f"allpairs_core_{tis}.tsv"), sep="\t", dtype={"variant_id": str})
    ap = ap[(ap.gene_id == site) & (ap.tss_distance.abs() <= HALF)].copy()
    ap["pos38"] = spos + ap.tss_distance
    ap["z_edQTL_raw"] = ap.slope / ap.slope_se
    # stepwise reasons (script e order) for the attrition table
    ap["reason"] = ""
    ap.loc[~ap.variant_id.str.startswith("rs"), "reason"] = "non-rsID allpairs ID"
    m = ap[ap.reason == ""].merge(lk[lk.chr == chrom], left_on=["variant_id", "pos38"],
                                  right_on=["rs_id_dbSNP151_GRCh38p7", "variant_pos"], how="inner")
    cnt = m.groupby("variant_id").size()
    ok_id = set(cnt[cnt == 1].index)               # unique identity, as script e
    ap.loc[(ap.reason == "") & ~ap.variant_id.isin(ok_id), "reason"] = "no unique GTEx-lookup identity (multi-allelic / unresolved)"
    m = m[m.variant_id.isin(ok_id)]
    b37 = m.variant_id_b37.str.split("_")
    m["chr37"] = b37.str[0].str.replace("chr", ""); m["pos37"] = pd.to_numeric(b37.str[1], errors="coerce")
    nob37 = set(m.variant_id[(m.chr37 != c) | m.pos37.isna()])
    ap.loc[(ap.reason == "") & ap.variant_id.isin(nob37), "reason"] = "no GRCh37 position on this chromosome"
    m = m[~m.variant_id.isin(nob37)].copy(); m["pos37"] = m.pos37.astype(int)
    m["ref"] = m.ref.str.upper(); m["alt"] = m.alt.str.upper()
    bm = bim[bim.chr == c].copy(); bm["A1"] = bm.A1.str.upper(); bm["A2"] = bm.A2.str.upper()
    bm = bm[~bm.rsid.duplicated(keep=False)]
    x = m.merge(bm[["rsid", "pos", "A1", "A2"]], left_on=["variant_id", "pos37"], right_on=["rsid", "pos"], how="inner")
    ap.loc[(ap.reason == "") & ~ap.variant_id.isin(set(x.variant_id)), "reason"] = "not in 1000G EUR panel (rsID + GRCh37 pos)"
    okal = [frozenset((r, a)) == frozenset((p, q)) for r, a, p, q in zip(x.ref, x.alt, x.A1, x.A2)]
    ap.loc[(ap.reason == "") & ap.variant_id.isin(set(x.variant_id[~np.array(okal)])), "reason"] = "allele set differs from panel"
    x = x[okal].copy()
    x["z_edQTL"] = np.where(x.alt == x.A1, 1, -1) * x.slope / x.slope_se
    return ap, x


def gwas_set(nm, c, lo37, hi37, bm):
    d = G[nm]; d = d[d.Chr == c]
    d = d[~d.RSID.duplicated(keep=False)]          # de-duplicate per chromosome extract, as script e
    d = d[d.Pos_b37.between(lo37, hi37)]
    y = bm[["rsid", "pos", "A1", "A2"]].merge(d, left_on=["rsid", "pos"], right_on=["RSID", "Pos_b37"], how="inner")
    y = y[[frozenset((a, b)) == frozenset((p, q)) for a, b, p, q in zip(y.A1, y.A2, y.Allele1, y.Allele2)]].copy()
    flip = (y.Allele1 != y.A1).values
    z = (y.Effect / y.StdErr).values if nm == "eGFR" else np.sign(y.Effect.values) * norm.isf(y["P-value"].values / 2)
    y[f"z_{nm}"] = np.where(flip, -z, z)
    y[f"freqA1_{nm}"] = np.where(flip, 1 - y.Freq1, y.Freq1)
    y[f"n_{nm}"] = y.n_total_sum
    return y.rename(columns={"rsid": "variant_id"})[["variant_id", "pos", "A1", "A2", f"z_{nm}", f"freqA1_{nm}", f"n_{nm}"]]


att_rows, summ = [], []
for gene, site, tis in LOCI:
    chrom, spos = site.split("_"); spos = int(spos); c = chrom.replace("chr", "")
    w = lk[(lk.chr == chrom) & lk.variant_pos.between(spos - HALF, spos + HALF)].copy()
    b37 = w.variant_id_b37.str.split("_")
    w = w[b37.str[0].str.replace("chr", "") == c]
    off = (w.variant_pos - pd.to_numeric(w.variant_id_b37.str.split("_").str[1])).value_counts()
    off_main = int(off.index[0]); share = off.iloc[0] / off.sum()
    core = off[off / off.sum() > 0.001]                 # ignore isolated lookup oddities (<0.1% of rows)
    assert core.index.max() - core.index.min() <= 50, (gene, off.head())   # local offset constant to within 50 bp
    lo37, hi37 = spos - HALF - int(core.index.max()), spos + HALF - int(core.index.min())   # inclusive GRCh37 window
    log = dict(gene=gene, editing_site=site, tissue=tis, window38=f"{chrom}:{spos-HALF}-{spos+HALF}",
               b38_minus_b37_offset=off_main, offset_share=float(share),
               offsets_used=[int(v) for v in core.index], window37=f"{c}:{lo37}-{hi37}")
    bm = bim[bim.chr == c].copy(); bm["A1"] = bm.A1.str.upper(); bm["A2"] = bm.A2.str.upper()
    bm = bm[~bm.rsid.duplicated(keep=False)]
    ap, xe = edqtl_set(site, tis, chrom, c, spos)
    sets = {}
    xe = finish(xe, c, f"{gene}_edQTL", [])
    sets["edQTL"] = xe[~xe.drop_pal & ~xe.drop_mono].copy()
    for nm in ("eGFR", "BUN"):
        y = gwas_set(nm, c, lo37, hi37, bm)
        y = finish(y, c, f"{gene}_{nm}", [nm])
        sets[nm] = y[~y.drop_pal & ~y[f"drop_freq_{nm}"] & ~y.drop_mono].copy()
    # ---- POSITIVE CONTROL vs script e (common set and z) ----
    ze = pd.read_csv(os.path.join(SI, f"{gene}_z.tsv"), sep="\t")
    # script e applies the freq check for both GWAS to the common set; reproduce: common = intersection of the full sets
    common = set(sets["edQTL"].variant_id) & set(sets["eGFR"].variant_id) & set(sets["BUN"].variant_id)
    ok_set = common == set(ze.variant_id)
    zz = ze.set_index("variant_id")
    ok_z = all(np.allclose(sets[t].set_index("variant_id").loc[sorted(common), f"z_{t}"].values,
                           zz.loc[sorted(common), f"z_{t}"].values, rtol=0, atol=1e-12) for t in ("edQTL", "eGFR", "BUN")) if ok_set else False
    log["positive_control_vs_script_e"] = dict(common_set_identical=bool(ok_set), z_identical=bool(ok_z),
                                               n_intersection=len(common), n_script_e=len(ze))
    say(gene, "positive control vs script e:", log["positive_control_vs_script_e"])
    assert ok_set and ok_z, "full-set rules do not reproduce script e - stop"
    for t, x in sets.items():
        x = x.sort_values("pos" if "pos" in x else "pos37").reset_index(drop=True)
        x = plink_ld(x, c, f"{gene}_{t}")
        cols = ["variant_id", f"z_{t}", "panel_freqA1"] + ([f"n_{t}"] if t != "edQTL" else ["maf"])
        x[cols].to_csv(os.path.join(OD, f"{gene}_{t}_z.tsv"), sep="\t", index=False)
        i = x[f"z_{t}"].abs().idxmax()
        log[f"{t}_full"] = dict(n_snp=len(x), lead=x.variant_id[i], lead_absz=float(abs(x[f"z_{t}"][i])),
                                not_in_common_set=int((~x.variant_id.isin(common)).sum()))
    # ---- eGFR lead of the +-1 Mb cis window (source_bridge) vs SuSiE window ----
    sb = SB[(SB.editing_site == site) & (SB.outcome == "eGFR")].iloc[0]
    el = sb.egfr_lead.split(";")[0]
    egr = G["eGFR"][G["eGFR"].RSID == el]
    elpos = int(egr.Pos_b37.iloc[0]) if len(egr) == 1 else None
    log["cis_window_eGFR_lead"] = dict(rsid=el, absz=float(sb.egfr_lead_absz), pos37=elpos,
                                       inside_susie_window=(elpos is not None and lo37 <= elpos <= hi37))
    # ---- attrition of strong edQTL variants (|z|>4), script e order ----
    xe_all = xe.set_index("variant_id")
    eg_ok = set(sets["eGFR"].variant_id); bu_ok = set(sets["BUN"].variant_id)
    eg_any = set(gwas_set("eGFR", c, lo37, hi37, bm).variant_id); bu_any = set(gwas_set("BUN", c, lo37, hi37, bm).variant_id)
    strong = ap[ap.z_edQTL_raw.abs() > 4].copy()
    for r in strong.itertuples():
        rs = r.variant_id; why = r.reason
        if not why:
            if rs not in eg_any:
                why = "not in eGFR file (rsID + pos + alleles)"
            elif rs not in bu_any:
                why = "not in BUN file (rsID + pos + alleles)"
            elif rs in xe_all.index and bool(xe_all.loc[rs, "drop_pal"]):
                why = "palindromic, panel freq 0.4-0.6 (strand unresolvable)"
            elif rs not in eg_ok:
                why = "eGFR freq discordant with panel (>0.2) or monomorphic"
            elif rs not in bu_ok:
                why = "BUN freq discordant with panel (>0.2) or monomorphic"
            elif rs in common:
                why = "included"
            else:
                why = "other (not in common set)"
        att_rows.append(dict(gene=gene, editing_site=site, tissue=tis, variant_id=rs, tss_distance=r.tss_distance,
                             pval_nominal=r.pval_nominal, abs_z=abs(r.z_edQTL_raw), status=why))
    A = pd.DataFrame([a for a in att_rows if a["gene"] == gene])
    summ.append(dict(gene=gene, n_allpairs_window=len(ap), n_abs_z_gt4=len(A), n_included=int((A.status == "included").sum()),
                     excluded_by_reason=";".join(f"{k}:{v}" for k, v in A[A.status != "included"].status.value_counts().items()),
                     allpairs_window_lead=ap.loc[ap.pval_nominal.idxmin(), "variant_id"],
                     allpairs_window_lead_status=A.set_index("variant_id").status.get(ap.loc[ap.pval_nominal.idxmin(), "variant_id"], "|z|<=4")))
    json.dump(log, open(os.path.join(OD, f"{gene}_full_log.json"), "w"), indent=1)
    say(gene, json.dumps({k: v for k, v in log.items() if k.endswith("_full") or k.startswith("cis_")}))
pd.DataFrame(att_rows).to_csv(os.path.join(P24, "susie_attrition.tsv"), sep="\t", index=False)
S = pd.DataFrame(summ); S.to_csv(os.path.join(P24, "susie_attrition_summary.tsv"), sep="\t", index=False)
say("attrition summary:\n" + S.to_string(index=False))
