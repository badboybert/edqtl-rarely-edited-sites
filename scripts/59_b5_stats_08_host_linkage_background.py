"""59_b5_stats_08_host_linkage_background.py - 4B5 item 5: allele-frequency-matched HOST-gene linkage background over the 17,707 instrumented sites (strand-aware hosts), selection-matched.

Author: Bertrand Chin-Ming Tan.
Host-gene linkage (nine tissues) of an edQTL lead = the lead variant is a significant GTEx v8 eQTL or sQTL pair with the HOST gene (strand-aware host v3, GENCODE v26 gene id) in any of the 9 tissues
(the definition behind registry host_qtl_unlinked_9tissue; script 19).  Units without an edited-strand host (intergenic; no host on the edited strand; non-A/T) are NOT ASSESSABLE (never counted as unlinked).
Backgrounds (rate of host-gene linkage among assessable units, by allele-frequency stratum):
  B1 all 17,707 instrumented sites (lead = best-per-site instrument)              B2 the 16,590 MR-tested sites       B3 the 1,607 MR-hit sites (per-outcome BH q<0.05 in >=1 outcome)  [screen selection]
  B4 colocalization-tested records WITHOUT support (883 minus the 218 S/M; record lead = official lead)  [coloc selection]       B5 all 883 colocalization records
Target: the 218 S/M records (205 assessable): observed host-gene linkage vs the expectation under each background at the S/M records' own allele-frequency mix.
Strata: GTEx MAF band of the lead's instrument ([0.01,0.05), [0.05,0.2), [0.2,0.5], as in the any-gene comparator); sensitivity: 10 MAF quantile bins of the background; and band x host gene class (protein-coding vs other).
E = sum of stratum rates over the target records; Var = sum r(1-r) (independent Bernoulli; records sharing a lead or host are not independent -> a unique (lead, host) sensitivity is also reported).
Inputs: results/phase4/b5/stats/item05_hostbg/{site_host_v3_17707.tsv (script 05), qtl_pairs/ (script 07)}, results/edqtl_instruments_best_per_site.tsv, results/edqtl_instruments.tsv, registry/coloc_records.tsv,
        results/phase4/b5/stats/item01_bh/site_level_bh.tsv (MR-hit status).
Outputs (results/phase4/b5/stats/item05_hostbg/): site_linkage_17707.tsv, record_linkage_883.tsv, background_rates.tsv, expected_vs_observed.tsv, claims.tsv, FINDINGS.txt
Run: python -X utf8 -I scripts/59_b5_stats_08_host_linkage_background.py
"""
import importlib.util, pathlib
spec = importlib.util.spec_from_file_location("C", pathlib.Path(__file__).with_name("59_b5_stats_00_common.py"))
C = importlib.util.module_from_spec(spec); spec.loader.exec_module(C)
import numpy as np, pandas as pd
from math import sqrt
from scipy.stats import norm

R = C.Run("08", "item05_hostbg")
say, check = R.say, R.check
D = R.dir
TIS = ["Adipose_Subcutaneous", "Artery_Tibial", "Whole_Blood", "Liver", "Heart_Atrial_Appendage", "Heart_Left_Ventricle", "Artery_Aorta", "Pancreas", "Adipose_Visceral_Omentum"]

# ---------------------------------------------------------------- inputs
hv = pd.read_csv(D / "site_host_v3_17707.tsv", sep="\t", dtype=str, keep_default_na=False)
check("host table: 17,707 unique sites", len(hv) == 17707 and hv.editing_site.is_unique)
best = pd.read_csv(C.ROOT / "results/edqtl_instruments_best_per_site.tsv", sep="\t")
check("best-per-site: 17,707 unique sites; same set as the host table", len(best) == 17707 and set(best.editing_site) == set(hv.editing_site))
ins = pd.read_csv(C.ROOT / "results/edqtl_instruments.tsv", sep="\t", usecols=["editing_site", "tissue", "variant_id", "maf"])
check("instrument rows unique per (editing_site, tissue)", not ins.duplicated(["editing_site", "tissue"]).any())
reg = pd.read_csv(C.ROOT / "registry/coloc_records.tsv", sep="\t", dtype=str, keep_default_na=False)
sm_mask = reg.tier_1e5.isin(["Strong", "Moderate"])
check("registry: 883 records, 218 S/M", len(reg) == 883 and int(sm_mask.sum()) == 218)

# QTL pairs: union over the 9 tissues and both kinds
pairs, any_lead = {}, set()
for t in TIS:
    for kind in ("eQTL", "sQTL"):
        p = pd.read_csv(D / "qtl_pairs" / f"{t}.{kind}.tsv", sep="\t", dtype=str)
        check(f"pair checkpoint {t} {kind} non-empty", len(p) > 0)
        pairs.setdefault(kind, set()).update(zip(p.variant_id, p.ensg))
        any_lead.update(p.variant_id)
host_pairs = pairs["eQTL"] | pairs["sQTL"]
say(f"(lead, ENSG) pairs: eQTL {len(pairs['eQTL']):,}, sQTL {len(pairs['sQTL']):,}, union {len(host_pairs):,}; leads with any significant pair {len(any_lead):,}")

# ---------------------------------------------------------------- site level (B1-B3)
s = best[["editing_site", "variant_id", "tissue", "maf"]].merge(hv[["editing_site", "edited_strand", "host_status_v3", "host_v3_gene_id_versionless", "host_v3_type"]],
                                                                  on="editing_site", how="left", validate="one_to_one")
check("site table complete", len(s) == 17707 and s.host_status_v3.notna().all())
s["assessable"] = s.host_status_v3 == "host"
check("assessable <=> an ENSG host id is present", bool((s.assessable == s.host_v3_gene_id_versionless.str.startswith("ENSG")).all()))
s["host_linked"] = [(v, h) in host_pairs if a else None for v, h, a in zip(s.variant_id, s.host_v3_gene_id_versionless, s.assessable)]
s["host_eQTL"] = [(v, h) in pairs["eQTL"] if a else None for v, h, a in zip(s.variant_id, s.host_v3_gene_id_versionless, s.assessable)]
s["host_sQTL"] = [(v, h) in pairs["sQTL"] if a else None for v, h, a in zip(s.variant_id, s.host_v3_gene_id_versionless, s.assessable)]
s["anygene_linked"] = s.variant_id.isin(any_lead)
check("host-linked implies any-gene-linked", bool((~s.host_linked.fillna(False).astype(bool) | s.anygene_linked).all()))
s["band"] = pd.cut(s.maf, [0, 0.01, 0.05, 0.2, 0.5000001], right=False, labels=["[0,0.01)", "[0.01,0.05)", "[0.05,0.2)", "[0.2,0.5]"]).astype(str)
check("every site has a MAF band", bool(s.band.isin(["[0,0.01)", "[0.01,0.05)", "[0.05,0.2)", "[0.2,0.5]"]).all()), str(s.band.value_counts().to_dict()))
s["pc"] = np.where(s.host_v3_type == "protein_coding", "protein_coding", np.where(s.assessable, "other", "NA"))
ho = pd.read_csv(C.ROOT / "results/phase4/b5/stats/item01_bh/site_level_bh.tsv", sep="\t", dtype=str)
hit_sites = set(ho[ho.sig_outcome == "True"].editing_site); tested_sites = set(ho.editing_site)
check("MR-hit sites = 1,607; MR-tested sites = 16,590", len(hit_sites) == 1607 and len(tested_sites) == 16590)
s["mr_tested"] = s.editing_site.isin(tested_sites); s["mr_hit"] = s.editing_site.isin(hit_sites)
check("host-linkage counts at the 16,590 tested sites are over sites with an MR test only", int(s.mr_tested.sum()) == 16590)
s.drop(columns=["tissue"]).rename(columns={"variant_id": "lead_variant_id"}).to_csv(D / "site_linkage_17707.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- record level (B4, B5, target)
r = reg[["record_key", "editing_site", "tissue", "outcome", "tier_1e5", "edqtl_lead_official", "host_status", "gene_id", "host_qtl_unlinked_9tissue", "anygene_qtl_unlinked_9tissue", "gene"]].copy()
r = r.merge(hv[["editing_site", "host_status_v3", "host_v3_gene_id_versionless", "host_v3_type"]], on="editing_site", how="left", validate="many_to_one")
check("registry host status/id equals the all-site host table at all 883 records", bool(((r.host_status == r.host_status_v3) & ((r.gene_id == r.host_v3_gene_id_versionless) | (r.host_status != "host"))).all()))
r["assessable"] = r.host_status_v3 == "host"
r = r.merge(ins.rename(columns={"variant_id": "ins_variant"}), on=["editing_site", "tissue"], how="left", validate="many_to_one")
check("every record has its (site, tissue) instrument and the instrument variant IS the official lead (883/883)", bool((r.ins_variant == r.edqtl_lead_official).all()))
bl = r.merge(best[["editing_site", "variant_id"]], on="editing_site", how="left", validate="many_to_one")
check("record lead equals the best-per-site lead at all 883 (so site-level and record-level MAF agree)", bool((bl.variant_id == bl.edqtl_lead_official).all()))
r["host_linked"] = [(v, h) in host_pairs if a else None for v, h, a in zip(r.edqtl_lead_official, r.host_v3_gene_id_versionless, r.assessable)]
r["anygene_linked"] = r.edqtl_lead_official.isin(any_lead)
r["band"] = pd.cut(r.maf, [0, 0.01, 0.05, 0.2, 0.5000001], right=False, labels=["[0,0.01)", "[0.01,0.05)", "[0.05,0.2)", "[0.2,0.5]"]).astype(str)
r["pc"] = np.where(r.host_v3_type == "protein_coding", "protein_coding", np.where(r.assessable, "other", "NA"))
r["SM"] = r.tier_1e5.isin(["Strong", "Moderate"])
# CONTROL: own pipeline reproduces the registry's nine-tissue flags at the S/M records
T = r[r.SM]
reg_linked = (T.host_qtl_unlinked_9tissue == "False")
mine = T.host_linked
a = T[T.assessable]
check("CONTROL: own host-linked equals registry host_qtl_unlinked_9tissue at all 205 assessable S/M records", bool(((a.host_qtl_unlinked_9tissue == "False") == a.host_linked.astype(bool)).all()),
      f"linked {int(a.host_linked.sum())} of {len(a)}")
check("CONTROL: own any-gene-linked equals registry anygene_qtl_unlinked_9tissue at all 218", bool(((T.anygene_qtl_unlinked_9tissue == "False") == T.anygene_linked).all()))
check("S/M observed host-gene linkage is the documented 184 of 205", int(a.host_linked.sum()) == 184 and len(a) == 205)
r.drop(columns=["host_status_v3"]).to_csv(D / "record_linkage_883.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- backgrounds
def rate_table(df, strata):
    g = df[df.assessable].groupby(strata).host_linked.agg(n="size", linked="sum")
    g["rate"] = g.linked.astype(float) / g.n
    return g


BG = {"B1 all 17,707 instrumented sites": s, "B2 16,590 MR-tested sites": s[s.mr_tested], "B3 1,607 MR-hit sites": s[s.mr_hit],
      "B4 coloc-tested records without support (665)": r[~r.SM], "B5 all 883 coloc records": r}
check("B4 has 665 records", int((~r.SM).sum()) == 665)
rows, rates_out = [], []
tgt = r[r.SM & r.assessable].copy()
tgt["hl"] = tgt.host_linked.astype(bool)
O, n = int(tgt.hl.sum()), len(tgt)


def expect(rt, strata_cols, tg, min_n=1):
    """expected linked count and variance for target rows given stratum rates rt (index = strata)"""
    key = tg[strata_cols].apply(tuple, axis=1) if len(strata_cols) > 1 else tg[strata_cols[0]]
    ps = np.array([rt.rate.get(k, np.nan) if len(strata_cols) == 1 else rt.rate.get(k, np.nan) for k in key])
    assert np.isfinite(ps).all(), f"target stratum absent from background: {set(key[~np.isfinite(ps)])}"
    return float(ps.sum()), float((ps * (1 - ps)).sum())


for bname, df in BG.items():
    nA = int(df.assessable.sum()); nL = int(df[df.assessable].host_linked.astype(bool).sum())
    rates_out.append(dict(background=bname, stratum="ALL", n_units=len(df), n_assessable=nA, host_linked=nL, rate=nL / nA))
    for strat_name, cols in (("MAF band", ["band"]), ("MAF band x host class", ["band", "pc"])):
        rt = rate_table(df, cols)
        for k, x in rt.iterrows():
            rates_out.append(dict(background=bname, stratum=f"{strat_name}: {k}", n_units=np.nan, n_assessable=int(x.n), host_linked=int(x.linked), rate=x.rate))
        E, V = expect(rt, cols, tgt)
        z = (O - E) / sqrt(V); rows.append(dict(background=bname, stratification=strat_name, n_target=n, observed=O, expected=E, diff_pp=100 * (O - E) / n, sd=sqrt(V), z=z, p_two_sided=2 * norm.sf(abs(z))))
    # unmatched (crude) rate
    E = n * nL / nA; V = n * (nL / nA) * (1 - nL / nA)
    z = (O - E) / sqrt(V); rows.append(dict(background=bname, stratification="none (crude rate)", n_target=n, observed=O, expected=E, diff_pp=100 * (O - E) / n, sd=sqrt(V), z=z, p_two_sided=2 * norm.sf(abs(z))))
    # 10 MAF quantile bins of the background
    d_ = df[df.assessable].copy()
    edges = np.unique(np.quantile(d_.maf, np.linspace(0, 1, 11))); edges[0] = 0; edges[-1] = 0.5000001
    d_["q"] = pd.cut(d_.maf, edges, right=False).astype(str)
    t_ = tgt.copy(); t_["q"] = pd.cut(t_.maf, edges, right=False).astype(str)
    rt = rate_table(d_, ["q"])
    E, V = expect(rt, ["q"], t_)
    z = (O - E) / sqrt(V); rows.append(dict(background=bname, stratification="MAF deciles of the background", n_target=n, observed=O, expected=E, diff_pp=100 * (O - E) / n, sd=sqrt(V), z=z, p_two_sided=2 * norm.sf(abs(z))))
ev = pd.DataFrame(rows)
# unique (lead, host) sensitivity of the target (records share leads and hosts)
tu = tgt.drop_duplicates(["edqtl_lead_official", "host_v3_gene_id_versionless"])
Ou, nu = int(tu.hl.sum()), len(tu)
ev_u = []
for bname, df in BG.items():
    rt = rate_table(df, ["band"]); E, V = expect(rt, ["band"], tu); z = (Ou - E) / sqrt(V)
    ev_u.append(dict(background=bname, stratification="MAF band, unique (lead, host) target pairs", n_target=nu, observed=Ou, expected=E, diff_pp=100 * (Ou - E) / nu, sd=sqrt(V), z=z, p_two_sided=2 * norm.sf(abs(z))))
ev = pd.concat([ev, pd.DataFrame(ev_u)], ignore_index=True)
pd.DataFrame(rates_out).to_csv(D / "background_rates.tsv", sep="\t", index=False, float_format="%.6g")
ev.to_csv(D / "expected_vs_observed.tsv", sep="\t", index=False, float_format="%.6g")
say(f"target: S/M records with a host: observed host-gene linkage {O} of {n} ({100 * O / n:.1f}%); unique (lead, host) pairs {Ou} of {nu}")
say("expected vs observed (MAF band):\n" + ev[ev.stratification == "MAF band"][["background", "observed", "expected", "diff_pp", "z", "p_two_sided"]].to_string(index=False))
say("expected vs observed (all):\n" + ev[["background", "stratification", "observed", "expected", "diff_pp", "z"]].to_string(index=False))
allr = pd.DataFrame(rates_out); say("background rates:\n" + allr[allr.stratum == "ALL"].to_string(index=False))
check("expected values lie in [0, n]", bool(((ev.expected >= 0) & (ev.expected <= ev.n_target)).all()))
check("tables written", len(pd.read_csv(D / "expected_vs_observed.tsv", sep="\t")) == len(ev) and len(pd.read_csv(D / "background_rates.tsv", sep="\t")) == len(rates_out))

# ---------------------------------------------------------------- claims / findings
P = D.relative_to(C.ROOT).as_posix()
for x in allr[allr.stratum == "ALL"].itertuples():
    R.claim(f"I5.rate.{x.background.split()[0]}", f"host-gene linkage (nine tissues) among assessable units: {x.background} (units / assessable / linked / rate)", f"{x.n_units} / {x.n_assessable} / {x.host_linked} / {100 * x.rate:.1f}%", f"{P}/background_rates.tsv", f"background == {x.background}, stratum ALL")
for x in allr[allr.stratum.str.startswith("MAF band:") & allr.background.str.startswith(("B1", "B4"))].itertuples():
    R.claim(f"I5.rate.{x.background.split()[0]}.{x.stratum.split(': ')[1]}", f"host-gene linkage in MAF band {x.stratum.split(': ')[1]}: {x.background} (assessable / linked / rate)", f"{x.n_assessable} / {x.host_linked} / {100 * x.rate:.1f}%", f"{P}/background_rates.tsv", f"background {x.background}; {x.stratum}")
R.claim("I5.target.observed", "S/M records with an edited-strand host: observed host-gene linkage, nine tissues", f"{O} of {n} ({100 * O / n:.1f}%)", f"{P}/record_linkage_883.tsv", "SM & assessable; host_linked")
R.claim("I5.target.unique", "same, unique (lead, host) pairs", f"{Ou} of {nu}", f"{P}/record_linkage_883.tsv", "drop_duplicates(edqtl_lead_official, host)")
for x in ev.itertuples():
    R.claim(f"I5.ev.{x.background.split()[0]}.{x.stratification.split(' (')[0].replace(' ', '_').replace(',', '')}", f"expected host-gene linkage at the S/M allele-frequency mix: {x.background}; {x.stratification} (observed / expected / difference pp / z / P)",
            f"{x.observed} / {x.expected:.1f} / {x.diff_pp:+.1f} / {x.z:+.2f} / {x.p_two_sided:.3g}", f"{P}/expected_vs_observed.tsv", f"background == {x.background}; stratification == {x.stratification}")
R.write_claims()
m = ev[ev.stratification == "MAF band"].set_index(ev[ev.stratification == "MAF band"].background.str.split().str[0])
b1 = allr[(allr.stratum == "ALL")].set_index(allr[allr.stratum == "ALL"].background.str.split().str[0])
R.write_findings(f"""4B5 ITEM 5 - allele-frequency-matched, selection-matched HOST-gene linkage background
scripts: 59_b5_stats_04 (reference bases of 1,117 more sites), _05 (strand-aware host v3 for all 17,707 sites, checked copy of 48_rederive_03), _07 (GTEx significant pairs), _08 (this analysis)   state: done_now

RESULT (host-gene linkage = lead is a significant GTEx v8 eQTL or sQTL pair with the strand-aware host gene in any of 9 tissues; non-assessable units have no edited-strand host)
  Observed at the S/M records with an edited-strand host: {O} of {n} ({100 * O / n:.1f}%) [equals registry host_qtl_unlinked_9tissue; unique (lead, host) pairs {Ou} of {nu}].
  Background rates (assessable units, crude): {'; '.join(f"{k} {int(v.host_linked)}/{int(v.n_assessable)} ({100 * v.rate:.1f}%)" for k, v in b1.iterrows())}.
  Expected at the S/M MAF mix (MAF-band stratified): {'; '.join(f"{k} {v.expected:.1f} (O-E {v.diff_pp:+.1f} pp, z {v.z:+.2f})" for k, v in m.iterrows())}.
  See expected_vs_observed.tsv for the crude, MAF-decile, band x host-class and unique-pair versions. B4 (coloc-tested records without support) is the selection-matched background; B3 (MR-hit sites) matches the screen selection;
  B1/B2 are the unselected universes.
  Interpretation limits: a difference between observed and expected is descriptive; it is not an enrichment test with a calibrated null, and agreement (small |z|) is not an equivalence claim (no equivalence margin was pre-specified).

METHOD  Reference bases for the 1,117 instrumented sites without an MR test were fetched by Ensembl REST GET (positive control: 150 re-fetched known sites, 150/150 equal); strand-aware host v3 was assigned by a checked copy of the existing host rules
  (reproduces the 16,590 existing rows on every column and p45 at the 1,607 MR-hit sites). Lead = best-per-site instrument (sites) or registry official lead (records). Significant pairs streamed from the 9 GTEx tissues' eQTL and sQTL files (same as script 19).
  Control: own pipeline reproduces the registry's nine-tissue host and any-gene flags at all S/M records (184 of 205 host-linked). Strata: MAF band of the lead instrument; sensitivity: MAF deciles, band x host class (protein-coding vs other).
INPUTS  see script docstring; outputs in results/phase4/b5/stats/item05_hostbg/ (site_linkage_17707.tsv, record_linkage_883.tsv, background_rates.tsv, expected_vs_observed.tsv).
CAVEATS
  1. Significant-pair linkage is a proxy: sub-threshold QTLs are not seen, and GTEx eQTL/sQTL power depends on host expression, which the MAF strata do not match; the band x host class stratification addresses host class only.
  2. Records are not independent (shared leads and hosts); the Bernoulli variance is therefore optimistic, and the unique (lead, host) version is reported beside it.
  3. Nine tissues only (kidney cortex and coronary artery have no GTEx eQTL/sQTL file here).
  4. Sites without an edited-strand host (intergenic or none on the edited strand) are outside every denominator.
""")
