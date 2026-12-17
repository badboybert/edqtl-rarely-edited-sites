"""Author: Bertrand Chin-Ming Tan. 60_reframe_02_unit_ladder.py -- K24 tasks 1-2 (user, 2026-11-23): the definition ladder at the UNIT level, and check D.

Editing-specific = the edQTL lead variant is NOT a significant GTEx v8 eQTL/sQTL pair within the rung's scope (rungs 1-4 as in
60_reframe_01_definition_ladder.py, whose per-record flags this script reads). Record-level values are not printed anywhere (K24).

Task 1 (unit of inference). One row per unique unit; the flag is constant within a unit (asserted):
  rung 1 host gene, index tissue  -> unit (lead, host, tissue)      rung 2 any gene, index tissue  -> unit (lead, tissue)
  rung 3 host gene, nine tissues  -> unit (lead, host)              rung 4 any gene, nine tissues  -> unit (lead)
  A unit is 'colocalizing' when at least one of its colocalization tests has strong or moderate support (tier_1e5 Strong/Moderate),
  else 'other' (tested, no support). Unit MAF band = band of the unit's median instrument MAF; lead strength = max -log10 edQTL P
  (registry edqtl_lead_official_p) over the unit's tests.
  O/E: observed editing-specific colocalizing units vs the expectation at the other units' MAF-band rates; 95% CI = exact Poisson CI of O / E.
  OR: logistic regression of editing-specific on colocalizing + lead strength + MAF band, unit level, SEs clustered on the lead variant
  (units of rungs 1-3 can share a lead). Rung 4 has a single colocalizing event: OR reported but flagged.
Task 2 (check D). All 883 colocalization tests: editing-specific (rungs 1-3) ~ strong/moderate support + outcome GWAS -log10 P at the edQTL lead
  (mr_screen_all.tsv 'op' at the record's instrument, which IS the official lead at 883/883, asserted in 59_b5_stats_08) + lead strength +
  MAF band; SEs clustered on the lead. Also the same model without the GWAS term, to show what the adjustment changes.
Outputs (results/phase4/reframe/): unit_ladder.tsv, unit_ladder_units_r{1..4}.tsv, check_d.tsv, claims.tsv (facts format), run_02.log.
Run: python -X utf8 -I scripts/60_reframe_02_unit_ladder.py
"""
import pathlib
import sys

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import chi2

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import phase4_numfmt as NF  # noqa: E402

OUT = ROOT / "results/phase4/reframe"
LOG = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.append(s)


def check(name, ok, detail=""):
    say(("PASS " if ok else "FAIL ") + name + (f" -- {detail}" if detail else ""))
    if not ok:
        (OUT / "run_02.log").write_text("\n".join(LOG) + "\n", encoding="utf-8")
        sys.exit(1)


f3 = lambda x: NF.fmt(x, ".2f")            # noqa: E731  OR / O/E to 2 decimals (D16 half-up)
fp = lambda x: NF.fmt(x, ".2g") if x >= 1e-3 else NF.fmt(x, ".1e")   # noqa: E731
f1 = lambda x: NF.fmt(x, ".1f")            # noqa: E731

r = pd.read_csv(OUT / "definition_ladder_records.tsv", sep="\t", dtype={"linked_r1": object, "linked_r2": object, "linked_r3": object})
check("883 records from rung file", len(r) == 883 and int(r.SM.sum()) == 218)
reg = pd.read_csv(ROOT / "registry/coloc_records.tsv", sep="\t", dtype=str, keep_default_na=False, usecols=["record_key", "edqtl_lead_official_p"])
r = r.merge(reg, on="record_key", how="left", validate="one_to_one")
r["lead_mlp"] = -np.log10(r.edqtl_lead_official_p.astype(float))
check("edQTL lead P present and positive at 883", bool(np.isfinite(r.lead_mlp).all()))
mr = pd.read_csv(ROOT / "results/mr_screen_all.tsv", sep="\t", usecols=["outcome", "editing_site", "tissue", "op"])
check("mr_screen key unique", not mr.duplicated(["outcome", "editing_site", "tissue"]).any())
r = r.merge(mr, on=["outcome", "editing_site", "tissue"], how="left", validate="many_to_one")
check("outcome GWAS P at the lead found for 883/883", bool(r.op.notna().all()) and bool((r.op > 0).all()), f"min op {r.op.min()}")
r["gwas_mlp"] = -np.log10(r.op)

BANDS = [0, 0.01, 0.05, 0.2, 0.5000001]
LAB = ["[0,0.01)", "[0.01,0.05)", "[0.05,0.2)", "[0.2,0.5]"]
RUNGS = {"r1": ("host gene, index tissue", ["edqtl_lead_official", "host_v3_gene_id_versionless", "tissue"]),
         "r2": ("any gene, index tissue", ["edqtl_lead_official", "tissue"]),
         "r3": ("host gene, nine tissues", ["edqtl_lead_official", "host_v3_gene_id_versionless"]),
         "r4": ("any gene, nine tissues", ["edqtl_lead_official"])}


def tobool(s):
    return s.map({"True": True, "False": False, True: True, False: False})


def logit(df, y, xs, cat, groups):
    X = pd.get_dummies(df[xs + [cat]], columns=[cat], drop_first=True, dtype=float)
    X = sm.add_constant(X, has_constant="add").astype(float)
    m = sm.GLM(df[y].astype(float), X, family=sm.families.Binomial()).fit(cov_type="cluster", cov_kwds={"groups": pd.factorize(df[groups])[0], "use_correction": True})   # Stata small-sample correction G/(G-1)*(N-1)/(N-K) (statsmodels default, made explicit)
    return m


lad, claims, units_n = [], [], {}
for k, (label, key) in RUNGS.items():
    col = f"linked_{k}"
    d = r[r[col].notna()].copy()
    d["spec"] = ~tobool(d[col]).astype(bool)
    g = d.groupby(key, dropna=False)
    nflag = g.spec.nunique()
    check(f"{k}: editing-specific flag constant within every unit", bool((nflag == 1).all()), f"{len(nflag)} units")
    u = g.agg(spec=("spec", "first"), coloc=("SM", "any"), maf=("maf", "median"), lead_mlp=("lead_mlp", "max"), n_tests=("record_key", "size")).reset_index()
    u["band"] = pd.cut(u.maf, BANDS, right=False, labels=LAB).astype(str)
    u.to_csv(OUT / f"unit_ladder_units_{k}.tsv", sep="\t", index=False)
    tg, bg = u[u.coloc], u[~u.coloc]
    o, n, ob, nb = int(tg.spec.sum()), len(tg), int(bg.spec.sum()), len(bg)
    rate = bg.groupby("band").spec.mean()
    check(f"{k}: every colocalizing unit's band has other units", bool(tg.band.isin(rate.index).all()))
    E = float(tg.band.map(rate).sum())
    lo = chi2.ppf(0.025, 2 * o) / 2 if o > 0 else 0.0
    hi = chi2.ppf(0.975, 2 * (o + 1)) / 2
    m = logit(u.assign(coloc_f=u.coloc.astype(float)), "spec", ["coloc_f", "lead_mlp"], "band", "edqtl_lead_official")
    orr, (cl, ch), p = float(np.exp(m.params["coloc_f"])), np.exp(m.conf_int().loc["coloc_f"]).tolist(), float(m.pvalues["coloc_f"])
    lad.append(dict(rung=k, scope=label, unit=" x ".join(c.replace("edqtl_lead_official", "lead").replace("host_v3_gene_id_versionless", "host") for c in key),
                    coloc_spec=o, coloc_units=n, coloc_pct=100 * o / n, other_spec=ob, other_units=nb, other_pct=100 * ob / nb,
                    expected=E, oe=o / E, oe_lo=lo / E, oe_hi=hi / E, OR=orr, OR_lo=cl, OR_hi=ch, OR_p=p, n_leads=u.edqtl_lead_official.nunique()))
    pre = f"L.{k}"
    claims += [(f"{pre}.coloc", f"ladder rung {k[1]} ({label}), unit = {lad[-1]['unit']}: colocalizing units editing-specific",
                f"{o} of {n} ({f1(100 * o / n)}%)", "results/phase4/reframe/unit_ladder.tsv", f"rung == {k}; coloc_spec, coloc_units, coloc_pct"),
               (f"{pre}.other", f"ladder rung {k[1]} ({label}): other tested units editing-specific",
                f"{ob} of {nb} ({f1(100 * ob / nb)}%)", "results/phase4/reframe/unit_ladder.tsv", f"rung == {k}; other_spec, other_units, other_pct"),
               (f"{pre}.oe", f"ladder rung {k[1]} ({label}): observed / expected at the other units' MAF-band rates, O/E (95% CI, exact Poisson)",
                f"{o} / {f1(E)}; {f3(o / E)} ({f3(lo / E)}-{f3(hi / E)})", "results/phase4/reframe/unit_ladder.tsv", f"rung == {k}; coloc_spec, expected, oe, oe_lo, oe_hi"),
               (f"{pre}.or", f"ladder rung {k[1]} ({label}): odds ratio, colocalizing vs other units, adjusted for lead strength and MAF band, SEs clustered on lead with small-sample correction (95% CI; P)",
                f"{f3(orr)} ({f3(cl)}-{f3(ch)}); P {fp(p)}", "results/phase4/reframe/unit_ladder.tsv", f"rung == {k}; OR, OR_lo, OR_hi, OR_p")]
    say(f"{k} {label}: coloc {o}/{n} ({100*o/n:.1f}%), other {ob}/{nb} ({100*ob/nb:.1f}%), E {E:.1f}, O/E {o/E:.2f} ({lo/E:.2f}-{hi/E:.2f}), "
        f"OR {orr:.2f} ({cl:.2f}-{ch:.2f}) P {p:.2g}; leads {u.edqtl_lead_official.nunique()}")
lad = pd.DataFrame(lad)
lad.to_csv(OUT / "unit_ladder.tsv", sep="\t", index=False)

# ---- check D (record level, all 883; SEs clustered on lead)
dres = []
for k in ("r1", "r2", "r3"):
    col = f"linked_{k}"
    d = r[r[col].notna()].copy()
    d["spec"] = (~tobool(d[col]).astype(bool)).astype(float)
    d["coloc_f"] = d.SM.astype(float)
    full = logit(d, "spec", ["coloc_f", "gwas_mlp", "lead_mlp"], "band", "edqtl_lead_official")
    base = logit(d, "spec", ["coloc_f", "lead_mlp"], "band", "edqtl_lead_official")
    ci_f, ci_b = np.exp(full.conf_int()), np.exp(base.conf_int())
    dres.append(dict(rung=k, n_tests=len(d), n_leads=d.edqtl_lead_official.nunique(),
                     OR_coloc_adj=float(np.exp(full.params["coloc_f"])), lo_adj=ci_f.loc["coloc_f", 0], hi_adj=ci_f.loc["coloc_f", 1], p_adj=float(full.pvalues["coloc_f"]),
                     OR_gwas_per_unit=float(np.exp(full.params["gwas_mlp"])), lo_g=ci_f.loc["gwas_mlp", 0], hi_g=ci_f.loc["gwas_mlp", 1], p_g=float(full.pvalues["gwas_mlp"]),
                     OR_coloc_noGWAS=float(np.exp(base.params["coloc_f"])), lo_b=ci_b.loc["coloc_f", 0], hi_b=ci_b.loc["coloc_f", 1], p_b=float(base.pvalues["coloc_f"])))
    x = dres[-1]
    claims += [(f"D.{k}.coloc_adj", f"check D rung {k[1]}: odds ratio for strong/moderate colocalization, adjusted for outcome GWAS -log10 P at the lead, lead strength and MAF band; 883-test model, SEs clustered on lead with small-sample correction (95% CI; P)",
                f"{f3(x['OR_coloc_adj'])} ({f3(x['lo_adj'])}-{f3(x['hi_adj'])}); P {fp(x['p_adj'])}", "results/phase4/reframe/check_d.tsv", f"rung == {k}; OR_coloc_adj, lo_adj, hi_adj, p_adj"),
               (f"D.{k}.gwas", f"check D rung {k[1]}: odds ratio per unit outcome GWAS -log10 P at the lead (same model)",
                f"{NF.fmt(x['OR_gwas_per_unit'], '.3f')} ({NF.fmt(x['lo_g'], '.3f')}-{NF.fmt(x['hi_g'], '.3f')}); P {fp(x['p_g'])}", "results/phase4/reframe/check_d.tsv", f"rung == {k}; OR_gwas_per_unit, lo_g, hi_g, p_g"),
               (f"D.{k}.coloc_noGWAS", f"check D rung {k[1]}: odds ratio for colocalization without the GWAS term (comparison model)",
                f"{f3(x['OR_coloc_noGWAS'])} ({f3(x['lo_b'])}-{f3(x['hi_b'])}); P {fp(x['p_b'])}", "results/phase4/reframe/check_d.tsv", f"rung == {k}; OR_coloc_noGWAS, lo_b, hi_b, p_b")]
    say(f"check D {k}: OR coloc adj {x['OR_coloc_adj']:.2f} ({x['lo_adj']:.2f}-{x['hi_adj']:.2f}) P {x['p_adj']:.2g}; per-unit GWAS -log10P OR {x['OR_gwas_per_unit']:.3f} "
        f"({x['lo_g']:.3f}-{x['hi_g']:.3f}) P {x['p_g']:.2g}; without GWAS term OR {x['OR_coloc_noGWAS']:.2f} ({x['lo_b']:.2f}-{x['hi_b']:.2f}) P {x['p_b']:.2g}")
pd.DataFrame(dres).to_csv(OUT / "check_d.tsv", sep="\t", index=False)
pd.DataFrame(claims, columns=["claim_id", "claim", "value", "source_file", "locator"]).to_csv(OUT / "claims.tsv", sep="\t", index=False)
say("\n" + lad.round(4).to_string(index=False))
(OUT / "run_02.log").write_text("\n".join(LOG) + "\n", encoding="utf-8")
