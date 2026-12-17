#!/usr/bin/env python
"""
46_calib883_04_verify_python_abf.py  (Phase 2b, S1B step 4: verification on a DIFFERENT tool stack)  -- python -I

Independent numpy re-implementation of coloc.abf (Wakefield ABF, sdY.est, adjust_prior, combine.abf; formulas read from
coloc 5.2.3 source, not from memory) fed from the same cached inputs as scripts/35. It recomputes H0-H4 at both priors
for EVERY run in results/phase2/p46_calib883/coloc_runs_raw.tsv (all 883 records x every scenario: c1, cmed, cmin, cmax)
and compares with the R/coloc output. Nothing is sampled. Also asserts each scenario's c_value equals the c in
c_factors_site_tissue.tsv (c for cmed; c_min; c_max; 1 for c1) so the R run used the factors step 1 wrote.
Output: python_abf_check.tsv, python_abf_check.json.   Log: logs/phase2b_S1B_pyabf.log
"""
import json, os, time
import numpy as np
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
SB = os.path.join(ROOT, "results", "stageB")
OD = os.path.join(ROOT, "results", "phase2", "p46_calib883")
LOG = open(os.path.join(ROOT, "logs", "phase2b_S1B_pyabf.log"), "a", buffering=1)


def say(*a):
    m = f"[{time.strftime('%H:%M:%S')}] " + " ".join(str(x) for x in a)
    print(m, flush=True)
    LOG.write(m + "\n")


NED = {"Adipose-Subcutaneous": 581, "Artery-Tibial": 584, "Whole-Blood": 670, "Liver": 208, "Pancreas": 305,
       "Adipose-Visceral-Omentum": 469, "Artery-Aorta": 387, "Heart-Atrial-Appendage": 372, "Heart-Left-Ventricle": 386,
       "Artery-Coronary": 213, "Kidney-Cortex": 73}
OUT = {"HF": ("cc", 241501), "AF": ("cc", 1030836), "Stroke": ("cc", 1308460), "NAFLD": ("cc", 778614),
       "eGFR": ("quant", 567460), "CKD": ("cc", 480698)}


def logsum(x):
    m = np.max(x)
    return m + np.log(np.sum(np.exp(x - m)))


def logdiff(x, y):
    m = max(x, y)
    return m + np.log(np.exp(x - m) - np.exp(y - m))


def sdy_est(vbeta, maf, n):
    oneover = 1.0 / vbeta
    nvx = 2.0 * n * maf * (1.0 - maf)
    cf = np.sum(oneover * nvx) / np.sum(oneover ** 2)      # lm(nvx ~ oneover - 1)
    assert cf >= 0
    return np.sqrt(cf)


def labf(beta, V, typ, maf, n):
    sdY = sdy_est(V, maf, n) if typ == "quant" else 1.0
    sd_prior = 0.15 * sdY if typ == "quant" else 0.2
    r = sd_prior ** 2 / (sd_prior ** 2 + V)
    z = beta / np.sqrt(V)
    return 0.5 * (np.log(1 - r) + r * z ** 2)


def adjust(p, n):
    return 1.0 / (n + 1) if n * p >= 1 else p


def combine(l1, l2, p1, p2, p12):
    lsum = l1 + l2
    a = np.array([0.0, np.log(p1) + logsum(l1), np.log(p2) + logsum(l2),
                  np.log(p1) + np.log(p2) + logdiff(logsum(l1) + logsum(l2), logsum(lsum)), np.log(p12) + logsum(lsum)])
    return np.exp(a - logsum(a))


reg = pd.read_csv(os.path.join(ROOT, "registry", "coloc_records.tsv"), sep="\t")
raw = pd.read_csv(os.path.join(OD, "coloc_runs_raw.tsv"), sep="\t")
cf = pd.read_csv(os.path.join(OD, "c_factors_site_tissue.tsv"), sep="\t").set_index(["editing_site", "tissue"])
assert (raw.model_status == "resolved").all()
otab = {}
for o in OUT:
    d = pd.read_csv(os.path.join(SB, f"outcome_{o}.tsv"), sep="\t")
    d = d[d.rsid.astype(str).str.startswith("rs") & d.beta.notna() & d.se.notna() & (d.se > 0) & (d.eaf > 0) & (d.eaf < 1)]
    otab[o] = d.drop_duplicates("rsid")
etab = {}
for t in sorted(reg.tissue.unique()):
    d = pd.read_csv(os.path.join(SB, f"edqtl_cis_{t}.tsv"), sep="\t")
    etab[t] = d[d.rsid.astype(str).str.startswith("rs") & d.slope_se.notna() & (d.slope_se > 0) & (d.maf > 0) & (d.maf < 1)]
egrp = {t: dict(tuple(d.groupby("editing_site"))) for t, d in etab.items()}
HC = [f"H{i}_{p}" for p in ("1e5", "1e6") for i in range(5)]
rawg = dict(tuple(raw.groupby("record_key")))
res = []
t0 = time.time()
for n_, r in enumerate(reg.itertuples(index=False)):
    m = egrp[r.tissue][r.editing_site].merge(otab[r.outcome], on="rsid")
    assert len(m) == r.nSNP and not m.rsid.duplicated().any()
    typ2, N2 = OUT[r.outcome]
    l2 = labf(m.beta.values, m.se.values ** 2, typ2, m.eaf.values, N2)
    f = cf.loc[(r.editing_site, r.tissue)]
    for x in rawg[r.record_key].itertuples(index=False):
        exp_c = {"c1": 1.0, "cmed": f.c, "cmin": f.c_min, "cmax": f.c_max}[x.scenario]
        assert abs(x.c_value - exp_c) < 1e-12, (r.record_key, x.scenario, x.c_value, exp_c)
        l1 = labf(m.slope.values, (m.slope_se.values * x.c_value) ** 2, "quant", m.maf.values, NED[r.tissue])
        n = len(m)
        p1, p2 = adjust(1e-4, n), adjust(1e-4, n)
        a = combine(l1, l2, p1, p2, adjust(1e-5, n))
        b = combine(l1, l2, p1, p2, adjust(1e-6, n))
        mine = np.concatenate([a, b])
        theirs = np.array([getattr(x, h) for h in HC])
        res.append(dict(record_key=r.record_key, scenario=x.scenario, c_value=x.c_value, max_abs_dH=float(np.abs(mine - theirs).max())))
    if (n_ + 1) % 200 == 0:
        say(f"{n_ + 1}/883 records; {time.time() - t0:.0f}s")
R = pd.DataFrame(res)
assert len(R) == len(raw) and set(zip(R.record_key, R.scenario)) == set(zip(raw.record_key, raw.scenario))
R.to_csv(os.path.join(OD, "python_abf_check.tsv"), sep="\t", index=False, float_format="%.3g")
summ = dict(n_runs_checked=len(R), n_records=int(R.record_key.nunique()), max_abs_dH_overall=float(R.max_abs_dH.max()),
            max_abs_dH_by_scenario={k: float(v) for k, v in R.groupby("scenario").max_abs_dH.max().items()},
            n_runs_by_scenario={k: int(v) for k, v in R.groupby("scenario").size().items()})
json.dump(summ, open(os.path.join(OD, "python_abf_check.json"), "w"), indent=1)
say("PYTHON-ABF vs R coloc.abf: " + json.dumps(summ))
assert summ["max_abs_dH_overall"] < 1e-8, summ
