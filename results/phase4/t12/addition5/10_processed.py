# Author: Bertrand Chin-Ming Tan
# T12 Addition 5 (addition5/PLAN.md), step 1: rebuild the processed editing value per entering pair in the nine tissues
# and compute the per-pair quantities. Resumable: one checkpoint per tissue in ckpt/<Tissue>.tsv; finished tissues skipped.
# Run: python -X utf8 -I -u results/phase4/t12/addition5/10_processed.py
import os, sys, gzip, tarfile, time, json
import numpy as np, pandas as pd
from scipy.stats import rankdata, norm
A5 = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(A5, "..", "run"))
from common import *
HERE = A5; CK = os.path.join(A5, "ckpt"); os.makedirs(CK, exist_ok=True)
LOG = open(os.path.join(A5, "10_processed.log"), "a", encoding="utf-8")
def say(*a):
    s = time.strftime("%H:%M:%S ") + " ".join(str(x) for x in a); print(s, flush=True); LOG.write(s + "\n"); LOG.flush()
MTAR = os.path.join(ROOT, "data", "edqtl", "phenotype_matrices.SUBSET-editing-levels-only.DO-NOT-USE-for-presence-absence.tar")
TPMDIRS = [os.path.join(ROOT, "results", "phase4", "t9_measurement", "downloads"), os.path.join(ROOT, "results", "phase4", "t11", "A2_expression_adjustment", "downloads")]
COMBOS = [(z, f, n) for z in ("clip", "offset") for f in ("median", "mean") for n in ("rank", "z")]
MINZ = 10

def INT(y): return norm.ppf((rankdata(y) - 0.375) / (len(y) + 0.25))
def spear(a, b):
    if len(a) < 3 or np.std(a) == 0 or np.std(b) == 0: return np.nan
    ra, rb = rankdata(a), rankdata(b); return round(float(np.corrcoef(ra, rb)[0, 1]), 9)                      # rounded so that a median of +1 and -1 is exactly 0
def pear(a, b):
    if np.std(a) == 0 or np.std(b) == 0: return np.nan
    return float(np.corrcoef(a, b)[0, 1])

def processed(x, lt, zero, fill, normn):
    """x: levels with nan for samples below 20 reads; lt: log2(TPM+1). Returns processed value and the slope of the logit level on lt."""
    ok = ~np.isnan(x)
    v = np.clip(x, 0.001, 0.999) if zero == "clip" else (x + 0.01) / 1.02
    f = np.nanmedian(v) if fill == "median" else np.nanmean(v)
    y = np.where(ok, v, f); y = np.log(y / (1 - y))
    lc = lt - lt.mean(); yc = y - y.mean(); b = float((lc * yc).sum() / (lc ** 2).sum()); res = yc - b * lc
    if np.ptp(y) < 1e-12 or np.ptp(res) < 1e-9: return None, float("nan")      # constant value (all measured levels zero): floating noise must not be ranked (fix after re-derivation)
    return (INT(res) if normn == "rank" else res / res.std(ddof=1)), b

def tpm_for(t, want):
    fn = "gene_tpm_2017-06-05_v8_%s.gct.gz" % t.lower().replace("-", "_")
    p = [os.path.join(d, fn) for d in TPMDIRS if os.path.exists(os.path.join(d, fn))]; assert p, "no TPM file for " + t
    out = {}
    with gzip.open(p[0], "rt") as f:
        f.readline(); f.readline(); cols = f.readline().rstrip("\n").split("\t"); assert cols[1] == "Name"
        for ln in f:
            a = ln.split("\t", 3); g = a[1].split(".")[0]
            if g in want and "_PAR_Y" not in a[1]: out[g] = np.array(a[3].rstrip("\n").split("\t"), dtype=float)
    return cols[3:], out

d = load_sites(); e = entering(d[d.nine], "host_sa"); say("entering pairs, nine tissues", len(e))
mt = tarfile.open(MTAR)
for t in NINE:
    out = os.path.join(CK, t + ".tsv")
    if os.path.exists(out): say(t, "checkpoint found, skipped"); continue
    et = e[e.tissue == t]; want = dict(zip(et.site, et.host)); tcols, TP = tpm_for(t, set(et.host)); assert set(et.host) <= set(TP), "host without TPM"
    rows = []; seen = set()
    with gzip.open(mt.extractfile(t + ".20cov.60samps.txt.gz"), "rt") as f:
        mcols = f.readline().rstrip("\n").split("\t")[1:]; pos = {c: i for i, c in enumerate(tcols)}; tix = np.array([pos[c] for c in mcols])
        for ln in f:
            sid, rest = ln.split("\t", 1); c, p = sid.rsplit("_", 1); key = "%s_%d" % (c, int(p) + 1)
            if key not in want: continue
            assert key not in seen; seen.add(key)
            x = np.array([float(z) if z != "NA" else np.nan for z in rest.rstrip("\n").split("\t")]); tp = TP[want[key]][tix]; lt = np.log2(tp + 1); it = INT(tp)
            ok = ~np.isnan(x); zm = ok & (x == 0); mm = ~ok
            r = dict(tissue=t, site=key, n=len(x), n_missing=int(mm.sum()), n_zero=int(zm.sum()), n_nonzero=int((ok & (x > 0)).sum()))
            for (z, fl, nn) in COMBOS:
                k = "%s_%s_%s" % (z, fl, nn); pv, b = processed(x, lt, z, fl, nn); r["b_" + k] = b
                if pv is None: r["rhozero_" + k] = r["rhomiss_" + k] = r["rall_" + k] = np.nan; continue
                r["rhozero_" + k] = spear(pv[zm], tp[zm]) if zm.sum() >= MINZ else np.nan
                r["rhomiss_" + k] = spear(pv[mm], tp[mm]) if mm.sum() >= MINZ else np.nan
                r["rall_" + k] = pear(pv, it)
            rows.append(r)
    assert seen == set(want), (t, len(set(want) - seen))
    pd.DataFrame(rows).to_csv(out + ".tmp", sep="\t", index=False, float_format="%.10g"); os.replace(out + ".tmp", out); say(t, "pairs", len(rows))
say("DONE")
