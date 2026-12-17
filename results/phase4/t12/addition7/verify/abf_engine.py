# Addition 7 re-derivation: Wakefield ABF + coloc posteriors by hand (numpy only).
# Formulas transcribed from coloc 5.2.3 source (approx.bf.estimates, sdY.est, combine.abf, logsum, logdiff,
# adjust_prior); coloc.abf itself is never called.
import math
import numpy as np


def logsum(x):
    x = np.asarray(x, dtype=float)
    m = x.max()
    return m + math.log(np.exp(x - m).sum())


def logdiff(x, y):
    m = max(x, y)
    return m + math.log(math.exp(x - m) - math.exp(y - m))


def sdy_est(varbeta, maf, n):
    """coloc:::sdY.est: lm(2*N*maf*(1-maf) ~ 1/varbeta - 1); sdY = sqrt(slope)."""
    oneover = 1.0 / np.asarray(varbeta, float)
    nvx = 2.0 * n * np.asarray(maf, float) * (1.0 - np.asarray(maf, float))
    cf = float((nvx * oneover).sum() / (oneover * oneover).sum())
    if cf < 0:
        raise ValueError("estimated sdY negative")
    return math.sqrt(cf)


def labf(beta, se, kind, maf=None, n=None):
    """coloc:::approx.bf.estimates. kind 'quant': prior SD 0.15*sdY (sdY estimated); 'cc': prior SD 0.2."""
    beta = np.asarray(beta, float)
    se = np.asarray(se, float)
    v = se * se
    z = beta / se
    if kind == "quant":
        sdy = sdy_est(v, maf, n)
        sp = 0.15 * sdy
    elif kind == "cc":
        sdy = float("nan")
        sp = 0.2
    else:
        raise ValueError(kind)
    r = sp * sp / (sp * sp + v)
    return 0.5 * (np.log(1.0 - r) + r * z * z), sdy


def adjust_prior(p, nsnps):
    return 1.0 / (nsnps + 1) if nsnps * p >= 1 else p


def combine(l1, l2, p1=1e-4, p2=1e-4, p12=1e-5):
    n = len(l1)
    assert n == len(l2) and n > 0
    p1 = adjust_prior(p1, n)
    p2 = adjust_prior(p2, n)
    p12 = adjust_prior(p12, n)
    ls = l1 + l2
    h = [0.0,
         math.log(p1) + logsum(l1),
         math.log(p2) + logsum(l2),
         math.log(p1) + math.log(p2) + logdiff(logsum(l1) + logsum(l2), logsum(ls)),
         math.log(p12) + logsum(ls)]
    d = logsum(h)
    return [math.exp(x - d) for x in h]


def snp_pp_h4(l1, l2):
    ls = l1 + l2
    return np.exp(ls - logsum(ls))


def grade(h3, h4, low):
    """scripts/36_build_registry.py grade(), re-typed."""
    rcp = h4 / (h3 + h4) if (h3 + h4) > 0 else float("nan")
    if h4 >= 0.80 and h4 / max(h3, 1e-9) >= 5:
        return "Strong"
    if h4 >= 0.50 and rcp >= 0.66:
        return "Moderate"
    if rcp >= 0.50 and h4 >= 0.20:
        return "Suggestive"
    if h3 >= 0.80:
        return "Distinct"
    return "LowPower" if low else "Ambiguous"


def label(h):
    t = grade(h[3], h[4], sum(h[:3]) >= 0.80)
    if t in ("Strong", "Moderate"):
        return "SHARED (%s)" % t
    if h[3] >= 0.80:
        return "DISTINCT"
    return "UNDECIDED (%s)" % t


def p_from_z(z):
    return math.erfc(abs(z) / math.sqrt(2.0))


def coloc(b1, s1, kind1, b2, s2, kind2, maf1=None, n1=None, maf2=None, n2=None):
    l1, sd1 = labf(b1, s1, kind1, maf1, n1)
    l2, sd2 = labf(b2, s2, kind2, maf2, n2)
    a = combine(l1, l2, p12=1e-5)
    b = combine(l1, l2, p12=1e-6)
    return dict(h5=a, h6=b, l1=l1, l2=l2, pp4=snp_pp_h4(l1, l2), sdY1=sd1, sdY2=sd2)
