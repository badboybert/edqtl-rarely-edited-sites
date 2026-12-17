# Author: Bertrand Chin-Ming Tan
# Independent Python implementation of Wakefield approximate Bayes factors and the five colocalization
# posteriors (Giambartolomei et al. 2014), quantitative traits, sdY estimated from varbeta, MAF and N.
import numpy as np


def logsumexp(x):
    m = np.max(x)
    return m + np.log(np.sum(np.exp(x - m)))


def logdiff(a, b):
    m = max(a, b)
    return m + np.log(np.exp(a - m) - np.exp(b - m))


def sdy_est(varbeta, maf, n):
    # regression through the origin of 2*N*maf*(1-maf) on 1/varbeta; slope = var(Y)
    x = 1.0 / varbeta
    y = 2.0 * n * maf * (1.0 - maf)
    cf = np.sum(x * y) / np.sum(x * x)
    if cf <= 0:
        raise ValueError("sdY estimate not positive")
    return np.sqrt(cf)


def labf_quant(beta, se, maf, n, prior_sd_units=0.15):
    beta, se, maf = (np.asarray(v, float) for v in (beta, se, maf))
    v = se ** 2
    sdy = sdy_est(v, maf, n)
    w = (prior_sd_units * sdy) ** 2
    r = w / (w + v)
    z = beta / se
    return 0.5 * (np.log(1.0 - r) + r * z * z)


def coloc_pp(l1, l2, p1=1e-4, p2=1e-4, p12=1e-5):
    s1, s2, s12 = logsumexp(l1), logsumexp(l2), logsumexp(l1 + l2)
    lh = np.array([0.0, np.log(p1) + s1, np.log(p2) + s2,
                   np.log(p1) + np.log(p2) + logdiff(s1 + s2, s12), np.log(p12) + s12])
    return np.exp(lh - logsumexp(lh))


def call3(pp):
    if pp[4] >= 0.8:
        return "SHARED"
    if pp[3] >= 0.8:
        return "DISTINCT"
    return "NOT ASSESSABLE"
