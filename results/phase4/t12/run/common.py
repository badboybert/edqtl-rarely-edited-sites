# Author: Bertrand Chin-Ming Tan
# T12 shared helpers (first analysis): loading the extraction tables, majority units, block bootstrap (PLAN_COMMON C1, C4, C5).
import os, glob
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))
EXT = os.path.join(HERE, "ext")
NINE = ["Adipose-Subcutaneous", "Adipose-Visceral-Omentum", "Artery-Aorta", "Artery-Tibial", "Heart-Atrial-Appendage",
        "Heart-Left-Ventricle", "Liver", "Pancreas", "Whole-Blood"]
SEED, NBOOT, MINN = 20261128, 2000, 20

def load_sites():
    fs = sorted(glob.glob(os.path.join(EXT, "*.sites.tsv"))); assert len(fs) == 49, len(fs)
    d = pd.concat([pd.read_csv(f, sep="\t", dtype={"host_sa": str, "host_t11": str, "region": str, "region_detail": str}, keep_default_na=False,
                               na_values={"edqtl_slope": [""], "host_sa_eqtl_slope": [""], "host_t11_eqtl_slope": [""], "n_samples": [""], "n_missing": [""],
                                          "n_zero": [""], "median": ["", "nan"], "n_nonzero_with_tpm": [""], "rho_nonzero_tpm": ["", "nan"]}) for f in fs], ignore_index=True)
    b = pd.read_csv(os.path.join(EXT, "lead_blocks.tsv"), sep="\t", keep_default_na=False)
    d = d.merge(b[["lead", "block"]], on="lead", how="left"); assert d.block.notna().all() and (d.block != "").all()
    d["rho_nonzero_tpm"] = d["rho_nonzero_tpm"].astype(str).str.replace("np.float64(", "", regex=False).str.rstrip(")")   # numpy 2 repr in the extraction output
    for c in ["edqtl_slope", "host_sa_eqtl_slope", "host_t11_eqtl_slope", "n_samples", "n_missing", "n_zero", "median", "n_nonzero_with_tpm", "rho_nonzero_tpm", "lead_dist", "in_matrix"]:
        d[c] = pd.to_numeric(d[c], errors="coerce")
    d["nine"] = d.tissue.isin(NINE)
    return d

def entering(d, host="host_sa"):
    """Entering pairs (C1) under the given host column; adds opp (1 opposite, 0 same); zero slopes dropped."""
    sl = host + "_eqtl_slope"
    e = d[(d[host] != "") & d[sl].notna() & (d.in_matrix == 1) & d["median"].notna()].copy()
    n0 = len(e); e = e[(e.edqtl_slope != 0) & (e[sl] != 0)].copy()
    e["opp"] = (np.sign(e.edqtl_slope) != np.sign(e[sl])).astype(int)
    e["host"] = e[host]; e["zero_share"] = e.n_zero / (e.n_samples - e.n_missing); e["missing_frac"] = e.n_missing / e.n_samples
    e["stratum"] = np.where(e["median"] == 0, "median_zero", "median_above_zero")
    e.attrs["dropped_zero_slope"] = n0 - len(e)
    return e

def units(e, keys):
    """Majority vote per unit. Returns one row per unit with vote (1 opposite, 0 same; ties dropped), n pairs, block (most pairs; ties: lower)."""
    g = e.groupby(keys, sort=False)
    u = g.agg(n=("opp", "size"), k=("opp", "sum")).reset_index()
    bl = e.groupby(keys + ["block"], sort=False).size().reset_index(name="c").sort_values(["c", "block"], ascending=[False, True]).drop_duplicates(keys)
    u = u.merge(bl[keys + ["block"]], on=keys, how="left")
    u["tie"] = (2 * u.k == u.n); ties = int(u.tie.sum())
    u = u[~u.tie].copy(); u["vote"] = (2 * u.k > u.n).astype(int); u.attrs["ties"] = ties
    return u

def _boot_mats(blocks_all, rng):
    return rng.multinomial(len(blocks_all), np.full(len(blocks_all), 1.0 / len(blocks_all)), size=NBOOT)

def share_ci(u, blocks_all=None, W=None):
    """Share of vote==1 with block-bootstrap percentile interval. If W (NBOOT x nblocks) and blocks_all are given they are reused
    (needed for a difference between two sets resampled together)."""
    n = len(u); k = int(u.vote.sum())
    if n == 0: return dict(k=0, n=0, share=float("nan"), lo=float("nan"), hi=float("nan"), boot=None)
    if blocks_all is None:
        blocks_all = np.array(sorted(u.block.unique())); W = _boot_mats(blocks_all, np.random.default_rng(SEED))
    ix = pd.Index(blocks_all).get_indexer(u.block); assert (ix >= 0).all()
    num = np.bincount(ix, weights=u.vote.values, minlength=len(blocks_all)); den = np.bincount(ix, minlength=len(blocks_all)).astype(float)
    with np.errstate(invalid="ignore", divide="ignore"): bs = (W @ num) / (W @ den)
    lo, hi = np.nanpercentile(bs, [2.5, 97.5])
    return dict(k=k, n=n, share=k / n, lo=float(lo), hi=float(hi), boot=bs)

def two_strata(uz, ua):
    """Shares of two unit sets and their difference, blocks resampled jointly."""
    blocks_all = np.array(sorted(set(uz.block) | set(ua.block))); W = _boot_mats(blocks_all, np.random.default_rng(SEED))
    a = share_ci(uz, blocks_all, W); b = share_ci(ua, blocks_all, W)
    if a["boot"] is None or b["boot"] is None: return a, b, dict(diff=float("nan"), lo=float("nan"), hi=float("nan"))
    df = a["boot"] - b["boot"]; lo, hi = np.nanpercentile(df, [2.5, 97.5])
    return a, b, dict(diff=a["share"] - b["share"], lo=float(lo), hi=float(hi))

def fmt(r):
    if r["n"] < MINN: return "%d of %d (too few for a share)" % (r["k"], r["n"])
    return "%d of %d = %.1f%% (95%% CI %.1f to %.1f)" % (r["k"], r["n"], 100 * r["share"], 100 * r["lo"], 100 * r["hi"])
def strip(r): return {k: v for k, v in r.items() if k != "boot"}
