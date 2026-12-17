"""P2.2 step 2c - COMPLETENESS of the plink proxy lists (a different failure from step 2b V2, which only re-computes the pairs plink returned).

A proxy that plink never returned (window / threshold / list-file error) cannot be found by re-computing returned pairs.  Here, for every in-panel
lead, r^2 is computed with numpy against EVERY panel variant within +/-1 Mb of the lead (read straight from the .bed bytes, no plink) and the
set of variants with r2 >= 0.6 is compared with ld_pairs.tsv (set equality, and r2 within 1e-5).
Writes results/phase2/p22_coding/ld_verify/ld_completeness_numpy_vs_plink.tsv (one row per lead) and asserts equality.
"""
import importlib.util
import pathlib

import numpy as np
import pandas as pd

spec = importlib.util.spec_from_file_location("c", pathlib.Path(__file__).with_name("38_p22_coding_common.py"))
C = importlib.util.module_from_spec(spec)
spec.loader.exec_module(C)
log = C.Logger("02c_ld_completeness")
VER = C.OUT / "ld_verify"
VER.mkdir(parents=True, exist_ok=True)

pl = pd.read_csv(C.OUT / "panel_lookup.tsv", sep="\t", dtype=str, keep_default_na=False)
ld = pd.read_csv(C.OUT / "ld_pairs.tsv", sep="\t", dtype={"chr": str})
rows = []
for chrom, grp in pl[pl.in_panel == "True"].groupby("panel_chr"):
    base = C.PANEL.format(chr=chrom)
    bim = pd.read_csv(base + ".bim", sep="\t", header=None, names=["chr", "id", "cm", "bp", "a1", "a2"], dtype={"chr": str, "id": str})
    n = sum(1 for _ in open(base + ".fam"))
    nb = (n + 3) // 4
    with open(base + ".bed", "rb") as fh:
        assert fh.read(3) == bytes([0x6C, 0x1B, 0x01]), "not a SNP-major .bed"
    body = np.memmap(base + ".bed", dtype=np.uint8, mode="r", offset=3, shape=(len(bim), nb))      # never loads the whole chromosome
    assert (np.diff(bim.bp.to_numpy()) >= 0).all(), "bim not position-sorted: window slicing would be wrong"
    idx = {v: i for i, v in enumerate(bim.id)}
    bp = bim.bp.to_numpy()


    def geno(rows_):
        """decode .bed rows -> float32 dosage (code 0 = hom A1 -> 2, 2 = het -> 1, 3 = hom A2 -> 0, 1 = missing -> NaN)"""
        b = np.asarray(body[rows_[0]:rows_[-1] + 1])
        out = np.empty((b.shape[0], nb * 4), dtype=np.float32)
        for k in range(4):
            c = (b >> (2 * k)) & 3
            out[:, k::4] = np.where(c == 0, 2.0, np.where(c == 2, 1.0, np.where(c == 3, 0.0, np.nan)))
        return out[:, :n]

    for r in grp.itertuples():
        i = idx[r.variant]
        win = np.where(np.abs(bp - bp[i]) <= 1_000_000)[0]
        assert (np.diff(win) == 1).all(), "window must be a contiguous block of the position-sorted .bim"
        W = geno(win).astype(np.float64)
        assert not np.isnan(W).any(), "missing genotypes present: the simple correlation below would need pairwise-complete handling"
        x = W[i - win[0]] - W[i - win[0]].mean()
        Y = W - W.mean(axis=1, keepdims=True)
        den = np.sqrt((x ** 2).sum() * (Y ** 2).sum(axis=1))
        with np.errstate(invalid="ignore", divide="ignore"):
            r2 = (Y @ x / den) ** 2
        keep = np.where(r2 >= 0.6 - 1e-9)[0]
        mine = {bim.id.iloc[win[j]]: float(r2[j]) for j in keep}
        theirs = {p_: r_ for p_, r_ in zip(ld[ld.lead == r.variant].proxy, ld[ld.lead == r.variant].r2)}
        only_np, only_pl = sorted(set(mine) - set(theirs)), sorted(set(theirs) - set(mine))
        common = sorted(set(mine) & set(theirs))
        maxd = max((abs(mine[v] - theirs[v]) for v in common), default=0.0)
        rows.append({"lead": r.variant, "chr": chrom, "window_variants": int(len(win)), "n_pairs_r2_ge_0.6_numpy_bruteforce": len(mine),
                     "n_pairs_r2_ge_0.6_plink_ld_pairs": len(theirs), "only_numpy": ";".join(only_np), "only_plink": ";".join(only_pl),
                     "max_abs_r2_diff_on_common": maxd,
                     "n_ge_0.8_excl_self_numpy": sum(1 for v, q in mine.items() if v != r.variant and q >= 0.8),
                     "n_ge_0.8_excl_self_plink": sum(1 for v, q in theirs.items() if v != r.variant and q >= 0.8)})
        log(f"{r.variant}: window {len(win)} variants; r2>=0.6 numpy={len(mine)} plink={len(theirs)}; only_numpy={only_np[:3]} only_plink={only_pl[:3]}; max|diff|={maxd:.2e}")
X = pd.DataFrame(rows)
X.to_csv(VER / "ld_completeness_numpy_vs_plink.tsv", sep="\t", index=False)
bad = X[(X.only_numpy != "") | (X.only_plink != "") | (X.max_abs_r2_diff_on_common > 1e-5)]
log(f"leads checked={len(X)}; leads with a pair-set difference or r2 difference > 1e-5: {len(bad)}")
assert set(X.lead) == set(pl[pl.in_panel == "True"].variant) and len(bad) == 0, bad.to_string()
log("done")
