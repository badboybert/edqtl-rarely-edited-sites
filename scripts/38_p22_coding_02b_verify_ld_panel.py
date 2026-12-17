"""P2.2 step 2b - independent verification of the LD step and characterisation of the 1000G EUR panel.

Checks (all written to results/phase2/p22_coding/ld_verify/ and logged):
  V1  plink re-run from scratch (fresh output dir) reproduces ld_pairs.tsv exactly (same pairs; r2 within 1e-6).
  V2  second reader: r2 recomputed in numpy directly from the .bed bytes (no plink) for EVERY lead-proxy pair in ld_pairs.tsv.
  V3  r2 values in registry/core_bridges.tsv (built in Phase 1) are reproduced for every lead pair listed there.
  V4  panel properties by chromosome: number of variants, non-rs IDs, non-SNP alleles, MAF floor (plink --freq).
  V5  MAF of every lead in the panel.
Run: python -I scripts/38_p22_coding_02b_verify_ld_panel.py
"""
import importlib.util
import pathlib
import subprocess

import numpy as np
import pandas as pd

spec = importlib.util.spec_from_file_location("c", pathlib.Path(__file__).with_name("38_p22_coding_common.py"))
C = importlib.util.module_from_spec(spec)
spec.loader.exec_module(C)
log = C.Logger("02b_verify_ld")
VER = C.OUT / "ld_verify"
VER.mkdir(parents=True, exist_ok=True)

pl = pd.read_csv(C.OUT / "panel_lookup.tsv", sep="\t", dtype=str, keep_default_na=False)
ld = pd.read_csv(C.OUT / "ld_pairs.tsv", sep="\t", dtype={"chr": str})
inp = pl[pl.in_panel == "True"]

# ---------------------------------------------------------------- V1 fresh plink re-run
frames = []
for chrom, grp in inp.groupby("panel_chr"):
    out = VER / f"chr{chrom}"
    lst = VER / f"chr{chrom}.leads.txt"
    lst.write_text("\n".join(sorted(grp.variant)) + "\n")
    for ext in (".ld", ".log"):
        pathlib.Path(str(out) + ext).unlink(missing_ok=True)
    cmd = [str(C.PLINK), "--bfile", C.PANEL.format(chr=chrom), "--r2", "--ld-snp-list", str(lst),
           "--ld-window-kb", "1000", "--ld-window", "99999", "--ld-window-r2", "0.6", "--out", str(out)]
    p = subprocess.run(cmd, capture_output=True, text=True)
    assert p.returncode == 0 and pathlib.Path(str(out) + ".ld").exists(), p.stdout[-800:]
    d = pd.read_csv(str(out) + ".ld", sep=r"\s+", dtype={"CHR_A": str, "CHR_B": str})
    frames.append(d)
fresh = pd.concat(frames, ignore_index=True).rename(columns={"SNP_A": "lead", "SNP_B": "proxy", "R2": "r2f"})
m = ld.merge(fresh[["lead", "proxy", "r2f"]], on=["lead", "proxy"], how="outer", indicator=True)
v1_missing = int((m._merge != "both").sum())
v1_maxdiff = float((m.r2 - m.r2f).abs().max())
log(f"V1 fresh plink re-run: stored pairs={len(ld)}, fresh pairs={len(fresh)}, pairs not in both={v1_missing}, max|r2 diff|={v1_maxdiff:.2e}")
assert v1_missing == 0 and v1_maxdiff < 1e-6

# ---------------------------------------------------------------- V2 numpy second reader from .bed
bim_cache = {}


def bim_index(chrom):
    if chrom not in bim_cache:
        b = pd.read_csv(C.PANEL.format(chr=chrom) + ".bim", sep="\t", header=None,
                        names=["chr", "id", "cm", "bp", "a1", "a2"], dtype={"chr": str, "id": str})
        bim_cache[chrom] = (b, {v: i for i, v in enumerate(b.id)})
    return bim_cache[chrom]


def n_samples(chrom):
    return sum(1 for _ in open(C.PANEL.format(chr=chrom) + ".fam"))


def read_geno(chrom, idx, mm):
    n = n_samples(chrom)
    nb = (n + 3) // 4
    row = np.frombuffer(mm[3 + idx * nb: 3 + (idx + 1) * nb], dtype=np.uint8)
    codes = np.empty(nb * 4, dtype=np.uint8)
    for k in range(4):
        codes[k::4] = (row >> (2 * k)) & 3
    codes = codes[:n]
    g = np.full(n, np.nan)
    g[codes == 0] = 2.0   # homozygous A1
    g[codes == 2] = 1.0   # heterozygous
    g[codes == 3] = 0.0   # homozygous A2
    return g                # code 1 (missing) stays NaN


max_d, n_chk = 0.0, 0
rows2 = []
for chrom, sub in ld.groupby("chr"):
    b, idx = bim_index(chrom)
    mm = open(C.PANEL.format(chr=chrom) + ".bed", "rb").read()
    assert mm[:3] == bytes([0x6C, 0x1B, 0x01]), "not a SNP-major .bed"
    cache = {}
    for _, r in sub.iterrows():
        for v in (r.lead, r.proxy):
            if v not in cache:
                cache[v] = read_geno(chrom, idx[v], mm)
        x, y = cache[r.lead], cache[r.proxy]
        ok = ~np.isnan(x) & ~np.isnan(y)
        r2 = np.corrcoef(x[ok], y[ok])[0, 1] ** 2 if ok.sum() > 2 else np.nan
        d = abs(r2 - r.r2)
        max_d = max(max_d, d)
        n_chk += 1
        rows2.append((r.lead, r.proxy, r.r2, r2, d))
v2 = pd.DataFrame(rows2, columns=["lead", "proxy", "r2_plink", "r2_numpy", "absdiff"])
v2.to_csv(VER / "r2_numpy_vs_plink.tsv", sep="\t", index=False)
log(f"V2 numpy re-computation from .bed bytes: pairs checked={n_chk}/{len(ld)}, n(diff>1e-5)={(v2.absdiff > 1e-5).sum()}, "
    f"max|diff|={max_d:.2e}, median|diff|={v2.absdiff.median():.2e}")
assert n_chk == len(ld) and max_d < 1e-5

# ---------------------------------------------------------------- V3 Phase-1 core_bridges r2 reproduced
cb = pd.read_csv(C.REG / "core_bridges.tsv", sep="\t", dtype=str, keep_default_na=False)
reg = pd.read_csv(C.REG / "coloc_records.tsv", sep="\t", dtype=str, keep_default_na=False)
rk = reg.set_index("record_key")
pair_r2 = {(a, b): r for a, b, r in zip(ld.lead, ld.proxy, ld.r2)}
checked, bad, nc = 0, [], 0
for _, b in cb.iterrows():
    rec = rk.loc[b.headline_record]
    for col, ref in (("r2_with_edQTL_lead_all_cis", rec.ed_lead_cis), ("r2_with_edQTL_lead_coloc_input", rec.ed_lead_merged),
                     ("r2_with_eGFR_lead", rec.out_lead)):
        val = b[col]
        if val.startswith("not computable"):
            nc += 1
            continue
        key = (ref, b.rsid) if ref != b.rsid else None
        r2 = 1.0 if key is None else pair_r2.get(key, pair_r2.get((b.rsid, ref)))
        if r2 is None:   # pair below the 0.6 reporting floor of ld_pairs
            r2 = float("nan")
        checked += 1
        if not (abs(float(val) - r2) <= 0.0006) and not (np.isnan(r2) and float(val) < 0.6):
            bad.append((b.gene, b.role, col, ref, b.rsid, val, r2))
log(f"V3 core_bridges.tsv r2 cells reproduced: checked={checked}, not-computable cells (variant not in panel)={nc}, mismatches={len(bad)}")
for x in bad:
    log(f"   MISMATCH {x}")

# ---------------------------------------------------------------- V4/V5 panel properties (plink --freq)
prop = []
frq_all = {}
for chrom in sorted(set(inp.panel_chr) | {"1"}, key=int):
    out = VER / f"freq_chr{chrom}"
    cmd = [str(C.PLINK), "--bfile", C.PANEL.format(chr=chrom), "--freq", "--out", str(out)]
    p = subprocess.run(cmd, capture_output=True, text=True)
    assert p.returncode == 0, p.stdout[-500:]
    f = pd.read_csv(str(out) + ".frq", sep=r"\s+")
    frq_all[chrom] = f
    b, _ = bim_index(chrom)
    snp = b.a1.str.fullmatch("[ACGT]") & b.a2.str.fullmatch("[ACGT]")
    prop.append({"chr": chrom, "n_variants": len(b), "n_nonrs_ids": int((~b.id.str.match(r"^rs\d+$")).sum()),
                 "n_non_snp_alleles": int((~snp).sum()), "maf_min": float(f.MAF.min()), "maf_p01": float(f.MAF.quantile(0.01)),
                 "maf_median": float(f.MAF.median()), "n_maf_lt_0.01": int((f.MAF < 0.01).sum()),
                 "n_maf_lt_0.005": int((f.MAF < 0.005).sum())})
P = pd.DataFrame(prop)
P.to_csv(VER / "panel_properties_by_chr.tsv", sep="\t", index=False)
log("V4 panel properties:\n" + P.to_string(index=False))
leadmaf = []
for _, r in pl.iterrows():
    if r.in_panel == "True":
        f = frq_all[r.panel_chr]
        x = f[f.SNP == r.variant]
        assert len(x) == 1
        leadmaf.append({"variant": r.variant, "panel_chr": r.panel_chr, "panel_bp": r.panel_bp, "panel_MAF": float(x.MAF.iloc[0]),
                        "panel_A1": x.A1.iloc[0], "panel_A2": x.A2.iloc[0]})
LM = pd.DataFrame(leadmaf)
LM.to_csv(VER / "lead_panel_maf.tsv", sep="\t", index=False)
log("V5 lead MAF in panel (n=%d): min=%.4f median=%.4f max=%.4f" % (len(LM), LM.panel_MAF.min(), LM.panel_MAF.median(), LM.panel_MAF.max()))
# the per-chromosome .frq tables (~120 MB) are regenerable and are not kept; the summaries above are the outputs
for _f in list(VER.glob("freq_chr*.frq")) + list(VER.glob("*.nosex")):
    _f.unlink()
log("done")
