#!/usr/bin/env python
"""
40_p24_bridges_i_extra_ld.py  (P2.4: supplementary pairwise LD cited in FINDINGS.md; 1000G EUR, plink 1.9 --r2 on
genotype dosages, --keep-allele-order; GRCh37 panel per build_check.tsv). Pairs:
  - RABGEF1: SuSiE-window (+-200 kb) eGFR lead rs801193 vs the 1-Mb-window eGFR lead rs35072105 and vs edQTL lead rs10950045
  - ALDOA: rs116878064 (= official signif chr16_30052228_C_T_b38, absent from allpairs) vs edQTL lead rs114588746
  - DNASE1: top-PIP edQTL variant rs4786429 vs top-PIP eGFR variant rs1635404
  - CELA2B: official lead rs6664388 vs coloc-input edQTL lead rs10803392 and eGFR lead rs6667182
Output: results/phase2/p24_bridges/extra_ld.tsv     Run: python -I scripts/40_p24_bridges_i_extra_ld.py
"""
import os, subprocess
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
P24 = os.path.join(ROOT, "results", "phase2", "p24_bridges"); OD = os.path.join(P24, "ld_v2")
PLINK = (__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/paper 6/analysis/tools/plink19/plink.exe")
REF = (__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/lhcmr_eas_refs/1000G_EUR_Phase3_plink")
PAIRS = [("RABGEF1", "7", "rs801193", "rs35072105"), ("RABGEF1", "7", "rs801193", "rs10950045"),
         ("ALDOA", "16", "rs116878064", "rs114588746"), ("DNASE1", "16", "rs4786429", "rs1635404"),
         ("CELA2B", "1", "rs6664388", "rs10803392"), ("CELA2B", "1", "rs6664388", "rs6667182")]
rows = []
for gene, c, a, b in PAIRS:
    out = os.path.join(OD, f"extra_{a}_{b}")
    snp = out + ".snps"
    open(snp, "w").write(f"{a}\n{b}\n")
    p = subprocess.run([PLINK, "--bfile", f"{REF}/1000G.EUR.QC.{c}", "--extract", snp, "--keep-allele-order", "--r2", "square",
                        "--write-snplist", "--out", out], capture_output=True, text=True)
    if p.returncode != 0 or not os.path.exists(out + ".ld"):
        rows.append(dict(gene=gene, snp_a=a, snp_b=b, r2=float("nan"), status="not computable: " + p.stdout[-200:])); continue
    order = open(out + ".snplist").read().split()
    m = [l.split() for l in open(out + ".ld")]
    if len(order) < 2:
        rows.append(dict(gene=gene, snp_a=a, snp_b=b, r2=float("nan"), status=f"only {order} in panel")); continue
    rows.append(dict(gene=gene, snp_a=a, snp_b=b, r2=float(m[0][1]), status="computed (genotype r2, 1000G EUR n=489)"))
pd.DataFrame(rows).to_csv(os.path.join(P24, "extra_ld.tsv"), sep="\t", index=False)
print(pd.DataFrame(rows).to_string(index=False))

# ---- printed precision of Effect/StdErr in the regional GWAS extracts (why BUN z from beta/SE is coarse) ----
from scipy.stats import norm
import numpy as np
prec = []
for nm in ("eGFR", "BUN"):
    d = pd.read_csv(os.path.join(P24, "extract_v2", f"gwas_{nm}_region.tsv"), sep="\t", dtype={"Effect": str, "StdErr": str})
    sig = lambda s: s.str.replace("-", "").str.replace(".", "", regex=False).str.lstrip("0").str.len()
    p = d["P-value"].astype(float); ok = (p > 1e-300) & (p < 0.5)
    r = (d.Effect.astype(float).abs() / d.StdErr.astype(float))[ok] / norm.isf(p[ok] / 2)
    prec.append(dict(gwas=nm, n_rows=len(d), effect_sigdigits_median=float(sig(d.Effect).median()),
                     se_sigdigits_median=float(sig(d.StdErr).median()), n_compared=int(ok.sum()),
                     ratio_absz_beta_se_over_P_min=float(r.min()), ratio_median=float(r.median()), ratio_max=float(r.max()),
                     share_off_by_more_than_5pct=float((abs(r - 1) > 0.05).mean())))
pd.DataFrame(prec).to_csv(os.path.join(P24, "gwas_precision_check.tsv"), sep="\t", index=False)
print(pd.DataFrame(prec).to_string(index=False))
