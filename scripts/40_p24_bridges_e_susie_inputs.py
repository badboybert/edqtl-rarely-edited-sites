#!/usr/bin/env python
"""
40_p24_bridges_e_susie_inputs.py  (P2.4 part c, step 1: regional SuSiE inputs for all 4 kidney-core loci)

The cached inputs in results/stageB/susie/ (CELA2B, ALDOA) have no generating script; their SNP span is ~+-200 kb
around the editing site. 'Equivalent' inputs are therefore rebuilt here for ALL FOUR loci with one documented rule
(CELA2B/ALDOA are rebuilt too so every locus uses the same rule; the cached ones are re-run separately in script f
as a reproduction of the original result).

Rule, per locus (headline record's editing site x tissue):
  1. edQTL rows = allpairs rows of the site (extract_v2, re-verified) with |tss_distance| <= 200,000 bp (GRCh38),
     identity uniquely resolved by the GTEx v8 lookup (rsID at implied position, single alt) -> ref/alt (GRCh38) and
     GRCh37 position (lookup variant_id_b37). GTEx slope = effect of the ALT allele.
  2. 1000G EUR panel (GRCh37, see build_check.tsv): exact rsID AND GRCh37 chr:pos AND allele set {ref,alt}=={A1,A2}.
  3. eGFR (CKDGen GCST008059) and BUN (Wuttke 2019 EA) rows: exact rsID AND Pos_b37 AND allele set == panel set.
  4. Palindromic (A/T, C/G) SNPs with panel A1 frequency in [0.4, 0.6] dropped (strand not resolvable by frequency).
  5. GWAS allele-frequency check after alignment to panel A1: |Freq(A1) - 1000G EUR freq(A1)| > 0.2 -> dropped.
  6. z aligned to panel A1 (plink run with --keep-allele-order, so A1 is the .bim A1):
     edQTL z = slope/se (sign flipped if ALT != A1); eGFR z = Effect/StdErr (flipped if Allele1 != A1);
     BUN z = sign(Effect) * Phi^-1(1 - P/2) because BUN Effect/StdErr are rounded to ~2 significant digits.
  7. Common SNP set across edQTL, eGFR, BUN and panel; LD = plink 1.9 --r square (signed, A1 dosage).
Outputs: results/phase2/p24_bridges/susie_inputs/<GENE>_{z.tsv, ld.ld, ld.snplist, frq.frq, build_log.json}
Run: python -I scripts/40_p24_bridges_e_susie_inputs.py     Log: logs/phase2_p24_bridges_e.log
"""
import os, json, subprocess, time
import numpy as np, pandas as pd
from scipy.stats import norm

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
P24 = os.path.join(ROOT, "results", "phase2", "p24_bridges")
EX = os.path.join(P24, "extract_v2")
OD = os.path.join(P24, "susie_inputs"); os.makedirs(OD, exist_ok=True)
PLINK = (__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/paper 6/analysis/tools/plink19/plink.exe")
REF = (__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/lhcmr_eas_refs/1000G_EUR_Phase3_plink")
LOCI = [("CELA2B", "chr1_15490612", "Pancreas"), ("ALDOA", "chr16_30068553", "Artery-Tibial"),
        ("DNASE1", "chr16_3678761", "Adipose-Subcutaneous"), ("RABGEF1", "chr7_66740097", "Artery-Tibial")]
HALF = 200_000
LOG = open(os.path.join(ROOT, "logs", "phase2_p24_bridges_e.log"), "a", buffering=1)


def say(*a):
    m = f"[{time.strftime('%H:%M:%S')}] " + " ".join(str(x) for x in a)
    print(m, flush=True); LOG.write(m + "\n")


PAL = {frozenset("AT"), frozenset("CG")}
lk = pd.read_csv(os.path.join(EX, "gtex_lookup_windows.tsv"), sep="\t", dtype=str)
lk["variant_pos"] = lk.variant_pos.astype(int)
lk = lk.rename(columns={"variant_id": "variant_b38"})
bim = pd.read_csv(os.path.join(EX, "bim_region.tsv"), sep="\t", dtype={"chr": str})
G = {}
for nm in ("eGFR", "BUN"):
    d = pd.read_csv(os.path.join(EX, f"gwas_{nm}_region.tsv"), sep="\t", dtype={"Chr": str})
    d["Allele1"] = d.Allele1.str.upper(); d["Allele2"] = d.Allele2.str.upper()
    G[nm] = d

for gene, site, tis in LOCI:
    if os.path.exists(os.path.join(OD, f"{gene}_build_log.json")):
        say(gene, "checkpoint exists, skip"); continue
    chrom, spos = site.split("_"); spos = int(spos); c = chrom.replace("chr", "")
    log = dict(gene=gene, editing_site=site, tissue=tis, window=f"{chrom}:{spos-HALF}-{spos+HALF} (GRCh38, site +-{HALF} bp)")
    ap = pd.read_csv(os.path.join(EX, f"allpairs_core_{tis}.tsv"), sep="\t", dtype={"variant_id": str})
    ap = ap[(ap.gene_id == site) & (ap.tss_distance.abs() <= HALF)].copy()
    ap["pos38"] = spos + ap.tss_distance
    log["n_allpairs_in_window"] = len(ap)
    ap = ap[ap.variant_id.str.startswith("rs")]
    m = ap.merge(lk[lk.chr == chrom], left_on=["variant_id", "pos38"], right_on=["rs_id_dbSNP151_GRCh38p7", "variant_pos"], how="inner")
    cnt = m.groupby("variant_id").size()
    m = m[m.variant_id.isin(cnt[cnt == 1].index)]                                    # unique identity only
    m = m[~m.variant_id.duplicated(keep=False)]
    log["n_edqtl_unique_identity"] = len(m)
    b37 = m.variant_id_b37.str.split("_")
    m["chr37"] = b37.str[0].str.replace("chr", ""); m["pos37"] = pd.to_numeric(b37.str[1], errors="coerce")
    m = m[(m.chr37 == c) & m.pos37.notna()]
    m["pos37"] = m.pos37.astype(int)
    m["ref"] = m.ref.str.upper(); m["alt"] = m.alt.str.upper()
    # panel
    bm = bim[bim.chr == c].copy(); bm["A1"] = bm.A1.str.upper(); bm["A2"] = bm.A2.str.upper()
    bm = bm[~bm.rsid.duplicated(keep=False)]
    x = m.merge(bm[["rsid", "pos", "A1", "A2"]], left_on=["variant_id", "pos37"], right_on=["rsid", "pos"], how="inner")
    x = x[[frozenset((r, a)) == frozenset((p, q)) for r, a, p, q in zip(x.ref, x.alt, x.A1, x.A2)]]
    log["n_edqtl_in_panel_pos_allele_match"] = len(x)
    # GWAS
    for nm in ("eGFR", "BUN"):
        d = G[nm]; d = d[d.Chr == c]
        d = d[~d.RSID.duplicated(keep=False)]
        y = x[["variant_id", "pos37", "A1", "A2"]].merge(d, left_on=["variant_id", "pos37"], right_on=["RSID", "Pos_b37"], how="inner")
        y = y[[frozenset((a, b)) == frozenset((p, q)) for a, b, p, q in zip(y.A1, y.A2, y.Allele1, y.Allele2)]]
        flip = (y.Allele1 != y.A1).values
        if nm == "eGFR":
            z = (y.Effect / y.StdErr).values
        else:
            z = np.sign(y.Effect.values) * norm.isf(y["P-value"].values / 2)
        y = y.assign(**{f"z_{nm}": np.where(flip, -z, z), f"freqA1_{nm}": np.where(flip, 1 - y.Freq1, y.Freq1),
                        f"n_{nm}": y.n_total_sum})
        x = x.merge(y[["variant_id", f"z_{nm}", f"freqA1_{nm}", f"n_{nm}"]], on="variant_id", how="inner")
        log[f"n_after_{nm}_match"] = len(x)
    x["z_edQTL"] = np.where(x.alt == x.A1, 1, -1) * x.slope / x.slope_se
    # panel frequencies (keep .bim A1)
    snpf = os.path.join(OD, f"{gene}_snps_pre.txt")
    with open(snpf, "w") as f:
        f.write("\n".join(x.variant_id) + "\n")
    pre = os.path.join(OD, f"{gene}_frq")
    subprocess.run([PLINK, "--bfile", f"{REF}/1000G.EUR.QC.{c}", "--extract", snpf, "--keep-allele-order", "--freq",
                    "--out", pre], check=True, capture_output=True)
    fr = pd.read_csv(pre + ".frq", sep=r"\s+")
    fr = fr.rename(columns={"SNP": "variant_id", "A1": "fA1", "MAF": "panel_freqA1", "NCHROBS": "nchrobs"})
    x = x.merge(fr[["variant_id", "fA1", "panel_freqA1", "nchrobs"]], on="variant_id", how="inner")
    assert (x.fA1.str.upper() == x.A1).all(), "plink A1 differs from .bim A1 despite --keep-allele-order"
    pal = np.array([frozenset((a, b)) in PAL for a, b in zip(x.A1, x.A2)])
    amb = pal & (x.panel_freqA1 >= 0.4).values & (x.panel_freqA1 <= 0.6).values
    log["n_palindromic"] = int(pal.sum()); log["n_palindromic_dropped_freq_0.4_0.6"] = int(amb.sum())
    x = x[~amb]
    for nm in ("eGFR", "BUN"):
        bad = (x[f"freqA1_{nm}"] - x.panel_freqA1).abs() > 0.2
        log[f"n_dropped_freq_discordant_{nm}"] = int(bad.sum())
        log[f"absdiff_freqA1_{nm}_vs_panel"] = dict(zip(("n", "min", "median", "max"),
            [int(len(x))] + [float(v) for v in np.quantile((x[f'freqA1_{nm}'] - x.panel_freqA1).abs(), [0, 0.5, 1])]))
        x = x[~bad]
    x = x[x.panel_freqA1.between(1e-9, 1 - 1e-9)]
    x = x.sort_values("pos37").reset_index(drop=True)
    assert x.variant_id.is_unique
    log["n_final_common"] = len(x)
    log["pos37_range"] = [int(x.pos37.min()), int(x.pos37.max())]
    # LD
    snpf = os.path.join(OD, f"{gene}_snps.txt")
    with open(snpf, "w") as f:
        f.write("\n".join(x.variant_id) + "\n")
    outp = os.path.join(OD, f"{gene}_ld")
    subprocess.run([PLINK, "--bfile", f"{REF}/1000G.EUR.QC.{c}", "--extract", snpf, "--keep-allele-order", "--r", "square",
                    "--write-snplist", "--out", outp], check=True, capture_output=True)
    order = open(outp + ".snplist").read().split()
    assert sorted(order) == sorted(x.variant_id), "plink snplist differs from requested set"
    x = x.set_index("variant_id").loc[order].reset_index()
    log["panel_n_individuals"] = int(x.nchrobs.max() // 2)
    cols = ["variant_id", "pos37", "pos38", "ref", "alt", "A1", "A2", "panel_freqA1", "maf", "slope", "slope_se",
            "pval_nominal", "z_edQTL", "z_eGFR", "freqA1_eGFR", "n_eGFR", "z_BUN", "freqA1_BUN", "n_BUN"]
    x[cols].to_csv(os.path.join(OD, f"{gene}_z.tsv"), sep="\t", index=False)
    for k in ("edQTL", "eGFR", "BUN"):
        z = x[f"z_{k}"]; i = z.abs().idxmax()
        log[f"lead_{k}"] = dict(rsid=x.variant_id[i], absz=float(abs(z[i])))
    json.dump(log, open(os.path.join(OD, f"{gene}_build_log.json"), "w"), indent=1)
    say(gene, json.dumps(log))
say("done")
