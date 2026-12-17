#!/usr/bin/env python
"""
40_p24_bridges_b_official_gwas.py  (P2.4 step 2; read-only on all inputs)

1. OFFICIAL GTEx v8 edQTL call set for the four kidney-core editing sites, every tissue:
   .edsite rows (one lead per tested site) and .signif_variant_site_pairs rows.
2. Regional GWAS rows (eGFR CKDGen GCST008059; BUN Wuttke 2019 EA) for broad regions around the four
   sites, with alleles, frequency, effect, SE, P, N and the file's position column (build checked later).
3. 1000G EUR Phase3 plink panel .bim rows for the same regions.
Regions are deliberately broad (>= +-1.2 Mb around each site on either build) so every coloc window is covered.
Outputs: results/phase2/p24_bridges/extract/{official_edsite_core.tsv, official_signif_core.tsv,
  gwas_eGFR_region.tsv, gwas_BUN_region.tsv, bim_region.tsv}
Run: python -I scripts/40_p24_bridges_b_official_gwas.py
"""
import os, gzip, glob, time, sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
OUT = os.path.join(ROOT, "results", "phase2", "p24_bridges", "extract")
os.makedirs(OUT, exist_ok=True)
EDX = os.path.join(ROOT, "data", "edqtl", "extracted")
SITES = {"chr1_15490612": "CELA2B", "chr16_30068553": "ALDOA", "chr16_3678761": "DNASE1", "chr7_66740097": "RABGEF1"}
EGFR = (__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/paper 6/analysis/data/outcomes/eGFR_GCST008059.txt.gz")
BUN = os.path.join(ROOT, "data", "gwas", "BUN_EA_Wuttke2019.txt.gz")
REF = (__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/lhcmr_eas_refs/1000G_EUR_Phase3_plink")
# broad regions (chromosome, start, end) - generous on both GRCh37 and GRCh38 (offsets at these loci < 0.6 Mb)
REGIONS = [("1", 13_500_000, 18_000_000), ("7", 64_000_000, 69_000_000),
           ("16", 1_500_000, 6_000_000), ("16", 28_000_000, 32_000_000)]
LOG = open(os.path.join(ROOT, "logs", "phase2_p24_bridges_b.log"), "a", buffering=1)


def say(*a):
    m = f"[{time.strftime('%H:%M:%S')}] " + " ".join(str(x) for x in a)
    print(m, flush=True); LOG.write(m + "\n")


def inreg(c, p):
    return any(c == rc and rs <= p <= re_ for rc, rs, re_ in REGIONS)


# ---- 1. official call set ----
fo = os.path.join(OUT, "official_edsite_core.tsv")
fs = os.path.join(OUT, "official_signif_core.tsv")
if not (os.path.exists(fo) and os.path.exists(fs)):
    tissues = sorted(os.path.basename(p).replace(".edsite.txt.gz", "") for p in glob.glob(os.path.join(EDX, "*.edsite.txt.gz")))
    say(f"official: {len(tissues)} tissues")
    with open(fo + ".tmp", "w", newline="\n") as o1, open(fs + ".tmp", "w", newline="\n") as o2:
        h1 = h2 = False
        for t in tissues:
            with gzip.open(os.path.join(EDX, f"{t}.edsite.txt.gz"), "rt") as f:
                hdr = f.readline().rstrip("\n")
                if not h1:
                    o1.write("tissue\t" + hdr + "\n"); h1 = True
                for l in f:
                    if l.split("\t", 1)[0] in SITES:
                        o1.write(t + "\t" + l)
            with gzip.open(os.path.join(EDX, f"{t}.signif_variant_site_pairs.txt.gz"), "rt") as f:
                hdr = f.readline().rstrip("\n")
                if not h2:
                    o2.write("tissue\t" + hdr + "\n"); h2 = True
                for l in f:
                    p = l.split("\t", 2)
                    if p[1] in SITES:
                        o2.write(t + "\t" + l)
    os.replace(fo + ".tmp", fo); os.replace(fs + ".tmp", fs)
    say("WROTE", fo, fs)
else:
    say("official: checkpoint exists")


# ---- 2. GWAS regional rows ----
def gwas(path, name):
    out = os.path.join(OUT, f"gwas_{name}_region.tsv")
    if os.path.exists(out):
        say(f"{name}: checkpoint exists"); return
    n = k = 0
    with gzip.open(path, "rt") as f, open(out + ".tmp", "w", newline="\n") as o:
        hdr = f.readline().split()
        say(f"{name} header: {hdr}")
        assert hdr[:3] == ["Chr", "Pos_b37", "RSID"], hdr
        o.write("\t".join(hdr) + "\n")
        for l in f:
            n += 1
            p = l.split()
            try:
                pos = int(p[1])
            except ValueError:
                continue
            if inreg(p[0], pos):
                o.write("\t".join(p) + "\n"); k += 1
    # gzip.open raises EOFError on truncation / BadGzipFile on CRC mismatch: reaching here = stream verified
    os.replace(out + ".tmp", out)
    say(f"{name}: scanned {n:,} rows (gzip CRC verified by full read), kept {k:,} -> {out}")


gwas(EGFR, "eGFR")
gwas(BUN, "BUN")

# ---- 3. 1000G EUR bim rows ----
ob = os.path.join(OUT, "bim_region.tsv")
if not os.path.exists(ob):
    with open(ob + ".tmp", "w", newline="\n") as o:
        o.write("chr\trsid\tcm\tpos\tA1\tA2\n")
        for c in ("1", "7", "16"):
            with open(os.path.join(REF, f"1000G.EUR.QC.{c}.bim")) as f:
                for l in f:
                    p = l.split()
                    if inreg(p[0], int(p[3])):
                        o.write("\t".join(p) + "\n")
    os.replace(ob + ".tmp", ob)
    say("WROTE", ob)
say("done")
