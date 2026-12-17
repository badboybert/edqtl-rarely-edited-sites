#!/usr/bin/env python
"""P2.6 step 9: DIAGNOSTIC regional plot (not a manuscript figure).
Stacked -log10 P tracks (site +/- 250 kb, GRCh38) for every harmonised trait, points coloured by 1000G-EUR r^2 with
the eGFR lead (sequential single-hue ramp; grey = variant not in the LD panel), official GTEx signif pairs for the
adipose edQTL overlaid as open circles, a +/-250 kb gene model, and a +/-5 kb transcript zoom.
Fix round 1: DNASE1 and TRAP1 are drawn as TRANSCRIPTS (Ensembl, geometry_gene_transcripts.tsv), not collapsed gene
spans - the DNASE1 MANE Select transcript ends ~20.7 kb before the site and only the 5'-incomplete ENST00000575479
reaches it; the zoom adds the GTEx edQTL-tested sites coloured by edited strand (strand_census_sites.tsv).
Inputs: regional_tracks.tsv.gz, ld_region.tsv.gz, ld_leads.tsv, signif_pairs.tsv, gtex_lookup_region.tsv.gz,
        GENCODE v26 comprehensive GTF (verified download). Output: dnase1_trap1_regional_diagnostic.png
Run: python -I scripts/42_p26_dnase1_09_plot.py
"""
import gzip, os, re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
O = os.path.join(ROOT, "results", "phase2", "p26_dnase1")
GTF = os.path.join(ROOT, "data", "phase2_downloads", "p26_gencode_v26_annotation_r2", "gencode.v26.annotation.gtf.gz")
SITE, W = 3678761, 250_000
INK, INK2, MUTED, GRID, NOPANEL = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7"
SEQ = ["#b7d3f6", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"]          # r2 bins, light -> dark
BINS = [0, 0.2, 0.4, 0.6, 0.8, 1.0001]
C_DN, C_TR = "#2a78d6", "#eb6834"                                     # DNASE1 (+), TRAP1 (-)

T = pd.read_csv(os.path.join(O, "regional_tracks.tsv.gz"), sep="\t")
T["tid"] = T["trait"] + ":" + T["feature"] + ":" + T["tissue"]
L = pd.read_csv(os.path.join(O, "ld_leads.tsv"), sep="\t")
ld = pd.read_csv(os.path.join(O, "ld_region.tsv.gz"), sep="\t")
egl = L.loc[L["tid"] == "GWAS:eGFR:(GWAS)", "lead_variant"].iloc[0]
r2 = ld[ld["lead_variant"] == egl].set_index("variant_id")["R2"].to_dict(); r2[egl] = 1.0
order = [("edQTL:chr16_3678761:Adipose-Subcutaneous", "edQTL chr16_3678761, adipose (GTEx allpairs, MAF>=0.05)"),
         ("eQTL:TRAP1:Adipose-Subcutaneous", "TRAP1 eQTL, adipose (eQTL Cat. QTD000116)"),
         ("eQTL:DNASE1:Adipose-Subcutaneous", "DNASE1 eQTL, adipose (QTD000116)"),
         ("eQTL:TRAP1:Kidney-Cortex", "TRAP1 eQTL, kidney cortex (QTD000261, n=73)"),
         ("eQTL:DNASE1:Kidney-Cortex", "DNASE1 eQTL, kidney cortex (QTD000261)"),
         ("GWAS:eGFR:(GWAS)", "eGFR (CKDGen 2019)"), ("GWAS:BUN:(GWAS)", "BUN (Wuttke 2019 EA)")]
order = [o for o in order if o[0] in set(T["tid"])]
# official signif pairs (adipose) mapped to b38 position via variant_id
sig = pd.read_csv(os.path.join(O, "signif_pairs.tsv"), sep="\t")
sig = sig[sig["tissue"] == "Adipose-Subcutaneous"].copy()
sig["pos38"] = sig["variant_id"].str.split("_").str[1].astype(int)

# gene model (GENCODE v26 comprehensive)
genes, tx = {}, {}
with gzip.open(GTF, "rt") as fh:
    for ln in fh:
        if not ln.startswith("chr16\t"):
            continue
        f = ln.split("\t"); s, e = int(f[3]), int(f[4])
        if e < SITE - W or s > SITE + W:
            continue
        a = dict(re.findall(r'(\S+) "([^"]*)"', f[8]))
        if f[2] == "gene":
            genes[a["gene_id"]] = dict(name=a["gene_name"], s=s, e=e, strand=f[6], type=a["gene_type"])
        elif f[2] == "exon" and SITE - 5000 <= e and s <= SITE + 5000 or (f[2] == "transcript" and SITE - 5000 <= e and s <= SITE + 5000):
            t = tx.setdefault(a["transcript_id"], dict(gene=a["gene_name"], strand=f[6], ex=[], s=None, e=None,
                                                       type=a["transcript_type"]))
            if f[2] == "transcript":
                t["s"], t["e"] = s, e
            else:
                t["ex"].append((s, e))

n = len(order)
fig = plt.figure(figsize=(11, 1.55 * n + 4.6), dpi=150)
gs = fig.add_gridspec(n + 2, 1, height_ratios=[1.0] * n + [1.5, 2.2], hspace=0.35, top=0.965)
xk = lambda x: (np.asarray(x) - SITE) / 1000.0
for i, (tid, lab) in enumerate(order):
    ax = fig.add_subplot(gs[i])
    d = T[T["tid"] == tid].copy()
    d["r2"] = d["variant_id"].map(r2)
    nopan = d["r2"].isna()
    ax.scatter(xk(d.loc[nopan, "pos38"]), d.loc[nopan, "log10p"], s=9, c=NOPANEL, lw=0, zorder=2)
    for k in range(5):
        sel = (~nopan) & (d["r2"] >= BINS[k]) & (d["r2"] < BINS[k + 1])
        ax.scatter(xk(d.loc[sel, "pos38"]), d.loc[sel, "log10p"], s=12 if k < 4 else 16, c=SEQ[k], lw=0, zorder=3 + k)
    if tid.startswith("edQTL") and "Adipose-Subcutaneous" in tid and len(sig):
        ax.scatter(xk(sig["pos38"]), -np.log10(sig["pval_nominal"]), s=26, facecolors="none", edgecolors=INK, lw=0.8,
                   zorder=9, label="official GTEx signif pair (same site, adipose)")
        ax.legend(loc="upper right", fontsize=7, frameon=False)
    ax.axvline(0, color=INK2, lw=0.8, ls="--", zorder=1)
    ax.set_xlim(-W / 1000, W / 1000); ax.set_ylim(bottom=0)
    ax.set_ylabel("-log10 P", fontsize=7, color=INK2)
    ax.set_title(lab, fontsize=8, loc="left", color=INK, pad=2)
    ax.tick_params(labelsize=7, colors=MUTED, labelbottom=False)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color(NOPANEL)
    ax.grid(axis="y", color=GRID, lw=0.5)
# gene model +/-250 kb: other genes as GENCODE v26 spans; DNASE1/TRAP1 as Ensembl transcripts (MANE + site-spanning)
ax = fig.add_subplot(gs[n])
GT = pd.read_csv(os.path.join(O, "geometry_gene_transcripts.tsv"), sep="\t")
GT = GT[GT["source"].str.startswith("Ensembl")]
show = GT[GT["mane_select"] | GT["transcript_id"].str.startswith("ENST00000575479")].sort_values("tx_start")
lane = 0
for _, t in show.iterrows():
    col = C_DN if t["gene"] == "DNASE1" else C_TR
    ax.plot([xk(t["tx_start"]), xk(t["tx_end"])], [lane, lane], color=col, lw=0.9)
    for iv in t["exons"].split(";"):
        a_, b_ = map(int, iv.split("-"))
        ax.add_patch(plt.Rectangle((xk(a_), lane - 0.28), max((b_ - a_ + 1) / 1000, 0.25), 0.56, color=col, lw=0))
    lab = f"{t['gene']} {t['transcript_id']} ({t['strand']})" + (" MANE Select" if t["mane_select"] else
          " - 5'-incomplete; the ONLY DNASE1 transcript reaching the site (no RefSeq counterpart)")
    ax.text(xk(t["tx_start"]) - 2, lane + 0.32, lab, fontsize=5.2, color=INK)
    lane += 1
for k, (gid, g) in enumerate(sorted(genes.items(), key=lambda x: x[1]["s"])):
    if g["name"] in ("DNASE1", "TRAP1") or g["type"] not in ("protein_coding", "antisense", "lincRNA", "sense_overlapping"):
        continue
    ln = lane + (k % 3)
    ax.plot([xk(max(g["s"], SITE - W)), xk(min(g["e"], SITE + W))], [ln, ln], color=MUTED, lw=1.2)
    ax.text(xk(max(g["s"], SITE - W)), ln + 0.28, f"{g['name']} ({g['strand']})", fontsize=5.2, color=INK2)
ax.axvline(0, color=INK2, lw=0.8, ls="--")
ax.set_xlim(-W / 1000, W / 1000); ax.set_ylim(-0.7, lane + 3.2); ax.set_yticks([])
ax.set_xlabel(f"kb from edited base chr16:{SITE:,} (GRCh38)", fontsize=7, color=INK2)
ax.tick_params(labelsize=7, colors=MUTED)
for sp in ("top", "right", "left"):
    ax.spines[sp].set_visible(False)
ax.set_title("DNASE1/TRAP1 transcripts (Ensembl 116; boxes = exons) + other GENCODE v26 genes (spans; +/-250 kb)",
             fontsize=8, loc="left", pad=2)
# transcript zoom +/-5 kb
ax = fig.add_subplot(gs[n + 1])
txs = sorted(tx.items(), key=lambda x: (x[1]["gene"] != "DNASE1", x[1]["gene"] != "TRAP1", x[1]["gene"], x[0]))
for k, (tid, t) in enumerate(txs):
    col = C_DN if t["gene"] == "DNASE1" else (C_TR if t["gene"] == "TRAP1" else MUTED)
    s, e = max(t["s"], SITE - 5000), min(t["e"], SITE + 5000)
    ax.plot([s - SITE, e - SITE], [k, k], color=col, lw=0.6)
    for a_, b_ in t["ex"]:
        a2, b2 = max(a_, SITE - 5000), min(b_, SITE + 5000)
        if a2 <= b2:
            ax.add_patch(plt.Rectangle((a2 - SITE, k - 0.3), b2 - a2 + 1, 0.6, color=col, lw=0))
    ax.text(5050, k, f"{tid} {t['gene']} ({t['strand']}) {t['type']}", fontsize=4.5, va="center", color=INK2)
# fix round 2: RefSeq PREDICTED models of OTHER genes over the zoom (geometry_refseq_all_tx.tsv, script 04c), grey
ra = pd.read_csv(os.path.join(O, "geometry_refseq_all_tx.tsv"), sep="\t")
ra = ra[(ra["ucsc_track"] == "ncbiRefSeq") & (ra["accession_class"] == "predicted (XM/XR)") & ~ra["gene"].isin(["DNASE1", "TRAP1"])]
for j, (_, t) in enumerate(ra.iterrows()):
    k = len(txs) + j
    s, e = max(t["tx_start"], SITE - 5000), min(t["tx_end"], SITE + 5000)
    ax.plot([s - SITE, e - SITE], [k, k], color=MUTED, lw=0.6)
    for iv in t["exons"].split(";"):
        a_, b_ = map(int, iv.split("-")); a2, b2 = max(a_, SITE - 5000), min(b_, SITE + 5000)
        if a2 <= b2:
            ax.add_patch(plt.Rectangle((a2 - SITE, k - 0.3), b2 - a2 + 1, 0.6, color=MUTED, lw=0))
    ax.text(5050, k, f"{t['transcript_id']} {t['gene']} ({t['strand']}) RefSeq predicted ncRNA", fontsize=4.5, va="center", color=INK2)
# RepeatMasker lane (UCSC hg38 rmsk; geometry_repeats.tsv): + strand blue, - strand orange
rp = pd.read_csv(os.path.join(O, "geometry_repeats.tsv"), sep="	")
rp = rp[(rp["source"] == "UCSC hg38 rmsk") & (rp["cls"] == "SINE")]
yr = len(txs) + len(ra) + 0.6
for _, r in rp.iterrows():
    ax.add_patch(plt.Rectangle((r["start"] - SITE, yr - 0.3), r["end"] - r["start"] + 1, 0.6,
                               color=C_DN if r["strand"] == "+" else C_TR, alpha=0.55, lw=0))
    if abs(r["start"] - SITE) < 1600:
        ax.text((r["start"] + r["end"]) / 2 - SITE, yr + 0.45, f"{r['name']}({r['strand']})", fontsize=4.5, ha="center", color=INK2)
ax.text(5050, yr, "UCSC rmsk SINEs (Alu/MIR)", fontsize=4.5, va="center", color=INK2)
# GTEx edQTL-tested sites (union of 49 tissues) by edited strand: ref T -> minus-strand (TRAP1-sense) A-to-I
sc = pd.read_csv(os.path.join(O, "strand_census_sites.tsv"), sep="\t")
sc = sc[(sc["pos"] - SITE).abs() <= 5000]
ys_ = yr + 0.9
for _, r in sc.iterrows():
    ax.plot([r["pos"] - SITE] * 2, [ys_ - 0.25, ys_ + 0.25], color=C_TR if r["edited_strand"] == "-" else C_DN, lw=0.7)
ax.text(5050, ys_, f"GTEx edQTL-tested sites (n={len(sc)}; orange = minus-strand edit, blue = plus)", fontsize=4.5, va="center", color=INK2)
yr = ys_
ax.axvline(0, color="#d03b3b", lw=0.9)
ax.text(0, yr + 1.1, " edited base (ref T on +: A-to-I on the minus strand)", fontsize=6, color=INK)
ax.set_xlim(-5000, 5000); ax.set_ylim(-0.8, yr + 1.6); ax.set_yticks([])
ax.set_xlabel("bp from edited base (GENCODE v26 transcripts overlapping +/-5 kb + RefSeq predicted models of other genes, grey; boxes = exons)", fontsize=7, color=INK2)
ax.tick_params(labelsize=7, colors=MUTED)
for sp in ("top", "right", "left"):
    ax.spines[sp].set_visible(False)
# r2 key
handles = [plt.Line2D([], [], marker="o", ls="", color=c, ms=5) for c in SEQ] + \
          [plt.Line2D([], [], marker="o", ls="", color=NOPANEL, ms=5)]
fig.legend(handles, ["r2<0.2", "0.2-0.4", "0.4-0.6", "0.6-0.8", ">=0.8", "not in 1000G EUR panel"],
           title=f"r2 with eGFR lead {egl} (1000G EUR)", fontsize=6.5, title_fontsize=7, ncol=6, loc="upper center",
           frameon=False, bbox_to_anchor=(0.5, 0.995))
fig.text(0.01, 0.003, "DIAGNOSTIC ONLY - P2.6 DNASE1/TRAP1; dashed line = edited base; DNASE1 blue (+), TRAP1 orange (-)",
         fontsize=6, color=MUTED)
out = os.path.join(O, "dnase1_trap1_regional_diagnostic.png")
fig.savefig(out, bbox_inches="tight", facecolor="#fcfcfb", metadata={"Author": "Bertrand Tan", "Software": None})
print("WROTE", out, "| transcripts in zoom:", len(txs))
