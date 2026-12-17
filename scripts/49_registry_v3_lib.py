#!/usr/bin/env python
"""Registry v3 (Phase 2b S3) shared library -- ONE implementation, imported (by file path) by
scripts/36_build_registry.py (build + invariants on the written tables) and scripts/49_registry_v3_02_mutation_tests.py.

  * reference loaders, each verified and cached under results/phase2/p49_registry_v3/:
      GENCODE v26 comprehensive GTF (MD5 vs the GENCODE MD5SUMS file shipped with the download),
      GTEx v8 WGS lookup table (bytes + MD5 vs the published GCS values recorded in
      results/phase2/p25_enrichment/download_integrity.tsv) -- scanned only for the rsIDs asked for,
      1000G EUR Phase 3 plink panel (GRCh37) .bim + plink 1.9 LD with an independent numpy re-computation.
  * vocabularies of the three-state labels.
  * build_context(): every SOURCE the new invariants compare against, read from the source files (not from 36's memory).
  * run_invariants(T, C): the NEW registry-v3 invariants (ids I01..I15, I07a..h). Each returns (id, name, ok, detail).
    Round 2 (after the registry verifier, verify_registry_r1): numbers_vs_source() adds VALUE invariants I07i, I16-I24 that
    re-derive every Phase 2 number/label from the raw source tables with their own parsing, their own tier rule
    (grade_tier), their own allpairs re-derivation and their own .bed genotype reader (BedReader, no plink); I06 and I09
    now compare every calibration column and the official-lead P.
    They read only the written artifact T (registry tables as strings) and the sources C, so a mutated copy of the
    artifact can be checked exactly as the real one (49_registry_v3_02_mutation_tests.py).
Downloads are read only by code run with `python -I`.
"""
import csv
import gzip
import hashlib
import json
import pathlib
import re
import subprocess
import tempfile
from collections import Counter, defaultdict

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
RES, SB, P2 = ROOT / "results", ROOT / "results/stageB", ROOT / "results/phase2"
OUT = P2 / "p49_registry_v3"
GTF = ROOT / "data/phase2_downloads/p23_kidney_gencode_v26/gencode.v26.annotation.gtf.gz"
GTF_MD5SUMS = ROOT / "data/phase2_downloads/p23_kidney_gencode_v26/MD5SUMS"
LOOKUP = ROOT / "data/phase2_downloads/gtex_v8_lookup/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_838Indiv_Analysis_Freeze.lookup_table.txt.gz"
LOOKUP_INTEGRITY = P2 / "p25_enrichment/download_integrity.tsv"
PLINK = pathlib.Path((__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/paper 6/analysis/tools/plink19/plink.exe"))
PANEL = (__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/lhcmr_eas_refs/1000G_EUR_Phase3_plink/1000G.EUR.QC.{chr}")
EDSITE = ROOT / "data/edqtl/extracted/{t}.edsite.txt.gz"

NS = "not screened"
TIERS = {"Strong", "Moderate", "Suggestive", "Distinct", "Ambiguous", "LowPower"}
CODING_VOCAB = {"host-gene coding proxy (r2>=0.8)", "neighbor-gene coding proxy (r2>=0.8)",
                "screened: no coding proxy at r2>=0.8", NS}
CODING_SRC_SB = "results/stageB/coding_screen.tsv (Stage B screen, 11 records)"
CODING_SRC_P22 = "results/phase2/p22_coding/coding_screen_core_records.tsv (P2.2 screen, 20 records)"
# verifier round 1 (registry lens): coding_screen carries the COLOC-SIDE lead roles (the meaning it has for Stage B: the coloc
# lead); P2.2's other roles go to their own columns and a qualifier names records positive only via the gene-MR representative
CQ_AGREE = "roles agree: coloc-side leads and the gene-MR representative lead have the same P2.2 status"
CQ_MR_ONLY = "coloc-side leads screened negative; positive only via the gene-MR representative lead"
CQ_SB = "n/a (Stage B screened only the lead cis-edQTL variant)"
PROXY_NONE = "none (no qualifying coding proxy at r2>=0.8)"
P22_ROLE_COLS = ["coding_screen_p22_status_any_role", "coding_screen_p22_status_gene_mr_rep", "coding_screen_p22_label_any_role",
                 "coding_screen_p22_label_by_role"]
FDR_NOHOST, FDR_NOMR = "not a host-gene unit (no edited-strand host)", "no gene-level MR row"
SUSIE_ATT_OUT = "not attempted (outside the P2.4 SuSiE scope)"
S12_OUT = "outside S12 v3 scope (site not among the 4 S12 v3 sites)"
S12_VOCAB = {"detected", "not detected at available coverage", "not assessed"}
NONE_ID = {"intergenic": "none (intergenic)", "none on edited strand": "none (no edited-strand host)"}
OFFICIAL = "edQTL lead (official)"
ROLE_AP_CIS = "allpairs min-P variant"                       # + ' (not official lead)' / ' (= official lead)'
ROLE_AP_MERGED = "allpairs min-P variant, coloc input set"   # + same suffixes
NOT_OFF, EQ_OFF = " (not official lead)", " (= official lead)"
R2_ESTIMATOR = ("PLINK 1.9 --r2 square: squared Pearson correlation of per-sample allele counts from unphased hard calls "
                "(genotypic r2, not EM-haplotype r2); 1000G Phase 3 EUR plink panel, GRCh37, n={n} samples; "
                "re-computed independently with numpy from plink --recode A (max |diff| recorded in invariants.txt)")
BLOCK_STATUS = {  # Phase 2 blocks: status column -> assessed-label prefix
    "kidney_p23_status": "assessed (P2.3", "bun_coloc_status": "assessed (P2.4", "source_bridge_status": "assessed (P2.4",
    "p26_status": "assessed (P2.6"}
BLOCK_TEXT = {
    "kidney_p23_status": ["kidney_edqtl_x_kidney_eqtl", "kidney_eqtl_x_outcome", "kidney_eqtl_x_BUN", "kidney_competing_expression",
                          "kidney_susztak_lookup", "kidney_editing_rediportal", "kidney_outcome_window_signal", "kidney_host_eqtl_tier_1e5",
                          "kidney_host_eqtl_tier_1e6"],
    "bun_coloc_status": ["bun_edqtl_tier_1e5", "bun_edqtl_tier_1e6", "bun_window_lead"],
    "source_bridge_status": ["allpairs_vs_official_disagreement", "official_lead_eq_coloc_input_lead"],
    "p26_status": ["p26_host_eqtl_coloc_tier_1e5", "p26_host_eqtl_coloc_tier_1e6", "p26_opposite_strand_gene_eqtl_coloc",
                   "p26_kidney_host_eqtl_x_outcome"]}
BLOCK_NUM = {
    "kidney_p23_status": ["kidney_host_eqtl_H4_1e5", "kidney_host_eqtl_H4_1e6", "kidney_host_eqtl_x_outcome_H4_1e5", "kidney_host_eqtl_x_outcome_H4_1e6"],
    "bun_coloc_status": ["bun_edqtl_H4_1e5", "bun_edqtl_H4_1e6", "bun_edqtl_H4_1e5_pval_input", "bun_egfr_x_bun_H4_1e5", "bun_egfr_x_bun_H4_1e6"],
    "source_bridge_status": ["allpairs_vs_official_c_median"],
    "p26_status": ["p26_host_eqtl_coloc_H4_1e5", "p26_host_eqtl_coloc_H4_1e6", "p26_host_eqtl_x_outcome_H4_1e5", "p26_host_eqtl_x_outcome_H4_1e6"]}
CAL_NUM = ["calib_c", "calib_c_min", "calib_c_max", "H4_1e5_cal", "H4_1e6_cal"]          # blank when not calibratable
CAL_N = "calib_n_shared"                                                            # 0 when not calibratable, >=1 when calibrated
CAL_LAB = ["tier_1e5_cal", "tier_1e6_cal", "class_1e6_cal", "calib_tier_change_1e5", "calib_tier_change_1e6"]
H_COLS = [f"H{i}_{p}" for p in ("1e5", "1e6") for i in range(5)]


def nov(gid):
    return re.sub(r"\.\d+(?=$|_)", "", gid)          # ENSG..._PAR_Y safe (same rule as 45_host_v3_01)


def md5(path, chunk=1 << 24):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(chunk), b""):
            h.update(b)
    return h.hexdigest()


def sha256(path):
    return hashlib.sha256(pathlib.Path(path).read_bytes()).hexdigest()


def read_tsv(path, **kw):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, **kw)


# ------------------------------------------------------------------ GENCODE v26 GTF (verified, cached)
def load_gtf(say=print):
    exp = [ln.split()[0] for ln in GTF_MD5SUMS.read_text().splitlines() if ln.strip().endswith("gencode.v26.annotation.gtf.gz")]
    assert len(exp) == 1, "MD5SUMS has no unique line for gencode.v26.annotation.gtf.gz"
    got = md5(GTF)
    assert got == exp[0], f"GTF MD5 {got} != GENCODE MD5SUMS {exp[0]}"
    meta_p, gp, tp = OUT / "gtf_v26_cache.json", OUT / "gtf_v26_genes.tsv", OUT / "gtf_v26_transcripts.tsv"
    if meta_p.exists() and gp.exists() and tp.exists():
        meta = json.loads(meta_p.read_text())
        if meta.get("gtf_md5") == got and meta.get("genes_sha256") == sha256(gp) and meta.get("tx_sha256") == sha256(tp):
            say(f"GTF: cache reused (md5 {got} == GENCODE MD5SUMS)")
            return read_tsv(gp), read_tsv(tp)
    say("GTF: parsing GENCODE v26 comprehensive annotation (cache miss)")
    genes, txs = [], []
    rx = {k: re.compile(k + r' "([^"]+)"') for k in ("gene_id", "gene_name", "gene_type", "transcript_id", "transcript_type")}
    rtag = re.compile(r'tag "([^"]+)"')
    with gzip.open(GTF, "rt") as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            f = ln.rstrip("\n").split("\t", 8)
            if f[2] not in ("gene", "transcript"):
                continue
            a = f[8]
            g = {"gene_id": nov(rx["gene_id"].search(a).group(1)), "chrom": f[0], "start": f[3], "end": f[4], "strand": f[6]}
            if f[2] == "gene":
                g.update(gene_name=rx["gene_name"].search(a).group(1), gene_type=rx["gene_type"].search(a).group(1))
                genes.append(g)
            else:
                g.update(transcript_id=rx["transcript_id"].search(a).group(1), transcript_type=rx["transcript_type"].search(a).group(1),
                         tags=",".join(rtag.findall(a)))
                txs.append(g)
    G, T = pd.DataFrame(genes), pd.DataFrame(txs)
    assert G.gene_id.is_unique, "versionless gene ids not unique in GTF"
    G.to_csv(gp, sep="\t", index=False)
    T.to_csv(tp, sep="\t", index=False)
    meta_p.write_text(json.dumps(dict(gtf=str(GTF.relative_to(ROOT)), gtf_md5=got, n_genes=len(G), n_tx=len(T),
                                      genes_sha256=sha256(gp), tx_sha256=sha256(tp)), indent=1))
    say(f"GTF: {len(G)} genes, {len(T)} transcripts parsed and cached")
    return read_tsv(gp), read_tsv(tp)


class GeneModel:
    """Index of the GTF for site-level host checks."""

    def __init__(self, G, T):
        self.G = G.set_index("gene_id")
        T = T.copy()
        T["s"], T["e"] = T.start.astype(int), T.end.astype(int)
        T["rt"] = T.tags.str.split(",").map(lambda x: "readthrough_transcript" in x)
        T["basic"] = T.tags.str.split(",").map(lambda x: "basic" in x)
        self.T = T
        self.tx_by_chr = {c: d for c, d in T.groupby("chrom")}
        G2 = G.copy()
        G2["s"], G2["e"] = G2.start.astype(int), G2.end.astype(int)
        self.g_by_chr = {c: d for c, d in G2.groupby("chrom")}
        rt = T.groupby("gene_id").rt.all()
        self.all_rt_genes = set(rt[rt].index)
        nm = Counter(G.loc[~G.gene_id.str.contains("_PAR_Y"), "gene_name"])
        self.dup_names = {n for n, k in nm.items() if k >= 2}

    def label(self, gid):
        if gid not in self.G.index:
            return None
        n = self.G.at[gid, "gene_name"]
        return f"{n} [{gid}]" if n in self.dup_names else n

    def candidates(self, chrom, pos, strand):
        """edited-strand, non-readthrough transcripts spanning pos (rule R1 of 45_host_v3_01)"""
        d = self.tx_by_chr.get(chrom)
        if d is None:
            return d
        return d[(d.s <= pos) & (d.e >= pos) & (d.strand == strand) & ~d.rt]

    def genes_spanning(self, chrom, pos):
        d = self.g_by_chr.get(chrom)
        return d[(d.s <= pos) & (d.e >= pos)] if d is not None else d


# ------------------------------------------------------------------ GTEx v8 lookup (verified, scanned for named rsIDs, cached)
def gtex_lookup(rsids, say=print):
    rsids = sorted(set(rsids))
    hits_p, req_p = OUT / "gtex_lookup_hits.tsv", OUT / "gtex_lookup_requested.txt"
    cols = ["variant_id", "chr", "variant_pos", "ref", "alt", "num_alt_per_site", "rs_id_dbSNP151_GRCh38p7", "variant_id_b37"]
    if hits_p.exists() and req_p.exists():
        done = set(req_p.read_text().split())
        if set(rsids) <= done:
            h = read_tsv(hits_p)
            say(f"GTEx lookup: cache reused ({len(done)} rsIDs requested before)")
            return h[h.rs_id_dbSNP151_GRCh38p7.isin(rsids)]
        rsids = sorted(set(rsids) | done)
    integ = read_tsv(LOOKUP_INTEGRITY)
    row = integ[integ["name"] == "gtex_v8_lookup"]
    assert len(row) == 1 and row.iloc[0]["file"] == LOOKUP.name, "no unique gtex_v8_lookup row for this file in download_integrity.tsv"
    pub_bytes, pub_md5 = int(row.iloc[0]["server_bytes"]), row.iloc[0]["published_md5"]
    nb, m5 = LOOKUP.stat().st_size, md5(LOOKUP)
    assert nb == pub_bytes and m5 == pub_md5, f"lookup bytes/MD5 {nb}/{m5} != published (server) {pub_bytes}/{pub_md5}"
    say(f"GTEx lookup: bytes {nb} and MD5 {m5} equal the published values; scanning for {len(rsids)} rsIDs")
    pats = {r: ("\t" + r + "\t").encode() for r in rsids}
    found, carry, nchunk = [], b"", 0
    with gzip.open(LOOKUP, "rb") as fh:
        hdr = fh.readline().decode().rstrip("\n").split("\t")
        assert hdr == cols, f"unexpected lookup header {hdr}"
        while True:
            blk = fh.read(1 << 26)
            if not blk:
                break
            buf = carry + blk
            cut = buf.rfind(b"\n") + 1
            buf, carry = buf[:cut], buf[cut:]
            for p in pats.values():
                i = buf.find(p)
                while i >= 0:
                    a = buf.rfind(b"\n", 0, i) + 1
                    b = buf.find(b"\n", i)
                    found.append(buf[a:b].decode())
                    i = buf.find(p, b)
            nchunk += 1
            if nchunk % 10 == 0:
                say(f"  lookup scan: {nchunk} x 64 MiB decompressed chunks, {len(found)} hit lines so far")
        if carry.strip():
            for p in pats.values():
                if p in carry + b"\n":
                    found.append(carry.decode().rstrip("\n"))
    h = pd.DataFrame([ln.split("\t") for ln in found], columns=cols).drop_duplicates()
    h = h[h.rs_id_dbSNP151_GRCh38p7.isin(rsids)]
    h.to_csv(hits_p, sep="\t", index=False)
    req_p.write_text("\n".join(rsids) + "\n")
    say(f"GTEx lookup: {len(h)} rows for {h.rs_id_dbSNP151_GRCh38p7.nunique()} of {len(rsids)} rsIDs (cached)")
    return h


# ------------------------------------------------------------------ 1000G EUR panel
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}


def panel_identity(chrom, rs, lk, bim):
    """rsID -> (b38 variant_id, b37 variant_id, panel match status). lk = GTEx lookup rows of this rsID on this chrom."""
    b = bim[bim.rsid == rs]
    l = lk[(lk.rs_id_dbSNP151_GRCh38p7 == rs) & (lk.chr == f"chr{chrom}")]
    b38 = ";".join(sorted(l.variant_id)) if len(l) else "not in GTEx v8 lookup"
    b37 = ";".join(sorted(l.variant_id_b37)) if len(l) else "not in GTEx v8 lookup"
    if len(b) == 0:
        return b38, b37, "not in 1000G EUR panel"
    if len(b) > 1:
        return b38, b37, "rsID duplicated in panel (not used)"
    br = b.iloc[0]
    if len(l) == 0:
        return b38, b37, "rsID in panel; GRCh37 position not verifiable (rsID not in GTEx v8 lookup)"
    for _, x in l.iterrows():
        c37, p37, ref, alt = x.variant_id_b37.split("_")[:4]
        if c37 == str(chrom) and p37 == br.pos:
            al = {br.a1, br.a2}
            if al == {ref, alt}:
                return b38, b37, "rsID+GRCh37 pos+alleles"
            if al == {COMP.get(ref, "?"), COMP.get(alt, "?")}:
                return b38, b37, "rsID+GRCh37 pos+alleles (strand complement)"
            return b38, b37, f"rsID+GRCh37 pos; alleles differ (panel {br.a1}/{br.a2}, lookup {ref}/{alt})"
    return b38, b37, f"rsID in panel at GRCh37 {br.pos}, not the GTEx v8 b37 position ({b37})"


def read_bim(chrom):
    return pd.read_csv(PANEL.format(chr=chrom) + ".bim", sep=r"\s+", header=None, dtype=str,
                       names=["chr", "rsid", "cm", "pos", "a1", "a2"])


def panel_n():
    return sum(1 for _ in open(PANEL.format(chr=1) + ".fam"))


def plink_r2(chrom, snps):
    """plink 1.9 --r2 square on the given in-panel rsIDs, plus an independent numpy r2 from --recode A allele counts.
    Returns (r2 dict {(a,b): r2}, max |plink - numpy|)."""
    r2, maxd = {}, 0.0
    if not snps:
        return r2, maxd
    with tempfile.TemporaryDirectory() as td:
        tdp = pathlib.Path(td)
        (tdp / "s.txt").write_text("\n".join(snps) + "\n")
        base = [str(PLINK), "--bfile", PANEL.format(chr=chrom), "--extract", str(tdp / "s.txt")]
        p1 = subprocess.run(base + ["--r2", "square", "--write-snplist", "--out", str(tdp / "ld")], capture_output=True, text=True)
        p2 = subprocess.run(base + ["--recode", "A", "--out", str(tdp / "ra")], capture_output=True, text=True)
        assert p1.returncode == 0 and p2.returncode == 0, f"plink failed: {p1.stderr[-400:]} {p2.stderr[-400:]}"
        order = (tdp / "ld.snplist").read_text().split()
        mat = np.loadtxt(tdp / "ld.ld", ndmin=2)
        raw = pd.read_csv(tdp / "ra.raw", sep=r"\s+")
        dos = raw.iloc[:, 6:]
        dcol = {c.rsplit("_", 1)[0]: c for c in dos.columns}
        for i, a in enumerate(order):
            for j, c in enumerate(order):
                r2[(a, c)] = float(mat[i, j])
                x, y = dos[dcol[a]].astype(float), dos[dcol[c]].astype(float)
                ok = x.notna() & y.notna()
                rn = np.corrcoef(x[ok], y[ok])[0, 1] ** 2 if x[ok].std() > 0 and y[ok].std() > 0 else np.nan
                maxd = max(maxd, abs(rn - mat[i, j]))
    return r2, maxd


# ------------------------------------------------------------------ sources for the new invariants (read from the source files)
def official_leads(pairs):
    """pairs: iterable of (editing_site, tissue) -> DataFrame of the official .edsite row (variant_id, rsID, alleles, P)."""
    pairs = pd.DataFrame(list(pairs), columns=["editing_site", "tissue"]).drop_duplicates()
    out = []
    for t, d in pairs.groupby("tissue"):
        e = read_tsv(str(EDSITE).format(t=t), usecols=["gene_id", "variant_id", "rs_id_dbSNP151_GRCh38p7", "ref", "alt", "variant_pos", "pval_nominal"])
        assert e.gene_id.is_unique, f"{t}: .edsite site ids not unique"
        e = e[e.gene_id.isin(set(d.editing_site))].rename(columns={"gene_id": "editing_site"}).assign(tissue=t)
        assert len(e) == len(d), f"{t}: {len(d) - len(e)} sites absent from the .edsite file"
        out.append(e)
    return pd.concat(out, ignore_index=True)


def build_context(say=print):
    C = {}
    G, T = load_gtf(say)
    C["gm"] = GeneModel(G, T)
    rb = read_tsv(P2 / "p48_rederive/site_edited_strand_allsites.tsv")
    assert rb.editing_site.is_unique
    C["refbase"] = dict(zip(rb.editing_site, rb.ref_base_plus))
    C["cal"] = read_tsv(P2 / "p46_calib883/calibrated_coloc_883.tsv").set_index("record_key")
    fp = read_tsv(SB / "coloc_full_posteriors.tsv")
    C["stageB_keys"] = set(fp.editing_site + "|" + fp.tissue + "|" + fp.outcome)
    C["official"] = official_leads(zip(fp.editing_site, fp.tissue))        # .edsite lead of every coloc (site, tissue)
    p22 = read_tsv(P2 / "p22_coding/coding_screen_core_records.tsv")
    C["p22_keys"] = set(p22.record_key)
    C["core5"] = set(p22.loc[p22.scope == "primary", "record_key"])
    sbc = read_tsv(SB / "coding_screen.tsv")
    C["sb_coding_keys"] = set(sbc.editing_site + "|" + sbc.tissue + "|" + sbc.outcome)
    assert len(C["sb_coding_keys"]) == len(sbc), "Stage B coding screen: record_key not unique"
    C["p23_keys"] = set(read_tsv(P2 / "p23_kidney/locus_status.tsv").record_key)
    C["bun_keys"] = set(read_tsv(P2 / "p24_bridges/bun_coloc.tsv").record_key)
    sbr = read_tsv(P2 / "p24_bridges/source_bridge.tsv")
    C["bridge"] = sbr.set_index("record_key")
    ss = read_tsv(P2 / "p24_bridges/susie_status.tsv")
    C["susie_keys"] = set(ss.record_key)
    C["susie_units"] = ss[ss.trait_pair.str.startswith("edQTL_vs_")]
    pw = read_tsv(P2 / "p26_dnase1/pairwise_coloc.tsv")
    C["p26_keys"] = set(pw.record_key_registry) - {""}
    s12 = read_tsv(P2 / "p47_s12v3/kidney_editing_levels_v3.tsv")
    C["s12_kidney"] = dict(zip(s12.loc[s12.tissue == "Kidney-Cortex", "edsite_pos"], s12.loc[s12.tissue == "Kidney-Cortex", "tissue_status"]))
    C["v2_s2"] = read_tsv(ROOT / "registry/_archive_v2/coloc_records.tsv").set_index("record_key")
    C["v2_orig"] = read_tsv(RES / "_archive_v2/registry/coloc_records.tsv").set_index("record_key")
    C["n_panel"] = panel_n()
    # ---- numbers-vs-source (verifier round 1): the raw Phase 2 tables, read here by a code path separate from the builder
    C["p22"] = p22.set_index("record_key")
    C["sbc"] = sbc.assign(record_key=sbc.editing_site + "|" + sbc.tissue + "|" + sbc.outcome).set_index("record_key")
    C["l23"] = read_tsv(P2 / "p23_kidney/locus_status.tsv").set_index("record_key")
    C["kq"] = read_tsv(P2 / "p23_kidney/kidney_eqtl_coloc.tsv")
    C["bunc"] = read_tsv(P2 / "p24_bridges/bun_coloc.tsv")
    C["susie_all"] = ss
    C["pw"] = pw
    C["s12_rows"] = s12.set_index("row_key")
    C["bun_dumbbell"] = read_tsv(SB / "BUN_dumbbell_sourcedata.tsv")
    C["relation"] = allpairs_relation(C["official"], say)
    C["bed"] = BedReader(C["n_panel"])
    return C


# ------------------------------------------------------------------ independent re-derivations used only by the invariants
def grade_tier(h):
    """registry tier rule (scripts/11_coloc_stageB.R), re-implemented here for the checker: h = [H0..H4] floats"""
    h3, h4, low = h[3], h[4], (h[0] + h[1] + h[2]) >= 0.80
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


def tier_from(row, p):
    return grade_tier([float(row[f"H{i}_{p}"]) for i in range(5)])


def close6(reg, src):
    """registry number (written to 6 significant digits) equals the source number"""
    try:
        a, b = float(reg), float(src)
    except (TypeError, ValueError):
        return False
    return abs(a - b) <= 5e-6 * abs(b) + 1e-15


def allpairs_relation(official, say=print):
    """official .edsite lead vs the public allpairs rows (results/stageB/edqtl_cis_<tissue>.tsv; rsid 'rs*', slope_se>0, 0<maf<1),
    identity = rsID + b38 position (site + tss_distance). Returns {(site, tissue): dict(cls, off_p, min_p, min_rsid, n_ties)}."""
    out = {}
    for t, d in official.groupby("tissue"):
        e = pd.read_csv(SB / f"edqtl_cis_{t}.tsv", sep="\t", usecols=["editing_site", "rsid", "pval", "slope_se", "maf", "tss_distance"],
                        dtype={"editing_site": str, "rsid": str})
        e = e[e.editing_site.isin(set(d.editing_site))]
        e = e[e.rsid.str.startswith("rs", na=False) & (e.slope_se > 0) & (e.maf > 0) & (e.maf < 1)]
        g = {s: x for s, x in e.groupby("editing_site")}
        for r in d.itertuples():
            es = g[r.editing_site]
            mn = es.pval.min()
            tied = sorted(es.rsid[es.pval == mn])
            om = es[(es.rsid == r.rs_id_dbSNP151_GRCh38p7) & (int(r.editing_site.split("_")[1]) + es.tss_distance == int(r.variant_pos))]
            if len(om) == 0:
                cls, op = "absent", float("nan")
            else:
                op = om.pval.min()
                cls = ("equal" if len(tied) == 1 else "tied") if op == mn else "differs"
            out[(r.editing_site, t)] = dict(cls=cls, off_p=op, min_p=mn, min_rsid=tied[0], n_ties=len(tied))
    say(f"invariant sources: official-vs-allpairs relation re-derived for {len(out)} (site, tissue) pairs")
    return out


class BedReader:
    """allele counts read straight from the 1000G EUR .bed (SNP-major, 2 bits per genotype) -- no plink involved"""

    def __init__(self, n):
        self.n, self.bims, self.cache = n, {}, {}

    def dosage(self, chrom, rs):
        k = (chrom, rs)
        if k not in self.cache:
            bim = self.bims.setdefault(chrom, read_bim(chrom))
            idx = np.flatnonzero(bim.rsid.values == rs)
            if len(idx) != 1:
                self.cache[k] = None
            else:
                bps = (self.n + 3) // 4
                with open(PANEL.format(chr=chrom) + ".bed", "rb") as fh:
                    assert fh.read(3) == b"\x6c\x1b\x01", "not a SNP-major plink .bed"
                    fh.seek(3 + int(idx[0]) * bps)
                    raw = np.frombuffer(fh.read(bps), dtype=np.uint8)
                g = np.stack([(raw >> (2 * j)) & 3 for j in range(4)], axis=1).reshape(-1)[: self.n]
                self.cache[k] = np.select([g == 0, g == 2, g == 3], [2.0, 1.0, 0.0], default=np.nan)
        return self.cache[k]

    def r2(self, chrom, a, b):
        x, y = self.dosage(chrom, a), self.dosage(chrom, b)
        if x is None or y is None:
            return None
        ok = ~np.isnan(x) & ~np.isnan(y)
        if x[ok].std() == 0 or y[ok].std() == 0:
            return None
        return float(np.corrcoef(x[ok], y[ok])[0, 1] ** 2)


P22_MAP = {"positive_host": "host-gene coding proxy (r2>=0.8)", "positive_neighbor": "neighbor-gene coding proxy (r2>=0.8)",
           "screened_negative": "screened: no coding proxy at r2>=0.8"}


def p22_label(status):
    parts = set(status.split(";"))
    for s in ("positive_host", "positive_neighbor", "screened_negative"):
        if s in parts:
            return P22_MAP[s]
    return "UNMAPPED"


def p22_role_parts(txt):
    """P2.2 coding_screen_label_by_role -> {'coloc': (leads, status, proxies), 'mr': (...) or None}"""
    out = {"coloc": None, "mr": None}
    for part in txt.split(" || "):
        m = re.match(r"^(coloc-side leads|gene-MR representative) \[([^\]]+)\]: (.*)$", part)
        if not m:
            return None
        body = m.group(3)
        pos = re.match(r"^positive_(host|neighbor) -> (.*)$", body)
        st = ("positive_" + pos.group(1)) if pos else ("screened_negative" if body.startswith("no qualifying coding proxy detected") else "?")
        prox = sorted(set(re.findall(r"\((rs\d+)\) r2=", pos.group(2).split("; sub-threshold")[0]))) if pos else []
        out["coloc" if m.group(1).startswith("coloc") else "mr"] = (sorted(m.group(2).split(", ")), st, prox)
    return out


# ------------------------------------------------------------------ the NEW invariants
def _f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return np.nan


def run_invariants(T, C):
    R, A, B = T["records"], T["axes"], T["bridges"]
    gm = C["gm"]
    res = []

    def add(i, name, ok, detail=""):
        res.append((i, name, bool(ok), str(detail)))

    keys = R.record_key
    # I01 record set
    bad = (keys != R.editing_site + "|" + R.tissue + "|" + R.outcome).sum()
    add("I01", "record count 883, record_key unique and == site|tissue|outcome, key set == Stage B coloc set == p46 calibrated set",
        len(R) == 883 and keys.is_unique and bad == 0 and set(keys) == C["stageB_keys"] == set(C["cal"].index),
        f"rows={len(R)} unique={keys.is_unique} malformed={bad}")
    # I02 edited strand
    exp = R.editing_site.map(lambda s: {"A": "+", "T": "-"}.get(C["refbase"].get(s, "?"), "?"))
    nb = (~R.edited_strand.isin(["+", "-"]) | (R.edited_strand != exp)).sum()
    add("I02", "every record has edited_strand in {+,-} equal to the strand implied by the GRCh38 reference base (A:+, T:-; p48 site_edited_strand_allsites.tsv)",
        nb == 0, f"violations={nb}")
    # I03 host on the edited strand, or an explicit none label
    v = []
    for r in R.itertuples():
        chrom, pos = r.editing_site.split("_")[0], int(r.editing_site.split("_")[1])
        if r.host_status == "host":
            gid = r.gene_id
            if gid not in gm.G.index:
                v.append((r.record_key, "host id not in GTF")); continue
            g = gm.G.loc[gid]
            cand = gm.candidates(chrom, pos, r.edited_strand)
            mine = cand[cand.gene_id == gid] if cand is not None else cand
            if g.strand != r.edited_strand or not (int(g.start) <= pos <= int(g.end)) or g.chrom != chrom:
                v.append((r.record_key, "host gene not on the edited strand / does not span the site"))
            elif mine is None or len(mine) == 0:
                v.append((r.record_key, "no non-readthrough edited-strand transcript of the host spans the site"))
            elif (r.host_support == "basic") != bool(mine.basic.any()) or r.host_support not in ("basic", "non-basic only"):
                v.append((r.record_key, f"host_support '{r.host_support}' inconsistent with spanning transcripts"))
        else:
            if r.gene_id != NONE_ID.get(r.host_status) or r.ensg != "":
                v.append((r.record_key, "no-host record without the explicit none label / with an ensg"))
                continue
            cand = gm.candidates(chrom, pos, r.edited_strand)
            if cand is not None and len(cand):
                v.append((r.record_key, "labelled no-host but a non-readthrough edited-strand transcript spans the site"))
            if r.host_status == "intergenic":
                sp = gm.genes_spanning(chrom, pos)
                if (sp is not None and len(sp)) or not r.gene.startswith("intergenic (nearest gene: "):
                    v.append((r.record_key, "labelled intergenic but a gene record spans the site / label"))
            elif not r.gene.startswith("no edited-strand host (overlapping: "):
                v.append((r.record_key, "no-host label wording"))
    add("I03", "host on the edited strand (GTF strand == edited_strand, a non-readthrough edited-strand transcript of the host spans the site, "
               "host_support consistent) or explicit 'none' label with no such transcript (GENCODE v26 comprehensive GTF)", not v,
        f"violations={len(v)} {v[:3]}")
    # I04 no readthrough host (records and axes)
    hosts = set(R.loc[R.host_status == "host", "gene_id"]) | set(A.loc[A.host_status == "host", "gene_id"])
    rt = sorted(hosts & gm.all_rt_genes)
    add("I04", "no host is a readthrough gene (all transcripts tagged readthrough_transcript in GENCODE v26)", not rt,
        f"host ids={len(hosts)} readthrough={rt[:5]}")
    # I05 canonical gene ids
    rx = re.compile(r"^ENSG\d{11}(_PAR_Y)?$")
    bad = []
    for tab, cols in ((R, ["gene_id", "ensg", "host_v2_gene_id"]), (A, ["gene_id"]), (B, ["gene_id"])):
        for c in cols:
            for x in tab[c]:
                if x.startswith("none (") or x == "":
                    continue
                if not rx.match(x) or x not in gm.G.index:
                    bad.append((c, x))
    for tab in (R, A):
        for u in tab.gene_unit:
            ids = u.split(":", 1)[1].split("+") if ":" in u else [u]
            bad += [("gene_unit", i) for i in ids if not rx.match(i) or i not in gm.G.index]
    h = R[R.host_status == "host"]
    lab_bad = (h.gene != h.gene_id.map(gm.label)).sum()
    cons_bad = ((h.ensg != h.gene_id) | (h.gene_unit != h.gene_id)).sum()
    add("I05", "gene ids canonical: versionless GENCODE v26 ids present in the GTF (records gene_id/ensg/host_v2_gene_id/gene_unit, axes, bridges); "
               "host label == GTF gene_name ('NAME [id]' for duplicated names); ensg == gene_unit == gene_id for hosts",
        not bad and lab_bad == 0 and cons_bad == 0, f"bad ids={bad[:3]} label mismatches={lab_bad} id-copy mismatches={cons_bad}")
    # I06 calibration present or 'not calibratable' for all 883, equal to p46 at the exact record_key
    cal = C["cal"].reindex(keys)
    st = R.calib_status
    ok_st = st.eq("calibrated") | st.str.startswith("not calibratable")
    calr = st.eq("calibrated")
    num = R[CAL_NUM].apply(lambda s: s.map(_f))
    numok = (num[calr.values].notna().all(axis=1).all() and (R.loc[~calr, CAL_NUM] == "").all(axis=1).all()
             and (num.loc[calr, ["H4_1e5_cal", "H4_1e6_cal"]].stack().between(0, 1).all()))
    nsh = R[CAL_N].map(_f)
    numok = numok and nsh.notna().all() and (nsh[calr] >= 1).all() and (nsh[~calr] == 0).all()
    labok = (R.loc[calr, ["tier_1e5_cal", "tier_1e6_cal"]].isin(TIERS).all(axis=1).all()
             and R.loc[calr, "class_1e6_cal"].isin(["shared-leaning", "distinct-leaning", "ambiguous"]).all()
             and (R.loc[~calr, ["tier_1e5_cal", "tier_1e6_cal", "class_1e6_cal"]] == "not calibratable").all(axis=1).all())
    # round 2 (verifier): EVERY calibration column against p46 (round 1 compared 4 of 17, so a flipped tier-change label passed)
    CALSRC = {"calib_status": "calib_status", "calib_c": "c", "calib_c_min": "c_min", "calib_c_max": "c_max", "calib_n_shared": "n_shared",
              "H4_1e5_cal": "H4_1e5_cal", "H4_1e6_cal": "H4_1e6_cal", "tier_1e5_cal": "tier_1e5_cal", "tier_1e6_cal": "tier_1e6_cal",
              "class_1e6_cal": "class_1e6_cal", "calib_tier_change_1e5": "tier_change_1e5", "calib_tier_change_1e6": "tier_change_1e6",
              "calib_tier_change_at_extreme_only_1e5": "tier_change_at_extreme_only_1e5", "calib_tier_change_at_extreme_only_1e6": "tier_change_at_extreme_only_1e6",
              "calib_SM_status_1e5": "SM_status_1e5"}
    srcbad = {a: int((R[a].values != cal[b].values).sum()) for a, b in CALSRC.items()}
    for p in ("1e5", "1e6"):
        rng, chg = cal[f"tier_change_across_c_range_{p}"], cal[f"tier_change_{p}"]
        exp = np.where(rng != "", rng, np.where(chg == "unchanged", "n/a (tier unchanged at median c)", "not calibratable"))
        srcbad[f"calib_tier_across_c_range_{p}"] = int((R[f"calib_tier_across_c_range_{p}"].values != exp).sum())
    src = sum(srcbad.values()) == 0
    add("I06", "calibration present ('calibrated' with numeric c / calibrated H4 / tiers) or 'not calibratable' (numeric blank) for all 883; "
               "every one of the 17 calibration columns equal to p46 at the exact record_key",
        ok_st.all() and numok and labok and src, f"status ok={ok_st.sum()}/{len(R)} numeric ok={numok} labels ok={labok} "
                                                 f"cells != p46: {({k: v for k, v in srcbad.items() if v}) or 0}")
    # I07a-g Phase 2 blocks: assessed exactly on the source's record set, 'not screened' elsewhere
    scope = {"kidney_p23_status": ("I07a", "P2.3 kidney", C["p23_keys"]), "bun_coloc_status": ("I07b", "P2.4 BUN coloc", C["bun_keys"]),
             "source_bridge_status": ("I07c", "P2.4 source bridge", set(C["bridge"].index)), "p26_status": ("I07g", "P2.6 TRAP1 locus", C["p26_keys"])}
    for col, (iid, nm, ks) in scope.items():
        ass = R[col].str.startswith(BLOCK_STATUS[col])
        inks = keys.isin(ks)
        txt_ok = ((R.loc[~inks, BLOCK_TEXT[col]] == NS).all(axis=1).all() and (R.loc[inks, BLOCK_TEXT[col]] != NS).all(axis=1).all()
                  and (R.loc[inks, BLOCK_TEXT[col]] != "").all(axis=1).all())
        num_ok = (R.loc[~inks, BLOCK_NUM[col]] == "").all(axis=1).all()
        add(iid, f"{nm}: '{col}' assessed exactly on the source's {len(ks)} records, 'not screened' elsewhere; block text non-empty where assessed, "
                 f"'not screened' elsewhere; block numbers blank elsewhere",
            (ass == inks).all() and (R.loc[~inks, col] == NS).all() and txt_ok and num_ok,
            f"assessed={ass.sum()} source={len(ks)} mismatches={(ass != inks).sum()} text ok={txt_ok} numbers ok={num_ok}")
    # I07d SuSiE model statuses
    fl = R.susie_flagged.str.startswith("yes")
    inks = keys.isin(C["susie_keys"])
    att_ok = R.loc[inks, "susie_attempted"].str.startswith("yes").all() and (R.loc[~inks, "susie_attempted"] == SUSIE_ATT_OUT).all()
    oth_ok = (R.loc[~inks, ["susie_converged", "susie_resolved", "susie_edqtl_x_BUN", "susie_egfr_x_BUN"]] == "not attempted").all(axis=1).all() and \
             (R.loc[inks, ["susie_converged", "susie_resolved"]] != "not attempted").all(axis=1).all()
    h4 = R[["susie_H4_1e5", "susie_H4_1e6"]].apply(lambda s: s.map(_f))
    h4_ok = h4[~inks.values].isna().all(axis=1).all() and \
            (h4[inks.values].notna().all(axis=1) == R.loc[inks, "susie_resolved"].str.startswith("CS-level shared")).all()
    add("I07d", "P2.4 SuSiE: explicit flagged/attempted/converged/resolved statuses on all 883; flagged+attempted exactly on the source's records; "
                "PP.H4 present only where coloc.susie returned a CS-level result",
        (fl == inks).all() and R.susie_flagged.ne("").all() and att_ok and oth_ok and h4_ok,
        f"flagged={fl.sum()} source={len(C['susie_keys'])} attempted ok={att_ok} others ok={oth_ok} H4 ok={h4_ok}")
    # I07e coding screen sources and vocabulary
    srcp = R.coding_screen_source
    p22 = keys.isin(C["p22_keys"])
    sbk = keys.isin(C["sb_coding_keys"])
    ok = (R.coding_screen.isin(CODING_VOCAB).all() and (srcp[p22] == CODING_SRC_P22).all() and (srcp[sbk] == CODING_SRC_SB).all()
          and (srcp[~p22 & ~sbk] == NS).all() and (R.loc[~p22 & ~sbk, "coding_screen"] == NS).all() and (R.loc[p22 | sbk, "coding_screen"] != NS).all()
          and not (p22 & sbk).any() and (R.loc[~p22, ["coding_screen_p22_scope"] + P22_ROLE_COLS] == NS).all(axis=1).all()
          and (R.loc[~p22 & ~sbk, ["coding_screen_role_qualifier", "coding_screen_proxy_variant"]] == NS).all(axis=1).all())
    add("I07e", "coding screen: registry three-state vocabulary only; P2.2 labels exactly on its 20 records, Stage B labels on its 11, 'not screened' elsewhere; the two screens disjoint",
        ok, f"P2.2={p22.sum()} StageB={sbk.sum()} labelled={(R.coding_screen != NS).sum()}")
    # I07f S12 v3 kidney editing status
    ins = R.editing_site.isin(C["s12_kidney"].keys())
    v12 = R.kidney_editing_s12v3
    ok = ((v12[~ins] == S12_OUT).all() and v12[ins].map(lambda x: x.split(" (")[0] in S12_VOCAB).all()
          and (v12[ins] == R.loc[ins, "editing_site"].map(C["s12_kidney"])).all()
          and (R.loc[~ins, ["kidney_editing_s12v3_mean", "kidney_editing_s12v3_n_quantified"]] == "").all(axis=1).all())
    add("I07f", "S12 v3 kidney editing: three-state (detected / not detected at available coverage / not assessed) and == p47 Kidney-Cortex status at the S12 sites; "
                f"'{S12_OUT}' elsewhere", ok, f"in scope={ins.sum()}")
    # I07h the 5 core records carry every Phase 2 block
    c5 = R[keys.isin(C["core5"])]
    ok = (len(c5) == 5 and all(c5[c].str.startswith(BLOCK_STATUS[c]).all() for c in ("kidney_p23_status", "bun_coloc_status", "source_bridge_status"))
          and (c5.coding_screen_source == CODING_SRC_P22).all() and (c5.calib_status != "").all()
          and (c5[["coding_screen_role_qualifier", "coding_screen_proxy_variant"] + P22_ROLE_COLS] != NS).all(axis=1).all()
          and (c5.kidney_editing_s12v3 != S12_OUT).all() and (c5.susie_flagged != "").all())
    add("I07h", "Phase 2 core columns present for the 5 core records (P2.2 primary scope): P2.3 kidney, P2.4 BUN and source bridge, P2.2 coding, S12 v3, calibration, SuSiE status",
        ok, f"core records found={len(c5)}")
    # I08 posteriors unchanged vs v2 (S2 archive and original v2)
    md = {}
    for nm, v2 in (("registry/_archive_v2", C["v2_s2"]), ("results/_archive_v2/registry", C["v2_orig"])):
        vv = v2.reindex(keys)
        same_str = (R[H_COLS].values == vv[H_COLS].values).all()
        d = np.nanmax(np.abs(R[H_COLS].apply(lambda s: s.map(_f)).values - vv[H_COLS].apply(lambda s: s.map(_f)).values))
        tiers = (R[["tier_1e5", "tier_1e6", "class_1e6"]].values == vv[["tier_1e5", "tier_1e6", "class_1e6"]].values).all()
        md[nm] = (same_str and tiers and vv.index.notna().all() and len(set(keys) - set(v2.index)) == 0, d)
    add("I08", "posteriors unchanged vs v2: H0-H4 at p12=1e-5 and 1e-6 string-identical (max |dH| = 0) and tiers/class identical, all 883 records, "
               "vs registry/_archive_v2 (S2) and results/_archive_v2/registry (original v2)",
        all(x[0] for x in md.values()) and all(x[1] == 0 for x in md.values()), "; ".join(f"{k}: max|dH|={v[1]:.3g}" for k, v in md.items()))
    # I09 official lead == .edsite lead at (site, tissue)
    off = C.get("official")
    m = R[["editing_site", "tissue", "edqtl_lead_official", "edqtl_lead_official_rsid", "edqtl_lead_official_p", "edqtl_lead_gtex"]].merge(
        off, on=["editing_site", "tissue"], how="left", validate="many_to_one")
    ok = ((m.edqtl_lead_official == m.variant_id) & (m.edqtl_lead_official_rsid == m.rs_id_dbSNP151_GRCh38p7)).all()
    ok2 = ((m.edqtl_lead_gtex == "") | (m.edqtl_lead_gtex == m.edqtl_lead_official)).all()
    pbad = sum(not (_f(a) == _f(b) or abs(_f(a) - _f(b)) <= 1e-9 * abs(_f(b))) for a, b in zip(m.edqtl_lead_official_p, m.pval_nominal))
    add("I09", "official edQTL lead (b38 variant_id + rsID + nominal P) == the GTEx .edsite lead of the record's site and tissue (all 883); == edqtl_lead_gtex wherever that is filled",
        ok and ok2 and pbad == 0, f"mismatch .edsite={(~((m.edqtl_lead_official == m.variant_id) & (m.edqtl_lead_official_rsid == m.rs_id_dbSNP151_GRCh38p7))).sum()} "
                    f"mismatch P={pbad} mismatch edqtl_lead_gtex={(~((m.edqtl_lead_gtex == '') | (m.edqtl_lead_gtex == m.edqtl_lead_official))).sum()}")
    # I10 axes rows = S/M units x outcome, consistent with the records
    sm = R[R.tier_1e5.isin(["Strong", "Moderate"])]
    exp_pairs = set(zip(sm.gene_unit, sm.outcome))
    got = list(zip(A.gene_unit, A.outcome))
    u = sm.drop_duplicates("gene_unit").set_index("gene_unit")
    cons = all(u.at[g, "gene"] == a and u.at[g, "gene_id"] == i and u.at[g, "host_status"] == hs
               for g, a, i, hs in zip(A.gene_unit, A.gene, A.gene_id, A.host_status) if g in u.index)
    add("I10", "axes: exactly one row per (gene_unit, outcome) with >=1 Strong/Moderate record; gene label, gene_id and host_status equal the records of the unit",
        len(got) == len(set(got)) and set(got) == exp_pairs and cons, f"axes rows={len(got)} expected={len(exp_pairs)} consistent={cons}")
    # I11 SuSiE status on axes from P2.4 (retired hard-coded dict)
    su = C["susie_units"].merge(R[["record_key", "gene_unit", "outcome"]], on="record_key")
    tgt = set(zip(su.gene_unit, su.outcome))
    isp = A.S_susie_status.str.startswith("P2.4 coloc.susie")
    ok = (isp == pd.Series([(g, o) in tgt for g, o in zip(A.gene_unit, A.outcome)], index=A.index)).all() and \
         (A.loc[~isp, "S_susie_status"] == "not run").all() and not A.S_susie_status.str.contains("scripts/21_coloc_susie.R").any()
    add("I11", "axes S_susie_status: P2.4 coloc.susie statuses exactly on the units of the P2.4 records, 'not run' elsewhere; retired hard-coded (scripts/21) text absent",
        ok, f"P2.4 rows={isp.sum()} expected={len(tgt)}")
    # I12-I15 core bridges
    loci = B.editing_site.unique()
    offr = B[B.role == OFFICIAL]
    br = C["bridge"]
    ok12 = len(offr) == len(loci) == 4 and offr.editing_site.is_unique
    det = []
    for r in offr.itertuples():
        rec = R[R.record_key == r.headline_record]
        exp_rs = off[(off.editing_site == r.editing_site) & (off.tissue == r.headline_record.split("|")[1])]
        if len(rec) != 1 or len(exp_rs) != 1 or r.rsid != exp_rs.rs_id_dbSNP151_GRCh38p7.iloc[0] or \
                r.variant_id_b38 != exp_rs.variant_id.iloc[0] or r.rsid != br.at[r.headline_record, "official_lead_rsid"]:
            ok12 = False
            det.append(r.editing_site)
    add("I12", "core bridges: exactly one 'edQTL lead (official)' row per core locus (4), its rsID and b38 variant_id == the .edsite lead == P2.4 source_bridge official_lead_rsid",
        ok12, f"official rows={len(offr)} loci={len(loci)} bad={det}")
    bad13 = []
    offmap = dict(zip(offr.editing_site, offr.rsid))
    for r in B.itertuples():
        o = offmap.get(r.editing_site)
        if r.role == OFFICIAL and r.rsid != o:
            bad13.append((r.editing_site, r.rsid, r.role))
        if r.role.startswith(ROLE_AP_CIS):
            want = EQ_OFF if r.rsid == o else NOT_OFF
            if not r.role.endswith(want):
                bad13.append((r.editing_site, r.rsid, r.role))
        if "lead" in r.role.lower() and "official" in r.role.lower() and r.role not in (OFFICIAL,) and not r.role.endswith((NOT_OFF, EQ_OFF)):
            bad13.append((r.editing_site, r.rsid, r.role))
    add("I13", "core bridges: lead-role labels are true -- only the .edsite lead is 'edQTL lead (official)'; every allpairs min-P role says '(not official lead)' "
               "exactly when its rsID differs from the official lead", not bad13, f"violations={bad13[:3]}")
    r2c = [c for c in B.columns if c.startswith("r2_with_")]
    bad14 = []
    for c in r2c:
        for x in B[c]:
            if not (x.startswith("not computable") or 0 <= _f(x) <= 1 + 1e-9):
                bad14.append((c, x))
    selfok = all(_f(r.r2_with_official_edQTL_lead) == 1 for r in B.itertuples() if r.role == OFFICIAL and r.in_1000G_EUR_panel == "True")
    panok = ((B.in_1000G_EUR_panel == "True") == B.panel_match.str.startswith("rsID+GRCh37 pos+alleles")).all()
    estok = B.r2_estimator.nunique() == 1 and B.r2_estimator.iloc[0].startswith("PLINK 1.9 --r2")
    nanok = all((B.loc[B.in_1000G_EUR_panel != "True", c].str.startswith("not computable")).all() for c in r2c)
    add("I14", "core bridges LD: every r2 cell is in [0,1] or 'not computable (...)'; r2(official lead, itself) == 1; in-panel exactly when matched by rsID+GRCh37 position+alleles; "
               "one stated r2 estimator", not bad14 and selfok and panok and estok and nanok,
        f"bad r2={bad14[:3]} self={selfok} panel={panok} estimator={estok} not-in-panel labelled={nanok}")
    ok15 = True
    for s in loci:
        b = B[B.editing_site == s]
        rec = R[R.record_key == b.headline_record.iloc[0]]
        ok15 &= (b.headline_record.nunique() == 1 and len(rec) == 1 and (b.gene == rec.gene.iloc[0]).all()
                 and (b.gene_id == rec.gene_id.iloc[0]).all() and (b.host_status == rec.host_status.iloc[0]).all())
    add("I15", "core bridges: 4 loci, each with one headline record present in coloc_records; gene / gene_id / host_status == that record's host v3 values",
        ok15 and len(loci) == 4, f"loci={len(loci)}")
    res += numbers_vs_source(R, A, B, C)
    return res


# ------------------------------------------------------------------ verifier round 1: numbers-vs-source invariants (I07i, I16-I24)
def numbers_vs_source(R, A, B, C):
    """Every Phase 2 VALUE (not only scope / presence) re-derived from the raw source tables in C and compared by record_key.
    Written separately from the builder (own parsing, own tier rule, own LD reader); returns (id, name, ok, detail)."""
    res = []

    def add(i, name, bad):
        res.append((i, name, not bad, f"violations={len(bad)} {bad[:3]}"))

    Ri = R[~R.record_key.duplicated(keep=False)].set_index("record_key", drop=False)   # a duplicated / missing key fails every lookup below
    keys = set(Ri.index)
    # I07i coding screen VALUES, role-split (P2.2) and Stage B
    bad = []
    p22, sbc = C["p22"], C["sbc"]
    for k, s in p22.iterrows():
        if k not in keys:
            bad.append((k, "P2.2 record missing")); continue
        r = Ri.loc[k]
        parts = p22_role_parts(s.coding_screen_label_by_role)
        if parts is None or parts["coloc"] is None or parts["coloc"][1] != s.status_coloc_side_roles or \
                (parts["mr"] is not None and parts["mr"][1] != s.status_gene_mr_representative_role):
            bad.append((k, "source label_by_role unparsable / inconsistent with its role statuses")); continue
        leads, cst, cprox = parts["coloc"]
        lab_c, lab_m, lab_a = p22_label(s.status_coloc_side_roles), p22_label(s.status_gene_mr_representative_role), p22_label(s.coding_screen_status)
        if lab_c == P22_MAP["screened_negative"] and lab_m != lab_c:
            q_ok = r.coding_screen_role_qualifier.startswith(CQ_MR_ONLY) and parts["mr"] is not None and \
                   all(x in r.coding_screen_role_qualifier for x in parts["mr"][0] + parts["mr"][2])
        elif lab_c == lab_m:
            q_ok = r.coding_screen_role_qualifier == CQ_AGREE
        else:
            q_ok = r.coding_screen_role_qualifier.startswith("coloc-side")
        exp = {"coding_screen": lab_c, "coding_screen_p22_status_gene_mr_rep": lab_m, "coding_screen_p22_status_any_role": lab_a,
               "coding_screen_p22_label_any_role": s.coding_screen_label, "coding_screen_p22_label_by_role": s.coding_screen_label_by_role,
               "coding_screen_variant": ";".join(leads), "coding_screen_proxy_variant": ";".join(cprox) if cprox else PROXY_NONE,
               "coding_screen_p22_scope": s.scope, "coding_screen_p22_ld_coverage": s.ld_coverage, "coding_screen_p22_n_subthreshold": s.n_subthreshold_hits}
        bad += [(k, c) for c, v in exp.items() if r[c] != v] + ([(k, "coding_screen_role_qualifier")] if not q_ok else [])
    for k, s in sbc.iterrows():
        if k not in keys:
            bad.append((k, "record missing or duplicated")); continue
        r = Ri.loc[k]
        lab = ("host-gene coding proxy (r2>=0.8)" if s.coding_confounded_hostGene == "True" else
               "neighbor-gene coding proxy (r2>=0.8)" if s.coding_confounded_anyGene == "True" else "screened: no coding proxy at r2>=0.8")
        prox = sorted(set(re.findall(r"(rs\d+)\(r2=", s.coding_proxies)))
        exp = {"coding_screen": lab, "coding_screen_variant": s.lead, "coding_screen_role_qualifier": CQ_SB,
               "coding_screen_proxy_variant": ";".join(prox) if lab != "screened: no coding proxy at r2>=0.8" else PROXY_NONE}
        bad += [(k, c) for c, v in exp.items() if r[c] != v]
    add("I07i", "coding screen VALUES: coding_screen == the COLOC-SIDE lead-role status (P2.2 status_coloc_side_roles / Stage B lead), mapped to the registry vocabulary; "
                "coding_screen_variant == the screened coloc-side lead(s); P2.2 gene-MR-representative and any-role statuses, labels and scope verbatim; "
                "a record positive only via the gene-MR representative carries that qualifier (P2.2 F4)", bad)
    # I16 P2.3 kidney values
    bad = []
    l23, kq = C["l23"], C["kq"]
    K1, K2 = kq[kq.pair_type == "(i) edQTL_vs_kidney_eQTL"], kq[kq.pair_type == "(ii) kidney_eQTL_vs_GWAS"]
    TXT = {"kidney_edqtl_x_kidney_eqtl": "edQTL_vs_kidney_eQTL", "kidney_eqtl_x_outcome": "kidney_eQTL_vs_record_outcome", "kidney_eqtl_x_BUN": "kidney_eQTL_vs_BUN",
           "kidney_competing_expression": "competing_kidney_expression_mechanism", "kidney_susztak_lookup": "susztak_lookup",
           "kidney_editing_rediportal": "kidney_editing_REDIportal", "kidney_outcome_window_signal": "outcome_signal_in_window"}
    for k, s in l23.iterrows():
        if k not in keys:
            bad.append((k, "record missing or duplicated")); continue
        r = Ri.loc[k]
        bad += [(k, c) for c, src in TXT.items() if r[c] != s[src]]
        h = K1[(K1.record_key == k) & (K1.ensg == r.gene_id)]
        if len(h) != 1:
            bad.append((k, "host kidney-eQTL row not unique")); continue
        h = h.iloc[0]
        for p in ("1e5", "1e6"):
            if not close6(r[f"kidney_host_eqtl_H4_{p}"], h[f"H4_{p}"]):
                bad.append((k, f"kidney_host_eqtl_H4_{p}"))
            if not (r[f"kidney_host_eqtl_tier_{p}"] == h[f"tier_{p}"] == tier_from(h, p)):
                bad.append((k, f"kidney_host_eqtl_tier_{p}"))
        x = K2[K2.locus.isin(set(K1.loc[K1.record_key == k, "locus"])) & (K2.trait1 == f"keQTL|{r.gene_id}") & (K2.trait2 == f"GWAS|{r.outcome}")]
        for p in ("1e5", "1e6"):
            if (len(x) == 1 and not close6(r[f"kidney_host_eqtl_x_outcome_H4_{p}"], x.iloc[0][f"H4_{p}"])) or len(x) > 1 or \
                    (len(x) == 0 and r[f"kidney_host_eqtl_x_outcome_H4_{p}"] != ""):
                bad.append((k, f"kidney_host_eqtl_x_outcome_H4_{p}"))
    add("I16", "P2.3 kidney VALUES == p23 locus_status / kidney_eqtl_coloc at the exact record_key: 7 text columns verbatim; host (gene_id) Kidney-Cortex eQTL H4 (6 s.f.) "
               "and tiers (== source tier == re-graded); host kidney eQTL x outcome H4 (blank where P2.3 has no row)", bad)
    # I17 P2.4 BUN values
    bad = []
    bc = C["bunc"]
    for k in sorted(set(bc.record_key)):
        if k not in keys:
            bad.append((k, "record missing or duplicated")); continue
        r, d = Ri.loc[k], bc[bc.record_key == k]
        pr = d[(d.analysis == "edQTL_vs_BUN") & d.input.str.startswith("primary")]
        se = d[(d.analysis == "edQTL_vs_BUN") & d.input.str.startswith("sensitivity")]
        eb = d[(d.analysis == "eGFR_vs_BUN") & d.input.str.startswith("primary")]
        if not (len(pr) == len(se) == len(eb) == 1):
            bad.append((k, "BUN source rows")); continue
        pr, se, eb = pr.iloc[0], se.iloc[0], eb.iloc[0]
        n = re.search(r"N=(\d+)", pr.trait2)
        chk = {"bun_edqtl_H4_1e5": close6(r.bun_edqtl_H4_1e5, pr.H4_1e5), "bun_edqtl_H4_1e6": close6(r.bun_edqtl_H4_1e6, pr.H4_1e6),
               "bun_edqtl_tier_1e5": r.bun_edqtl_tier_1e5 == tier_from(pr, "1e5"), "bun_edqtl_tier_1e6": r.bun_edqtl_tier_1e6 == tier_from(pr, "1e6"),
               "bun_edqtl_H4_1e5_pval_input": close6(r.bun_edqtl_H4_1e5_pval_input, se.H4_1e5),
               "bun_egfr_x_bun_H4_1e5": close6(r.bun_egfr_x_bun_H4_1e5, eb.H4_1e5), "bun_egfr_x_bun_H4_1e6": close6(r.bun_egfr_x_bun_H4_1e6, eb.H4_1e6),
               "bun_window_lead": r.bun_window_lead == pr.lead2, "bun_coloc_status": n is not None and f"N={n.group(1)})" in r.bun_coloc_status}
        bad += [(k, c) for c, ok in chk.items() if not ok]
    add("I17", "P2.4 BUN VALUES == p24 bun_coloc at the exact record_key: edQTL x BUN H4 (beta/se and P-value input), eGFR x BUN H4 (6 s.f.), tiers re-graded "
               "from the source H0-H4, BUN window lead, sample size in the status", bad)
    # I18 P2.4 source bridge values
    bad = []
    for k, s in C["bridge"].iterrows():
        if k not in keys:
            bad.append((k, "record missing or duplicated")); continue
        r = Ri.loc[k]
        chk = {"allpairs_vs_official_c_median": close6(r.allpairs_vs_official_c_median, s.calib_c_median),
               "allpairs_vs_official_disagreement": r.allpairs_vs_official_disagreement == s.disagreement_label,
               "official_lead_eq_coloc_input_lead": r.official_lead_eq_coloc_input_lead == s.official_lead_eq_coloc_input_lead}
        bad += [(k, c) for c, ok in chk.items() if not ok]
    add("I18", "P2.4 source-bridge VALUES == p24 source_bridge at the exact record_key (median z-ratio c to 6 s.f., disagreement label, official-lead == coloc-input lead)", bad)
    # I19 P2.4 SuSiE values
    bad = []
    ssa = C["susie_all"]

    def conv_ok(txt, row):
        if row.converged != "TRUE":
            return txt.startswith("no")
        lead = "yes (common set and every full set)" if row.full_set_converged_a == row.full_set_converged_b == "TRUE" else "common set only"
        return txt.startswith(lead) and row.convergence_scope in txt
    for k in sorted(set(ssa.record_key)):
        if k not in keys:
            bad.append((k, "record missing or duplicated")); continue
        r, d = Ri.loc[k], ssa[ssa.record_key == k].set_index("trait_pair")
        m = d.loc[f"edQTL_vs_{r.outcome}"]
        chk = {"susie_flagged": r.susie_flagged == m.flagged, "susie_attempted": r.susie_attempted == ("yes" if m.attempted == "TRUE" else "no"),
               "susie_converged": conv_ok(r.susie_converged, m), "susie_resolved": r.susie_resolved == f"{m.cs_level_result} | state: {m.state}",
               "susie_qualifiers": r.susie_qualifiers == (m.qualifiers or "none")}
        for p in ("1e5", "1e6"):
            sv = m[f"coloc_susie_max_PP_H4_{p}"]
            chk[f"susie_H4_{p}"] = (r[f"susie_H4_{p}"] == "") if sv == "" else close6(r[f"susie_H4_{p}"], sv)
        for col, tp in (("susie_edqtl_x_BUN", "edQTL_vs_BUN"), ("susie_egfr_x_BUN", "eGFR_vs_BUN")):
            b = d.loc[tp]
            txt = r[col]
            pp = (f"PP.H4 {float(b.coloc_susie_max_PP_H4_1e5):.3f}/{float(b.coloc_susie_max_PP_H4_1e6):.3f}" in txt) if b.coloc_susie_max_PP_H4_1e5 else "PP.H4" not in txt
            cvt = txt.split("; converged: ", 1)[1] if "; converged: " in txt else ""
            chk[col] = (txt.startswith(f"attempted {'yes' if b.attempted == 'TRUE' else 'no'}; ") and b.cs_level_result in txt
                        and f"state: {b.state}" in txt and pp and conv_ok(cvt, b))
        bad += [(k, c) for c, ok in chk.items() if not ok]
    add("I19", "P2.4 SuSiE VALUES == p24 susie_status at the exact record_key: flagged / attempted / converged (lead label from full-set convergence + scope) / "
               "resolved / qualifiers verbatim; coloc.susie PP.H4 (6 s.f.); the BUN trait-pair summaries carry the source result, state and PP.H4", bad)
    # I20 P2.6 values
    bad = []
    pw, gm = C["pw"], C["gm"]
    prim = pw[(pw.window_kb == "250") & (pw.scale == "published") & (pw.input2 == "beta/se")]
    for k in sorted(C["p26_keys"]):
        if k not in keys:
            bad.append((k, "record missing or duplicated")); continue
        r = Ri.loc[k]
        sym = gm.G.at[r.gene_id, "gene_name"] if r.gene_id in gm.G.index else "?"
        h = prim[(prim.trait1 == f"edQTL:{r.editing_site}:{r.tissue}") & (prim.trait2 == f"eQTL:{sym}:{r.tissue}")]
        hx = prim[(prim.trait1 == f"eQTL:{sym}:{r.tissue}") & (prim.trait2 == f"GWAS:{r.outcome}:(GWAS)")]
        kx = prim[(prim.trait1 == f"eQTL:{sym}:Kidney-Cortex") & (prim.trait2 == f"GWAS:{r.outcome}:(GWAS)")]
        if not (len(h) == len(hx) == len(kx) == 1):
            bad.append((k, "P2.6 source rows")); continue
        h, hx, kx = h.iloc[0], hx.iloc[0], kx.iloc[0]
        opp = prim[(prim.trait1 == f"edQTL:{r.editing_site}:{r.tissue}") & prim.trait2.str.startswith("eQTL:") & (prim.trait2 != f"eQTL:{sym}:{r.tissue}")]
        chk = {"p26_host_eqtl_coloc_H4_1e5": close6(r.p26_host_eqtl_coloc_H4_1e5, h.H4_1e5), "p26_host_eqtl_coloc_H4_1e6": close6(r.p26_host_eqtl_coloc_H4_1e6, h.H4_1e6),
               "p26_host_eqtl_coloc_tier_1e5": r.p26_host_eqtl_coloc_tier_1e5 == h.tier_1e5_registry_rule == tier_from(h, "1e5"),
               "p26_host_eqtl_coloc_tier_1e6": r.p26_host_eqtl_coloc_tier_1e6 == h.tier_1e6_registry_rule == tier_from(h, "1e6"),
               "p26_host_eqtl_x_outcome_H4_1e5": close6(r.p26_host_eqtl_x_outcome_H4_1e5, hx.H4_1e5),
               "p26_host_eqtl_x_outcome_H4_1e6": close6(r.p26_host_eqtl_x_outcome_H4_1e6, hx.H4_1e6),
               "p26_kidney_host_eqtl_x_outcome": f"H4 {float(kx.H4_1e5):.3f}/{float(kx.H4_1e6):.3f} ({kx.tier_1e5_registry_rule}/{kx.tier_1e6_registry_rule})" in r.p26_kidney_host_eqtl_x_outcome,
               "p26_opposite_strand_gene_eqtl_coloc": len(opp) > 0 and all(
                   f"H4 {float(o.H4_1e5):.3f}/{float(o.H4_1e6):.3f} ({o.tier_1e5_registry_rule}/{o.tier_1e6_registry_rule})" in r.p26_opposite_strand_gene_eqtl_coloc
                   for o in opp.itertuples())}
        bad += [(k, c) for c, ok in chk.items() if not ok]
    add("I20", "P2.6 VALUES == p26 pairwise_coloc (+/-250 kb, published scale, beta/se) at the registry record: edQTL x host eQTL H4 (6 s.f.) and tiers "
               "(== source registry-rule tier == re-graded), host eQTL x outcome H4, Kidney-Cortex host eQTL and opposite-strand gene H4/tiers in the texts", bad)
    # I21 S12 v3 values
    bad = []
    s12 = C["s12_rows"]
    kc = s12[s12.tissue == "Kidney-Cortex"].set_index("edsite_pos")
    for r in R.itertuples():
        if r.editing_site in kc.index:
            k = kc.loc[r.editing_site]
            it = f"{r.editing_site}|{r.tissue}"
            if r.kidney_editing_s12v3_mean != k.mean_editing_full or r.kidney_editing_s12v3_n_quantified != k.n_quantified or \
                    it not in s12.index or r.index_tissue_editing_s12v3 != s12.at[it, "tissue_status"]:
                bad.append((r.record_key, "S12 value"))
        elif r.index_tissue_editing_s12v3 != S12_OUT:
            bad.append((r.record_key, "index_tissue_editing_s12v3 outside scope"))
    add("I21", "S12 v3 VALUES == p47 at the exact adenosine: Kidney-Cortex mean editing and n quantified verbatim; index-tissue status == p47 (site|tissue); "
               "out-of-scope label elsewhere", bad)
    # I22 official lead vs allpairs (re-derived from the allpairs cis files)
    bad = []
    rel = C["relation"]
    for r in R.itertuples():
        x = rel.get((r.editing_site, r.tissue))
        t = r.edqtl_lead_official_vs_allpairs
        if x is None:
            bad.append((r.record_key, "no re-derived relation")); continue
        if x["cls"] == "equal":
            ok = t.startswith("official lead = allpairs all-cis min-P variant")
        elif x["cls"] == "tied":
            ok = t.startswith(f"official lead among {x['n_ties']} tied allpairs all-cis min-P variants")
        elif x["cls"] == "differs":
            mm = re.search(r"official lead allpairs P=([^;]+); allpairs min P=([^)]+)\)", t)
            ok = t.startswith("allpairs all-cis min-P variant differs") and mm is not None and \
                 mm.group(1) == f"{x['off_p']:.3g}" and mm.group(2) == f"{x['min_p']:.3g}"
        else:
            ok = t.startswith("official lead not among the allpairs cis rows")
        ok = ok and r.ed_lead_cis == x["min_rsid"] and int(r.ed_lead_cis_ties) == x["n_ties"] and close6(r.ed_lead_cis_p, x["min_p"])
        if not ok:
            bad.append((r.record_key, t[:40]))
    add("I22", "official lead vs allpairs: edqtl_lead_official_vs_allpairs class (and P values to 3 s.f. where they differ), ed_lead_cis (rsID-tie-broken), its ties and P "
               "== re-derived from results/stageB/edqtl_cis_<tissue>.tsv (identity rsID + b38 position), all 883", bad)
    # I23 core bridges: every role's rsID from its source; r2 re-computed from the .bed genotypes; headline H4
    bad = []
    bed, bunc, dmb = C["bed"], C["bunc"], C["bun_dumbbell"]
    for s, b in B.groupby("editing_site"):
        k = b.headline_record.iloc[0]
        if k not in keys:
            bad.append((s, "headline record")); continue
        r = Ri.loc[k]
        pr = bunc[(bunc.record_key == k) & (bunc.analysis == "edQTL_vs_BUN") & bunc.input.str.startswith("primary")]
        dm = dmb[dmb.gene == r.gene_v2]
        want = {OFFICIAL: r.edqtl_lead_official_rsid, ROLE_AP_CIS: r.ed_lead_cis, ROLE_AP_MERGED: r.ed_lead_merged, "eGFR lead (coloc input)": r.out_lead,
                "top shared-variant SNP": r.top_snp_H4, "BUN test variant (BUN P at the eGFR regional lead; scripts/31)": dm.rsid.iloc[0] if len(dm) == 1 else "?",
                "BUN lead (edQTL x BUN coloc input, P2.4)": pr.lead2.iloc[0] if len(pr) == 1 else "?", "gene-MR representative": r.mr_rep_rsid}
        got = {}
        for x in b.itertuples():
            base = next((x.role[: -len(sfx)] for sfx in (NOT_OFF, EQ_OFF) if x.role.endswith(sfx)), x.role)
            got.setdefault(base, []).append(x.rsid)
        if set(got) != set(want) or any(len(v) != 1 or v[0] != want[kk] for kk, v in got.items()):
            bad.append((s, "role rsIDs")); continue
        if any(abs(_f(h) - round(float(r.H4_1e5), 3)) > 1e-9 for h in b.headline_H4_default):
            bad.append((s, "headline_H4_default"))
        chrom = s.split("_")[0].replace("chr", "")
        refs = {"r2_with_official_edQTL_lead": want[OFFICIAL], "r2_with_allpairs_min_P_all_cis": want[ROLE_AP_CIS],
                "r2_with_allpairs_min_P_coloc_input": want[ROLE_AP_MERGED], "r2_with_eGFR_lead": want["eGFR lead (coloc input)"],
                "r2_with_BUN_lead": want["BUN lead (edQTL x BUN coloc input, P2.4)"]}
        inpan = dict(zip(b.rsid, b.in_1000G_EUR_panel == "True"))
        for x in b.itertuples():
            for col, ref in refs.items():
                cell = getattr(x, col)
                both = inpan.get(ref, False) and inpan.get(x.rsid, False)
                if cell.startswith("not computable"):
                    if both:
                        bad.append((s, x.rsid, col, "labelled not computable but both variants are in the panel"))
                    continue
                v = bed.r2(chrom, ref, x.rsid)
                if not both or v is None or abs(round(v, 3) - _f(cell)) > 5e-4 + 1e-9:
                    bad.append((s, x.rsid, col, cell, None if v is None else round(v, 4)))
    add("I23", "core bridges VALUES: each role's rsID == its source (records' official / allpairs / coloc-input / eGFR / top-SNP / gene-MR leads, scripts/31 BUN test "
               "variant, P2.4 BUN window lead); headline H4 == record H4 (3 dp); every numeric r2 == r2 re-computed from the 1000G .bed genotypes by an "
               "independent reader (|d| <= 5e-4, 3-dp rounding); 'not computable' only when a variant is outside the panel", bad)
    # I24 axes Phase 2 columns re-aggregated from the records
    bad = []
    sm = R[R.tier_1e5.isin(["Strong", "Moderate"])]
    grp = {g: d for g, d in sm.groupby(["gene_unit", "outcome"])}
    for a in A.itertuples():
        d = grp.get((a.gene_unit, a.outcome))
        if d is None or a.representative_record not in keys:
            bad.append((a.gene_unit, a.outcome, "pair / representative")); continue
        rep = Ri.loc[a.representative_record]
        cs = set(d.coding_screen)
        mc = next((lab + (" [not all records screened]" if NS in cs else "") for lab in
                   ("host-gene coding proxy (r2>=0.8)", "neighbor-gene coding proxy (r2>=0.8)", "screened: no coding proxy at r2>=0.8") if lab in cs), NS)
        div = sorted(f"{k}: {q}" for k, q in zip(d.record_key, d.coding_screen_role_qualifier) if q.startswith(CQ_MR_ONLY))
        rn = (" || ".join(div) if div else
              (CQ_AGREE + " (every P2.2-screened S/M record of the pair)") if (d.coding_screen_source == CODING_SRC_P22).any() else NS)

        def agg(col, skip):
            got = [f"{k}: {v}" for k, v in sorted(zip(d.record_key, d[col])) if v != skip]
            return " || ".join(got) if got else skip
        chk = {"S_calib_status": a.S_calib_status == rep.calib_status, "S_calib_tier_default": a.S_calib_tier_default == rep.tier_1e5_cal,
               "S_calib_tier_conservative": a.S_calib_tier_conservative == rep.tier_1e6_cal, "M_coding_screen": a.M_coding_screen == mc,
               "M_coding_screen_role_note": a.M_coding_screen_role_note == rn,
               "M_kidney_editing_s12v3": a.M_kidney_editing_s12v3 == agg("kidney_editing_s12v3", S12_OUT),
               "M_kidney_competing_expression": a.M_kidney_competing_expression == agg("kidney_competing_expression", NS),
               "S_H4_default": abs(_f(a.S_H4_default) - round(float(rep.H4_1e5), 3)) < 1e-9}
        if a.V_BUN.startswith("P2.4"):
            mk = re.search(r" on (\S+): H4 ([0-9.]+)/([0-9.]+) \((\w+)/(\w+)\)", a.V_BUN)
            br = Ri.loc[mk.group(1)] if mk and mk.group(1) in keys else None
            chk["V_BUN"] = br is not None and mk.group(2) == f"{float(br.bun_edqtl_H4_1e5):.3f}" and mk.group(3) == f"{float(br.bun_edqtl_H4_1e6):.3f}" \
                and mk.group(4) == br.bun_edqtl_tier_1e5 and mk.group(5) == br.bun_edqtl_tier_1e6 and br.gene_unit == a.gene_unit
        if a.S_susie_status.startswith("P2.4"):
            mk = re.search(r" on (\S+): ", a.S_susie_status)
            sr = Ri.loc[mk.group(1)] if mk and mk.group(1) in keys else None
            chk["S_susie_status"] = sr is not None and sr.gene_unit == a.gene_unit and sr.susie_resolved.split(" | ")[0] in a.S_susie_status and \
                (not sr.susie_H4_1e5 or f"PP.H4 {float(sr.susie_H4_1e5):.3f}/{float(sr.susie_H4_1e6):.3f}" in a.S_susie_status)
        bad += [(a.gene_unit, a.outcome, c) for c, ok in chk.items() if not ok]
    add("I24", "axes Phase 2 VALUES re-aggregated from the records: calibration of the representative record, M_coding_screen (coloc-side labels, host > neighbor > "
               "negative) and its role note, S12 v3 and competing-expression aggregates, S_H4_default, V_BUN and S_susie_status numbers of the named core record", bad)
    return res
