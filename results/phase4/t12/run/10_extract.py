# Author: Bertrand Chin-Ming Tan
# T12 extraction (first analysis, Python). One pass per tissue over the raw GTEx files; writes the tables every T12 analysis reads.
# Host: strand-aware host of results/phase4/t12/strand_step/site_host_v3_t12.tsv ONLY (column host_sa). For the positive control
# (PLAN_COMMON C3) the T11 rule is also carried (column host_t11: existing 16,590-site table, else the single spanning gene).
# Resumable: one checkpoint per tissue in ext/<Tissue>.sites.tsv (+ .nonhost.tsv, .done.json); finished tissues are skipped.
# Run: python -X utf8 -I -u results/phase4/t12/run/10_extract.py
import os, sys, gzip, json, tarfile, time, re
import numpy as np
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))
EXT = os.path.join(HERE, "ext"); os.makedirs(EXT, exist_ok=True)
LOG = open(os.path.join(HERE, "10_extract.log"), "a", encoding="utf-8")
def say(*a):
    s = time.strftime("%H:%M:%S ") + " ".join(str(x) for x in a); print(s, flush=True); LOG.write(s + "\n"); LOG.flush()
NINE = ["Adipose-Subcutaneous", "Adipose-Visceral-Omentum", "Artery-Aorta", "Artery-Tibial", "Heart-Atrial-Appendage",
        "Heart-Left-Ventricle", "Liver", "Pancreas", "Whole-Blood"]
EX = os.path.join(ROOT, "data", "edqtl", "extracted")
MTAR = os.path.join(ROOT, "data", "edqtl", "phenotype_matrices.SUBSET-editing-levels-only.DO-NOT-USE-for-presence-absence.tar")
ETAR = os.path.join(ROOT, "data", "eqtl_sqtl", "GTEx_Analysis_v8_eQTL.tar")
TPMDIRS = [os.path.join(ROOT, "results", "phase4", "t9_measurement", "downloads"), os.path.join(ROOT, "results", "phase4", "t11", "A2_expression_adjustment", "downloads")]
MIN_NZ = 10   # Addition 2 (b): minimum non-zero samples with TPM

tissues = sorted(f[:-len(".edsite.txt.gz")] for f in os.listdir(EX) if f.endswith(".edsite.txt.gz")); assert len(tissues) == 49
mt = tarfile.open(MTAR); MN = {m.name for m in mt.getmembers()}
et = tarfile.open(ETAR)
ENORM = {n.split("/")[-1][:-len(".v8.signif_variant_gene_pairs.txt.gz")].replace("-", "").replace("_", "").lower(): n
         for n in et.getnames() if n.endswith(".v8.signif_variant_gene_pairs.txt.gz")}
assert len(ENORM) == 49

# ---- host table (strand step) ----
H = {}
with open(os.path.join(ROOT, "results", "phase4", "t12", "strand_step", "site_host_v3_t12.tsv"), encoding="utf-8") as f:
    h = f.readline().rstrip("\n").split("\t"); ix = {c: i for i, c in enumerate(h)}
    for ln in f:
        p = ln.rstrip("\n").split("\t")
        H[p[ix["editing_site"]]] = (p[ix["host_status_v3"]], p[ix["host_v3_gene_id_versionless"]], p[ix["site_location"]], p[ix["site_location_detail"]],
                                    p[ix["span_gene_ids"]], p[ix["in_existing_table"]], p[ix["edited_strand"]])
say("host table rows", len(H))
genes = {}
with gzip.open(os.path.join(ROOT, "data", "gencode.v26.genes.gtf.gz"), "rt") as f:
    for ln in f:
        if ln.startswith("#"): continue
        p = ln.split("\t")
        if p[2] != "gene": continue
        genes.setdefault(p[0], []).append((int(p[3]), int(p[4]), re.search(r'gene_id "([^"]+)"', p[8]).group(1).split(".")[0]))
GEN = {c: (np.array([g[0] for g in v]), np.array([g[1] for g in v]), [g[2] for g in v]) for c, v in genes.items()}
def unique_span(site):
    c, p = site.split("_"); p = int(p)
    if c not in GEN: return ""
    S, E, G = GEN[c]; i = np.where((S <= p) & (E >= p))[0]
    return G[i[0]] if len(i) == 1 else ""

def tpm_for(t, want):
    fn = "gene_tpm_2017-06-05_v8_%s.gct.gz" % t.lower().replace("-", "_")
    p = [os.path.join(d, fn) for d in TPMDIRS if os.path.exists(os.path.join(d, fn))]
    assert p, "no TPM file for " + t
    out = {}
    with gzip.open(p[0], "rt") as f:
        f.readline(); f.readline(); cols = f.readline().rstrip("\n").split("\t"); assert cols[1] == "Name"
        for ln in f:
            a = ln.split("\t", 3); g = a[1].split(".")[0]
            if g in want and "_PAR_Y" not in a[1]: out[g] = np.array(a[3].rstrip("\n").split("\t"), dtype=float)
    return cols[3:], out

def run(t):
    done = os.path.join(EXT, t + ".done.json")
    if os.path.exists(done): say(t, "checkpoint found, skipped"); return
    t0 = time.time(); nine = t in NINE
    ed = {}
    with gzip.open(os.path.join(EX, t + ".edsite.txt.gz"), "rt") as f:
        h = f.readline().rstrip("\n").split("\t"); a, b, c, d = h.index("gene_id"), h.index("variant_id"), h.index("tss_distance"), h.index("slope")
        for ln in f:
            p = ln.rstrip("\n").split("\t"); ed[p[a]] = (p[b], p[c], p[d])
    sig = set()
    with gzip.open(os.path.join(EX, t + ".signif_variant_site_pairs.txt.gz"), "rt") as f:
        g = f.readline().rstrip("\n").split("\t").index("gene_id")
        for ln in f: sig.add(ln.split("\t")[g])
    leads = {ed[s][0] for s in sig}
    EQ = {}
    with gzip.open(et.extractfile(ENORM[t.replace("-", "").replace("_", "").lower()]), "rt") as f:
        h = f.readline().rstrip("\n").split("\t"); v, g, sl = h.index("variant_id"), h.index("gene_id"), h.index("slope")
        for ln in f:
            p = ln.rstrip("\n").split("\t")
            if p[v] in leads: EQ.setdefault(p[v], {})[p[g].split(".")[0]] = p[sl]
    # matrix
    mn = t + ".20cov.60samps.txt.gz"; assert mn in MN
    want_hosts = set()
    for s in sig:
        hs = H.get(s)
        if hs and hs[0] == "host" and hs[1] in EQ.get(ed[s][0], {}): want_hosts.add(hs[1])
    tcols, TP = (tpm_for(t, want_hosts) if nine else ([], {}))
    M = {}; RHO = {}
    with gzip.open(mt.extractfile(mn), "rt") as f:
        mcols = f.readline().rstrip("\n").split("\t")[1:]
        if nine:
            pos = {c: i for i, c in enumerate(tcols)}; assert all(c in pos for c in mcols), "matrix sample without TPM column"
            tix = np.array([pos[c] for c in mcols])
        for ln in f:
            sid, rest = ln.split("\t", 1); c, p = sid.rsplit("_", 1); key = "%s_%d" % (c, int(p) + 1)
            if key not in sig: continue
            vals = rest.rstrip("\n").split("\t"); x = np.array([float(z) if z != "NA" else np.nan for z in vals]); ok = ~np.isnan(x)
            M[key] = (len(vals), int((~ok).sum()), int((x[ok] == 0).sum()), float(np.median(x[ok])) if ok.any() else float("nan"))
            if nine:
                hs = H.get(key)
                if hs and hs[0] == "host" and hs[1] in TP:
                    nz = ok & (x > 0); n = int(nz.sum())
                    if n >= 3:
                        tp = TP[hs[1]][tix][nz]; xr = x[nz]
                        r = spearmanr(xr, tp).statistic if (np.std(xr) > 0 and np.std(tp) > 0) else float("nan")
                    else: r = float("nan")
                    RHO[key] = (n, r)
    n_rows = 0; n_nh = 0
    with open(os.path.join(EXT, t + ".sites.tsv"), "w", encoding="utf-8", newline="\n") as o, open(os.path.join(EXT, t + ".nonhost.tsv"), "w", encoding="utf-8", newline="\n") as o2:
        o.write("tissue\tsite\tlead\tlead_dist\tedqtl_slope\thost_status\thost_sa\thost_sa_eqtl_slope\thost_t11\thost_t11_eqtl_slope\tin_existing_table\tedited_strand\tregion\tregion_detail\tin_matrix\tn_samples\tn_missing\tn_zero\tmedian\tn_nonzero_with_tpm\trho_nonzero_tpm\n")
        o2.write("tissue\tsite\tlead\tgene\teqtl_slope\tgene_spans_site\n")
        for s in sorted(sig):
            lead, dist, slope = ed[s]; hs = H[s]; eg = EQ.get(lead, {})
            hsa = hs[1] if hs[0] == "host" else ""
            ht = (hs[1] if hs[0] == "host" else "") if hs[5] == "Y" else unique_span(s)
            m = M.get(s); r = RHO.get(s, ("", ""))
            o.write("\t".join([t, s, lead, dist, slope, hs[0], hsa, eg.get(hsa, "") if hsa else "", ht, eg.get(ht, "") if ht else "", hs[5], hs[6], hs[2], hs[3],
                               "1" if m else "0"] + ([str(m[0]), str(m[1]), str(m[2]), repr(m[3])] if m else ["", "", "", ""]) + [str(r[0]), repr(r[1]) if r[1] != "" else ""]) + "\n")
            n_rows += 1
            if hsa and hsa in eg and m:
                sp = set(hs[4].split("+")) if hs[4] != "NA" else set()
                for g, sl in eg.items():
                    if g != hsa: o2.write("\t".join([t, s, lead, g, sl, "1" if g in sp else "0"]) + "\n"); n_nh += 1
    json.dump(dict(tissue=t, significant_sites=n_rows, nonhost_records=n_nh, matrix_samples=len(mcols), seconds=round(time.time() - t0, 1)), open(done, "w"))
    say(t, "sites", n_rows, "nonhost records", n_nh, "sec", round(time.time() - t0, 1))

if __name__ == "__main__":
    for i, t in enumerate(tissues):
        say("tissue %d/49 %s" % (i + 1, t)); run(t)
    # LD blocks for every lead of a significant site
    import bisect, collections
    leads = set()
    for t in tissues:
        with open(os.path.join(EXT, t + ".sites.tsv"), encoding="utf-8") as f:
            f.readline()
            for ln in f: leads.add(ln.split("\t", 3)[2])
    out = os.path.join(EXT, "lead_blocks.tsv")
    if not os.path.exists(out):
        lk = os.path.join(ROOT, "data", "phase2_downloads", "gtex_v8_lookup", "GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_838Indiv_Analysis_Freeze.lookup_table.txt.gz")
        b37 = {}; n = 0
        with gzip.open(lk, "rt") as f:
            hdr = f.readline().rstrip("\n").split("\t"); ib = hdr.index("variant_id_b37")
            for line in f:
                n += 1
                if n % 10_000_000 == 0: say("lookup lines", n, "found", len(b37))
                v = line.split("\t", 1)[0]
                if v in leads: b37[v] = line.rstrip("\n").split("\t")[ib]
        bed = collections.defaultdict(list)
        with open(os.path.join(ROOT, "data", "phase2_downloads", "ldetect_eur_blocks", "fourier_ls-all.bed")) as f:
            f.readline()
            for ln in f:
                p = ln.split()
                if len(p) == 3: bed[p[0]].append((int(p[1]), int(p[2])))
        st = {c: [x[0] for x in sorted(L)] for c, L in bed.items()}; bd = {c: sorted(L) for c, L in bed.items()}
        with open(out + ".tmp", "w", encoding="utf-8", newline="\n") as o:
            o.write("lead\tvariant_id_b37\tblock\n")
            for v in sorted(leads):
                b = b37.get(v, ""); blk = ""
                if b not in ("", "NA"):
                    p = b.split("_"); c = "chr" + p[0]; pos = int(p[1])
                    if c in st:
                        i = bisect.bisect_right(st[c], pos) - 1
                        if i >= 0 and bd[c][i][0] <= pos < bd[c][i][1]: blk = "%s:%d" % (c, bd[c][i][0])
                o.write("%s\t%s\t%s\n" % (v, b, blk or ("own:" + v)))
        os.replace(out + ".tmp", out)
    say("DONE")
