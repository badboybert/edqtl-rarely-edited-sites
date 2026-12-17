# Author: Bertrand Chin-Ming Tan
# 02_extract_b.py - per tissue: significant editing sites, host gene, eQTL slope of the edQTL lead on the host gene, and the
# editing-expression relation b across samples under four transformation variants. Read-only on project data.
# Resumable: one checkpoint per tissue in ckpt/<Tissue>.pairs.tsv (+ .meta.json); finished tissues are skipped. Log: logs/02_extract.log
# Run: python -I scripts/02_extract_b.py
import os, sys, gzip, json, tarfile, time, re
import numpy as np, pandas as pd
from scipy.stats import rankdata, norm
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))
assert os.path.isdir(os.path.join(ROOT, "registry")), ROOT
CK = os.path.join(HERE, "ckpt"); LOG = open(os.path.join(HERE, "logs", "02_extract.log"), "a")
def say(*a):
    m = time.strftime("[%Y-%m-%d %H:%M:%S] ") + " ".join(map(str, a)); print(m, flush=True); LOG.write(m + "\n"); LOG.flush()
TISSUES = ["Adipose-Subcutaneous", "Adipose-Visceral-Omentum", "Artery-Aorta", "Artery-Tibial", "Heart-Atrial-Appendage", "Heart-Left-Ventricle", "Liver", "Pancreas", "Whole-Blood"]
T9 = os.path.join(ROOT, "results", "phase4", "t9_measurement", "downloads")
def tpm_path(t):
    fn = "gene_tpm_2017-06-05_v8_%s.gct.gz" % t.lower().replace("-", "_")
    for d in (os.path.join(HERE, "downloads"), T9):
        if os.path.exists(os.path.join(d, fn)): return os.path.join(d, fn)
    raise FileNotFoundError(fn)
TAR = os.path.join(ROOT, "data", "edqtl", "phenotype_matrices.SUBSET-editing-levels-only.DO-NOT-USE-for-presence-absence.tar")
WIN = ("chr16", 3658000, 3718000); TRAP1 = "ENSG00000126602"
MIN_N = 30

# ---------- host annotations ----------
hv = pd.read_csv(os.path.join(ROOT, "results", "phase2", "p48_rederive", "site_host_v3_allsites.tsv"), sep="\t", dtype=str, keep_default_na=False)
HOST3 = {r.editing_site: (r.host_status_v3, r.host_v3_gene_id_versionless, r.edited_strand) for r in hv.itertuples()}
reg = pd.read_csv(os.path.join(ROOT, "registry", "coloc_records.tsv"), sep="\t", dtype=str, keep_default_na=False)
_chk = reg.drop_duplicates("editing_site")
_bad = [(r.editing_site, r.gene_id, HOST3.get(r.editing_site)) for r in _chk.itertuples() if r.host_status == "host" and HOST3.get(r.editing_site, ("", "", ""))[1] != r.gene_id]
say("registry sites %d; registry host != all-sites host v3 at %d sites" % (len(_chk), len(_bad)), _bad[:5])
REGHOST = {r.editing_site: (r.host_status, r.gene_id, r.edited_strand) for r in _chk.itertuples()}
genes = {}
with gzip.open(os.path.join(ROOT, "data", "gencode.v26.genes.gtf.gz"), "rt") as f:
    for ln in f:
        if ln.startswith("#"): continue
        p = ln.split("\t")
        if p[2] != "gene": continue
        gid = re.search(r'gene_id "([^"]+)"', p[8]).group(1).split(".")[0]
        genes.setdefault(p[0], []).append((int(p[3]), int(p[4]), gid, p[6]))
GEN = {c: (np.array([g[0] for g in v]), np.array([g[1] for g in v]), [g[2] for g in v]) for c, v in genes.items()}
def host_of(site):
    """Rule. (1) registry site: registry gene_id if host_status == host (strand-aware). (2) site in the project's all-sites host v3 table
    (edited strand from the reference base): its host if status == host, otherwise no host. (3) any other site: the gene-level GENCODE v26
    record spanning the site if exactly ONE gene of either strand spans it (strand-unaware, because the edited strand is unknown); otherwise none."""
    if site in REGHOST:
        s = REGHOST[site]; return (s[1] if s[0] == "host" else ""), "registry", s[2]
    if site in HOST3:
        s = HOST3[site]; return (s[1] if s[0] == "host" else ""), "host_v3_allsites", s[2]
    c, p = site.split("_"); p = int(p)
    if c not in GEN: return "", "gtf_unique_span", ""
    S, E, G = GEN[c]; ix = np.where((S <= p) & (E >= p))[0]
    return (G[ix[0]] if len(ix) == 1 else ""), "gtf_unique_span", ""

def INT(x):
    r = rankdata(x, method="average"); return norm.ppf((r - 0.375) / (len(x) + 0.25))
def logit_off(p, eps=0.01):
    q = (p + eps) / (1 + 2 * eps); return np.log(q / (1 - q))
def corr(e, x):
    n = len(e)
    if n < MIN_N or np.std(e) == 0 or np.std(x) == 0: return np.nan, np.nan, n
    r = float(np.corrcoef(e, x)[0, 1]); return r, float(np.sqrt((1 - r * r) / (n - 2))), n

def run(t):
    out = os.path.join(CK, t + ".pairs.tsv")
    if os.path.exists(out) and os.path.exists(out.replace(".pairs.tsv", ".meta.json")):
        say(t, "checkpoint found, skipped"); return
    ed = pd.read_csv(os.path.join(ROOT, "data", "edqtl", "extracted", t + ".edsite.txt.gz"), sep="\t", dtype=str, keep_default_na=False)
    assert ed.gene_id.is_unique
    sg = pd.read_csv(os.path.join(ROOT, "data", "edqtl", "extracted", t + ".signif_variant_site_pairs.txt.gz"), sep="\t", dtype=str, usecols=["variant_id", "gene_id"])
    sigsites = set(sg.gene_id)
    ed["significant"] = ed.gene_id.isin(sigsites)
    k = set(zip(sg.variant_id, sg.gene_id)); s = ed[ed.significant]
    n_lead_in = sum((v, g) in k for v, g in zip(s.variant_id, s.gene_id))
    hh = [host_of(x) for x in ed.gene_id]
    ed["host"] = [h[0] for h in hh]; ed["host_source"] = [h[1] for h in hh]; ed["edited_strand"] = [h[2] for h in hh]
    pos = ed.gene_start.astype(int)
    ed["in_trap1_window"] = (ed.gene_chr == WIN[0]) & (pos >= WIN[1]) & (pos <= WIN[2])
    regT = reg[reg.tissue == t]
    ed["in_registry_tissue"] = ed.gene_id.isin(set(regT.editing_site))
    eq = pd.read_csv(os.path.join(ROOT, "data", "eqtl_sqtl", "GTEx_Analysis_v8_eQTL", t.replace("-", "_") + ".v8.signif_variant_gene_pairs.txt.gz"), sep="\t", dtype=str,
                     usecols=["variant_id", "gene_id", "maf", "pval_nominal", "slope", "slope_se"])
    eq["gid"] = eq.gene_id.str.split(".").str[0]
    n_trap1_eqtl = int((eq.gid == TRAP1).sum())
    tr = eq[eq.gid == TRAP1]
    trap1_min_abs = float(tr.slope.astype(float).abs().min()) if len(tr) else float("nan")
    eq = eq[eq.variant_id.isin(set(ed.variant_id))]
    EQ = {(r.variant_id, r.gid): (r.slope, r.slope_se, r.pval_nominal, r.maf) for r in eq.itertuples()}
    e4 = [EQ.get((v, h), ("", "", "", "")) if h else ("", "", "", "") for v, h in zip(ed.variant_id, ed.host)]
    ed["eqtl_slope"] = [x[0] for x in e4]; ed["eqtl_se"] = [x[1] for x in e4]; ed["eqtl_p"] = [x[2] for x in e4]; ed["eqtl_maf"] = [x[3] for x in e4]
    ed["lead_is_host_eqtl"] = ed.eqtl_slope != ""
    keep = ed[(ed.significant & ed.lead_is_host_eqtl) | (ed.in_trap1_window) | ed.in_registry_tissue].copy()
    need = {}
    for sgid in keep.gene_id:
        c, p = sgid.split("_"); need["%s_%d" % (c, int(p) - 1)] = sgid
    alled0 = set(ed.gene_id)
    tf = tarfile.open(TAR); mem = tf.getmember(t + ".20cov.60samps.txt.gz")
    rows = {}; n_rows = 0; n_m1 = 0; n_0 = 0
    with gzip.open(tf.extractfile(mem), "rt") as f:
        cols = f.readline().rstrip("\n").split("\t")[1:]
        for ln in f:
            sid = ln[:ln.index("\t")]; n_rows += 1
            c, p = sid.split("_")
            n_m1 += ("%s_%d" % (c, int(p) + 1)) in alled0; n_0 += sid in alled0
            if sid in need:
                assert need[sid] not in rows
                rows[need[sid]] = np.array([np.nan if v == "NA" else float(v) for v in ln.rstrip("\n").split("\t")[1:]])
    assert n_m1 > 0.7 * len(ed) and n_m1 > 3 * n_0, (t, n_rows, n_m1, n_0)   # offset derived per tissue, not assumed
    hosts = (set(keep.host) - {""}) | {TRAP1}
    tp = {}
    with gzip.open(tpm_path(t), "rt") as f:
        f.readline(); f.readline(); h = f.readline().rstrip("\n").split("\t")
        ni = h.index("Name"); first = h.index("Description") + 1; tcols = h[first:]
        for ln in f:
            name = ln.split("\t", ni + 1)[ni]
            g = name.split(".")[0]
            if g in hosts:
                if "_PAR_Y" in name: continue
                assert g not in tp, g
                tp[g] = np.array(ln.rstrip("\n").split("\t")[first:], dtype=float)
    assert len(set(cols)) == len(cols) and len(set(tcols)) == len(tcols)
    tix = {c: i for i, c in enumerate(tcols)}
    common = [c for c in cols if c in tix]
    cix = {c: i for i, c in enumerate(cols)}
    ci = np.array([cix[c] for c in common]); ti = np.array([tix[c] for c in common])
    recs = []
    for r in keep.itertuples():
        d = dict(tissue=t, site=r.gene_id, lead=r.variant_id, significant=r.significant, qval=r.qval, edqtl_slope=r.slope, edqtl_se=r.slope_se, edqtl_p=r.pval_nominal,
                 edqtl_maf=r.maf, ref_factor=r.ref_factor, host=r.host, host_source=r.host_source, edited_strand=r.edited_strand, in_trap1_window=r.in_trap1_window,
                 lead_is_host_eqtl=r.lead_is_host_eqtl, eqtl_slope=r.eqtl_slope, eqtl_se=r.eqtl_se, eqtl_p=r.eqtl_p, eqtl_maf=r.eqtl_maf,
                 in_matrix=r.gene_id in rows, n_matrix_samples=len(cols), n_common_samples=len(common))
        g = r.host if r.host else (TRAP1 if r.in_trap1_window else "")
        d["expr_gene_used"] = g
        if r.gene_id in rows:
            v = rows[r.gene_id]; m = v[~np.isnan(v)]
            d.update(n_measured=len(m), median_ratio=np.median(m) if len(m) else np.nan, mean_ratio=m.mean() if len(m) else np.nan,
                     frac_zero=(m == 0).mean() if len(m) else np.nan, sd_ratio=m.std() if len(m) else np.nan)
            if g in tp:
                e = v[ci]; x = tp[g][ti]; ok = ~np.isnan(e)
                d["host_tpm_median"] = float(np.median(x)); d["n_measured_common"] = int(ok.sum())
                if ok.sum() >= MIN_N:
                    em, xm = e[ok], x[ok]
                    ef = np.where(ok, e, em.mean())
                    var = dict(V1=(INT(em), INT(xm)), V2=(logit_off(em), np.log2(xm + 1)), V3=(INT(ef), INT(x)), V4=(logit_off(ef), np.log2(x + 1)))
                    for name, (ee, xx) in var.items():
                        b, se, n = corr(ee, xx); d["b_" + name] = b; d["se_" + name] = se; d["n_" + name] = n
        recs.append(d)
    df = pd.DataFrame(recs)
    with open(out + ".tmp", "w", newline="") as f:
        f.write("# Author: Bertrand Chin-Ming Tan\n"); df.to_csv(f, sep="\t", index=False)
    os.replace(out + ".tmp", out)
    sig = ed[ed.significant]
    meta = dict(tissue=t, n_edsite=len(ed), n_significant_sites=len(sig), n_sig_lead_in_signif_pairs=int(n_lead_in),
                sig_by_host_source=sig.host_source.value_counts().to_dict(),
                sig_with_host_by_source=sig[sig.host != ""].host_source.value_counts().to_dict(),
                n_sig_lead_is_host_eqtl=int(sig.lead_is_host_eqtl.sum()), matrix_rows=n_rows, matrix_rows_matching_plus1=int(n_m1), matrix_rows_matching_0=int(n_0),
                n_matrix_samples=len(cols), n_tpm_samples=len(tcols), n_common=len(common), n_signif_TRAP1_eqtl_variants=n_trap1_eqtl, min_abs_signif_TRAP1_eqtl_slope=trap1_min_abs,
                tpm_file=os.path.relpath(tpm_path(t), ROOT).replace("\\", "/"), kept_rows=len(df))
    json.dump(meta, open(out.replace(".pairs.tsv", ".meta.json"), "w"), indent=1)
    say(t, json.dumps(meta))

if __name__ == "__main__":
    for i, t in enumerate(TISSUES):
        say("tissue %d/%d: %s" % (i + 1, len(TISSUES), t)); run(t)
    say("all tissues done")
