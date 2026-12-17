# Author: Bertrand Chin-Ming Tan
# T12 Addition 8a (addition8/PLAN.md): editing QTLs at sites with no edited read. All 49 tissues.
# Run: python -X utf8 -I -u results/phase4/t12/addition8/10_8a.py
import os, sys, json, gzip, re, collections
import numpy as np, pandas as pd, openpyxl
A8 = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(A8, "..", "run"))
from common import *
HERE = A8; T12 = os.path.abspath(os.path.join(A8, "..")); R = {}
d = load_sites(); m = d[(d.in_matrix == 1) & d["median"].notna()].copy(); m["n_meas"] = m.n_samples - m.n_missing; m["n_edit"] = m.n_meas - m.n_zero
R["significant_records_with_matrix_row"] = len(m)
e = entering(d, "host_sa"); e["n_edit"] = (e.n_samples - e.n_missing) - e.n_zero
ref_all = strip(share_ci(units(e[e.stratum == "median_zero"], ["host", "tissue"]))); R["reference_all_rarely_edited_entering_pairs_49_tissues"] = ref_all | dict(pairs=int((e.stratum == "median_zero").sum()), pairs_opposite=int(e[e.stratum == "median_zero"].opp.sum()))

# ---- published pairs: sites behind each pair (rule of Addition 3, sections 2 and 3) ----
src = open(os.path.join(T12, "run", "40_addition3.py"), encoding="utf-8").read(); TRAIT = eval(re.search(r"TRAIT = (\{.*?\})\ndef trait", src, re.S).group(1)); trait = lambda x: TRAIT.get(x, x)
wb = openpyxl.load_workbook(os.path.join(ROOT, "data", "edqtl", "M5.xlsx"), read_only=True); hdr = None; rr = []
for r in wb["edQTL_gwas_coloc"].iter_rows(values_only=True):
    if r[0] is None or str(r[0]).startswith("#"): continue
    if hdr is None: hdr = [str(x) for x in r]; continue
    rr.append(r)
ed = pd.DataFrame(rr, columns=hdr); ed["COLOC_h4"] = ed.COLOC_h4.astype(float); ed["trait"] = ed.GWAS_trait.map(trait); ed["gene_name"] = ed.gene_name.astype(str); P = ed[ed.COLOC_h4 >= 0.9].copy(); assert len(P) == 1974
sym = collections.defaultdict(set)
with gzip.open(os.path.join(ROOT, "data", "gencode.v26.genes.gtf.gz"), "rt") as f:
    for ln in f:
        if ln.startswith("#"): continue
        p = ln.split("\t")
        if p[2] == "gene" and "_PAR_Y" not in p[8]: sym[re.search(r'gene_name "([^"]+)"', p[8]).group(1)].add(re.search(r'gene_id "([^"]+)"', p[8]).group(1).split(".")[0])
d["assessable"] = (d.host_sa != "") & d.host_sa_eqtl_slope.notna() & (d.in_matrix == 1) & d["median"].notna() & (d.edqtl_slope != 0) & (d.host_sa_eqtl_slope != 0)
d["profile"] = d.assessable & (d["median"] == 0) & (np.sign(d.edqtl_slope) != np.sign(d.host_sa_eqtl_slope))
by = {k: g for k, g in d[d.host_sa != ""].groupby(["tissue", "host_sa"])}; P["tissue_ed"] = P.tissue.astype(str).str.replace("_", "-")
want = collections.defaultdict(set)
for r in P.itertuples(): want[r.tissue_ed].add(str(r.ref_SNP))
SV = collections.defaultdict(set)
for t, w in want.items():
    with gzip.open(os.path.join(ROOT, "data", "edqtl", "extracted", t + ".signif_variant_site_pairs.txt.gz"), "rt") as f:
        h = f.readline().rstrip("\n").split("\t"); a, b = h.index("variant_id"), h.index("gene_id")
        for ln in f:
            p = ln.split("\t"); v = p[a].split("_"); k = v[0][3:] + "_" + v[1]
            if k in w: SV[(t, k)].add(p[b])
U = collections.defaultdict(dict)
for r in P.itertuples():
    g = r.gene_name
    if re.match(r"^chr[0-9XYM]+_[0-9]+$", g): continue
    ids = sym.get(g, set())
    if len(ids) != 1: continue
    S_ = by.get((r.tissue_ed, next(iter(ids))))
    if S_ is None: continue
    hit = S_[S_.site.isin(SV.get((r.tissue_ed, str(r.ref_SNP)), set()))]; S_ = hit if len(hit) else S_
    for s in S_[S_.assessable].itertuples(): U[(g, r.trait)][(s.tissue, s.site)] = bool(s.profile)
units_ = {k: v for k, v in U.items() if v}; cons = {k: v for k, v in units_.items() if all(v.values())}
FV = json.load(open(os.path.join(T12, "draft", "facts_t12_v3.json"), encoding="utf-8")); assert len(units_) == int(FV["pub_units_assessable"]["value"]) and len(cons) == int(FV["pub_units_profile"]["value"]), (len(units_), len(cons))
# ---- the screen's 56 tests ----
reg = pd.read_csv(os.path.join(ROOT, "registry", "coloc_records.tsv"), sep="\t", dtype=str, keep_default_na=False, comment="#"); sup = reg[reg.tier_1e5.isin(["Strong", "Moderate"])]
dk = d.set_index(["tissue", "site"]); t56 = [(r.tissue, r.editing_site) for r in sup.itertuples() if (r.tissue, r.editing_site) in dk.index and bool(dk.loc[(r.tissue, r.editing_site)].profile)]; assert len(t56) == 56, len(t56)

def block(name, mask_m, mask_e):
    x = m[mask_m]; y = e[mask_e]; o = dict(records=len(x), distinct_coordinates=int(x.site.nunique()), records_with_host=int((x.host_sa != "").sum()), distinct_host_genes=int(x[x.host_sa != ""].host_sa.nunique()),
                                           tissues_with_a_record=int(x.tissue.nunique()), entering_pairs=len(y), entering_pairs_opposite=int(y.opp.sum()), entering_host_genes_distinct=int(y.host.nunique()))
    u = units(y, ["host", "tissue"]); o["host_genes_within_tissue"] = strip(share_ci(u)); o["ties_dropped"] = int(u.attrs["ties"])
    pp = y[["block"]].copy(); pp["vote"] = y.opp.values; o["pairs"] = strip(share_ci(pp))
    hg = o["host_genes_within_tissue"]; o["label"] = "TOO FEW" if hg["n"] < MINN else ("INVERSE WITHOUT EDITED READS" if hg["share"] >= 0.90 else "label not met")
    bt = []
    for t, xt in x.groupby("tissue"):
        yt = y[y.tissue == t]; ut = units(yt, ["host", "tissue"]) if len(yt) else None
        bt.append(dict(tissue=t, records=len(xt), entering_pairs=len(yt), pairs_opposite=int(yt.opp.sum()), host_genes=(0 if ut is None else len(ut)), host_genes_opposite=(0 if ut is None else int(ut.vote.sum()))))
    pd.DataFrame(bt).to_csv(os.path.join(A8, "8a_by_tissue_%s.tsv" % name), sep="\t", index=False); o["tissues_listed"] = len(bt)
    S0 = set(zip(x.tissue, x.site))
    o["published_pairs_with_pattern"] = len(cons); o["published_pairs_every_site_such_a_record"] = sum(1 for v in cons.values() if all(k in S0 for k in v)); o["published_pairs_one_or_more_sites_such_a_record"] = sum(1 for v in cons.values() if any(k in S0 for k in v))
    o["published_pairs_listed"] = sorted("%s|%s" % k for k, v in cons.items() if all(s in S0 for s in v))[:400]
    o["screen_tests_with_pattern"] = len(t56); o["screen_tests_at_such_a_record"] = sum(1 for k in t56 if k in S0)
    y[["tissue", "site", "host", "lead", "edqtl_slope", "host_sa_eqtl_slope", "opp", "n_samples", "n_missing", "n_zero", "n_edit"]].to_csv(os.path.join(A8, "8a_entering_pairs_%s.tsv" % name), sep="\t", index=False)
    return o
R["no_edited_read"] = block("no_edited_read", m.n_edit == 0, e.n_edit == 0)
R["at_most_three_samples_with_an_edited_read"] = block("at_most_three", m.n_edit <= 3, e.n_edit <= 3)
R["one_to_three_samples_with_an_edited_read"] = block("one_to_three", (m.n_edit >= 1) & (m.n_edit <= 3), (e.n_edit >= 1) & (e.n_edit <= 3))
dflt = lambda o: o.item() if hasattr(o, "item") else str(o)
json.dump(R, open(os.path.join(A8, "results_8a.json"), "w"), indent=1, default=dflt)
for k in ["no_edited_read", "at_most_three_samples_with_an_edited_read", "one_to_three_samples_with_an_edited_read"]:
    o = R[k]; print(k, {a: b for a, b in o.items() if a not in ("published_pairs_listed", "host_genes_within_tissue", "pairs")}); print("   host genes", fmt(o["host_genes_within_tissue"]), "| pairs", fmt(o["pairs"]))
print("reference", fmt(ref_all), R["reference_all_rarely_edited_entering_pairs_49_tissues"]["pairs_opposite"], R["reference_all_rarely_edited_entering_pairs_49_tissues"]["pairs"])
