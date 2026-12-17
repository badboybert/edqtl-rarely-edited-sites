# Author: Bertrand Chin-Ming Tan
# T12 Addition 3 (addition3/PLAN.md). First analysis, Python.
# Run: python -X utf8 -I -u results/phase4/t12/run/40_addition3.py
import os, sys, json, gzip, re, collections
import numpy as np, pandas as pd, openpyxl
from scipy.stats import fisher_exact
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *
OUT = os.path.join(ROOT, "results", "phase4", "t12", "addition3"); R = {}
TRAIT = {"Amyotrophic-Lateral-Sclerosis-Discovery": "Amyotrophic lateral sclerosis", "Amyotrophic-Lateral-Sclerosis-Meta-Analysis": "Amyotrophic lateral sclerosis",
         "Asthma-European-Fixed-Effect": "Asthma", "Asthma-European-Random-Effect": "Asthma", "Asthma-Multiancestry-Fixed-Effect": "Asthma", "Asthma-Multiancestry-Random-Effect": "Asthma",
         "High-Density-Lipoprotein-GWAS-and-Metabochip": "HDL cholesterol", "High-Density-Lipoprotein-Metabochip": "HDL cholesterol",
         "Low-Density-Lipoprotein-GWAS-and-Metabochip": "LDL cholesterol", "Low-Density-Lipoprotein-Metabochip": "LDL cholesterol",
         "Total-Cholesterol-GWAS-and-Metabochip": "Total cholesterol", "Total-Cholesterol-Metabochip": "Total cholesterol",
         "Triglycerides-GWAS-and-Metabochip": "Triglycerides", "Triglycerides-Metabochip": "Triglycerides",
         "Rheumatoid-Arthritis-Asian": "Rheumatoid arthritis", "Rheumatoid-Arthritis-European": "Rheumatoid arthritis",
         "Schizophrenia-East-Asian": "Schizophrenia", "Schizophrenia-European": "Schizophrenia", "Schizophrenia-Transethnic": "Schizophrenia",
         "Type-1-Diabetes-Case-Control": "Type 1 diabetes", "Type-1-Diabetes-Meta-Analysis": "Type 1 diabetes"}
def trait(x): return TRAIT.get(x, x)
wb = openpyxl.load_workbook(os.path.join(ROOT, "data", "edqtl", "M5.xlsx"), read_only=True)
def sheet(name):
    hdr = None; rows = []
    for r in wb[name].iter_rows(values_only=True):
        if r[0] is None or str(r[0]).startswith("#"): continue
        if hdr is None: hdr = [str(x) for x in r]; continue
        rows.append(r)
    assert hdr == ["gene_name", "ref_SNP", "GWAS_trait", "tissue", "COLOC_h0", "COLOC_h1", "COLOC_h2", "COLOC_h3", "COLOC_h4"], hdr
    return pd.DataFrame(rows, columns=hdr)
ed = sheet("edQTL_gwas_coloc"); eq = sheet("eQTL_gwas_coloc")
for x in (ed, eq):
    x["COLOC_h4"] = x.COLOC_h4.astype(float); x["trait"] = x.GWAS_trait.map(trait); x["gene_name"] = x.gene_name.astype(str)
labels = sorted(ed.GWAS_trait.unique()); assert len(labels) == 42 and len(set(map(trait, labels))) == 30, (len(labels), len(set(map(trait, labels))))
P = ed[ed.COLOC_h4 >= 0.9].copy(); assert len(P) == 1974, len(P)
sym = collections.defaultdict(set)
with gzip.open(os.path.join(ROOT, "data", "gencode.v26.genes.gtf.gz"), "rt") as f:
    for ln in f:
        if ln.startswith("#"): continue
        p = ln.split("\t")
        if p[2] == "gene" and "_PAR_Y" not in p[8]:
            sym[re.search(r'gene_name "([^"]+)"', p[8]).group(1)].add(re.search(r'gene_id "([^"]+)"', p[8]).group(1).split(".")[0])
d = load_sites()
d["assessable"] = (d.host_sa != "") & d.host_sa_eqtl_slope.notna() & (d.in_matrix == 1) & d["median"].notna() & (d.edqtl_slope != 0) & (d.host_sa_eqtl_slope != 0)
d["profile"] = d.assessable & (d["median"] == 0) & (np.sign(d.edqtl_slope) != np.sign(d.host_sa_eqtl_slope))
by = {k: g for k, g in d[d.host_sa != ""].groupby(["tissue", "host_sa"])}
P["tissue_ed"] = P.tissue.astype(str).str.replace("_", "-"); assert set(P.tissue_ed) <= set(d.tissue), set(P.tissue_ed) - set(d.tissue)
# significant variant positions per (tissue, site) for the ref_SNP rule
want = collections.defaultdict(set)
for r in P.itertuples(): want[r.tissue_ed].add(str(r.ref_SNP))
SV = collections.defaultdict(set)
for t, w in want.items():
    with gzip.open(os.path.join(ROOT, "data", "edqtl", "extracted", t + ".signif_variant_site_pairs.txt.gz"), "rt") as f:
        h = f.readline().rstrip("\n").split("\t"); a, b = h.index("variant_id"), h.index("gene_id")
        for ln in f:
            p = ln.split("\t"); v = p[a].split("_"); k = v[0][3:] + "_" + v[1]
            if k in w: SV[(t, k)].add(p[b])
reason = collections.Counter(); via = collections.Counter(); U = collections.defaultdict(lambda: dict(sites={}, rows=0, assessable_rows=0)); allunits = set(); rowstat = []
for r in P.itertuples():
    g = r.gene_name; key = (g, r.trait); allunits.add(key)
    if re.match(r"^chr[0-9XYM]+_[0-9]+$", g): reason["gene_name is a site identifier (intergenic)"] += 1; rowstat.append("unassessable"); continue
    ids = sym.get(g, set())
    if not ids: reason["gene name not in GENCODE v26"] += 1; rowstat.append("unassessable"); continue
    if len(ids) > 1: reason["gene name ambiguous in GENCODE v26"] += 1; rowstat.append("unassessable"); continue
    gid = next(iter(ids)); S = by.get((r.tissue_ed, gid))
    if S is None: reason["no significant site with this strand-aware host in the tissue"] += 1; rowstat.append("unassessable"); continue
    hit = S[S.site.isin(SV.get((r.tissue_ed, str(r.ref_SNP)), set()))]
    if len(hit): S = hit; via["sites reached through ref_SNP"] += 1
    else: via["all sites of the gene"] += 1
    A = S[S.assessable]; u = U[key]; u["rows"] += 1
    if not len(A): reason["no assessable site (no matrix row, or lead not a host-gene eQTL)"] += 1; rowstat.append("unassessable"); continue
    u["assessable_rows"] += 1; rowstat.append("assessable")
    for s in A.itertuples(): u["sites"][(s.tissue, s.site)] = bool(s.profile)
P["row_status"] = rowstat
units = {k: v for k, v in U.items() if v["sites"]}
cons = {k for k, v in units.items() if all(v["sites"].values())}; anyp = {k for k, v in units.items() if any(v["sites"].values())}
n = len(units); share = len(cons) / n if n else float("nan")
R["rows_H4_ge_0.9"] = len(P); R["rows_assessable"] = int((P.row_status == "assessable").sum()); R["rows_unassessable"] = int((P.row_status != "assessable").sum())
R["unassessable_reasons_rows"] = dict(reason); R["site_rule_rows"] = dict(via)
R["units_all_from_1974_rows"] = len(allunits); R["units_assessable"] = n; R["units_unassessable"] = len(allunits) - n
R["units_with_profile_conservative"] = len(cons); R["share_conservative_of_assessable"] = share
R["units_with_profile_any_site"] = len(anyp); R["share_any_site_of_assessable"] = len(anyp) / n if n else float("nan")
R["lower_bound_over_all_units"] = len(cons) / len(allunits)
R["rows_in_units_with_profile_conservative"] = int(sum(units[k]["assessable_rows"] for k in cons))
R["wording_category"] = "TOO FEW" if n < MINN else ("a fifth or more" if share >= 0.20 else ("confined to a minority" if share < 0.10 else "no label (between 10% and 20%)"))
R["traits_distinct_in_sheet"] = 30; R["trait_labels_in_sheet"] = 42
R["traits_in_primary_set"] = int(P.trait.nunique()); R["traits_among_assessable_units"] = len({k[1] for k in units}); R["traits_among_units_with_profile"] = len({k[1] for k in cons})
R["host_genes_assessable"] = len({k[0] for k in units}); R["host_genes_with_profile"] = len({k[0] for k in cons})
R["sites_per_assessable_unit_median"] = float(np.median([len(v["sites"]) for v in units.values()])) if n else float("nan")
hl = pd.read_csv(os.path.join(OUT, "li_highlighted.tsv"), sep="\t", comment="#"); HG = sorted(set(hl.gene))
R["highlighted"] = {g: dict(units_in_1974_rows=sorted(k[1] for k in allunits if k[0] == g), assessable=sorted(k[1] for k in units if k[0] == g),
                            profile_conservative=sorted(k[1] for k in cons if k[0] == g), profile_any_site=sorted(k[1] for k in anyp if k[0] == g)) for g in HG}
e9 = eq[eq.COLOC_h4 >= 0.9]; eqk = set(zip(e9.gene_name, e9.trait))
a = sum(1 for k in cons if k in eqk); b = len(cons) - a; c = sum(1 for k in units if k not in cons and k in eqk); dd = n - len(cons) - c
orr, pv = fisher_exact([[a, b], [c, dd]]) if n else (float("nan"), float("nan"))
R["secondary_eqtl_coloc_same_gene_trait_H4_ge_0.9"] = dict(profile_with=a, profile_without=b, other_with=c, other_without=dd, odds_ratio=float(orr), fisher_p=float(pv))
with open(os.path.join(OUT, "units.tsv"), "w", encoding="utf-8", newline="\n") as o:
    o.write("# Author: Bertrand Chin-Ming Tan. Addition 3: one row per assessable host gene by trait unit.\n")
    o.write("gene\ttrait\trows\tassessable_sites\tsites_with_profile\tprofile_conservative\tprofile_any_site\teqtl_coloc_same_gene_trait\n")
    for k in sorted(units):
        v = units[k]; o.write("%s\t%s\t%d\t%d\t%d\t%d\t%d\t%d\n" % (k[0], k[1], v["rows"], len(v["sites"]), sum(v["sites"].values()), k in cons, k in anyp, k in eqk))
json.dump(R, open(os.path.join(OUT, "results.json"), "w"), indent=1); print(json.dumps(R, indent=1))
