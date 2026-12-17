#!/usr/bin/env python
"""P2.6 step 4b: strand of the editable adenosine at EVERY registry editing site labelled DNASE1 or TRAP1
(registry/coloc_records.tsv, exact editing_site), from the GRCh38 reference base (Ensembl REST release recorded,
cross-checked with the UCSC hg38 API). A on + => edited RNA is plus-strand (DNASE1 orientation);
T on + => edited RNA is minus-strand (TRAP1 orientation). Also records which GENCODE v26 genes span each site
and their strands, and which gene the strand-blind rule of scripts/08_annotate_hits.py picks
(first spanning protein-coding gene in start order).
Output: results/phase2/p26_dnase1/site_strands.tsv
Run: python -I scripts/42_p26_dnase1_04b_site_strands.py
"""
import gzip, hashlib, json, os, re, time, urllib.request
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
O = os.path.join(ROOT, "results", "phase2", "p26_dnase1")
CACHE = os.path.join(ROOT, "data", "phase2_downloads", "p26_rest_geometry")
LO, HI = 3678600, 3679400


def get(url, name):
    path = os.path.join(CACHE, name + ".json")
    if os.path.exists(path):
        return json.load(open(path))
    req = urllib.request.Request(url, headers={"Accept": "application/json"})
    data = urllib.request.urlopen(req, timeout=120).read()
    obj = json.loads(data); open(path, "wb").write(data)
    with open(os.path.join(CACHE, "MANIFEST.tsv"), "a") as fh:
        fh.write(f"{name}\t{url}\t{len(data)}\tNone\t{hashlib.sha256(data).hexdigest()}\t{time.strftime('%FT%TZ', time.gmtime())}\n")
    return obj


reg = pd.read_csv(os.path.join(ROOT, "registry", "coloc_records.tsv"), sep="\t")
sub = reg[reg["gene"].isin(["DNASE1", "TRAP1"])][["record_key", "editing_site", "gene", "tier_1e5", "H4_1e5"]]
se = get(f"https://rest.ensembl.org/sequence/region/human/16:{LO}..{HI}:1?content-type=application/json",
         f"ensembl_seq_{LO}_{HI}")["seq"].upper()
su = get(f"https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr16;start={LO-1};end={HI}",
         f"ucsc_seq_{LO}_{HI}")["dna"].upper()
assert len(se) == len(su) == HI - LO + 1
rel = json.load(open(os.path.join(CACHE, "ensembl_info_data.json")))["releases"][0]
genes = []
with gzip.open(os.path.join(ROOT, "data", "gencode.v26.genes.gtf.gz"), "rt") as fh:
    for ln in fh:
        f = ln.split("\t")
        if len(f) > 8 and f[0] == "chr16" and f[2] == "gene" and int(f[3]) <= HI and int(f[4]) >= LO:
            genes.append((int(f[3]), int(f[4]), re.search(r'gene_name "([^"]+)"', f[8]).group(1), f[6],
                          re.search(r'gene_type "([^"]+)"', f[8]).group(1)))
genes.sort()
rows = []
for _, r in sub.iterrows():
    pos = int(r["editing_site"].split("_")[1])
    assert LO <= pos <= HI
    be, bu = se[pos - LO], su[pos - LO]
    span = [g for g in genes if g[0] <= pos <= g[1]]
    pc = [g for g in span if g[4] == "protein_coding"]
    rule08 = (pc or span)[0][2] if span else "intergenic"
    strand = {"A": "+", "T": "-"}.get(be, "?")
    on_strand = [f"{g[2]}({g[3]})" for g in span if g[3] == strand]
    rows.append(dict(record_key=r["record_key"], editing_site=r["editing_site"], registry_gene=r["gene"],
                     tier_1e5=r["tier_1e5"], H4_1e5=r["H4_1e5"], ref_base_plus_ensembl=be, ref_base_plus_ucsc=bu,
                     sources_agree=be == bu, editable_A_strand=strand,
                     base_pos_minus1=se[pos - 1 - LO], base_pos_plus1=se[pos + 1 - LO],
                     spanning_genes_v26=";".join(f"{g[2]}({g[3]})" for g in span),
                     spanning_genes_on_edited_strand=";".join(on_strand) or "none",
                     gene_picked_by_08_rule=rule08,
                     registry_gene_on_edited_strand=any(x.startswith(r["gene"] + "(") for x in on_strand),
                     ensembl_release=rel))
d = pd.DataFrame(rows).sort_values("editing_site")
d.to_csv(os.path.join(O, "site_strands.tsv"), sep="\t", index=False)
# coordinate-convention audit: A-to-I sites must read A or T at the EXACT position; count the same at +/-1 bp
aud = pd.DataFrame([dict(offset=k, n_sites=len(d), n_A_or_T=int(d[c].isin(["A", "T"]).sum()),
                         n_T=int((d[c] == "T").sum()), n_A=int((d[c] == "A").sum()))
                    for k, c in ((-1, "base_pos_minus1"), (0, "ref_base_plus_ensembl"), (1, "base_pos_plus1"))])
aud.to_csv(os.path.join(O, "site_strands_offset_audit.tsv"), sep="\t", index=False)
print(aud.to_string(index=False))
pd.set_option("display.width", 250)
print(d.drop(columns=["ensembl_release"]).to_string(index=False))
