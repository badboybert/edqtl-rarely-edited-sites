# Author: Bertrand Chin-Ming Tan
# T12 Addition 3, section 6 of the plan: genes named in Li et al. 2022 in the Results text on colocalization and in the legend of the
# colocalization figure (Fig. 3). Written BEFORE any slope is loaded for Addition 3. No project data are read except GENCODE symbols.
import os, re, html, gzip
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))
x = open(os.path.join(ROOT, "results", "phase4", "t9_measurement", "lit", "pmc_efetch.xml"), encoding="utf-8").read()
sym = set()
with gzip.open(os.path.join(ROOT, "data", "gencode.v26.genes.gtf.gz"), "rt") as f:
    for ln in f:
        if ln.startswith("#"): continue
        p = ln.split("\t")
        if p[2] == "gene": sym.add(re.search(r'gene_name "([^"]+)"', p[8]).group(1))
NOT_GENES = {"MDA5", "ADAR1", "ADAR", "ADAR2", "IFIH1", "ADARB1", "ADARB2"}   # pathway genes discussed as mechanism, not colocalized loci
paras = re.findall(r"<p[ >].*?</p>", x, flags=re.S); out = []
for p in paras:
    t = html.unescape(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", p))).strip()
    if not re.search(r"colocaliz|Fig\. ?3|H4PP", t): continue
    for s in re.split(r"(?<=[.;]) (?=[A-Za-z])", t):
        for g in sorted(set(re.findall(r"\b[A-Z][A-Z0-9]{1,}(?:-[A-Z0-9]+)*\b", s))):
            if g in sym and g not in NOT_GENES and len(g) >= 3: out.append((g, s[:400]))
seen = set()
with open(os.path.join(ROOT, "results", "phase4", "t12", "addition3", "li_highlighted.tsv"), "w", encoding="utf-8", newline="\n") as o:
    o.write("# Author: Bertrand Chin-Ming Tan. Genes named in Li et al. 2022 (PMC9790998) in text on colocalization or the Fig. 3 legend. Closed when written.\n")
    o.write("gene\tsentence\n")
    for g, s in out:
        if (g, s) in seen: continue
        seen.add((g, s)); o.write(g + "\t" + s.replace("\t", " ") + "\n")
print(sorted({g for g, s in out}))
