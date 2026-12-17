# Item 4: nail genic context (VEP) for the 4-locus kidney core, host-gene canonical consequence.
import json, urllib.request, time
sites = {"CELA2B": ("1", 15490612), "ALDOA": ("16", 30068553),
         "DNASE1": ("16", 3678761), "RABGEF1": ("7", 66740097)}
def vep(chrom, pos):
    for alt in ("G", "C", "A", "T"):
        try:
            u = (f"https://rest.ensembl.org/vep/human/region/"
                 f"{chrom}:{pos}-{pos}/{alt}?content-type=application/json&canonical=1")
            d = json.load(urllib.request.urlopen(u, timeout=60))
            tc = d[0].get("transcript_consequences", [])
            if tc:
                return d[0].get("most_severe_consequence"), tc
        except Exception:
            continue
    return None, []
rows = []
for g, (c, p) in sites.items():
    ms, tc = vep(c, p)
    hostcanon = [t for t in tc if t.get("gene_symbol") == g and t.get("canonical") == 1]
    hostany = [t for t in tc if t.get("gene_symbol") == g]
    hc = (hostcanon[0]["consequence_terms"] if hostcanon
          else (hostany[0]["consequence_terms"] if hostany else ["NA"]))
    others = sorted(set(t.get("gene_symbol") for t in tc if t.get("gene_symbol") != g))
    line = f"{g:8s} chr{c}:{p}  host_canonical={','.join(hc)}  most_severe={ms}  overlapping_other_genes={others}"
    print(line); rows.append(line)
    time.sleep(0.5)
open("logs/core_genic_context.txt", "w").write("\n".join(rows) + "\n")
