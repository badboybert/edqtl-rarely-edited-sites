#!/usr/bin/env python
"""P2.3 step 00 - determine the genome build of every non-GTEx input from positions of known rsIDs.

For each file, a seeded sample of rsIDs (with the file's own position) is looked up in Ensembl REST
GRCh38 (rest.ensembl.org) and GRCh37 (grch37.rest.ensembl.org); the build is the one whose position
matches. Files: Susztak glomerulus and tubule eQTL, CKDGen eGFR + CKD, Wuttke BUN (from the step-01
regional extracts + the first 300k lines of each full file), 1000G EUR plink .bim (chr1/7/16).
Output: results/phase2/p23_kidney/build_check.tsv (one row per file x rsID) and build_summary.tsv.
"""
import gzip, json, random, time, urllib.request, os, sys
ROOT = __import__("os").environ.get("EDQTL_ROOT", ".")
OUT = f"{ROOT}/results/phase2/p23_kidney"
EX = f"{OUT}/extract"
CKM = __import__("os").environ.get("EDQTL_EXTERNAL", ".")
random.seed(23)
N = 120

def sample_susztak(path):
    rows = []
    with gzip.open(path, "rt") as f:
        h = f.readline().rstrip("\n").split("\t")
        for l in f:
            x = l.rstrip("\n").split("\t")
            if x[2].startswith("rs"):
                c, p = x[9].split(":"); rows.append((x[2], c.replace("chr", ""), int(p)))
    return random.sample(rows, N)

def sample_ws(path, maxlines=300000, extra=None):
    """CKDGen-style whitespace file: Chr Pos RSID ... ; first maxlines + optional regional extract."""
    rows = []
    with gzip.open(path, "rt") as f:
        f.readline()
        for k, l in enumerate(f):
            if k >= maxlines: break
            x = l.split()
            if x[2].startswith("rs"): rows.append((x[2], x[0], int(x[1])))
    if extra and os.path.exists(extra):
        with open(extra) as f:
            f.readline()
            for l in f:
                x = l.split()
                if x[2].startswith("rs"): rows.append((x[2], x[0], int(x[1])))
    return random.sample(rows, N)

def sample_bim():
    rows = []
    for c in ("1", "7", "16"):
        with open(f"{CKM}/lhcmr_eas_refs/1000G_EUR_Phase3_plink/1000G.EUR.QC.{c}.bim") as f:
            for l in f:
                x = l.split()
                if x[1].startswith("rs"): rows.append((x[1], x[0], int(x[3])))
    return random.sample(rows, N)

def ensembl(server, ids):
    out = {}
    for k in range(0, len(ids), 150):
        body = json.dumps({"ids": ids[k:k + 150]}).encode()
        req = urllib.request.Request(f"{server}/variation/homo_sapiens", data=body,
                                     headers={"Content-Type": "application/json", "Accept": "application/json"})
        for t in range(5):
            try:
                d = json.load(urllib.request.urlopen(req, timeout=120)); break
            except Exception as e:
                last = e; time.sleep(5 * (t + 1))
        else:
            raise RuntimeError(f"Ensembl failed: {last}")
        for rs, v in d.items():
            locs = set()
            for m in v.get("mappings", []):
                if m.get("coord_system") == "chromosome" and "_" not in str(m.get("seq_region_name")):
                    locs.add((str(m["seq_region_name"]), int(m["start"]), int(m["end"])))
            out[rs] = locs
            for syn in v.get("synonyms", []) or []:
                out.setdefault(syn, locs)
        time.sleep(0.5)
    return out

files = {
    "susztak_glom_303": sample_susztak(f"{CKM}/weight-loss.omics/data/eqtl_tissue/susztak_glom_303.txt.gz"),
    "susztak_tubule_356": sample_susztak(f"{CKM}/weight-loss.omics/data/eqtl_tissue/susztak_tubule_356.txt.gz"),
    "CKDGen_eGFR_GCST008059": sample_ws(f"{CKM}/paper 6/analysis/data/outcomes/eGFR_GCST008059.txt.gz", extra=f"{EX}/gwas_eGFR_regions.tsv"),
    "CKDGen_CKD_GCST008065": sample_ws(f"{CKM}/paper 6/analysis/data/outcomes/CKD_GCST008065.txt.gz", extra=f"{EX}/gwas_CKD_regions.tsv"),
    "Wuttke_BUN_EA": sample_ws(f"{ROOT}/data/gwas/BUN_EA_Wuttke2019.txt.gz", extra=f"{EX}/gwas_BUN_regions.tsv"),
    "1000G_EUR_plink_bim": sample_bim(),
}
allids = sorted({r[0] for v in files.values() for r in v})
print(f"querying {len(allids)} rsIDs in GRCh38 and GRCh37 ...", flush=True)
m38 = ensembl("https://rest.ensembl.org", allids)
m37 = ensembl("https://grch37.rest.ensembl.org", allids)

def hit(locs, c, p):
    # SNV: start==end==p ; indels: accept start or end within 1 bp of the file position
    return any(lc == c and (s == p or e == p or abs(s - p) <= 1) for lc, s, e in locs)

with open(f"{OUT}/build_check.tsv", "w") as o, open(f"{OUT}/build_summary.tsv", "w") as s:
    o.write("file\trsid\tchrom\tpos_in_file\tmatches_GRCh38\tmatches_GRCh37\tensembl_GRCh38\tensembl_GRCh37\n")
    s.write("file\tn_sampled\tn_resolved_both_builds\tmatch_GRCh38\tmatch_GRCh37\tmatch_both\tbuild_call\n")
    for name, rows in files.items():
        n38 = n37 = nb = nres = 0
        for rs, c, p in rows:
            a, b = m38.get(rs, set()), m37.get(rs, set())
            h38, h37 = hit(a, c, p), hit(b, c, p)
            o.write(f"{name}\t{rs}\t{c}\t{p}\t{h38}\t{h37}\t{sorted(a)}\t{sorted(b)}\n")
            if a and b:
                nres += 1; n38 += h38 and not h37; n37 += h37 and not h38; nb += h38 and h37
        call = "GRCh38" if n38 >= 0.9 * nres and n37 == 0 else ("GRCh37" if n37 >= 0.9 * nres and n38 == 0 else "UNRESOLVED")
        s.write(f"{name}\t{len(rows)}\t{nres}\t{n38}\t{n37}\t{nb}\t{call}\n")
        print(f"{name:26s} n={len(rows)} resolved={nres} GRCh38-only={n38} GRCh37-only={n37} both={nb} -> {call}", flush=True)
