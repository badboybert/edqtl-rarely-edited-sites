#!/usr/bin/env python
"""P2.6 step 5: GWAS region extracts, GTEx variant lookup for the region, and genome-build checks.

(1) GTEx v8 WGS variant lookup table (shared download data/phase2_downloads/gtex_v8_lookup/, size+GCS-MD5+gzip
    verified read-only by 42_p26_dnase1_01b_download_v2.sh) -> rows on chr16 with GRCh38 position within
    site +/- 1.1 Mb -> gtex_lookup_region.tsv.gz (variant_id b38, ref, alt, rs_id_dbSNP151_GRCh38p7, variant_id_b37).
(2) CKDGen eGFR (GCST008059, Wuttke 2019) and BUN (Wuttke 2019 EA) full files streamed; chr16 rows with
    Pos in [2.5 Mb, 4.9 Mb] kept (covers the window in either build) -> gwas_<trait>_region_raw.tsv.gz
(3) Build determination from known rsIDs: positions in each file vs Ensembl REST GRCh38 (rest.ensembl.org)
    and GRCh37 (grch37.rest.ensembl.org) for anchor SNPs spread across the window; same for the 1000G EUR
    plink .bim. Result -> build_check.tsv. REST responses cached in data/phase2_downloads/p26_ensembl_rest_build/.
Run: python -I scripts/42_p26_dnase1_05_gwas_lookup_build.py
"""
import gzip, hashlib, json, os, shutil, subprocess, time, urllib.request
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "results", "phase2", "p26_dnase1")
CACHE = os.path.join(ROOT, "data", "phase2_downloads", "p26_ensembl_rest_build"); os.makedirs(CACHE, exist_ok=True)
LOOKUP = os.path.join(ROOT, "data", "phase2_downloads", "gtex_v8_lookup",
                      "GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_838Indiv_Analysis_Freeze.lookup_table.txt.gz")
GWAS = {"eGFR": (__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/paper 6/analysis/data/outcomes/eGFR_GCST008059.txt.gz"),
        "BUN": os.path.join(ROOT, "data", "gwas", "BUN_EA_Wuttke2019.txt.gz")}
BIM = (__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/lhcmr_eas_refs/1000G_EUR_Phase3_plink/1000G.EUR.QC.16.bim")
SITE = 3678761
W38 = (SITE - 1_100_000, SITE + 1_100_000)
LOG = os.path.join(ROOT, "logs", "phase2_p26_dnase1_gwas_lookup.log")


def log(m):
    m = f"[{time.strftime('%F %T')}] {m}"; print(m, flush=True); open(LOG, "a").write(m + "\n")


def stream_filter(path, awk):
    """gzip -dc | awk prefilter (fast), return list of lines (header first)."""
    p = subprocess.run([shutil.which("bash"), "-c", f'gzip -dc "{path}" | awk {awk}'], capture_output=True, text=True)
    if p.returncode != 0:
        raise RuntimeError(p.stderr)
    return p.stdout.splitlines()


# (1) lookup region
lk_out = os.path.join(OUT, "gtex_lookup_region.tsv.gz")
if not os.path.exists(lk_out):
    lines = stream_filter(LOOKUP, f"""-F'\\t' 'NR==1 || ($2=="chr16" && $3>={W38[0]} && $3<={W38[1]})'""")
    with gzip.open(lk_out, "wt") as fh:
        fh.write("\n".join(lines) + "\n")
    log(f"lookup region rows={len(lines)-1}")
lk = pd.read_csv(lk_out, sep="\t", dtype=str)
log(f"lookup columns: {list(lk.columns)}; rows={len(lk)}")

# (2) GWAS region (+ genome-wide row count and max n_total_sum, used as coloc N)
nmax = {}
for t, f in GWAS.items():
    o = os.path.join(OUT, f"gwas_{t}_region_raw.tsv.gz")
    if not os.path.exists(o):
        lines = stream_filter(f, "'NR==1 || ($1==16 && $2>=2500000 && $2<=4900000)'")
        with gzip.open(o, "wt") as fh:
            fh.write("\n".join(lines) + "\n")
        log(f"{t}: region rows={len(lines)-1} from {f}")
    s = stream_filter(f, "'NR>1{n++; if($10+0>m) m=$10+0} END{print n\"\\t\"m}'")[0].split("\t")
    nmax[t] = dict(trait=t, file=f, file_bytes=os.path.getsize(f), genomewide_rows=int(s[0]),
                   max_n_total_sum_genomewide=int(float(s[1])))
pd.DataFrame(nmax.values()).to_csv(os.path.join(OUT, "gwas_file_summary.tsv"), sep="\t", index=False)
log(f"GWAS genome-wide summary: {list(nmax.values())}")


# (3) build check
def post_variants(server, ids, name):
    path = os.path.join(CACHE, name + ".json")
    if os.path.exists(path):
        return json.load(open(path))
    body = json.dumps({"ids": ids}).encode()
    for i in range(5):
        try:
            req = urllib.request.Request(f"https://{server}/variation/homo_sapiens", data=body,
                                         headers={"Content-Type": "application/json", "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=120) as r:
                data = r.read()
            obj = json.loads(data); open(path, "wb").write(data)
            with open(os.path.join(CACHE, "MANIFEST.tsv"), "a") as fh:
                fh.write(f"{name}\thttps://{server}/variation/homo_sapiens POST {len(ids)} ids\t{len(data)}\t"
                         f"{hashlib.sha256(data).hexdigest()}\t{time.strftime('%FT%TZ', time.gmtime())}\n")
            return obj
        except Exception as e:  # noqa
            log(f"retry {server}: {e}"); time.sleep(5 * (i + 1))
    raise RuntimeError(server)


eg = pd.read_csv(os.path.join(OUT, "gwas_eGFR_region_raw.tsv.gz"), sep=r"\s+", dtype=str)
eg["Pos_b37"] = eg["Pos_b37"].astype(int)
# anchors: the three record leads + 9 SNPs evenly spaced over the GWAS window (deterministic picks)
anchors = ["rs4786429", "rs1635404", "rs7203664"]
egs = eg.sort_values("Pos_b37")
qs = [egs.iloc[int(i * (len(egs) - 1) / 8)]["RSID"] for i in range(9)]
anchors += [a for a in qs if a.startswith("rs") and a not in anchors]
g38 = post_variants("rest.ensembl.org", anchors, "variants_grch38")
g37 = post_variants("grch37.rest.ensembl.org", anchors, "variants_grch37")
info38 = json.load(urllib.request.urlopen("https://rest.ensembl.org/info/data?content-type=application/json", timeout=60))


def pos_of(js, rs):
    m = [x for x in js.get(rs, {}).get("mappings", []) if x.get("seq_region_name") == "16"
         and x.get("assembly_name", "").startswith(("GRCh38", "GRCh37"))]
    return m[0]["start"] if len(m) == 1 else None


bim = pd.read_csv(BIM, sep=r"\s+", header=None, names=["chr", "rsid", "cm", "pos", "a1", "a2"], dtype=str)
files = {"eGFR": eg}
files["BUN"] = pd.read_csv(os.path.join(OUT, "gwas_BUN_region_raw.tsv.gz"), sep=r"\s+", dtype=str)
lk["pos38"] = lk["variant_pos"].astype(int)
lk["pos37"] = lk["variant_id_b37"].str.split("_").str[1]
rows = []
for rs in anchors:
    p38, p37 = pos_of(g38, rs), pos_of(g37, rs)
    r = dict(rsid=rs, ensembl_GRCh38=p38, ensembl_GRCh37=p37)
    for nm, d in files.items():
        x = d[d["RSID"] == rs]
        r[f"{nm}_pos"] = int(x["Pos_b37"].iloc[0]) if len(x) == 1 else None
    x = bim[bim["rsid"] == rs]
    r["1000G_EUR_bim_pos"] = int(x["pos"].iloc[0]) if len(x) == 1 else None
    x = lk[lk["rs_id_dbSNP151_GRCh38p7"] == rs]
    r["gtex_lookup_pos38"] = int(x["pos38"].iloc[0]) if len(x) == 1 else None
    r["gtex_lookup_pos37"] = int(x["pos37"].iloc[0]) if len(x) == 1 and x["pos37"].iloc[0] not in (None, "", "nan") else None
    rows.append(r)
bc = pd.DataFrame(rows)
summ = []
for col in ["eGFR_pos", "BUN_pos", "1000G_EUR_bim_pos", "gtex_lookup_pos38", "gtex_lookup_pos37"]:
    v = bc.dropna(subset=[col, "ensembl_GRCh38", "ensembl_GRCh37"])
    m38 = int((v[col] == v["ensembl_GRCh38"]).sum()); m37 = int((v[col] == v["ensembl_GRCh37"]).sum())
    build = "GRCh37" if m37 == len(v) and m38 < len(v) else ("GRCh38" if m38 == len(v) and m37 < len(v) else "UNRESOLVED")
    summ.append(dict(file_column=col, anchors_compared=len(v), match_GRCh38=m38, match_GRCh37=m37, build=build))
bc.to_csv(os.path.join(OUT, "build_check.tsv"), sep="\t", index=False)
sm = pd.DataFrame(summ)
sm["ensembl_release_GRCh38_server"] = info38["releases"][0]
sm.to_csv(os.path.join(OUT, "build_check_summary.tsv"), sep="\t", index=False)
print(bc.to_string(index=False)); print(sm.to_string(index=False))
log("build check written")
