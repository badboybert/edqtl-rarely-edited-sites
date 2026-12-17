#!/usr/bin/env python
"""P2.3 step d0 - manifest of every input file this item read (bytes + MD5 as read now), so provenance
numbers quoted in FINDINGS.md come from a file this item wrote. Output: results/phase2/p23_kidney/input_manifest.tsv
Run: python -I scripts/39_p23_kidney_d0_input_manifest.py
"""
import hashlib, os
ROOT = __import__("os").environ.get("EDQTL_ROOT", ".")
CKM = __import__("os").environ.get("EDQTL_EXTERNAL", ".")
FILES = [
    f"{ROOT}/registry/coloc_records.tsv", f"{ROOT}/registry/core_bridges.tsv", f"{ROOT}/registry/invariants.txt",
    f"{ROOT}/results/stageB/kidney_editing_levels.tsv",
    f"{ROOT}/results/stageB/edqtl_cis_Pancreas.tsv", f"{ROOT}/results/stageB/edqtl_cis_Artery-Tibial.tsv",
    f"{ROOT}/results/stageB/edqtl_cis_Adipose-Subcutaneous.tsv",
    f"{ROOT}/data/edqtl/phenotype_matrices.SUBSET-editing-levels-only.DO-NOT-USE-for-presence-absence.tar",
    f"{CKM}/weight-loss.omics/data/eqtl_tissue/susztak_glom_303.txt.gz", f"{CKM}/weight-loss.omics/data/eqtl_tissue/susztak_tubule_356.txt.gz",
    f"{CKM}/paper 6/analysis/data/outcomes/eGFR_GCST008059.txt.gz", f"{ROOT}/data/gwas/BUN_EA_Wuttke2019.txt.gz",
    f"{CKM}/paper 6/analysis/data/eqtl/QTD000261.all.tsv.gz",
    f"{ROOT}/data/phase2_downloads/gtex_v8_lookup/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_838Indiv_Analysis_Freeze.lookup_table.txt.gz",
    f"{ROOT}/data/phase2_downloads/p23_kidney_gencode_v26/gencode.v26.annotation.gtf.gz",
    f"{ROOT}/data/phase2_downloads/p23_kidney_hg19_refbase/refbase.json", f"{ROOT}/Methods_Graded_Coloc.md",
] + [f"{ROOT}/data/edqtl/extracted/{t}.{k}.txt.gz" for t in ("Kidney-Cortex", "Pancreas", "Artery-Tibial", "Adipose-Subcutaneous")
     for k in ("edsite", "signif_variant_site_pairs")] + \
    [f"{ROOT}/data/gtex_allpairs/{t}/{t}.nominal.allpairs.txt.gz" for t in ("Kidney-Cortex", "Pancreas", "Artery-Tibial", "Adipose-Subcutaneous")]
with open(f"{ROOT}/results/phase2/p23_kidney/input_manifest.tsv", "w") as o:
    o.write("path\tbytes\tmd5\n")
    for f in FILES:
        h = hashlib.md5()
        with open(f, "rb") as fh:
            for b in iter(lambda: fh.read(1 << 22), b""): h.update(b)
        o.write(f"{f}\t{os.path.getsize(f)}\t{h.hexdigest()}\n")
        print(os.path.getsize(f), h.hexdigest(), f, flush=True)

# ---- download / integrity checks table (values re-derived now from the files and the step-01 .ok markers) ----
import gzip, json, subprocess, zlib
D = f"{ROOT}/data/phase2_downloads"
rows = []
def gz_ok(p):
    r = subprocess.run(["gzip", "-t", p], capture_output=True, text=True)
    return "ok" if r.returncode == 0 else ("FAIL: " + (r.stderr.strip().splitlines() or [""])[-1])
g = f"{D}/p23_kidney_gencode_v26/gencode.v26.annotation.gtf.gz"
rows.append(("GENCODE v26 annotation (this item)", g, os.path.getsize(g), 37607127, hashlib.md5(open(g, "rb").read()).hexdigest(),
             "3cfe0c4c63a51a31034accf262cbb76b (GENCODE release_26 MD5SUMS)", gz_ok(g)))
g2 = f"{D}/p26_gencode_v26_annotation/gencode.v26.annotation.gtf.gz"
rows.append(("GENCODE v26 annotation (SHARED p26 copy, inspected only)", g2, os.path.getsize(g2), 37607127, "", "", gz_ok(g2)))
lk = f"{D}/gtex_v8_lookup/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_838Indiv_Analysis_Freeze.lookup_table.txt.gz"
ok = open(f"{ROOT}/results/phase2/p23_kidney/extract/gtex_lookup_regions.tsv.ok").read().strip()
rows.append(("GTEx v8 WGS lookup table (SHARED, read-only)", lk, os.path.getsize(lk), 821916072, ok.split("src_md5=")[1].split()[0],
             "e203fdbd0daea57f42c6020a3f62e7c2 (GCS adult-gtex md5Hash)", "stream ok (zcat pipefail, step 01)"))
for t in ("Kidney-Cortex", "Pancreas", "Artery-Tibial", "Adipose-Subcutaneous"):
    ok = open(f"{ROOT}/results/phase2/p23_kidney/extract/allpairs_{t}_coresites.tsv.ok").read().strip()
    meta = json.load(open(f"{ROOT}/data/gtex_allpairs/{t}/object_metadata.json"))
    import base64
    rows.append((f"GTEx v8 edQTL allpairs {t}", f"{ROOT}/data/gtex_allpairs/{t}/{t}.nominal.allpairs.txt.gz",
                 int(ok.split("src_bytes=")[1].split()[0]), int(meta["size"]), ok.split("src_md5=")[1].split()[0],
                 base64.b64decode(meta["md5Hash"]).hex() + " (GCS md5Hash)", "stream ok (zcat pipefail, step 01)"))
q = f"{CKM}/paper 6/analysis/data/eqtl/QTD000261.all.tsv.gz"
rows.append(("eQTL Catalogue QTD000261.all.tsv.gz (pre-existing input)", q, os.path.getsize(q), 2567217208, "", "none published",
             "stream ok (zcat pipefail, step 01)"))
m = f"{D}/p23_kidney_meta/tabix_ftp_paths.tsv"
rows.append(("eQTL Catalogue tabix_ftp_paths.tsv (dataset metadata)", m, os.path.getsize(m),
             int(open(f"{D}/p23_kidney_meta/VERIFY.txt").read().split("content_length=")[1].split()[0]), "", "", "text"))
pv = json.load(open(f"{ROOT}/results/phase2/p23_kidney/rediportal_provenance.json"))
rows.append(("REDIportal TABLE1_hg38_v3 (HTTP range reads only)", pv["cache_dir"], pv["head_chunk_bytes"], pv["content_length"], "", "",
             f"BGZF CRC32+ISIZE verified for every block used; head bytes CRC-covered={pv['head_bytes_crc_verified']}"))
# ---- fix round 1 additions ----
rb = f"{D}/p23_kidney_hg19_refbase/refbase.json"
RB = json.load(open(rb))
agree = sum(1 for v in RB.values() if v["ucsc_hg19"] == v["ensembl_grch37"] and len(v["ucsc_hg19"]) == 1)
rows.append(("GRCh37 reference bases for 20 panel-only proxies (UCSC hg19 API + Ensembl GRCh37 REST; this item)", rb,
             os.path.getsize(rb), "", hashlib.md5(open(rb, "rb").read()).hexdigest(), "",
             f"two independent readers agree at {agree}/{len(RB)} positions (single-base, HTTP 200)"))
gwm = open(f"{ROOT}/results/phase2/p23_kidney/extract/QTD000261_genewindows.tsv.ok").read().strip()
rows.append(("eQTL Catalogue QTD000261 full per-gene cis windows (step 01b stream of the same file)", q, os.path.getsize(q), 2567217208,
             "", "none published", "stream ok (zcat pipefail); " + gwm))
# QTD000261 dataset identity (eQTL Catalogue dataset table; the EBI REST endpoint is retired)
md = [l.rstrip("\n").split("\t") for l in open(m, encoding="utf-8")]
ident = [dict(zip(md[0], x)) for x in md[1:] if x[1] == "QTD000261"]
assert len(ident) == 1
with open(f"{ROOT}/results/phase2/p23_kidney/qtd000261_identity.tsv", "w") as o:
    o.write("\t".join(md[0]) + "\tsource\n")
    o.write("\t".join(ident[0][k] for k in md[0]) + f"\t{m} (eQTL-Catalogue-resources tabix_ftp_paths.tsv)\n")
with open(f"{ROOT}/results/phase2/p23_kidney/download_checks.tsv", "w") as o:
    o.write("item\tpath\tlocal_bytes\tserver_or_published_bytes\tlocal_md5\tpublished_md5\tgzip_integrity\n")
    for r in rows: o.write("\t".join(str(x) for x in r) + "\n")
print(open(f"{ROOT}/results/phase2/p23_kidney/download_checks.tsv").read())
