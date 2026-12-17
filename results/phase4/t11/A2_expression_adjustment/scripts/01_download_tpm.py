# Author: Bertrand Chin-Ming Tan
# 01_download_tpm.py - GTEx v8 open-access gene TPM by tissue (HTTP GET only), resumable, verified (size, MD5, gzip).
# Run: python -I scripts/01_download_tpm.py   (from the A2_expression_adjustment folder or anywhere)
import os, sys, json, hashlib, base64, gzip, urllib.request, time
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DL = os.path.join(HERE, "downloads"); LOG = open(os.path.join(HERE, "logs", "01_download.log"), "a")
BASE = "https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/tpms-by-tissue/"
META = "https://storage.googleapis.com/storage/v1/b/adult-gtex/o?prefix=bulk-gex/v8/rna-seq/tpms-by-tissue/&fields=items(name,size,md5Hash)"
TISS = ["adipose_visceral_omentum", "artery_aorta", "artery_tibial", "heart_atrial_appendage", "heart_left_ventricle", "liver", "whole_blood"]
def say(*a):
    m = time.strftime("[%Y-%m-%d %H:%M:%S] ") + " ".join(map(str, a)); print(m, flush=True); LOG.write(m + "\n"); LOG.flush()
def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h
def gz_ok(p):
    with gzip.open(p, "rb") as f:
        while f.read(1 << 22): pass
    return True
meta = {os.path.basename(i["name"]): i for i in json.load(urllib.request.urlopen(urllib.request.Request(META, headers={"User-Agent": "python-urllib"})))["items"]}
rows = []
for t in TISS:
    fn = f"gene_tpm_2017-06-05_v8_{t}.gct.gz"; p = os.path.join(DL, fn); m = meta[fn]
    want_md5 = base64.b64decode(m["md5Hash"]).hex(); want_size = int(m["size"])
    ok = os.path.exists(p) and os.path.getsize(p) == want_size and md5(p).hexdigest() == want_md5
    if not ok:
        say("GET", fn); tmp = p + ".part"
        with urllib.request.urlopen(urllib.request.Request(BASE + fn, headers={"User-Agent": "python-urllib"})) as r, open(tmp, "wb") as o:
            for b in iter(lambda: r.read(1 << 20), b""): o.write(b)
        os.replace(tmp, p)
    assert os.path.getsize(p) == want_size, (fn, "size")
    assert md5(p).hexdigest() == want_md5, (fn, "md5")
    assert gz_ok(p)
    say("verified", fn, want_size, want_md5, "gzip ok")
    rows.append((fn, want_size, want_md5))
with open(os.path.join(DL, "README.md"), "w") as f:
    f.write("# Downloads for the expression-adjustment check\n\nAuthor: Bertrand Chin-Ming Tan. Downloads approved by the author (27 November 2026).\n\n"
            "GTEx v8 gene TPM by tissue (open access), HTTP GET from `" + BASE + "`.\nSize and MD5 equal the bucket object metadata; every file passes a full gzip read.\n\n| file | bytes | MD5 |\n|---|---|---|\n")
    for r in rows: f.write(f"| {r[0]} | {r[1]} | {r[2]} |\n")
    f.write("\nSubcutaneous adipose and pancreas are reused from `results/phase4/t9_measurement/downloads/` (verified there; re-checked by 02_extract.py against the same metadata).\n")
say("done", len(rows))
