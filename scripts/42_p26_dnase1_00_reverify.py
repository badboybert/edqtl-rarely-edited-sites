#!/usr/bin/env python
"""P2.6 step 0 (post-crash, fix round 1): RE-VERIFY every local input this item reads, before any re-run.

Checks (all local; nothing is downloaded, nothing is modified):
  A. downloads listed in results/phase2/p26_dnase1/download_integrity_v2.tsv (written by script 01b at 20:36,
     i.e. after the 18:53 crash): local bytes == recorded server Content-Length; MD5 recomputed == recorded local MD5
     (and == published MD5 where one exists); gzip stream fully decompresses (python gzip, raises on truncation/CRC).
     dataset_metadata_r7.tsv: git-blob SHA-1 recomputed == GitHub blob SHA recorded by 01b.
     The 2.57 GB local QTD000261 file: bytes only (its region bytes are checked in C).
  B. REST/API JSON cache data/phase2_downloads/p26_rest_geometry/: every file's SHA-256 == MANIFEST.tsv row and parses as JSON.
  C. eQTL Catalogue tabix-region byte ranges (data/phase2_downloads/p26_eqtlcat_region_*): bytes and MD5 == eqtlcat_region_manifest.tsv.
  D. GTEx edQTL allpairs files (data/gtex_allpairs/<T>/): bytes == object_metadata.json "size" and
     base64(MD5) == object_metadata.json "md5Hash" (GCS object hash). Resumable: one JSON line per file in
     results/phase2/p26_dnase1/reverify_allpairs.jsonl; a finished file is skipped on re-run.
Outputs: results/phase2/p26_dnase1/download_reverify.tsv ; log logs/phase2_p26_dnase1_reverify.log
Run: python -I scripts/42_p26_dnase1_00_reverify.py
"""
import base64, gzip, hashlib, json, os, sys, time
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
O = os.path.join(ROOT, "results", "phase2", "p26_dnase1")
DL = os.path.join(ROOT, "data", "phase2_downloads")
LOG = os.path.join(ROOT, "logs", "phase2_p26_dnase1_reverify.log")
CK = os.path.join(O, "reverify_allpairs.jsonl")


def say(m):
    m = f"[{time.strftime('%F %T')}] {m}"
    print(m, flush=True)
    open(LOG, "a").write(m + "\n")


def digest(path, algo="md5", chunk=1 << 22):
    h = hashlib.new(algo)
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(chunk), b""):
            h.update(b)
    return h


def gz_ok(path):
    try:
        with gzip.open(path, "rb") as fh:
            while fh.read(1 << 24):
                pass
        return "PASS"
    except Exception as e:  # noqa
        return f"FAIL ({type(e).__name__}: {e})"


rows = []
# ---------------- A ----------------
I = pd.read_csv(os.path.join(O, "download_integrity_v2.tsv"), sep="\t", dtype=str)
for _, r in I.iterrows():
    p = r["local_path"] if os.path.isabs(r["local_path"]) else os.path.join(ROOT, r["local_path"])
    nb = os.path.getsize(p)
    row = dict(check="A download", name=r["name"], path=p, bytes=nb, expected_bytes=r["server_content_length"],
               bytes_ok=str(nb) == r["server_content_length"])
    if r["name"].endswith("LOCAL_identity"):
        row.update(hash_algo="-", hash_ok="not run (2.57 GB; region bytes checked in C)", gzip_test="not run")
    elif r["name"] == "eqtlcat_dataset_metadata_r7":
        data = open(p, "rb").read()
        sha = hashlib.sha1(b"blob %d\0" % len(data) + data).hexdigest()
        row.update(hash_algo="git-blob-sha1", hash=sha, expected_hash=r["published_checksum"],
                   hash_ok=sha == r["published_checksum"], gzip_test="not gzip")
    else:
        md5 = digest(p).hexdigest()
        exp = r["published_checksum"] if r["published_checksum"] not in ("-", "", None) else r["local_checksum"]
        row.update(hash_algo="md5", hash=md5, expected_hash=exp, hash_ok=md5 == exp, gzip_test=gz_ok(p))
    rows.append(row); say(f"A {r['name']}: bytes_ok={row['bytes_ok']} hash_ok={row.get('hash_ok')} gzip={row['gzip_test']}")

# ---------------- B ----------------
cache = os.path.join(DL, "p26_rest_geometry")
man = pd.read_csv(os.path.join(cache, "MANIFEST.tsv"), sep="\t", dtype=str)
assert not man["name"].duplicated().any(), "duplicate manifest names"
for _, r in man.iterrows():
    p = os.path.join(cache, r["name"] + ".json")
    data = open(p, "rb").read()
    sha = hashlib.sha256(data).hexdigest()
    try:
        json.loads(data); js = "PASS"
    except Exception as e:  # noqa
        js = f"FAIL {e}"
    rows.append(dict(check="B REST cache", name=r["name"], path=p, bytes=len(data), expected_bytes=r["bytes"],
                     bytes_ok=str(len(data)) == r["bytes"], hash_algo="sha256", hash=sha, expected_hash=r["sha256"],
                     hash_ok=sha == r["sha256"], gzip_test=f"json parse {js}"))
listed = set(man["name"] + ".json") | {"MANIFEST.tsv"}
extra = sorted(set(os.listdir(cache)) - listed)
say(f"B REST cache: {len(man)} manifest rows; files not in manifest: {extra}")

# ---------------- C ----------------
M = pd.read_csv(os.path.join(O, "eqtlcat_region_manifest.tsv"), sep="\t", dtype=str)
for _, r in M.iterrows():
    p = os.path.join(DL, f"p26_eqtlcat_region_{r['dataset']}", f"{r['dataset']}.all.tsv.gz.bytes_{r['byte_start']}_{r['byte_end']}.bin")
    nb = os.path.getsize(p); md5 = digest(p).hexdigest()
    rows.append(dict(check="C eQTLCat region bytes", name=r["dataset"], path=p, bytes=nb, expected_bytes=r["bytes"],
                     bytes_ok=str(nb) == r["bytes"], hash_algo="md5", hash=md5, expected_hash=r["region_bytes_md5"],
                     hash_ok=md5 == r["region_bytes_md5"], gzip_test=f"BGZF blocks CRC ok at fetch: {r['bgzf_blocks_crc_ok']}"))
    say(f"C {r['dataset']}: bytes_ok={str(nb) == r['bytes']} md5_ok={md5 == r['region_bytes_md5']}")

# ---------------- D (resumable) ----------------
done = {}
if os.path.exists(CK):
    for ln in open(CK):
        if ln.strip():
            j = json.loads(ln); done[j["name"]] = j
AP = os.path.join(ROOT, "data", "gtex_allpairs")
for t in sorted(os.listdir(AP)):
    if t in done:
        rows.append(done[t]); say(f"D {t}: done already"); continue
    meta = json.load(open(os.path.join(AP, t, "object_metadata.json")))
    p = os.path.join(AP, t, f"{t}.nominal.allpairs.txt.gz")
    nb = os.path.getsize(p)
    t0 = time.time()
    b64 = base64.b64encode(digest(p).digest()).decode()
    j = dict(check="D GTEx allpairs (GCS object)", name=t, path=p, bytes=nb, expected_bytes=meta["size"],
             bytes_ok=str(nb) == meta["size"], hash_algo="md5(base64)", hash=b64, expected_hash=meta["md5Hash"],
             hash_ok=b64 == meta["md5Hash"], gzip_test="not run (GCS MD5 covers the whole object)")
    open(CK, "a").write(json.dumps(j) + "\n")
    rows.append(j); say(f"D {t}: bytes_ok={j['bytes_ok']} md5_ok={j['hash_ok']} ({time.time() - t0:.0f}s)")

R = pd.DataFrame(rows)
R.to_csv(os.path.join(O, "download_reverify.tsv"), sep="\t", index=False)
bad = R[(R["bytes_ok"].astype(str) != "True") | (~R["hash_ok"].astype(str).isin(["True"]) & ~R["hash_ok"].astype(str).str.startswith("not run"))
        | R["gzip_test"].astype(str).str.contains("FAIL")]
say(f"WROTE download_reverify.tsv: {len(R)} checks; failures: {len(bad)}")
if len(bad):
    print(bad.to_string()); sys.exit(1)
