# Author: Bertrand Chin-Ming Tan
# Provenance check (author's order, data availability item 2): each stored GWAS file against the public file of its GWAS Catalog accession.
# Compared: exact size (HTTP Content-Length); published MD5 where the folder has md5sum.txt; the first and last 1 MiB of bytes (HTTP range);
# and, decompressed from the remote first 1 MiB, the header and the first five data rows (variant and effect estimates) against the local file.
# Also saved: the public meta.yaml / readme of each folder. Small range requests only; no file is downloaded whole. No analysis.
# Run (after 10_local_profile.py): python -X utf8 -I -u 20_remote_compare.py
import os, json, zlib, hashlib, urllib.request
HERE = os.path.dirname(os.path.abspath(__file__)); B = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/"; UA = {"User-Agent": "provenance-check/1.0"}; MIB = 1 << 20
SRC = {"eGFR": ("GCST008059", "GCST008001-GCST009000/GCST008059/20171017_MW_eGFR_overall_EA_nstud42.dbgap.txt.gz", None, ["GCST008001-GCST009000/GCST008059/readme.txt"]),
       "CKD": ("GCST008065", "GCST008001-GCST009000/GCST008065/CKD_overall_EA_JW_20180223_nstud23.dbgap.txt.gz", None, ["GCST008001-GCST009000/GCST008065/readme.txt"]),
       "HF": ("GCST90728695", "GCST90728001-GCST90729000/GCST90728695/GCST90728695.tsv.gz", "GCST90728001-GCST90729000/GCST90728695/md5sum.txt", ["GCST90728001-GCST90729000/GCST90728695/GCST90728695.tsv.gz-meta.yaml"]),
       "Stroke": ("GCST90104539", "GCST90104001-GCST90105000/GCST90104539/harmonised/GCST90104539.h.tsv.gz", "GCST90104001-GCST90105000/GCST90104539/harmonised/md5sum.txt", ["GCST90104001-GCST90105000/GCST90104539/harmonised/GCST90104539.h.tsv.gz-meta.yaml", "GCST90104001-GCST90105000/GCST90104539/README.txt"]),
       "NAFLD": ("GCST90091033", "GCST90091001-GCST90092000/GCST90091033/harmonised/34841290-GCST90091033-EFO_0003095.h.tsv.gz", "GCST90091001-GCST90092000/GCST90091033/harmonised/md5sum.txt", ["GCST90091001-GCST90092000/GCST90091033/harmonised/34841290-GCST90091033-EFO_0003095.h.tsv.gz-meta.yaml", "GCST90091001-GCST90092000/GCST90091033/README.txt"]),
       "AF": ("GCST006414", "GCST006001-GCST007000/GCST006414/harmonised/30061737-GCST006414-EFO_0000275.h.tsv.gz", None, ["GCST006001-GCST007000/GCST006414/harmonised/30061737-GCST006414-EFO_0000275.h.tsv.gz-meta.yaml", "GCST006001-GCST007000/GCST006414/harmonised/readme.txt"])}
def get(u, rng=None, head=False):
    h = dict(UA)
    if rng: h["Range"] = "bytes=%d-%d" % rng
    r = urllib.request.urlopen(urllib.request.Request(B + u, headers=h, method="HEAD" if head else "GET"), timeout=180)
    return r.headers if head else r.read()
def lines(raw, n):
    out = zlib.decompressobj(31).decompress(raw); return out.decode("utf-8", "replace").split("\n")[:n]
R = {}
for k, (acc, path, md5path, extra) in SRC.items():
    L = json.load(open(os.path.join(HERE, "local_%s.json" % k), encoding="utf-8")); lp = L["path"]; size = int(get(path, head=True)["Content-Length"]); r = dict(outcome=k, accession=acc, remote=B + path, remote_bytes=size, local_bytes=L["bytes"], size_equal=size == L["bytes"], local_md5=L["md5"])
    if md5path:
        t = get(md5path).decode(); pub = [l.split()[0] for l in t.split("\n") if l.strip() and l.split()[-1] == path.split("/")[-1]]; r["published_md5"] = pub[0] if pub else None; r["md5_equal"] = bool(pub) and pub[0] == L["md5"]
    else: r["published_md5"] = None; r["md5_equal"] = None
    if r["size_equal"]:
        first = get(path, (0, MIB - 1)); last = get(path, (size - MIB, size - 1))
        with open(lp, "rb") as f: lf = f.read(MIB); f.seek(size - MIB); ll = f.read(MIB)
        r["first_mib_equal"] = first == lf; r["last_mib_equal"] = last == ll; r["first_mib_sha256"] = hashlib.sha256(first).hexdigest(); r["last_mib_sha256"] = hashlib.sha256(last).hexdigest()
        rl = lines(first, 6); r["remote_header"] = rl[0].split("\t" if "\t" in rl[0] else None); r["header_equal"] = r["remote_header"] == L["header"]; r["remote_first_rows"] = rl[1:6]; r["first_five_rows_equal"] = rl[1:6] == L["first_rows"]
    for e in extra:
        try: open(os.path.join(HERE, "public_%s_%s" % (acc, e.split("/")[-1])), "wb").write(get(e))
        except Exception as ex: r.setdefault("extra_failed", []).append("%s: %s" % (e, ex))
    R[k] = r; print(k, {x: r.get(x) for x in ("size_equal", "md5_equal", "first_mib_equal", "last_mib_equal", "header_equal", "first_five_rows_equal")}, flush=True)
json.dump(R, open(os.path.join(HERE, "remote_compare.json"), "w", encoding="utf-8"), indent=1); print("DONE")
