#!/usr/bin/env python
"""P2.3(c) step c1 - external A-to-I coordinate source: REDIportal v3 hg38 TABLE1 (BGZF), v2 post-crash.

The 1.51 GB table is BGZF-compressed (checked from its first block header), so it is read by HTTP
byte-range requests instead of being downloaded whole:
  (1) a contiguous head chunk (40 MB) is downloaded and fully decompressed -> a dense region of chr1
      used for the coordinate-convention audit (script c2);
  (2) each core editing site +/-12 bp is located by binary search over byte offsets.
Integrity: every BGZF block used is decompressed with its CRC32 and ISIZE verified (failure = error);
each range read must return exactly the requested byte count (server Content-Length recorded).
v2 changes after the 2026-10-14 crash: (a) range cache in a NEW directory
data/phase2_downloads/p23_kidney_rediportal_r2/ (the crash-time cache in .../rediportal/ is not reused);
(b) records found in overlapping scan windows are de-duplicated by (chrom, pos) - v1 could double-count;
(c) the chromosome sort order is asserted monotone over the coarse scan; (d) the sBody body-site order
(taken from REDIportal atlas/search.html, list 'bhg', 56 entries = sBody length) is tested against the
independent 31-character sTissue field on every head-region record.
Outputs (results/phase2/p23_kidney/): rediportal_core_windows.tsv, rediportal_head_region.tsv.gz,
rediportal_provenance.json.   Run: python -I scripts/39_p23_kidney_c1_rediportal.py  (resumable cache)
"""
import os, json, zlib, struct, gzip, time, urllib.request, collections

ROOT = __import__("os").environ.get("EDQTL_ROOT", ".")
DL = f"{ROOT}/data/phase2_downloads/p23_kidney_rediportal_r2"
OUT = f"{ROOT}/results/phase2/p23_kidney"
LOG = f"{ROOT}/logs/phase2_p23_kidney_c1_rediportal.log"
URL = "https://rediportal.cloud.ba.infn.it/download/TABLE1_hg38_v3.txt.gz"
SEARCH_URL = "https://rediportal.cloud.ba.infn.it/atlas/search.html"
HEAD_MB = 40
os.makedirs(DL, exist_ok=True); os.makedirs(OUT, exist_ok=True)
CORE = {"CELA2B": ("chr1", 15490612), "ALDOA": ("chr16", 30068553),
        "DNASE1": ("chr16", 3678761), "RABGEF1": ("chr7", 66740097)}
MAGIC = b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00BC\x02\x00"


def log(*a):
    s = time.strftime("[%H:%M:%S] ") + " ".join(str(x) for x in a)
    print(s, flush=True)
    with open(LOG, "a", encoding="utf-8") as f: f.write(s + "\n")


def http(url, rng=None, method="GET"):
    req = urllib.request.Request(url, method=method)
    if rng: req.add_header("Range", "bytes=%d-%d" % rng)
    last = None
    for k in range(5):
        try:
            with urllib.request.urlopen(req, timeout=180) as r:
                return r.headers, (r.read() if method == "GET" else b"")
        except Exception as e:
            last = e; time.sleep(3 * (k + 1))
    raise RuntimeError(f"HTTP failed {url} {rng}: {last}")


def chunk(off, n):
    p = f"{DL}/range_{off}_{n}.bin"
    if os.path.exists(p) and os.path.getsize(p) == n:
        return open(p, "rb").read()
    _, b = http(URL, (off, off + n - 1))
    if len(b) != n and off + len(b) != SIZE:
        raise RuntimeError(f"short range read at {off}: {len(b)} of {n}")
    with open(p + ".tmp", "wb") as f:
        f.write(b); f.flush(); os.fsync(f.fileno())
    os.replace(p + ".tmp", p)
    return b


def inflate_blocks(buf, start):
    """Decompress consecutive BGZF blocks from buf[start:]; verify CRC32/ISIZE; stop at a truncated block."""
    out, i, nblk = [], start, 0
    while i + 18 <= len(buf) and buf[i:i + 16] == MAGIC:
        bsize = struct.unpack("<H", buf[i + 16:i + 18])[0] + 1
        if i + bsize > len(buf): break
        payload = buf[i + 18:i + bsize - 8]
        crc, isize = struct.unpack("<II", buf[i + bsize - 8:i + bsize])
        data = zlib.decompress(payload, -15)
        if zlib.crc32(data) & 0xffffffff != crc or len(data) != isize:
            raise RuntimeError(f"BGZF CRC/ISIZE failure at block offset {i}")
        out.append(data); i += bsize; nblk += 1
    return b"".join(out), nblk, i


def records_from(off, n=262144):
    buf = chunk(off, n)
    j = 0 if off == 0 else buf.find(MAGIC)
    txt, nb = b"", 0
    while j >= 0:
        try:
            txt, nb, _ = inflate_blocks(buf, j)
            if nb: break
        except (zlib.error, RuntimeError):
            nb = 0
        j = buf.find(MAGIC, j + 1)
    if j < 0 or not nb: raise RuntimeError(f"no valid BGZF block in range at {off}")
    lines = txt.decode("utf-8", "replace").split("\n")
    if off != 0: lines = lines[1:]          # first line may start mid-record
    lines = lines[:-1]                      # last line may be cut
    return [f for f in (l.split("\t") for l in lines) if len(f) == len(HEADER) and f[0] != "Accession" and f[2].isdigit()]


hdr, _ = http(URL, method="HEAD")
SIZE = int(hdr["Content-Length"])
log(f"=== v2 run; REDIportal TABLE1_hg38_v3 Content-Length={SIZE}; cache dir {DL}")
headbuf = chunk(0, HEAD_MB * 1024 * 1024)
assert headbuf[:16] == MAGIC, "not BGZF"
txt, nb, used = inflate_blocks(headbuf, 0)
lines = txt.decode("utf-8", "replace").split("\n")
HEADER = lines[0].split("\t")
log(f"head chunk: {nb} BGZF blocks CRC32+ISIZE verified covering bytes 0..{used} of {len(headbuf)} "
    f"(remainder = one partial block); {len(lines) - 2} complete records")
COL = {c: k for k, c in enumerate(HEADER)}
for c in ["Accession", "Region", "Position", "Ref", "Ed", "Strand", "Gene.wgEncodeGencodeBasicV45",
          "nSamples", "nTissues", "sTissue", "sBody", "nBodySites", "PlotsBody"]:
    assert c in COL, c
head_recs = [l.split("\t") for l in lines[1:-1] if l]
assert all(len(f) == len(HEADER) for f in head_recs)

# ---- body-site / tissue vocabularies from REDIportal's own search page ----
_, page = http(SEARCH_URL)
page = page.decode("utf-8", "replace")
open(f"{DL}/search.html", "w", encoding="utf-8").write(page)
def jsarr(name):
    s = page.index(f"var {name} = ["); e = page.index("];", s)
    return [x.strip().strip("'") for x in page[s + len(f"var {name} = ["):e].split("',")]
BODY, TISS = jsarr("bhg"), jsarr("thg")
assert len(BODY) == 56 and len(TISS) == 31, (len(BODY), len(TISS))
B2T = {}
for b in BODY:
    pre = b.split(" - ")[0]
    m = {"Adipose": "Adipose Tissue", "Artery": "Blood Vessel", "Brain": "Brain", "Breast": "Breast",
         "Cervix": "Cervix Uteri", "Colon": "Colon", "Esophagus": "Esophagus", "Heart": "Heart", "Kidney": "Kidney",
         "Muscle": "Muscle", "Skin": "Skin", "Small Intestine": "Small Intestine", "Minor Salivary Gland": "Salivary Gland",
         "Nerve": "Nerve", "Whole Blood": "Blood"}.get(pre, pre)
    if b == "Cells - EBV-transformed lymphocytes": m = "Blood"
    if b == "Cells - Leukemia cell line (CML)": m = "Bone Marrow"
    if b == "Cells - Transformed fibroblasts": m = "Skin"
    B2T[b] = m
assert set(B2T.values()) <= set(TISS), set(B2T.values()) - set(TISS)
agree = 0
for f in head_recs:
    sb, st = f[COL["sBody"]], f[COL["sTissue"]]
    implied = {B2T[BODY[k]] for k, ch in enumerate(sb) if ch == "1"}
    flagged = {TISS[k] for k, ch in enumerate(st) if ch == "1"}
    agree += implied == flagged
BODY_ORDER_CHECK = f"{agree}/{len(head_recs)} head-region records: tissues implied by sBody (search.html order) == sTissue flags"
log("body-site order check:", BODY_ORDER_CHECK)

with gzip.open(f"{OUT}/rediportal_head_region.tsv.gz", "wt") as o:
    o.write("chrom\tpos\tref\ted\tstrand\tgene\tnSamples\n")
    for f in head_recs:
        o.write("\t".join([f[COL["Region"]], f[COL["Position"]], f[COL["Ref"]], f[COL["Ed"]], f[COL["Strand"]],
                           f[COL["Gene.wgEncodeGencodeBasicV45"]], f[COL["nSamples"]]]) + "\n")
log(f"head region: {head_recs[0][COL['Region']]}:{head_recs[0][COL['Position']]} .. "
    f"{head_recs[-1][COL['Region']]}:{head_recs[-1][COL['Position']]}  n={len(head_recs)}")

# ---- chromosome order, from a coarse scan; must be monotone under the observed rank ----
coarse = []
for k in range(1, 40):
    off = int(SIZE * k / 40)
    r = records_from(off, 131072)
    coarse.append((off, r[0][COL["Region"]], int(r[0][COL["Position"]])))
order = []
for c in [head_recs[0][COL["Region"]]] + [c for _, c, _ in coarse]:
    if c not in order: order.append(c)
rank = {c: k for k, c in enumerate(order)}
keys = [(rank[c], p) for _, c, p in coarse]
assert keys == sorted(keys), "coarse scan not monotone - sort order assumption fails"
log("chromosome order observed (monotone over 39 probes):", order)


def key(off):
    f = records_from(off, 131072)[0]
    return (rank.get(f[COL["Region"]], 999), int(f[COL["Position"]]))


def locate(chrom, pos):
    if chrom not in rank: raise RuntimeError(f"{chrom} not seen in coarse scan")
    tgt = (rank[chrom], pos - 12)
    lo, hi = 0, SIZE - 300000
    while hi - lo > 200000:
        mid = (lo + hi) // 2
        if key(mid) < tgt: lo = mid
        else: hi = mid
    found, off, passed = {}, lo, False
    for _ in range(20):
        r = records_from(off, 262144)
        for f in r:
            c, p = f[COL["Region"]], int(f[COL["Position"]])
            if c == chrom and abs(p - pos) <= 12: found[(c, p)] = f
        last = r[-1]
        if (rank.get(last[COL["Region"]], 999), int(last[COL["Position"]])) > (rank[chrom], pos + 12):
            passed = True; break
        off += 200000
    first = r[0] if r else None
    if not passed: raise RuntimeError(f"scan did not pass {chrom}:{pos}+12")
    return [found[k] for k in sorted(found)]


rows = []
kc, kd = BODY.index("Kidney - Cortex"), BODY.index("Kidney")
for g, (c, p) in CORE.items():
    recs = locate(c, p)
    log(f"{g} {c}:{p}: {len(recs)} distinct REDIportal positions within +/-12 bp: "
        + ", ".join(f"{int(f[COL['Position']]) - p:+d}{f[COL['Strand']]}" for f in recs))
    for f in recs:
        sb = f[COL["sBody"]]; pb = f[COL["PlotsBody"]].split("-")
        assert len(sb) == 56 and len(pb) == 56, (len(sb), len(pb))
        rows.append(dict(core_gene=g, edsite_id=f"{c}_{p}", chrom=f[COL["Region"]], pos=int(f[COL["Position"]]),
                         offset_from_edsite=int(f[COL["Position"]]) - p, ref=f[COL["Ref"]], ed=f[COL["Ed"]],
                         strand=f[COL["Strand"]], gene=f[COL["Gene.wgEncodeGencodeBasicV45"]],
                         nSamples=f[COL["nSamples"]], nBodySites=f[COL["nBodySites"]],
                         kidney_cortex_flag=sb[kc], kidney_cortex_PlotsBody_raw=pb[kc],
                         kidney_flag=sb[kd], kidney_PlotsBody_raw=pb[kd],
                         edited_body_sites=";".join(BODY[k] for k, ch in enumerate(sb) if ch == "1")))
cols = list(rows[0].keys())
with open(f"{OUT}/rediportal_core_windows.tsv", "w", encoding="utf-8") as o:
    o.write("\t".join(cols) + "\n")
    for r in rows: o.write("\t".join(str(r[c]) for c in cols) + "\n")
json.dump(dict(url=URL, content_length=SIZE, format="BGZF (block CRC32+ISIZE verified for every block read)",
               cache_dir=DL, head_chunk_bytes=len(headbuf), head_bytes_crc_verified=used, header=HEADER,
               body_site_order_source=SEARCH_URL + " JS array 'bhg' (56 entries) / 'thg' (31)",
               body_site_order_check=BODY_ORDER_CHECK, body_sites=BODY, tissues=TISS,
               PlotsBody_note="56 dash-separated groups of 6 comma-separated numbers; meaning undocumented on the "
                              "download page - reported raw, not interpreted",
               chrom_order=order, fetched=time.strftime("%Y-%m-%d %H:%M:%S")),
          open(f"{OUT}/rediportal_provenance.json", "w"), indent=1)
log(f"WROTE rediportal_core_windows.tsv ({len(rows)} rows)")
