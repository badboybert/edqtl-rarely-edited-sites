#!/usr/bin/env python
"""
40_p24_bridges_a_extract.py  (P2.4 part a, step 1)

For one GTEx tissue, in ONE streaming pass over the full public nominal.allpairs file:
  1. integrity: local size == GCS object size (object_metadata.json); MD5 (computed here) == GCS md5Hash;
     gzip CRC32/ISIZE verified by zlib for every member (raises on mismatch / truncation).
  2. extract every row for the four kidney-core editing sites (all 9 columns).
  3. positive control: rows for these sites in results/stageB/edqtl_cis_<T>.tsv (the coloc input of record,
     7 columns) must be reproduced row-for-row by the fresh extraction.
Also (mode 'lookup'): verify the GTEx v8 lookup table downloaded by another Phase-2 producer
(data/phase2_downloads/gtex_v8_lookup/) against the GCS object (size + MD5 queried live by the caller and
passed on the command line) and extract rows for the chromosomes of the four sites.

Run (read-only on inputs; python -I because inputs are downloaded data):
  python -I scripts/40_p24_bridges_a_extract.py tissue <Tissue>
  python -I scripts/40_p24_bridges_a_extract.py lookup <gcs_size> <gcs_md5_b64>
Checkpoint: skips a tissue whose <T>_integrity.json exists. Progress: logs/phase2_p24_bridges_extract_<T>.log
"""
import sys, os, json, zlib, hashlib, base64, time

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
OUT = os.path.join(ROOT, "results", "phase2", "p24_bridges", "extract")
os.makedirs(OUT, exist_ok=True)
LOGD = os.path.join(ROOT, "logs")
SITES = ["chr1_15490612", "chr16_30068553", "chr16_3678761", "chr7_66740097"]

mode = sys.argv[1]
tag = sys.argv[2] if mode == "tissue" else "lookup"
LOG = open(os.path.join(LOGD, f"phase2_p24_bridges_extract_{tag}.log"), "a", buffering=1)


def say(*a):
    msg = f"[{time.strftime('%H:%M:%S')}] {tag}: " + " ".join(str(x) for x in a)
    print(msg, flush=True)
    LOG.write(msg + "\n")


def stream_lines(fp, chunk=1 << 24):
    """Yield decompressed blocks of complete lines; record md5/bytes/members in stream_lines.result.
    zlib verifies each gzip member's CRC32 + ISIZE (raises on mismatch); a stream that ends inside a
    member (truncation) leaves `pending` True and raises here."""
    h = hashlib.md5()
    nbytes = 0
    d = zlib.decompressobj(zlib.MAX_WBITS | 16)
    pending = False
    rest = b""
    members = 0
    with open(fp, "rb") as f:
        while True:
            raw = f.read(chunk)
            if not raw:
                break
            h.update(raw)
            nbytes += len(raw)
            data = raw
            out = []
            while data:
                out.append(d.decompress(data))
                pending = True
                if d.eof:
                    members += 1
                    pending = False
                    data = d.unused_data
                    d = zlib.decompressobj(zlib.MAX_WBITS | 16)
                else:
                    data = b""
            out = b"".join(out)
            if out:
                buf = rest + out
                cut = buf.rfind(b"\n")
                if cut < 0:
                    rest = buf
                    continue
                yield buf[:cut + 1]
                rest = buf[cut + 1:]
    if pending:
        raise IOError("gzip stream truncated: last member has no trailer")
    if rest:
        yield rest
    stream_lines.result = dict(bytes=nbytes, md5_b64=base64.b64encode(h.digest()).decode(), members=members)


if mode == "tissue":
    T = tag
    J = os.path.join(OUT, f"{T}_integrity.json")
    if os.path.exists(J):
        say("checkpoint exists, skip"); sys.exit(0)
    RAW = os.path.join(ROOT, "data", "gtex_allpairs", T)
    fp = os.path.join(RAW, f"{T}.nominal.allpairs.txt.gz")
    meta = json.load(open(os.path.join(RAW, "object_metadata.json")))
    size = os.path.getsize(fp)
    say(f"local {size} bytes; GCS object {meta['size']} bytes")
    assert size == int(meta["size"]), "SIZE MISMATCH (file incomplete) - use results/stageB cache instead"
    keys = [s.encode() + b"\t" for s in SITES]
    found = {s: [] for s in SITES}
    nrows = 0
    hdr = None
    t0 = time.time()
    nblk = 0
    for blk in stream_lines(fp):
        if hdr is None:
            first = blk.split(b"\n", 1)[0]
            hdr = first.decode().rstrip("\r").split("\t")
        nrows += blk.count(b"\n")
        for s, k in zip(SITES, keys):
            # rows begin at line starts; a site's rows are scanned with find on "\n<site>\t"
            if blk.startswith(k):
                pos = 0
            else:
                pos = blk.find(b"\n" + k)
                pos = pos + 1 if pos >= 0 else -1
            while pos >= 0:
                end = blk.find(b"\n", pos)
                found[s].append(blk[pos:end].decode().rstrip("\r"))
                nxt = blk.find(b"\n" + k, end)
                pos = nxt + 1 if nxt >= 0 else -1
        nblk += 1
        if nblk % 50 == 0:
            say(f"progress: {nrows:,} lines, {time.time()-t0:.0f}s, rows kept "
                + ",".join(f"{s}:{len(v)}" for s, v in found.items()))
    r = stream_lines.result
    say(f"stream done: {nrows:,} lines incl header; {r['bytes']} bytes; md5 {r['md5_b64']}; gzip members {r['members']}")
    assert r["bytes"] == int(meta["size"]), "streamed byte count != GCS size"
    assert r["md5_b64"] == meta["md5Hash"], "MD5 MISMATCH vs GCS md5Hash"
    assert hdr == ["gene_id", "variant_id", "tss_distance", "ma_samples", "ma_count", "maf",
                   "pval_nominal", "slope", "slope_se"], hdr
    # write extraction
    ofp = os.path.join(OUT, f"allpairs_core_{T}.tsv")
    with open(ofp, "w", newline="\n") as o:
        o.write("\t".join(hdr) + "\n")
        for s in SITES:
            for l in found[s]:
                o.write(l + "\n")
    # positive control vs the coloc-input cache (7 columns: site rsid tss maf pval slope slope_se)
    cache = os.path.join(ROOT, "results", "stageB", f"edqtl_cis_{T}.tsv")
    pc = {}
    with open(cache) as f:
        f.readline()
        cache_rows = {s: [] for s in SITES}
        for l in f:
            p = l.rstrip("\n").rstrip("\r").split("\t")
            if p[0] in cache_rows:
                cache_rows[p[0]].append("\t".join(p))
    for s in SITES:
        mine = []
        for l in found[s]:
            p = l.split("\t")
            mine.append("\t".join([p[0], p[1], p[2], p[5], p[6], p[7], p[8]]))
        c = cache_rows[s]
        pc[s] = dict(allpairs_rows=len(found[s]), cache_rows=len(c),
                     identical=(mine == c) if c else None,
                     status=("cache absent for this site/tissue (not a coloc input here)" if not c else
                             ("IDENTICAL row-for-row" if mine == c else "DIFFERENT")))
    res = dict(tissue=T, file=os.path.relpath(fp, ROOT), gcs=meta, local_bytes=size,
               streamed_bytes=r["bytes"], md5_b64_computed=r["md5_b64"], md5_match=True, size_match=True,
               gzip_members=r["members"], gzip_crc_verified="zlib verified CRC32+ISIZE of every member (no exception)",
               lines_including_header=nrows, header=hdr, positive_control_vs_stageB_cache=pc,
               elapsed_s=round(time.time() - t0, 1))
    json.dump(res, open(J, "w"), indent=1)
    say("WROTE", ofp, "and", J)
    for s, v in pc.items():
        say(f"  {s}: {v}")

elif mode == "lookup":
    gsize, gmd5 = int(sys.argv[2]), sys.argv[3]
    J = os.path.join(OUT, "gtex_lookup_integrity.json")
    if os.path.exists(J):
        say("checkpoint exists, skip"); sys.exit(0)
    fp = os.path.join(ROOT, "data", "phase2_downloads", "gtex_v8_lookup",
                      "GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_838Indiv_Analysis_Freeze.lookup_table.txt.gz")
    size = os.path.getsize(fp)
    say(f"lookup local {size} bytes; GCS {gsize}")
    assert size == gsize, "lookup size mismatch"
    keep_chr = {b"chr1", b"chr7", b"chr16"}
    ofp = os.path.join(OUT, "gtex_lookup_chr1_7_16.tsv")
    nrows = 0
    hdr = None
    with open(ofp, "w", newline="\n") as o:
        for blk in stream_lines(fp):
            for l in blk.split(b"\n"):
                if not l:
                    continue
                nrows += 1
                if hdr is None:
                    hdr = l.decode().rstrip("\r")
                    o.write(hdr + "\n")
                    continue
                c = l.split(b"\t", 2)[1]
                if c in keep_chr:
                    o.write(l.decode().rstrip("\r") + "\n")
            nblk = getattr(stream_lines, "nblk", 0) + 1
            stream_lines.nblk = nblk
            if nblk % 20 == 0:
                say(f"progress: {nrows:,} lines")
    r = stream_lines.result
    say(f"lookup stream done: {nrows:,} lines; md5 {r['md5_b64']} vs GCS {gmd5}")
    assert r["bytes"] == gsize
    assert r["md5_b64"] == gmd5, "lookup MD5 mismatch"
    json.dump(dict(file=os.path.relpath(fp, ROOT), gcs_size=gsize, gcs_md5=gmd5, local_bytes=size,
                   md5_b64_computed=r["md5_b64"], md5_match=True, lines=nrows, header=hdr,
                   gzip_members=r["members"]), open(J, "w"), indent=1)
    say("WROTE", ofp, J)
