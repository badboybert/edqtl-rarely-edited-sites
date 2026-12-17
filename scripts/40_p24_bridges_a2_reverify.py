#!/usr/bin/env python
"""
40_p24_bridges_a2_reverify.py  (P2.4, post-crash re-verification + re-extraction; read-only on inputs)

A previous run of P2.4 was killed by a machine crash (~18:53, 2026-10-14). Its extracts are treated as
UNVERIFIED. This script re-derives every input from the source files into results/phase2/p24_bridges/extract_v2/
and byte-compares each re-extract with the crashed run's copy in extract/ (reported, never trusted).

Units (each writes extract_v2/verify_<unit>.json as its checkpoint; re-running skips finished units):
  tissue <T>   GTEx public nominal.allpairs for T: live GCS metadata (size, md5Hash) fetched NOW, local size,
               MD5 recomputed over the full stream, every gzip member's CRC32+ISIZE verified by zlib;
               rows for the 4 core sites -> extract_v2/allpairs_core_<T>.tsv; positive control vs
               results/stageB/edqtl_cis_<T>.tsv (coloc input of record) row-for-row.
  lookup       GTEx v8 WGS lookup table (shared download data/phase2_downloads/gtex_v8_lookup/): same checks;
               rows within +-1.3 Mb (GRCh38) of the 4 sites -> extract_v2/gtex_lookup_windows.tsv.
  other        (i) official GTEx v8 edQTL .edsite / .signif rows for the 4 sites in all tissues;
               (ii) CKDGen eGFR (GCST008059) and Wuttke 2019 BUN EA regional rows: live server Content-Length vs
               local bytes, full gzip read (CRC verified); (iii) 1000G EUR .bim rows in the same regions.
Run:  python -I scripts/40_p24_bridges_a2_reverify.py tissue Pancreas   (etc.)
Log:  logs/phase2_p24_bridges_a2_<unit>.log (flushed)
"""
import sys, os, json, zlib, hashlib, base64, time, gzip, glob, urllib.request, urllib.parse

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
P24 = os.path.join(ROOT, "results", "phase2", "p24_bridges")
OUT = os.path.join(P24, "extract_v2")
OLD = os.path.join(P24, "_crashed_run_2026-10-14", "extract")   # crashed-run copies (moved here after verification)
os.makedirs(OUT, exist_ok=True)
SITES = ["chr1_15490612", "chr16_30068553", "chr16_3678761", "chr7_66740097"]
mode = sys.argv[1]
unit = sys.argv[2] if mode == "tissue" else mode
LOG = open(os.path.join(ROOT, "logs", f"phase2_p24_bridges_a2_{unit}.log"), "a", buffering=1)


def say(*a):
    m = f"[{time.strftime('%H:%M:%S')}] {unit}: " + " ".join(str(x) for x in a)
    print(m, flush=True); LOG.write(m + "\n")


def gcs_meta(obj):
    url = "https://storage.googleapis.com/storage/v1/b/adult-gtex/o/" + urllib.parse.quote(obj, safe="")
    with urllib.request.urlopen(url, timeout=60) as r:
        j = json.load(r)
    return {k: j.get(k) for k in ("name", "generation", "size", "md5Hash", "crc32c", "updated")}


def head_len(url):
    req = urllib.request.Request(url, method="HEAD")
    with urllib.request.urlopen(req, timeout=60) as r:
        return int(r.headers["Content-Length"]), r.headers.get("Last-Modified"), r.headers.get("ETag")


def sha256(fp):
    if not os.path.exists(fp):
        return None
    h = hashlib.sha256()
    with open(fp, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def stream_lines(fp, chunk=1 << 24):
    """Yield blocks of complete decompressed lines; md5 of the compressed bytes; zlib checks CRC32+ISIZE of every
    gzip member and raises on mismatch; a stream ending inside a member raises (truncation)."""
    h = hashlib.md5(); nbytes = 0
    d = zlib.decompressobj(zlib.MAX_WBITS | 16)
    pending = False; rest = b""; members = 0
    with open(fp, "rb") as f:
        while True:
            raw = f.read(chunk)
            if not raw:
                break
            h.update(raw); nbytes += len(raw)
            data = raw; out = []
            while data:
                out.append(d.decompress(data)); pending = True
                if d.eof:
                    members += 1; pending = False
                    data = d.unused_data
                    d = zlib.decompressobj(zlib.MAX_WBITS | 16)
                else:
                    data = b""
            out = b"".join(out)
            if out:
                buf = rest + out
                cut = buf.rfind(b"\n")
                if cut < 0:
                    rest = buf; continue
                yield buf[:cut + 1]
                rest = buf[cut + 1:]
    if pending:
        raise IOError("gzip stream truncated: last member has no trailer")
    if rest:
        yield rest
    stream_lines.result = dict(bytes=nbytes, md5_b64=base64.b64encode(h.digest()).decode(), members=members)


def compare_old(name):
    a, b = sha256(os.path.join(OUT, name)), sha256(os.path.join(OLD, name))
    st = ("crashed-run copy absent" if b is None else
          ("byte-identical to crashed-run copy" if a == b else "DIFFERS from crashed-run copy"))
    return dict(file=name, sha256_v2=a, sha256_crashed_run=b, status=st)


J = os.path.join(OUT, f"verify_{unit}.json")
if os.path.exists(J):
    say("checkpoint exists, skip"); sys.exit(0)
t0 = time.time()

if mode == "tissue":
    T = unit
    fp = os.path.join(ROOT, "data", "gtex_allpairs", T, f"{T}.nominal.allpairs.txt.gz")
    meta = gcs_meta(f"bulk-qtl/v8/editing-qtl/all_associations/{T}.nominal.allpairs.txt.gz")
    size = os.path.getsize(fp)
    say(f"local {size} bytes; live GCS size {meta['size']} md5 {meta['md5Hash']}")
    assert size == int(meta["size"]), "SIZE MISMATCH vs live GCS object"
    keys = [s.encode() + b"\t" for s in SITES]
    found = {s: [] for s in SITES}
    nrows = 0; hdr = None; nblk = 0
    for blk in stream_lines(fp):
        if hdr is None:
            hdr = blk.split(b"\n", 1)[0].decode().rstrip("\r").split("\t")
        nrows += blk.count(b"\n")
        for s, k in zip(SITES, keys):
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
            say(f"progress {nrows:,} lines {time.time()-t0:.0f}s kept " + ",".join(f"{s}:{len(v)}" for s, v in found.items()))
    r = stream_lines.result
    assert r["bytes"] == int(meta["size"]), "streamed bytes != live GCS size"
    assert r["md5_b64"] == meta["md5Hash"], "MD5 MISMATCH vs live GCS md5Hash"
    assert hdr == ["gene_id", "variant_id", "tss_distance", "ma_samples", "ma_count", "maf",
                   "pval_nominal", "slope", "slope_se"], hdr
    # every extracted row must have 9 fields and start with its site id
    for s in SITES:
        for l in found[s]:
            p = l.split("\t")
            assert len(p) == 9 and p[0] == s, l
    name = f"allpairs_core_{T}.tsv"
    with open(os.path.join(OUT, name), "w", newline="\n") as o:
        o.write("\t".join(hdr) + "\n")
        for s in SITES:
            for l in found[s]:
                o.write(l + "\n")
    cache = {s: [] for s in SITES}
    with open(os.path.join(ROOT, "results", "stageB", f"edqtl_cis_{T}.tsv")) as f:
        f.readline()
        for l in f:
            p = l.rstrip("\n").rstrip("\r").split("\t")
            if p[0] in cache:
                cache[p[0]].append("\t".join(p))
    pc = {}
    for s in SITES:
        mine = ["\t".join([p[0], p[1], p[2], p[5], p[6], p[7], p[8]]) for p in (l.split("\t") for l in found[s])]
        c = cache[s]
        pc[s] = dict(allpairs_rows=len(found[s]), cache_rows=len(c),
                     status=("site not in this tissue's coloc-input cache" if not c else
                             ("IDENTICAL row-for-row" if mine == c else "DIFFERENT")))
    res = dict(unit=T, file=os.path.relpath(fp, ROOT), live_gcs=meta, local_bytes=size, streamed_bytes=r["bytes"],
               md5_b64_recomputed=r["md5_b64"], md5_match_live_gcs=True, gzip_members=r["members"],
               gzip_crc="zlib verified CRC32+ISIZE of every member", lines_including_header=nrows,
               positive_control_vs_stageB_cache=pc, vs_crashed_run=compare_old(name),
               elapsed_s=round(time.time() - t0, 1))

elif mode == "lookup":
    obj = "references/v8/reference-tables/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_838Indiv_Analysis_Freeze.lookup_table.txt.gz"
    fp = os.path.join(ROOT, "data", "phase2_downloads", "gtex_v8_lookup", os.path.basename(obj))
    meta = gcs_meta(obj)
    size = os.path.getsize(fp)
    say(f"local {size} bytes; live GCS size {meta['size']} md5 {meta['md5Hash']}")
    assert size == int(meta["size"])
    win = {}
    for s in SITES:
        c, p = s.split("_"); win.setdefault(c.encode(), []).append((int(p) - 1_300_000, int(p) + 1_300_000))
    name = "gtex_lookup_windows.tsv"
    nrows = 0; kept = 0; hdr = None; nblk = 0
    with open(os.path.join(OUT, name), "w", newline="\n") as o:
        for blk in stream_lines(fp):
            for l in blk.split(b"\n"):
                if not l:
                    continue
                nrows += 1
                if hdr is None:
                    hdr = l.decode().rstrip("\r"); o.write(hdr + "\n"); continue
                p = l.split(b"\t", 3)
                w = win.get(p[1])
                if w:
                    pos = int(p[2])
                    if any(a <= pos <= b for a, b in w):
                        o.write(l.decode().rstrip("\r") + "\n"); kept += 1
            nblk += 1
            if nblk % 20 == 0:
                say(f"progress {nrows:,} lines kept {kept:,}")
    r = stream_lines.result
    assert r["bytes"] == int(meta["size"])
    assert r["md5_b64"] == meta["md5Hash"], "lookup MD5 mismatch vs live GCS"
    assert hdr.split("\t") == ["variant_id", "chr", "variant_pos", "ref", "alt", "num_alt_per_site",
                               "rs_id_dbSNP151_GRCh38p7", "variant_id_b37"], hdr
    res = dict(unit="lookup", file=os.path.relpath(fp, ROOT), live_gcs=meta, local_bytes=size,
               md5_b64_recomputed=r["md5_b64"], md5_match_live_gcs=True, gzip_members=r["members"],
               lines_including_header=nrows, rows_kept_in_windows=kept, windows="site +-1.3 Mb GRCh38",
               note="crashed-run gtex_lookup_chr1_7_16.tsv is superseded (not used)",
               elapsed_s=round(time.time() - t0, 1))

elif mode == "other":
    EDX = os.path.join(ROOT, "data", "edqtl", "extracted")
    res = dict(unit="other")
    # (i) official call set
    tissues = sorted(os.path.basename(p).replace(".edsite.txt.gz", "") for p in glob.glob(os.path.join(EDX, "*.edsite.txt.gz")))
    say(f"official: {len(tissues)} tissues")
    with open(os.path.join(OUT, "official_edsite_core.tsv"), "w", newline="\n") as o1, \
         open(os.path.join(OUT, "official_signif_core.tsv"), "w", newline="\n") as o2:
        h1 = h2 = False
        for t in tissues:
            with gzip.open(os.path.join(EDX, f"{t}.edsite.txt.gz"), "rt") as f:
                hdr = f.readline().rstrip("\n")
                if not h1:
                    o1.write("tissue\t" + hdr + "\n"); h1 = True
                for l in f:
                    if l.split("\t", 1)[0] in SITES:
                        o1.write(t + "\t" + l)
            with gzip.open(os.path.join(EDX, f"{t}.signif_variant_site_pairs.txt.gz"), "rt") as f:
                hdr = f.readline().rstrip("\n")
                if not h2:
                    o2.write("tissue\t" + hdr + "\n"); h2 = True
                for l in f:
                    if l.split("\t", 2)[1] in SITES:
                        o2.write(t + "\t" + l)
    res["official_tissues"] = len(tissues)
    # (ii) GWAS: server Content-Length + full gzip read; regions generous on GRCh37 and GRCh38
    REG = [("1", 13_500_000, 18_000_000), ("7", 64_000_000, 69_000_000),
           ("16", 1_500_000, 6_000_000), ("16", 28_000_000, 32_000_000)]
    inreg = lambda c, p: any(c == rc and a <= p <= b for rc, a, b in REG)
    G = {"eGFR": ((__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/paper 6/analysis/data/outcomes/eGFR_GCST008059.txt.gz"),
                  "https://ckdgen.imbi.uni-freiburg.de/files/Wuttke2019/20171017_MW_eGFR_overall_EA_nstud42.dbgap.txt.gz"),
         "BUN": (os.path.join(ROOT, "data", "gwas", "BUN_EA_Wuttke2019.txt.gz"),
                 "https://ckdgen.imbi.uni-freiburg.de/files/Wuttke2019/BUN_overall_EA_YL_20171108_METAL1_nstud24.dbgap.txt.gz")}
    for nm, (fp, url) in G.items():
        cl, lm, et = head_len(url)
        size = os.path.getsize(fp)
        say(f"{nm}: local {size} bytes; server Content-Length {cl} ({url})")
        assert size == cl, f"{nm} size mismatch vs server"
        n = k = 0; nmax = 0
        with gzip.open(fp, "rt") as f, open(os.path.join(OUT, f"gwas_{nm}_region.tsv"), "w", newline="\n") as o:
            hdr = f.readline().split()
            assert hdr == ["Chr", "Pos_b37", "RSID", "Allele1", "Allele2", "Freq1", "Effect", "StdErr",
                           "P-value", "n_total_sum"], hdr
            o.write("\t".join(hdr) + "\n")
            for l in f:
                n += 1
                p = l.split()
                nmax = max(nmax, int(float(p[9])))
                if inreg(p[0], int(p[1])):
                    o.write("\t".join(p) + "\n"); k += 1
        res[f"gwas_{nm}"] = dict(file=fp, url=url, server_content_length=cl, server_last_modified=lm, server_etag=et,
                                 local_bytes=size, size_match=True, rows_scanned=n, rows_kept=k,
                                 max_n_total_sum_genomewide=nmax,
                                 gzip="full read by gzip module (CRC32/ISIZE verified; EOFError on truncation)")
        say(f"{nm}: scanned {n:,} kept {k:,}; genome-wide max n_total_sum {nmax}")
    # (iii) 1000G EUR bim rows
    REF = (__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/lhcmr_eas_refs/1000G_EUR_Phase3_plink")
    with open(os.path.join(OUT, "bim_region.tsv"), "w", newline="\n") as o:
        o.write("chr\trsid\tcm\tpos\tA1\tA2\n")
        for c in ("1", "7", "16"):
            with open(os.path.join(REF, f"1000G.EUR.QC.{c}.bim")) as f:
                for l in f:
                    p = l.split()
                    if inreg(p[0], int(p[3])):
                        o.write("\t".join(p) + "\n")
    res["vs_crashed_run"] = [compare_old(n) for n in ("official_edsite_core.tsv", "official_signif_core.tsv",
                                                      "gwas_eGFR_region.tsv", "gwas_BUN_region.tsv", "bim_region.tsv")]
    res["elapsed_s"] = round(time.time() - t0, 1)

json.dump(res, open(J + ".tmp", "w"), indent=1)
os.replace(J + ".tmp", J)
say("DONE", json.dumps(res.get("vs_crashed_run", ""))[:600])
