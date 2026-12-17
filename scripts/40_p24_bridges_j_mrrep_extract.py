#!/usr/bin/env python
"""
40_p24_bridges_j_mrrep_extract.py  (P2.4 fix round 1: inputs for the MR-representative-site source bridge)

Verifier defect (bridge_bun, major): the registry's gene-level MR representative (registry/coloc_records.tsv cols
mr_rep_site / mr_rep_tissue / mr_rep_rsid) is a DIFFERENT editing site from the coloc site for CELA2B, DNASE1 and
RABGEF1, and the allpairs-vs-official bridge had only been run at the coloc sites. This script extracts the inputs
needed to run the same bridge at the MR-representative sites (read-only on all inputs).

Units (each writes extract_mrrep/verify_<unit>.json as its checkpoint; re-running skips finished units):
  tissue <T>  stream GTEx public nominal.allpairs for T (the same local file a2 verified against live GCS):
              local bytes == a2's verified size, MD5 recomputed over the full stream == a2's live-GCS md5Hash,
              every gzip member's CRC32+ISIZE verified by zlib; rows for the MR-rep site(s) of that tissue ->
              extract_mrrep/allpairs_mrrep_<T>.tsv; positive control vs results/stageB/edqtl_cis_<T>.tsv where the
              site is in that cache.
  official    official GTEx v8 .edsite / .signif_variant_site_pairs rows for the MR-rep sites (all tissues).
Run:  python -I scripts/40_p24_bridges_j_mrrep_extract.py tissue Pancreas | official
Log:  logs/phase2_p24_bridges_j_<unit>.log (flushed)
"""
import sys, os, json, zlib, hashlib, base64, time, gzip, glob
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
P24 = os.path.join(ROOT, "results", "phase2", "p24_bridges")
OUT = os.path.join(P24, "extract_mrrep"); os.makedirs(OUT, exist_ok=True)
CORE = ["chr1_15490612", "chr16_30068553", "chr16_3678761", "chr7_66740097"]
mode = sys.argv[1]
unit = sys.argv[2] if mode == "tissue" else mode
LOG = open(os.path.join(ROOT, "logs", f"phase2_p24_bridges_j_{unit}.log"), "a", buffering=1)


def say(*a):
    m = f"[{time.strftime('%H:%M:%S')}] {unit}: " + " ".join(str(x) for x in a)
    print(m, flush=True); LOG.write(m + "\n")


reg = pd.read_csv(os.path.join(ROOT, "registry", "coloc_records.tsv"), sep="\t", dtype=str)
rec = reg[reg.editing_site.isin(CORE)]
MR = rec[["gene", "mr_rep_site", "mr_rep_tissue", "mr_rep_rsid"]].drop_duplicates()
assert MR.gene.is_unique, MR
MRSITES = sorted(MR.mr_rep_site.unique())


def stream_lines(fp, chunk=1 << 24):
    """Blocks of complete decompressed lines; MD5 of compressed bytes; zlib verifies CRC32+ISIZE of every member;
    a stream ending inside a member raises (truncation). Same logic as 40_p24_bridges_a2_reverify.py."""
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


J = os.path.join(OUT, f"verify_{unit}.json")
if os.path.exists(J):
    say("checkpoint exists, skip"); sys.exit(0)
t0 = time.time()

if mode == "tissue":
    T = unit
    sites = sorted(MR[MR.mr_rep_tissue == T].mr_rep_site.unique())
    assert sites, f"no MR-rep site in tissue {T}"
    ref = json.load(open(os.path.join(P24, "extract_v2", f"verify_{T}.json")))
    fp = os.path.join(ROOT, "data", "gtex_allpairs", T, f"{T}.nominal.allpairs.txt.gz")
    size = os.path.getsize(fp)
    say(f"sites {sites}; local {size} bytes; a2-verified live GCS size {ref['live_gcs']['size']} md5 {ref['live_gcs']['md5Hash']}")
    assert size == int(ref["live_gcs"]["size"]), "SIZE MISMATCH vs a2-verified live GCS size"
    keys = [s.encode() + b"\t" for s in sites]
    found = {s: [] for s in sites}
    nrows = 0; hdr = None; nblk = 0
    for blk in stream_lines(fp):
        if hdr is None:
            hdr = blk.split(b"\n", 1)[0].decode().rstrip("\r").split("\t")
        nrows += blk.count(b"\n")
        for s, k in zip(sites, keys):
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
    assert r["bytes"] == int(ref["live_gcs"]["size"]), "streamed bytes != verified size"
    assert r["md5_b64"] == ref["live_gcs"]["md5Hash"], "MD5 MISMATCH vs a2-verified live GCS md5Hash"
    assert hdr == ["gene_id", "variant_id", "tss_distance", "ma_samples", "ma_count", "maf",
                   "pval_nominal", "slope", "slope_se"], hdr
    for s in sites:
        assert found[s], f"no allpairs rows for {s}"
        for l in found[s]:
            p = l.split("\t")
            assert len(p) == 9 and p[0] == s, l
    name = f"allpairs_mrrep_{T}.tsv"
    with open(os.path.join(OUT, name), "w", newline="\n") as o:
        o.write("\t".join(hdr) + "\n")
        for s in sites:
            for l in found[s]:
                o.write(l + "\n")
    cache = {s: [] for s in sites}
    with open(os.path.join(ROOT, "results", "stageB", f"edqtl_cis_{T}.tsv")) as f:
        f.readline()
        for l in f:
            p = l.rstrip("\n").rstrip("\r").split("\t")
            if p[0] in cache:
                cache[p[0]].append("\t".join(p))
    pc = {}
    for s in sites:
        mine = ["\t".join([p[0], p[1], p[2], p[5], p[6], p[7], p[8]]) for p in (l.split("\t") for l in found[s])]
        c = cache[s]
        pc[s] = dict(allpairs_rows=len(found[s]), cache_rows=len(c),
                     status=("site not in this tissue's coloc-input cache" if not c else
                             ("IDENTICAL row-for-row" if mine == c else "DIFFERENT")))
    res = dict(unit=T, sites=sites, file=os.path.relpath(fp, ROOT), reference="extract_v2/verify_%s.json (a2: live GCS)" % T,
               local_bytes=size, streamed_bytes=r["bytes"], md5_b64_recomputed=r["md5_b64"],
               md5_match_verified_live_gcs=True, gzip_members=r["members"],
               gzip_crc="zlib verified CRC32+ISIZE of every member", lines_including_header=nrows,
               positive_control_vs_stageB_cache=pc, elapsed_s=round(time.time() - t0, 1))

elif mode == "official":
    EDX = os.path.join(ROOT, "data", "edqtl", "extracted")
    tissues = sorted(os.path.basename(p).replace(".edsite.txt.gz", "") for p in glob.glob(os.path.join(EDX, "*.edsite.txt.gz")))
    n1 = n2 = 0
    with open(os.path.join(OUT, "official_edsite_mrrep.tsv"), "w", newline="\n") as o1, \
         open(os.path.join(OUT, "official_signif_mrrep.tsv"), "w", newline="\n") as o2:
        h1 = h2 = False
        for t in tissues:
            with gzip.open(os.path.join(EDX, f"{t}.edsite.txt.gz"), "rt") as f:
                hdr = f.readline().rstrip("\n")
                if not h1:
                    o1.write("tissue\t" + hdr + "\n"); h1 = True
                for l in f:
                    if l.split("\t", 1)[0] in MRSITES:
                        o1.write(t + "\t" + l); n1 += 1
            with gzip.open(os.path.join(EDX, f"{t}.signif_variant_site_pairs.txt.gz"), "rt") as f:
                hdr = f.readline().rstrip("\n")
                if not h2:
                    o2.write("tissue\t" + hdr + "\n"); h2 = True
                for l in f:
                    if l.split("\t", 2)[1] in MRSITES:
                        o2.write(t + "\t" + l); n2 += 1
    res = dict(unit="official", mr_rep_sites=MRSITES, tissues_scanned=len(tissues), edsite_rows=n1, signif_rows=n2,
               mr_rep_table=MR.to_dict("records"), elapsed_s=round(time.time() - t0, 1))

json.dump(res, open(J + ".tmp", "w"), indent=1)
os.replace(J + ".tmp", J)
say("DONE", json.dumps(res)[:800])
