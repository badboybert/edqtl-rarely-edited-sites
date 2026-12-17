#!/usr/bin/env python
"""P2.6 step 3: eQTL Catalogue (GTEx, uniformly reprocessed, GRCh38) gene-expression summary statistics
for the +/-1 Mb region around editing site chr16:3678761 (GRCh38): the edQTL cis window used by the
registry coloc (tracks are later cut to +/-250 kb; coloc is run at both windows).

Datasets (identity from dataset_metadata_r7.tsv, downloaded+verified by 42_p26_dnase1_01b_download_v2.sh):
  QTD000116 = GTEx adipose_subcutaneous, ge, n=581  -> fetched from the EBI FTP with HTTP range requests
  QTD000261 = GTEx kidney_cortex, ge, n=73          -> read from the LOCAL copy ("CKM papers/.../QTD000261.all.tsv.gz"),
              whose byte identity to the FTP object is checked here: size == Content-Length (script 01b) AND
              the first and last 64 KiB of the region byte range are compared byte-for-byte with the remote object.

No pysam on this machine, so a minimal tabix reader is implemented: parse the .tbi, take the union of index
chunks for the region (reg2bins + linear index), read that compressed byte range, decompress BGZF block by
block with gzip.decompress (which verifies every block's CRC32 and ISIZE), and keep rows with
chromosome == 16 and position within the region. Raw fetched bytes are kept under
data/phase2_downloads/p26_eqtlcat_region_<QTD>/ (untrusted data; this script never executes them).

Outputs (results/phase2/p26_dnase1/):
  eqtlcat_<QTD>_region.tsv.gz  all molecular traits in the region (raw rows)
  eqtlcat_region_manifest.tsv  per dataset: byte range, blocks, CRC status, rows, genes, identity checks
Run: python -I scripts/42_p26_dnase1_03_eqtlcat_region.py
"""
import gzip, io, os, struct, sys, time, urllib.request, hashlib

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DL = os.path.join(ROOT, "data", "phase2_downloads")
OUT = os.path.join(ROOT, "results", "phase2", "p26_dnase1")
LOG = os.path.join(ROOT, "logs", "phase2_p26_dnase1_eqtlcat_region.log")
SITE = 3678761
BEG, END = SITE - 1_000_000, SITE + 1_000_000      # 1-based inclusive
FTP = "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/{q}/{q}.all.tsv.gz"
LOCAL_KIDNEY = (__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/paper 6/analysis/data/eqtl/QTD000261.all.tsv.gz")


def log(msg):
    line = f"[{time.strftime('%F %T')}] {msg}"
    print(line, flush=True)
    with open(LOG, "a") as fh:
        fh.write(line + "\n")


def bgzf_blocks(buf, start=0):
    """Yield (offset, decompressed) for each complete BGZF block in buf starting at start (CRC checked)."""
    off = start
    while off + 18 <= len(buf):
        if buf[off:off + 4] != b"\x1f\x8b\x08\x04":
            raise ValueError(f"not a BGZF block at {off}")
        xlen = struct.unpack("<H", buf[off + 10:off + 12])[0]
        # find BC subfield
        p, bsize = off + 12, None
        while p < off + 12 + xlen:
            si1, si2, slen = buf[p], buf[p + 1], struct.unpack("<H", buf[p + 2:p + 4])[0]
            if si1 == 66 and si2 == 67:
                bsize = struct.unpack("<H", buf[p + 4:p + 6])[0]
            p += 4 + slen
        if bsize is None:
            raise ValueError("BGZF block without BSIZE")
        if off + bsize + 1 > len(buf):
            return  # incomplete trailing block
        yield off, gzip.decompress(bytes(buf[off:off + bsize + 1]))  # raises on CRC/ISIZE mismatch
        off += bsize + 1


def read_tbi(path):
    raw = b"".join(d for _, d in bgzf_blocks(open(path, "rb").read()))
    assert raw[:4] == b"TBI\x01", "bad tabix magic"
    n_ref, fmt, cseq, cbeg, cend, meta, skip, l_nm = struct.unpack("<8i", raw[4:36])
    names = raw[36:36 + l_nm].split(b"\x00")[:n_ref]
    p = 36 + l_nm
    idx = {}
    for r in range(n_ref):
        n_bin = struct.unpack("<i", raw[p:p + 4])[0]; p += 4
        bins = {}
        for _ in range(n_bin):
            b, n_chunk = struct.unpack("<Ii", raw[p:p + 8]); p += 8
            ch = [struct.unpack("<QQ", raw[p + 16 * i:p + 16 * i + 16]) for i in range(n_chunk)]
            p += 16 * n_chunk
            bins[b] = ch
        n_intv = struct.unpack("<i", raw[p:p + 4])[0]; p += 4
        ioff = list(struct.unpack(f"<{n_intv}Q", raw[p:p + 8 * n_intv])); p += 8 * n_intv
        idx[names[r].decode()] = (bins, ioff)
    return idx, dict(col_seq=cseq, col_beg=cbeg, col_end=cend, skip=skip, meta=chr(meta))


def reg2bins(beg, end):  # 0-based half-open, standard UCSC/tabix binning
    end -= 1
    out = [0]
    for shift, base in ((26, 1), (23, 9), (20, 73), (17, 585), (14, 4681)):
        out += list(range(base + (beg >> shift), base + (end >> shift) + 1))
    return out


def region_chunks(idx, seq, beg1, end1):
    bins, ioff = idx[seq]
    b0 = beg1 - 1
    min_off = ioff[min(b0 >> 14, len(ioff) - 1)] if ioff else 0
    ch = [c for b in reg2bins(b0, end1) for c in bins.get(b, []) if c[1] > min_off]
    return min(c[0] for c in ch), max(c[1] for c in ch)


def http_range(url, a, b, tries=6):
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers={"Range": f"bytes={a}-{b}"})
            with urllib.request.urlopen(req, timeout=600) as r:
                data = r.read()
            if len(data) == b - a + 1:
                return data
            log(f"  short range read {len(data)}/{b - a + 1}, retry {i + 1}")
        except Exception as e:  # noqa
            log(f"  range error {e!r}, retry {i + 1}")
        time.sleep(5 * (i + 1))
    raise RuntimeError(f"range {a}-{b} failed")


def fetch_range_resumable(url, a, b, dest, step=4 << 20):
    """Fetch [a,b] into dest in 4 MiB pieces; resumable (pieces already on disk are kept)."""
    have = os.path.getsize(dest) if os.path.exists(dest) else 0
    with open(dest, "ab") as fh:
        pos = a + have
        while pos <= b:
            q = min(b, pos + step - 1)
            fh.write(http_range(url, pos, q)); fh.flush()
            log(f"  fetched {q - a + 1}/{b - a + 1} bytes")
            pos = q + 1
    assert os.path.getsize(dest) == b - a + 1


def extract(q, local=None):
    tbi = os.path.join(DL, f"p26_eqtlcat_tbi_{q}", f"{q}.all.tsv.gz.tbi")
    idx, hdr = read_tbi(tbi)
    seq = "16" if "16" in idx else "chr16"
    v0, v1 = region_chunks(idx, seq, BEG, END)
    c0, u0, c1 = v0 >> 16, v0 & 0xFFFF, v1 >> 16
    a, b = c0, c1 + 65536 + 64       # include the whole last block (BGZF block <= 64 KiB)
    url = FTP.format(q=q)
    ddir = os.path.join(DL, f"p26_eqtlcat_region_{q}"); os.makedirs(ddir, exist_ok=True)
    dest = os.path.join(ddir, f"{q}.all.tsv.gz.bytes_{a}_{b}.bin")
    ident = "n/a (remote fetch)"
    if local:
        size = os.path.getsize(local)
        b = min(b, size - 1)
        with open(local, "rb") as fh:
            fh.seek(a); buf = fh.read(b - a + 1)
        # byte identity with the remote object at both ends of the range
        r_head = http_range(url, a, a + 65535); r_tail = http_range(url, b - 65535, b)
        ok = (r_head == buf[:65536]) and (r_tail == buf[-65536:])
        ident = f"local size {size}; first+last 64KiB of range == remote: {ok}"
        if not ok:
            raise SystemExit(f"{q}: local file differs from remote object")
        with open(dest, "wb") as fh:
            fh.write(buf)
    else:
        if not os.path.exists(dest + ".done"):
            fetch_range_resumable(url, a, b, dest)
            open(dest + ".done", "w").write("ok\n")
        buf = open(dest, "rb").read()
    rows, nblk, header, n_partial = [], 0, None, 0
    first = True
    text = io.BytesIO()
    for off, dec in bgzf_blocks(buf, 0):
        nblk += 1
        if first:
            dec = dec[u0:]; first = False
        text.write(dec)
        if off >= (c1 - c0):  # reached the block holding the region's last chunk end
            break
    lines = text.getvalue().decode().split("\n")
    # first line starts at a record boundary (tabix offsets point at line starts); the LAST line can be cut at the
    # end of the last decompressed block - it lies after the region's last record and is skipped (counted).
    for ln in lines:
        if not ln:
            continue
        f = ln.split("\t")
        if f[0] == "molecular_trait_id":
            continue
        if len(f) != 19:
            n_partial += 1
            continue
        if f[1] != seq.replace("chr", ""):
            continue
        p = int(f[2])
        if BEG <= p <= END:
            rows.append(ln)
    # header: read from the first block of the file (column names)
    hb = http_range(url, 0, 65535) if not local else open(local, "rb").read(65536)
    header = next(bgzf_blocks(hb, 0))[1].decode().split("\n")[0]
    assert header.startswith("molecular_trait_id"), header
    outp = os.path.join(OUT, f"eqtlcat_{q}_region.tsv.gz")
    with gzip.open(outp, "wt") as fh:
        fh.write(header + "\n"); fh.write("\n".join(rows) + "\n")
    pos = [int(r.split("\t")[2]) for r in rows]
    genes = {r.split("\t")[0] for r in rows}
    md5 = hashlib.md5(buf).hexdigest()
    log(f"{q}: seq={seq} byte range {a}-{b} ({b - a + 1} B, md5 {md5}); blocks decompressed (CRC32 ok)={nblk}; "
        f"rows in region={len(rows)}; partial lines skipped={n_partial}; positions {min(pos)}-{max(pos)}; traits={len(genes)}; identity: {ident}")
    return dict(dataset=q, seq=seq, byte_start=a, byte_end=b, bytes=b - a + 1, region_bytes_md5=md5,
                bgzf_blocks_crc_ok=nblk, rows=len(rows), partial_lines_skipped=n_partial, min_pos=min(pos), max_pos=max(pos),
                n_traits=len(genes), identity_check=ident, out=os.path.relpath(outp, ROOT))


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    res = [extract("QTD000261", local=LOCAL_KIDNEY), extract("QTD000116")]
    with open(os.path.join(OUT, "eqtlcat_region_manifest.tsv"), "w") as fh:
        ks = list(res[0].keys()); fh.write("\t".join(ks) + "\n")
        for r in res:
            fh.write("\t".join(str(r[k]) for k in ks) + "\n")
    log("DONE")
