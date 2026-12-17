# Author: Bertrand Chin-Ming Tan
# Minimal remote bigWig reader over HTTPS byte ranges with a persistent connection (recount3 public storage only).
# One call reads the depth at many positions of one file: header, chromosome tree, the whole R-tree index in one request,
# then only the data blocks that hold the wanted positions (adjacent blocks fetched together).
import struct, zlib, http.client, bisect, time
HOST = "recount-opendata.s3.amazonaws.com"

class Conn:
    def __init__(self): self.c = None; self.nreq = 0; self.nbytes = 0
    def get(self, path, a, n):
        for attempt in range(6):
            try:
                if self.c is None: self.c = http.client.HTTPSConnection(HOST, timeout=60)
                self.c.request("GET", path, headers={"Range": "bytes=%d-%d" % (a, a + n - 1), "Connection": "keep-alive"})
                r = self.c.getresponse(); b = r.read()
                if r.status not in (200, 206): raise IOError("HTTP %d for %s" % (r.status, path))
                if len(b) != n and r.status == 206 and attempt < 5 and len(b) == 0: raise IOError("empty body")
                self.nreq += 1; self.nbytes += len(b); return b
            except Exception as e:
                try: self.c.close()
                except Exception: pass
                self.c = None
                if attempt == 5: raise
                time.sleep(1.5 * (attempt + 1))
    def size(self, path):
        for attempt in range(6):
            try:
                if self.c is None: self.c = http.client.HTTPSConnection(HOST, timeout=60)
                self.c.request("HEAD", path); r = self.c.getresponse(); r.read()
                if r.status != 200: raise IOError("HTTP %d for %s" % (r.status, path))
                return int(r.getheader("Content-Length"))
            except Exception:
                try: self.c.close()
                except Exception: pass
                self.c = None
                if attempt == 5: raise
                time.sleep(1.5 * (attempt + 1))

def open_bw(conn, path):
    """Header, zoom headers, chromosome ids and the full R-tree index (leaf items) of a remote bigWig."""
    h = conn.get(path, 0, 64 + 24 * 16)
    magic, ver, zl, ctoff, doff, ioff, fc, dfc, aso, tso, ubs, res = struct.unpack("<IHHQQQHHQQIQ", h[:64]); assert magic == 0x888FFC26, hex(magic)
    zooms = [struct.unpack("<IIQQ", h[64 + 24 * i: 88 + 24 * i]) for i in range(zl)]
    # chromosome B+ tree: it sits between ctoff and the data section; read it whole
    ct = conn.get(path, ctoff, doff - ctoff); m, bs, ks, vs, ic, _ = struct.unpack("<IIIIQQ", ct[:32]); assert m == 0x78CA8C91
    chroms = {}
    def node(off):
        leaf, _, cnt = struct.unpack("<BBH", ct[off:off + 4]); p = off + 4
        for i in range(cnt):
            k = ct[p:p + ks].rstrip(b"\0").decode()
            if leaf: cid, cs = struct.unpack("<II", ct[p + ks:p + ks + 8]); chroms[k] = cid
            else: node(struct.unpack("<Q", ct[p + ks:p + ks + 8])[0] - ctoff)
            p += ks + 8
    node(32)
    end = min([z[2] for z in zooms] + [conn.size(path)]) if zooms else conn.size(path)
    ix = conn.get(path, ioff, end - ioff); assert struct.unpack("<I", ix[:4])[0] == 0x2468ACE0
    leaves = []
    def walk(off):
        leaf, _, cnt = struct.unpack("<BBH", ix[off:off + 4]); p = off + 4
        if leaf:
            for i in range(cnt):
                leaves.append(struct.unpack("<IIIIQQ", ix[p:p + 32])); p += 32
        else:
            for i in range(cnt):
                walk(struct.unpack("<Q", ix[p + 16:p + 24])[0] - ioff); p += 24
    walk(48)
    leaves.sort(key=lambda x: (x[0], x[1]))
    return dict(path=path, chroms=chroms, leaves=leaves, keys=[(x[0], x[1]) for x in leaves], compressed=bool(ubs), index_bytes=len(ix))

def blocks_for(bw, sites):
    """sites: list of (chrom, pos0). Returns {block index: [site index, ...]}. Data blocks do not overlap and are sorted by
    start, so the only candidate is the last block starting at or before the position; a site in no block has depth 0."""
    out = {}
    for i, (c, p) in enumerate(sites):
        cid = bw["chroms"].get(c)
        if cid is None: continue
        j = bisect.bisect_right(bw["keys"], (cid, p)) - 1
        if j >= 0:
            sc, sb, ec, eb, do, ds = bw["leaves"][j]
            if (sc, sb) <= (cid, p) < (ec, eb): out.setdefault(j, []).append(i)
    return out

def ranges(bw, blocks, gap=65536):
    """Merge wanted blocks that lie within `gap` bytes of each other in the file into one request."""
    offs = sorted((bw["leaves"][j][4], bw["leaves"][j][5], j) for j in blocks); R = []
    for do, ds, j in offs:
        if R and do - (R[-1][0] + R[-1][1]) <= gap: R[-1][1] = do + ds - R[-1][0]; R[-1][2].append(j)
        else: R.append([do, ds, [j]])
    return R

def read_depths(conn, bw, sites, gap=65536):
    import numpy as np
    d = np.zeros(len(sites), dtype=np.float32); bl = blocks_for(bw, sites)
    for a, n, js in ranges(bw, bl, gap):
        raw = conn.get(bw["path"], a, n)
        for j in js:
            sc, sb, ec, eb, do, ds = bw["leaves"][j]; blk = raw[do - a: do - a + ds]; x = zlib.decompress(blk) if bw["compressed"] else blk
            c, st, en, step, span, typ, _, cnt = struct.unpack("<IIIIIBBH", x[:24]); want = sorted((sites[i][1], i) for i in bl[j] if bw["chroms"][sites[i][0]] == c)
            if not want: continue
            if typ == 1:
                arr = np.frombuffer(x, dtype=[("s", "<u4"), ("e", "<u4"), ("v", "<f4")], count=cnt, offset=24)
                k = np.searchsorted(arr["s"], [p for p, _ in want], side="right") - 1
                for (p, i), kk in zip(want, k):
                    if kk >= 0 and arr["s"][kk] <= p < arr["e"][kk]: d[i] = arr["v"][kk]
            elif typ == 2:
                arr = np.frombuffer(x, dtype=[("s", "<u4"), ("v", "<f4")], count=cnt, offset=24)
                k = np.searchsorted(arr["s"], [p for p, _ in want], side="right") - 1
                for (p, i), kk in zip(want, k):
                    if kk >= 0 and arr["s"][kk] <= p < arr["s"][kk] + span: d[i] = arr["v"][kk]
            else:
                arr = np.frombuffer(x, dtype="<f4", count=cnt, offset=24)
                for p, i in want:
                    kk = (p - st) // step
                    if 0 <= kk < cnt and st + kk * step <= p < st + kk * step + span: d[i] = arr[kk]
    return d
