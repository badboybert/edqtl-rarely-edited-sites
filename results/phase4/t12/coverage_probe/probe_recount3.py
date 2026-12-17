# Author: Bertrand Chin-Ming Tan
# T12 add-on, FEASIBILITY ONLY: read depth at ONE position from recount3 GTEx v8 coverage bigWigs by HTTP range requests
# (no whole-file download, no megadepth), for ten samples matched to the editing-level matrix. No correlation, no test.
# Run: python -X utf8 -I -u results/phase4/t12/coverage_probe/probe_recount3.py
import os, struct, zlib, time, gzip, tarfile, json, random, urllib.request
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))
BASE = "https://recount-opendata.s3.amazonaws.com/recount3/release/human/data_sources/gtex"
PROJ = "ADIPOSE_TISSUE"; CHROM = "chr16"; POS1 = 3678761; TISSUE = "Adipose-Subcutaneous"
NREQ = [0]; NBYTES = [0]
def rng(url, a, n):
    req = urllib.request.Request(url, headers={"Range": "bytes=%d-%d" % (a, a + n - 1)})
    with urllib.request.urlopen(req, timeout=60) as r: b = r.read()
    NREQ[0] += 1; NBYTES[0] += len(b); return b
def depth(url, chrom, pos0):
    h = rng(url, 0, 64); magic, ver, zl, ctoff, doff, ioff, fc, dfc, aso, tso, ubs, res = struct.unpack("<IHHQQQHHQQIQ", h); assert magic == 0x888FFC26, hex(magic)
    b = rng(url, ctoff, 32); m, bs, ks, vs, ic, _ = struct.unpack("<IIIIQQ", b); assert m == 0x78CA8C91
    def find_chrom(off):
        hd = rng(url, off, 4); leaf, _, cnt = struct.unpack("<BBH", hd)
        if leaf:
            body = rng(url, off + 4, cnt * (ks + 8))
            for i in range(cnt):
                k = body[i * (ks + 8): i * (ks + 8) + ks].rstrip(b"\0").decode(); cid, cs = struct.unpack("<II", body[i * (ks + 8) + ks: (i + 1) * (ks + 8)])
                if k == chrom: return cid
            return None
        body = rng(url, off + 4, cnt * (ks + 8)); ch = [(body[i * (ks + 8): i * (ks + 8) + ks].rstrip(b"\0").decode(), struct.unpack("<Q", body[i * (ks + 8) + ks: (i + 1) * (ks + 8)])[0]) for i in range(cnt)]
        tgt = ch[0][1]
        for k, o in ch:
            if k <= chrom: tgt = o
        return find_chrom(tgt)
    cid = find_chrom(ctoff + 32); assert cid is not None
    ih = rng(url, ioff, 48); assert struct.unpack("<I", ih[:4])[0] == 0x2468ACE0
    def walk(off):
        hd = rng(url, off, 4); leaf, _, cnt = struct.unpack("<BBH", hd); out = []
        if leaf:
            body = rng(url, off + 4, cnt * 32)
            for i in range(cnt):
                sc, sb, ec, eb, do, ds = struct.unpack("<IIIIQQ", body[i * 32:(i + 1) * 32])
                if (sc, sb) <= (cid, pos0) and (cid, pos0) < (ec, eb): out.append((do, ds))
        else:
            body = rng(url, off + 4, cnt * 24)
            for i in range(cnt):
                sc, sb, ec, eb, co = struct.unpack("<IIIIQ", body[i * 24:(i + 1) * 24])
                if (sc, sb) <= (cid, pos0) and (cid, pos0) < (ec, eb): out += walk(co)
        return out
    for do, ds in walk(ioff + 48):
        raw = rng(url, do, ds); d = zlib.decompress(raw) if ubs else raw
        c, st, en, step, span, typ, _, n = struct.unpack("<IIIIIBBH", d[:24])
        if c != cid: continue
        for i in range(n):
            if typ == 1:
                s, e, v = struct.unpack("<IIf", d[24 + 12 * i: 36 + 12 * i])
            elif typ == 2:
                s, v = struct.unpack("<If", d[24 + 8 * i: 32 + 8 * i]); e = s + span
            else:
                v = struct.unpack("<f", d[24 + 4 * i: 28 + 4 * i])[0]; s = st + i * step; e = s + span
            if s <= pos0 < e: return v
    return 0.0   # position in no interval = no coverage recorded
# ---- sample identifiers ----
md = gzip.open(urllib.request.urlopen(BASE + "/metadata/UE/%s/gtex.gtex.%s.MD.gz" % (PROJ, PROJ), timeout=60), "rt").read().split("\n")
h = md[0].split("\t"); rows = [dict(zip(h, x.split("\t"))) for x in md[1:] if x]
rc = {r["SAMPID"]: r["external_id"] for r in rows}
mt = tarfile.open(os.path.join(ROOT, "data", "edqtl", "phenotype_matrices.SUBSET-editing-levels-only.DO-NOT-USE-for-presence-absence.tar"))
f = gzip.open(mt.extractfile(TISSUE + ".20cov.60samps.txt.gz"), "rt"); cols = f.readline().rstrip("\n").split("\t")[1:]; vals = None
for ln in f:
    if ln.startswith("%s_%d\t" % (CHROM, POS1 - 1)): vals = ln.rstrip("\n").split("\t")[1:]; break
assert vals is not None
matched = [c for c in cols if c in rc]
R = dict(recount3_samples_in_project=len(rows), smtsd_values=sorted({r.get("SMTSD", "") for r in rows}), matrix_samples=len(cols), matched_by_SAMPID=len(matched),
         unmatched_examples=[c for c in cols if c not in rc][:5], duplicated_SAMPID_in_recount3=len(rows) - len(rc))
random.seed(20261128); pick = random.sample(matched, 10); out = []
for sid in pick:
    ext = rc[sid]; url = "%s/base_sums/UE/%s/%s/gtex.base_sums.%s_%s.ALL.bw" % (BASE, PROJ, sid[-2:], PROJ, ext)
    NREQ[0] = 0; NBYTES[0] = 0; t0 = time.time(); d = depth(url, CHROM, POS1 - 1); dt = time.time() - t0
    v = vals[cols.index(sid)]; st = "missing" if v == "NA" else ("zero" if float(v) == 0 else "non-zero")
    out.append(dict(sample=sid, recount3_depth_at_site=d, matrix_value=v, matrix_state=st, seconds=round(dt, 2), requests=NREQ[0], bytes=NBYTES[0])); print(out[-1], flush=True)
R["ten_samples"] = out; R["url_pattern"] = BASE + "/base_sums/<last 2 letters of project>/<project>/<last 2 characters of SAMPID>/gtex.base_sums.<project>_<external_id>.ALL.bw"
json.dump(R, open(os.path.join(HERE, "probe_recount3.json"), "w"), indent=1); print(json.dumps({k: v for k, v in R.items() if k != "ten_samples"}, indent=1))
