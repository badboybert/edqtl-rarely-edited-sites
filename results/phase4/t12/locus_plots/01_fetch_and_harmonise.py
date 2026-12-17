# Author: Bertrand Chin-Ming Tan
# T12, Fig 2 mirrored locus plots (display only; no new statistic, no colocalization).
# MYOZ1, atrial appendage: host-gene eQTL statistics fetched BY REGION from the eQTL Catalogue (GTEx heart_atrial_appendage, ge,
# dataset QTD000251) with HTTP range requests over the tabix index; edQTL all-association rows of the site from the project's
# cache (results/stageB). TRAP1, subcutaneous adipose: the harmonised table already on disk (t11/A6 pilot, engine-sanity unit).
# Alleles are harmonised as in the three-tissue analysis (edQTL rsID + position -> GTEx variant id via the GTEx lookup table;
# exact match to the eQTL Catalogue chr_pos_ref_alt). Resumable: every step is skipped when its output exists.
# Run: python -X utf8 -I -u results/phase4/t12/locus_plots/01_fetch_and_harmonise.py
import os, sys, gzip, json, struct, time, hashlib, urllib.request
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); T = os.path.abspath(os.path.join(HERE, "..")); ROOT = os.path.abspath(os.path.join(T, "..", "..", ".."))
DL = os.path.join(HERE, "downloads"); os.makedirs(DL, exist_ok=True)
Q = "QTD000251"; URL = "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/%s/%s.all.tsv.gz" % (Q, Q)
SITE = "chr10_73637911"; TIS = "Heart-Atrial-Appendage"; POS = 73637911; BEG, END = POS - 1_000_000, POS + 1_000_000
LOOKUP = os.path.join(ROOT, "data", "phase2_downloads", "gtex_v8_lookup", "GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_838Indiv_Analysis_Freeze.lookup_table.txt.gz")
say = lambda *a: print(time.strftime("%Y-%m-%d %H:%M:%S"), *a, flush=True)
st = pd.read_csv(os.path.join(T, "strand_step", "site_host_v3_t12.tsv"), sep="\t", dtype=str, keep_default_na=False).set_index("editing_site")
GENE = st.loc[SITE, "host_v3_gene_id_versionless"]; assert st.loc[SITE, "host_v3"] == "MYOZ1", st.loc[SITE, "host_v3"]
md = pd.read_csv(os.path.join(ROOT, "data", "phase2_downloads", "p26_eqtlcat_metadata", "dataset_metadata_r7.tsv"), sep="\t", dtype=str)
r = md[md.dataset_id == Q].iloc[0]; assert r.study_label == "GTEx" and r.sample_group == "heart_atrial_appendage" and r.quant_method == "ge", dict(r)
def get(url, rng=None, tries=6):
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers={"Range": "bytes=%d-%d" % rng} if rng else {})
            with urllib.request.urlopen(req, timeout=600) as h: d = h.read()
            if rng is None or len(d) == rng[1] - rng[0] + 1: return d
        except Exception as e: say("retry", i + 1, repr(e)[:120])
        time.sleep(5 * (i + 1))
    raise RuntimeError("fetch failed: " + url)
def bgzf_blocks(buf):
    off = 0
    while off + 18 <= len(buf):
        if buf[off:off + 4] != b"\x1f\x8b\x08\x04": raise ValueError("not a BGZF block at %d" % off)
        xlen = struct.unpack("<H", buf[off + 10:off + 12])[0]; p, bsize = off + 12, None
        while p < off + 12 + xlen:
            si1, si2, slen = buf[p], buf[p + 1], struct.unpack("<H", buf[p + 2:p + 4])[0]
            if si1 == 66 and si2 == 67: bsize = struct.unpack("<H", buf[p + 4:p + 6])[0]
            p += 4 + slen
        if bsize is None: raise ValueError("BGZF block without BSIZE")
        if off + bsize + 1 > len(buf): return
        yield off, gzip.decompress(bytes(buf[off:off + bsize + 1])); off += bsize + 1
def read_tbi(raw_gz):
    raw = b"".join(d for _, d in bgzf_blocks(raw_gz)); assert raw[:4] == b"TBI\x01"
    n_ref, fmt, cseq, cbeg, cend, meta, skip, l_nm = struct.unpack("<8i", raw[4:36]); names = raw[36:36 + l_nm].split(b"\x00")[:n_ref]; p = 36 + l_nm; idx = {}
    for k in range(n_ref):
        n_bin = struct.unpack("<i", raw[p:p + 4])[0]; p += 4; bins = {}
        for _ in range(n_bin):
            b, n_chunk = struct.unpack("<Ii", raw[p:p + 8]); p += 8; bins[b] = [struct.unpack("<QQ", raw[p + 16 * i:p + 16 * i + 16]) for i in range(n_chunk)]; p += 16 * n_chunk
        n_intv = struct.unpack("<i", raw[p:p + 4])[0]; p += 4; ioff = list(struct.unpack("<%dQ" % n_intv, raw[p:p + 8 * n_intv])); p += 8 * n_intv; idx[names[k].decode()] = (bins, ioff)
    return idx
def reg2bins(beg, end):
    end -= 1; out = [0]
    for shift, base in ((26, 1), (23, 9), (20, 73), (17, 585), (14, 4681)): out += list(range(base + (beg >> shift), base + (end >> shift) + 1))
    return out
# ---------------- 1. eQTL Catalogue region for MYOZ1 ----------------
eq_out = os.path.join(HERE, "eqtl_MYOZ1_%s.tsv" % Q); man = os.path.join(HERE, "DOWNLOADS.json")
if not os.path.exists(eq_out):
    tbi_p = os.path.join(DL, Q + ".all.tsv.gz.tbi")
    if not os.path.exists(tbi_p): open(tbi_p + ".tmp", "wb").write(get(URL + ".tbi")); os.replace(tbi_p + ".tmp", tbi_p)
    idx = read_tbi(open(tbi_p, "rb").read()); seq = "10" if "10" in idx else "chr10"; bins, ioff = idx[seq]
    min_off = ioff[min((BEG - 1) >> 14, len(ioff) - 1)]; ch = [c for b in reg2bins(BEG - 1, END) for c in bins.get(b, []) if c[1] > min_off]
    v0, v1 = min(c[0] for c in ch), max(c[1] for c in ch); a, b = v0 >> 16, (v1 >> 16) + 65536 + 64; u0 = v0 & 0xFFFF
    binp = os.path.join(DL, "%s.all.tsv.gz.bytes_%d_%d.bin" % (Q, a, b)); step = 4 << 20
    have = os.path.getsize(binp) if os.path.exists(binp) else 0
    with open(binp, "ab") as fh:
        pos = a + have
        while pos <= b:
            q2 = min(b, pos + step - 1); fh.write(get(URL, (pos, q2))); fh.flush(); say("fetched %d of %d bytes" % (q2 - a + 1, b - a + 1)); pos = q2 + 1
    buf = open(binp, "rb").read(); assert len(buf) == b - a + 1
    hdr = gzip.decompress(get(URL, (0, 65535 + 64))[:0] or b"") if False else None
    head = next(bgzf_blocks(get(URL, (0, 70000))))[1].split(b"\n")[0].decode().split("\t"); say("header", head)
    text = b"".join(d[u0:] if i == 0 else d for i, (o, d) in enumerate(bgzf_blocks(buf))).decode(); nblk = sum(1 for _ in bgzf_blocks(buf))
    ci = {c: i for i, c in enumerate(head)}; keep = []; nreg = 0
    for ln in text.split("\n"):
        x = ln.split("\t")
        if len(x) != len(head): continue
        if x[ci["chromosome"]] == "10" and BEG <= int(x[ci["position"]]) <= END:
            nreg += 1
            if x[ci["gene_id"]] == GENE: keep.append(x)
    assert len(keep) > 0, "no MYOZ1 rows in the region"
    e = pd.DataFrame(keep, columns=head); e.to_csv(eq_out, sep="\t", index=False)
    json.dump(dict(dataset_id=Q, study="GTEx (QTS000015)", sample_group=r.sample_group, quant_method=r.quant_method, sample_size=r.sample_size, url=URL, index_url=URL + ".tbi", date=time.strftime("%Y-%m-%d"),
                   region="chr10:%d-%d (GRCh38), the site %s +/- 1 Mb" % (BEG, END, SITE), byte_range=[a, b], bytes=len(buf), sha256_of_byte_range=hashlib.sha256(buf).hexdigest(), md5_of_byte_range=hashlib.md5(buf).hexdigest(),
                   sha256_of_index=hashlib.sha256(open(tbi_p, "rb").read()).hexdigest(), bgzf_blocks_crc_ok=nblk, rows_in_region_all_genes=nreg, gene_kept=GENE, rows_kept=len(e),
                   raw_files=[os.path.relpath(binp, T).replace("\\", "/"), os.path.relpath(tbi_p, T).replace("\\", "/")], note="Fetched by region with HTTP range requests; every BGZF block CRC-checked on decompression. Only the rows of the one gene are kept."),
              open(man, "w", encoding="utf-8"), indent=1)
    say("eQTL rows kept", len(e), "of", nreg, "in region")
e = pd.read_csv(eq_out, sep="\t", dtype={"chromosome": str, "ref": str, "alt": str, "variant": str, "rsid": str}, keep_default_na=False, na_values=["NA"])
key = "chr" + e.chromosome + "_" + e.position.astype(str) + "_" + e.ref + "_" + e.alt; assert (key == e.variant).all(); e["vid"] = key + "_b38"; n_eq_rows = len(e); e = e.drop_duplicates("vid")   # the Catalogue repeats a variant once per rsID, with identical statistics
# ---------------- 2. edQTL all-association rows of the site ----------------
a = pd.read_csv(os.path.join(ROOT, "results", "stageB", "edqtl_cis_%s.tsv" % TIS), sep="\t"); a = a[a.editing_site == SITE].copy(); n_ed = len(a); assert n_ed >= 20, ("site not in the all-association cache", n_ed)
a["pos"] = POS + a.tss_distance.astype(int); isrs = a.rsid.astype(str).str.startswith("rs"); a = a[isrs & a.slope_se.notna() & (a.slope_se > 0) & (a.maf > 0) & (a.maf < 1)]; a = a.drop_duplicates(["rsid", "pos"], keep=False)
# ---------------- 3. lookup subset (one pass over the GTEx lookup table) ----------------
lkp = os.path.join(HERE, "lookup_chr10_sub.tsv")
if not os.path.exists(lkp):
    need = set(a.pos.tolist()); n = k = 0
    with gzip.open(LOOKUP, "rt") as f, open(lkp + ".tmp", "w", newline="") as o:
        o.write(f.readline())
        for ln in f:
            n += 1; x = ln.split("\t", 3)
            if x[1] == "chr10" and int(x[2]) in need: o.write(ln); k += 1
            if n % 10_000_000 == 0: say("lookup rows scanned", n, "kept", k)
    os.replace(lkp + ".tmp", lkp)
lk = pd.read_csv(lkp, sep="\t", dtype=str); lk["pos"] = lk.variant_pos.astype(int); lk = lk.rename(columns={"rs_id_dbSNP151_GRCh38p7": "rsid", "variant_id": "vid"})[["vid", "pos", "rsid"]]
lk1 = lk[lk.rsid != "."].drop_duplicates(["rsid", "pos"], keep=False)
m = a.merge(lk1, on=["rsid", "pos"], how="inner"); h = m.merge(e[["vid", "beta", "se", "pvalue", "maf", "an"]], on="vid", how="inner"); h = h[(h.se > 0)]
out = pd.DataFrame(dict(editing_site=SITE, tissue=TIS, host=GENE, vid=h.vid, rsid=h.rsid, pos=h.pos, dist_to_site=h.tss_distance, e_beta=h.slope, e_se=h.slope_se, e_p=h.pval, e_maf=h.maf_x, q_beta=h.beta, q_se=h.se, q_p=h.pvalue, q_maf=h.maf_y, q_an=h.an))
out.to_csv(os.path.join(HERE, "harm_MYOZ1_atrial.tsv"), sep="\t", index=False)
# ---------------- 4. TRAP1 (already harmonised) and the checks ordered before drawing ----------------
tr = pd.read_csv(os.path.join(ROOT, "results", "phase4", "t11", "A6_coloc_call_pilot", "work", "harm_SANITY_TRAP1_adipose_250kb.tsv"), sep="\t")
F = json.load(open(os.path.join(T, "draft", "facts_t12_v2.json"), encoding="utf-8")); MINV = 20
d = pd.read_csv(os.path.join(T, "run", "ext", TIS + ".sites.tsv"), sep="\t", dtype=str); lead_m = d[d.site == SITE].lead.iloc[0]
d2 = pd.read_csv(os.path.join(T, "run", "ext", "Adipose-Subcutaneous.sites.tsv"), sep="\t", dtype=str); lead_t = d2[d2.site == "chr16_3678761"].lead.iloc[0]
chk = dict(MYOZ1=dict(site=SITE, tissue=TIS, gene=GENE, edqtl_rows_in_all_association_cache=int(n_ed), edqtl_rows_after_filters=int(len(a)), mapped_to_gtex_variant=int(len(m)), eqtl_rows=int(n_eq_rows), eqtl_distinct_variants=int(len(e)), shared_variants=int(len(out)),
                      lead_variant=lead_m, lead_in_shared_set=bool((out.vid == lead_m).any()), window="site +/- 1 Mb", drawable=bool(len(out) >= MINV)),
           TRAP1=dict(site="chr16_3678761", tissue="Adipose-Subcutaneous", gene=tr.host.iloc[0], shared_variants=int(len(tr)), lead_variant=lead_t, lead_in_shared_set=bool((tr.vid == lead_t).any()), window="site +/- 250 kb (the table on disk)",
                      eqtl_dataset="QTD000116 (GTEx adipose_subcutaneous, ge), region on disk", drawable=bool(len(tr) >= MINV)), minimum_shared_variants=MINV)
for k, x, lead in [("MYOZ1", out, lead_m), ("TRAP1", tr, lead_t)]:
    y = x[x.vid == lead]
    if len(y): chk[k].update(lead_edqtl_beta=float(y.e_beta.iloc[0]), lead_eqtl_beta=float(y.q_beta.iloc[0]), lead_rsid=str(y.rsid.iloc[0]))
assert chk["MYOZ1"]["lead_rsid"] == F["pick_lead"]["value"] and chk["TRAP1"]["lead_rsid"] == F["trap1_lead"]["value"], chk
json.dump(chk, open(os.path.join(HERE, "checks_before_drawing.json"), "w"), indent=1); print(json.dumps(chk, indent=1))
