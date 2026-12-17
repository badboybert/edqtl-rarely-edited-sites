#!/usr/bin/env python
"""P2.6 step 4: transcript geometry at editing site chr16:3678761 (GRCh38, 1-based).

Sources
  * GENCODE v26 comprehensive annotation (the release GTEx v8 used), downloaded + MD5-verified by
    42_p26_dnase1_01b_download_v2.sh into data/phase2_downloads/p26_gencode_v26_annotation_r2/.
  * Ensembl REST (current release; release number recorded from /info/data): overlap/region transcripts,
    exons, CDS, repeats; reference sequence at the site.
  * UCSC API (hg38): rmsk RepeatMasker track and reference base (independent second source).
REST/API responses are cached as JSON in data/phase2_downloads/p26_rest_geometry/ with a manifest
(url, bytes, sha256, UTC time); a cached response is reused on re-run.

Outputs (results/phase2/p26_dnase1/):
  geometry.tsv          one row per transcript overlapping site +/-5 kb, per source; the site's location in it
  geometry_overlap.tsv  gene-span and exon-level DNASE1 x TRAP1 overlap intervals; whether the site lies in each.
                        Column `scope` (fix round 1): (i) restricted to the transcripts overlapping site +/-5 kb
                        (= geometry.tsv rows; on the DNASE1 side this is ONE 5'-incomplete transcript), (ii) gene-level =
                        ALL transcripts of both genes, (iii) canonical = MANE Select (Ensembl); RefSeq curated gene-level.
  geometry_gene_transcripts.tsv  (fix round 1) every DNASE1 and TRAP1 transcript in GENCODE v26, Ensembl (current)
                        and RefSeq curated (UCSC ncbiRefSeqCurated): span, tags, whether its span covers the site,
                        site location, distance.
  geometry_repeats.tsv  repeat elements overlapping site +/-5 kb (UCSC rmsk and Ensembl repeat features)
  geometry_site.tsv     reference base at the site from each source and the implied strand of the edited RNA
Run: python -I scripts/42_p26_dnase1_04_geometry.py
"""
import gzip, hashlib, json, os, re, time, urllib.request
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "results", "phase2", "p26_dnase1")
CACHE = os.path.join(ROOT, "data", "phase2_downloads", "p26_rest_geometry")
GTF = os.path.join(ROOT, "data", "phase2_downloads", "p26_gencode_v26_annotation_r2", "gencode.v26.annotation.gtf.gz")
CHR, SITE, FLANK = "16", 3678761, 5000
LO, HI = SITE - FLANK, SITE + FLANK
os.makedirs(CACHE, exist_ok=True)
# fix round 1: responses fetched AFTER the crash review go to a NEW cache directory (download hygiene)
CACHE2 = os.path.join(ROOT, "data", "phase2_downloads", "p26_rest_geometry_r2")
os.makedirs(CACHE2, exist_ok=True)


def get(url, name, cache=None):
    """GET JSON with caching + manifest row (cache dir: CACHE unless given)."""
    cache = cache or CACHE
    MAN = os.path.join(cache, "MANIFEST.tsv")
    path = os.path.join(cache, name + ".json")
    if os.path.exists(path):
        return json.load(open(path, encoding="utf-8"))
    for i in range(5):
        try:
            req = urllib.request.Request(url, headers={"Content-Type": "application/json", "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=120) as r:
                data = r.read(); clen = r.headers.get("Content-Length")
            if clen is not None and int(clen) != len(data):
                raise IOError(f"short read {len(data)}/{clen}")
            obj = json.loads(data)
            open(path, "wb").write(data)
            new = not os.path.exists(MAN)
            with open(MAN, "a") as fh:
                if new:
                    fh.write("name\turl\tbytes\tcontent_length\tsha256\tfetched_utc\n")
                fh.write(f"{name}\t{url}\t{len(data)}\t{clen}\t{hashlib.sha256(data).hexdigest()}\t"
                         f"{time.strftime('%FT%TZ', time.gmtime())}\n")
            return obj
        except Exception as e:  # noqa
            print("retry", url, e); time.sleep(3 * (i + 1))
    raise RuntimeError(url)


def locate(site, exons, cds, strand):
    """Classify site within one transcript given exon and CDS intervals (1-based inclusive)."""
    exons = sorted(exons, key=lambda x: x[0] if strand == "+" else -x[0])
    for k, (s, e) in enumerate(exons, 1):
        if s <= site <= e:
            if any(cs <= site <= ce for cs, ce in cds):
                return f"exon {k}/{len(exons)} (CDS)", k
            if cds:
                cmin, cmax = min(c[0] for c in cds), max(c[1] for c in cds)
                if strand == "+":
                    return (f"exon {k}/{len(exons)} (3'UTR)" if site > cmax else f"exon {k}/{len(exons)} (5'UTR)"), k
                return (f"exon {k}/{len(exons)} (3'UTR)" if site < cmin else f"exon {k}/{len(exons)} (5'UTR)"), k
            return f"exon {k}/{len(exons)} (non-coding transcript)", k
    srt = sorted(exons)
    for (s1, e1), (s2, e2) in zip(srt, srt[1:]):
        if e1 < site < s2:
            return f"intron (between exons at {e1} and {s2})", None
    return "outside transcript span", None


def dist_to_exon_edge(site, exons):
    return min(min(abs(site - s), abs(site - e)) for s, e in exons)


rows = []
# ---------------- GENCODE v26 comprehensive ----------------
tx = {}
with gzip.open(GTF, "rt") as fh:
    for ln in fh:
        if ln.startswith("#"):
            continue
        f = ln.rstrip("\n").split("\t")
        if f[0] != "chr16" or int(f[4]) < LO - 200000 or int(f[3]) > HI + 200000:
            continue
        if f[2] not in ("transcript", "exon", "CDS", "UTR"):
            continue
        a = dict(re.findall(r'(\S+) "([^"]*)"', f[8]))
        tags = re.findall(r'tag "([^"]*)"', f[8])
        t = tx.setdefault(a["transcript_id"], dict(gene=a.get("gene_name"), gene_id=a.get("gene_id"),
                                                    tx_name=a.get("transcript_name"), strand=f[6],
                                                    biotype=a.get("transcript_type"), exons=[], cds=[], tags=set()))
        t["tags"].update(tags)
        s, e = int(f[3]), int(f[4])
        if f[2] == "transcript":
            t["start"], t["end"] = s, e
        elif f[2] == "exon":
            t["exons"].append((s, e))
        elif f[2] == "CDS":
            t["cds"].append((s, e))
for tid, t in tx.items():
    if t["end"] < LO or t["start"] > HI:
        continue
    loc, k = locate(SITE, t["exons"], t["cds"], t["strand"])
    rows.append(dict(source="GENCODE v26 comprehensive", gene=t["gene"], gene_id=t["gene_id"], transcript_id=tid,
                     transcript_name=t["tx_name"], strand=t["strand"], biotype=t["biotype"], tx_start=t["start"],
                     tx_end=t["end"], n_exons=len(t["exons"]), tags=";".join(sorted(t["tags"])),
                     site_location=loc, site_in_exon=k is not None,
                     site_dist_to_nearest_exon_edge_bp=dist_to_exon_edge(SITE, t["exons"]),
                     exons=";".join(f"{s}-{e}" for s, e in sorted(t["exons"]))))
gencode_tx = tx

# ---------------- Ensembl REST (current) ----------------
info = get("https://rest.ensembl.org/info/data?content-type=application/json", "ensembl_info_data")
asm = get("https://rest.ensembl.org/info/assembly/homo_sapiens?content-type=application/json", "ensembl_info_assembly")
rel = info["releases"]
reg = f"{CHR}:{LO}-{HI}"
feat = get(f"https://rest.ensembl.org/overlap/region/human/{reg}?feature=transcript;feature=exon;feature=cds;"
           f"content-type=application/json", f"ensembl_overlap_tx_exon_cds_{LO}_{HI}")
reps = get(f"https://rest.ensembl.org/overlap/region/human/{reg}?feature=repeat;content-type=application/json",
           f"ensembl_overlap_repeat_{LO}_{HI}")
seq_e = get(f"https://rest.ensembl.org/sequence/region/human/{CHR}:{SITE-10}..{SITE+10}:1?content-type=application/json",
            f"ensembl_seq_{SITE-10}_{SITE+10}")
# gene names for transcripts
etx = {f["id"]: f for f in feat if f["feature_type"] == "transcript"}
gids = sorted({f["Parent"] for f in etx.values()})
gname = {}
for g in gids:
    j = get(f"https://rest.ensembl.org/lookup/id/{g}?content-type=application/json", f"ensembl_lookup_{g}")
    gname[g] = j.get("display_name")
ex_by, cds_by = {}, {}
for f in feat:
    if f["feature_type"] == "exon":
        ex_by.setdefault(f["Parent"], []).append((f["start"], f["end"]))
    elif f["feature_type"] == "cds":
        cds_by.setdefault(f["Parent"], []).append((f["start"], f["end"]))
# overlap/region only returns exons/CDS inside the window; fetch full exon structure per transcript
for tid, t in etx.items():
    j = get(f"https://rest.ensembl.org/lookup/id/{tid}?expand=1;utr=1;content-type=application/json",
            f"ensembl_lookup_{tid}")
    exons = [(e["start"], e["end"]) for e in j.get("Exon", [])]
    tl = j.get("Translation")
    cds = []
    if tl:  # CDS span from translation start/end clipped to exons
        cs, ce = tl["start"], tl["end"]
        cds = [(max(s, cs), min(e, ce)) for s, e in exons if e >= cs and s <= ce]
    strand = "+" if t["strand"] == 1 else "-"
    loc, k = locate(SITE, exons, cds, strand)
    rows.append(dict(source=f"Ensembl REST release {rel[0]} ({asm.get('assembly_name')})", gene=gname.get(t["Parent"]),
                     gene_id=t["Parent"], transcript_id=f"{tid}.{t.get('version')}",
                     transcript_name=t.get("external_name"), strand=strand, biotype=t.get("biotype"),
                     tx_start=t["start"], tx_end=t["end"], n_exons=len(exons),
                     tags=";".join(x for x in ["canonical" if t.get("is_canonical") else "",
                                               "|".join(t.get("tag", []) or [])] if x),
                     site_location=loc, site_in_exon=k is not None,
                     site_dist_to_nearest_exon_edge_bp=dist_to_exon_edge(SITE, exons) if exons else None,
                     exons=";".join(f"{s}-{e}" for s, e in sorted(exons))))
geo = pd.DataFrame(rows).sort_values(["source", "strand", "gene", "transcript_id"])
geo.insert(0, "site_GRCh38", f"chr{CHR}:{SITE}")
geo.to_csv(os.path.join(OUT, "geometry.tsv"), sep="\t", index=False)


# ---------------- DNASE1 x TRAP1 overlap ----------------
def merge(iv):
    iv = sorted(iv); out = []
    for s, e in iv:
        if out and s <= out[-1][1] + 1:
            out[-1] = (out[-1][0], max(out[-1][1], e))
        else:
            out.append((s, e))
    return out


def intersect(a, b):
    out = []
    for s1, e1 in a:
        for s2, e2 in b:
            s, e = max(s1, s2), min(e1, e2)
            if s <= e:
                out.append((s, e))
    return merge(out)


ov = []
SCOPE_R = "restricted: only transcripts overlapping site +/-5 kb (geometry.tsv rows)"
for src in geo["source"].unique():
    g = geo[geo["source"] == src]
    for nm in ("DNASE1", "TRAP1"):
        assert (g["gene"] == nm).any(), f"{nm} not found in {src}"
    span = {}
    exu = {}
    for nm in ("DNASE1", "TRAP1"):
        sub = g[g["gene"] == nm]
        span[nm] = (int(sub["tx_start"].min()), int(sub["tx_end"].max()))
        exu[nm] = merge([tuple(map(int, x.split("-"))) for es in sub["exons"] for x in es.split(";") if x])
    sp = intersect([span["DNASE1"]], [span["TRAP1"]])
    exo = intersect(exu["DNASE1"], exu["TRAP1"])
    for kind, ivs in (("transcript-span overlap (all overlapping transcripts)", sp),
                      ("exon-union overlap (sense-antisense exonic complementarity)", exo)):
        for s, e in ivs:
            ov.append(dict(source=src, scope=SCOPE_R, kind=kind, start=s, end=e, length_bp=e - s + 1, site_inside=s <= SITE <= e,
                           dist_site_to_interval_bp=0 if s <= SITE <= e else min(abs(SITE - s), abs(SITE - e)),
                           n_DNASE1_tx=int((g["gene"] == "DNASE1").sum()), n_TRAP1_tx=int((g["gene"] == "TRAP1").sum())))
        if not ivs:
            ov.append(dict(source=src, scope=SCOPE_R, kind=kind, start=None, end=None, length_bp=0, site_inside=False))

# ---------------- fix round 1: gene-level, canonical and RefSeq views ----------------
# All transcripts of DNASE1 and TRAP1 (not only those overlapping +/-5 kb), per source.
GENE_IDS = {"DNASE1": "ENSG00000213918", "TRAP1": "ENSG00000126602"}
allt = []
for tid, t in gencode_tx.items():
    if t["gene"] in GENE_IDS:
        allt.append(dict(source="GENCODE v26 comprehensive", gene=t["gene"], transcript_id=tid, strand=t["strand"],
                         start=t["start"], end=t["end"], exons=sorted(t["exons"]), cds=t["cds"],
                         tags=";".join(sorted(t["tags"])), canonical=False))
ens_src = f"Ensembl REST release {rel[0]} ({asm.get('assembly_name')})"
for gname_, gid in GENE_IDS.items():
    j = get(f"https://rest.ensembl.org/lookup/id/{gid}?expand=1;mane=1;utr=1;content-type=application/json",
            f"ensembl_lookup_gene_expand_mane_{gid}", cache=CACHE2)
    for t in j["Transcript"]:
        exons = sorted((e["start"], e["end"]) for e in t.get("Exon", []))
        tl = t.get("Translation"); cds = []
        if tl:
            cds = [(max(s_, tl["start"]), min(e_, tl["end"])) for s_, e_ in exons if e_ >= tl["start"] and s_ <= tl["end"]]
        mane = ";".join(f"{m['type']}({m.get('refseq_match')})" for m in (t.get("MANE") or []))
        allt.append(dict(source=ens_src, gene=gname_, transcript_id=f"{t['id']}.{t.get('version')}",
                         strand="+" if t["strand"] == 1 else "-", start=t["start"], end=t["end"], exons=exons, cds=cds,
                         tags=";".join(x for x in [mane, "Ensembl_canonical" if t.get("is_canonical") else "",
                                                   t.get("biotype", "")] if x),
                         canonical=any(m.get("type") == "MANE_Select" for m in (t.get("MANE") or []))))
RS_LO, RS_HI = 3600000, 3730000
rs = get(f"https://api.genome.ucsc.edu/getData/track?genome=hg38;track=ncbiRefSeqCurated;chrom=chr{CHR};"
         f"start={RS_LO};end={RS_HI}", f"ucsc_ncbiRefSeqCurated_{RS_LO}_{RS_HI}", cache=CACHE2)
rs_items = rs.get("ncbiRefSeqCurated", rs.get(f"chr{CHR}", []))


def _ints(x):
    return [int(v) for v in (x.split(",") if isinstance(x, str) else x) if str(v) != ""]


for x in rs_items:
    if x.get("name2") not in GENE_IDS:
        continue
    st_, en_ = _ints(x["exonStarts"]), _ints(x["exonEnds"])
    exons = sorted((a + 1, b) for a, b in zip(st_, en_))          # UCSC 0-based half-open -> 1-based inclusive
    cds = [(max(a, x["cdsStart"] + 1), min(b, x["cdsEnd"])) for a, b in exons
           if x["cdsEnd"] > x["cdsStart"] and b >= x["cdsStart"] + 1 and a <= x["cdsEnd"]]
    allt.append(dict(source="RefSeq curated (UCSC hg38 ncbiRefSeqCurated)", gene=x["name2"], transcript_id=x["name"],
                     strand=x["strand"], start=x["txStart"] + 1, end=x["txEnd"], exons=exons, cds=cds, tags="",
                     canonical=False))
GT = []
for t in allt:
    loc, k = locate(SITE, t["exons"], t["cds"], t["strand"])
    covers = t["start"] <= SITE <= t["end"]
    GT.append(dict(source=t["source"], gene=t["gene"], transcript_id=t["transcript_id"], strand=t["strand"],
                   tx_start=t["start"], tx_end=t["end"], n_exons=len(t["exons"]), tags=t["tags"],
                   mane_select=t["canonical"], span_covers_site=covers, site_location=loc, site_in_exon=k is not None,
                   dist_site_to_tx_span_bp=0 if covers else min(abs(SITE - t["start"]), abs(SITE - t["end"])),
                   exons=";".join(f"{a}-{b}" for a, b in t["exons"])))
GT = pd.DataFrame(GT).sort_values(["source", "gene", "tx_start", "transcript_id"])
GT.insert(0, "site_GRCh38", f"chr{CHR}:{SITE}")
assert not GT.duplicated(["source", "transcript_id"]).any()
GT.to_csv(os.path.join(OUT, "geometry_gene_transcripts.tsv"), sep="\t", index=False)
for src in GT["source"].unique():
    for nm in ("DNASE1", "TRAP1"):
        assert ((GT["source"] == src) & (GT["gene"] == nm)).any(), f"{nm} missing from {src}"


def _views(src):
    g = GT[GT["source"] == src]
    yield "gene-level: ALL transcripts of DNASE1 and TRAP1", g
    if src.startswith("Ensembl"):
        yield "canonical: MANE Select transcript of each gene", g[g["mane_select"]]


for src in GT["source"].unique():
    for scope, g in _views(src):
        exu, span, covers = {}, {}, {}
        for nm in ("DNASE1", "TRAP1"):
            sub = g[g["gene"] == nm]
            assert len(sub), (src, scope, nm)
            span[nm] = (int(sub["tx_start"].min()), int(sub["tx_end"].max()))
            exu[nm] = merge([tuple(map(int, x.split("-"))) for es in sub["exons"] for x in es.split(";") if x])
            covers[nm] = sub.loc[sub["span_covers_site"], "transcript_id"].tolist()
        for kind, ivs in (("transcript-span overlap", intersect([span["DNASE1"]], [span["TRAP1"]])),
                          ("exon-union overlap (sense-antisense exonic complementarity)", intersect(exu["DNASE1"], exu["TRAP1"]))):
            for s_, e_ in (ivs or [(None, None)]):
                inside = s_ is not None and s_ <= SITE <= e_
                ov.append(dict(source=src, scope=scope, kind=kind, start=s_, end=e_,
                               length_bp=0 if s_ is None else e_ - s_ + 1, site_inside=inside,
                               dist_site_to_interval_bp=None if s_ is None else (0 if inside else min(abs(SITE - s_), abs(SITE - e_))),
                               n_DNASE1_tx=int((g["gene"] == "DNASE1").sum()), n_TRAP1_tx=int((g["gene"] == "TRAP1").sum()),
                               DNASE1_tx_spanning_site=",".join(covers["DNASE1"]) or "none",
                               n_TRAP1_tx_spanning_site=len(covers["TRAP1"])))
pd.DataFrame(ov).to_csv(os.path.join(OUT, "geometry_overlap.tsv"), sep="\t", index=False)

# ---------------- repeats ----------------
rm = get(f"https://api.genome.ucsc.edu/getData/track?genome=hg38;track=rmsk;chrom=chr{CHR};start={LO-1};end={HI}",
         f"ucsc_rmsk_{LO}_{HI}")
seq_u = get(f"https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr{CHR};start={SITE-11};end={SITE+10}",
            f"ucsc_seq_{SITE-10}_{SITE+10}")
rr = []
items = rm.get("rmsk", rm.get(f"chr{CHR}", []))
for x in items:
    s1, e1 = x["genoStart"] + 1, x["genoEnd"]
    rr.append(dict(source="UCSC hg38 rmsk", name=x["repName"], cls=x["repClass"], family=x["repFamily"],
                   strand=x["strand"], start=s1, end=e1, site_inside=s1 <= SITE <= e1,
                   dist_to_site_bp=0 if s1 <= SITE <= e1 else min(abs(SITE - s1), abs(SITE - e1))))
for x in reps:
    rr.append(dict(source=f"Ensembl REST release {rel[0]} repeat", name=x.get("description"), cls=x.get("repeat_class", ""),
                   family="", strand={1: "+", -1: "-"}.get(x.get("strand"), "."), start=x["start"], end=x["end"],
                   site_inside=x["start"] <= SITE <= x["end"],
                   dist_to_site_bp=0 if x["start"] <= SITE <= x["end"] else min(abs(SITE - x["start"]), abs(SITE - x["end"]))))
rep = pd.DataFrame(rr).sort_values(["source", "start"])
rep.to_csv(os.path.join(OUT, "geometry_repeats.tsv"), sep="\t", index=False)

# ---------------- reference base ----------------
se, su = seq_e["seq"].upper(), seq_u["dna"].upper()
assert len(se) == 21 and len(su) == 21, (len(se), len(su))
base_e, base_u = se[10], su[10]
implied = {"A": "+ (A on plus strand: the editable adenosine is in plus-strand RNA)",
           "T": "- (T on plus strand: the editable adenosine is in minus-strand RNA)"}.get(base_e, "neither A nor T: not an A-to-I-compatible base")
pd.DataFrame([dict(site_GRCh38=f"chr{CHR}:{SITE}", ensembl_context_21bp=se, ucsc_context_21bp=su,
                   ref_base_ensembl=base_e, ref_base_ucsc=base_u, sources_agree=base_e == base_u,
                   implied_strand_of_edited_RNA=implied, ensembl_release=rel[0],
                   ensembl_assembly=asm.get("assembly_name"))]).to_csv(os.path.join(OUT, "geometry_site.tsv"), sep="\t", index=False)
print(geo[["source", "gene", "transcript_id", "strand", "biotype", "site_location"]].to_string(index=False))
print(pd.DataFrame(ov).to_string(index=False))
print(rep[rep["dist_to_site_bp"] < 1500].to_string(index=False))
print("ref base:", base_e, base_u, implied, "| Ensembl release", rel)
