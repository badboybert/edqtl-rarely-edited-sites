#!/usr/bin/env python
"""P2.6 step 4c (fix round 2): RefSeq ALL (curated + predicted) transcripts over the editing site chr16:3678761 (GRCh38).

Why: scripts/42_p26_dnase1_04_geometry.py used RefSeq CURATED only (UCSC ncbiRefSeqCurated). The round-2 verifier
reported a predicted plus-strand RefSeq ncRNA (XR_007064950.1, LOC124903630) that covers the site exonically. This
script adds the RefSeq ALL view without touching the step-4 outputs.

Source: UCSC API (hg38) tracks ncbiRefSeq (RefSeq All) and ncbiRefSeqPredicted, chr16:3,600,000-3,730,000.
Responses are written to a NEW download directory data/phase2_downloads/p26_ucsc_ncbiRefSeq_r3/ with MANIFEST.tsv
(url, bytes, Content-Length or "not sent", sha256, UTC time). A cached response is re-hashed against the manifest.
Output: results/phase2/p26_dnase1/geometry_refseq_all_tx.tsv - one row per (track, transcript) whose span overlaps
site +/-5 kb: gene, accession class (NM/NR curated; XM/XR predicted), strand, span, exons, site location, whether the
transcript lies on the edited strand (minus; ref base T, geometry_site.tsv).
Run: python -I scripts/42_p26_dnase1_04c_refseq_all.py
"""
import hashlib, json, os, time, urllib.request
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "results", "phase2", "p26_dnase1")
CACHE = os.path.join(ROOT, "data", "phase2_downloads", "p26_ucsc_ncbiRefSeq_r3")
os.makedirs(CACHE, exist_ok=True)
CHR, SITE, FLANK = "chr16", 3678761, 5000
LO, HI = 3600000, 3730000
EDITED_STRAND = "-"   # ref base T on plus (geometry_site.tsv): the editable A is in minus-strand RNA


def get(url, name):
    path, man = os.path.join(CACHE, name + ".json"), os.path.join(CACHE, "MANIFEST.tsv")
    if os.path.exists(path):
        data = open(path, "rb").read()
        rec = pd.read_csv(man, sep="\t", dtype=str).set_index("name").loc[name]
        assert hashlib.sha256(data).hexdigest() == rec["sha256"], f"cache sha256 mismatch {name}"
        assert len(data) == int(rec["bytes"]), name
        return json.loads(data)
    for i in range(5):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"Accept": "application/json"}), timeout=120) as r:
                data = r.read(); clen = r.headers.get("Content-Length")
            if clen is not None and int(clen) != len(data):
                raise IOError(f"short read {len(data)}/{clen}")
            obj = json.loads(data)          # a truncated JSON body fails here
            open(path, "wb").write(data)
            new = not os.path.exists(man)
            with open(man, "a") as fh:
                if new:
                    fh.write("name\turl\tbytes\tcontent_length\tsha256\tfetched_utc\n")
                fh.write(f"{name}\t{url}\t{len(data)}\t{clen or 'not sent'}\t{hashlib.sha256(data).hexdigest()}\t"
                         f"{time.strftime('%FT%TZ', time.gmtime())}\n")
            return obj
        except Exception as e:  # noqa
            print("retry", url, e); time.sleep(3 * (i + 1))
    raise RuntimeError(url)


def ints(x):
    return [int(v) for v in (x.split(",") if isinstance(x, str) else x) if str(v) != ""]


def locate(exons, cds_lo, cds_hi, strand):
    """exons: 1-based inclusive, sorted by start. Returns (location string, in_exon)."""
    n = len(exons)
    for k, (s, e) in enumerate(exons):
        if s <= SITE <= e:
            num = k + 1 if strand == "+" else n - k
            if cds_hi < cds_lo:
                return f"exon {num}/{n} (non-coding transcript)", True
            if cds_lo <= SITE <= cds_hi:
                return f"exon {num}/{n} (CDS)", True
            up = SITE < cds_lo if strand == "+" else SITE > cds_hi
            return f"exon {num}/{n} ({'5' if up else '3'}'UTR)", True
    for (s1, e1), (s2, e2) in zip(exons, exons[1:]):
        if e1 < SITE < s2:
            return f"intron (between exons at {e1} and {s2})", False
    return "outside transcript span", False


rows = []
for track in ("ncbiRefSeq", "ncbiRefSeqPredicted"):
    url = f"https://api.genome.ucsc.edu/getData/track?genome=hg38;track={track};chrom={CHR};start={LO};end={HI}"
    j = get(url, f"ucsc_{track}_{LO}_{HI}")
    items = j.get(track, j.get(CHR, []))
    assert isinstance(items, list) and len(items) > 0, f"{track}: no items returned"
    for x in items:
        st, en = ints(x["exonStarts"]), ints(x["exonEnds"])
        assert len(st) == len(en) == int(x["exonCount"]), x["name"]
        exons = sorted((a + 1, b) for a, b in zip(st, en))      # UCSC 0-based half-open -> 1-based inclusive
        t0, t1 = x["txStart"] + 1, x["txEnd"]
        if t1 < SITE - FLANK or t0 > SITE + FLANK:
            continue
        loc, inex = locate(exons, x["cdsStart"] + 1, x["cdsEnd"], x["strand"])
        acc = x["name"]
        rows.append(dict(site_GRCh38=f"{CHR}:{SITE}", ucsc_track=track, gene=x.get("name2"), transcript_id=acc,
                         accession_class=("predicted (XM/XR)" if acc[:3] in ("XM_", "XR_") else
                                          "curated (NM/NR)" if acc[:3] in ("NM_", "NR_") else "other"),
                         strand=x["strand"], on_edited_strand=x["strand"] == EDITED_STRAND, tx_start=t0, tx_end=t1,
                         n_exons=len(exons), span_covers_site=t0 <= SITE <= t1, site_location=loc, site_in_exon=inex,
                         exons=";".join(f"{a}-{b}" for a, b in exons)))
R = pd.DataFrame(rows).sort_values(["ucsc_track", "gene", "tx_start", "transcript_id"])
assert not R.duplicated(["ucsc_track", "transcript_id", "tx_start"]).any()
R.to_csv(os.path.join(OUT, "geometry_refseq_all_tx.tsv"), sep="\t", index=False)
cov = R[R["span_covers_site"]]
print(R[["ucsc_track", "gene", "transcript_id", "accession_class", "strand", "tx_start", "tx_end", "site_location"]].to_string(index=False))
for track in R["ucsc_track"].unique():
    c = cov[cov["ucsc_track"] == track]
    print(f"{track}: {len(R[R.ucsc_track == track])} transcripts overlap site +/-5 kb; {len(c)} span the site; "
          f"site exonic in {int(c['site_in_exon'].sum())} "
          f"({', '.join(f'{a}:{b}({s})' for a, b, s in c[c.site_in_exon][['gene', 'transcript_id', 'strand']].values) or 'none'})")
