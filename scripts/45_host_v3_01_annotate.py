#!/usr/bin/env python
"""
45_host_v3_01_annotate.py -- strand- AND transcript-aware host annotation (v3) for every MR-hit editing site.

Replaces scripts/08_annotate_hits.py host logic (first GENCODE v26 gene spanning the site, protein_coding
preferred, strand ignored, nearest-gene i-1..i+1 neighbour bug). Pre-specified rules (task S1A, not tuned):
  R1 candidates = GENCODE v26 transcripts on the EDITED strand whose span contains the site, excluding
     transcripts tagged readthrough_transcript.
  R2 prefer candidates tagged 'basic'; if none, use the rest and set host_support='non-basic only'; if no
     candidate at all, host_v3='none (unannotated on edited strand)'.
  R3 among candidate genes: protein_coding > lncRNA classes > other; ties -> more candidate basic
     transcripts, then shorter gene span, then gene_id order; record n_tied and the tied genes.
  R4 site location in the host's candidate transcripts: exonic (any) / intronic (in all) / UTR (5'/3').
  R5 if no gene spans the site on either strand: nearest gene by true distance over ALL genes.
  R6 record opposite-strand genes spanning the site (and whether any spanning transcript is basic).

INTERPRETATIONS RECORDED BEFORE RUNNING (see INTERPRETATIONS list below; also written to interpretations.txt):
  I1 transcript/gene span = GTF feature start..end inclusive, 1-based (same convention as p44, whose reference
     bases were fetched at pos..pos).
  I2 R2 is applied GLOBALLY across the candidate set (if ANY basic non-readthrough edited-strand transcript
     spans the site, every non-basic candidate is dropped, before gene ranking). Per-gene alternative is
     reported as a sensitivity only (host_v3_alt_pergene_basic), never as the primary.
  I3 R3 gene type = gene_type of the GENCODE gene record. "n_tied" = number of candidate genes in the best
     type class (the set on which the tie-break criteria act); tie_resolved_by names the first criterion
     that separated the chosen gene from the runner-up (none if the best class holds one gene).
  I4 R5 triggers only when NO gene RECORD spans the site on either strand. host_v3 is then the literal string
     'intergenic (nearest gene)'; nearest-gene symbol/id/strand/distance go to separate columns. A site
     spanned by a gene record on the opposite strand only (or only by readthrough transcripts, or in a gap
     between the transcripts of a gene) is 'none (unannotated on edited strand)', NOT intergenic.
  I5 `changed` compares gene LABELS (symbol): host_v2 vs gene_label_v3 (host symbol; nearest-gene symbol for
     intergenic sites; 'none' for none). Columns changed_id_only (same symbol, different gene_id) and
     host_status_v2 / host_status_v3 expose the rest.
  I6 change_reason = the EARLIEST stage of the ladder v2 -> A(strand) -> B(readthrough) -> C(basic) -> D(type/tie)
     at which the label first differs from v2; the full path is in change_path.
  I7 R4: per candidate transcript the site is CDS (CDS/start_codon/stop_codon feature), 5'UTR/3'UTR (UTR feature;
     side from the transcript's CDS bounds and strand), exon of a non-coding transcript, exon with no CDS/UTR
     feature (flagged), or intron. site_location_detail precedence: CDS > UTR > non-coding exon > other exon >
     intron; site_location = exonic if ANY candidate transcript is exonic, intronic only if intronic in ALL.
  I8 R6 lists gene RECORDS spanning the site on the opposite strand; basic=Y if any transcript of that gene
     spanning the site carries tag basic (readthrough transcripts are NOT excluded here); RT=Y if all of its
     spanning transcripts are readthrough-tagged.
  I9 A "readthrough gene" (positive control) = a gene all of whose transcripts carry readthrough_transcript.
  I10 Edited strand = p44 site_strand_host.tsv (Ensembl reference base A->'+', T->'-'; UCSC cross-verified).

Outputs (results/phase2/p45_host_v3/): site_host_v3.tsv, record_host_v3.tsv (all 1,763 MR-hit records),
  sm_gene_map.tsv, sm_gene_outcome_pairs_v3.tsv, controls.tsv, mutation_tests.tsv, gates.tsv, claims_part1.tsv,
  interpretations.txt
"""
import os, sys, re, gzip, csv, json, time, bisect, statistics
from collections import defaultdict, Counter
sys.stdout.reconfigure(encoding="utf-8")

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
OUT = os.path.join(ROOT, "results", "phase2", "p45_host_v3"); os.makedirs(OUT, exist_ok=True)
GTF_T = os.path.join(ROOT, "data", "phase2_downloads", "p23_kidney_gencode_v26", "gencode.v26.annotation.gtf.gz")
GTF_G = os.path.join(ROOT, "data", "gencode.v26.genes.gtf.gz")
LOG = open(os.path.join(ROOT, "logs", "phase2b_S1A_annotate.log"), "a", encoding="utf-8")
def say(*a):
    m = f"[{time.strftime('%H:%M:%S')}] " + " ".join(str(x) for x in a)
    print(m, flush=True); LOG.write(m + "\n"); LOG.flush()

INTERPRETATIONS = [l.strip() for l in __doc__.split("INTERPRETATIONS RECORDED BEFORE RUNNING")[1].split("Outputs (")[0].splitlines() if l.strip()]
open(os.path.join(OUT, "interpretations.txt"), "w", encoding="utf-8").write(
    "Interpretations fixed before the first run of 45_host_v3_01_annotate.py\n" + "\n".join(INTERPRETATIONS) + "\n")

LNC = {"lincRNA", "antisense", "sense_intronic", "sense_overlapping", "processed_transcript",
       "3prime_overlapping_ncRNA", "bidirectional_promoter_lncRNA", "macro_lncRNA", "non_coding"}
def type_class(t): return 0 if t == "protein_coding" else 1 if t in LNC else 2
def nov(gid): return re.sub(r"\.\d+(?=$|_)", "", gid)          # ENSG..._PAR_Y safe
RE_ATTR = re.compile(r'(\w+) "([^"]*)"')
RE_TID = re.compile(r'transcript_id "([^"]+)"')

# ------------------------------------------------------------------ sites / strand / hits / registry
hits = list(csv.DictReader(open(os.path.join(ROOT, "results", "mr_screen_hits_annotated.tsv"), encoding="utf-8"), delimiter="\t"))
site08 = {}
for h in hits:
    g = (h["gene"], h["gene_type"], int(float(h["dist_to_gene"])))
    assert site08.setdefault(h["editing_site"], g) == g, f"site with two 08 hosts: {h['editing_site']}"
sites = sorted(site08)
p44 = {r["editing_site"]: r for r in csv.DictReader(open(os.path.join(ROOT, "results", "phase2", "p44_strand", "site_strand_host.tsv"), encoding="utf-8"), delimiter="\t")}
assert set(p44) == set(sites) and len(p44) == len(sites) == 1607, "p44 sites != MR-hit sites"
edited = {s: p44[s]["edited_strand"] for s in sites}
assert set(edited.values()) == {"+", "-"}, set(edited.values())
reg = list(csv.DictReader(open(os.path.join(ROOT, "registry", "coloc_records.tsv"), encoding="utf-8"), delimiter="\t"))
assert len(reg) == 883 and len({r["record_key"] for r in reg}) == 883
SM = {"Strong", "Moderate"}
sm_rec = [r for r in reg if r["tier_1e5"] in SM]
assert len(sm_rec) == 218 and len({r["gene"] for r in sm_rec}) == 61
say(f"sites={len(sites)} hits={len(hits)} registry={len(reg)} S/M records={len(sm_rec)} S/M genes={len({r['gene'] for r in sm_rec})}")
sites_by_chrom = defaultdict(list)
for s in sites:
    c, p = s.split("_"); sites_by_chrom[c].append(int(p))
for c in sites_by_chrom: sites_by_chrom[c].sort()

# ------------------------------------------------------------------ GENCODE v26 (transcript-level GTF)
say("parsing transcript-level GENCODE v26 GTF ...")
genes, tx = {}, {}
tx_by_chrom, genes_by_chrom = defaultdict(list), defaultdict(list)
cds_bounds = {}            # transcript_id -> [lo, hi] over CDS/start_codon/stop_codon features
feat_at = defaultdict(set)  # (transcript_id, pos) -> {exon, CDS, UTR, start_codon, stop_codon}
nlines = 0
with gzip.open(GTF_T, "rt", encoding="utf-8") as fh:
    for ln in fh:
        if ln.startswith("#"): continue
        f = ln.rstrip("\n").split("\t"); nlines += 1
        ft = f[2]
        if ft == "gene":
            d, tags = {}, []
            for k, v in RE_ATTR.findall(f[8]):
                if k == "tag": tags.append(v)
                else: d[k] = v
            g = dict(id=d["gene_id"], chrom=f[0], s=int(f[3]), e=int(f[4]), strand=f[6], name=d["gene_name"], type=d["gene_type"], tags=frozenset(tags))
            assert g["id"] not in genes; genes[g["id"]] = g; genes_by_chrom[f[0]].append(g)
        elif ft == "transcript":
            d, tags = {}, []
            for k, v in RE_ATTR.findall(f[8]):
                if k == "tag": tags.append(v)
                else: d[k] = v
            t = dict(id=d["transcript_id"], gene_id=d["gene_id"], chrom=f[0], s=int(f[3]), e=int(f[4]), strand=f[6],
                     tags=frozenset(tags), ttype=d.get("transcript_type", "NA"))
            assert t["id"] not in tx; tx[t["id"]] = t; tx_by_chrom[f[0]].append(t)
        elif ft in ("exon", "CDS", "UTR", "start_codon", "stop_codon"):
            s, e = int(f[3]), int(f[4])
            m = RE_TID.search(f[8]); tid = m.group(1)
            if ft in ("CDS", "start_codon", "stop_codon"):
                b = cds_bounds.get(tid)
                if b is None: cds_bounds[tid] = [s, e]
                else:
                    if s < b[0]: b[0] = s
                    if e > b[1]: b[1] = e
            sp = sites_by_chrom.get(f[0])
            if sp:
                lo, hi = bisect.bisect_left(sp, s), bisect.bisect_right(sp, e)
                for p in sp[lo:hi]: feat_at[(tid, p)].add(ft)
say(f"  lines={nlines:,} genes={len(genes):,} transcripts={len(tx):,} transcripts_with_CDS={len(cds_bounds):,} site-feature hits={len(feat_at):,}")
assert len(genes) == 58219 and len(tx) == 199324, (len(genes), len(tx))   # counts from awk over the same file
for t in tx.values(): assert t["gene_id"] in genes and genes[t["gene_id"]]["chrom"] == t["chrom"] and genes[t["gene_id"]]["strand"] == t["strand"]
gene_tx = defaultdict(list)
for t in tx.values(): gene_tx[t["gene_id"]].append(t)
RT = "readthrough_transcript"
allRT_genes = {gid for gid, ts in gene_tx.items() if ts and all(RT in t["tags"] for t in ts)}
mixedRT_genes = {gid for gid, ts in gene_tx.items() if any(RT in t["tags"] for t in ts)} - allRT_genes
say(f"  readthrough genes (all transcripts tagged): {len(allRT_genes)}; mixed: {len(mixedRT_genes)}")

# genes-level GTF (used by 08) must have identical gene records
g2 = {}
genes08 = defaultdict(list)
with gzip.open(GTF_G, "rt", encoding="utf-8") as fh:
    for ln in fh:
        f = ln.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "gene": continue
        d = {k: v for k, v in RE_ATTR.findall(f[8]) if k != "tag"}
        g2[d["gene_id"]] = (f[0], int(f[3]), int(f[4]), f[6], d["gene_name"], d["gene_type"])
        genes08[f[0]].append((int(f[3]), int(f[4]), d["gene_name"], d["gene_type"], d["gene_id"]))
assert set(g2) == set(genes) and all(g2[i] == (genes[i]["chrom"], genes[i]["s"], genes[i]["e"], genes[i]["strand"], genes[i]["name"], genes[i]["type"]) for i in genes), "gene records differ between GTFs"
say(f"  genes-level GTF: {len(g2):,} gene records identical to the transcript-level GTF (id, chrom, span, strand, name, type)")
for c in genes08: genes08[c].sort()
starts08 = {c: [g[0] for g in genes08[c]] for c in genes08}

def annotate08(chrom, pos):
    """Exact re-implementation of scripts/08_annotate_hits.py (including the i-1..i+1 neighbour bug); returns (name,type,dist,gene_id)."""
    gl = genes08.get(chrom)
    if not gl: return ("intergenic", "", None, "NA")
    hosts = [g for g in gl if g[0] <= pos <= g[1]]
    if hosts:
        pc = [g for g in hosts if g[3] == "protein_coding"]
        g = (pc or hosts)[0]; return (g[2], g[3], 0, g[4])
    i = bisect.bisect_left(starts08[chrom], pos); cand = []
    for j in (i - 1, i, i + 1):
        if 0 <= j < len(gl):
            s, e, n, t, gid = gl[j]; d = 0 if s <= pos <= e else min(abs(pos - s), abs(pos - e)); cand.append((d, n, t, gid))
    cand.sort(); return (cand[0][1], cand[0][2], cand[0][0], cand[0][3])

# ------------------------------------------------------------------ per-site candidate sets
span_tx, span_genes = {}, {}
for s in sites:
    c, p = s.split("_"); p = int(p)
    span_tx[s] = [t for t in tx_by_chrom[c] if t["s"] <= p <= t["e"]]
    span_genes[s] = [g for g in genes_by_chrom[c] if g["s"] <= p <= g["e"]]

def rank_key(gid, cand_by_gene):
    g = genes[gid]
    nb = sum(1 for t in cand_by_gene[gid] if "basic" in t["tags"])
    return (-nb, g["e"] - g["s"] + 1, nov(gid), gid)

def v2style_pick(gids):
    """08's preference restricted to a gene set: protein_coding first, else first by (start,end,name,type,id)."""
    L = sorted((genes[i]["s"], genes[i]["e"], genes[i]["name"], genes[i]["type"], i) for i in gids)
    pc = [x for x in L if x[3] == "protein_coding"]
    x = (pc or L)[0] if L else None
    return x[4] if x else None

def assign(s, strand, strand_aware=True, R1=True, R2=True):
    """Return dict describing the v3 assignment of site s given the edited strand."""
    T = span_tx[s]
    cands = [t for t in T if (t["strand"] == strand or not strand_aware)]
    n_cand_all = len(cands)
    if R1: cands = [t for t in cands if RT not in t["tags"]]
    n_after_R1 = len(cands)
    basic = [t for t in cands if "basic" in t["tags"]]
    if R2 and basic: cands, support = basic, "basic"
    elif cands: support = "non-basic only" if R2 else "(R2 off)"
    else: support = "none"
    by_gene = defaultdict(list)
    for t in cands: by_gene[t["gene_id"]].append(t)
    res = dict(cands=cands, support=support, by_gene=by_gene, n_cand_all=n_cand_all, n_after_R1=n_after_R1)
    if not by_gene:
        res.update(host=None, tied=[], n_tied=0, resolved_by="NA"); return res
    cls = {gid: type_class(genes[gid]["type"]) for gid in by_gene}
    top = min(cls.values())
    tied = sorted([gid for gid in by_gene if cls[gid] == top], key=lambda gid: rank_key(gid, by_gene))
    if len(tied) == 1: rb = "none"
    else:
        k0, k1 = rank_key(tied[0], by_gene), rank_key(tied[1], by_gene)
        rb = "n_basic_tx" if k0[0] != k1[0] else "gene_span" if k0[1] != k1[1] else "gene_id"
    res.update(host=tied[0], tied=tied, n_tied=len(tied), resolved_by=rb)
    return res

def classify_in_tx(t, pos):
    fts = feat_at.get((t["id"], pos), set()); cb = cds_bounds.get(t["id"])
    if fts & {"CDS", "start_codon", "stop_codon"}: return "CDS"
    if "UTR" in fts:
        if cb is None: return "UTR (unresolved: transcript has no CDS)"
        before = pos < cb[0]
        if t["strand"] == "+": return "5'UTR" if before else "3'UTR"
        return "3'UTR" if before else "5'UTR"
    if "exon" in fts: return "exon (non-coding transcript)" if cb is None else "exon (coding transcript; no CDS/UTR feature)"
    return "intron"

def location(host, by_gene, pos):
    ts = sorted(by_gene[host], key=lambda t: t["id"])
    per = [(t["id"], classify_in_tx(t, pos)) for t in ts]
    kinds = {k for _, k in per}
    if "CDS" in kinds: det = "CDS"
    elif kinds & {"5'UTR", "3'UTR"}:
        det = "UTR (" + "/".join(x for x in ("5'", "3'") if x + "UTR" in kinds) + ")"
    elif any(k.startswith("UTR (unresolved") for k in kinds): det = "UTR (unresolved)"
    elif "exon (non-coding transcript)" in kinds: det = "exon (non-coding transcript)"
    elif any(k.startswith("exon (coding") for k in kinds): det = "exon (coding transcript; no CDS/UTR feature)"
    else: det = "intronic"
    return ("intronic" if det == "intronic" else "exonic"), det, ";".join(f"{a}:{b}" for a, b in per)

# ------------------------------------------------------------------ annotate every site
rows = []
mism08 = []
for s in sites:
    c, p = s.split("_"); p = int(p); st = edited[s]
    n08, t08, d08, gid08 = annotate08(c, p)
    if not (n08 == site08[s][0] and t08 == site08[s][1] and d08 == site08[s][2]): mism08.append((s, (n08, t08, d08), site08[s]))
    A = assign(s, st)
    host = A["host"]
    sg = span_genes[s]
    same_g = [g for g in sg if g["strand"] == st]; opp_g = [g for g in sg if g["strand"] != st]
    row = dict(editing_site=s, edited_strand=st, host_v2=n08, host_v2_gene_id=gid08, host_v2_type=t08, host_v2_dist=d08,
               host_status_v2="spanning gene" if d08 == 0 else "nearest gene (distance>0)")
    # ---- opposite-strand genes (R6)
    opp_str, opp_ids, n_opp_basic = [], [], 0
    for g in sorted(opp_g, key=lambda g: (type_class(g["type"]), g["s"], g["id"])):
        ts = [t for t in span_tx[s] if t["gene_id"] == g["id"]]
        b = any("basic" in t["tags"] for t in ts); rt = bool(ts) and all(RT in t["tags"] for t in ts)
        n_opp_basic += b
        opp_str.append(f"{g['name']}({g['type']};basic={'Y' if b else 'N'};RT={'Y' if rt else 'N'};n_span_tx={len(ts)})"); opp_ids.append(nov(g["id"]))
    row.update(opposite_strand_genes=";".join(opp_str) or "NA", opposite_strand_gene_ids=";".join(opp_ids) or "NA", n_opposite_basic_genes=n_opp_basic)
    nearest = None
    if not sg:                                   # R5: no gene record spans the site on either strand
        cand = []
        for g in genes_by_chrom[c]:
            d = 0 if g["s"] <= p <= g["e"] else min(abs(p - g["s"]), abs(p - g["e"])); cand.append((d, g["id"]))
        dmin = min(d for d, _ in cand); near = sorted(i for d, i in cand if d == dmin)
        ng = genes[near[0]]
        nearest = dict(sym=ng["name"], gid=ng["id"], strand=ng["strand"], dist=dmin, n_at_min=len(near), type=ng["type"])
        row.update(host_v3="intergenic (nearest gene)", host_v3_gene_id="NA", host_v3_gene_id_versionless="NA", host_v3_type="NA",
                   host_support="intergenic (no gene record on either strand)", n_tied=0, tied_genes="NA", tie_resolved_by="NA",
                   site_location="intergenic", site_location_detail="intergenic", site_location_by_transcript="NA", transcripts_used="NA",
                   host_status_v3="intergenic", gene_label_v3=nearest["sym"])
    elif host is None:
        why = ("only readthrough transcripts on edited strand" if any(t["strand"] == st for t in span_tx[s]) else
               "gene record spans site on edited strand but no transcript does (gap)" if same_g else "no edited-strand gene record spans the site")
        row.update(host_v3="none (unannotated on edited strand)", host_v3_gene_id="NA", host_v3_gene_id_versionless="NA", host_v3_type="NA",
                   host_support="none (" + why + ")", n_tied=0, tied_genes="NA", tie_resolved_by="NA",
                   site_location="not assessed (no edited-strand candidate)", site_location_detail="not assessed (no edited-strand candidate)",
                   site_location_by_transcript="NA", transcripts_used="NA", host_status_v3="none on edited strand", gene_label_v3="none")
    else:
        g = genes[host]; loc, det, per = location(host, A["by_gene"], p)
        row.update(host_v3=g["name"], host_v3_gene_id=g["id"], host_v3_gene_id_versionless=nov(g["id"]), host_v3_type=g["type"],
                   host_support=A["support"], n_tied=A["n_tied"],
                   tied_genes=";".join(f"{genes[i]['name']}:{nov(i)}" for i in A["tied"]), tie_resolved_by=A["resolved_by"],
                   site_location=loc, site_location_detail=det, site_location_by_transcript=per,
                   transcripts_used=";".join(sorted(t["id"] for t in A["by_gene"][host])), host_status_v3="host", gene_label_v3=g["name"])
    row.update(n_candidate_tx_edited_strand=A["n_cand_all"], n_candidate_tx_after_R1=A["n_after_R1"], n_candidate_tx_used=len(A["cands"]),
               n_candidate_genes=len(A["by_gene"]),
               nearest_gene=nearest["sym"] if nearest else "NA", nearest_gene_id=nov(nearest["gid"]) if nearest else "NA",
               nearest_gene_strand=nearest["strand"] if nearest else "NA", nearest_gene_dist=nearest["dist"] if nearest else "NA",
               nearest_gene_n_at_min_dist=nearest["n_at_min"] if nearest else "NA")
    # ---- ladder v2 -> A -> B -> C -> D
    lab = {"v2": gid08}
    sgE = [g["id"] for g in sg if g["strand"] == st]
    lab["A"] = v2style_pick(sgE) if sgE else None                                       # strand only
    txE = [t for t in span_tx[s] if t["strand"] == st]
    lab["B"] = v2style_pick({t["gene_id"] for t in txE if RT not in t["tags"]}) if txE else None   # + R1
    nrt = [t for t in txE if RT not in t["tags"]]; nb = [t for t in nrt if "basic" in t["tags"]]
    lab["C"] = v2style_pick({t["gene_id"] for t in (nb or nrt)})                         # + R2
    lab["D"] = host                                                                      # + R3 (final)
    row["_ladder"] = lab
    # sensitivity: per-gene basic (I2 alternative): type class first, then basic-supported, then the usual tie-breaks
    pg = [t for t in txE if RT not in t["tags"]]; bg = defaultdict(list)
    for t in pg: bg[t["gene_id"]].append(t)
    if bg:
        alt = sorted(bg, key=lambda gid: (type_class(genes[gid]["type"]), 0 if any("basic" in t["tags"] for t in bg[gid]) else 1,
                                          -sum("basic" in t["tags"] for t in bg[gid]), genes[gid]["e"] - genes[gid]["s"] + 1, nov(gid), gid))[0]
    else: alt = None
    row["_alt_pergene"] = alt
    rows.append(row)
R = {r["editing_site"]: r for r in rows}
say(f"annotated {len(rows)} sites")

# ------------------------------------------------------------------ change attribution
def label_of(gid): return genes[gid]["name"] if gid else "none"
STAGES = ["A", "B", "C", "D"]
STAGE_NAME = {"A": "strand", "B": "readthrough", "C": "non-basic", "D": "type-or-tie"}
n_wobble = 0
for r in rows:
    lab = r.pop("_ladder"); alt = r.pop("_alt_pergene")
    r["host_v3_alt_pergene_basic"] = genes[alt]["name"] if (alt and r["host_status_v3"] == "host") else ("NA" if r["host_status_v3"] != "host" else "none")
    r["host_v3_alt_pergene_basic_differs"] = "Y" if (r["host_status_v3"] == "host" and alt and genes[alt]["name"] != r["host_v3"]) else "N"
    v2l, v3l = r["host_v2"], r["gene_label_v3"]
    r["changed"] = "Y" if v2l != v3l else "N"
    r["changed_id_only"] = "Y" if (v2l == v3l and r["host_status_v3"] == "host" and r["host_v2_gene_id"] != r["host_v3_gene_id"]) else "N"
    r["changed_status"] = "Y" if (r["host_status_v2"] == "spanning gene") != (r["host_status_v3"] == "host") else "N"
    if r["host_status_v3"] == "intergenic":
        r["change_path"] = "nearest-gene fix" if r["changed"] == "Y" else "none"
        r["change_reason"] = r["change_path"]
        r["change_note"] = "08 label was a nearest-gene label (distance>0); v3 reports intergenic" if r["host_status_v2"] != "spanning gene" else "08 had a spanning gene; v3 finds none (inconsistent)"
        assert r["host_status_v2"] != "spanning gene", f"{r['editing_site']}: 08 had a spanning gene but v3 finds no gene record on either strand"
        continue
    prev, path = lab["v2"], []
    for stg in STAGES:
        if lab[stg] != prev:
            path.append(STAGE_NAME[stg])
        prev = lab[stg]
    v2_id_is_span = (r["host_status_v2"] == "spanning gene")
    if not v2_id_is_span:      # 08 used a nearest-gene label although a gene record spans the site on some strand? impossible (gene spans => host)
        raise AssertionError(f"{r['editing_site']}: 08 nearest-gene label but v3 sees a spanning gene")
    # transcript-span gap: gene span on edited strand but no transcript span
    if lab["B"] is None and lab["A"] is not None and not [t for t in span_tx[r["editing_site"]] if t["strand"] == r["edited_strand"]]:
        path = [("transcript-span (gene-span gap)" if x == "readthrough" else x) for x in path]
    if r["changed"] == "N" and path and r["changed_id_only"] == "Y":
        r["change_path"] = "id-only, same symbol (duplicate-symbol locus): " + ">".join(path); r["change_reason"] = "none"
    elif r["changed"] == "N" and path:
        n_wobble += 1; r["change_path"] = "none (intermediate wobble: " + ">".join(path) + ")"; r["change_reason"] = "none"
    else:
        r["change_path"] = ">".join(path) if path else "none"; r["change_reason"] = path[0] if path else "none"
    if r["changed"] == "Y" and not path: r["change_reason"] = "type-or-tie"; r["change_path"] = "type-or-tie (unattributed)"
    r["change_note"] = ""
say(f"change attribution done; wobble cases (intermediate change, final label == v2): {n_wobble}")

FIELDS = ["editing_site", "edited_strand", "host_v2", "host_v2_gene_id", "host_v3", "host_v3_gene_id", "host_v3_gene_id_versionless", "host_v3_type",
          "host_support", "n_tied", "tied_genes", "site_location", "transcripts_used", "opposite_strand_genes", "changed", "change_reason",
          # extras
          "gene_label_v3", "host_status_v2", "host_status_v3", "changed_id_only", "changed_status", "change_path", "change_note", "tie_resolved_by",
          "site_location_detail", "site_location_by_transcript", "opposite_strand_gene_ids", "n_opposite_basic_genes", "host_v2_type", "host_v2_dist",
          "nearest_gene", "nearest_gene_id", "nearest_gene_strand", "nearest_gene_dist", "nearest_gene_n_at_min_dist",
          "n_candidate_tx_edited_strand", "n_candidate_tx_after_R1", "n_candidate_tx_used", "n_candidate_genes",
          "host_v3_alt_pergene_basic", "host_v3_alt_pergene_basic_differs"]
def write_tsv(path, fields, rws):
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="raise"); w.writeheader(); w.writerows(rws)
write_tsv(os.path.join(OUT, "site_host_v3.tsv"), FIELDS, rows)

# ------------------------------------------------------------------ gates and positive controls
gates = []
def gate(name, ok, detail):
    gates.append(dict(gate=name, result="PASS" if ok else "FAIL", detail=detail)); say(("PASS " if ok else "FAIL ") + name + "  [" + str(detail) + "]")
    if not ok: raise SystemExit(f"GATE FAILED: {name}: {detail}")
gate("one row per MR-hit site, one-to-one with hits/p44", len(rows) == len({r['editing_site'] for r in rows}) == 1607 and {r['editing_site'] for r in rows} == set(sites), f"n={len(rows)}")
gate("08 host label/type/distance reproduced for every MR-hit site by the re-implementation of scripts/08", not mism08, f"mismatches={len(mism08)} of {len(sites)}")
gate("registry gene == 08 host at every registry site", all(r["gene"] == R[r["editing_site"]]["host_v2"] for r in reg), "883 records")
bad = [r["editing_site"] for r in rows if r["host_status_v3"] == "host" and (genes[r["host_v3_gene_id"]]["strand"] != r["edited_strand"] or not (genes[r["host_v3_gene_id"]]["s"] <= int(r["editing_site"].split("_")[1]) <= genes[r["host_v3_gene_id"]]["e"]))]
gate("every v3 host is a gene record on the edited strand spanning the site", not bad, f"violations={len(bad)}")
bad = []
for r in rows:
    if r["host_status_v3"] != "host": continue
    p = int(r["editing_site"].split("_")[1]); ids = r["transcripts_used"].split(";")
    for i in ids:
        t = tx[i]
        if not (t["s"] <= p <= t["e"] and t["strand"] == r["edited_strand"] and RT not in t["tags"] and t["gene_id"] == r["host_v3_gene_id"]): bad.append((r["editing_site"], i))
        if r["host_support"] == "basic" and "basic" not in t["tags"]: bad.append((r["editing_site"], i, "not basic"))
        if r["host_support"] == "non-basic only" and "basic" in t["tags"]: bad.append((r["editing_site"], i, "basic in non-basic-only"))
gate("transcripts_used: span the site, edited strand, not readthrough, belong to host, support label consistent", not bad, f"violations={len(bad)}")
gate("no host is an all-transcripts-readthrough gene", not any(r["host_v3_gene_id"] in allRT_genes for r in rows), f"readthrough genes={len(allRT_genes)}")
gate("tied_genes includes the host and n_tied == its length", all((r["host_status_v3"] != "host") or (r["host_v3"] + ":" + r["host_v3_gene_id_versionless"] in r["tied_genes"].split(";") and r["n_tied"] == len(r["tied_genes"].split(";"))) for r in rows), "")
# cross-check against the independently verified p44 strand audit: the 'strand' stage must fire exactly where p44 says 08's host is on the opposite strand
p44_opp = {s for s in sites if p44[s]["cls"].startswith("08 host on OPPOSITE")}
strand_stage = {r["editing_site"] for r in rows if r["host_status_v3"] != "intergenic" and r["change_path"].split(">")[0] == "strand"}
gate("ladder stage A (strand) == p44 'OPPOSITE strand' classes (178 sites)", strand_stage == p44_opp and len(p44_opp) == 178, f"stageA={len(strand_stage)} p44={len(p44_opp)} sym.diff={len(strand_stage ^ p44_opp)}")
p44_inter = {s for s in sites if p44[s]["cls"].startswith("intergenic")}
gate("intergenic sites == p44 intergenic (75)", {r["editing_site"] for r in rows if r["host_status_v3"] == "intergenic"} == p44_inter and len(p44_inter) == 75, f"n={len(p44_inter)}")

CONTROLS = [("chr16_3678761", "TRAP1", "host == TRAP1 (DNASE1-labelled site)"), ("chr1_15490612", "CELA2B", "host == CELA2B"),
            ("chr16_30068553", "ALDOA", "host == ALDOA"), ("chr7_66740097", "!RABGEF1", "host != RABGEF1 (edited strand '-')")]
def control_results(get):   # get(site)-> (host_label_or_None) ; returns list of (name, bool)
    out = []
    for s, exp, desc in CONTROLS:
        h = get(s)
        out.append((f"{s}: {desc}", (h != exp[1:]) if exp.startswith("!") else (h == exp)))
    rt_sites = [s for s in sites if site08[s][0] in ("PPT2-EGFL8", "RP11-514P8.7")]
    out.append(("08-labelled PPT2-EGFL8 / RP11-514P8.7 sites exist (control is not vacuous)", len(rt_sites) > 0))
    out.append(("08-labelled PPT2-EGFL8 / RP11-514P8.7 sites: host not a readthrough gene", all(get(s) not in ("PPT2-EGFL8", "RP11-514P8.7") and get(s) not in {genes[i]["name"] for i in allRT_genes} for s in rt_sites)))
    all_rt_sites = [s for s in sites if any(g["name"] == site08[s][0] and g["id"] in allRT_genes for g in span_genes[s])]
    out.append(("EXTENDED: all 08-labelled all-readthrough-gene sites exist (control is not vacuous)", len(all_rt_sites) > 0))
    out.append(("EXTENDED: all 08-labelled all-readthrough-gene sites: host not a readthrough gene", all(not (get(s) and any(g["name"] == get(s) and g["id"] in allRT_genes for g in span_genes[s])) for s in all_rt_sites)))
    return out
ctrl = control_results(lambda s: R[s]["host_v3"])
for n, ok in ctrl: gate("positive control: " + n, ok, "")
ctrl_rows = [dict(control=n, result="PASS" if ok else "FAIL", detail="; ".join(f"{s}->{R[s]['host_v3']}" for s in sites if site08[s][0] in ("PPT2-EGFL8", "RP11-514P8.7")) if "PPT2" in n else "") for n, ok in ctrl]
rt_sites = [s for s in sites if site08[s][0] in ("PPT2-EGFL8", "RP11-514P8.7")]
say("readthrough-labelled 08 sites: " + "; ".join(f"{s} 08={site08[s][0]} -> v3={R[s]['host_v3']} ({R[s]['change_path']})" for s in rt_sites))
write_tsv(os.path.join(OUT, "controls.tsv"), ["control", "result", "detail"], ctrl_rows)

# ------------------------------------------------------------------ rule ablation: what does each rule change?
def host_under(opts, override=None):
    cache = {}
    def get(s):
        if s not in cache:
            A = assign(s, (override or {}).get(s, edited[s]), **opts)
            cache[s] = genes[A["host"]]["name"] if A["host"] else None
        return cache[s]
    return get
full_lab = {s: (R[s]["host_v3"] if R[s]["host_status_v3"] == "host" else None) for s in sites}
reg_site_set = {r["editing_site"] for r in reg}; sm_site_set = {r["editing_site"] for r in sm_rec}
abl_rows = []
ABL = [("strand-blind (v3 ranking, no strand filter)", host_under(dict(strand_aware=False))), ("R1 off (readthrough transcripts kept)", host_under(dict(R1=False))),
       ("R2 off (basic not preferred)", host_under(dict(R2=False))), ("R1+R2 off", host_under(dict(R1=False, R2=False))),
       ("08 rule (first spanning gene, protein_coding preferred, strand-blind)", lambda s: R[s]["host_v2"] if R[s]["host_status_v2"] == "spanning gene" else None)]
for name, get in ABL:
    diff = [s for s in sites if get(s) != full_lab[s]]
    rt_pick = [s for s in diff if get(s) and any(g["name"] == get(s) and g["id"] in allRT_genes for g in span_genes[s])]
    abl_rows.append(dict(ablation=name, n_sites_differing_from_v3=len(diff), n_registry_sites=len(set(diff) & reg_site_set), n_SM_sites=len(set(diff) & sm_site_set),
                         n_sites_where_ablated_host_is_all_readthrough_gene=len(rt_pick), example_sites=";".join(f"{s}:{full_lab[s]}->{get(s)}" for s in diff[:6])))
    say(f"ablation: {name}: differ at {len(diff)} MR-hit sites ({len(set(diff) & reg_site_set)} registry, {len(set(diff) & sm_site_set)} S/M); readthrough-gene hosts {len(rt_pick)}")
write_tsv(os.path.join(OUT, "rule_ablation.tsv"), ["ablation", "n_sites_differing_from_v3", "n_registry_sites", "n_SM_sites", "n_sites_where_ablated_host_is_all_readthrough_gene", "example_sites"], abl_rows)

# ------------------------------------------------------------------ mutation tests: each mutation must trip the control it NAMES
mut = []
def mutation(name, get, must_fail_substr, inert_ok=False):
    res = control_results(get)
    failed = [n for n, ok in res if not ok]
    hit = [n for n in failed if must_fail_substr in n]
    ok = bool(hit)
    mut.append(dict(mutation=name, names_control=must_fail_substr, controls_failed="; ".join(failed) or "none",
                    tripped_named_control="YES" if ok else ("NO (documented: rule is inert at the control sites under R3; see rule_ablation.tsv)" if inert_ok else "NO (MISS)")))
    say(("MUTATION tripped " if ok else "MUTATION inert (documented)" if inert_ok else "MUTATION MISS    ") + name + " -> failed: " + ("; ".join(failed) or "none"))
mutation("strand-blind assignment with v3 ranking (no edited-strand filter)", host_under(dict(strand_aware=False)), "chr7_66740097")
mutation("08 rule reinstated (strand-blind, first spanning gene)", lambda s: R[s]["host_v2"], "chr16_3678761")
mutation("08 rule reinstated (strand-blind, first spanning gene)", lambda s: R[s]["host_v2"], "not a readthrough gene")
mutation("edited strand flipped at chr1_15490612", host_under({}, {"chr1_15490612": "-"}), "chr1_15490612")
mutation("edited strand flipped at chr16_30068553", host_under({}, {"chr16_30068553": "-"}), "chr16_30068553")
mutation("edited strand flipped at chr7_66740097 ('+' => RABGEF1 host)", host_under({}, {"chr7_66740097": "+"}), "chr7_66740097")
mutation("edited strand flipped at chr16_3678761 (TRAP1 site)", host_under({}, {"chr16_3678761": "+"}), "chr16_3678761")
r1_inert = len([s for s in sites if site08[s][0] in ("PPT2-EGFL8", "RP11-514P8.7") and host_under(dict(R1=False))(s) != full_lab[s]]) == 0
mutation("R1 disabled (readthrough transcripts kept)", host_under(dict(R1=False)), "EXTENDED: all 08-labelled all-readthrough-gene sites: host not")
mutation("R1 disabled (readthrough transcripts kept) vs the 8-site PPT2-EGFL8/RP11-514P8.7 control", host_under(dict(R1=False)), "PPT2-EGFL8 / RP11-514P8.7 sites: host not a readthrough gene", inert_ok=r1_inert)
nm = sum(m["tripped_named_control"] == "YES" for m in mut)
say(f"mutation tests: {nm}/{len(mut)} tripped the control they name; documented-inert: {sum(m['tripped_named_control'].startswith('NO (documented') for m in mut)}")
write_tsv(os.path.join(OUT, "mutation_tests.tsv"), ["mutation", "names_control", "controls_failed", "tripped_named_control"], mut)
if any(m["tripped_named_control"] == "NO (MISS)" for m in mut): raise SystemExit("MUTATION MISS: a control is vacuous; see mutation_tests.tsv")
gates.append(dict(gate="mutation tests (every mutation trips the control it names, or is documented inert by ablation)", result="PASS", detail=f"{nm}/{len(mut)} tripped"))

# ------------------------------------------------------------------ records (all 1,763 MR-hit records) and registry
reg_by_key = {r["record_key"]: r for r in reg}
rec_rows, seen = [], set()
for h in hits:
    k = f"{h['editing_site']}|{h['tissue']}|{h['outcome']}"
    assert k not in seen, f"duplicate MR-hit record key {k}"; seen.add(k)
    r = R[h["editing_site"]]; rg = reg_by_key.get(k)
    rec_rows.append(dict(record_key=k, editing_site=h["editing_site"], tissue=h["tissue"], outcome=h["outcome"],
                         in_registry="Y" if rg else "N", tier_1e5=rg["tier_1e5"] if rg else "not coloc'd (no cached cis rows)",
                         registry_gene=rg["gene"] if rg else "NA", registry_ensg=rg["ensg"] if rg and rg["ensg"] else "NA",
                         host_v2=r["host_v2"], gene_label_v3=r["gene_label_v3"], host_v3=r["host_v3"], host_v3_gene_id_versionless=r["host_v3_gene_id_versionless"],
                         host_status_v3=r["host_status_v3"], changed=r["changed"], change_reason=r["change_reason"], host_support=r["host_support"], site_location=r["site_location"]))
assert len(rec_rows) == 1763 and set(reg_by_key) <= seen and sum(x["in_registry"] == "Y" for x in rec_rows) == 883
gate("registry records are a one-to-one subset of the 1,763 MR-hit record keys", True, "883/1763")
write_tsv(os.path.join(OUT, "record_host_v3.tsv"), list(rec_rows[0]), rec_rows)

# ------------------------------------------------------------------ S/M gene-level mapping (61 genes)
smset = defaultdict(list)
for r in sm_rec: smset[r["gene"]].append(r)
def v3_target(site):
    r = R[site]
    if r["host_status_v3"] == "host": return ("G", r["host_v3_gene_id_versionless"], r["host_v3"])
    if r["host_status_v3"] == "intergenic": return ("I", "NA", r["nearest_gene"])
    return ("N", "NA", "none")
gmap, v3_sources = [], defaultdict(set)
for g, recs in sorted(smset.items()):
    tg = Counter(v3_target(r["editing_site"]) for r in recs)
    hostT = {t[1]: t[2] for t in tg if t[0] == "G"}
    for t in tg:
        if t[0] == "G": v3_sources[t[1]].add(g)
    kinds = {t[0] for t in tg}
    nonhost_labels = {t[2] for t in tg if t[0] in ("I", "N")}
    if set(tg) and all(t[0] == "G" and t[2] == g for t in tg): cat = "unchanged"
    elif kinds <= {"I", "N"} and "I" in kinds and kinds == {"I"} and nonhost_labels == {g}: cat = "lost: all S/M records intergenic (08 label was the nearest gene)"
    elif kinds <= {"I", "N"}: cat = "lost: no edited-strand host for any S/M record"
    elif set(hostT.values()) == {g} and kinds <= {"G", "I"} and nonhost_labels <= {g}: cat = "retained (host for some records; the rest intergenic with the same nearest gene)"
    elif len(hostT) == 1 and kinds == {"G"}: cat = "relabelled"
    else: cat = "split (>=2 distinct v3 targets; includes partial loss)"
    gmap.append(dict(gene_v2=g, n_SM_records=len(recs), outcomes=";".join(sorted({r["outcome"] for r in recs})), n_SM_sites=len({r["editing_site"] for r in recs}),
                     v3_targets=";".join(f"{t[2]}[{ {'G':'host','I':'nearest (intergenic)','N':'none'}[t[0]] }]x{n}" for t, n in sorted(tg.items(), key=lambda kv: (-kv[1], kv[0]))),
                     category=cat, registry_ensg=recs[0]["ensg"]))
for m in gmap:
    # merged: any v3 host gene this gene feeds is also fed by another v2 gene
    feeds = {gid for gid, srcs in v3_sources.items() if m["gene_v2"] in srcs}
    m["shares_v3_host_with_other_v2_gene"] = "Y" if any(len(v3_sources[gid]) > 1 for gid in feeds) else "N"
    m["merged_with"] = ";".join(sorted({x for gid in feeds for x in v3_sources[gid] if x != m["gene_v2"]})) or "NA"
write_tsv(os.path.join(OUT, "sm_gene_map.tsv"), list(gmap[0]), gmap)
cat_ct = Counter(m["category"] for m in gmap)
v3_host_ids = {t[1]: t[2] for r in sm_rec for t in [v3_target(r["editing_site"])] if t[0] == "G"}
v3_with_nearest = set(v3_host_ids.values()) | {t[2] for r in sm_rec for t in [v3_target(r["editing_site"])] if t[0] == "I"}
pairs_v2 = {(r["gene"], r["outcome"]) for r in sm_rec}
pairs_v3 = {(v3_target(r["editing_site"])[2] if v3_target(r["editing_site"])[0] == "G" else "<no host>", r["outcome"]) for r in sm_rec}
gate("S/M gene-outcome pairs == 70 (registry axes), genes == 61", len(pairs_v2) == 70 and len(smset) == 61, f"pairs={len(pairs_v2)}")
pair_rows = []
for r in sm_rec:
    t = v3_target(r["editing_site"]); pair_rows.append(dict(record_key=r["record_key"], gene_v2=r["gene"], outcome=r["outcome"], tier_1e5=r["tier_1e5"], editing_site=r["editing_site"], target_class={"G": "host", "I": "nearest (intergenic)", "N": "none"}[t[0]], gene_v3=t[2], gene_v3_id=t[1], changed=R[r["editing_site"]]["changed"], change_reason=R[r["editing_site"]]["change_reason"]))
write_tsv(os.path.join(OUT, "sm_gene_outcome_pairs_v3.tsv"), list(pair_rows[0]), pair_rows)
write_tsv(os.path.join(OUT, "gates.tsv"), ["gate", "result", "detail"], gates)

# ------------------------------------------------------------------ claims (part 1) -- every number is computed from the rows written above
claims = []
def claim(cid, text, val, src, col): claims.append(dict(claim_id=cid, claim=text, value=val, source_file=src, source_row_or_column=col))
SITE_F = "results/phase2/p45_host_v3/site_host_v3.tsv"; REC_F = "results/phase2/p45_host_v3/record_host_v3.tsv"; GM_F = "results/phase2/p45_host_v3/sm_gene_map.tsv"; PR_F = "results/phase2/p45_host_v3/sm_gene_outcome_pairs_v3.tsv"
reasons = Counter(r["change_reason"] for r in rows)
def level(name, items, key_site):
    n = len(items); ch = sum(1 for x in items if R[key_site(x)]["changed"] == "Y")
    st = sum(1 for x in items if R[key_site(x)]["changed_status"] == "Y")
    return n, ch, st
claim("S1A.01", "MR-hit editing sites annotated", len(rows), SITE_F, "rows")
claim("S1A.02", "MR-hit sites with changed gene label (v2 vs v3)", sum(r["changed"] == "Y" for r in rows), SITE_F, "changed==Y")
for k, v in sorted(reasons.items()): claim("S1A.03." + re.sub(r"\W+", "_", k), f"MR-hit sites with change_reason == {k}", v, SITE_F, "change_reason")
claim("S1A.04", "MR-hit sites by host_status_v3", json.dumps(dict(Counter(r["host_status_v3"] for r in rows)), sort_keys=True), SITE_F, "host_status_v3")
claim("S1A.05", "MR-hit sites by host_support", json.dumps(dict(Counter(r["host_support"] for r in rows)), sort_keys=True), SITE_F, "host_support")
claim("S1A.06", "MR-hit sites whose host stays but gene_id differs (duplicate-symbol locus)", sum(r["changed_id_only"] == "Y" for r in rows), SITE_F, "changed_id_only")
claim("S1A.07", "MR-hit sites where host status moves from 'spanning gene' to not-a-host (none or intergenic) or vice versa", sum(r["changed_status"] == "Y" for r in rows), SITE_F, "changed_status")
claim("S1A.08", "MR-hit sites where the per-gene-basic alternative reading of R2 gives a different host (sensitivity only)", sum(r["host_v3_alt_pergene_basic_differs"] == "Y" for r in rows), SITE_F, "host_v3_alt_pergene_basic_differs")
reg_sites = sorted({r["editing_site"] for r in reg}); sm_sites = sorted({r["editing_site"] for r in sm_rec})
for lvl, items, ks, cid in [("MR-hit records (1,763)", [h for h in hits], lambda h: h["editing_site"], "S1A.10"), ("registry sites", reg_sites, lambda x: x, "S1A.11"),
                           ("registry records (883)", reg, lambda r: r["editing_site"], "S1A.12"), ("Strong/Moderate sites", sm_sites, lambda x: x, "S1A.13"),
                           ("Strong/Moderate records (218)", sm_rec, lambda r: r["editing_site"], "S1A.14")]:
    n, ch, st = level(lvl, items, ks)
    claim(cid + "a", f"{lvl}: n", n, SITE_F + " + " + REC_F, "join on editing_site")
    claim(cid + "b", f"{lvl}: gene label changed (v2 -> v3)", ch, SITE_F + " + " + REC_F, "changed==Y")
    claim(cid + "c", f"{lvl}: host status changed (spanning gene <-> none/intergenic)", st, SITE_F + " + " + REC_F, "changed_status==Y")
    rs = Counter(R[ks(x)]["change_reason"] for x in items if R[ks(x)]["changed"] == "Y")
    claim(cid + "d", f"{lvl}: change_reason among changed", json.dumps(dict(rs), sort_keys=True), SITE_F + " + " + REC_F, "change_reason")
claim("S1A.20", "S/M v2 genes (registry, tier_1e5 in Strong/Moderate)", len(smset), GM_F, "gene_v2")
for k, v in sorted(cat_ct.items()): claim("S1A.21." + re.sub(r"\W+", "_", k)[:30], f"S/M v2 genes in category: {k}", v, GM_F, "category")
claim("S1A.22", "S/M v2 genes whose records feed a v3 host gene that is also fed by another v2 gene (merged)", sum(m["shares_v3_host_with_other_v2_gene"] == "Y" for m in gmap), GM_F, "shares_v3_host_with_other_v2_gene")
merged_v3 = [gid for gid, srcs in v3_sources.items() if len(srcs) > 1]
claim("S1A.23", "v3 host genes fed by >=2 v2 S/M genes (merge targets)", len(merged_v3), GM_F, "merged_with")
claim("S1A.24", "NEW S/M gene count (distinct v3 host genes by versionless gene_id; strict: intergenic/none excluded)", len(v3_host_ids), PR_F, "gene_v3_id where target_class==host")
claim("S1A.25", "S/M gene count if intergenic sites keep their nearest-gene symbol as a label (08 behaviour, flagged)", len(v3_with_nearest), PR_F, "gene_v3 where target_class in (host, nearest)")
claim("S1A.26", "v3 S/M host genes not among the 61 v2 symbols (new genes)", len({v for v in v3_host_ids.values()} - set(smset)), PR_F, "gene_v3")
claim("S1A.27", "S/M gene-outcome pairs v2 / v3 (v3 strict, 'no host' pairs counted as one '<no host>' gene per outcome)", f"{len(pairs_v2)} / {len(pairs_v3)}", PR_F, "gene_v3,outcome")
claim("S1A.28", "S/M records with no v3 host (none or intergenic)", sum(1 for r in sm_rec if v3_target(r["editing_site"])[0] != "G"), PR_F, "target_class!=host")
claim("S1A.29", "positive controls passed", f"{sum(ok for _, ok in ctrl)}/{len(ctrl)}", "results/phase2/p45_host_v3/controls.tsv", "result")
claim("S1A.30", "mutation tests that trip the control they name (rest documented inert)", f"{sum(m['tripped_named_control'] == 'YES' for m in mut)}/{len(mut)}", "results/phase2/p45_host_v3/mutation_tests.tsv", "tripped_named_control")
for i, a_ in enumerate(abl_rows):
    claim(f"S1A.5{i}", f"rule ablation: {a_['ablation']}: MR-hit sites / registry sites / S/M sites whose host differs from v3", f"{a_['n_sites_differing_from_v3']} / {a_['n_registry_sites']} / {a_['n_SM_sites']}", "results/phase2/p45_host_v3/rule_ablation.tsv", "n_sites_differing_from_v3, n_registry_sites, n_SM_sites")
# distributions
def dist(vals):
    v = sorted(vals); return f"n={len(v)}, min={v[0]}, median={statistics.median(v)}, max={v[-1]}" if v else "n=0"
inter = [r for r in rows if r["host_status_v3"] == "intergenic"]
claim("S1A.31", "intergenic sites: true nearest-gene distance in bp (v3)", dist([int(r["nearest_gene_dist"]) for r in inter]), SITE_F, "nearest_gene_dist")
claim("S1A.32", "intergenic sites: 08 reported distance in bp (neighbour-bug version)", dist([int(r["host_v2_dist"]) for r in inter]), SITE_F, "host_v2_dist")
claim("S1A.33", "intergenic sites whose nearest-gene symbol differs between 08 (bug) and v3 (true)", sum(r["changed"] == "Y" for r in inter), SITE_F, "changed==Y & host_status_v3==intergenic")
claim("S1A.34", "host sites: n_tied (genes in best type class)", dist([int(r["n_tied"]) for r in rows if r["host_status_v3"] == "host"]), SITE_F, "n_tied")
claim("S1A.35", "host sites with n_tied>1: tie_resolved_by", json.dumps(dict(Counter(r["tie_resolved_by"] for r in rows if r["host_status_v3"] == "host" and int(r["n_tied"]) > 1)), sort_keys=True), SITE_F, "tie_resolved_by")
claim("S1A.36", "host sites: number of candidate transcripts used", dist([int(r["n_candidate_tx_used"]) for r in rows if r["host_status_v3"] == "host"]), SITE_F, "n_candidate_tx_used")
claim("S1A.37", "host sites by site_location", json.dumps(dict(Counter(r["site_location"] for r in rows if r["host_status_v3"] == "host")), sort_keys=True), SITE_F, "site_location")
claim("S1A.38", "host sites by site_location_detail", json.dumps(dict(Counter(r["site_location_detail"] for r in rows if r["host_status_v3"] == "host")), sort_keys=True), SITE_F, "site_location_detail")
claim("S1A.39", "sites with >=1 opposite-strand gene having a spanning basic transcript (antisense-configuration candidates)", sum(int(r["n_opposite_basic_genes"]) > 0 for r in rows), SITE_F, "n_opposite_basic_genes")
claim("S1A.40", "S/M sites with >=1 opposite-strand basic gene", sum(int(R[s]["n_opposite_basic_genes"]) > 0 for s in sm_sites), SITE_F, "n_opposite_basic_genes (S/M sites)")
claim("S1A.41", "08-labelled readthrough-gene sites (PPT2-EGFL8 / RP11-514P8.7) and their v3 hosts", "; ".join(f"{s}:{site08[s][0]}->{R[s]['host_v3']}" for s in rt_sites), SITE_F, "host_v3")
claim("S1A.42", "08-labelled hosts that are all-transcripts-readthrough genes (MR-hit sites; registry sites)",
      f"{sum(1 for s in sites if any(g['name'] == site08[s][0] and g['id'] in allRT_genes for g in span_genes[s]))}; {sum(1 for s in reg_sites if any(g['name'] == site08[s][0] and g['id'] in allRT_genes for g in span_genes[s]))}", SITE_F, "host_v2 vs readthrough gene set")
claim("S1A.43", "host sites whose host_support is 'non-basic only' (host rests on non-basic transcripts)", sum(r["host_support"] == "non-basic only" for r in rows), SITE_F, "host_support")
claim("S1A.44", "S/M records whose host_support is 'non-basic only'", sum(R[r["editing_site"]]["host_support"] == "non-basic only" for r in sm_rec), SITE_F + " + " + REC_F, "host_support")
claim("S1A.45", "gene-span gap sites (gene record on edited strand but no transcript spans the site)", sum("gap" in r["host_support"] for r in rows), SITE_F, "host_support")
claim("S1A.46", "mixed readthrough genes (some, not all, transcripts tagged) in GENCODE v26 / all-readthrough genes", f"{len(mixedRT_genes)} / {len(allRT_genes)}", "data/phase2_downloads/p23_kidney_gencode_v26/gencode.v26.annotation.gtf.gz", "tag readthrough_transcript")
write_tsv(os.path.join(OUT, "claims_part1.tsv"), ["claim_id", "claim", "value", "source_file", "source_row_or_column"], claims)
say(f"wrote {len(claims)} claims; outputs in {OUT}")
for c in claims: say(f"  {c['claim_id']}: {c['claim']} = {c['value']}")
