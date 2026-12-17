#!/usr/bin/env python
"""Author: Bertrand Chin-Ming Tan
86_t12_strand_host.py -- T12 strand step, part 2 (results/phase4/t12/PLAN_COMMON.md C2): host v3 for the 16,590 sites of
results/phase2/p48_rederive/site_host_v3_allsites.tsv PLUS every other significant editing site of the 49 GTEx tissues.
The rule code below is scripts/48_rederive_03_host_v3_allsites.py unchanged (rules R1-R6); only the site list, the output path
and the gates differ. GATE G5 (the plan's gate): the output must equal the existing table EXACTLY at all 16,590 sites on every
column. Nothing under results/phase2/ or data/ is written.
Edited strand: existing sites from results/phase2/p48_rederive/site_edited_strand_allsites.tsv; new sites from
results/phase4/t12/strand_step/site_edited_strand_new.tsv (scripts/86_t12_refbase.py).
Output: results/phase4/t12/strand_step/site_host_v3_t12.tsv ; log results/phase4/t12/strand_step/86_strand_host.log
Run: python -X utf8 -I -u scripts/86_t12_strand_host.py
"""
import os, sys, re, gzip, csv, time, bisect
from collections import defaultdict, Counter
sys.stdout.reconfigure(encoding="utf-8")
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
P48 = os.path.join(ROOT, "results", "phase2", "p48_rederive")
GTF_T = os.path.join(ROOT, "data", "phase2_downloads", "p23_kidney_gencode_v26", "gencode.v26.annotation.gtf.gz")
T12 = os.path.join(ROOT, "results", "phase4", "t12", "strand_step")
LOG = open(os.path.join(T12, "86_strand_host.log"), "a", encoding="utf-8")
def say(*a):
    m = f"[{time.strftime('%H:%M:%S')}] " + " ".join(str(x) for x in a); print(m, flush=True); LOG.write(m + "\n"); LOG.flush()

LNC = {"lincRNA", "antisense", "sense_intronic", "sense_overlapping", "processed_transcript",
       "3prime_overlapping_ncRNA", "bidirectional_promoter_lncRNA", "macro_lncRNA", "non_coding"}
def type_class(t): return 0 if t == "protein_coding" else 1 if t in LNC else 2
def nov(gid): return re.sub(r"\.\d+(?=$|_)", "", gid)
RE_ATTR = re.compile(r'(\w+) "([^"]*)"'); RE_TID = re.compile(r'transcript_id "([^"]+)"')
RT = "readthrough_transcript"
import importlib.util as _ilu
_sp = _ilu.spec_from_file_location("hostlabel_s2", os.path.join(ROOT, "scripts", "48_rederive_hostlabel.py"))
HL = _ilu.module_from_spec(_sp); _sp.loader.exec_module(HL)

st_rows = list(csv.DictReader(open(os.path.join(P48, "site_edited_strand_allsites.tsv"), encoding="utf-8"), delimiter="\t"))
edited = {r["editing_site"]: r["edited_strand"] for r in st_rows}
sites = [r["editing_site"] for r in st_rows]
assert len(sites) == len(edited) == 16590, len(sites)
OLD_SITES = list(sites)
_new = list(csv.DictReader(open(os.path.join(T12, "site_edited_strand_new.tsv"), encoding="utf-8"), delimiter="	"))
assert not (set(r["editing_site"] for r in _new) & set(edited)), "new sites overlap the existing table"
for r in _new: edited[r["editing_site"]] = r["edited_strand"]; sites.append(r["editing_site"])
assert len(sites) == len(edited) == len(set(sites))
say(f"existing sites 16590 + new sites {len(_new)} = {len(sites)}")
sites_by_chrom = defaultdict(list)
for s in sites:
    c, p = s.split("_"); sites_by_chrom[c].append(int(p))
for c in sites_by_chrom: sites_by_chrom[c].sort()
say(f"sites={len(sites)} edited strand: {dict(Counter(edited.values()))}")

say("parsing transcript-level GENCODE v26 GTF ...")
genes, tx = {}, {}
tx_by_chrom, genes_by_chrom = defaultdict(list), defaultdict(list)
cds_bounds = {}; feat_at = defaultdict(set)
with gzip.open(GTF_T, "rt", encoding="utf-8") as fh:
    for ln in fh:
        if ln.startswith("#"): continue
        f = ln.rstrip("\n").split("\t"); ft = f[2]
        if ft == "gene":
            d, tags = {}, []
            for k, v in RE_ATTR.findall(f[8]):
                if k == "tag": tags.append(v)
                else: d[k] = v
            g = dict(id=d["gene_id"], chrom=f[0], s=int(f[3]), e=int(f[4]), strand=f[6], name=d["gene_name"], type=d["gene_type"])
            assert g["id"] not in genes; genes[g["id"]] = g; genes_by_chrom[f[0]].append(g)
        elif ft == "transcript":
            d, tags = {}, []
            for k, v in RE_ATTR.findall(f[8]):
                if k == "tag": tags.append(v)
                else: d[k] = v
            t = dict(id=d["transcript_id"], gene_id=d["gene_id"], chrom=f[0], s=int(f[3]), e=int(f[4]), strand=f[6], tags=frozenset(tags))
            assert t["id"] not in tx; tx[t["id"]] = t; tx_by_chrom[f[0]].append(t)
        elif ft in ("exon", "CDS", "UTR", "start_codon", "stop_codon"):
            s, e = int(f[3]), int(f[4]); tid = RE_TID.search(f[8]).group(1)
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
assert len(genes) == 58219 and len(tx) == 199324, (len(genes), len(tx))   # same counts 45 asserts
# symbols carried by >=2 gene records (chrY PAR copies share the chrX record's id and are not separate genes) -> labels get the id (A1)
_nm = Counter(g["name"] for g in genes.values() if "_PAR_Y" not in g["id"])
DUPNAMES = frozenset(n for n, c in _nm.items() if c >= 2)
say(f"  gene symbols carried by >=2 gene records (excluding chrY PAR copies): {len(DUPNAMES)}")
say(f"  genes={len(genes):,} transcripts={len(tx):,}")

# binned interval index (100 kb bins; GTF order kept inside each bin) -> spanning sets identical to a linear scan
BIN = 100000
def build_index(items_by_chrom):
    idx = defaultdict(lambda: defaultdict(list))
    for c, L in items_by_chrom.items():
        for i, it in enumerate(L):
            for b in range(it["s"] // BIN, it["e"] // BIN + 1): idx[c][b].append((i, it))
    return idx
TXI, GI = build_index(tx_by_chrom), build_index(genes_by_chrom)
def spanning(idx, c, p):
    return [it for i, it in sorted(idx[c].get(p // BIN, []), key=lambda x: x[0]) if it["s"] <= p <= it["e"]]

def rank_key(gid, cand_by_gene):
    g = genes[gid]; nb = sum(1 for t in cand_by_gene[gid] if "basic" in t["tags"])
    return (-nb, g["e"] - g["s"] + 1, nov(gid), gid)

def assign(T, strand):                      # == 45 assign(strand_aware=True, R1=True, R2=True)
    cands = [t for t in T if t["strand"] == strand]
    cands = [t for t in cands if RT not in t["tags"]]
    basic = [t for t in cands if "basic" in t["tags"]]
    if basic: cands, support = basic, "basic"
    elif cands: support = "non-basic only"
    else: support = "none"
    by_gene = defaultdict(list)
    for t in cands: by_gene[t["gene_id"]].append(t)
    if not by_gene: return None, [], support, by_gene, "NA"
    cls = {gid: type_class(genes[gid]["type"]) for gid in by_gene}; top = min(cls.values())
    tied = sorted([gid for gid in by_gene if cls[gid] == top], key=lambda gid: rank_key(gid, by_gene))
    if len(tied) == 1: rb = "none"
    else:
        k0, k1 = rank_key(tied[0], by_gene), rank_key(tied[1], by_gene)
        rb = "n_basic_tx" if k0[0] != k1[0] else "gene_span" if k0[1] != k1[1] else "gene_id"
    return tied[0], tied, support, by_gene, rb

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
    ts = sorted(by_gene[host], key=lambda t: t["id"]); per = [(t["id"], classify_in_tx(t, pos)) for t in ts]
    kinds = {k for _, k in per}
    if "CDS" in kinds: det = "CDS"
    elif kinds & {"5'UTR", "3'UTR"}: det = "UTR (" + "/".join(x for x in ("5'", "3'") if x + "UTR" in kinds) + ")"
    elif any(k.startswith("UTR (unresolved") for k in kinds): det = "UTR (unresolved)"
    elif "exon (non-coding transcript)" in kinds: det = "exon (non-coding transcript)"
    elif any(k.startswith("exon (coding") for k in kinds): det = "exon (coding transcript; no CDS/UTR feature)"
    else: det = "intronic"
    return ("intronic" if det == "intronic" else "exonic"), det

rows = []
t0 = time.time()
for k, s in enumerate(sites):
    c, p = s.split("_"); p = int(p); st = edited[s]
    T = spanning(TXI, c, p); sg = spanning(GI, c, p)
    r = dict(editing_site=s, edited_strand=st)
    opp_g = [g for g in sg if g["strand"] != st] if st in "+-" else []
    opp_str, opp_ids, n_opp_basic = [], [], 0
    for g in sorted(opp_g, key=lambda g: (type_class(g["type"]), g["s"], g["id"])):
        ts = [t for t in T if t["gene_id"] == g["id"]]
        b = any("basic" in t["tags"] for t in ts); rt = bool(ts) and all(RT in t["tags"] for t in ts)
        n_opp_basic += b
        opp_str.append(f"{g['name']}({g['type']};basic={'Y' if b else 'N'};RT={'Y' if rt else 'N'};n_span_tx={len(ts)})"); opp_ids.append(nov(g["id"]))
    r.update(opposite_strand_genes=";".join(opp_str) or "NA", opposite_strand_gene_ids=";".join(opp_ids) or "NA", n_opposite_basic_genes=n_opp_basic,
             nearest_gene="NA", nearest_gene_id="NA", nearest_gene_strand="NA", nearest_gene_dist="NA")
    if st not in ("+", "-"):
        r.update(host_v3="not assessed (non-A/T reference base)", host_v3_gene_id="NA", host_v3_gene_id_versionless="NA", host_v3_type="NA",
                 host_support="not assessed", n_tied=0, tied_genes="NA", site_location="not assessed", site_location_detail="not assessed",
                 transcripts_used="NA", host_status_v3="not assessed (non-A/T)", gene_label_v3="not assessed")
    elif not sg:
        cand = []
        for g in genes_by_chrom[c]:
            d = 0 if g["s"] <= p <= g["e"] else min(abs(p - g["s"]), abs(p - g["e"])); cand.append((d, g["id"]))
        dmin = min(d for d, _ in cand); near = sorted(i for d, i in cand if d == dmin); ng = genes[near[0]]
        r.update(host_v3="intergenic (nearest gene)", host_v3_gene_id="NA", host_v3_gene_id_versionless="NA", host_v3_type="NA",
                 host_support="intergenic (no gene record on either strand)", n_tied=0, tied_genes="NA",
                 site_location="intergenic", site_location_detail="intergenic", transcripts_used="NA",
                 host_status_v3="intergenic", gene_label_v3=ng["name"],
                 nearest_gene=ng["name"], nearest_gene_id=nov(ng["id"]), nearest_gene_strand=ng["strand"], nearest_gene_dist=dmin)
    else:
        host, tied, support, by_gene, rb = assign(T, st)
        if host is None:
            same_g = [g for g in sg if g["strand"] == st]
            why = ("only readthrough transcripts on edited strand" if any(t["strand"] == st for t in T) else
                   "gene record spans site on edited strand but no transcript does (gap)" if same_g else "no edited-strand gene record spans the site")
            r.update(host_v3="none (unannotated on edited strand)", host_v3_gene_id="NA", host_v3_gene_id_versionless="NA", host_v3_type="NA",
                     host_support="none (" + why + ")", n_tied=0, tied_genes="NA",
                     site_location="not assessed (no edited-strand candidate)", site_location_detail="not assessed (no edited-strand candidate)",
                     transcripts_used="NA", host_status_v3="none on edited strand", gene_label_v3="none")
        else:
            g = genes[host]; loc, det = location(host, by_gene, p)
            r.update(host_v3=g["name"], host_v3_gene_id=g["id"], host_v3_gene_id_versionless=nov(g["id"]), host_v3_type=g["type"],
                     host_support=support, n_tied=len(tied), tied_genes=";".join(f"{genes[i]['name']}:{nov(i)}" for i in tied),
                     site_location=loc, site_location_detail=det, transcripts_used=";".join(sorted(t["id"] for t in by_gene[host])),
                     host_status_v3="host", gene_label_v3=g["name"])
    # every gene record spanning the site (either strand, readthrough included), sorted by versionless id (amendment A1)
    _sg = sorted(sg, key=lambda g: nov(g["id"]))
    r["span_gene_ids"] = "+".join(nov(g["id"]) for g in _sg) or "NA"; r["span_gene_names"] = "+".join(g["name"] for g in _sg) or "NA"
    # ---- S2 label (J2) and aggregation unit (J3): the single shared implementation (scripts/48_rederive_hostlabel.py)
    if r["host_status_v3"] == "not assessed (non-A/T)":
        r["gene_label_S2"], r["gene_unit"] = "not assessed (non-A/T reference base)", "notassessed:" + s
    else:
        r["gene_label_S2"], r["gene_unit"], _ = HL.label_and_unit({k: str(v) for k, v in r.items()}, DUPNAMES)
    rows.append(r)
    if (k + 1) % 2000 == 0: say(f"  annotated {k + 1}/{len(sites)} ({time.time() - t0:.0f}s)")
say(f"annotated {len(rows)} sites; host_status: {dict(Counter(r['host_status_v3'] for r in rows))}")

# ------------------------------------------------------------------ GATE G1: exact reproduction of p45 at the 1,607 MR-hit sites
p45 = {r["editing_site"]: r for r in csv.DictReader(open(os.path.join(ROOT, "results", "phase2", "p45_host_v3", "site_host_v3.tsv"), encoding="utf-8"), delimiter="\t")}
R = {r["editing_site"]: r for r in rows}
assert len(p45) == 1607 and set(p45) <= set(R)
COLS = ["edited_strand", "host_v3", "host_v3_gene_id", "host_v3_gene_id_versionless", "host_v3_type", "host_support", "n_tied", "tied_genes",
        "site_location", "site_location_detail", "transcripts_used", "opposite_strand_genes", "opposite_strand_gene_ids", "n_opposite_basic_genes",
        "nearest_gene", "nearest_gene_id", "nearest_gene_strand", "nearest_gene_dist", "gene_label_v3", "host_status_v3"]
bad = [(s, c, p45[s][c], str(R[s][c])) for s in p45 for c in COLS if str(R[s][c]) != p45[s][c]]
say(f"GATE G1 (reproduce p45 at {len(p45)} MR-hit sites x {len(COLS)} columns): {'PASS' if not bad else 'FAIL'} mismatches={len(bad)}")
if bad:
    for b in bad[:20]: say("   ", b)
    raise SystemExit("G1 failed: the port is not an exact copy of 45's rules")
# GATE G2: every host is a gene record on the edited strand spanning the site; every intergenic site has no spanning gene record
for r in rows:
    c, p = r["editing_site"].split("_"); p = int(p)
    if r["host_status_v3"] == "host":
        g = genes[r["host_v3_gene_id"]]; assert g["strand"] == r["edited_strand"] and g["s"] <= p <= g["e"], r["editing_site"]
    if r["host_status_v3"] == "intergenic": assert not spanning(GI, c, p), r["editing_site"]
# GATE G3: the binned index equals a linear scan on a deterministic sample of 400 sites
import random
rnd = random.Random(48)
for s in rnd.sample(sites, 400):
    c, p = s.split("_"); p = int(p)
    assert [t["id"] for t in spanning(TXI, c, p)] == [t["id"] for t in tx_by_chrom[c] if t["s"] <= p <= t["e"]], s
    assert [g["id"] for g in spanning(GI, c, p)] == [g["id"] for g in genes_by_chrom[c] if g["s"] <= p <= g["e"]], s
say("GATE G2 (host on edited strand spanning site; intergenic has no spanning record): PASS; GATE G3 (index == linear scan, 400 sites): PASS")

FIELDS = ["editing_site", "edited_strand", "host_status_v3", "host_v3", "host_v3_gene_id", "host_v3_gene_id_versionless", "host_v3_type",
          "host_support", "n_tied", "tied_genes", "site_location", "site_location_detail", "transcripts_used", "opposite_strand_genes",
          "opposite_strand_gene_ids", "n_opposite_basic_genes", "nearest_gene", "nearest_gene_id", "nearest_gene_strand", "nearest_gene_dist",
          "gene_label_v3", "gene_label_S2", "gene_unit", "span_gene_ids", "span_gene_names", "in_p45"]
for r in rows: r["in_p45"] = "Y" if r["editing_site"] in p45 else "N"
# ------------------------------------------------------------------ GATE G5 (T12 plan): exact reproduction of the existing table
old = {r["editing_site"]: r for r in csv.DictReader(open(os.path.join(P48, "site_host_v3_allsites.tsv"), encoding="utf-8"), delimiter="	")}
assert len(old) == 16590 and set(old) == set(OLD_SITES)
bad5 = [(s_, c_, old[s_][c_], str(R[s_][c_])) for s_ in old for c_ in FIELDS if str(R[s_][c_]) != old[s_][c_]]
say(f"GATE G5 (reproduce the existing table at {len(old)} sites x {len(FIELDS)} columns): {'PASS' if not bad5 else 'FAIL'} mismatches={len(bad5)}")
if bad5:
    for b in bad5[:20]: say("   ", b)
    raise SystemExit("G5 failed: stop and report (T12 order item 5)")
for r in rows: r["in_existing_table"] = "Y" if r["editing_site"] in old else "N"
FIELDS = FIELDS + ["in_existing_table"]
with open(os.path.join(T12, "site_host_v3_t12.tsv"), "w", encoding="utf-8", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=FIELDS, delimiter="\t", lineterminator="\n", extrasaction="raise"); w.writeheader(); w.writerows(rows)
u = Counter(r["gene_unit"] for r in rows)
say(f"units: {len(u)} (host genes {sum(1 for x in u if x.startswith('ENSG'))}, intergenic {sum(1 for x in u if x.startswith('intergenic:'))}, "
    f"unannotated {sum(1 for x in u if x.startswith('unannotated:'))}, not assessed {sum(1 for x in u if x.startswith('notassessed:'))})")
lab = Counter(r["gene_label_S2"] for r in rows if True)
by_lab, by_unit = defaultdict(set), defaultdict(set)
for r in rows: by_lab[r["gene_label_S2"]].add(r["gene_unit"]); by_unit[r["gene_unit"]].add(r["gene_label_S2"])
clash = {l: u for l, u in by_lab.items() if len(u) > 1}; clash2 = {u: l for u, l in by_unit.items() if len(l) > 1}
say(f"GATE G4 (one unit per label AND one label per unit): {'PASS' if not (clash or clash2) else 'FAIL'} "
    f"labels with >1 unit={len(clash)} units with >1 label={len(clash2)}")
if clash or clash2: say(f"  (informational for T12: label columns are not used; examples {list(clash.items())[:3]} {list(clash2.items())[:3]})")
say(f"new sites host_status: {dict(Counter(r['host_status_v3'] for r in rows if r['in_existing_table'] == 'N'))}")
say("WROTE results/phase4/t12/strand_step/site_host_v3_t12.tsv")
