#!/usr/bin/env python
"""
45_host_v3_02_ensembl_sensitivity.py -- compare host_v3 (GENCODE v26 = Ensembl 88) with CURRENT Ensembl for the sites
of Strong/Moderate registry records, and audit registry ENSG values for non-canonical duplicates.

Pre-specified (fixed before the first fetch):
  * Per S/M site: Ensembl REST  GET /overlap/region/human/<chr>:<pos>-<pos>?feature=gene;feature=transcript  (GRCh38,
    release recorded in the manifest, response cached per site with bytes/Content-Length/sha256; resumable).
  * R1-R3 re-applied on Ensembl objects: R1 = transcripts on the edited strand overlapping the site, excluding transcripts
    whose tag starts with 'readthrough' (REST truncates the attribute code to 'readthrough_tra'); R2 = prefer
    tag 'gencode_basic' (global, as in v3); R3 = gene biotype protein_coding > lncRNA classes (lncRNA + legacy names) > other,
    ties -> more candidate basic transcripts, shorter gene span, gene id order. No gene overlapping on either strand =>
    'intergenic'; genes only on the opposite strand / only readthrough => 'none (unannotated on edited strand)'.
  * Canonical / MANE: (a) column host_ensembl_has_mane_or_canonical = whether the chosen host gene has an overlapping
    transcript tagged MANE_Select / MANE_Plus_Clinical / Ensembl_canonical; (b) secondary host
    host_ensembl_canonical_rule = R1-R3 restricted to MANE/canonical transcripts when any exist among the R1 candidates.
    The primary comparison (agree_flag) uses the R1-R3 host, NOT the canonical-rule host.
  * agree_flag = Y iff both are hosts with the same versionless ENSG, or both are 'none', or both 'intergenic'.
    agree_symbol_flag compares symbols; the classes separate ENSG-stable renames from real disagreements.
  * Registry ENSG audit: for each of the 61 S/M registry genes, all GENCODE v26 gene records sharing the gene_name, and Ensembl
    lookup/id for every such id and for the registry ENSG. 'non-canonical duplicate' iff >=2 v26 records share the symbol AND the
    registry ENSG lacks an HGNC-sourced display name in current Ensembl while another same-symbol id has one.
Python reads the cached downloads with  python -I.   Outputs: results/phase2/p45_host_v3/ensembl_sensitivity_SM_sites.tsv,
registry_ensg_audit.tsv, ensembl_gene_dup_census.tsv, ENSEMBL_RELEASE.json, claims_part2.tsv
"""
import os, sys, re, gzip, csv, json, time, hashlib, urllib.request, urllib.error, statistics
from collections import defaultdict, Counter
sys.stdout.reconfigure(encoding="utf-8")

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
OUT = os.path.join(ROOT, "results", "phase2", "p45_host_v3")
CACHE = os.path.join(ROOT, "data", "phase2_downloads", "p45_ensembl_overlap"); os.makedirs(CACHE, exist_ok=True)
MAN = os.path.join(CACHE, "MANIFEST.jsonl")
LOG = open(os.path.join(ROOT, "logs", "phase2b_S1A_ensembl.log"), "a", encoding="utf-8")
def say(*a):
    m = f"[{time.strftime('%H:%M:%S')}] " + " ".join(str(x) for x in a)
    print(m, flush=True); LOG.write(m + "\n"); LOG.flush()
def nov(gid): return re.sub(r"\.\d+(?=$|_)", "", gid)
LNC = {"lncRNA", "lincRNA", "antisense", "sense_intronic", "sense_overlapping", "processed_transcript", "3prime_overlapping_ncRNA",
       "bidirectional_promoter_lncRNA", "macro_lncRNA", "non_coding"}
def type_class(t): return 0 if t == "protein_coding" else 1 if t in LNC else 2
HDR = {"Accept": "application/json"}

def http(url, data=None, tries=7):
    for a in range(tries):
        try:
            req = urllib.request.Request(url, data=(json.dumps(data).encode() if data is not None else None),
                                         headers=dict(HDR, **({"Content-Type": "application/json"} if data is not None else {})))
            with urllib.request.urlopen(req, timeout=90) as resp:
                raw = resp.read(); clen = resp.headers.get("Content-Length"); rem = resp.headers.get("X-RateLimit-Remaining")
            if clen is not None: assert int(clen) == len(raw), f"Content-Length {clen} != {len(raw)}"
            return raw, clen, rem
        except urllib.error.HTTPError as e:
            ra = e.headers.get("Retry-After"); say(f"  HTTP {e.code} (attempt {a + 1}) {url[:100]}")
            time.sleep(float(ra) if ra else 5 * (a + 1))
        except Exception as e:
            say(f"  error {type(e).__name__}: {e} (attempt {a + 1}) {url[:100]}"); time.sleep(5 * (a + 1))
    raise SystemExit(f"FAILED after {tries} attempts: {url}")

def release():
    return json.loads(http("https://rest.ensembl.org/info/data")[0])["releases"]
rel0 = release(); say(f"Ensembl REST data release(s): {rel0}")
assert len(rel0) == 1

man = {}
if os.path.exists(MAN):
    for l in open(MAN, encoding="utf-8"): d = json.loads(l); man[d["file"]] = d

def cached(fn, url, data=None, meta=None):
    fp = os.path.join(CACHE, fn)
    if fn in man and os.path.exists(fp):
        raw = open(fp, "rb").read()
        if len(raw) == man[fn]["bytes"] and hashlib.sha256(raw).hexdigest() == man[fn]["sha256"] and man[fn]["release"] == rel0:
            return json.loads(raw)
        say(f"  cache invalid/stale for {fn}; refetching")
    raw, clen, rem = http(url, data)
    json.loads(raw)
    open(fp + ".tmp", "wb").write(raw); os.replace(fp + ".tmp", fp)
    rec = dict(file=fn, bytes=len(raw), sha256=hashlib.sha256(raw).hexdigest(), url=url, post_body=data, content_length_header=clen,
               release=rel0, fetched=time.strftime("%Y-%m-%dT%H:%M:%S"), ratelimit_remaining=rem, **(meta or {}))
    open(MAN, "a", encoding="utf-8").write(json.dumps(rec) + "\n"); man[fn] = rec
    time.sleep(0.12)
    return json.loads(raw)

# ------------------------------------------------------------------ inputs
reg = list(csv.DictReader(open(os.path.join(ROOT, "registry", "coloc_records.tsv"), encoding="utf-8"), delimiter="\t"))
sm_rec = [r for r in reg if r["tier_1e5"] in ("Strong", "Moderate")]
sm_sites = sorted({r["editing_site"] for r in sm_rec}); assert len(sm_rec) == 218 and len(sm_sites) == 206
V3 = {r["editing_site"]: r for r in csv.DictReader(open(os.path.join(OUT, "site_host_v3.tsv"), encoding="utf-8"), delimiter="\t")}
assert len(V3) == 1607 and set(sm_sites) <= set(V3)
rec_by_site = defaultdict(list)
for r in sm_rec: rec_by_site[r["editing_site"]].append(r)

# ------------------------------------------------------------------ fetch (resumable) and classify
def ens_assign(feats, chrom_n, pos, st_int, mode="R123"):
    genes = {f["id"]: f for f in feats if f["feature_type"] == "gene"}
    txs = [f for f in feats if f["feature_type"] == "transcript"]
    for t in txs: assert t["Parent"] in genes, f"transcript {t['id']} parent {t['Parent']} not among overlapping genes"
    anygene = bool(genes)
    cand = [t for t in txs if t["strand"] == st_int and not any(x.startswith("readthrough") for x in (t.get("tag") or []))]
    if mode == "canonical":
        cs = [t for t in cand if set(t.get("tag") or []) & {"MANE_Select", "MANE_Plus_Clinical", "Ensembl_canonical"}]
        if cand and not cs and anygene:
            return dict(status="no MANE/canonical transcript among R1 candidates", host=None, support="none", tied=[], cand=[], genes=genes, txs=txs)
        cand = cs
    basic = [t for t in cand if "gencode_basic" in (t.get("tag") or [])]
    if basic: cand, support = basic, "basic"
    elif cand: support = "non-basic only"
    else: support = "none"
    if not anygene: return dict(status="intergenic", host=None, support="intergenic", tied=[], cand=[], genes=genes, txs=txs)
    if not cand: return dict(status="none (unannotated on edited strand)", host=None, support=support, tied=[], cand=[], genes=genes, txs=txs)
    by_gene = defaultdict(list)
    for t in cand: by_gene[t["Parent"]].append(t)
    cls = {g: type_class(genes[g]["biotype"]) for g in by_gene}; top = min(cls.values())
    key = lambda g: (-sum("gencode_basic" in (t.get("tag") or []) for t in by_gene[g]), genes[g]["end"] - genes[g]["start"] + 1, g)
    tied = sorted([g for g in by_gene if cls[g] == top], key=key)
    return dict(status="host", host=tied[0], support=support, tied=tied, cand=by_gene[tied[0]], genes=genes, txs=txs)

rows = []; t0 = time.time()
for i, s in enumerate(sm_sites):
    c, p = s.split("_"); cn = c.replace("chr", ""); p = int(p)
    url = f"https://rest.ensembl.org/overlap/region/human/{cn}:{p}-{p}?feature=gene;feature=transcript"
    js = cached(f"site_{c}_{p}.json", url, meta=dict(site=s))
    assert isinstance(js, list)
    for f in js:
        assert f.get("assembly_name") == "GRCh38" and str(f["seq_region_name"]) == cn and f["start"] <= p <= f["end"], f"unexpected feature at {s}: {f.get('id')}"
    st = V3[s]["edited_strand"]; st_int = 1 if st == "+" else -1
    A = ens_assign(js, cn, p, st_int); B = ens_assign(js, cn, p, st_int, "canonical")
    G = A["genes"]
    def lab(gd, x): return (gd[x].get("external_name") or x) if x else None
    host = A["host"]
    if host:
        txs_used = A["cand"]
        mc = any(set(t.get("tag") or []) & {"MANE_Select", "MANE_Plus_Clinical", "Ensembl_canonical"} for t in txs_used)
    # v3 side
    v3 = V3[s]
    if v3["host_status_v3"] == "host": v3_status, v3_id = "host", v3["host_v3_gene_id_versionless"]
    elif v3["host_status_v3"] == "intergenic": v3_status, v3_id = "intergenic", "NA"
    else: v3_status, v3_id = "none (unannotated on edited strand)", "NA"
    if v3_status == "host" and A["status"] == "host":
        if host == v3_id: cls_, agree, asym = "agree: same ENSG", "Y", ("Y" if lab(G, host) == v3["host_v3"] else "N")
        elif lab(G, host) == v3["host_v3"]: cls_, agree, asym = "disagree: same symbol, different ENSG", "N", "Y"
        else: cls_, agree, asym = "disagree: different gene", "N", "N"
    elif v3_status == A["status"]: cls_, agree, asym = f"agree: both {v3_status.split(' (')[0]}", "Y", "Y"
    elif v3_status == "host": cls_, agree, asym = f"disagree: v3 host, Ensembl {A['status'].split(' (')[0]}", "N", "N"
    elif A["status"] == "host": cls_, agree, asym = f"disagree: v3 {v3_status.split(' (')[0]}, Ensembl host", "N", "N"
    else: cls_, agree, asym = f"disagree: v3 {v3_status.split(' (')[0]}, Ensembl {A['status'].split(' (')[0]}", "N", "N"
    opp = sorted(f"{G[g].get('external_name') or g}({G[g]['biotype']})" for g in G if G[g]["strand"] != st_int)
    rows.append(dict(editing_site=s, edited_strand=st, n_SM_records=len(rec_by_site[s]), SM_registry_genes=";".join(sorted({r["gene"] for r in rec_by_site[s]})),
                     SM_outcomes=";".join(sorted({r["outcome"] for r in rec_by_site[s]})),
                     host_v3=v3["host_v3"], host_v3_gene_id_versionless=v3["host_v3_gene_id_versionless"], host_v3_status=v3_status, host_v3_support=v3["host_support"],
                     host_ensembl_current=lab(G, host) if host else A["status"], host_ensembl_current_id=host or "NA",
                     host_ensembl_current_type=G[host]["biotype"] if host else "NA", host_ensembl_status=A["status"], host_ensembl_support=A["support"],
                     host_ensembl_n_tied=len(A["tied"]), host_ensembl_tied_genes=";".join(f"{lab(G, g)}:{g}" for g in A["tied"]) or "NA",
                     host_ensembl_n_candidate_tx=len(A["cand"]), host_ensembl_has_mane_or_canonical=("Y" if mc else "N") if host else "NA",
                     host_ensembl_canonical_rule=(lab(G, B["host"]) if B["host"] else B["status"]), host_ensembl_canonical_rule_id=B["host"] or "NA",
                     canonical_rule_agrees_with_R123=("NA (no MANE/canonical candidate)" if B["status"].startswith("no MANE") else "Y" if (B["host"] == host) else "N"),
                     ensembl_opposite_strand_genes=";".join(opp) or "NA",
                     agree_flag=agree, agree_symbol_flag=asym, comparison_class=cls_, ensembl_release=rel0[0], cache_file=f"site_{c}_{p}.json"))
    if i % 25 == 0: say(f"  sites done: {i + 1}/{len(sm_sites)} ({time.time() - t0:.0f}s)")
# ---- mutation test of the Ensembl rule application: flipping the edited strand must change the host at every positive-control site
mut_ens = []
for cs in ("chr16_3678761", "chr1_15490612", "chr16_30068553", "chr7_66740097"):
    c, p = cs.split("_"); js = json.loads(open(os.path.join(CACHE, f"site_{c}_{p}.json"), "rb").read()); cn = c.replace("chr", "")
    st = V3[cs]["edited_strand"]; a = ens_assign(js, cn, int(p), 1 if st == "+" else -1)["host"]; b = ens_assign(js, cn, int(p), -1 if st == "+" else 1)["host"]
    mut_ens.append((cs, a, b, a != b)); say(("MUTATION tripped " if a != b else "MUTATION MISS    ") + f"Ensembl rule: strand flip at {cs}: {a} -> {b}")
assert all(m[3] for m in mut_ens), "Ensembl rule application is insensitive to strand at a control site"
rel1 = release(); assert rel1 == rel0, f"Ensembl release changed during the run: {rel0} -> {rel1}"
say(f"fetched/verified {len(rows)} sites; release unchanged ({rel1})")
assert len(rows) == 206 and len({r["editing_site"] for r in rows}) == 206
def write_tsv(path, fields, rws):
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="raise"); w.writeheader(); w.writerows(rws)
write_tsv(os.path.join(OUT, "ensembl_sensitivity_SM_sites.tsv"), list(rows[0]), rows)
json.dump(dict(release=rel0, release_end_of_run=rel1, assembly="GRCh38", rest="https://rest.ensembl.org", n_sites=len(rows), fetched=time.strftime("%Y-%m-%d"),
               manifest="data/phase2_downloads/p45_ensembl_overlap/MANIFEST.jsonl"), open(os.path.join(OUT, "ENSEMBL_RELEASE.json"), "w"), indent=1)

# ------------------------------------------------------------------ registry ENSG audit
genes26, byname = {}, defaultdict(list)
with gzip.open(os.path.join(ROOT, "data", "gencode.v26.genes.gtf.gz"), "rt", encoding="utf-8") as fh:
    for ln in fh:
        f = ln.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "gene": continue
        d = {k: v for k, v in re.findall(r'(\w+) "([^"]*)"', f[8])}
        g = dict(id=d["gene_id"], chrom=f[0], s=int(f[3]), e=int(f[4]), strand=f[6], name=d["gene_name"], type=d["gene_type"], overlapping_locus='tag "overlapping_locus"' in f[8])
        genes26[nov(g["id"])] = g; byname[g["name"]].append(g)
sm_gene_ensg = {}
for r in sm_rec: sm_gene_ensg.setdefault(r["gene"], set()).add(r["ensg"])
assert all(len(v) == 1 for v in sm_gene_ensg.values()) and len(sm_gene_ensg) == 61
need = set()
for g, (e,) in ((g, tuple(v)) for g, v in sm_gene_ensg.items()):
    need.add(e); need |= {nov(x["id"]) for x in byname.get(g, [])}
V3rows = list(V3.values())
need |= {r["host_v3_gene_id_versionless"] for r in V3rows if r["host_status_v3"] == "host" and r["editing_site"] in set(sm_sites)}
need = sorted(need)
lk = cached("lookup_id_registry_ensg.json", "https://rest.ensembl.org/lookup/id", data={"ids": need}, meta=dict(note="POST lookup/id for registry ENSGs, same-symbol v26 ids, v3 S/M hosts"))
say(f"lookup/id for {len(need)} ids; resolved {sum(1 for v in lk.values() if v)}")
aud = []
for g in sorted(sm_gene_ensg):
    (e,) = tuple(sm_gene_ensg[g]); same = byname.get(g, [])
    reg_in_26 = genes26.get(e)
    ids_same = [nov(x["id"]) for x in same]
    lkr = lk.get(e)
    def hgnc(x): return bool(x and x.get("display_name") and "Source:HGNC" in (x.get("description") or ""))
    others = [i for i in ids_same if i != e]
    dup = len(ids_same) > 1
    if dup and lkr is not None and not hgnc(lkr) and any(hgnc(lk.get(o)) for o in others): verdict = "NON-CANONICAL DUPLICATE (registry ENSG has no HGNC display name; another same-symbol id does)"
    elif dup: verdict = "duplicate symbol; canonical undetermined"
    else: verdict = "single v26 record for symbol"
    canon = [o for o in others if hgnc(lk.get(o))] if dup else []
    aud.append(dict(gene_registry=g, registry_ensg=e, canonical_ensg_if_duplicate=";".join(canon) or "NA", registry_ensg_v26_symbol=reg_in_26["name"] if reg_in_26 else "NOT IN v26",
                    registry_ensg_symbol_matches_gene=("Y" if reg_in_26 and reg_in_26["name"] == g else "N"),
                    n_v26_records_with_symbol=len(ids_same), v26_ids_with_symbol=";".join(ids_same) or "NA",
                    v26_overlapping_locus_tag=";".join(str(x["overlapping_locus"]) for x in same) or "NA",
                    ensembl_current_registry_ensg=("exists" if lkr else "RETIRED/absent in current Ensembl"),
                    ensembl_current_display_name=(lkr or {}).get("display_name", "NA") if lkr else "NA",
                    ensembl_current_description=((lkr or {}).get("description") or "NA")[:90] if lkr else "NA",
                    ensembl_current_other_same_symbol_ids=";".join(f"{o}:{(lk.get(o) or {}).get('display_name', 'NA')}" for o in others) or "NA",
                    verdict=verdict, ensembl_release=rel0[0]))
write_tsv(os.path.join(OUT, "registry_ensg_audit.tsv"), list(aud[0]), aud)
# census of duplicate-symbol gene records across ALL v26 (context for how general the RABGEF1 problem is)
dups = {n: L for n, L in byname.items() if len(L) > 1}
cen = [dict(gene_name=n, n_records=len(L), ids=";".join(nov(x["id"]) for x in L), chroms=";".join(sorted({x["chrom"] for x in L})),
            overlapping_locus_tags=";".join(str(x["overlapping_locus"]) for x in L), types=";".join(x["type"] for x in L)) for n, L in sorted(dups.items())]
write_tsv(os.path.join(OUT, "ensembl_gene_dup_census.tsv"), list(cen[0]), cen)
say(f"v26 gene names with >=2 gene records: {len(dups)} (of which on one chromosome with an overlapping_locus tag: {sum(1 for L in dups.values() if len({x['chrom'] for x in L}) == 1 and any(x['overlapping_locus'] for x in L))})")

# ------------------------------------------------------------------ claims (part 2)
claims = []
def claim(cid, text, val, src, col): claims.append(dict(claim_id=cid, claim=text, value=val, source_file=src, source_row_or_column=col))
SF = "results/phase2/p45_host_v3/ensembl_sensitivity_SM_sites.tsv"; AF = "results/phase2/p45_host_v3/registry_ensg_audit.tsv"
cc = Counter(r["comparison_class"] for r in rows)
claim("S1A.60", "Ensembl release used for the sensitivity (REST /info/data, start and end of run)", f"{rel0} / {rel1}", "results/phase2/p45_host_v3/ENSEMBL_RELEASE.json", "release")
claim("S1A.61", "S/M sites compared (unique editing sites of the 218 S/M records)", len(rows), SF, "rows")
claim("S1A.62", "S/M sites: host_v3 agrees with current Ensembl R1-R3 host (agree_flag==Y)", sum(r["agree_flag"] == "Y" for r in rows), SF, "agree_flag")
claim("S1A.63", "S/M sites: comparison classes", json.dumps(dict(cc), sort_keys=True), SF, "comparison_class")
claim("S1A.64", "S/M sites: same symbol label in v3 and current Ensembl (agree_symbol_flag==Y)", sum(r["agree_symbol_flag"] == "Y" for r in rows), SF, "agree_symbol_flag")
claim("S1A.65", "S/M records (218) whose site host agrees (agree_flag==Y)", sum(int(r["n_SM_records"]) for r in rows if r["agree_flag"] == "Y"), SF, "sum(n_SM_records) where agree_flag==Y")
claim("S1A.66", "S/M sites where the canonical/MANE-restricted rule gives a different host than R1-R3", sum(r["canonical_rule_agrees_with_R123"] == "N" for r in rows), SF, "canonical_rule_agrees_with_R123")
claim("S1A.67", "S/M sites whose Ensembl R1-R3 host has a MANE/canonical overlapping transcript (of sites with an Ensembl host)", f"{sum(r['host_ensembl_has_mane_or_canonical'] == 'Y' for r in rows)} / {sum(r['host_ensembl_status'] == 'host' for r in rows)}", SF, "host_ensembl_has_mane_or_canonical")
claim("S1A.68", "S/M sites by Ensembl host_support", json.dumps(dict(Counter(r["host_ensembl_support"] for r in rows)), sort_keys=True), SF, "host_ensembl_support")
dis = [r for r in rows if r["agree_flag"] == "N"]
claim("S1A.69", "disagreeing S/M sites (site: v3 -> Ensembl)", "; ".join(f"{r['editing_site']}: {r['host_v3']} -> {r['host_ensembl_current']} [{r['comparison_class']}]" for r in dis) or "none", SF, "agree_flag==N")
claim("S1A.70", "positive controls under Ensembl 116 (chr16_3678761 / chr1_15490612 / chr16_30068553 / chr7_66740097)",
      "; ".join(f"{s}:{next(r['host_ensembl_current'] for r in rows if r['editing_site'] == s)}" for s in ("chr16_3678761", "chr1_15490612", "chr16_30068553", "chr7_66740097")), SF, "host_ensembl_current")
claim("S1A.71", "registry S/M genes with a duplicate-symbol GENCODE v26 gene record", sum(r["n_v26_records_with_symbol"] > 1 for r in aud), AF, "n_v26_records_with_symbol")
claim("S1A.72", "registry ENSG values that are NON-CANONICAL DUPLICATES", "; ".join(f"{r['gene_registry']}:{r['registry_ensg']} (canonical: {r['canonical_ensg_if_duplicate']}; v26 ids with this symbol: {r['v26_ids_with_symbol']})" for r in aud if r["verdict"].startswith("NON-CANONICAL")) or "none", AF, "verdict")
claim("S1A.73", "registry ENSG audit: registry ENSG absent from current Ensembl / symbol differs between v26 and registry", f"{sum(r['ensembl_current_registry_ensg'] != 'exists' for r in aud)} / {sum(r['registry_ensg_symbol_matches_gene'] == 'N' for r in aud)}", AF, "ensembl_current_registry_ensg, registry_ensg_symbol_matches_gene")
bad_sites = {r["editing_site"] for r in rows if r["agree_flag"] == "N"}
g_dis = sorted({r["gene"] for r in sm_rec if r["editing_site"] in bad_sites})
claim("S1A.76", "S/M v2 genes with >=1 S/M record at a site where v3 and current Ensembl disagree", f"{len(g_dis)}: " + ", ".join(g_dis), SF, "agree_flag==N joined to registry S/M records")
claim("S1A.77", "registry S/M genes whose current Ensembl display name differs from the registry symbol (HGNC rename or unnamed)", f"{sum(r['ensembl_current_display_name'] != r['gene_registry'] for r in aud)}: " + ", ".join(f"{r['gene_registry']}->{r['ensembl_current_display_name']}" for r in aud if r['ensembl_current_display_name'] != r['gene_registry']), AF, "ensembl_current_display_name")
claim("S1A.78", "S/M sites agreeing by ENSG but with a different symbol label (renames / unnamed lncRNAs)", sum(r["agree_flag"] == "Y" and r["agree_symbol_flag"] == "N" for r in rows), SF, "agree_flag==Y & agree_symbol_flag==N")
claim("S1A.79", "Ensembl-rule mutation test: edited-strand flip changes the host at the 4 positive-control sites", f"{sum(m[3] for m in mut_ens)}/4 (" + "; ".join(f"{m[0]}:{m[1]}->{m[2]}" for m in mut_ens) + ")", "results/phase2/p45_host_v3/ensembl_sensitivity_SM_sites.tsv", "script mutation block (logs/phase2b_S1A_ensembl.log)")
claim("S1A.74", "v26 gene names carried by >=2 gene records (whole annotation)", len(dups), "results/phase2/p45_host_v3/ensembl_gene_dup_census.tsv", "rows")
claim("S1A.75", "v3 hosts at all 1,607 MR-hit sites whose symbol is carried by >=2 v26 gene records", sum(1 for r in V3rows if r["host_status_v3"] == "host" and len(byname[r["host_v3"]]) > 1), "results/phase2/p45_host_v3/site_host_v3.tsv", "host_v3")
write_tsv(os.path.join(OUT, "claims_part2.tsv"), ["claim_id", "claim", "value", "source_file", "source_row_or_column"], claims)
for c in claims: say(f"  {c['claim_id']}: {c['claim']} = {c['value']}")
