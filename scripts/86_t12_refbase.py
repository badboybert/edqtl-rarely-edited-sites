#!/usr/bin/env python
"""Author: Bertrand Chin-Ming Tan
86_t12_refbase.py -- T12 strand step, part 1 (PLAN_COMMON.md C2): GRCh38 reference base for every significant editing site of
the 49 GTEx tissues that is not in results/phase2/p48_rederive/site_host_v3_allsites.tsv.
Source: Ensembl REST POST /sequence/region/human, 50 sites per request (same endpoint and parsing as
scripts/48_rederive_02_refbase_allsites.py). Only site coordinates are sent. Each response is cached with bytes + sha256 + the
exact region list in results/phase4/t12/strand_step/downloads/MANIFEST.jsonl; resumable by batch (a kill costs one batch).
Edited strand: A -> '+', T -> '-', anything else -> 'nonAT'.
Output: results/phase4/t12/strand_step/site_edited_strand_new.tsv
Run: python -X utf8 -I -u scripts/86_t12_refbase.py"""
import os, sys, json, time, hashlib, urllib.request, gzip
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
OUT = os.path.join(ROOT, "results", "phase4", "t12", "strand_step"); CACHE = os.path.join(OUT, "downloads"); os.makedirs(CACHE, exist_ok=True)
MAN = os.path.join(CACHE, "MANIFEST.jsonl"); LOG = open(os.path.join(OUT, "86_refbase.log"), "a", encoding="utf-8")
def say(*a):
    m = f"[{time.strftime('%H:%M:%S')}] " + " ".join(str(x) for x in a); print(m, flush=True); LOG.write(m + "\n"); LOG.flush()
have = set()
with open(os.path.join(ROOT, "results", "phase2", "p48_rederive", "site_host_v3_allsites.tsv"), encoding="utf-8") as f:
    f.readline()
    for ln in f: have.add(ln.split("\t", 1)[0])
EX = os.path.join(ROOT, "data", "edqtl", "extracted"); sites = set(); nt = 0
for fn in sorted(os.listdir(EX)):
    if not fn.endswith(".signif_variant_site_pairs.txt.gz"): continue
    nt += 1
    with gzip.open(os.path.join(EX, fn), "rt") as f:
        g = f.readline().rstrip("\n").split("\t").index("gene_id")
        for ln in f: sites.add(ln.split("\t")[g])
assert nt == 49, nt
allsig = len(sites); sites -= have
def skey(s):
    c, p = s.split("_"); c = c.replace("chr", ""); return (int(c) if c.isdigit() else 100 + ord(c[0]), int(p))
sites = sorted(sites, key=skey)
for s in sites:
    c, p = s.split("_"); assert c.startswith("chr") and p.isdigit(), s
say(f"significant sites in 49 tissues: {allsig}; already in host table: {allsig - len(sites)}; to fetch: {len(sites)}")
def load_manifest():
    m = {}
    if os.path.exists(MAN):
        for l in open(MAN, encoding="utf-8"):
            d = json.loads(l); m[d["file"]] = d
    return m
man = load_manifest(); B = 50
BATCHES = [(bi // B, sites[bi:bi + B]) for bi in range(0, len(sites), B)]; nb = len(BATCHES)
def regions_of(batch): return [f"{s.split('_')[0].replace('chr', '')}:{s.split('_')[1]}..{s.split('_')[1]}:1" for s in batch]
def cached_ok(i, batch):
    fn = f"batch_{i:04d}.json"; fp = os.path.join(CACHE, fn)
    if not (os.path.exists(fp) and fn in man): return False
    raw = open(fp, "rb").read()
    return len(raw) == man[fn]["bytes"] and hashlib.sha256(raw).hexdigest() == man[fn]["sha256"] and man[fn]["regions"] == regions_of(batch)
def fetch(i, batch):
    regions = regions_of(batch)
    for attempt in range(10):
        try:
            req = urllib.request.Request("https://rest.ensembl.org/sequence/region/human", data=json.dumps({"regions": regions}).encode(),
                                         headers={"Content-Type": "application/json", "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=120) as resp:
                raw = resp.read(); clen = resp.headers.get("Content-Length")
            if clen is not None: assert int(clen) == len(raw), f"Content-Length mismatch {clen} vs {len(raw)}"
            js = json.loads(raw); assert isinstance(js, list) and len(js) == len(regions), "wrong record count"
            return i, raw
        except Exception as e:
            say(f"  batch {i} attempt {attempt + 1} failed: {e}"); time.sleep(5 * (attempt + 1))
    raise RuntimeError(f"Ensembl REST failed for batch {i}")
todo = [(i, b) for i, b in BATCHES if not cached_ok(i, b)]
say(f"batches: {nb}; verified in cache: {nb - len(todo)}; to fetch: {len(todo)}")
from concurrent.futures import ThreadPoolExecutor, as_completed
done = 0; BD = dict(BATCHES)
with ThreadPoolExecutor(max_workers=6) as ex:
    for f in as_completed([ex.submit(fetch, i, b) for i, b in todo]):
        i, raw = f.result(); fn = f"batch_{i:04d}.json"; fp = os.path.join(CACHE, fn)
        open(fp + ".tmp", "wb").write(raw); os.replace(fp + ".tmp", fp)
        rec = dict(file=fn, bytes=len(raw), sha256=hashlib.sha256(raw).hexdigest(), regions=regions_of(BD[i]),
                   url="https://rest.ensembl.org/sequence/region/human", fetched=time.strftime("%Y-%m-%dT%H:%M:%S"))
        open(MAN, "a", encoding="utf-8").write(json.dumps(rec) + "\n"); man[fn] = rec; done += 1
        if done % 25 == 0: say(f"  fetched {done}/{len(todo)}")
man = load_manifest(); refbase = {}
for i, batch in BATCHES:
    assert cached_ok(i, batch), f"batch {i} fails cache verification"
    js = json.loads(open(os.path.join(CACHE, f"batch_{i:04d}.json"), "rb").read())
    got = {d["query"]: (d["seq"].upper(), d["id"]) for d in js}
    for s, rg in zip(batch, regions_of(batch)):
        assert rg in got and len(got[rg][0]) == 1, f"no single base for {s}"
        assert ":GRCh38:" in got[rg][1], f"not GRCh38: {got[rg][1]}"
        refbase[s] = got[rg][0]
assert len(refbase) == len(sites)
cnt = {}; o = os.path.join(OUT, "site_edited_strand_new.tsv")
with open(o + ".tmp", "w", encoding="utf-8", newline="\n") as fo:
    fo.write("editing_site\tref_base_plus\tedited_strand\n")
    for s in sites:
        b = refbase[s]; st = "+" if b == "A" else "-" if b == "T" else "nonAT"; cnt[st] = cnt.get(st, 0) + 1
        fo.write(f"{s}\t{b}\t{st}\n")
os.replace(o + ".tmp", o)
json.dump(dict(n_sites=len(sites), n_batches=nb, edited_strand_counts=cnt), open(os.path.join(OUT, "refbase_new_meta.json"), "w"), indent=1)
say(f"all {nb} batches verified; edited strand counts: {cnt}; DONE")
