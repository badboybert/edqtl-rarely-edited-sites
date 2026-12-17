#!/usr/bin/env python
"""
48_rederive_02_refbase_allsites.py -- GRCh38 reference base (=> edited strand) for EVERY editing site tested
in the MR screen (results/mr_screen_all.tsv), needed because scripts/29_gene_level_fdr.py assigns a host
gene to all tested sites, not only to the 1,607 MR-hit sites that p44/p45 covered.

Source: Ensembl REST POST /sequence/region/human (same endpoint, batch size and parsing as
scripts/44_strand_host_audit.py). Each batch response is cached in its own new download directory
data/phase2_downloads/p48_ensembl_refbase_allsites/ with bytes + sha256 + the exact region list in
MANIFEST.jsonl; a cached batch is reused only if all three match (resumable; a kill costs one batch).
Content-Length is checked against the received bytes when the server sends it.
Edited strand: reference A -> '+', T -> '-', anything else -> 'nonAT' (flagged, never assigned a host).

POSITIVE CONTROL (asserted): for the 1,607 MR-hit sites, the reference base fetched here equals
results/phase2/p44_strand/site_strand_host.tsv ref_base_plus at every site (independent earlier fetch).
Outputs: results/phase2/p48_rederive/site_edited_strand_allsites.tsv ; log logs/phase2b_S2_refbase.log
Run (from anywhere):  python -I scripts/48_rederive_02_refbase_allsites.py
"""
import os, sys, json, time, hashlib, urllib.request, csv
sys.stdout.reconfigure(encoding="utf-8")
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
OUT = os.path.join(ROOT, "results", "phase2", "p48_rederive"); os.makedirs(OUT, exist_ok=True)
CACHE = os.path.join(ROOT, "data", "phase2_downloads", "p48_ensembl_refbase_allsites"); os.makedirs(CACHE, exist_ok=True)
MAN = os.path.join(CACHE, "MANIFEST.jsonl")
LOG = open(os.path.join(ROOT, "logs", "phase2b_S2_refbase.log"), "a", encoding="utf-8")
def say(*a):
    m = f"[{time.strftime('%H:%M:%S')}] " + " ".join(str(x) for x in a)
    print(m, flush=True); LOG.write(m + "\n"); LOG.flush()

# ---------------- all tested sites ----------------
sites = set()
with open(os.path.join(ROOT, "results", "mr_screen_all.tsv"), encoding="utf-8") as fh:
    rd = csv.DictReader(fh, delimiter="\t")
    for r in rd: sites.add(r["editing_site"])
def skey(s):
    c, p = s.split("_"); c = c.replace("chr", "")
    return (int(c) if c.isdigit() else 100 + ord(c[0]), int(p))
sites = sorted(sites, key=skey)
for s in sites:
    c, p = s.split("_"); assert c.startswith("chr") and p.isdigit(), s
say(f"tested editing sites in mr_screen_all.tsv: {len(sites)}")

def load_manifest():
    m = {}
    if os.path.exists(MAN):
        for l in open(MAN, encoding="utf-8"):
            d = json.loads(l); m[d["file"]] = d
    return m
man = load_manifest()
refbase = {}
B = 50
nb = (len(sites) + B - 1) // B
BATCHES = [(bi // B, sites[bi:bi + B]) for bi in range(0, len(sites), B)]
def regions_of(batch): return [f"{s.split('_')[0].replace('chr', '')}:{s.split('_')[1]}..{s.split('_')[1]}:1" for s in batch]
def cached_ok(i, batch):
    fn = f"batch_{i:04d}.json"; fp = os.path.join(CACHE, fn)
    if not (os.path.exists(fp) and fn in man): return False
    raw = open(fp, "rb").read()
    return len(raw) == man[fn]["bytes"] and hashlib.sha256(raw).hexdigest() == man[fn]["sha256"] and man[fn]["regions"] == regions_of(batch)
def fetch(i, batch):
    """network only (worker thread); returns raw bytes; never touches the cache"""
    regions = regions_of(batch)
    for attempt in range(10):
        try:
            req = urllib.request.Request("https://rest.ensembl.org/sequence/region/human", data=json.dumps({"regions": regions}).encode(),
                                         headers={"Content-Type": "application/json", "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=120) as resp:
                raw = resp.read(); clen = resp.headers.get("Content-Length")
            if clen is not None: assert int(clen) == len(raw), f"Content-Length mismatch {clen} vs {len(raw)}"
            js = json.loads(raw)
            assert isinstance(js, list) and len(js) == len(regions), "wrong record count"
            return i, raw
        except Exception as e:
            say(f"  batch {i} attempt {attempt + 1} failed: {e}"); time.sleep(5 * (attempt + 1))
    raise RuntimeError(f"Ensembl REST failed for batch {i}")
todo = [(i, b) for i, b in BATCHES if not cached_ok(i, b)]
say(f"batches: {nb}; verified in cache: {nb - len(todo)}; to fetch: {len(todo)} (6 worker threads; the main thread alone writes cache + manifest)")
from concurrent.futures import ThreadPoolExecutor, as_completed
done = 0
with ThreadPoolExecutor(max_workers=6) as ex:
    futs = [ex.submit(fetch, i, b) for i, b in todo]
    for f in as_completed(futs):
        i, raw = f.result()
        fn = f"batch_{i:04d}.json"; fp = os.path.join(CACHE, fn)
        open(fp + ".tmp", "wb").write(raw); os.replace(fp + ".tmp", fp)
        rec = dict(file=fn, bytes=len(raw), sha256=hashlib.sha256(raw).hexdigest(), regions=regions_of(dict(BATCHES)[i]),
                   url="https://rest.ensembl.org/sequence/region/human", fetched=time.strftime("%Y-%m-%dT%H:%M:%S"))
        open(MAN, "a", encoding="utf-8").write(json.dumps(rec) + "\n"); man[fn] = rec
        done += 1
        if done % 10 == 0: say(f"  fetched {done}/{len(todo)}")
man = load_manifest()                                   # re-read from disk: every batch must verify from the persisted manifest
for i, batch in BATCHES:
    assert cached_ok(i, batch), f"batch {i} fails cache verification"
    js = json.loads(open(os.path.join(CACHE, f"batch_{i:04d}.json"), "rb").read())
    got = {d["query"]: (d["seq"].upper(), d["id"]) for d in js}
    for s, rg in zip(batch, regions_of(batch)):
        assert rg in got and len(got[rg][0]) == 1, f"no single base for {s}"
        assert ":GRCh38:" in got[rg][1], f"not GRCh38: {got[rg][1]}"
        refbase[s] = got[rg][0]
say(f"all {nb} batches verified (bytes + sha256 + region list) from the persisted manifest")
assert len(refbase) == len(sites)
try:
    info = json.loads(urllib.request.urlopen("https://rest.ensembl.org/info/data?content-type=application/json", timeout=60).read())
    rel = info.get("releases")
except Exception as e:
    rel = f"unavailable ({e})"
say(f"Ensembl data release(s) at end of run: {rel}")

# ---------------- positive control vs p44 ----------------
p44 = {r["editing_site"]: r for r in csv.DictReader(open(os.path.join(ROOT, "results", "phase2", "p44_strand", "site_strand_host.tsv"), encoding="utf-8"), delimiter="\t")}
assert len(p44) == 1607 and set(p44) <= set(sites), "p44 sites not a subset of tested sites"
mism = [s for s in p44 if p44[s]["ref_base_plus"].upper() != refbase[s]]
say(f"POSITIVE CONTROL: reference base equals p44 at {len(p44) - len(mism)}/{len(p44)} MR-hit sites")
if mism: raise SystemExit(f"p44 disagreement at {len(mism)} sites, e.g. {mism[:5]}")

cnt = {}
with open(os.path.join(OUT, "site_edited_strand_allsites.tsv") + ".tmp", "w", encoding="utf-8", newline="") as fo:
    w = csv.writer(fo, delimiter="\t", lineterminator="\n")
    w.writerow(["editing_site", "ref_base_plus", "edited_strand", "in_p44"])
    for s in sites:
        b = refbase[s]; st = "+" if b == "A" else "-" if b == "T" else "nonAT"
        cnt[st] = cnt.get(st, 0) + 1
        w.writerow([s, b, st, "Y" if s in p44 else "N"])
os.replace(os.path.join(OUT, "site_edited_strand_allsites.tsv") + ".tmp", os.path.join(OUT, "site_edited_strand_allsites.tsv"))
json.dump({"ensembl_releases_end": rel, "n_sites": len(sites), "edited_strand_counts": cnt, "n_batches": nb},
          open(os.path.join(OUT, "refbase_allsites_meta.json"), "w"), indent=1)
say(f"edited strand counts: {cnt}; WROTE results/phase2/p48_rederive/site_edited_strand_allsites.tsv")
