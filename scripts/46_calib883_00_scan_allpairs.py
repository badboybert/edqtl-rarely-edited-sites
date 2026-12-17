#!/usr/bin/env python
"""
46_calib883_00_scan_allpairs.py  (Phase 2b, S1B step 0)  -- run as:  python -I scripts/46_calib883_00_scan_allpairs.py <Tissue>

Why: the July cache results/stageB/edqtl_cis_<T>.tsv (the coloc input of record) keeps only
  gene_id, variant_id, tss_distance, maf, pval, slope, slope_se of GTEx's public nominal.allpairs rows. The calibration
  join to the official significant pairs wants ma_count (and ma_samples) too, which the cache dropped. This step
  re-streams the FULL allpairs file once per tissue and keeps ALL columns, verbatim as strings, for every editing site
  that has a registry coloc record in that tissue.

Checks (all asserted, none silent):
  * local size == object_metadata.json size (P2.1 already verified MD5 vs GCS; this re-checks size, and reading the
    file to EOF makes Python's gzip verify every member's CRC32/ISIZE, raising on truncation);
  * header is exactly the expected 9 columns;
  * every wanted site is found, in ONE contiguous block;
  * POSITIVE CONTROL: for every wanted site, the rows (gene_id, variant_id, tss_distance, maf, pval, slope, slope_se)
    are identical, as a multiset of raw strings, to the rows of results/stageB/edqtl_cis_<T>.tsv for that site
    (so the calibration is estimated on exactly the rows the coloc used).
Resumable: skips a tissue whose <T>.done.json exists. Log: logs/phase2b_S1B_scan_<T>.log (flushed).
Output: results/phase2/p46_calib883/allpairs_rows/<T>.tsv (+ <T>.done.json)
"""
import gzip, io, json, os, sys, time, collections

T = sys.argv[1]
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
OUT = os.path.join(ROOT, "results", "phase2", "p46_calib883", "allpairs_rows")
os.makedirs(OUT, exist_ok=True)
os.makedirs(os.path.join(ROOT, "logs"), exist_ok=True)
DONE = os.path.join(OUT, f"{T}.done.json")
LOG = open(os.path.join(ROOT, "logs", f"phase2b_S1B_scan_{T}.log"), "a", buffering=1)


def say(*a):
    m = f"[{time.strftime('%H:%M:%S')}] {T}: " + " ".join(str(x) for x in a)
    print(m, flush=True)
    LOG.write(m + "\n")


if os.path.exists(DONE):
    say("checkpoint exists; skip")
    sys.exit(0)

# wanted sites = registry records of this tissue (exact keys)
reg_fp = os.path.join(ROOT, "registry", "coloc_records.tsv")
with open(reg_fp, encoding="utf-8") as f:
    hdr = f.readline().rstrip("\n").split("\t")
    ix = {c: i for i, c in enumerate(hdr)}
    want = set()
    for ln in f:
        p = ln.rstrip("\n").split("\t")
        if p[ix["tissue"]] == T:
            want.add(p[ix["editing_site"]])
wantb = {s.encode() for s in want}
say(f"wanted sites from registry: {len(want)}")

meta = json.load(open(os.path.join(ROOT, "data", "gtex_allpairs", T, "object_metadata.json")))
fp = os.path.join(ROOT, "data", "gtex_allpairs", T, f"{T}.nominal.allpairs.txt.gz")
size = os.path.getsize(fp)
assert size == int(meta["size"]), f"SIZE MISMATCH {size} vs {meta['size']}"
say(f"size {size} == object_metadata size; scanning (gzip CRC/ISIZE verified on reading to EOF)")

EXPECT = [b"gene_id", b"variant_id", b"tss_distance", b"ma_samples", b"ma_count", b"maf", b"pval_nominal", b"slope", b"slope_se"]
rows = []
blocks = collections.Counter()
prev = None
keep = False
n = 0
t0 = time.time()
with open(fp, "rb") as raw:
    gz = gzip.GzipFile(fileobj=raw)
    br = io.BufferedReader(gz, 1 << 22)
    header = br.readline().rstrip(b"\r\n").split(b"\t")
    assert header == EXPECT, header
    for line in br:
        n += 1
        site = line.split(b"\t", 1)[0]
        if site != prev:
            prev = site
            keep = site in wantb
            if keep:
                blocks[site] += 1
        if keep:
            rows.append(line.rstrip(b"\r\n").decode())
        if n % 20_000_000 == 0:
            say(f"{n/1e6:.0f}M rows, kept {len(rows)}, {time.time()-t0:.0f}s")
say(f"scan complete: {n} rows in {time.time()-t0:.0f}s; kept {len(rows)}")

found = {s.decode() for s in blocks}
assert found == want, f"wanted sites not found: {sorted(want - found)[:5]} (n={len(want - found)})"
assert all(v == 1 for v in blocks.values()), "a wanted site occupies >1 block"

# positive control against the July cache (the coloc input of record)
cache = collections.defaultdict(list)
with open(os.path.join(ROOT, "results", "stageB", f"edqtl_cis_{T}.tsv"), encoding="utf-8") as f:
    assert f.readline().rstrip("\n").split("\t") == ["editing_site", "rsid", "tss_distance", "maf", "pval", "slope", "slope_se"]
    for ln in f:
        p = ln.rstrip("\r\n").split("\t")
        if p[0] in want:
            cache[p[0]].append("\t".join(p))
new = collections.defaultdict(list)
for r in rows:
    p = r.split("\t")
    new[p[0]].append("\t".join([p[0], p[1], p[2], p[5], p[6], p[7], p[8]]))
bad = [s for s in want if sorted(new[s]) != sorted(cache[s])]
n_cache_sites_extra = len({s for s in cache} - want)
assert not bad, f"rows differ from the July cache for {len(bad)} sites, e.g. {bad[:3]}"
say(f"POSITIVE CONTROL: {len(want)}/{len(want)} wanted sites row-for-row identical (multiset of raw strings) to results/stageB/edqtl_cis_{T}.tsv")

tmp = os.path.join(OUT, f"{T}.tsv.tmp")
with open(tmp, "w", newline="\n", encoding="utf-8") as f:
    f.write("\t".join(h.decode() for h in EXPECT) + "\n")
    for r in rows:
        f.write(r + "\n")
os.replace(tmp, os.path.join(OUT, f"{T}.tsv"))
json.dump(dict(tissue=T, rows_scanned=n, wanted_sites=len(want), rows_kept=len(rows), local_bytes=size,
               object_generation=meta["generation"], object_md5_b64=meta["md5Hash"],
               md5_verified_by="results/phase2/p21/<T>_integrity.json (P2.1); not re-hashed here",
               positive_control_sites_identical=len(want), cache_sites_not_in_registry=n_cache_sites_extra),
          open(DONE, "w"), indent=1)
say("DONE")
