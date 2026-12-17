#!/usr/bin/env python
"""
37b_allpairs_integrity.py — P2.1 definitive GTEx edQTL nominal.allpairs data-gap check.

For one tissue:
  1. INTEGRITY: local size == GCS object size; MD5 == GCS md5Hash; full gzip decompression
     (Python gzip verifies every member's CRC32 + ISIZE and raises on truncation).
  2. SCAN: every row; per-site row counts; whether each site occupies one contiguous block.
  3. POSITIVE CONTROLS:
       A. hit sites present in the July cache (results/stageB/edqtl_cis_<T>.tsv) must all be found,
          with row-for-row identical content;
       B. every site in the official .edsite (sites GTEx tested in the permutation pass): found?
          and for found sites, is the edsite lead variant present with the same nominal P?
  4. MISSING hit sites: exact / +-1 bp / nearest allpairs site on the same chromosome.
  (A phenotype-matrix comparison was removed after independent verification showed it matched the
   matrix's 0-based site IDs to 1-based .edsite IDs by exact string; see 37f_p21_pheno_matrix.py.)
Outputs (results/phase2/p21/): <T>_integrity.json, <T>_hitsite_status.tsv,
  <T>_edsite_coverage.tsv.gz, edqtl_cis_<T>.tsv (fresh extraction, same columns as July cache).
Checkpointed per tissue: skips if <T>_integrity.json exists (delete it to re-run).
"""
import sys, os, json, gzip, io, hashlib, base64, bisect, time, math
from collections import defaultdict

T = sys.argv[1]
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
RAW = os.path.join(ROOT, "data", "gtex_allpairs", T)
OUT = os.path.join(ROOT, "results", "phase2", "p21"); os.makedirs(OUT, exist_ok=True)
SB = os.path.join(ROOT, "results", "stageB")
EDX = os.path.join(ROOT, "data", "edqtl", "extracted")
J = os.path.join(OUT, f"{T}_integrity.json")
if os.path.exists(J):
    print(f"{T}: checkpoint exists ({J}); skip"); sys.exit(0)

def say(*a):
    print(f"[{time.strftime('%H:%M:%S')}] {T}:", *a, flush=True)

res = {"tissue": T}
# ---------- 1. integrity ----------
meta = json.load(open(os.path.join(RAW, "object_metadata.json")))
fp = os.path.join(RAW, f"{T}.nominal.allpairs.txt.gz")
size = os.path.getsize(fp)
res["object"] = meta
res["local_bytes"] = size
assert size == int(meta["size"]), f"SIZE MISMATCH {size} vs {meta['size']}"
h = hashlib.md5()
with open(fp, "rb") as f:
    for chunk in iter(lambda: f.read(1 << 24), b""):
        h.update(chunk)
md5 = base64.b64encode(h.digest()).decode()
res["local_md5_b64"] = md5
assert md5 == meta["md5Hash"], f"MD5 MISMATCH {md5} vs {meta['md5Hash']}"
say(f"size + MD5 match GCS object (gen {meta['generation']})")

# ---------- inputs ----------
hits = [l.strip() for l in open(os.path.join(SB, f"hitsites_{T}.txt")) if l.strip()]
hitset = set(hits)
assert len(hitset) == len(hits), "duplicate hit sites"
cache_fp = os.path.join(SB, f"edqtl_cis_{T}.tsv")
cache_lines = defaultdict(list)
with open(cache_fp) as f:
    hdr = f.readline()
    for l in f:
        l = l.rstrip("\n").rstrip("\r")
        if l: cache_lines[l.split("\t", 1)[0]].append(l)
cache_present = set(cache_lines)
assert cache_present <= hitset, "cache has non-hit sites"

def fnum(x):  # degenerate edsite rows (e.g. Kidney-Cortex) carry empty slope/slope_se
    return float(x) if x != "" else float("nan")
ed = {}  # site -> dict of attributes
with gzip.open(os.path.join(EDX, f"{T}.edsite.txt.gz"), "rt") as f:
    cols = f.readline().rstrip("\n").split("\t")
    ix = {c: i for i, c in enumerate(cols)}
    for l in f:
        p = l.rstrip("\n").split("\t")
        ed[p[ix["gene_id"]]] = dict(
            lead_rsid=p[ix["rs_id_dbSNP151_GRCh38p7"]], lead_vid=p[ix["variant_id"]],
            lead_p=float(p[ix["pval_nominal"]]), num_var=int(p[ix["num_var"]]),
            lead_slope=fnum(p[ix["slope"]]), lead_se=fnum(p[ix["slope_se"]]),
            true_df=float(p[ix["true_df"]]), ma_samples=int(p[ix["ma_samples"]]),
            maf=float(p[ix["maf"]]), qval=float(p[ix["qval"]]))
sig_sites = set()
with gzip.open(os.path.join(EDX, f"{T}.signif_variant_site_pairs.txt.gz"), "rt") as f:
    f.readline()
    for l in f:
        sig_sites.add(l.split("\t", 2)[1])
say(f"inputs: hits={len(hits)} cache_present={len(cache_present)} edsite={len(ed)} "
    f"signif_sites={len(sig_sites)}")

lead_want = {s: d["lead_rsid"].encode() for s, d in ed.items()}
# ---------- 2. scan ----------
counts = {}            # site -> rows
blocks = defaultdict(int)  # site -> number of contiguous blocks
lead_found = {}        # site -> pval at lead rsid
vid_rs = vid_other = 0
nrows = 0
prev = None
new_rows = []
t0 = time.time()
with open(fp, "rb") as raw:
    gz = gzip.GzipFile(fileobj=raw)
    br = io.BufferedReader(gz, 1 << 22)
    header = br.readline().rstrip(b"\r\n").split(b"\t")
    res["header"] = [x.decode() for x in header]
    assert header[:2] == [b"gene_id", b"variant_id"], header
    for line in br:
        nrows += 1
        site, rest = line.split(b"\t", 1)
        if site != prev:
            s = site.decode()
            blocks[s] += 1
            counts[s] = counts.get(s, 0)
            prev = site; cur = s
            want = lead_want.get(s)
        counts[cur] += 1
        if rest[:2] == b"rs":
            vid_rs += 1
        else:
            vid_other += 1
        if want is not None and cur not in lead_found:
            rs = rest.split(b"\t", 1)[0]
            if rs == want:
                q = rest.split(b"\t")
                lead_found[cur] = (float(q[5]), float(q[6]), float(q[7].rstrip(b"\r\n")))
        if cur in hitset:
            p = line.rstrip(b"\r\n").decode().split("\t")
            new_rows.append("\t".join([p[0], p[1], p[2], p[5], p[6], p[7], p[8]]))
        if nrows % 10_000_000 == 0:
            say(f"{nrows/1e6:.0f}M rows, {len(counts)} sites, {time.time()-t0:.0f}s")
say(f"scan complete: {nrows} rows, {len(counts)} sites; gzip CRC/ISIZE verified for all members")
res["rows"] = nrows
res["sites_in_allpairs"] = len(counts)
res["variant_id_rs_prefixed"] = vid_rs
res["variant_id_other"] = vid_other
res["sites_noncontiguous"] = sum(1 for v in blocks.values() if v > 1)

# ---------- 3. positive controls ----------
new_by_site = defaultdict(list)
for r in new_rows:
    new_by_site[r.split("\t", 1)[0]].append(r)
with open(os.path.join(OUT, f"edqtl_cis_{T}.tsv"), "w", newline="\n") as f:
    f.write("editing_site\trsid\ttss_distance\tmaf\tpval\tslope\tslope_se\n")
    for r in new_rows:
        f.write(r + "\n")
pcA_found = sorted(s for s in cache_present if s in counts)
pcA_identical = sorted(s for s in pcA_found if sorted(new_by_site[s]) == sorted(cache_lines[s]))
res["posctrl_A"] = dict(cache_present=len(cache_present), found=len(pcA_found),
                        rows_identical=len(pcA_identical),
                        not_found=sorted(cache_present - set(pcA_found)),
                        not_identical=sorted(set(pcA_found) - set(pcA_identical)))
ed_sites = set(ed)
ed_found = ed_sites & set(counts)
lead_match = lead_absent = lead_absent_norsid = n_degenerate = 0
dlp, sgn, sl_a, sl_e, ser = [], 0, [], [], []
for s in ed_found:
    if s in lead_found:
        pa, ba, sa = lead_found[s]; e = ed[s]
        if math.isnan(e["lead_slope"]) or math.isnan(e["lead_se"]):
            n_degenerate += 1; continue
        if abs(pa - e["lead_p"]) <= 1e-4 * max(e["lead_p"], 1e-300): lead_match += 1
        if pa > 0 and e["lead_p"] > 0:
            dlp.append(math.log10(pa) - math.log10(e["lead_p"]))
        sgn += (ba > 0) == (e["lead_slope"] > 0)
        sl_a.append(ba); sl_e.append(e["lead_slope"])
        if e["lead_se"] > 0: ser.append(sa / e["lead_se"])
    else:
        lead_absent += 1
        if not ed[s]["lead_rsid"].startswith("rs"): lead_absent_norsid += 1
def med(x):
    x = sorted(x); n = len(x)
    return None if n == 0 else (x[n // 2] if n % 2 else (x[n // 2 - 1] + x[n // 2]) / 2)
def pear(a, b):
    n = len(a)
    if n < 3: return None
    ma, mb = sum(a) / n, sum(b) / n
    cov = sum((x - ma) * (y - mb) for x, y in zip(a, b))
    va = sum((x - ma) ** 2 for x in a); vb = sum((y - mb) ** 2 for y in b)
    return cov / math.sqrt(va * vb)
nlf = len(dlp)
rows_per_var = [counts[s] / ed[s]["num_var"] for s in ed_found if ed[s]["num_var"] > 0]
res["posctrl_B"] = dict(edsite_sites=len(ed_sites), found_in_allpairs=len(ed_found),
                        allpairs_sites_not_in_edsite=len(set(counts) - ed_sites),
                        lead_variant_found=len(lead_found), lead_same_p_rel1e4=lead_match,
                        lead_found_but_edsite_slope_missing=n_degenerate,
                        lead_variant_absent=lead_absent,
                        lead_variant_absent_no_rsid=lead_absent_norsid,
                        lead_median_dlog10p_allpairs_minus_edsite=med(dlp),
                        lead_frac_allpairs_weaker=(sum(d > 0 for d in dlp) / nlf) if nlf else None,
                        lead_slope_sign_agree=(sgn / len(sl_a)) if sl_a else None,
                        lead_slope_pearson=pear(sl_a, sl_e),
                        lead_median_se_ratio_allpairs_over_edsite=med(ser),
                        median_allpairs_rows_over_edsite_num_var=med(rows_per_var))
res["signif_sites"] = dict(n=len(sig_sites), found_in_allpairs=len(sig_sites & set(counts)))

# ---------- 4. missing hit sites ----------
bychr = defaultdict(list)
for s in counts:
    c, pos = s.rsplit("_", 1); bychr[c].append(int(pos))
for c in bychr: bychr[c].sort()
def nearest(s):
    c, pos = s.rsplit("_", 1); pos = int(pos); L = bychr.get(c, [])
    if not L: return None
    i = bisect.bisect_left(L, pos)
    return min(abs(L[j] - pos) for j in (i - 1, i) if 0 <= j < len(L))
rows = []
nmiss = nmiss_pm1 = 0
for s in hits:
    c, pos = s.rsplit("_", 1); pos = int(pos)
    exact = s in counts
    pm1 = (f"{c}_{pos+1}" in counts) or (f"{c}_{pos-1}" in counts)
    if not exact:
        nmiss += 1; nmiss_pm1 += (not pm1)
    e = ed.get(s, {})
    rows.append([s, "present" if exact else "missing", str(counts.get(s, 0)),
                 "yes" if s in cache_present else "no", "yes" if pm1 else "no",
                 "0" if exact else str(nearest(s)),
                 "yes" if s in ed else "no", "yes" if s in sig_sites else "no",
                 str(e.get("num_var", "")), str(e.get("true_df", "")),
                 str(e.get("ma_samples", "")), str(e.get("qval", ""))])
with open(os.path.join(OUT, f"{T}_hitsite_status.tsv"), "w", newline="\n") as f:
    f.write("editing_site\tallpairs_status\tallpairs_rows\tin_july_cache\tpm1bp_site_present\t"
            "nearest_allpairs_site_bp\tin_edsite\tin_signif_pairs\t"
            "num_var\ttrue_df\tma_samples\tqval\n")
    for r in rows: f.write("\t".join(r) + "\n")
res["hits"] = dict(n=len(hits), present=len(hits) - nmiss, missing=nmiss,
                   missing_and_no_pm1=nmiss_pm1,
                   newly_found_vs_july=sorted(s for s in hits if s in counts and s not in cache_present),
                   july_present_now_missing=sorted(s for s in cache_present if s not in counts))

A = set(counts)
with gzip.open(os.path.join(OUT, f"{T}_edsite_coverage.tsv.gz"), "wt", newline="\n") as f:
    f.write("editing_site\tin_allpairs\tallpairs_rows\tin_signif\t"
            "num_var\ttrue_df\tma_samples\tmaf\tqval\n")
    for s, d in ed.items():
        f.write("\t".join([s, "1" if s in A else "0", str(counts.get(s, 0)),
                           "1" if s in sig_sites else "0",
                           str(d["num_var"]), str(d["true_df"]), str(d["ma_samples"]),
                           str(d["maf"]), str(d["qval"])]) + "\n")
json.dump(res, open(J + ".tmp", "w"), indent=1)
os.replace(J + ".tmp", J)
say("DONE " + json.dumps({k: res[k] for k in ("rows", "sites_in_allpairs", "hits", "posctrl_A",
                                               "posctrl_B")})[:1500])
