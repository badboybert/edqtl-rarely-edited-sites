# Author: Bertrand Chin-Ming Tan
# Addition 4 (PLAN.md 23:30, approved with the all-reads file as the only source): depth at every entering site of four tissues,
# read once per sample from recount3 GTEx v8 .ALL.bw by byte ranges (recount-opendata.s3.amazonaws.com only).
# Resumable: one checkpoint per sample (depth/<Tissue>/<SAMPID>.npy); finished samples are skipped. Progress line every 25 samples.
# Run: python -X utf8 -I -u results/phase4/t12/addition4/10_fetch.py
import os, sys, gzip, json, tarfile, time, threading, urllib.request
import numpy as np
from concurrent.futures import ThreadPoolExecutor, as_completed
HERE = os.path.dirname(os.path.abspath(__file__)); T = os.path.abspath(os.path.join(HERE, "..")); ROOT = os.path.abspath(os.path.join(T, "..", "..", ".."))
sys.path.insert(0, HERE); import bw as B
TIS = {"Adipose-Subcutaneous": "ADIPOSE_TISSUE", "Pancreas": "PANCREAS", "Heart-Atrial-Appendage": "HEART", "Whole-Blood": "BLOOD"}
BASE = "/recount3/release/human/data_sources/gtex"; NTHREAD = 8
LOG = open(os.path.join(HERE, "10_fetch.log"), "a", encoding="utf-8"); LK = threading.Lock()
def say(*a):
    s = time.strftime("%Y-%m-%d %H:%M:%S ") + " ".join(str(x) for x in a)
    with LK: print(s, flush=True); LOG.write(s + "\n"); LOG.flush()
mt = tarfile.open(os.path.join(ROOT, "data", "edqtl", "phenotype_matrices.SUBSET-editing-levels-only.DO-NOT-USE-for-presence-absence.tar"))
PROBE = {x["sample"]: x["recount3_depth_at_site"] for x in json.load(open(os.path.join(T, "coverage_probe", "probe_recount3.json")))["ten_samples"]}
tl = threading.local()
def conn():
    if not hasattr(tl, "c"): tl.c = B.Conn()
    return tl.c
def one(tissue, proj, sid, ext, sites, out):
    c = conn(); n0, b0 = c.nreq, c.nbytes
    w = B.open_bw(c, "%s/base_sums/%s/%s/%s/gtex.base_sums.%s_%s.ALL.bw" % (BASE, proj[-2:], proj, sid[-2:], proj, ext))
    d = B.read_depths(c, w, sites); assert len(d) == len(sites) and (d >= 0).all()
    np.save(out + ".tmp.npy", d); os.replace(out + ".tmp.npy", out)
    return sid, c.nreq - n0, c.nbytes - b0
summary = {}
for tissue, proj in TIS.items():
    od = os.path.join(HERE, "depth", tissue); os.makedirs(od, exist_ok=True)
    sites = []; ids = []
    with open(os.path.join(T, "run", "ext", tissue + ".sites.tsv"), encoding="utf-8") as f:
        h = f.readline().rstrip("\n").split("\t"); ix = {c: i for i, c in enumerate(h)}
        for ln in f:
            p = ln.rstrip("\n").split("\t")
            if p[ix["host_sa"]] and p[ix["host_sa_eqtl_slope"]] and p[ix["in_matrix"]] == "1":
                c_, pos = p[ix["site"]].split("_"); sites.append((c_, int(pos) - 1)); ids.append(p[ix["site"]])
    open(os.path.join(od, "_sites.txt"), "w", encoding="utf-8", newline="\n").write("\n".join(ids) + "\n")
    cols = gzip.open(mt.extractfile(tissue + ".20cov.60samps.txt.gz"), "rt").readline().rstrip("\n").split("\t")[1:]
    md = gzip.open(urllib.request.urlopen("https://recount-opendata.s3.amazonaws.com%s/metadata/%s/%s/gtex.gtex.%s.MD.gz" % (BASE, proj[-2:], proj, proj), timeout=120), "rt").read().split("\n")
    hh = md[0].split("\t"); rc = {}
    for x in md[1:]:
        if x:
            r = dict(zip(hh, x.split("\t"))); rc.setdefault(r["SAMPID"], []).append(r["external_id"])
    miss = [c for c in cols if c not in rc]; dup = [c for c in cols if c in rc and len(rc[c]) > 1]
    say(tissue, "sites", len(sites), "matrix samples", len(cols), "without a recount3 file", len(miss), "with more than one recount3 id", len(dup))
    if len(miss) > 0.02 * len(cols): raise SystemExit("more than 2%% of %s samples lack a recount3 file: stop and report" % tissue)
    todo = [c for c in cols if c in rc and not os.path.exists(os.path.join(od, c + ".npy"))]
    say(tissue, "to fetch", len(todo), "already done", len(cols) - len(miss) - len(todo)); t0 = time.time(); done = 0; fail = []
    with ThreadPoolExecutor(max_workers=NTHREAD) as ex:
        futs = {ex.submit(one, tissue, proj, c, sorted(rc[c])[0], sites, os.path.join(od, c + ".npy")): c for c in todo}
        for f in as_completed(futs):
            try:
                sid, nr, nb = f.result(); done += 1
                if done % 25 == 0: say(tissue, "fetched %d/%d" % (done, len(todo)), "elapsed min %.1f" % ((time.time() - t0) / 60), "last: requests", nr, "MB %.1f" % (nb / 1e6))
            except Exception as e:
                fail.append(futs[f]); say(tissue, "FAILED", futs[f], repr(e)[:200])
    # verification of the checkpoints
    ok = 0
    for c in cols:
        fp = os.path.join(od, c + ".npy")
        if os.path.exists(fp):
            d = np.load(fp); assert len(d) == len(sites) and (d >= 0).all(), fp; ok += 1
            if tissue == "Adipose-Subcutaneous" and c in PROBE: assert float(d[ids.index("chr16_3678761")]) == PROBE[c], ("probe mismatch", c)
    summary[tissue] = dict(sites=len(sites), matrix_samples=len(cols), no_recount3_file=miss, more_than_one_id=len(dup), checkpoints=ok, failed=fail)
    say(tissue, "checkpoints verified", ok, "failed this pass", len(fail))
json.dump(summary, open(os.path.join(HERE, "fetch_summary.json"), "w"), indent=1)
say("DONE" if all(not v["failed"] and v["checkpoints"] == v["matrix_samples"] - len(v["no_recount3_file"]) for v in summary.values()) else "INCOMPLETE: rerun to resume")
