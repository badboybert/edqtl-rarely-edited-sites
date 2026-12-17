# Author: Bertrand Chin-Ming Tan
# Addition 4 pre-check (before the plan is fixed). Loads depth ONLY at the TRAP1 site in the ten probe samples (ALL file: must equal
# the probe values; UNIQUE file: can it be read the same way). For timing it reads headers and indexes only and counts the
# requests a full read of the tissue's sites would need, without fetching any data block.
import os, sys, json, time, glob
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bw as B
HERE = os.path.dirname(os.path.abspath(__file__)); T = os.path.abspath(os.path.join(HERE, ".."))
P = json.load(open(os.path.join(T, "coverage_probe", "probe_recount3.json")))["ten_samples"]
def path(proj, sid, kind): return "/recount3/release/human/data_sources/gtex/base_sums/%s/%s/%s/gtex.base_sums.%s_%s.1.%s.bw" % (proj[-2:], proj, sid[-2:], proj, sid, kind)
# sites of the tissue's entering pairs (ids only; no slopes are needed for the timing)
sites = []
with open(os.path.join(T, "run", "ext", "Adipose-Subcutaneous.sites.tsv"), encoding="utf-8") as f:
    h = f.readline().rstrip("\n").split("\t"); ix = {c: i for i, c in enumerate(h)}
    for ln in f:
        p = ln.rstrip("\n").split("\t")
        if p[ix["host_sa"]] and p[ix["host_sa_eqtl_slope"]] and p[ix["in_matrix"]] == "1":
            c, pos = p[ix["site"]].split("_"); sites.append((c, int(pos) - 1))
c = B.Conn(); out = []; tr = [("chr16", 3678760)]
for x in P:
    row = dict(sample=x["sample"], probe_ALL=x["recount3_depth_at_site"])
    for kind in ["ALL", "UNIQUE"]:
        t0 = time.time(); n0 = c.nreq; b0 = c.nbytes
        try:
            w = B.open_bw(c, path("ADIPOSE_TISSUE", x["sample"], kind)); d = float(B.read_depths(c, w, tr)[0])
            bl = B.blocks_for(w, sites); rg = B.ranges(w, bl)
            row[kind] = d; row[kind + "_index_bytes"] = w["index_bytes"]; row[kind + "_file_bytes"] = c.size(w["path"]); row[kind + "_blocks_for_all_sites"] = len(bl)
            row[kind + "_requests_for_all_sites"] = len(rg); row[kind + "_bytes_for_all_sites"] = sum(r[1] for r in rg)
            row[kind + "_open_seconds"] = round(time.time() - t0, 2); row[kind + "_open_requests"] = c.nreq - n0; row[kind + "_open_bytes"] = c.nbytes - b0
        except Exception as e: row[kind] = "FAILED: %s" % e
    out.append(row); print(row, flush=True)
# latency of a small request on a kept-alive connection
t0 = time.time()
for i in range(20): c.get(path("ADIPOSE_TISSUE", P[0]["sample"], "UNIQUE"), 1000 * i, 4096)
lat = (time.time() - t0) / 20
R = dict(samples=out, n_sites_adipose_subcutaneous=len(sites), seconds_per_small_request_keepalive=round(lat, 3),
         all_reader_equals_probe=all(r["ALL"] == r["probe_ALL"] for r in out), unique_readable=all(isinstance(r["UNIQUE"], float) for r in out))
json.dump(R, open(os.path.join(HERE, "precheck.json"), "w"), indent=1)
print({k: v for k, v in R.items() if k != "samples"})
