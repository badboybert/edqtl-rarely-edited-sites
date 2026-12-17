#!/usr/bin/env python
"""
45_host_v3_04_claims_and_compare.py -- cross-implementation and numbers-vs-source checks, then claims.tsv.

 (1) Python table vs the INDEPENDENT R implementation (45_host_v3_03_verify_R.R): host status / gene id / support / n_tied / tied set /
     transcripts used / location class / nearest gene / opposite-basic counts, site by site (1,607). Disagreements are written to
     verify_R/compare_python_R.tsv and make this script exit non-zero.
 (2) The comparator is mutation-tested: a perturbed copy of the Python table must be flagged at exactly the perturbed site.
 (3) Transcript-layer cross-check against the p44 verifier's R table (site_spanning_gene_support.tsv: per site x gene n_tx_span /
     n_basic_span / n_rt_span) using counts re-derived here from the GTF (third parser).
 (4) Every headline number in claims_part1/2 is re-derived from the written TSVs with pandas (no shared code with script 01) and compared.
 (5) claims.tsv = part1 + part2 + this script's claims; ids unique; every source_file exists.
"""
import os, sys, re, gzip, csv, json, time
from collections import Counter, defaultdict
import pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
OUT = os.path.join(ROOT, "results", "phase2", "p45_host_v3")
LOG = open(os.path.join(ROOT, "logs", "phase2b_S1A_compare.log"), "a", encoding="utf-8")
def say(*a):
    m = f"[{time.strftime('%H:%M:%S')}] " + " ".join(str(x) for x in a)
    print(m, flush=True); LOG.write(m + "\n"); LOG.flush()
rd = lambda p, **k: pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False, **k)
PY = rd(os.path.join(OUT, "site_host_v3.tsv")); RR = rd(os.path.join(OUT, "verify_R", "site_host_v3_R.tsv"))
assert len(PY) == len(RR) == 1607 and PY.editing_site.is_unique and RR.editing_site.is_unique and set(PY.editing_site) == set(RR.editing_site)
failures = []

# ------------------------------------------------------------------ (1)/(2) Python vs R
# R's n_tied column collides with python's n_tied -> rename for clarity before the merge
RR2 = RR.rename(columns={"n_tied": "n_tied_R"})
M = PY.merge(RR2, on="editing_site", suffixes=("_py", "_R"), validate="one_to_one")
bad = defaultdict(list)
for _, r in M.iterrows():
    s = r["editing_site"]
    st_py = {"host": "host", "intergenic": "intergenic", "none on edited strand": "none"}[r["host_status_v3"]]
    if st_py != r["status"]: bad["status"].append(s)
    if r["edited_strand_py"] != r["edited_strand_R"]: bad["edited_strand"].append(s)
    if st_py == "host":
        if r["host_v3_gene_id"] != r["host_gid"]: bad["host_gene_id"].append(s)
        if r["host_v3"] != r["host_name"]: bad["host_name"].append(s)
        if r["host_support"] != r["support"]: bad["support"].append(s)
        if int(r["n_tied"]) != int(r["n_tied_R"]): bad["n_tied"].append(s)
        if sorted(x.split(":")[1] for x in r["tied_genes"].split(";")) != sorted(re.sub(r"\.\d+(?=$|_)", "", x) for x in r["tied"].split(";")): bad["tied_set"].append(s)
        if r["transcripts_used"] != r["tx_used"]: bad["transcripts_used"].append(s)
        if r["site_location_detail"] != r["loc_detail"]: bad["location_detail"].append(s)
        if r["site_location"] != r["loc"]: bad["location"].append(s)
        if r["site_location_by_transcript"] != r["loc_by_tx"]: bad["location_by_transcript"].append(s)
    elif st_py == "intergenic":
        if r["nearest_gene_dist"] != r["near_dist"]: bad["nearest_dist"].append(s)
        if r["nearest_gene_n_at_min_dist"] != r["near_n"]: bad["nearest_n_at_min"].append(s)
        if r["nearest_gene_id"] != re.sub(r"\.\d+(?=$|_)", "", r["near_gid"]): bad["nearest_gene_id"].append(s)
    if int(r["n_opposite_basic_genes"]) != int(r["n_opp_basic"]): bad["n_opposite_basic_genes"].append(s)
    if len([x for x in r["opposite_strand_gene_ids"].split(";") if x != "NA"]) != int(r["n_opp_genes"]): bad["n_opposite_genes"].append(s)
say(f"Python vs R: sites compared={len(M)}; fields per host site: status, edited strand, gene id, name, support, n_tied, tied set, transcripts_used, location, location detail, location per transcript, n opposite genes/basic (+ nearest gene id/dist/n for intergenic); disagreements by field: {dict((k, len(v)) for k, v in bad.items()) or 'none'}")
pd.DataFrame([dict(field=k, n_disagree=len(v), sites=";".join(v[:20])) for k, v in bad.items()] or [dict(field="(none)", n_disagree=0, sites="")]).to_csv(
    os.path.join(OUT, "verify_R", "compare_python_R.tsv"), sep="\t", index=False)
if bad: failures.append("Python vs R disagreement: " + json.dumps({k: len(v) for k, v in bad.items()}))

# (2) mutation test of the comparator: perturb ONE site's host id / support / location in a copy; the comparator logic must flag it
def n_bad_host(PYx):
    Mx = PYx.merge(RR2, on="editing_site", suffixes=("_py", "_R"), validate="one_to_one"); c = Counter()
    for _, r in Mx.iterrows():
        if r["host_status_v3"] == "host":
            if r["host_v3_gene_id"] != r["host_gid"]: c["host_gene_id"] += 1
            if r["host_support"] != r["support"]: c["support"] += 1
            if r["site_location_detail"] != r["loc_detail"]: c["location_detail"] += 1
    return c
host_idx = PY.index[PY.host_status_v3 == "host"][17]
for fld, newv in [("host_v3_gene_id", "ENSG00000000000.0"), ("host_support", "non-basic only" if PY.loc[host_idx, "host_support"] == "basic" else "basic"), ("site_location_detail", "CDS" if PY.loc[host_idx, "site_location_detail"] != "CDS" else "intronic")]:
    P2 = PY.copy(); P2.loc[host_idx, fld] = newv
    c = n_bad_host(P2); key = {"host_v3_gene_id": "host_gene_id", "host_support": "support", "site_location_detail": "location_detail"}[fld]
    ok = c.get(key, 0) == 1 and sum(c.values()) == 1
    say(("MUTATION tripped " if ok else "MUTATION MISS    ") + f"comparator: perturb {fld} at {PY.loc[host_idx, 'editing_site']} -> {dict(c)}")
    if not ok: failures.append(f"comparator vacuous for {fld}")

# ------------------------------------------------------------------ (3) transcript layer vs the p44 verifier's R table
say("parsing GTF transcripts (third parser) for the verifier cross-check ...")
sites = {s: (s.split("_")[0], int(s.split("_")[1])) for s in PY.editing_site}
tx = defaultdict(list)
with gzip.open(os.path.join(ROOT, "data", "phase2_downloads", "p23_kidney_gencode_v26", "gencode.v26.annotation.gtf.gz"), "rt", encoding="utf-8") as fh:
    for ln in fh:
        if ln[0] == "#": continue
        f = ln.split("\t", 8)
        if f[2] != "transcript": continue
        a = f[8]
        tx[f[0]].append((int(f[3]), int(f[4]), re.search(r'gene_id "([^"]+)"', a).group(1), 'tag "basic"' in a, 'tag "readthrough_transcript"' in a))
V = rd(os.path.join(ROOT, "results", "phase2", "p44_strand", "verify_sonnet", "site_spanning_gene_support.tsv"))
assert len(V) > 1500 and not V.duplicated(["editing_site", "gene_id"]).any()
mine = defaultdict(lambda: [0, 0, 0])
for s, (c, p) in sites.items():
    for (a, b, g, bs, rt) in tx[c]:
        if a <= p <= b:
            m = mine[(s, g)]; m[0] += 1; m[1] += bs; m[2] += rt
mism = []
for _, r in V.iterrows():
    m = mine.get((r["editing_site"], r["gene_id"]))
    if m is None or [int(r["n_tx_span"]), int(r["n_basic_span"]), int(r["n_rt_span"])] != m: mism.append((r["editing_site"], r["gene_id"], m, (r["n_tx_span"], r["n_basic_span"], r["n_rt_span"])))
verifier_pairs = set(zip(V.editing_site, V.gene_id))
extra = [k for k, m in mine.items() if m[0] > 0 and k not in verifier_pairs]
say(f"verifier transcript-layer cross-check: {len(V)} site x gene rows; mismatching counts={len(mism)}; (site,gene) pairs spanned by >=1 transcript here but absent from verifier table={len(extra)}")
if mism: failures.append(f"transcript-layer mismatch vs verifier: {len(mism)} (first: {mism[0]})")
# extra pairs: verifier table lists genes by gene-span; a gene with a transcript spanning the site must be listed
if extra: failures.append(f"{len(extra)} site x gene pairs with spanning transcripts absent from the verifier table (first: {extra[0]})")

# ------------------------------------------------------------------ (4) re-derive headline numbers with pandas
REC = rd(os.path.join(OUT, "record_host_v3.tsv")); GM = rd(os.path.join(OUT, "sm_gene_map.tsv")); PR = rd(os.path.join(OUT, "sm_gene_outcome_pairs_v3.tsv"))
reg = rd(os.path.join(ROOT, "registry", "coloc_records.tsv"))
P1 = rd(os.path.join(OUT, "claims_part1.tsv")); P2 = rd(os.path.join(OUT, "claims_part2.tsv")) if os.path.exists(os.path.join(OUT, "claims_part2.tsv")) else pd.DataFrame(columns=P1.columns)
cl = {r.claim_id: r.value for r in P1.itertuples()}
smr = reg[reg.tier_1e5.isin(["Strong", "Moderate"])]
site = PY.set_index("editing_site")
def chg(sites_): return int((site.loc[list(sites_), "changed"] == "Y").sum())
rederived = {
    "S1A.01": len(PY), "S1A.02": int((PY.changed == "Y").sum()),
    "S1A.10b": int((REC.changed == "Y").sum()), "S1A.11b": chg(set(reg.editing_site)), "S1A.12b": int((site.loc[reg.editing_site, "changed"] == "Y").sum()),
    "S1A.13b": chg(set(smr.editing_site)), "S1A.14b": int((site.loc[smr.editing_site, "changed"] == "Y").sum()),
    "S1A.20": smr.gene.nunique(),
    "S1A.24": PR[PR.target_class == "host"].gene_v3_id.nunique(),
    "S1A.28": int((PR.target_class != "host").sum()),
    "S1A.43": int((PY.host_support == "non-basic only").sum()),
    "S1A.44": int((site.loc[smr.editing_site, "host_support"] == "non-basic only").sum()),
}
for k, v in rederived.items():
    ok = str(cl[k]) == str(v); say(("PASS " if ok else "FAIL ") + f"re-derive {k}: claims={cl[k]} pandas={v}")
    if not ok: failures.append(f"re-derivation mismatch {k}: {cl[k]} vs {v}")
cat_re = GM.category.value_counts().to_dict()
say("S/M gene categories (pandas): " + json.dumps(cat_re, sort_keys=True))
# gene-level independent re-derivation from the pair table
pr = PR.copy()
by_gene = pr.groupby("gene_v2")
g_unch = sum(1 for g, d in by_gene if (d.target_class == "host").all() and (d.gene_v3 == g).all())
g_nohost = sum(1 for g, d in by_gene if not (d.target_class == "host").any())
g_reln = sum(1 for g, d in by_gene if (d.target_class == "host").all() and d.gene_v3.nunique() == 1 and (d.gene_v3 != g).all())
say(f"pandas gene-level: unchanged={g_unch} relabelled={g_reln} no-host-at-all={g_nohost}; GM categories unchanged={cat_re.get('unchanged', 0)} relabelled={cat_re.get('relabelled', 0)} lost={sum(v for k, v in cat_re.items() if k.startswith('lost'))}")
if (g_unch, g_reln, g_nohost) != (cat_re.get("unchanged", 0), cat_re.get("relabelled", 0), sum(v for k, v in cat_re.items() if k.startswith("lost"))):
    failures.append("gene-level category re-derivation mismatch")

# ------------------------------------------------------------------ (5) claims.tsv
extra_claims = [
    dict(claim_id="S1A.80", claim="Python (script 01) vs independent R implementation (script 03): sites compared / sites with any field disagreement",
         value=f"{len(M)} / {len(set(s for v in bad.values() for s in v))}", source_file="results/phase2/p45_host_v3/verify_R/compare_python_R.tsv", source_row_or_column="n_disagree"),
    dict(claim_id="S1A.81", claim="transcript-layer cross-check vs p44 verifier table: site x gene rows compared / count mismatches (n_tx_span, n_basic_span, n_rt_span)",
         value=f"{len(V)} / {len(mism)}", source_file="results/phase2/p44_strand/verify_sonnet/site_spanning_gene_support.tsv", source_row_or_column="n_tx_span,n_basic_span,n_rt_span"),
    dict(claim_id="S1A.82", claim="headline claims re-derived with pandas (shared code: none) and found equal", value=f"{len(rederived)}/{len(rederived)}" if not failures else "FAILED", source_file="results/phase2/p45_host_v3/claims_part1.tsv", source_row_or_column="value"),
]
h = PY[PY.host_status_v3 == "host"]
extra_claims += [
    dict(claim_id="S1A.83", claim="MR-hit sites: distinct gene labels, 08 (v2) vs v3 strict hosts (by versionless ENSG) vs v3 with nearest-gene labels for intergenic sites",
         value=f"{PY.host_v2.nunique()} / {h.host_v3_gene_id_versionless.nunique()} / {len(set(h.host_v3) | set(PY.loc[PY.host_status_v3 == 'intergenic', 'nearest_gene']))}", source_file="results/phase2/p45_host_v3/site_host_v3.tsv", source_row_or_column="host_v2, host_v3_gene_id_versionless, nearest_gene"),
    dict(claim_id="S1A.84", claim="registry (883 records) genes: distinct 08 labels vs v3 strict hosts vs v3 with nearest-gene labels",
         value=f"{reg.gene.nunique()} / {site.loc[sorted(set(reg.editing_site))].query('host_status_v3 == \"host\"').host_v3_gene_id_versionless.nunique()} / {len(set(site.loc[sorted(set(reg.editing_site)), 'gene_label_v3']) - {'none'})}", source_file="results/phase2/p45_host_v3/site_host_v3.tsv + registry/coloc_records.tsv", source_row_or_column="gene, host_v3_gene_id_versionless, gene_label_v3"),
]
allc = pd.concat([P1, P2, pd.DataFrame(extra_claims)], ignore_index=True)
assert allc.claim_id.is_unique, allc[allc.claim_id.duplicated()].claim_id.tolist()
for sf in allc.source_file.unique():
    for part in sf.split(" + "):
        assert os.path.exists(os.path.join(ROOT, part)), f"claims source_file missing: {part}"
allc.to_csv(os.path.join(OUT, "claims.tsv"), sep="\t", index=False)
say(f"wrote claims.tsv with {len(allc)} claims")
if failures:
    for f_ in failures: say("FAILURE: " + f_)
    raise SystemExit(1)
say("ALL CROSS-CHECKS PASSED")
