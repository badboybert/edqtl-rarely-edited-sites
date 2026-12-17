"""P2.2 step 3 - Ensembl REST fetches (all cached as raw JSON in data/phase2_downloads/p22_ensembl_rest/, MANIFEST.jsonl).

  a) release/software info for both servers (GRCh38 rest.ensembl.org, GRCh37 grch37.rest.ensembl.org)
  b) /variation/human on both servers for every lead + proxy (r2>=0.6) + 4 build-anchor rsIDs   -> positions, alleles, synonyms
  c) /vep/human/id (GRCh38) for the same set, all transcript consequences kept
  d) /overlap/region genes at each editing site (GRCh38), /lookup/id for every gene that matters, HGNC REST aliases
Writes results/phase2/p22_coding/ensembl_release_info.json, ensembl_fetch_summary.json
Integrity: each response checked against Content-Length when sent and parsed as JSON; sha256 + bytes in MANIFEST.jsonl.
"""
import importlib.util
import json
import pathlib

import pandas as pd

spec = importlib.util.spec_from_file_location("c", pathlib.Path(__file__).with_name("38_p22_coding_common.py"))
C = importlib.util.module_from_spec(spec)
spec.loader.exec_module(C)
log = C.Logger("03_ensembl_fetch")

ANCHORS = ["rs738409", "rs429358", "rs7903146", "rs1260326"]  # build anchors (positions checked against Ensembl live)
ld = pd.read_csv(C.OUT / "ld_pairs.tsv", sep="\t", dtype={"chr": str})
u = pd.read_csv(C.OUT / "variants_unique.tsv", sep="\t", dtype=str, keep_default_na=False)
ids = sorted(set(ld.proxy) | set(ld.lead) | set(u.variant) | set(ANCHORS))
log(f"variants to annotate: {len(ids)} (leads {len(u)}, proxies/leads in LD set {ld.proxy.nunique()}, anchors {len(ANCHORS)})")

# a) release info
info = {}
for nm, srv in (("grch38", C.REST38), ("grch37", C.REST37)):
    info[nm] = {"server": srv,
                "software": C.rest(f"{srv}/info/software", tag="info", log=log),
                "data": C.rest(f"{srv}/info/data", tag="info", log=log),
                "rest": C.rest(f"{srv}/info/rest", tag="info", log=log),
                "assembly": C.rest(f"{srv}/info/assembly/homo_sapiens?bands=0", tag="info", log=log)}
    a = info[nm]["assembly"]
    log(f"{nm}: software={info[nm]['software']} data={info[nm]['data']} assembly={a.get('assembly_name')} ({a.get('assembly_date')}) rest={info[nm]['rest']}")
(C.OUT / "ensembl_release_info.json").write_text(json.dumps(info, indent=1))

# b) variation both builds
v38, f38 = C.ensembl_variation(ids, C.REST38, log)
v37, f37 = C.ensembl_variation(ids, C.REST37, log)
log(f"variation GRCh38: {len(v38)}/{len(ids)} returned; failed={f38}")
log(f"variation GRCh37: {len(v37)}/{len(ids)} returned; failed={f37}")

# c) VEP
vep, fv = C.ensembl_vep(ids, log)
nrec = sum(len(x) for x in vep.values())
log(f"VEP: {len(vep)}/{len(ids)} ids with >=1 record; total records={nrec}; failed={fv}")
dup = [k for k, v in vep.items() if len(v) > 1]
log(f"VEP ids with >1 record: {len(dup)} {dup[:10]}")

# d) genes: host genes, editing-site overlaps, every gene named in a PA/splice consequence
genes = set()
for k, recs in vep.items():
    for r in recs:
        for tc in r.get("transcript_consequences", []):
            if set(tc["consequence_terms"]) & (C.PA_TERMS | C.SPLICE_CANON | C.SPLICE_NEAR):
                genes.add(tc["gene_id"])
# FIX R1: every in-scope record (all registry records of the four genes), not just the 4 headline sites
rs_ = pd.read_csv(C.OUT / "records_in_scope.tsv", sep="\t", dtype=str, keep_default_na=False)
genes |= {e for e in rs_.ensg if e}                      # registry ENSG ids (blank for some DNASE1 records -> skipped)
genes |= {"ENSG00000154710"}  # canonical RABGEF1 (registry carries ENSG00000284461)
site_overlap = {}
sites = sorted(set(rs_.editing_site))
cb = pd.read_csv(C.REG / "core_bridges.tsv", sep="\t", dtype=str, keep_default_na=False)
sites += sorted(set(cb.mr_rep_site) - set(sites))
for s in sites:
    chrom, pos = s.replace("chr", "").split("_")
    ov = C.rest(f"{C.REST38}/overlap/region/human/{chrom}:{pos}-{pos}?feature=gene", tag="overlap", log=log)
    site_overlap[s] = [{"id": g["id"], "symbol": g.get("external_name"), "biotype": g["biotype"], "strand": g["strand"],
                        "start": g["start"], "end": g["end"], "description": g.get("description")} for g in ov]
    genes |= {g["id"] for g in ov}
    log(f"overlap {s}: " + "; ".join(f"{g['id']}={g.get('external_name')}({g['strand']:+d},{g['biotype']})" for g in ov))
(C.OUT / "editing_site_gene_overlap.json").write_text(json.dumps(site_overlap, indent=1))

genes = sorted(genes)
lk, fl = C._post_split(f"{C.REST38}/lookup/id", genes, {"expand": 0}, "lookup", log)
log(f"gene lookup: {len(lk or {})}/{len(genes)}; failed={fl}")
hg = {}
for gid, rec in (lk or {}).items():
    sym = rec.get("display_name")
    try:
        h = C.rest(f"https://rest.genenames.org/fetch/ensembl_gene_id/{gid}", tag="hgnc", log=log)
        docs = h["response"]["docs"]
    except Exception as e:
        docs = []
        log(f"  HGNC fetch failed for {gid}: {e}")
    hg[gid] = docs[0] if docs else None
(C.OUT / "gene_info_raw.json").write_text(json.dumps({"ensembl_lookup": lk, "hgnc": hg}, indent=1))
summ = {"n_ids": len(ids), "variation38_failed": f38, "variation37_failed": f37, "vep_failed": fv,
        "n_genes": len(genes), "manifest_lines": sum(1 for _ in open(C.MANIFEST, encoding="utf-8"))}
(C.OUT / "ensembl_fetch_summary.json").write_text(json.dumps(summ, indent=1))
log(f"done {summ}")
