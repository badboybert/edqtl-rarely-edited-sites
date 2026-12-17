#!/usr/bin/env python
"""Author: Bertrand Chin-Ming Tan
A6 pilot step 1: units + extraction of edQTL (GTEx all-association) and host-gene eQTL (eQTL Catalogue) rows.
Usage: python -X utf8 -I 01_extract.py units          (writes work/units.tsv, work/tests.tsv only)
       python -X utf8 -I 01_extract.py <Tissue>       (Whole-Blood | Pancreas | Artery-Aorta)
Read-only on project data. Writes only to this folder's work/. Resumable: a finished stage leaves <stage>.done.json
and is skipped on re-run. Progress lines are flushed to work/extract_<T>.log.
"""
import collections
import gzip
import json
import os
import sys
import time

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))
W = os.path.join(HERE, "work")
SIB = (__import__("os").environ.get("EDQTL_EXTERNAL", ".") + "/paper 6/analysis/data/eqtl")
TIS = {"Whole-Blood": "QTD000356", "Pancreas": "QTD000296", "Artery-Aorta": "QTD000131"}


def units():
    reg = pd.read_csv(f"{ROOT}/registry/coloc_records.tsv", sep="\t", dtype=str, keep_default_na=False)
    assert len(reg) == 883 and not reg.record_key.duplicated().any()
    lad = pd.read_csv(f"{ROOT}/results/phase4/reframe/definition_ladder_records.tsv", sep="\t", dtype=str, keep_default_na=False)
    assert len(lad) == 883
    m = reg.merge(lad[["record_key", "host", "host_v3_gene_id_versionless", "edqtl_lead_official", "linked_r1", "SM", "tier_1e5"]],
                  on="record_key", suffixes=("", "_lad"), validate="one_to_one")
    # host fields exactly as script 60_01: host = assessable == "True"; host id = host_v3_gene_id_versionless
    # (script 60_01 takes them from b5 record_linkage_883.tsv, carried into definition_ladder_records.tsv; the registry
    #  equivalents are host_status == "host" and ensg: asserted identical here)
    m["assessable"] = m.host
    assert ((m.host_status == "host") == (m.host == "True")).all()
    assert (m[m.host == "True"].ensg.str.split(".").str[0] == m[m.host == "True"].host_v3_gene_id_versionless).all()
    assert (m.tier_1e5 == m.tier_1e5_lad).all() and (m.edqtl_lead_official == m.edqtl_lead_official_lad).all()
    t = m[m.tissue.isin(TIS) & (m.assessable == "True")].copy()
    assert (t.linked_r1 != "").all() and t.host_v3_gene_id_versionless.str.match(r"^ENSG\d{11}$").all()
    g = t.groupby(["editing_site", "tissue"])
    assert (g.host_v3_gene_id_versionless.nunique() == 1).all(), "site with >1 host"
    assert (g.edqtl_lead_official.nunique() == 1).all() and (g.linked_r1.nunique() == 1).all()
    assert (t.tier_1e5.isin(["Strong", "Moderate"]).astype(str) == t.SM).all()     # SM here is the ladder file's flag
    t["SM"] = t.tier_1e5.isin(["Strong", "Moderate"])
    cols = ["record_key", "editing_site", "tissue", "outcome", "tier_1e5", "SM", "host_v3_gene_id_versionless", "gene",
            "edqtl_lead_official", "edqtl_lead_official_p", "linked_r1"]
    t[cols].to_csv(f"{W}/tests.tsv", sep="\t", index=False)
    u = g.agg(host=("host_v3_gene_id_versionless", "first"), gene=("gene", "first"), lead=("edqtl_lead_official", "first"),
              linked_r1=("linked_r1", "first"), n_tests=("record_key", "size"), any_SM=("SM", "any"),
              outcomes=("outcome", lambda s: ",".join(sorted(s))), tiers=("tier_1e5", lambda s: ",".join(s))).reset_index()
    u.to_csv(f"{W}/units.tsv", sep="\t", index=False)
    allh = m[m.assessable == "True"]
    print("tests with host (all tissues):", len(allh), "| in pilot tissues:", len(t), "| site-tissue pairs:", len(u))
    print("tests by tissue", t.groupby("tissue").size().to_dict(), "| pairs by tissue", u.groupby("tissue").size().to_dict())
    print("host genes x tissue:", u[["host", "tissue"]].drop_duplicates().shape[0])
    print("no-host tests in the three tissues:", int((m.tissue.isin(TIS) & (m.assessable != "True")).sum()))
    print("all registry tests by tissue:", m.groupby("tissue").size().to_dict())
    print("SM tests in pilot:", int(t.SM.sum()), "| pairs with any SM:", int(u.any_SM.sum()))


def extract(T):
    u = pd.read_csv(f"{W}/units.tsv", sep="\t", dtype=str)
    u = u[u.tissue == T]
    log = open(f"{W}/extract_{T}.log", "a", buffering=1)

    def say(*a):
        s = time.strftime("[%H:%M:%S] ") + " ".join(str(x) for x in a)
        print(s, flush=True)
        log.write(s + "\n")
    # ---- edQTL allpairs
    out, done = f"{W}/edqtl_{T}.tsv", f"{W}/edqtl_{T}.done.json"
    if not os.path.exists(done):
        want = set(u.editing_site)
        n = k = 0
        cnt = collections.Counter()
        src = f"{ROOT}/data/gtex_allpairs/{T}/{T}.nominal.allpairs.txt.gz"
        with gzip.open(src, "rt") as f, open(out + ".tmp", "w", newline="") as o:
            hdr = f.readline()
            assert hdr.split("\t")[0] == "gene_id", hdr
            o.write(hdr)
            for ln in f:
                n += 1
                s = ln[:ln.index("\t")]
                if s in want:
                    o.write(ln)
                    k += 1
                    cnt[s] += 1
                if n % 20_000_000 == 0:
                    say(f"edQTL {T}: {n:,} rows scanned, {k:,} kept, {len(cnt)}/{len(want)} sites seen")
        os.replace(out + ".tmp", out)
        json.dump(dict(tissue=T, src=src, src_bytes=os.path.getsize(src), rows_scanned=n, rows_kept=k, sites_wanted=len(want),
                       sites_found=len(cnt), sites_missing=sorted(want - set(cnt))), open(done, "w"), indent=1)
        say(f"edQTL {T} DONE: scanned {n:,}; kept {k:,}; sites {len(cnt)}/{len(want)}")
    else:
        say(f"edQTL {T}: already done, skipped")
    # ---- eQTL Catalogue
    out, done = f"{W}/eqtl_{T}.tsv", f"{W}/eqtl_{T}.done.json"
    if not os.path.exists(done):
        want = set(u.host)
        n = k = 0
        cnt = collections.Counter()
        an = collections.Counter()
        allgenes = set()
        src = f"{SIB}/{TIS[T]}.all.tsv.gz"
        with gzip.open(src, "rt") as f, open(out + ".tmp", "w", newline="") as o:
            hdr = f.readline()
            h = hdr.rstrip("\n").split("\t")
            assert h[:6] == ["molecular_trait_id", "chromosome", "position", "ref", "alt", "variant"] and h[16] == "gene_id" and h[13] == "an", h
            o.write(hdr)
            last = None
            for ln in f:
                n += 1
                g = ln[:15]
                if g != last:
                    allgenes.add(g)
                    last = g
                if g in want:
                    r = ln.rstrip("\n").split("\t")
                    assert r[0] == g and r[16] == g, ln      # gene-level dataset: trait id == gene id
                    o.write(ln)
                    k += 1
                    cnt[g] += 1
                    an[r[13]] += 1
                if n % 20_000_000 == 0:
                    say(f"eQTL {T}: {n:,} rows scanned, {k:,} kept, {len(cnt)}/{len(want)} genes seen")
        os.replace(out + ".tmp", out)
        json.dump(dict(tissue=T, dataset=TIS[T], src=src, src_bytes=os.path.getsize(src), rows_scanned=n, rows_kept=k,
                       genes_in_file=len(allgenes), genes_wanted=len(want), genes_found=len(cnt), genes_missing=sorted(want - set(cnt)),
                       an_max=max(int(a) for a in an) if an else None, an_distinct=len(an)), open(done, "w"), indent=1)
        say(f"eQTL {T} DONE: scanned {n:,}; kept {k:,}; host genes {len(cnt)}/{len(want)}; genes in file {len(allgenes)}")
    else:
        say(f"eQTL {T}: already done, skipped")


if __name__ == "__main__":
    os.makedirs(W, exist_ok=True)
    if sys.argv[1] == "units":
        units()
    else:
        assert sys.argv[1] in TIS
        extract(sys.argv[1])
