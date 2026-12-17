#!/usr/bin/env python
"""P2.3(b) step b4 (fix round 1) - audit of the GWAS side of the (ii) kidney-eQTL vs eGFR/BUN windows.

For each locus x outcome (eGFR CKDGen GCST008059, BUN Wuttke 2019 EA; both GRCh37 per step 00):
  * the (ii) coloc window = GRCh38 editing site +/-1 Mb; retained = GWAS rows mapped to GRCh38 by step b1
    (gwas_harm.tsv: GRCh37 chr+pos+allele set == GTEx v8 lookup b37 ID);
  * the same window in GRCh37 = [min, max] GRCh37 position of the retained rows; every raw GWAS row (step 01
    region extract) inside that GRCh37 span that is NOT retained is classified: position absent from the GTEx
    lookup / position present but allele set differs / other (duplicate, se or maf filter);
  * min P retained (lead) and min P among unretained rows (best dropped variant).
Why it matters: the coloc merge is kidney eQTL (QTD000261) x GWAS on the GRCh38 ID; every QTD000261 variant is
in the GTEx lookup (b1_summary.json QTD000261_variants_not_in_GTEx_lookup), so an unmapped GWAS row can never
enter the intersection - the drop cannot change nSNP or H0-H4 of a (ii) pair. Reported anyway (verifier minor).
Also reports the GWAS minimum P in each window (the strength of the outcome signal the coloc can see).
Output: results/phase2/p23_kidney/gwas_window_audit.tsv     Run: python -I scripts/39_p23_kidney_b4_gwas_window_audit.py
"""
import json
import pandas as pd

ROOT = __import__("os").environ.get("EDQTL_ROOT", ".")
OUT = f"{ROOT}/results/phase2/p23_kidney"
EX, CI = f"{OUT}/extract", f"{OUT}/coloc_inputs"
SITES = {"CELA2B": ("chr1", 15490612), "ALDOA": ("chr16", 30068553), "DNASE1": ("chr16", 3678761), "RABGEF1": ("chr7", 66740097)}

b1 = json.load(open(f"{CI}/b1_summary.json"))
assert b1["QTD000261_variants_not_in_GTEx_lookup"] == 0
gh = pd.read_csv(f"{CI}/gwas_harm.tsv", sep="\t", dtype={"rsid": str})
lk = pd.read_csv(f"{EX}/gtex_lookup_regions.tsv", sep="\t", dtype=str, keep_default_na=False,
                 usecols=["variant_id", "variant_id_b37"])
lk = lk[lk.variant_id_b37 != "NA"]
lk["b38"] = lk.variant_id.str.replace("_b38", "", regex=False)
lk["chr37"] = lk.variant_id_b37.str.split("_").str[0]
lk["pos37"] = lk.variant_id_b37.str.split("_").str[1].astype(int)
lk["aset"] = [frozenset(x.split("_")[2:4]) for x in lk.variant_id_b37]
pos37_of_b38 = dict(zip(lk.b38, lk.pos37))
lkpos = set(zip(lk.chr37, lk.pos37))
lkpa = set(zip(lk.chr37, lk.pos37, lk.aset))
rows = []
for oc in ("eGFR", "BUN"):
    raw = pd.read_csv(f"{EX}/gwas_{oc}_regions.tsv", sep="\t", dtype={"Chr": str})
    raw.columns = ["chr37", "pos37", "rsid", "a1", "a2", "freq1", "beta", "se", "p", "n"]
    raw["aset"] = [frozenset((a.upper(), b.upper())) for a, b in zip(raw.a1, raw.a2)]
    g = gh[gh.outcome == oc].copy()
    g["chr38"] = g.b38.str.split("_").str[0]
    g["pos38"] = g.b38.str.split("_").str[1].astype(int)
    for loc, (c, p) in SITES.items():
        w = g[(g.chr38 == c) & ((g.pos38 - p).abs() <= 1_000_000)].copy()
        w["pos37"] = w.b38.map(pos37_of_b38)
        assert w.pos37.notna().all()
        c37 = c.replace("chr", "")
        lo, hi = int(w.pos37.min()), int(w.pos37.max())
        r = raw[(raw.chr37 == c37) & raw.pos37.between(lo, hi)].copy()
        key_ret = set(zip(w.rsid.astype(str), w.pos37.astype(int)))
        r["retained"] = [(a, int(b)) in key_ret for a, b in zip(r.rsid.astype(str), r.pos37)]
        u = r[~r.retained].copy()
        u["reason"] = ["position absent from GTEx v8 lookup" if (c37, int(q)) not in lkpos else
                       ("allele set differs from GTEx lookup" if (c37, int(q), s) not in lkpa else "other (duplicate / se or maf filter)")
                       for q, s in zip(u.pos37, u.aset)]
        best_u = u.loc[u.p.idxmin()] if len(u) else None
        lead = w.loc[w.p.idxmin()]
        rows.append(dict(locus=loc, outcome=oc, window_GRCh38=f"{c}:{p - 1_000_000}-{p + 1_000_000}", span_GRCh37=f"{c37}:{lo}-{hi}",
                         n_raw_in_span=len(r), n_retained=int(r.retained.sum()), n_retained_gwas_harm=len(w),
                         n_unretained=len(u), pct_unretained=round(100 * len(u) / len(r), 2),
                         n_pos_absent_from_lookup=int((u.reason == "position absent from GTEx v8 lookup").sum()) if len(u) else 0,
                         n_allele_set_differs=int((u.reason == "allele set differs from GTEx lookup").sum()) if len(u) else 0,
                         n_other=int((u.reason == "other (duplicate / se or maf filter)").sum()) if len(u) else 0,
                         lead_retained_rsid=lead.rsid, lead_retained_p=lead.p,
                         best_unretained_rsid=best_u.rsid if best_u is not None else "", best_unretained_p=best_u.p if best_u is not None else "",
                         best_unretained_reason=best_u.reason if best_u is not None else "",
                         effect_on_ii_coloc="none: unretained rows have no GRCh38 ID in the GTEx lookup, and every QTD000261 "
                                            "variant is in the lookup, so they cannot enter the kidney-eQTL x GWAS intersection"))
A = pd.DataFrame(rows)
assert (A.n_retained == A.n_retained_gwas_harm).all(), A[["locus", "outcome", "n_retained", "n_retained_gwas_harm"]]
A.to_csv(f"{OUT}/gwas_window_audit.tsv", sep="\t", index=False)
print(A.drop(columns=["effect_on_ii_coloc"]).to_string())
