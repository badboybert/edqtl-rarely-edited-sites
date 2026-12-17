"""59_b5_stats_07_qtl_pairs.py - 4B5 item 5 (input): every (edQTL lead variant, ENSG) pair that is a GTEx v8 significant eQTL or sQTL pair, in each of the 9 GTEx tissues.

Author: Bertrand Chin-Ming Tan.
Lead set = unique variant_id (GRCh38) of results/edqtl_instruments_best_per_site.tsv (17,707 site leads) UNION registry/coloc_records.tsv edqtl_lead_official (883 records).
Streams data/eqtl_sqtl/GTEx_Analysis_v8_{eQTL,sQTL}/<Tissue>.v8.{signif_variant_gene_pairs,sqtl_signifpairs}.txt.gz (the same nine tissues and files as scripts/19_specificity_crosstissue.py)
in 1M-row chunks; ENSG = regex (ENSG[0-9]+) of gene_id (eQTL) / phenotype_id (sQTL), version dropped.  Resumable per (tissue, kind) via checkpoint files; flushed progress lines.
Blind-reader guard: each file must yield >= 100,000 streamed rows and at least one lead hit.
Outputs (results/phase4/b5/stats/item05_hostbg/qtl_pairs/): <tissue>.<kind>.tsv (variant_id, ensg), stream_log.tsv (rows streamed, pairs kept)
Run: python -X utf8 -I scripts/59_b5_stats_07_qtl_pairs.py
"""
import importlib.util, pathlib
spec = importlib.util.spec_from_file_location("C", pathlib.Path(__file__).with_name("59_b5_stats_00_common.py"))
C = importlib.util.module_from_spec(spec); spec.loader.exec_module(C)
import pandas as pd

R = C.Run("07", "item05_hostbg", stem="_qtlpairs")
say, check = R.say, R.check
D = R.dir / "qtl_pairs"; D.mkdir(exist_ok=True)
ES = C.ROOT / "data" / "eqtl_sqtl"
TIS = ["Adipose_Subcutaneous", "Artery_Tibial", "Whole_Blood", "Liver", "Heart_Atrial_Appendage", "Heart_Left_Ventricle", "Artery_Aorta", "Pancreas", "Adipose_Visceral_Omentum"]
best = pd.read_csv(C.ROOT / "results/edqtl_instruments_best_per_site.tsv", sep="\t", usecols=["editing_site", "variant_id"])
reg = pd.read_csv(C.ROOT / "registry/coloc_records.tsv", sep="\t", dtype=str, keep_default_na=False, usecols=["record_key", "edqtl_lead_official"])
check("17,707 site leads; 883 record leads, none blank", len(best) == 17707 and len(reg) == 883 and bool((reg.edqtl_lead_official != "").all()))
leads = set(best.variant_id) | set(reg.edqtl_lead_official)
say(f"unique lead variants: {len(leads)} (site leads {best.variant_id.nunique()}, record leads {reg.edqtl_lead_official.nunique()})")
logrows = []
for k, t in enumerate(TIS, 1):
    for kind, fn, col in (("eQTL", f"GTEx_Analysis_v8_eQTL/{t}.v8.signif_variant_gene_pairs.txt.gz", "gene_id"),
                          ("sQTL", f"GTEx_Analysis_v8_sQTL/{t}.v8.sqtl_signifpairs.txt.gz", "phenotype_id")):
        ck = D / f"{t}.{kind}.tsv"; lg = D / f"{t}.{kind}.log"
        if not ck.exists():
            n, keep = 0, []
            for ch in pd.read_csv(ES / fn, sep="\t", usecols=["variant_id", col], chunksize=1_000_000):
                n += len(ch)
                ch = ch[ch.variant_id.isin(leads)]
                if len(ch):
                    e = ch[col].str.extract(r"(ENSG[0-9]+)")[0]
                    assert e.notna().all(), f"{t} {kind}: id without ENSG"
                    keep.append(pd.DataFrame({"variant_id": ch.variant_id.values, "ensg": e.values}))
            out = pd.concat(keep).drop_duplicates()
            assert n >= 100000 and len(out) > 0, f"blind-reader guard failed for {t} {kind}: rows {n}, pairs {len(out)}"
            lg.write_text(f"{n}\n", encoding="utf-8")
            out.to_csv(ck, sep="\t", index=False)
            say(f"  [{k}/9] {t} {kind}: streamed {n:,} rows; kept {len(out):,} (lead, ENSG) pairs")
        else:
            say(f"  [{k}/9] {t} {kind}: checkpoint present, skipped")
        logrows.append(dict(tissue=t, kind=kind, rows_streamed=int(lg.read_text().strip()), pairs_kept=len(pd.read_csv(ck, sep="\t"))))
pd.DataFrame(logrows).to_csv(D / "stream_log.tsv", sep="\t", index=False)
check("18 (tissue, kind) files processed", len(logrows) == 18)
check("every file streamed >= 100,000 rows and kept pairs", all(r["rows_streamed"] >= 100000 and r["pairs_kept"] > 0 for r in logrows), f"min rows {min(r['rows_streamed'] for r in logrows):,}")
R.claim("I5.pairs.files", "GTEx v8 significant-pair files streamed (9 tissues x eQTL, sQTL)", 18, f"{D.relative_to(C.ROOT).as_posix()}/stream_log.tsv", "rows")
R.claim("I5.pairs.rows", "total significant pair rows streamed", sum(r["rows_streamed"] for r in logrows), f"{D.relative_to(C.ROOT).as_posix()}/stream_log.tsv", "sum(rows_streamed)")
R.write_claims()
