"""Author: Bertrand Chin-Ming Tan. 60_reframe_01_definition_ladder.py -- REFRAME_OPTIONS.md checks A and B (2026-11-23).

How often a colocalized edQTL lead looks "editing-specific" (its lead variant is NOT a significant GTEx v8 eQTL/sQTL pair) under four scopes:
  rung 1  host gene, index tissue      rung 2  any gene, index tissue
  rung 3  host gene, nine tissues      rung 4  any gene, nine tissues
Target: the 218 Strong/Moderate (S/M) records at p12 = 1e-5 (registry tier_1e5). Background: the 665 colocalization-tested records WITHOUT support
(same record definition, same lead = official GTEx lead, same pair files), raw and expected at the S/M records' MAF-band mix and tissue x MAF-band mix.
A rung-5 (colocalization-based edQTL x host eQTL/sQTL) is not computable from local files: only significant pairs are local (no eQTL/sQTL all-pairs).

Inputs (read only): registry/coloc_records.tsv; results/phase4/b5/stats/item05_hostbg/{record_linkage_883.tsv, qtl_pairs/<Tissue>.<eQTL|sQTL>.tsv}.
Outputs: results/phase4/reframe/definition_ladder.tsv, definition_ladder_records.tsv, run.log.
Controls: own rung 1-4 flags equal the registry columns host/anygene_qtl_unlinked_{index,9tissue} at every assessable S/M record.
Run: python -X utf8 -I scripts/60_reframe_01_definition_ladder.py
"""
import pathlib
import sys

import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
B5 = ROOT / "results/phase4/b5/stats/item05_hostbg"
OUT = ROOT / "results/phase4/reframe"
OUT.mkdir(parents=True, exist_ok=True)
LOG = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.append(s)


def check(name, ok, detail=""):
    say(("PASS " if ok else "FAIL ") + name + (f" -- {detail}" if detail else ""))
    if not ok:
        (OUT / "run.log").write_text("\n".join(LOG) + "\n", encoding="utf-8")
        sys.exit(1)


TIS = sorted({p.name.split(".")[0] for p in (B5 / "qtl_pairs").glob("*.eQTL.tsv")})
check("nine tissues with pair files", len(TIS) == 9, ", ".join(TIS))
pairs_t = {}            # tissue -> set((variant, ensg))  eQTL | sQTL
lead_t = {}             # tissue -> set(variant) with any significant pair
for t in TIS:
    ps = set()
    for kind in ("eQTL", "sQTL"):
        p = pd.read_csv(B5 / "qtl_pairs" / f"{t}.{kind}.tsv", sep="\t", dtype=str)
        check(f"pairs {t} {kind} non-empty", len(p) > 0, f"{len(p):,}")
        ps.update(zip(p.variant_id, p.ensg))
    pairs_t[t] = ps
    lead_t[t] = {v for v, _ in ps}
pairs9 = set().union(*pairs_t.values())
lead9 = set().union(*lead_t.values())

r = pd.read_csv(B5 / "record_linkage_883.tsv", sep="\t", dtype=str, keep_default_na=False)
reg = pd.read_csv(ROOT / "registry/coloc_records.tsv", sep="\t", dtype=str, keep_default_na=False,
                  usecols=["record_key", "host_qtl_unlinked_index", "anygene_qtl_unlinked_index", "host_qtl_unlinked_9tissue", "anygene_qtl_unlinked_9tissue"])
r = r.drop(columns=["host_qtl_unlinked_9tissue", "anygene_qtl_unlinked_9tissue"]).merge(reg, on="record_key", how="left", validate="one_to_one")
check("883 records, 218 S/M", len(r) == 883 and int((r.SM == "True").sum()) == 218)
r["SM"] = r.SM == "True"
r["host"] = r.assessable == "True"
r["tkey"] = r.tissue.str.replace("-", "_")
r["index_ok"] = r.tkey.isin(TIS)
v, h = r.edqtl_lead_official, r.host_v3_gene_id_versionless
r["linked_r1"] = [((a, b) in pairs_t[t]) if (ho and ok) else None for a, b, t, ho, ok in zip(v, h, r.tkey, r.host, r.index_ok)]
r["linked_r2"] = [(a in lead_t[t]) if ok else None for a, t, ok in zip(v, r.tkey, r.index_ok)]
r["linked_r3"] = [((a, b) in pairs9) if ho else None for a, b, ho in zip(v, h, r.host)]
r["linked_r4"] = [a in lead9 for a in v]

# controls against the registry (S/M only; the registry defines these columns only there)
sm = r[r.SM]
for rung, col in (("r1", "host_qtl_unlinked_index"), ("r2", "anygene_qtl_unlinked_index"), ("r3", "host_qtl_unlinked_9tissue"), ("r4", "anygene_qtl_unlinked_9tissue")):
    a = sm[sm[f"linked_{rung}"].notna()]
    reg_bool = a[col].isin(["True", "False"])
    check(f"CONTROL {rung}: registry {col} is boolean exactly where own flag is assessable", bool(reg_bool.all()) and int(sm[col].isin(["True", "False"]).sum()) == len(a),
          f"{len(a)} assessable")
    check(f"CONTROL {rung}: own linked == not registry-unlinked at all {len(a)}", bool(((a[col] == "False") == a[f"linked_{rung}"].astype(bool)).all()))
check("CONTROL: record_linkage_883 host_linked equals rung 3 at all assessable records",
      bool((r[r.host].host_linked == r[r.host].linked_r3.astype(bool).astype(str)).all()))
check("CONTROL: record_linkage_883 anygene_linked equals rung 4 at all 883", bool((r.anygene_linked == r.linked_r4.astype(str)).all()))

RUNGS = [("r1", "host gene, index tissue"), ("r2", "any gene, index tissue"), ("r3", "host gene, nine tissues"), ("r4", "any gene, nine tissues")]
rows = []
for rung, label in RUNGS:
    col = f"linked_{rung}"
    tg = r[r.SM & r[col].notna()].copy()
    bg = r[~r.SM & r[col].notna()].copy()
    for d in (tg, bg):
        d["spec"] = ~d[col].astype(bool)
    o, n = int(tg.spec.sum()), len(tg)
    ob, nb = int(bg.spec.sum()), len(bg)
    exp = {}
    for sname, strata in (("MAF band", ["band"]), ("tissue x MAF band", ["tissue", "band"])):
        rate = bg.groupby(strata).spec.agg(["mean", "size"])
        m = tg.merge(rate, left_on=strata, right_index=True, how="left")
        miss = int(m["mean"].isna().sum())
        exp[sname] = (float(m["mean"].sum()), miss)
    rows.append(dict(rung=rung, scope=label, target_editing_specific=o, target_assessable=n, target_pct=round(100 * o / n, 1),
                     background_editing_specific=ob, background_assessable=nb, background_pct=round(100 * ob / nb, 1),
                     expected_at_maf_mix=round(exp["MAF band"][0], 1), expected_maf_cells_missing=exp["MAF band"][1],
                     expected_at_tissue_maf_mix=round(exp["tissue x MAF band"][0], 1), expected_tissue_maf_cells_missing=exp["tissue x MAF band"][1]))
lad = pd.DataFrame(rows)
lad.to_csv(OUT / "definition_ladder.tsv", sep="\t", index=False)
r[["record_key", "editing_site", "tissue", "outcome", "tier_1e5", "SM", "edqtl_lead_official", "host", "host_v3_gene_id_versionless", "gene", "maf", "band",
   "index_ok", "linked_r1", "linked_r2", "linked_r3", "linked_r4"]].to_csv(OUT / "definition_ladder_records.tsv", sep="\t", index=False)
say("\n" + lad.to_string(index=False))
# unique-lead sensitivity (records share leads)
for rung, label in RUNGS:
    col = f"linked_{rung}"
    tg = r[r.SM & r[col].notna()].drop_duplicates(["edqtl_lead_official", "host_v3_gene_id_versionless", "tissue"] if rung in ("r1", "r2") else ["edqtl_lead_official", "host_v3_gene_id_versionless"])
    say(f"unique-unit sensitivity {rung} ({label}): {int((~tg[col].astype(bool)).sum())} of {len(tg)} editing-specific")
(OUT / "run.log").write_text("\n".join(LOG) + "\n", encoding="utf-8")
