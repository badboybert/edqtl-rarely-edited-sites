#!/usr/bin/env python
"""47_s12v3_finalize.py -- artifact-level checks of the SHIPPED files by a different reader (pandas, not the csv module
the builder used), then the file manifest.  Run LAST (after build, verify_awk, verify_compare, selftest).
Writes results/phase2/p47_s12v3/artifact_checks.tsv, manifest.tsv, and claim S1C_V3.
Run: python -I scripts/47_s12v3_finalize.py
Fix round 1 added A18-A23 (status qualifiers, column legend, multi-rule sensitivity, LF line endings, offset by chromosome, retired column) and
excludes verifier-owned (verify_s12_*) and archive (archive_*) directories from the manifest.
"""
import sys, csv, hashlib, json
from pathlib import Path
import pandas as pd
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "results/phase2/p47_s12v3"
OLD = ROOT / "results/stageB/kidney_editing_levels.tsv"
res = []


def chk(cid, desc, ok, detail=""):
    res.append({"check_id": cid, "description": desc, "result": "PASS" if ok else "FAIL", "detail": detail})
    print(("PASS " if ok else "FAIL ") + cid, desc, detail, flush=True)


new = pd.read_csv(OUT / "kidney_editing_levels_v3.tsv", sep="\t", dtype=str, keep_default_na=False)
old = pd.read_csv(OLD, sep="\t", dtype=str, keep_default_na=False)
diff = pd.read_csv(OUT / "s12_diff.tsv", sep="\t", dtype=str, keep_default_na=False)
offd = pd.read_csv(OUT / "offset_derivation.tsv", sep="\t", dtype=str, keep_default_na=False)

chk("A1", "v3 shape and old-schema superset (first 7 columns identical to old S12 header, in order)",
    new.shape == (196, 43) and list(new.columns[:7]) == list(old.columns), f"shape={new.shape}; old header={list(old.columns)}")
tis = set(offd["tissue"])
chk("A2", "4 sites x 49 tissues, row_key unique, every (site,tissue) once",
    len(tis) == 49 and new["row_key"].is_unique and new.groupby("gene")["tissue"].nunique().eq(49).all() and set(new["tissue"]) == tis,
    f"genes={sorted(new['gene'].unique())}")
a = new[new["tissue_status"] != "not assessed"].copy()
na = new[new["tissue_status"] == "not assessed"]
for c in ["mean_editing", "mean_editing_full", "median_editing", "min_editing", "max_editing"]:
    a[c] = a[c].astype(float)
for c in ["n_samples", "n_quantified", "n_ratio_gt0", "n_ratio_ge_0_01", "n_samples_in_matrix"]:
    a[c] = a[c].astype(int)
chk("A3", "mean_editing == round(mean_editing_full, 4) on every assessed row", bool((a["mean_editing"] == a["mean_editing_full"].round(4)).all()), f"n={len(a)}")
num_cols = ["mean_editing", "median_editing", "min_editing", "max_editing", "n_ratio_gt0", "n_ratio_ge_0_01", "matched_id", "mean_editing_full"]
chk("A4", "not-assessed rows have blank numeric fields, n_samples 0 and blank matched_id",
    bool((na[num_cols] == "").all().all() and (na["n_samples"] == "0").all() and (na["n_quantified"] == "0").all()), f"n={len(na)}")
chk("A5", "ordering sanity per assessed row: min <= median <= max, min <= mean <= max, n_ge_0.01 <= n_gt0 <= n_quantified <= n_samples_in_matrix",
    bool(((a.min_editing <= a.median_editing) & (a.median_editing <= a.max_editing) & (a.min_editing <= a.mean_editing_full + 1e-12)
          & (a.mean_editing_full <= a.max_editing + 1e-12) & (a.n_ratio_ge_0_01 <= a.n_ratio_gt0) & (a.n_ratio_gt0 <= a.n_quantified)
          & (a.n_quantified <= a.n_samples_in_matrix)).all()))
chk("A6", "matrix coverage rule: every assessed row has n_quantified >= 60 (matrix 20cov.60samps)", bool((a.n_quantified >= 60).all()),
    f"min n_quantified={a.n_quantified.min()}")
rule = np.where(a.n_ratio_ge_0_01 * 100 >= a.n_quantified * 10, "detected", "not detected at available coverage")
chk("A7", "tissue_status recomputed from the shipped counts (>= 0.01 in >= 10% of quantified) equals the shipped status", bool((rule == a.tissue_status.values).all()))
chk("A8", "is_kidney is True exactly for the 4 Kidney-Cortex rows", sorted(new[new.is_kidney == "True"]["tissue"].unique()) == ["Kidney-Cortex"] and (new.is_kidney == "True").sum() == 4)
chk("A9", "no NaN/inf/None tokens anywhere in the table", not new.isin(["nan", "NaN", "inf", "-inf", "None"]).any().any())
# old -> new: one-to-one merge on the exact record
m = old.merge(new, on=["gene", "edsite_pos", "tissue"], how="outer", suffixes=("_old", "_new"), indicator=True, validate="one_to_one")
chk("A10", "every old S12 row is a row of v3 (one-to-one merge on gene+edsite_pos+tissue) and is ASSESSED in v3",
    bool((m[m._merge != "right_only"]["_merge"] == "both").all()) and len(old) == 111
    and bool((m[m._merge == "both"]["tissue_status"] != "not assessed").all()), f"old rows={len(old)}; both={(m._merge=='both').sum()}")
chk("A11", "assessed rows in v3 == rows in old S12 (the exact adenosine is quantified wherever any adjacent adenosine was)", len(a) == len(old), f"v3 assessed={len(a)}, old={len(old)}")
same = m[(m._merge == "both") & (m.matched_id_old == m.matched_id_new)]
chk("A12", "where old and new used the same matrix id, mean_editing and n_samples are identical",
    bool((same.mean_editing_old == same.mean_editing_new).all() and (same.n_samples_old == same.n_samples_new).all()) and len(same) == 59, f"n={len(same)}")
dd = m[(m._merge == "both") & (m.matched_id_old != m.matched_id_new)]
chk("A13", "rows where the matched id changed == 'replaced' rows in s12_diff.tsv; exact id is edsite pos - 1 in every v3 row",
    len(dd) == (diff.change_class.str.startswith("replaced")).sum() == 52
    and bool((new.apply(lambda r: r["lookup_matrix_id"] == r["edsite_pos"].rsplit("_", 1)[0] + "_" + str(int(r["edsite_pos"].rsplit("_", 1)[1]) - 1), axis=1)).all()),
    f"changed-id rows={len(dd)}")
cl = pd.read_csv(OUT / "claims.tsv", sep="\t", dtype=str, keep_default_na=False)
chk("A14", "claims.tsv: unique ids, no empty cells, every source_file exists",
    cl["claim_id"].is_unique and not (cl == "").any().any() and all((ROOT / f).exists() for f in cl["source_file"]), f"n_claims={len(cl)}")
sel = pd.read_csv(OUT / "selftest_mutations.tsv", sep="\t", dtype=str, keep_default_na=False)
vc = pd.read_csv(OUT / "verify_awk_compare.tsv", sep="\t", dtype=str, keep_default_na=False)
chk("A15", "gate suite: all self-test mutations tripped their named check; all python-vs-gawk comparisons ok", bool((sel.tripped == "True").all() and (vc.ok == "True").all()),
    f"selftest {int((sel.tripped=='True').sum())}/{len(sel)}; awk compare {int((vc.ok=='True').sum())}/{len(vc)}")
xc = pd.read_csv(OUT / "crosscheck_vs_p23.tsv", sep="\t", dtype=str, keep_default_na=False)
chk("A16", "cross-check vs P2.3 has zero field-level differences", len(xc) == 0, f"rows={len(xc)}")
ck = len(list((OUT / "ckpt").glob("tissue_*.json")))
chk("A17", "49 tissue checkpoints present", ck == 49, f"n={ck}")

# ---- fix round 1 checks (different reader: pandas, recomputed from the shipped fields) ----
a2 = new.copy()
conf_exp = (a2.tissue_status == "not detected at available coverage") & (a2.in_tissue_signif_pairs == "True")
low_exp = (a2.tissue_status == "detected") & (a2.median_editing.replace("", np.nan).astype(float) == 0)
chk("A18", "status qualifiers recomputed from shipped fields: status_edqtl_conflict == (not detected & signif edQTL), status_low_level == (detected & median 0), "
    "and the status_detail NOTE is present exactly on those rows",
    bool(((a2.status_edqtl_conflict == "True") == conf_exp).all() and ((a2.status_low_level == "True") == low_exp).all()
         and (a2.status_detail.str.contains("edQTL-supported", regex=False) == conf_exp).all()
         and (a2.status_detail.str.contains("low-level (median 0)", regex=False) == low_exp).all()),
    f"conflict={int(conf_exp.sum())}, low_level={int(low_exp.sum())}")
leg = pd.read_csv(OUT / "column_legend.tsv", sep="\t", dtype=str, keep_default_na=False)
chk("A19", "column_legend.tsv lists exactly the shipped columns in order, each with a non-empty definition",
    list(leg["column"]) == list(new.columns) and bool((leg["definition"].str.len() > 20).all()), f"legend rows={len(leg)}")
sr = pd.read_csv(OUT / "status_rule_sensitivity.tsv", sep="\t", dtype=str, keep_default_na=False)
sg = pd.read_csv(OUT / "status_rule_sensitivity_by_gene.tsv", sep="\t", dtype=str, keep_default_na=False)
nq_, ge_, gt_ = a.n_quantified, a.n_ratio_ge_0_01, a.n_ratio_gt0
exp_rules = pd.DataFrame({"gene": a.gene.values, "tissue": a.tissue.values, "main": (ge_ * 100 >= nq_ * 10).values, "any": (gt_ > 0).values,
                          "med": (a.median_editing > 0).values, "p5": (ge_ * 100 >= nq_ * 5).values, "p20": (ge_ * 100 >= nq_ * 20).values})
mm = exp_rules.merge(sr, on=["gene", "tissue"], validate="one_to_one")
cols_r = ["detected_main_ge0.01_in_ge10pct", "detected_any_sample_gt0", "detected_median_gt0", "detected_ge0.01_in_ge5pct", "detected_ge0.01_in_ge20pct"]
ok_rows = all(((mm[k] == (mm[c] == "True")).all()) for k, c in zip(["main", "any", "med", "p5", "p20"], cols_r)) and len(mm) == len(a) == len(sr)
ok_agg = True
for _, g in sg.iterrows():
    e = exp_rules[exp_rules.gene == g["gene"]]
    ok_agg &= int(g["n_assessed_tissues"]) == len(e) and all(int(g[f"n_{c}"]) == int(e[k].sum()) for k, c in zip(["main", "any", "med", "p5", "p20"], cols_r))
chk("A20", "status_rule_sensitivity(.by_gene).tsv recomputed from the shipped counts: five rules x 111 assessed rows, main rule == tissue_status, per-gene sums",
    bool(ok_rows and ok_agg and ((mm["main"]) == (a.set_index(["gene", "tissue"]).loc[list(zip(mm.gene, mm.tissue))].tissue_status.values == "detected")).all()),
    f"rows={len(sr)}, genes={len(sg)}")
cr_bytes = {p.name: p.read_bytes().count(b"\r") for p in sorted(OUT.glob("*.tsv")) + [OUT / "integrity.json"]}
chk("A21", "line endings: zero CR bytes in every top-level .tsv/.json of this item (LF only; the old S12 is CRLF)", all(v == 0 for v in cr_bytes.values()),
    f"files={len(cr_bytes)}, files with CR={[k for k, v in cr_bytes.items() if v]}")
oc = pd.read_csv(OUT / "offset_by_chr.tsv", sep="\t", dtype=str, keep_default_na=False)
sup = oc[oc.verdict.str.startswith("+1 supported")]
tot_rows = offd["n_matrix_ids"].astype(int).sum()
tot_k1 = offd["n_matrix_id_plus_+1_in_edsite"].astype(int).sum()
auto = [f"chr{i}" for i in range(1, 23)]
chk("A22", "offset_by_chr.tsv: all 22 autosomes testable and +1 in every tissue; chrX/chrY/chrM untestable (no .edsite ids); per-chromosome sums reconcile with offset_derivation.tsv "
    "(total matrix ids and total k=+1 overlaps)",
    sorted(sup.chrom) == sorted(auto) and bool((sup.n_tissues_testable == sup.n_tissues_best_offset_equals_applied).all())
    and all(oc.set_index("chrom").loc[c, "verdict"].startswith("untestable") for c in ("chrX", "chrY", "chrM"))
    and oc["n_matrix_ids_sum_over_tissues"].astype(int).sum() == tot_rows and oc["n_matrix_id_plus_+1_in_edsite_sum"].astype(int).sum() == tot_k1,
    f"matrix ids {oc['n_matrix_ids_sum_over_tissues'].astype(int).sum()} == {tot_rows}; k=+1 overlaps {oc['n_matrix_id_plus_+1_in_edsite_sum'].astype(int).sum()} == {tot_k1}")
chk("A23", "retired column matrix_id_offset_applied is absent; edsite_pos_minus_matrix_id == 1 on every row and lookup id == edsite pos - that value",
    "matrix_id_offset_applied" not in new.columns and bool((new.edsite_pos_minus_matrix_id == "1").all())
    and bool((new.apply(lambda r: r["lookup_matrix_id"] == r["edsite_pos"].rsplit("_", 1)[0] + "_" + str(int(r["edsite_pos"].rsplit("_", 1)[1]) - int(r["edsite_pos_minus_matrix_id"])), axis=1)).all()))

pd.DataFrame(res).to_csv(OUT / "artifact_checks.tsv", sep="\t", index=False, lineterminator="\n")
npass = sum(1 for r in res if r["result"] == "PASS")
rows = cl[cl.claim_id != "S1C_V3"].to_dict("records")
rows.append({"claim_id": "S1C_V3", "claim": "Shipped-artifact checks with a different reader (pandas): schema superset, one-to-one old/new merge, internal consistency, claims/sources",
             "value": f"{npass}/{len(res)} checks passed", "source_file": "results/phase2/p47_s12v3/artifact_checks.tsv", "source_row_or_column": "result column"})
pd.DataFrame(rows).to_csv(OUT / "claims.tsv", sep="\t", index=False, lineterminator="\n")


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


SKIP_DIRS = ("ckpt", "selftest_tmp")      # intermediates; verifier-owned (verify_s12_*) and archive (archive_*) directories are listed separately


def skip(p):
    parts = p.relative_to(OUT).parts
    return (any(x in SKIP_DIRS for x in parts) or any(x.startswith(("verify_s12_", "archive_")) for x in parts[:-1]) or p.name == "manifest.tsv")


files = sorted(p for p in OUT.rglob("*") if p.is_file() and not skip(p))
with open(OUT / "manifest.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["file", "bytes", "sha256"])
    for p in files:
        w.writerow([str(p.relative_to(OUT)).replace("\\", "/"), p.stat().st_size, sha(p)])
print(f"{npass}/{len(res)} passed; manifest {len(files)} files")
sys.exit(0 if npass == len(res) else 1)
