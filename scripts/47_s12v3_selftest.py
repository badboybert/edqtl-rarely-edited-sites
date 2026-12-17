#!/usr/bin/env python
"""47_s12v3_selftest.py -- mutation tests for the gates in 47_s12v3_build.py / 47_s12v3_verify_compare.py.
Each mutation is applied at the layer where the defect would live, its target is asserted UNIQUE, and the test
passes only if the check it NAMES trips (field-exact match, not 'something went red').
Writes results/phase2/p47_s12v3/selftest_mutations.tsv and appends claim S1C_V2 to claims.tsv.
Fix round 1 added M13-M17: status qualifiers, multi-rule sensitivity reconciliation, column legend, per-chromosome offset gate, P2.3 refbase reader.

Run: python -I scripts/47_s12v3_selftest.py   (needs the build outputs and the 49 tissue checkpoints)
"""
import sys, csv, copy, json, importlib.util, collections
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "results/phase2/p47_s12v3"
TMP = OUT / "selftest_tmp"
TMP.mkdir(exist_ok=True)


def load(name, fn):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / fn)
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


B = load("s12build", "47_s12v3_build.py")
V = load("s12cmp", "47_s12v3_verify_compare.py")

results = []


def record(mid, desc, expected, tripped, detail):
    results.append({"mutation_id": mid, "description": desc, "check_that_must_trip": expected, "tripped": tripped, "detail": detail})
    print(("PASS " if tripped else "FAIL ") + mid, "|", desc, "|", detail, flush=True)


tissues = sorted(p.stem.replace("tissue_", "") for p in B.CK.glob("tissue_*.json"))
R = B.load_results(tissues)
off, off_rows = B.derive_offset(R)
ctx = B.load_context()
win = B.load_redi_windows()


def fresh_rows():
    rows = B.assemble(R, off, off, ctx, win)
    return B.add_kidney_and_redi(rows, win)


# baseline: unmutated pipeline must pass the cross-check with 0 differences (otherwise mutation counts are meaningless)
base_rows = fresh_rows()
xc0 = B.crosscheck_p23(base_rows)
record("M0", "unmutated pipeline vs P2.3 cross-check", "crosscheck_p23 reports 0 differences", len(xc0["diffs"]) == 0 and xc0["n_compared"] == 196,
       f"diffs={len(xc0['diffs'])}, compared={xc0['n_compared']}")

# M0b: reader liveness -- the Python reader must recover values that the independent gawk recount produced (awk files are NOT inputs to the build)
awk_k = [r for r in V.read_tsv(OUT / "verify_awk/awk_exact_rows.tsv") if r["tissue"] == "Kidney-Cortex" and r["lookup_id"] == "chr7_66740096"]
awk_rows = [r for r in V.read_tsv(OUT / "verify_awk/awk_offset_counts.tsv") if r["tissue"] == "Kidney-Cortex" and r["k"] == "1"]
assert len(awk_k) == 1 and len(awk_rows) == 1
k = [r for r in base_rows if r["gene"] == "RABGEF1" and r["tissue"] == "Kidney-Cortex"]
assert len(k) == 1
ok = (k[0]["n_quantified"] == int(awk_k[0]["n_quantified"]) > 50 and abs(k[0]["mean_editing_full"] - float(awk_k[0]["mean"])) < 1e-9
      and R["Kidney-Cortex"]["n_matrix_rows"] == int(awk_rows[0]["n_matrix_rows"]) > 10000)
record("M0b", "reader liveness: Python recovers the RABGEF1 kidney row and the kidney matrix row count that gawk recounts", "values recovered (non-trivial n)", ok,
       f"n={k[0]['n_quantified']}, mean={k[0]['mean_editing_full']:.6f}, kidney matrix rows={R['Kidney-Cortex']['n_matrix_rows']}")

# M1: applied offset differs from the data-derived one
try:
    B.assemble(R, 0, off, ctx, win)
    record("M1", "apply offset 0 instead of derived +1", "assemble() offset assertion", False, "no exception")
except AssertionError as e:
    record("M1", "apply offset 0 instead of derived +1", "assemble() offset assertion", "applied offset 0" in str(e), str(e)[:90])

# M2: the old +/-1 bug re-created: RABGEF1 looked up at the adjacent id (edsite pos instead of pos-1) -> cross-check must name lookup_id and the stats
orig_core = list(B.CORE)
try:
    B.CORE[:] = [(g, c, p + 1 if g == "RABGEF1" else p) for g, c, p in orig_core]
    mut = B.assemble(R, off, off, ctx, win)          # CORE_ID labels unchanged (computed at import), lookup shifted
    mut = B.add_kidney_and_redi(mut, win)
    xc = B.crosscheck_p23(mut)
finally:
    B.CORE[:] = orig_core
fields = collections.Counter((d["field"], d["gene"]) for d in xc["diffs"])
n_lookup = fields[("lookup_id", "RABGEF1")]
other_genes = {d["gene"] for d in xc["diffs"]} - {"RABGEF1"}
record("M2", "RABGEF1 looked up at the adjacent adenosine (old +/-1 error)", "crosscheck_p23 field 'lookup_id' for all 49 RABGEF1 rows, no other gene affected",
       n_lookup == 49 and not other_genes, f"lookup_id diffs={n_lookup}; other genes affected={sorted(other_genes)}; fields={sorted({f for f, g in fields})}")

# M3: detection rule mutated (any quantified sample counts as detected): exactly the 18 'not detected' rows of the baseline must flip
orig = B.DET_MIN_PCT
try:
    B.DET_MIN_PCT = 0
    mut = B.add_kidney_and_redi(B.assemble(R, off, off, ctx, win), win)
    xc = B.crosscheck_p23(mut)
finally:
    B.DET_MIN_PCT = orig
n_status = sum(1 for d in xc["diffs"] if d["field"] == "status")
n_base_nd = sum(1 for r in base_rows if r["tissue_status"] == B.STATUS_ND)
record("M3", "detection threshold set to 0%", "crosscheck_p23 field 'status' == number of 'not detected' rows", n_status == n_base_nd == 18 and len(xc["diffs"]) == n_status,
       f"status diffs={n_status}, baseline not-detected rows={n_base_nd}, total diffs={len(xc['diffs'])}")

# M4: REDIportal kidney flag flipped for the unique DNASE1 exact-site record
w2 = copy.deepcopy(win)
assert w2[("DNASE1", 0)]["kidney_cortex_flag"] == "1"
w2[("DNASE1", 0)]["kidney_cortex_flag"] = "0"
mut = B.add_kidney_and_redi(B.assemble(R, off, off, ctx, w2), w2)
xc = B.crosscheck_p23(mut)
fl = [d for d in xc["diffs"] if d["field"] == "rediportal_kidney_cortex_flag"]
record("M4", "REDIportal kidney flag for DNASE1 flipped", "crosscheck_p23 (kidney_editing_exact.tsv) field 'rediportal_kidney_cortex_flag' x1",
       len(fl) == 1 and fl[0]["gene"] == "DNASE1", f"diffs={[(d['gene'], d['field']) for d in xc['diffs']][:4]}")

# M5-M8: python-vs-awk comparison has power (single-cell mutations, field-exact)
v3 = V.read_tsv(OUT / "kidney_editing_levels_v3.tsv")
offr = V.read_tsv(OUT / "offset_derivation.tsv")
axr = V.read_tsv(OUT / "verify_awk/awk_exact_rows.tsv")
aor = V.read_tsv(OUT / "verify_awk/awk_offset_counts.tsv")
c0, bad0 = V.compare(v3, axr, offr, aor)
assert not bad0, "baseline python-vs-awk comparison must be clean"


def only(rows, **kw):
    hit = [r for r in rows if all(r[k] == v for k, v in kw.items())]
    assert len(hit) == 1, (kw, len(hit))
    return hit[0]


for mid, desc, key, field, newv in (
        ("M5", "n_quantified +1 in the unique RABGEF1 kidney row", ("RABGEF1", "Kidney-Cortex"), "n_quantified", lambda r: str(int(r["n_quantified"]) + 1)),
        ("M6", "mean_editing_full +2e-9 in the unique RABGEF1 kidney row", ("RABGEF1", "Kidney-Cortex"), "mean_editing_full", lambda r: repr(float(r["mean_editing_full"]) + 2e-9)),
        ("M7", "status flipped to 'detected' for the unique CELA2B kidney row (awk found no row)", ("CELA2B", "Kidney-Cortex"), "row_present", lambda r: "detected"),
):
    vv = copy.deepcopy(v3)
    t = only(vv, gene=key[0], tissue=key[1])
    fld = "tissue_status" if field == "row_present" else field
    t[fld] = newv(t)
    _, bad = V.compare(vv, axr, offr, aor)
    record(mid, desc, f"compare() mismatch with field == '{field}' x1", len(bad) == 1 and bad[0]["field"] == field, f"mismatches={[(b['key'], b['field']) for b in bad]}")
oo = copy.deepcopy(offr)
t = only(oo, tissue="Kidney-Cortex")
t["n_matrix_id_plus_+1_in_edsite"] = str(int(t["n_matrix_id_plus_+1_in_edsite"]) - 1)
_, bad = V.compare(v3, axr, oo, aor)
record("M8", "offset count k=+1 reduced by 1 for the unique Kidney-Cortex entry", "compare() mismatch field 'n_matrix_id_plus_k_in_edsite' x1",
       len(bad) == 1 and bad[0]["field"] == "n_matrix_id_plus_k_in_edsite" and bad[0]["key"] == "Kidney-Cortex|k=+1", f"mismatches={[(b['key'], b['field']) for b in bad]}")

# M9: offset derivation gate -- make k=0 beat k=+1 in one tissue; and make it indecisive in another
R2 = copy.deepcopy(R)
oc = R2["Liver"]["offset_counts"]
oc["0"], oc["1"] = oc["1"], oc["0"]
try:
    B.derive_offset(R2)
    record("M9a", "Liver offset counts swapped (k=0 wins)", "derive_offset() uniqueness assertion", False, "no exception")
except AssertionError as e:
    record("M9a", "Liver offset counts swapped (k=0 wins)", "derive_offset() uniqueness assertion", "not unique" in str(e), str(e)[:100])
R2 = copy.deepcopy(R)
oc = R2["Liver"]["offset_counts"]
oc["0"] = oc["1"] - 1
try:
    B.derive_offset(R2)
    record("M9b", "Liver k=0 count raised to within 1 of k=+1", "derive_offset() decisiveness assertion", False, "no exception")
except AssertionError as e:
    record("M9b", "Liver k=0 count raised to within 1 of k=+1", "derive_offset() decisiveness assertion", "not decisive" in str(e), str(e)[:100])

# M10: old-S12 diff classification (monkeypatch the OLD path to a mutated copy inside the write scope)
old_rows = V.read_tsv(B.OLD)
hdr = list(old_rows[0].keys())
tgt = [r for r in old_rows if r["gene"] == "ALDOA" and r["tissue"] == "Artery-Tibial"]
assert len(tgt) == 1
mp = copy.deepcopy(old_rows)
only(mp, gene="ALDOA", tissue="Artery-Tibial")["mean_editing"] = repr(round(float(tgt[0]["mean_editing"]) + 0.0001, 4))
with open(TMP / "old_mut1.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(hdr)
    for r in mp:
        w.writerow([r[h] for h in hdr])
orig_old = B.OLD
try:
    B.OLD = TMP / "old_mut1.tsv"
    d, n = B.diff_old(base_rows, off, win)
finally:
    B.OLD = orig_old
cc = collections.Counter(r["change_class"] for r in d)
record("M10", "old S12 ALDOA Artery-Tibial mean +0.0001", "diff_old class 'same adenosine, value differs' x1 and 'unchanged' x58",
       cc["same adenosine, value differs"] == 1 and cc["unchanged"] == 58, f"classes={dict(cc)}")
# M11: old S12 with a row outside the 4x49 grid
mp = copy.deepcopy(old_rows) + [dict(old_rows[0], tissue="Not-A-Tissue")]
with open(TMP / "old_mut2.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(hdr)
    for r in mp:
        w.writerow([r[h] for h in hdr])
try:
    B.OLD = TMP / "old_mut2.tsv"
    B.diff_old(base_rows, off, win)
    record("M11", "old S12 row outside the 4 x 49 grid", "diff_old grid assertion", False, "no exception")
except AssertionError as e:
    record("M11", "old S12 row outside the 4 x 49 grid", "diff_old grid assertion", "outside the 4 x 49 grid" in str(e), str(e)[:80])
finally:
    B.OLD = orig_old
# M12: duplicated new row breaks one-to-one
dup_rows = base_rows + [dict(base_rows[0])]
try:
    B.diff_old(dup_rows, off, win)
    record("M12", "duplicate (gene, site, tissue) row in the new table", "diff_old one-to-one assertion", False, "no exception")
except AssertionError as e:
    record("M12", "duplicate (gene, site, tissue) row in the new table", "diff_old one-to-one assertion", "new duplicate key" in str(e), str(e)[:80])

# ------------------------------------------------------------------------------------------------------------
# fix round 1: M13 status qualifiers (status_edqtl_conflict / status_low_level) -- positive control then field-exact mutations
# ------------------------------------------------------------------------------------------------------------
def expected_flags():
    """Independent recount from the checkpoints (not from assemble()'s output)."""
    nc = 0
    for g, c, p in B.CORE:
        for t in R:
            vals = R[t]["core_rows"].get(f"{g}|{p - off}")
            if vals is not None and B.tissue_status(vals)[0] == B.STATUS_ND and R[t]["sig_core"][B.CORE_ID[g]] > 0:
                nc += 1
    return nc


def expect_assert(fn, *needles):
    try:
        fn()
    except AssertionError as e:
        s = str(e)
        return all(n in s for n in needles), s[:110]
    return False, "no exception"


nc, nl = B.check_status_flags(base_rows)
ncx = expected_flags()
record("M13_0", "unmutated rows pass check_status_flags; conflict count equals an independent recount from the checkpoints", "check_status_flags passes; conflicts == recount > 0",
       nc == ncx > 0 and nl > 0, f"conflict={nc} (recount {ncx}), low_level={nl}")


def uniq(rows, **kw):
    hit = [r for r in rows if all(r[k] == v for k, v in kw.items())]
    assert len(hit) == 1, (kw, len(hit))
    return hit[0]


conf_key = dict(gene="DNASE1", tissue="Cells-EBV-transformed-lymphocytes")
rows_m = copy.deepcopy(base_rows)
assert uniq(rows_m, **conf_key)["status_edqtl_conflict"] is True
uniq(rows_m, **conf_key)["status_edqtl_conflict"] = False
ok, msg = expect_assert(lambda: B.check_status_flags(rows_m), "status_edqtl_conflict mismatch", "chr16_3678761|Cells-EBV-transformed-lymphocytes")
record("M13a", "conflict flag dropped on the unique DNASE1 EBV-lymphocyte row", "check_status_flags 'status_edqtl_conflict mismatch' at that row", ok, msg)
rows_m = copy.deepcopy(base_rows)
uniq(rows_m, gene="RABGEF1", tissue="Kidney-Cortex")["status_edqtl_conflict"] = True
ok, msg = expect_assert(lambda: B.check_status_flags(rows_m), "status_edqtl_conflict mismatch", "chr7_66740097|Kidney-Cortex")
record("M13b", "conflict flag set on a detected row (RABGEF1 Kidney-Cortex)", "check_status_flags 'status_edqtl_conflict mismatch' at that row", ok, msg)
rows_m = copy.deepcopy(base_rows)
t = uniq(rows_m, **conf_key)
t["status_detail"] = t["status_detail"].replace(B.CONFLICT_MARK, "REMOVED")
assert B.CONFLICT_MARK not in t["status_detail"]
ok, msg = expect_assert(lambda: B.check_status_flags(rows_m), "status_detail conflict note mismatch", "chr16_3678761|Cells-EBV-transformed-lymphocytes")
record("M13c", "status_detail note removed from the unique conflict row", "check_status_flags 'status_detail conflict note mismatch'", ok, msg)
rows_m = copy.deepcopy(base_rows)
t = uniq(rows_m, **conf_key)
t["in_tissue_signif_pairs"] = False          # upstream field changes, the shipped flag stays True
ok, msg = expect_assert(lambda: B.check_status_flags(rows_m), "status_edqtl_conflict mismatch", "chr16_3678761|Cells-EBV-transformed-lymphocytes")
record("M13d", "in_tissue_signif_pairs cleared on the conflict row but flag left True", "check_status_flags derives the flag from its fields", ok, msg)
ll_key = dict(gene="DNASE1", tissue="Adipose-Subcutaneous")
rows_m = copy.deepcopy(base_rows)
t = uniq(rows_m, **ll_key)
assert t["status_low_level"] is True, "pick another low-level target"
t["status_low_level"] = False
ok, msg = expect_assert(lambda: B.check_status_flags(rows_m), "status_low_level mismatch", "chr16_3678761|Adipose-Subcutaneous")
record("M13e", "low-level flag dropped on the unique DNASE1 Adipose-Subcutaneous row", "check_status_flags 'status_low_level mismatch'", ok, msg)

# M14: multi-rule sensitivity reconciles its main-rule column with tissue_status
v3f = V.read_tsv(OUT / "kidney_editing_levels_v3.tsv")
per0, agg0, _ = B.sensitivity_tables(v3f)
n_det_files = {g: sum(1 for r in v3f if r["gene"] == g and r["tissue_status"] == B.STATUS_DET) for g, _, _ in B.CORE}
record("M14_0", "unmutated sensitivity tables: main-rule detected count per gene equals the status counts in the shipped table", "reconciliation holds for all 4 genes",
       all(int(a[f"n_detected_{B.RULE_NAMES[0]}"]) == n_det_files[a["gene"]] for a in agg0) and len(per0) == sum(1 for r in v3f if r["tissue_status"] != B.STATUS_NA),
       f"detected by gene={n_det_files}, assessed rows={len(per0)}")
vv = copy.deepcopy(v3f)
uniq(vv, gene="RABGEF1", tissue="Kidney-Cortex")["tissue_status"] = B.STATUS_ND
ok, msg = expect_assert(lambda: B.sensitivity_tables(vv), "main rule reconciliation failed", "chr7_66740097|Kidney-Cortex")
record("M14", "unique RABGEF1 Kidney-Cortex status flipped to 'not detected'", "sensitivity_tables 'main rule reconciliation failed' at that row", ok, msg)
vv = copy.deepcopy(v3f)
t = uniq(vv, gene="ALDOA", tissue="Artery-Tibial")
t["n_ratio_ge_0_01"] = "0"                    # counts no longer support the shipped 'detected'
ok, msg = expect_assert(lambda: B.sensitivity_tables(vv), "main rule reconciliation failed", "chr16_30068553|Artery-Tibial")
record("M14b", "n_ratio_ge_0_01 zeroed on the unique ALDOA Artery-Tibial row (status left 'detected')", "sensitivity_tables 'main rule reconciliation failed' at that row", ok, msg)

# M15: column legend must cover exactly the shipped columns
saved = dict(B.COL_LEGEND)
try:
    del B.COL_LEGEND["status_low_level"]
    ok, msg = expect_assert(B.check_legend, "column legend does not match OUT_COLS", "missing ['status_low_level']")
finally:
    B.COL_LEGEND.clear()
    B.COL_LEGEND.update(saved)
record("M15a", "legend entry for status_low_level removed", "check_legend 'missing [status_low_level]'", ok, msg)
try:
    B.COL_LEGEND["matrix_id_offset_applied"] = "stale"
    ok, msg = expect_assert(B.check_legend, "column legend does not match OUT_COLS", "extra ['matrix_id_offset_applied']")
finally:
    B.COL_LEGEND.clear()
    B.COL_LEGEND.update(saved)
record("M15b", "legend keeps a stale entry for the retired column matrix_id_offset_applied", "check_legend 'extra [matrix_id_offset_applied]'", ok, msg)
B.check_legend()

# M16: per-chromosome offset gate
chr0 = B.derive_offset_by_chr(R, off)
record("M16_0", "unmutated per-chromosome derivation: every testable chromosome supports the applied offset; 22 autosomes testable", "derive_offset_by_chr passes",
       sum(1 for r in chr0 if r["verdict"].startswith(f"{off:+d} supported")) == 22 and all(r["chrom"] != "chrX" or r["verdict"].startswith("untestable") for r in chr0),
       f"testable={sum(1 for r in chr0 if r['verdict'].startswith(f'{off:+d} supported'))}, untestable={[r['chrom'] for r in chr0 if r['verdict'].startswith('untestable')]}")
R2 = copy.deepcopy(R)
for t_ in R2:
    cc = R2[t_]["per_chr"]["chr7"]["c"]
    cc["0"], cc["1"] = cc["1"], cc["0"]
ok, msg = expect_assert(lambda: B.derive_offset_by_chr(R2, off), "chr7: offset not decisive by chromosome")
record("M16a", "chr7 counts at k=0 and k=+1 swapped in all 49 tissues", "derive_offset_by_chr 'chr7: offset not decisive by chromosome'", ok, msg)
R2 = copy.deepcopy(R)
for t_ in R2:
    R2[t_]["per_chr"].pop("chr16", None)
    R2[t_]["n_edsite_by_chr"].pop("chr16", None)
ok, msg = expect_assert(lambda: B.derive_offset_by_chr(R2, off), "core-site chromosome chr16 not supported by chromosome")
record("M16b", "chr16 removed from every tissue's per-chromosome table", "derive_offset_by_chr 'core-site chromosome chr16 not supported by chromosome'", ok, msg)
R2 = copy.deepcopy(R)
for t_ in R2:
    pcx = R2[t_]["per_chr"]["chrX"]
    pcx["c"]["0"] = pcx["n_matrix"]            # chrX now overlaps at k=0 only
    R2[t_]["n_edsite_by_chr"]["chrX"] = pcx["n_matrix"]
ok, msg = expect_assert(lambda: B.derive_offset_by_chr(R2, off), "chrX: offset not decisive by chromosome")
record("M16c", "chrX given .edsite ids that overlap at k=0 only (an untestable chromosome becomes testable with a wrong offset)", "derive_offset_by_chr 'chrX: offset not decisive by chromosome'", ok, msg)

# M17: P2.3 refbase audit reader refuses an inconsistent file
rb0 = B.p23_refbase_summary()
record("M17_0", "unmutated P2.3 refbase reader: A/T at .edsite d=0 and at matrix d=+1 for every id", "p23_refbase_summary passes",
       rb0[("edsite_union_49_tissues", 0)][0] == rb0[("edsite_union_49_tissues", 0)][1] and rb0[("matrix_union_49_tissues", 1)][0] == rb0[("matrix_union_49_tissues", 1)][1],
       f"edsite d=0 {rb0[('edsite_union_49_tissues', 0)]}, matrix d=+1 {rb0[('matrix_union_49_tissues', 1)]}")
rbrows = V.read_tsv(B.P23_REFBASE)
tgt = [r for r in rbrows if r["id_set"] == "edsite_union_49_tissues" and r["offset_added_to_id"] == "+0"]
assert len(tgt) == 1
tgt[0]["n_ref_A"] = str(int(tgt[0]["n_ref_A"]) - 1)
with open(TMP / "refbase_mut.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(list(rbrows[0].keys()))
    for r in rbrows:
        w.writerow([r[h] for h in rbrows[0].keys()])
orig_rb = B.P23_REFBASE
try:
    B.P23_REFBASE = TMP / "refbase_mut.tsv"
    ok, msg = expect_assert(B.p23_refbase_summary, "edsite_union_49_tissues")
finally:
    B.P23_REFBASE = orig_rb
record("M17", "P2.3 refbase file: n_ref_A of the .edsite d=+0 row reduced by 1", "p23_refbase_summary self-consistency assertion names the row", ok, msg)

n_pass = sum(1 for r in results if r["tripped"])
with open(OUT / "selftest_mutations.tsv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    cols = ["mutation_id", "description", "check_that_must_trip", "tripped", "detail"]
    w.writerow(cols)
    for r in results:
        w.writerow([r[c] for c in cols])
cl = OUT / "claims.tsv"
rows = [r for r in V.read_tsv(cl) if r["claim_id"] != "S1C_V2"]
rows.append({"claim_id": "S1C_V2", "claim": "Gate/mutation self-test: each mutation trips the check it names (field-exact)",
             "value": f"{n_pass}/{len(results)} passed (M0, M0b, M13_0, M14_0, M16_0, M17_0 are positive controls; the other ids are mutations, each tripping the named check)",
             "source_file": "results/phase2/p47_s12v3/selftest_mutations.tsv", "source_row_or_column": "tripped column"})
with open(cl, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["claim_id", "claim", "value", "source_file", "source_row_or_column"])
    for r in rows:
        w.writerow([r["claim_id"], r["claim"], r["value"], r["source_file"], r["source_row_or_column"]])
print(f"{n_pass}/{len(results)} passed")
sys.exit(0 if n_pass == len(results) else 1)
