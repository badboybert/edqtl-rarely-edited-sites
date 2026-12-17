#!/usr/bin/env python
"""47_s12v3_verify_compare.py -- compare the Python build (47_s12v3_build.py) with the independent gawk
re-computation (47_s12v3_verify_awk.sh).  Two representations of the same tar: Python streaming vs
GNU tar | gzip | gawk.  Writes results/phase2/p47_s12v3/verify_awk_compare.tsv (per-comparison table) and
appends claims S1C_V* to claims.tsv (replacing earlier S1C_V* rows).

Run: python -I scripts/47_s12v3_verify_compare.py
"""
import sys, csv, collections, math
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "results/phase2/p47_s12v3"
AWK = OUT / "verify_awk"
ID2GENE = {"chr1_15490611": "CELA2B", "chr16_30068552": "ALDOA", "chr16_3678760": "DNASE1", "chr7_66740096": "RABGEF1"}
KS = list(range(-3, 4))


def read_tsv(p):
    with open(p, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def fnum(x):
    return None if x in ("", None) else float(x)


def compare(v3_rows, awk_exact, off_rows, awk_off, tol=1e-9):
    """Return (list of comparison dicts, list of mismatch dicts). Inputs are lists of dict-of-strings."""
    cmp_rows, bad = [], []

    def rec(kind, key, field, a, b, ok):
        d = {"kind": kind, "key": key, "field": field, "python": a, "awk": b, "ok": ok}
        cmp_rows.append(d)
        if not ok:
            bad.append(d)
    ax = {}
    for r in awk_exact:
        k = (ID2GENE[r["lookup_id"]], r["tissue"])
        assert k not in ax, f"awk duplicate {k}"
        ax[k] = r
    v3 = {}
    for r in v3_rows:
        k = (r["gene"], r["tissue"])
        assert k not in v3, f"v3 duplicate {k}"
        v3[k] = r
    assert set(ax) == set(v3), (len(ax), len(v3), list(set(ax) ^ set(v3))[:3])
    for k in sorted(v3):
        p, a = v3[k], ax[k]
        key = f"{k[0]}|{k[1]}"
        n_awk_rows = int(a["n_rows_with_id"])
        assert n_awk_rows in (0, 1), f"{key}: awk found {n_awk_rows} rows with the id (one-to-one violated)"
        present_py = p["tissue_status"] != "not assessed"
        rec("exact_row", key, "row_present", present_py, n_awk_rows == 1, present_py == (n_awk_rows == 1))
        if n_awk_rows == 1:
            rec("exact_row", key, "n_samples_in_matrix", p["n_samples_in_matrix"], a["n_cols"], int(p["n_samples_in_matrix"]) == int(a["n_cols"]))
            for pf, af in (("n_quantified", "n_quantified"), ("n_ratio_gt0", "n_gt0"), ("n_ratio_ge_0_01", "n_ge_0_01")):
                rec("exact_row", key, pf, p[pf], a[af], int(p[pf]) == int(a[af]))
            for pf, af in (("mean_editing_full", "mean"), ("median_editing", "median"), ("min_editing", "min"), ("max_editing", "max")):
                x, y = fnum(p[pf]), fnum(a[af])
                ok = x is not None and y is not None and abs(x - y) <= tol
                rec("exact_row", key, pf, p[pf], a[af], ok)
    # offset counts
    ao = {(r["tissue"], int(r["k"])): r for r in awk_off}
    seen_t = set()
    for r in off_rows:
        t = r["tissue"]
        seen_t.add(t)
        for k in KS:
            a = ao[(t, k)]
            rec("offset", f"{t}|k={k:+d}", "n_matrix_id_plus_k_in_edsite", r[f"n_matrix_id_plus_{k:+d}_in_edsite"], a["n_matrix_id_plus_k_in_edsite"],
                int(r[f"n_matrix_id_plus_{k:+d}_in_edsite"]) == int(a["n_matrix_id_plus_k_in_edsite"]))
            rec("offset", f"{t}|k={k:+d}", "n_matrix_rows", r["n_matrix_ids"], a["n_matrix_rows"], int(r["n_matrix_ids"]) == int(a["n_matrix_rows"]))
    assert seen_t == {t for t, _ in ao}, "tissue sets differ between python and awk offset tables"
    return cmp_rows, bad


def main():
    v3 = read_tsv(OUT / "kidney_editing_levels_v3.tsv")
    off = read_tsv(OUT / "offset_derivation.tsv")
    ax = read_tsv(AWK / "awk_exact_rows.tsv")
    ao = read_tsv(AWK / "awk_offset_counts.tsv")
    cmp_rows, bad = compare(v3, ax, off, ao)
    with open(OUT / "verify_awk_compare.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["kind", "key", "field", "python", "awk", "ok"])
        for d in cmp_rows:
            w.writerow([d[c] for c in ("kind", "key", "field", "python", "awk", "ok")])
    byk = collections.Counter(d["kind"] for d in cmp_rows)
    badk = collections.Counter(d["kind"] for d in bad)
    msg = (f"python-vs-gawk comparisons: exact_row {byk['exact_row']} (mismatches {badk['exact_row']}), "
           f"offset {byk['offset']} (mismatches {badk['offset']}); exact-row tolerance 1e-9 on mean/median/min/max, integers exact")
    print(msg)
    for d in bad[:20]:
        print("MISMATCH", d)
    # claims
    cl = OUT / "claims.tsv"
    rows = [r for r in read_tsv(cl) if not r["claim_id"].startswith("S1C_V")]
    n_site_tissue = len({(r["gene"], r["tissue"]) for r in v3})
    rows.append({"claim_id": "S1C_V1",
                 "claim": "Independent re-computation (GNU tar | gzip | gawk; ids written as edsite pos - 1 in the shell script) reproduces the Python results",
                 "value": msg + f"; {n_site_tissue} site x tissue rows, 49 tissues x 7 offsets",
                 "source_file": "results/phase2/p47_s12v3/verify_awk_compare.tsv",
                 "source_row_or_column": "ok column (all True required); inputs verify_awk/awk_exact_rows.tsv, verify_awk/awk_offset_counts.tsv"})
    with open(cl, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["claim_id", "claim", "value", "source_file", "source_row_or_column"])
        for r in rows:
            w.writerow([r["claim_id"], r["claim"], r["value"], r["source_file"], r["source_row_or_column"]])
    if bad:
        sys.exit(1)


if __name__ == "__main__":
    main()
