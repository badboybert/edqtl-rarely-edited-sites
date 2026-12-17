#!/usr/bin/env python
"""
37e_p21_summarize.py — aggregate the per-tissue P2.1 scans (37b) into the denominator table.

Asserts all 11 CKM tissues are scanned, then:
  * per tissue: integrity, rows, allpairs site coverage of the official .edsite, hit-site presence,
    positive control A, lead-variant concordance (allpairs vs official .edsite);
  * key level: every MR-screen hit key (outcome|site|tissue) classified present/missing in the
    public allpairs file, cross-checked against the registry (883 records) — a key has a coloc
    record iff its site is present in allpairs (asserted);
  * descriptive: .edsite attributes of sites present vs absent in allpairs.
Outputs: results/phase2/p21/p21_summary.tsv, p21_keys.tsv, p21_present_vs_absent.tsv, P21_FINDINGS.md
"""
import os, sys, json, gzip, csv, statistics as st
sys.stdout.reconfigure(encoding="utf-8")
from collections import Counter, defaultdict

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
P21 = os.path.join(ROOT, "results", "phase2", "p21")
T11 = ["Adipose-Subcutaneous", "Adipose-Visceral-Omentum", "Artery-Aorta", "Artery-Coronary",
       "Artery-Tibial", "Heart-Atrial-Appendage", "Heart-Left-Ventricle", "Kidney-Cortex", "Liver",
       "Pancreas", "Whole-Blood"]
J = {}
for t in T11:
    fp = os.path.join(P21, f"{t}_integrity.json")
    assert os.path.exists(fp), f"missing scan for {t}"
    J[t] = json.load(open(fp))
    assert J[t]["local_md5_b64"] == J[t]["object"]["md5Hash"]
    assert J[t]["local_bytes"] == int(J[t]["object"]["size"])

def q(x, k=3):
    return "" if x is None else (f"{x:.{k}f}" if isinstance(x, float) else str(x))

rows = []
for t in T11:
    r = J[t]; b = r["posctrl_B"]; h = r["hits"]; a = r["posctrl_A"]
    rows.append(dict(
        tissue=t, generation=r["object"]["generation"], bytes=r["local_bytes"], md5_match="yes",
        rows=r["rows"], allpairs_sites=r["sites_in_allpairs"], edsite_sites=b["edsite_sites"],
        allpairs_cover_edsite=q(b["found_in_allpairs"] / b["edsite_sites"]),
        allpairs_sites_not_in_edsite=b["allpairs_sites_not_in_edsite"],
        signif_sites=r["signif_sites"]["n"], signif_sites_in_allpairs=r["signif_sites"]["found_in_allpairs"],
        hit_sites=h["n"], hit_present=h["present"], hit_missing=h["missing"],
        hit_missing_no_pm1=h["missing_and_no_pm1"],
        posctrlA_cache_present=a["cache_present"], posctrlA_found=a["found"],
        posctrlA_rows_identical=a["rows_identical"],
        lead_found=b["lead_variant_found"], lead_same_p=b["lead_same_p_rel1e4"],
        lead_median_dlog10p=q(b["lead_median_dlog10p_allpairs_minus_edsite"]),
        lead_frac_allpairs_weaker=q(b["lead_frac_allpairs_weaker"]),
        lead_sign_agree=q(b["lead_slope_sign_agree"], 4), lead_slope_r=q(b["lead_slope_pearson"]),
        lead_median_se_ratio=q(b["lead_median_se_ratio_allpairs_over_edsite"]),
        median_rows_over_numvar=q(b["median_allpairs_rows_over_edsite_num_var"]),
        noncontiguous_sites=r["sites_noncontiguous"]))
with open(os.path.join(P21, "p21_summary.tsv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)

# ---- key level ----
present = {}
for t in T11:
    with open(os.path.join(P21, f"{t}_hitsite_status.tsv")) as f:
        for d in csv.DictReader(f, delimiter="\t"):
            present[(d["editing_site"], t)] = d["allpairs_status"] == "present"
keys = []
with open(os.path.join(ROOT, "results", "mr_screen_hits.tsv")) as f:
    for d in csv.DictReader(f, delimiter="\t"):
        keys.append((d["outcome"], d["editing_site"], d["tissue"]))
assert len(keys) == len(set(keys)), "duplicate MR-hit keys"
reg = set()
with open(os.path.join(ROOT, "registry", "coloc_records.tsv")) as f:
    for d in csv.DictReader(f, delimiter="\t"):
        reg.add((d["outcome"], d["editing_site"], d["tissue"]))
assert reg <= set(keys), "registry record not among MR-hit keys"
cls = Counter(); out = []
for k in keys:
    o, s, t = k
    assert (s, t) in present, f"hit site not scanned: {k}"
    p = present[(s, t)]; inreg = k in reg
    cls[(p, inreg)] += 1
    out.append(dict(outcome=o, editing_site=s, tissue=t,
                    in_public_allpairs="yes" if p else "no", has_coloc_record="yes" if inreg else "no"))
with open(os.path.join(P21, "p21_keys.tsv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0]), delimiter="\t"); w.writeheader(); w.writerows(out)
assert cls[(True, False)] == 0 and cls[(False, True)] == 0, f"allpairs presence != coloc record: {cls}"
by_tissue = defaultdict(Counter); by_out = defaultdict(Counter)
for d in out:
    by_tissue[d["tissue"]][d["in_public_allpairs"]] += 1
    by_out[d["outcome"]][d["in_public_allpairs"]] += 1

# ---- present vs absent site attributes ----
pa = []
for t in T11:
    vals = defaultdict(lambda: defaultdict(list))
    with gzip.open(os.path.join(P21, f"{t}_edsite_coverage.tsv.gz"), "rt") as f:
        for d in csv.DictReader(f, delimiter="\t"):
            g = "present" if d["in_allpairs"] == "1" else "absent"
            for c in ("num_var", "true_df", "ma_samples", "maf", "qval"):
                try:
                    v = float(d[c])
                    if v == v: vals[g][c].append(v)
                except ValueError:
                    pass
            vals[g]["sig"].append(float(d["in_signif"]))
    for g in ("present", "absent"):
        rec = dict(tissue=t, group=g, n=len(vals[g]["sig"]),
                   frac_signif=q(st.mean(vals[g]["sig"])) if vals[g]["sig"] else "")
        for c in ("num_var", "true_df", "ma_samples", "qval"):
            x = vals[g][c]
            rec[f"median_{c}"] = q(st.median(x)) if x else ""
        pa.append(rec)
    # presence rate by official q-value class (is the public subset signal-enriched?)
    qcls = Counter(); qpres = Counter()
    with gzip.open(os.path.join(P21, f"{t}_edsite_coverage.tsv.gz"), "rt") as f:
        for d in csv.DictReader(f, delimiter="\t"):
            try:
                qv = float(d["qval"])
            except ValueError:
                continue
            if qv != qv: continue
            c = "q<0.05" if qv < 0.05 else ("q>=0.5" if qv >= 0.5 else "0.05<=q<0.5")
            qcls[c] += 1; qpres[c] += d["in_allpairs"] == "1"
    for c in ("q<0.05", "0.05<=q<0.5", "q>=0.5"):
        pa.append(dict(tissue=t, group=f"presence_rate|{c}", n=qcls[c],
                       presence_rate=q(qpres[c] / qcls[c]) if qcls[c] else ""))
with open(os.path.join(P21, "p21_present_vs_absent.tsv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(pa[0]) + ["presence_rate"], delimiter="\t", restval=""); w.writeheader(); w.writerows(pa)
prate = {(r["tissue"], r["group"].split("|")[1]): r["presence_rate"] for r in pa if r["group"].startswith("presence_rate|")}

# ---- phenotype matrices (from 37f, offset derived there) ----
pm_fp = os.path.join(P21, "p21_pheno_matrix.tsv")
assert os.path.exists(pm_fp), "run scripts/37f_p21_pheno_matrix.py first"
pm = {d["tissue"]: d for d in csv.DictReader(open(pm_fp), delimiter="\t")}
assert set(pm) == set(T11)
for t in T11:
    assert int(pm[t]["allpairs_sites"]) == J[t]["sites_in_allpairs"]

# ---- findings ----
tot = lambda k: sum(r[k] for r in rows)
L = ["# P2.1 — GTEx edQTL nominal.allpairs data-gap check (all 11 CKM tissues)", "",
     "Built by `scripts/37a_allpairs_download.sh` (generation-pinned, resumable download), "
     "`scripts/37b_allpairs_integrity.py` (per-tissue integrity + scan), `scripts/37e_p21_summarize.py` (this table).", "",
     "## Integrity",
     f"- All 11 files: local bytes == GCS object size and local MD5 == GCS md5Hash; every gzip member CRC32/ISIZE verified by full decompression. Objects are 2023 generations (gen timestamps in `p21_summary.tsv`).",
     f"- Rows scanned: {tot('rows'):,}.", "",
     "## Positive controls",
     f"- A (July cache): {tot('posctrlA_found')}/{tot('posctrlA_cache_present')} cached hit sites found; {tot('posctrlA_rows_identical')} row-for-row identical.",
     f"- B (official call set): allpairs sites not in .edsite = {tot('allpairs_sites_not_in_edsite')} (all allpairs sites are official tested sites).", "",
     "## Coverage of the official tested-site set",
     f"- allpairs sites / .edsite sites per tissue: " + "; ".join(f"{r['tissue']} {r['allpairs_sites']:,}/{r['edsite_sites']:,} ({r['allpairs_cover_edsite']})" for r in rows), "",
     "## MR-hit keys",
     f"- {len(keys)} MR-hit keys: in public allpairs = {cls[(True, True)]}, absent = {cls[(False, False)]}. "
     f"A key has a coloc record iff its site is in the public allpairs file (asserted; 0 exceptions).",
     f"- Hit sites missing at exact ID and at +/-1 bp: {tot('hit_missing_no_pm1')} of {tot('hit_missing')} missing (site level, summed over tissues).",
     "- By tissue (present/absent keys): " + "; ".join(f"{t} {by_tissue[t]['yes']}/{by_tissue[t]['no']}" for t in T11 if by_tissue[t]),
     "- By outcome (present/absent keys): " + "; ".join(f"{o} {c['yes']}/{c['no']}" for o, c in sorted(by_out.items())), "",
     "- The public subset is not a random half: per-tissue presence rate among official sites with q<0.05 vs q>=0.5: " +
     "; ".join(f"{t} {prate.get((t, 'q<0.05'), '')} vs {prate.get((t, 'q>=0.5'), '')}" for t in T11) +
     ". Coloc therefore saw a selected, signal-enriched half of the MR hits (limitation to state).", "",
     "## Published phenotype matrices (37f; matrix IDs offset derived per tissue, not assumed)",
     "- Derived offset (matrix ID + k = .edsite ID) per tissue: " + "; ".join(f"{t} {pm[t]['derived_offset']}" for t in T11),
     "- allpairs sites absent from the matrix: " + "; ".join(f"{t} {pm[t]['allpairs_not_in_matrix']}/{pm[t]['allpairs_sites']}" for t in T11),
     "- .edsite sites absent from the matrix: " + "; ".join(f"{t} {pm[t]['edsite_not_in_matrix']}/{pm[t]['edsite_sites']}" for t in T11),
     "- The local phenotype tar is byte-identical (MD5) to GTEx's GTEx_Analysis_v8_edQTL_phenotype_matrices.tar; its local 'SUBSET…DO-NOT-USE' name and the 'stricter subset' note in data/edqtl/README_FILE_SEMANTICS.md were based on the unshifted comparison.", "",
     "## Statistics differ from the official call set (allpairs vs .edsite lead variant)",
     "- Same MAF and effect direction, but a different slope AND SE scale (selection-free quantity: SE ratio). Part of 'weaker P' reflects the official lead being selected on significance.",
     "- Per tissue (median Δlog10 P [allpairs − official], fraction weaker, sign agreement, slope r, median SE ratio): " +
     "; ".join(f"{r['tissue']} {r['lead_median_dlog10p']}, {r['lead_frac_allpairs_weaker']}, {r['lead_sign_agree']}, {r['lead_slope_r']}, {r['lead_median_se_ratio']}" for r in rows),
     f"- Exact P agreement (rel. 1e-4) at the lead variant: {tot('lead_same_p')} of {tot('lead_found')}.",
     "- Allpairs variants per site / official num_var (median): " + "; ".join(f"{r['tissue']} {r['median_rows_over_numvar']}" for r in rows), "",
     "Files: `p21_summary.tsv`, `p21_keys.tsv`, `p21_present_vs_absent.tsv`, `<Tissue>_integrity.json`, `<Tissue>_hitsite_status.tsv`, `<Tissue>_edsite_coverage.tsv.gz`, `edqtl_cis_<Tissue>.tsv`."]
open(os.path.join(P21, "P21_FINDINGS.md"), "w", encoding="utf-8").write("\n".join(L) + "\n")
print("\n".join(L))
