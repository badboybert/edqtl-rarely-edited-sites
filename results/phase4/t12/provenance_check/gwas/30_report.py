# Author: Bertrand Chin-Ming Tan
# Provenance check, item 2: one table of what was compared for each stored GWAS file (from local_*.json, remote_compare.json,
# catalog_*.json and the saved public meta files). Writes RESULT.md and summary.json. No analysis.
# Run: python -X utf8 -I 30_report.py
import os, re, json
HERE = os.path.dirname(os.path.abspath(__file__)); J = lambda n: json.load(open(os.path.join(HERE, n), encoding="utf-8")); R = J("remote_compare.json")
NAME = {"eGFR": "estimated glomerular filtration rate", "CKD": "chronic kidney disease", "HF": "heart failure", "Stroke": "stroke", "NAFLD": "nonalcoholic fatty liver disease", "AF": "atrial fibrillation"}
BUILD = {"eGFR": "GRCh37 (column Pos_b37; public readme)", "CKD": "GRCh37 (column Pos_b37; public readme)"}
strip = lambda L: [x.rstrip("\r") for x in L]; S = {}; rows = []
for k, r in R.items():
    L = J("local_%s.json" % k); C = J("catalog_%s.json" % r["accession"]); meta = [f for f in os.listdir(HERE) if f.startswith("public_%s_" % r["accession"]) and f.endswith("meta.yaml")]
    my = open(os.path.join(HERE, meta[0]), encoding="utf-8").read() if meta else ""; build = BUILD.get(k) or (re.search(r"genome_assembly: (\S+)", my).group(1) + " (public meta file)"); msz = re.search(r"sample_size: (\d+)", my)
    hdr = strip(r["remote_header"]) == L["header"]; five = strip(r["remote_first_rows"]) == L["first_rows"]      # the remote text keeps a carriage return that the local reader drops
    ok = r["size_equal"] and r["first_mib_equal"] and r["last_mib_equal"] and hdr and five and r["md5_equal"] is not False
    S[k] = dict(outcome=NAME[k], accession=r["accession"], pubmed_id=C["pubmed_id"], local_file=os.path.basename(L["path"]), public_file=r["remote"], bytes=L["bytes"], size_equal=r["size_equal"], local_md5=L["md5"], published_md5=r["published_md5"], md5_equal=r["md5_equal"],
                first_and_last_mib_identical=r["first_mib_equal"] and r["last_mib_equal"], header_identical=hdr, first_five_rows_identical=five, columns=L["header"], genome_build=build, data_rows=L["data_rows"], catalog_snp_count=C.get("snp_count"),
                catalog_sample=C["initial_sample_size"], meta_sample_size=int(msz.group(1)) if msz else None, file_n_column=L["n_column"], file_n_max=L["n_max"], confirmed=bool(ok))
    rows.append("| %s | %s (PMID %s) | `%s` | %s bytes, equal | %s | identical | identical (%d columns) | %s | %s rows; catalog field %s | catalog: %s%s%s | **%s** |" % (
        NAME[k], r["accession"], C["pubmed_id"], os.path.basename(L["path"]), format(L["bytes"], ","), ("equal to the published MD5 (" + r["published_md5"] + ")") if r["md5_equal"] else "no MD5 published in the folder (local " + L["md5"] + ")",
        len(L["header"]), build, format(L["data_rows"], ","), format(int(C["snp_count"]), ",") if C.get("snp_count") else "not given", C["initial_sample_size"], ("; public meta file: " + format(int(msz.group(1)), ",")) if msz else "",
        ("; largest value of `%s` in the file: %s" % (L["n_column"], format(int(L["n_max"]), ","))) if L["n_column"] else "", "confirmed" if ok else "NOT CONFIRMED"))
assert all(v["size_equal"] and v["first_and_last_mib_identical"] and v["header_identical"] and v["first_five_rows_identical"] for v in S.values())
json.dump(S, open(os.path.join(HERE, "summary.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False)
T = ["# Stored GWAS summary statistics against their public records", "", "Author: Bertrand Chin-Ming Tan. Checked 30 November 2026 by the author's order (data availability, item 2). Checks of provenance only; no analysis.", "",
     "For each stored file: the GWAS Catalog study record (REST API v2, `catalog_<accession>.json`), the listing of the accession's summary-statistics folder, its `md5sum.txt` where one exists, its meta or readme file (`public_*`), the exact size of the public file, and the first and last 1 MiB of its bytes fetched by HTTP range and compared with the same bytes of the stored file. The header and the first five data rows (variant, alleles, effect estimate, standard error, P value) were decompressed from the public bytes and compared with the stored file. No public file was downloaded whole.", "",
     "| Outcome | Accession | Stored file | Size | Whole-file MD5 | First and last 1 MiB | Header and first five rows | Genome build | Variants | Sample size | Verdict |", "|---|---|---|---|---|---|---|---|---|---|---|"] + rows + ["",
     "Points on record:", "",
     "1. **All six files are confirmed.** Three are identical to the public file by whole-file MD5 (heart failure, stroke, nonalcoholic fatty liver disease). The other three folders publish no MD5; for them the size is equal to the byte and the first and last 1 MiB are identical (estimated glomerular filtration rate, chronic kidney disease, atrial fibrillation).",
     "2. **Atrial fibrillation.** The stored `AF.h.tsv.gz` is the harmonised file of GCST006414 (Nielsen et al. 2018): `30061737-GCST006414-EFO_0000275.h.tsv.gz`.",
     "3. **Variant counts.** The number of data rows in each file is close to, and not equal to, the `snp_count` field of the catalog record, which describes the study and not the deposited file (harmonised files drop or keep variants). The comparison of record is the file itself.",
     "4. **Chronic kidney disease, sample size.** The catalog record gives up to 64,164 cases and 561,055 controls; the largest per-variant sample size in the file is %s. The file is the one deposited in the accession's folder (`CKD_overall_EA_JW_20180223_nstud23.dbgap.txt.gz`, European ancestry). The manuscript gives no sample size for this outcome." % format(int(S["CKD"]["file_n_max"]), ","),
     "5. **Genome build.** The files for estimated glomerular filtration rate, chronic kidney disease and heart failure are in GRCh37; the three harmonised files are in GRCh38. The screen joined outcomes to edQTL variants by rsID, so the build does not enter.",
     "6. **Heart failure, standard errors (question raised in `addition7/RESULTS.md`).** Resolved. The stored file is byte-identical (MD5) to the public file of GCST90728695, whose record and meta file give 139,533 cases and 1,568,809 controls (1,708,342). Its standard errors are therefore those of the full meta-analysis; the largest per-variant `N_total` in the file is %s. The smaller sample size written in the screen's scripts was the value in the file's first rows and did not enter any posterior." % format(int(S["HF"]["file_n_max"]), ","), ""]
open(os.path.join(HERE, "RESULT.md"), "w", encoding="utf-8", newline="\n").write("\n".join(T)); print("\n".join(rows))
