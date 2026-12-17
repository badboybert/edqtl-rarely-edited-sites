# Independent spot check of `site_edited_strand_new.tsv` — 2026-11-28

**Verdict: PASS** (no error found in the sample or in the whole-file checks).

File checked: `results/phase4/t12/strand_step/site_edited_strand_new.tsv`
Script: `verify_refbase.R` (R 4.4.1, base R `url()`/`readLines`; no Python). Run from the project root.

## Sample against Ensembl REST (GRCh38, plus strand)
- Sample: 300 rows, `set.seed(4812); sample(nrow(d), 300)`.
- Endpoint: `https://rest.ensembl.org/sequence/region/human/<chrom>:<pos>..<pos>:1?content-type=text/plain`, one GET per site, 0.1 s pause, up to 6 tries. No other service used.
- Fetched: 300 / 300. Agree with `ref_base_plus`: 300. Disagree: 0. Not fetched: 0.
- `edited_strand` follows the rule (A -> +, T -> -, else nonAT) in 300 / 300.
- Sample composition: 158 A / 142 T in the file, 158 A / 142 T from Ensembl.
- Zero errors in 300 bounds the file-wide error rate at about 1% (95% upper bound, rule of three); it does not prove every row.
- Per-site results: `sample_comparison.tsv`.

## Whole-file checks (all 31,462 rows)
| Check | Result |
|---|---|
| Data rows (file lines minus header) | 31,462 (31,463 lines) |
| Duplicated `editing_site` | 0 |
| `editing_site` not matching `chr<1-22,X,Y,M>_<pos>` | 0 |
| `ref_base_plus` not a single A/C/G/T | 0 |
| `edited_strand` inconsistent with `ref_base_plus` | 0 |
| Empty fields or leading/trailing whitespace | 0 |
| Sites already in `results/phase2/p48_rederive/site_host_v3_allsites.tsv` (16,590 rows) | 0 |

Base by strand: A/+ 16,571; T/- 14,891. These match `refbase_new_meta.json`.

## Observations (not failures)
- No row has `ref_base_plus` C or G, so `edited_strand` is never `nonAT`. The `nonAT` branch is therefore untested by this file.
- Autosomes only (chr1-chr22); no chrX, chrY or chrM sites.
- 31,462 + 16,590 = 48,052, which equals the row count of `site_host_v3_t12.tsv` and the count in `86_refbase.log`.

## Files in this folder
`verify_refbase.R`, `sample_comparison.tsv`, `REPORT.md`, plus two by-products of the run: `fetch_cache.tsv` (per-site resume cache) and `result.rds`.
