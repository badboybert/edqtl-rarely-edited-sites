# Addition 7 plan: does the host-gene expression signal colocalize with the outcome at the example loci?

Author: Bertrand Chin-Ming Tan. Fixed 2026-11-29 21:17 (+08:00), before any Addition 7 script exists. Author's order of
29 November (evening). Shared definitions: `../PLAN_COMMON.md`.

**Sentence this feeds:** at *MYOZ1* and *TRAP1* the expression QTL of the host gene itself colocalizes with the outcome.

## 0. What was known when this plan was written

- The edQTL colocalizations of the two sites with the outcomes (S4 Table), and the *MYOZ1* eQTL association profile
  drawn in Fig 2G (z-scores over the region).
- The *TRAP1* eQTL by eGFR colocalization exists as rows of `results/phase2/p26_dnase1/pairwise_coloc.tsv`; it was
  computed in phase 2 and I may have read it in an earlier session. Its values were not opened for this plan (only the
  first four columns, to find which rows exist).
- Not computed at any point: a colocalization of the *MYOZ1* eQTL with any outcome. No outcome statistic of the *MYOZ1*
  region was read for this plan.

## 1. *MYOZ1* (new computation, no download)

- Expression trait: all rows of `locus_plots/eqtl_MYOZ1_QTD000251.tsv` (eQTL Catalogue, GTEx atrial appendage, gene
  expression, gene ENSG00000177791; the region is the site chr10:73637911 +/- 1 Mb, the window of the screen's edQTL
  test). Filters as the project: standard error above 0; minor allele frequency above 0 and below 1.
- Outcomes: heart failure and atrial fibrillation, the screen's own extracts `results/stageB/outcome_HF.tsv` and
  `outcome_AF.tsv`, with the screen's filters (rsID present, standard error above 0, effect allele frequency above 0
  and below 1, first row per rsID).
- Join: on rsID, as the screen joined edQTL and outcome. The eQTL file lists a variant once per rsID; after the join
  one row is kept per variant (chromosome, position, reference, alternative), the first rsID in sorted order.
- Window rule of the screen: every variant shared by the two sets; at least 20 shared variants. The outcome extracts
  hold only variants that were tested for an edQTL in the screen's tissues, so the variant set is that of the screen;
  the number of shared variants is reported beside the number of eQTL variants in the region.
- `coloc.abf` (R package coloc), settings of `scripts/35_coloc_full_posteriors.R`: expression type quant, N = largest
  allele number / 2, MAF as given; outcome type cc with N and case share of that script (heart failure 241,501 and
  0.108; atrial fibrillation 1,030,836 and 0.059), MAF = effect allele frequency; p1 = p2 = 1e-4; p12 = 1e-5 (default)
  and 1e-6 (conservative). No calibration factor applies (it concerns the edQTL statistics only).
- Reported per outcome: number of variants, H0 to H4 at both priors, the lead variant of each trait and its P, the
  variant with the largest share of H4.

## 2. *TRAP1* (existing result, reported with its source)

Rows of `results/phase2/p26_dnase1/pairwise_coloc.tsv` with trait1 `eQTL:TRAP1:Adipose-Subcutaneous` and trait2 the
eGFR GWAS. The row used for the label: window 1,000 kb (the screen's window), unmodified standard errors. Every other
existing row of this pair (250 kb; other inputs or scales) is listed beside it. Both priors are in the file. Nothing is
recomputed by the first analysis; the re-derivation recomputes it if the inputs are on disk and says so if they are not.

## 3. Labels, by the screen's thresholds (`scripts/36_build_registry.py`, function `grade`)

At the default prior:

- **SHARED:** Strong (H4 of 0.80 or more and H4 / H3 of 5 or more) or Moderate (H4 of 0.50 or more and
  H4 / (H3 + H4) of 0.66 or more). The level is named.
- **DISTINCT:** H3 of 0.80 or more.
- **UNDECIDED:** anything else (the screen's Suggestive, Ambiguous and LowPower; the name is given).

The same label at the conservative prior is given beside it. If *MYOZ1* is not SHARED for an outcome the report says so
in those words.

## 4. Outputs

| # | Output | Role |
|---|---|---|
| 1 | *MYOZ1* eQTL by heart failure: posteriors at both priors, label | **Main** |
| 2 | *MYOZ1* eQTL by atrial fibrillation: posteriors at both priors, label | **Main** |
| 3 | *TRAP1* eQTL by eGFR: posteriors at both priors, label, source row | **Main** |
| 4 | Variant counts, lead variants, other existing *TRAP1* rows | Supplementary |

## 5. Rules of the order that needed a choice

1. "SHARED, DISTINCT or UNDECIDED by the screen's thresholds": section 3 (the screen's supported tiers are SHARED).
2. The join is on rsID because the screen's outcome extracts carry no position or alleles; coloc.abf uses neither.
3. Sample overlap: the heart-failure and atrial-fibrillation studies and GTEx are separate samples; nothing is adjusted.

## 6. Re-derivation and stop

One independent re-derivation with a different tool: approximate Bayes factors and the five posteriors written out in
Python from the same input files (no coloc package), both priors, both outcomes, and *TRAP1* if its inputs are on disk.
No further round.
