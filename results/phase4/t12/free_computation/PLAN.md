# Free computation plan: does the edQTL profile mirror the host-gene eQTL profile?

Author: Bertrand Chin-Ming Tan. Fixed 2026-11-28 17:46 (+08:00), before any script for it exists. Author's order of
28 November. Shared definitions: `../PLAN_COMMON.md`.

**Abstract sentence this feeds:** at these sites the edQTL association profile mirrors the host-gene eQTL profile across
the locus.

## 1. Data

Only `results/phase4/t11/A6_coloc_call_pilot/work/harm_<Tissue>.tsv` (aorta, pancreas, whole blood): per pair of an
editing site and its host gene, and per shared variant, the edQTL effect and standard error and the host-gene eQTL
effect and standard error, already harmonised to the same variant and alternative allele. The median of each site comes
from the editing-level matrix (C1). 206 pairs: 91 with a median of zero and 115 above; 44 and 46 host genes, 12 of them
in both strata. Every pair has at least 1,706 shared variants.

## 2. Computation

- z = effect / standard error, for each statistic and variant.
- Per pair: Spearman correlation of the edQTL z with the eQTL z across all shared variants of the file.
- Per host gene and stratum: the median of its pairs' correlations, tissues pooled.
- Per stratum: the median over host genes.
- Test: one-sided Wilcoxon rank-sum test on the host-gene values, median-zero stratum lower than the other.

## 3. Outcome

- **MIRRORS:** the median in the median-zero stratum is negative, and it is lower than in the other stratum with P under 0.05.
- **DOES NOT MIRROR:** otherwise.
- No absolute threshold on the size of the correlation.

## 4. Outputs

| # | Output | Role |
|---|---|---|
| 1 | Median correlation per stratum (one value per host gene), the test, the category | **Main** |
| 2 | The same with the 12 host genes present in both strata left out | Supplementary row |
| 3 | The same with Pearson correlation | Supplementary row |
| 4 | Per-pair table | Supplementary row |

Not run: further tissues; other windows; any colocalization; any test per pair.

## 5. Statements the report must carry

- The pairs come from the disease screen, not from all pairs whose lead is a host-gene eQTL.
- Neither set of statistics is the official call set: the edQTL values are the all-association files and the eQTL values
  the EBI re-computation.
- Variants at a locus are in linkage disequilibrium, so the per-pair correlation has no simple standard error; the test
  is across host genes.

## 6. Rules that cannot be followed as written, and the smallest change

1. **"Lower than in the other stratum (rank test)"** needs a level; P under 0.05, one-sided, is fixed in section 3.
2. **Type of correlation** was not given; Spearman is the main one and Pearson a supplementary row.
3. **Twelve host genes are in both strata,** so the two samples are not fully independent. Kept as ordered; output 2
   shows the result without them.

## 7. Run time and re-derivation

Seconds. One re-derivation (C6).
