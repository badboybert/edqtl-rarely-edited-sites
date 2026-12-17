# Addition 5 results: what the processed editing value is at rarely edited sites

Author: Bertrand Chin-Ming Tan. 29 November 2026. Author's order of 29 November (evening). Plan: `PLAN.md` in this folder, fixed 21:17 before any value was loaded. Run once; one independent re-derivation; no further round. No manuscript text.

**Sentence it feeds:** At rarely edited sites, adjusting editing values for host-gene expression and then ranking them turns the samples with no edited read into a reversed copy of host-gene expression, which predicts the direction of the editing QTL.

**Outcome.** The first half is supported with the primary combination: **ZEROS REVERSE EXPRESSION**. The second half meets its rule, **PREDICTS DIRECTION**, but the prediction does not separate the two directions among rarely edited sites, and both labels are lost when samples below 20 reads receive the site mean instead of the site median. The sentence as worded is supported only for the combination of site median and rank-based normalization.

## Main outputs (primary combination: zero clipped to 0.001; site median for samples below 20 reads; log2(TPM + 1) regressed out; rank-based inverse normal)

| Output | Label | Rarely edited sites | Other sites |
|---|---|---|---|
| 1. Among samples with a level of zero, the processed value against host-gene TPM: host genes (within tissue) with a negative correlation | **ZEROS REVERSE EXPRESSION** | 1,834 of 2,131, 86.1% (84.5% to 87.5%); by pair 6,484 of 7,496, 86.5%; median correlation -1 | 346 of 856, 40.4% (36.4% to 44.7%); by pair 1,051 of 2,235, 47.0%; median 1 |
| 2. Predicted direction (sign of r times the eQTL slope) against the observed edQTL direction: host genes agreeing | **PREDICTS DIRECTION** | 1,662 of 2,028, 82.0% (79.8% to 84.1%); by pair 6,093 of 7,496 (81.3%) | 396 of 1,000, 39.6% (36.0% to 43.5%); by pair 1,740 of 4,140 (42.0%) |
| 2, beside it. Median observed slope / predicted slope | none | 0.50 (median absolute r 0.81) | -2.74 (median absolute r 0.15) |

Pairs entering output 1: 7,496 of 7,802 rarely edited and 2,235 of 4,140 other (at least 10 zero samples and a defined correlation). 306 rarely edited pairs have no value for either output: every measured sample is zero, so the rebuilt value is constant.

### The three example sites

| Gene | Site, tissue | Samples: all / zero / with an edited read / below 20 reads | Output 1 correlation | r | eQTL slope | Predicted slope | Observed slope | Observed / predicted | Directions agree |
|---|---|---|---|---|---|---|---|---|---|
| *TNFRSF14* | chr1:2561775, Pancreas | 305 / 295 / 7 / 3 | -1 | -0.89 | 0.430 | -0.384 | -0.150 | 0.39 | yes |
| *MYOZ1* | chr10:73637911, Heart-Atrial-Appendage | 372 / 320 / 4 / 48 | -1 | -0.95 | 1.081 | -1.024 | -0.884 | 0.86 | yes |
| *TRAP1* | chr16:3678761, Adipose-Subcutaneous | 581 / 359 / 123 / 99 | -1 | -0.45 | 0.933 | -0.415 | -0.296 | 0.71 | yes |

## What limits the reading (each from the run or its re-derivation)

1. **Output 1 is a sign.** The zero samples share one value before adjustment, so after adjustment and ranking their order is the order of expression, reversed or not according to the sign of one regression slope (the adjusted level on expression). The correlation is exactly -1 or +1 in every pair. Output 1 says that this slope is positive at 83.1% of rarely edited pairs (54.6% at other sites): the few samples with an edited read are the higher-expression ones.
2. **The sign of r does not separate the directions among rarely edited sites.** The edQTL ran opposite to the eQTL at 6,002 of 6,484 (92.6%) pairs where r was negative and at 921 of 1,012 (91.0%) where r was positive (where the prediction is "same direction"). The rule "always opposite" is right more often than the prediction. The 306 pairs with no value were opposite at 292 of 306 (95.4%).
3. **At other sites the prediction is wrong more often than right** (396 of 1,000, 39.6% host genes agreeing): opposite at 982 of 2,298 (42.7%) where r was negative and 1,084 of 1,842 (58.8%) where r was positive.
4. **Both labels depend on the value given to samples below 20 reads.** With the site mean, output 1 is 336 of 2,131, 15.8% and output 2 is 491 of 2,024, 24.3%. The second analyst's two further fills (not in the plan): samples dropped, 64.0% and 65.0%; a random measured value, 63.9% of pairs for output 2.
5. **Output 2 needs the rank-based normalization.** Under the z-score the adjusted value is uncorrelated with expression by construction and agreement is 990 of 1,915, 51.7%.
6. **Size.** The observed slope is about half the predicted one at rarely edited sites, and the ratio falls as the zero share rises (second analyst: 1.02, 0.56 and 0.34 in the three upper bands).
7. **Not modelled:** the editing principal components and other covariates of the released analysis. Which fill and which normalization the released analysis used is not documented.

## Supplementary rows

### By share of samples with no edited read (site classes pooled, primary combination)

| Share of unedited samples | Pairs | Output 1: host genes negative | Output 2: host genes agreeing |
|---|---|---|---|
| under 50% | 4,132 | 346 of 856, 40.4% (36.4% to 44.7%) | 396 of 1,000, 39.6% (36.0% to 43.5%) |
| 50% to under 80% | 1,731 | 683 of 746, 91.6% (89.1% to 93.9%) | 578 of 730, 79.2% (75.2% to 83.1%) |
| 80% to under 95% | 2,673 | 924 of 1,007, 91.8% (90.0% to 93.4%) | 859 of 983, 87.4% (84.8% to 89.9%) |
| 95% or more | 3,406 | 1,042 of 1,321, 78.9% (76.8% to 81.0%) | 1,006 of 1,242, 81.0% (78.7% to 83.2%) |

### The eight combinations (host genes within tissue)

| Zero value; samples below 20 reads; normalization | Output 1, rarely edited | Output 2, rarely edited | Output 1, other | Output 2, other |
|---|---|---|---|---|
| clip to 0.001; site median; rank-based inverse normal (**primary**) | 1,834 of 2,131, 86.1% | 1,662 of 2,028, 82.0% | 346 of 856, 40.4% | 396 of 1,000, 39.6% |
| offset; site median; rank-based inverse normal | 1,775 of 2,131, 83.3% | 1,606 of 2,018, 79.6% | 413 of 856, 48.2% | 390 of 1,004, 38.8% |
| clip to 0.001; site mean; rank-based inverse normal | 336 of 2,131, 15.8% | 491 of 2,024, 24.3% | 301 of 856, 35.2% | 395 of 999, 39.5% |
| offset; site mean; rank-based inverse normal | 562 of 2,131, 26.4% | 702 of 1,974, 35.6% | 315 of 856, 36.8% | 391 of 1,007, 38.8% |
| clip to 0.001; site median; z-score | 1,834 of 2,131, 86.1% | 990 of 1,915, 51.7% | 346 of 856, 40.4% | 568 of 995, 57.1% |
| offset; site median; z-score | 1,775 of 2,131, 83.3% | 1,022 of 1,928, 53.0% | 413 of 856, 48.2% | 595 of 1,003, 59.3% |
| clip to 0.001; site mean; z-score | 336 of 2,131, 15.8% | 957 of 1,960, 48.8% | 301 of 856, 35.2% | 573 of 993, 57.7% |
| offset; site mean; z-score | 562 of 2,131, 26.4% | 1,007 of 1,917, 52.5% | 315 of 856, 36.8% | 582 of 1,006, 57.9% |

### Output 1 among samples below 20 reads (primary combination)

Rarely edited: 1,721 of 1,959, 87.9% (86.3% to 89.4%) host genes negative. Other: 422 of 964, 43.8% (39.5% to 48.2%).

### Simulation row at a zero share near 98%

Stated before running: true editing level 0.0004 in every sample; depth as in Addition 2 (mean 40, size 5); primary combination; the genotype affects expression only; ten seeds of 20,000 replicates.

- Zero share reached among measured samples: 97.9%.
- Yield (kept replicates whose edQTL reached P under 1e-5): mean 83.9%, range 83.6% to 84.3% over seeds.
- Opposite to the eQTL among those: mean 88.2%, range 87.9% to 88.5%; pooled 147,733 of 167,569 (88.2%).
- No seed had too few significant replicates. Second analyst, one further seed outside the plan: samples below 20 reads dropped, yield 50.9% and opposite 71.3%; z-score, no replicate reached the threshold.

### Comparison with the T11 expression-adjustment test (A2)

T11 took the slope b of the editing level on expression and predicted the edQTL slope as -b x a / sqrt(1 - b^2). It did not rank the adjusted values, so the zero samples stayed tied and carried no expression signal. Addition 5 builds the adjusted and ranked value and correlates it with expression.

On the 7,235 rarely edited pairs in both, the T11 prediction agreed with the observed direction at 63.8% and the Addition 5 prediction at 81.5%. Two-by-two: both agree 4,507; Addition 5 only 1,393; T11 only 108; neither 1,227. The two predictions point the same way at 79.3% of these pairs. At the 4,063 other pairs: T11 37.4%, Addition 5 41.8%.
The two agree where they overlap in this sense: T11 found that an unranked adjustment does not account for the direction; Addition 5 finds that ranking the adjusted value raises agreement above the 80% line at rarely edited sites, without the sign of the prediction carrying information within that class (point 2).

### Counts

11,942 entering pairs in the nine tissues (7,802 rarely edited, 4,140 other); 2,760 host genes within tissue. Per-pair table: `per_pair.tsv`.

## Re-derivation

The second analyst rebuilt the processed value in R from the raw matrices and expression files, without the first analysis's tables, and wrote the simulation from the plan text with other seeds. After one correction to the first analysis (below) every primary count is identical: output 1, 1,834 of 2,131 host genes and 6,484 of 7,496 pairs; output 2, 1,662 of 2,028 host genes and 6,093 of 7,496 pairs; the eight combinations, the four bands and the three example sites agree to the printed digits. Simulation, second analyst: yield 84.0% (83.8% to 84.3% over seeds), opposite 88.0% (87.7% to 88.2%), zero share 97.9%. Second analyst's files: `verify/results_verify.json`, `verify/rederive_notes.txt`.

## Departures

1. **Correction after the re-derivation (first analysis).** At 306 rarely edited pairs every measured sample is zero, so the rebuilt value is constant. The first run ranked floating-point noise at 180 of them and counted a host-gene median of +1 and -1 as negative or positive by the same noise. Both were fixed (constant values give no result; correlations rounded) and the analysis rerun once. Output 1 moved from 1,848 of 2,159 to the figure above and output 2 from 1,672 of 2,053; no label changed. The first run is kept in `run1_before_constant_fix/`.
2. **One descriptive row added in the script before the run, not in the plan:** the opposite-direction share by the sign of r (point 2). It is the row that qualifies output 2.
3. The second analyst's fills (samples dropped; random value) and the extra simulation seed are outside the plan and are reported as theirs.
