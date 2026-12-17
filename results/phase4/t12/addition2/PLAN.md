# Addition 2 plan: cause

Author: Bertrand Chin-Ming Tan. Fixed 2026-11-28 17:46 (+08:00), before any Addition 2 script exists. Author's order of
28 November. Shared definitions: `../PLAN_COMMON.md`.

**Abstract sentence this feeds:** the pattern follows [the share of samples without edited reads / genic region] and
[is / is not] reproduced without a genetic effect on editing.

## 1. Data

The nine tissues. Entering pairs as in C1 (11,633 in the probe, 11,134 with a region today). The 499 pairs without a
region get the strand step (C2) and the region from the same host rule. Gene TPM: the nine GTEx v8 files already on disk;
samples matched by identical sample identifier.

## 2. Bands, fixed now

| Variable | Bands |
|---|---|
| Zero share among measured samples | Z1 under 0.50; Z2 0.50 to under 0.80; Z3 0.80 to under 0.95; Z4 0.95 or more |
| Missing fraction | M1 under 0.05; M2 0.05 to 0.30; M3 over 0.30 |
| Region (`site_location`) | exonic; intronic. Other values are reported, not tested |

- Z1 is, to within ties, the stratum with a median above zero; Z2 to Z4 divide the median-zero stratum.
- The probe counted at least 374 pairs and 211 host-by-tissue units in each of the eight region-by-zero cells. In the
  three-way grid some intronic cells with under 5% missing hold only 14 to 29 pairs.
- `site_location_detail` (3'UTR, coding, 5'UTR, non-coding exon) is reported inside "exonic" as a supplementary row.

## 3. (a) Opposite share in the grid

- Unit: host gene within tissue within cell, majority sign, ties dropped (as in Addition 1).
- Grid used for the outcome: region by zero share (eight cells), pooled over the missing fraction.
- **FOLLOWS ZERO SHARE:** in each region the share is 60% or less in Z1 and 80% or more in Z4, and in every zero band the
  two regions differ by under 10 points.
- **FOLLOWS REGION:** in every zero band one region is 60% or less and the other 80% or more, and within each region the
  share differs by under 10 points between Z1 and Z4.
- **UNRESOLVED:** otherwise.
- Separately, **FILLING-IN EXCLUDED** if the share is 80% or more among median-zero pairs with a missing fraction under
  5% (unit: host gene within tissue). Otherwise NOT EXCLUDED.

## 4. (b) Non-zero ratio against host expression

- Median-zero pairs with at least **10** samples that have a non-zero ratio and a TPM value.
- Per pair: Spearman correlation, across those samples, of the non-zero ratio with host-gene TPM.
- Report: the share of pairs with a negative correlation; and per host gene (the median of its pairs' correlations, tissues
  pooled) the share of host genes with a negative value. Interval by block bootstrap. No category.

## 5. (c) Simulation

One simulated site per replicate; 20,000 replicates per cell; seed 20261128.

Fixed setting:
- 400 samples; genotype with allele frequency 0.25, additive.
- Expression: log TPM = 0.25 x genotype + noise with standard deviation 0.5. The genotype affects expression only.
- Depth at the site: negative binomial, mean 40 x TPM / median TPM, size 5.
- True editing 0.005 in every sample (constant). Edited reads: binomial(depth, 0.005). Ratio rounded to three decimals.
- Documented GTEx steps: a sample is measured if depth is 20 or more; the site is kept if 60 or more samples are measured
  and the ratio varies; logit; host TPM regressed out; normalization; linear regression on genotype.
- eQTL: regression of rank-normal TPM on genotype.

Grid over the three undocumented choices (12 cells):

| Choice | Options |
|---|---|
| A ratio of exactly 0 before the logit | clipped to 0.001; offset (ratio + 0.01) / 1.02; depth-dependent (edited reads + 0.5) / (depth + 1) |
| Samples below 20 reads | site mean of the measured ratios; site median of the measured ratios |
| Normalization | z-score; rank-based inverse normal |

Count and outcome:
- Opposite share among replicates whose edQTL has P under 1e-5 (the real data are conditioned on a significant edQTL).
  The share of replicates reaching that P is reported for every cell.
- A cell with fewer than 100 such replicates is "too few" and cannot count as reproduced.
- **REPRODUCED** if the opposite share is 85% or more in at least one cell; the cells are named. **NOT REPRODUCED** otherwise.
- Every cell is reported. The report says "sufficient to produce", never "produced".

## 6. Model for the table only

Logistic regression, pair level, exonic and intronic pairs: opposite sign on zero share, missing fraction (both
continuous), region and log10 of the absolute lead-to-site distance + 1; standard errors clustered on LD block.

## 7. Outputs

| # | Output | Role |
|---|---|---|
| 1 | Region-by-zero-share grid of shares and the category of section 3 | **Main** |
| 2 | Simulation: share per cell, cells reproduced, category | **Main** |
| 3 | FILLING-IN EXCLUDED or not | Supplementary row |
| 4 | Three-way grid including the missing fraction | Supplementary row |
| 5 | (b) share of negative correlations, by pair and by host gene | Supplementary row |
| 6 | Logistic model | Supplementary row |
| 7 | Shares inside "exonic" by `site_location_detail`; regions other than exonic and intronic | Supplementary row |
| 8 | Simulation with true editing 0.30, same cells (comparator for well-edited sites) | Supplementary row |
| 9 | Counts lost at each step | Supplementary row |

Not run: refits of any edQTL, count models, any estimate of a share "due to" measurement, further simulation settings.

## 8. Rules that cannot be followed as written, and the smallest change

1. **"FOLLOWS REGION if the reverse holds"** is defined in section 3; the order did not spell it out.
2. **Simulation setting.** The order fixes the design but not the numbers. Depth, true editing, sample size and the
   eQTL size are fixed in section 5 as one setting. The result holds for that setting. A median depth of 40 puts part of
   the samples under the 20-read filter, which is what the released matrices show at these sites. If the chat side wants
   a second depth, it must be named before the run; none is planned.
3. **Editing principal components** cannot be simulated for one site and are left out of the simulated steps. The
   released files' 15 inferred covariates are also left out. Stated in the report.
4. **Conditioning on significance.** Needed for the simulated share to be comparable with the data; the threshold
   (P under 1e-5) is fixed here. The unconditioned share is in the per-cell table.
5. **Output 8** is an addition of one supplementary row; without it the simulation has no well-edited comparator.
   Dropped if declined.
6. **(b) has no category** in the order and does not feed the sentence; it is a supplementary row.

## 9. Run time and re-derivation

Extraction about 15 minutes; simulation minutes. One re-derivation (C6); the second analyst writes the simulation
independently from this section, with a different seed, and compares categories and shares to within simulation error.

---

## AMENDMENT 1 (chat-side review and author order of 28 November)

Written 2026-11-28 18:48 (+08:00), before any slope, editing ratio or TPM value has been loaded for T12 and before any
T12 analysis script exists. It replaces the parts of sections 4, 7 and 8 named below; everything else stands.

- **Section 4, output (b), is a MAIN output.** In the table of section 7, row 5 moves to "Main"; item 6 of section 8 is
  withdrawn.
- **Category, on the per-host-gene figure** (the share of host genes whose median correlation is negative):
  **RATIO FALLS WITH EXPRESSION** if 80% or more; **NO SUCH RELATION** if 60% or less; **INTERMEDIATE** otherwise.
- **Reported beside it:** how many median-zero pairs and host genes meet the minimum of 10 non-zero samples, by
  zero-share band (Z2, Z3, Z4), against how many do not.
- **No second simulation depth.** The setting of section 5 is the only one.
- All items of section 8 are accepted as proposed, including output 8. The same holds for the "Rules that cannot be
  followed" sections of the other three plans (Addition 1 items 3 to 5 included).
- If a gate fails or a plan cannot be followed, the run stops at that point and reports; no other analysis is substituted.
