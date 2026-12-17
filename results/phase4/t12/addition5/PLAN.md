# Addition 5 plan: what the processed editing value is at rarely edited sites

Author: Bertrand Chin-Ming Tan. Fixed 2026-11-29 21:17 (+08:00), before any Addition 5 script exists. Author's order of
29 November (evening). Shared definitions: `../PLAN_COMMON.md` (terms, strand-aware host, block bootstrap, minimum
counts, one re-derivation, departures).

**Sentence this feeds:** at rarely edited sites, adjusting editing values for host-gene expression and then ranking them
turns the samples with no edited read into a reversed copy of host-gene expression, which predicts the direction of the
editing QTL.

## 0. What was known when this plan was written

- From Additions 1, 2 and 4 and T11: the opposite-direction shares, the correlation of the non-zero level with
  host-gene TPM (Addition 2 b), depth and implied reads (Addition 4), the simulation cells of Addition 2, and the T11
  expression-adjustment test (outcome and its predicted-against-observed shares).
- From the blind reader's report: the conjecture that the signal sits in the zero samples after processing.
- Not computed at any point: a processed value for any real site; any correlation of a processed value with
  expression; any predicted direction from a processed value.

## 1. Data

- The nine tissues. Every entering pair under the strand-aware host (C1), both site classes: rarely edited (median
  level exactly 0) and other.
- Editing levels: the GTEx matrix of the tissue (`NA` = sample below 20 reads). Host-gene TPM: the nine GTEx v8 files
  already on disk, samples matched on the sample identifier. No genotypes.
- Official edQTL slope of the lead and eQTL slope of the same variant on the host gene: the T12 extraction tables.

## 2. The processed value, per pair

Steps in this order, across all samples of the matrix row:

1. A level of exactly zero receives its replacement value.
2. A sample below 20 reads receives the site value computed from the measured samples after step 1.
3. Logit.
4. Host-gene expression regressed out (ordinary least squares with an intercept, all samples); the residual is kept.
5. Normalization across all samples.

**Primary combination, fixed by the order:** zero clipped to 0.001 (levels above 0.999 clipped to 0.999); site median;
log2(TPM + 1) regressed out; rank-based inverse normal (average ranks for ties; (rank - 0.375) / (n + 0.25)).

**Supplementary combinations (seven):** the other combinations of {clip to 0.001; offset (level + 0.01) / 1.02} by
{site median; site mean} by {rank-based inverse normal; z-score}. The depth-dependent replacement of the simulation
grid needs read counts and is left out. Expression is log2(TPM + 1) in all of them.

Not modelled: the editing principal components and the other covariates of the released analysis (they need files that
are not released). Stated in the report.

## 3. Main output 1: the zeros against expression

- Per pair: Spearman correlation, across the samples with a level of exactly zero, of the processed value with host-gene
  TPM. A pair enters with at least 10 such samples and variation in both quantities; pairs that do not are counted.
- One value per host gene within tissue and site class: the median of its pairs' correlations.
- **ZEROS REVERSE EXPRESSION** if the value is negative for 80% or more of host genes (within tissue, the nine pooled) at
  rarely edited sites. The same share at other sites is given beside it, without a label. A value of exactly zero counts
  as not negative.
- Also given: the median of the values in each class, and the share of pairs (not host genes) with a negative
  correlation. Intervals by block bootstrap (C4).

## 4. Main output 2: predicted direction of the editing QTL

- Per pair: r = Pearson correlation, across all samples, of the processed value with host-gene expression, expression
  taken as the rank-based inverse normal of TPM (the scale of the released eQTL slopes).
- Predicted slope = r times the eQTL slope of the lead on the host gene. Predicted direction = its sign.
- Agreement = predicted direction equals the sign of the official edQTL slope. A pair with r of exactly zero is dropped
  and counted.
- Unit: host gene within tissue and site class, majority of its pairs, ties dropped (as `common.units`).
- **PREDICTS DIRECTION** if agreement is 80% or more of host genes at rarely edited sites. The same share at other sites
  is given beside it, without a label.
- Beside it, without a label: the median over pairs of observed slope / predicted slope, per site class; and the three
  example sites listed individually with r, the eQTL slope, the observed and the predicted slope: *TNFRSF14* in
  pancreas (chr1:2561775), *MYOZ1* in atrial appendage (chr10:73637911), *TRAP1* in subcutaneous adipose
  (chr16:3678761).

## 5. Supplementary rows

1. Both outputs by band of the share of unedited samples among measured samples (Z1 under 0.50; Z2 0.50 to under 0.80;
   Z3 0.80 to under 0.95; Z4 0.95 or more), site classes pooled.
2. Both outputs under each of the seven supplementary combinations.
3. Output 1 computed among the samples below 20 reads instead of the zero samples (same minimum of 10).
4. One simulation row. Design of Addition 2 section 5 (400 samples; allele frequency 0.25; log TPM = 0.25 x genotype +
   noise of standard deviation 0.5; the genotype affects expression only; depth negative binomial with mean
   40 x TPM / median TPM and size 5; measured at 20 reads or more; site kept with 60 or more measured samples and a
   varying level; level rounded to three decimals). **Stated before running: true editing level 0.0004 in every sample;
   depth unchanged (mean 40, size 5).** At a depth near 50 this leaves about 98% of measured samples with no edited
   read; the share reached is reported. Primary combination of section 2. Ten seeds (20261129 to 20261138), 20,000
   replicates each. Reported per seed and as mean, minimum and maximum: the share of kept replicates whose edQTL reaches
   P under 1e-5 (yield) and the share of those that run opposite to the eQTL. A seed with fewer than 100 such replicates
   is marked "too few" and its counts are still shown; the pooled count over seeds is given.
5. Counts lost at each step.

## 6. Comparison with the T11 expression-adjustment test (A2)

The report states the difference in one paragraph: T11 took the slope b of the editing level on expression (rank-normal
or logit level, samples below 20 reads dropped or given the mean) and predicted the edQTL slope as
-b x a / sqrt(1 - b^2); it did not rank the adjusted values and so treated the zero samples as tied. Addition 5 builds the
adjusted and ranked value itself and correlates it with expression. Where the two overlap (pairs in
`../../t11/A2_expression_adjustment/site_level.tsv` that are entering pairs here), the report gives a two-by-two of
agreement with the observed direction (T11 variant V1 against Addition 5 primary) and says whether they agree.

## 7. Outputs

| # | Output | Role |
|---|---|---|
| 1 | Zeros against expression: share of host genes with a negative value, both classes, label | **Main** |
| 2 | Predicted direction: agreement share, both classes, label; median slope ratio; three example sites | **Main** |
| 3 | Both outputs by band of the share of unedited samples | Supplementary |
| 4 | Both outputs under the seven other combinations | Supplementary |
| 5 | Output 1 among samples below 20 reads | Supplementary |
| 6 | Simulation row at a zero share near 98%, ten seeds | Supplementary |
| 7 | Comparison with T11 A2 on the overlap | Supplementary |
| 8 | Counts lost at each step | Supplementary |

## 8. Rules of the order that needed a choice (smallest reading, none blocks the run)

1. "Correlation between the processed value and host-gene expression across all samples": fixed as Pearson against
   rank-normal TPM (section 4), because the processed value is by construction uncorrelated with log2(TPM + 1) before
   ranking and the eQTL slope is on the rank-normal scale.
2. "One value per host gene within tissue": the median of the pairs' correlations (output 1) and the majority of the
   pairs (output 2), as in Additions 1 and 2.
3. The minimum of 10 zero samples (output 1) is added so that a correlation is defined; it mirrors Addition 2 (b).
4. The simulation regresses out log2(TPM + 1), as the primary combination here does (Addition 2 regressed out TPM).

## 9. Re-derivation and stop

One independent re-derivation in R from the raw files (matrices, TPM, official edQTL and eQTL files, strand-step table),
without the first analysis's tables; the simulation row rewritten independently with other seeds. No further round.
