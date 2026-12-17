# A2: does adjustment for host-gene expression account for the editing QTL signal?

Author: Bertrand Chin-Ming Tan

## 0. Decision rules, fixed before any comparison of predicted and observed slopes

Written 2026-11-27 20:57:24 +0800. At this time no editing-expression relation (b) had been computed and no predicted slope had been
compared with an observed slope. Known at this time, from project files read while locating the data: the manuscript count (148 of 713
same-sign pairs, `results/phase3/xref/orientation_anchor_pairs.tsv`) and the .edsite lead rows of the TRAP1 window.

Notation. E = transformed editing level of a site (standardized), X = host-gene expression (standardized), G = alternative-allele dosage.
b = slope of E on X across samples (= their correlation r). a = GTEx eQTL slope of the edQTL lead variant on the host gene (same tissue).
obs = GTEx edQTL slope of the lead (.edsite). pred = -b*a/sqrt(1-b^2) (algebra in section 1). Primary transformation variant = V1
(rank-normal editing among measured samples, NA dropped; rank-normal TPM). Sensitivity variants V2-V4 (section 2).

Unit of analysis: one (site, tissue) pair. Because neighbouring sites share a lead variant and a host gene, every share is also given
at the level of clusters = (tissue, host gene, lead variant), one vote per cluster (majority sign-match; ties dropped).

R1 "sign agrees across sites" requires ALL of:
  (a) share of pairs with sign(pred) = sign(obs) >= 0.60, and one-sided exact binomial P < 0.05 against 0.5, at pair level AND cluster level;
  (b) discrimination by the sign of b, among pairs with |b/SE(b)| >= 1.96: the share of opposite-sign (edQTL vs eQTL) pairs is higher where
      b > 0 than where b < 0 (one-sided Fisher exact P < 0.05), AND among the b < 0 pairs the share matching the prediction (edQTL and eQTL
      slopes of the SAME sign) is > 0.50. Reason: sign(pred) = -sign(b)*sign(a), so if most b are positive and most pairs are opposite-sign
      for any other reason, (a) would be met without the hypothesis being discriminated; (b) is the part that can fail.
R2 "size agrees" requires ALL of:
  (a) median of obs/pred over all pairs within [0.5, 2];
  (b) slope of obs on pred (OLS through the origin; 95% CI from a cluster bootstrap, 2,000 resamples) with point estimate within [0.5, 2];
  (c) Spearman correlation of |obs| with |pred| > 0 with one-sided P < 0.05.
R3 "observed much larger than predicted": median of |obs|/|pred| among sign-matching pairs > 2.

Outcome A = R1 and R2. Outcome B = R1, not R2, and R3. Outcome C = R1 not met (also assigned if R1 is met but neither R2 nor R3 holds;
that case would be reported with a note).

Single site (TRAP1 chr16_3678761) and TRAP1 intron (few units, no binomial test possible):
  sign agrees if, in every assessable (site, tissue) pair of the scope, sign(pred) = sign(obs) AND the 95% CI of b excludes 0
  (for the intron: in >= 80% of assessable pairs with a b whose CI excludes 0, with at least 5 such pairs; otherwise "not assessable");
  size agrees if obs/pred within [0.5, 2] (site: in the test tissue; intron: median); much larger if |obs|/|pred| > 2.
  If b cannot be estimated (fewer than 30 measured samples with expression, or no variation in editing among measured samples),
  the scope is reported as "not assessable under this variant", and the outcome is taken from the variants that are assessable.
  Where the lead is not a significant eQTL of the host gene, a is unknown; an upper bound on |pred| is given using the smallest |a|
  among significant TRAP1 eQTL variants in that tissue is NOT assumed; such pairs are listed as "a unavailable".

Robustness: the outcome is computed for V1-V4 separately; it is called robust if all four variants give the same letter.
Minimum data for a pair to enter: >= 30 samples with both a measured editing ratio and TPM, and non-zero variance of both.
