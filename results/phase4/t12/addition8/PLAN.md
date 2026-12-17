# Addition 8 plan: the pipeline as published

Author: Bertrand Chin-Ming Tan. Fixed 2026-11-29 22:34 (+08:00), before any Addition 8 script exists. Author's order of
29 November (night). Shared definitions: `../PLAN_COMMON.md`. The published steps: `../PIPELINE_AS_PUBLISHED.md`.
This is the last analysis before the text is revised. Nothing is added after results are seen.

## 0. What was known when this plan was written

- From the pipeline reading: 3,491 of 147,466 significant site-tissue records with a matrix row have every measured
  sample at zero (a count made to compare code and files; no host gene, direction or tissue was looked at).
- From Addition 5: 306 entering pairs in the nine tissues are of this kind and 292 of them ran opposite; the results of
  Addition 5 as a whole, including its failure to discriminate.
- From Addition 4: depth rises with expression; implied reads.
- Not computed at any point: any value of the form (k + 0.5) / (d + 0.5); any correlation of such a value with
  expression; any simulation with the published steps.

## 8a. Editing QTLs at sites with no edited read

**Sentence it feeds:** [n] significant editing QTLs are at sites where no measured sample has an edited read, and they
run inverse to the host-gene expression QTL.

- All 49 tissues. **Record:** a significant site in a tissue with a matrix row in which every measured sample has a level
  of exactly zero.
- Count of such records, of distinct sites (coordinates) and of distinct strand-aware host genes (among records that
  have a host).
- Among those that are entering pairs (C1: host, lead a host-gene eQTL in the tissue): the share with opposite
  direction by pair, and by host gene within tissue (majority, ties dropped), with the block-bootstrap interval (C4).
- **INVERSE WITHOUT EDITED READS** if 90% or more of host genes within tissue. Under 20 units: counts only (C5).
- Supplementary rows:
  1. The same by tissue (counts; shares only with 20 or more units).
  2. Published pairs of a gene and a trait with the pattern at every assessable site (Addition 3): how many have every
     such site, and how many have at least one, among these records. The screen's 56 tests: how many are at such a record.
  3. Everything above for records with **at most three** measured samples carrying an edited read (zero included).

Role: main (count and share with label); supplementary rows 1 to 3.

## 8b. The published value rebuilt where read depth is available

**Sentence it feeds:** the value the published code assigns, rebuilt from public data, predicts the direction and size of
the editing QTL at rarely edited sites and not at other sites.

- The four tissues of Addition 4 (subcutaneous adipose, pancreas, atrial appendage, whole blood); every entering pair;
  recount3 all-reads depth d at the site, from the Addition 4 files (no new download).
- Per measured sample: k = level x d, rounded to a whole number; value = (k + 0.5) / (d + 0.5).
- A sample the matrix marks as below 20 reads: the site mean of the measured samples' values.
- Then a z-score of the site across all samples.
- **d is an upper bound** (all reads, including multi-mapped and duplicate reads, against the unique, quality-filtered
  reads the pipeline counted). What that does: a zero sample's value 0.5 / (d + 0.5) is too small by the factor by which
  d is too large; if that factor is similar across samples of a site, the order of the zero samples and the z-score are
  unchanged; if it varies with expression, the correlation moves in an unknown direction. k of a non-zero sample is too
  large by the same factor, so its value stays near the level. A measured sample whose d is under 20 (the two sources
  disagree; 0.3% of measured records in Addition 4) is given d = 20.
- **Main output 1.** r = Pearson correlation, across all samples, of the value with host-gene expression (rank-based
  inverse normal of TPM). Predicted slope = r x eQTL slope of the lead on the host gene. Agreement of its sign with the
  observed edQTL sign, by host gene within tissue (majority, ties dropped), at rarely edited sites and at other sites,
  with intervals. **PREDICTS DIRECTION** if 80% or more at rarely edited sites. Beside it, no label: the median of
  observed / predicted slope in each class; the three example sites (TNFRSF14 pancreas chr1:2561775, MYOZ1 atrial
  appendage chr10:73637911, TRAP1 subcutaneous adipose chr16:3678761) with r, both slopes and the ratio. A pair whose
  value is constant or whose r is exactly zero is dropped and counted.
- **Main output 2 (discrimination).** Within rarely edited sites: the observed opposite share among pairs where the
  prediction is "opposite" (r negative) and among pairs where it is "same" (r positive). **DISCRIMINATES** if the two
  shares differ by 20 points or more in the predicted direction, with at least 20 pairs in the smaller group;
  **DOES NOT DISCRIMINATE** otherwise. The same two shares at other sites, without a label.
- Supplementary rows:
  1. The code's second step added: rank-based normal transform (offset 0.5) of each sample across the entering sites of
     the tissue. **An approximation:** the code ranks across all tested sites of the tissue; depth is on disk only for
     entering sites. Both main outputs recomputed.
  2. After row 1, host-gene expression regressed out as the code's script does: ordinary least squares of the value on
     host-gene TPM (the paper's scale; the script's own scale is not in the repository), residuals kept and not
     normalized again. Both main outputs recomputed.
  3. Both main outputs by band of the share of unedited samples (Z1 to Z4 as before).
  4. Counts lost at each step.

## 8c. Simulation with the published steps in full

**Sentence it feeds:** applied to simulated sites in which the variant affects expression only, the published steps
return inverse editing QTLs at rarely edited sites and none in excess at well-edited sites.

Every number, fixed now:

- 400 samples per simulated tissue. 7,000 sites per tissue, each with its own gene and its own variant, independent of
  one another. Ten seeds (20261201 to 20261210), one tissue each: 10,000 sites per true level in all.
- True editing level, constant across samples within a site: 0; 0.0004; 0.002; 0.005; 0.02; 0.10; 0.30. One thousand
  sites of each level in every tissue.
- Genotype: allele frequency 0.25, additive. Expression: log TPM = 0.25 x genotype + noise of standard deviation 0.5
  (natural log). The variant affects expression only.
- Depth: negative binomial with mean 40 x TPM / median TPM of the gene and size 5. Edited reads: binomial(depth, level).
- Published steps, in order: a sample is measured at 20 reads or more; a site is kept with 60 or more measured samples
  and not more than 40% of samples unmeasured; value (k + 0.5) / (d + 0.5) from the simulated counts; unmeasured
  samples get the site mean; a site with a standard deviation under 0.005 is dropped; z-score of each site across
  samples; rank-based normal transform (offset 0.5) of each sample across the kept sites of the tissue; linear
  regression of the result on genotype. No covariates (none are simulated).
- eQTL: regression of rank-based inverse normal TPM on genotype. Significant edQTL: P under 1e-5 (as in Addition 2).
- **Two runs:** (A) as above, the README's workflow, which is the primary run; (B) with the expression script's step
  added before the regression on genotype: least squares of the value on TPM for every site, residuals kept, not
  normalized again. (The script as written adjusts one site only, which is run A.)
- **Main output:** by true level and run, sites kept, the share of kept sites with a significant edQTL, and the share
  of those opposite to the eQTL; per seed and pooled, with the range over seeds.
- **REPRODUCED** (assessed for run A; given for run B beside it) if, at true levels of 0 and 0.0004, 85% or more of
  significant edQTLs are opposite with at least 100 significant at each (pooled over seeds), and at 0.30 there is no
  excess: the opposite share among significant edQTLs is under 60%, or fewer than 100 are significant and under 0.1% of
  kept sites are significant. **NOT REPRODUCED** otherwise, with the part that failed named.
- Supplementary: the share of sites dropped by each filter, by true level; the zero share reached at each level.

## Rules of the order that needed a choice (none blocks the run)

1. 8a "rest on such records" for published pairs: every site with the pattern, and at least one; both given.
2. 8b: a measured sample with d under 20 is given 20; the discrimination label and its 20-point line; TPM as the scale
   of the expression step.
3. 8c: the numbers above; the definition of "no excess"; run A as the primary run; the 40% filter applied as the code
   has it, although the released files show it was not applied (the count it drops is reported).
4. The site mix of the simulated tissue (equal numbers at seven levels) is not the mix of a real tissue; the
   across-sites step depends on it. Stated in the report.

## Re-derivation and stop

One independent re-derivation in R: 8a from the raw files; 8b from the matrices, TPM and the Addition 4 depth files;
8c written from this plan with other seeds. No further round. Report: `RESULTS.md` here and rows in
`../RESULTS_TABLE.md`, each with the sentence it supports or fails to support, and one neutral statement of where code,
paper and released files differ. No manuscript text. Stop.
