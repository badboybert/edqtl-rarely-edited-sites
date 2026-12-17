# Addition 4 plan: read depth at editing sites from recount3 coverage

Author: Bertrand Chin-Ming Tan. Fixed 2026-11-28 23:30 (+08:00). Author's order of 28 November (night). Shared definitions:
`../PLAN_COMMON.md` (terms, one strand-aware host rule, block bootstrap, minimum counts, one re-derivation, departures).

**STATUS: NOT RUN. One rule of the order cannot be followed (section 1). Stopped for the author, as ordered.**

**Sentence this feeds:** at rarely edited sites a non-zero editing ratio corresponded to one or two edited reads, and read
depth at the site rose with host-gene expression.

## 0. What had been loaded when this plan was written

- Depth at one site (the *TRAP1* site) in the ten probe samples, from the all-reads file: the ten rows of
  `../COVERAGE_FEASIBILITY.md`, read a second time with the new reader as a check (all ten equal).
- Headers and indexes of those ten files, for timing. No data block other than the one holding the *TRAP1* site.
- No depth at any other site or sample. No correlation, share or product of any kind.

## 1. The rule that cannot be followed, and the smallest change

**Rule:** "the unique-reads file is primary. Before running, check on the ten probe samples that it can be read the same
way; if it cannot, stop and report."

**Finding:** recount3's public storage holds no unique-reads coverage file for GTEx. The address with `.UNIQUE.bw`
returned "not found" for all ten probe samples, and a listing of one sample folder shows a single file, `.ALL.bw`.
My statement in `../COVERAGE_FEASIBILITY.md` that recount3 "also offers a file of uniquely mapped reads only" was made
from memory, was not tested, and is wrong for the public release; that note is corrected.

**Smallest change proposed:** the all-reads file becomes the only coverage source. The supplementary row "the same two
outputs with the all-reads file" falls away. Everything else stands.

**What the change costs:**
- All-reads depth counts multi-mapped reads and duplicates. Editing sites sit largely in repeats, where multi-mapping is
  most likely, so depth is an upper bound on the depth the editing pipeline used (unique, non-duplicate reads).
- For output 2 this is conservative: a depth that is too high makes ratio times depth too high, so fewer values fall at
  2.5 or less.
- For output 1 it adds noise of unknown direction to the correlation of depth with expression.
- The agreement of the two sources on the 20-read threshold (a supplementary row) will show how far the depths differ.

The run starts only on the author's word. If the author prefers not to run on all-reads depth, nothing further is done.

## 2. Data (if run)

- Tissues: subcutaneous adipose, pancreas, heart atrial appendage, whole blood.
- Pairs: every entering pair of those tissues under the strand-aware host (2,759; 987; 943; 1,569 pairs; 581, 305, 372
  and 670 matrix samples), both strata (median zero; median above zero).
- Coverage: recount3 GTEx v8 `.ALL.bw`, one file per sample, read once per sample for all sites of its tissue by
  byte-range requests to `recount-opendata.s3.amazonaws.com` only. recount3 projects: `ADIPOSE_TISSUE`, `PANCREAS`,
  `HEART`, `BLOOD`; samples matched on the GTEx sample identifier. A matrix sample with no recount3 file is listed and
  left out; if more than 2% of a tissue's samples lack one, stop and report.
- Position: the site's GRCh38 coordinate as in the edQTL files (1-based), read as the base at coordinate minus one in
  the zero-based file. Check before use: the reader must return the ten probe values at the *TRAP1* site.
- The matrix decides which samples are measured, zero or non-zero. Depth is used only as a continuous quantity. No
  sample is excluded for disagreeing with the 20-read threshold.
- Expression: host-gene TPM per sample, the files already used in Addition 2.

## 3. Run time and resumption

Measured on the ten probe samples: 277 to 408 requests and 10 to 13 MB per sample for the subcutaneous adipose sites,
plus four requests to open a file; 0.25 seconds per request on a kept connection.

- Sequential estimate: about 36 hours for the 1,928 samples. With eight connections in parallel: about 5 hours. Transfer
  about 16 GB. This is under a day, so no subset of pairs is proposed.
- One checkpoint file per sample (depths at its tissue's sites); a rerun skips finished samples. A progress line every
  25 samples. Each checkpoint is verified on reload (site count, no negative value).

## 4. Main outputs

**1. Depth and expression.** Per pair, the Spearman correlation, across the samples the matrix marks as measured, of
depth at the site with host-gene TPM. Per host gene, the median of its pairs' correlations in the stratum, tissues pooled.
- **DEPTH RISES WITH EXPRESSION** in a stratum if 80% or more of its host genes have a positive value. Assessed in each
  stratum separately. Otherwise the share is reported without the label.
- Interval for each share by block bootstrap (`PLAN_COMMON` C4).

**2. Implied edited reads at median-zero pairs.** For every non-zero matrix value of a median-zero pair, the matrix ratio
times depth at the site in that sample.
- Reported: the share of these values that are 2.5 or less, overall and per host gene (tissues pooled).
- **ONE OR TWO READS** if the median of the per-host-gene shares is 70% or more. Otherwise the share without the label.
- The same quantity for pairs with a median above zero, as the reference.

## 5. Supplementary rows

- Per median-zero pair with at least 10 non-zero values: Spearman correlation of the non-zero ratio with depth; share
  negative, by pair and by host gene.
- Agreement of the two sources on the threshold: among measured samples, the share with a depth of 20 or more; among
  missing samples, the share with a depth below 20; both over all pair-sample records and per tissue.
- The three example sites listed individually (*TRAP1* in subcutaneous adipose, the *TNFRSF14* pancreas site, *MYOZ1* in
  atrial appendage): number of measured, zero and non-zero samples; median depth in each state; the correlation of
  depth with expression; and the distribution of ratio times depth (share at 2.5 or less, median).
- Counts lost at each step.

## 6. Definitions the order left open (fixed here; none changes a rule)

1. **Host genes entering output 1:** those with at least one pair in the stratum whose correlation is defined (at least
   10 measured samples with expression; depth and expression both varying).
2. **Host genes entering output 2:** those with at least 10 non-zero values in the stratum, so that a share is not formed
   from one or two values. The overall share uses every non-zero value.
3. **A product of exactly zero** (non-zero ratio, recount3 depth zero) cannot be a read count. Such values are counted
   and reported, and are kept in the denominator but not in the numerator, so that they cannot earn the label.
4. **Rounding.** The matrix ratio has three decimals; the product is used as computed, with no rounding. The share at
   2.5 or less therefore means "nearest to one or two reads".
5. **Positive** means above zero; a correlation of exactly zero is not positive.

Items 2 and 3 are the cautious readings. If the author wants the literal reading of output 2 (every host gene; zero
products counted as 2.5 or less), it is given as a supplementary row.

## 7. Outputs and role

| # | Output | Role |
|---|---|---|
| 1 | Share of host genes with a positive depth-expression correlation, each stratum, with label or not | **Main** |
| 2 | Share of implied edited reads at 2.5 or less, median over host genes and overall, median-zero pairs, with label or not; the other stratum as reference | **Main** |
| 3 | Non-zero ratio against depth at median-zero pairs | Supplementary row |
| 4 | Agreement on the 20-read threshold | Supplementary row |
| 5 | Three example sites | Supplementary row |
| 6 | Literal reading of output 2 | Supplementary row |
| 7 | Counts lost | Supplementary row |

Not done: any refit of an edQTL, any estimate of an editing effect, further tissues, further thresholds.

## 8. Statement the report must carry, once

recount3 depth comes from a different alignment, counts duplicates and multi-mapped reads, and is a proxy for the depth
the editing pipeline used.

## 9. Re-derivation

One, by a second analyst in R, from the per-sample depth checkpoints (the download is not repeated), the matrices, the
expression files and the strand-step host table. As a check on the reader itself, the second analyst reads depth for 20
randomly chosen sample-site records directly from recount3 with a different tool (rtracklayer if installed) and
compares. Then stop.
