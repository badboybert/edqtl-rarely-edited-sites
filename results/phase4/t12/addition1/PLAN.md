# Addition 1 plan: held-out confirmation with controls

Author: Bertrand Chin-Ming Tan. Fixed 2026-11-28 17:46 (+08:00), before any Addition 1 script exists. Author's order of
28 November. Shared definitions: `../PLAN_COMMON.md` (terms, strand step, positive control, intervals, minimum counts).

**Abstract sentence this feeds:** the opposite-sign pattern holds across GTEx tissues, counted by host gene.

## 1. Data

The 40 held-out tissues. Entering pairs as defined in C1, with the strand-aware host from the strand step (C2) for all
31,057 sites outside the existing table. No strand-unaware host enters the primary count.

Number of units: the probe counted 38,581 pairs and 2,173 host genes with a provisional host. These will change after
the strand step and are reported as found.

## 2. Unit and count

- Unit: host gene within tissue, separately in each stratum (median zero; median above zero).
- A unit is OPPOSITE if most of its pairs in the stratum are opposite, SAME if most are same; ties are dropped and counted.
- Share = OPPOSITE units / (OPPOSITE + SAME units), tissues pooled.
- Interval: block bootstrap (C4), for each stratum's share and for the difference between strata.
- Per tissue: the median-zero share by point estimate, for tissues with 20 or more host genes in both strata.

## 3. Outcome (primary row)

- **CONFIRMED:** median-zero share at least 80%; and at least 20 points above the other stratum, with the interval of the
  difference excluding 0; and the per-tissue point estimate at least 65% in three quarters or more of the eligible tissues.
- **ATTENUATED:** median-zero share from 65% to under 80%.
- **NOT CONFIRMED:** median-zero share under 65%.

## 4. Second row, same rule

Host genes that never occur among the entering pairs of the nine tissues (strand-aware host in both sets).

## 5. Control (i): the lead against eQTLs of non-host genes

- At median-zero entering pairs: for each other gene of which the lead is a significant eQTL in the tissue, compare the
  sign of the edQTL slope with the sign of that gene's eQTL slope.
- Unit: non-host gene within tissue, majority sign over its median-zero pairs, ties dropped. Share and interval as in 2.
- **HOST-SPECIFIC:** opposite share under 65%. **GENERIC:** 80% or more. **PARTIAL:** otherwise.
- Also by lead-to-site distance: 150 bp or less; over 150 bp.

## 6. Control (ii): groups holding both kinds of site

- Group: same tissue, host gene and lead, with at least one median-zero site and at least one site with a median above zero.
- Count: among the sites with a median above zero in these groups, the share that are opposite. Unit: site within
  tissue. Interval by block bootstrap.
- **HOST-LEVEL:** 80% or more. **SITE-LEVEL:** 60% or less. **MIXED:** otherwise.

## 7. Outputs

| # | Output | Role |
|---|---|---|
| 1 | Median-zero share by host gene, 40 tissues pooled, with interval; the other stratum; the difference; outcome of section 3 | **Main** |
| 2 | Number of eligible tissues and number with a point estimate of at least 65% | **Main** (part of the outcome) |
| 3 | Second row: host genes never in the nine tissues | Supplementary row |
| 4 | Control (i) share and category | Supplementary row |
| 5 | Control (i) by distance (150 bp or less; over 150 bp) | Supplementary row |
| 6 | Control (ii) share and category | Supplementary row |
| 7 | Control (ii) with a median of at least 0.05 | Supplementary row |
| 8 | Per-tissue table (units and share per stratum) | Supplementary row |
| 9 | Overlap with the nine tissues (donors, host genes, blocks), stated once | Supplementary row |
| 10 | Counts lost at each step (no host, base not A or T, no matrix row, ties) | Supplementary row |

Not run: the strand-unaware version of any count; site-level shares as a headline; any comparison by trait.

## 8. Rules that cannot be followed as written, and the smallest change

1. **A case the three categories do not cover.** A median-zero share of 80% or more with the difference or the tissue
   condition unmet has no category. Proposed: call it ATTENUATED and name the unmet condition.
2. **Control (i), unit.** The order gives no unit. Proposed: non-host gene within tissue, as in section 5, to match the
   primary count.
3. **Control (i), genes that overlap the site.** GTEx RNA-seq is unstranded, so a gene on the other strand that spans the
   site contributes reads at the site. Such a gene is not a clean non-host control. Proposed: the control (i) category is
   read from non-host genes that do not span the site; spanning genes are a separate supplementary row.
4. **Control (i), reading.** Neighbouring genes often share an eQTL with the same sign. A high opposite share in the
   control can then come from the host itself. Proposed: one extra supplementary number, the share of non-host eQTL
   slopes that have the same sign as the host eQTL slope, so that the control can be read. No category attaches to it.
5. **Control (ii), groups whose median-zero sites are not opposite.** The order counts all mixed groups. Kept as ordered;
   proposed supplementary row restricted to groups whose median-zero sites are mostly opposite.
6. **"Under and over 150 bp".** A distance of exactly 150 is placed in the lower band.

Items 3 to 5 each add one supplementary row. If the chat side or the author declines them, they are dropped.

## 9. Wording constraint for the report

"Across GTEx tissues", never "replication". The donor, host-gene and block overlap with the nine tissues is stated once.

## 10. Run time and re-derivation

Strand step 25 to 70 minutes; counts about 10 minutes; bootstrap a few minutes. One re-derivation (C6).
