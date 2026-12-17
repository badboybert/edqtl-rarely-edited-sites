# Addition 1: independent re-derivation (second analyst, R)

Author: Bertrand Chin-Ming Tan. 2026-11-28. Derived from the raw GTEx files in R 4.4.1; the only shared input is
`strand_step/site_host_v3_t12.tsv`. Nothing under `t12/run/`, `t12/probe/`, or the first analyst's Addition 1 outputs was read.

Scripts: `01_per_tissue.R` (one checkpoint per tissue, 49 tissues), `02_blocks.R` (lookup stream, checkpointed),
`03_analysis.R` (counts, bootstrap, categories), `04_positive_control.R`, `05_sensitivity.R`.
Full printed output: `03_output.txt`, `04_output.txt`, `05_output.txt`. Per-tissue table: `per_tissue_verify.tsv`.

Seeding: `set.seed(20261128)` (Mersenne-Twister) is called at the start of EVERY bootstrap; 2,000 resamples of LD blocks
with replacement; percentile interval (R quantile type 7). Point counts involve no random numbers.

## 0. Positive control (C3)
With the existing strand-aware table alone the nine tissues give 6,714 of 7,245 and 1,935 of 3,889, NOT the plan's figures.
The plan's 6,998 of 7,567 and 2,029 of 4,066 are reproduced exactly only when T11's fallback host is added (sites outside
the existing table: the single GENCODE gene spanning the site on either strand; 322 + 177 pairs). See section 7, item 1.
T11 totals also reproduced: 11,814 pairs (9,134 opposite), 11,302 strand-aware, 512 fallback, 11,633 with a matrix row.

## 1. Held-out entering pairs
122,786 significant site-tissue pairs (41,472 sites) -> strand-aware host 106,431 (intergenic 9,022; none on edited strand
7,333) -> matrix row 99,730 (6,701 without) -> lead a significant host eQTL: **41,945 entering** (median zero **27,845**;
above zero **14,100**). No slope of exactly 0. 2,312 host genes.

## 2. Primary (host gene within tissue, 40 tissues pooled)
| stratum | OPPOSITE / (OPPOSITE + SAME) | share | 95% interval | ties |
|---|---|---|---|---|
| median zero | 6,848 / 7,589 | 0.9024 | 0.8855 to 0.9182 | 68 |
| median above zero | 1,855 / 3,700 | 0.5014 | 0.4589 to 0.5448 | 250 |
| difference | | 0.4010 | 0.3565 to 0.4463 | |

Eligible tissues 31; all 31 at 65% or more (lowest 0.8448, Testis). **CONFIRMED.**

## 3. Second row (host genes never among entering pairs of the nine tissues; 1,368 genes)
Median zero 1,713 / 1,920 = 0.8922 (0.8728 to 0.9111; ties 4). Above zero 424 / 789 = 0.5374 (0.4828 to 0.5890; ties 36).
Difference 0.3548 (0.3000 to 0.4072). Eligible tissues 11; all 11 at 65% or more. **CONFIRMED.**

## 4. Control (i)
27,845 median-zero pairs; 18,486 have at least one non-host eQTL gene at the lead; 49,048 comparisons (2,177 spanning).
| row | units | share | 95% interval | ties | category |
|---|---|---|---|---|---|
| non-host, not spanning | 6,728 / 11,526 | 0.5837 | 0.5510 to 0.6167 | 268 | HOST-SPECIFIC |
| ... lead 150 bp or less | 386 / 690 | 0.5594 | 0.4906 to 0.6236 | 6 | HOST-SPECIFIC |
| ... lead over 150 bp | 6,608 / 11,323 | 0.5836 | 0.5523 to 0.6159 | 245 | HOST-SPECIFIC |
| spanning genes | 491 / 620 | 0.7919 | 0.7117 to 0.8572 | 3 | PARTIAL (no category attaches by plan) |

Non-host eQTL slope has the same sign as the host eQTL slope: non-spanning 29,494 / 46,871 = 0.6293; spanning
1,455 / 2,177 = 0.6684; all 30,949 / 49,048 = 0.6310 (comparison level).

## 5. Control (ii)
| row | groups | sites with median in range | opposite | share | 95% interval | category |
|---|---|---|---|---|---|---|
| all mixed groups, median > 0 | 1,182 | 2,273 | 1,161 | 0.5108 | 0.4011 to 0.6300 | SITE-LEVEL |
| median >= 0.05 | 749 | 1,356 | 538 | 0.3968 | 0.3126 to 0.5095 | SITE-LEVEL |
| median-zero sites mostly opposite, median > 0 | 963 | 1,647 | 1,038 | 0.6302 | 0.5499 to 0.7226 | MIXED |
| same, median >= 0.05 | 585 | 963 | 440 | 0.4569 | 0.3754 to 0.5752 | SITE-LEVEL |

Of the 1,182 groups: median-zero sites mostly opposite 963, mostly same 209, tied 10.

## 6. Overlap with the nine tissues (entering pairs)
Host genes 944 of 2,312 (0.4083); LD blocks 579 of 900 (0.6433); sites 4,095 of 14,875 (0.2753); lead variants 2,712 of
16,177 (0.1676); donors 821 of 836 (0.9821). Pairs: 35,575 of 41,945 have a host gene also in the nine.

## 7. Ambiguities and disagreements with the plan text
1. **C3 is misstated.** "With the existing host table" cannot give 6,998 / 7,567: T11 also used a strand-unaware
   unique-span host for 499 pairs. The pipeline is validated, but the plan's control numbers contain a host C1 forbids.
2. **Interval of control (ii) crosses the 60% line** (upper 0.6300); restricted row is MIXED at 0.6302 with an interval
   from 0.55 to 0.72. Categories are read from point estimates only; the plan does not say otherwise.
3. **Block of a unit**: assigned per stratum from the unit's pairs in that stratum. Assigning across both strata is
   equally defensible; affects intervals only.
4. **Set of blocks resampled**: blocks holding at least one non-tied unit of the count (815 / 502; 864 joint for the
   difference). Resampling all 900 blocks with entering pairs is an alternative; not run.
5. **Per-tissue eligibility**: "20 or more host genes" read as non-tied units; counting tied units gives the same 31.
6. **Control (i) spanning split** done per comparison (a gene can span one site and not another). Classifying a gene as
   spanning if it spans any of its sites: 6,647 / 11,411 = 0.5825, same category. Pooling all non-host: 0.5935, same.
7. **Control (i) units are not independent of the host.** 63% of non-host slopes share the host's sign, so a non-host
   share above 50% (0.58) is expected from shared eQTL sign alone; the control is not a clean null of 50%.
8. **"Same-sign" share (section 8 item 4) has no stated unit**: comparison level given; by distinct tissue-lead-gene 0.6257.
9. **Median >= 0.05** uses floating-point medians; 41 sites sit within 1e-9 of 0.05; excluding them gives 515 / 1,315 =
   0.3916, same category.
10. **Second row eligibility**: only 11 tissues are eligible, so the tissue condition rests on 11.
11. **Donor overlap is near-total (98%)**; "held-out" is tissues, not people.
12. 55 held-out leads (77 over all 49 tissues) have no GRCh37 coordinate in the lookup and are their own block.
13. No alternative reading tested changes the primary or second-row category.
