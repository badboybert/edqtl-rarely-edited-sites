# Addition 8 results: the pipeline as published

Author: Bertrand Chin-Ming Tan. 29 November 2026 (night). Author's order of 29 November (night). Plan: `PLAN.md` in this folder, fixed 22:34 before any value was loaded. Run once; one independent re-derivation; no further round. No manuscript text.

**Where the published code, the paper's Methods and the released files differ (stated once).** The paper describes a logit of the editing level, removal of host-gene expression and other covariates, normalization across individuals and a 100 kb window. The published code assigns (edited reads + 0.5) / (coverage + 0.5) with no logit, gives samples below 20 reads the site mean, standardizes each site and then ranks each sample across sites; its README has no expression step, and the separate script for it adjusts one site as written. The released files follow the code's construction of the value (editing QTLs exist at sites with no edited read) with a 1 Mb window and 15 hidden factors. Details: `PIPELINE_AS_PUBLISHED.md`.

## Outcome in three lines

- **8a. INVERSE WITHOUT EDITED READS.** 3,491 significant records in 49 tissues have no edited read in any measured sample; of the 1,602 with a host-gene eQTL lead, 1,454 of 1,602 (90.8%) run opposite.
- **8b. PREDICTS DIRECTION, and it discriminates.** At rarely edited sites the rebuilt value gives the observed direction for 1,014 of 1,107, 91.6% host genes; at other sites 321 of 464, 69.2%, so "and not at other sites" is not supported as worded. Size: the observed slope is about 1.9 times the predicted one.
- **8c. REPRODUCED** for the published workflow; with the expression step added, NOT REPRODUCED (no significant editing QTL at any level).

## 8a. Editing QTLs at sites with no edited read (all 49 tissues)

**Sentence:** [n] significant editing QTLs are at sites where no measured sample has an edited read, and they run inverse to the host-gene expression QTL.

| | Records with no edited read | Records with at most three samples carrying an edited read |
|---|---|---|
| Significant site-tissue records | 3,491 | 14,828 |
| Distinct sites | 1,703 | 5,453 |
| Distinct host genes (records with a host: 2,871; 12,211) | 744 | 1,927 |
| Lead is a host-gene eQTL (pairs compared) | 1,602 | 6,490 |
| Opposite direction, by pair | 1,454 of 1,602, 90.8% (83.5% to 95.9%) | 5,930 of 6,490, 91.4% (86.7% to 95.1%) |
| Opposite direction, by host gene within tissue | 1,029 of 1,122, 91.7% (87.9% to 94.9%) | 3,282 of 3,557, 92.3% (89.7% to 94.4%) |
| Label | **INVERSE WITHOUT EDITED READS** | INVERSE WITHOUT EDITED READS |
| Published pairs with the pattern (89): every such site is one of these records | 0 | 8 |
| Published pairs with the pattern: at least one such site | 17 | 36 |
| The screen's 56 tests at such a record | 0 | 0 |

- For the sentence: n = 3,491 records (1,703 sites, 744 host genes); the direction statement rests on the 1,602 with a host-gene eQTL lead.
- Reference, all rarely edited pairs in 49 tissues: 8,830 of 9,771, 90.4% (88.7% to 91.9%) host genes within tissue opposite. Sites with no edited read are no different from other rarely edited sites.
- Records are in all 49 tissues; the largest: Cells-Cultured-fibroblasts 204 (91 of 107 pairs opposite); Brain-Cerebellum 149 (56 of 63 pairs opposite); Testis 145 (87 of 99 pairs opposite); Thyroid 141 (60 of 70 pairs opposite); Nerve-Tibial 119 (52 of 55 pairs opposite). Full table: `8a_by_tissue_no_edited_read.tsv`.

## 8b. The published value rebuilt where read depth is available (four tissues)

**Sentence:** The value the published code assigns, rebuilt from public data, predicts the direction and size of the editing QTL at rarely edited sites and not at other sites.

Value per measured sample (k + 0.5) / (d + 0.5), k = level x d rounded; samples below 20 reads get the site mean; z-score of the site. d is recount3 all-reads depth, an upper bound on the pipeline's coverage: a zero sample's value is too small by the factor by which d is too large, which leaves the order of the zero samples unchanged if that factor is similar across samples and moves the correlation in an unknown direction if it varies with expression. 6,258 entering pairs (4,178 rarely edited, 2,080 other); 6,163 of 2,248,324 measured records had d under 20 and were given 20.

| Value | Host genes agreeing in direction | Pairs agreeing | Median observed / predicted slope | Observed opposite where predicted opposite | Observed opposite where predicted same | Discrimination |
|---|---|---|---|---|---|---|
| **Main: z-score. Rarely edited sites** | 1,014 of 1,107, 91.6% (89.7% to 93.3%) | 3,842 of 4,178 (92.0%) | 1.93 | 3,737 of 3,944 (94.8%) | 129 of 234 (55.1%) | DISCRIMINATES |
| Main: z-score. Other sites | 321 of 464, 69.2% (64.7% to 73.4%) | 1,373 of 2,080 (66.0%) | 5.59 | 665 of 1,010 (65.8%) | 362 of 1,070 (33.8%) | DISCRIMINATES |
| Supplementary 1: plus the per-sample transform across entering sites (approximation). Rarely edited | 977 of 1,108, 88.2% (86.1% to 90.0%) | 3,768 of 4,178 (90.2%) | 1.29 | 3,657 of 3,858 (94.8%) | 209 of 320 (65.3%) | DISCRIMINATES |
| Supplementary 1. Other sites | 324 of 461, 70.3% (66.2% to 74.2%) | 1,370 of 2,080 (65.9%) | 5.86 | 664 of 1,011 (65.7%) | 363 of 1,069 (34.0%) | DISCRIMINATES |
| Supplementary 2: plus host-gene TPM regressed out afterwards. Rarely edited | 479 of 1,071, 44.7% (41.5% to 48.0%) | 2,019 of 4,178 (48.3%) | -2.29 | 1,881 of 2,055 (91.5%) | 1,985 of 2,123 (93.5%) | DOES NOT DISCRIMINATE |
| Supplementary 2. Other sites | 205 of 446, 46.0% (41.0% to 50.8%) | 960 of 2,080 (46.2%) | -18.18 | 540 of 1,173 (46.0%) | 487 of 907 (53.7%) | DOES NOT DISCRIMINATE |

- **Label, main: PREDICTS DIRECTION** (rule: 80% or more of host genes at rarely edited sites). **DISCRIMINATES** (rule: a difference of 20 points or more): 39.6 points.
- **Other sites.** The value also gives the observed direction more often than not there (321 of 464, 69.2% host genes) and separates the directions (32.0 points). The planned sentence's "and not at other sites" is therefore **not supported**; the accurate statement is that the prediction holds at both, more strongly at rarely edited sites. At other sites it says only that a value correlated with expression inherits the expression QTL; it does not say why the two are correlated.
- **Size.** At rarely edited sites the observed slope is larger than the predicted one (median ratio 1.93; 1.29 with the per-sample transform). The direction is predicted; the size is under-predicted by about half.
- **Where the correlation comes from.** At rarely edited sites the mean correlation of the value with expression is -0.23, of which -0.24 is carried by the samples with no edited read, 0.01 by the samples with an edited read and none by the samples below 20 reads (they sit at the site mean).
- **With expression regressed out afterwards (supplementary 2)** agreement is 479 of 1,071, 44.7% host genes (does not discriminate). This row is uninformative by construction: the residuals are orthogonal to TPM, so their correlation with rank-normal TPM measures only the difference between the two scales. The informative version of this step is run B of the simulation (8c).

### By share of samples with no edited read (main value, site classes pooled)

| Share of unedited samples | Host genes agreeing | Observed opposite where predicted opposite | Observed opposite where predicted same |
|---|---|---|---|
| under 50% | 321 of 464, 69.2% (64.7% to 73.4%) | 663 of 1,008 (65.8%) | 362 of 1,068 (33.9%) |
| 50% to under 80% | 300 of 358, 83.8% (79.5% to 87.7%) | 704 of 764 (92.1%) | 75 of 142 (52.8%) |
| 80% to under 95% | 489 of 528, 92.6% (90.1% to 94.8%) | 1,358 of 1,421 (95.6%) | 43 of 66 (65.2%) |
| 95% or more | 689 of 729, 94.5% (92.6% to 96.1%) | 1,677 of 1,761 (95.2%) | 11 of 28 (39.3%) |

### The three example sites (main value)

| Gene | Site, tissue | Samples: all / zero / with an edited read / below 20 reads | r | eQTL slope | Predicted slope | Observed slope | Observed / predicted | Directions agree |
|---|---|---|---|---|---|---|---|---|
| *TNFRSF14* | chr1:2561775, Pancreas | 305 / 295 / 7 / 3 | -0.66 | 0.430 | -0.282 | -0.150 | 0.53 | yes |
| *MYOZ1* | chr10:73637911, Heart-Atrial-Appendage | 372 / 320 / 4 / 48 | -0.58 | 1.081 | -0.631 | -0.884 | 1.40 | yes |
| *TRAP1* | chr16:3678761, Adipose-Subcutaneous | 581 / 359 / 123 / 99 | -0.13 | 0.933 | -0.123 | -0.296 | 2.40 | yes |

Counts: no pair was lost (no constant value; no sample without a depth file). Per-pair table: `8b_per_pair.tsv`.

## 8c. Simulation with the published steps in full

**Sentence:** Applied to simulated sites in which the variant affects expression only, the published steps return inverse editing QTLs at rarely edited sites and none in excess at well-edited sites.

Fixed in the plan: 400 samples; 7,000 sites per simulated tissue (1,000 at each of seven constant true editing levels), each with its own gene and variant; the variant affects expression only; depth proportional to expression (negative binomial, mean 40, size 5); ten seeds, so 10,000 sites per level. Steps: measured at 20 reads or more; site kept with 60 or more measured samples and not more than 40% unmeasured; value (k + 0.5) / (d + 0.5); site-mean fill; sites with a standard deviation under 0.005 dropped; z-score per site; rank-based normal transform of each sample across the kept sites; regression on genotype; significant at P under 1e-5.

### Run A, the README's workflow (primary): **REPRODUCED**

| True editing level | Samples with no edited read | Sites kept | Dropped for low variation | Significant editing QTLs (share of kept) | Opposite to the eQTL |
|---|---|---|---|---|---|
| 0% | 100.0% | 6,230 | 3,770 | 1,188 (19.07%; over seeds 16.80% to 20.53%) | 1,188 of 1,188 (100.0%; over seeds 100.0% to 100.0%) |
| 0.04% | 97.9% | 9,592 | 408 | 1,354 (14.12%; over seeds 10.68% to 16.75%) | 1,354 of 1,354 (100.0%; over seeds 100.0% to 100.0%) |
| 0.2% | 89.9% | 10,000 | 0 | 493 (4.93%; over seeds 3.70% to 5.40%) | 493 of 493 (100.0%; over seeds 100.0% to 100.0%) |
| 0.5% | 77.3% | 10,000 | 0 | 87 (0.87%; over seeds 0.40% to 1.30%) | 87 of 87 (100.0%; over seeds 100.0% to 100.0%) |
| 2% | 39.5% | 10,000 | 0 | 4 (0.04%; over seeds 0.00% to 0.20%) | 4 of 4 (100.0%; over seeds 100.0% to 100.0%) |
| 10% | 2.6% | 10,000 | 0 | 0 (0.00%; over seeds 0.00% to 0.00%) | none significant |
| 30% | 0.0% | 10,000 | 0 | 0 (0.00%; over seeds 0.00% to 0.00%) | none significant |

- At a true level of zero every measured sample is unedited: 6,230 sites were kept and 1,188 (19.1%) gave a significant editing QTL, all opposite. At 0.04%: 1,354 significant, all opposite. At 10% and 30%: none significant.
- The 40% filter dropped no site in this design; the low-variation filter dropped 3,770 of 10,000 sites at a level of zero.
- Among all kept sites, significant or not, the share opposite falls from 100.0% at zero to 56.2% at 30%.

### Run B, with the expression script's step added for every site: **NOT REPRODUCED**

No site at any level gave a significant editing QTL (65,822 kept sites in all). Regressing the value on host-gene expression removes the dependence that produces the inverse editing QTLs. Failed parts by the rule: level 0: only 0 significant; level 0.0004: only 0 significant.

### What the simulation rests on

- One depth setting, one eQTL size, one sample size; equal numbers of sites at seven levels, which is not the mix of a real tissue and enters through the across-sites step.
- No covariates and no hidden factors are simulated.
- Every significant simulated editing QTL is opposite (100%); the observed share at rarely edited sites is about 90%. The simulation has no other source of editing QTLs.

## Reading across the three parts

1. Editing QTLs exist where no sample has an edited read, and they run inverse (8a). Only a value that depends on coverage can produce them.
2. That value, rebuilt from public depth, gives the observed direction at rarely edited sites and separates the minority that run the other way (8b), which the logit-based reconstruction of Addition 5 did not.
3. The published steps alone, with a variant that affects expression only, return such editing QTLs at low editing levels and none at 10% or 30% (8c).
4. In the simulation, regressing host-gene expression out of the value at every site removes every such editing QTL (8c, run B). The released files hold thousands of them. They therefore behave as if host-gene expression had not been removed, which agrees with the code: its README has no such step and the separate script adjusts one site as written.
5. What this does not show: the share of observed editing QTLs at rarely edited sites that arise this way. The rebuilt value restates that depth rises with expression (Addition 4); its prediction of direction is no better than "always opposite" (92.0% against 92.5% of pairs), and its test is the minority it predicts to run the other way (55.1% opposite against 94.8%).

## Re-derivation

The second analyst re-derived all three parts in R without the first analysis's files: 8a from the raw-file site tables of earlier re-derivations, 8b from the matrices, expression files and depth files, 8c from the plan with seeds 77120801 to 77120810. Files: `verify/rederive_notes.txt` and the tables beside it.

- **8a: identical** in every count and share (3,491 records; 1,703 sites; 744 host genes; 1,602 pairs, 1,454 opposite; 1,029 of 1,122 host genes; the at-most-three column; 0 and 17 published pairs; 0 of the 56 tests).
- **8b main: identical** (1,014 of 1,107 host genes; 3,842 of 4,178 pairs; ratio 1.93; 3,737 of 3,944 against 129 of 234; the three example sites). Supplementary 1 differs in the second decimal place of its ranks and gives 1,002 of 1,113 (90.0%) and 94.5% against 56.8% in the second analysis, with the same two labels: samples filled with the site mean sit at zero up to floating-point error, and the per-sample ranking breaks those ties by that error (the reimplementation's code notes the same of the original). Supplementary 2: 480 of 1,077 (44.6%), does not discriminate, as in the first analysis.
- **8c: same labels.** Run A, second analyst: 1,123 of 6,036 kept sites significant at a true level of zero and 1,328 of 9,615 at 0.04%, all opposite; none at 10% or 30%. Run B: none significant at any level.

Points raised by the second analyst:

1. **8b, output 1 adds nothing over the base rate.** Predicting "opposite" for every rarely edited pair is right for 92.5%; the rebuilt value for 92.0%. Only output 2 (discrimination) is a test, and it rests on the 234 pairs (5.6%) where the prediction is "same"; their correlations are weak, and the contrast sharpens with the size of the correlation (above 0.1 in absolute value: 96.4% against 7 of 28).
2. **8b: the correlation is the depth of the zero samples.** With every zero sample given one common depth, agreement falls to 67.8% and the two shares differ by 6 points; with the level alone, 53.2% and 3 points. The result restates, at the level of the value, that depth rises with expression (Addition 4).
3. **8b, size.** The ratio of observed to predicted slope depends on the fill and on the across-sites step: 1.06 at pairs with no edited read, 1.19, 2.24 and 4.07 in the bands from the highest zero share down; 1.32 if samples below 20 reads are dropped. "Predicts the size" holds only at the most extreme sites.
4. **8b, checks that change nothing:** no floor at 20 reads; unrounded k; samples below 20 reads dropped (signs identical).
5. **8b, supplementary 2 is uninformative by construction:** residuals of a regression on TPM are orthogonal to TPM, so their correlation with rank-normal TPM measures only the non-linearity between the two scales. The informative version of that step is run B of the simulation.
6. **8a: one gene runs the other way.** ERAP1 has 63 of the 1,602 pairs in 16 tissues, 58 of them same-direction (39% of all same-direction pairs); without it the share is 94.2% by pair. It is not explained by the rebuilt value (8b: 11 pairs, none opposite, correlation negative at 10).
7. **8a: the 1,602 pairs are 825 sites and 450 host genes** repeated across tissues; the label clears its line by 1.7 points (lower bound 87.9%).
8. **8a: rounding is not the cause** where it can be checked: no measured sample at these pairs has a depth above 2,000 in the four tissues with depth.
9. **Two filters of the code would remove most of these records:** 1,848 of the 3,491 have over 40% of samples unmeasured, and in the four tissues the rebuilt value has a standard deviation under the code's line of 0.005 at all 152 such pairs. Either the pipeline's coverage is well below the all-reads depth, or the release did not apply these filters.
10. **8c: what the count of hits depends on.** The mix of true levels does not matter (one seed rerun with two other mixes). Without the across-sites step the direction is unchanged and the hit rate about halves. The low-variation filter sits on a knife edge at the plan's depth of 40 (median standard deviation of a level-zero site 0.00504 against 0.005): at a depth of 100 it drops nearly every level-zero site, and with the filter off the result stands. All significant simulated editing QTLs are opposite by construction: the simulation shows the steps are sufficient, not what share of the observed editing QTLs they explain.

## Departures

1. The script for 8a also wrote a row for records with one to three samples carrying an edited read; it is not in the plan and is not reported.
2. 8b: the split of the correlation into the parts carried by zero, edited and unmeasured samples was written into the script before the run and is not in the plan; it is descriptive.
