# Addition 7 results: does the host-gene expression signal colocalize with the outcome at the example loci?

Author: Bertrand Chin-Ming Tan. 29 November 2026. Author's order of 29 November (evening). Plan: `PLAN.md` in this folder, fixed 21:17 before any value was loaded. Run once; one independent re-derivation; no further round. No manuscript text.

**Sentence it feeds:** at *MYOZ1* and *TRAP1* the expression QTL of the host gene itself colocalizes with the outcome.

**Outcome.** Supported for *MYOZ1* and heart failure at both priors. Supported for *TRAP1* and eGFR at the default prior; at the conservative prior it is undecided. **The *MYOZ1* eQTL is not SHARED with atrial fibrillation:** undecided at the default prior and distinct at the conservative one.

| Pair | Label, default prior | Posterior shared / distinct | Label, conservative prior | Posterior shared / distinct | Variants shared of eQTL variants in the region | Lead of the eQTL | Lead of the outcome |
|---|---|---|---|---|---|---|---|
| *MYOZ1* eQTL, atrial appendage, by heart failure | **SHARED (Strong)** | 0.998 / 0.002 | SHARED (Strong) | 0.979 / 0.021 | 2,176 of 4,890 | rs2177843 (P 7.4e-34) | rs2177843 (P 1.2e-22) |
| *MYOZ1* eQTL, atrial appendage, by atrial fibrillation | **UNDECIDED (Suggestive)** | 0.574 / 0.426 | DISTINCT | 0.119 / 0.881 | 2,277 of 4,890 | rs2177843 (P 7.4e-34) | rs7915134 (P 9.7e-35) |
| *TRAP1* eQTL, subcutaneous adipose, by eGFR (existing phase 2 result) | **SHARED (Strong)** | 0.924 / 0.076 | UNDECIDED (Suggestive) | 0.550 / 0.450 | 5,298 (window 1,000 kb) | rs4786429 (P 2.7e-74) | rs1635404 (P 2.5e-10) |

- Labels by the screen's rule: SHARED = strong (posterior shared of 0.80 or more and at least five times the posterior distinct) or moderate; DISTINCT = posterior distinct of 0.80 or more; UNDECIDED otherwise, with the screen's name for it.
- *MYOZ1*: eQTL Catalogue QTD000251 (GTEx atrial appendage, 372 donors), the region already downloaded (site +/- 1 Mb); outcomes from the screen's own extracts; settings of the screen. The lead of the eQTL is among the shared variants for both outcomes. For heart failure the eQTL lead and the outcome lead are the same variant; for atrial fibrillation they differ (rs2177843 against rs7915134).
- *TRAP1*: source `results/phase2/p26_dnase1/pairwise_coloc.tsv`, row with window 1,000 kb and unmodified standard errors. The three other existing rows of this pair (250 kb; expression standard errors multiplied by 0.933) give the same posteriors to three decimals: 250 kb, published: 0.924 / 0.550; 250 kb, E_and_T_official_z: 0.924 / 0.550; 1000 kb, published: 0.924 / 0.550; 1000 kb, E_and_T_official_z: 0.924 / 0.550.
- For the text: the edQTL of the *MYOZ1* site colocalized with both heart failure and atrial fibrillation in the screen; the eQTL of *MYOZ1* supports a shared signal only with heart failure.

## Re-derivation

The second analyst wrote the approximate Bayes factors and the five posteriors out in Python from the coloc source, without calling the package. Engine check against an existing project result: largest difference 5.6e-16. *MYOZ1*: the same 2,176 and 2,277 shared variants and the same posteriors and labels at both priors (`verify/myoz1_posteriors.tsv`). *TRAP1*: the inputs were found (`results/phase2/p26_dnase1/harmonised_tracks_1Mb.tsv.gz`) and all four existing rows reproduced (largest difference 4.4e-16); a second route from the raw eQTL Catalogue region and the screen's eGFR extract gave 0.924 and 0.550. Files: `verify/`.

Checks by the second analyst, none changing a label: windows of 500 kb and 250 kb (atrial fibrillation 0.584 and 0.590 at the default prior); indels removed; duplicated rsIDs dropped; expression variance estimated another way. The variants missing from the outcome extracts do not carry the eQTL signal (80% and 82% of variants with eQTL P under 5e-8 are shared, the lead included).

Points raised by the second analyst:

1. At the *MYOZ1* locus the best atrial fibrillation variants and the eQTL lead sit in one block with P of 1e-31 to 1e-35; the method assumes one causal variant per trait, which is the likely reason for the split between shared and distinct.
2. *TRAP1*: the shared posterior rests on one variant (rs4786429; eGFR P 2.0e-8), and shared is 12 times distinct at the default prior and 1.2 times at the conservative one. The label depends on the prior.
3. The heart-failure standard errors are about half those expected from the sample size and case share the screen's script assumes. These do not enter the posteriors for a case-control outcome given effect and standard error; the study behind the extract should be confirmed before the text names its size.
4. The outcome extracts carry no alleles, so no direction of effect can be read from them.

## Departures

None. (The eQTL file's rsID column carries a carriage return inside its quotes; it was stripped and every rsID checked against the pattern.)
