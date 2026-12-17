# Addition 6 results: counts from existing tables

Author: Bertrand Chin-Ming Tan. 29 November 2026. Author's order of 29 November (evening). Plan: `PLAN.md` in this folder, fixed 21:17 before any value was loaded. Run once; one independent re-derivation; no further round. No manuscript text.

Counts only. Reproduced before counting: 218 supported tests; 205 with a host gene and editing levels; 97 whose lead is a host-gene eQTL; 56 at rarely edited sites with inverse effects.

## (a) Supported colocalizations whose lead is a host-gene eQTL, by site class and direction (main)

| Site class | Direction | Tests | Sites | Distinct host genes |
|---|---|---|---|---|
| rarely edited | inverse | 56 (22 strong, 34 moderate; 13 hold at the conservative prior) | 55 | 22 |
| rarely edited | same | 5 (5 strong, 0 moderate; 0 hold at the conservative prior) | 5 | 1 |
| other | inverse | 27 (12 strong, 15 moderate; 4 hold at the conservative prior) | 25 | 14 |
| other | same | 9 (1 strong, 8 moderate; 1 hold at the conservative prior) | 9 | 8 |

- 97 tests, 94 sites (each in one tissue; 94 distinct coordinates), 35 distinct host genes; 10 genes fall in more than one cell and are counted in each.
- **Sentence on better-edited sites.** Among the screen's supported colocalizations at better-edited sites, 27 of 36 tests (25 of 34 sites; 14 host genes with an inverse site, 8 with a same-direction site) also ran inverse to the host-gene eQTL. A sentence saying that better-edited sites show no such pattern among disease colocalizations is **not supported** by these counts; in the tissue-wide comparison the share at other sites is about one half.
- The 5 rarely edited tests with the same direction are all one gene (MMP24-AS1).
- Where the 56 tests with the pattern come from: *LARS* 12, *WHAMM* 9, *RAB29* 6; by tissue Adipose-Subcutaneous 24, Whole-Blood 8, Heart-Atrial-Appendage 7, Artery-Tibial 7, Heart-Left-Ventricle 4, Liver 2, Adipose-Visceral-Omentum 2, Pancreas 2; by outcome eGFR 20, AF 16, Stroke 14, HF 6; 55 sites in 22 host genes; 34 moderate and 22 strong; 13 hold at the conservative prior; 43 have a posterior under 0.5 there.

## (b) The screen by host gene (main table)

| Sites of the gene that are rarely edited with inverse effects | Genes | Best support strong | of which hold at the conservative prior | Best support moderate | of which hold at the conservative prior |
|---|---|---|---|---|---|
| All | 15 | 5 | 3 | 10 | 0 |
| Some | 7 | 5 | 3 | 2 | 0 |
| None | 13 | 6 | 1 | 7 | 0 |
| Total | 35 | 16 | 7 | 19 | 0 |

**Sentence by host gene.** Of 35 host genes with a supported colocalization whose lead is a host-gene eQTL, 15 had the pattern at every such site (5 with strong support, 3 of them holding at the conservative prior; 10 with moderate support, none holding), 7 at some sites and 13 at none. Genes with the pattern at every site, by outcome (a gene can count under more than one): AF 4, CKD 0, HF 5, Stroke 2, eGFR 5.

| Host gene | Outcomes | Tissues | Tests | Sites | Rarely edited: inverse / same | Other: inverse / same | Pattern | Best support | Holds at the conservative prior (tests) | Best posterior: default / conservative |
|---|---|---|---|---|---|---|---|---|---|---|
| *GGCX* | HF | Adipose-Visceral-Omentum, Pancreas | 2 | 2 | 2 / 0 | 0 / 0 | all | strong | no (0) | 0.903 / 0.483 |
| *MEGF9* | eGFR | Adipose-Subcutaneous | 4 | 4 | 4 / 0 | 0 / 0 | all | strong | no (0) | 0.804 / 0.291 |
| *MYOZ1* | AF, HF | Heart-Atrial-Appendage | 2 | 1 | 1 / 0 | 0 / 0 | all | strong | yes (2) | 0.996 / 0.963 |
| *RAB29* | AF | Adipose-Subcutaneous, Artery-Tibial, Whole-Blood | 6 | 6 | 6 / 0 | 0 / 0 | all | strong | yes (1) | 0.977 / 0.806 |
| *WHAMM* | eGFR | Adipose-Subcutaneous, Liver | 9 | 9 | 9 / 0 | 0 / 0 | all | strong | yes (6) | 0.979 / 0.824 |
| *ARL16* | AF | Whole-Blood | 3 | 3 | 3 / 0 | 0 / 0 | all | moderate | no (0) | 0.545 / 0.107 |
| *CD302* | AF | Whole-Blood | 1 | 1 | 1 / 0 | 0 / 0 | all | moderate | no (0) | 0.568 / 0.116 |
| *CWF19L1* | eGFR | Artery-Tibial | 1 | 1 | 1 / 0 | 0 / 0 | all | moderate | no (0) | 0.508 / 0.094 |
| *FUT11* | eGFR | Adipose-Subcutaneous | 1 | 1 | 1 / 0 | 0 / 0 | all | moderate | no (0) | 0.681 / 0.176 |
| *GINM1* | eGFR | Whole-Blood | 1 | 1 | 1 / 0 | 0 / 0 | all | moderate | no (0) | 0.507 / 0.093 |
| *HSD17B12* | HF | Whole-Blood | 1 | 1 | 1 / 0 | 0 / 0 | all | moderate | no (0) | 0.674 / 0.171 |
| *LARS* | Stroke | Adipose-Subcutaneous, Adipose-Visceral-Omentum, Artery-Tibial, Heart-Atrial-Appendage, Heart-Left-Ventricle, Pancreas | 12 | 12 | 12 / 0 | 0 / 0 | all | moderate | no (0) | 0.734 / 0.216 |
| *NBEAL1* | Stroke | Artery-Tibial | 1 | 1 | 1 / 0 | 0 / 0 | all | moderate | no (0) | 0.779 / 0.260 |
| *NPC1* | HF | Heart-Atrial-Appendage | 1 | 1 | 1 / 0 | 0 / 0 | all | moderate | no (0) | 0.689 / 0.182 |
| *SMC6* | HF | Liver | 1 | 1 | 1 / 0 | 0 / 0 | all | moderate | no (0) | 0.742 / 0.224 |
| *CDK10* | eGFR | Pancreas | 1 | 1 | 0 / 0 | 1 / 0 | none | strong | no (0) | 0.921 / 0.537 |
| *CYTH1* | AF, HF | Adipose-Subcutaneous | 2 | 1 | 0 / 0 | 1 / 0 | none | strong | no (0) | 0.898 / 0.469 |
| *GGNBP2* | CKD, eGFR | Adipose-Subcutaneous | 2 | 1 | 0 / 0 | 1 / 0 | none | strong | no (0) | 0.846 / 0.354 |
| *HSPB7* | HF | Artery-Tibial | 1 | 1 | 0 / 0 | 1 / 0 | none | strong | no (0) | 0.937 / 0.599 |
| *MMP24-AS1* | Stroke | Adipose-Subcutaneous | 5 | 5 | 0 / 5 | 0 / 0 | none | strong | no (0) | 0.921 / 0.539 |
| *RASA4* | eGFR | Adipose-Subcutaneous | 2 | 2 | 0 / 0 | 1 / 1 | none | strong | yes (1) | 0.970 / 0.765 |
| *ARRB2* | AF | Whole-Blood | 6 | 6 | 0 / 0 | 5 / 1 | none | moderate | no (0) | 0.541 / 0.106 |
| *INPP5B* | AF | Artery-Tibial | 2 | 2 | 0 / 0 | 0 / 2 | none | moderate | no (0) | 0.565 / 0.115 |
| *LATS1* | eGFR | Adipose-Subcutaneous | 1 | 1 | 0 / 0 | 0 / 1 | none | moderate | no (0) | 0.605 / 0.133 |
| *MDM4* | AF | Adipose-Subcutaneous, Whole-Blood | 2 | 2 | 0 / 0 | 1 / 1 | none | moderate | no (0) | 0.737 / 0.219 |
| *NUP43* | eGFR | Adipose-Subcutaneous | 1 | 1 | 0 / 0 | 1 / 0 | none | moderate | no (0) | 0.510 / 0.094 |
| *TOM1L2* | Stroke | Artery-Tibial | 1 | 1 | 0 / 0 | 0 / 1 | none | moderate | no (0) | 0.730 / 0.213 |
| *TRIM65* | eGFR | Adipose-Subcutaneous | 1 | 1 | 0 / 0 | 0 / 1 | none | moderate | no (0) | 0.585 / 0.123 |
| *CEBPZOS* | AF, Stroke | Adipose-Subcutaneous, Artery-Aorta, Heart-Atrial-Appendage, Heart-Left-Ventricle | 5 | 5 | 2 / 0 | 3 / 0 | some | strong | no (0) | 0.895 / 0.459 |
| *GNB4* | AF | Heart-Atrial-Appendage | 3 | 3 | 2 / 0 | 1 / 0 | some | strong | yes (3) | 0.992 / 0.925 |
| *NPLOC4* | eGFR | Adipose-Subcutaneous | 4 | 4 | 2 / 0 | 2 / 0 | some | strong | no (0) | 0.851 / 0.363 |
| *PALMD* | AF | Adipose-Subcutaneous, Heart-Left-Ventricle | 3 | 3 | 1 / 0 | 2 / 0 | some | strong | yes (3) | 0.992 / 0.926 |
| *TRAP1* | AF, eGFR | Adipose-Subcutaneous, Artery-Tibial | 5 | 5 | 1 / 0 | 4 / 0 | some | strong | yes (2) | 0.986 / 0.878 |
| *AHSA2* | AF | Artery-Tibial, Whole-Blood | 2 | 2 | 1 / 0 | 0 / 1 | some | moderate | no (0) | 0.808 / 0.297 |
| *CEP104* | eGFR | Artery-Tibial | 2 | 2 | 1 / 0 | 1 / 0 | some | moderate | no (0) | 0.593 / 0.127 |

## (c) Published pairs of a gene and a trait, by kind of trait (main)

The published table has no trait groups; the grouping was written into the plan first.

| Trait group | Published pairs | Assessable | Pattern at every assessable site | Pattern at one or more sites |
|---|---|---|---|---|
| Anthropometric | 461 | 115 | 56 | 78 |
| Immune-mediated | 165 | 35 | 17 | 25 |
| Cardiometabolic | 141 | 25 | 11 | 17 |
| Neurological and psychiatric | 64 | 13 | 5 | 7 |
| Total | 831 | 188 | 89 | 127 |

Traits with at least one pair with the pattern at every assessable site: Height 36 of 76 assessable; BMI 20 of 39 assessable; Total cholesterol 4 of 6 assessable; LDL cholesterol 4 of 6 assessable; HDL cholesterol 3 of 8 assessable; Systemic-Sclerosis_Lopez-Isac_2019 3 of 4 assessable; Multiple-Sclerosis 3 of 4 assessable; Inflammatory-Bowel-Disease 3 of 3 assessable; Parkinsons_Pankratz_2012 2 of 3 assessable; Asthma 2 of 2 assessable; Neuroticism_Luciano_2017 2 of 4 assessable; Celiac-Disease_Trynka_2011 1 of 3 assessable; Depression-Meta-Analysis 1 of 1 assessable; Ulcerative-Colitis 1 of 1 assessable; Psoriasis_Tsoi_2012 1 of 2 assessable; Primary-Biliary-Cirrhosis_Cordell_2015 1 of 4 assessable; Crohns-Disease 1 of 3 assessable; Type 1 diabetes 1 of 4 assessable.
The group "Other" (exfoliation syndrome) has no row with a posterior of at least 0.9. Per-trait table: `c_by_trait.tsv`.

## (d) Lookup against colocalization of the edQTL with the host-gene eQTL, by site class (supplementary; pairs of S3 Fig B)

| Lookup call | Site class | Shared | Distinct | Undecided |
|---|---|---|---|---|
| editing-specific | rarely edited | 0 | 0 | 24 |
| editing-specific | other | 0 | 4 | 31 |
| lead is host eQTL | rarely edited | 28 | 10 | 25 |
| lead is host eQTL | other | 10 | 25 | 29 |
| lead is host sQTL only | rarely edited | 0 | 0 | 5 |
| lead is host sQTL only | other | 0 | 4 | 13 |

208 pairs (three tissues of the pilot). The unsplit table reproduces S3 Fig B. Where the lead is a host-gene eQTL: at rarely edited sites 28 shared, 10 distinct, 25 undecided; at other sites 10, 25 and 29.

## (e) Every site of *TRAP1* and *TNFRSF14* with a supported or published colocalization (supplementary)

| Gene | Source | Site | Tissue | Trait | Posterior | Median level | Share with no edited read | Site class | Lead | Lead is a host-gene eQTL | edQTL slope | eQTL slope | Direction | Note |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| *TRAP1* | screen | chr16:3679233 | Artery-Tibial | eGFR | 0.780 / 0.262 (default / conservative; Moderate) | 0.018 | 0.456 | other | chr16_3678707_T_C_b38 | yes | -0.250 | 0.690 | inverse |  |
| *TRAP1* | screen | chr16:3679204 | Adipose-Subcutaneous | AF | 0.700 / 0.189 (default / conservative; Moderate) | 0.203 | 0.013 | other | chr16_3678583_C_T_b38 | yes | -0.291 | 0.305 | inverse |  |
| *TRAP1* | screen | chr16:3679228 | Adipose-Subcutaneous | AF | 0.617 / 0.139 (default / conservative; Moderate) | 0.024 | 0.386 | other | chr16_3678583_C_T_b38 | yes | -0.266 | 0.305 | inverse |  |
| *TRAP1* | screen | chr16:3678761 | Adipose-Subcutaneous | eGFR | 0.986 / 0.878 (default / conservative; Strong) | 0.000 | 0.745 | rarely edited | chr16_3678516_C_T_b38 | yes | -0.296 | 0.933 | inverse |  |
| *TRAP1* | screen | chr16:3679110 | Adipose-Subcutaneous | eGFR | 0.973 / 0.785 (default / conservative; Strong) | 0.023 | 0.405 | other | chr16_3678516_C_T_b38 | yes | -0.281 | 0.933 | inverse |  |
| *TNFRSF14* | published | chr1:2561775 | Pancreas | Celiac-Disease_Trynka_2011 | 0.984 | 0.000 | 0.977 | rarely edited | chr1_2566239_A_G_b38 | yes | -0.150 | 0.430 | inverse |  |
| *TNFRSF14* | published |  | Brain-Nucleus-accumbens-basal-ganglia | Inflammatory-Bowel-Disease | 0.945 |  |  |  |  |  |  |  |  | no significant site hosted by the gene in this tissue |
| *TNFRSF14* | published | chr1:2561860 | Pituitary | Inflammatory-Bowel-Disease | 0.935 | 0.000 | 0.990 | rarely edited | chr1_2569454_G_A_b38 | yes | -0.167 | 0.341 | inverse |  |
| *TNFRSF14* | published | chr1:2562058 | Spleen | Inflammatory-Bowel-Disease | 0.942 | 0.014 | 0.379 | other | chr1_2566202_G_A_b38 | no | -0.385 |  | not defined (lead not a host-gene eQTL) |  |
| *TNFRSF14* | published | chr1:2561775 | Pancreas | Multiple-Sclerosis | 0.929 | 0.000 | 0.977 | rarely edited | chr1_2566239_A_G_b38 | yes | -0.150 | 0.430 | inverse |  |
| *TNFRSF14* | published |  | Brain-Nucleus-accumbens-basal-ganglia | Ulcerative-Colitis | 0.928 |  |  |  |  |  |  |  |  | no significant site hosted by the gene in this tissue |
| *TNFRSF14* | published | chr1:2561860 | Pituitary | Ulcerative-Colitis | 0.924 | 0.000 | 0.990 | rarely edited | chr1_2569454_G_A_b38 | yes | -0.167 | 0.341 | inverse |  |
| *TNFRSF14* | published | chr1:2562058 | Spleen | Ulcerative-Colitis | 0.930 | 0.014 | 0.379 | other | chr1_2566202_G_A_b38 | no | -0.385 |  | not defined (lead not a host-gene eQTL) |  |

Both sites named by the reader are listed: the better-edited *TRAP1* site and the *TNFRSF14* spleen site (present, present).

## Re-derivation

The second analyst rebuilt all 49 tissues in R from the raw files (official edQTL files, significant pairs, eQTL and matrix archives, strand-step host table), not from the T12 extraction tables or S4 and S5 Tables. Every count of (a) to (e) is identical to the first analysis: the reproduction counts 218, 205, 97 and 56; the two-by-two in tests, sites and host genes; the 35 host genes (15, 7, 13) with their support levels and the seven that hold at the conservative prior; the four trait groups (56 of 115, 17 of 35, 11 of 25, 5 of 13; totals 831, 188, 89, 127); the pilot table by site class; and the TRAP1 and TNFRSF14 site lists. Files: `verify/rederive_notes.txt` and the tables beside it.

Points raised by the second analyst:

1. Where the 56 tests come from: three genes give 27 (LARS 12, WHAMM 9, RAB29 6) and subcutaneous adipose gives 24; 12 of the 14 stroke tests are LARS, all moderate, none holding at the conservative prior.
2. Of the 15 host genes with the pattern at every site, 10 have moderate support only and 8 rest on one test; MYOZ1, RAB29 and WHAMM hold at the conservative prior.
3. The share of assessable published pairs with the pattern is similar in every trait group (49%, 49%, 44%, 38%); height and body mass index are 56 of the 89 because they are 115 of the 188 assessable pairs.
4. The class "other" includes sites that are barely edited: three of the four TRAP1 sites in it have a median level near 0.02 (the fourth, chr16:3679204, 0.20). No entering test has a median between 0 and 0.018.
5. TNFRSF14 with inflammatory bowel disease and ulcerative colitis counts as having the pattern at every assessable site on the pituitary site alone, reached through the gene and not the reported variant; the better-edited spleen site has a lead that is not a host-gene eQTL and leaves the denominator.
6. Choices the plan left open change little: counting every supported site of a gene (not only those with a host-eQTL lead) gives 13, 9 and 13 genes in place of 15, 7 and 13.

## Departures

1. The plan's section 0 misquoted two totals of the published result ("89 assessable, 69 with the pattern"; the facts are 188 and 89). Corrected in the plan with a dated note on the first run; no definition changed.
