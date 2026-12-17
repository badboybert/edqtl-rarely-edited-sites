# A6 pilot: editing-specific call by colocalization (expression arm, three tissues)

Author: Bertrand Chin-Ming Tan. Date: 2026-11-27. Folder: `results/phase4/t11/A6_coloc_call_pilot/`.
Pilot only: three tissues, expression arm. No splicing arm, no other tissue, nothing downloaded. Counts only; no model.
Rules were fixed in `PRESPEC.txt` before any extraction or colocalization. All numbers below are written by
`05_verify_and_write.py` from `pairs.tsv` and `work/`.

## 1. Answer

- Tissues: Whole-Blood, Pancreas, Artery-Aorta (the only three that met the rule; section 2).
- Units: 234 colocalization tests with a host gene on the edited strand = 208 editing site x tissue pairs
  (84 host gene x tissue pairs). These are 234 of the 825 tests classed at the narrowest
  scope, and 37 of its 205 tests with strong or moderate support.
- Primary call (released scale, p12 = 1e-5): **NOT ASSESSABLE 127 of 208 (61.1%)**, SHARED 38 of 208 (18.3%), DISTINCT 43 of 208 (20.7%).
  Among the 81 assessable pairs: SHARED 38 of 81 (46.9%), DISTINCT 43 of 81 (53.1%).
- Not assessable, by reason: NA4 ambiguous: 109; NA3 low power: neither trait (H0 largest): 13; NA3 low power: edQTL only, no eQTL signal (H1 largest): 3; NA1 host gene has no rows in the eQTL file: 2.
- Cross-table against the lookup call at the narrowest scope (pairs):

| lookup call (host gene, test tissue) | SHARED | DISTINCT | NOT ASSESSABLE | total |
|---|---|---|---|---|
| editing-specific (lead not a significant host eQTL or sQTL) | 0 | 4 | 55 | 59 |
| linked (lead is a significant host eQTL or sQTL) | 38 | 39 | 72 | 149 |
| total | 38 | 43 | 127 | 208 |

- What the cross-table shows. No pair that the lookup calls editing-specific has a shared edQTL-eQTL signal
  (0 of 59), so the two calls do not contradict each other in that direction. But colocalization
  positively supports "distinct from host expression" at only 4 of those 59 pairs; the other
  55 cannot be assessed. Among the 149 pairs the lookup calls linked, 38 are SHARED,
  39 are DISTINCT (the lead is a significant host eQTL at 35 of the 43 DISTINCT pairs, so
  "lead is an eQTL" and "same signal" are different statements) and 72 are not assessable.
- By outcome support (pairs; a pair is strong/moderate when any of its tests has tier_1e5 Strong or Moderate):

| support | lookup call | SHARED | DISTINCT | NOT ASSESSABLE | total |
|---|---|---|---|---|---|
| strong/moderate | editing-specific | 0 | 2 | 12 | 14 |
| strong/moderate | linked | 9 | 6 | 7 | 22 |
| other | editing-specific | 0 | 2 | 43 | 45 |
| other | linked | 29 | 33 | 65 | 127 |

  Strong/moderate pairs: SHARED 9 of 36 (25.0%), DISTINCT 8 of 36 (22.2%),
  NOT ASSESSABLE 19 of 36 (52.8%). Other pairs: SHARED 29 of 172 (16.9%),
  DISTINCT 35 of 172 (20.3%), NOT ASSESSABLE 108 of 172 (62.8%).
  With 36 strong/moderate pairs, of which 17 are assessable, the pilot cannot say whether the
  depletion seen by lookup holds under a colocalization call. Test-level versions of both tables are in section 5.
- Sensitivity. p12 = 1e-6, released: {'NOT ASSESSABLE': 144, 'DISTINCT': 51, 'SHARED': 13}. Calibrated scale, p12 = 1e-5 (203 pairs with a
  calibration factor; 5 without): {'NOT ASSESSABLE': 105, 'DISTINCT': 55, 'SHARED': 43}. Calibrated, p12 = 1e-6: {'NOT ASSESSABLE': 117, 'DISTINCT': 70, 'SHARED': 16}.
  On the calibrated scale no lookup editing-specific pair is SHARED either
  (0 of 54; DISTINCT 6).

## 2. Inventory of full eQTL statistics on disk and choice of tissues

Rule (PRESPEC.txt, stated before running): eligible = a tissue with registry tests with a host gene, a full all-gene
eQTL file with ref/alt alleles on disk, and an identity that can be established from files; take the three eligible
tissues with the most tests. Exactly three tissues are eligible.

| tissue | on disk | form | registry tests with host | status |
|---|---|---|---|---|
| Whole-Blood | `CKM papers/paper 6/analysis/data/eqtl/QTD000356.all.tsv.gz` (2,797,518,844 bytes; 123,192,057 rows; 16,701 genes) | eQTL Catalogue all-association, all genes, alleles | 121 | CHOSEN |
| Pancreas | `.../QTD000296.all.tsv.gz` (2,977,331,266 bytes; 135,889,132 rows; 18,870 genes) | same | 63 | CHOSEN |
| Artery-Aorta | `.../QTD000131.all.tsv.gz` (3,473,236,781 bytes; 156,857,426 rows; 21,888 genes) | same | 50 | CHOSEN |
| Kidney-Cortex | `.../QTD000261.all.tsv.gz` | same | 0 | not chosen: no registry test |
| Liver | `.../eqtl/liver/<ENSG>.tsv` (3,525 per-gene files) | derivative: rsid, chr, pos, beta, se, maf; no alleles, no sample size, candidate-gene subset; parent file not on disk | 123 (100 tests, 9 of 22 host genes, have a per-gene file) | not chosen: fails the allele, all-gene and identity conditions (MAF granularity is consistent with n = 208, which is not proof of identity) |
| Adipose-Subcutaneous | `data/phase2_downloads/p26_eqtlcat_region_QTD000116/` (TRAP1 region only) | one region | 224 | not chosen (one locus); used for the engine sanity check |
| Adipose-Visceral, Artery-Tibial, Heart-Atrial-Appendage, Heart-Left-Ventricle | none | - | 27, 165, 33, 19 | not chosen: nothing on disk |
| Artery-Coronary | none | - | (not among the nine lookup tissues) | not chosen |

The per-gene folders `artery/`, `blood/`, `pancreas/`, `kidney/` beside the full files are extracts made by
`paper 6/analysis/src/extract_eqtl_tissue.py` for that project's candidate genes (they cover 8 of 29, 15 of 33 and 9 of 22
host genes in aorta, blood and pancreas); they were not used. The full files were.

Dataset identity (from the files and `data/phase2_downloads/p26_eqtlcat_metadata/dataset_metadata_r7.tsv`):

| | Whole-Blood | Pancreas | Artery-Aorta |
|---|---|---|---|
| dataset | QTD000356 | QTD000296 | QTD000131 |
| metadata row | GTEx, blood, ge, n 670 | GTEx, pancreas, ge, n 305 | GTEx, artery_aorta, ge, n 387 |
| max allele number in file / 2 | 670 | 305 | 387 |
| the only GTEx ge dataset with that n in the metadata | yes | yes | yes |
| GTEx v8 significant host-gene eQTL pairs found in the file (exact variant, gene) | 16,428 of 17,945 | 4,013 of 4,040 | 5,202 of 6,342 |
| sign agreement of those pairs | 0.987 | 1.000 | 0.913 |
| Pearson r of z | 0.971 | 0.982 | 0.855 |
| median abs z, Catalogue / GTEx (GTEx pairs are selected as significant) | 0.67 | 0.74 | 0.65 |

Source: eQTL Catalogue release (QTS000015 = GTEx; PMID 32913098 in the metadata), a uniform REPROCESSING of GTEx v8, not
GTEx's own eQTL statistics. Quantification "ge" (gene expression; the Catalogue's normalization, not GTEx's TMM +
inverse-normal pipeline; the files themselves do not state the normalization). Genome build GRCh38 (variant IDs
chr_pos_ref_alt; all 979,319 shared variants carry the same rsID in both sources). Effects are per alt allele.
Sample size is the same as the edQTL sample size the project uses for the tissue (670, 305, 387).
The reprocessing differs from GTEx at some genes: in aorta, the lower agreement comes from one host gene,
ENSG00000145020 (median TPM 0.48; sign agreement 0.65 over 1,304 pairs; Catalogue median abs z 1.7 against 5.6 in GTEx),
and ENSG00000145029 (1,102 GTEx significant pairs) is absent from the Catalogue file; in blood, ENSG00000173209 (1,321
GTEx significant pairs) is absent. These two absent genes are the two NA1 pairs.

## 3. Method as run

- edQTL: rows of each site re-read from `data/gtex_allpairs/<T>/<T>.nominal.allpairs.txt.gz` (all 208 sites found;
  rows identical to the project's cached inputs `results/stageB/edqtl_cis_<T>.tsv` in all three tissues). Filters as
  the registry tests (rsID present, slope_se > 0, 0 < maf < 1). Released scale = as distributed. Calibrated scale =
  slope_se x c, c from `results/phase2/p46_calib883/c_factors_site_tissue.tsv` (per site and tissue; as
  `scripts/46_calib883_02_coloc.R`); 203 of 208 pairs have c (min 0.430, median 0.866, max 1.449).
- Variant matching: position = site + distance; (rsID, chr, position) looked up in the GTEx v8 WGS lookup table to
  get chr, pos, ref, alt (GRCh38); eQTL Catalogue rows carry chr, pos, ref, alt (GRCh38). Exact join on all four.
  **No liftover was needed; none was done.** Losses on the edQTL side: 616 rows without an rsID,
  5,014 not found in the lookup at that rsID and position, 1,316 with more than one lookup variant; 1,007,374 of
  1,013,704 filtered rows mapped (99.38%). Shared variants per pair: min 1,706, median 4,737,
  max 17,201; within the overlapping span the join keeps 0.986 to 0.998 of the smaller input.
- Window: every variant shared by the edQTL file (site +/- 1 Mb) and the eQTL file (gene TSS +/- 1 Mb). Minimum 20
  shared variants (project rule); no run pair was near it.
- coloc.abf, R package coloc 5.2.3 (installed; own Bayes factors were used only as a check). Both traits
  quantitative, effect and variance, own MAF, N edQTL 670/305/387, N eQTL = max allele number / 2; p1 = p2 = 1e-4;
  p12 = 1e-5 and 1e-6. For pairs with more than 10,000 variants coloc lowers p1 and p2, as in the project.
- Call: SHARED H4 >= 0.8; DISTINCT H3 >= 0.8; otherwise NOT ASSESSABLE (NA1 host absent from the eQTL file; NA2 fewer
  than 20 shared variants; NA3 H0+H1+H2 >= 0.8; NA4 the rest). H0+H1+H2 is in `pairs.tsv` (`H012_*`) for every pair.
- Deviation from PRESPEC: none in the rules. One correction during the run: the first harmonisation dropped eQTL
  Catalogue variants listed once per rsID synonym; they are now collapsed to one row (statistics identical, asserted).
  This was found because the sanity pair had 727 variants instead of the project's 744; no call had been looked at.

## 4. Sanity and verification

- Engine sanity (project value): the same code on chr16_3678761 x TRAP1 eQTL, Adipose-Subcutaneous, +/- 250 kb gives
  H4 0.999475 / 0.994772 against the project's 0.999475 / 0.994771 (max abs difference over ten posteriors
  3.0e-07), with 743 variants against 744: the project run kept one indel without an rsID that the
  registry filter removes. Adipose is not a pilot tissue; this checks the code path, on the project's raw extracts.
- In-pilot check against `data/eqtl_sqtl/GTEx_Analysis_v8_eQTL/`: at all 38 SHARED pairs the edQTL lead is a significant
  GTEx v8 eQTL of the host gene in that tissue, and so is the variant with the highest shared-variant posterior
  (38 of 38). The 28 run pairs whose host gene has no significant GTEx v8 eQTL pair in the tissue all have a
  posterior below 0.8 that the eQTL trait has any signal (0 of 28 at or above 0.8).
- Independent re-computation: a numpy implementation of the approximate Bayes factors and the five posteriors,
  written separately from the R package, reproduces all 206 run pairs at both priors (max abs difference 4.2e-14).
- Not done: no independent adversarial review of the harmonisation code by a second analyst or agent; no mutation
  test of the join. The pilot's checks are the three above plus the join audit.

## 5. All count tables (written by 04_report.py)

```
Author: Bertrand Chin-Ming Tan
UNITS: 234 tests, 208 site x tissue pairs, host gene x tissue pairs: 84 | by tissue (pairs): {'Artery-Aorta': 40, 'Pancreas': 56, 'Whole-Blood': 112} | tests: {'Artery-Aorta': 50, 'Pancreas': 63, 'Whole-Blood': 121}

== PRIMARY (released scale, p12 = 1e-5), site x tissue pairs ==
SHARED: 38 of 208 (18.3%)
DISTINCT: 43 of 208 (20.7%)
NOT ASSESSABLE: 127 of 208 (61.1%)
assessable: 81 of 208 (38.9%); among assessable SHARED 38 (46.9%), DISTINCT 43 (53.1%)
not assessable by reason:
reason_1e5_rel
NA4 ambiguous                                             109
NA3 low power: neither trait (H0 largest)                  13
NA3 low power: edQTL only, no eQTL signal (H1 largest)      3
NA1 host gene has no rows in the eQTL file                  2

by tissue (pairs)
call_1e5_rel  DISTINCT  NOT ASSESSABLE  SHARED  total
tissue                                               
Artery-Aorta         3              36       1     40
Pancreas             5              34      17     56
Whole-Blood         35              57      20    112
total               43             127      38    208

not-assessable reasons by tissue (pairs)
reason_1e5_rel  NA1 host gene has no rows in the eQTL file  NA3 low power: edQTL only, no eQTL signal (H1 largest)  NA3 low power: neither trait (H0 largest)  NA4 ambiguous  total
tissue                                                                                                                                                                             
Artery-Aorta                                             1                                                       0                                          5             30     36
Pancreas                                                 0                                                       0                                          5             29     34
Whole-Blood                                              1                                                       3                                          3             50     57
total                                                    2                                                       3                                         13            109    127

CROSS-TABLE pairs: lookup call at the narrowest scope (rows) x colocalization call (columns)
call_1e5_rel                   DISTINCT  NOT ASSESSABLE  SHARED  total
lookup_call_r1                                                        
editing-specific                      4              55       0     59
linked (eQTL or sQTL of host)        39              72      38    149
total                                43             127      38    208

CROSS-TABLE pairs: lookup call split by eQTL / sQTL-only (rows) x colocalization call
call_1e5_rel            DISTINCT  NOT ASSESSABLE  SHARED  total
lookup_call_r1_3way                                            
editing-specific               4              55       0     59
lead is host eQTL             35              54      38    127
lead is host sQTL only         4              18       0     22
total                         43             127      38    208

pairs: outcome support (any test Strong/Moderate at tier_1e5) x colocalization call
call_1e5_rel     DISTINCT  NOT ASSESSABLE  SHARED  total
support                                                 
other                  35             108      29    172
strong/moderate         8              19       9     36
total                  43             127      38    208

CROSS-TABLE pairs, support = strong/moderate
call_1e5_rel                   DISTINCT  NOT ASSESSABLE  SHARED  total
lookup_call_r1                                                        
editing-specific                      2              12       0     14
linked (eQTL or sQTL of host)         6               7       9     22
total                                 8              19       9     36

CROSS-TABLE pairs (3-way lookup), support = strong/moderate
call_1e5_rel            DISTINCT  NOT ASSESSABLE  SHARED  total
lookup_call_r1_3way                                            
editing-specific               2              12       0     14
lead is host eQTL              5               6       9     20
lead is host sQTL only         1               1       0      2
total                          8              19       9     36

CROSS-TABLE pairs, support = other
call_1e5_rel                   DISTINCT  NOT ASSESSABLE  SHARED  total
lookup_call_r1                                                        
editing-specific                      2              43       0     45
linked (eQTL or sQTL of host)        33              65      29    127
total                                35             108      29    172

CROSS-TABLE pairs (3-way lookup), support = other
call_1e5_rel            DISTINCT  NOT ASSESSABLE  SHARED  total
lookup_call_r1_3way                                            
editing-specific               2              43       0     45
lead is host eQTL             30              48      29    107
lead is host sQTL only         3              17       0     20
total                         35             108      29    172

== TEST LEVEL (234 tests; a test takes the call of its site x tissue pair) ==

CROSS-TABLE tests: lookup call x colocalization call
call_1e5_rel                   DISTINCT  NOT ASSESSABLE  SHARED  total
lookup_call_r1                                                        
editing-specific                      4              70       0     74
linked (eQTL or sQTL of host)        39              80      41    160
total                                43             150      41    234

tests: registry tier_1e5 Strong/Moderate vs other x colocalization call
call_1e5_rel     DISTINCT  NOT ASSESSABLE  SHARED  total
support                                                 
other                  35             130      32    197
strong/moderate         8              20       9     37
total                  43             150      41    234

CROSS-TABLE tests, support = strong/moderate
call_1e5_rel                   DISTINCT  NOT ASSESSABLE  SHARED  total
lookup_call_r1                                                        
editing-specific                      2              13       0     15
linked (eQTL or sQTL of host)         6               7       9     22
total                                 8              20       9     37

CROSS-TABLE tests, support = other
call_1e5_rel                   DISTINCT  NOT ASSESSABLE  SHARED  total
lookup_call_r1                                                        
editing-specific                      2              57       0     59
linked (eQTL or sQTL of host)        33              73      32    138
total                                35             130      32    197

tests: registry tier_1e5 x colocalization call
call_1e5_rel  DISTINCT  NOT ASSESSABLE  SHARED  total
tier_1e5                                             
Ambiguous            2              54       6     62
Distinct            31              46      14     91
LowPower             1               9       2     12
Moderate             7              12       6     25
Strong               1               8       3     12
Suggestive           1              21      10     32
total               43             150      41    234

== SECONDARY ==
call_1e6_rel: n=208 {'NOT ASSESSABLE': 144, 'DISTINCT': 51, 'SHARED': 13} | not run: 0
call_1e5_cal: n=203 {'NOT ASSESSABLE': 105, 'DISTINCT': 55, 'SHARED': 43} | not run: 5
call_1e6_cal: n=203 {'NOT ASSESSABLE': 117, 'DISTINCT': 70, 'SHARED': 16} | not run: 5

released (rows) x calibrated (columns) call, p12 = 1e-5, pairs with a calibration factor
call_1e5_cal    DISTINCT  NOT ASSESSABLE  SHARED  total
call_1e5_rel                                           
DISTINCT              42               1       0     43
NOT ASSESSABLE        12             102       8    122
SHARED                 1               2      35     38
total                 55             105      43    203

p12 1e-5 (rows) x 1e-6 (columns), released scale
call_1e6_rel    DISTINCT  NOT ASSESSABLE  SHARED  total
call_1e5_rel                                           
DISTINCT              43               0       0     43
NOT ASSESSABLE         8             119       0    127
SHARED                 0              25      13     38
total                 51             144      13    208

CROSS-TABLE pairs: lookup x colocalization call, CALIBRATED scale, p12 = 1e-5
call_1e5_cal                   DISTINCT  NOT ASSESSABLE  SHARED  total
lookup_call_r1                                                        
editing-specific                      6              48       0     54
linked (eQTL or sQTL of host)        49              57      43    149
total                                55             105      43    203

CROSS-TABLE pairs: lookup x colocalization call, released scale, p12 = 1e-6
call_1e6_rel                   DISTINCT  NOT ASSESSABLE  SHARED  total
lookup_call_r1                                                        
editing-specific                      4              55       0     59
linked (eQTL or sQTL of host)        47              89      13    149
total                                51             144      13    208

== CHECKS AGAINST THE GTEx v8 SIGNIFICANT eQTL FILE ==

host gene has >= 1 significant GTEx v8 eQTL pair in the tissue (rows) x coloc posterior that the eQTL trait has a signal
eqtl_signal_coloc             < 0.8  P(eQTL signal) >= 0.8  total
host_is_GTEx_eGene_in_tissue                                     
False                            28                      0     28
True                             49                    129    178
total                            77                    129    206
edQTL signal posterior (H1+H3+H4) >= 0.8: 158 of 206 run pairs; edQTL official lead present in the shared variant set: 93 pairs have official lead == lowest-P shared edQTL variant
SHARED pairs: 38 | lead is a significant GTEx host eQTL at 38 | host is a GTEx eGene at 38 | top-H4 variant is a significant GTEx host eQTL at 38
DISTINCT pairs: 43 | lead is a significant GTEx host eQTL at 35 | host is a GTEx eGene at 43

== JOIN AUDIT ==
edQTL rows: 1014320 | after filters: 1013704 | not rsID: 616 | unmapped in lookup: 5014 | ambiguous (rsID, position) in lookup: 1316 | mapped: 1007374 (99.38% of filtered)
shared / smaller input within the overlapping span, per pair: min 0.986 median 0.996 max 0.998 | nSNP: min 1706 median 4737 max 17201
rsID agreement on shared variants: 979319 of 979319 | median |MAF edQTL - MAF eQTL| per pair, max over pairs: 0.0003
calibration factor available: 203 of 208 pairs; c min/median/max 0.43 0.866 1.449

```

Post hoc description of the not-assessable pairs (not part of the pre-specified call): largest posterior among
H0-H4, by lookup call.

```
largest_posterior       H0  H1  H2  H3  H4  total
lookup_call_r1_3way                              
editing-specific        13  26   2  11   3     55
lead is host eQTL        0  12   7   9  24     52
lead is host sQTL only   2  14   0   2   0     18
total                   15  52   9  22  27    125
```

Of the 125 not-assessable pairs that were run, 23 have H3 + H4 >= 0.8 (both traits have a signal and the data do not
decide between one variant and two); the rest lack a clear signal in at least one trait. Over the 206 run pairs,
the posterior that the edQTL has a signal in the shared variants (H1+H3+H4) is at least 0.8 at 158, and that the eQTL
has one (H2+H3+H4) at 129. Among the 59 lookup editing-specific pairs, H1 (edQTL signal, no eQTL signal) is at
least 0.5 at 20 and the highest H4 is 0.606.

## 6. Limits

1. Three tissues only: 234 of 825 tests (28%) and 37 of 205 strong/moderate tests. The two largest
   tissues (Adipose-Subcutaneous, Artery-Tibial) and Liver are not covered. The three tissues differ: DISTINCT is
   mostly Whole-Blood (largest n), SHARED mostly Whole-Blood and Pancreas, and Artery-Aorta is almost all not assessable.
2. Coverage of the all-association edQTL files: only sites present in the public all-association files can be tested
   (the project reports 24-42% of tested sites per tissue); every registry test is such a site by construction, so
   this limits the registry, not the pilot within it. The significant edQTL lead (the variant the lookup uses) is the
   lowest-P variant of the shared set at 93 of 206 run pairs; the all-association statistics come
   from a different model than the significant calls.
3. Scale: the primary call uses the released all-association statistics; the calibrated scale (SE x c) is a
   sensitivity analysis with one factor per site and tissue, unavailable at 5 pairs. The eQTL statistics were
   not rescaled; Catalogue z values are smaller than GTEx's at GTEx-significant pairs (ratio 0.65-0.74, partly
   selection), which lowers power to detect the eQTL signal and pushes pairs toward NOT ASSESSABLE or H1.
4. eQTL identity: eQTL Catalogue reprocessing of GTEx v8, not GTEx's own statistics. The lookup call uses GTEx's own
   significant pairs, so the two calls rest on different eQTL computations. Two host genes are absent from the
   Catalogue files and one aorta gene disagrees with GTEx.
5. Same samples: editing and expression were measured in the same donors and RNA-seq libraries. coloc.abf assumes
   independent samples; a shared signal between correlated phenotypes is expected to be found readily and is not
   independent corroboration, and it does not order editing and expression.
6. coloc.abf assumes one causal variant per trait. A host gene with several eQTL signals, one of them shared with
   editing, can read as DISTINCT; 35 of the 43 DISTINCT pairs have a lead that is itself a significant host eQTL.
7. Expression arm only. A lookup "linked" call can rest on splicing alone (22 pairs); none of those is SHARED with
   expression, and the pilot says nothing about sharing with splicing.
8. NOT ASSESSABLE is not evidence of distinct signals and is not evidence of sharing. A lookup editing-specific pair
   that is not assessable is not confirmed as editing-specific by colocalization.
9. Pairs are not independent: sites in one host gene share the eQTL trait (208 pairs, 84 host gene x tissue pairs).
   Counts are descriptive; no test was done.
10. Thresholds (0.8) and the three-state rule were fixed in advance; the post hoc description in section 5 was not.

## 7. Files

- `PRESPEC.txt`: rules, written before running.
- `01_extract.py` (units; edQTL and eQTL extraction, per tissue, resumable), `02_harmonise.py` (exact GRCh38 join,
  join audit, dataset identity), `03_coloc.R` (coloc.abf, resumable, engine sanity), `04_report.py` (calls, tables,
  `pairs.tsv`), `05_verify_and_write.py` (numpy check, this file, `result_rows.tsv`).
- `pairs.tsv`: one row per site x tissue pair (208 rows): posteriors H0-H4 at both priors on both scales, calls and
  reasons, lookup calls, join audit. `result_rows.tsv`. Both TSVs start with one `#` author line (read with comment='#'). `work/`: extracts, harmonised inputs, logs, `tables.txt`,
  `tests_with_calls.tsv`, `sanity_trap1.tsv`, `dataset_identity.tsv`, `join_audit_<T>.tsv`.
- Re-run: `python -X utf8 -I 01_extract.py units`; `python -X utf8 -I 01_extract.py <Tissue>` for each tissue (about
  35 min each); `python -X utf8 -I 02_harmonise.py`; `Rscript 03_coloc.R`; `python -X utf8 -I 04_report.py`;
  `python -X utf8 -I 05_verify_and_write.py`. Finished stages are skipped.
