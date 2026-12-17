# The edQTL pipeline as published: what the code does

Author: Bertrand Chin-Ming Tan. 29 November 2026 (night). Author's order, step 1: reading only. No analysis was run and nothing was rerun. Step 2 (a plan to rerun Addition 5 and the primary simulation) waits for the author's order.

**Sources read.** Copies, commit identifiers, dates and checksums are in `pipeline_code/PROVENANCE.md`.

- `GTEx_edQTL` = https://github.com/vargasliqin/GTEx_edQTL, commit 3f6f649 (2023-01-18; scripts added 2022-05-04). Named in the code availability statement of Li et al. 2022.
- `mpileup` = https://github.com/vargasliqin/mpileup, commit bd2fa38 (2019-01-10). The quantification image.
- `PejLab` = https://github.com/PejLab/RNA_Editing_QTL_Mapping, commit 77f1331 (2026-10-12). A reimplementation; its README describes the original normalization.
- The paper's Methods: the PubMed Central text already on disk (`results/phase4/t9_measurement/lit/pmc_efetch.xml`).
- The released files: `data/edqtl/` (official call sets, covariates archive, editing-level matrices, README).

Line numbers refer to the files under `pipeline_code/vargasliqin_GTEx_edQTL/GTEx_edQTL-main/` unless another repository is named.

## The short answer

The published code does not do what the paper's Methods say, and neither matches the released files in every respect.

- **No logit and no clipping.** A measured sample's value is (edited reads + 0.5) / (coverage + 0.5). A sample with no edited read therefore gets a value that falls as its coverage rises.
- **A sample below 20 reads gets the site mean**, not the median.
- **Normalization is a z-score of each site across samples, followed by a rank-based normal transform of each sample across sites.** No step ranks a site's values across samples.
- **Host-gene expression is not regressed out in the workflow of the README.** A separate script does it, after normalization and without normalizing again; as written, its loop adjusts only the first site it matches.
- **Window, covariates and one filter differ** between code, paper and released files (point 6).

For our work this matters in one way above all: the simulation grid and Addition 5 varied three "undocumented" steps (the value for a zero, the value for a sample below 20 reads, the normalization). The code documents all three, and none of the combinations we ran is the published one. The nearest cell of the grid is the depth-dependent replacement with the site mean and the z-score, but without the logit and with a further per-sample step that the grid does not contain.

## 1. What a sample below the coverage threshold gets, and when

| Step | What happens | Script and line |
|---|---|---|
| Matrix | A sample's count pair (edited / coverage) is kept only if coverage is 20 or more; otherwise the cell is written as `0/0` | `sharedsamples_sites_matrix_FastQTL_v8.pl` 10, 24 to 25, 50 to 54 |
| Preparation | A cell with a denominator under 1 becomes "NA" | `prepare_phenotype_table_for_QTLtools.V8.py` 69 to 73 |
| Preparation | A site with more than 40% of samples "NA" is dropped | same, 81 to 83 |
| Preparation | Each "NA" is set to the **mean** of the site's measured values (the values after the pseudocount of point 2) | same, 85 to 90 |

The fill happens before any scaling or normalization. After the z-score of point 3 a filled sample sits at exactly zero, the centre of the site.

## 2. A level of exactly 0 or 1

- Every measured sample: value = (edited + 0.5) / (coverage + 0.5) (`prepare_phenotype_table_for_QTLtools.V8.py` 75 to 76, comment "add a 0.5 pseudocount").
- A level of 0 becomes 0.5 / (coverage + 0.5): 0.024 at 20 reads, 0.0098 at 50, 0.0050 at 100. It is a decreasing function of coverage.
- A level of 1 stays exactly 1.
- No clipping, no offset of the form (level + 0.01) / 1.02, and no logit anywhere in the repository.
- The step works on read counts, not on the level.

## 3. Transformations and normalizations, in order

| # | Step | Across what | Script and line |
|---|---|---|---|
| 1 | Reads at each known site: uniquely mapped (mapping quality 255), base quality 20 or more; coverage = reference reads + reads with the edited base; level printed to three decimals | per sample | `mpileup`: `Query_Editing_Level.GRCh37.20161110.pl` 16 to 17, 29, 56 to 68 |
| 2 | Keep a sample at a site if coverage is 20 or more; keep a site with 60 or more such samples | per site | `sharedsamples_sites_matrix_FastQTL_v8.pl` 9 to 10, 24, 44 |
| 3 | Drop chromosomes X and Y | sites | `prepare_phenotype_table_for_QTLtools.V8.py` 60 |
| 4 | Pseudocount (point 2) | per cell | same, 76 |
| 5 | Drop a site with more than 40% missing; fill the rest with the site mean | across samples within a site | same, 82 to 90 |
| 6 | Drop a site whose standard deviation is under 0.005 | across samples within a site | same, 93 |
| 7 | z-score (`preprocessing.scale`) | **across samples within a site** | same, 103 |
| 8 | Rank-based normal transform (`qqnorm`, offset 0.5) | **across sites within a sample** (the columns of the site-by-sample matrix) | same, 16 to 19, 113 to 116 |
| 9 | Written as the phenotype file; "nan" replaced by "NA" | | `README.md` 19 to 22 |

- The README calls step 8 "quantile normalization of editing level across samples" (`README.md` 16). The code ranks across sites within each sample. The PejLab README describes the original the same way as the code: "z-score of each site, then quantile normalization of each sample to a normal distribution, as in LeafCutter and Li et al. (2022)" (`PejLab`: `README.md` 72).
- The script is the LeafCutter phenotype preparation with the pseudocount changed (its messages still say "introns", line 108).
- A site's values across samples are not made normal by any step, and ties among zero samples are broken by coverage (step 4), not by expression.

## 4. Host-gene expression

- **The README's workflow has no such step.** It goes from the normalized phenotype file to hidden factors, covariates and the mapper (`README.md` 15 to 68).
- A separate script exists: `Regress_out_exp.R`. It is not called by any other file in the repository.
  - Input: the already normalized phenotype file with a gene name added per site (`Regress_out_exp.R` 8 to 9; gene name from `add_gene_group_to_bed.R` 15, the ANNOVAR refGene annotation).
  - Per site: `lm(value ~ expression)` and the residuals replace the value (36 to 39). The residuals are **not normalized again**; they are written out as they are (45 to 47).
  - Scale of expression: the script reads an object `ExpressionLevel.V8.RDS` that is not in the repository (13). The scale cannot be read from the code. The paper says TPM.
  - A site whose gene name matches no expressed gene is left unchanged (33, 40 to 42).
  - **More than one host gene:** there is no handling. The site carries one annotation string; one `lm` with one predictor column is fitted (36). If the name matches several rows, only the first is used as the predictor. The paper's "both sense and antisense genes ... as two independent covariates" is not in this code.
  - **As written, the loop adjusts one site only.** Line 34 overwrites the expression table with the transposed row of the first matched gene; from the next site on, the table has no gene-name column, nothing matches, and every later site is copied unchanged. Confirmed on a toy example with made-up numbers (`pipeline_code/checks/toy_regress_loop.R`: of three matchable sites, the first is adjusted and the other two are unchanged). Whether the script was run in this form for the release cannot be known from the repository.
- The PejLab reimplementation regresses out log2(TPM + 1) of every host gene of the site and then normalizes again (`PejLab`: `scripts/regress_expression.py` 52, 78 to 82). That is the reimplementer's reading, written in 2025 and 2026, not the original code.

## 5. Covariates, window, mapper

| Item | Code (README unless stated) | Line |
|---|---|---|
| Hidden factors | 60 PEER factors from the normalized phenotype file | `README.md` 25 to 30; `run_PEER.R` |
| Also produced | 15 principal components of the normalized matrix (`-p 15`), written to a file no later step uses | `README.md` 19; `prepare_phenotype_table_for_QTLtools.V8.py` 145 to 156 |
| Genotype | every row of a file named for 20 genotype principal components | `README.md` 40; `combine_covariates.py` 18 to 20 |
| Other | sex and age | `README.md` 33, 39; `combine_covariates.py` 23 to 25 |
| How covariates enter | passed to the mapper (`--cov`), not regressed out beforehand | `run_FastQTL_threaded.py` 26 to 27 |
| Window | 100 kb each side (`--window 1e5`); the script's default is 1 Mb | `README.md` 53, 67; `run_FastQTL_threaded.py` 69 |
| Variants | minor allele frequency 0.05 or more; at least 4 samples carrying the minor allele | `README.md` 50 to 51, 63 to 64 |
| Mapper | FastQTL; nominal pass, and adaptive permutation 1,000 to 10,000 | `README.md` 45 to 67; `run_FastQTL_threaded.py` 22 to 47 |
| Missing phenotype values | none reach the mapper: step 5 fills every missing cell. The mapper's own rule for a missing value is not in this repository (the FastQTL binary is external) | `prepare_phenotype_table_for_QTLtools.V8.py` 88 to 90 |

## 6. Where code, paper and released files disagree

| Item | Code | Paper's Methods | Released files | The released statistics appear to follow |
|---|---|---|---|---|
| Transformation | pseudocount; z-score per site; normal transform per sample; no logit | "logit-transformed ... then normalized to N(0,1) distribution across individuals within each tissue" | 3,491 of 147,466 significant site-tissue records with a matrix row have **every** measured sample at zero. Under a logit of the level they have no variation and could not be tested; under the pseudocount they vary with coverage | **the code** |
| Sample below 20 reads | site mean; all samples kept | not stated | the model holds every sample of the matrix (pancreas: 305 samples in the matrix and 305 implied by the allele counts at most sites) | code (filled, not dropped) |
| Sites with many missing samples | dropped above 40% missing | 60 or more samples | 53,072 of 147,466 significant records have more than 40% of samples below 20 reads (largest 90.8%) | **the paper** (the 40% line of the code was not applied) |
| Window | 100 kb | 100 kb | lead variants up to 999,963 bp from the site | **neither** (1 Mb, the script's default) |
| Hidden covariates | 60 PEER factors | five or fewer editing principal components, "regressed out" | 15 covariates named `InferredCov` (the name `run_PEER.R` gives, line 60) | **neither** (15 PEER factors) |
| Genotype covariates | all rows of a 20-component file | top three | PC1 to PC3 | the paper |
| Sex, age | yes | yes | yes | all agree |
| Sex chromosomes | dropped | not stated | no site on X or Y (pancreas) | code |
| Host-gene expression | separate script, not in the workflow; adjusts one site as written; one gene | "strict removal": TPM of the host gene as a further covariate regressed out; two covariates for cis-NAT sites | not visible in the files | **cannot be told** from the files |
| Quantification | 5-column output, script named for GRCh37 | "20 or more non-duplicated reads"; reads at cis-NAT sites apportioned between strands by expression | the matrix script expects 6-column input (`sharedsamples_sites_matrix_FastQTL_v8.pl` 20) | the v8 quantification script and the cis-NAT method are not in either repository |

Also on record from this project (phase 2, P2.1): the public all-associations files carry statistics that are not those of the official call set (same direction and allele frequency, different slope and standard-error scale). The release therefore holds results of more than one run.

**Reading.** The released call sets come from a run that used the code's phenotype construction (pseudocount, mean fill, no logit, autosomes) with settings that are in neither the README nor the paper (1 Mb, 15 PEER factors, no 40% filter).

## 7. What remains undetermined after reading the code

1. Whether `Regress_out_exp.R` was run for the released call sets, in what form (the loop as written, or a corrected one), and on which expression scale.
2. Whether hidden factors were regressed out before mapping (paper) or passed as covariates (code), and why the release has 15.
3. Which filter on missing samples the release used, since the code's 40% line was not applied.
4. The mapper's handling of a missing phenotype value. It does not arise if the fill of step 5 ran.
5. The v8 quantification script: duplicate removal and the strand apportioning at cis-NAT sites are described in the paper and absent from the repositories.
6. Whether the per-sample normal transform (step 8) was computed over all tested sites of the tissue or per chromosome. The code does it over all autosomal sites together (113 to 116).
7. Whether the significant-pair files and the all-associations files share a phenotype.

## Could the steps be applied to the released matrices and TPM without protected data?

**Not exactly; approximately, yes for part of the data.**

- Steps 4 to 8 need the **edited and total read counts** per sample. The released matrices give the level to three decimals and "NA" below 20 reads; counts are not released.
- The value of a zero sample is 0.5 / (coverage + 0.5), so it needs coverage alone. Coverage at the site is available from the recount3 files already fetched for Addition 4: four tissues, all reads, an upper bound on the pipeline's coverage. With it the zero samples can be given their value approximately; a non-zero sample's count can be taken as level times coverage.
- Step 8 ranks across **all sites of the tissue** within each sample. The matrices hold all sites, but coverage would be needed at every site of the tissue, not only at entering pairs (Addition 4 fetched entering pairs only). Without step 8 the rerun stops at the per-site z-score; the effect of leaving step 8 out is not known.
- Host-gene TPM and the 20 released covariates are public. Genotypes are protected and are not needed for a rerun of Addition 5 (which uses the released slopes).
- The simulation has its own counts, so the published steps can be applied there in full, including step 8 if several sites are simulated per sample.

So a rerun "with the pipeline as published" can be exact in the simulation and approximate in the data: four tissues, coverage as an upper bound, and step 8 either left out or done after a further coverage fetch. Each of these would have to be fixed in the step 2 plan.

## Heart-failure summary statistics (asked separately; no analysis)

- **Source:** GWAS Catalog GCST90728695, Henry et al. 2025 (*Nat Genet*, PMID 40038546; HERMES, second release). Catalog record on disk: 139,533 European-ancestry cases and 1,568,809 controls (1,708,342). File: `HF_GCST90728695.tsv.gz`, 9,871,737 rows.
- **Sample size is per variant.** The file carries `n_case` and `N_total` on every row. Largest values in the file: 132,176 cases and 1,685,710 in total. At the *MYOZ1* lead variant rs2177843: 125,581 cases of 1,657,100.
- **What the screen's scripts assume:** N = 241,501 and case share 0.108 (`scripts/11_coloc_stageB.R` 14, `scripts/35_coloc_full_posteriors.R` 15, and six other scripts). These are the `n_case` (26,184) and `N_total` (241,501) of the **first rows of the file**, which are sparse variants present in few cohorts. They are not the study's size.
- **The standard errors** are those of the full study, so they are smaller than N = 241,501 would give. Expected ratio from the two effective sizes at the *MYOZ1* lead: about 0.45; the second analyst measured 0.53. That is the whole explanation.
- **Effect on results:** none on any posterior. For a case-control outcome given effect and standard error, the method uses the variance and a fixed prior; N and case share do not enter (checked by the second analyst in Addition 7). The wrong N was already known to the project (the phase 4 specification bans printing 241,501).
- **For the text:** cite Henry et al. 2025 with the catalog's sample size; do not print 241,501 or 0.108.
