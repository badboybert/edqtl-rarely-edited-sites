# Code and derived tables: RNA-editing QTLs at rarely edited sites mirror host-gene expression QTLs, including at disease-colocalizing loci

Authors: Cheng-Yu Hsueh and Bertrand Chin-Ming Tan (Department of Biomedical Sciences, College of Medicine, Chang Gung University, Taoyuan City 33302, Taiwan).

Repository: https://github.com/badboybert/edqtl-rarely-edited-sites. The version used for the manuscript is release v1.0.0, archived at Zenodo.

## What this is

This repository holds the analysis code and the derived tables behind the manuscript named above. The analyses use only public, open-access data. The third-party input files themselves are not redistributed here; the section "Third-party inputs" lists where each one comes from and the exact relative path at which the scripts look for it.

The tree keeps the folder layout of the working project, because the scripts find their inputs from their own position (most take the project root as four folders above `results/phase4/t12/run/`, and the others take it from the variable `EDQTL_ROOT`). Do not move scripts or tables relative to each other.

```
registry/                      derived table of the colocalization screen (coloc_records.tsv, 883 site-tissue-outcome records)
scripts/                       code that produced the registry and the host-gene tables (earlier stages; see below)
results/stageB/                derived tables of the colocalization screen (posteriors, robustness to the prior)
results/phase2/, results/phase4/reframe/   derived tables read by the manuscript scripts
results/phase4/t11/            expression-adjustment check, colocalization of the edQTL with the host-gene eQTL (three tissues), and its repeat in Python
results/phase4/t12/            the analyses of the manuscript
    strand_step/               host-gene assignment for every significant editing site (site_host_v3_t12.tsv)
    run/                       extraction of the 49 tissues (run/ext/), first implementations, figure-data and supporting-table scripts
    addition1 ... addition8/   analyses; each has PLAN.md, the script(s), results, and verify/ (the repeat in R, or in Python for colocalization)
    free_computation/, locus_plots/, coverage_probe/, provenance_check/
    figs/                      figs/data/*.tsv (one table per panel), render_figures_v4_3.R, figs/v4_3/ (rendered figures as PDF and PNG; the script also writes 600 dpi TIFF)
    supporting/v4_3/           S1 to S5 Tables and S1 Dataset as .xlsx
docs/                          PATH_CHANGES.md, INPUTS_NOT_INCLUDED.tsv
```

## Requirements

Versions are those stated in the manuscript: Python 3.12.4 with NumPy 2.0.1, SciPy 1.14.0, pandas 2.3.3 and statsmodels 0.14.6; R 4.4.1 with coloc 5.2.3. The full list, including packages whose versions the manuscript does not state, is in `requirements.txt`.

Two environment variables are read by the scripts that held an absolute path in the original project:

- `EDQTL_ROOT`: the folder that contains `data/`, `registry/`, `results/` and `scripts/`. Default: the current directory. Run such scripts from the top of this tree, or set the variable.
- `EDQTL_EXTERNAL`: only for the scripts of the earlier colocalization stages (`scripts/`, `results/phase4/t11/A6_coloc_call_pilot/01_extract.py`, `results/phase4/t11/V6_rederive/`, `results/phase4/t12/provenance_check/gwas/10_local_profile.py`). It points to a folder that holds the locally stored GWAS summary statistics, the eQTL Catalogue files, a PLINK 1.9 executable and the 1000 Genomes European reference panel, under the subfolder names given in those scripts (`paper 6/analysis/data/outcomes`, `paper 6/analysis/data/eqtl`, `weight-loss.omics/data/eqtl`, `paper 6/analysis/tools/plink19`, `lhcmr_eas_refs/1000G_EUR_Phase3_plink`). Default: the current directory.

Every changed script is listed in `docs/PATH_CHANGES.md`.

## Third-party inputs

None of the following is included. Place each at the path shown (relative to the top of this tree). Names and dates of access are also in S1 Text of the manuscript.

| Path expected by the scripts | What it is and where it comes from |
|---|---|
| `data/edqtl/extracted/<Tissue>.edsite.txt.gz` and `<Tissue>.signif_variant_site_pairs.txt.gz` (49 tissues) | Members of `GTEx_Analysis_v8_edQTL.tar` from `https://storage.googleapis.com/adult-gtex/bulk-qtl/v8/editing-qtl/`, extracted without renaming. |
| `data/edqtl/phenotype_matrices.SUBSET-editing-levels-only.DO-NOT-USE-for-presence-absence.tar` | GTEx `GTEx_Analysis_v8_edQTL_phenotype_matrices.tar` from the same folder, saved under this name (the scripts use it). The project's copy has MD5 7278f284efa160aaf66d3b9d5f4a3c36 and 759,162,880 bytes. |
| `data/eqtl_sqtl/GTEx_Analysis_v8_eQTL.tar` (read as a tar) and, for some earlier scripts, its extraction in `data/eqtl_sqtl/GTEx_Analysis_v8_eQTL/` | GTEx v8 expression QTLs, open-access downloads of the GTEx Portal, `https://gtexportal.org/home/downloads/adult-gtex`. |
| `data/phase2_downloads/gtex_v8_lookup/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_838Indiv_Analysis_Freeze.lookup_table.txt.gz` | GTEx variant lookup table, `https://storage.googleapis.com/adult-gtex/references/v8/reference-tables/`. |
| `data/phase2_downloads/p23_kidney_gencode_v26/gencode.v26.annotation.gtf.gz` | GENCODE v26 annotation, `https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_26/gencode.v26.annotation.gtf.gz` (37,607,127 bytes, MD5 3cfe0c4c63a51a31034accf262cbb76b). |
| `data/gencode.v26.genes.gtf.gz` | The `gene` records of the GENCODE v26 annotation above, in the same order. Create it with `zcat gencode.v26.annotation.gtf.gz \| awk -F'\t' '$3=="gene"' \| gzip > data/gencode.v26.genes.gtf.gz`. The project's file has 58,219 records and its records are identical to those of this command (the scripts skip comment lines). |
| `data/phase2_downloads/ldetect_eur_blocks/fourier_ls-all.bed` | European-ancestry ldetect blocks, `https://bitbucket.org/nygcresearch/ldetect-data/raw/ac125e47bf7ff3e90be31f278a7b6a61daaba0dc/EUR/fourier_ls-all.bed`. |
| `results/phase4/t9_measurement/downloads/gene_tpm_2017-06-05_v8_adipose_subcutaneous.gct.gz` (57,940,492 bytes, MD5 9b8873ce0e9bfa2a27b0b60999b5acb9) and `..._pancreas.gct.gz` (27,917,435 bytes, MD5 a751c5b3b045a3d1a442805b4592640b) | GTEx v8 gene TPM by tissue, `https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/tpms-by-tissue/`. |
| `results/phase4/t11/A2_expression_adjustment/downloads/gene_tpm_2017-06-05_v8_<tissue>.gct.gz` for adipose_visceral_omentum (48,089,415 bytes, MD5 674d9ae6c45c1ccdec2fc70e3ad59a7c), artery_aorta (37,853,770; 2ffcce87d89a1317fc11d074134ba907), artery_tibial (55,555,731; 3d53df1fb67d438523cf37b5b2070ed5), heart_atrial_appendage (36,880,336; 679756f46e4f65ec17180d4938957e3e), heart_left_ventricle (35,216,007; d5b58661a615904560969fecc283be29), liver (19,475,291; 705e33993923437f33dd83e55858ba2b) and whole_blood (57,432,515; bcecd35f92407a34c9fddd1a0f560c98) | Same source. |
| `data/edqtl/M5.xlsx` | `41586_2022_5052_MOESM5_ESM.xlsx`, Supplementary Table 3 of Li et al., Nature 2022, doi:10.1038/s41586-022-05052-x, saved under this name. |
| `results/phase4/t9_measurement/lit/pmc_efetch.xml` | Full text of the same article (PMC9790998) in JATS XML, read only by `run/39_li_highlighted.py`. |
| Read depth | recount3 base-pair coverage, `https://recount-opendata.s3.amazonaws.com/recount3/release/human/data_sources/gtex/`; `addition4/10_fetch.py` fetches it. The extracts it produced are included (`addition4/depth/`), so this step need not be repeated. |
| Reference bases | Ensembl REST service, GRCh38; `scripts/86_t12_refbase.py` fetches them. The result is included (`strand_step/site_edited_strand_new.tsv`). |
| eQTL Catalogue and GWAS Catalog files | Datasets and accessions listed in "Data and code availability" of the manuscript. Needed only to rebuild the colocalization inputs (`results/stageB/outcome_<trait>.tsv`, `results/stageB/edqtl_cis_<tissue>.tsv`, `results/phase4/t11/A6_coloc_call_pilot/work/harm_<tissue>.tsv`, `results/phase4/t12/locus_plots/downloads/`), which are not included. |

Third-party code. The published mapping code of Li et al. (`https://github.com/vargasliqin/GTEx_edQTL`, commit 3f6f649c46dd8f38ab3f8c607e43c341dac6ae7d) was read, not executed, and is not redistributed. `https://github.com/vargasliqin/mpileup` (commit bd2fa38f371edbc3cf83681188899c440f147cbe) and `https://github.com/PejLab/RNA_Editing_QTL_Mapping` (commit 77f133150171af66af442646645aa60fc7f4530f) were fetched for reading only; no script here uses them. `results/phase4/t12/pipeline_code/PROVENANCE.md` records the fetches.

## Run order

All commands are run from the top of this tree with `python -X utf8 -I` (Python) or `Rscript` (R). The header of each script states its command line and, for the repeats in R, its arguments.

1. Host genes. `scripts/86_t12_refbase.py` (network; reference bases for sites not in the earlier table), `scripts/86_t12_strand_host.py` (host-gene assignment; needs `results/phase2/p48_rederive/site_host_v3_allsites.tsv`, included). Output: `results/phase4/t12/strand_step/site_host_v3_t12.tsv`. Check: `strand_step/verify_refbase/verify_refbase.R` (network).
2. Extraction. `run/10_extract.py` writes `run/ext/` (one table per tissue and `lead_blocks.tsv`).
3. First implementations: `run/20_addition1.py` (addition1), `run/30_addition2.py` (addition2), `run/39_li_highlighted.py` then `run/40_addition3.py` (addition3), `run/50_free.py` (free_computation), `run/60_examples.py` (examples.json), `addition4/10_fetch.py` then `addition4/20_analysis.py`, `addition5/10_processed.py` then `addition5/20_analysis.py`, `addition6/10_counts.py`, `addition7/10_coloc.R`, `addition8/10_8a.py`, `20_8b.py`, `30_8c.py`. `run/95_addition4.py`, `run/97_additions567.py` and `run/98_addition8.py` compare and write the summary files of the additions; they also write a results-table file that is not part of this tree.
4. Repeats: the scripts in each `addition*/verify/` and in `free_computation/verify/` (R), `addition7/verify/` (Python). `results/phase4/t11/V6_rederive/` repeats the colocalization of the edQTL with the host-gene eQTL.
5. Figures: `run/100_figdata.py` and `run/101_figdata_v4.py` write `figs/data/*.tsv`; `Rscript results/phase4/t12/figs/render_figures_v4_3.R` writes `figs/v4_3/`.
6. Supporting tables: `run/113_supporting_v4_3.py` writes `supporting/v4_3/`.

Several scripts checkpoint per tissue or per seed (`ckpt*/` folders, `run/ext/*.done.json`); a script that finds a checkpoint skips that unit.

## Figure panels

Every panel is drawn by `results/phase4/t12/figs/render_figures_v4_3.R` from the table named in the second column (all in `figs/data/`). The table is written by the script in the third column from the file in the fourth.

| Panel | Table in figs/data | Written by | Computed from |
|---|---|---|---|
| Fig 1A, 1B | fig1a, fig1b | run/100_figdata.py | addition1/results.json (run/20_addition1.py) |
| Fig 1C | fig1c_s1table | run/100_figdata.py | run/ext/ (run/10_extract.py), checked against addition1/per_tissue.tsv |
| Fig 2A | fig2a | run/100_figdata.py | addition2/results.json (run/30_addition2.py) |
| Fig 2B | v4_fig2b | run/101_figdata_v4.py | addition8/results_8a.json (addition8/10_8a.py) |
| Fig 2C, left | fig2d_rho | run/100_figdata.py | addition4/per_pair.tsv (addition4/20_analysis.py) |
| Fig 2C, middle | fig2d_hist | run/100_figdata.py | addition4/depth/ and the GTEx editing-level matrices |
| Fig 2C, right | v4_fig2c_level_depth | run/101_figdata_v4.py | addition4/per_pair.tsv |
| Fig 2D | v4_fig2d | run/101_figdata_v4.py | addition8/8b_per_pair.tsv (addition8/20_8b.py) |
| Fig 2E | v4_fig2e | run/101_figdata_v4.py | addition8/8c_pooled.tsv (addition8/30_8c.py) |
| Fig 3A | fig2b, fig2b_extra.json | run/100_figdata.py | addition1/results.json (controls); the expected share for other genes is read from draft/facts_t12_v2.json |
| Fig 3B | v4_fig3b | run/101_figdata_v4.py | addition6/d_lookup_by_coloc_by_class.tsv (addition6/10_counts.py, from results/phase4/t11/A6_coloc_call_pilot/pairs.tsv) |
| Fig 3C | fig2f | run/100_figdata.py | free_computation/per_pair.tsv (run/50_free.py) |
| Fig 3D | fig2g | run/100_figdata.py | locus_plots/ (locus_plots/01_fetch_and_harmonise.py), results/phase4/t11/A6_coloc_call_pilot/work/harm_SANITY_TRAP1_adipose_250kb.tsv |
| Fig 4A | v4_fig4a | run/101_figdata_v4.py | addition6/c_by_trait_group.tsv |
| Fig 4B | v4_fig4b | run/101_figdata_v4.py | addition6/results.json |
| Fig 4C | v4_fig4c | run/101_figdata_v4.py | GTEx editing-level matrices, gene TPM, addition8 formula |
| S1 Fig | s1fig | run/100_figdata.py | addition1/results.json and run/ext/ |
| S2 Fig A, B, C | s2fig_a, s2fig_b, s2fig_c | run/100_figdata.py | addition2/results.json, addition1/results.json |
| S3 Fig A | s3fig_a | run/100_figdata.py | results/phase4/reframe/unit_ladder.tsv (scripts/60_reframe_02_unit_ladder.py) |
| S3 Fig B | s3fig_b | run/100_figdata.py | results/phase4/t11/A6_coloc_call_pilot/pairs.tsv |
| S3 Fig C | s3fig_c | run/100_figdata.py | strand_step/site_host_v3_t12.tsv |

## Supporting tables

All six are written by `results/phase4/t12/run/113_supporting_v4_3.py` into `results/phase4/t12/supporting/v4_3/`.

| File | Main inputs |
|---|---|
| S1_Table.xlsx | figs/data/fig1c_s1table.tsv (per-tissue counts; run/10_extract.py) |
| S2_Table.xlsx | addition2/results.json (model) |
| S3_Table.xlsx | addition2/verify/sim_cells_all_variants.tsv, addition8/8c_pooled.tsv, addition8/8c_by_seed.tsv, addition8/verify/c_pooled.tsv, c_per_seed.tsv, c_filters_pooled.tsv, c_filters_per_seed.tsv (the simulation of the steps as described and the simulation with the published steps, each from its first and repeat implementation) |
| S4_Table.xlsx | registry/coloc_records.tsv, run/ext/ (site class and direction of the host-gene eQTL), addition6/b_by_host_gene.tsv (colocalizations with six outcomes) |
| S5_Table.xlsx | addition3/units.tsv (run/40_addition3.py), addition6/c_by_trait_group.tsv and c_by_trait.tsv (addition6/10_counts.py) |
| S1_Dataset.xlsx | run/ext/ (list of edQTLs flagged) and figs/data/*.tsv (values behind each figure) |

## Main Results sections

| Results section | Scripts | Main output files |
|---|---|---|
| Editing QTLs at rarely edited sites ran inverse to host-gene expression in 49 human tissues | strand_step (scripts/86_t12_*), run/10_extract.py, run/20_addition1.py, addition1/verify/ | strand_step/site_host_v3_t12.tsv, run/ext/, addition1/results.json, addition1/per_tissue.tsv |
| The published editing value depends on read depth, which rises with host-gene expression | run/30_addition2.py, addition4/, addition5/, addition8/ and their verify/ folders | addition2/results.json, addition4/per_pair.tsv, addition4/depth/, addition5/results.json, addition8/results_8a.json, results_8b.json, results_8c.json |
| The inverse relation followed the site, not the host gene or the locus | run/20_addition1.py, run/30_addition2.py, run/50_free.py, locus_plots/, results/phase4/t11/A6_coloc_call_pilot/ and V6_rederive/, addition6/10_counts.py | addition1/results.json, free_computation/per_pair.tsv, locus_plots/harm_MYOZ1_atrial.tsv, results/phase4/t11/A6_coloc_call_pilot/pairs.tsv, addition6/d_lookup_by_coloc_by_class.tsv |
| About half of the assessable published colocalizations, and 15 of 35 host genes in our outcome screen, were at rarely edited sites with inverse effects | run/39_li_highlighted.py, run/40_addition3.py, addition6/10_counts.py, addition7/10_coloc.R, run/60_examples.py; registry/coloc_records.tsv and the scripts that built it | addition3/results.json, addition3/units.tsv, addition6/results.json, addition6/c_by_trait_group.tsv, addition7/myoz1_eqtl_coloc.tsv, examples.json, registry/coloc_records.tsv |

## Earlier stages: the colocalization screen and the host-gene table

`registry/coloc_records.tsv` is the table of the colocalization screen for six outcomes (883 records of a site, a tissue and an outcome). It is written by `scripts/36_build_registry.py`, which reads the coloc posteriors (`results/stageB/coloc_full_posteriors.tsv`, from `scripts/35_coloc_full_posteriors.R`), the host-gene table (`results/phase2/p45_host_v3/site_host_v3.tsv`) and the outputs of the other numbered scripts. The scripts numbered 01 to 40, 42, 45 to 47 and the few named files from 48, 49, 59 and 60 in `scripts/` are the ones found, by reading the code, to produce the inputs of `36_build_registry.py`, of the host-gene table and of `results/phase4/reframe/unit_ladder.tsv`. Their small derived outputs that the manuscript scripts read are included (`results/stageB/*.tsv`, `results/phase2/...`, `results/mr_screen_hits_annotated.tsv`). Their large intermediate files are not, and the scripts have not been run from this tree. In particular the table of single-variant ratio estimates for the whole screen (`results/mr_screen_all.tsv`, 17.6 MB, written by `scripts/07_mr_screen.py`) and the per-tissue and per-outcome extracts of third-party files in `results/stageB/` are left out. `docs/INPUTS_NOT_INCLUDED.tsv` lists, by script, the file names found in the code that are not in the tree.

## Checks on fetched data

The reference base was fetched a second time for 300 randomly chosen sites and agreed at all of them. Twenty randomly chosen read depths were read again from recount3 with a separate reader, and all agreed.

## Licence

The code is released under the MIT licence (`LICENSE`). The derived tables (`.tsv`, `.json`, `.xlsx` and figure files) are released under CC BY 4.0, subject to the terms of the sources from which they were derived (GTEx, recount3, the eQTL Catalogue, the GWAS Catalog, GENCODE and Li et al.). Some tables carry values taken from those sources, for example the published colocalization rows summarised in S5 Table.

## What is not here

- The third-party files listed above.
- Intermediate extracts of third-party summary statistics that exceed the size limit of this repository or reproduce a third-party table: `results/stageB/edqtl_cis_*.tsv` and `outcome_*.tsv`, `results/phase4/t11/A6_coloc_call_pilot/work/` extracts other than the one for the *TRAP1* sensitivity region, `results/phase4/t11/V6_rederive/ext/`, `results/phase4/t12/addition3/verify/sheet_*.tsv` and `agg.RData` (copies of sheets of Supplementary Table 3 of Li et al.).
- Scripts that draft or package the manuscript, and the manuscript files themselves.
- Superseded versions of the figure, supporting-table and fact scripts. Headers of some kept scripts name them.

`MANIFEST.tsv` lists the path, size and SHA-256 of every other file in this tree.
