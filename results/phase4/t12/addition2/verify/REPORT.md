# Addition 2 — independent re-derivation (second analyst, R)

Date 2026-11-28. Everything derived from the raw files listed in the brief plus the shared strand-step host table.
Not read: `t12/run/`, `t12/probe/`, `addition2/results.json`, `addition2/run.log`, `t11/A2_expression_adjustment/` (except `downloads/`).

Scripts (all in this folder): `01_extract.R` (per-tissue, checkpointed in `ckpt/`), `02_ldblocks.R` (lookup stream, checkpointed),
`03_simulation.R` (seed 5512907; checkpoint per variant in `ckpt_sim/`), `03b_simulation_seed2.R` (seed 90417733), `04_analysis.R`,
`05_diag.R`, `06_simtab.R`. Full printed output: `04_analysis.log`, `06_simtab.log`. Tables: `counts_by_step.tsv`, `pairs_entering.tsv`,
`a_grid_region_by_zero.tsv`, `a_grid_threeway.tsv`, `a_exonic_detail.tsv`, `b_minimum_by_band.tsv`, `b_host_gene_median_rho.tsv`,
`model_logistic_CR1.tsv`, `model_logistic_CR0.tsv`, `sim_cells_all_variants.tsv`, `sim_cells_seed2.tsv`, `lead_blocks.tsv`.

## 0. Gate C3 is NOT reproduced by this derivation

Plan: 6,998/7,567 (median zero) and 2,029/4,066 (above zero) = 11,633 pairs. This derivation, strand-aware host from
`site_host_v3_t12.tsv`: **11,942** entering pairs; 7,215/7,802 = 0.9248 and 2,066/4,140 = 0.4990.
Restricted to sites flagged `in_existing_table = Y`: 11,134 pairs (matches the plan's "11,134 with a region today"); 6,714/7,245 and 1,935/3,889.
Sites new in the t12 table add 808 pairs (557 median-zero, 251 above), not the 499 the plan expects.
So 11,633 cannot be obtained from either strand-aware table; it must come from a different host definition for 499 pairs.

## 1. Counts (output 9)

Significant sites 33,609 -> strand-aware host 29,826 (intergenic / none on edited strand 3,783) -> matrix row 29,055 (771 lost)
-> lead is a significant eQTL of the host 11,942 (17,113 lost). Slope exactly 0: 0. All matrix samples have TPM; all hosts have a TPM row.
36 leads (46 pairs) have no b37 id -> own block; 645 blocks.

Entering pairs: exonic 8,695 (median zero 6,209; above 2,486); intronic 3,247 (1,593; 1,654). No other region.
Z1 4,132 pairs (all median above zero); Z2 1,731 (8 with median above zero, 1,723 median zero); Z3 2,673; Z4 3,406.

## 2. (a) grid — category UNRESOLVED; FILLING-IN EXCLUDED

| Region | Z | pairs | units (ties dropped) | opposite | share |
|---|---|---|---|---|---|
| exonic | Z1 | 2,480 | 708 (40) | 371 | 0.5240 |
| exonic | Z2 | 1,302 | 543 (4) | 481 | 0.8858 |
| exonic | Z3 | 2,089 | 769 (1) | 737 | 0.9584 |
| exonic | Z4 | 2,824 | 1,154 (2) | 1,124 | 0.9740 |
| intronic | Z1 | 1,652 | 365 (31) | 192 | 0.5260 |
| intronic | Z2 | 429 | 219 (5) | 170 | 0.7763 |
| intronic | Z3 | 584 | 269 (0) | 220 | 0.8178 |
| intronic | Z4 | 582 | 287 (1) | 231 | 0.8049 |

First half of FOLLOWS ZERO SHARE holds (Z1 <= 0.60, Z4 >= 0.80 in both regions). Second half fails: exonic minus intronic =
-0.0020 (Z1), 0.1096 (Z2), 0.1405 (Z3), 0.1691 (Z4). FOLLOWS REGION fails. Intronic Z4 (0.8049) is 2 units above the 0.80 line.
Filling-in: median-zero pairs with missing < 0.05: 1,537 pairs, 527 units (2 ties), 490 opposite = 0.9298 -> FILLING-IN EXCLUDED
(pair level 1,443/1,537 = 0.9388; unit split by cell 650/692 = 0.9393).

## 3. (b) — category RATIO FALLS WITH EXPRESSION

| Band | pairs meeting / not | host genes with a meeting pair / without | pairs rho<0 | host genes median rho<0 |
|---|---|---|---|---|
| Z2 | 1,723 / 0 | 395 / 0 | 1,593/1,723 = 0.9246 | 362/395 = 0.9165 |
| Z3 | 2,566 / 107 | 496 / 13 | 2,431/2,566 = 0.9474 | 462/496 = 0.9315 |
| Z4 | 793 / 2,613 | 291 / 373 | 746/793 = 0.9407 | 274/291 = 0.9416 |
| all | 5,082 / 2,720 | 766 / 241 | 4,770/5,082 = 0.9386 [0.9217, 0.9523] | 705/766 = 0.9204 [0.9005, 0.9392] |

No undefined or exactly-zero correlation. Exonic genes 534/561 = 0.9519; intronic 201/240 = 0.8375.

## 4. (c) simulation — see `06_simtab.log`; primary reading REPRODUCED, but conditional on open choices (section 6)

## 5. Model — see `04_analysis.log`

## 6. Ambiguities — see the hand-back message
