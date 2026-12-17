# Addition 3 plan: reach into the published colocalizations

Author: Bertrand Chin-Ming Tan. Fixed 2026-11-28 17:46 (+08:00), before any Addition 3 script exists. Author's order of
28 November. Shared definitions: `../PLAN_COMMON.md`.

**Abstract sentence this feeds:** [X]% of published edQTL-trait colocalizations carry this profile.

## 1. Data

`data/edqtl/M5.xlsx`, sheet `edQTL_gwas_coloc` (columns `gene_name`, `ref_SNP`, `GWAS_trait`, `tissue`, `COLOC_h0` to
`COLOC_h4`; 20,583 rows, 1,974 with H4 of at least 0.9, the number of colocalization events the paper reports). All 49
tissues. Host genes from the strand-step table (C2). Medians and slopes as in C1.

## 2. Primary set and sites

- Rows with published H4 of at least 0.9 whose `gene_name` is a GENCODE v26 gene symbol that is the strand-aware host of
  at least one significant site in the row's tissue.
- Sites of a row: if `ref_SNP` (chromosome and position) is a significant edQTL variant of one or more sites of that gene
  in that tissue, those sites; otherwise all sites of the gene with a significant edQTL in that tissue.
- A site is ASSESSABLE if it has a matrix row and its lead is a significant eQTL of the host in that tissue (C1). Its sign
  comparison uses the `.edsite` lead, as everywhere else, also when the site was reached through `ref_SNP`.
- Unassessable rows: `gene_name` is a site identifier (intergenic) or not in GENCODE v26 or ambiguous; no site of that
  host in the tissue; or no assessable site. Each reason is counted.

## 3. Unit and profile

- Unit: host gene by trait, rows and tissues pooled. Trait = the distinct trait of section 5, not the label.
- A unit is ASSESSABLE if it has at least one assessable site.
- **HAS THE PROFILE (conservative, the figure for the sentence):** every assessable site of the unit has a median of zero
  and an opposite sign.
- **Upper figure:** at least one assessable site has a median of zero and an opposite sign.

## 4. What is reported

- Numerator (conservative and upper), the assessable denominator, and the unassessable remainder, in units and in rows.
- Lower bound: conservative numerator over all units formed by the 1,974 rows, assessable or not.
- The number of distinct traits in the primary set and among units with the profile.
- **Wording rule:** 20% or more of assessable units, "a fifth or more"; under 10%, "confined to a minority".
- Units with the profile among loci highlighted in Li et al., if any (section 6).
- Secondary: among assessable units, whether units with the profile more often have a row with H4 of at least 0.9 in
  `eQTL_gwas_coloc` for the same gene and trait (any tissue) than units without; two-by-two counts and Fisher's exact test.

## 5. Distinct traits, fixed now

The 42 labels are grouped into 30 traits. Labels merged: amyotrophic lateral sclerosis (2 labels); asthma (4);
high-density lipoprotein (2); low-density lipoprotein (2); total cholesterol (2); triglycerides (2); rheumatoid
arthritis (2); schizophrenia (3); type 1 diabetes (2). Crohn's disease, ulcerative colitis and inflammatory bowel
disease stay three traits. The sheet's own note says 24 traits; the difference is reported, not resolved.

## 6. Loci highlighted in Li et al.

Before any slope is loaded, the run writes `li_highlighted.tsv`: every gene named in the paper's Results section on
colocalization and in the legend of its colocalization figure, each with the sentence that names it (source:
`results/phase4/t9_measurement/lit/pmc_efetch.xml`). Known so far from that text: TNFRSF14 and TNFRSF14-AS1. The list is
closed when written.

## 7. Outputs

| # | Output | Role |
|---|---|---|
| 1 | Conservative share of assessable units with the profile, numerator and denominator, wording category | **Main** |
| 2 | Unassessable remainder and the lower bound over all 1,974 rows' units | **Main** (printed with the share) |
| 3 | Number of distinct traits | **Main** (printed with the share) |
| 4 | Upper figure ("any site") | Supplementary row |
| 5 | Highlighted loci with the profile | Supplementary row |
| 6 | Secondary: host-gene eQTL colocalization for the same trait | Supplementary row |
| 7 | Reasons for unassessable rows; rows reached through `ref_SNP` against through the gene | Supplementary row |

Not run: rows with H4 under 0.9; the sheets of expression and splicing colocalizations beyond output 6; any new
colocalization.

## 8. Rules that cannot be followed as written, and the smallest change

1. **The gap between 10% and 20%** has no wording. Proposed: report the percentage with no label.
2. **The sentence's denominator.** The probe found that about a quarter to a third of the 1,974 rows can be assessed.
   "[X]% of published colocalizations" would overstate the base. Proposed: the sentence reads "[X]% of the assessable
   published colocalizations ([n] of [N] host gene and trait pairs)", and the lower bound is printed beside it.
3. **Same data, not replication.** The published colocalizations come from the same GTEx files as our counts. The
   report says so once.
4. **Secondary test, "has a row".** The eQTL sheet lists tested rows at any H4. Proposed: a row with H4 of at least 0.9,
   as in section 4.
5. **Trait count.** 30 by the grouping of section 5 against 24 in the sheet's note; neither is the 150 of the reader's
   draft sentence.

## 9. Run time and re-derivation

Minutes, after the strand step. One re-derivation (C6).
