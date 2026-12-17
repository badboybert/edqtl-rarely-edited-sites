# Addition 6 plan: counts from existing tables

Author: Bertrand Chin-Ming Tan. Fixed 2026-11-29 21:17 (+08:00), before any Addition 6 script exists. Author's order of
29 November (evening). Shared definitions: `../PLAN_COMMON.md`. Counts only: no new statistic, no test, no interval.

**Sentences this feeds:** (1) the cardiovascular and kidney result stated by host gene with support levels; (2) an
accurate statement about better-edited sites among disease colocalizations; (3) the published result by kind of trait.

## 0. What was known when this plan was written

- The totals of the version 3 facts (218 supported tests; 205 with host gene and editing levels; 97 with a lead that is
  a host-gene eQTL; 56 at rarely edited sites with inverse effects; 89 assessable published pairs, 69 with the pattern).
  [Correction 2026-11-29 21:50, on first run: the published figures are 188 assessable pairs and 89 with the pattern; "89 and
  69" was my mis-recollection (they are the pairs with the pattern and those whose host-gene eQTL also colocalizes). No
  definition changes.]
- From the blind reader's report, not checked by me: "27 of 36 better-edited colocalizations with a host-eQTL lead are
  also inverse (14 of 19 genes)"; "55 sites in 22 genes"; "34 are Moderate"; "43 have H4 under 0.5 at the conservative
  prior"; "by gene, 15 of 35 are all-pattern"; "56 of the 89 pairs are height (36) and BMI (20); 17 are
  immune-mediated"; "35 of 127 distinct and 38 shared". These are the reader's counts under the reader's definitions;
  the definitions below were written without recounting any of them.

## 1. Sources and shared definitions

- Screen: `registry/coloc_records.tsv`. **Supported** = `tier_1e5` Strong or Moderate (released scale, default prior).
  **Support at the conservative prior** = `tier_1e6` Strong or Moderate.
- Site class, lead, slopes: the T12 extraction tables (`run/ext`), strand-aware host. **Rarely edited** = median level
  exactly 0 in the tested tissue; **other** = median above 0. **Lead is a host-gene eQTL** = the official edQTL lead is a
  significant eQTL of the host gene in the tested tissue. **Inverse** = the two slopes have different signs; **same**
  otherwise. These are the definitions behind S4 Table; the 97 and the 56 must be reproduced before anything is counted.
- **Site** = editing-site coordinate in a tissue (a site tested in two tissues is two sites here; the number of distinct
  coordinates is given beside every site count). **Host gene** = strand-aware host, tissues pooled.

## 2. (a) Two-by-two of the screen

Supported tests whose lead is a host-gene eQTL: site class (rarely edited; other) by direction (inverse; same), counted
in tests, in sites and in distinct host genes. A host gene that falls in more than one cell is counted in each, and the
number of such genes is stated. Role: **main** (feeds sentence 2).

## 3. (b) The screen by host gene

One row per host gene with at least one supported test whose lead is a host-gene eQTL:

- gene symbol and identifier; outcomes; tissues; number of tests; number of sites (section 1);
- **pattern:** ALL, SOME or NONE of its sites are rarely edited with inverse effects;
- **best support:** Strong if any of its tests is Strong, else Moderate;
- **holds at the conservative prior:** yes if at least one of its tests is supported at the conservative prior; the
  number of such tests is given.

Gene-level counts: pattern (ALL; SOME; NONE) by best support (Strong; Moderate), and within each cell the number that
hold at the conservative prior. The same table restricted to genes with ALL is the figure for sentence 1.
Role: **main table**.

## 4. (c) Published pairs by trait group

The published table has no trait groups. Grouping of the 30 traits of Addition 3, fixed now:

| Group | Traits |
|---|---|
| Anthropometric | height; body mass index |
| Immune-mediated | asthma; atopic dermatitis; autoimmune thyroid disease; celiac disease; Crohn's disease; inflammatory bowel disease; ulcerative colitis; lupus; multiple sclerosis; primary biliary cirrhosis; primary sclerosing cholangitis; psoriasis; rheumatoid arthritis; systemic sclerosis; type 1 diabetes |
| Cardiometabolic | coronary artery disease; HDL cholesterol; LDL cholesterol; total cholesterol; triglycerides; type 2 diabetes |
| Neurological and psychiatric | Alzheimer's disease; amyotrophic lateral sclerosis; Parkinson's disease; depression; neuroticism; schizophrenia |
| Other | exfoliation syndrome |

Per group and per trait: all published pairs of a gene and a trait; assessable pairs; pairs with the pattern at every
assessable site; pairs with the pattern at one or more sites. From `addition3/units.tsv` and the unit list behind the
831. Role: **main** (feeds sentence 3).

## 5. (d) Lookup against colocalization, by site class

The pairs of S3 Fig B (`../../t11/A6_coloc_call_pilot/pairs.tsv`): lookup call (three levels) by colocalization call at
the default prior on the released scale (SHARED; DISTINCT; NOT ASSESSABLE, shown as undecided), split by site class of
the pair in its tissue (rarely edited; other; class not available when the site has no matrix row). The unsplit table
must reproduce S3 Fig B. Role: supplementary.

## 6. (e) Every site of *TRAP1* and *TNFRSF14* with a colocalization

- Screen: every supported test at a site whose strand-aware host is the gene.
- Published: every row of the published table with a posterior of at least 0.9 and `gene_name` equal to the gene; its
  sites by the rule of Addition 3 section 2 (the reported variant's sites, else all sites of the gene with a significant
  edQTL in that tissue).
- Per site and tissue: trait or outcome, source, posterior (screen: default and conservative prior; published: as
  given), median level, share of samples with no edited read, site class, lead variant, whether the lead is a host-gene
  eQTL, both slopes and the direction where defined. Sites that could not be assessed are listed with the reason.
- The better-edited *TRAP1* site and the *TNFRSF14* spleen site named by the reader must appear if they meet these
  rules; if either does not, the report says why.

Role: supplementary list (feeds sentence 2 and the text on the examples).

## 7. Rules of the order that needed a choice

1. "Sites" in (a) and (b): site within tissue, with distinct coordinates beside it (section 1).
2. "Whether support holds at the conservative prior": at least one supported test of the gene keeps Strong or Moderate
   at the conservative prior (section 3).
3. A gene in more than one cell of (a) is counted in each cell.
4. Trait groups: section 4.

## 8. Re-derivation and stop

One independent re-derivation in R from the registry, the published workbook, the pilot pair table and the raw GTEx
files for site class and slopes (not from the T12 extraction tables or S4 and S5 Tables). No further round.
