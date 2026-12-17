# T12 plans: definitions shared by all four plans

Author: Bertrand Chin-Ming Tan. Fixed 2026-11-28 17:46 (+08:00), before any T12 analysis script exists. Part of each plan
in `addition1/`, `addition2/`, `addition3/` and `free_computation/`. Plans only: no slope column has been loaded and no
outcome computed in T12.

## C0. What was already known when the plans were written

So that a reader can judge what the choices could have been tuned to.

- From T11, in the nine tissues: the opposite-sign share is 6,998 of 7,567 site-tissue pairs with a median of zero and
  2,029 of 4,066 with a median above zero; by share of zero values it was about 50% below half zeros, 87% at 50 to 80% and
  94% above; it was 88 to 95% across quartiles of the missing fraction at median-zero pairs; TRAP1 details.
- From the T12 probe: unit counts only (`FEASIBILITY.md`), and, for this step, the number of pairs in each planned band
  and region and the number of host genes per stratum in the pilot files. No sign or slope.
- Not known: any opposite-sign share in the 40 held-out tissues, in any non-host control, in any mixed group, by region,
  in any simulation, in any published colocalization row, or any correlation of z values.

## C1. Terms

- **Nine tissues:** the tissues of the T11 analysis. **Held-out tissues:** the other 40 GTEx tissues.
- **Significant site:** a site of `<Tissue>.signif_variant_site_pairs.txt.gz`. **Lead:** its `.edsite` variant.
- **Median, zero share, missing fraction:** from the GTEx editing-level matrix of the tissue (matrix position + 1 = site
  position; exact match only). Median = median of the measured (non-`NA`) ratios. Median zero = exactly 0. Zero share =
  zero values / measured samples. Missing fraction = `NA` samples / all samples. A site without a matrix row has none of
  these and is left out, and counted.
- **Host gene:** the strand-aware host (host rule v3, GENCODE v26). No strand-unaware host is used in any primary count.
- **Entering pair:** a significant site in a tissue, with a strand-aware host, a matrix row, and a lead that is a
  significant eQTL of the host in the same tissue (`GTEx_Analysis_v8_eQTL.tar`, significant variant-gene pairs).
- **Opposite sign:** sign of the `.edsite` slope of the lead differs from the sign of the eQTL slope of the same variant
  on the host gene. Both are per alternative allele in GTEx, so no allele flip is applied. A slope of exactly 0 is dropped.
- **LD block:** ldetect European block (GRCh37) of the lead, through the GTEx v8 lookup table. A lead that maps to no block
  is its own block.

## C2. Strand step (run once, before Additions 1 to 3)

- Sites: every significant site of the 49 tissues that is not in `results/phase2/p48_rederive/site_host_v3_allsites.tsv`
  (31,057 distinct in the held-out tissues, plus those of the nine).
- Reference base from the Ensembl REST service (`POST /sequence/region/human`, 50 sites per request), each response cached
  with its checksum in `results/phase4/t12/strand_step/downloads/`; resumable by batch. Only site coordinates are sent.
- Edited strand: A gives plus, T gives minus, any other base gives "not assessed" and no host.
- Host: the rule functions of `scripts/48_rederive_03_host_v3_allsites.py` (rules R1 to R6), in a new script
  `scripts/86_t12_strand_host.py`; the full GENCODE v26 annotation in `data/phase2_downloads/p23_kidney_gencode_v26/`.
- **Gates before use:** the new script must reproduce the existing table exactly at all 16,590 sites; the second analyst
  re-fetches the base for a random 300 of the new sites and compares.
- Output: `results/phase4/t12/strand_step/site_host_v3_t12.tsv` (existing 16,590 plus the new sites). Nothing in
  `results/phase2/` or `data/` is modified.

## C3. Positive control before any new number

The pipeline must first reproduce, in the nine tissues with the existing host table, 6,998 of 7,567 and 2,029 of 4,066.
If it does not, stop and report.

## C4. Intervals

Block bootstrap: resample LD blocks with replacement, 2,000 resamples, seed 20261128, percentile 95% interval. A unit
that spans more than one block is assigned to the block holding most of its pairs (ties: the lower coordinate).

## C5. Minimum counts

A share is not reported as a share, and no category is assigned from it, when its denominator is under 20 units. It is
then reported as counts with "too few".

## C6. Re-derivation and stop

One independent re-derivation per addition by a second analyst, from the raw files, in R (the first analysis is in
Python), without the first analyst's intermediate tables except the strand-step table and the downloaded files. No further
rounds. Then stop. `results/phase4/t12/RESULTS_TABLE.md` gives, for each, the outcome category and the Abstract sentence
it supports or fails to support. No manuscript text is drafted. Manuscript, facts and fixed texts stay frozen.

## C7. Deviations

Any departure from a plan is listed in that addition's RESULTS.md with its reason. Nothing is added after results are seen.
