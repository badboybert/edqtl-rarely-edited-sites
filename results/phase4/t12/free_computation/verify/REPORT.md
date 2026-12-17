# Free computation: independent re-derivation (second analyst, R)

Author: Bertrand Chin-Ming Tan. 2026-11-28. Script: `verify_free_computation.R` (R 4.4.1, base R only); diagnostics: `diag.R`.
Inputs read: the three `harm_<Tissue>.tsv` files and the three editing-level matrices extracted from the tar to a temp
directory. Not read: `t12/run/`, `t12/probe/`, the first analyst's `results.json` and `per_pair.tsv`.

## Results

| Analysis | Pairs (zero / above) | Host genes (zero / above) | Median, zero | Median, above | W (zero stratum) | P, one-sided | Category |
|---|---|---|---|---|---|---|---|
| Main: Spearman | 91 / 115 | 44 / 46 (12 in both) | -0.2714 | -0.0141 | 572 | 0.0002 (1.534e-04, exact) | MIRRORS |
| Supp.: Spearman, 12 shared host genes left out | 55 / 76 | 32 / 34 | -0.2780 | 0.0390 | 291 | 0.0005 (4.818e-04, exact) | MIRRORS |
| Supp.: Pearson | 91 / 115 | 44 / 46 | -0.3997 | -0.0211 | 599 | 0.0004 (3.649e-04, exact) | MIRRORS |
| Extra (not in plan): Pearson, shared left out | 55 / 76 | 32 / 34 | -0.3688 | 0.0489 | 304 | 0.0009 | MIRRORS |

Normal approximation with continuity correction: 0.0002, 0.0006, 0.0004 for the three planned rows. Per-pair table:
`per_pair_verify.tsv`; per-host values: `per_host_verify.tsv`; log: `verify_log.txt`.

## How it was computed

- Pair = editing site x tissue x host. 206 pairs, 206 distinct sites, 78 distinct host genes (44 + 46 - 12). No site has two hosts.
- z = beta / SE for both statistics (`e_beta/e_se`, `q_beta/q_se`). No missing value, no zero or negative SE, no
  duplicated pair-variant row in any file; no variant dropped. Minimum shared variants per pair 1,706 (maximum 17,201).
- Spearman with average ranks. Every pair has tied z values (variants in perfect LD; up to 4,522 tied edQTL z and 9,974
  tied eQTL z in one pair).
- Median: matrix row at site position - 1, exact match, median of non-NA values. All 206 pairs have a matrix row.
  Smallest non-zero median 0.003, so the "exactly 0" boundary is unambiguous at the 3-decimal matrix precision.
- Host-gene value: median of its pairs' correlations within the stratum, tissues pooled. No ties among host-gene values,
  so `wilcox.test` gives the exact P (both samples under 50).
- Section 5 statements of the plan apply unchanged (screen-derived pairs; neither set is the official call set; test
  across host genes because of LD).

## Points for the author (attempts to refute)

1. **The category rule and the Abstract sentence point in different directions.** The rule calls a NEGATIVE median
   correlation "MIRRORS". A negative correlation is a mirror image (opposite sign), not a matching profile; the sentence
   should not be read as "the same profile". The size is modest: median -0.27 (quartiles -0.51 to -0.05; 80% of 44
   host genes below zero; range -0.94 to +0.63). The plan sets no size threshold, so the category holds, but "mirrors"
   overstates a median Spearman of -0.27.
2. **The result is carried by whole blood.** Per tissue (not in the plan, diagnostic only): aorta -0.2333 vs -0.1036,
   P = 0.19; pancreas -0.2507 vs -0.0069, P = 0.13; whole blood -0.3126 vs 0.0262, P = 7.1e-05. Direction is the same in
   all three; only one is significant alone.
3. **Stratum is a property of the pair (site x tissue), not of the host gene.** The plan's stratum counts follow this
   reading and I used it. A host gene pooled over tissues can enter both strata from different tissues.
4. **Exclusion row is ambiguous:** "left out" was read as dropping the 12 host genes from both strata. The pair counts
   then fall to 55 / 76.
5. **Test variant not specified** (exact vs normal approximation, continuity correction). All give P under 0.001.
6. **Matrix offset:** 28 of the 206 sites also have a matrix row at the unshifted position; the plan's +1 rule was
   used throughout. A wrong offset would silently give a different median for those sites, so the rule matters.
7. Host-gene values are not independent of each other where host genes share an LD region; not addressed by the plan.
