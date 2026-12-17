# Addition 4: read depth at editing sites. Results

Author: Bertrand Chin-Ming Tan. Run 2026-11-29 as `PLAN.md` (fixed 28 November 23:30), with the all-reads coverage file as
the only source, as the author approved. Run once; re-derived once in R; stopped.

**Sentence this was meant to feed:** at rarely edited sites a non-zero editing ratio corresponded to one or two edited reads, and read depth at the site rose with host-gene expression. **Supported: both outputs carry their label.**

## What the depth is

Depth was read from recount3's coverage files for the same GTEx libraries. It comes from a different alignment than the
editing pipeline's, counts every aligned read including duplicates and reads that map to more than one place, and is
therefore an upper bound on the depth the editing pipeline used, not that depth itself. For output 2 this works against
the label: the implied number of edited reads is the editing level times the depth, so a depth that is too high gives a
count that is too high, and the share at 2.5 or less is understated. For output 1 it adds noise of unknown direction: the
correlation is with a proxy, and would be biased only if the surplus of reads changed with expression.

## Main rows

| Output | Label | Figures |
|---|---|---|
| 1. Depth at the site against host-gene expression, rarely edited sites | **DEPTH RISES WITH EXPRESSION** | Host genes with a positive median correlation: 774 of 788, 98.2% (97.2% to 99.1%); median correlation 0.50. By pair: 4,124 of 4,178, 98.7% (97.7% to 99.4%) |
| 1. The same, other sites | **DEPTH RISES WITH EXPRESSION** | Host genes: 350 of 356, 98.3% (96.9% to 99.5%); median 0.43. By pair: 2,027 of 2,080, 97.5% (96.0% to 98.7%) |
| 2. Implied edited reads (editing level x depth) at non-zero values, rarely edited sites | **ONE OR TWO READS** | 152,249 of 173,392 values at 2.5 or less (87.8%); median share over 618 host genes 93.4% (quartiles 87.5%, 97.9%); 582 host genes at 70% or more |
| 2. The same, other sites (reference) | no label | 142,767 of 659,177 values (21.7%); median share over 356 host genes 26.4% |

## Supplementary rows

| Row | Figures |
|---|---|
| Output 2, literal reading (every host gene; zero products counted) | 152,258 of 173,392 values (87.8%); median share over 770 host genes 95.8%; label ONE OR TWO READS |
| Host genes below the minimum of 10 non-zero values (output 2) | 152 of 770 with any non-zero value |
| Non-zero editing level against depth, rarely edited pairs with at least 10 non-zero values | negative at 2,798 of 2,805, 99.8% (99.5% to 99.9%) pairs and 589 of 592, 99.5% (98.8% to 100.0%) host genes; median correlation -0.80 |
| Agreement with the 20-read threshold | measured records with all-reads depth of 20 or more: 2,242,161 of 2,248,324 (99.7%); missing records with depth below 20: 781,951 of 1,057,716 (73.9%) |
| Counts | 6,258 pairs (4,178 rarely edited, 2,080 other); 924 host genes; 1,928 samples of 1,928 with a depth file; none lost at any step; 7 samples had more than one recount3 identifier (the first in sorted order was used) |

Three example sites:

| Gene | Site, tissue | Samples measured / zero / non-zero / missing | Median depth: zero / non-zero / missing | Depth against expression | Implied reads at 2.5 or less | Median implied reads |
|---|---|---|---|---|---|---|
| *TRAP1* | chr16:3678761, Adipose-Subcutaneous | 482 / 359 / 123 / 99 | 44.0 / 56.0 / 17.0 | 0.64 | 114 of 123 | 1.16 |
| *TNFRSF14* | chr1:2561775, Pancreas | 302 / 295 / 7 / 3 | 74.0 / 121.0 / 20.0 | 0.79 | 7 of 7 | 1.20 |
| *MYOZ1* | chr10:73637911, Heart-Atrial-Appendage | 324 / 320 / 4 / 48 | 83.0 / 126.5 / 12.0 | 0.91 | 4 of 4 | 1.14 |

## Re-derivation

One independent re-derivation in R from the depth checkpoints, the editing matrices, the expression files and the
extraction tables (`verify/rederive.R`, `verify/rederive_results.json`). Checked here from the files on disk: all 6,258 pairs
agree with the first analysis in every count and label input, and the correlations to within 9e-16. The second analyst
also re-read 20 sample-site depths from recount3 with a separate reader written in R; 20 of 20 equalled the checkpoints,
and in nine of them a neighbouring base had a different depth, so a one-base shift would have shown. Bootstrap bounds were
within 0.001.

Points the second analyst raised; none changes a number:
- Seven samples have more than one recount3 identifier; the first in sorted order was used, a choice the plan does not
  state. None of the 20 re-read depths fell on such a sample, so this is untested.
- Where a host gene's pairs are tied between blocks, the block label was sorted as text, not by coordinate; the intervals
  are the same either way.
- The second analyst saw the first lines of the first analysis's log (output 1 counts) before computing; the results file
  was opened only afterwards.
- The second analyst's own report file could not be written by the session and is not on disk; its content is summarised
  here and its numbers are in `verify/rederive_results.json`, `verify/rederive_per_pair.tsv` and `verify/reread_20.tsv`.
- With the host gene taken within tissue instead of pooled (not the plan's unit), both labels are unchanged.

## One departure in running

The first run of `20_analysis.py` stopped before reading any data, on a path variable overwritten by an import; one line
was changed and the script rerun. No result existed before the change.

## Not done, as ordered

No edQTL was refitted, no editing effect estimated, no further tissue or threshold used.
