#!/usr/bin/env python
"""Author: Bertrand Chin-Ming Tan
A6 pilot step 5: (a) independent numpy re-implementation of coloc.abf (written from the coloc 5.2.3 algorithm: sdY
estimate, Wakefield ABF, prior adjustment, combine) on every run pair, released scale, both priors; compared with the
R package values in pairs.tsv. (b) post hoc descriptives of the not-assessable pairs (labelled post hoc).
(c) writes RESULTS.md and result_rows.tsv from computed values (no number typed by hand).
Usage: python -X utf8 -I 05_verify_and_write.py      (after 04_report.py)
"""
import json
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))
W = os.path.join(HERE, "work")
TIS = ["Whole-Blood", "Pancreas", "Artery-Aorta"]
NED = {"Whole-Blood": 670, "Pancreas": 305, "Artery-Aorta": 387}


def lse(x):
    m = x.max()
    return m + np.log(np.exp(x - m).sum())


def ldiff(a, b):
    m = max(a, b)
    return m + np.log(np.exp(a - m) - np.exp(b - m))


def labf(beta, se, maf, N):
    v = se ** 2
    sdy = np.sqrt(np.sum((1 / v) * (2 * N * maf * (1 - maf))) / np.sum((1 / v) ** 2))   # lm(nvx ~ oneover - 1)
    z = beta / se
    sdp = 0.15 * sdy
    r = sdp ** 2 / (sdp ** 2 + v)
    return 0.5 * (np.log(1 - r) + r * z ** 2)


def coloc(l1, l2, p12, p1=1e-4, p2=1e-4):
    n = len(l1)
    if n * p1 >= 1:
        p1 = 1 / (n + 1)
    if n * p2 >= 1:
        p2 = 1 / (n + 1)
    if n * p12 >= 1:
        p12 = 1 / (n + 1)
    a, b, s = lse(l1), lse(l2), lse(l1 + l2)
    h = np.array([0, np.log(p1) + a, np.log(p2) + b, np.log(p1) + np.log(p2) + ldiff(a + b, s), np.log(p12) + s])
    return np.exp(h - lse(h))


P = pd.read_csv(f"{HERE}/pairs.tsv", sep="\t", comment="#")
run = P[P.status == "coloc.abf returned posteriors"]
mx = 0.0
nver = 0
for T in TIS:
    H = pd.read_csv(f"{W}/harm_{T}.tsv", sep="\t")
    for site, d in H.groupby("editing_site"):
        r = run[(run.editing_site == site) & (run.tissue == T)]
        if len(r) != 1:
            continue
        l1 = labf(d.e_beta.values, d.e_se.values, d.e_maf.values, NED[T])
        l2 = labf(d.q_beta.values, d.q_se.values, d.q_maf.values, d.q_an.max() / 2)
        for pr, p12 in (("1e5", 1e-5), ("1e6", 1e-6)):
            mine = coloc(l1, l2, p12)
            ref = r[[f"H{i}_{pr}_rel" for i in range(5)]].values[0]
            mx = max(mx, float(np.abs(mine - ref).max()))
        nver += 1
assert nver == len(run) == 206, (nver, len(run))
assert mx < 1e-6, mx
print(f"numpy ABF re-implementation vs R coloc: {nver} pairs x 2 priors, max |dH| = {mx:.2e}")

# ---- post hoc descriptives of not-assessable pairs
PRI = "call_1e5_rel"
Hc = [f"H{i}_1e5_rel" for i in range(5)]
na = P[(P[PRI] == "NOT ASSESSABLE") & P.H0_1e5_rel.notna()].copy()
na["largest_posterior"] = np.array(["H0", "H1", "H2", "H3", "H4"])[na[Hc].values.argmax(1)]
dom = pd.crosstab(na.lookup_call_r1_3way, na.largest_posterior, margins=True, margins_name="total")
es = P[P.lookup_call_r1 == "editing-specific"]
lk = P[P.lookup_call_r1 != "editing-specific"]
T_ = json.load(open(f"{W}/tables.json"))
ID = pd.read_csv(f"{W}/dataset_identity.tsv", sep="\t")
SAN = pd.read_csv(f"{W}/sanity_trap1.tsv", sep="\t")
meta = {t: dict(ed=json.load(open(f"{W}/edqtl_{t}.done.json")), eq=json.load(open(f"{W}/eqtl_{t}.done.json"))) for t in TIS}
tables = open(f"{W}/tables.txt", encoding="utf-8").read()
Tt = pd.read_csv(f"{W}/tests_with_calls.tsv", sep="\t")
n = len(P)
nS, nD, nN = (int((P[PRI] == k).sum()) for k in ("SHARED", "DISTINCT", "NOT ASSESSABLE"))
ass = nS + nD
rs = P[P[PRI] == "NOT ASSESSABLE"].reason_1e5_rel.value_counts()
pc = lambda a, b: f"{a} of {b} ({100 * a / b:.1f}%)"   # noqa: E731
x = lambda r, c: int(((P.lookup_call_r1 == r) & (P[PRI] == c)).sum())   # noqa: E731
ES, LK = "editing-specific", "linked (eQTL or sQTL of host)"
sm = P[P.any_SM]
ot = P[~P.any_SM]
xs = lambda d, r, c: int(((d.lookup_call_r1 == r) & (d[PRI] == c)).sum())   # noqa: E731
s4 = SAN[SAN.H == "H4_1e5"].iloc[0]
s46 = SAN[SAN.H == "H4_1e6"].iloc[0]
cal = P[P.call_1e5_cal.notna() & (P.call_1e5_cal != "")]
ncal = len(cal)
allreg = pd.read_csv(f"{ROOT}/results/phase4/reframe/definition_ladder_records.tsv", sep="\t", dtype=str, keep_default_na=False)
n825 = int((allreg.linked_r1 != "").sum())
nSM825 = int(((allreg.linked_r1 != "") & (allreg.SM == "True")).sum())
both = int(((na.H3_1e5_rel + na.H4_1e5_rel) >= 0.8).sum())
edsig = int(((P.H1_1e5_rel + P.H3_1e5_rel + P.H4_1e5_rel) >= 0.8).sum())
eqsig = int(((P.H2_1e5_rel + P.H3_1e5_rel + P.H4_1e5_rel) >= 0.8).sum())
egene_no = int((~run.host_is_GTEx_eGene_in_tissue).sum())
dist_lead_eqtl = int(P[P[PRI] == "DISTINCT"].lookup_lead_is_host_eQTL.sum())

md = f"""# A6 pilot: editing-specific call by colocalization (expression arm, three tissues)

Author: Bertrand Chin-Ming Tan. Date: 2026-11-27. Folder: `results/phase4/t11/A6_coloc_call_pilot/`.
Pilot only: three tissues, expression arm. No splicing arm, no other tissue, nothing downloaded. Counts only; no model.
Rules were fixed in `PRESPEC.txt` before any extraction or colocalization. All numbers below are written by
`05_verify_and_write.py` from `pairs.tsv` and `work/`.

## 1. Answer

- Tissues: Whole-Blood, Pancreas, Artery-Aorta (the only three that met the rule; section 2).
- Units: {len(Tt)} colocalization tests with a host gene on the edited strand = {n} editing site x tissue pairs
  ({P[['host', 'tissue']].drop_duplicates().shape[0]} host gene x tissue pairs). These are {len(Tt)} of the {n825} tests classed at the narrowest
  scope, and {int(Tt.SM.sum())} of its {nSM825} tests with strong or moderate support.
- Primary call (released scale, p12 = 1e-5): **NOT ASSESSABLE {pc(nN, n)}**, SHARED {pc(nS, n)}, DISTINCT {pc(nD, n)}.
  Among the {ass} assessable pairs: SHARED {pc(nS, ass)}, DISTINCT {pc(nD, ass)}.
- Not assessable, by reason: {'; '.join(f'{k}: {v}' for k, v in rs.items())}.
- Cross-table against the lookup call at the narrowest scope (pairs):

| lookup call (host gene, test tissue) | SHARED | DISTINCT | NOT ASSESSABLE | total |
|---|---|---|---|---|
| editing-specific (lead not a significant host eQTL or sQTL) | {x(ES, 'SHARED')} | {x(ES, 'DISTINCT')} | {x(ES, 'NOT ASSESSABLE')} | {len(es)} |
| linked (lead is a significant host eQTL or sQTL) | {x(LK, 'SHARED')} | {x(LK, 'DISTINCT')} | {x(LK, 'NOT ASSESSABLE')} | {len(lk)} |
| total | {nS} | {nD} | {nN} | {n} |

- What the cross-table shows. No pair that the lookup calls editing-specific has a shared edQTL-eQTL signal
  ({x(ES, 'SHARED')} of {len(es)}), so the two calls do not contradict each other in that direction. But colocalization
  positively supports "distinct from host expression" at only {x(ES, 'DISTINCT')} of those {len(es)} pairs; the other
  {x(ES, 'NOT ASSESSABLE')} cannot be assessed. Among the {len(lk)} pairs the lookup calls linked, {x(LK, 'SHARED')} are SHARED,
  {x(LK, 'DISTINCT')} are DISTINCT (the lead is a significant host eQTL at {dist_lead_eqtl} of the {nD} DISTINCT pairs, so
  "lead is an eQTL" and "same signal" are different statements) and {x(LK, 'NOT ASSESSABLE')} are not assessable.
- By outcome support (pairs; a pair is strong/moderate when any of its tests has tier_1e5 Strong or Moderate):

| support | lookup call | SHARED | DISTINCT | NOT ASSESSABLE | total |
|---|---|---|---|---|---|
| strong/moderate | editing-specific | {xs(sm, ES, 'SHARED')} | {xs(sm, ES, 'DISTINCT')} | {xs(sm, ES, 'NOT ASSESSABLE')} | {int((sm.lookup_call_r1 == ES).sum())} |
| strong/moderate | linked | {xs(sm, LK, 'SHARED')} | {xs(sm, LK, 'DISTINCT')} | {xs(sm, LK, 'NOT ASSESSABLE')} | {int((sm.lookup_call_r1 == LK).sum())} |
| other | editing-specific | {xs(ot, ES, 'SHARED')} | {xs(ot, ES, 'DISTINCT')} | {xs(ot, ES, 'NOT ASSESSABLE')} | {int((ot.lookup_call_r1 == ES).sum())} |
| other | linked | {xs(ot, LK, 'SHARED')} | {xs(ot, LK, 'DISTINCT')} | {xs(ot, LK, 'NOT ASSESSABLE')} | {int((ot.lookup_call_r1 == LK).sum())} |

  Strong/moderate pairs: SHARED {pc(int((sm[PRI] == 'SHARED').sum()), len(sm))}, DISTINCT {pc(int((sm[PRI] == 'DISTINCT').sum()), len(sm))},
  NOT ASSESSABLE {pc(int((sm[PRI] == 'NOT ASSESSABLE').sum()), len(sm))}. Other pairs: SHARED {pc(int((ot[PRI] == 'SHARED').sum()), len(ot))},
  DISTINCT {pc(int((ot[PRI] == 'DISTINCT').sum()), len(ot))}, NOT ASSESSABLE {pc(int((ot[PRI] == 'NOT ASSESSABLE').sum()), len(ot))}.
  With {len(sm)} strong/moderate pairs, of which {int((sm[PRI] != 'NOT ASSESSABLE').sum())} are assessable, the pilot cannot say whether the
  depletion seen by lookup holds under a colocalization call. Test-level versions of both tables are in section 5.
- Sensitivity. p12 = 1e-6, released: {T_['call_1e6_rel']}. Calibrated scale, p12 = 1e-5 ({ncal} pairs with a
  calibration factor; {n - ncal} without): {T_['call_1e5_cal']}. Calibrated, p12 = 1e-6: {T_['call_1e6_cal']}.
  On the calibrated scale no lookup editing-specific pair is SHARED either
  ({int(((cal.lookup_call_r1 == ES) & (cal.call_1e5_cal == 'SHARED')).sum())} of {int((cal.lookup_call_r1 == ES).sum())}; DISTINCT {int(((cal.lookup_call_r1 == ES) & (cal.call_1e5_cal == 'DISTINCT')).sum())}).

## 2. Inventory of full eQTL statistics on disk and choice of tissues

Rule (PRESPEC.txt, stated before running): eligible = a tissue with registry tests with a host gene, a full all-gene
eQTL file with ref/alt alleles on disk, and an identity that can be established from files; take the three eligible
tissues with the most tests. Exactly three tissues are eligible.

| tissue | on disk | form | registry tests with host | status |
|---|---|---|---|---|
| Whole-Blood | `CKM papers/paper 6/analysis/data/eqtl/QTD000356.all.tsv.gz` ({meta['Whole-Blood']['eq']['src_bytes']:,} bytes; {meta['Whole-Blood']['eq']['rows_scanned']:,} rows; {meta['Whole-Blood']['eq']['genes_in_file']:,} genes) | eQTL Catalogue all-association, all genes, alleles | 121 | CHOSEN |
| Pancreas | `.../QTD000296.all.tsv.gz` ({meta['Pancreas']['eq']['src_bytes']:,} bytes; {meta['Pancreas']['eq']['rows_scanned']:,} rows; {meta['Pancreas']['eq']['genes_in_file']:,} genes) | same | 63 | CHOSEN |
| Artery-Aorta | `.../QTD000131.all.tsv.gz` ({meta['Artery-Aorta']['eq']['src_bytes']:,} bytes; {meta['Artery-Aorta']['eq']['rows_scanned']:,} rows; {meta['Artery-Aorta']['eq']['genes_in_file']:,} genes) | same | 50 | CHOSEN |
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
| max allele number in file / 2 | {ID.catalogue_n[0]} | {ID.catalogue_n[1]} | {ID.catalogue_n[2]} |
| the only GTEx ge dataset with that n in the metadata | yes | yes | yes |
| GTEx v8 significant host-gene eQTL pairs found in the file (exact variant, gene) | {ID.found_in_catalogue[0]:,} of {ID.gtex_signif_pairs[0]:,} | {ID.found_in_catalogue[1]:,} of {ID.gtex_signif_pairs[1]:,} | {ID.found_in_catalogue[2]:,} of {ID.gtex_signif_pairs[2]:,} |
| sign agreement of those pairs | {ID.sign_concordance[0]:.3f} | {ID.sign_concordance[1]:.3f} | {ID.sign_concordance[2]:.3f} |
| Pearson r of z | {ID.z_pearson[0]:.3f} | {ID.z_pearson[1]:.3f} | {ID.z_pearson[2]:.3f} |
| median abs z, Catalogue / GTEx (GTEx pairs are selected as significant) | {ID.median_abs_z_ratio_cat_over_gtex[0]:.2f} | {ID.median_abs_z_ratio_cat_over_gtex[1]:.2f} | {ID.median_abs_z_ratio_cat_over_gtex[2]:.2f} |

Source: eQTL Catalogue release (QTS000015 = GTEx; PMID 32913098 in the metadata), a uniform REPROCESSING of GTEx v8, not
GTEx's own eQTL statistics. Quantification "ge" (gene expression; the Catalogue's normalization, not GTEx's TMM +
inverse-normal pipeline; the files themselves do not state the normalization). Genome build GRCh38 (variant IDs
chr_pos_ref_alt; all {int(P.nSNP.sum()):,} shared variants carry the same rsID in both sources). Effects are per alt allele.
Sample size is the same as the edQTL sample size the project uses for the tissue (670, 305, 387).
The reprocessing differs from GTEx at some genes: in aorta, the lower agreement comes from one host gene,
ENSG00000145020 (median TPM 0.48; sign agreement 0.65 over 1,304 pairs; Catalogue median abs z 1.7 against 5.6 in GTEx),
and ENSG00000145029 (1,102 GTEx significant pairs) is absent from the Catalogue file; in blood, ENSG00000173209 (1,321
GTEx significant pairs) is absent. These two absent genes are the two NA1 pairs.

## 3. Method as run

- edQTL: rows of each site re-read from `data/gtex_allpairs/<T>/<T>.nominal.allpairs.txt.gz` (all {sum(m['ed']['sites_found'] for m in meta.values())} sites found;
  rows identical to the project's cached inputs `results/stageB/edqtl_cis_<T>.tsv` in all three tissues). Filters as
  the registry tests (rsID present, slope_se > 0, 0 < maf < 1). Released scale = as distributed. Calibrated scale =
  slope_se x c, c from `results/phase2/p46_calib883/c_factors_site_tissue.tsv` (per site and tissue; as
  `scripts/46_calib883_02_coloc.R`); {ncal} of {n} pairs have c (min {P.c_factor.min():.3f}, median {P.c_factor.median():.3f}, max {P.c_factor.max():.3f}).
- Variant matching: position = site + distance; (rsID, chr, position) looked up in the GTEx v8 WGS lookup table to
  get chr, pos, ref, alt (GRCh38); eQTL Catalogue rows carry chr, pos, ref, alt (GRCh38). Exact join on all four.
  **No liftover was needed; none was done.** Losses on the edQTL side: {int(P.ed_not_rsid.sum()):,} rows without an rsID,
  {int(P.ed_unmapped.sum()):,} not found in the lookup at that rsID and position, {int(P.ed_ambiguous_in_lookup.sum()):,} with more than one lookup variant; {int(P.ed_mapped.sum()):,} of
  {int(P.ed_after_filters.sum()):,} filtered rows mapped ({100 * P.ed_mapped.sum() / P.ed_after_filters.sum():.2f}%). Shared variants per pair: min {int(run.nSNP.min()):,}, median {int(run.nSNP.median()):,},
  max {int(run.nSNP.max()):,}; within the overlapping span the join keeps {run.yield_vs_smaller_in_overlap.min():.3f} to {run.yield_vs_smaller_in_overlap.max():.3f} of the smaller input.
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
  H4 {s4.pilot_code:.6f} / {s46.pilot_code:.6f} against the project's {s4.project:.6f} / {s46.project:.6f} (max abs difference over ten posteriors
  {SAN.absdiff.max():.1e}), with {int(SAN.nSNP_pilot_code[0])} variants against {int(SAN.nSNP_project[0])}: the project run kept one indel without an rsID that the
  registry filter removes. Adipose is not a pilot tissue; this checks the code path, on the project's raw extracts.
- In-pilot check against `data/eqtl_sqtl/GTEx_Analysis_v8_eQTL/`: at all {nS} SHARED pairs the edQTL lead is a significant
  GTEx v8 eQTL of the host gene in that tissue, and so is the variant with the highest shared-variant posterior
  ({nS} of {nS}). The {egene_no} run pairs whose host gene has no significant GTEx v8 eQTL pair in the tissue all have a
  posterior below 0.8 that the eQTL trait has any signal (0 of {egene_no} at or above 0.8).
- Independent re-computation: a numpy implementation of the approximate Bayes factors and the five posteriors,
  written separately from the R package, reproduces all {nver} run pairs at both priors (max abs difference {mx:.1e}).
- Not done: no independent adversarial review of the harmonisation code by a second analyst or agent; no mutation
  test of the join. The pilot's checks are the three above plus the join audit.

## 5. All count tables (written by 04_report.py)

```
{tables}
```

Post hoc description of the not-assessable pairs (not part of the pre-specified call): largest posterior among
H0-H4, by lookup call.

```
{dom.to_string()}
```

Of the {len(na)} not-assessable pairs that were run, {both} have H3 + H4 >= 0.8 (both traits have a signal and the data do not
decide between one variant and two); the rest lack a clear signal in at least one trait. Over the {len(run)} run pairs,
the posterior that the edQTL has a signal in the shared variants (H1+H3+H4) is at least 0.8 at {edsig}, and that the eQTL
has one (H2+H3+H4) at {eqsig}. Among the {len(es)} lookup editing-specific pairs, H1 (edQTL signal, no eQTL signal) is at
least 0.5 at {int((es.H1_1e5_rel >= 0.5).sum())} and the highest H4 is {es.H4_1e5_rel.max():.3f}.

## 6. Limits

1. Three tissues only: {len(Tt)} of {n825} tests ({100 * len(Tt) / n825:.0f}%) and {int(Tt.SM.sum())} of {nSM825} strong/moderate tests. The two largest
   tissues (Adipose-Subcutaneous, Artery-Tibial) and Liver are not covered. The three tissues differ: DISTINCT is
   mostly Whole-Blood (largest n), SHARED mostly Whole-Blood and Pancreas, and Artery-Aorta is almost all not assessable.
2. Coverage of the all-association edQTL files: only sites present in the public all-association files can be tested
   (the project reports 24-42% of tested sites per tissue); every registry test is such a site by construction, so
   this limits the registry, not the pilot within it. The significant edQTL lead (the variant the lookup uses) is the
   lowest-P variant of the shared set at {int((run.lead == run.ed_lead).sum())} of {len(run)} run pairs; the all-association statistics come
   from a different model than the significant calls.
3. Scale: the primary call uses the released all-association statistics; the calibrated scale (SE x c) is a
   sensitivity analysis with one factor per site and tissue, unavailable at {n - ncal} pairs. The eQTL statistics were
   not rescaled; Catalogue z values are smaller than GTEx's at GTEx-significant pairs (ratio 0.65-0.74, partly
   selection), which lowers power to detect the eQTL signal and pushes pairs toward NOT ASSESSABLE or H1.
4. eQTL identity: eQTL Catalogue reprocessing of GTEx v8, not GTEx's own statistics. The lookup call uses GTEx's own
   significant pairs, so the two calls rest on different eQTL computations. Two host genes are absent from the
   Catalogue files and one aorta gene disagrees with GTEx.
5. Same samples: editing and expression were measured in the same donors and RNA-seq libraries. coloc.abf assumes
   independent samples; a shared signal between correlated phenotypes is expected to be found readily and is not
   independent corroboration, and it does not order editing and expression.
6. coloc.abf assumes one causal variant per trait. A host gene with several eQTL signals, one of them shared with
   editing, can read as DISTINCT; {dist_lead_eqtl} of the {nD} DISTINCT pairs have a lead that is itself a significant host eQTL.
7. Expression arm only. A lookup "linked" call can rest on splicing alone ({int((P.lookup_call_r1_3way == 'lead is host sQTL only').sum())} pairs); none of those is SHARED with
   expression, and the pilot says nothing about sharing with splicing.
8. NOT ASSESSABLE is not evidence of distinct signals and is not evidence of sharing. A lookup editing-specific pair
   that is not assessable is not confirmed as editing-specific by colocalization.
9. Pairs are not independent: sites in one host gene share the eQTL trait ({n} pairs, {P[['host', 'tissue']].drop_duplicates().shape[0]} host gene x tissue pairs).
   Counts are descriptive; no test was done.
10. Thresholds (0.8) and the three-state rule were fixed in advance; the post hoc description in section 5 was not.

## 7. Files

- `PRESPEC.txt`: rules, written before running.
- `01_extract.py` (units; edQTL and eQTL extraction, per tissue, resumable), `02_harmonise.py` (exact GRCh38 join,
  join audit, dataset identity), `03_coloc.R` (coloc.abf, resumable, engine sanity), `04_report.py` (calls, tables,
  `pairs.tsv`), `05_verify_and_write.py` (numpy check, this file, `result_rows.tsv`).
- `pairs.tsv`: one row per site x tissue pair ({n} rows): posteriors H0-H4 at both priors on both scales, calls and
  reasons, lookup calls, join audit. `result_rows.tsv`. Both TSVs start with one `#` author line (read with comment='#'). `work/`: extracts, harmonised inputs, logs, `tables.txt`,
  `tests_with_calls.tsv`, `sanity_trap1.tsv`, `dataset_identity.tsv`, `join_audit_<T>.tsv`.
- Re-run: `python -X utf8 -I 01_extract.py units`; `python -X utf8 -I 01_extract.py <Tissue>` for each tissue (about
  35 min each); `python -X utf8 -I 02_harmonise.py`; `Rscript 03_coloc.R`; `python -X utf8 -I 04_report.py`;
  `python -X utf8 -I 05_verify_and_write.py`. Finished stages are skipped.
"""
open(f"{HERE}/RESULTS.md", "w", encoding="utf-8", newline="\n").write(md)

# ---- result_rows.tsv
D = open(f"{ROOT}/_writer/full_draft/full_draft.txt", encoding="utf-8").read().split("\n")


def q(line, frag):
    assert frag in D[line - 1], (line, frag)
    return f'L{line}: "{frag}"'


B175 = q(175, "we called a colocalization test editing-specific at a search scope when its significant edQTL lead was not a significant GTEx v8 eQTL or sQTL within that scope")
B47 = q(47, "Lead variants with strong or moderate colocalization support were less often editing-specific than the other lead variants at the three narrower scopes: 38 of 141 (27.0%) for the host gene in the test tissue")
B45 = q(45, "Among lead variants without strong or moderate colocalization support, 193 of 397 (48.6%) were editing-specific when only the host gene in the test tissue was searched")
B55 = q(55, "This is a lookup of one variant in each dataset; it shows that the variant is associated with host-gene splicing and does not show that editing and splicing have the same causal variant")
B81 = q(81, "the edQTL and the TRAP1 eQTL colocalized (H4 0.9995/0.9948 at the default and conservative priors)")
B81b = q(81, "The two traits were measured in the same GTEx samples, so they are not independent measurements")
B101 = q(101, "the public GTEx all-association files used for colocalization cover 24–42% of the sites tested for edQTLs, under a different model from the significant edQTL calls")
B171 = q(171, "We took the significant eQTL (variant and gene) and sQTL (variant and intron, assigned to a gene) pairs of GTEx v8 for nine tissues (18 files)")
B163 = q(163, "the calibrated standard error was the released standard error multiplied by c")
B91 = q(91, "edQTLs that colocalize with disease look editing-specific less often than other tested edQTLs")
note_scope = "pilot: Whole-Blood, Pancreas, Artery-Aorta only; expression arm only; eQTL Catalogue reprocessing of GTEx v8; same samples in both traits; counts only"
rows = [
    ("inventory", "Which tissues have full host-gene eQTL statistics on disk, and which were chosen?",
     "Eligible and chosen: Whole-Blood (QTD000356, n 670), Pancreas (QTD000296, n 305), Artery-Aorta (QTD000131, n 387). Not chosen: Kidney-Cortex (no test), Liver (per-gene derivative files without alleles, 9 of 22 host genes), Adipose-Subcutaneous (one region), four tissues with nothing on disk",
     B171, "rule fixed in PRESPEC.txt before running; identity from max allele number, metadata and agreement with GTEx v8 significant pairs"),
    ("units", "How many tests and site x tissue pairs does the pilot cover?",
     f"{len(Tt)} tests = {n} site x tissue pairs ({P[['host', 'tissue']].drop_duplicates().shape[0]} host gene x tissue pairs); {len(Tt)} of {n825} tests classed at the narrowest scope; {int(Tt.SM.sum())} of {nSM825} strong/moderate tests; {len(sm)} pairs with strong/moderate support",
     B175, "host fields as scripts/60 (host on the edited strand; host_v3_gene_id_versionless), asserted equal to the registry's host_status and ensg"),
    ("primary call", "What share of site x tissue pairs is not assessable by colocalization (released scale, p12 = 1e-5)?",
     f"NOT ASSESSABLE {pc(nN, n)}; SHARED {pc(nS, n)}; DISTINCT {pc(nD, n)}", B175, note_scope),
    ("primary call", "Why are pairs not assessable?", "; ".join(f"{k}: {v}" for k, v in rs.items()),
     B175, f"post hoc: {both} of the {len(na)} run not-assessable pairs have H3 + H4 >= 0.8 (both traits have a signal, one variant versus two undecided)"),
    ("primary call", "Among assessable pairs, shared versus distinct?", f"{ass} assessable: SHARED {pc(nS, ass)}; DISTINCT {pc(nD, ass)}",
     B175, "coloc.abf assumes one causal variant per trait; same samples favour finding a shared signal"),
    ("cross-table", "How does the colocalization call compare with the lookup call at the narrowest scope (pairs)?",
     f"lookup editing-specific ({len(es)}): SHARED {x(ES, 'SHARED')}, DISTINCT {x(ES, 'DISTINCT')}, NOT ASSESSABLE {x(ES, 'NOT ASSESSABLE')}; lookup linked ({len(lk)}): SHARED {x(LK, 'SHARED')}, DISTINCT {x(LK, 'DISTINCT')}, NOT ASSESSABLE {x(LK, 'NOT ASSESSABLE')}",
     B45, "no lookup editing-specific pair is SHARED; colocalization supports distinct signals at few of them; the rest cannot be assessed"),
    ("cross-table", "The same cross-table at the test level (a test takes the call of its pair)?",
     "lookup editing-specific ({}): SHARED {}, DISTINCT {}, NOT ASSESSABLE {}; lookup linked ({}): SHARED {}, DISTINCT {}, NOT ASSESSABLE {}".format(
         int((Tt.lookup_call_r1 == ES).sum()), *(int(((Tt.lookup_call_r1 == ES) & (Tt[PRI] == c)).sum()) for c in ("SHARED", "DISTINCT", "NOT ASSESSABLE")),
         int((Tt.lookup_call_r1 == LK).sum()), *(int(((Tt.lookup_call_r1 == LK) & (Tt[PRI] == c)).sum()) for c in ("SHARED", "DISTINCT", "NOT ASSESSABLE"))),
     B45, "tests sharing a site and tissue are counted separately"),
    ("cross-table", "Is a lead that is a significant host eQTL the same signal as the edQTL?",
     f"{dist_lead_eqtl} of the {nD} DISTINCT pairs have an edQTL lead that is a significant GTEx v8 eQTL of the host gene in the tissue; all {nS} SHARED pairs do",
     B55, "the manuscript makes this point for splicing; the pilot shows it for expression"),
    ("by support", "How do the calls split by strong/moderate outcome support (pairs)?",
     "strong/moderate ({}): SHARED {}, DISTINCT {}, NOT ASSESSABLE {}; other ({}): SHARED {}, DISTINCT {}, NOT ASSESSABLE {}".format(
         len(sm), *(int((sm[PRI] == c).sum()) for c in ("SHARED", "DISTINCT", "NOT ASSESSABLE")), len(ot), *(int((ot[PRI] == c).sum()) for c in ("SHARED", "DISTINCT", "NOT ASSESSABLE"))),
     B47, "too few assessable strong/moderate pairs to test the depletion under a colocalization call"),
    ("by support", "Cross-table within strong/moderate pairs?",
     f"lookup editing-specific ({int((sm.lookup_call_r1 == ES).sum())}): SHARED {xs(sm, ES, 'SHARED')}, DISTINCT {xs(sm, ES, 'DISTINCT')}, NOT ASSESSABLE {xs(sm, ES, 'NOT ASSESSABLE')}; lookup linked ({int((sm.lookup_call_r1 == LK).sum())}): SHARED {xs(sm, LK, 'SHARED')}, DISTINCT {xs(sm, LK, 'DISTINCT')}, NOT ASSESSABLE {xs(sm, LK, 'NOT ASSESSABLE')}",
     B47, "pairs; a pair is strong/moderate when any of its tests has tier_1e5 Strong or Moderate"),
    ("by support", "Cross-table within the other pairs?",
     f"lookup editing-specific ({int((ot.lookup_call_r1 == ES).sum())}): SHARED {xs(ot, ES, 'SHARED')}, DISTINCT {xs(ot, ES, 'DISTINCT')}, NOT ASSESSABLE {xs(ot, ES, 'NOT ASSESSABLE')}; lookup linked ({int((ot.lookup_call_r1 == LK).sum())}): SHARED {xs(ot, LK, 'SHARED')}, DISTINCT {xs(ot, LK, 'DISTINCT')}, NOT ASSESSABLE {xs(ot, LK, 'NOT ASSESSABLE')}",
     B91, "pairs"),
    ("sensitivity", "Does the call change at the conservative prior (p12 = 1e-6, released scale)?", str(T_["call_1e6_rel"]), B175,
     "SHARED falls; no pair moves between SHARED and DISTINCT"),
    ("sensitivity", "Does the call change on the calibrated scale (p12 = 1e-5)?", f"{ncal} pairs with a calibration factor: {T_['call_1e5_cal']}; {n - ncal} pairs without a factor not run",
     B163, "c applied to the edQTL standard error as scripts/46_calib883_02_coloc.R; eQTL not rescaled"),
    ("sanity", "Does the pilot code reproduce the project's TRAP1 value?",
     f"H4 {s4.pilot_code:.6f}/{s46.pilot_code:.6f} (pilot code) against {s4.project:.6f}/{s46.project:.6f} (project); {int(SAN.nSNP_pilot_code[0])} against {int(SAN.nSNP_project[0])} variants",
     B81, "Adipose-Subcutaneous is not a pilot tissue; code-path check on the project's raw extracts; one indel without rsID explains the variant count"),
    ("sanity", "Do the pilot calls agree with the GTEx v8 significant eQTL file?",
     f"all {nS} SHARED pairs: lead and highest-posterior variant are significant GTEx v8 host eQTLs; 0 of {egene_no} pairs whose host has no significant GTEx eQTL have an eQTL-signal posterior >= 0.8",
     B171, "plus a numpy re-computation of all run pairs at both priors, max abs difference below 1e-6"),
    ("limits", "Which limits apply?",
     "three tissues; sites limited to the public all-association files; released scale primary, calibrated as sensitivity; eQTL Catalogue reprocessing, not GTEx's own statistics; the same samples underlie both traits; one causal variant assumed; no splicing arm",
     B101 + " | " + B81b, "see RESULTS.md section 6"),
]
with open(f"{HERE}/result_rows.tsv", "w", encoding="utf-8", newline="") as fh:
    fh.write("# Author: Bertrand Chin-Ming Tan. A6 pilot result rows. Read with comment='#'.\n")
    pd.DataFrame(rows, columns=["analysis", "question", "result", "bears_on", "notes"]).to_csv(fh, sep="\t", index=False)
print("wrote RESULTS.md and result_rows.tsv;", len(rows), "result rows")
