Notes on section 0, added after the analysis (the rules above are unchanged from the timestamped text):
- The sentence on pairs whose lead is not a significant host-gene eQTL is garbled. What was done: such pairs are listed with "a unavailable" and no prediction is made for them.
- Between writing the rules and running the comparison, b of the two named TRAP1 sites in subcutaneous adipose was seen while a checkpoint file was inspected. No genome-wide quantity had been seen.
- For the single site, "every assessable pair of the scope" was applied to the tissues in which the site is significant and a prediction exists (subcutaneous adipose, tibial artery, pancreas). The test-tissue-only reading is reported next to it and labelled.

## 1. Algebra

E = transformed editing level, X = host-gene expression, both standardized across the samples of a tissue; G = alternative-allele dosage.
b = cov(E, X)/var(X) = corr(E, X). a = slope of X on G (the eQTL effect). c = slope of E on G (the edQTL effect on the UNADJUSTED phenotype).

Step 1, residualize the phenotype only: Y = E - bX. Then

    slope(Y on G) = cov(E - bX, G)/var(G) = c - b*a.

This is an identity of least squares; it needs no model. With further covariates it holds if b, a and c are all partial slopes given the same covariates.

Step 2, GTEx re-normalizes the residual to unit variance. sd(Y) = sqrt(1 - b^2), so on the released scale

    slope_released = (c - b*a) / sqrt(1 - b^2)        (rank-normalization treated as division by the SD).

The co-author's prediction is the case c = 0:

    pred = -b*a / sqrt(1 - b^2);      sign(pred) = -sign(b)*sign(a).

So the hypothesis predicts opposite edQTL and eQTL signs where b > 0 and the same sign where b < 0, and a size of about |b*a|.

Conditions under which the genotype coefficient is about -b*a:
1. c = 0: the unadjusted editing level is not associated with the variant. This holds if editing follows the non-genetic part of expression only
   (E = beta*u + e with X = aG + u). If editing follows expression including its genetic part (E = beta*X + e), then c = beta*a, b = beta, and the adjusted
   slope is 0: the adjustment removes an association and creates none. If the variant has its own effect on editing (c not 0), the released slope is c - b*a and
   the adjustment only shifts it.
2. The b used by GTEx equals the b estimated here. GTEx's b would come from its own transformation, fill, expression measure and after its principal components;
   only the marginal relation in the public raw ratios can be estimated (four variants below). c cannot be estimated at all without genotypes.
3. a is on the scale of X. The GTEx eQTL slope is per alternative allele on inverse-normal expression; X here is standardized TPM (rank-normal or log2). Both are in SD units.
4. Linearity, and the same samples for b, a and c. The matrix samples of each tissue all have TPM; the eQTL sample set is larger.

For pred to equal the observed slope, |b| must equal |obs|/sqrt(obs^2 + a^2).

## 2. Methods as run

Scripts in `scripts/` (run in order; all read-only outside this folder): `01_download_tpm.py`, `02_extract_b.py`, `03_analyze.py`, `04_posthoc.py`, `05_verify_R.R`, `06_report.py`.

- Tissues: the nine with a local GTEx v8 eQTL file. TPM: GTEx v8 open-access gene TPM by tissue; seven files downloaded (size, MD5 against the bucket metadata, full gzip read; `downloads/README.md`), two reused from `results/phase4/t9_measurement/downloads/`.
- Sites: every site with at least one significant pair in the tissue (`.signif_variant_site_pairs`); lead = the `.edsite` lead (it is a significant pair at every significant site, asserted). obs = `.edsite` slope.
- Host gene, in this order: (1) registry `gene_id` where `host_status` = host; (2) the project's all-sites strand-aware table (`results/phase2/p48_rederive/site_host_v3_allsites.tsv`, 16,590 sites tested in the screen; edited strand from the reference base), host only where its status is host; (3) any other site: the single GENCODE v26 gene record spanning the site, if exactly one gene of either strand spans it (strand-unaware; the edited strand is unknown for these sites). Sites with no host under their rule are excluded. Registry hosts equal the all-sites table at all 799 registry sites (checked).
- a = slope of the pair (lead variant, host gene) in the tissue's significant eQTL file; the pair enters the genome-wide set only if present there.
- Editing levels: the public matrix, matched exactly at matrix position + 1 = `.edsite` position (the offset is re-derived per tissue: matches at +1 exceed matches at 0 at least threefold, asserted). NA = fewer than 20 reads.
- b under four variants: V1 rank-normal editing among measured samples, rank-normal TPM in the same samples; V2 logit((p + 0.01)/1.02) among measured samples, log2(TPM + 1); V3 as V1 with NA set to the site mean of measured samples, all samples; V4 as V2 with NA set to the site mean. b = Pearson correlation of the two transformed variables; SE = sqrt((1 - b^2)/(n - 2)); a pair needs at least 30 measured samples with TPM and variation in both.
- pred = -b*a/sqrt(1 - b^2); its SE by the delta method from SE(b) and SE(a).
- Clusters = (tissue, host gene, lead variant). Bootstrap: 2,000 resamples of clusters.
- Manuscript set: re-derived from `results/phase3/xref/xref_sites.tsv` (screen-associated site, its screen tissue, host on the edited strand) joined to the leads and eQTL pairs above, then compared with `results/phase3/xref/orientation_anchor_pairs.tsv`, the table written by `scripts/52_xref_06b_orientation.py` (test T2), which Supplementary Fig. 11d plots.
- Request C: the 218 registry tests with `tier_1e5` Strong or Moderate; median editing ratio over measured samples in the test tissue; lead = `edqtl_lead_official` (equal to the `.edsite` lead at all 218, see numbers).
- Independent check: `05_verify_R.R` recomputes in R, from the raw files with a different reader, the opposite-sign call, median, n, b (V1, V3) for every Liver pair and the two TRAP1 sites in subcutaneous adipose, and refuses on any difference (`logs/05_verify_R.log`, `verify/verify_R.tsv`).
- Reader control: |b/SE| >= 1.96 at 35% of pairs in V1 against 5% expected if editing and expression columns were misaligned, so the sample matching carries signal.

## 2b. Limits

- No genotypes: c, the edQTL effect on the unadjusted phenotype, cannot be estimated, so "the adjustment contributes x of the signal" is a statement about -b*a only.
- The released phenotype's transformation, NA fill and covariates are unknown. The four variants bracket two choices each; they give different b, and b changes sign between NA dropped and NA filled at many sites (b > 0 at 66% of pairs in V1 and 29% in V3). The genome-wide outcome does not depend on the choice; the TRAP1 outcomes do.
- b here is marginal; GTEx's would be conditional on its principal components.
- a is taken only where the pair is a significant eQTL, so |a| is selected upward; this inflates |pred| and works in favour of the hypothesis.
- Sites in one cluster are not independent; cluster-level counts are given. Tests in one LD block across tissues are also correlated.
- 512 of the genome-wide pairs have a strand-unaware host (GTF rule); results are given with and without them.
- TPM is not the expression measure of the eQTL analysis (TMM, inverse normal, with covariates).
- Section "Post hoc descriptives" was made after the rule results were seen and carries no pre-registered rule.
- Folder names under `results/phase4/t11/` were listed once while orienting; no other folder there was opened.
