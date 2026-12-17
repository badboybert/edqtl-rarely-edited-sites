# P2.6 step 7: pairwise coloc.abf at the DNASE1/TRAP1 locus (editing site chr16_3678761, GRCh38).
# (0) POSITIVE CONTROL: re-run the registry record chr16_3678761|Adipose-Subcutaneous|eGFR exactly as
#     scripts/35_coloc_full_posteriors.R does (stageB inputs, rsID merge, same N/priors) and assert nSNP and
#     H0-H4 at p12=1e-5 and 1e-6 reproduce registry/coloc_records.tsv.
# (1) PAIRWISE coloc on harmonised_tracks_1Mb.tsv.gz (exact GRCh38 variant_id joins; effects per GTEx alt allele):
#     traits  E  = DNASE1-site edQTL (GTEx allpairs, MAF>=0.05 file), per tissue
#             T  = TRAP1 eQTL, D = DNASE1 eQTL (eQTL Catalogue GTEx ge: adipose QTD000116, kidney QTD000261)
#             G  = eGFR (CKDGen), B = BUN (Wuttke 2019 EA)
#     adipose: all 10 pairs among E,T,D,G,B ; kidney: T,D,G,B (E not assessed: site absent from GTEx kidney .edsite)
#     secondary: E x G and E x B in every other CKM tissue with allpairs rows for the site.
#     windows: +/-250 kb (primary, = regional tracks) and +/-1 Mb (= registry edQTL cis window).
#     BUN: primary beta/se; sensitivity BUN as P-value + MAF + N (BUN beta/se are rounded in the source file).
# Every coloc call reports H0..H4 at p12 = 1e-5 and 1e-6, nSNP, each trait's lead, the top H4 SNP and its SNP.PP.H4,
# and the alt-allele effect signs of both traits at the top SNP.
#
# FIX ROUND 1 additions (verifier geometry_coloc r1):
#  * status: coloc.abf is a closed-form Bayes-factor computation with no iterative fit, so "converged" does not apply.
#    status "coloc.abf returned posteriors" = the call completed without error AND H0..H4 sum to 1 (|sum-1|<1e-6, asserted).
#  * scale sensitivity (column `scale`): the public allpairs edQTL statistics are on a different scale from the official
#    GTEx call set (edqtl_allpairs_vs_official.tsv, exact variant_id join to the official signif pairs). coloc.abf with
#    beta/varbeta depends on each trait's z (sdY is estimated from varbeta, so the prior/variance ratio is scale-free),
#    so E is rescaled in two ways and re-run:
#      E_official_z  : E slope_se x median(z_allpairs/z_official) of that tissue  -> E z matches official on the median
#      E_official_se : E slope_se / median(se_allpairs/se_official) of that tissue (slope kept; = verifier's v13 rescale)
#      E_and_T_official_z : additionally TRAP1 eQTL Catalogue se x median(z_eqtlcat/z_official) over the official GTEx
#                      v8 adipose TRAP1 signif pairs (eqtl_eqtlcat_vs_official.tsv). Applied to adipose pairs with T.
#    "published" = the statistics as distributed (primary rows; unchanged from the first run - regression-asserted).
#  * tiers: tier_1e5 / tier_1e6 by the registry rule (scripts/36_build_registry.py grade(): Strong / Moderate /
#    Suggestive / Distinct / LowPower / Ambiguous) and class_1e6 as in the registry.
#  * power: P_assoc1 = H1+H3+H4 and P_assoc2 = H2+H3+H4 (posterior that trait 1 / trait 2 has an association in the
#    window, p12=1e-5). interpretation = "UNINFORMATIVE (underpowered)" when either is < 0.8 - a low H4 there is NOT
#    evidence of distinct signals; otherwise "both traits associated" + tiers.
#  * sample_overlap: pairs of two GTEx molecular traits from the same tissue (E, T, D) are measured in the same donors
#    and RNA-seq libraries; coloc.abf assumes independent samples, so H4 there is a shared-signal statement between
#    correlated phenotypes, not independent corroboration.
#  * finemap_single_trait.tsv: coloc::finemap.abf per trait and window (and E/T at official z scale): PP of the three
#    key variants (rs4786429, rs1635404, rs7203664), top variant, 95% credible-set size.
#  * registry_record_scale_sensitivity.tsv: the registry record re-run on its own inputs (positive-control path) with E
#    rescaled as above.
# FIX ROUND 2 additions (verifier geometry_coloc r2, minor defects 3-4); posteriors are unchanged:
#  * tiers are now POWER-GATED. tier_1e5 / tier_1e6 = "LowPower (P_assoc<0.8)" when either trait's P_assoc at that
#    prior is < 0.8 (the registry rule had no power gate, so e.g. kidney TRAP1 x eGFR read "Suggestive" while the row's
#    interpretation said UNINFORMATIVE). The ungated registry-rule tiers are kept in tier_1e5_registry_rule /
#    tier_1e6_registry_rule. P_assoc1_1e6 / P_assoc2_1e6 added (same definition at p12 = 1e-6).
#  * sample_overlap is now three-way: (a) two GTEx molecular traits, same tissue -> same donors and libraries;
#    (b) eGFR x BUN -> overlapping samples (both from the CKDGen Wuttke et al. 2019 meta-analyses; shared cohorts
#    expected; cohort-level overlap not quantified here); (c) GTEx trait x GWAS -> independence ASSUMED (GTEx v8 is not
#    a CKDGen contributing cohort; donor-level overlap cannot be checked from summary statistics).
# Outputs: results/phase2/p26_dnase1/{pairwise_coloc.tsv, positive_control_coloc.tsv, finemap_single_trait.tsv,
#          registry_record_scale_sensitivity.tsv}; log logs/phase2_p26_dnase1_coloc.log
# Run: Rscript scripts/42_p26_dnase1_07_pairwise_coloc.R
suppressMessages({library(coloc); library(data.table)})
ROOT <- Sys.getenv("EDQTL_ROOT", ".")
O <- file.path(ROOT, "results/phase2/p26_dnase1"); SB <- file.path(ROOT, "results/stageB")
LOGF <- file.path(ROOT, "logs", "phase2_p26_dnase1_coloc.log")
say <- function(...) { m <- sprintf("[%s] %s", format(Sys.time(), "%F %T"), paste0(...)); cat(m, "\n"); cat(m, "\n", file = LOGF, append = TRUE) }
pp <- function(r) as.numeric(r$summary[c("PP.H0.abf","PP.H1.abf","PP.H2.abf","PP.H3.abf","PP.H4.abf")])
grade <- function(h3, h4, low) {   # identical rule to scripts/36_build_registry.py grade()
  rcp <- if ((h3 + h4) > 0) h4 / (h3 + h4) else NA_real_
  if (h4 >= 0.80 && h4 / max(h3, 1e-9) >= 5) return("Strong")
  if (h4 >= 0.50 && rcp >= 0.66) return("Moderate")
  if (rcp >= 0.50 && h4 >= 0.20) return("Suggestive")
  if (h3 >= 0.80) return("Distinct")
  if (low) "LowPower" else "Ambiguous"
}
tier <- function(h) grade(h[4], h[5], sum(h[1:3]) >= 0.80)
class6 <- function(h) { rcp <- h[5] / (h[4] + h[5]); if (rcp >= 0.66) "shared-leaning" else if (h[4] >= h[5]) "distinct-leaning" else "ambiguous" }
SITE_ID <- "chr16_3678761"; SITE <- 3678761
KEYV <- c(rs4786429 = "chr16_3678516_C_T_b38", rs1635404 = "chr16_3697041_G_T_b38", rs7203664 = "chr16_3678707_T_C_b38")
# constants copied verbatim from scripts/35_coloc_full_posteriors.R
Ned <- c("Adipose-Subcutaneous"=581,"Artery-Tibial"=584,"Whole-Blood"=670,"Liver"=208,
  "Pancreas"=305,"Adipose-Visceral-Omentum"=469,"Artery-Aorta"=387,"Heart-Atrial-Appendage"=372,
  "Heart-Left-Ventricle"=386,"Artery-Coronary"=213,"Kidney-Cortex"=73)
N_eGFR_35 <- 567460

# ---------------- scale factors (fix round 1) ----------------
cmpE <- fread(file.path(O, "edqtl_allpairs_vs_official.tsv"))
stopifnot(!anyNA(cmpE$allpairs_se))
SF <- cmpE[, .(n_official = .N, zr = median(z_ratio_allpairs_over_official), zr_min = min(z_ratio_allpairs_over_official),
               zr_max = max(z_ratio_allpairs_over_official), sr = median(allpairs_se / official_se)), by = tissue]
cmpT <- fread(file.path(O, "eqtl_eqtlcat_vs_official.tsv"))[gene == "TRAP1"]
stopifnot(nrow(cmpT) > 0, !anyNA(cmpT$z_ratio_eqtlcat_over_official))
zrT <- median(cmpT$z_ratio_eqtlcat_over_official)
say("scale factors: ", paste(sprintf("%s E zr=%.4f (n=%d, %.4f-%.4f) sr=%.4f", SF$tissue, SF$zr, SF$n_official, SF$zr_min, SF$zr_max, SF$sr), collapse = "; "),
    sprintf("; TRAP1 adipose eQTLCat/official zr=%.4f (n=%d)", zrT, nrow(cmpT)))
kE <- function(tis, scale) {              # multiplier on E's slope_se
  if (scale == "published") return(1)
  stopifnot(sum(SF$tissue == tis) == 1)
  if (scale %in% c("E_official_z", "E_and_T_official_z")) return(SF$zr[SF$tissue == tis])
  if (scale == "E_official_se") return(1 / SF$sr[SF$tissue == tis])
  stop(scale)
}

# ---------------- (0) positive control ----------------
reg <- fread(file.path(ROOT, "registry/coloc_records.tsv"))
rec <- reg[editing_site == SITE_ID]
stopifnot(nrow(rec) == 1, rec$record_key == paste(SITE_ID, "Adipose-Subcutaneous", "eGFR", sep = "|"))
od <- fread(file.path(SB, "outcome_eGFR.tsv")); od <- od[grepl("^rs", rsid) & !is.na(beta) & !is.na(se) & se > 0 & eaf > 0 & eaf < 1]; od <- od[!duplicated(rsid)]
ed <- fread(file.path(SB, "edqtl_cis_Adipose-Subcutaneous.tsv")); ed <- ed[grepl("^rs", rsid) & !is.na(slope_se) & slope_se > 0 & maf > 0 & maf < 1]
e <- ed[editing_site == SITE_ID]; m <- merge(e, od, by = "rsid")
stopifnot(!anyDuplicated(m$rsid))
regrun <- function(k) {
  D1 <- list(snp = m$rsid, beta = m$slope, varbeta = (k * m$slope_se)^2, type = "quant", N = 581, MAF = m$maf)
  D2 <- list(snp = m$rsid, beta = m$beta, varbeta = m$se^2, type = "quant", N = N_eGFR_35, MAF = m$eaf)
  r1 <- suppressMessages(coloc.abf(D1, D2)); r2 <- suppressMessages(coloc.abf(D1, D2, p12 = 1e-6))
  list(a = pp(r1), b = pp(r2), top = r1$results$snp[which.max(r1$results$SNP.PP.H4)], toppp = max(r1$results$SNP.PP.H4))
}
x <- regrun(1); a <- x$a; b <- x$b
regv <- unlist(rec[, .(H0_1e5, H1_1e5, H2_1e5, H3_1e5, H4_1e5, H0_1e6, H1_1e6, H2_1e6, H3_1e6, H4_1e6)])
pc <- data.table(record_key = rec$record_key, nSNP_rerun = nrow(m), nSNP_registry = rec$nSNP,
                 H = names(regv), rerun = c(a, b), registry = regv)
pc[, absdiff := abs(rerun - registry)]
fwrite(pc, file.path(O, "positive_control_coloc.tsv"), sep = "\t")
stopifnot(nrow(m) == rec$nSNP, max(pc$absdiff) < 1e-5)
say("POSITIVE CONTROL PASS: nSNP ", nrow(m), " == registry; max |dH| = ", signif(max(pc$absdiff), 3))
rs <- list()
for (sc in c("published", "E_official_z", "E_official_se")) {
  k <- kE("Adipose-Subcutaneous", sc); x <- regrun(k)
  rs[[sc]] <- data.table(record_key = rec$record_key, inputs = "registry inputs (stageB rsID merge; script 35 constants)",
    scale = sc, E_se_multiplier = k, nSNP = nrow(m),
    H0_1e5 = x$a[1], H1_1e5 = x$a[2], H2_1e5 = x$a[3], H3_1e5 = x$a[4], H4_1e5 = x$a[5],
    H0_1e6 = x$b[1], H1_1e6 = x$b[2], H2_1e6 = x$b[3], H3_1e6 = x$b[4], H4_1e6 = x$b[5],
    tier_1e5 = tier(x$a), tier_1e6 = tier(x$b), class_1e6 = class6(x$b), top_snp_H4 = x$top, top_snp_PP_H4 = x$toppp,
    registry_tier_1e5 = rec$tier_1e5, registry_tier_1e6 = rec$tier_1e6)
}
RS <- rbindlist(rs)
stopifnot(RS[scale == "published", tier_1e5] == rec$tier_1e5, RS[scale == "published", tier_1e6] == rec$tier_1e6)
fwrite(RS, file.path(O, "registry_record_scale_sensitivity.tsv"), sep = "\t")
say("registry record scale sensitivity: ", paste(sprintf("%s H4 %.4f/%.4f tier %s/%s", RS$scale, RS$H4_1e5, RS$H4_1e6, RS$tier_1e5, RS$tier_1e6), collapse = "; "))

# ---------------- (1) pairwise ----------------
T <- fread(file.path(O, "harmonised_tracks_1Mb.tsv.gz"))
T[, tid := paste(trait, feature, tissue, sep = ":")]
stopifnot(!anyDuplicated(T[, .(tid, variant_id)]))
T <- T[!is.na(beta) & !is.na(se) & se > 0 & maf > 0 & maf <= 0.5]
gsum <- fread(file.path(O, "gwas_file_summary.tsv")); N_BUN <- gsum[trait == "BUN", max_n_total_sum_genomewide]
N_eGFR <- gsum[trait == "eGFR", max_n_total_sum_genomewide]
say("N: eGFR file max n_total_sum = ", N_eGFR, " (35 uses ", N_eGFR_35, "); BUN = ", N_BUN)
Nof <- function(d, tid) {
  if (grepl("^edQTL", tid)) return(unname(Ned[d$tissue[1]]))
  if (grepl("^eQTL", tid)) return(d$N[1])
  if (grepl(":eGFR:", tid)) return(N_eGFR_35)
  if (grepl(":BUN:", tid)) return(N_BUN)
  stop(tid)
}
kOf <- function(tid, tissue, scale) {     # SE multiplier for a trait under a scale variant
  if (grepl("^edQTL", tid)) return(kE(tissue, scale))
  if (scale == "E_and_T_official_z" && grepl("^eQTL:TRAP1:Adipose-Subcutaneous", tid)) return(zrT)
  1
}
mkD <- function(d, tid, pmode = FALSE, k = 1) {
  N <- Nof(d, tid)
  if (pmode) return(list(snp = d$variant_id, pvalues = d$p, type = "quant", N = N, MAF = d$maf))
  list(snp = d$variant_id, beta = d$beta, varbeta = (k * d$se)^2, type = "quant", N = N, MAF = d$maf)
}
gtexmol <- function(tid) grepl("^(edQTL|eQTL):", tid)
run_pair <- function(t1, t2, win, label_tissue, pmode2 = FALSE, note = "", scale = "published") {
  d1 <- T[tid == t1 & abs(dist_to_site) <= win]; d2 <- T[tid == t2 & abs(dist_to_site) <= win]
  if (!nrow(d1) || !nrow(d2)) return(NULL)
  m <- merge(d1, d2, by = "variant_id", suffixes = c(".1", ".2"))
  stopifnot(!anyDuplicated(m$variant_id), nrow(m) <= min(nrow(d1), nrow(d2)))   # one-to-one exact join
  if (nrow(m) < 20) return(data.table(tissue = label_tissue, trait1 = t1, trait2 = t2, window_kb = win / 1000, scale = scale, nSNP = nrow(m), status = "not run (<20 shared variants)"))
  k1 <- kOf(t1, d1$tissue[1], scale); k2 <- kOf(t2, d2$tissue[1], scale)
  A <- mkD(setnames(copy(m[, .(variant_id, beta = beta.1, se = se.1, p = p.1, maf = maf.1, N = N.1, tissue = tissue.1)]), c("variant_id","beta","se","p","maf","N","tissue")), t1, k = k1)
  B <- mkD(setnames(copy(m[, .(variant_id, beta = beta.2, se = se.2, p = p.2, maf = maf.2, N = N.2, tissue = tissue.2)]), c("variant_id","beta","se","p","maf","N","tissue")), t2, pmode2, k = k2)
  r1 <- tryCatch(suppressWarnings(suppressMessages(coloc.abf(A, B))), error = function(e) NULL)
  r2 <- tryCatch(suppressWarnings(suppressMessages(coloc.abf(A, B, p12 = 1e-6))), error = function(e) NULL)
  if (is.null(r1) || is.null(r2)) return(data.table(tissue = label_tissue, trait1 = t1, trait2 = t2, window_kb = win / 1000, scale = scale, nSNP = nrow(m), status = "coloc error"))
  a <- pp(r1); b <- pp(r2); stopifnot(abs(sum(a) - 1) < 1e-6, abs(sum(b) - 1) < 1e-6)
  top <- r1$results; k <- which.max(top$SNP.PP.H4); ts <- top$snp[k]
  i1 <- which.min(m$p.1); i2 <- which.min(m$p.2); it <- match(ts, m$variant_id)
  pa1 <- a[2] + a[4] + a[5]; pa2 <- a[3] + a[4] + a[5]
  pb1 <- b[2] + b[4] + b[5]; pb2 <- b[3] + b[4] + b[5]
  t5r <- tier(a); t6r <- tier(b)                                   # registry rule, no power gate
  t5 <- if (min(pa1, pa2) < 0.8) "LowPower (P_assoc<0.8)" else t5r  # fix round 2: power-gated
  t6 <- if (min(pb1, pb2) < 0.8) "LowPower (P_assoc<0.8)" else t6r
  low <- c(if (pa1 < 0.8) sprintf("trait1 P_assoc=%.3f", pa1), if (pa2 < 0.8) sprintf("trait2 P_assoc=%.3f", pa2))
  interp <- if (length(low)) paste0("UNINFORMATIVE (underpowered): ", paste(low, collapse = "; "), " < 0.8 - low H4 is not evidence of distinct signals")
            else sprintf("both traits associated; tier %s (p12=1e-5) / %s (p12=1e-6)", t5, t6)
  isgw <- function(tid) grepl("^GWAS:", tid)
  ovl <- if (gtexmol(t1) && gtexmol(t2) && sub(".*:", "", t1) == sub(".*:", "", t2))
    "same GTEx donors and RNA-seq libraries (non-independent samples; coloc.abf assumes independence)"
  else if (isgw(t1) && isgw(t2))
    "overlapping samples (eGFR and BUN both from CKDGen Wuttke et al. 2019 meta-analyses; shared cohorts expected; overlap not quantified)"
  else if (xor(isgw(t1), isgw(t2)))
    "independence assumed (GTEx v8 is not a CKDGen cohort; donor-level overlap not checkable from summary statistics)"
  else stop("unclassified sample-overlap pair: ", t1, " x ", t2)
  data.table(tissue = label_tissue, trait1 = t1, trait2 = t2, window_kb = win / 1000, input2 = ifelse(pmode2, "P-value+MAF+N", "beta/se"),
    scale = scale, se_multiplier1 = k1, se_multiplier2 = k2,
    nSNP = nrow(m), status = "coloc.abf returned posteriors",
    H0_1e5 = a[1], H1_1e5 = a[2], H2_1e5 = a[3], H3_1e5 = a[4], H4_1e5 = a[5],
    H0_1e6 = b[1], H1_1e6 = b[2], H2_1e6 = b[3], H3_1e6 = b[4], H4_1e6 = b[5],
    tier_1e5 = t5, tier_1e6 = t6, class_1e6 = class6(b), P_assoc1_1e5 = pa1, P_assoc2_1e5 = pa2, interpretation = interp,
    tier_1e5_registry_rule = t5r, tier_1e6_registry_rule = t6r, P_assoc1_1e6 = pb1, P_assoc2_1e6 = pb2,
    sample_overlap = ovl,
    lead1 = m$variant_id[i1], lead1_rsid = m$rsid.1[i1], lead1_p = m$p.1[i1],
    lead2 = m$variant_id[i2], lead2_rsid = m$rsid.2[i2], lead2_p = m$p.2[i2], same_lead = m$variant_id[i1] == m$variant_id[i2],
    lead1_ties = sum(m$p.1 == m$p.1[i1]), lead2_ties = sum(m$p.2 == m$p.2[i2]),
    top_snp_H4 = ts, top_snp_rsid = m$rsid.1[it], top_snp_PP_H4 = top$SNP.PP.H4[k],
    beta1_top = m$beta.1[it], beta2_top = m$beta.2[it], z1_top = m$beta.1[it] / m$se.1[it], z2_top = m$beta.2[it] / m$se.2[it],
    sign_product_top = sign(m$beta.1[it] * m$beta.2[it]), note = note)
}
ids <- unique(T$tid)
E_ad <- paste("edQTL", SITE_ID, "Adipose-Subcutaneous", sep = ":")
TR <- function(t) paste("eQTL", "TRAP1", t, sep = ":"); DN <- function(t) paste("eQTL", "DNASE1", t, sep = ":")
G <- "GWAS:eGFR:(GWAS)"; Bn <- "GWAS:BUN:(GWAS)"
res <- list()
for (win in c(250000, 1000000)) {
  # adipose: all 10 pairs
  ad <- c(E_ad, TR("Adipose-Subcutaneous"), DN("Adipose-Subcutaneous"), G, Bn)
  for (i in 1:4) for (j in (i + 1):5) {
    t1 <- ad[i]; t2 <- ad[j]
    if (!(t1 %in% ids) || !(t2 %in% ids)) { res[[length(res) + 1]] <- data.table(tissue = "Adipose-Subcutaneous", trait1 = t1, trait2 = t2, window_kb = win / 1000, status = "not assessed (trait has no rows)"); next }
    res[[length(res) + 1]] <- run_pair(t1, t2, win, "Adipose-Subcutaneous")
    if (t2 == Bn) res[[length(res) + 1]] <- run_pair(t1, t2, win, "Adipose-Subcutaneous", pmode2 = TRUE, note = "BUN sensitivity (P-value input)")
    # fix round 1: scale sensitivity
    if (t1 == E_ad) for (sc in c("E_official_z", "E_official_se")) res[[length(res) + 1]] <- run_pair(t1, t2, win, "Adipose-Subcutaneous", scale = sc, note = "scale sensitivity")
    if (t1 == TR("Adipose-Subcutaneous") || t2 == TR("Adipose-Subcutaneous"))
      res[[length(res) + 1]] <- run_pair(t1, t2, win, "Adipose-Subcutaneous", scale = "E_and_T_official_z", note = "scale sensitivity")
  }
  # kidney: T, D, G, B (G-B pair is tissue-independent and already run above)
  kd <- c(TR("Kidney-Cortex"), DN("Kidney-Cortex"), G, Bn)
  for (i in 1:3) for (j in (i + 1):4) {
    t1 <- kd[i]; t2 <- kd[j]
    if (t1 == G) next
    if (!(t1 %in% ids) || !(t2 %in% ids)) { res[[length(res) + 1]] <- data.table(tissue = "Kidney-Cortex", trait1 = t1, trait2 = t2, window_kb = win / 1000, status = "not assessed (trait has no rows)"); next }
    res[[length(res) + 1]] <- run_pair(t1, t2, win, "Kidney-Cortex")
    if (t2 == Bn) res[[length(res) + 1]] <- run_pair(t1, t2, win, "Kidney-Cortex", pmode2 = TRUE, note = "BUN sensitivity (P-value input)")
  }
  # secondary: edQTL in every other tissue with rows vs eGFR / BUN
  for (t1 in setdiff(grep("^edQTL", ids, value = TRUE), E_ad)) {
    ti <- sub(".*:", "", t1)
    for (t2 in c(G, Bn)) {
      res[[length(res) + 1]] <- run_pair(t1, t2, win, ti, note = "secondary: other CKM tissue")
      if (ti %in% SF$tissue) for (sc in c("E_official_z", "E_official_se"))
        res[[length(res) + 1]] <- run_pair(t1, t2, win, ti, scale = sc, note = "secondary: other CKM tissue; scale sensitivity")
    }
  }
}
R <- rbindlist(res, fill = TRUE)
R[is.na(scale), scale := "published"]
R[, record_key_registry := ifelse(trait1 == E_ad & trait2 == G, paste(SITE_ID, "Adipose-Subcutaneous", "eGFR", sep = "|"), NA_character_)]
stopifnot(!anyDuplicated(R[, .(tissue, trait1, trait2, window_kb, input2, scale)]))
# regression: the published rows must reproduce the first run (pairwise_coloc.tsv of 20:59) - compared by the caller
fwrite(R, file.path(O, "pairwise_coloc.tsv"), sep = "\t")
say("WROTE pairwise_coloc.tsv: ", nrow(R), " rows; published ", sum(R$scale == "published"), "; scale-sensitivity ", sum(R$scale != "published"),
    "; status 'coloc.abf returned posteriors' ", sum(R$status == "coloc.abf returned posteriors"))
print(R[, .(tissue = substr(tissue, 1, 8), t1 = sub(":\\(GWAS\\)", "", sub("chr16_3678761:", "", trait1)), t2 = sub(":\\(GWAS\\)", "", trait2), w = window_kb, in2 = substr(input2, 1, 4), scale,
            nSNP, H3_5 = round(H3_1e5, 3), H4_5 = round(H4_1e5, 3), H3_6 = round(H3_1e6, 3), H4_6 = round(H4_1e6, 3), tier_1e5, tier_1e6,
            pa1 = round(P_assoc1_1e5, 2), pa2 = round(P_assoc2_1e5, 2), top = top_snp_rsid)], nrows = 500)

# ---------------- (2) single-trait fine-mapping diagnostics ----------------
fm <- list()
for (win in c(250000, 1000000)) for (t1 in ids) {
  d <- T[tid == t1 & abs(dist_to_site) <= win]
  scs <- "published"
  if (grepl("^edQTL", t1) && d$tissue[1] %in% SF$tissue) scs <- c(scs, "E_official_z")
  if (t1 == TR("Adipose-Subcutaneous")) scs <- c(scs, "E_and_T_official_z")
  for (sc in scs) {
    k <- kOf(t1, d$tissue[1], sc)
    f <- as.data.table(suppressMessages(finemap.abf(mkD(d, t1, k = k))))
    f <- f[snp != "null"]; f[, SNP.PP := SNP.PP / sum(SNP.PP)]          # PP among variants, null hypothesis excluded
    setorder(f, -SNP.PP); f[, cum := cumsum(SNP.PP)]
    row <- data.table(trait = t1, window_kb = win / 1000, scale = sc, se_multiplier = k, nSNP = nrow(f),
                      top_variant = f$snp[1], top_rsid = d$rsid[match(f$snp[1], d$variant_id)], top_PP = f$SNP.PP[1],
                      cs95_size = which(f$cum >= 0.95)[1], min_p = min(d$p))
    for (nm in names(KEYV)) row[[paste0("PP_", nm)]] <- if (KEYV[[nm]] %in% f$snp) f[snp == KEYV[[nm]], SNP.PP] else NA_real_
    fm[[length(fm) + 1]] <- row
  }
}
FM <- rbindlist(fm)
fwrite(FM, file.path(O, "finemap_single_trait.tsv"), sep = "\t")
say("WROTE finemap_single_trait.tsv: ", nrow(FM), " rows")
print(FM[, .(trait, window_kb, scale, nSNP, top_rsid, top_PP = round(top_PP, 3), cs95_size, PP_rs4786429 = round(PP_rs4786429, 4),
             PP_rs1635404 = round(PP_rs1635404, 4), PP_rs7203664 = round(PP_rs7203664, 4))])
