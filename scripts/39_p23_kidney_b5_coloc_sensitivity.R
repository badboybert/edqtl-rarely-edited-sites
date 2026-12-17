# P2.3(b) step b5 (fix round 1) - two coloc.abf sensitivity analyses requested by the verifiers (minor defects).
# S1 site-N:   edQTL N = number of samples with a quantified editing ratio at the EXACT site in the record
#              tissue (GTEx phenotype matrix row = .edsite ID - 1; core_sites_all_tissues_exact.tsv n_quantified)
#              instead of the tissue sample size used by the code of record (35_coloc_full_posteriors.R).
#              Pairs: control (record edQTL vs its own outcome; eGFR records only - AF was not harmonised) and
#              (i) record edQTL vs each kidney eQTL. Everything else identical to b2.
# S2 full cis window: (ii) kidney eQTL vs eGFR / BUN using ALL variants tested for the gene in QTD000261
#              (gene TSS +/-1 Mb as published; extract/QTD000261_genewindows.tsv, step 01b) instead of the
#              editing site +/-1 Mb, so genes with a distant TSS (VKORC1L1, GUSB, CRCP, SLX1B, ...) are not
#              truncated. The gene-window rows are asserted identical to the step-01 region rows they overlap.
# Priors p1 = p2 = 1e-4, p12 = 1e-5 and 1e-6; tiers by the registry rule (Methods_Graded_Coloc.md).
# Resumable: one row appended per pair to kidney_eqtl_coloc_sensitivity.tsv.partial; finished ids skipped.
# Run: "C:/Program Files/R/R-4.4.1/bin/Rscript.exe" scripts/39_p23_kidney_b5_coloc_sensitivity.R
suppressMessages({library(coloc); library(data.table)})
ROOT <- Sys.getenv("EDQTL_ROOT", ".")
OUT <- file.path(ROOT, "results/phase2/p23_kidney"); CI <- file.path(OUT, "coloc_inputs")
LOG <- file.path(ROOT, "logs/phase2_p23_kidney_b5_sensitivity.log")
PART <- file.path(OUT, "kidney_eqtl_coloc_sensitivity.tsv.partial"); FINAL <- file.path(OUT, "kidney_eqtl_coloc_sensitivity.tsv")
logf <- function(...) { s <- sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...)); cat(s, "\n"); cat(s, "\n", file = LOG, append = TRUE) }
Ned <- c("Adipose-Subcutaneous"=581, "Artery-Tibial"=584, "Pancreas"=305, "Kidney-Cortex"=73)
GENE_OF_SITE <- c("chr1_15490612"="CELA2B", "chr16_30068553"="ALDOA", "chr16_3678761"="DNASE1", "chr7_66740097"="RABGEF1")
grade <- function(h3, h4, low) {
  rcp <- if ((h3 + h4) > 0) h4 / (h3 + h4) else NA_real_
  tier <- if (h4 >= 0.80 && h4 / max(h3, 1e-9) >= 5) "Strong"
    else if (h4 >= 0.50 && !is.na(rcp) && rcp >= 0.66) "Moderate"
    else if (!is.na(rcp) && rcp >= 0.50 && h4 >= 0.20) "Suggestive"
    else if (h3 >= 0.80) "Distinct"
    else if (low) "LowPower" else "Ambiguous"
  list(rcp = rcp, tier = tier)
}

ED <- fread(file.path(CI, "edqtl_harm.tsv")); KE <- fread(file.path(CI, "keqtl_harm.tsv")); GW <- fread(file.path(CI, "gwas_harm.tsv"))
PR <- fread(file.path(CI, "pairs.tsv"))
MAIN <- fread(file.path(OUT, "kidney_eqtl_coloc.tsv"))
CS <- fread(file.path(OUT, "core_sites_all_tissues_exact.tsv"))
# site N per (site, tissue)
siteN <- function(site, tis) {
  x <- CS[edsite_id == site & tissue == tis]
  stopifnot(nrow(x) == 1)
  as.numeric(x$n_quantified)
}
# full-window kidney eQTL (step 01b), de-duplicated (one row per rsID in the eQTL Catalogue file)
KF <- fread(file.path(OUT, "extract/QTD000261_genewindows.tsv"))
dd <- KF[, .(n = .N, u = uniqueN(paste(pvalue, beta, se, maf, an))), by = .(molecular_trait_id, variant)]
stopifnot(all(dd$u == 1))
KF <- unique(KF, by = c("molecular_trait_id", "variant"))
KF <- KF[se > 0 & maf > 0 & maf < 1]
setnames(KF, "variant", "b38")
chk <- merge(KE[, .(molecular_trait_id, b38, beta, se, pvalue)], KF[, .(molecular_trait_id, b38, beta2 = beta, se2 = se, p2 = pvalue)],
             by = c("molecular_trait_id", "b38"))
stopifnot(nrow(chk) == nrow(KE), max(abs(chk$beta - chk$beta2)) == 0, max(abs(chk$se - chk$se2)) == 0)
logf("gene-window extract: ", nrow(KF), " unique gene-variant rows; overlap with step-01 region rows = ", nrow(chk), "/", nrow(KE), " identical")

jobs <- list()
for (k in seq_len(nrow(PR))) {
  x <- PR[k]
  if (x$pair_type %in% c("control:edQTL_vs_registry_outcome", "(i) edQTL_vs_kidney_eQTL")) {
    if (x$trait2 == "GWAS|AF") next
    jobs[[length(jobs) + 1]] <- list(analysis = "S1_site_N", x = x)
  }
  if (x$pair_type == "(ii) kidney_eQTL_vs_GWAS") jobs[[length(jobs) + 1]] <- list(analysis = "S2_full_gene_cis_window", x = x)
}
done <- character()
if (file.exists(PART)) done <- fread(PART, sep = "\t", colClasses = "character")$sens_id
logf("jobs=", length(jobs), " already done=", length(done))
pp <- function(r) as.numeric(r$summary[c("PP.H0.abf", "PP.H1.abf", "PP.H2.abf", "PP.H3.abf", "PP.H4.abf")])
for (j in seq_along(jobs)) {
  a <- jobs[[j]]$analysis; x <- jobs[[j]]$x
  sid <- paste(a, x$pair_type, x$trait1, x$trait2, sep = " :: ")
  if (sid %in% done) next
  main <- MAIN[pair_id == paste(x$pair_type, x$trait1, x$trait2, sep = " :: ")]
  stopifnot(nrow(main) == 1)
  if (a == "S1_site_N") {
    rk <- sub("^edQTL[|]", "", x$trait1); site <- strsplit(rk, "|", fixed = TRUE)[[1]][1]; tis <- strsplit(rk, "|", fixed = TRUE)[[1]][2]
    d1 <- ED[record_key == rk]; N1 <- siteN(site, tis); N1_main <- unname(Ned[tis])
    A <- data.table(b38 = d1$b38, beta = d1$slope, se = d1$slope_se, maf = d1$maf, p = d1$pval)
    if (startsWith(x$trait2, "keQTL|")) {
      d2 <- KE[molecular_trait_id == sub("^keQTL[|]", "", x$trait2)]; N2 <- median(d2$an) / 2
      B <- data.table(b38 = d2$b38, beta = d2$beta, se = d2$se, maf = d2$maf, p = d2$pvalue)
    } else {
      d2 <- GW[outcome == sub("^GWAS[|]", "", x$trait2)]; N2 <- d2$N[1]
      B <- data.table(b38 = d2$b38, beta = d2$beta_alt, se = d2$se, maf = d2$maf, p = d2$p)
    }
    m <- merge(A, B, by = "b38", suffixes = c(".1", ".2"))
    note <- sprintf("edQTL N: site N %d (quantified samples at the exact site in %s) vs tissue N %d in the main run", N1, tis, N1_main)
  } else {
    g <- sub("^keQTL[|]", "", x$trait1)
    d1 <- KF[molecular_trait_id == g]; N1 <- median(d1$an) / 2
    A <- data.table(b38 = d1$b38, beta = d1$beta, se = d1$se, maf = d1$maf, p = d1$pvalue)
    d2 <- GW[outcome == sub("^GWAS[|]", "", x$trait2)]; N2 <- d2$N[1]
    B <- data.table(b38 = d2$b38, beta = d2$beta_alt, se = d2$se, maf = d2$maf, p = d2$p)
    m <- merge(A, B, by = "b38", suffixes = c(".1", ".2"))
    pos <- as.integer(sub("^chr[0-9XY]+_([0-9]+)_.*$", "\\1", A$b38))
    note <- sprintf("kidney eQTL: all %d variants tested for the gene (span %s-%s) vs %d variants in the main run's site +/-1 Mb window",
                    nrow(A), min(pos), max(pos), main$n_trait1)
  }
  stopifnot(!anyDuplicated(m$b38))
  row <- data.table(sens_id = sid, analysis = a, pair_id_main = main$pair_id, pair_type = x$pair_type, locus = x$locus,
                    record_key = x$record_key, gene_name = x$gene_name, trait1 = x$trait1, trait2 = x$trait2, N1 = N1, N2 = N2,
                    nSNP = nrow(m), nSNP_main = main$nSNP, minP1 = if (nrow(m)) min(m$p.1) else NA, minP2 = if (nrow(m)) min(m$p.2) else NA,
                    note = note, status = "attempted")
  H <- rep(NA_real_, 10)
  if (nrow(m) >= 20) {
    D1 <- list(snp = m$b38, beta = m$beta.1, varbeta = m$se.1^2, type = "quant", N = N1, MAF = m$maf.1)
    D2 <- list(snp = m$b38, beta = m$beta.2, varbeta = m$se.2^2, type = "quant", N = N2, MAF = m$maf.2)
    r1 <- tryCatch(suppressWarnings(suppressMessages(coloc.abf(D1, D2))), error = function(e) NULL)
    r2 <- tryCatch(suppressWarnings(suppressMessages(coloc.abf(D1, D2, p12 = 1e-6))), error = function(e) NULL)
    if (!is.null(r1) && !is.null(r2)) { H <- c(pp(r1), pp(r2)); row$status <- "completed" } else row$status <- "error in coloc.abf"
  } else row$status <- "not run: nSNP < 20"
  row[, c("H0_1e5", "H1_1e5", "H2_1e5", "H3_1e5", "H4_1e5", "H0_1e6", "H1_1e6", "H2_1e6", "H3_1e6", "H4_1e6") := as.list(H)]
  fwrite(row, PART, sep = "\t", append = file.exists(PART))
  if (j %% 20 == 0) logf("progress ", j, "/", length(jobs))
}
res <- fread(PART, sep = "\t")
stopifnot(!anyDuplicated(res$sens_id), nrow(res) == length(jobs))
for (pr in c("1e5", "1e6")) {
  res[, paste0("H012_", pr) := get(paste0("H0_", pr)) + get(paste0("H1_", pr)) + get(paste0("H2_", pr))]
  g <- lapply(seq_len(nrow(res)), function(i) if (res$status[i] == "completed")
    grade(res[[paste0("H3_", pr)]][i], res[[paste0("H4_", pr)]][i], res[[paste0("H012_", pr)]][i] >= 0.80) else list(rcp = NA_real_, tier = "not run"))
  res[, paste0("RCP_", pr) := vapply(g, function(z) z$rcp, numeric(1))]
  res[, paste0("tier_", pr) := vapply(g, function(z) z$tier, character(1))]
}
mm <- MAIN[, .(pair_id_main = pair_id, main_H4_1e5 = H4_1e5, main_H3_1e5 = H3_1e5, main_tier_1e5 = tier_1e5, main_tier_1e6 = tier_1e6)]
res <- merge(res, mm, by = "pair_id_main", all.x = TRUE, sort = FALSE)
res[, tier_changed_1e5 := tier_1e5 != main_tier_1e5]
res[, tier_changed_1e6 := tier_1e6 != main_tier_1e6]
fwrite(res, FINAL, sep = "\t")
logf("WROTE ", FINAL, " rows=", nrow(res), "; tier changes at 1e-5: ", sum(res$tier_changed_1e5, na.rm = TRUE),
     ", at 1e-6: ", sum(res$tier_changed_1e6, na.rm = TRUE))
print(res[tier_changed_1e5 | tier_changed_1e6, .(analysis, locus, gene_name, trait2, nSNP_main, nSNP, main_tier_1e5, tier_1e5, main_tier_1e6, tier_1e6, H4_1e5, H3_1e5)])
