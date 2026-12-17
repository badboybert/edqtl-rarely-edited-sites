# P2.3(b) step b2 - coloc.abf for the kidney-core loci (inputs from 39_p23_kidney_b1_coloc_inputs.py).
# Pairs: control = registry record's edQTL vs its own outcome (reproduction check of the GRCh38 join);
#        (i)  record edQTL vs GTEx v8 kidney-cortex eQTL (QTD000261) for each gene of the locus gene set;
#        (ii) kidney-cortex eQTL vs eGFR and vs BUN, variants within +/-1 Mb of the editing site.
# Every merge is on the exact GRCh38 variant ID (b38); one-to-one asserted per pair.
# Priors: p1 = p2 = 1e-4 (coloc default), p12 = 1e-5 (default) and 1e-6 (conservative), as in the code of
# record (35_coloc_full_posteriors.R). Sample sizes: edQTL per tissue as in 35_*.R; kidney eQTL N = an/2
# (QTD000261 an = 146 -> 73); eGFR 567460 (as 35_*.R); BUN = max n_total_sum in the Wuttke file.
# Trait types: all quantitative; sdY estimated by coloc from N and MAF (as in the code of record).
# Resumable: one row appended per pair to kidney_eqtl_coloc.tsv.partial; finished pair_ids skipped.
# FIX ROUND 1: (a) a pair whose outcome GWAS was never harmonised in P2.3 (AF) gets status
#   'not run: outcome GWAS not loaded (P2.3 harmonised eGFR and BUN only)' instead of 'nSNP < 20'; on resume,
#   rows with a 'not run' status are re-evaluated (cheap) so the corrected text is written;
# (b) the ad hoc power_flag (H0+H1+H2 >= 0.5) is replaced by the project's pre-registered graded tiers
#   (Methods_Graded_Coloc.md; same rule as scripts/36_build_registry.py grade(): Strong / Moderate /
#   Suggestive / Distinct / LowPower (H0+H1+H2 >= 0.80) / Ambiguous) and RCP = H4/(H3+H4), at p12 = 1e-5 and 1e-6.
# FIX ROUND 2: kidney_coloc_control_vs_registry.tsv now carries the pair status column.
# Run: "C:/Program Files/R/R-4.4.1/bin/Rscript.exe" scripts/39_p23_kidney_b2_coloc.R
suppressMessages({library(coloc); library(data.table)})
ROOT <- Sys.getenv("EDQTL_ROOT", ".")
OUT <- file.path(ROOT, "results/phase2/p23_kidney"); CI <- file.path(OUT, "coloc_inputs")
LOG <- file.path(ROOT, "logs/phase2_p23_kidney_b2_coloc.log")
PART <- file.path(OUT, "kidney_eqtl_coloc.tsv.partial"); FINAL <- file.path(OUT, "kidney_eqtl_coloc.tsv")
logf <- function(...) { s <- sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...)); cat(s, "\n"); cat(s, "\n", file = LOG, append = TRUE) }
Ned <- c("Adipose-Subcutaneous"=581, "Artery-Tibial"=584, "Pancreas"=305, "Kidney-Cortex"=73)
SITEPOS <- c(CELA2B=15490612, ALDOA=30068553, DNASE1=3678761, RABGEF1=66740097)

ED <- fread(file.path(CI, "edqtl_harm.tsv")); KE <- fread(file.path(CI, "keqtl_harm.tsv")); GW <- fread(file.path(CI, "gwas_harm.tsv"))
PR <- fread(file.path(CI, "pairs.tsv"))
PR[, pair_id := paste(pair_type, trait1, trait2, sep = " :: ")]
stopifnot(!anyDuplicated(PR$pair_id))
reg <- fread(file.path(ROOT, "registry/coloc_records.tsv"))

get_trait <- function(tr, locus) {
  k <- strsplit(tr, "|", fixed = TRUE)[[1]]
  if (k[1] == "edQTL") {
    d <- ED[record_key == paste(k[-1], collapse = "|")]
    tis <- strsplit(d$record_key[1], "|", fixed = TRUE)[[1]][2]
    return(list(df = data.table(b38 = d$b38, beta = d$slope, se = d$slope_se, maf = d$maf, p = d$pval, rsid = d$rsid),
                N = unname(Ned[tis]), label = "edQTL"))
  }
  if (k[1] == "keQTL") {
    d <- KE[molecular_trait_id == k[2]]
    return(list(df = data.table(b38 = d$b38, beta = d$beta, se = d$se, maf = d$maf, p = d$pvalue, rsid = d$rsid, pos = d$position),
                N = median(d$an) / 2, label = "kidney_eQTL"))
  }
  d <- GW[outcome == k[2]]
  list(df = data.table(b38 = d$b38, beta = d$beta_alt, se = d$se, maf = d$maf, p = d$p, rsid = d$rsid), N = d$N[1], label = k[2])
}

done <- character()
if (file.exists(PART)) {
  prev <- fread(PART, sep = "\t", colClasses = "character")
  nr <- grepl("^not run", prev$status)
  if (any(nr)) {   # re-evaluate 'not run' rows so the status text reflects the current rule
    keep <- readLines(PART)[c(TRUE, !nr)]          # header + kept rows, byte-for-byte
    writeLines(keep, paste0(PART, ".tmp")); file.rename(paste0(PART, ".tmp"), PART)
    logf("re-evaluating ", sum(nr), " 'not run' row(s): ", paste(prev$pair_id[nr], collapse = "; "))
  }
  done <- prev$pair_id[!nr]
}
logf("pairs total=", nrow(PR), " already done=", length(done))
pp <- function(r) as.numeric(r$summary[c("PP.H0.abf", "PP.H1.abf", "PP.H2.abf", "PP.H3.abf", "PP.H4.abf")])
for (k in seq_len(nrow(PR))) {
  x <- PR[k]
  if (x$pair_id %in% done) next
  A <- get_trait(x$trait1, x$locus); B <- get_trait(x$trait2, x$locus)
  stopifnot(!anyDuplicated(A$df$b38), !anyDuplicated(B$df$b38))
  m <- merge(A$df, B$df, by = "b38", suffixes = c(".1", ".2"))
  if (x$pair_type == "(ii) kidney_eQTL_vs_GWAS") {
    pos <- as.integer(sub("^chr[0-9XY]+_([0-9]+)_.*$", "\\1", m$b38))
    m <- m[abs(pos - SITEPOS[[x$locus]]) <= 1e6]
  }
  stopifnot(!anyDuplicated(m$b38))
  row <- data.table(pair_id = x$pair_id, pair_type = x$pair_type, locus = x$locus, record_key = x$record_key,
                    trait1 = x$trait1, trait2 = x$trait2, ensg = x$ensg, gene_name = x$gene_name, window = x$window,
                    n_trait1 = nrow(A$df), n_trait2 = nrow(B$df), nSNP = nrow(m), N1 = A$N, N2 = B$N,
                    minP1 = if (nrow(m)) min(m$p.1) else NA, lead1 = if (nrow(m)) m$b38[which.min(m$p.1)] else NA,
                    minP2 = if (nrow(m)) min(m$p.2) else NA, lead2 = if (nrow(m)) m$b38[which.min(m$p.2)] else NA,
                    status = "attempted")
  H <- rep(NA_real_, 10)
  if (nrow(m) >= 20) {
    D1 <- list(snp = m$b38, beta = m$beta.1, varbeta = m$se.1^2, type = "quant", N = A$N, MAF = m$maf.1)
    D2 <- list(snp = m$b38, beta = m$beta.2, varbeta = m$se.2^2, type = "quant", N = B$N, MAF = m$maf.2)
    r1 <- tryCatch(suppressWarnings(suppressMessages(coloc.abf(D1, D2))), error = function(e) NULL)
    r2 <- tryCatch(suppressWarnings(suppressMessages(coloc.abf(D1, D2, p12 = 1e-6))), error = function(e) NULL)
    if (!is.null(r1) && !is.null(r2)) {
      H <- c(pp(r1), pp(r2)); row$status <- "completed"
      top <- r1$results; row[, `:=`(top_snp_H4 = top$snp[which.max(top$SNP.PP.H4)], top_snp_PP = max(top$SNP.PP.H4))]
    } else row$status <- "error in coloc.abf"
  } else row$status <- if (startsWith(x$trait2, "GWAS|") && !(sub("^GWAS[|]", "", x$trait2) %in% unique(GW$outcome)))
    "not run: outcome GWAS not loaded (P2.3 harmonised eGFR and BUN only)" else "not run: nSNP < 20"
  if (is.null(row$top_snp_H4)) row[, `:=`(top_snp_H4 = NA_character_, top_snp_PP = NA_real_)]
  row[, c("H0_1e5", "H1_1e5", "H2_1e5", "H3_1e5", "H4_1e5", "H0_1e6", "H1_1e6", "H2_1e6", "H3_1e6", "H4_1e6") := as.list(H)]
  row[, `:=`(H012_1e5 = H0_1e5 + H1_1e5 + H2_1e5, H012_1e6 = H0_1e6 + H1_1e6 + H2_1e6)]
  fwrite(row, PART, sep = "\t", append = file.exists(PART))
  if (k %% 10 == 0) logf("progress ", k, "/", nrow(PR))
}
res <- fread(PART, sep = "\t")
stopifnot(!anyDuplicated(res$pair_id), nrow(res) == nrow(PR), setequal(res$pair_id, PR$pair_id))
# control: compare with the registry posterior of the same record
ctl <- res[pair_type == "control:edQTL_vs_registry_outcome"]
ctl[, record_key := as.character(record_key)]
cm <- merge(ctl[, .(record_key, status, nSNP, H4_1e5, H3_1e5)], reg[, .(record_key, reg_nSNP = nSNP, reg_H4 = H4_1e5, reg_H3 = H3_1e5)], by = "record_key")
cm[, dH4 := H4_1e5 - reg_H4]
# FIX ROUND 2 (coloc_stats minor): carry the pair status into the control table so the AF row's nSNP 0 / blank
# posteriors read as 'not run: outcome GWAS not loaded', not as a failed join.
stopifnot(nrow(cm) == nrow(ctl), all(cm$status == "completed" | startsWith(cm$status, "not run")))
fwrite(cm, file.path(OUT, "kidney_coloc_control_vs_registry.tsv"), sep = "\t")
logf("control vs registry: ", paste(sprintf("%s nSNP %d/%d H4 %.3f/%.3f", cm$record_key, cm$nSNP, cm$reg_nSNP, cm$H4_1e5, cm$reg_H4), collapse = " | "))
grade <- function(h3, h4, low) {   # identical rule to scripts/36_build_registry.py grade() / 11_coloc_stageB.R
  rcp <- if ((h3 + h4) > 0) h4 / (h3 + h4) else NA_real_
  tier <- if (h4 >= 0.80 && h4 / max(h3, 1e-9) >= 5) "Strong"
    else if (h4 >= 0.50 && !is.na(rcp) && rcp >= 0.66) "Moderate"
    else if (!is.na(rcp) && rcp >= 0.50 && h4 >= 0.20) "Suggestive"
    else if (h3 >= 0.80) "Distinct"
    else if (low) "LowPower" else "Ambiguous"
  list(rcp, tier)
}
for (pr in c("1e5", "1e6")) {
  h3 <- res[[paste0("H3_", pr)]]; h4 <- res[[paste0("H4_", pr)]]; h012 <- res[[paste0("H012_", pr)]]
  g <- lapply(seq_len(nrow(res)), function(i) if (res$status[i] == "completed") grade(h3[i], h4[i], h012[i] >= 0.80) else list(NA_real_, "not run"))
  res[, paste0("RCP_", pr) := vapply(g, function(z) z[[1]], numeric(1))]
  res[, paste0("tier_", pr) := vapply(g, function(z) z[[2]], character(1))]
}
if ("power_flag" %in% names(res)) res[, power_flag := NULL]
fwrite(res, FINAL, sep = "\t")
logf("WROTE ", FINAL, " rows=", nrow(res))
