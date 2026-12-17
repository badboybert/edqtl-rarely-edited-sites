# P2.3(b) step b6 (fix round 2) - sensitivity S3: the GTEx kidney-cortex eQTL (QTD000261, N = 73) reports
# t-statistics, not normal z. coloc.abf with beta/se treats beta/se as z, which over-states strong signals when the
# residual df is small. This step
#   (1) MEASURES the residual df implied by the file: for rows with |beta/se| > 3, solve 2*pt(-|t|, df) = pvalue
#       (uniroot, df in [2, 1e5]); writes keqtl_t_df_check.tsv (n, min, quartiles, max of the implied df);
#   (2) reruns every completed (i) edQTL-vs-kidney-eQTL and (ii) kidney-eQTL-vs-GWAS pair of the main run with
#       the kidney eQTL entered two ways (the other trait exactly as in b2):
#       S3a_keqtl_pvalue_input   : list(pvalues = reported p, MAF, N = 73, type = "quant")  [coloc approx.bf.p;
#                                  implies sdY = 1, so it changes two things at once: t-tail AND sdY]
#       S3b_keqtl_t_calibrated_z : beta as reported, varbeta = (beta / z*)^2 with z* = qnorm(p/2, lower = FALSE)
#                                  from the reported (t-tail) p; sdY estimated from N and MAF as in b2. Isolates
#                                  the t-vs-z question.
#   Rows with pvalue >= 1 or beta == 0 (z* = 0 or varbeta undefined) keep the reported se in S3b (counted).
# Priors p1 = p2 = 1e-4, p12 = 1e-5 and 1e-6; tiers by the registry rule (Methods_Graded_Coloc.md), same
# grade() as b2/b5. Joins on the exact GRCh38 ID (b38), one-to-one asserted per pair; nSNP asserted equal to b2.
# Resumable: one row appended per job to kidney_eqtl_coloc_sensitivity_t58.tsv.partial; finished ids skipped.
# Run: "C:/Program Files/R/R-4.4.1/bin/Rscript.exe" scripts/39_p23_kidney_b6_coloc_t58_sensitivity.R
suppressMessages({library(coloc); library(data.table)})
ROOT <- Sys.getenv("EDQTL_ROOT", ".")
OUT <- file.path(ROOT, "results/phase2/p23_kidney"); CI <- file.path(OUT, "coloc_inputs")
LOG <- file.path(ROOT, "logs/phase2_p23_kidney_b6_t58_sensitivity.log")
PART <- file.path(OUT, "kidney_eqtl_coloc_sensitivity_t58.tsv.partial")
FINAL <- file.path(OUT, "kidney_eqtl_coloc_sensitivity_t58.tsv")
logf <- function(...) { s <- sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...)); cat(s, "\n"); cat(s, "\n", file = LOG, append = TRUE) }
Ned <- c("Adipose-Subcutaneous"=581, "Artery-Tibial"=584, "Pancreas"=305, "Kidney-Cortex"=73)
SITEPOS <- c(CELA2B=15490612, ALDOA=30068553, DNASE1=3678761, RABGEF1=66740097)
grade <- function(h3, h4, low) {   # identical to b2 / scripts/36_build_registry.py grade()
  rcp <- if ((h3 + h4) > 0) h4 / (h3 + h4) else NA_real_
  tier <- if (h4 >= 0.80 && h4 / max(h3, 1e-9) >= 5) "Strong"
    else if (h4 >= 0.50 && !is.na(rcp) && rcp >= 0.66) "Moderate"
    else if (!is.na(rcp) && rcp >= 0.50 && h4 >= 0.20) "Suggestive"
    else if (h3 >= 0.80) "Distinct"
    else if (low) "LowPower" else "Ambiguous"
  list(rcp = rcp, tier = tier)
}
ED <- fread(file.path(CI, "edqtl_harm.tsv")); KE <- fread(file.path(CI, "keqtl_harm.tsv")); GW <- fread(file.path(CI, "gwas_harm.tsv"))
MAIN <- fread(file.path(OUT, "kidney_eqtl_coloc.tsv"))

# ---- (1) implied residual df of the kidney eQTL statistics ----
KE[, t := beta / se]
s <- KE[abs(t) > 3 & pvalue > 0 & is.finite(t)]
stopifnot(nrow(s) > 100)
dfs <- vapply(seq_len(nrow(s)), function(i) {
  f <- function(d) pt(-abs(s$t[i]), d, log.p = TRUE) + log(2) - log(s$pvalue[i])
  if (f(2) * f(1e5) > 0) return(NA_real_)
  uniroot(f, c(2, 1e5), tol = 1e-8)$root
}, numeric(1))
q <- quantile(dfs, c(0, 0.25, 0.5, 0.75, 1), na.rm = TRUE)
zcheck <- KE[pvalue > 0, .(n_rows = .N, n_abs_t_gt_z_from_p = sum(abs(t) > qnorm(pvalue / 2, lower.tail = FALSE) + 1e-9))]
dfout <- data.table(dataset = "QTD000261 (keqtl_harm.tsv, locus windows)", rows_used = nrow(s), rows_df_unsolved = sum(is.na(dfs)),
                    selection = "|beta/se| > 3", df_min = q[[1]], df_q25 = q[[2]], df_median = q[[3]], df_q75 = q[[4]], df_max = q[[5]],
                    N_samples = median(KE$an) / 2, rows_all = zcheck$n_rows, rows_t_exceeds_normal_z_of_reported_p = zcheck$n_abs_t_gt_z_from_p)
fwrite(dfout, file.path(OUT, "keqtl_t_df_check.tsv"), sep = "\t")
logf("implied df of QTD000261 t-statistics: n=", nrow(s), " min ", signif(q[[1]], 6), " median ", signif(q[[3]], 6), " max ", signif(q[[5]], 6))

# ---- (2) jobs ----
J <- MAIN[status == "completed" & pair_type %in% c("(i) edQTL_vs_kidney_eQTL", "(ii) kidney_eQTL_vs_GWAS")]
jobs <- rbind(J[, .(analysis = "S3a_keqtl_pvalue_input", pair_id)], J[, .(analysis = "S3b_keqtl_t_calibrated_z", pair_id)])
jobs[, sens_id := paste(analysis, pair_id, sep = " :: ")]
stopifnot(!anyDuplicated(jobs$sens_id))
done <- character()
if (file.exists(PART)) done <- fread(PART, sep = "\t", colClasses = "character")$sens_id
logf("jobs=", nrow(jobs), " already done=", length(done))
pp <- function(r) as.numeric(r$summary[c("PP.H0.abf", "PP.H1.abf", "PP.H2.abf", "PP.H3.abf", "PP.H4.abf")])
ed_of <- function(tr) { rk <- sub("^edQTL[|]", "", tr); d <- ED[record_key == rk]; tis <- strsplit(rk, "|", fixed = TRUE)[[1]][2]
  list(df = data.table(b38 = d$b38, beta = d$slope, se = d$slope_se, maf = d$maf, p = d$pval), N = unname(Ned[tis])) }
gw_of <- function(tr) { d <- GW[outcome == sub("^GWAS[|]", "", tr)]
  list(df = data.table(b38 = d$b38, beta = d$beta_alt, se = d$se, maf = d$maf, p = d$p), N = d$N[1]) }
ke_of <- function(tr) { d <- KE[molecular_trait_id == sub("^keQTL[|]", "", tr)]
  list(df = data.table(b38 = d$b38, beta = d$beta, se = d$se, maf = d$maf, p = d$pvalue), N = median(d$an) / 2) }
for (j in seq_len(nrow(jobs))) {
  if (jobs$sens_id[j] %in% done) next
  a <- jobs$analysis[j]; x <- MAIN[pair_id == jobs$pair_id[j]]; stopifnot(nrow(x) == 1)
  if (x$pair_type == "(i) edQTL_vs_kidney_eQTL") { O <- ed_of(x$trait1); K <- ke_of(x$trait2); k_first <- FALSE }
  else { K <- ke_of(x$trait1); O <- gw_of(x$trait2); k_first <- TRUE }
  stopifnot(!anyDuplicated(O$df$b38), !anyDuplicated(K$df$b38))
  m <- merge(K$df, O$df, by = "b38", suffixes = c(".k", ".o"))
  if (x$pair_type == "(ii) kidney_eQTL_vs_GWAS") {
    pos <- as.integer(sub("^chr[0-9XY]+_([0-9]+)_.*$", "\\1", m$b38)); m <- m[abs(pos - SITEPOS[[x$locus]]) <= 1e6]
  }
  stopifnot(!anyDuplicated(m$b38), nrow(m) == x$nSNP)
  Do <- list(snp = m$b38, beta = m$beta.o, varbeta = m$se.o^2, type = "quant", N = O$N, MAF = m$maf.o)
  n_kept_se <- 0L
  if (a == "S3a_keqtl_pvalue_input") {
    Dk <- list(snp = m$b38, pvalues = m$p.k, type = "quant", N = K$N, MAF = m$maf.k)
  } else {
    z <- qnorm(m$p.k / 2, lower.tail = FALSE)
    vb <- (m$beta.k / z)^2
    bad <- !(is.finite(vb) & vb > 0); n_kept_se <- sum(bad); vb[bad] <- m$se.k[bad]^2
    Dk <- list(snp = m$b38, beta = m$beta.k, varbeta = vb, type = "quant", N = K$N, MAF = m$maf.k)
  }
  D1 <- if (k_first) Dk else Do; D2 <- if (k_first) Do else Dk     # same trait order as b2 (H1 = trait1, H2 = trait2)
  r1 <- tryCatch(suppressWarnings(suppressMessages(coloc.abf(D1, D2))), error = function(e) NULL)
  r2 <- tryCatch(suppressWarnings(suppressMessages(coloc.abf(D1, D2, p12 = 1e-6))), error = function(e) NULL)
  H <- if (!is.null(r1) && !is.null(r2)) c(pp(r1), pp(r2)) else rep(NA_real_, 10)
  row <- data.table(sens_id = jobs$sens_id[j], analysis = a, pair_id_main = x$pair_id, pair_type = x$pair_type, locus = x$locus,
                    record_key = x$record_key, gene_name = x$gene_name, trait1 = x$trait1, trait2 = x$trait2, nSNP = nrow(m),
                    nSNP_main = x$nSNP, n_keqtl_rows_kept_reported_se = n_kept_se,
                    status = if (is.null(r1) || is.null(r2)) "error in coloc.abf" else "completed")
  row[, c("H0_1e5", "H1_1e5", "H2_1e5", "H3_1e5", "H4_1e5", "H0_1e6", "H1_1e6", "H2_1e6", "H3_1e6", "H4_1e6") := as.list(H)]
  fwrite(row, PART, sep = "\t", append = file.exists(PART))
  if (j %% 20 == 0) logf("progress ", j, "/", nrow(jobs))
}
res <- fread(PART, sep = "\t")
stopifnot(!anyDuplicated(res$sens_id), nrow(res) == nrow(jobs), setequal(res$sens_id, jobs$sens_id), all(res$status == "completed"))
for (pr in c("1e5", "1e6")) {
  res[, paste0("H012_", pr) := get(paste0("H0_", pr)) + get(paste0("H1_", pr)) + get(paste0("H2_", pr))]
  g <- lapply(seq_len(nrow(res)), function(i) grade(res[[paste0("H3_", pr)]][i], res[[paste0("H4_", pr)]][i], res[[paste0("H012_", pr)]][i] >= 0.80))
  res[, paste0("RCP_", pr) := vapply(g, function(z) z$rcp, numeric(1))]
  res[, paste0("tier_", pr) := vapply(g, function(z) z$tier, character(1))]
}
mm <- MAIN[, .(pair_id_main = pair_id, main_H4_1e5 = H4_1e5, main_H3_1e5 = H3_1e5, main_H4_1e6 = H4_1e6, main_H3_1e6 = H3_1e6,
               main_tier_1e5 = tier_1e5, main_tier_1e6 = tier_1e6)]
res <- merge(res, mm, by = "pair_id_main", all.x = TRUE, sort = FALSE)
stopifnot(!anyNA(res$main_tier_1e5))
res[, tier_changed_1e5 := tier_1e5 != main_tier_1e5]
res[, tier_changed_1e6 := tier_1e6 != main_tier_1e6]
setorder(res, analysis, pair_type, locus, gene_name, trait1, trait2)
fwrite(res, FINAL, sep = "\t")
# unique-unit tier-change counts ((i) pairs of the two RABGEF1 records share one edQTL input)
res[, unit := paste(analysis, pair_type, sub("[|](AF|eGFR)$", "", trait1), trait2)]
u <- unique(res, by = "unit")
cnt <- u[, .(n_unique_pairs = .N, tier_changes_1e5 = sum(tier_changed_1e5), tier_changes_1e6 = sum(tier_changed_1e6)), by = .(analysis, pair_type)]
cnt <- rbind(cnt, u[, .(pair_type = "ALL", n_unique_pairs = .N, tier_changes_1e5 = sum(tier_changed_1e5), tier_changes_1e6 = sum(tier_changed_1e6)), by = analysis])
fwrite(cnt, file.path(OUT, "kidney_eqtl_coloc_sensitivity_t58_counts.tsv"), sep = "\t")
logf("WROTE ", FINAL, " rows=", nrow(res), "; unique-pair tier changes: ",
     paste(sprintf("%s %s %d/%d (1e-5) %d (1e-6)", cnt$analysis, cnt$pair_type, cnt$tier_changes_1e5, cnt$n_unique_pairs, cnt$tier_changes_1e6), collapse = " | "))
print(res[tier_changed_1e5 | tier_changed_1e6, .(analysis, locus, gene_name, record_key, trait2, main_tier_1e5, tier_1e5, main_tier_1e6, tier_1e6,
                                                 H4_1e5 = round(H4_1e5, 3), H3_1e5 = round(H3_1e5, 3), H4_1e6 = round(H4_1e6, 3), H3_1e6 = round(H3_1e6, 3))])
